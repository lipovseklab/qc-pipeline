#!/usr/bin/env python3
"""Downstream analysis of one cNMF run: merge GEP usages into the AnnData, top genes, GOBP + CollecTRI enrichment,
differential expression by cluster (Wilcoxon on log-normalised data), and the summary figures.
Outputs go to <out>/{csvs,excel,figures,anndatas}/.

Example (test sample):
    gep_analysis.py --adata results_test/ctype_MEL/anndatas/adata_topometry_ctype_MEL.h5ad \\
        --run_dir results_test/ctype_MEL/cnmf_test_MEL --run_name cnmf_test_MEL --k 3 --threshold 2 \\
        --sample ctype_MEL --out results_test/ctype_MEL/analysis
"""
import argparse
import shlex
import sys
import warnings
import time
import traceback
from contextlib import contextmanager
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # so `gep_lib` imports work wherever this is run from

import anndata as ad
import pandas as pd
from plain_strings import plain_strings, report, write_plain
import matplotlib
import scanpy as sc
matplotlib.use('Agg')
warnings.filterwarnings('ignore', category=FutureWarning, module='scanpy')   # scanpy's own deprecation notices

import gep_lib as gl
from gep_lib import figures


@contextmanager
def stage(name):
    """Print how long each stage takes (used to size the cluster request)."""
    print(f'--- {name}', flush=True)
    start = time.time()
    yield
    print(f'    {name}: {time.time() - start:.1f} s', flush=True)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = p.add_argument_group('inputs')
    g.add_argument('--adata', required=True, help='AnnData with the projection and metadata (topometry output)')
    g.add_argument('--run_dir', required=True, help='cNMF run folder, e.g. results/ctype_MEL/cnmf_run')
    g.add_argument('--run_name', required=True, help='cNMF run name (prefix of the files in --run_dir)')
    g.add_argument('--k', type=int, required=True, help='number of components used for consensus')
    g.add_argument('--threshold', type=float, required=True, help='local density threshold used for consensus')
    g.add_argument('--gmt', required=True, help='GO biological process GMT (see bin/fetch_resources.py)')
    g.add_argument('--collectri', required=True, help='CollecTRI network parquet (see bin/fetch_resources.py)')
    g.add_argument('--sample', default='sample', help='sample name, used in the output AnnData file name')
    g.add_argument('--out', required=True, help='output folder (csvs/, excel/, figures/, anndatas/ are made inside)')

    o = p.add_argument_group('options')
    o.add_argument('--projection', default='projection', help='obsm key of the embedding to plot on')
    o.add_argument('--clusters', default='clusters',
                   help='obs column with the cluster labels to use, e.g. topo_clusters_ms_res0.6 as chosen from clustree.png')
    o.add_argument('--age', default='age_pretty', help='obs column with age labels')
    o.add_argument('--summary_cols', default=None,
                   help='comma-separated obs columns for the projection summary; missing ones are skipped '
                        '(default: --age, --clusters and ctype_detailed)')
    o.add_argument('--replicate', default=None,
                   help='obs column naming the biological replicate (animal, pool, donor, ...) for the SuperPlots; no default')
    o.add_argument('--batch', default=None, help='obs column naming the processing batch (plate, run, ...); colours SuperPlots')
    o.add_argument('--celltype_group', default=None,
                   help="obs column the heatmaps, dot plot and SuperPlots are split by (default: the first of tissue, ctype, "
                        "predicted_celltype with more than one value; 'none' for no split)")
    o.add_argument('--superplot_max_points', type=int, default=0,
                   help='SuperPlots show cells as violin outlines; a figure with no more cells than this shows points instead '
                        '(default 0: always violins)')
    o.add_argument('--no_report', action='store_true', help='skip the interactive HTML report (report.html)')
    o.add_argument('--report_cells', type=int, default=30000,
                   help='cells shown in the interactive maps of the report: a subsample keeping every cluster (0 = all)')
    o.add_argument('--superplot_genes', action='store_true',
                   help='also draw SuperPlots of each GEP\'s top genes (e.g. for a supplement)')
    o.add_argument('--all_geps', action='store_true',
                   help='draw every GEP; by default only those whose median usage in some cluster is above --usage_cutoff')
    o.add_argument('--dot_genes', type=int, default=5, help='marker genes per cluster in the dot plot')
    o.add_argument('--dot_padj', type=float, default=0.05, help='adjusted p-value a dot plot marker must be below')
    o.add_argument('--usage_source', choices=['refit', 'file'], default='refit',
                   help="'refit' repeats the final cNMF usage refit with genes in matching order (cNMF 1.7.1 writes wrong "
                        "usages); 'file' reads the usages file from cNMF as it is")
    o.add_argument('--usage_cutoff', type=float, default=0.1, help='usage above which a cell counts as using a GEP')
    o.add_argument('--min_cells', type=int, default=10, help='smallest cluster x age group shown in the heatmap')
    o.add_argument('--n_top_genes', type=int, default=100, help='genes saved per GEP')
    o.add_argument('--dge_min_cells', type=int, default=10, help='smallest cluster included in the differential expression')
    o.add_argument('--target_sum', type=float, default=1e4, help='normalize_total target for the gene panels')
    o.add_argument('--top_terms', type=int, default=10, help='gene sets shown per GEP in the bar plots')
    o.add_argument('--pval', type=float, default=0.05, help='keep gene sets with p below this')
    o.add_argument('--geps_per_page', type=int, default=6, help='GEPs per page in the multi-GEP figures (0 = one page)')
    o.add_argument('--formats', default='png,pdf', help='comma-separated figure formats')
    o.add_argument('--dpi', type=int, default=300)
    o.add_argument('--no_elements', action='store_true', help='skip the single-panel element figures')
    o.add_argument('--nextflow_info', default=None, help='text file describing the Nextflow run (key: value lines), added to the call record')
    return p.parse_args()


def main():
    args = parse_args()
    out = Path(args.out)
    csvs, excel, figs, anndatas = (out / d for d in ('csvs', 'excel', 'figures', 'anndatas'))
    for d in (csvs, excel, figs, anndatas):
        d.mkdir(parents=True, exist_ok=True)
    formats = [f.strip() for f in args.formats.split(',') if f.strip()]
    gl.set_publication_style(args.dpi)

    # record how this was run before doing anything else, so it is there even if a later step fails
    gl.write_call_record(out, 'gep_analysis.py', {k: v for k, v in vars(args).items() if k != 'nextflow_info'},
                         inputs={'adata': args.adata, 'run_dir': args.run_dir, 'gmt': args.gmt, 'collectri': args.collectri},
                         typed=shlex.join(['gep_analysis.py'] + sys.argv[1:]), nextflow_info=args.nextflow_info)
    t0 = time.time()

    with stage('load and merge'):
        adata = ad.read_h5ad(args.adata)
        report(args.adata, plain_strings(adata))
        usage, scores = gl.load_gep_results(args.run_dir, args.run_name, args.k, args.threshold, args.usage_source)
        gl.merge_gep_results(adata, usage, scores, args.run_name, args.k, args.threshold, args.usage_source)
        geps = [gl.gep_number(c) for c in gl.gep_columns(adata)]
        every_gep = list(geps)
        if args.clusters not in adata.obs:
            candidates = [c for c in adata.obs.columns if 'cluster' in c or 'leiden' in c]
            raise SystemExit(f'--clusters {args.clusters!r} is not a column of adata.obs. Clustering columns: {candidates}')
        summary_cols = args.summary_cols.split(',') if args.summary_cols else [args.age, args.clusters, 'ctype_detailed']

        group_col = gl.celltype_column(adata, args.celltype_group)
        replicate, batch = args.replicate, args.batch
        if replicate and replicate not in adata.obs:
            raise SystemExit(f'--replicate {replicate!r} is not a column of adata.obs')
        if batch in ('none', ''):
            batch = None
        if batch and batch not in adata.obs:
            print(f'WARNING: batch column {batch!r} is not in adata.obs; SuperPlots are not coloured by batch')
            batch = None
        print(f'    cell type split: {group_col}; replicate: {replicate}; batch: {batch}')

    with stage('top genes'):
        top = gl.top_genes(scores, args.n_top_genes)
        top.to_csv(csvs / f'top{args.n_top_genes}_genes.csv', index=False)
        gl.write_table_workbook(top, excel / f'top{args.n_top_genes}_genes.xlsx')

    results = {}
    with stage('enrichment'):
        info = {'method': 'decoupler ULM', 'p-value cut-off': args.pval, 'GEP scores from': args.run_dir,
                'k': args.k, 'density threshold': args.threshold}
        for name, net, note in (('gobp', gl.load_gobp(args.gmt), args.gmt), ('collectri', gl.load_collectri(args.collectri), args.collectri)):
            results[name] = gl.run_ulm(scores, net, args.pval)
            results[name].to_csv(csvs / f'gsea_{name}.csv', index=False)
            gl.write_gep_workbook(results[name], excel / f'gsea_{name}.xlsx', {**info, 'gene sets': note, 'name': name}, len(geps))
            print(f'    {name}: {len(results[name]):,} significant gene sets across {results[name]["gep"].nunique()} GEPs')

    with stage('GEPs in use'):
        use = gl.gep_use(adata, args.clusters, args.usage_cutoff, args.min_cells)
        use.to_csv(csvs / 'gep_use.csv')
        if not args.all_geps:
            left_out = [g for g in geps if not use.loc[g, 'used']]
            geps = [g for g in geps if use.loc[g, 'used']]
            if left_out:
                print(f'    not shown (median usage <= {args.usage_cutoff} in every cluster): GEP '
                      f'{", ".join(map(str, left_out))}; they stay in the tables')
            if not geps:
                raise SystemExit(f'No GEP has a median usage above {args.usage_cutoff} in any cluster; '
                                 f'lower --usage_cutoff or use --all_geps')

    with stage('usage summaries'):
        other = [c for c in summary_cols if c not in (args.age, args.clusters)]
        if group_col and group_col not in (args.age, args.clusters, *other):
            other.append(group_col)
        palettes = gl.group_palettes(adata, args.age, args.clusters, other, basis=args.projection)
        _, by_cluster = gl.plot_usage_by_cluster(adata, args.clusters, palettes, args.usage_cutoff,
                                                 figs / 'gep_usage_pct_by_cluster', formats, group_col,
                                                 geps)
        gep_order = list(by_cluster.columns)          # one GEP order for all three usage heatmaps and the gene heatmap
        tables = {'by_cluster': by_cluster}
        _, tables['by_age'] = gl.plot_usage_by_age(adata, args.age, palettes, args.usage_cutoff,
                                                   figs / 'gep_usage_pct_by_age', formats, group_col, args.min_cells, gep_order)
        _, tables['cluster_age'] = gl.plot_usage_by_cluster_and_age(adata, args.clusters, args.age, palettes, args.usage_cutoff,
                                         figs / 'gep_usage_heatmap_cluster_age', formats, args.min_cells, group_col, gep_order)

    with stage('projection summary'):
        gl.plot_projection_summary(adata, args.projection, summary_cols, palettes, args.clusters,
                                   figs / 'projection_summary', formats, label_cols=[group_col] if group_col else [])

    with stage('log-normalised expression'):
        # raw counts of all genes -> genes found in >= 3 cells (as for cNMF) -> normalise -> log1p, no scaling
        logn = adata.raw.to_adata() if adata.raw is not None else adata.copy()   # no .raw (unsubset sample): X holds the raw counts
        logn.uns.pop('log1p', None)       # the counts are not log-transformed; drop the flag copied from adata
        sc.pp.filter_genes(logn, min_cells=3)
        sc.pp.normalize_total(logn, target_sum=args.target_sum)
        sc.pp.log1p(logn)

        # the top genes for the gene panels
        genes = [g for g in dict.fromkeys(top.iloc[:3].to_numpy().ravel()) if g in logn.var_names]
        expr = logn[:, genes].copy()

    markers = None       # stays None if the differential expression is skipped
    with stage('differential expression by cluster'):
        # Wilcoxon rank-sum with tie correction, each cluster against all other cells, on the log-normalised data
        logn.obs[args.clusters] = logn.obs[args.clusters].astype(str).astype('category')
        sizes = logn.obs[args.clusters].value_counts()
        groups = list(sizes.index[sizes >= args.dge_min_cells])
        if len(groups) < 2:      # a cluster cannot be compared with the rest if it is the only one
            print(f'WARNING: {len(groups)} cluster(s) with >= {args.dge_min_cells} cells; differential expression skipped')
        else:
            sc.tl.rank_genes_groups(logn, groupby=args.clusters, groups=groups, method='wilcoxon', tie_correct=True, pts=True)
            dge = sc.get.rank_genes_groups_df(logn, group=None)      # group, names, scores, logfoldchanges, pvals, pvals_adj, pts, pts_rest
            dge.to_csv(csvs / 'dge_by_cluster.csv', index=False)
            print(f'    {len(groups)} clusters, {len(dge):,} rows; skipped clusters with < {args.dge_min_cells} cells: '
                  f'{sorted(set(sizes.index) - set(groups))}')
            with stage('marker dot plot'):
                if group_col:
                    logn.obs[group_col] = adata.obs[group_col]
                _, markers = gl.plot_marker_dotplot(logn, dge, args.clusters, group_col, figs / 'marker_dotplot', formats, args.dot_genes, args.dot_padj)

    with stage('top genes by age'):
        _, tables['genes'] = gl.plot_gene_heatmap(adata, expr, gep_order, top, args.age, replicate, batch, group_col,
                             figs / 'gene_heatmap_by_age', formats, args.min_cells, palettes.get(args.age))

    if replicate or batch:
        with stage('superplots'):
            dropped = gl.plot_gep_superplots(adata, expr, geps, top, args.age, replicate, batch, group_col,
                                             args.usage_cutoff, figs / 'superplots', formats,
                                             args.superplot_max_points, args.min_cells, args.superplot_genes)
            pd.DataFrame(dropped, columns=['cells', args.age, 'replicate', 'batch', 'n_cells']).to_csv(
                csvs / 'superplot_dropped_groups.csv', index=False)
    else:
        print('WARNING: no --replicate or --batch column; SuperPlots skipped')

    pages = gl.page_ranges(geps, args.geps_per_page)
    layouts = {'gep_megaplot': gl.MEGAPLOT, 'gep_usage_topgenes': gl.USAGE_GENES,
               'gep_gobp': ('gobp',), 'gep_collectri': ('collectri',)}
    for stem, columns in layouts.items():
        with stage(stem):
            for page in pages:
                gl.plot_gep_grid(adata, expr, page, columns, top, results, args.projection,
                                 figs / f'{stem}_{gl.page_label(page)}', formats, args.top_terms)

    if not args.no_elements:
        with stage('single-panel elements'):
            for gep in geps:
                for kind in figures.COLUMN_KINDS:
                    gl.plot_gep_element(adata, expr, gep, kind, top, results, args.projection,
                                        figs / 'elements' / f'gep_{gep:02d}_{kind}', formats, args.top_terms)

    with stage('save AnnData'):
        write_plain(adata, anndatas / f'adata_cnmf_{args.sample}.h5ad')

    if not args.no_report:
        try:
            import jinja2  # noqa: F401
            import plotly  # noqa: F401
        except ImportError as missing:      # e.g. a container built before the report was added
            print(f'WARNING: {missing.name} is not installed; report.html skipped (rebuild the cnmf-analysis container)')
        else:
            try:
                with stage('HTML report'):
                    path = gl.write_report(
                        out / 'report.html', adata, title=f'cNMF GEPs: {args.sample}', record_file=out / 'analysis_call.json',
                        expr=expr, logn=logn, geps=every_gep, shown=geps, use=use, top=top, scores=scores, results=results,
                        tables=tables, markers=markers, palettes=palettes, projection=args.projection,
                        summary_cols=summary_cols, clusters=args.clusters, age=args.age, replicate=replicate, batch=batch,
                        group_col=group_col, cutoff=args.usage_cutoff, min_cells=args.min_cells,
                        max_cells=args.report_cells, top_terms_n=args.top_terms)
                    print(f'    {path.name}: {path.stat().st_size / 1e6:.1f} MB')
            except Exception:     # the report is an extra: the figures, tables and AnnData are already written
                traceback.print_exc()
                print('WARNING: report.html could not be written (error above); the other outputs are complete')

    print(f'Done in {time.time() - t0:.1f} s. Outputs in {out}')


if __name__ == '__main__':
    main()
