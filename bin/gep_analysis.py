#!/usr/bin/env python3
"""Downstream analysis of one cNMF run: merge GEP usages into the AnnData, top genes, the genes that belong to each GEP
(membership rule), PROGENy + GOBP + CollecTRI enrichment, differential expression by cluster (Wilcoxon on
log-normalised data), and the summary figures. Outputs go to <out>/{csvs,excel,figures,anndatas}/.
The rules behind the summaries are described in docs/conventions.md.

Example (test sample):
    gep_analysis.py --adata results_test/ctype_MEL/anndatas/adata_topometry_ctype_MEL.h5ad \\
        --run_dir results_test/ctype_MEL/cnmf_test_MEL --run_name cnmf_test_MEL --k 3 --threshold 2 \\
        --gmt assets/resources/MOUSE_GO_bp_no_GO_iea_symbol.gmt --collectri assets/resources/collectri_mouse.parquet \\
        --progeny assets/resources/progeny_mouse_top500.parquet --sample ctype_MEL --out results_test/ctype_MEL/analysis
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
    g.add_argument('--progeny', required=True, help='PROGENy pathway footprints parquet (see bin/fetch_resources.py)')
    g.add_argument('--sample', default='sample', help='sample name, used in the output AnnData file name')
    g.add_argument('--out', required=True, help='output folder (csvs/, excel/, figures/, anndatas/ are made inside)')

    o = p.add_argument_group('options')
    o.add_argument('--projection', default='projection', help='obsm key of the embedding to plot on')
    o.add_argument('--cluster_labels', default=None,
                   help='CSV of cell labels joined into adata.obs first: first column the cell barcodes, then one column '
                        'per labelling (e.g. clusters merged after checks); --clusters may name one of its columns')
    o.add_argument('--clusters', default='clusters',
                   help='obs column with the cluster labels to use, e.g. topo_clusters_ms_res0.6 as chosen from clustree.png')
    o.add_argument('--age', default='age_pretty', help='obs column with age labels')
    o.add_argument('--summary_cols', default=None,
                   help='comma-separated obs columns for the projection summary (default: age, clusters, ctype_detailed, batch, '
                        'sublibrary, sample); missing ones are skipped')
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
    o.add_argument('--cluster_checks', default=None,
                   help='folder of cluster-check tables for the report\'s Clusters tab (ari.csv, clusters.csv, '
                        'pairwise_de.csv.gz, camera.csv.gz, unique_markers.csv, logcpm.csv; see docs/clusters.md)')
    o.add_argument('--gep_checks', default=None,
                   help='folder of GEP-check tables for the report\'s Programmes tab (reliability.csv, eta2.csv, '
                        'using.csv, within.csv.gz, ulm_within.csv.gz; see docs/cnmf-reference.md, GEP checks)')
    o.add_argument('--report_cells', type=int, default=30000,
                   help='cells shown in the interactive maps of the report: a subsample keeping every cluster (0 = all)')
    o.add_argument('--superplot_genes', action='store_true',
                   help='also draw SuperPlots of each GEP\'s first three genes (e.g. for a supplement)')
    o.add_argument('--dot_genes', type=int, default=5, help='marker genes per cluster in the dot plot')
    o.add_argument('--dot_padj', type=float, default=0.05, help='adjusted p-value a dot plot marker must be below')
    o.add_argument('--min_cells', type=int, default=gl.MIN_CELLS,
                   help='smallest group of cells summarised anywhere: heatmap rows, SuperPlot markers, membership groups')
    o.add_argument('--n_top_genes', type=int, default=100, help='genes saved per GEP')
    o.add_argument('--membership_genes', type=int, default=gl.membership.TOP_GENES,
                   help='top genes per GEP (by cNMF score) tested with the membership rule')
    o.add_argument('--membership_r2', type=float, default=gl.membership.MIN_R2,
                   help='membership rule: R² of group-mean expression on group-mean usage must be above this (slope > 0)')
    o.add_argument('--membership_rho', type=float, default=gl.membership.MIN_RHO,
                   help='membership rule: Spearman correlation of the same values must be above this')
    o.add_argument('--dge_min_cells', type=int, default=None,
                   help='smallest cluster included in the differential expression (default: --min_cells)')
    o.add_argument('--target_sum', type=float, default=1e4, help='normalize_total target for the gene panels')
    o.add_argument('--top_terms', type=int, default=10, help='enriched gene sets shown per GEP in the plots')
    o.add_argument('--pval', type=float, default=0.05,
                   help='gene sets with a Benjamini-Hochberg adjusted p (within each GEP) below this count as significant; '
                        'plots show significant sets with a positive score')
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
                         inputs={'adata': args.adata, 'run_dir': args.run_dir, 'gmt': args.gmt, 'collectri': args.collectri,
                                 'progeny': args.progeny,
                                 **({'cluster_checks': args.cluster_checks} if args.cluster_checks else {}),
                                 **({'gep_checks': args.gep_checks} if args.gep_checks else {}),
                                 **({'cluster_labels': args.cluster_labels} if args.cluster_labels else {})},
                         typed=shlex.join(['gep_analysis.py'] + sys.argv[1:]), nextflow_info=args.nextflow_info)
    t0 = time.time()
    dge_min_cells = args.min_cells if args.dge_min_cells is None else args.dge_min_cells

    with stage('load and merge'):
        adata = ad.read_h5ad(args.adata)
        report(args.adata, plain_strings(adata))
        usage, scores = gl.load_gep_results(args.run_dir, args.run_name, args.k, args.threshold)
        gl.merge_gep_results(adata, usage, scores, args.run_name, args.k, args.threshold)
        geps = [gl.gep_number(c) for c in gl.gep_columns(adata)]       # every GEP is shown; none is left out
        # the default cell-type split comes from the adata's own columns, never from an imported label column
        group_col = gl.celltype_column(adata) if args.celltype_group is None else None
        if args.cluster_labels:
            try:
                gl.add_cluster_labels(adata, args.cluster_labels)
            except ValueError as e:
                raise SystemExit(f'--cluster_labels: {e}')
        if args.clusters not in adata.obs:
            candidates = [c for c in adata.obs.columns if 'cluster' in c or 'leiden' in c]
            raise SystemExit(f'--clusters {args.clusters!r} is not a column of adata.obs. Clustering columns: {candidates}')
        summary_cols = (args.summary_cols.split(',') if args.summary_cols else
                        [args.age, args.clusters, 'ctype_detailed', args.batch, 'sublibrary', 'sample'])
        summary_cols = [c for c in dict.fromkeys(summary_cols) if c and c in adata.obs]

        if args.celltype_group is not None:                         # an explicit choice may name an imported column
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
        info = {'method': 'decoupler ULM', 'significant': f'adjusted p (Benjamini-Hochberg within each GEP) < {args.pval}',
                'sheets': 'significant gene sets, both directions (every gene set: csvs/gsea_<name>.csv)',
                'plots': 'significant gene sets with a positive score', 'GEP scores from': args.run_dir,
                'k': args.k, 'density threshold': args.threshold}
        nets = (('progeny', gl.load_progeny, args.progeny), ('gobp', gl.load_gobp, args.gmt),
                ('collectri', gl.load_collectri, args.collectri))
        for name, load, path in nets:
            results[name] = gl.run_ulm(scores, load(path), args.pval)
            results[name].to_csv(csvs / f'gsea_{name}.csv', index=False)
            # the workbook keeps the significant sets (both directions); the CSV keeps every set
            gl.write_gep_workbook(results[name][results[name]['significant']], excel / f'gsea_{name}.xlsx',
                                  {**info, 'gene sets': path, 'name': name}, len(geps))
            sig = results[name][results[name]['significant']]
            print(f'    {name}: {len(results[name]):,} rows; {int((sig["score"] > 0).sum()):,} enriched and '
                  f'{int((sig["score"] < 0).sum()):,} depleted significant gene sets across {sig["gep"].nunique()} GEPs')

    with stage('GEP summary'):
        use = gl.gep_use(adata, args.clusters, args.min_cells)
        use.to_csv(csvs / 'gep_use.csv')

    with stage('usage summaries'):
        other = [c for c in summary_cols if c not in (args.age, args.clusters)]
        if group_col and group_col not in (args.age, args.clusters, *other):
            other.append(group_col)
        palettes = gl.group_palettes(adata, args.age, args.clusters, other, basis=args.projection)
        _, by_cluster = gl.plot_usage_by_cluster(adata, args.clusters, palettes, figs / 'gep_usage_mean_by_cluster', formats,
                                                 group_col, args.min_cells)
        gep_order = list(by_cluster.columns)          # one GEP order for all three usage heatmaps and the gene heatmap
        tables = {'by_cluster': by_cluster}
        _, tables['by_age'] = gl.plot_usage_by_age(adata, args.age, palettes, figs / 'gep_usage_mean_by_age', formats,
                                                   group_col, args.min_cells, gep_order)
        _, tables['cluster_age'] = gl.plot_usage_by_cluster_and_age(adata, args.clusters, args.age, palettes,
                                         figs / 'gep_usage_heatmap_cluster_age', formats, args.min_cells, group_col, gep_order)
        for name, table in tables.items():
            table.to_csv(csvs / f'gep_mean_usage_{name}.csv')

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

    with stage('genes of each GEP (membership rule)'):
        # groups: cluster x age with >= min_cells cells (clusters alone without an age column)
        labels = gl.membership.membership_groups(adata.obs, [args.clusters, args.age], args.min_cells)
        membership = gl.gep_membership(logn, adata.obs[gl.gep_columns(adata)], scores, labels, args.membership_genes,
                                       args.membership_r2, args.membership_rho, min_cells=args.min_cells)
        membership.to_csv(csvs / 'gep_genes.csv', index=False)
        gl.write_gep_workbook(membership, excel / 'gep_genes.xlsx',
                              {'rule': f'top {args.membership_genes} genes by cNMF score; kept if R² > {args.membership_r2} '
                                       f'(slope > 0) and Spearman rho > {args.membership_rho}',
                               'groups': f'{args.clusters} x {args.age} groups with >= {args.min_cells} cells' if args.age in adata.obs
                                         else f'{args.clusters} groups with >= {args.min_cells} cells',
                               'groups used': int(membership['n_groups'].iloc[0]) if len(membership) else 0}, len(geps))
        n_groups = int(membership['n_groups'].iloc[0]) if len(membership) else 0
        if n_groups < gl.membership.MIN_GROUPS:
            print(f'    WARNING: only {n_groups} groups with >= {args.min_cells} cells (the membership rule needs '
                  f'{gl.membership.MIN_GROUPS}); no gene is kept by the rule, every GEP shows its top genes by score')
        gene_lists, fallback = gl.gep_gene_lists(membership, geps)
        # the top genes after the membership rule, in the layout of top<n>_genes.csv (kept genes only, no fallback)
        filtered = gl.kept_genes_table(membership, geps)
        filtered.to_csv(csvs / 'top_genes_filtered.csv', index=False)
        gl.write_table_workbook(filtered, excel / 'top_genes_filtered.xlsx')
        kept = membership.groupby('gep')['kept'].sum()
        print(f'    {membership["n_groups"].iloc[0] if len(membership) else 0} groups; genes kept per GEP: '
              + ', '.join(f'{g}: {int(kept.get(g, 0))}' for g in geps))
        if fallback:
            print(f'    WARNING: no gene passes the membership rule for GEP {", ".join(map(str, fallback))}; '
                  'their top genes by score are shown instead')
        # the genes for the gene panels
        genes = [g for g in dict.fromkeys(g for gep in geps for g in gl.figures.panel_genes(gene_lists, f'GEP_{gep}', present=logn.var_names))
                 if g in logn.var_names]
        expr = logn[:, genes].copy()

    markers = None       # stays None if the differential expression is skipped
    with stage('differential expression by cluster'):
        # Wilcoxon rank-sum with tie correction, each cluster against all other cells, on the log-normalised data
        logn.obs[args.clusters] = logn.obs[args.clusters].astype(str).astype('category')
        sizes = logn.obs[args.clusters].value_counts()
        groups = list(sizes.index[sizes >= dge_min_cells])
        if len(groups) < 2:      # a cluster cannot be compared with the rest if it is the only one
            print(f'WARNING: {len(groups)} cluster(s) with >= {dge_min_cells} cells; differential expression skipped')
        else:
            sc.tl.rank_genes_groups(logn, groupby=args.clusters, groups=groups, method='wilcoxon', tie_correct=True, pts=True)
            dge = sc.get.rank_genes_groups_df(logn, group=None)      # group, names, scores, logfoldchanges, pvals, pvals_adj, pts, pts_rest
            dge.to_csv(csvs / 'dge_by_cluster.csv', index=False)
            print(f'    {len(groups)} clusters, {len(dge):,} rows; skipped clusters with < {dge_min_cells} cells: '
                  f'{sorted(set(sizes.index) - set(groups))}')
            with stage('marker dot plot'):
                if group_col:
                    logn.obs[group_col] = adata.obs[group_col]
                _, markers = gl.plot_marker_dotplot(logn, dge, args.clusters, group_col, figs / 'marker_dotplot', formats, args.dot_genes, args.dot_padj)

    with stage('GEP genes by age'):
        _, tables['genes'] = gl.plot_gene_heatmap(adata, expr, gep_order, gene_lists, args.age, replicate, batch, group_col,
                             figs / 'gene_heatmap_by_age', formats, args.min_cells, palettes.get(args.age))

    if replicate or batch:
        with stage('superplots'):
            dropped = gl.plot_gep_superplots(adata, expr, geps, gene_lists, args.age, replicate, batch, group_col,
                                             figs / 'superplots', formats,
                                             args.superplot_max_points, args.min_cells, args.superplot_genes)
            pd.DataFrame(dropped, columns=['cells', args.age, 'replicate', 'batch', 'n_cells']).to_csv(
                csvs / 'superplot_dropped_groups.csv', index=False)
    else:
        print('WARNING: no --replicate or --batch column; SuperPlots skipped')

    pages = gl.page_ranges(geps, args.geps_per_page)
    layouts = {'gep_megaplot': gl.MEGAPLOT, 'gep_usage_genes': gl.USAGE_GENES,
               'gep_progeny': ('progeny',), 'gep_gobp': ('gobp',), 'gep_collectri': ('collectri',)}
    for stem, columns in layouts.items():
        with stage(stem):
            for page in pages:
                gl.plot_gep_grid(adata, expr, page, columns, gene_lists, results, args.projection,
                                 figs / f'{stem}_{gl.page_label(page)}', formats, args.top_terms)

    if not args.no_elements:
        with stage('single-panel elements'):
            for gep in geps:
                for kind in figures.COLUMN_KINDS:
                    gl.plot_gep_element(adata, expr, gep, kind, gene_lists, results, args.projection,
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
                        expr=expr, logn=logn, geps=geps, use=use, membership=membership, gene_lists=gene_lists,
                        fallback=fallback, results=results, tables=tables, markers=markers,
                        palettes=palettes, projection=args.projection, summary_cols=summary_cols, clusters=args.clusters,
                        age=args.age, replicate=replicate, batch=batch, group_col=group_col, min_cells=args.min_cells,
                        max_cells=args.report_cells, top_terms_n=args.top_terms,
                        rule={'genes': args.membership_genes, 'r2': args.membership_r2, 'rho': args.membership_rho,
                              'pval': args.pval, 'groups': n_groups, 'min_groups': gl.membership.MIN_GROUPS},
                        cluster_checks=args.cluster_checks, gep_checks=args.gep_checks)
                    print(f'    {path.name}: {path.stat().st_size / 1e6:.1f} MB')
            except Exception:     # the report is an extra: the figures, tables and AnnData are already written
                traceback.print_exc()
                print('WARNING: report.html could not be written (error above); the other outputs are complete')

    print(f'Done in {time.time() - t0:.1f} s. Outputs in {out}')


if __name__ == '__main__':
    main()
