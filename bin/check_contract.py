#!/usr/bin/env python3
"""Check an AnnData against the contract of the stage that starts from it, and list every problem at once.

The contracts (what each stage needs) are in bin/core/contracts.py; column meanings in assets/columns.yaml. Writes
contract_check.txt (what was checked and found, problems, warnings); exits with code 1 if anything is missing.

  check_contract.py --adata in.h5ad --stage qc --batch plate --sample sample --species mouse
  check_contract.py --adata clusters.h5ad --stage programmes --scope mature
  check_contract.py --adata programmes.h5ad --stage communication --label-columns '{"whole data": ["cell_type"]}'
"""
import argparse
import json
import logging
import sys

import h5py

from core import contracts, species

log = logging.getLogger('check_contract')


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--adata', required=True)
    p.add_argument('--stage', required=True, choices=contracts.STAGES)
    p.add_argument('--batch', help='obs column with the processing batch')
    p.add_argument('--sample', help='obs column with the sample')
    p.add_argument('--replicate', help='obs column with the biological replicate (optional)')
    p.add_argument('--metrics', default='{}',
                   help='JSON: obs columns holding reads, transcripts and genes per nucleus; members left out keep '
                        'their defaults (mread_count, tscp_count, gene_count)')
    p.add_argument('--doublet-column', default='doublet')
    p.add_argument('--doublet-unit', help='obs column the doublets are called within (doublets); default: the batch')
    p.add_argument('--qc-clusters', default='cluster_qc')
    p.add_argument('--ambient-column', default='background_fraction')
    p.add_argument('--label-columns', default='{}',
                   help='communication: JSON {scope: [obs columns]}, the columns each scope may take its labels from')
    p.add_argument('--labels-inherited', default='[]',
                   help='communication: JSON list of the subsets that take the whole data\'s labels (none = warning)')
    p.add_argument('--scope', help='subset name; leave out for the whole data')
    p.add_argument('--subsets', default='', help='programmes: comma-separated subset names that also run')
    p.add_argument('--hvgs-given', action='store_true', help='programmes: a gene list is set (no HVG column needed)')
    p.add_argument('--settings-obs', default='{}',
                   help='clusters, programmes: JSON {role: obs column} of the columns the settings name '
                        '(subsets, dispersion groups, order, group)')
    p.add_argument('--species', help='species name (assets/species/<name>.yaml) or a species file')
    p.add_argument('--gene-symbols', help='var column with the gene names, if var_names are gene IDs')
    p.add_argument('--genes-gtf', help='GTF adding chromosome and biotype to the genes')
    p.add_argument('--rrna-max', type=float, default=3.0, help='rRNA cap (%%); 0 = no rRNA rule, no rRNA genes needed')
    p.add_argument('--log-max', type=float, default=20.0,
                   help='communication: a value above this is not log-normalised (default 20)')
    p.add_argument('--total-spread', type=float, default=0.01,
                   help='communication: largest spread (sd / mean) of the per-nucleus totals counted as equal')
    p.add_argument('--out', default='contract_check.txt')
    return p.parse_args(argv)


def parse_metrics(text: str) -> dict:
    """The metric columns from JSON: members given replace the defaults; each must be a column name."""
    given = json.loads(text)
    if not isinstance(given, dict):
        raise ValueError(f'--metrics must be a JSON object such as {{"reads": "n_reads"}} (got {text})')
    unknown = set(given) - set(contracts.METRICS)
    if unknown:
        raise ValueError(f'--metrics: unknown members {sorted(unknown)}; use {", ".join(contracts.METRICS)}')
    metrics = {**contracts.Inputs().metrics, **given}
    bad = [k for k, v in metrics.items() if not isinstance(v, str) or not v.strip()]
    if bad:
        raise ValueError(f'--metrics: {", ".join(bad)} must be an obs column name')
    return metrics


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='{asctime} {levelname} {message}', style='{')
    args = parse_args(argv)
    try:
        if not args.log_max > 0 or not 0 < args.total_spread < 1:     # written so NaN fails too
            raise ValueError('--log-max must be above 0 and --total-spread between 0 and 1')
        metrics = parse_metrics(args.metrics)
        spec = species.load(args.species) if args.species else None
    except ValueError as e:      # json.JSONDecodeError is a ValueError
        log.error(str(e))
        sys.exit(1)
    inp = contracts.Inputs(batch=args.batch, sample=args.sample, replicate=args.replicate, metrics=metrics,
                           doublet_column=args.doublet_column, doublet_unit=args.doublet_unit,
                           qc_clusters=args.qc_clusters,
                           ambient_column=args.ambient_column, scope=args.scope, species=spec,
                           subsets=[s for s in args.subsets.split(',') if s], hvgs_given=args.hvgs_given,
                           gene_symbols=args.gene_symbols, genes_gtf=args.genes_gtf, rrna_max=args.rrna_max,
                           log_max=args.log_max, total_spread=args.total_spread,
                           settings_obs=json.loads(args.settings_obs), label_options=json.loads(args.label_columns),
                           labels_inherited=json.loads(args.labels_inherited))
    with h5py.File(args.adata, 'r') as f:
        result = contracts.check(f, args.stage, inp)
    with open(args.out, 'w') as out:
        out.write('\n'.join([f'input: {args.adata}'] + result.lines()) + '\n')
    for w in result.warnings:
        log.warning(w)
    if not result.ok:
        print(f'The AnnData {args.adata} is not ready for the {args.stage} stage:', file=sys.stderr)
        for x in result.problems:
            print(f'  - {x}', file=sys.stderr)
        sys.exit(1)
    log.info(f'contract check passed: {args.adata} is ready for the {args.stage} stage')


if __name__ == '__main__':
    main()
