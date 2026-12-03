"""Helpers for downstream analysis of cNMF gene expression programmes (GEPs).

Used by bin/gep_analysis.py (the command line / Nextflow step) and by notebooks/gep_analysis_template.ipynb.
In a notebook: `sys.path.insert(0, 'bin')` then `from gep_lib import ...`. The rules behind the summaries are described
in docs/conventions.md.
"""
from . import membership
from .blocks import celltype_column, cluster_blocks
from .enrich import enriched, load_collectri, load_gobp, load_progeny, run_ulm
from .excel import write_gep_workbook, write_table_workbook
from .figures import (MEGAPLOT, MIN_CELLS, USAGE_GENES, group_palettes, mean_usage, page_label, page_ranges,
                      plot_gep_element, plot_gep_grid, gep_use, plot_gene_heatmap, plot_gep_superplots, plot_marker_dotplot,
                      plot_projection_summary, plot_usage_by_age, plot_usage_by_cluster, plot_usage_by_cluster_and_age)
from .io import add_cluster_labels, gep_columns, gep_number, load_gep_results, merge_gep_results, top_genes
from .membership import gep_gene_lists, gep_membership, kept_genes_table
from .panels import colour_limit
from .record import write_call_record
from .report import write_report
from .style import expression_cmap, set_publication_style, ucl_palette, usage_cmap

__all__ = [
    'load_gep_results', 'merge_gep_results', 'top_genes', 'gep_columns', 'gep_number',
    'gep_membership', 'gep_gene_lists', 'kept_genes_table', 'membership',
    'load_progeny', 'load_gobp', 'load_collectri', 'run_ulm', 'enriched',
    'write_gep_workbook', 'write_table_workbook', 'write_call_record', 'write_report',
    'set_publication_style', 'ucl_palette', 'usage_cmap', 'colour_limit',
    'group_palettes', 'mean_usage', 'plot_usage_by_cluster', 'plot_usage_by_age', 'plot_usage_by_cluster_and_age',
    'plot_projection_summary', 'plot_gep_grid', 'plot_gep_element', 'page_ranges', 'page_label',
    'MEGAPLOT', 'USAGE_GENES', 'MIN_CELLS',
    'celltype_column', 'cluster_blocks', 'plot_marker_dotplot', 'plot_gep_superplots', 'plot_gene_heatmap', 'gep_use', 'expression_cmap',
]
