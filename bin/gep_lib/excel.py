"""Write results as Excel workbooks that are easy to browse: an info sheet, then one sheet per GEP or cluster."""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List

import pandas as pd
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

HEADER_FILL = PatternFill('solid', start_color='EEDEFF')   # UCL pale purple


def _as_text(ws) -> None:
    """Keep every text cell as text: openpyxl stores a string starting with '=' as a formula, so a gene or gene set
    name such as '=X' would be evaluated by Excel. Such cells are written as plain strings instead."""
    for row in ws.iter_rows():
        for cell in row:
            if isinstance(cell.value, str) and cell.data_type == 'f':
                cell.data_type = 's'


def _format_sheet(ws, number_formats: Dict[str, str] | None = None) -> None:
    """Text kept as text, bold header, frozen top row, sensible column widths and number formats."""
    _as_text(ws)
    ws.freeze_panes = 'A2'
    header = [c.value for c in ws[1]]
    for col_idx, name in enumerate(header, start=1):
        if name is None:                      # the empty column between side-by-side tables
            continue
        cell = ws.cell(row=1, column=col_idx)
        cell.font = Font(bold=True)
        cell.fill = HEADER_FILL
        values = [len(str(c.value)) for c in ws[get_column_letter(col_idx)][1:200] if c.value is not None]
        width = max([len(str(name))] + values)
        ws.column_dimensions[get_column_letter(col_idx)].width = min(width + 2, 80)
        fmt = (number_formats or {}).get(name)
        if fmt:
            for row in ws.iter_rows(min_row=2, min_col=col_idx, max_col=col_idx):
                row[0].number_format = fmt


NUMBER_FORMATS = {'score': '0.000', 'pval': '0.00E+00', 'padj': '0.00E+00', 'r2': '0.000', 'spearman': '0.000',
                  'logFC': '0.000', 'logCPM': '0.00', 'p': '0.00E+00', 'FDR': '0.00E+00', 'p_treat': '0.00E+00',
                  'FDR_treat': '0.00E+00', 'pct_in': '0.000', 'pct_out': '0.000'}


def write_sheets(path: str | Path, sheets: Dict[str, List[pd.DataFrame]], info: Dict[str, object]) -> None:
    """An `info` sheet (setting, value), then one sheet per entry of `sheets`, its tables side by side with one empty
    column between them. Sheet names are cut to Excel's 31 characters."""
    with pd.ExcelWriter(path, engine='openpyxl') as writer:
        pd.DataFrame({'setting': list(info.keys()), 'value': [str(v) for v in info.values()]}).to_excel(
            writer, sheet_name='info', index=False)
        for name, tables in sheets.items():
            col = 0
            for table in tables:
                table.to_excel(writer, sheet_name=name[:31], index=False, startcol=col)
                col += table.shape[1] + 1
        for ws in writer.book.worksheets:
            _format_sheet(ws, NUMBER_FORMATS)
