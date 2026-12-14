"""Light shared code for every stage: settings, logging, species gene sets, AnnData contracts, subsets, tables.

Only numpy, pandas, h5py, anndata and pyyaml at import time, so every container can import it. core.excel also
needs openpyxl: import it inside the function that writes the workbook. Report code is in reports/; the rules of the
programmes stage are in programme_rules/.
"""
