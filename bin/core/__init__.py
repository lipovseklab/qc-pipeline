"""Light shared code for every stage: settings, species gene sets, AnnData contracts.

Only numpy, pandas, h5py, anndata and pyyaml: no plotting libraries, so every container can import it.
(gep_lib holds the cNMF analysis and report code and imports matplotlib, plotly and openpyxl.)
"""
