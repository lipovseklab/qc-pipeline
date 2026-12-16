"""topometry.choose(): the basis and the map."""
import numpy as np
import pandas as pd
import pytest

import topometry


def scores(rows: dict) -> pd.DataFrame:
    """rows: representation -> (PF1, PJS, SP)."""
    return pd.DataFrame([[r, *v] for r, v in rows.items()], columns=['representation', 'PF1', 'PJS', 'SP'])


# made-up scores: ms_spectral_scaffold has the best basis scores (and the best SP), but TopoMAP is so much better
# than msTopoMAP that the spectral_scaffold pair wins (spectral (0.45 + 0.30) / 2 = 0.375; ms (0.50 + 0.22) / 2 = 0.36)
RUN = scores({'spectral_scaffold': (0.30, 0.35, 0.70), 'ms_spectral_scaffold': (0.30, 0.35, 0.85),
              'pca': (0.20, 0.25, 0.60), 'TopoMAP': (0.20, 0.20, 0.50), 'TopoPaCMAP': (0.15, 0.15, 0.30),
              'msTopoMAP': (0.15, 0.15, 0.36), 'msTopoPaCMAP': (0.10, 0.10, 0.40),
              'UMAP_on_PCA': (0.10, 0.10, 0.40)})


def test_auto_takes_the_best_basis_and_map_pair_not_the_best_basis():
    assert topometry.choose(RUN, 'auto') == ('spectral_scaffold', 'TopoMAP')


def test_a_given_basis_keeps_its_own_best_map():
    assert topometry.choose(RUN, 'ms_spectral_scaffold') == ('ms_spectral_scaffold', 'msTopoMAP')
    assert topometry.choose(RUN, 'pca') == ('pca', 'UMAP_on_PCA')


def test_a_map_is_paired_only_with_its_own_basis():
    # the best map (msTopoMAP) belongs to the worst TopOMetry basis; pca has the best basis score but a poor map
    ev = scores({'spectral_scaffold': (0.3, 0.3, 0.3), 'ms_spectral_scaffold': (0.2, 0.2, 0.2), 'pca': (0.5, 0.5, 0.5),
                 'TopoMAP': (0.1, 0.1, 0.1), 'msTopoMAP': (0.4, 0.4, 0.4), 'UMAP_on_PCA': (0.05, 0.05, 0.05)})
    # pairs: spectral (0.3 + 0.1) / 2 = 0.2; ms (0.2 + 0.4) / 2 = 0.3; pca (0.5 + 0.05) / 2 = 0.275
    assert topometry.choose(ev, 'auto') == ('ms_spectral_scaffold', 'msTopoMAP')


def test_maps_that_were_not_made_are_skipped():
    ev = scores({'spectral_scaffold': (0.3, 0.3, 0.3), 'ms_spectral_scaffold': (0.2, 0.2, 0.2), 'pca': (0.1, 0.1, 0.1),
                 'msTopoPaCMAP': (0.2, 0.2, 0.2), 'UMAP_on_PCA': (0.1, 0.1, 0.1)})       # no TopoMAP or TopoPaCMAP
    assert topometry.choose(ev, 'auto') == ('ms_spectral_scaffold', 'msTopoPaCMAP')


def test_a_pair_with_no_score_never_wins():
    ev = scores({'spectral_scaffold': (0.3, 0.3, 0.3), 'ms_spectral_scaffold': (0.9, 0.9, 0.9),
                 'TopoMAP': (0.1, 0.1, 0.1), 'msTopoMAP': (np.nan, np.nan, np.nan)})
    assert topometry.choose(ev, 'auto') == ('spectral_scaffold', 'TopoMAP')


def test_a_given_basis_without_scores_takes_its_best_map_and_none_at_all_stops():
    ev = scores({'TopoMAP': (0.1, 0.1, 0.1), 'TopoPaCMAP': (0.2, 0.2, 0.2), 'pca': (0.5, 0.5, 0.5)})
    assert topometry.choose(ev, 'spectral_scaffold') == ('spectral_scaffold', 'TopoPaCMAP')
    with pytest.raises(SystemExit, match='basis ms_spectral_scaffold: no basis and map with scores'):
        topometry.choose(ev, 'ms_spectral_scaffold')
