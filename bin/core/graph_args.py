"""TopOMetry graph settings on the command line, shared by bin/topometry.py (the full fit) and bin/clusters.py split
(each half A). Kept here, away from topometry.py, so that clusters.py does not load scanpy for every command."""
from __future__ import annotations


def add_graph_args(p):
    """The TopOMetry graph settings: the same names and defaults for the full fit and the half-A fits."""
    p.add_argument('--n-neighbors', type=int, default=30)
    p.add_argument('--id-method', choices=('fsa', 'mle'), default='fsa')
    p.add_argument('--id-ks', type=int, default=50)
    p.add_argument('--id-quantile', type=float, default=0.99)
    p.add_argument('--id-min-components', type=int, default=128)
    p.add_argument('--id-max-components', type=int, default=1024)
    p.add_argument('--pca-comps', type=int, default=100)
    p.add_argument('--pca-npcs', type=int, default=40)

