"""Delsarte (q^2-)cliques: check that no cross-fibre edge lies in a q^2-clique, so the only q^2-cliques are the
q^3 internal cosets per fibre (the graph is not geometric; fibres are recoverable from the graph).
For every cross edge xy (or a random sample of NSAMPLE), compute the clique number of the common neighbourhood;
xy lies in a q^2-clique iff that clique number is >= q^2 - 2.
python delsarte_cliques.py q [SEED|canon] [NSAMPLE] [--quadric]  |  python delsarte_cliques.py g6 FILE q"""
import sys, random
import numpy as np, igraph as ig
from fibre_srg import Construction, parameters, dense
from verify_srg import read_graph6
if sys.argv[1] == 'g6':
    A = read_graph6(sys.argv[2]); q = int(sys.argv[3]); tag = sys.argv[2].split('/')[-1]; ns = 0
else:
    q = int(sys.argv[1]); sd = sys.argv[2] if len(sys.argv) > 2 else 'canon'
    ns = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3] != '--quadric' else 0
    C = Construction(q, None if sd == 'canon' else random.Random(int(sd)), partition='quadric' if '--quadric' in sys.argv else None)
    A = dense(C.adjacency_lists(), parameters(q)[0]); tag = f'q={q} seed={sd} quadric={"--quadric" in sys.argv}'
n = q ** 4; v = len(A)
fib = np.arange(v) // n
xs, ys = np.nonzero(np.triu(A, 1))
cross = fib[xs] != fib[ys]
cx, cy = xs[cross], ys[cross]
idx = np.arange(len(cx))
if ns and ns < len(idx):
    idx = np.random.default_rng(0).choice(len(cx), ns, replace=False)
G = ig.Graph.Adjacency(A.astype(int).tolist(), mode='undirected')
best = 0
for e in idx:
    x, y = int(cx[e]), int(cy[e])
    common = np.nonzero(A[x] & A[y])[0].tolist()
    best = max(best, G.induced_subgraph(common).clique_number())
print(f'{tag}: {len(idx)} of {len(cx)} cross edges checked; max clique through a cross edge = {best + 2}; '
      f'q^2 = {q * q}; {"NO cross edge in a Delsarte clique" if best + 2 < q * q else "SOME cross edge in a q^2-clique"}', flush=True)
