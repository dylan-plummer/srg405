"""Large-q checks.  python check_large.py q full|sample [NSAMPLE] [SEED]
full: all pairs (dense float32 A @ A in row blocks).  sample: NSAMPLE random vertices (at least one per fibre),
each full row of A^2 computed from neighbour lists, compared with the SRG identity against all v vertices.
SEED (optional) randomizes all free choices of the construction."""
import sys, time, random
import numpy as np
from fibre_srg import Construction, parameters, dense
from verify_srg import check_srg
QUAD = '--quadric' in sys.argv; sys.argv = [a for a in sys.argv if a != '--quadric']
q, mode = int(sys.argv[1]), sys.argv[2]
ns = int(sys.argv[3]) if len(sys.argv) > 3 else 0
seed = int(sys.argv[4]) if len(sys.argv) > 4 else None
v, k, lam, mu = parameters(q)
t0 = time.time()
part = 'quadric' if QUAD else None
C = Construction(q, None if seed is None else random.Random(seed), partition=part)
L = C.adjacency_lists()
assert all(len(x) == k for x in L)
print(f'q={q} seed={seed} quadric={QUAD}: built srg{(v, k, lam, mu)} candidate in {time.time() - t0:.0f}s', flush=True)
if mode == 'full':
    A = dense(L, v); del L
    check_srg(A, (v, k, lam, mu), block=2048)
    print(f'q={q} seed={seed} quadric={QUAD}: FULL srg{(v, k, lam, mu)} verified on all {v * (v - 1) // 2} pairs ({time.time() - t0:.0f}s)', flush=True)
else:
    rng = np.random.default_rng(0)
    n = q ** 4
    picks = [f * n + int(rng.integers(n)) for f in range(q + 2)]
    picks += [int(x) for x in rng.integers(v, size=max(0, ns - len(picks)))]
    for x in picks:
        nb = L[x]
        sym = all(x in set(L[y].tolist()) for y in nb[:50])
        row = np.bincount(np.concatenate([L[y] for y in nb]), minlength=v)
        adj = np.zeros(v, bool); adj[nb] = True
        exp = np.where(adj, lam, mu); exp[x] = k
        assert sym and np.array_equal(row, exp), f'row {x} fails'
    print(f'q={q} seed={seed} quadric={QUAD}: SAMPLE {len(picks)} full rows of A^2 verified ({len(picks)} x {v} pairs, {time.time() - t0:.0f}s)', flush=True)
