"""Count isomorphism classes among random members of the q=3 family (all free choices random).
python prolific405.py N  ->  one JSON line per member; canonical hash = sha1 of bliss-canonical adjacency matrix."""
import sys, random, hashlib, json
import numpy as np, igraph as ig
from fibre_srg import Construction, parameters, dense
from verify_srg import check_srg
N = int(sys.argv[1])
def canon(A):
    G = ig.Graph.Adjacency(A.astype(int).tolist(), mode='undirected')
    H = G.permute_vertices(G.canonical_permutation(sh='fl'))
    return hashlib.sha1(np.array(H.get_adjacency().data, dtype=np.uint8).tobytes()).hexdigest()[:20], G.count_automorphisms(sh='fl')
# self-test: hash invariant under a random relabelling
A = dense(Construction(3, random.Random(0)).adjacency_lists(), 405); p = np.random.default_rng(1).permutation(405)
assert canon(A)[0] == canon(A[np.ix_(p, p)])[0]
seen = {}
for sd in range(N):
    A = dense(Construction(3, random.Random(sd)).adjacency_lists(), 405); check_srg(A, parameters(3))
    h, aut = canon(A); seen.setdefault(h, sd)
    print(json.dumps(dict(seed=sd, canon=h, aut=aut, new=seen[h] == sd, classes=len(seen))), flush=True)
