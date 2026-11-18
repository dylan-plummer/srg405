"""Invariants of 405-vertex graphs: |Aut| (bliss via igraph), orbit sizes, 4-clique count, clique number,
canonical-form hash for isomorphism classes.  python invariants405.py file.g6 ...  |  --random N (rebuild N random members)"""
import sys, random, hashlib, itertools
import numpy as np, igraph as ig
sys.path.insert(0, '.')
from verify_srg import read_graph6, check_srg
from fibre_srg import Construction, parameters, dense

def inv(A, name):
    G = ig.Graph.Adjacency(A.astype(int).tolist(), mode='undirected')
    aut = G.count_automorphisms(sh='fl')
    gens = G.automorphism_group(sh='fl')
    # orbits from generators
    parent = list(range(G.vcount()))
    def f(a):
        while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for g in gens:
        for a, b in enumerate(g): parent[f(a)] = f(b)
    from collections import Counter; orbs = dict(sorted(Counter(o for o in np.bincount([f(a) for a in range(G.vcount())]).tolist() if o).items()))
    perm = G.canonical_permutation(sh='fl')
    H = G.permute_vertices(perm)
    h = hashlib.sha1(np.array(H.get_adjacency().data, dtype=np.uint8).tobytes()).hexdigest()[:16]
    cl = G.cliques(4, 4)
    om = G.clique_number()
    print(f'{name}: |Aut|={aut} orbits={orbs} 4-cliques={len(cl)} omega={om} canon={h}', flush=True)
    return h

if __name__ == '__main__':
    if sys.argv[1] == '--random':
        hs = {}
        for sd in range(int(sys.argv[2])):
            C = Construction(3, random.Random(sd)); A = dense(C.adjacency_lists(), 405); check_srg(A, parameters(3))
            hs.setdefault(inv(A, f'random seed {sd}'), []).append(sd)
        C = Construction(3); A = dense(C.adjacency_lists(), 405); hs.setdefault(inv(A, 'canonical'), []).append('canon')
        print('isomorphism classes among random members:', len(hs), {k: len(v) for k, v in hs.items()})
    else:
        for p in sys.argv[1:]:
            inv(read_graph6(p), p.split('/')[-1])
