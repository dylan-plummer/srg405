"""Isomorphism classes of the graphs of Construction 3.1 WITH OFFSETS for q = 2 (srg(64,18,2,6)); Remark 5.7 of the paper.

python classes_q2.py WORKERS        (run in the directory holding pairs_q2.npz from `count405.py pairs`)

The labelled graphs: an assignment (3!^4) and, for each of the 6 pairs, one of the 8 bipartite graphs of its pencil pair.
A translation u -> u + w of one fibre y maps graphs with offsets to graphs with offsets, and acts on the pair (0, y)
through the columns only; so it suffices to take, for the three pairs (0, y), one bipartite graph per orbit of
translations of the columns, and all 8 for the other three pairs. Canonical forms: bliss through igraph
(permute_vertices(canonical_permutation)), self-tested under random relabelling.
Cross-check: 3000 random members from fibre_srg.Construction(offsets=True) (independent generator) must fall into the
classes found, and 3000 members of Construction 3.1 itself are located among them.
"""
import sys, itertools, hashlib, random, time, numpy as np, igraph as ig
from multiprocessing import Pool
from fibre_srg import Construction, dense

q = 2; m = q + 2; n = q ** 4
U = np.array(list(itertools.product(range(q), repeat=4)))
IDX = {tuple(u): i for i, u in enumerate(U)}
TRANS = np.array([[IDX[tuple((u + w) % q)] for u in U] for w in U])
Z = np.load('pairs_q2.npz')
BAR = {(int(P), int(Pp)): np.unpackbits(Z[f'bar_{P}_{Pp}'], axis=1)[:, :n * n].reshape(-1, n, n).astype(bool)
       for P, Pp in Z['keys']}
EDGES = {k: [np.argwhere(b) for b in v] for k, v in BAR.items()}
C0 = Construction(q, None, partition='quadric')
INT = np.concatenate([np.argwhere(np.triu(dense(C0.adjacency_lists(), m * n)[:n, :n])) + x * n for x in range(m)])
PAIRS = list(itertools.combinations(range(m), 2))
ASSIGN = list(itertools.product(itertools.permutations(range(q + 1)), repeat=m))   # fibre x: pencil of each other fibre


def col_reps(mats):
    key = {np.packbits(b).tobytes(): i for i, b in enumerate(mats)}; seen, reps = set(), []
    for i, b in enumerate(mats):
        if i in seen: continue
        reps.append(i); seen |= {key[np.packbits(b[:, TRANS[w]]).tobytes()] for w in range(n)}
    return reps
for k, v in BAR.items():                       # the tables with offsets are closed under translations of either end
    keys = {np.packbits(x).tobytes() for x in v}
    assert all(np.packbits(x[TRANS[w]][:, TRANS[w2]]).tobytes() in keys for x in v for w in range(n) for w2 in range(n))
REPS = {k: col_reps(v) for k, v in BAR.items()}


def canon_edges(edges, nv=m * n):
    g = ig.Graph(n=nv, edges=[tuple(e) for e in edges.tolist()])
    e = np.array(g.permute_vertices(g.canonical_permutation(sh='fl')).get_edgelist())
    e = np.sort(e, axis=1); e = e[np.lexsort((e[:, 1], e[:, 0]))]
    return hashlib.blake2b(e.astype(np.uint16).tobytes(), digest_size=10).hexdigest()


def pencil(asg, x, y):
    return asg[x][[z for z in range(m) if z != x].index(y)]


def config_edges(ai, ch):
    asg = ASSIGN[ai]
    return np.concatenate([INT] + [EDGES[(pencil(asg, i, j), pencil(asg, j, i))][c] + (i * n, j * n)
                                   for (i, j), c in zip(PAIRS, ch)])


def work(ai):
    asg = ASSIGN[ai]; out = {}
    keys = [(pencil(asg, i, j), pencil(asg, j, i)) for i, j in PAIRS]
    choices = [REPS[k] if i == 0 else range(len(EDGES[k])) for (i, j), k in zip(PAIRS, keys)]
    for ch in itertools.product(*choices):
        h = canon_edges(config_edges(ai, ch))
        if h not in out: out[h] = [0, (ai, ch)]
        out[h][0] += 1
    return out


def adj_edges(A):
    return np.argwhere(np.triu(A))


if __name__ == '__main__':
    t0 = time.time()
    def log(s): print(f'{s} [{time.time() - t0:.0f}s]', flush=True)
    e0 = config_edges(0, (0,) * 6)
    assert all(canon_edges(e0) == canon_edges(np.random.default_rng(s).permutation(m * n)[e0]) for s in range(10))
    log(f'canonical form self-test passed; orbit representatives for the pairs (0,y): {sorted({len(v) for v in REPS.values()})} '
        f'of {sorted({len(v) for v in BAR.values()})}; {len(ASSIGN)} assignments')
    tot = {}
    with Pool(int(sys.argv[1])) as P:
        for k, out in enumerate(P.imap_unordered(work, range(len(ASSIGN)), chunksize=4)):
            for h, (c, rep) in out.items():
                tot.setdefault(h, [0, rep])[0] += c
    log(f'{sum(c for c, _ in tot.values())} normalised labelled graphs: {len(tot)} isomorphism classes')
    for h, (c, (ai, ch)) in sorted(tot.items(), key=lambda kv: -kv[1][0]):
        G = ig.Graph(n=m * n, edges=config_edges(ai, ch).tolist())
        A = np.array(G.get_adjacency().data); A2 = A @ A; off = ~np.eye(m * n, dtype=bool)
        srg = (set(A.sum(1).tolist()), set(A2[(A == 1) & off].tolist()), set(A2[(A == 0) & off].tolist()))
        cl = G.cliques(4, 4); cross = sum(1 for c_ in cl if len({v // n for v in c_}) > 1)
        cnt = {}
        for c_ in cl:
            for e in itertools.combinations(sorted(c_), 2): cnt[e] = cnt.get(e, 0) + 1
        geo = len(cl) == m * n * 6 // 4 and len(cnt) == len(G.get_edgelist()) and set(cnt.values()) == {1}
        log(f'class {h}: {c} normalised members; srg {srg}; |Aut| {G.count_automorphisms(sh="fl")}; 4-cliques {len(cl)}, '
            f'meeting two or more fibres {cross}; collinearity graph of a GQ(3,5): {geo}')
    rng = random.Random(5)
    for offs in (True, False):
        hit = {}
        for t in range(3000):
            A = dense(Construction(q, random.Random(rng.randrange(10 ** 9)), partition='quadric', offsets=offs).adjacency_lists(), m * n)
            h = canon_edges(adj_edges(A)); hit[h] = hit.get(h, 0) + 1
        log(f'3000 random members ({"with offsets" if offs else "Construction 3.1"}, fibre_srg.py): all in the classes '
            f'found: {set(hit) <= set(tot)}; classes met {len(hit)}: {sorted(hit.values(), reverse=True)}')
