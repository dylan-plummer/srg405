"""Checks behind Section 5 of the paper (Lemmas 5.1, 5.2, Proposition 5.5, Theorem 5.6) and Remark 4.3 (offsets).

python count405.py STAGE [STAGE ...]     stages: srg pairs local net aut members bound       (prime q only)

  srg      members WITH OFFSETS (t_{y,a}(v) = t_{x,a}(u) + tau_a) are SRGs: q=2,3 (20 seeds each), q=4 (2), q=5 (1),
           all pairs
  pairs    q=3 (and q=2): for each ordered pair of pencils (P at the lower end, P' at the upper end), the distinct
           bipartite graphs given by ALL choices of Construction 3.1 for one pair (B) and with offsets (Bbar);
           sizes, B in Bbar, and no bipartite graph occurs for two different pencil pairs.  Saves pairs_q{q}.npz
  local    q=3, every bipartite graph of Bbar, both sides: the common neighbours of an internal edge in the other fibre
           span no internal edge and number <= q(q-2); a vertex has <= q-1 neighbours on each internal line (Lemma 5.2, steps (i) and (ii))
  net      cliques of the fibre graph that do not lie in a line have <= q vertices (Lemma 5.1): q=3 (both partitions),
           q=5 (quadric), exhaustive through vertex 0 (the graph is a Cayley graph)
  aut      |Aut| of the fibre graph for q=3 (bliss)
  members  q=3 members with offsets: largest clique through every cross edge, number of 9-cliques
  bound    the lower bounds of Theorem 5.6 in exact arithmetic
"""
import sys, itertools, random, time, math
from fractions import Fraction as Fr
import numpy as np
import igraph as ig
from fibre_srg import GF, Construction, standard_partition, quadric_partition, parameters, dense
from verify_srg import check_srg

t0 = time.time()
def log(s): print(f'{s} [{time.time() - t0:.0f}s]', flush=True)


def vectors(q):
    return np.array(list(itertools.product(range(q), repeat=4)))


def fibre_graph(q, singles):
    U = vectors(q); ev = lambda f: (U @ np.array(f)) % q
    N = np.zeros((q ** 4, q ** 4), bool)
    lines = []
    for a, b in singles:
        key = ev(a) * q + ev(b)
        N |= key[:, None] == key[None, :]
        for kv in range(q * q): lines.append(key == kv)
    np.fill_diagonal(N, False)
    return N, np.array(lines)


# ---------------------------------------------------------------------------------------------------------------
def stage_srg():
    for q, seeds in ((2, range(20)), (3, range(20)), (4, range(2)), (5, range(1))):
        for sd in seeds:
            part = None if q % 2 else 'quadric'
            A = dense(Construction(q, random.Random(1000 + sd), partition=part, offsets=True).adjacency_lists(), parameters(q)[0])
            check_srg(A, parameters(q), block=2048)
        log(f'srg: q={q} ({"explicit" if q % 2 else "quadric"} partition): {len(seeds)} members with offsets (seeds 1000+) verified on all pairs: srg{parameters(q)}')


def pair_tables(q):
    """All choices of Construction 3.1 for one pair x<y, with and without offsets."""
    F = GF(q); assert F.e == 1
    singles, pencils = standard_partition(F) if q % 2 else quadric_partition(F)
    U = vectors(q); ev = lambda f: (U @ np.array(f)) % q
    nz = range(1, q)
    def ends(P):
        centre, arms = pencils[P]; out = []
        for sig in nz:                                            # s_z = sig * centre
            s = ev(centre) * sig % q
            # for each label (in a fixed order of L) a line of the pencil (bijection) and a form t on it outside <s>
            for lines in itertools.permutations(arms):
                for ts in itertools.product([(mu, nu) for mu in nz for nu in range(q)], repeat=q - 1):
                    out.append((s, [(ev(X) * mu + ev(centre) * nu) % q for X, (mu, nu) in zip(lines, ts)]))
        return out
    B, Bb = {}, {}
    for P in range(q + 1):
        for Pp in range(q + 1):
            EX, EY = ends(P), ends(Pp); plain, bar = {}, {}
            for c in range(q):
                L = [a for a in range(q) if a != c]
                for sx, tx in EX:
                    for sy, ty in EY:
                        S = [((sy[None, :] - sx[:, None]) % q) == a for a in L]
                        D = [(ty[i][None, :] - tx[i][:, None]) % q for i in range(q - 1)]
                        for taus in itertools.product(range(q), repeat=q - 1):
                            G = np.zeros((q ** 4, q ** 4), bool)
                            for i in range(q - 1): G |= S[i] & (D[i] == taus[i])
                            kb = np.packbits(G).tobytes()
                            bar[kb] = 1
                            if not any(taus): plain[kb] = 1
            B[(P, Pp)], Bb[(P, Pp)] = plain, bar
            log(f'pairs q={q}: pencils ({P},{Pp}): {len(EX)} x {len(EY)} end choices, {q} values of c; '
                f'distinct graphs {len(plain)} (Construction 3.1), {len(bar)} (with offsets); B in Bbar {set(plain) <= set(bar)}')
    return B, Bb


def stage_pairs():
    for q in (2, 3):
        B, Bb = pair_tables(q)
        kb = [k for v in Bb.values() for k in v]
        sizes = sorted({len(v) for v in B.values()}), sorted({len(v) for v in Bb.values()})
        log(f'pairs q={q}: sizes {sizes[0]} / {sizes[1]} for all {len(B)} pencil pairs; a bipartite graph determines its '
            f'pencil pair: {len(kb) == len(set(kb))}')
        keys = sorted(Bb); n = q ** 4
        np.savez_compressed(f'pairs_q{q}.npz', keys=np.array(keys),
                            **{f'bar_{P}_{Pp}': np.frombuffer(b''.join(Bb[(P, Pp)]), np.uint8).reshape(len(Bb[(P, Pp)]), -1)
                               for P, Pp in keys},
                            **{f'plain_{P}_{Pp}': np.frombuffer(b''.join(B[(P, Pp)]), np.uint8).reshape(len(B[(P, Pp)]), -1)
                               for P, Pp in keys})


def stage_local():
    q = 3; n = q ** 4; F = GF(q)
    N, lines = fibre_graph(q, standard_partition(F)[0])
    E = np.argwhere(np.triu(N)); Nf = N.astype(np.float32); Lf = lines.astype(np.float32)
    Z = np.load(f'pairs_q{q}.npz'); worst = [0, 0, 0]; total = 0
    for P, Pp in Z['keys']:
        packed = Z[f'bar_{P}_{Pp}']
        for st in range(0, len(packed), 256):
            Bs = np.unpackbits(packed[st:st + 256], axis=1)[:, :n * n].reshape(-1, n, n).astype(np.float32)
            for M in (Bs, Bs.transpose(0, 2, 1)):            # u in x (rows) and u in y (columns)
                C = M[:, E[:, 0], :] * M[:, E[:, 1], :]       # common neighbours of internal edges, in the other fibre
                worst[0] = max(worst[0], int(C.sum(2).max()))
                worst[1] = max(worst[1], int(((C @ Nf) * C).sum(2).max()))   # internal edges among them (x2)
                worst[2] = max(worst[2], int((Lf @ M).max()))                 # neighbours of a vertex on an internal line
            total += len(Bs)
    log(f'local q=3: {total} bipartite graphs with offsets, both sides: common neighbours of an internal edge in the other '
        f'fibre <= {worst[0]} (bound q(q-2) = 3), internal edges among them {worst[1] // 2}; neighbours of a vertex on an '
        f'internal line <= {worst[2]} (bound q-1 = 2)')


def stage_net():
    for q, part in ((3, 'explicit'), (3, 'quadric'), (5, 'quadric')):
        F = GF(q); singles = (standard_partition(F) if part == 'explicit' else quadric_partition(F))[0]
        N, lines = fibre_graph(q, singles)
        nb = np.nonzero(N[0])[0]
        G = ig.Graph.Adjacency(N[np.ix_(nb, nb)].astype(int).tolist(), mode='undirected')
        best = 0; nmax = 0
        for C in G.maximal_cliques():
            pts = [0] + [int(nb[i]) for i in C]
            inline = lines[:, pts].all(axis=1).any()
            if not inline: best = max(best, len(pts))
            nmax += 1
        log(f'net q={q} ({part} partition): {nmax} maximal cliques through 0; largest clique not in a line: {best} (bound q = {q})')


def stage_aut():
    for part in ('explicit', 'quadric'):
        F = GF(3); singles = (standard_partition(F) if part == 'explicit' else quadric_partition(F))[0]
        N, _ = fibre_graph(3, singles)
        G = ig.Graph.Adjacency(N.astype(int).tolist(), mode='undirected')
        a = G.count_automorphisms(sh='fl')
        # the linear maps permuting the three subspaces l^perp: g is fixed by bases of K_i, K_j (the images of K_0, K_1,
        # with V = K_0 + K_1), and must map K_2 onto the remaining K_k.  Affine maps of this kind are automorphisms, so if
        # 81 * (their number) equals |Aut|, then Aut(fibre graph) is this affine group.
        U = vectors(3)
        Ks = [U[np.all(np.stack([(U @ np.array(f)) % 3 == 0 for f in l]), axis=0)] for l in singles]
        def bases(K): return [(K[i], K[j]) for i in range(9) for j in range(9) if np.linalg.matrix_rank(np.array([K[i], K[j]]) % 3) == 2
                              and not any(np.all((c * K[i] - K[j]) % 3 == 0) for c in range(3))]
        b0, b1 = bases(Ks[0])[0], bases(Ks[1])[0]
        Bm = np.array([*b0, *b1]).T % 3
        # solve over F_3 by Gaussian elimination
        def inv_mod3(M):
            M = np.concatenate([M % 3, np.eye(4, dtype=int)], axis=1)
            for c in range(4):
                r = next(r for r in range(c, 4) if M[r, c]); M[[c, r]] = M[[r, c]]
                M[c] = M[c] * (1 if M[c, c] == 1 else 2) % 3
                for r2 in range(4):
                    if r2 != c and M[r2, c]: M[r2] = (M[r2] - M[r2, c] * M[c]) % 3
            return M[:, 4:]
        Bi = inv_mod3(Bm)
        K2 = {tuple(x) for x in Ks[2]}; Kset = [{tuple(x) for x in K} for K in Ks]
        count = 0
        for i, j in itertools.permutations(range(3), 2):
            k = 3 - i - j
            for c0 in bases(Ks[i]):
                for c1 in bases(Ks[j]):
                    g = (np.array([*c0, *c1]).T @ Bi) % 3
                    if {tuple(x) for x in (Ks[2] @ g.T) % 3} == Kset[k]: count += 1
        log(f'aut q=3 ({part} partition): |Aut(fibre graph)| = {a} (bliss); linear maps permuting the three subspaces: '
            f'{count}; 81 * {count} = {81 * count}; Aut = affine group: {81 * count == a}')


def stage_members():
    q = 3; v = parameters(q)[0]; n = q ** 4
    for sd in range(5):
        A = dense(Construction(q, random.Random(2000 + sd), offsets=True).adjacency_lists(), v)
        G = ig.Graph.Adjacency(A.astype(int).tolist(), mode='undirected'); fib = np.arange(v) // n
        best = 0
        for u, w in G.get_edgelist():
            if fib[u] == fib[w]: continue
            cn = np.nonzero(A[u] & A[w])[0]
            if len(cn): best = max(best, 2 + G.induced_subgraph(cn.tolist()).clique_number())
        n9 = len(G.cliques(9, 9))
        log(f'members q=3 seed {2000 + sd} (offsets): largest clique through a cross edge {best} (Lemma 5.2: <= q^2-2 = 7); '
            f'9-cliques {n9} (internal lines: {(q + 2) * q ** 3})')


def stage_bound():
    q = 3; m = q + 2; aut = 81 * 48 * 6; gamma = math.factorial(m) * aut ** m
    for name, b in (('Construction 3.1', 4320), ('with offsets', 7776)):
        labelled = math.factorial(q + 1) ** m * b ** math.comb(m, 2)
        r = Fr(labelled, gamma)
        log(f'bound {name}: labelled graphs {math.factorial(q + 1)}^{m} * {b}^{math.comb(m, 2)} = {labelled:.6e}; '
            f'|Gamma| = {m}! * {aut}^{m} = {gamma:.6e}; classes >= {r} = {float(r):.6e}; ceiling {math.ceil(r)}')


if __name__ == '__main__':
    for st in sys.argv[1:]:
        globals()['stage_' + st]()
