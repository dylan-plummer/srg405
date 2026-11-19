"""Strongly regular graphs from a line-and-pencil partition of PG(3,q).

Written independently of the original search code, from the mathematical description only.

Input: a partition of the points of PG(3,q) (= one-dimensional spaces of linear forms on V = F_q^4) into
  * q lines  (the "single lines"), and
  * q+1 pencils, each consisting of q-1 lines through a common point (the pencil centre).
Graph: q+2 fibres, each a copy of V.
  * inside a fibre, u ~ u' iff u - u' is annihilated by one of the single lines;
  * fibre i assigns its q+1 other fibres bijectively to the q+1 pencils;
  * for i < j with assigned pencils P (at i) and P' (at j): centre forms s_i, s_j; the q-1 lines of each pencil are
    labelled by L = F_q minus {c0}; t_{i,a} is a form on line a of P independent of s_i (same at j).
    u in fibre i ~ v in fibre j iff  s_j(v) - s_i(u) = a  and  t_{j,a}(v) = t_{i,a}(u)  for some a in L.
Claim: srg((q+2)q^4, (q^2-1)(q^2+q), q(q^2-3), q(q^2-1)) for every choice of assignment, labels, c0 and forms,
and also with offsets (offsets=True): t_{j,a}(v) = t_{i,a}(u) + tau_a with arbitrary tau_a in F_q.

Fields: F_p and F_{p^e} via an irreducible polynomial (elements are ints 0..q-1 in base p).
"""
import itertools, random
import numpy as np


class GF:
    def __init__(self, q):
        p = next(d for d in range(2, q + 1) if q % d == 0)
        e = 0; x = q
        while x > 1:
            assert x % p == 0, 'q must be a prime power'
            x //= p; e += 1
        self.q, self.p, self.e = q, p, e
        if e == 1:
            self.add = np.add.outer(np.arange(q), np.arange(q)) % q
            self.mul = np.multiply.outer(np.arange(q), np.arange(q)) % q
        else:
            def digits(a): return [(a // p ** k) % p for k in range(e)]
            def num(d): return sum(c * p ** k for k, c in enumerate(d))
            # monic irreducible of degree e: no roots is enough for e <= 3
            assert e <= 3
            for tail in itertools.product(range(p), repeat=e):
                poly = list(tail) + [1]
                if all(sum(c * pow(r, k, p) for k, c in enumerate(poly)) % p for r in range(p)):
                    break
            def pmul(a, b):
                prod = [0] * (2 * e - 1)
                for i, x in enumerate(digits(a)):
                    for j, y in enumerate(digits(b)):
                        prod[i + j] = (prod[i + j] + x * y) % p
                for k in range(2 * e - 2, e - 1, -1):
                    c = prod[k]
                    if c:
                        for m in range(e + 1):
                            prod[k - e + m] = (prod[k - e + m] - c * poly[m]) % p
                return num(prod[:e])
            self.add = np.array([[num([(x + y) % p for x, y in zip(digits(a), digits(b))]) for b in range(q)] for a in range(q)])
            self.mul = np.array([[pmul(a, b) for b in range(q)] for a in range(q)])
        self.neg = np.array([int(np.where(self.add[a] == 0)[0][0]) for a in range(q)])
        self.inv = np.array([0] + [int(np.where(self.mul[a] == 1)[0][0]) for a in range(1, q)])
        assert all(sorted(self.mul[a]) == list(range(q)) for a in range(1, q)), 'not a field'

    def sub(self, a, b): return self.add[a, self.neg[b]]

    def vec_add(self, x, y): return tuple(int(self.add[a, b]) for a, b in zip(x, y))
    def vec_scale(self, c, x): return tuple(int(self.mul[c, a]) for a in x)

    def normalize(self, x):
        lead = next(a for a in x if a)
        return self.vec_scale(int(self.inv[lead]), x)

    def span_points(self, a, b):
        """normalized projective points of the line spanned by forms a, b"""
        pts = {self.normalize(a)}
        for c in range(self.q):
            pts.add(self.normalize(self.vec_add(self.vec_scale(c, a), b)))
        return pts


def standard_partition(F):
    """The explicit partition for odd q (README of the construction):
    single lines L_t = <(1,0,t,-t^2/2), (0,1,-1,t)>;  pencil P_c with centre (0,1,1,-c) and lines through (1,0,c,b),
    b != -c^2/2;  pencil P_inf with centre (0,0,0,1) and lines through (0,1,a,0), a != +-1, and (0,0,1,0)."""
    q = F.q
    assert F.p != 2
    half = int(F.inv[2 % F.p])                         # 2 is the element 2 of the prime field
    two = 2 % F.p
    singles = []
    for t in range(q):
        tt = int(F.mul[F.mul[t, t], half])
        singles.append(((1, 0, t, int(F.neg[tt])), (0, 1, int(F.neg[1]), t)))
    pencils = []
    for c in range(q):
        centre = (0, 1, 1, int(F.neg[c]))
        bad = int(F.neg[F.mul[F.mul[c, c], half]])
        pencils.append((centre, [(1, 0, c, b) for b in range(q) if b != bad]))
    centre = (0, 0, 0, 1)
    pencils.append((centre, [(0, 0, 1, 0)] + [(0, 1, a, 0) for a in range(q) if a not in (1, int(F.neg[1]))]))
    return singles, pencils


def check_partition(F, singles, pencils):
    q = F.q
    seen = []
    for a, b in singles:
        seen += list(F.span_points(a, b))
    for centre, arms in pencils:
        assert len(arms) == q - 1
        pts = set()
        for arm in arms:
            line = F.span_points(centre, arm)
            assert not (pts & line) - {F.normalize(centre)}, 'pencil lines must meet only at the centre'
            pts |= line
        seen += list(pts)
    assert len(seen) == len(set(seen)) == (q + 1) * (q * q + 1), 'not a partition of PG(3,q)'
    assert len(singles) == q and len(pencils) == q + 1


def parameters(q):
    return (q + 2) * q ** 4, (q * q - 1) * (q * q + q), q * (q * q - 3), q * (q * q - 1)


class Construction:
    """Builds neighbour lists.  rng=None gives the canonical choices; otherwise all free choices are random."""

    def __init__(self, q, rng=None, partition=None, offsets=False):
        if partition == "quadric":
            partition = quadric_partition(GF(q))
        F = self.F = GF(q)
        self.q = q
        singles, pencils = partition if partition is not None else standard_partition(F)
        check_partition(F, singles, pencils)
        self.n = q ** 4
        U = np.array(list(itertools.product(range(q), repeat=4)), dtype=np.int64)   # vertex index = base-q digits
        self.U = U
        def ev(form):
            acc = np.zeros(len(U), dtype=np.int64)
            for k in range(4):
                acc = F.add[acc, F.mul[U[:, k], form[k]]]
            return acc
        self.ev = ev
        # internal: key of u for single line (a,b) is (a(u), b(u)); u ~ u' iff equal key for some single line
        self.internal_keys = [ev(a) * q + ev(b) for a, b in singles]
        m = q + 2
        nz = list(range(1, q))
        if rng is None:
            assign = [[j for j in range(m) if j != i] for i in range(m)]      # assign[i][k] = fibre using pencil k
        else:
            assign = []
            for i in range(m):
                others = [j for j in range(m) if j != i]; rng.shuffle(others); assign.append(others)
        self.pencil_of = {(i, j): assign[i].index(j) for i in range(m) for j in range(m) if i != j}
        self.cross = {}
        for i, j in itertools.combinations(range(m), 2):
            c0 = int(F.neg[1]) if rng is None else rng.randrange(q)
            labels = [a for a in range(q) if a != c0]
            ends = []
            for fib, other in ((i, j), (j, i)):
                centre, arms = pencils[self.pencil_of[(fib, other)]]
                arms = list(arms)
                if rng is not None:
                    rng.shuffle(arms)
                    sc = rng.choice(nz)
                    centre = F.vec_scale(sc, centre)
                    # replace each arm by a random other form on its line, independent of the centre
                    arms = [F.vec_add(F.vec_scale(rng.choice(nz), arm), F.vec_scale(rng.randrange(q), centre)) for arm in arms]
                ends.append((ev(centre), [ev(arm) for arm in arms]))
            # offsets (Remark in Section 4 of the paper): t_{j,a}(v) = t_{i,a}(u) + tau_a; drawn only when requested,
            # so that offsets=False reproduces the earlier graphs seed by seed
            taus = [rng.randrange(q) for _ in labels] if (offsets and rng is not None) else [0] * len(labels)
            self.cross[(i, j)] = (labels, ends, taus)

    def neighbours(self, fibre, u):
        q, n, F = self.q, self.n, self.F
        out = []
        # internal
        same = np.zeros(n, dtype=bool)
        for key in self.internal_keys:
            same |= key == key[u]
        same[u] = False
        out.append(fibre * n + np.nonzero(same)[0])
        for other in range(q + 2):
            if other == fibre:
                continue
            i, j = min(fibre, other), max(fibre, other)
            labels, ends, taus = self.cross[(i, j)]
            me, them = (ends[0], ends[1]) if fibre == i else (ends[1], ends[0])
            s_me, t_me = me; s_th, t_th = them
            hit = np.zeros(n, dtype=bool)
            for a, tm, tt, tau in zip(labels, t_me, t_th, taus):
                if fibre == i:     # s_j(v) - s_i(u) = a
                    want = F.add[s_me[u], a]
                else:              # u in fibre j: s_j(u) - s_i(v) = a  ->  s_i(v) = s_j(u) - a
                    want = F.sub(s_me[u], a)
                # t_{j,a}(v) = t_{i,a}(u) + tau  (fibre == i: v in j);  t_{i,a}(v) = t_{j,a}(u) - tau  (fibre == j: v in i)
                tw = F.add[tm[u], tau] if fibre == i else F.sub(tm[u], tau)
                hit |= (s_th == want) & (tt == tw)
            out.append(other * n + np.nonzero(hit)[0])
        return np.concatenate(out)

    def adjacency_lists(self):
        return [self.neighbours(v // self.n, v % self.n) for v in range((self.q + 2) * self.n)]


def dense(lists, v):
    A = np.zeros((v, v), dtype=np.uint8)
    for x, nb in enumerate(lists):
        A[x, nb] = 1
    return A


def graph6(A):
    n = len(A)
    prefix = chr(63 + n) if n < 63 else '~' + ''.join(chr(63 + (n >> s & 63)) for s in (12, 6, 0))
    iu = np.triu_indices(n, 1)
    # graph6 order: for j in 0..n-1, for i < j: bit A[i, j]
    bits = A.T[np.tril_indices(n, -1)]       # row-major over (j, i<j)
    bits = np.concatenate([bits, np.zeros(-len(bits) % 6, dtype=np.uint8)]).reshape(-1, 6)
    vals = bits @ (1 << np.arange(5, -1, -1))
    return prefix + ''.join(chr(63 + int(x)) for x in vals) + '\n'


def all_points(F):
    q = F.q
    pts = []
    for x in itertools.product(range(q), repeat=4):
        if any(x) and F.normalize(x) == x:
            pts.append(x)
    return pts


def quadric_partition(F):
    """Partition for every q (odd or even) from the hyperbolic quadric x0 x3 = x1 x2 with reguli
    R  = { <(a,0,b,0),(0,a,0,b)> : (a:b) }   and   R' = { <(c,d,0,0),(0,0,c,d)> : (c:d) }.
    Fix m = <(1,0,0,0),(0,0,1,0)> in R' (the (c:d) = (1:0) line).  Singles: the q other lines of R'.
    For each l in R, P = l meet m, pi = <l, m>; pencil: the q-1 lines of pi through P other than l and m."""
    q = F.q
    singles = [((x, 1, 0, 0), (0, 0, x, 1)) for x in range(q)]
    proj1 = [(1, 0)] + [(a, 1) for a in range(q)]
    m_pts = F.span_points((1, 0, 0, 0), (0, 0, 1, 0))
    pencils = []
    for a, b in proj1:
        l1, l2 = (a, 0, b, 0), (0, a, 0, b)
        P = F.normalize(l1)
        l_pts = F.span_points(l1, l2)
        # points of the plane <l1, l2, e0, e2>
        plane = set()
        for c in itertools.product(range(q), repeat=3):
            if not any(c):
                continue
            x = F.vec_add(F.vec_add(F.vec_scale(c[0], l2), F.vec_scale(c[1], (1, 0, 0, 0))), F.vec_scale(c[2], (0, 0, 1, 0)))
            if any(x):
                plane.add(F.normalize(x))
        assert len(plane) == q * q + q + 1 and P in plane and l_pts <= plane and m_pts <= plane
        arms, used = [], set()
        for X in sorted(plane - l_pts - m_pts):
            if X in used:
                continue
            line = F.span_points(P, X)
            used |= line
            arms.append(X)
        assert len(arms) == q - 1
        pencils.append((P, arms))
    return singles, pencils
