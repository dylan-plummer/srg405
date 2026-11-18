"""Enumerate all partitions of PG(3,3) into 3 lines and 4 pencils (2 lines through a common point),
and classify them up to PGL(4,3) with bliss canonical forms of a coloured incidence graph.
python partitions_pg33.py [--certificate five_fibres405.json]"""
import sys, itertools, json, hashlib, collections
import igraph as ig
from ortools.sat.python import cp_model
from fibre_srg import GF, all_points, quadric_partition
F = GF(3); q = 3
pts = all_points(F); pid = {p: i for i, p in enumerate(pts)}
lines = sorted({frozenset(pid[x] for x in F.span_points(a, b)) for a in pts for b in pts if a != b}, key=sorted)
assert len(lines) == 130
pencils = []   # (centre, l1, l2)
for i, j in itertools.combinations(range(len(lines)), 2):
    I = lines[i] & lines[j]
    if len(I) == 1:
        pencils.append((next(iter(I)), i, j))
assert len(pencils) == 3120
md = cp_model.CpModel()
xs = [md.NewBoolVar('') for _ in lines]; ys = [md.NewBoolVar('') for _ in pencils]
cover = collections.defaultdict(list)
for i, L in enumerate(lines):
    for p in L: cover[p].append(xs[i])
for k, (c, i, j) in enumerate(pencils):
    for p in lines[i] | lines[j]: cover[p].append(ys[k])
for p in range(40): md.AddExactlyOne(cover[p])
md.Add(sum(xs) == 3); md.Add(sum(ys) == 4)
# PGL(4,3) is transitive on triples of pairwise skew lines: fix the singles to three lines of a regulus
from fibre_srg import quadric_partition as _qp
_s, _ = _qp(F)
FIX = [lines.index(frozenset(pid[x] for x in F.span_points(a, b))) for a, b in _s]
for i in FIX: md.Add(xs[i] == 1)
sols = []
class CB(cp_model.CpSolverSolutionCallback):
    def on_solution_callback(s):
        sols.append(([i for i in range(len(lines)) if s.Value(xs[i])], [k for k in range(len(pencils)) if s.Value(ys[k])]))
sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
st = sv.Solve(md, CB()); assert sv.StatusName(st) == 'OPTIMAL'
print('partitions of PG(3,3) into 3 lines + 4 pencils with the 3 lines fixed:', len(sols), flush=True)

def canon(sol):
    # vertices: 40 points (colour 0), 130 lines (colour 1 if single, 2 if pencil line, 3 otherwise), 4 pencil nodes (colour 4)
    single, pen = sol
    plines = {}
    for k in pen:
        c, i, j = pencils[k]; plines[i] = k; plines[j] = k
    col = [0] * 40 + [1 if i in single else 2 if i in plines else 3 for i in range(130)] + [4] * 4
    E = [(p, 40 + i) for i, L in enumerate(lines) for p in L]
    for t, k in enumerate(pen):
        c, i, j = pencils[k]; E += [(170 + t, 40 + i), (170 + t, 40 + j)]
    G = ig.Graph(n=174, edges=E); G.vs['c'] = col
    H = G.permute_vertices(G.canonical_permutation(color=col))      # colours travel with the vertices
    return hashlib.sha1((str(sorted(map(tuple, map(sorted, H.get_edgelist())))) + str(H.vs['c'])).encode()).hexdigest()[:16], G.count_automorphisms(color=col)

classes = collections.defaultdict(list)
for s in sols:
    h, a = canon(s); classes[h].append(a)
print('classes up to PGL(4,3):', len(classes))
for h, a in classes.items():
    print(f'  class {h}: {len(a)} completions of the fixed triple, stabiliser order {a[0]}')

def classify(single_pts_lines, pencil_list):
    """single_pts_lines: list of point-sets; pencil_list: list of (pointset1, pointset2)"""
    si = [lines.index(frozenset(L)) for L in single_pts_lines]
    pk = []
    for A, B in pencil_list:
        i, j = sorted((lines.index(frozenset(A)), lines.index(frozenset(B))))
        pk.append(next(k for k, (c, a, b) in enumerate(pencils) if (a, b) == (i, j)))
    return canon((si, pk))[0]

s, p = quadric_partition(F)
qh = classify([[pid[x] for x in F.span_points(a, b)] for a, b in s],
              [[[pid[x] for x in F.span_points(c, arm)] for arm in arms] for c, arms in p])
print('quadric partition class:', qh)
from fibre_srg import standard_partition
s, p = standard_partition(F)
print('explicit formula partition class:', classify([[pid[x] for x in F.span_points(a, b)] for a, b in s],
      [[[pid[x] for x in F.span_points(c, arm)] for arm in arms] for c, arms in p]))
if len(sys.argv) > 2:
    J = json.load(open(sys.argv[2]))
    print('certificate keys:', list(J))
