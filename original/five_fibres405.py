"""Try a five-fibre lift of order 405 using projective line pairs."""

import argparse
from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx
import numpy as np
from ortools.sat.python import cp_model

from spread_delete import verify


P = 3
VECTORS = tuple(product(range(P), repeat=4))
VECTOR_ARRAY = np.array(VECTORS, dtype=np.int64)
TARGET = (405, 96, 18, 24)


def point(x):
    lead = next(a for a in x if a)
    return tuple(lead * a % P for a in x)


def projective_lines():
    points = sorted({point(x) for x in VECTORS if any(x)})
    lines = set()
    for a, b in combinations(points, 2):
        c = point(tuple((x + y) % P for x, y in zip(a, b)))
        d = point(tuple((x - y) % P for x, y in zip(a, b)))
        lines.add(tuple(sorted([a, b, c, d])))
    assert len(points) == 40 and len(lines) == 130
    return points, sorted(lines)


def partition(seconds):
    points, lines = projective_lines()
    pairs = [(a, b) for a, b in combinations(lines, 2) if len(set(a).intersection(b)) == 1]
    domains = [list(map(set, lines)), [set(a).union(b) for a, b in pairs]]
    model = cp_model.CpModel()
    selected = [[model.new_bool_var(f'x_{i}_{j}') for j in range(len(domain))]
                for i, domain in enumerate(domains)]
    model.add(sum(selected[0]) == 3)
    model.add(sum(selected[1]) == 4)
    for x in points:
        model.add_exactly_one(var for domain, variables in zip(domains, selected)
                              for member, var in zip(domain, variables) if x in member)
    # GL(4,3) is transitive on pairs of intersecting two-dimensional spaces.
    model.add(selected[1][0] == 1)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = seconds
    solver.parameters.num_workers = 4
    status = solver.solve(model)
    result = {'status': solver.status_name(status), 'seconds': solver.wall_time,
              'lines': len(lines), 'intersecting_pairs': len(pairs)}
    if status in (cp_model.FEASIBLE, cp_model.OPTIMAL):
        result['diagonal_lines'] = [line for line, var in zip(lines, selected[0]) if solver.value(var)]
        result['edge_pairs'] = [pair for pair, var in zip(pairs, selected[1]) if solver.value(var)]
    return result


def basis(pair):
    first, second = [set(tuple(v) for v in line) for line in pair]
    shared, = first.intersection(second)
    a = min(first - {shared})
    b = min(second - {shared})
    span = {tuple((i * x + j * y + k * z) % P for x, y, z in zip(shared, a, b))
            for i, j, k in product(range(P), repeat=3)}
    assert len(span) == 27
    c = next(v for v in VECTORS if v not in span)
    return np.array([shared, a, b, c]).T


def inverse(matrix):
    matrix = np.column_stack([matrix.copy(), np.eye(4, dtype=np.int64)])
    for col in range(4):
        row = next(r for r in range(col, 4) if matrix[r, col])
        matrix[[col, row]] = matrix[[row, col]]
        matrix[col] = matrix[col] * matrix[col, col] % P
        for r in range(4):
            if r != col:
                matrix[r] = (matrix[r] - matrix[r, col] * matrix[col]) % P
    return matrix[:, 4:]


def build(result):
    points, _ = projective_lines()
    diagonal = [set(map(tuple, line)) for line in result['diagonal_lines']]
    edge_pairs = [tuple(set(map(tuple, line)) for line in pair) for pair in result['edge_pairs']]
    pieces = diagonal + [a | b for a, b in edge_pairs]
    assert len(pieces) == 7 and all(sum(x in block for block in pieces) == 1 for x in points)
    bases = [basis(pair) for pair in edge_pairs]
    inverse_bases = [inverse(b) for b in bases]
    differences = (VECTOR_ARRAY[None, :, :] - VECTOR_ARRAY[:, None, :]) % P
    within = np.zeros((81, 81), dtype=np.int64)
    for line in diagonal:
        a, b = sorted(line)[:2]
        within += (differences @ a % P == 0) & (differences @ b % P == 0)
    np.fill_diagonal(within, 0)
    assert set(within.flatten()) == {0, 1} and (within.sum(1) == 24).all()
    adjacency = np.zeros((405, 405), dtype=np.int64)
    for i in range(5):
        si = slice(81 * i, 81 * (i + 1))
        adjacency[si, si] = within
        for j in range(i + 1, 5):
            sj = slice(81 * j, 81 * (j + 1))
            # At each end use the cross indexed by the other fibre's position.
            i_port = j - 1
            j_port = i
            # The dual transport maps the chosen basis at the j end to that
            # at the i end. The two affine planes differ on the shared form.
            transform = bases[i_port] @ inverse_bases[j_port] % P
            ab = (VECTOR_ARRAY[None, :, :] - (VECTOR_ARRAY @ transform)[:, None, :]) @ bases[j_port] % P
            block = ((ab[:, :, 0] == 0) & (ab[:, :, 1] == 0)) | ((ab[:, :, 0] == 1) & (ab[:, :, 2] == 0))
            assert (block.sum(0) == 18).all() and (block.sum(1) == 18).all()
            adjacency[si, sj] = block
            adjacency[sj, si] = block.T
    verify(adjacency, TARGET)
    return nx.from_numpy_array(adjacency)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds', type=float, default=120)
    parser.add_argument('--certificate', type=Path)
    parser.add_argument('--output', type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    result = json.loads(args.certificate.read_text()) if args.certificate else partition(args.seconds)
    args.output.mkdir(parents=True, exist_ok=True)
    if 'diagonal_lines' in result:
        graph = build(result)
        result['parameters'] = TARGET
        nx.write_graph6(graph, args.output / 'srg405_96_18_24.g6', header=False)
    (args.output / 'five_fibres405.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
