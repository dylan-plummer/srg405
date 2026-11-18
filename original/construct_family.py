"""Construct the explicit graph family over prime fields of odd order."""

import argparse
from itertools import combinations, product
from math import isqrt
from pathlib import Path

from construct_405 import check, count_four_cliques, graph6


def parameters(q):
    return ((q + 2) * q ** 4, (q * q - 1) * (q * q + q), q * (q * q - 3), q * (q * q - 1))


def projective_partition(q):
    half = pow(2, -1, q)
    within = [((0, 1, -1, t), (1, 0, t, -half * t * t)) for t in range(q)]
    crosses = [((0, 0, 0, 1), [(0, 0, 1, 0)] + [(0, 1, a, 0) for a in range(q) if a not in (1, q - 1)])]
    for c in range(q):
        root = (0, 1, 1, -c)
        arms = [(1, 0, c, b) for b in range(q) if b != -half * c * c % q]
        crosses.append((root, arms))

    def line(a, b):
        return {tuple(x % q for x in a)} | {tuple((s * x + y) % q for x, y in zip(a, b)) for s in range(q)}

    pieces = [line(a, b) for a, b in within]
    pieces.extend(set.union(*(line(root, arm) for arm in arms)) for root, arms in crosses)
    points = set()
    for piece in pieces:
        for v in piece:
            inv = pow(next(x for x in v if x), -1, q)
            x = tuple(inv * s % q for s in v)
            assert x not in points
            points.add(x)
    assert len(points) == (q + 1) * (q * q + 1)
    return within, crosses


def construct(q):
    v, _, _, _ = parameters(q)
    width = q ** 4
    points = tuple(product(range(q), repeat=4))
    within, crosses = projective_partition(q)

    def values(point, forms):
        return tuple(sum(a * b for a, b in zip(point, form)) % q for form in forms)

    local = [0] * width
    for line in within:
        masks = {}
        labels = [values(u, line) for u in points]
        for x, label in enumerate(labels):
            masks[label] = masks.get(label, 0) | 1 << x
        for x, label in enumerate(labels):
            local[x] |= masks[label] ^ (1 << x)
    rows = [local[x % width] << (x // width * width) for x in range(v)]
    profiles = [[values(u, [root, *arms]) for u in points] for root, arms in crosses]
    for i, j in combinations(range(q + 2), 2):
        for u, left in enumerate(profiles[j - 1]):
            x = i * width + u
            for v, right in enumerate(profiles[i]):
                arm = (right[0] - left[0]) % q
                if arm < q - 1 and right[arm + 1] == left[arm + 1]:
                    y = j * width + v
                    rows[x] |= 1 << y
                    rows[y] |= 1 << x
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('q', type=int)
    parser.add_argument('--graph6', type=Path)
    args = parser.parse_args()
    q = args.q
    if q < 3 or q % 2 == 0 or any(q % i == 0 for i in range(3, isqrt(q) + 1, 2)):
        parser.error('q must be an odd prime')
    rows = construct(q)
    check(rows, parameters(q))
    if q == 3:
        print(f'Four-cliques: {count_four_cliques(rows)}')
    if args.graph6:
        args.graph6.write_text(graph6(rows), encoding='ascii')


if __name__ == '__main__':
    main()
