"""Exact linear projector for [a^3 b^9 c^4 N], Python standard library."""

import csv
from fractions import Fraction as F
from math import prod
from pathlib import Path

NODES = [(i, d - i) for d in range(6) for i in range(d + 1)]
TARGET = (3, 9, 4, 1)


def solve_direct():
    # Transposed bivariate Vandermonde, solved over Q.
    mat = [
        [F((i + 1) ** (2 * m) * j ** (2 * n)) for i, j in NODES] + [F((m, n) == (0, 2))]
        for m, n in NODES
    ]
    for k in range(len(mat)):
        row = next(i for i in range(k, len(mat)) if mat[i][k])
        mat[k], mat[row] = mat[row], mat[k]
        mat[k] = [x / mat[k][k] for x in mat[k]]
        for i in range(len(mat)):
            if i != k:
                mat[i] = [x - mat[i][k] * y for x, y in zip(mat[i], mat[k])]
    return [r[-1] for r in mat]


def newton():
    # Mixed divided differences on lower rectangles of the triangular set.
    # Evaluate at s=0; take coefficient of t^2 by expanding roots 0,1,... .
    ans = dict.fromkeys(NODES, F(0))
    for m, n in NODES:
        p = [1]
        for j in range(n):
            p = [a - j * j * b for a, b in zip([0] + p, p + [0])]
        if len(p) < 3:
            continue
        scalar = p[2] * prod(-i * i for i in range(1, m + 1))
        for i in range(m + 1):
            ds = prod((i + 1) ** 2 - (k + 1) ** 2 for k in range(m + 1) if i != k)
            for j in range(n + 1):
                dt = prod(j * j - k * k for k in range(n + 1) if j != k)
                ans[i, j] += F(scalar, ds * dt)
    return list(ans.values())


def stencil():
    wts = solve_direct()
    assert wts == newton()
    out = {}
    for (i, j), w in zip(NODES, wts):
        for a in (i + 1, -i - 1):
            for n, z in [(1, F(3, 2))] if not j else [(1, 2), (2, F(-1, 2))]:
                out[a, 1, j, n] = w * z / (2 * a**3)
    return {k: v for k, v in out.items() if v}


def basis():
    for r in range(2, 15):
        for t in range(0, 15 - r, 2):
            s = 16 - t - r
            assert s >= 2
            for k in range(1, t // 2 + 1) if t else [0]:
                yield (r, s, t, k)


def coefficient(weights, powers):
    return sum(
        w * prod(x**k for x, k in zip(node, powers)) for node, w in weights.items()
    )


def verify(weights):
    for node, w in weights.items():
        if not (
            len(node) == 4
            and node[0] != 0
            and node[1] == 1
            and node[2] >= 0
            and node[3] in (1, 2)
            and type(w) is F
        ):
            raise ValueError("node or weight")
    for term in basis():
        value = coefficient(weights, term)
        if value != int(term == TARGET):
            raise ValueError((term, value))


def read(path):
    result = {}
    with open(path, newline="") as f:
        rows = csv.reader(f)
        if next(rows) != ["a", "b", "c", "N", "weight"]:
            raise ValueError("header")
        for a, b, c, n, w in rows:
            node = tuple(map(int, (a, b, c, n)))
            if node in result:
                raise ValueError("duplicate")
            result[node] = F(w)
    return result


if __name__ == "__main__":
    path = Path(__file__).with_name("weights.csv")
    expected = stencil()
    if not path.exists():
        with open(path, "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(
                [["a", "b", "c", "N", "weight"]]
                + [[*node, str(w)] for node, w in expected.items()]
            )
    weights = read(path)
    verify(weights)
    assert expected == weights
    print(
        "transpose solve and divided differences agree:",
        len(weights),
        "nonzero weights",
    )
    print(len(list(basis())), "charge and copy monomials tested")
    for term in (TARGET, (3, 9, 4, 2), (3, 13, 0, 0), (5, 7, 4, 1), (4, 8, 4, 1)):
        print(term, coefficient(weights, term))
    cases = 0
    for key in weights:
        for factor in [0, -1]:
            bad = weights.copy()
            bad[key] *= factor
            try:
                verify(bad)
            except ValueError:
                cases += 1
            else:
                raise AssertionError("bad stencil accepted")
    print(cases, "missing or sign-flipped weights rejected")
