"""Explicit external spinors for every assignment of the three hard charged legs."""

from itertools import permutations
from spin import mp, matrix, point, spinors, dot, G0, G, norm, current
from pairs import summed
from tree import Jet, Q


def contracted(A, B):
    return [
        left[0] * right[0] - sum(x * y for x, y in zip(left[1:], right[1:]))
        for left in zip(*A)
        for right in zip(*B)
    ]


def assign(a, b, tag, out, c, d):
    k = c + d
    first, u = current(a, tag, [])
    second, v = current(b, out, [])
    mc, md = spinors(c).H * G0, spinors(d)
    J = [mc * g * md for g in G]
    value = 0
    for i in range(2):
        for j in range(2):
            e = matrix([g[i, j] for g in J])
            assert abs(dot(k, e)) < mp.mpf("1e-62")
            q, z = current(b, out, [(k, e)])
            r, w = current(a, tag, [(k, e)])
            assert mp.norm(q + first) + mp.norm(r + second) < mp.mpf("1e-61")
            value += sum(
                mp.re(x * mp.conj(y))
                for x, y in zip(contracted(u, z), contracted(w, v))
            )
    return value / (2 * norm(first) * norm(second) * norm(k) ** 2)


def check(den):
    lam = mp.mpf(1) / den
    a, b, tag, *others = point(lam)
    terms = [assign(a, b, tag, *order) for order in permutations(others)]
    for i in range(0, 6, 2):
        assert abs((terms[i] - terms[i + 1]) / terms[i]) < mp.mpf("1e-48")
    full = sum(terms)
    if den < 1000:
        vals, num, t = summed(Jet(Q(1, den)))
        for x, y in zip(terms[::2] + [full], [p.v / t.v for p in vals] + [num.v / t.v]):
            assert abs(x * int(y.denominator) / int(y.numerator) - 1) < mp.mpf("1e-58")
    else:
        assert abs(lam * full - 90) < 2e4 * lam
    print(
        "lambda",
        mp.nstr(lam, 3),
        "scaled slots",
        *[mp.nstr(lam * t, 18) for t in terms[::2]],
        "total",
        mp.nstr(lam * full, 25),
        flush=True,
    )


if __name__ == "__main__":
    for n in [10, 100, 10**10, 10**18]:
        check(n)
    print("all assignments verified")
