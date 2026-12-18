"""Charge a^3 b^3 c^2 N: A B -> A B C anti-C, traces through second order."""

from itertools import product
from tree import Jet, Q, point, unit, mul, sub, slash, tr, norm, chain, sig


def pair_trace(a, b, tag, out, c, d):
    # q connects A to B when B radiates the timelike C pair,
    # r connects B to A when A radiates it.
    q = sub(a, tag)
    r = sub(b, out)
    k = sub(c, mul(-1, d))
    # Multiply the interference by q^2, to be divided out after expansion.
    a0, b0, tag0, out0, c0, d0 = map(slash, [a, b, tag, out, c, d])
    E = [unit(i) for i in range(4)]
    V = list(map(slash, E))
    A = {
        (m, n): chain(a, [(mul(-1, r), E[m]), (k, E[n])], reverse=True)
        for m, n in product(range(4), repeat=2)
    }
    B = {
        (m, n): chain(b, [(mul(-1, q), E[m]), (k, E[n])])
        for m, n in product(range(4), repeat=2)
    }
    leftA = [tag0 * v * a0 for v in V]
    rightB = [b0 * v * out0 for v in V]
    C = {(i, j): tr(c0 * V[i] * d0 * V[j]) for i, j in product(range(4), repeat=2)}
    z = Jet(Q(0))
    for i, j, m, n in product(range(4), repeat=4):
        z += (
            sig[i]
            * sig[j]
            * sig[m]
            * sig[n]
            * tr(leftA[i] * A[m, n])
            * tr(rightB[m] * B[i, j])
            * C[j, n]
        )
    return z / (2 * norm(r) * norm(k) * norm(k))


def summed(lam):
    a, b, tag, *final = point(lam)
    values = []
    for j in range(3):
        out, c, d = final[j:] + final[:j]
        values.append(pair_trace(a, b, tag, out, c, d))
    # c <-> d leaves the pair trace invariant
    return values, sum(values) * 2, norm(sub(a, tag))


if __name__ == "__main__":
    vals, total, t = summed(Jet(Q(0), Q(1)))
    assert t.d == t.v == 0 and t.h == Q(-18, 25)
    assert all(v.v == 0 for v in vals)
    print(
        "single-ordering lambda times interference by B slot:",
        [str(v.d / t.h) for v in vals],
    )
    print("six assignments", total.d / t.h)
    assert total.d != 0
    for n in [10, 100]:
        vals, total, t = summed(Jet(Q(1, n)))
        print(f"lambda=1/{n} summed interference={total.v / t.v}")
