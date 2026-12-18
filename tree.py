"""Exact AB -> A B photon photon check. Use python-flint, no floating spin sums."""

from itertools import permutations
from flint import fmpq as Q, fmpq_mat as M


class Jet:
    """Taylor coefficients through order two, scalars or matrices; preserve order of matrix products."""

    def __init__(self, v, d=None, h=None):
        self.h = v * 0 if h is None else h
        self.v = v
        self.d = v * 0 if d is None else d

    def __add__(self, b):
        b = wrap(b)
        return Jet(self.v + b.v, self.d + b.d, self.h + b.h)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.d, -self.h)

    def __sub__(self, b):
        return self + (-wrap(b))

    def __rsub__(self, b):
        return wrap(b) + (-self)

    def __mul__(self, b):
        b = wrap(b)
        return Jet(
            self.v * b.v,
            self.d * b.v + self.v * b.d,
            self.h * b.v + self.d * b.d + self.v * b.h,
        )

    def __rmul__(self, b):
        return wrap(b) * self

    def __truediv__(self, b):
        b = wrap(b)
        return self * Jet(
            Q(1) / b.v, -b.d / (b.v * b.v), (b.d * b.d - b.h * b.v) / (b.v**3)
        )

    def __rtruediv__(self, b):
        return wrap(b) / self


def wrap(a):
    return a if isinstance(a, Jet) else Jet(Q(a) if isinstance(a, int) else a)


def const(*args):
    return [Jet(Q(a)) for a in args]


def mul(x, v):
    return [a * x for a in v]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


sig = [1, -1, -1, -1]


def dot(a, b):
    return sum(x * y * s for x, y, s in zip(a, b, sig))


def norm(a):
    return dot(a, a)


def unit(i):
    return const(*(int(i == j) for j in range(4)))


def point(lam):
    u = lam * Q(3, 5)
    a = const(1, 0, 0, 1)
    b = const(1, 0, 0, -1)
    z = wrap(Q(0))
    tag = mul(Q(1, 2), [wrap(Q(1)), 2 * u / (1 + u * u), z, (1 - u * u) / (1 + u * u)])
    one = mul(Q(1, 2), const(1, Q(4, 5), 0, Q(-3, 5)))
    n = const(1, Q(-2, 3), Q(2, 3), Q(-1, 3))
    p = sub(sub(const(2, 0, 0, 0), tag), one)
    two = mul(norm(p) / (2 * dot(n, p)), n)
    outgoing = sub(p, two)
    for v in [a, b, tag, outgoing, one, two]:
        assert norm(v).v == norm(v).d == 0 and v[0].v > 0
    return a, b, tag, outgoing, one, two


# Physical gamma matrices are i times these real matrices. The cross trace
# involves sixteen gamma matrices total: the common i**16 is one.
def kron(a, b):
    return M(
        [[a[i // 2][j // 2] * b[i % 2][j % 2] for j in range(4)] for i in range(4)]
    )


i2 = [[1, 0], [0, 1]]
x = [[0, 1], [1, 0]]
j0 = [[0, 1], [-1, 0]]
z2 = [[1, 0], [0, -1]]
G = [kron(j0, i2), kron(x, i2), kron(z2, x), kron(z2, z2)]
id4 = kron(i2, i2)
for i in range(4):
    for j in range(4):
        assert G[i] * G[j] + G[j] * G[i] == id4 * (-2 * sig[i] * int(i == j))


def slash(q):
    return sum((qi * (s * g) for qi, s, g in zip(q, sig, G)), Jet(M(4, 4)))


def tr(v):
    return Jet(
        sum(v.v[i, i] for i in range(4)),
        sum(v.d[i, i] for i in range(4)),
        sum(v.h[i, i] for i in range(4)),
    )


def chain(initial, emissions, reverse=False, drop=False):
    # Emit each photon with outgoing momentum k and vector e, in every ordering.
    total = Jet(M(4, 4))
    for idx, ordered in enumerate(permutations(emissions)):
        if drop and idx == 0:
            continue
        mom = initial
        mats = []
        for n, (k, e) in enumerate(ordered):
            mats.append(slash(e))
            if n < len(emissions) - 1:
                mom = sub(mom, k)
                mats.append(slash(mom) / norm(mom))
        product = Jet(id4)
        for mat in mats:
            product = product * mat if reverse else mat * product
        total += product
    return total


def terms(event, pol, reverse=False, drop=False):
    a, b, tag, out, one, two = event
    real = [(one, pol[0]), (two, pol[1])]
    for subset in [(), (0,), (1,)]:
        q = sub(a, tag)
        for i in subset:
            q = sub(q, real[i][0])
        # Remove the virtual denominator only in the A^1 amplitude.
        denom = norm(q) if subset else 1
        for mu in range(4):
            ca = chain(a, [(q, unit(mu))] + [real[i] for i in subset], reverse)
            cb = chain(
                b,
                [(mul(-1, q), unit(mu))]
                + [real[i] for i in range(2) if i not in subset],
                reverse,
                drop and not subset,
            )
            yield bool(subset), ca * sig[mu] / denom, cb


def trace_sum(event, pol, drop=False):
    a, b, tag, out = map(slash, event[:4])
    left = list(terms(event, pol, drop=drop))
    right = list(terms(event, pol, True, drop=drop))
    p2 = Jet(Q(0))
    p3 = Jet(Q(0))
    for ok, la, lb in left:
        if ok:
            continue
        va = tag * la * a
        vb = out * lb * b
        for double, ra, rb in right:
            val = tr(va * ra) * tr(vb * rb)
            if double:
                p3 += val / 2  # spin average times 2 for interference
            else:
                p2 += val / 4
    return p2, p3


def all_pols(lam):
    event = point(lam)
    s2, s3 = Jet(Q(0)), Jet(Q(0))
    for i in range(4):
        for j in range(4):
            a, b = trace_sum(event, [unit(i), unit(j)])
            s2 += a * sig[i] * sig[j]
            s3 += b * sig[i] * sig[j]
    return s2, s3


def ward_control():
    event = point(Jet(Q(1, 10)))
    k, other = event[4:]
    for pol in ([k, unit(2)], [unit(1), other]):
        a, b = trace_sum(event, pol)
        assert a.v == b.v == 0
        wrong, _ = trace_sum(event, pol, drop=True)
        assert wrong.v != 0
    print("two exact longitudinal substitutions vanish; missing-order controls fail")


if __name__ == "__main__":
    ward_control()
    p, q = all_pols(Jet(Q(0), Q(1)))
    print(
        "q^4 |M1|^2 coefficients",
        p.v,
        p.d,
        p.h,
        "q^2 interference",
        q.v,
        "derivative",
        q.d,
    )
    assert p.v == p.d == 0 and p.h > 0 and q.v == 0 and q.d != 0
    print("lambda^2 square limit", p.h * Q(25, 18) ** 2)
    print("lambda interference limit", -q.d * Q(25, 18))
    for val in (Q(1, 10), Q(1, 100)):
        p, q = all_pols(Jet(val))
        incoming, _, tag, *_ = point(Jet(val))
        den = norm(sub(incoming, tag)).v
        print(f"lambda={val} square={p.v / (den * den)} interference={q.v / den}")
