"""Independent explicit-spinor calculation of two diagram classes, mpmath."""

from itertools import permutations
from mpmath import mp, matrix, sqrt, diag

mp.dps = 72
G0 = diag([1, 1, -1, -1])
paulis = [matrix([[0, 1], [1, 0]]), matrix([[0, -1j], [1j, 0]]), diag([1, -1])]


def gamma(i):
    out = matrix(4, 4)
    out[:2, 2:] = paulis[i]
    out[2:, :2] = -paulis[i]
    return out


G = [G0] + [gamma(i) for i in range(3)]


def slash(v):
    return G0 * v[0] - G[1] * v[1] - G[2] * v[2] - G[3] * v[3]


def dot(p, q):
    return p[0] * q[0] - sum(p[i] * q[i] for i in [1, 2, 3])


def norm(p):
    return dot(p, p)


def spinors(v):
    # Two independent two-spinors, no projection onto individual helicities.
    return (slash(v) * G0)[:, :2] / sqrt(v[0])


def pols(v):
    x, y, z = v[1], v[2], v[3]
    scale = sqrt(x * x + y * y)
    return [
        matrix([0, -y, x, 0]) / scale,
        matrix([0, -x * z, -y * z, scale * scale]) / (scale * v[0]),
    ]


def current(qin, qout, external):
    # One internal photon with index mu. First form a vector of
    # 2x2 spin matrices, without the internal photon propagator.
    out = []
    u, v = spinors(qin), spinors(qout).H * G0
    q = qin - qout - sum((k for k, _ in external), matrix(4, 1))
    for mu in range(4):
        amp = matrix(2, 2)
        for terms in permutations([(q, G[mu])] + [(k, slash(e)) for k, e in external]):
            psi = u
            mom = qin
            for i, (k, V) in enumerate(terms):
                if i:
                    psi = (slash(mom) / norm(mom)) * psi
                psi = V * psi
                mom = mom - k
            amp += v * psi
        out.append(amp)
    return q, out


def point(lam):
    a = matrix([1, 0, 0, 1])
    b = matrix([1, 0, 0, -1])
    angle = 2 * mp.atan(lam * 3 / 5)
    tag = matrix([1, mp.sin(angle), 0, mp.cos(angle)]) / 2
    g = matrix([5, 4, 0, -3]) / 10
    h = matrix([3, -2, 2, -1])
    tmp = a + b - tag - g
    h *= norm(tmp) / (2 * dot(tmp, h))
    out = tmp - h
    return a, b, tag, out, g, h


def amplitudes(lam):
    a, b, tag, out, g, h = point(lam)
    total = matrix(2, 1)
    for e1 in pols(g):
        for e2 in pols(h):

            def tensor(A, B):
                q, ja = current(a, tag, A)
                qq, jb = current(b, out, B)
                assert mp.norm(q + qq) < mp.mpf("1e-60")
                J = matrix(4, 4)
                for mu in range(4):
                    J += matrix([[u * v for v in jb[mu]] for u in ja[mu]]) * (
                        1 if mu == 0 else -1
                    )
                return J / norm(q)

            M = tensor([], [(g, e1), (h, e2)])
            N = tensor([(g, e1)], [(h, e2)]) + tensor([(h, e2)], [(g, e1)])
            total[0] += mp.fsum(abs(t) ** 2 for t in M) / 4
            total[1] += mp.fsum(mp.re(u * mp.conj(v)) for u, v in zip(M, N)) / 2
    return total


if __name__ == "__main__":
    # The two tests at finite angle use the full rational expressions
    # evaluated independently by tree.py, not their leading asymptotics.
    import tree

    for den in [10, 100, 10**10, 10**18]:
        t = mp.mpf(1) / den
        val = amplitudes(t)
        print(
            "lambda",
            mp.nstr(t, 3),
            "scaled square and interference",
            mp.nstr(val[0] * t**2, 24),
            mp.nstr(val[1] * t, 24),
            flush=True,
        )
        if den <= 100:
            parameter = tree.Jet(tree.Q(1, den))
            p, q = tree.all_pols(parameter)
            P, _, Pprime, *_ = tree.point(parameter)
            delta = tree.norm(tree.sub(P, Pprime)).v
            for f, g in zip(val, [p.v / delta**2, q.v / delta]):
                assert abs(f * int(g.denominator) / int(g.numerator) - 1) < mp.mpf(
                    "1e-58"
                )
        else:
            assert abs(val[0] * t * t - mp.mpf(20500) / 9) < 1e5 * t
            assert abs(val[1] * t + mp.mpf(3250) / 3) < 1e5 * t
    print("spinors agree with exact traces; both scaled limits checked")
