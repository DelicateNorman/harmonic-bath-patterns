"""Bracket the unique exchange of the two optimal periodic patterns."""

from verify import G, E_J, entries, require
from flint import arb as R, ctx

ctx.prec = 136
NROOT = 1024
C = [(R(2 * j) / NROOT).cos_pi() for j in range(NROOT)]
base = [3 - 2 * x for x in C]
slope = [2 - 2 * C[2 * j % NROOT] for j in range(NROOT)]


def evaluate(t, diff=False):
    x = [u + t * v for u, v in zip(base, slope)]

    def score(h):
        z = R(0)
        for j in range(NROOT):
            k = (j + h) % NROOT
            s = x[j] + x[k]
            d = x[j] - x[k]
            den = d * d + 2 * s
            if diff:
                ds = slope[j] + slope[k]
                dd = slope[j] - slope[k]
                z += (4 * d * dd * s - 2 * ds * d * d) / (den * den)
            else:
                z += d * d / den
        return z / (4 * NROOT)

    return score(256) - score(512) + R(0, "1e-28")


def bracket(table):
    gap = [row[-2] - row[-3] for row in table]
    require(max(gap[:966]) < -2 * E_J and min(gap[967:]) > 2 * E_J)
    a, b = R(965) / G, R(967) / G
    d = evaluate(a.union(b), True)
    require(d > R("0.048"))
    for _ in range(64):
        t = (a + b) / 2
        f = evaluate(t)
        if f > 0:
            b = t
        elif f < 0:
            a = t
        else:
            raise ValueError("inconclusive sign")
    require(evaluate(a) < 0 < evaluate(b))
    require(abs(a.union(b) - R("0.94328379892982492")) < R("5e-18"))
    return a.union(b), d


if __name__ == "__main__":
    r, d = bracket(list(entries()))
    print("Switch at", r.str(17), "derivative on two central cells", d.str(4))
