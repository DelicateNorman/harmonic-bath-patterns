from copy import deepcopy
import json
from verify import check, edge_bounds, entries, load, unique


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError("false acceptance")


def controls():
    d = load()
    b = edge_bounds(list(entries()))
    check(d, b)
    reject(lambda s: json.loads(s, object_pairs_hook=unique), '{"end":1,"end":2}')
    reject(check, d[:-1], b)
    reject(check, [], b)
    reject(check, [d[1], d[0], d[2]], b)
    for k in range(len(d)):
        u = d[k]["potential"]
        for bad in [True, 1.0, None, "0", 10**7, -(10**7)]:
            w = deepcopy(d)
            w[k]["potential"][3] = bad
            reject(check, w, b)
        for v in [u[:-1], u + [0], u[::-1], [0] * len(u), [-i for i in u]]:
            w = deepcopy(d)
            w[k]["potential"] = v
            reject(check, w, b)
        for value in [0, False, 2049]:
            w = deepcopy(d)
            w[k]["end"] = value
            reject(check, w, b)
        for j in range(0, 512, 32):
            w = deepcopy(d)
            w[k]["potential"][j] -= 1_000_000
            reject(check, w, b)
    print("Rejected 94 malformed, incomplete or corrupted certificates.")
    # Independently check bit order and table contractions for every edge.
    from verify import graph

    d, p, y = graph()
    for i in range(1024):
        s = [int(c) for c in format(i, "010b")]
        assert p[i] == sum(s[:2]) and y[i] == (s[0] != s[2])
        for n in range(1, 11):
            a = b0 = 1
            for j in range(n):
                a *= 2 * s[j] - 1
                b0 *= 2 * s[j % 2] - 1
            assert d[i, n - 1] == (b0 - a) // 2
    print("All local mismatches checked by direct sign products.")


def analytic():
    import sympy as sp

    U, V, g, k, t = sp.symbols("U V g k t")
    # Expand the full rational function without invoking a geometric-series approximation by hand.
    H = (
        2
        * g
        * g
        * (2 * k + t * (U + V))
        / ((t * U - t * V) ** 2 + 2 * g * g * (2 * k + t * (U + V)))
    )
    P = sp.series(H, t, 0, 5).removeO().expand().subs(t, 1)
    assert sp.simplify(P.coeff(U, 1).coeff(V, 1) - 1 / (2 * g * g * k)) == 0
    assert (
        sp.simplify(
            P.coeff(U, 2).coeff(V, 2) - (1 / (8 * g * g * k**3) + 3 / (8 * g**4 * k**2))
        )
        == 0
    )
    print("Quadratic and quartic mixed coefficients checked symbolically.")


def parity():
    count = 0
    for n in range(1, 13):
        for b in range(2**n):
            e = list(map(int, format(b, f"0{n}b")))
            # Work directly with cyclic three-letter words.
            w = [(e[i], e[(i + 1) % n], e[(i + 2) % n]) for i in range(n)]
            p = sum(e)
            t = sum(i * j for i, j, k in w)
            u = sum(i * j * k for i, j, k in w)
            z = sum(i * (1 - k) for i, j, k in w)
            assert z <= sum(i != j for i, j, k in w)
            assert z <= sum(i == j for i, j, k in w)
            assert (
                sum((1 + i + j + k) % 2 for i, j, k in w) - (n - p)
                == 4 * (t - u) - 2 * z
            )
            count += 1
    print("Direct parity identities checked on", count, "cyclic bond words.")


if __name__ == "__main__":
    controls()
    analytic()
    parity()
