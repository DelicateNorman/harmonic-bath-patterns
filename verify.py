"""Check a finite graph certificate on a continuous family of harmonic chains."""

import json, sys
from pathlib import Path
from flint import ctx, arb
import numpy as np

ctx.prec = 120
Q, N, G, m = 2**18, 256, 1024, 10
FILE = Path(__file__).with_name("cover.json")
E_K, E_J, E_S = 15, 5, 168


def require(cond):
    if not cond:
        raise ValueError("invalid proof record")


def unique(pairs):
    d = dict(pairs)
    require(len(d) == len(pairs))
    return d


def cosine():
    u = []
    for i in range(N):
        t = Q * (arb(2 * i) / N).cos_pi()
        v = int(float(t) + 0.5) if t >= 0 else int(float(t) - 0.5)
        require(abs(t - v) < arb(1) / 2 and abs(v) <= Q)
        u.append(v)
    return np.array(u, dtype=np.int64)


def entries():
    c = cosine()
    j = np.arange(N // 2 + 1, dtype=np.int64)
    B = c[np.outer(np.arange(1, m + 1), j) % N].copy()
    B[:, 1:-1] *= 2
    wgt = np.full(j.shape, 2, dtype=np.int64)
    wgt[[0, -1]] = 1
    fold = lambda x: np.minimum(x % N, N - x % N)
    for i in range(2 * G + 1):
        X = 3 * Q - 2 * c[j] + (2 * i * (Q - c[2 * j % N])) // G
        W = 2 * c[64 - j] + (4 * i * c[(64 - 2 * j) % N]) // G
        S = X[:, None] + X
        D = X[:, None] - X
        H = (2 * Q * Q * S) // (D * D + 2 * Q * S)
        K = (((B @ H) // Q) * B).sum(1) // (N * N * Q)

        def flux(shift):
            k = np.arange(N)
            return (N * Q - H[fold(k), fold(k + shift)].sum()) // (4 * N)

        M = ((W * W // (4 * X)) @ wgt) // N
        yield [*map(int, K), int(flux(128)), int(flux(64)), int(M)]


def graph():
    edges = np.arange(1 << m, dtype=np.int64)
    x = (edges[:, None] >> np.arange(m - 1, -1, -1)) & 1

    def cuts(bits):
        return np.cumsum(bits + 1, axis=1) % 2

    diff = cuts(x) - cuts(x[:, np.arange(m) % 2])
    return diff, x[:, 0] + x[:, 1], (x[:, 0] != x[:, 2]).astype(np.int64)


def edge_bounds(table):
    E = np.array(table, dtype=np.int64)
    diff, pair, bad = graph()
    K, A, B, M = E[:, :m], E[:, m], E[:, m + 1], E[:, m + 2]
    residual = M + E_S - (K - E_K) @ (np.arange(1, m + 1) ** 2)
    require(residual.min() > 0)
    tail = ((m - 1) * residual + (m + 1) ** 2 - 1) // (m + 1) ** 2
    edges = K @ diff.T + E_K * np.abs(diff).sum(1) + tail[:, None] * bad
    # Compare scores to the larger of the two candidate fluxes.
    lo = lambda x: np.minimum(x[:-1], x[1:])
    hi = lambda x: np.maximum(x[:-1], x[1:])
    cost = np.array(
        [
            np.maximum(0, lo(B - A) - 2 * E_J),
            np.zeros(2 * G, dtype=np.int64),
            np.maximum(0, lo(A - B) - 2 * E_J),
        ]
    )
    # pair labels 0,1,2 represent 00, mixed, 11.
    score = np.stack((cost[0], cost[2], np.maximum(lo(A), lo(B)) - E_J), axis=1)
    return hi(edges) - score[:, pair] + bad + (pair == 2).astype(np.int64)


def check(records, bounds):
    require(type(records) == list and 1 <= len(records) <= 2 * G)
    start = 0
    for t in records:
        require(type(t) == dict and t.keys() == {"end", "potential"})
        end = t["end"]
        u = t["potential"]
        require(type(end) == int and start < end <= 2 * G)
        require(type(u) == list and len(u) == 2 ** (m - 1))
        require(all(type(v) == int and abs(v) < 10**7 for v in u))
        v = np.array(u, dtype=np.int64)
        require(np.all(bounds[start:end].max(0) <= np.repeat(v, 2) - np.tile(v, 2)))
        start = end
    require(start == 2 * G)


def load(path=FILE):
    return json.loads(path.read_text(), object_pairs_hook=unique)


if __name__ == "__main__":
    require(len(sys.argv) <= 2)
    d = load(Path(sys.argv[1]) if len(sys.argv) == 2 else FILE)
    check(d, edge_bounds(list(entries())))
    print(
        "Checked",
        len(d),
        "potential vectors covering",
        2 * G,
        "cells and",
        2**m,
        "edges per cell.",
    )
