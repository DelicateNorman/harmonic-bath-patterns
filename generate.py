from verify import *


def potential(w):
    u = np.zeros(1 << (m - 1), dtype=np.int64)
    for _ in range(96):
        v = (w + np.tile(u, 2)).reshape(-1, 2).max(1)
        if np.all(v <= u):
            return u.tolist()
        u = np.maximum(v, u)


def cover(bounds, i, j):
    v = potential(bounds[i:j].max(0))
    if v is not None:
        return [{"end": j, "potential": v}]
    if j - i <= 1:
        raise ValueError(("no cover", i, j))
    k = (i + j) // 2
    return cover(bounds, i, k) + cover(bounds, k, j)


if __name__ == "__main__":
    table = list(entries())
    bounds = edge_bounds(table)
    records = cover(bounds, 0, 2 * G)
    check(records, bounds)
    FILE.write_text(
        "[\n"
        + ",\n".join(json.dumps(row, separators=(",", ":")) for row in records)
        + "\n]\n"
    )
    print(len(records), [r["end"] for r in records])
    print(
        "crossings",
        [(i, row[-3:-1]) for i, row in enumerate(table) if abs(row[-3] - row[-2]) < 11],
    )
