"""Independent integer cross-check of the signed-prefix certificate.

Use e.g. python3 signed_reference.py /path/to/signed_tree. By default the
entire reference traversal runs at depth 3. Passing --depth 4 is slower.
The limit uses modular exponentiation directly, not the recurrence.
Every displayed maximizing path in a supplied log is also checked.
"""
import argparse
import pathlib
import subprocess


def triple(value):
    bad = value & (value >> 1) & (value >> 2)
    if not bad:
        raise RuntimeError("increase reference precision")
    return (bad & -bad).bit_length() - 1


P = 1024
modulus = 1 << P
C = 205 * ((pow(9, 1 << P, 1 << (2 * P + 3)) - 1) >> (P + 3)) % modulus


def reference(depth, signed):
    # The 2-adic exponent sign is supported by pow(base,negative,modulus).
    gap = 2 if signed else 1
    signs = (1, -1) if signed else (1,)
    pos = {s: [pow(9, s << d, modulus) for d in range(P)] for s in signs}
    groups = []
    bounds = []
    for limit in (True, False):
        rows = [[0, -1, -10000, 0] for _ in range(depth)]
        def descend(value, start, i, d):
            for sign in signs:
                new = (value + ((4 * sign * C) << d) if limit
                       else value * pos[sign][d]) % modulus
                j = triple(new)
                data = rows[i]
                data[0] += 1
                data[1] = max(data[1], j)
                data[2] = max(data[2], j-start)
                data[3] += j
                if i+1 < depth:
                    for nxt in range(d+gap, j+int(limit)):
                        descend(new, start, i+1, nxt)
        if limit:
            descend(0, 0, 0, 0)
            h = max(5, max(x[1] for x in rows) - 1)
        else:
            for b in range(h):
                descend(205, b, 0, b)
        groups.append(rows)
        bounds.append(max(x[2] for x in rows))
    return groups, h, max(bounds[0]+1, bounds[1])


def parse(data, signed):
    g = []
    h = None
    limit = None
    for line in data.splitlines():
        if line.startswith("limit "):
            limit = True
            g.append([])
        elif line.startswith("finite "):
            limit = False
            g.append([])
        elif line.startswith("Finite initial positions "):
            h = int(line.split()[-1])
        elif line and line[0].isdigit():
            i, count, peak, offset, total, *items = line.split()
            k = int(i)
            assert k == 1 + len(g[-1]) == len(items)
            assert all(x[0] in ('+', '-') for x in items)
            if not signed:
                assert all(x.startswith('+') for x in items)
            digits = [(1 if x.startswith('+') else -1, int(x[1:])) for x in items]
            previous_j = None
            acc = 0
            for a, (s, d) in enumerate(digits):
                if a:
                    assert d >= digits[a-1][1] + (2 if signed else 1)
                    assert d <= previous_j - (0 if limit else 1)
                else:
                    assert d == 0 if limit else d < h
                acc += s << d
                test = 4*C*acc if limit else 205*pow(9, acc, modulus)
                previous_j = triple(test % modulus)
            assert previous_j == int(peak), (items, previous_j, peak)
            g[-1].append(list(map(int, (count,peak,offset,total))))
    assert len(g) == 2 and g[0] and len(g[0]) == len(g[1])
    assert h == max(5, max(row[1] for row in g[0])-1)
    return g, h, max(max(row[2] for row in g[0])+1, max(row[2] for row in g[1]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable")
    p.add_argument("--depth", default=3, type=int)
    p.add_argument("--signed", nargs="*", default=[])
    p.add_argument("--ordinary", nargs="*", default=[])
    args = p.parse_args()
    for kind in ("signed", "ordinary"):
        signed = kind == "signed"
        want = reference(args.depth, signed)
        run = subprocess.check_output([args.executable,str(args.depth),kind], text=True)
        found = parse(run, signed)
        assert want == found, (kind, want, found)
        print(kind, "matched all counts at depth", args.depth, "offset", found[-1])
        for file in getattr(args,kind):
            stats = parse(pathlib.Path(file).read_text(encoding="utf-8"), signed)
            print(file, "verified maximizing paths at all depths through",len(stats[0][0]),
                  "offset", stats[-1])


if __name__ == "__main__":
    main()
