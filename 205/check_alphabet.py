"""Checks of the base-digit enumeration, using direct modular exponentiation."""
from argparse import ArgumentParser
from pathlib import Path
from check import first, word

ROOT = Path(__file__).parent
if not __debug__:
    raise RuntimeError("Run without -O")


def matches(b, shift, q, n=None):
    """n supplied means a complete prefix, else truncated last digit allowed."""
    assert q > 0 and q % 2 == 1
    k = n or q.bit_length()
    assert q.bit_length() <= k
    k += shift
    q <<= shift
    block = (1 << b)-1
    words = {q >> i & block for i in range(0, k-b+1, b)}
    assert len(words) <= 2
    if n:
        assert k % b == 0
    if k % b and len(words) == 2:
        mask = (1 << (k % b))-1
        assert (q >> (k-k % b)) in (x & mask for x in words)


def repeated(b, shift, H):
    """Count nodes with only one digit seen, outside of the main traversal."""
    limit = full = 0
    for digit in range(1 << shift, 1 << b, 2 << shift):
        q, n = digit >> shift, b-shift
        cut, smaller, stable = 1, [], True
        while stable or smaller:
            t = max(8, n-1)
            if stable:
                smaller.extend(range(cut, t))
                stable = first(word(t, q, n+2)) is None
            smaller = [v for v in smaller if first(word(v, q, n+2)) is None]
            limit += int(stable)
            full += len(smaller) + int(stable)*(n+b+H-1-t)
            q += digit << n
            assert n < 4096
            cut = t
            n += b
    return limit, full


def parse(line):
    d = dict(w.split("=") for w in line.split() if "=" in w)
    return {k:int(v, 16 if k in ("q", "prefix") else 10) for k,v in d.items()}


def verify(path):
    lines = path.read_text().splitlines()
    assert len(lines) == 4
    config = parse(lines[0])
    assert (config["split"], config["K"], config["H"], config["W"]) == (1,4096,120,512)
    b, s, H = config["B"], config.get("shift", 0), config["H"]
    assert 0 <= s < b
    L, F = parse(lines[1]), parse(lines[2])
    assert L["roots"] == 1 and L["extra"] == 0
    starters = b-s+H-2
    assert F["roots"] == starters + b*L["alive"]
    single, finite = repeated(b, s, H)
    assert L["edges"] == (1 << (b-s-1)) + 2*L["alive"] + ((1 << b)-2)*single
    assert F["edges"] == (starters << (b-s-1)) + 2*(F["alive"]+b*L["alive"]) + ((1 << b)-2)*finite
    for z in [L, F]:
        v, q, p, w, u, n = (z[x] for x in ("v","q","p","w","prefix","n"))
        assert 0 < n < 4096 and 0 < p <= 4093
        assert (v==0) == (w==0) == (z is L)
        matches(b,s,u,n)
        matches(b,s,q)
        assert first(word(w or max(8,n), u, n+2)) is None
        assert first(word(v or max(8,p), q, p+3)) == p
    return (b,s),(L,F)


def small(v):
    # Direct reconstruction, for the extreme alignment B=9, shift=8.
    # A node is the entire odd integer and a set of digits previously seen.
    k = 1024
    mu = 1 << (v+k)
    a = 205 * pow(3, 1 << v, mu) % mu if v else 0
    coef = word(k, 1, k) if not v else 0
    stack = [(0, 0, frozenset(), 205 if v else 0)]
    seen = edges = ends = far = peak = 0
    while stack:
        n, q, used, x = stack.pop()
        for d in (used if len(used)==2 else range(512) if n else [256]):
            edges += 1
            inc = (d if n else 1) << n
            z = q+inc
            def prod(r):
                return (x*pow(3, (r << v), mu)) % mu if v else (q+r)*coef % mu
            if v and not n:
                assert prod(inc) == a
            if len(used)==2:
                trials = {inc % (1 << i) for i in range(n+1, n+10)} - {0}
            else:
                trials = {inc} - {0}
            for r in trials:
                p = first(prod(r) >> v)
                assert p is not None
                peak = max(peak, p)
                ends += 1
            m = n+9 if n else 1
            y = prod(inc)
            if first((y >> v) % (1 << (m+2))) is None:
                assert m < k-2
                seen += 1
                far = max(far, m)
                stack.append((m,z,used | {d},y))
    return seen,edges,ends,far,peak


def main():
    ap = ArgumentParser()
    ap.add_argument("--complete", type=int, nargs="+")
    ap.add_argument("--small", action="store_true")
    args = ap.parse_args()
    if args.small:
        for v in (0,1):
            s = small(v)
            print("B=9 shift=8 v",v,s,flush=True)
            assert s == ((17239,36519,90067,856,906) if not v else (7976,16463,44666,748,775))
    groups = {}
    for path in sorted(ROOT.glob("alphabet*.log")):
        if not path.stat().st_size:
            continue
        key, pair = verify(path)
        assert key not in groups
        groups[key] = pair
    print("verified alignments", len(groups))
    for b in args.complete or []:
        assert all((b,s) in groups for s in range(b))
        for i in (0,1):
            z = [groups[b,s][i] for s in range(b)]
            print(b, "fixed" if i else "limit",
                  *[sum(x[k] for x in z) for k in ("roots","alive","edges","ends","extra")],
                  max((x["n"],x["w"],s) for s,x in enumerate(z)),
                  max((x["p"],x["v"],s) for s,x in enumerate(z)))


if __name__=="__main__":
    main()
