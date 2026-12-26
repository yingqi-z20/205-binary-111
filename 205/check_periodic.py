"""Independent small reruns and checks of extremal examples for periodic.cpp."""
from pathlib import Path
from argparse import ArgumentParser
import re
from check import first, word

if not __debug__:
    raise RuntimeError("Please run without -O")
K = 512


def position(v, q):
    farthest = -1
    while True:
        p = first(word(v, q, K))
        assert p is not None
        farthest = max(farthest, p)
        if v < 125 or p <= v:
            return farthest
        v += 1


def make_word(t, d, h, n):
    # Construct the bits by ordinary string repetition. No modular inverses.
    s = bin(t)[2:].zfill(h)[::-1]
    s += s[-d:] * ((n - h + d - 1)//d)
    return int(s[:n][::-1], 2)


def sample(h, vmin, vmax, limit):
    seeds = periods = trunc = 0
    infin = finite = -1
    for v in range(vmin, vmax+1):
        for t in range(1, min(limit,1<<h), 2):
            if first(word(v, t, h+2)) is not None:
                continue
            seeds += 1
            for d in range(1,h+1):
                q = make_word(t, d, h, K)
                p = position(v, q)
                periods += 1
                infin = max(infin, p)
                for n in range(43,p+1):
                    z = q % (1<<n)
                    if n-h <= 128 and z.bit_length() < n:
                        continue
                    trunc += 1
                    finite = max(finite,position(v, z))
    return seeds,periods,trunc,infin,finite


def check_log(path):
    lines = path.read_text().splitlines()
    if not lines:
        return None
    assert len(lines) == 4 and lines[3].startswith("full=")
    values = [int(i) for i in re.findall(r"\d+", lines[0])]
    h,lo,hi,limit,seeds,periods,truncated = values
    assert periods == seeds*h and truncated > 0
    # For each v, low h+2 bits run through all words with fixed bottom
    # three bits. Count allowed continuations using a three-state recurrence.
    if limit == 1<<h:
        count = 0
        for v in range(lo,hi+1):
            x = bin(word(v,1,3))[2:].zfill(3)
            r = 3-len(x.lstrip("1"))
            ways = [int(i==r) for i in range(3)]
            for _ in range(h-1):
                ways = [sum(ways),ways[0],ways[1]]
            count += sum(ways)
        assert count == seeds
    positions = []
    for i in (1,2):
        p,v,t,d,n = [int(j) for j in re.findall(r"\d+", lines[i])]
        assert lo<=v<=hi and 0<t<limit and 0<d<=h
        assert (n == 0) == (i == 1)
        assert t % 2 == 1 and first(word(v,t,h+2)) is None
        q = make_word(t,d,h,K)
        if n:
            assert 43 <= n <= position(v,q)
            q %= 1<<n
            assert n-h > 128 or q.bit_length() == n
        assert p == position(v,q)
        positions.append(p)
    print(path.name, "sample positions and initial totals OK")
    assert (h,limit,hi) == (30,1<<30,lo+24)
    return lo,(seeds,periods,truncated,*positions)


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--complete",action="store_true",
                        help="require all periodic logs")
    args = parser.parse_args()
    for spec, expected in [
        ((30,1,6,2000),(373,11190,1036,127,193)),
        ((30,121,125,4000),(820,24600,3213,183,225)),
    ]:
        data = sample(*spec)
        print(spec, data)
        assert data == expected
    reports = {}
    for path in sorted(Path(__file__).parent.glob("periodic-*.log")):
        checked = check_log(path)
        if checked is not None:
            lo,record = checked
            assert lo not in reports
            reports[lo] = record
    if args.complete or len(reports) == 5:
        assert sorted(reports) == list(range(1,126,25))
        for lo in sorted(reports):
            print(lo,*reports[lo])
        print("totals, maxima",*[f(col) for f,col in
              zip((sum,sum,sum,max,max),zip(*reports.values()))])
    else:
        print("partial periodic logs",len(reports),"of 5")
