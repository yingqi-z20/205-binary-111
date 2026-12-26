"""Small independent checks with Python integers. No third-party packages."""
from argparse import ArgumentParser
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Please run without -O")

ROOT = Path(__file__).resolve().parent


def first(x):
    bits = x & (x >> 1) & (x >> 2)
    if not bits:
        return None
    return (bits & -bits).bit_length() - 1


def word(v, s, width):
    # s can be negative.  Python pow returns the modular inverse when needed.
    q = 1 << (v + width)
    return (205 * pow(3, s << v, q) % q) >> v


def check_short():
    assert int("11001101", 2) == 205
    times = {n: next(t for t in range(1, 23) if first(n * 3**t) is None)
             for n in range(1, 205)}
    assert [n for n, t in times.items() if t == 22] == [85, 170]
    for m in range(1, 5001):
        assert first(205 * 3**m) is not None
    for v in range(1, 23):
        assert first(word(v, 1, 128)) is not None
    c = (pow(3, 1 << 23, 1 << 49) - 1) >> 25
    assert (205 * c) % (1 << 24) == 15278809
    assert first(15278809) == 21
    assert first(3**25) is None and first(205*3**25) == 0
    assert [m for m in range(32) if first(word(0, m, 7)) is None] == [
        0, 2, 6, 8, 10, 14, 16, 22, 24, 26, 30]
    for k in range(1, 12):
        size = 1 << k
        banned = [b for b in range(size) if all(
            first((205*b+c) % size) is not None for c in range(205))]
        assert banned == ([] if k < 11 else sorted(
            a-10*j for a in (2047,1018) for j in range(44)))
    D = 3**3211
    assert -pow(D, -1, 256) % 256 == 205
    assert D.bit_length() == 5090 and 205*D < 1 << 5097 < 206*D
    x = (3363931 << 125) - 10420275
    assert x.bit_length() == 147 and (x >> 139) == (x % 256) == 205
    assert [i for i in range(65) if first(x * 3**i) is None] == [64]


def check_sieve(path):
    results = {}
    for row in path.read_text().splitlines():
        ns = list(map(int, re.findall(r"-?\d+", row.split(" seconds=")[0])))
        mode, bits, width, a, b, c, d, low, middle, tail, remain, offset, i, arg, *extra = ns
        assert (width, width+30, 128, 512) == (a,b,c,d)
        assert mode not in results
        assert 0 <= i < 1 << bits and arg == 2*i+(2 if mode < 0 else 1)
        assert low >= middle >= tail > 0 == remain
        effective = mode - 1000 if mode > 1000 else mode
        value = -arg if mode > 1000 else arg
        if mode < 0:
            x = word(0, arg if mode == -1 else -arg, 512)
        elif effective == 513:
            v, = extra
            assert 125 <= v <= 509
            x = word(v, value, 512)
            assert x % (1 << 128) == word(125, value, 128)
            for j in range(125, v):
                assert first(word(j, value, 512)) > j
        else:
            x = word(effective, value, 512)
        assert first(x) == offset
        # The low width covers a whole number of periods. Count valid extensions
        # of the fixed bottom three bits by the three possible leading runs.
        t = 0
        seed = x & 7
        while seed & 4:
            t += 1
            seed = (seed << 1) & 7
        assert t <= 2
        z = [int(j==t) for j in range(3)]
        for k in range(3, width):
            z = sum(z), z[0], z[1]
        assert sum(z) << (bits+3-width) == low
        results[mode] = (bits,width,low,middle,tail,remain,offset,arg)
    print(f"{path.name} sample positions and first-stage totals OK")
    return results


def coverage(complete):
    direct = check_sieve(ROOT / "direct.log")
    assert set(direct) == {-1}
    bits,width,low,middle,tail,remain,p,m = direct[-1]
    assert (bits,width) == (47,42)
    assert first(word(0,m,p+2)) is None and first(word(0,m,p+3)) == p
    proof = (ROOT / "confirm.log").read_text().split(" elapsed=")[0]
    assert proof == (f"m<=2^{bits+1} no-hit-128={tail} no-hit-{p+3}={remain}"
                     f" max={p} first-m={m}")
    print("direct and confirm agree:",proof)
    other = ROOT / "negative.log"
    if complete or (other.exists() and other.stat().st_size):
        negative = check_sieve(other)
        assert set(negative) == {-2}
        assert negative[-2][:3] == (bits,width,low)
        r,u = negative[-2][-2:]
        assert first(word(0,-u,r+2)) is None and first(word(0,-u,r+3)) == r
        print("negative maximum, magnitude, joint period exponent",r,u,max(p,r)+1)
    odd = check_sieve(ROOT / "odd.log")
    expected = {513, *range(7,125)}
    assert set(odd) <= expected
    assert all(value[:2] == (41,35) for value in odd.values())
    # 2^v q with q < 2^42 and v <= 6 was included in the direct run.
    assert (1 << 6) * ((1 << 42)-1) < (1 << (bits+1))
    if complete or set(odd) == expected:
        assert set(odd) == expected, f"missing {sorted(expected-set(odd))}"
        print("odd groups",len(odd))
        print("totals after 35/65/128/512",*[sum(value[j] for value in
              odd.values()) for j in range(2,6)])
        k,v,q = max((value[6],mode,value[7]) for mode,value in odd.items())
        print("max position, group, q",k,v,q)
        if v != 513:
            assert first(word(0,q<<v,v+k+3))==v+k
        print("sufficient q bits",max(k+1,p))
    else:
        print("partial odd-part logs",len(odd),"of",len(expected))
    inverse = ROOT / "odd-below.log"
    if complete or (inverse.exists() and inverse.stat().st_size):
        below = {key-1000:values for key,values in check_sieve(inverse).items()}
        assert set(below) <= expected
        assert all(row[:2] == (41,35) for row in below.values())
        if complete or set(below) == expected:
            assert set(below) == expected
            assert inverse.exists() and other.stat().st_size
            print("inverse totals after 35/65/128/512",*[sum(value[j] for
                  value in below.values()) for j in range(2,6)])
            z,w,bq = max((value[6],mode,value[7]) for mode,value in below.items())
            print("inverse max position, group, magnitude",z,w,bq)
            if w != 513:
                assert first(word(0,-bq<<w,w+z+3))==w+z
            print("sufficient joint q bits",max(z+1,r+1,k+1,p+1))
        else:
            print("partial inverse logs",len(below),"of",len(expected))


def check_tables():
    tables = []
    for depth,width,group in [(7,512,128),(8,640,152),(9,768,148)]:
        path = ROOT / f"signed{depth}.log"
        rows = path.read_text().splitlines()
        assert len(rows) == depth+1
        assert rows[-1].startswith(f"excluded-weight={depth} group={group} full=")
        table = []
        for i,row in enumerate(rows[:-1],1):
            level,n,p = map(int,re.findall(r"\d+",row))
            assert level == i and n>0 and 0<=p<=width-3
            table.append((n,p))
        assert table[0] == (2*width,60)
        tables.append(table)
    # Levels that are nonterminal for both widths differ only by extra copies
    # of the limiting calculation, one for every additional valuation.
    for a,b in zip(tables,tables[1:]):
        for (m,p),(n,q) in zip(a[:-1],b):
            assert p==q and n>=m and (n-m)%128==0
    if len(tables)==3:
        for (m,_),(n,_),(r,_) in zip(tables[0][:-1],tables[1],tables[2]):
            assert n-m==r-n
    print("signed table widths and common levels OK",len(tables))


def short_signed(depth, width, shape="signed", final_positive=True):
    # Direct signed modular exponentiation for each term instead of a
    # first-order coefficient recurrence. No grouping except v >= width.
    visits = [0]*(depth+1)
    maximum = [0]*(depth+1)
    jump = {}
    big = 1 << (2*width)
    step = 2 if shape == "signed" else 1
    for v in range(1, width+1):
        q = 1 << (v+width)
        def walk(h, prev, x):
            signs = (1,) if final_positive and h+1 == depth else (1,-1)
            if shape == "runs":
                signs = (1 if h % 2 else -1,)
            if shape == "ones":
                signs = (1,)
            for e in range(prev+step, (first(x >> v)+1) if h else 1):
                for sgn in signs:
                    if (e+v,sgn) not in jump:
                        jump[e+v,sgn] = pow(3, sgn << (e+v), big)
                    y = (x*jump[e+v,sgn]) % q
                    p = first(y >> v)
                    assert p is not None
                    visits[h+1] += 1
                    maximum[h+1] = max(maximum[h+1],p)
                    if h+1 < depth:
                        walk(h+1,e,y)
        walk(0,-step,205)
    rows = []
    for h in range(1,depth+1):
        rows.append(f"depth={h} nodes={visits[h]} largest-offset={maximum[h]}")
    return rows


def check_signed_prefix(depth):
    if not depth:
        return
    for n,width in [(7,512),(8,640),(9,768)]:
        limit=min(depth,n)
        rows=(ROOT/f"signed{n}.log").read_text().splitlines()
        assert rows[:limit]==short_signed(limit,width,final_positive=(limit==n))
        print("signed",n,"direct modular powers match through depth",limit)


def check_shapes(depth):
    for label,value in [('runs',5), ('ones',10)]:
        path = ROOT / f"{label}{value}.log"
        rows = path.read_text().splitlines()
        assert len(rows)==11
        assert rows[-1].startswith(f"excluded-{label}={value} group=148 full=")
        for i,row in enumerate(rows[:-1],1):
            level,n,p = map(int,re.findall(r"\d+",row))
            assert level == i and n>0 and 0<=p<=765
            bounds={'runs':[18,60,111,155,227,268,356,412,468,534],
                    'ones':[60,118,190,245,277,341,411,460,516,583]}
            assert p==bounds[label][i-1]
        if depth:
            limit=min(depth,10)
            assert rows[:limit] == short_signed(limit,768,label)
        print(label,value,"log OK, Python modular powers match through depth",min(depth,10))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--depth",type=int,default=3)
    parser.add_argument("--width",type=int,default=640)
    parser.add_argument("--complete",action="store_true",
                        help="require all odd-part logs")
    args = parser.parse_args()
    check_short()
    coverage(args.complete)
    check_tables()
    if args.depth:
        print(*short_signed(args.depth, args.width),sep="\n")
    check_signed_prefix(args.depth)
    check_shapes(args.depth)
