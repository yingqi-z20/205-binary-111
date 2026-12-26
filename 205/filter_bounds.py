"""Verify the rational scalar weights, then pass Laurent polynomials to filter_matrix.

Use Python >=3.10, assertions on. Only the standard library and local parity.py.
The input tables need not be optimal. Every inequality is checked from scratch.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
from subprocess import run
from parity import N, U, roots, pmul

if not __debug__:
    raise RuntimeError("Run without -O")
ROOT = Path(__file__).resolve().parent
D, W, SCALE = 508, 1 << 44, 1 << 26
assert (N, U) == (1024, 1 << 96)
UNIT = 1 << 32
ALPHA = [(F('.8791464'), F('.8791465')), (F('.8914999'), F('.8915001'))]
# Upper bounds for 3+2p log_2 R-4p alpha, times 10^5.
TARGETS = [
    {(15, 1):84030, (15, 2):86333, (15, 3):97576, (20, 4):33816,
     (20, 5):36191, (18, 4):51180, (18, 5):51876},
    {(20, 0):9769, (20, 4):23362, (20, 5):26490,
     (18, 0):30324, (18, 4):38820, (18, 5):39899},
]


def ln(x):
    # atanh series at (x-1)/(x+1) for 1 <= x <= 2
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    w = z
    s = 0
    for i in range(21):
        s += 2*w/(2*i+1)
        w *= z*z
    return s, s+2*w/(43*(1-z*z))


def log2(x):
    lo, hi = ln(x)
    a, b = ln(F(2))
    return lo/b, hi/a


def dictionary(soft, words):
    assert words[:3] == [(1,0,SCALE), (2,1,SCALE), (3,3,SCALE)]
    h = max(d for d,_,_ in words)
    assert h == (10 if soft else 3)
    assert len({(d,x) for d,x,w in words}) == len(words)
    assert all(1 <= d <= h and 0 <= x < 1 << (d-1) and 0 < v <= SCALE
               for d,x,v in words)
    upper = {}
    for d, x, v in words[3:]:
        hit = x & (x >> 1) & (x >> 2)
        assert hit
        pos = (hit & -hit).bit_length()-1
        assert pos <= d-4
        for y in range(1 << (h-3-pos)):
            # Align the first 111 of the tile with bit h-3, allow arbitrary
            # bits on either side, including positions outside the input.
            t = y + (x << (h-3-pos))
            length = h-3-pos+d
            for z in range(1 << (2*h-3-length)):
                key = t + (z << length)
                upper[key] = upper.get(key, 0) + v
    assert max(upper.values(), default=0) <= SCALE
    L, H = UNIT, 2*UNIT
    while H-L > 1:
        mid = (H+L)//2
        root = F(mid, UNIT)
        if sum(F(w, SCALE)/root**d for d,x,w in words) > 1:
            L = mid
        else:
            H = mid
    lo, hi = ALPHA[soft]
    assert lo < log2(F(L,UNIT))[0] and log2(F(H,UNIT))[1] < hi
    print('dictionary',soft,'tiles',len(words),'root in',L,H,'/2^32',
          'overlap',max(upper.values(),default=0),'/',SCALE,flush=True)


def power(f, k):
    t = [1]
    for _ in range(k):
        t = pmul(t, f)
    return t


def nonnegative(c, depth):
    # Homogeneous c on two nonnegative variables, restrict to x+y=1.
    # In the Bernstein basis, bisect at the midpoint by de Casteljau.
    n = len(c)-1
    def prove(b, k):
        if min(b) >= 0:
            return True
        if k == 0 or b[0] < 0 or b[-1] < 0:
            return False
        left, right = [b[0]<<n], [b[-1]<<n]
        for j in range(n-1,-1,-1):
            b = [v+w for v,w in zip(b,b[1:])]
            left.append(b[0]<<j)
            right.append(b[-1]<<j)
        return prove(left,k-1) and prove(right[::-1],k-1)
    return prove([v*factorial(i)*factorial(n-i) for i,v in enumerate(c)],depth)


def interval(P, A, B, M):
    # P((A*u+B*v)/(M*u+M*v)) times (M*u+M*v)^n
    n = len(P)-1
    c = [0]*(n+1)
    for k,v in enumerate(P):
        if not v:
            continue
        a = pmul(power([A,B],k),power([M,M],n-k))
        for j,w in enumerate(a):
            c[j] += v*w
    return nonnegative(c,40)


def scalar(p, code, a, b):
    a, b = sorted((a,b))
    if code == 3:
        assert p == 15
        # s=(1+z)^2, t=(1-z)^2, z in [0,1]. For z*z<=1/2
        # the eighth power of the envelope is 1+7z^4+z^8,
        # otherwise it is (5/9)(1+z^2)^4.
        c = power([a+b,2*(a-b),a+b],4)
        u = c.copy()
        for i,t in enumerate([1,7,1]):
            u[4*i] -= t*(2*W)**4
        v = [9*x-5*y*(2*W)**4 for x,y in zip(c,power([1,0,1],4))]
        assert 2*7071067**2 < 10**14 < 2*7071068**2
        assert interval(u, 0,7071068,10**7)
        assert interval(v,7071067,10**7,10**7)
        return
    e, m = {15:(1,2), 20:(2,3), 18:(3,5)}[p]
    u, v = {0:(0,1), 1:(1,1), 2:(7,5), 4:(5,7), 5:(4,5)}[code]
    # s=x^m, t=y^m. Test ((x^e+y^e)^4+tau*(x^e-y^e)^4)/16
    # <= ((a*x^m+b*y^m)/(2W))^(2p/15).
    l, r = 2*p, 15
    from math import gcd
    g = gcd(l,r)
    l //= g
    r //= g
    f = [0]*(4*e+1)
    for i in range(5):
        f[i*e] = comb(4,i)*(v+(-1)**i*u)
    c = [-x*(2*W)**l for x in power(f,r)]
    for i in range(l+1):
        c[m*i] += (16*v)**r*comb(l,i)*a**(l-i)*b**i
    assert nonnegative(c,48), (p,code,a,b)


def kernel():
    window = list(map(int, (ROOT/'kernel-window.txt').read_text().split()))
    assert len(window) == D+1 and any(window)
    return [sum(x*y for x,y in zip(window,window[j:])) for j in range(D+1)]


def coefficients(x, z, k):
    assert all(0 < a <= 8*W for a in x) and len(x) == N
    assert all(x[j] == x[-j] for j in range(N))
    # |z_i/U - cos(2pi*i/N)| < 10*N^3/U. After scaling to W
    # the error is < 1, as |k_j|<=k_0. A floor adds at most 1.
    assert 8*W*10*N**3 < U
    out = []
    for j in range(D+1):
        num = k[j]*sum(v*z[(i*j)%N] for i,v in enumerate(x))
        out.append(num//(N*U*k[0]))
    out[0] += 2*(2*D+1)
    assert sum(map(abs,out))*2 < 64*W
    return out


def verify(soft,program,select):
    z = [x for x,y in roots()]
    k = kernel()
    file = ROOT/('filter-soft.txt' if soft else 'filter-hard.txt')
    it = iter(map(int, file.read_text().split()))
    assert next(it) == soft
    n, count = next(it), next(it)
    rd = lambda r: [next(it) for _ in range(r)]
    words = [tuple(rd(3)) for _ in range(n)]
    dictionary(soft, words)
    seen = set()
    inp = []
    for _ in range(count):
        p,code,b = rd(3)
        key = (p,code)
        assert key not in seen
        seen.add(key)
        assert UNIT//2 < b < UNIT
        R = F(UNIT,b)
        bound = 3 + F(2*p,15)*(log2(R)[1]-2*ALPHA[soft][0])
        assert bound < F(TARGETS[soft][key],100000), (soft,key,float(bound))
        row = rd(N//2+1)
        x = row + row[-2:0:-1]
        if select and key != select:
            continue
        for i in range(N//4+1):
            scalar(p,code,x[i],x[i+N//2])
        a = coefficients(x,z,k)
        inp.append((p, code, b, a))
        print('scalar',soft,p,code,'exponent <',TARGETS[soft][key],'/10^5',flush=True)
    assert seen == TARGETS[soft].keys() and next(it,None) is None
    if program and inp:
        items = [n, len(inp), D]
        for w in words:
            items.extend(w)
        for p, code, b, a in inp:
            items.extend([p,code,b,*a])
        run([str(program.resolve())],input=(' '.join(map(str,items))+'\n').encode(),check=True)


if __name__=='__main__':
    ap = ArgumentParser()
    ap.add_argument('--program',type=Path)
    ap.add_argument('--select',type=int,nargs=2)
    ap.add_argument('--filter',type=int,choices=(0,1))
    cfg = ap.parse_args()
    for s in [0,1]:
        if cfg.filter is None or s == cfg.filter:
            verify(s,cfg.program,tuple(cfg.select) if cfg.select else None)
