"""Integer-only grid proof of the L^1 certificate.  See product.md.

The trigonometric polynomials are in norm.txt.  Coefficients before clearing
denominators are scaled by 10^10.  No floating-point routine is needed.
"""
from pathlib import Path
from math import isqrt
from fourier import Pol, idx, mm

if not __debug__:
    raise RuntimeError("Run without -O.")

S = 10**10
N = 1 << 15
U = 1 << 96
FFT_ERROR = 100 * N**3
assert N >= 4 and N == 1 << (N.bit_length()-1) and 1000*N**4 < U


def roots():
    # Half angles down from pi/2.  Errors are in units of 1/U.
    c = 0
    q = 4
    while q < N:
        s = isqrt(U*(U-c)//2)
        c = isqrt(U*(U+c)//2)
        q *= 2
    seq = []
    x, y = U, 0
    for j in range(N//2):
        seq.append((x,y))
        x,y = (c*x-s*y)//U,(c*y+s*x)//U
    assert abs(x+U)+abs(y) < 8*N*N
    return seq


def bit_reversal():
    rev = [0]
    while len(rev) < N:
        rev = [2*i for i in rev]+[2*i+1 for i in rev]
    return rev


W, rev = roots(),bit_reversal()


def grid(f, scale):
    # Radix-2 butterflies with a positive exponential.
    assert sum(map(abs,f.values())) <= scale and max(map(abs,f)) < N//2
    x, y = [0]*N, [0]*N
    for k,v in f.items():
        x[rev[k%N]] = (v*U)//scale
    half = 1
    while half < N:
        w = W[::N//(2*half)]
        for i in range(0,N,2*half):
            for j,(a,b) in enumerate(w,i):
                k = j+half
                r = (a*x[k]-b*y[k])//U
                s = (a*y[k]+b*x[k])//U
                x[k], y[k] = x[j]-r,y[j]-s
                x[j] += r
                y[j] += s
        half *= 2
    return list(zip(x,y))


def grid_proof(name, M):
    n = len(M)
    assert n in (1,3)
    for i in range(n):
        for j in range(n):
            assert M[i][j] == M[j][i].conj()
    entries = [M[i][j] for i in range(n) for j in range(i,n)]
    scale = max(sum(map(abs,f.values())) for f in entries)
    curvature = max(sum(k*k*abs(v) for k,v in f.items()) for f in entries)
    error = n*(FFT_ERROR + 1 + (5*U*curvature)//(N*N*scale))
    for data in zip(*(grid(f,scale) for f in entries)):
        if n == 1:
            assert abs(data[0][1]) <= FFT_ERROR and data[0][0] > error
            continue
        (a,r),(b,c),(d,e),(f,s),(g,h),(i,t) = data
        assert max(abs(r),abs(s),abs(t)) <= FFT_ERROR
        a,f,i = a-error,f-error,i-error
        # The upper triangle is (a,b+ic,d+ie ; f,g+ih ; i).
        det2 = a*f-b*b-c*c
        det3 = (i*det2 - a*(g*g+h*h) - f*(d*d+e*e)
                + 2*((b*g-c*h)*d+(b*h+c*g)*e))
        assert a > 0 and det2 > 0 and det3 > 0
    print(name, "grid", N, "margin numerator", error, "denominator", U,flush=True)


def check():
    data = [list(map(int,x.split())) for x in
            Path(__file__).with_name("norm.txt").read_text().splitlines()]
    p, coeff = data[0], data[1:]
    assert len(p)==192 and len(coeff)==577 and all(len(r)==9 for r in coeff)
    P = Pol({s*(2*j+1):v for j,v in enumerate(p) for s in (-1,1)})
    assert P.negate_arg() == (-1)*P
    grid_proof("w", [[S+P]])
    def entry(i,j):
        return Pol({k:coeff[abs(k)][3*i+j if k>=0 else 3*j+i]
                    for k in range(1-len(coeff),len(coeff))})
    D = [[entry(i,j) for j in idx] for i in idx]
    grid_proof("D", D)
    z, one, zero = Pol({1:1}), Pol({0:1}), Pol()
    A = [[one,z,zero],[one,zero,z],[one,zero,zero]]
    adj = [[A[j][i].conj() for j in idx] for i in idx]
    M = mm(adj,mm(D,A))
    common = 2*157788*(S*S+(-1)*P*P)
    def diff(i,j):
        B = (S+(-1)*P)*M[i][j]
        return common*D[i][j].square_arg() - 100000*S*(B+B.negate_arg())
    # Only the upper triangle is needed for the grid checks.
    E = [[None]*3 for _ in idx]
    for i in idx:
        for j in range(i,3):
            E[i][j] = diff(i,j)
            E[j][i] = E[i][j].conj()
    grid_proof("cleared difference",E)
    assert 157788**500 < (1<<329)*100000**500
    print("OK")


if __name__ == "__main__":
    check()
