"""Integer certificate for carry46.md. No external numerical library is used."""
import json
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

S = 10**11             # upper values and piecewise linear potentials
T = 2**140             # trigonometric intervals
TOP = 4096             # mesh size, divisible by each mesh used below
DATA = Path(__file__).with_name('carry46-cert.json')


def ceildiv(a, b):
    return -((-a)//b)


def grid():
    """Enclose T times all real and imaginary parts using dyadic half angles."""
    c = [(T,T)]
    m = 1
    while m < TOP:
        a = []
        for j in range(2*m):
            lo,hi = c[j % m]
            u = isqrt(max(0, (T+lo)*T//2))
            v = isqrt((T+hi)*T//2)+1
            if 2*j > m and 2*j < 3*m:
                a.append((-v,-u))
            else:
                a.append((u,v))
        m *= 2
        c = a
    assert max(y-x for x,y in c) < 10**20
    return [(x,y,*c[(j-TOP//4) % TOP]) for j,(x,y) in enumerate(c)]


GRID = grid()


def mesh_upper(A, D, M):
    """F(x) = Re sum_k (A[k][0]+i A[k][1])*e(kx) / D."""
    assert TOP % M == 0
    B = [(k*(TOP//M),a,-b) for k,(a,b) in A.items() if a or b]
    values = []
    for j in range(M):
        s = 0
        for r,a,b in B:
            l,h,x,y = GRID[j*r % TOP]
            s += a*(l if a<0 else h) + b*(x if b<0 else y)
        values.append(ceildiv(s*S, D*T))
    second = sum(k*k*(abs(a)+abs(b)) for k,(a,b) in A.items())
    return values,ceildiv(5*S*second, M*M*D)


def certify(A, D, legal=False):
    # Grid of M points for the polynomial and M/2 nodes for V.
    M = TOP if legal else 512
    V = [0]*(M//2)
    values, curvature = mesh_upper(A,D,M)
    if legal:
        # Retain both ends of every permitted dyadic interval.
        for j in range(M):
            i = (j-1) % M
            if j & (j>>1) & (j>>2) and i & (i>>1) & (i>>2):
                values[j] = -10*S
    R = M//2
    best = None
    cutoff = -12985*S//100000
    for _ in range(600 if legal else 110):
        # delta >= S*F(j/M) + V(j/M) - V(2j/M) at all retained endpoints.
        Z = []
        for j,x in enumerate(values):
            z = V[j//2] if j%2 == 0 else (V[j//2]+V[(j//2+1)%R]+1)//2
            Z.append(x+z)
        W = list(map(max,Z[:R],Z[R:]))
        delta = max(x-y for x,y in zip(W,V))
        item = (delta+curvature,max(V)-min(V))
        best = min(best,item) if best is not None else item
        if legal:
            V = [(x+max(y-cutoff,0))//2 for x,y in zip(V,W)]
        else:
            V = [(x+y)//2 for x,y in zip(V,W)]
    return best


def mul(x, y):
    """x times conjugate of y, integer real and imaginary parts."""
    a,b = x
    c,d = y
    return a*c+b*d,b*c-a*d


def group(c,w,L,blocks):
    """Form the quadratic majorant and combine its off-diagonal entries."""
    I = {}
    for v in range(3):
        I[v] = [h for h in c if h % (3**v)==0 and h % (3**(v+1))!=0]
    assert sum(map(len,I.values())) == len(c)
    assert len(w)==3 and sum(w)==L and min(w)>0
    assert w[0]>=2*(w[1]+w[2]) and w[1]>=2*w[2]
    B = prod(w)
    D = 4*L*L*B
    M = defaultdict(lambda:[0,0])
    for v in I:
        for h in I[v]:
            for k in I[v]:
                a,b = mul(c[h],c[k])
                M[h,k] = [a*L*(B//w[v]),b*L*(B//w[v])]
    # Every row represents a separate absolute square.
    for block in blocks:
        indices = block['positions']
        assert len(indices) == len(set(indices))
        assert any(set(indices) <= set(g) for g in I.values())
        for row in block['rows']:
            assert len(row)==len(indices)
            for i,h in enumerate(indices):
                for j,k in enumerate(indices):
                    a,b = mul(row[i],row[j])
                    M[h,k][0] += 4*B*a
                    M[h,k][1] += 4*B*b
    diag = 0
    A = defaultdict(lambda:defaultdict(lambda:[0,0]))
    for (h,k),(a,b) in M.items():
        assert M[k,h] == [a,-b]
        if h==k:
            diag += a
            continue
        s = gcd(h,k)
        p,q = h//s,k//s
        assert p%3 and q%3
        if abs(p)>abs(q):
            p,q,b = q,p,-b
        if p<0:
            p,q,b = -p,-q,-b
        A[p,q][s][0] += a
        A[p,q][s][1] += b
    return diag,A,D


def main():
    d = json.loads(DATA.read_text())
    L,w = d['scale'],d['weights']
    f = {h:(a,b) for h,a,b in d['fourier']}
    assert all(1<=h<=35 and h%2==1 for h in f)
    assert sum(abs(a)+abs(b) for a,b in f.values()) <= 2*L
    c = dict(f)
    c.update({-h:(a,-b) for h,(a,b) in f.items()})
    diag,A,D = group(c,w,L,d['gram'])
    assert all(type(x) is int for x in (L,diag,D,*w)) and L>0
    for P in [f,*A.values()]:
        assert all(type(k) is type(a) is type(b) is int for k,(a,b) in P.items())
    u,dv = certify({h:(-a,-b) for h,(a,b) in f.items()},L,True)
    print('lower test at legal inputs',-u,'/ S, span',dv,'/ S')
    print('groups',len(A),'scale S',S)
    U,dw = ceildiv(diag*S,D),0
    for P in A.values():
        u1,dw1 = certify(P,D)
        U += u1
        dw += dw1
    print('upper test at all inputs',U,'/ S, sum of spans',dw,'/ S')
    assert -u*100000 >= 12983*S and dv <= S
    assert U*10000 <= 7887*S and dw <= S
    J = 4096
    assert F(12983,100000)-F(1,J)-F(1,50000) > 0
    assert 47*(F(12983,100000)-F(1,J)-F(1,50000))**2 > F(7887,10000)+F(1,J)
    print('All inequalities passed.')


if __name__=='__main__':
    main()
