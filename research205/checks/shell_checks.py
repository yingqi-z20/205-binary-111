"""Exact finite checks for the shell argument, sharp examples and the folding family.

Use Python 3.10 or later without -O.  All paths are independent of external data.
No exponents of the original conjecture are searched.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import prod, factorial, comb
from itertools import product
from random import Random
from bisect import bisect_right

rng = Random(205_111)
INF = 10**12

def val(x,p):
    if x == 0:
        return INF
    a=0
    while x % p == 0:
        x //= p
        a += 1
    return a

def gp(p,u):
    b,j=1,0
    while b*p <= u:
        b*=p
        j+=1
    return j+F(u-b,(p-1)*b)

def capacity_update():
    tested=0
    for p in [2,3,5,7,11]:
        qo=[0]
        for j in range(1,3001):
            qo.append(qo[-1]+1+val(j,p))
        for _ in range(20000):
            A=rng.randrange(120)
            T=A+rng.randrange(301)
            M=p**rng.randrange(6)
            H=min(A+1,bisect_right(qo,T),M)
            n=rng.randrange((p-1)*H+12)
            U=min(A+n+1,bisect_right(qo,T+A+n),p*M)
            inc=min(n,(p-1)*H)
            assert U>=H+inc
            assert gp(p,U)-gp(p,H)>=F(inc,(p-1)*H)
            tested+=1
    print("shell recurrence",tested)

def valuation_on_grid(f,x,p,L,a):
    # f is stored in ascending order in the variable z.
    t=[sum(f[i]*comb(i,j)*x**(i-j) for i in range(j,len(f))) for j in range(len(f))]
    if t[0]==0:
        return
    def ev(z):
        y=0
        for c in reversed(f):
            y=y*z+c
        return y
    # Each side root count is the *smallest* index attaining the Gauss norm
    # in variable T when z=x+p^k(c+T), i.e. the count in the open ball.
    counts=[0]*L
    for k in range(L):
        for c in range(1,p):
            y=x+c*p**k
            weights=[k*j+val(sum(f[i]*comb(i,j)*y**(i-j) for i in range(j,len(f))),p)
                     for j in range(len(f))]
            counts[k]+=weights.index(min(weights))
    b=val(t[0],p)
    acc=[0]*L
    for r in range(1,p**L):
        if val(ev(x+r+a[r]*p**L),p)>b:
            acc[val(r,p)]+=1
    total=F(0)
    for k in reversed(range(L)):
        A=sum(counts[k+1:])
        T=sum((j-k)*counts[j] for j in range(k+1,L))
        M=p**(L-1-k)
        h=1
        while h+val(factorial(h),p)<=T:
            h+=1
        rate=F(acc[k],(p-1)*M)
        assert rate<=min(1,F(counts[k],(p-1)*min(A+1,h,M)))
        total+=rate
    assert sum(counts)<=len(f)-1
    assert total<=gp(p,1+sum(counts))

def grids():
    tested=0
    for p,L in [(2,4),(3,3),(5,2),(7,2)]:
        for _ in range(750):
            x=rng.randrange(-9,10)
            f=[rng.randrange(-15,16)*p**rng.randrange(12)
               for _ in range(rng.randrange(2,12))]
            a=[rng.randrange(-5,6) for j in range(p**L)]
            valuation_on_grid(f,x,p,L,a)
            tested+=1
        for f in product(range(-2,3),repeat=4):
            if f[0]:
                valuation_on_grid(f,0,p,L,[0]*p**L)
                tested+=1
    print("grid checks on polynomials",tested)

def sharp():
    tests=0
    for p,Lmax in [(2,8),(3,5),(5,3),(7,3)]:
        for L in range(1,Lmax+1):
            for t in range(1,L+3):
                q,r=divmod(L,t)
                spans=[q]*(t-r)+[q+1]*r
                lo=0
                ds=[]
                roots=[]
                for l in spans:
                    if l:
                        last=(lo+l==L)
                        roots.append([j*p**lo for j in range(1,p**l+last)])
                        ds.append(p**l-1)
                    lo+=l
                assert sum(gp(p,d+1) for d in ds)==L
                assert sum(map(len,roots))==1+(t-r)*(p**q-1)+r*(p**(q+1)-1)
                assert len(set(sum(roots,[])))==sum(map(len,roots))
                assert prod(len(a)+1 for a in roots)>p**L
                # Compute all gains exactly, then find exponents meeting precision 23.
                H=23
                rows=[]
                for y in range(1,p**L+1):
                    gain=[sum(val(y-j,p)-val(j,p) for j in a) for a in roots]
                    idx=next(i for i,v in enumerate(gain) if v>0)
                    assert all(v==0 for v in gain[:idx])
                    rows.append((idx,gain))
                amps=[0]*len(roots)
                for i in reversed(range(len(amps))):
                    amps[i]=max([1]+[max(1,H-sum(x*y for x,y in zip(amps,gain)))
                                    for idx,gain in rows if idx==i])
                assert all(sum(x*y for x,y in zip(amps,gain))>=H for idx,gain in rows)
                tests+=1
    print("sharp partitions",tests)

def times(f,g):
    a=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        if x:
            for j,y in enumerate(g):
                if y:
                    a[i+j]+=x*y
    return a

def folded():
    tested=0
    for s in range(1,9):
        A,B=[0,3],[1]
        events=defaultdict(list)
        for i in range(1,s+1):
            U,V=times(A,A),times(B,B)
            B=times(A,B)
            A=U[:]
            h=2**(s-i+1)
            for j,c in enumerate(V):
                A[j]-=3**h*c
            assert len(A)==2**i+1 and len(B)+1==len(A)
            va=[val(c,3) for c in A]
            for k in range(2**s-1):
                w=[a+j*k for j,a in enumerate(va)]
                b=min(w)
                idx=[j for j,c in enumerate(w) if c==b]
                if len(idx)>1:
                    assert len(idx)==2 and idx[1]-idx[0]==2
                    signs=[A[j]//3**va[j]%3 for j in idx]
                    assert sum(signs)==3
                    events[k].append(i)
        assert len(events)==2**s-1
        for k in range(2**s-1):
            assert events[k]==[s-val(k+1,2)]
            tested+=1
    print("folded valuations verified by initial forms",tested)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions are required")
    capacity_update()
    grids()
    sharp()
    folded()
    print("all shell checks passed")
