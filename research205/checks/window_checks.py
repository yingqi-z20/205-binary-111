"""Construct and verify the lower bound in the affine-window theorem.
Also check the shifted-grid identity in the entropy proof. Python 3.10+, no packages.
"""
from itertools import product
from random import Random
from math import log
from binomial_checks import legal

rng=Random(31205206)

def shifted():
    for n in range(4,13):
        Q=1<<n
        u=Q//16
        for a in range(u):
            for t in [1,3,7,9,15]:
                s=0
                for j in range(16):
                    x=(a+j*u*t)%Q
                    s+=max(0,u-min(x,Q-x))
                assert s==u
    print("shifted 16-point grid OK")

def difference(d):
    if d<0:
        return difference(-d)[::-1]
    x=0
    y=0
    j=0
    while d:
        if d%2:
            v=1 if d%4==1 else -1
            if v==1:
                x+=1<<j
            else:
                y+=1<<j
            d-=v
        d>>=1
        j+=1
    return x,y

def construct(r,W):
    k=len(W)
    h=r-1
    A=[1]
    Y=[-w for w in W]
    steps=0
    while h//(k+1)>=3:
        d=h//(k+1)
        b=h-d+1
        mask=(1<<h)-1
        # Deterministically find a short simultaneous multiple. For very
        # large test parameters decrease the search with tailored W's.
        history={}
        for v in range(1+(1<<(k*d))):
            values=[(v*w)&mask for w in W]
            key=tuple(z>>(h-d) for z in values)
            if key in history:
                v0,old=history[key]
                u=v-v0
                break
            history[key]=v,values
        else:
            raise AssertionError("pigeonhole")
        for j,w in enumerate(W):
            D=values[j]-old[j]
            x,y=difference(D)
            assert (D-u*w)&mask==0 and x-y==D
            assert max(x,y)<1<<b
            assert not (x&(x>>1) or y&(y>>1)) and x!=y
            Y[j]+=y<<(r-h)
        A+=[z+(u<<(r-h)) for z in A]
        h=d-1
        steps+=1
    A+=[z+(1<<(r-1)) for z in A]
    A=sorted(z%(1<<r) for z in A)
    assert len(set(A))==len(A)==2**(steps+1)
    assert len(A)*4>=2**log(r,k+1)-1e-9 and r<=(k+1)**(steps+3)
    assert all(z%2 and all(legal((w*z+y)%(1<<r)) for w,y in zip(W,Y)) for z in A)
    return steps

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError('assertions required')
    shifted()
    best=0
    for r in list(range(2,21)):
        for k in range(1,6):
            for _ in range(12):
                W=[2*rng.getrandbits(r-1)+1 for j in range(k)]
                best=max(best,construct(r,W))
    for r in (40,93,205,2050,10101):
        for k in (1,2,4,13,43,117):
            W=[(s*411+1)|1 if s%2 else (2**r-((s*521+1)|1)) for s in range(k)]
            best=max(best,construct(r,W))
    print("simultaneous signed-digit construction OK, up to",best,"levels")
