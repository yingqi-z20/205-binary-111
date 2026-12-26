"""Regression checks for alias.tex. These do not take samples of m as evidence.
The proof uses all sizes, not just the cases tested here.
"""
from random import Random
from collections import defaultdict, Counter
from arithmetic_checks import check, legal
from uniform_checks import margins

def vecadd(u, v):
    return (u[0]+v[0],u[1]+v[1])

def scale(k, v):
    return (k*v[0],k*v[1])

def det(u,v):
    return u[0]*v[1]-u[1]*v[0]

def quot(v,k):
    return v[0]//k,v[1]//k

def triangular(rng):
    a,b=(1,0),(0,1)
    for _ in range(5):
        a=vecadd(a,scale(rng.randint(-10,10),b))
        b=vecadd(b,scale(rng.randint(-10,10),a))
    check(det(a,b)==1)
    return a,b

def carry():
    rng=Random(979343)
    solved,energy,coll=0,0,0
    for h0 in range(1,9):
        L=2**h0
        legal_t=[t for t in range(L) if legal(t)]
        for l in (2*h0,2*h0+1):
            M=1<<l
            for _ in range(3 if h0<=7 else 1):
                H,V=rng.randrange(-4*M,4*M),rng.randrange(-4*M,4*M)*2+1
                a,b=triangular(rng)
                p1=vecadd(a,scale(-H,b))
                p2=scale(-V,b)
                def P(x):
                    return vecadd(scale(x,p1),scale(x*x,p2))
                def W(x):
                    return quot(P(x),M)
                def der(x):
                    return vecadd(p1,scale(2*x,p2))
                x0=rng.randrange(M//L)
                A=der(x0)
                check(det(A,p2)==-V)
                xs={t:x0+M//L*t for t in legal_t}
                D={t:det(A,W(x)) for t,x in xs.items()}
                DD=defaultdict(set)
                for t,x in xs.items():
                    U=vecadd(W(x),scale(-(M//L**2)*t*t,p2))
                    check(U==quot(vecadd(P(x0),scale((M//L)*t,A)),M))
                    for z in legal_t:
                        nz=(D[t]-D[z])+V*(M//L**2)*(t*t-z*z)
                        DD[t-z].add(nz)
                        energy+=1
                check(max(map(len,DD.values()))<=4)
                for j in range(1,h0+2):
                    R=2**j
                    mins=defaultdict(set)
                    for t in legal_t:
                        for z in legal_t:
                            dt=t-z
                            if dt==0 or (D[t]-D[z])%R: continue
                            mod=max(1,R//(4*(dt&-dt)))
                            mins[dt].add(z%mod)
                            coll+=1
                    check(all(len(v)<=4 for v in mins.values()))
                for v in range(h0):
                    E=1<<v
                    T=L//E
                    for z in range(240):
                        t=rng.choice(legal_t)
                        x=xs[t]
                        xprime=(x0+E*(1+2*rng.randrange(M)))%M
                        y,yy=rng.randrange(2*M),rng.randrange(2*M)
                        # Recover e from the two original positions, including arbitrary
                        # multiples of M^2 after the integral change of basis.
                        vec=vecadd(P(x+M*y),scale(-1,P(xprime+M*yy)))
                        vec=vecadd(vec,scale(M*M,(rng.randrange(-99,99),rng.randrange(-99,99))))
                        low=vecadd(P(x),scale(-1,P(xprime)))
                        off=vecadd(vec,scale(-1,low))
                        check(scale(M,quot(off,M))==off)
                        e=vecadd(quot(off,M),vecadd(W(x),scale(-1,W(xprime))))
                        U=vecadd(e, vecadd(scale(-1,W(x)),W(xprime)))
                        expected=vecadd(scale(y,der(x)),scale(-yy,der(xprime)))
                        check(all((uu-rr)%M==0 for uu,rr in zip(U,expected)))
                        G=det(vecadd(e,W(xprime)),A)
                        check((D[t]+G)%(2*E)==0)
                        beta=pow(V*((x0-xprime)//E),-1,T)
                        result=beta*(D[t]//(2*E)-((-G)//(2*E)))-det(U,p2)*pow(V,-1,T)
                        check((result-y)%T==0)
                        solved+=1
    print(f"Verified {solved} bilinear congruences, {energy} ordered pairs, {coll} fibre collisions.")

def alias_shift():
    total=0
    for r in range(2,11):
        k=r+1
        Q,R=2**k,2**r
        for v in range(r):
            E=2**v
            for u in range(k):
                for i in (-17,-2,1,48):
                    for d1 in (-3,1,5):
                        unit=d1-i*Q*R//(E*(1<<u))
                        check(unit%2==1)
                        for a in range(1,min(Q,32),2):
                            b=205*pow(a,-1,Q//2)%(Q//2)
                            check((d1-unit)*b*E*(1<<u)==i*Q*R*b)
                            total+=1
    print(f"Verified {total} moving-frequency identities.")

if __name__=="__main__":
    margins()
    carry()
    alias_shift()

