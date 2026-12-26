"""Exact checks for the high- and low-digit estimates in dualphase.tex.
The finite Fourier identities are regression tests. No m-range is searched.
Run in the checks directory with Python 3.9 or later.
"""
from arithmetic_checks import check, legal, ln_bounds
from fractions import Fraction as F
from collections import Counter
from random import Random


def margins():
    lo,hi = F("1.839286755214"),F("1.839286755215")
    check(lo**3 < lo**2+lo+1 and hi**3 > hi**2+hi+1)
    s=F("0.8791464216")
    b=F("0.8791464217")
    check(ln_bounds(lo)[0]>s*ln_bounds(2)[1])
    check(ln_bounds(hi)[1]<b*ln_bounds(2)[0])
    eta=F("0.38045")
    slope=F("0.8175")
    p=F(3,2)
    check(1-p*(b-eta)>F(1,4))
    check(1+2*s>F("2.5202"))
    check((F("2.5202")-s)/4-p*eta < -F("0.16"))
    check(F("0.121")*(1-slope)-F("0.16")*(2*slope-1) < -F("0.079"))
    check(F("0.025")<F("0.079")*F(3,4))
    check((1-slope)*(1-s)*F(3,4)<F("0.025"))
    check(s-eta-(1-s)/3-slope*(1-s/2)>F("0.00026"))
    check(F("0.00025")/(2+slope)>F("0.00005"))
    for bound in [s,b]:
        g=1-(1+slope/2)*(1-bound)
        check(F("0.82974752")<g<F("0.82974753"))
    print("Rational bounds for the exponents in the two projections verified.")


def gauss():
    rng=Random(92411)
    cases=0
    for k,r in ((3,1),(4,2),(5,2),(5,3),(6,3)):
        Q,R=1<<k,1<<r
        q=Q*Q*R
        for sign in (0,q//2):
            c=4*rng.randrange(1,q//4,2)
            # chi(5) = zeta_q**c, chi(-1) = zeta_q**sign.
            x=1
            chi={}
            for i in range(q//4):
                chi[x]=i*c%q
                chi[q-x]=(i*c+sign)%q
                x=5*x%q
            check(len(chi)==q//2 and x==1)
            C=(chi[1+Q]//Q)*pow(1-Q//2,-1,Q*R)%(Q*R)
            check(C%2==1)
            for n in range(Q*R):
                check(chi[1+Q*n]==Q*C*(n-Q//2*n*n)%q)
            for trial in range(6):
                a=rng.randrange(1,Q,2)
                h=rng.randrange(1,q,2)
                z=C*h*pow(a,-1,Q)%Q
                B=[b for b in range(R) if (legal(b) if trial==0 else rng.randrange(2))]
                # Work in the cyclotomic ring, with the basis of size q/2.
                diff=Counter()
                def add(t,n):
                    t%=q
                    diff[t%(q//2)]+=n if t<q//2 else -n
                for b in B:
                    for u,val in chi.items():
                        add(h*(chi[a+Q*b]-val)+u,1)
                    for w in range(R):
                        t=z+Q*w
                        add(-h*chi[t]+t*(a+Q*b),-Q)
                check(not any(diff.values()),k,r,h,z)
                cases+=1
    print(f"Gauss identities in exact cyclotomic arithmetic: {cases}.")


def collisions():
    total=pairs=0
    rng=Random(5425)
    for k in range(3,10):
        for r in range(1,k-1):
            Q,R=1<<k,1<<r
            M=1<<(r//2)
            for C in (1,-3,rng.randrange(1,Q*R,2)):
                hits=set()
                for z in range(1,Q,2):
                    U=C*pow(z,-1,Q*R)%(Q*R)
                    V=-C*pow(z*z,-1,2*R)%(2*R)
                    f=[(U*w+Q//2*V*w*w)%(Q*R) for w in range(R)]
                    for w in range(R):
                        for w1 in range(w):
                            d=w-w1
                            E=d&-d
                            l=d//E
                            u=(f[w]-f[w1]+Q*R//2)%(Q*R)-Q*R//2
                            pairs+=1
                            if abs(u)>Q//2: continue
                            total+=1
                            check(u%E==0)
                            u//=E
                            v=z+(Q//2)*(w+w1)
                            mod=Q*R//E
                            check(u%2==1 and abs(u)<=Q//(2*E))
                            check((u*v-C*l)%mod==0)
                            if E<M:
                                code=(E,u,l,v)
                                check(code not in hits)
                                hits.add(code)
                                fixed=(v-Q//2*(E==1))%Q
                                check(fixed==z)
                                P=M//E
                                check(abs(l-P*(w//M-w1//M))<P)
                                check(0<=v-(Q//2)*M*(w//M+w1//M)<2*Q*M)
    print(f"All {pairs} pairs tested, {total} nontrivial collisions and their projection identities verified.")


if __name__=="__main__":
    margins()
    gauss()
    collisions()

