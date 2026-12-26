"""The restricted first moment uses the same certified weights as moment1.
Verify the survival bound by integer dynamic programming. Run
moment_certificate.py separately for the one-step Hermitian inequalities.
"""
from pathlib import Path
from fractions import Fraction as F
from random import Random
from arithmetic_checks import check


def survive():
    p=[int(s.split()[0]) for s in Path(__file__).with_name("moment1.txt").read_text().splitlines()]
    q=10**8
    n=len(p)
    check(n==8192 and all(0<a<q for a in p))
    v=[(1,1,1,0)]*n
    for _ in range(20):
        new=[]
        for i,a in enumerate(p):
            b=q-a
            l,r=v[i//2],v[(i+n)//2]
            new.append(tuple(max(a*l[0]+b*r[j],a*l[j]+b*r[0]) for j in (1,2,3))+(0,))
        old,v=v,new
    check(all(0<10000*x<=9612*q*y for t,u in zip(v,old) for x,y in zip(t[:3],u[:3])))
    check(F(6312,1000)**500*F(9612,10000)**500 < 2**1301)
    check(2+F("0.3293")+F("0.301")-3*F("0.87914") < -F("0.007"))
    print("24,576 restricted tree inequalities at depth 20 verified.")


def windows():
    rng=Random(20261219)
    count=0
    for k in range(1,11):
        M=1<<k
        for w in sorted(set([k,max(k,3),2*k+1,90])):
            W=1<<w
            if w<3: continue
            for _ in range(10):
                g=1+W*rng.randrange(1,10**6,2)
                initial=rng.randrange(1,10**9,2)
                mod=W*W*M*M
                C=(pow(g,M,mod)-1)//(W*M)
                check(C%2==1)
                A=initial%W
                seen=set()
                for u in range(M):
                    x=initial*pow(g,u,mod)%mod
                    a=x//W%M
                    b=x//(W*M)%M
                    seen.add(a)
                    for j in [0,1,2,rng.randrange(M),M-1]:
                        y=initial*pow(g,u+M*j,mod)%mod
                        check(y//W%M==a)
                        check(y//(W*M)%M==(b+C*A*j)%M)
                        check(y//(W*W*M)%M==(x+(C*A+C*a*W)*W*M*j)//(W*W*M)%M)
                        count+=1
                check(len(seen)==M)
    print(f"Three separated windows checked on {count} inputs.")


if __name__=="__main__":
    survive()
    windows()

