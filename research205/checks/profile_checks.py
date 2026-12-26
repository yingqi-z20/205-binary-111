"""Small exact tests of the two unit factors in profile.tex."""
from arithmetic_checks import check, legal
from fractions import Fraction as F
from math import gcd
from collections import defaultdict


def exponents():
    for s in [F(".8791464216"),F(".8791464217")]:
        optimum=(s-F(".5"))/(F("1.5")-s)
        check(F(".61068")<optimum<F(".61069"))
        for u,low,high in [(F(".5"),F(".32"),F(".63")),(F(".61"),F(".609"),F(".6105"))]:
            for a in (low,high):
                check(2*u<1+a)
                check(u-(s-F(".5"))*(1+a)+s*max(a-u,0)<-F(".00004"))
    print('Conditional lengths and limit checked.')


def low_restriction():
    cases=0
    for m in range(2,10):
        M=1<<m
        for E in (1<<v for v in range(m)):
            n=M//E
            for V,q,c,H,x in [(1,2,1,3,0),(-31,6,5,-9,1),(19,10,13,0,37)]:
                hits={j*(q*(V*(2*x-E*j)+H)+c)%n for j in range(n)}
                check(len(hits)==n)
                cases+=1
    print(f'Low-block permutations checked: {cases}.')


def high_separation():
    used=tau=0
    for r in range(5,11):
        R=1<<r
        M=1<<(r//2)
        # theta = c/q + error/denominator. Use exact arithmetic.
        denominator=256*R
        for V,q,c,H in [(1,2,1,0),(9,4,1,7),(-5,8,5,-13),
                        (11,6,5,12),(15,2,1,8)]:
            if 2*q*denominator+2*M*M*q>=M*denominator: continue  # determinant bound below one
            for error in (-1,1):
                DD=denominator*q
                theta=denominator*c+q*error
                for E in (1<<v for v in range(r//2)):
                    table=defaultdict(set)
                    for l in range(1,R//E,2):
                        # reduction mod 2R/E at odd l
                        d0=-(theta*l//DD)
                        for d in range(d0-1,d0+2):
                            if abs(DD*d+theta*l)*E>DD: continue
                            L=2*R//E
                            t=(pow(l,-1,L)*d-H+V*E*l)*pow(V,-1,L)%L
                            if t%2: continue
                            for b in range(t//2,R,R//E):
                                bb=b-E*l
                                if bb<0: continue
                                check((d-l*(V*(b+bb)+H))%L==0)
                                low=(b%M,bb%M)
                                table[low].add((l,d,b))
                    for sub in table.values():
                        ll,dd,bb=next(iter(sub))
                        for l,d,b in sub:
                            used+=1
                            check((l-ll)%(q*(M//E))==0)
                            u=(l-ll)//(q*(M//E))
                            check(d-dd==-c*(M//E)*u)
                            check(u%(2*E)==0)
                            if u: tau+=1
                            z=u//(2*E)
                            unit=c+q*(2*V*bb+H-V*E*(l+ll))
                            check(unit%2 and V%2 and l%2)
                            mod=R//(M*E)
                            check((V*l*((b-bb)//M)+z*unit)%mod==0)
                            check(gcd((b-bb)//M,mod)==gcd(z,mod))
    check(tau>0)
    print(f'High-block congruences checked: {used}, of which {tau} change the line parameter.')


if __name__=='__main__':
    exponents()
    low_restriction()
    high_separation()

