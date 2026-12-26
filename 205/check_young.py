"""Check the weighted Young inequality on five-bit continuations using integers."""
from collections import Counter
from itertools import combinations, combinations_with_replacement as multisets, product
from math import factorial, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")

W=(1000000,959667,960862)
K=5
SIZE=1<<K


def root_upper(x):
    # Start Newton iteration above the positive root.
    a=1<<((x.bit_length()+71)//72)
    while True:
        b=(71*a+x//a**71)//72
        if b>=a:
            break
        a=b
    if a**72<x:
        a+=1
    assert (a-1)**72<x<=a**72
    return a


def state(x):
    return (x>>(K-1))*(1+(x>>(K-2)&1))


def coeff(v):
    return factorial(len(v))//prod(factorial(m) for m in Counter(v).values())


def plus(u,x):
    return tuple(sorted((*u,x)))


def check(s,values):
    alphabet=[x for x in range(SIZE) if '111' not in (bin(x)+'1'*s)]
    words=set(alphabet)
    edges=Counter()
    for a,b,c in product(alphabet,repeat=3):
        d=(a+b-c)%SIZE
        if d in words:
            edges[tuple(sorted((a,b,c,d)))]+=1
    assert len(edges)==(1504,781,286)[s]
    triples=list(multisets(alphabet,3))
    fours=list(multisets(alphabet,4))
    assert len(values)==len(fours) and min(values)>0
    T=dict(zip(fours,values))
    V={v:sum(T[plus(v,x)] for x in alphabet) for v in triples}
    g2=Counter()
    g3=Counter()
    for e,count in edges.items():
        w=prod(W[state(x)] for x in e)**18
        pairs=list(combinations(e,2))
        threes=list(combinations(e,3))
        for j in alphabet:
            a=[plus(p,j) for p in pairs]
            b=[plus(p,j) for p in threes]
            n=w*prod(V[p] for p in a)**2*prod(T[p] for p in b)**15
            cost=count*root_upper(n)
            for p in a:
                g2[p]+=2*cost
            for p in b:
                g3[p]+=15*cost
    G={v:-(-g3[v]//T[v]) for v in fours}
    for p in triples:
        c=-(-g2[p]//V[p])
        for x in alphabet:
            G[plus(p,x)]+=c
    maximum=0
    for v in fours:
        denom=72*W[s]*coeff(v)
        assert 1000*G[v]<=1327*denom
        maximum=max(maximum,-(-(1000000*G[v])//denom))
    print("state",s,"edges",len(edges),"coefficients",len(fours),"ratio at most",maximum,"/ 10^6")


if __name__=="__main__":
    tables=Path(__file__).with_name("young.txt").read_text().splitlines()
    assert len(tables)==3
    for s,row in enumerate(tables):
        check(s,list(map(int,row.split())))
    # log2(1327/1000)/5 < (2*.87914-1)/6 - .0447 = .08168
    assert 1327**2500 < (1<<1021)*1000**2500
    print("integer certificate verified")

def exponents():
    from fractions import Fraction as F
    g=F(".635")
    eps=F(".000001")
    p=1-g-5*eps
    assert 2*p<F(".735")<1<3*p
    a=(1-F(".09"))/2
    q=(F(".87914")-F(".32875"))*a+F(".87914")*F(".09")/2
    t=max(a,a+F(".09")-2*F(".1202")*(a-F(".09")))
    assert F(1021,2500)/5==(2*F(".87914")-1)/6-F(".0447")
    delta=F(".12086")
    for y in [p,F(".735")]:
        L=(y-p)*delta+4*eps+max(y-p,t*y)-2*q*y
        print("small denominator, y and bound",float(y),float(L))
        assert L<F("-.011")
    for y in [F(".735"),F(1)]:
        e=(y-p)*delta+4*eps
        for f in [F(0),F(".101")*p,p/2]:
            K=(3*p-y+2*f)/4
            L=min(F(".0486")*p,F(".0991")*p-f/2)
            J=(e+F(3,4)*(2*F(".31035")-1)*p+L/4
               +(2*delta-F(".0447"))*(y-2*p)/4+F(".217")*K)
            assert J<F("-.00019")
            print("ordinary y, f, bound",float(y),float(f),float(J))
        assert e+3*delta*y/4-p/2<F("-.015")
    assert 1-(1+g)*(1-F(".879147"))<F(".80241")


if __name__=="__main__":
    exponents()
