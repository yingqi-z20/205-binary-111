"""Small integer certificates and arithmetic cross-checks for the binomial sections.
Use the standard library with asserts enabled. Does not search the exponents m in X_m.
"""
from fractions import Fraction
from math import comb, factorial, prod
from itertools import product
from random import Random

def v(n):
    assert n
    return (n & -n).bit_length()-1

def u(n):
    return n >> v(n)

def legal(n):
    assert n >= 0
    return not n & (n >> 1) & (n >> 2)

def slope(a,j):
    return Fraction(205*sum(prod(a-t for t in range(j) if t!=s)
                            for s in range(j)),factorial(j))

def p_adic_test():
    candidates=[0]
    counts=[]
    for n in range(1,40):
        candidates=[x for h in (0,1<<(n-1)) for y in candidates
                    for x in (h+y,) if all(legal(205*comb(x,j)%(1<<max(0,n-j.bit_length()+1)))
                                           for j in range(1,9))]
        counts.append(len(candidates))
    assert counts==[2,4,7,11,15,20,24,31,30,30,28,24,28,27,23,26,29,28,29,25,28,27,26,25,28,24,23,25,27,24,23,24,22,22,23,24,24,23,20]
    assert set(x % 2**36 for x in candidates)=={0,1,2,5}
    print('counts:',counts)
    for a in [0,1,2,5]:
        assert all(legal(205*comb(a,j)) for j in range(9))
        d=[slope(a,j) for j in range(1,9)]
        vals=[v(s.numerator)-v(s.denominator) for s in d]
        odd=[u(s.numerator)*u(s.denominator)%8 for s in d]
        print('center',a,'valuations',vals,'odd parts',odd)
        assert min(vals)>=-3 and max(vals)<=0 and set(odd)=={1,3,5,7}

def odd_coverage():
    R={1,3,5,7}
    def part(m,i,r):
        return (u(comb(m,i))*pow(r,i,8))%8
    for m in range(21,128):
        for r in R:
            assert {part(m,i,r) for i in range(m+1)}==R
    for m in range(128,256):
        assert {part(m,i,1) for i in range(0,m+1,4)}==R
    assert {part(20,i,5) for i in range(21)}=={1,5,7}
    pairs={}
    for m in range(3,21):
        good={(z,r) for z in R for r in R
              if all(pow(z,m,8)*part(m,i,r)%8!=3 for i in range(m+1))}
        if good:
            pairs[m]=good
            print('avoiding odd triples with two terms:',m,sorted(good))
    assert sorted(pairs)==[3,5,6,9,10,12,20]
    triples={}
    for m in range(3,21):
        for a,b,c in product([1,3],R,R):
            ok=all((comb(m,i)*comb(m-i,j) and
                    u(comb(m,i)*comb(m-i,j))*a**i*b**j*c**(m-i-j)%8!=3)
                   for i in range(m+1) for j in range(m-i+1))
            if ok:
                triples.setdefault(m,[]).append((a,b,c))
    print('possible triples',triples)
    assert list(triples)==[5]

def identities():
    rng=Random(205)
    def oddmod(q,mod):
        return u(q.numerator)*pow(u(q.denominator),-1,mod)%mod
    for _ in range(600):
        h=rng.randrange(0,7)
        a=rng.randrange(1,96)
        b=rng.randrange(2**h)
        s=4*rng.randrange(a//4+1)
        assert u(comb(a*2**h+b,s*2**h))%8 == u(comb(a,s))%8
    for _ in range(600):
        l=rng.randrange(0,6)
        a=rng.randrange(2,6)
        h=l+a
        i=2**(l+1)*rng.randrange(6)+rng.randrange(2**l)
        y=2**l*(2+4*rng.randrange(6))+rng.randrange(2**l)+2**(h+1)
        n=i+y
        q=Fraction(comb(n,i)*comb(n,i+2**l+2**h),
                   comb(n,i+2**l)*comb(n,i+2**h))
        assert not (q.numerator+1)%2 and q.denominator%2==1
        assert oddmod(q,2**a)==1+2**(a-1)
    for _ in range(300):
        n=rng.randrange(1,160)
        i=rng.randrange(n)
        d=rng.randrange(1,n-i+1)
        G=lambda i: Fraction(sum(comb(n,j)<< (j-i) for j in range(i,n+1)),comb(n,i))
        F=sum((2**h)*prod(n-i-l for l in range(h))*prod(i+l for l in range(h+1,d+1))
              for h in range(d))
        assert (G(i)*prod(i+l for l in range(1,d+1))==
                F+2**d*prod(n-i-l for l in range(d))*G(i+d))
    print('checked scaling, mixed ratios and the tail recurrence')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Please remove -O')
    p_adic_test()
    odd_coverage()
    identities()
