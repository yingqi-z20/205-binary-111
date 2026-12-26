"""Rational checks for padelog.md. Python standard library only."""
from fractions import Fraction as F
from math import lcm

def ln(x):
    y = (x - 1) / (x + 1)
    assert 0 < y < 1
    s = 2 * sum(y ** (2*i+1) / (2*i+1) for i in range(96))
    return s, s + 2 * y ** 193 / (193 * (1-y*y))

def constants():
    s = sum(F(4,20*j+5*i) - F(1,5*j+i+1)
            for j in range(1,100,2) for i in range(4))
    assert s > F(82,1000)
    upper = (F(2,5)*ln(F(64,5))[1] + F(1,20)*ln(F(192,25))[1] + 1-s) / ln(F(2))[0]
    assert upper < F(2943,1000)
    assert F(3600,657) < F(548,100)
    print('s',float(s),'growth upper',float(upper))

def mul(a,b):
    z = {}
    for j,x in a.items():
        for k,y in b.items():
            z[j+k] = z.get(j+k,0) + x*y
    return z

def integral(a,b):
    f = {-1:3,0:-2,1:-1}
    v = {-1:-3,1:-1}
    c = {0:1}
    for _ in range(a):
        c = mul(c,f)
    for _ in range(2*b):
        c = mul(c,v)
    q = c.get(0,0)
    p = -2 * sum(F(x*((-3)**j-1),j) for j,x in c.items() if j>0)
    return q,F(p)

def samples():
    for w in [1,2,3,6,11,17,24]:
        d = 10*w
        den = lcm(*range(1,d+2))
        for p in range(3,d+1,2):
            if (d+1)%p and p*p>d+1 and all(p%k for k in range(2,p)):
                if any((5*j+i+1)*p>d and (20*j+5*i)*p<4*d
                       for j in range(1,100,2) for i in range(4)):
                    den //= p
        t = 36*w+2-(2*d+3).bit_length()+1
        z=2**t
        theta = 0
        for j in range(1,t+1):
            base = j & -j
            theta -= (4**j//base) * pow(j//base,-1,z)
        pairs = []
        for i in [0,1]:
            q,p=integral(8*w+i,w)
            assert den%p.denominator==0
            q,p=den*q,int(den*p)
            pairs.append((q,p))
            assert (q*theta-p)%z==0
        (x,y),(a,b)=pairs
        assert x*b!=y*a
    print("Laurent coefficient checks passed")

if __name__=='__main__':
    constants()
    samples()
