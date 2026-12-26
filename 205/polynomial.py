"""Exact arithmetic checks for polynomial.md. Standard library only."""
from fractions import Fraction as F
from math import gcd


def prim(n, x=2):
    values = [1]
    for i in range(1,n+1):
        value = x**i-1
        for j in range(1,i):
            if i % j == 0:
                assert value % values[j] == 0
                value //= values[j]
        values.append(value)
    return values[n]


def possible(v):
    while v%3 == 0:
        v //= 3
    return 205%v == 0


def check():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    options = set()
    for p,d in [(3,2),(5,4),(41,20)]:
        assert min(j for j in range(1,p) if pow(2,j,p)==1)==d
        assert (2**d-1)%p**2 != 0
        while sum(gcd(i,d)==1 for i in range(d))<=11:
            options.add(d)
            d *= p
    values = {i:prim(i) for i in sorted(options)}
    assert values == {2:3,4:5,6:3,18:57,20:205}
    print("cyclotomic values",values)
    pairs = [(d//a,a) for d,v in values.items() if possible(v)
             for a in range(1,d) if d%a==0 and possible((2**d-1)//(2**a-1))]
    assert sorted(pairs)==[(2,1),(2,2),(2,3),(4,1)]
    assert bin(205*3**2)=="0b11100110101"
    print("progression parameters",pairs)
    r = F('1.7')
    t = F('1.522')
    assert r**3 > r*r+2 and t**3>t+2
    assert (1/r)*((2+1/r)/(1+1/r))**4 > 4
    assert 2*(1+3/(1+r*r))**4 > 16
    assert 2*(4-t*t)**4>16
    assert 3**2>2**2*2  # 4 > 1+2 sqrt(2)
    assert 2**12>4*615 and 205 < 2**8
    print("root bounds OK")


if __name__=="__main__":
    check()
