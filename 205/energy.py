"""Additive energy certificate for no-111 words. Run without -O."""
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")


def check():
    states = tuple(product(range(3),range(3),range(3),range(3),range(-1,2)))
    edges = {}
    for v in states:
        e = []
        for bits in product(range(2),repeat=4):
            w = tuple((r+1)*b for r,b in zip(v,bits))
            if 3 in w:
                continue
            c = v[-1]+bits[0]+bits[1]-bits[2]-bits[3]
            if not c%2:
                e.append(w+(c//2,))
        edges[v] = e
    def apply(u):
        return {v:sum(u[w] for w in dest) for v,dest in edges.items()}
    x = dict.fromkeys(states,1)
    for _ in range(16):
        x = apply(x)
    y = apply(x)
    assert all(1000*y[v] <= 5736*x[v] for v in states)
    print("energy, states and maximum ratio bound",len(states),"5736/1000")
    # Rational brackets for lambda and alpha, and the L^3 bound.
    s = 10**7
    a,b = 18392867,18392868
    def poly(t):
        return t**3-s*t**2-s*s*t-s**3
    assert poly(a)<0<poly(b)
    assert a**50000 > (1<<43957)*s**50000
    assert b**20000 < (1<<17583)*s**20000
    # log_2(lambda * 5.736)/6 < 0.5666.
    assert (5736*b)**2500 < (1<<8499)*(1000*s)**2500
    print("0.87914 < alpha < 0.87915, L^3 exponent < 0.5666")
    print("OK")


if __name__=="__main__":
    check()
