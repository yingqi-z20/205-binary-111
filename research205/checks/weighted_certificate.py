"""Finite certificates for the no-111 Fourier optimisation.
No numerical optimiser, floating point or third-party packages are needed.

The fixed-point step represents a complex vector by integer pairs divided
by T. At most 2/T error is made in a phase, and <2s/T in rounding an s-vector.
The exact vector has l1 norm <= 1. Thus an l1 error E becomes no larger
than (1+2/T)E + 2(1+s)/T, at most 8(j+2)(s+1)/T at step j+1 if
E<=8(j+1)(s+1)/T and j<=200. The final plain smoothing is included.
"""
from functools import cache
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, factorial
from mixing_checks import I, S, zero, one, num, PI, require, phase, mag

ROOT = Path(__file__).resolve().parent
T = 1 << 96


def pairs(filename, base=10):
    for line in (ROOT/filename).read_text(encoding="utf-8").splitlines():
        if line and not line.startswith('#'):
            a, b = line.split()
            yield int(a, base), int(b)


def prod(u, v):
    a, b = u
    c, d = v
    return a*c-b*d, a*d+b*c


def roundphase(interval):
    # A point of grid 1/T within 1/T of the whole interval.
    n = (interval.lo*T+S//2)//S
    require((n-1)*S <= interval.lo*T <= interval.hi*T <= (n+1)*S, "phase precision")
    return n


@cache
def principal(j):
    return phase(j)


@cache
def dyadic(a, j):
    if a == 0:
        return one, zero
    require(0 < a < 2**j, (a,j))
    z = dyadic(a//2, j-1)
    return prod(z, principal(j)) if a%2 else z


def chain():
    P = dict(pairs("chain7.tsv", 2))
    U = 10**6
    states = [i for i in range(128) if not i & (i>>1) & (i>>2)]
    require(sorted(P) == [i for i in states if i%4 != 3], "incomplete table")
    require(all(0 < a < U for a in P.values()), "transition probability")
    s = len(states)
    ed = [(i, states.index((2*x+y)%128), w)
          for i,x in enumerate(states) for y,w in enumerate((U-P.get(x,0), P.get(x,0)))
          if w]
    # Solve pi P = pi and sum pi = 1 over the rationals.
    R = [[F(0) for _ in range(s+1)] for _ in range(s)]
    for j in range(s):
        R[j][j] = F(-U)
    for i,j,w in ed:
        R[j][i] += w
    R[-1] = [F(1)]*(s+1)
    for i in range(s):
        k = next(j for j in range(i,s) if R[j][i])
        R[i], R[k] = R[k], R[i]
        R[i] = [v/R[i][i] for v in R[i]]
        for j in range(s):
            if i != j and R[j][i]:
                R[j] = [a-R[j][i]*b for a,b in zip(R[j],R[i])]
    pi = [row[-1] for row in R]
    tmp = [F(0)]*s
    for i,j,w in ed:
        tmp[j] += pi[i]*w/U
    require(min(pi)>0 and sum(pi)==1 and [U*x for x in tmp] == [U*x for x in pi],
            "stationarity")
    odd = [j for j,x in enumerate(states) if x%2]
    def step(v, z=None):
        p, q = [0]*s, [0]*s
        for i,j,w in ed:
            a,b = v[i]
            p[j] += a*w
            q[j] += b*w
        if z is not None:
            u,r = z
            for j in odd:
                p[j],q[j] = (p[j]*u-q[j]*r)//T,(p[j]*r+q[j]*u)//T
        return [(a//U,b//U) for a,b in zip(p,q)]
    return [(int(p*T),0) for p in pi],step


def upper():
    v0, step = chain()
    s = len(v0)
    live = [(1,v0)]
    n = 0
    for j in range(1,190):
        out = []
        for r,v in live:
            w = step(v,tuple(map(roundphase,dyadic(r,j))))
            n += 1
            u = w
            for _ in range(7):
                u = step(u)
            # At position j the next 7 phases only rotate each final
            # state by a scalar of modulus one: it records those 7 bits.
            bound = sum(isqrt(a*a+b*b)+1 for a,b in u)+8*(j+8)*(s+1)
            if bound*100000 >= 11265*T:
                out.extend([(r,w),(r+2**j,w)])
        if not out:
            require(11265**20*2**63 < 100000**20, "threshold 3.15")
            print("All odd integer frequencies < 0.11265. Nodes:",n,"depth:",j)
            return
        live = out
    raise AssertionError("incomplete tree")


def lower():
    # Arcs open at both ends; K has maximum 6/7, reduced to 5/7 or
    # 3/7 if the prefix ends with one or two consecutive ones.
    D = 7*64
    weights = list(pairs("tents.tsv"))
    require(len(weights)==len(dict(weights))==174, "tent centers")
    require(sum(w for a,w in weights)==10**8, "normalisation")
    for a,w in weights:
        require(1<=a<D and w>0, "tent")
        for i in range(64):
            if i & (i>>1) & (i>>2):
                continue
            r = 6 if i%2==0 else 5 if i%4==1 else 3
            require(a+1 <= 7*i or 7*i+r <= a-1, (i,r,a))
    # A rigorous enclosure for e(1/D) from the exponential series.
    x = PI/num(D//2)
    p,q = one,zero
    t = one
    for k in range(1,53):
        t = t*x/num(k)
        y = t if k%4<2 else -t
        if k%2:
            q = q+y
        else:
            p = p+y
    err = F(22,7)**53/factorial(53)
    base = p.widen(err),q.widen(err)
    roots = [(one,zero)]
    for _ in range(D-1):
        roots.append(prod(roots[-1],base))
    sine2 = [(one-z[0])/num(2) for z in roots]
    @cache
    def transform(u):
        y = [zero,zero]
        for i,w in weights:
            v = roots[(u*i)%D]
            for j in range(2):
                y[j] = y[j]+num(w)*v[j]
        return (y[0]/num(10**8),y[1]/num(10**8))
    total = zero
    for u in range(1,D,2):
        val = [zero,zero]
        for j in range(9):
            r = (u*2**j)%D
            f = sine2[r]/num(4**j)
            if j>=6:
                f = f*num(64)/num(63)
            z = transform(r)
            for k in range(2):
                val[k] = val[k]+f*z[k]
        total = total+mag(val)/sine2[u]
    bound = one/total
    require(100000*bound.lo > 11121*S, "dual lower bound")
    require(11121**1000*2**3169 > 100000**1000, "exponent 3.169")
    print("Dual lower bound:",bound.lo*10**9//S,"/ 10**9, greater than 1/9.")


if __name__=="__main__":
    lower()
    upper()

