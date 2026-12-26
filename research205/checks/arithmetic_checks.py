"""Rational bounds for the seven-term theorem and regression tests for identities.

All computations use integers or fractions. Only the logarithm bounds and
the two explicit witnesses serve as premises of proofs. No interval of m
is searched. Python 3.9 or later.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from random import Random
from math import gcd, factorial
from collections import Counter, defaultdict


def check(ok, *details):
    if not ok:
        raise ArithmeticError(details)


def legal(x):
    return (x & (x >> 1) & (x >> 2)) == 0


def ln_bounds(x, d=20):
    x = F(x)
    t = (x-1)/(x+1)
    check(0 <= t < 1)
    lo = 2*sum(t**j/j for j in range(1, 2*d, 2))
    return lo, lo+2*t**(2*d+1)/((2*d+1)*(1-t*t))


def seven():
    a, b = 6127376033624807387397, 619632641756395562807557
    check(gcd(a, b) == 1 and a % 8 == 5 == b % 8)
    for y, n in ((a,111),(b,118)):
        check(all(legal(y*81**i) for i in range(7)), "witness", y)
        check((y*81**6).bit_length() == n)
    lo = F("0.2066668")
    hi = F("0.206667")
    check(lo*ln_bounds(2)[1] < ln_bounds("1.15401887")[0])
    check(hi*ln_bounds(2)[0] > ln_bounds("1.15401901")[1])
    check(1-(1-lo)/5 > F("0.84133"))
    check((1+2*F("4.12"))/10 < 1)
    print("Seven-term witnesses and rational bounds for both exponents verified.")


def path(y, powers):
    Q = max(powers)
    c = 0
    for i in range(y.bit_length() + (4*Q).bit_length()):
        b = (y >> i) & 1
        check(c == 4*Q*(y % (1 << i))//(1 << i))
        if any((c//(Q//r)+4*b) % 8 == 7 for r in powers):
            return False
        c = c//2 + 2*Q*b
    check(c == 0)
    return True


def joint_graph():
    count = 0
    for F0 in ((0,), (0,2), (0,6,12), range(0,26,4), (0,4,8,14,22,40)):
        powers = [3**i for i in F0]
        for y in range(8192):
            check(path(y,powers) == all(legal(y*r) for r in powers), F0,y)
            count += 1
    for y in (6127376033624807387397, 619632641756395562807557):
        powers = [81**i for i in range(7)]
        for z in (y, y << 41, (y << 150)+y, y+1):
            check(path(z,powers) == all(legal(z*r) for r in powers))
    print(f"Compressed carry graph compared to direct digit tests on {count+8} words.")


def polynomial(coeffs, x):
    a = 0
    for c in reversed(coeffs):
        a = a*x+c
    return a


def bilinear_windows():
    # Check (reg-deriv) and (reg-bilinear), including the highest carry.
    rng = Random(344125)
    count = 0
    for k,w in product(range(1,6),(2,3,6,13,45)):
        T = 1 << k
        L = 1 << (4*k+w)
        def odd():
            return 2*rng.randint(-1000,1000)+1
        c = [odd()-1,odd(),odd() << (w-1)] + [
                rng.randint(-1000,1000) << w for _ in range(5)]
        d = [i*e for i,e in enumerate(c)][1:]
        d2 = [i*e for i,e in enumerate(d)][1:]
        xs = {polynomial(c,u) % (T*T): u for u in range(T*T)}
        check(len(xs) == T*T)
        for x in range(T):
            u0 = xs[x]
            D = polynomial(d,u0) % (L//(T*T))
            inv = pow(D,-1,T)
            C = (polynomial(d2,u0) >> w)*inv % T
            check(C & 1)
            for X in range(T):
                u = xs[x+X*T]
                U = polynomial(c,u) % L
                b = U//(T*T)
                r = -inv*b % T
                check((polynomial(d,u)-D-(C*X << (w+k))) % (L//(T*T)) == 0)
                f = (U+(D+(C*X << (w+k)))*r*T*T) // (L//T)
                for v in range(T):
                    actual = polynomial(c,u+T*T*v) % L
                    y = actual//(T*T) % T
                    check(y == (b+D*v) % T)
                    h = inv*y % T
                    e1 = (r+h)//T
                    check(v == r+h-T*e1)
                    s = ((U+(D+(C*X << (w+k)))*r*T*T) % (L//T)
                         + (D*h*T*T) % (L//T) - e1*((D*T**3) % (L//T)))
                    e2 = s//(L//T)
                    check(e2 in (-1,0,1))
                    g = D*h*T*T//(L//T)
                    e0 = v & 1
                    z = (C*inv*X*y + f + g - e1*(D >> w) + e2 + T//2*e0) % T
                    check(z == actual//(L//T), k,w,x,X,v)
                    count += 1
    print(f"Analytic window and carry identities checked on {count} inputs.")


def quadratic():
    rng = Random(2484)
    nr = ns = nc = 0
    for k in range(3,9):
        for r in range(1,k):
            Q,R = 1 << k,1 << r
            M = 1 << (r//2)
            D = R//M
            E = Q//2
            def log(z):
                return (z-Q//2*z*z) % (Q*R)
            check(len(set(map(log,range(Q*R)))) == Q*R)
            for _ in range(500):
                x,y = rng.randrange(Q*R), rng.randrange(Q*R)
                check((log(x+y+Q*x*y)-log(x)-log(y)) % (Q*R) == 0)
                a,b,c,h,C = rng.randrange(1,Q,2),rng.randrange(R),rng.randrange(Q),rng.randrange(1,Q*R,2),rng.randrange(1,Q*R,2)
                U = C*pow(a,-1,Q*R) % (Q*R)
                V = -C*pow(a*a,-1,2*R) % (2*R)
                Z = h*U % Q
                chi = h*C*log((b+R*c)*pow(a,-1,Q*R))
                def phase(t):
                    return U*t+Q//2*V*t*t
                check((chi-h*(phase(b)+R*U*c)) % (Q*R) == 0)
                nr += 1
                b1,b0 = divmod(b,D)
                linear = h*U*D + h*(Q//2)*V*D*D - Z*pow(a,-1,M)*b0*Q*D
                check((h*(phase(b)-phase(b0))-linear*b1) % (Q*R) == 0)
                ns += 1
            for a in range(1,Q,2):
                U = pow(a,-1,Q*R)
                V = -pow(a*a,-1,2*R) % (2*R)
                H,u = divmod(U,E)
                classes = defaultdict(set)
                for b,b2 in combinations_with_replacement(range(R),2):
                    if b == b2:
                        continue
                    dist = (phase(b2)-phase(b)+Q*R//2) % (Q*R)-Q*R//2
                    if abs(dist) > Q//2:
                        continue
                    delta = b2-b
                    d = delta & (-delta)
                    l = delta//d
                    f = d*l*((V*(b+b2)+H)*E+u)
                    check(min(f % (2*R*E),-f % (2*R*E)) <= E)
                    classes[delta].add(b2 % (R//d))
                    if d < M:
                        l0 = l % (M//d)
                        i = l//(M//d)
                        frac = l0*((V*((b % M)+(b2 % M))+H)*E+u)+i*u*(M//d)
                        width = E*(M//d)
                        check(min(frac % width,-frac % width)*d <= E)
                    nc += 1
                check(all(len(vals) <= 3 for vals in classes.values()))
    print(f"Quadratic logarithm checked {nr} times, slopes {ns}, close collisions {nc}.")


def square():
    rng = Random(61)
    cases = 0
    for p in (3,5,7,11,17,31,61):
        sid = [2*p*i+i*i % p for i in range(p)]
        check(len({a+b for a,b in combinations_with_replacement(sid,2)}) == p*(p+1)//2)
        for b in (1,2,3,5):
            k = (20*b)*sid[-1]+rng.randrange(sid[-1])
            e = [0]+[k*x//sid[-1]+rng.randrange(b) for x in sid[1:-1]]+[k]
            W = sum(1 << i for i in e)
            shifts = sorted(i+j+(i!=j) for i,j in combinations_with_replacement(e,2))
            check(min(i-j for i,j in zip(shifts[1:],shifts)) >= 9)
            Y = 205*W*W
            check(Y.bit_length() == 2*k+8 and legal(Y))
            check(Y == 205*sum(1 << i for i in shifts))
            cases += 1
    print(f"Sidon square construction checked in {cases} examples.")


if __name__ == "__main__":
    seven()
    joint_graph()
    bilinear_windows()
    quadratic()
    square()
