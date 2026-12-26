"""Rational enclosure for the integer Fourier maximum of the no-111 chain.

All operations used for bounds are integer or Fraction operations with
outward rounding to the grid 2**(-180). No third party libraries.
"""
from fractions import Fraction
from math import isqrt, factorial

S = 1 << 180


def require(pred, msg):
    if not pred:
        raise AssertionError(msg)


def floor(x):
    return x.numerator//x.denominator


def ceil(x):
    return -floor(-x)


class I:
    def __init__(self, a, b=None):
        self.lo, self.hi = a, a if b is None else b
        require(self.lo <= self.hi, "bad interval")

    def __add__(self, other):
        return I(self.lo+other.lo, self.hi+other.hi)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+-other

    def __mul__(self, other):
        p = [a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return I(min(p)//S, -((-max(p))//S))

    def __truediv__(self, other):
        require(other.lo > 0, "only positive denominators used")
        return self*I(S*S//other.hi, -((-S*S)//other.lo))

    def square(self):
        u = self*self
        return I(max(0,u.lo), u.hi)

    def sqrt(self):
        return I(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def widen(self, frac):
        b = ceil(frac*S)
        return I(self.lo-b, self.hi+b)


zero, one = I(0), I(S)


def num(i):
    return I(i*S)


def atan(q):
    s = sum(Fraction((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(42))
    return I(floor(s*S), ceil((s+Fraction(1,85*q**85))*S))


PI = num(16)*atan(5)-num(4)*atan(239)
require(PI.hi*7 < 22*S, 'pi bound')


def phase(j):
    """exp(i*pi/2**(j-1)); rectangles contain the full truncation error."""
    x = PI/num(2**(j-1))
    a, b = one, zero
    t = one
    for k in range(1, 53):
        t = t*x/num(k)
        w = t if k % 4 < 2 else -t
        if k % 2:
            b = b+w
        else:
            a = a+w
    err = Fraction(22,7)**53/factorial(53)
    return a.widen(err), b.widen(err)


def root():
    lo, hi = S, 2*S
    while lo+1 < hi:
        m = (lo+hi)//2
        if m**3 < m*m*S+m*S*S+S**3:
            lo = m
        else:
            hi = m
    return I(lo,hi)


lam = root()
w = (one, lam-one, one/lam)
p = (lam.square()+lam+one,lam+one,one)
pi = tuple((x/sum(p,zero),zero) for x in p)
P = [[w[j]/(lam*w[i]) if j in (0,i+1) else zero for j in range(3)]
     for i in range(3)]


def transition(v, z):
    out = []
    for j in range(3):
        a, b = [sum((v[i][u]*P[i][j] for i in range(3)),zero) for u in range(2)]
        c, d = z if j else (one,zero)
        out.append((a*c-b*d, a*d+b*c))
    return out


def mag(z):
    return (z[0].square()+z[1].square()).sqrt()


def norm(v):
    return sum((mag(z) for z in v),zero)


def check():
    require((one-one/lam).hi*100 < 46*S, "mixing bound")
    require(norm(transition(transition(pi,(-one,zero)),(one,zero))).hi*100 < 44*S,
            "two-step contraction")
    v = pi
    J = 48
    for j in range(1,J+1):
        x, y = phase(j)
        if 3 <= j <= 13:
            alt = transition(transition(v,(-x,-y)),(one,zero))
            require(norm(alt).hi*100 < 14*S, ("first deviation", j))
        v = transition(v,(x,y))
        if j==7:
            require(norm(v).hi*100 < 18*S, "seventh partial product")
    z = [sum((u[k] for u in v),zero) for k in range(2)]
    val = mag(z).widen(Fraction(44,7*2**J))
    D = 10**13
    lower, upper = val.lo*D//S, -((-val.hi*D)//S)
    require(1786605026546 <= lower < upper <= 1786605026549, (lower,upper))
    print(f"Verified {lower}/{D} <= |A(1)| <= {upper}/{D} and all Fourier maximum bounds.")


if __name__ == "__main__":
    check()
