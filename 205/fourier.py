"""Integer certificate for a Fourier norm of words avoiding 111.

Usage: python3 fourier.py  (Python >= 3.9, without -O).  See fourier.md.
The coefficients were found numerically. The checks below use only integers.
"""
from math import comb, lcm

if not __debug__:
    raise RuntimeError("Re-run without -O")

scale = 10**6
pcoef = [198761, 7198, 21921, -9738, 17819]
coeff = [
    [1000000, -197857, -41078, -197857, 672797, -120408, -41078, -120408, 454166],
    [59431, -88281, -99293, -25680, 34792, 7389, 1915, -16694, 23698],
    [18331, -427, -12357, -21271, 11210, 4402, -3292, -8393, 7485],
    [7976, -7752, -12786, 2448, 3715, 1331, 1662, -1463, 2702],
    [5667, 3387, 1021, -11005, 2828, -601, -5154, 224, 1980],
    [10013, -11018, -5221, -2264, 5043, 181, -551, -728, 3482],
    [1062, -1228, -1113, -719, 512, 110, -69, -221, 363],
    [1341, -272, -376, -430, 722, 65, -69, -179, 509],
    [-76, -170, -229, -45, -102, 61, -32, 9, -63],
    [445, -72, -22, -190, 278, -39, -66, -46, 189],
    [134, -141, -95, -31, 69, 4, -5, -14, 48],
]


class Pol(dict):
    """A Laurent polynomial with integer coefficients."""
    def __add__(self, other):
        if isinstance(other, int):
            other = {0: other}
        r = Pol(self)
        for i, a in other.items():
            r[i] = r.get(i, 0) + a
        return r

    __radd__ = __add__

    def __mul__(self, other):
        if isinstance(other, int):
            other = {0: other}
        r = Pol()
        for i, a in self.items():
            for j, b in other.items():
                r[i+j] = r.get(i+j, 0) + a*b
        return r

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-1)*other

    def conj(self):
        return Pol({-j: a for j, a in self.items()})

    def square_arg(self):
        return Pol({2*j: a for j, a in self.items()})

    def negate_arg(self):
        return Pol({j: (-a if j % 2 else a) for j, a in self.items()})


def subdivision(b, depth=0):
    """Check strict positivity by bisecting a Bernstein polynomial at 1/2.
    Each of the two lists is multiplied by 2^degree to keep integers."""
    if min(b) > 0:
        return 1, depth
    assert depth < 30 and b[0] > 0 and b[-1] > 0
    left, right = [], []
    while b:
        left.append(b[0] << (len(b)-1))
        right.append(b[-1] << (len(b)-1))
        b = [x+y for x, y in zip(b, b[1:])]
    n, d = subdivision(left, depth+1)
    m, e = subdivision(right[::-1], depth+1)
    return n+m, max(d, e)


def direct(f, d):
    # T_j(2t-1) = sum_r (-1)^(j-r) C(2j,2r) t^r (1-t)^(j-r).
    # Multiply each term by (t+(1-t))^(d-j) to put it in degree d.
    b = [0]*(d+1)
    for j in range(d+1):
        a = f.get(j, 0)*(1 if j == 0 else 2)
        for r in range(j+1):
            c = a*(-1)**(j-r)*comb(2*j, 2*r)
            for h in range(d-j+1):
                b[r+h] += c*comb(d-j, h)
    return b


def horner(f, d):
    # Evaluate the Chebyshev series via B_j = 2x B_{j+1} - B_{j+2} + 2a_j.
    # Then f = a_0 + x B_1 - B_2, x = cos(angle).
    first, second = [], []
    for j in range(d, 0, -1):
        a = [2*f.get(j, 0)] + [2*x for x in first]
        for i, c in enumerate(second):
            a[i] -= c
        first, second = a, first
    a = [f.get(0, 0)] + first
    for i, c in enumerate(second):
        a[i] -= c
    # Homogenize using x = (v-1)/(v+1), v = t/(1-t).
    b, row = [a[-1]], [1]
    for c in a[-2::-1]:
        row = [x+y for x, y in zip([0]+row, row+[0])]
        b = [x-y+c*w for x, y, w in zip([0]+b, b+[0], row)]
    return b


def positive(f):
    """Use t=(1+cos(angle))/2. Express the real f as a polynomial in t."""
    assert f == f.conj()
    d = max(i for i, c in f.items() if c)
    b = horner(f, d)
    if d <= 120:
        assert b == direct(f, d)
    norm = lcm(*(comb(d, i) for i in range(d+1)))
    b = [x*(norm//comb(d, i)) for i, x in enumerate(b)]
    n, depth = subdivision(b)
    print("degree", d, "intervals", n, "max-depth", depth)


idx = range(3)


def leading_minors(M):
    for i in idx:
        for j in idx:
            assert M[i][j] == M[j][i].conj()
    (a,b,c), (d,e,f), (g,h,i) = M
    positive(a)
    positive(a*e-b*d)
    positive(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))


def entry(i, j):
    return Pol({n: coeff[abs(n)][3*i+j if n >= 0 else 3*j+i]
                for n in range(-10, 11)})


def mm(a, b):
    return [[sum(a[i][k]*b[k][j] for k in idx) for j in idx] for i in idx]


def at_square(a):
    return [[p.square_arg() for p in row] for row in a]


def check_tree(A, D, w):
    # w/(2*scale) is the conditional probability of this square root.
    # z^4, z^2, z correspond to the path labelled 111 in the input tree.
    t = 2*scale
    w1 = w.square_arg().square_arg()
    w2 = w.square_arg()
    c = w1*w2*w
    p1 = ((-1)*w1 + t)*t**2
    p2 = w1*((-1)*w2 + t)*t
    p3 = w1*w2*((-1)*w + t)
    assert all(v == 0 for v in (p1+p2+p3+c-t**3).values())
    # C=(p1/r+p2/r^2+p3/r^3)/t^3, r=19/20.
    numer = 20*19**2*p1 + 20**2*19*p2 + 20**3*p3
    denom = (19*t)**3
    product = mm(A, mm(at_square(A), at_square(at_square(A))))
    adjoint = [[product[j][i].conj() for j in idx] for i in idx]
    E = mm(adjoint, mm(D, product))
    D8 = at_square(at_square(at_square(D)))
    # (1-C) (4R)^3 (c/t^3) D(z^8) + C E, after clearing denominators.
    f = (denom + (-1)*numer)*(4*1587)**3*c
    g = numer*(1000*t)**3
    print("restricted tree")
    leading_minors([[f*D8[i][j] + g*E[i][j] for j in idx] for i in idx])


def check():
    # p = scale times the odd weight correction, D unscaled.
    p = Pol({s*(2*j+1): a for j, a in enumerate(pcoef) for s in (-1,1)})
    assert sum(map(abs, p.values())) < scale
    assert p.negate_arg() == (-1)*p
    assert 1587**3 < 4*1000**3
    # Minimum probabilities for individual paths of lengths 1, 2 and 3.
    # The conditional probability of the next square root is w(z)/2.
    w = scale + p
    w2 = w*w.square_arg()
    w3 = w2*w.square_arg().square_arg()
    print("path weights")
    positive(2*w - scale)
    positive(2*w2 - scale**2)
    positive(8*w3 - 3*scale**3)
    # Renewal at the first zero, with decay factor mu = 31/32.
    assert (31*31*64 + 8*31*32*3 + 4*32*32*3) < 3*32**3
    z, one, zero = Pol({1: 1}), Pol({0: 1}), Pol()
    A = [[one, z, zero], [one, zero, z], [one, zero, zero]]
    D = [[entry(i, j) for j in idx] for i in idx]
    print("D")
    leading_minors(D)
    # B = (scale-p) A^* D A.  Test the difference after clearing denominators.
    def difference(i, j):
        b = (scale + (-1)*p)*sum(A[k][i].conj()*D[k][l]*A[l][j]
                                 for k in idx for l in idx)
        return (2*1587*(scale**2 + (-1)*p*p)*D[i][j].square_arg()
                - 1000*scale*(b+b.negate_arg()))
    print("cleared difference")
    leading_minors([[difference(i, j) for j in idx] for i in idx])
    check_tree(A, D, w)
    print("OK")


if __name__ == "__main__":
    check()
