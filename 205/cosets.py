"""Integer checks for cosets.md and joint548.md. Keep assertions enabled."""
from fractions import Fraction as F


def exponents():
    # 1.8392867 < lambda < 1.8392868, and bounds on alpha=log_2(lambda).
    def poly(x):
        return x**3-x**2-x-1

    lo, hi = F('1.8392867'), F('1.8392868')
    assert poly(lo) < 0 < poly(hi)
    assert lo**50000 > (1 << 43957)
    # Compare via directed bounds rather than powering a million-bit fraction.
    def log_bounds(num, terms=12):
        x = (num-1)/(num+1)
        partial = sum(2*x**(2*j+1)/(2*j+1) for j in range(terms))
        tail = 2*x**(2*terms+1)/((2*terms+1)*(1-x*x))
        return partial, partial+tail

    a, b = F('0.87914'), F('0.879147')
    assert log_bounds(hi)[1] < b*log_bounds(F(2))[0]
    g, z = F('0.32875'), F('0.2962')
    c, eps, gamma = F('0.1202'), F('0.00001'), F('0.548')
    for alpha in (a, b):
        delta = 1-alpha
        theta = alpha-(1+z)/2
        assert theta-alpha/2+g > c
        assert 1-(1+gamma)*delta < F('0.81292')
        assert F('.6')*(1-2*theta)-1+gamma+2*eps+gamma*delta < F('-.06')
        for row in (
                ('.60', '.89', '.09', '.457254', '.0074'),
                ('.89', '.97', '.17', '.526102', '.0038'),
                ('.97', '.994', '.191', '.5441746', '.00070'),
                ('.994', '1', '.195', '.547617', '.00024')):
            x1, x2, w, s0, wanted = map(F, row)
            r = (1-w)/2
            s = max(r, r+w-2*c*(r-w))
            q = (alpha-g)*r+alpha*w/2
            assert s == s0
            for x in (x1, x2):
                gap = 2*q*x-gamma*delta-max(s*x, x-1+gamma+2*eps)
                assert gap > wanted
    print("Exponents and endpoint margins OK")


def phase_checks():
    n = 0
    for w in range(1, 6):
        W, r = 1 << w, w+3
        R = 1 << r
        for A in (1, 3, 11):
            for h in range(1, R*W, 2):
                for a in (1, 5, R-9, h % R):
                    z = h*pow(A*a, -1, R) % R
                    s = ((h-A*z*a)//R) % W
                    assert (A*z*a+R*s-h) % (R*W) == 0
                    for l in range(1, w+1):
                        L = 1 << l
                        # Check every odd j at once in (13) before multiplying by j.
                        y = (h*pow(A*z*a, -1, R*L)-1) % (R*L)
                        assert y % R == 0 and (h*(y//R)-s) % L == 0
                        other = (h % R)*pow(h, -1, R*L) % (R*L)
                        assert (h*((1-other)//R)-(h//R)) % L == 0
                        n += 1
    print("Carry and character phase identities", n)


def projection_checks():
    n = 0
    for w in range(1, 7):
        W = 1 << w
        B = [b for b in range(W) if not b & (b >> 1) & (b >> 2)]
        for l in range(w+1):
            L, V = 1 << l, 2 << l
            for b in B:
                for p in B:
                    diff = b-p
                    # The conditional average over s eliminates the term
                    # unless the coefficient is zero on the subgroup L*Z/W.
                    if (L*diff) % W:
                        continue
                    assert diff % (W//L) == 0
                    assert (V*(b*b-p*p)) % (2*W) == 0
                    for a in range(1, 2*W, 2):
                        z = (7*a+6) % (2*W)
                        u, v = a % V, z % V
                        inv, alt = pow(a, -1, 2*W), pow(u, -1, V)
                        assert (diff*(inv-alt)) % W == 0
                        assert ((b*b-p*p)*(z*inv-v*alt)) % (2*W) == 0
                        n += 1
    print("Quadratic phases under conditional averages", n)


def high_bit_checks():
    count = 0
    for r in range(5, 15):
        for l in range(1, r-2):
            d = l+1
            b = (r+l+1)//2
            p = r-b
            assert b-d in (p-1, p) and 2*b >= r+l
            for u in {1, 3, (1 << d)-1}:
                for C in (1, 5, 81):
                    vals = [C*pow(u+(x << d), -1, 1 << (p+l)) % (1 << (p+l))
                            for x in range(1 << (b-d))]
                    assert len({v % (1 << d) for v in vals}) == 1
                    for k in range(1, p):
                        z = [(v >> d) % (1 << k) for v in vals]
                        assert len(set(z[:1 << k])) == (1 << k)
                        assert all(y == z[x % (1 << k)] for x, y in enumerate(z))
                    count += len(vals)
    print("High-bit permutations", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("please run without -O")
    exponents()
    phase_checks()
    projection_checks()
    high_bit_checks()
