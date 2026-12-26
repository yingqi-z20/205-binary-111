"""Rational checks for weighted-stride, fixed-low, and all-steps.
The interval for alpha is checked independently in norm.py/energy.py.
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Do not use -O")

g, zeta, tau, kap = map(F, (".32875", ".2962", ".3815", ".3619"))
alo, ahi = F(".87914"), F(".87915")
for alpha in (alo, ahi):
    delta = 1-alpha
    theta = alpha - (1+zeta)/2
    D = 2*alpha - g - 3*tau
    c = (5*alpha/4-g-3*tau/2-3*delta/4)*2/3
    assert D > F(".285") and c < F(".07154")
    assert 2*g-1-c+D < F("-.12")
    assert 1+g-alpha > 3*delta and 2+g+zeta-3*alpha < 0
    assert F("1.615")*(2+g-2*alpha)+F(".1811")*(zeta+delta) < 1
    assert F("1.615")*(D/2-delta) > F(".1811")*(c+delta)
    for l in (F(0), F(".0595")):
        k = F(".68978")-F(".3105")*l
        t = 1-k
        assert 2*k+l == F("1.37956")+F(".379")*l
        assert l < F(".1811")*t
        assert t-(g+delta)*(k+l) > F(".00008")
        assert D*t-delta*k-(c+delta)*l > F(".001")
    assert F("1.37956")+F(".379")*F(".036") > F("1.393")
    assert F("1.37956")+F(".379")*F(".0595") > F("1.402")
    # Bounds for the multiplicative transform with fixed low digits.
    rho = 1+zeta-alpha
    sigma = zeta-g+delta-F(".0029")
    eta = F(".0074")
    gamma = (g+zeta)/2+3*alpha/2-eta-sigma/4
    phi = -1+alpha+(g-zeta)/2+eta+sigma/2
    limit = F(".19")
    assert alpha/2-g > 0 and alpha/2-g < theta and 2*theta+rho == alpha
    assert alpha > rho and g-rho/2 > 0 and phi < F("-.054")
    assert phi/2 + limit*(g-rho/2) < 0
    assert 3*alpha/2-1-g < 0
    assert max(2*g+alpha, g+5*alpha/2-1) < gamma-g*limit
    A = 1+g-alpha
    B = 1+2*g-alpha
    assert 2*A > alpha/2 and 2-2*(1-g)*B > 0
    assert (2-2*(1-g)*(1+2*g-ahi))*ahi/(2*(1+g-ahi))-2+ahi/2+(1-g)*ahi < 0
    assert 5*alpha/2-1+(2-alpha/2)*limit < gamma-g*limit
    # Long character sums on odd cosets.
    assert F(".23")-theta*(F("1.23")-F(".036")) < -F(".04")
    assert 7*F(".036")/(F("1.23")+F(".036")*(1+2*F(35,36))) < limit
    assert F(".035") >= F(".036")*(3*F(35,36)-2)
    d0 = 2*alpha-F(".329")-3*tau
    assert alpha/3-4*kap/3 < 0
    assert 1-d0-2*g+(alpha/3-4*kap/3)*(1-limit)+g*limit < F("-.03")
    L1 = 2+3*alpha+2*g+4*kap/3
    L2 = 4+2*g+2*kap/3+gamma
    for s,c0 in ((0,0),(limit,0),(limit,limit)):
        r = 3-c0
        t2zero = r-1 + alpha*(r-s)+alpha+2*g+2*g*(1-c0)/3
        t2non = L2-(1+g+2*kap/3)*c0-g*s
        assert t2zero < t2non
    assert 14*alpha-L1-L2 > F(".0293")
    assert 2+g+2*kap-3*alpha > F(".415")
    assert F(".0293")+(F(".415")*F(35,36)-alpha+g)*limit > F(".001")
    assert 1-F("1.393")*delta < F(".83166")
print("rational comparisons OK")

# Check the congruence after changing the character generator.
for s in range(3, 9):
    for k in range(3, 11):
        mod = 1 << (k+s)
        for d0 in (1, 3, 13):
            shift = d0 << (s-3)
            assert pow(9, shift, mod) == pow(3, d0 << (s-2), mod)
            assert pow(9, shift << (k-1), mod) == 1 + mod//2
            assert shift * pow(d0, -1, mod//8) % (mod//8) == (1 << (s-3))
print("character parameters OK")

# Check low-coordinate projection of the rectangles.  Enumerate a complete
# system of t and all odd residues when the modulus is small.
for w in range(2, 6):
    W = 1 << w
    for s in range(1, w):
        P = 1 << s
        for c0 in range(s+1):
            Y = W >> c0
            for t in range(W*W):
                per_class = {}
                for a in range(1, 2*W, 2):
                    if a & (a >> 1) & (a >> 2):
                        continue
                    low = a % P
                    for delta in ((-t*a) % W, (-t*a) % W-W):
                        if abs(delta) == W:
                            continue
                        k = low, (t*a+delta) % (W*Y)
                        r = (t*(a//P)+delta//P) % ((W//P)**2)
                        assert per_class.setdefault(k, r) == r
print("projected congruences OK")

# Cross-product uniqueness in (6), with an extra factor two of slack.
for u in range(2, 10):
    for e in range(u):
        for h in range(u-e):
            width = 1 << (u-e-h)
            top = 2*u-h
            d = min(top, 2*(u-e-h)+2)
            seen = {}
            for a in range(1, width, 2):
                inv = pow(a, -1, 1 << top)
                for b in range(-width+1, width):
                    value = inv*b % (1 << top)
                    assert seen.setdefault(value % (1 << d), value) == value
print("cross-products OK")
