"""Small direct checks of the identities in seven.md, correlation.md and long.md."""
from collections import Counter
from itertools import product
from random import Random
from correlation import transitions


def good(w):
    return [x for x in range(1 << w) if not (x & x >> 1 & x >> 2)]


def signed_weight(w):
    # Coefficients of 20^w times the trigonometric weight.
    out = Counter({0: 1})
    for i in range(w):
        new = Counter()
        for v, k in out.items():
            new[v] += k * 20
            new[v + (1 << i)] += k
            new[v - (1 << i)] += k
        out = new
    assert sum(out.values()) == 22**w
    return out


def check_paths():
    rows = transitions()
    for j in range(1, 7):
        b = 1 << j
        values = good(j)
        by_mod = Counter()
        for h, count in signed_weight(j).items():
            by_mod[h % b] += count
        for h in range(b):
            v = [1]*len(rows[0])
            for i in reversed(range(j)):
                v = [sum(c*v[p] for p, c in row) for row in rows[h >> i & 1]]
            possible = [x for x in values if (x+h) % b in values]
            for k, shift in enumerate((-1, 0, 1)):
                direct = sum(by_mod[(d-c-shift) % b] for c in possible for d in possible)
                assert direct == v[k], (j, h, shift)
    print("Four-word carries through six bits checked.")


def check_projection():
    # Compare the two expansions before and after averaging the upper bits of t.
    # Work in the power basis of Z[exp(2*pi*i/2^n)] and clear all denominators.
    for w in range(2, 7):
        W = 1 << w
        values = good(w)
        for beta in range(w//2):
            n, p = w-beta, w//2-beta
            B, L = 1 << p, n-p
            T, V = 1 << n, 1 << L
            hi, lo, full = signed_weight(L), signed_weight(p), signed_weight(n)
            aa = []
            for delta in range(1-W, W):
                if delta % (2 << beta) != (1 << beta):
                    continue
                pairs = [c for c in values if c+delta in values]
                diffs = Counter(c-d for c in pairs for d in pairs)
                aa.append((delta >> beta, diffs))

            def add(poly, exponent, val):
                r = exponent % T
                poly[r % (T//2)] += val if r < T//2 else -val

            direct = [[0]*(T//2) for _ in range(B)]
            projected = [[0]*(T//2) for _ in range(B)]
            for delta, diffs in aa:
                # The direct product (sum e(...))*(sum e(...)) can be computed
                # using integer polynomial coefficients once for all odd t.
                comb = Counter()
                for v, x in diffs.items():
                    for e, y in full.items():
                        comb[(v+e) % T] += x*y
                for t in range(1, T, 2):
                    h = delta*pow(t, -1, B) % B
                    for z, wt in comb.items():
                        add(direct[h], t*z, wt)
                for t0 in range(1, B, 2):
                    h = delta*pow(t0, -1, B) % B
                    for v, x in diffs.items():
                        for e, y in hi.items():
                            if (v+e) % V == 0:
                                for f, z in lo.items():
                                    add(projected[h], t0*(v+e+V*f), V*x*y*z)
            assert direct == projected, (w, beta)
    print("Exact projected correlations through six bits checked.")


def check_phases():
    rng = Random(205)
    checks = 0
    for w in range(2, 10):
        W = 1 << w
        for b in range(1, w):
            M = 1 << b
            R = 2*M*W**3
            for _ in range(350):
                C = rng.randrange(1, R*W, 2)
                A = pow(C, -1, R*W)
                a = rng.randrange(5, R, 8)
                a0 = a % (2*W)
                ai = pow(a0, -1, 2*W)
                z = rng.randrange(1, R, 2)
                s = rng.randrange(W)
                h = (A*z*a+R*s) % (R*W)
                B, d = rng.randrange(W), rng.randrange(R)
                y = (B+W*d)*pow(a, -1, R*W) % (R*W)
                left = C*h*(y-(R//2)*y*y)
                right = W*z*d + z*B + R*C*s*ai*B - (R//2)*z*ai*B*B
                assert (left-right) % (R*W) == 0
                j = rng.randrange(-W*W, W*W)
                bp = (B+A*j*a0) % W
                delta = B-bp
                F = (A*j*a0+delta)//W-R//(2*W)*ai*delta**2
                v = A*j*z % W
                expanded = j*(A*z*a+R*s)+z*delta+R*C*s*ai*delta-(R//2)*z*ai*(B*B-bp*bp)
                factored = (a-a0)*A*j*z + W*z*F + R*v*bp
                assert (expanded-factored) % (R*W) == 0
                checks += 1
    print(checks, "modular phase checks passed.")


def check_last_block():
    rng = Random(2059)
    checks = 0
    for w in range(2, 10):
        W = 1 << w
        for b in range(1, w):
            M = 1 << b
            for beta in range(w):
                for _ in range(6):
                    h = rng.randrange(1, 2*W*W, 2)
                    u = rng.randrange(1, W, 2)
                    j = rng.randrange(1, W*W >> beta, 2) << beta
                    j -= W*W*rng.randrange(2)
                    a = min(beta, b)
                    x0 = rng.randrange(W) & ~(((1 << a)-1) << (w-beta))
                    last = set()
                    base = None
                    for xstar, y0 in product(range(1 << a), range(M >> a)):
                        x = x0 + (xstar << (w-beta))
                        z = u+W*x+W*W*y0
                        num = h*j*z
                        if base is None:
                            base = num
                        assert (num-base) % (W*W) == 0
                        assert (num-base)//(W*W) == (h*j >> beta)*xstar + h*j*y0
                        last.add(num//(W*W) % M)
                    assert len(last) == M
                    checks += 1
    print(checks, "extra block bijections checked.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check_paths()
    check_projection()
    check_phases()
    check_last_block()
