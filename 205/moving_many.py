"""Small exact checks of the moving-window proof. Python 3.9+, standard library."""
from collections import defaultdict
from itertools import product
from math import factorial


def v2(x):
    assert x
    return (x & -x).bit_length() - 1


def log_neg3(bits):
    # log(1-4) = -sum 4^r / r.  2r-v_2(r) >= r.
    m = 1 << bits
    value = 0
    for r in range(1, bits):
        t = v2(r)
        value -= (1 << (2*r-t)) * pow(r >> t, -1, m)
    return value % m


def samples(h, n, ell, mod):
    if h == 1:
        # g0=1 tests the parity sign
        return 1 + (n << n), [615], 615 * ell * n
    if h == 2:
        return (1 << n) + 20**n, [205, 205 * ell], 205 * (ell**2//2 + ell * 5**n)
    if h == 3:
        return ((1 << n) + (1 << (2*n)) + (n << (3*n)),
                [205, 205 * ell, 205 * (ell + ell**2//2)],
                205 * (ell**2 + (ell**3//2) * pow(3, -1, mod) + n * ell))
    if h == 4:
        # 2^j + 12^j sampled at j=2n
        return ((1 << (2*n)) + 12**(2*n), [205, 0, 205 * ell, 0],
                205 * (ell**2//2 + ell * 9**n))
    raise ValueError(h)


def check_series():
    checked = carries = 0
    for h, k in product(range(1, 5), [16, 39, 57, 89, 121]):
        for n in [k+2, k+3, 2*k+1, 3*k]:
            bits = h*n+k
            mod = 1 << bits
            ell = log_neg3(bits+4)
            assert v2(ell) == 2
            m, y, g = samples(h, n, ell, mod)
            summands = [(x << (i*n)) % mod for i, x in enumerate(y + [g])]
            output = 205 * pow(3, m, mod) % mod
            assert output == sum(summands) % mod
            checked += 1
            p = 7
            mask = (1 << p)-1
            for z in range(k//3, k-p+1):
                offset = h*n+z
                incoming = sum(value % (1 << offset) for value in summands) >> offset
                assert 0 <= incoming <= h
                pbits = (incoming + sum(value >> offset for value in summands)) & mask
                assert pbits == (output >> offset) & mask
                carries += 1
    return checked, carries


def check_positions():
    grids = 0
    for h, A, B in product(range(1, 6), [1, 2, 3, 5, 7], [1, 2, 16]):
        table = [dict() for _ in range(h)]
        mult = defaultdict(int)
        for d in product(range(A), repeat=h):
            t = B * sum(x * A**i for i, x in enumerate(d))
            w = B * sum(i * x * A**i for i, x in enumerate(d))
            mult[h*t-w] += 1
            for i in range(h):
                key = d[:i]+d[i+1:]
                assert table[i].setdefault(key, w-i*t) == w-i*t
        assert max(mult.values()) <= factorial(h)
        assert sum(map(len, table)) == h * A**(h-1)
        grids += 1
    return grids


def check_bijections():
    # Nonconstant analytic parts up to a constant offset.
    ell = log_neg3(96)
    checks = 0
    for J, p, t in product([9, 10, 11], [4, 6], [0, 3, 15]):
        for x in [0, 2, 13, 17]:
            def check(s, fun):
                assert J > s
                mod = 1 << (J+s+p)
                return len({(fun(x+t+(a << J), mod) % mod) >> (J+s)
                            for a in range(1 << p)}) == 1 << p
            assert check(2, lambda n, mod: 615 * ell * n)
            assert check(4, lambda n, mod: 205 * ell * pow(5, n, mod))
            assert check(5, lambda n, mod: 205 * ell * pow(9, n, mod))
            checks += 3
            if x+t > 0:
                assert check(3 + v2(x+t), lambda n, mod: 205 * ell * n**2)
                checks += 1
    return checks


if __name__ == "__main__":
    series, carries = check_series()
    print("congruences", series, "carries", carries,
          "grids", check_positions(), "bijections", check_bijections())
