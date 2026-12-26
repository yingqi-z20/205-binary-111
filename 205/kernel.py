"""Sanity checks for the finite product formula in two-sources.md.

All polynomial coefficients are computed twice. Roundoff is used only in
these consistency tests. The proof of the bounds does not use test output.
"""
from collections import defaultdict
from math import cos, pi, sin
from cmath import exp
from random import Random


def angle(num, den):
    return exp(2j * pi * (num % den) / den)


def distribution(rng, bits, n):
    weights = defaultdict(int)
    for _ in range(n):
        weights[rng.randrange(1 << bits)] += rng.randrange(1, 6)
    total = sum(weights.values())
    return {i: y / total for i, y in weights.items()}


def marginals(mu, steps):
    out = [defaultdict(float) for _ in range(steps + 1)]
    for u, p in mu.items():
        for step, col in enumerate(out):
            col[u % (1 << step)] += p
    return out


def active(p, i, x):
    num = p[i + 1].get(x, 0)
    return 0.12 * p[i][x] <= num <= 0.88 * p[i][x]


def parts(s, r):
    total = s + 3
    if r:
        yield (0, total - r, r)
    i = r
    while i <= s:
        yield i, s - i, 3
        i += 3
    if i < total:
        yield i, 0, total - i


def run(rng, n, s, r, h):
    t = s + 3
    mu, nu = [distribution(rng, t + 2, rng.randrange(30, 100)) for _ in range(2)]
    f = {u: angle(rng.randrange(20), 20) for u in mu}
    g = {v: angle(rng.randrange(30), 30) for v in nu}
    a = marginals(mu, t)
    b = marginals(nu, t)
    blocks = list(parts(s, r))

    def tagged(u, v, i, j, d):
        return int(d == 3 and i < n and j < n and
                   active(a, i, u) and active(b, j, v))

    # Directly enumerate all pairs, including different high parts above t.
    direct = defaultdict(complex)
    for u, pu in mu.items():
        for v, pv in nu.items():
            count = sum(tagged(u % (1 << i), v % (1 << j), i, j, d)
                        for i, j, d in blocks)
            direct[count] += pu * pv * f[u] * g[v] * angle(h * 205 * u * v, 1 << t)

    # Propagate the polynomial vector through the local transition matrices.
    vec = defaultdict(complex)
    for v, p in nu.items():
        y = v % (1 << t)
        vec[0, y, 0] += p * g[v] / b[t][y]**.5
    for i, j, d in blocks:
        out = defaultdict(complex)
        for (u0, v1, degree), x in vec.items():
            v0 = v1 % (1 << j)
            q = b[j + d][v1] / b[j][v0]
            for digit in range(1 << d):
                u1 = u0 + (digit << i)
                p = a[i + d].get(u1, 0) / a[i][u0]
                if not p:
                    continue
                phase = angle(h * 205 * digit * v1, 1 << (j + d))
                out[u1, v0, degree + tagged(u0, v0, i, j, d)] += x * phase * (p*q)**.5
        vec = out
    answer = defaultdict(complex)
    for u, p in mu.items():
        y = u % (1 << t)
        for degree in range(len(blocks) + 1):
            answer[degree] += vec[y, 0, degree] * f[u] * p / a[t][y]**.5
    error = max(abs(answer[k]-direct[k]) for k in set(answer) | set(direct))
    assert error < 2e-13
    return error


def windows():
    vals = [v for v in range(64) if not (v & (v >> 1) & (v >> 2))]
    assert max(vals) == 54
    c = cos(9*pi/64)
    m = (1-c) * sum(sin(i*pi/8) for i in range(1, 8))**2
    assert 2*(cos(pi/8)-c)/m > 1/64
    assert 1.5*cos(pi/16)**33 < 63/64
    assert 2**(1/128) * 63/64 < exp(-1/100).real
    assert (257/256)**(1023/1024) * 2**(-2/1024) > exp(1/500).real


if __name__ == "__main__":
    windows()
    rng = Random(205)
    errors = [run(rng, n, s, r, 8*rng.randrange(-100, 101) + h)
              for n in (5, 7, 9) for s in (3, n, 2*n-3)
              for r in range(3) for h in range(1, 8)]
    print("tested:", len(errors), "maximum absolute discrepancy:", max(errors))
