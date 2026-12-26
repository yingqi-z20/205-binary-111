"""Integer checks for the bounds on pairs of words in overlap.md (Python 3.10+)."""
from itertools import product
from math import lcm

WEIGHT = (1000, 887, 939, 921, 919, 914, 903, 961)
SCALE = lcm(*WEIGHT)
ZERO = (0, 0, 0)


def states(width):
    return list(product(range(3), range(3), (0, 1), range(1 << width)))


def child(q, x, bit, width):
    """Update runs, carry, and the known part of the difference."""
    a, b, carry, z = q
    temp = x + (z & 1) + carry
    ap = (a + 1) * x
    bp = (b + 1) * (temp & 1)
    if ap == 3 or bp == 3:
        return None
    return ap, bp, temp // 2, (z >> 1) + (bit << (width - 1))


def allowed(q):
    a, b, carry, z = q
    return (a, b) != (2, 2) or (z & 1) == carry


def verify(rows, active, scale, numerator, denominator=10000, depth=80):
    """Each row is a list of actions. Each action is a list of (child, multiplier)."""
    def apply(v):
        return [max(sum(v[j] * c for j, c in action) for action in row)
                for row in rows]
    v = [1] * len(rows)
    for _ in range(depth):
        v = apply(v)
    u = apply(v)
    assert [x > 0 for x in v] == active
    assert all(denominator * y <= numerator * scale * x for x, y in zip(v, u))
    print(len(v), "states,", sum(active), "active, factor", numerator, "/", denominator)


def short(d, numerator):
    index = {q: i for i, q in enumerate(states(d))}
    rows = []
    for q in index:
        row = []
        for t in (0, 1):
            action = []
            for x in (0, 1):
                r = child(q, x, t ^ x, d)
                if r is not None:
                    action.append((index[r], 1))
            row.append(action)
        rows.append(row)
    verify(rows, [allowed(q) for q in index], 1, numerator)


def weighted():
    index = {(q, s): i for i, (q, s) in enumerate(product(states(4), range(4)))}
    rows = []
    for q, s in index:
        z = q[-1]
        front = WEIGHT[min(z, 15-z)]
        row = []
        for bit, choice in product(range(2), repeat=2):
            action = []
            for x in (0, 1):
                r = child(q, x, bit, 4)
                if r is None:
                    continue
                u = choice ^ x
                end = WEIGHT[s if u == 0 else 7-s]
                next_s = s//2 if u == 0 else 3-s//2
                action.append((index[r, next_s], (SCALE // front) * end))
            row.append(action)
        rows.append(row)
    verify(rows, [allowed(q) for q, s in index], SCALE, 17247)


# Exact comparisons in Z[lambda] for the last d levels.
U = 1 << 100
L, R = U, 2 * U
while R - L > 1:
    m = (L + R) // 2
    if m**3 < m*m*U + m*U*U + U**3:
        L = m
    else:
        R = m


def sign(v):
    if v == ZERO:
        return 0
    a, b, c = v
    lower = a*U*U + b*U*(L if b >= 0 else R) + c*(L if c >= 0 else R)**2
    upper = a*U*U + b*U*(R if b >= 0 else L) + c*(R if c >= 0 else L)**2
    assert lower > 0 or upper < 0
    return 1 if lower > 0 else -1


def compare(a, b, k=1):
    return sign(tuple(x - k*y for x, y in zip(a, b)))


def terminal():
    def step(v):
        out = {}
        for q in v:
            best = ZERO
            for bit in range(2):
                x = v.get(child(q, 0, bit, 4), ZERO)
                y = v.get(child(q, 1, bit, 4), ZERO)
                cand = tuple(i+j for i, j in zip(x, y))
                if compare(cand, best) > 0:
                    best = cand
            z = q[-1]
            h = 1000 * (SCALE // WEIGHT[min(z, 15-z)])
            a, b, c = best
            # lambda^(-1) = lambda^2-lambda-1.
            out[q] = (h*(b-a), h*(c-a), h*a)
        return out
    base = ((1, 0, 0), (-1, 1, 0), (-1, -1, 1))
    v = {}
    for q in states(4):
        a, b, c, z = q
        v[q] = base[max(a, b)] if z == 15*c else ZERO
    for _ in range(16):
        v = step(v)
    u = step(v)
    assert all(sign(v[q]) == int(allowed(q)) and compare(u[q], v[q], SCALE) == 0 for q in v)
    print(len(v), "terminal states, exact fixed point after 16 steps")


if __name__ == "__main__":
    short(1, 17856)
    short(2, 17503)
    short(3, 17288)
    short(4, 17180)
    weighted()
    terminal()
    assert 17288**1000 < (10000**1000 << 790)
    assert 17288**50000 < (10000**50000 << 39489)
    assert 17247**1000 < (10000**1000 << 787)
    assert 17856**1000 < (10000**1000 << 837)
    assert 17503**1000 < (10000**1000 << 808)
    print("All checks passed.")
