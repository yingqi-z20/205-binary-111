"""Exact classification of the binary no-111 orbits for x -> M*x mod 1."""
from fractions import Fraction
from collections import Counter
import sys


def classify(M, J, report=False):
    D, nodes = 8, set(range(7))
    discarded = 0
    for step in range(1, J + 1):
        D *= M
        nodes = {M*b+r for b in nodes for r in range(M) if (M*b+r) % 8 != 7}
        rounds = 0
        while True:
            rest = {a for a in nodes if 2*a % D in nodes or (2*a+1) % D in nodes}
            if len(rest) == len(nodes):
                break
            nodes = rest
            rounds += 1
        print("level", M, step, "nodes", len(nodes), "rounds", rounds)
        discarded += rounds

    succ = {}
    for a in nodes:
        (succ[a],) = (u for u in (2*a % D, (2*a+1) % D) if u in nodes)
        assert all(a // M**j % 8 < 7 for j in range(J+1))

    # Read off prefix and cycle; verify that the coded numbers really are in
    # their half-open intervals and satisfy the doubling equations.
    values = {}
    stats = Counter()
    for start in nodes:
        a, pos, word = start, {}, 0
        while a not in pos:
            pos[a] = len(pos)
            word = 2*word + (2*a >= D)
            a = succ[a]
        k, p = pos[a], len(pos)-pos[a]
        stats[k, p] += 1
        x = Fraction(word-(word >> p), (1 << k)*((1 << p)-1))
        assert 0 <= x < 1 and int(D*x) == start
        values[start] = x
    assert all((2*x) % 1 == values[succ[a]] for a, x in values.items())
    rad = max(k for k, p in stats)
    period = max(p for k, p in stats)
    core = sum(c for (k, p), c in stats.items() if k == 0)
    allowed = set(values.values())
    assert len(allowed) == len(nodes)
    sizes = [len(allowed)]
    while True:
        rest = {x for x in allowed if (M*x) % 1 in allowed}
        if rest == allowed:
            break
        allowed = rest
        sizes.append(len(allowed))
    # Independent sufficiency check for the final rational set.
    for x in allowed:
        y, seen = x, set()
        while y not in seen:
            seen.add(y)
            assert y < Fraction(7, 8)
            y = 2*y % 1
        assert (M*x) % 1 in allowed
    print("M", M, "discarded", discarded, "transient", rad, "period", period,
          "core", core, "sizes", sizes, "max denominator", max(x.denominator for x in allowed))
    if report:
        print(" ".join(map(str, sorted(allowed))))
    return discarded, rad, period, core, sizes


def verify_intervals():
    N = 28 * 10**15
    c = [27720000000000000, 277199999999808, 767867035819, 979422048, 643741, 66]
    for i, (A, D) in enumerate(zip([1, 8, 16, 26, 36], [10, 19, 28, 39, 50])):
        assert 100*(c[i]-39)*2**A >= 127*N
        assert 100*(c[i]-39)*2**D >= 8*127*N*(A+8)**2
        assert c[i+1] == (c[i]-39)//D**2-191
    assert 100*c[0] == 99*N


if __name__ == "__main__":
    assert __debug__, "run with Python assertions enabled"
    verify_intervals()
    show = "--list" in sys.argv
    result3 = classify(3, 9, show)
    result9 = classify(9, 8, show)
    assert result3 == (51, 11, 18, 76, [155, 141, 129, 115])
    assert result9 == (173, 38, 18, 176, [811, 640, 582, 562, 546, 530, 512, 509])
