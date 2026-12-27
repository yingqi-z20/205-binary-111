"""Independent integer checks for A22 and M03. Python >= 3.10. No external libraries."""
import argparse
import subprocess
import sys
from fractions import Fraction
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent


def solve_orbits(multiplier, depth):
    # A dyadic interval [a/D, (a+1)/D) maps to s consecutive cells modulo D.
    # Start with the seven admissible 3-bit cells. Keep cells with a successor
    # for EACH of x -> 2x and x -> multiplier*x. This is only an upper bound.
    cells = set(range(7))
    for j in range(4, depth + 1):
        d = 1 << j
        cells = {2*a+b for a in cells for b in (0, 1)}
        while True:
            keep = {a for a in cells if all(
                any((a*s+i) % d in cells for i in range(s))
                for s in (2, multiplier))}
            if keep == cells:
                break
            cells = keep
    # Uniqueness of the doubling successor forces the entire binary expansion.
    succ = {}
    for a in cells:
        (succ[a],) = [x for x in ((2*a) % d, (2*a+1) % d) if x in cells]
    # Solve x_next = 2*x - digit exactly on cycles, then propagate backwards.
    values = {}
    for start in sorted(cells):
        if start in values:
            continue
        order, where, a = [], {}, start
        while a not in values and a not in where:
            where[a] = len(order)
            order.append(a)
            a = succ[a]
        if a not in values:
            cycle = order[where[a]:]
            bits = "".join(str(int(2*k >= d)) for k in cycle)
            values[a] = Fraction(int(bits, 2), (1 << len(cycle))-1)
        for k in reversed(order):
            x = (values[succ[k]] + int(2*k >= d)) / 2
            assert values.setdefault(k, x) == x
    # This closes the gap between possible cells and true surviving points.
    assert all(a <= d*x < a+1 for a, x in values.items())
    points = set(values.values())
    assert len(points) == len(cells)
    for x in points:
        assert 0 <= x < Fraction(7, 8)
        assert (2*x) % 1 in points and (multiplier*x) % 1 in points
    return sorted(points)


def check_orbits(write):
    rows = ["M\tnumerator\tdenominator"]
    original = subprocess.check_output(
        [sys.executable, "-B", str(HERE.parents[1] / "205/neighbors.py"), "--list"],
        text=True).splitlines()
    for m, depth, count, denom in ((3, 14, 115, 189), (9, 21, 509, 5256)):
        points = solve_orbits(m, depth)
        (j,) = [i for i, line in enumerate(original) if line.startswith(f"M {m} ")]
        assert points == [Fraction(s) for s in original[j+1].split()]
        assert len(points) == count and max(x.denominator for x in points) == denom
        rows += [f"{m}\t{x.numerator}\t{x.denominator}" for x in points]
        print(f"A22: M={m}, binary depth={depth}, points={count}, max denominator={denom}")
    path = HERE / "orbits.tsv"
    if write:
        path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    assert path.read_text(encoding="utf-8").splitlines() == rows


def v2(x):
    x = abs(x)
    assert x
    return (x & -x).bit_length()-1


def allowed(x):
    return "111" not in bin(x)


def polynomial(j):
    # Coefficients of 205 * z * (z-1) * ... * (z-j+1), in ascending order.
    p = [205]
    for a in range(j):
        p = [x-a*y for x, y in zip([0]+p, p+[0])]
    return p


def evaluate(p, z):
    y = 0
    for x in reversed(p):
        y = y*z+x
    return y


def check_binomial():
    # Use the coarser loss v2(j!) from the integer numerator, rather than log2(j).
    # Depth 43 leaves at least 36 common certified bits.
    polys = [(polynomial(j), factorial(j)) for j in range(1, 9)]
    live = {0}
    for n in range(1, 44):
        live = {x for a in live for x in (a, a+(1 << (n-1))) if all(
            allowed((evaluate(p, x)//d) % (1 << max(0, n-v2(d))))
            for p, d in polys)}
    roots = {0, 1, 2, 5}
    assert len(live) == 40
    assert {x % (1 << 36) for x in live} == roots
    for a in sorted(roots):
        units = set()
        for p, d in polys:
            c = evaluate(p, a)
            assert c % d == 0 and 0 <= c//d < 4096 and allowed(c//d)
            b = evaluate([j*y for j, y in enumerate(p)][1:], a)
            t = v2(b)-v2(d)
            assert -3 <= t <= 0
            units.add((b >> v2(b)) * pow(d >> v2(d), -1, 8) % 8)
        assert units == {1, 3, 5, 7}
    print("M03: depth=43, survivors=", len(live), "mod 2^36 =", sorted(roots),
          "all four derivative unit classes at each point")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate orbits.tsv")
    check_orbits(parser.parse_args().write)
    check_binomial()
