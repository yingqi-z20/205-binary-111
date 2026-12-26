"""Independent small checks for the comparisons in SOURCES.md. Python 3.10+."""
from itertools import zip_longest


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def factors(s):
    a, b = [0, 3], [1]
    for i in range(1, s + 1):
        scale = 3**(2**(s-i+1))
        aa, bb = mul(a, a), mul(b, b)
        a, b = [x-scale*y for x, y in zip_longest(aa, bb, fillvalue=0)], mul(a, b)
        yield a


def primitive_mod_three(a, k):
    c = [x*3**(k*j) for j, x in enumerate(a)]
    assert any(c)
    while all(x % 3 == 0 for x in c):
        c = [x//3 for x in c]
    return [x % 3 for x in c]


def is_simple_root(c, t):
    value = sum(x*t**j for j, x in enumerate(c))
    deriv = sum(j*x*t**(j-1) for j, x in enumerate(c) if j)
    return value % 3 == 0 and deriv % 3 != 0


def check_roots():
    polys = list(factors(4))
    assert [len(a)-1 for a in polys] == [2, 4, 8, 16]
    matches = []
    for k in range(15):
        row = []
        for i, a in enumerate(polys, start=1):
            c = primitive_mod_three(a, k)
            if all(is_simple_root(c, t) for t in (1, -1)):
                row.append(i)
        assert len(row) == 1, (k, row)
        matches.extend(row)
    assert matches == [4, 3, 4, 2, 4, 3, 4, 1, 4, 3, 4, 2, 4, 3, 4]
    print("s=4, factors with two simple unit roots modulo 3 at k=0..14:", *matches)


def check_words():
    assert 3**25 == 847288609443 and "111" not in bin(3**25)
    assert (205*3**25) % 8 == 7
    assert format(14, "b") == "1110" and format(14, "o") == "16"
    print("3^25, 205*3^25 and base-8 alignment examples OK")
    targets = {base - 10*j for base in (2047, 1018) for j in range(44)}
    assert len(targets) == 88
    for k in range(1, 12):
        hit = {b for b in range(2**k)
               if all("111" in bin((205*b+c) % 2**k) for c in range(205))}
        assert hit == (targets if k == 11 else set())
    print("All input blocks of widths 1..11 checked, first forcing width 11, count 88")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check_words()
    check_roots()
