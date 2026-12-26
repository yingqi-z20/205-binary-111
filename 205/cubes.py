"""Exact checks for the circle lemma and the matrix construction, k<=4."""
from itertools import combinations, permutations
from math import comb


def circle_check():
    for n in range(1, 9):
        for p in range(1, 9):
            x = max(n, p)
            y = x + (n == p < 8)
            for j in range(-19, 9):
                def f(a):
                    return max(0, j - a)
                assert 2 * (f(x) + f(y)) <= f(n) + f(n + 1) + f(p) + f(p + 1)
    total = sum((7 - i) * comb(19, i) for i in range(7))
    assert total == 66868 and total * 56 < 8 * (1 << 19)
    print("circle lemma", total, "/", 8 * (1 << 19))


def matrix_check(lam):
    k = len(lam)
    all_rows = (1 << k) - 1
    weights = [sum(t for j, t in enumerate(lam) if mask >> j & 1)
               for mask in range(1 << k)]
    assert weights[all_rows] == 0 and all(weights[1:-1])
    # The set of nonzero entries is stored as a mask. A second mask
    # records the negative entries among them.
    cols = [(all_rows, 0)]
    for r in range(1, k):
        for rows in combinations(range(k), r):
            mask = sum(1 << j for j in rows)
            flip = 1 << rows[0]
            block = [(a & mask, (b ^ flip) & a & mask) for a, b in cols]
            if weights[mask] > 0:
                cols += block
            else:
                cols = block + cols
    assert len(cols) == 1 << ((1 << k) - 2)
    # Compute the ordered sums directly by appending the last group.
    sums = {(0, ()): 1}
    for active, neg in cols:
        if not active:
            continue
        for (mask, groups), count in list(sums.items()):
            if not count:
                continue
            choices = active & ~mask
            a = choices
            while a:
                val = -count if (neg & a).bit_count() % 2 else count
                key = (mask | a, groups + (a,))
                sums[key] = sums.get(key, 0) + val
                a = (a - 1) & choices
    assert sums[all_rows, (all_rows,)] == 1
    for (mask, groups), val in sums.items():
        if not mask:
            continue
        ok = mask == all_rows and all(weights[sum(groups[:i])] < 0
                                      for i in range(1, len(groups)))
        assert val == (int(ok) * (-1)**(len(groups) - 1)), (lam, groups, val)
    return len(cols)


if __name__ == "__main__":
    circle_check()
    for w in ((1, -1), (1, 3, -4), (1, 2, 4, -7), (-3, -2, 1, 4)):
        for lam in permutations(w):
            length = matrix_check(lam)
        print(w, "all permutations checked,", length, "columns")
