"""Independent arithmetic checks for the separation degree theorem.
No search over exponents. Python 3 standard library only.
"""
from bisect import bisect_left
from functools import lru_cache
from itertools import combinations_with_replacement
from math import log2
from random import Random


def require(pred, context):
    if not pred:
        raise AssertionError(context)


def valuation(u):
    if not u:
        return float("inf")
    return (u & -u).bit_length()-1


def greedy(A, x):
    """Compute all optimal advantages by a direct minimization at each step."""
    vals = {a: 0 for a in A}
    base = score = 0
    optimal = []
    while vals:
        a = min(vals, key=vals.__getitem__)
        score = max(score, vals.pop(a)-base)
        optimal.append(score)
        base += valuation(a-x)
        for b in vals:
            vals[b] += valuation(b-a)
    return optimal + [float("inf")]


@lru_cache(maxsize=4096)
def merged(A):
    if len(A) <= 1:
        return (0,)*len(A)
    out = []
    for bit in (0, 1):
        child = tuple((a-bit)//2 for a in A if (a & 1) == bit)
        out += [i+e for i, e in enumerate(merged(child))]
    return tuple(sorted(out))


def tree(A, x, q):
    """Disjoint groups of siblings, processed from deep to shallow."""
    g = {}
    for a in A:
        k = valuation(a-x)
        g.setdefault(k, []).append(a >> (k+1))
    total = 0
    s = q
    factors = []
    for k in range(max(g, default=-1), -1, -1):
        B = tuple(sorted(g.get(k, [])))
        values = [i+e for i, e in enumerate(merged(B))]
        j = bisect_left(values, s)
        total += j
        factors.append((k, j))
        s += total
    return total, factors


def brute(A, x, q):
    for d in range(1, len(A)+1):
        for rr in combinations_with_replacement(A, d):
            base = sum(valuation(x-a) for a in rr)
            if all(sum(valuation(b-a) for a in rr) >= base+q for b in A):
                return d
    raise AssertionError((A, x, q))


def check():
    rng = Random(2783)
    ntests, nmult, nwords = 0, 0, 0
    for case in range(500):
        count = rng.randint(1, 16)
        *A, x = rng.sample(range(-80, 81), count+1)
        v = greedy(A, x)
        for q in (1, 2, 3, 5, 11, 47):
            d, f = tree(A, x, q)
            require(d == bisect_left(v, q), (A, x, v, d, f))
            if count <= 6:
                require(d == brute(A, x, q), (A, x, q))
                nmult += 1
            ntests += 1
    for n in range(5, 13):
        nums = range((1 << (n-1))+5, 1 << n, 8)
        clean = [a for a in nums if "111" not in bin(a)]
        for x in nums:
            if "111" not in bin(x):
                continue
            nwords += 1
            for mod in (1, 3, 5, 9, 15):
                A = [a for a in clean if (x-a) % mod == 0]
                v = greedy(A, x)
                for q in (1, 2, 3, 5, 8, 19, 64):
                    d, f = tree(A, x, q)
                    require(d == bisect_left(v, q), (n, x, mod, v, d, f))
                    ntests += 1
    print(f"Matched {ntests} greedy and tree computations, including {nwords} "
          f"illegal targets and {nmult} comparisons with direct multiset search.")


def check_paths():
    # Full legal paths, counted by state, over 400 steps for an independent
    # test of the first and second derivatives of the generating function.
    R = [1., 1., 1.]
    for _ in range(100):
        x, y, z = R
        R = [(1/(1+x)+1/(1+y))**-1, (1/(1+x)+1/(1+z))**-1, 1+x]
    a = [log2(1+1/x) for x in R]
    require(max(R[j]/(R[0]+1) for j in (0,1)) < .60, R)
    lam = 1.8
    for _ in range(100):
        lam = 1+1/lam+1/lam**2
    require(abs(lam**3-lam**2-lam-1) < 1e-13, lam)
    c = [sum(a[:i]) for i in (1, 2, 3)]
    p = [lam**(-i) for i in (1, 2, 3)]
    u = sum(pi*ci for pi, ci in zip(p, c))
    m = sum(pi*i for i, pi in enumerate(p, 1))
    mean = u/m
    var = sum(pi*(ci-i*mean)**2 for i, (pi, ci) in enumerate(zip(p, c), 1))/m
    C = [(0., 0., 0.), (1., 0., 0.), (0., 0., 0.)]
    for j in range(1, 401):
        D = [[0., 0., 0.] for _ in range(3)]
        for s, (w, b, f) in enumerate(C):
            for t in ((0, s+1) if s < 2 else (0,)):
                D[t][0] += w
                D[t][1] += b + w*a[t]
                D[t][2] += f + 2*b*a[t] + w*a[t]**2
        C = D
        if j in (100, 400):
            w, b, f = C[2]
            m1 = b/w
            m2 = f/w-m1*m1
            if j == 100:
                first = m1, m2
            else:
                require(abs((m1-first[0])/300-mean)<1e-9, mean)
                require(abs((m2-first[1])/300-var)<1e-9, var)
    print(f"Path statistics matched: mean={mean:.10f}, V={var:.10f}, "
          f"(11/8) mean={11*mean/8:.10f}, 1.362 mean={1.362*mean:.10f}.")


if __name__ == "__main__":
    check()
    check_paths()
