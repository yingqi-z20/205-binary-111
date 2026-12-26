"""Small independent tests of the finite algebra in the accompanying notes.

These tests enumerate short *words* and finite matrix sets. They do not search
for exponents, and they are not premises of the asymptotic proofs. Python >=3.9.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, comb
from random import Random


def check(test, *context):
    if not test:
        raise ArithmeticError(context)


def legal(x):
    return (x & (x >> 1) & (x >> 2)) == 0


def bits(x, n):
    return [(x >> i) & 1 for i in range(n-1, -1, -1)]


def cycle_output(word, p, q):
    # Use the four cyclic transition graphs directly, with exact path counts.
    sizes = (p, q, q, p)
    entries = []
    for a in range(p):
        counts = [[0]*m for m in sizes]
        counts[0][-a % p] = 1
        for bit in word:
            after = [v[-1:] + v[:-1] for v in counts]
            if bit:
                for j in range(3):
                    after[j+1][0] += counts[j][0]
            counts = after
        entries.append(counts[3][(len(word)-3-a) % p])
    return entries


def check_cycles():
    tests = 0
    for n in range(1, 13):
        p = isqrt(n)+1
        for k in range(2**n):
            w = bits(k, n)
            expected = [0]*p
            for j in range(n-2):
                if w[j:j+3] == [1, 1, 1]:
                    expected[j % p] += 1
            check(cycle_output(w, p, p+1) == expected, "cycle", n, k)
            tests += 1
    # Check the degree of the distinct odd-order roots in the proof.
    phi = list(range(601))
    for b in range(2, len(phi)):
        if phi[b] == b:
            for j in range(b, len(phi), b):
                phi[j] -= phi[j]//b
    for n in range(1, 10001):
        c = sum(phi[p] for p in range(isqrt(n)+1, isqrt(36*n)+1) if p & 1)
        check(c > n, "roots", n, c)
    print(f"Four-cycle transfer checked on {tests} words, root counts through n=10000.")


def check_division():
    tests = 0
    for R in (3, 5, 9, 11, 17, 27, 41, 81):
        for l in range(1, 7):
            D = 1 << l
            for w in range(D):
                groups = {}
                for r in range(R):
                    s, e = divmod(R*w+r, D)
                    if legal(e):
                        groups.setdefault(s, []).append((r, e))
                if not groups:
                    check(R < D, "unexpected empty set", R, l, w)
                    continue
                for s in range(min(groups), max(groups)):
                    check(s in groups and s+1 in groups, "empty group")
                    rp, ep = groups[s+1][0]
                    check(ep == 0, "head", R, w, s)
                    xi = s & 1
                    a = (R*xi+s)//2
                    for r, e in groups[s]:
                        check(divmod(2*D*a+e, R) == (xi*D+w, r))
                        check(divmod(2*D*a+D, R) == (xi*D+w, rp))
                        check(legal(e) and legal(D), "bad connection")
                        tests += 1
    print(f"Paired division paths checked on {tests} boundary pairs.")


# 2 x 2 matrix multiplication and row reduction over small prime fields.
def multiply(a, b, p):
    return tuple(sum(a[2*i+t]*b[2*t+j] for t in range(2)) % p
                 for i, j in product(range(2), repeat=2))


def basis(vectors, p):
    rows = {}
    for row in vectors:
        v = list(row)
        for j in sorted(rows):
            if v[j]:
                v = [(a-v[j]*b) % p for a, b in zip(v, rows[j])]
        if any(v):
            i = next(i for i, a in enumerate(v) if a)
            c = pow(v[i], -1, p)
            v = [(a*c) % p for a in v]
            for j, old in list(rows.items()):
                rows[j] = [(a-old[i]*b) % p for a,b in zip(old, v)]
            rows[i] = v
    return tuple(tuple(rows[i]) for i in sorted(rows))


def step(paths, matrices, R, p, cache):
    reached = [[] for _ in range(3*R)]
    for state, space in enumerate(paths):
        r,c = divmod(state,3)
        for bit in range(2-int(c == 2)):
            digit, s = divmod(2*r+bit, R)
            end = 3*s+(c+1 if bit else 0)
            if (space,digit) not in cache:
                cache[space,digit] = tuple(multiply(row, matrices[digit], p) for row in space)
            reached[end].extend(cache[space,digit])
    answer = []
    for v in reached:
        key = tuple(v)
        if key not in cache:
            cache[key] = basis(v, p)
        answer.append(cache[key])
    return tuple(answer)


def check_span():
    rng = Random(205)
    identity = ((1,0,0,1),)
    tests = 0
    for p in (2,3,7):
        gl = [x for x in product(range(p), repeat=4)
              if (x[0]*x[3]-x[1]*x[2]) % p]
        pairs = list(product(gl, repeat=2)) if p == 2 else [
                    (rng.choice(gl),rng.choice(gl)) for _ in range(18)]
        for matrices in pairs:
            for R in (1,9):
                cache = {}
                for start in ([0,1,2] if R==1 else [0,8,17,26]):
                    U = identity
                    paths = tuple(identity if j == start else () for j in range(3*R))
                    stop = (3*R*2)**2
                    seen = set()
                    for n in range(stop+3):
                        if U == paths[0] and all(V == U for V in paths):
                            # A repeat will make all later steps periodic.
                            if (U, paths) in seen:
                                break
                            seen.add((U,paths))
                        else:
                            seen.clear()
                            check(n < stop, "span", matrices, R, p, start, n)
                        paths = step(paths, matrices, R, p, cache)
                        key = ("U", U)
                        if key not in cache:
                            cache[key] = basis([multiply(x, A, p)
                                                for x in U for A in matrices], p)
                        U = cache[key]
                    tests += 1
    print(f"Exact matrix spans checked on {tests} starting configurations over F2, F3, F7.")


def lagrange(xs, z):
    answers = []
    for i, x in enumerate(xs):
        v = F(1)
        for y in xs[:i]+xs[i+1:]:
            v *= (z-y)/(x-y)
        answers.append(v)
    return answers


def extended_gcd(a, b):
    u, v, s, t = 1, 0, 0, 1
    while b:
        q = a//b
        a,b = b,a-q*b
        u,s = s,u-q*s
        v,t = t,v-q*t
    return a,u,v


def check_interpolation():
    from math import lcm
    cases = 0
    for mod in (1,3,5,9,41,205):
        for d in range(1,7):
            c = 5 % mod
            target = c + F(123456789*mod,2)
            # Choose many admissible point sets, eliminating odd denominators
            # by the explicit Bezout construction, then check every moment.
            pool = [j for j in range(c, 260000, mod) if legal(j)]
            valid = {}
            g = 0
            B = 12*d
            for i in range(0, min(len(pool)-d, 180), d+1):
                xs = pool[i:i+d+1]
                coeff = lagrange(xs, target)
                den = lcm(*(u.denominator for u in coeff))
                mul = den//gcd(den, 1 << B)
                g,a,b = extended_gcd(g,mul)
                valid = {x:a*v for x,v in valid.items()}
                valid.update({x:b*mul*v for x,v in zip(xs,coeff)})
                if g == 1:
                    break
            check(g==1, "test samples could not remove denominator", mod,d)
            check(all((v*(1 << B)).denominator == 1 for v in valid.values()))
            for k in range(d+1):
                check(sum(v*x**k for x,v in valid.items())==target**k, "moment", mod,d,k)
            cases+=1
    # Parity of the binomial test for every 9-bit pattern.
    for v in range(6):
        for x in range(512):
            check(comb(x,7*(2**v))%2==int(((x>>v)&7)==7))
    print(f"Exact dyadic interpolation checked in {cases} cases, plus the Lucas digit test.")


def check_bounds():
    lam = F(18392867,10**7)
    s = F("0.87914")
    check(lam**3 < lam**2+lam+1 and lam**s.denominator > 2**s.numerator)
    check(F("1.15")*s > F("1.011"))
    for t in map(F, ("0.9","1","1.155")):
        check(max(t-1,0)-(s-F(".5"))*(t-F(".67")) < -F(".02"))
        check(max(t-1,0)+t-F("1.34") < -F(".02"))
    print("Verified the two-scale real interpolation margins.")


if __name__ == "__main__":
    check_bounds()
    check_division()
    check_cycles()
    check_span()
    check_interpolation()

