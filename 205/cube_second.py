"""An integer certificate for the second moment over a common translate.

Use Python >=3.10 without -O.  No third-party packages.
"""
from collections import Counter
from itertools import product

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


def canonical(state, carry):
    a = tuple(sorted(state[:2]))
    b = tuple(sorted(state[2:]))
    return min((a+b,carry), (b+a,-carry))


def transitions():
    # Four tracks x,y,z,x+y-z and their translates by the same h.
    zero = (((0,0,0),)*4, 0)
    states, index = [zero], {zero:0}
    rows = ([], [])
    for state, carry in states:
        for h in range(2):
            edges = Counter()
            for x,y,z in product((0,1), repeat=3):
                last = x+y-z+carry
                a = x,y,z,last % 2
                new = []
                for bit,(u,v,r) in zip(a,state):
                    t = bit+h+r
                    new.append((bit*(u+1), (t%2)*(v+1), t//2))
                if any(3 in pair[:2] for pair in new):
                    continue
                end = canonical(new,last//2)
                if end not in index:
                    index[end] = len(states)
                    states.append(end)
                edges[index[end]] += 1
            rows[h].append(list(edges.items()))
    assert len(states)==334
    return rows


def one_side(rows, matrix):
    # Multiply on the left. Encode a whole row as a single integer.
    # For 17 steps no row entry exceeds 128^17 < 2^128, even in
    # intermediate products. Each base-2^128 digit is one entry.
    width = 16
    n = len(matrix)
    encoded = [int.from_bytes(b''.join(x.to_bytes(width,"little") for x in r),
                              "little") for r in matrix]
    result = []
    for edges in rows:
        y = sum(encoded[j]*a for j,a in edges).to_bytes(n*width,"little")
        result.append([int.from_bytes(y[j:j+width],"little")
                       for j in range(0,len(y),width)])
    return result


def advance(rows, matrix):
    # Each summand is T V T^t for a symmetric matrix V.  The first
    # multiplication is followed by a transpose, then the second one.
    a,b = [one_side(t,list(zip(*one_side(t,matrix)))) for t in rows]
    return [[x+y for x,y in zip(u,v)] for u,v in zip(a,b)]


def direct(level):
    size = 1 << level
    s = [x for x in range(size) if not (x & (x>>1) & (x>>2))]
    ans = 0
    for h in range(size):
        a = {x for x in s if (x+h)%size in s}
        e = sum((x+y-z)%size in a for x,y,z in product(a,repeat=3))
        ans += e*e
    return ans


def verify():
    rows = transitions()
    n = len(rows[0])
    v = [[1]*n for _ in range(n)]
    for j in range(17):
        w = advance(rows,v)
        if j<5:
            assert direct(j+1)==w[0][0]
        if j==16:
            assert all(1000*y <= 38432*x for u,t in zip(v,w)
                        for x,y in zip(u,t))
        v = w
    assert 38432**10000 < 1000**10000 * 2**52643
    assert 526430-100000 < 2*(8*87914-500000+9910)  # conservative margin
    print("334 states, direct comparison through 5 bits")
    print("1000 T^17(1) <= 38432 T^16(1), log2(38.432) < 5.2643")


if __name__=="__main__":
    verify()
