"""Integer certificates for correlations of short Fourier sums. Run without -O."""
from itertools import product
from fractions import Fraction as F
from fourier import Pol, idx, leading_minors


def quadratic():
    matrix = [
        [1000000, -55828, -13338, -55828, 580793, -31703, -13338, -31703, 337370],
        [3808, -25068, -28184, -137, 1354, 612, -34, -76, 810],
        [10, -63, -69, 0, 3, 2, 0, 0, 2],
    ]

    def entry(i, j):
        return Pol({m: matrix[abs(m)][3*i+j if m >= 0 else 3*j+i] for m in range(-2, 3)})
    D = [[entry(i, j) for j in idx] for i in idx]
    leading_minors(D)
    unit = 20
    p = Pol({1: 1, -1: 1})
    one, z, zero = Pol({0: 1}), Pol({1: 1}), Pol()
    A = [[one, z, zero], [one, zero, z], [one, zero, zero]]

    def diff(i, j):
        a = (unit+(-1)*p) * sum(A[k][i].conj()*D[k][l]*A[l][j]
                                 for k in idx for l in idx)
        return (2*172981*(unit**2+(-1)*p*p)*D[i][j].square_arg()
                -100000*unit*(a+a.negate_arg()))
    leading_minors([[diff(i, j) for j in idx] for i in idx])
    print('Weighted quadratic bound 1.72981')


def transitions():
    # Four run lengths, carries for d+h=a and c+h=b, carry for c-d+epsilon.
    states = [(0, 0, 0, 0, 0, 0, i) for i in (-1, 0, 1)]
    lookup = {q: i for i, q in enumerate(states)}
    rows = ([], [])
    for s in states:
        for h in range(2):
            row = []
            for c, d in product(range(2), repeat=2):
                aa, bb = d+h+s[4], c+h+s[5]
                runs = tuple((r+1)*x for r, x in zip(s, (aa % 2, bb % 2, c, d)))
                if 3 in runs:
                    continue
                for eps in (-1, 0, 1):
                    z = c-d+s[6]+eps
                    if z % 2:
                        continue
                    target = runs + (aa//2, bb//2, z//2)
                    if target not in lookup:
                        lookup[target] = len(states)
                        states.append(target)
                    row.append((lookup[target], 20 if eps == 0 else 1))
            rows[h].append(row)
    return rows


def check_transfer():
    rows = transitions()
    n = len(rows[0])
    assert n == len(rows[1]) == 196

    def single(v):
        return [sum(c*v[j] for h in rows for j, c in h[i]) for i in range(n)]

    def pair(v):
        # Sum_h A_h v A_h^T using sparse rows twice.
        out = [[0]*n for _ in range(n)]
        for a in rows:
            t = [[sum(c*v[j][p] for j, c in row) for p in range(n)] for row in a]
            for i in range(n):
                for k, row in enumerate(a):
                    out[i][k] += sum(c*t[i][j] for j, c in row)
        return out

    x = [1]*n
    for _ in range(18):
        x = single(x)
    y = single(x)
    assert all(100000*b <= 356024*20*a for a, b in zip(x, y))
    print('Single transfer 3.56024,', n, 'states')
    v = [[1]*n for _ in range(n)]
    for _ in range(16):
        v = pair(v)
    u = pair(v)
    assert all(1000*u[i][j] <= 6363*400*v[i][j] for i in range(n) for j in range(n))
    print('Double transfer 6.363,', n*n, 'states')



def exponents():
    # Q and R0 are the bounds in the correlation estimate.
    Q, R0 = F('3.56024'), F('1.72981')
    assert F('1.1')*F('5.736') < F('1.8392867')*Q
    assert (F('6.363')*2/Q**2)**5000 < (1 << 29)
    assert (Q*R0)**50000 < (1 << (3*43957-740))
    g, k, z, j = map(F, ('0.32875', '0.3619', '0.2962', '0.3815'))
    eta, sigma = F('0.0074'), F('0.1013')
    for a in (F('0.87914'), F('0.87915')):
        u = g+a-1
        v = g-(1-a)/2
        e = a-(1+z)/2 - (a/2-g)
        h = F('0.134')
        assert e >= F('0.1202')
        assert max((z-u)*h, z-v-e*h) < F('0.0119')
        assert 2*z-u-v-F('0.0119')-F('0.0029') > sigma
        assert 1+g-a > F(1, 4) and 1+2*g-a > F(1, 2)
        assert 1+g-a > a/2
        phi = -1+a+(g-z)/2+eta+sigma/2
        assert phi < 0
        X = g/2+2*k/3
        Y = 4*k/3
        U = 5*g/6+j+a/3
        V = 2*g/3+j/2+2*a/3
        Z = F('0.951')
        assert max(U,V+phi,V+2*phi+a/3-j/2-g/6) < Z
        d0 = 2*a-F('0.329')-3*j
        w1 = 2+3*a+2*g+4*k/3
        b1 = 1+a+X+Y-g
        w2 = 4+2*g+2*k/3+(g+z)/2+3*a/2-sigma/4-eta
        b2 = 1-g+Z
        assert w1-3-3*a+d0-a/3+(b1-1-a-a/2)/17 > F('0.13')
        assert w2-2-4*a-8*g/3+(b2-1-a-g/2)/17 > F('0.07')
        assert 1-a-(g-z)/2-eta-sigma/4+(Z-a-3*g/2)/17 > F('0.04')
        assert (14+F(4,17))*a-w1-w2-(b1+b2)/17 > F('0.0012')
        assert 1-F(121,86)*(1-a) < F('0.82997')
    print('All exponent comparisons passed.')


if __name__ == '__main__':
    quadratic()
    check_transfer()
    exponents()
