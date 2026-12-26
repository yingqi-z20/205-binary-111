"""Rational checks and small exact tests for determinant.md. Run without -O."""
from fractions import Fraction as F
from math import comb
from itertools import product


def log_bounds(x, count=60):
    """Natural logarithm for rational x >= 1 using its atanh expansion."""
    z = F(x-1, x+1)
    lo = 2*sum(z**(2*i+1)/(2*i+1) for i in range(count))
    return lo, lo+2*z**(2*count+1)/((2*count+1)*(1-z*z))


def constants():
    lo2, hi2 = map(F, ('0.69314', '0.6932'))
    lo3, hi3 = map(F, ('1.0986', '1.09862'))
    for x, lo, hi in [(2, lo2, hi2), (3, lo3, hi3)]:
        u, v = log_bounds(x)
        assert lo < u < v < hi
    assert log_bounds(F('10.4001'))[1] < F('2.342')
    large = 10**6
    assert (1-F(9, large))*lo2 > F('0.6309')*hi3
    assert hi2/50 < F('0.013')*lo3
    assert (F(52, 100)+F(1, large))*hi2 < F('0.6309')*lo3
    K_min, K_max = F('0.1'), F('0.100001')
    R_max = F('0.16001')
    assert (8*K_max)/5+F(8, large) < R_max
    assert 2*(F('0.6309')-F('0.013')) > 11*K_max
    assert F('0.6309')/(8*K_max) > F('0.7886')
    assert F('0.6309')/(8*K_min) < F('0.79')
    theta = F('0.7886')
    value = F(2, 3)+theta-3*theta**2/8-F(1, 4)+F(1, 192)
    assert value*lo3 > F('1.0736') and hi3*F('1.25') < F('1.38')
    # Bound 2 log(2N)/N by monotonicity for N >= 800000.
    assert 2*800000 < 2**21 and 2*21*hi2 < 800000*F('0.00004')
    assert (R_max+4)/(4*K_min) < F('10.4001')
    assert (F('2.342')+F('1.5'))/8 <= F('0.48025')
    assert F('0.9921')**2 < F(63, 64)
    assert F(63, 64)*(1+F(40, 800000)) < F('0.9923')**2
    assert F('4.898')**2 < 24 < F('4.899')**2
    assert F('0.9923')*(R_max+F('4.899')/50)*hi2/(3*K_min) < F('0.59154')
    assert F('0.9921')*F('4.898')*lo3/(3*K_max) > 17
    assert F('0.00004')+F('0.48025')+F('0.59154') < F('1.072')
    print("Rational comparisons verified for n >= 1000000.")


def expansion():
    # Test (2) and both binomial translations in exact arithmetic.
    alpha, beta, J = -2, F(5, 7), 4
    for l, k in product(range(8), range(5)):
        z = (alpha**l-1)//3
        z0 = -(l % 3)
        assert (z-z0) % 3 == 0
        h = (beta/alpha**J)**l - 1
        for b in range(k, 17):
            assert sum(comb(j, k)*(z-z0)**(j-k)*comb(b, j)*z0**(b-j)
                       for j in range(k, b+1)) == comb(b, k)*z**(b-k)
        for r, s in product(range(5), range(4)):
            x, y = r+s*J, alpha**r*beta**s
            left = comb(x, k)*y**l
            right = alpha**(l*k)*sum(comb(s, a)*h**a for a in range(s+1))*sum(
                3**(b-k)*comb(b, k)*z**(b-k)*comb(x, b) for b in range(k, x+1))
            assert left == right
    print("Two binomial expansions and row translations verified.")


def words():
    for n in range(2, 13):
        for value in range(1 << (n-1), 1 << n):
            x = bin(value)[2:]
            mp = n
            for i in range(n):
                for j in range(n-i):
                    u = x[i:n-j]
                    for d in range(1, len(u)+1):
                        if u[d:] == u[:-d]:
                            mp = min(mp, i+j+d)
                            a = ((1 << d)-1)*int('0'+x[:i], 2)+int(u[:d], 2)
                            b = (int(u[-d:], 2) << j)-((1 << d)-1)*int('0'+x[n-j:], 2)
                            assert ((1 << d)-1)*value == (a << (n-i))-b
                            assert 0 <= a < (1 << (d+i)) and abs(b) < (1 << (d+j))
                            break
            for l in range(1, n//2+1):
                complexity = len({x[i:i+l] for i in range(n-l+1)})
                if complexity <= l:
                    assert mp <= complexity
    print("Period identity and finite-word complexity test through length 12 verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    constants()
    expansion()
    words()
