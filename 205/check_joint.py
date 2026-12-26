"""Exact exponent comparisons and small cross-checks for joint573.md."""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd
from cmath import exp, pi


def parameters():
    def log_bounds(z):
        t = (z - 1)/(z + 1)
        s = sum(2*t**(2*i+1)/(2*i+1) for i in range(20))
        return s, s + 2*t**41/(41*(1-t*t))

    v = F('1.83928675521416')
    w = F('1.83928675521417')
    assert v**3-v**2-v-1 < 0 < w**3-w**2-w-1
    alpha_lo = log_bounds(v)[0] / log_bounds(F(2))[1]
    alpha_hi = log_bounds(w)[1] / log_bounds(F(2))[0]
    eps, gamma = F('.000001'), F('.573')
    p = 1-gamma-5*eps
    assert F('.87') > 2*p and (1-p) < F('1.35')*p
    for alpha in [alpha_lo,alpha_hi]:
        e = 1-(1+gamma)*(1-alpha)
        assert F('.80989732')< e < F('.80989733')
        print('alpha',float(alpha),'exponent',float(e))
    for alpha in [F('.87914'),F('.87915')]:
        delta, a = 1-alpha, alpha-F('.329')
        eta = 2*a-1
        xi = 1-F('1.5')*(alpha-F('.3815'))
        rho = delta+eta
        # carry-energy.md, ratios-energy.md
        assert 4*xi-3*delta < F('.652')
        assert F('.652')/2 < F(1,3)
        assert F('.54')*(2-rho) < 1
        assert 2*rho < F('.46')
        assert 2*rho*F('1.2') < F('.54')
        assert delta*F('1.35') < F(2,3)*F('.27')
        assert eta/rho > F(1,3)
        assert F('1.2')*eta-F('.15')*delta > F('.10') > F('.27')/3
        # joint573.md
        theta = alpha-(1+F('.2962'))/2
        E = 2*eps+gamma*delta
        assert theta>F('.231')
        assert E+F('.60')*(1-2*theta)-p < -F('.034')
        for lo, hi, om in [('.60','.80','.09'),('.80','.87','.14')]:
            omega = F(om)
            u = (1-omega)/2
            q = (alpha-F('.32875'))*u+alpha*omega/2
            s = max(u,u+omega-2*F('.1202')*(u-omega))
            for y in [F(lo),F(hi)]:
                assert E+max(y-p,s*y)-2*q*y < -F('.004')
        for y in [F('.87'),F(1)]:
            assert E+delta*y-p/2+F('.652')*(3*p-y)/8 < -F('.00048')


def is_safe(x):
    return (x & (x>>1) & (x>>2)) == 0


def ord2(x):
    return (x & -x).bit_length()-1


def collision_test():
    total = groups = injected = 0
    for r in range(2,8):
        R = 1 << r
        for b in range(r+1,r+3):
            d = r+b
            Q = 1 << b
            for c in range(1,R*Q,2):
                Z = defaultdict(list)
                for u in range(1,R,2):
                    p, v = divmod(c*u % (R*Q),R)
                    Z[p].append((u,v))
                direction = None
                total += 1
                for points in Z.values():
                    if len(points) < 2:
                        continue
                    a, b0 = points[0]
                    for u,v in points[1:]:
                        h = gcd(u-a,v-b0)
                        step = ((u-a)//h,(v-b0)//h)
                        if direction is None:
                            direction = step
                        assert direction == step and step[0]&step[1]&1
                if direction is None:
                    continue
                groups += 1
                i,j = direction
                z = (c*i-j) % (R*Q)
                t = d-ord2(z) if z else 0
                h = max(i,abs(j)).bit_length()-1
                k = r-t-h
                assert k>=1 and d-t>=r
                if 4*h-d+t <= 0:
                    continue
                f2 = max(0,r-(4*h-d+t))
                assert 4*k <= 3*r-d+f2-3*t and k<=h
                mask = (1<<k)-1
                for points in Z.values():
                    if len(points)<2:
                        continue
                    injected += 1
                    for coord, pos in [(0,t),(1,t),(int(abs(j)>i),r-k)]:
                        assert len({(uv[coord]>>pos)&mask for uv in points})==len(points)
    assert injected>0
    print('directions, c with collisions, tested fibers:', total, groups, injected)


def projection_test():
    checked = 0
    for n in range(3,9):
        N = 1 << n
        Z = [205*pow(9,t,8*N) % (8*N) for t in range(N)]
        f = [is_safe(z) for z in Z]
        for j in range(1,n+1):
            D = 1 << j
            M = 8*D
            g = [0.0]*M
            for t, z in enumerate(Z):
                g[z%M] += f[t]*D/N
            assert sum(g)>0
            W = [exp(-2j*pi*x/M) for x in range(M)]
            Fhat = [abs(sum(f[t]*W[((8*h*t)%M)] for t in range(N))/N)**2
                    for h in range(D)]
            support = [z for z in range(5,M,8) if g[z]]
            Ghat = [sum(g[z]*W[x*z%M] for z in support)/M for x in range(M)]
            for u in range(D):
                c = pow(9,u,M)
                cu = sum(Fhat[h]*W[(-8*u*h)%M] for h in range(1,D,2))
                rhs = 8*sum(Ghat[x]*Ghat[c*x%M].conjugate() for x in range(1,M,2))
                mid = sum(g[z]*(g[z*c%M]-g[(z*c+M//2)%M]) for z in support)/(2*D)
                assert abs(cu-rhs)<1e-12 and abs(mid-rhs)<1e-12
                checked += 1
    print('primitive frequency projections:',checked)


def phase_test():
    # Split the physical variable at b=4,5 and sum over the upper frequency.
    checked = 0
    for r,b in ((3,4),(3,5),(4,5)):
        R,Q = (1<<r),(1<<b)
        M = R*Q
        W = [exp(2j*pi*x/M) for x in range(M)]
        # Low strings with and without a fixed residue and last-state condition.
        for A,B in [([z for z in range(Q) if is_safe(z)],
                     [z for z in range(Q) if is_safe(z) and z%8==5]),
                    ([z for z in range(Q//2) if is_safe(z)],
                     [z for z in range(Q) if is_safe(z) and z>=Q//2])]:
            left = [sum(W[(x*z)%M] for z in A) for x in range(M)]
            right = [sum(W[(-x*z)%M] for z in B) for x in range(M)]
            for c in range(1,M,2):
                for u in range(1,R,2):
                    p,v = divmod(c*u,R)
                    x = sum(left[u+R*y]*right[c*(u+R*y)%M] for y in range(Q))
                    y = Q*sum(W[((c*i%Q)*u-i*v-i*p*R)%M] for i in B if c*i%Q in A)
                    assert abs(x-y)<1e-10
                    checked+=1
    print('phase sums:',checked)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions are required')
    parameters()
    collision_test()
    projection_test()
    phase_test()
