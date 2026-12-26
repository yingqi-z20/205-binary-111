"""Rational checks for joint800.md. The filter and Young bounds have their own checks."""
from fractions import Fraction as F
from filter_bounds import ALPHA, TARGETS, log2

if not __debug__:
    raise RuntimeError('Run without -O')

alpha = ALPHA[0][0]
delta = 1-alpha
p, eps = F('.313075'), F('1e-8')
T = 1/p-3
gain = F('.0542')
assert 0 < T < F('.195')
assert F('.16')*(2*alpha-1)-log2(F('1.322'))[1]/6 > gain
# Upper bound is increasing in A and alpha.
main = 1-(2-p-5*eps)*(1-ALPHA[0][1])+p*(ALPHA[1][1]-ALPHA[0][1])
print('weighted main exponent <=',float(main))
assert main < F('.799997')

def D(s,q,code):
    return F(TARGETS[s][q,code],100000)

xi = [{20:F('.31035'),18:F('.36606')},{20:F('.27443'),18:F('.32583')}]
assert 1-F(4,3)*(alpha-F('.3619')) < xi[0][20]
assert (2*(delta+F('.32875'))+3*xi[0][20])/5 < xi[0][18]
k = F('.217')
a,u,b = F('.00038'), F('.02545'), F('.05935')
for s in (0,1):
    for q in (20,18):
        if s:
            assert (1+D(s,q,0))/4 <= xi[s][q]
        pair = (D(s,q,4)+D(0,15,2))/2
        triple = D(s,q,5)/2+D(0,15,3)-F(1,2)
        bonus = (q==18)*u
        assert pair <= 2*xi[s][q]-a-bonus
        assert triple <= 2*xi[s][q]+b-bonus
    assert F(3,4)*(F(10,3)*xi[s][18]-3*xi[s][20]) < k
v = 1-D(0,15,1)
assert v == F('.1597')
E1, E2 = F('.0486'), F('.0991')
assert F('5.2643')/2-F(1,2) < 8*alpha-5+E2
assert log2(F('8.465')/8)[1]+2 < 8*alpha-5+E1
c, rho = F('.0292'), F('.0206')
assert E2-E1 == F('.0505')
assert v/2-(E2-E1) > c
assert delta-v/2 < 2*rho

w = F('.09')
A = (1-w)/2
q = (alpha-F('.32875'))*A+alpha*w/2
s = max(A,A+w-2*F('.1202')*(A-w))
for y in (p,2*p):
    small = 4*eps+(y-p)*delta+max(y-p,s*y)-2*q*y
    print('small y',float(y),'J/n',float(small))
    assert small < F('-.011')

h = (k-F('.46')*u)/(1+u)
P,Q,L = F('.04')+h,F('.29')-h,F('.42')
assert min(P,Q,L)>0 and P+Q+L==F('.75')
assert k-u*(P+L)==h and 0<h<F('.25')
assert F('.71')-P-L==F('.25')-h and F('.71')-Q-L==h

def e(z):
    return 4*eps/p+(1+z)*delta

for z in (0,T,1,1+T):
    t = z-1
    mix = max(0,z-T)
    x = (1-mix)*xi[0][20]+mix*xi[1][20]
    base = e(z)+F('.75')*(2*x-1)+(E1+(2*delta-gain)*z)/4
    k0 = E2-E1-t/4
    assert k0>0
    single = base+k*k0
    print('lambda',float(z),'J0',float(base),'single',float(single))
    assert single < F('-.0046')
    if t>=0:
        dual = base+h*(k0+rho*t)-(F('.25')-h)*c*(1-t)-(P+L)*a*(1-t)+L*(a+b)*t
        print('double',float(dual))
        assert dual < F('-.00036')
B = e(1+T)+delta*(3+T)
assert B<F('.652')
x = F('.652')
for i in range(3):
    x = max(F('-.00036'),-F(1,2)+F(3,4)*F('.652')+x/4)
    print('exceptional step',i+1,float(x))
assert x<=F('-.00036')
assert p*F('.00036')>F('.0001')
print('All endpoint bounds passed.')
