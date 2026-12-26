"""Exact exponent checks for joint603.md and small parity checks."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError('Use Python with assertions enabled')


def verify():
    g,eps=F('.603'),F('.000001')
    p=1-g-5*eps
    A=F('.87914')
    d=1-A
    e=2*eps+g*d
    assert 2*p<F('.8')<1<3*p
    assert e+F('.6')*(1-2*F('.231'))-p < F('-.0006')
    for lo,hi,w in [('.60','.765','.09'),('.765','.80','.14')]:
        w=F(w)
        v=(1-w)/2
        q=(A-F('.32875'))*v+A*w/2
        s=max(v,v+w-2*F('.1202')*(v-w))
        for y in [F(lo),F(hi)]:
            assert e+max(y-p,s*y)-2*q*y<F('-.0006')
    assert e+d-p/2<F('-.004')
    assert 1-d/(2*(d+F('.069')))>F('.68')
    x,y=F('.31035'),F('.36606')
    assert 1-F(4,3)*(A-F('.3619'))<x
    assert F(2,5)*(1-A+F('.32875'))+F(3,5)*x<y
    def D(q):
        return F('.862')-3*(q-1)*(F('.862')-F('.349'))
    assert (D(F(4,3))+D(1))/4<=x and (D(F(6,5))+D(1))/4<=y
    assert F(3,4)*(F(10,3)*y-3*x)<F('.217')
    z=F('.112')
    for d0 in [F('.12085'),d]:
        for t in [F('.8'),F(1)]:
            K=(3*p-t+2*z)/4
            j4=e+F(3,4)*(2*x-1)*p+F('.0486')/4*p+d0*(t-2*p)/2+F('.217')*K
            j2=e+d0*t-p/2+F('.326')*K+max(-F('.68')*z,-z/2-F('.069')*p+d0*(t-2*p))/2
            assert j4<F('-.00026') and j2<F('-.00018')
            print('d,y',float(d0),float(t),'J4,J2',float(j4),float(j2))
    assert 1-(1+g)*(1-F('.879147'))<F('.80628')
    # Sign checks for piecewise affine maxima.
    assert F('.12085')/2-F('.217')/4>0
    assert F('.12085')-F('.326')/4>0
    assert F('.326')/2-F('.5')/2<0


def parity_check():
    n=0
    for k in range(1,6):
        r=1<<k
        for u in range(1,r,2):
            for v in range(1,r,2):
                for w in range(1,r,2):
                    z=u*w*pow(v,-1,r)%r
                    lifts=[i for i in range(16)
                           if ((u+(i%2)*r)*(w+((i>>1)%2)*r)-
                               (z+((i>>2)%2)*r)*(v+(i>>3)*r))%(2*r)==0]
                    assert len(lifts)==8 and len({bin(i).count('1')%2 for i in lifts})==1
                    n+=1
    print('lift parities',n)


if __name__=='__main__':
    verify()
    parity_check()
