"""Rational checks for joint626.md; run with assertions enabled."""
from fractions import Fraction as F
from itertools import product
from math import ceil, floor
from collections import defaultdict

if not __debug__:
    raise RuntimeError("Run without -O")


def exponents():
    g,eps=F(".626"),F(".000001")
    p=1-g-5*eps
    assert 2*p<F(".75")<1<3*p
    w=F(".09")
    a=(1-w)/2
    q=(F(".87914")-F(".32875"))*a+F(".87914")*w/2
    s=max(a,a+w-2*F(".1202")*(a-w))
    for y in [p,F(".75")]:
        ey=(y-p)*F(".12086")+4*eps
        L=ey+max(y-p,s*y)-2*q*y
        print("small denominator y, bound",float(y),float(L))
        assert L < F("-.013")
    assert F(3,4)*(F(10,3)*F(".36606")-3*F(".31035"))<F(".217")
    assert (F("5.2643")-1)/2-(8*F(".87914")-5)<F(".0991")
    crossing=2*(F(".0991")-F(".0486"))
    assert crossing==F(".101")
    for delta in [F(".12085"),F(".12086")]:
        e=2*eps+g*delta
        for y in [F(".75"),F(1)]:
            for z in [F(0),crossing*p,p/2]:
                K=(3*p-y+2*z)/4
                A=min(F(".0486")*p,F(".0991")*p-z/2)
                J=(e+F(3,4)*(2*F(".31035")-1)*p+A/4
                     +delta*(y-2*p)/2+F(".217")*K)
                assert J<F("-.00023")
                if z==crossing*p:
                    print("delta, y, worst exponent",float(delta),float(y),float(J))
            assert e+3*delta*y/4-p/2<F("-.020")
            assert delta*y-p/2<0
    assert 1-(1+g)*(1-F(".879147"))<F(".80350")


def rotation(beta,B,rho):
    def dist(x):
        return abs(x-round(x))
    zz=[z for z in range(-B,B+1) if dist(beta*z)<=rho]
    if len(zz)==1:
        return
    q=next(j for j in range(1,B+1) if dist(beta*j)<=2*rho)
    assert len(zz)>=B*min(1,rho)/2
    if q*rho>=F(1,10):
        M,K=q,1
        groups=[[z] for z in zz]
    else:
        t=q*beta-round(q*beta)
        d=defaultdict(list)
        for z in zz:
            j=round(t*z)
            assert abs(t*z-j)<=q*rho and (round(q*beta)*z+j)%q==0
            d[j].append(z)
        groups=list(d.values())
        if abs(t)*2*B<1:
            assert list(d)==[0]
            M,K=2*B,(len(zz)-1)//2
            assert zz==[q*i for i in range(-K,K+1)]
            groups=[[0]+[z for z in zz if z]]
        else:
            M,K=floor(1/abs(t)),ceil(2*rho/abs(t))
    assert 1<=q*K<=M<=2*B and K*B<=20*len(zz)*M
    assert all((z-l[0])%q==0 and abs(z-l[0])<=K*q for l in groups for z in l)
    anchors=sorted(l[0] for l in groups)
    assert all(2*(b-a)>=M for a,b in zip(anchors,anchors[1:]))


def energy(c,h,S,m):
    a={x for x in S if (x*c+h)%m in S}
    return sum((x+y-z)%m in a for x,y,z in product(a,repeat=3))


if __name__=="__main__":
    exponents()
    for B in [5,37,200]:
        for den in [1,6,35,71,452,2701,31080]:
            for num in {1,den//2,den//3+2,den*3//7}:
                for inv in [2,12,45,111,258,3000]:
                    rotation(F(num,den),B,F(1,inv))
    for j in range(1,6):
        size=1<<j
        S=[x for x in range(size) if not (x&x>>1&x>>2)]
        v=[sum(energy(c,h,S,size)**2 for h in range(size))
           for c in range(1,size,2)]
        assert v[0]==max(v)
    print("rotation grouping and common-translate inequalities OK")
