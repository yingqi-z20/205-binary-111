"""Integer certificate for the 40-bit-weight test in fold.md (Python >= 3.10).
Run fold.cpp to reproduce the full initial enumeration. All lifting after
that search, including the auxiliary class, is checked here.
"""
from math import gcd, lcm, isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError('Use assertions')

PERIOD = {72:581040, 84:736848, 90:3833329500, 100:7249500,
          108:33488640, 120:250925650800, 180:143738356261500}
T = PERIOD[108]
S = lcm(T, PERIOD[180])
U = lcm(S, PERIOD[72], PERIOD[120])
V = lcm(U, 65536)
E = (10,16,22,24,26,30,32,38,40,46)
AUX = (27209526,83181919132)
H = 40
DEFAULT = Path(__file__).with_name('fold40.log')


def factors(n):
    i=2
    while i*i<=n:
        if n%i==0:
            yield i
            while n%i==0:
                n//=i
        i+=1
    if n>1:
        yield n


def safe(x):
    return not x & (x>>1) & (x>>2)


def periods():
    q = {}
    for k,t in PERIOD.items():
        d=(1<<k)-1
        d//=gcd(d,205*81)
        assert gcd(3,d)==1 and pow(3,t,d)==1
        for p in factors(t):
            assert pow(3,t//p,d)!=1
        q[k]=t//gcd(t,T)
    assert q=={72:269,84:301,90:21296275,100:4475,108:1,
               120:3236915,180:266182141225}
    assert [gcd(q[k],q[90]) for k in (72,84,100,120)]==[1,7,25,55]
    assert lcm(7,25,55)==1925 and q[90]%1925==0
    assert q[180]==q[90]*12499 and S==T*q[180]<(1<<64)-4
    assert T%256==0 and S%512!=0
    assert pow(3,32768,65537)==65536 and pow(2,4320,65537)==1
    print('periods',S,U,V)


def expect_search(path):
    lines=path.read_text().splitlines()
    assert lines[-1]==('limit 40 only 0 stages 2225 1822 1272 1225 442 402 '
                       'pairs 212080 trials 2650787920 result 11')
    assert lines[:-1]==['class %d 0'%e for e in E]+['class %d %d'%AUX]
    for e,i in [(e,0) for e in E]+[AUX]:
        m=e+i*T
        b=205*pow(3,m,1024)%1024
        assert safe(b)
        for k in (108,90,180):
            d=(1<<k)-1
            z=(205*pow(3,m,d)-b)%d
            assert z.bit_count()+b.bit_count()<=H
    print('search records and surviving residues checked')


def divisor(P,d,M,F):
    # F divides 3^M-1 and Phi_d(2^P).
    assert F>1 and d>=2 and all(d%p for p in range(2,isqrt(d)+1))
    assert pow(3,M,F)==1
    z=pow(2,P,F)
    assert sum(pow(z,i,F) for i in range(d))%F==0
    return F


def blocks(e,k):
    c=205*3**e
    b=c%(1<<k)
    h=H-c.bit_count()
    assert h>=0 and c>>k
    B=(c>>k)<<h
    return b,h,B


def exceptional():
    m=AUX[0]+T*AUX[1]
    b=205*pow(3,m,1024)%1024
    assert b==133 and m%PERIOD[180]==6
    d=(1<<120)-1
    a=205*pow(3,m,d)%d
    step=pow(3,S,d)
    indices=[]
    q=PERIOD[120]//gcd(PERIOD[120],S)
    for j in range(q):
        if b.bit_count()+((a-b)%d).bit_count()<=H:
            indices.append(j)
        a=a*step%d
    assert q==58853 and indices==[3678] and (m+3678*S)%PERIOD[120]==6
    M=lcm(PERIOD[180],PERIOD[120])
    assert M%16==0
    b,h,B=blocks(6,6)
    assert B<1<<180
    for P,d in ((180,2),(360,3)):
        D=((1<<(P*d))-1)//((1<<P)-1)
        F=divisor(P,d,M,gcd(pow(3,M,D)-1,D))
        assert F>(2*B)**(d-1)
    # P=1080 now forces the order for 108 as well.
    assert m%T!=6
    print('auxiliary class excluded')


def to_4320():
    # The cubic lift uses the sharper bound B^2.
    F=divisor(180,3,S,4251995867679572461623681241002532903001371)
    assert gcd(F,(1<<180)-1)==1
    G=divisor(540,2,S,82809942693761)
    D=divisor(1080,2,U,9680454209)
    K=divisor(2160,2,U,10511945295735619218433)
    p=4278255361
    assert pow(2,1080,p)==p-1 and pow(3,U*65537,p)==1
    cnt=cnt2=0
    for e in E:
        b,h,B=blocks(e,10)
        assert B<(1<<180)-1 and F>B*B and K>B
        cnt+=B//G
        rem=H-b.bit_count()
        for A in range(G,B+1,G):
            assert A.bit_count()+(B-A).bit_count()>rem
        # For the next lift, G is replaced by D.  Enumerate the residue
        # of A/D modulo p for every possible value of 3^(m-e) modulo p.
        c=205*3**e
        inv=pow(D*pow(2,11-h,p),-1,p)*c%p
        a=1
        step=pow(3,U,p)
        for _ in range(65537):
            start=(1-a)*inv%p
            for A in range(D*(start or p),B+1,D*p):
                cnt2+=1
                assert A.bit_count()+(B-A).bit_count()>rem
            a=a*step%p
        assert a==1
    print('A tested at P=540 and 1080',cnt,cnt2)


def divisors(n):
    r=[1]
    for p in factors(n):
        s=r[:]
        a=1
        while n%p==0:
            a*=p
            n//=p
            r.extend(v*a for v in s)
    assert n==1
    return sorted(r)


def odd_extension(P,d,M):
    # Assemble a divisor from a small list of explicit moduli.
    a=1
    while P%(a*d)==0:
        a*=d
    F=1
    for v in divisors(P//a):
        q=1+v*a*d
        if (pow(2,P*d,q)==1 and gcd(pow(2,P,q)-1,q)==1
                and pow(3,M,q)==1):
            F=lcm(F,q)
            if F>1<<(64*(d-1)):
                break
    assert F>1<<(64*(d-1))
    return divisor(P,d,M,F)


def finish():
    for e in E:
        _,_,B=blocks(e,18)
        assert B<1<<63
    parts=[
        (4320,3,527200091211573828224261556332934066907773079),
        (12960,2,1380884238818446904050787969),
        (12960,5,77927347703516524287193224569464968723665234492247219870572178451658440701092612072341646005),
        (12960,7,562301431846071064177367062286846032315870481643700766824283192317944719718723284027464810804026864176392626647804431592939981)
    ]
    period=4320
    for P,d,F in parts:
        assert period%P==0 and divisor(P,d,V,F)>1<<(64*(d-1))
        period=lcm(period,P*d)
    assert period==14175<<6
    for d in [11,13]:
        odd_extension(period,d,V)
    period*=11*13
    core=period>>6
    choices=divisors(core)
    assert core==2027025
    M=V
    for k in range(6,31):
        P=core<<k
        assert P==period
        # A witness modulus q with 2^P=1 and 3^((q-1)/2)=-1
        # makes the exact 2-part of q-1 divide m-e.
        for j in range(k+7,k,-1):
            if M%(1<<j)==0:
                break
            q=next(((a<<j)+1 for a in choices
                    if pow(2,P,(a<<j)+1)==1 and
                    pow(3,a<<(j-1),(a<<j)+1)==a<<j),None)
            if q:
                assert gcd(2*205*3,q)==1
                M=lcm(M,1<<j)
                print('k',k,'modulus',q,'multiple',1<<j)
                break
        if M%(1<<31)==0:
            break
        F=1
        for a in choices:
            for j in range(1,10):
                q=1+(a<<(k+j))
                if pow(2,P,q)==q-1 and pow(3,M,q)==1:
                    F=lcm(F,q)
            if F>1<<64:
                break
        assert divisor(P,2,M,F)>1<<64
        period*=2
    assert M%(1<<31)==0
    assert all(not safe(205*pow(3,e,1<<33)%(1<<33)) for e in E)
    print('OK')


if __name__=='__main__':
    periods()
    expect_search(DEFAULT)
    exceptional()
    to_4320()
    finish()
