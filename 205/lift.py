"""Exact checks for the small classes after combine.cpp. See seed156.md."""
from math import gcd, lcm
from pathlib import Path
import sys
from fold import PERIOD, divisor, divisors, factors, safe

if not __debug__:
    raise RuntimeError("Use assertions")

T = PERIOD[108]
M0 = lcm(*(PERIOD[j] for j in (72, 120, 180)))
M = lcm(M0, T)
N = lcm(M * 33470693 * 3, 65536)
F = divisor(360, 3, M, 198482150876270067090775112270181636306740180952331)
w = pow(2, 360, F) + 1
a, b = 7258625525232770509279155, 8978875746824593591872394
assert a*a + a*b + b*b == F and (a+b*w) % F == 0
assert gcd(w-2,F)==1 and (w*w-w+1) % F == 0
assert M//M0==48 and M==141122840998788790229088000


def cubic(H,e,t):
    # Solve u+w*v = z mod F in u,v>=0, u+v<=B.
    r=next(r for r in range(e,e+M,M0) if (r-t)%T==0)
    c=205*3**e
    low=205*pow(3,t,1024)%1024
    k=next(k for k in range(10,3,-1) if (t-e)%(1<<(k-2))==0)
    h=H-c.bit_count()
    assert 6<=k<=10 and (c-low)%(1<<k)==0 and h>=0
    B=((c-low)>>k)<<h
    z=(205*pow(3,r,F)-c)*pow(2,h-k,F)*pow(w-2,-1,F)%F
    s=(a+b)*z%F
    t0=(-b*z+b*B)%F-b*B
    n=0
    for i in range(s,(a+b)*B+1,F):
        for j in range(t0,a*B+1,F):
            u,ru=divmod(a*i-b*j,F)
            v,rv=divmod(b*i+(a+b)*j,F)
            assert not ru and not rv and (u+w*v-z)%F==0
            if u<0 or v<0 or u+v>B:continue
            if u==v==0:
                assert t==e
                continue
            n+=1
            assert low.bit_count()+u.bit_count()+v.bit_count()+(B-u-v).bit_count()>H
    return n


def smallclasses(path):
    lines=path.read_text().splitlines()
    header=lines.pop().split()
    assert header[0]=='H' and header[-3:]==['0','output',str(len(lines))]
    H=int(header[1])
    small=[]
    for line in lines:
        label,e,t,x,y=line.split()
        assert label=='match'
        e,t,x,y=map(int,(e,t,x,y))
        if e<=70:
            assert x==y==e
            small.append((e,t))
    total=sum(cubic(H,e,t) for e,t in small)
    diag=sorted(set(e for e,t in small if e==t))
    print('threshold',H,'small',len(small),'cubic nonzero',total,'diagonal',diag)
    return H,diag

def crt_values(P,M,D,primes,c,h,lo,hi):
    """For each p we need x = c*2^h*(3^(M j)-1) modulo p, and D|x."""
    from bisect import bisect_right
    from math import prod
    R=D*prod(primes)
    assert lo<=hi and hi-lo+1<R
    assert divisor(P,2,M,D)==D
    def shifts(p):
        q=R//p
        t=(p-1)//gcd(p-1,M)
        r=pow(3,M,p)
        assert pow(r,t,p)==1 and pow(2,P,p)==p-1
        coef=c*pow(2,h,p)*pow(q,-1,p)%p
        x=1
        z=[]
        for _ in range(t):
            z.append((coef*(x-1)%p)*q)
            x=x*r%p
        return sorted(z)
    x,y,z=map(shifts,primes)
    z+=[v+R for v in z]
    limit=hi-lo+1
    for i in x:
        for j in y:
            start=(lo-1-i-j)%R
            pos=bisect_right(z,start)
            if pos>=len(z) or z[pos]>start+limit:continue
            for v in z[pos:bisect_right(z,start+limit,pos)]:
                A=v-start+lo-1
                assert lo<=A<=hi and A%D==0
                yield A


def parity(H,e):
    """Parity of the 1080-bit block index, by CRT and a sorted range query."""
    c=205*3**e
    h=H-c.bit_count()
    B=(c>>10)<<h
    primes=(6281281,8369281,209924353)
    n=0
    for A in crt_values(1080,M,9680454209,primes,-c,h-11,1,B):
        n+=1
        assert A.bit_count()+(B-A).bit_count()+(c%1024).bit_count()>H
    return n



def extend(N,P,d,F=1):
    # Small explicit witnesses. The q need not be certified prime.
    if d==2:
        k=(P&-P).bit_length()-1
        qs=(1+(a<<(k+j)) for a in divisors(P>>k) for j in range(1,15))
    else:
        qs=(1+a*d for a in divisors(P))
    for q in qs:
        z=pow(2,P,q)
        if pow(z,d,q)==1 and gcd(z-1,q)==1 and pow(3,N,q)==1:
            F=lcm(F,q)
        if F>1<<(84*(d-1)):break
    assert divisor(P,d,N,F)>1<<(84*(d-1))
    return P*d


def force(P,q,r):
    # If 3^u=1 mod q and r is prime, the entire r-part of q-1 divides u.
    assert pow(2,P,q)==1 and gcd(q,615)==1
    assert list(factors(r))==[r] and (q-1)%r==0
    assert pow(3,q-1,q)==1 and pow(3,(q-1)//r,q)!=1
    g=1
    while (q-1)%(g*r)==0:g*=r
    return g


def final_steps(bound):
    L=M
    for q,r in [(168692292721,101),(168692292721,283),(168692292721,1171),
                (385838642647891,3)]:
        L=lcm(L,force(1080,q,r))
    assert L==M*33470693*3
    F2=divisor(2160,2,L,18346298397686757245165964673)
    assert bound<F2
    assert lcm(L,force(4320,65537,2))==N
    for P,d,F0 in [
        (4320,3,35243513053717255956314423756714010714196371232547048059),
        (12960,2,1380884238818446904050787969),
        (25920,5,172801*217230352385670366619504120003065116279057931335822842358426875224021520956806466505471644745184005),
        (25920,7,241921*604801*1008001*3023551827276985297022470731190943353640001520086268679942743238557751020143523400836505709000264882761174219733196308039787313390125572521)
    ]:
        assert divisor(P,d,N,F0)>1<<(84*(d-1))
    P=25920*5*7
    P=extend(N,P,2)
    P=extend(N,P,11)
    P=extend(N,P,13)
    assert P==2027025<<7
    choices=divisors(2027025)
    W=N
    for k in range(7,31):
        assert P==2027025<<k
        for j in range(k+7,k,-1):
            if W%(1<<j)==0:break
            q=next(((a<<j)+1 for a in choices
                    if pow(2,P,(a<<j)+1)==1 and
                    pow(3,a<<(j-1),(a<<j)+1)==a<<j),None)
            if q:
                W=lcm(W,force(P,q,2))
                print('k',k,'modulus',q,'multiple',1<<j)
                break
        if W%(1<<31)==0:break
        P=extend(W,P,2)
    assert W%(1<<31)==0
    return W


def tail(H,diag):
    for e in diag:
        c=205*3**e
        assert 2*((c>>18)<<(H-c.bit_count()))<1<<84
    bound=max(((205*3**e)>>10)<<(H-(205*3**e).bit_count()) for e in diag)
    final_steps(bound)
    assert all(not safe(205*pow(3,e,1<<33)%(1<<33)) for e in diag)


if __name__=='__main__':
    H,diag=smallclasses(Path(sys.argv[1]))
    tail(H,diag)
    nums=[parity(H,e) for e in diag]
    print('CRT candidates',sum(nums))
    print('OK')

