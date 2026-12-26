"""Small direct tests for moving.md. No search bound on m is assumed."""
from itertools import product

if not __debug__:
    raise RuntimeError("run without -O")

def val2(x):
    assert x>0
    return (x&-x).bit_length()-1

def exponent(b,x,gap,j):
    return x+gap*(b**j-1)//(b-1)

def block(m,start,k):
    return (205*pow(3,m,1<<(start+k))>>start)% (1<<k)

def check_odd():
    for b,x,gap in product(range(3,32,2),[1,2,705],[1,2,5,32]):
        d=val2(gap)+val2(b+1)+2
        for j in [0,1,7]:
            assert set(block(exponent(b,x,gap,j+2*h),d,6) for h in range(64))==set(range(64))

def check_even():
    count=0
    for b,x,gap,k in product([6,10,12,18,24,40,64*7],[1,8,123],[1,12,128],[6,15,33]):
        d,v=val2(gap),val2(b)
        D,u=b>>v,gap>>d
        q=1<<k
        C=(pow(3,1<<k,1<<(2*k+2))-1)>>(k+2)
        ref=block(exponent(b,x,gap,k),0,k)
        lead=(ref*C*u*pow(b-1,-1,q))%q
        assert lead%2
        for j in [k,k+1,2*k+3]:
            e=d+v*j
            T=lead*pow(D,j,q)%q
            Y=(block(exponent(b,x,gap,j),e+2,k)-T)%q
            for t in range(0,2*k+1):
                assert block(exponent(b,x,gap,j+t),e+2,k)==(Y+pow(b,t,q)*T)%q
                count+=1
    return count

def size(p):
    a=[1,2,4]
    for _ in range(3,p+1):
        a.append(sum(a[-3:]))
    return a[p]

def check_conditional():
    assert size(64)==98513851446415969
    assert 2*size(64)<1<<58
    for p in range(3,8):
        Q=1<<p
        good={i for i in range(Q) if '111' not in bin(i)}
        assert len(good)==size(p)
        for a in range(1,Q,2):
            for offset in range(Q):
                choices={i for i in range(Q) if any((a*i+offset+c)%Q in good for c in (0,1))}
                assert len(choices)<=2*size(p)
    for k in range(1,10000):
        assert 3*(k//128)*1024-6*k >= 16*k-3*1024

def prescribed(b,low):
    v=val2(b)
    D=b>>v
    assert D>1
    h=val2(D*D-1)
    l=(4+v-1)//v
    k=h+4+15*v*l
    T=low%(1<<h)
    for a in reversed(range(16)):
        t=a*l
        j=k-4-v*t
        f=pow(D,t,1<<(j+4))
        T+=((a-((f*T)>>j))*pow(f,-1,16)%16)<<j
    assert T%(1<<h)==low%(1<<h) and 0<=T<1<<k
    assert [(b**(a*l)*T>>(k-4))%16 for a in range(16)]==list(range(16))
    for y in range(16):
        t=((14-y)%16)*l
        for excess in (0,(1<<(k-4))-1):
            Y=(y<<(k-4))+excess
            assert ((Y+b**t*T)>>(k-4))%16 in (14,15)
    return T

if __name__=='__main__':
    check_odd()
    n=check_even()
    check_conditional()
    num=0
    for b in range(6,258,2):
        if b&(b-1):
            for low in range(1,32,2):
                prescribed(b,low)
                num+=1
    print(f"OK. {n} windows, {num} common shifts, size(64)={size(64)}")
