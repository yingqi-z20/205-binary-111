"""Independent checks via ordinary finite differences. No GMP or expansions by signed terms."""
from argparse import ArgumentParser
from functools import lru_cache
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Do not use -O")
ROOT=Path(__file__).resolve().parent


def vp(n):
    return (n&-n).bit_length()-1


def unit(n):
    return n>>vp(n)


@lru_cache(None)
def tables(k):
    m=1<<k
    a=[1,0]
    for i in range(2,2*k+1):
        a.append(2*(i-1)*(a[-1]+a[-2])%m)
    assert a[-1]==0
    assert all(not (x% (1<<((i+1)//2))) for i,x in enumerate(a))
    return a[:-1], [None]+[pow(unit(i),-1,m) for i in range(1,len(a))]


def odds(n,k):
    # Odd factors through n. H(t)=1*3*...*(2*t-1), t=(n+1)//2.
    m=1<<k
    t=(n%m+1)//2
    a,recip=tables(k)
    ans=1
    b=1
    v=0
    for j in range(1,min(len(a),t+1)):
        x=t+1-j
        v+=vp(x)-vp(j)
        assert v>=0
        b=b*unit(x)*recip[j]%m
        ans+=a[j]*(b<<v)
    return ans%m


def Q(n,k):
    q=1
    while n:
        q=q*odds(n,k)%(1<<k)
        n>>=1
    return q


def offset(n,mode,k):
    v=n-n.bit_count() if mode=='F' else n.bit_count()
    q=Q(n,k)
    if mode!='F':
        q=odds(2*n,k)*pow(q,-1,1<<k)%(1<<k)
    if mode=='C':
        q=q*pow(unit(n+1),-1,1<<k)%(1<<k)
        v-=vp(n+1)
    if not v:
        return 0
    v=min(v,k)
    x=205*pow(3,q<<v,1<<(v+k+2))>>v
    return vp(x & (x>>1) & (x>>2) & ((1<<k)-1))


def short():
    f=g=1
    for n in range(1,401):
        f*=n
        if n%2:
            g*=n
        for k in (5,12,40):
            assert odds(n,k)==g%(1<<k)
            assert Q(n,k)==unit(f)%(1<<k)
        for ch,m in [('F',f),('B',comb(2*n,n)),('C',comb(2*n,n)//(n+1))]:
            v=vp(m)
            x=205*pow(3,m,1<<(v+58))>>v
            p=0 if not v else vp(x&(x>>1)&(x>>2)&((1<<56)-1))
            assert p==offset(n,ch,56)
    print("direct factorials and powers OK through 400")


def switches():
    # Multiplicative cross ratios, including the non-periodic G mod 4 case.
    w=[1]
    for i in range(1,1<<14):
        w.append(w[-1]*unit(i)%(1<<10))
    for h in range(1,10):
        for n in range(1<<11):
            for j in range(4):
                if (n>>j)&1:
                    continue
                for d in [h,h+1]:
                    a,b=1<<j,1<<(j+d)
                    if n&b:
                        continue
                    z=1+((1<<h) if d==h else 0)
                    assert (w[n]*w[n+a+b]-w[n+a]*w[n+b]*z)%(1<<(h+1))==0
    print("multiplicative cross ratios OK")


def verify(path,need):
    seen=set()
    for row in path.read_text().splitlines():
        fields=dict(t.split("=",1) for t in row.split())
        ch,r=fields['mode'],int(fields['terms'])
        assert ch in 'FBC' and r>=1
        assert (ch,r) not in seen
        seen.add((ch,r))
        levels=[tuple(map(int,fields[f'level{i}'].split(','))) for i in range(r+1)]
        assert levels[0][0]==1<<(r-1)
        assert all(n>0 and 0<=p<=509 for n,p in levels)
        best=int(fields['best'])
        assert best==max(p for n,p in levels)
        terms=[tuple(map(int,t.split(':'))) for t in fields['gaps'].split(',')]
        assert len(terms)==r and terms[-1][0]==1
        x=pos=0
        for i,(sign,gap) in enumerate(terms):
            assert abs(sign)==1 and int(i>0)*2<=gap<=514
            pos+=gap
            x+=sign<<pos
        assert x>0 and offset(x,ch,max(best+2,12))==best
        print(ch,r,"nodes",sum(n for n,p in levels),"worst",best,"OK",flush=True)
    assert {(ch,r) for ch in 'FBC' for r in range(1,need+1)}<=seen


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument('--need',type=int,default=5)
    parser.add_argument('log',nargs='?',type=Path,default=ROOT/'fact5.log')
    cfg=parser.parse_args()
    switches()
    short()
    verify(cfg.log,cfg.need)
