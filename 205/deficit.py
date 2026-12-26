"""Sparse window deficits for 205*3^m. Run after deficit.cpp."""
from collections import defaultdict
from math import gcd
from pathlib import Path
import sys
from fold import periods, divisor, S, safe
from lift import M, crt_values, final_steps

if not __debug__:
    raise RuntimeError("Use assertions")


def level(e,j,H):
    x=205*3**e
    z=x%1024
    assert safe(z)
    digits=[2-((z*4>>i)&7).bit_count() for i in range(10)]
    W=sum(digits)
    C=7*x+2+sum(d<<i for i,d in enumerate(digits))
    assert 0<C<1<<j and C%1024==0
    b=(1<<j)-C
    h=H-W-b.bit_count()
    assert h>=0 and j>=10
    beta=1<<(h+j-10)
    B=(b>>10)<<h
    assert 0<B<beta
    return h,beta


def inputs(path):
    data=path.read_text().splitlines()
    labels=data.pop().split()
    assert labels[0]=='H' and labels[2:4]==['only','0']
    assert labels[-2:]==['classes',str(len(data))]
    H=int(labels[1])
    candidates=defaultdict(list)
    for line in data:
        name,e,i,j,k=line.split()
        e,i,j,k=map(int,(e,i,j,k))
        assert name=='class' and i==0 and j==k
        assert e<=64 and not safe(205*pow(3,e,1<<33)%(1<<33))
        candidates[e].append(j)
    return H,candidates


def parity(P,V,D,primes,checks,c,h,lim):
    n=survive=0
    for a in crt_values(P,V,D,primes,c,h-11,-lim,lim):
        if not a:continue
        n+=1
        for p in checks:
            u=(p-1)//gcd(p-1,V)
            assert pow(2,P,p)==p-1 and pow(3,V*u,p)==1
            if pow(1+a*pow(c,-1,p)*pow(2,11-h,p),u,p)!=1:
                break
        else:
            survive+=1
    assert not survive,(P,c,h,lim,survive)
    return n


def finish(H,candidates):
    F=divisor(180,3,S,4251995867679572461623681241002532903001371)
    maximum=0
    for e,js in sorted(candidates.items()):
        assert len(js)==len(set(js))
        z=[level(e,j,H) for j in js]
        hmax=max(h for h,beta in z)
        beta=max(b for h,b in z)
        assert F>(2*beta)**2
        # Multiply any putative nonzero difference by 2^(hmax-h).
        # Its absolute value is still bounded by lim.
        lim=max(b<<(hmax-h) for h,b in z)
        maximum=max(maximum,beta)
        c=7*205*3**e
        a=parity(540,S,82809942693761,(33975937,61681,38737),
                 (168692292721,469775495062434961),c,hmax,lim)
        b=parity(1080,M,9680454209,(6281281,8369281,209924353),
                 (148759201,4278255361),c,hmax,lim)
        print('e',e,'range',min(js),max(js),'count',len(js),
              'logbeta',beta.bit_length()-1,'loglim',lim.bit_length()-1,'tested',a,b)
    assert 2*maximum<1<<84
    final_steps(maximum)


if __name__=='__main__':
    periods()
    H,candidates=inputs(Path(sys.argv[1]))
    finish(H,candidates)
    print('OK',H)

