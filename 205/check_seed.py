"""Check the tables of seed156.md. Python 3.10+, assertions enabled.

By default audit the logs and the packed candidate lists. --data DIR
uses uncompressed lists there. --pack DIR verifies and packs the lists.
--unpack DIR checks the packed lists and creates text inputs in DIR.
"""
import argparse
import lzma
from math import gcd, lcm
from pathlib import Path
import re
import struct
from fold import PERIOD, factors, safe

if not __debug__:
    raise RuntimeError("Use assertions")

HERE=Path(__file__).resolve().parent
ARCHIVE=HERE/'residues.xz'
T=dict(PERIOD)
T[156]=2157778612080
MASK=(1<<64)-1


def periods():
    for l in [72,108,120,156,180]:
        f=(1<<l)-1
        d=f//gcd(205*81,f)
        assert gcd(d,3)==1 and pow(3,T[l],d)==1
        assert all(pow(3,T[l]//p,d)!=1 for p in factors(T[l]))
    assert (T[156]&-T[156],T[180]&-T[180])==(16,4)
    assert [(e,205*pow(3,e,64)%64) for e in range(6,22,2)
            if safe(205*pow(3,e,64)%64)]==[(6,5),(8,45),(10,21),(14,37),(16,13),(18,53)]
    assert all(205*pow(3,e,16)%16==[13,5][e//2%2] for e in range(6,22,2))
    assert not any(safe(205*3**e) for e in (1,2,3,4,5))
    for l,a,b,d in [(108,180,156,2160),(156,180,108,65520),
                    (72,108,180,2160),(120,108,180,4263600)]:
        assert lcm(gcd(T[l],T[a]),gcd(T[l],T[b]))==d
    assert T[72]==2160*269 and T[120]==4263600*58853
    assert (gcd(T[108],T[180]),gcd(T[108],T[156]),gcd(T[156],T[180]))==(540,720,16380)
    assert (gcd(T[108],T[120]),gcd(T[180],T[120]))==(77520,3300)
    print('All five periods and common congruences checked')


def ranges():
    yield 'all156','seed156',156,0,T[156]//16
    for j in range(16):
        name=f'seed180-{j}'
        yield name,name,180,T[180]//4*j//16,T[180]//4*(j+1)//16


def read_log(stem,l,lo,hi):
    rows=(HERE/f'{stem}.log').read_text().splitlines()
    previous=lo
    hist={}
    n,total,score=0,0,0
    for line in rows:
        if line.startswith('range='):
            assert not hist
            a,b,limit,c,t=map(int,re.findall(r'\d+',line)[:5])
            assert limit==(52 if l==156 else 54) and a==lo and previous<b<=hi and n<=c
            previous,n,total=b,c,t
        else:
            r=re.fullmatch(r'weight=(\d+) classes=(\d+)',line)
            assert r
            score,c=map(int,r.groups())
            assert score not in hist and 1<=score<=limit and c>0
            hist[score]=c
    assert previous==hi and n==sum(hist.values())
    return n,total,hist


def audit(xs,l,lo,hi,counts):
    n,total,hist=counts
    assert n==len(xs) and sum(xs)&MASK==total
    step=16 if l==156 else 4
    low=(64 if l==156 else 16)
    mod=(1<<l)-1
    prev=0
    got={}
    for e in xs:
        assert prev<e and e%2==0 and lo<=(e-6)//step<hi
        prev=e
        b=205*pow(3,e,low)%low
        assert safe(b)
        z=(205*pow(3,e,mod)-b)%mod
        score=z.bit_count()+b.bit_count()
        got[score]=got.get(score,0)+1
    assert got==hist


def put(file,xs):
    # Positive deltas of even representatives in groups of seven bits.
    a=0
    block=bytearray()
    for e in xs:
        d=(e-a)//2
        assert d>0
        while d>=128:
            block.append((d&127)|128)
            d>>=7
        block.append(d)
        a=e
    file.write(struct.pack('<QQ',len(xs),len(block)))
    file.write(block)


def get(file):
    n,size=struct.unpack('<QQ',file.read(16))
    assert n<=size<=8*n and n<10000000
    data=file.read(size)
    assert len(data)==size
    shift=d=a=0
    xs=[]
    for v in data:
        d|=(v&127)<<shift
        if v&128:
            shift+=7
            assert shift<=49
        else:
            a+=2*d
            xs.append(a)
            shift=d=0
    assert len(xs)==n and shift==0
    return xs


def main():
    parser=argparse.ArgumentParser()
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--logs-only',action='store_true')
    mode.add_argument('--pack',type=Path)
    mode.add_argument('--unpack',type=Path)
    mode.add_argument('--data',type=Path)
    parser.add_argument('--partial',action='store_true')
    opts=parser.parse_args()
    periods()
    if opts.partial:
        assert opts.logs_only or opts.data
    if opts.unpack:
        opts.unpack.mkdir(parents=True,exist_ok=True)
    source=opts.pack or opts.data
    out=None
    if opts.pack:
        out=lzma.open(ARCHIVE,'xb',preset=5)
    elif not source and not opts.logs_only:
        out=lzma.open(ARCHIVE,'rb')
    summary={156:[0,0],180:[0,0]}
    for data,stem,l,lo,hi in ranges():
        if opts.partial and not (HERE/f'{stem}.log').exists():
            continue
        if opts.partial and 'weight=' not in (HERE/f'{stem}.log').read_text():
            print(stem,'in progress')
            continue
        n,t,h=read_log(stem,l,lo,hi)
        if not opts.logs_only:
            if source:
                xs=sorted(map(int,(source/f'{data}.dat').read_text().splitlines()))
            else:
                xs=get(out)
            audit(xs,l,lo,hi,(n,t,h))
            if opts.pack:put(out,xs)
            if opts.unpack:
                with (opts.unpack/f'{data}.dat').open('x') as file:
                    file.writelines(f'{e}\n' for e in xs)
        summary[l][0]+=n
        summary[l][1]+=sum(v for k,v in h.items() if k<=52)
        print(stem,'total',n,'sum mod 2^64',t)
    if out:
        if not opts.pack:assert not out.read(1)
        out.close()
    print('Counts, total and weight <=52',summary)


if __name__=='__main__':
    main()

