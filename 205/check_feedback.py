"""Reconstruct Hankel relations and extremal examples independently of feedback.cpp."""
import argparse
from collections import defaultdict
from pathlib import Path

if not __debug__:
    raise RuntimeError("Do not use -O")
HERE=Path(__file__).parent
WIDTH=512
MINLEN=43


def rows(path):
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        a=dict(x.split('=') for x in line.split())
        yield {k:(tuple(map(int,x.split(','))) if ',' in x else int(x))
               for k,x in a.items() if k!='seconds'}


def xtimes(a,b):
    z=0
    while b:
        i=b&-b
        z ^= a<<(i.bit_length()-1)
        b ^= i
    return z


def stream(h,r,t):
    # Low h terms equal t. Higher terms solve Q(z)f(z)=P(z) over F_2.
    Q=1+sum(((r>>i)&1)<<(h-i) for i in range(h))
    P=xtimes(t,Q)&((1<<h)-1)
    # 1/Q = product Q(z^(2^a)), since Q(0)=1 and WIDTH is a power of two.
    f=P
    i=1
    while i<WIDTH:
        g=f
        for j in range(1,h+1):
            if Q>>j&1:
                g ^= f<<(i*j)
        f=g&((1<<WIDTH)-1)
        i*=2
    return f


def direct(v,q,bits=WIDTH):
    y=(205*pow(3,q<<v,1<<(v+bits))%(1<<(v+bits)))>>v
    z=y&(y>>1)&(y>>2)
    return (z&-z).bit_length()-1


def peak(v,q):
    u=v
    p=when=-1
    while True:
        b=-1
        for bits in (64,128,256,512):
            b=direct(u,q&((1<<bits)-1),bits)
            if b!=-1:
                break
        assert b>=0
        if b>p:
            p,when=b,u
        if v<125 or b<=u:
            return p,when
        u+=1


def seeds(h,v):
    y=(205*(pow(3,1<<v,1<<(v+3)))>>v)%8
    if y==7:
        return 0
    run=int(y>=4)+int(y>=6)
    a=(1,1,1)
    for _ in range(h-1):
        a=(sum(a[:2]),a[0]+a[2],a[0])
    return a[run]


def rank(n,q,k):
    pivots={}
    for i in range(n-k):
        b=(q>>i)&((1<<(k+1))-1)
        while b:
            l=b.bit_length()-1
            if l not in pivots:
                pivots[l]=b
                break
            b^=pivots[l]
    return len(pivots)


def example(a,name):
    k,h,v=a['k'],a['h'],a['v']
    p,u,r,t,j,w=a[name]
    if not a['reach' if name=='infinite' else 'words']:
        assert (p,u,r,t,j,w)==(-1,-1,0,0,0,0)
        return
    assert 0<=r<a['cap'] and 0<t<(1<<h) and t%2
    q=stream(h,r,t)
    e=k-h
    assert p>=MINLEN-e
    if name=='infinite':
        assert j==w==0
    else:
        assert MINLEN-e<=j<=a['infinite'][0] and 0<=w<(1<<e)
        if e:
            assert w.bit_length()==e and (w^(q>>j))&1
        q=(q%(1<<j))+(w<<j)
        assert q.bit_length()==j+e
        assert rank(j+e,q,k)<=k
        assert peak(v,stream(h,r,t))[0]>=j
    assert peak(v,q)==(p,u),(a,name,peak(v,q))


def audit(a):
    k,h,v=a['k'],a['h'],a['v']
    assert 1<=h<=k and 1<=v<=125
    assert a['seeds']==seeds(h,v)
    assert a['pairs']==a['seeds']*a['cap']
    assert 0<=a['reach']<=a['pairs']
    if a['fast']:
        assert a['reach']+a['words']>=a['wide']>=a['full']
    else:
        assert a['wide']==0 and a['full']==a['pairs']+a['words']
    example(a,'infinite')
    example(a,'finite')


def brute(a):
    # Enumerate each cut independently, including the two possible top bits.
    h,k,v=a['h'],a['k'],a['v']
    e=k-h
    n0=MINLEN-e
    keep=[]
    for t in range(1,1<<h,2):
        if direct(v,t,h+2)==-1:
            keep.append(t)
    assert len(keep)==a['seeds']
    reach=words=0
    mx_s=mx_t=(-1,-1,0,0,0,0)
    for r in range(a['cap']):
        for t in keep:
            q=stream(h,r,t)
            p,u=peak(v,q)
            if p<n0:
                continue
            reach+=1
            if p>mx_s[0]:
                mx_s=(p,u,r,t,0,0)
            for j in range(n0,p+1):
                for w in range(1<<e):
                    x=q%(1<<j)+(w<<j)
                    if x.bit_length()!=j+e or (e and not ((x^q)>>j)&1):
                        continue
                    words+=1
                    b,z=peak(v,x)
                    if b>mx_t[0]:
                        mx_t=(b,z,r,t,j,w)
    assert (reach,words,mx_s,mx_t)==tuple(a[t] for t in ('reach','words','infinite','finite'))


def small(full):
    groups=defaultdict(list)
    for a in rows(HERE/'feedback-tests.log'):
        audit(a)
        groups[(a['k'],a['v'],a['h'])].append(a)
    assert set(groups)==({(14,v,h) for v in (1,2,3,7,125) for h in range(1,15)}|
                         {(19,v,h) for v in (17,125) for h in (18,19)})
    for (k,v,h),(a,b) in groups.items():
        assert (a['fast'],b['fast'])==(1,0)
        assert {t:a[t] for t in a if t not in ('fast','wide','full')}=={
            t:b[t] for t in b if t not in ('fast','wide','full')}
        if full and k==14 and v in (1,7,125) and h in (2,6,10,14):
            brute(a)
    print('Cross-checks OK:',len(groups),'pairs of accelerated and exact runs',
          'and 12 Python enumerations' if full else '',flush=True)


def check(complete):
    all_rows={}
    for path in HERE.glob('feedback-[0-9]*.log'):
        for a in rows(path):
            key=a['v'],a['h']
            assert a['k']==19 and a['cap']==1<<a['h'] and a['fast']==1
            assert key not in all_rows
            audit(a)
            all_rows[key]=a
    goal={(v,h) for v in range(1,126) for h in range(1,20)}
    if complete:
        assert set(all_rows)==goal
    print('Coverage',len(all_rows),'of',len(goal),'rows')
    if all_rows:
        print({k:sum(a[k] for a in all_rows.values()) for k in
               ('seeds','pairs','reach','words','wide','full')})
        for name in ('infinite','finite'):
            key=max(all_rows,key=lambda z:all_rows[z][name][0])
            print(name,key,all_rows[key][name])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--complete',action='store_true')
    p.add_argument('--logs-only',action='store_true')
    opt=p.parse_args()
    small(not opt.logs_only)
    check(opt.complete)
