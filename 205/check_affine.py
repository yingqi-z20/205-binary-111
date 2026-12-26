"""Independent dyadic power bounds and Kosaraju SCCs for the translated set."""
from argparse import ArgumentParser
from functools import lru_cache
from math import isqrt
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("run without -O")

ROOT = Path(__file__).resolve().parent

@lru_cache(1 << 17)
def word_allowed(p,r):
    # Translation grid width 2^(-p-1), plus 3 leading bits at an interval.
    q=2 << p
    if not r or r+2>=q:
        return True
    scale=1 << 100
    def power(t,up):
        # Process low to high, repeatedly replacing z by sqrt(z * 2^bit).
        x=scale
        for i in range(p+1):
            v=(x*scale)<<((t>>i)&1)
            x=isqrt(v)
            if up and x*x<v:
                x+=1
        return (x << (p+2))//scale
    a,b=power(r-1,False),power(r+2,True)
    return any("111" not in bin(i) for i in range(a,b+1))

def kosaraju(g):
    # All g[v] neighbors are already vertices of g. Keep parallel edges.
    rev={v:[] for v in g}
    for a,w in g.items():
        for u in w:
            rev[u].append(a)
    seen=set()
    out=[]
    for a in g:
        if a in seen:
            continue
        stack=[(a,False)]
        while stack:
            u,done=stack.pop()
            if done:
                out.append(u)
            elif u not in seen:
                seen.add(u)
                stack.append((u,True))
                stack.extend((v,False) for v in g[u])
    while out:
        u=out.pop()
        if u not in seen:
            continue
        s=set()
        stack=[u]
        while stack:
            v=stack.pop()
            if v in seen:
                seen.remove(v)
                s.add(v)
                stack.extend(rev[v])
        yield s

def recompute(B,rows):
    st=[[p,0,0,0,0,0,0] for p in range(len(rows)+1)]
    def run(p,a,prev):
        assert p<=len(rows)
        rec=st[p]
        rec[1]+=1
        T=1<<p
        V={x for v in prev for x in [v*2,v*2+1]
           if word_allowed(p,(2*x-a)%(2*T))}
        rec[2]+=len(V)
        rec[5]=max(rec[5],len(V))
        g={v:[x for x in ((B*v+i)%T for i in range(B)) if x in V] for v in V}
        for s in kosaraju(g):
            edge=sum(x in s for v in s for x in g[v])
            if edge>len(s):
                rec[3]+=len(s)
                rec[4]+=1
                for t in range(2):
                    run(p+1,2*a+t,s)
            elif edge:
                rec[6]=max(rec[6],len(s))
    for a in range(4):
        run(1,a,{0})
    for r,s in zip(st[1:],rows):
        assert r==s,(r,s)
    print('Independent SCC and interval calculation agrees for B =',B)

def check(B,also):
    log=(ROOT / f"affine-{B}.log").read_text().splitlines()
    assert re.fullmatch(rf"B={B} extra=3 offset=1 limit=\d+ start=0 stop=4",log[0])
    rows=[list(map(int,re.findall(r'\d+',s))) for s in log[1:-1]]
    tests=4
    for i,(p,c,n,k,g,h,d) in enumerate(rows,1):
        assert p==i and c==tests>0 and 0<=g<=k<=n and 0<=d<=h<=n
        assert h<=1<<p
        tests=2*g
    assert tests==0 and log[-1]=="no branching component remains"
    print(B,len(rows),sum(r[1] for r in rows),sum(r[2] for r in rows),
          max(r[5] for r in rows),max(r[6] for r in rows))
    if B in also:
        recompute(B,rows)

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument('--recompute',type=int,nargs='*',default=[2])
    args=p.parse_args()
    for value in range(2,9):
        logfile=ROOT / f'affine-{value}.log'
        if value<=4 or value in args.recompute or (
            logfile.exists() and logfile.read_text().endswith('no branching component remains\n')):
            check(value,args.recompute)
