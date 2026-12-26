"""Independent interval rounding and SCC checks for translate.cpp."""
import re
from argparse import ArgumentParser
from functools import lru_cache
from math import isqrt
from check_affine import ROOT, kosaraju

if not __debug__:
    raise RuntimeError("run without -O")

@lru_cache(1<<17)
def possible(q,r,ell):
    if r==0 or r+1>=q:
        return True
    bits=144
    scale=1<<bits
    def endpoint(t,up):
        # Outward dyadic rounding of t/q. Compute 2^(j/scale) using roots.
        j=((t<<bits)+(q-1 if up else 0))//q
        y=scale
        if j:
            k=(j&-j).bit_length()-1
            j>>=k
            for _ in range(bits-k):
                z=(y*scale)<<(j%2)
                y=isqrt(z)
                if up and y*y<z:
                    y+=1
                j>>=1
        return y>>(bits+1-ell)
    a=endpoint(r-1,False)
    b=endpoint(r+1,True)
    return any('111' not in bin(i) for i in range(a,b+1))

def recompute(B,rows):
    st=[[i,0,0,0,0,0,0] for i in range(len(rows))]
    def run(p,a,parent):
        q=(B-1)<<p
        cand=range(q) if p==0 else (2*x+i for x in parent for i in (0,1))
        V={x for x in cand if possible(q,(x-a)%q,p+7)}
        g={v:[u for u in ((B*v+i)%q for i in range(B)) if u in V] for v in V}
        rec=st[p]
        rec[1]+=1
        rec[2]+=len(V)
        rec[5]=max(rec[5],len(V))
        for s in kosaraju(g):
            n=sum(u in s for x in s for u in g[x])
            if n>len(s):
                rec[3]+=len(s)
                rec[4]+=1
                run(p+1,2*a,s)
                run(p+1,2*a+1,s)
            elif n:
                rec[6]=max(rec[6],len(s))
    run(0,0,None)
    for r,t in zip(rows,st):
        assert r==t,(r,t)
    print("Kosaraju recomputation agrees",B)

def check(B,also):
    s=(ROOT/f'translate-{B}.log').read_text().splitlines()
    assert re.fullmatch(rf'B={B} offset=0 extra=7 limit=\d+ start=0 stop=1',s[0])
    rows=[list(map(int,re.findall(r'\d+',t))) for t in s[1:-1]]
    tests=1
    for i,(p,c,n,k,g,h,d) in enumerate(rows):
        assert p==i and c==tests>0 and 0<=g<=k<=n and 0<=d<=h<=n
        assert h<=(B-1)<<p
        tests=2*g
    assert tests==0 and s[-1]=='no branching component remains'
    print(B,len(rows)-1,len(rows)+6,sum(t[1] for t in rows),sum(t[2] for t in rows),
          max(t[5] for t in rows),max(t[6] for t in rows))
    if B in also:
        recompute(B,rows)

if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--recompute',type=int,nargs='*',default=[2])
    ap.add_argument('values',type=int,nargs='*')
    args=ap.parse_args()
    values=args.values or [b for b in range(2,17) if b<=4 or b in args.recompute or
            ((ROOT/f'translate-{b}.log').exists() and
             (ROOT/f'translate-{b}.log').read_text().endswith('no branching component remains\n'))]
    for b in values:
        check(b,args.recompute)
