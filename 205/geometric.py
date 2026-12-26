"""Leading binary intervals for X_{Bm} = X_m^B/205^(B-1)."""
from argparse import ArgumentParser
from collections import defaultdict

def mark(B,start,end):
    words=[1]
    lost=peak=0
    for p in range(2,end+1):
        q=1<<p
        words=[x for u in words for x in (2*u,2*u+1) if x%8!=7]
        if p<start:
            continue
        peak=max(peak,len(words))
        vertices=set(words)
        rev=defaultdict(list)
        degree={}
        # For t = X/2^n in [x/q,(x+1)/q), first normalize 2^r t^B/205^(B-1)
        # at the left endpoint. Values at or above one get rescaled again.
        den=(205*q)**(B-1)
        for x in words:
            z=x**B
            r=(q*den).bit_length()-z.bit_length()
            if (z<<r)>=q*den:
                r-=1
            assert (q//2)*den <= (z<<r) < q*den
            lo=(z<<r)//den
            hi=(((x+1)**B<<r)-1)//den
            assert hi<2*q
            v={j if j<q else j//2 for j in range(lo,hi+1)}
            v.intersection_update(vertices)
            degree[x]=len(v)
            for y in v:
                rev[y].append(x)
        sinks=[x for x in words if not degree[x]]
        while sinks:
            new=[]
            for x in sinks:
                for y in rev[x]:
                    degree[y]-=1
                    if degree[y]==0:
                        new.append(y)
            sinks=new
            lost+=1
        words=[x for x in words if degree[x]>0]
        assert (205<<(p-8)) in words
        if len(words)==1:
            assert B < 1<<(p-2)
            return p,lost,peak
    raise ValueError((B,len(words)))

if __name__=="__main__":
    args=ArgumentParser()
    args.add_argument("B",type=int,nargs="*",default=list(range(2,17)))
    args.add_argument("--start",type=int,default=9)
    args.add_argument("--end",type=int,default=128)
    a=args.parse_args()
    for B in a.B:
        p,lost,peak=mark(B,a.start,a.end)
        print(f"B={B} bits={p} lost={lost} peak={peak}",flush=True)
