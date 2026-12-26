"""Direct modular powers, small boxes and extrema for fractions.cpp."""
from argparse import ArgumentParser
from pathlib import Path
import re
from check import first, word

if not __debug__:
    raise RuntimeError("Run without -O")
H = 32
K = 512


def value(a,d):
    return a*pow(d,-1,1<<K) % (1<<K)


def pos(v, x):
    # Group 125 represents v >= 125.
    mx = -1
    while True:
        p = first(word(v,x%(1<<128),128))
        if p is None:
            p = first(word(v,x,K))
        assert p is not None
        mx = max(p,mx)
        if v<125 or p<=v:
            return mx
        v += 1


def small(v, cap):
    pairs = ends = 0
    max_infinite = max_finite = -1
    for d in range(1,cap+1,2):
        for a in range(-cap,cap+1,2):
            s = value(a,d)
            p = pos(v,s)
            if p<H//2:
                continue
            pairs += 1
            max_infinite = max(p,max_infinite)
            # Iterate the number of free high digits first.
            L = (H-a.bit_length()-d.bit_length())//2
            for l in range(L+1):
                for n in range(43,p+l+1):
                    e = n-l
                    for w in range((1<<l)//2,1<<l):
                        q = (w<<e)+s%(1<<e)
                        if q.bit_length()!=n:
                            continue
                        ends += 1
                        max_finite = max(max_finite,pos(v,q))
    return pairs,ends,max_infinite,max_finite


def counts(v):
    # Each t occurs once in the seed count at each allowed width.
    # All fixed bottom-three bits have the same continuation counts.
    bottom = bin(word(v,1,3))[2:].zfill(3)
    r = 3-len(bottom.lstrip("1"))
    x,y,z = [int(r==i) for i in range(3)]
    seeds = pairs = 0
    for h in range(2,H):
        x,y,z = x+y+z,x,y
        if h>=H//2:
            seeds += x+y+z
            pairs += (x+y+z)*(1<<(H-h))
    return seeds,pairs


def example(v, record, finite):
    p,a,d,e,w = record
    assert a%2==d%2==1 and d>0
    h = max(H//2,a.bit_length(),d.bit_length())
    assert a.bit_length()+d.bit_length()+2*w.bit_length()<=H
    x = value(a,d)
    full = pos(v,x)
    assert full>=h
    if finite:
        assert 43<=e+w.bit_length() and e<=full
        x = (w<<e)+x%(1<<e)
        assert e-h>128 or x.bit_length()==e+w.bit_length()
    else:
        assert e==w==0
    assert p==pos(v,x)


def check(complete):
    result = {}
    path = Path(__file__).with_name('fractions.log')
    for line in path.read_text().splitlines():
        nums = [int(a) for a in re.findall(r'-?\d+',line.split(' seconds=')[0])]
        height,v,cap,fast,seeds,pairs,ends,full,*r = nums
        assert (height,cap,fast)==(H,(1<<H)-1,1)
        assert len(r)==10 and 1<=v<=125 and v not in result
        assert counts(v)==(seeds,pairs)
        if pairs:
            assert 0<full<=pairs+ends and ends>0
            example(v,r[:5],False)
            example(v,r[5:],True)
        else:
            assert v in (2,6) and not ends and not full and r[0]==r[5]==-1
        result[v]=(seeds,pairs,ends,full,r[0],r[5])
    print("Checked groups",len(result))
    if complete or len(result)==125:
        assert set(result)==set(range(1,126))
        print("Totals and maxima",*[f(col) for f,col in zip(
            (sum,sum,sum,sum,max,max),zip(*result.values()))])
        for j in (4,5):
            print('largest position and v',max((s[j],v) for v,s in result.items()))


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("--complete",action="store_true")
    parser.add_argument("--logs-only",action="store_true")
    args=parser.parse_args()
    if not args.logs_only:
        for v,c,expected in [(1,7,(7,114688,44,184)),(3,7,(3,165920,37,152)),
                             (125,5,(6,123393,42,223))]:
            observed=small(v,c)
            print(v,c,observed,flush=True)
            assert observed==expected
    check(args.complete)
