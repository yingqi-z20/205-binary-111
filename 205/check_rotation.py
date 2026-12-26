"""Check the short rotation tree without using the insertion formula."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from check import first, word

if not __debug__:
    raise RuntimeError("Run Python without -O")


def order(a,b,n):
    return sorted(range(n),key=lambda i: (a*i)%b)


def runs(q,permutation):
    return sum(((q>>i)&1) and not ((q>>j)&1)
               for i,j in zip(permutation,permutation[-1:]+permutation[:-1]))


def cell_count(n):
    if n==1:
        return {1:1}
    cuts=sorted({Fraction(i,j) for j in range(1,n) for i in range(j+1)})
    permutations=[]
    for u,v in zip(cuts,cuts[1:]):
        t=(u+v)/2
        permutations.append(order(t.numerator,t.denominator,n))
    return {q:sum(runs(q,p)<=2 for p in permutations)
            for q in range(1,1<<n,2)}


def short():
    expected={1:39627,2:0,3:32053,4:39839,253:31999}
    counts={v:0 for v in expected}
    for n in range(1,14):
        for q,num in cell_count(n).items():
            if not num:
                continue
            for v in counts:
                if first(word(v,q,n+2)) is None:
                    counts[v]+=num
    print("active nodes at depths 1 through 13",counts)
    assert counts==expected


def witness(q,n):
    assert 0<q<(1<<n) and q%2==1
    # For a proposed word, find an explicit rotation by sorting points.
    cells=[(0,1,1,1)]
    while cells:
        a,b,c,d=cells.pop()
        u,t=a+c,b+d
        if runs(q,order(u,t,min(t,n)))>2:
            continue
        if n<=t:
            return u,t
        cells.extend([(a,b,u,t),(u,t,c,d)])
    raise AssertionError((q,n))


def position(v,q):
    hi=-1
    while True:
        p=first(word(v,q,768))
        assert p is not None
        hi=max(p,hi)
        if v<253 or p<=v:
            return hi
        v+=1


def logs(complete):
    checked={}
    path=Path(__file__).with_name("rotation.log")
    if path.exists():
        for line in path.read_text().splitlines():
            data=dict(part.split("=") for part in line.split())
            assert (data["arcs"],data["fast"],data["limit"])==("2","1","768")
            v=int(data["v"])
            assert v not in checked and 1<=v<=253
            prefix=int(data["prefix"],16)
            q=int(data["q"],16)
            n,p=[int(data[k]) for k in ("n","p")]
            if n:
                assert position(v,prefix)>=n
                witness(prefix,n)
            else:
                assert v in (2,6) and prefix==0
            assert position(v,q)==p and n<=p
            witness(q,q.bit_length())
            checked[v]=tuple(int(data[k]) for k in ("nodes","tested","full","n","p"))
    print("rotation groups",len(checked))
    if complete or len(checked)==253:
        assert set(checked)==set(range(1,254))
        print("totals and maxima",*[f(col) for f,col in zip(
            (sum,sum,sum,max,max),zip(*checked.values()))])
        for j in (3,4):
            print("maximum, v",max((z[j],v) for v,z in checked.items()))


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("--complete",action="store_true")
    args=parser.parse_args()
    short()
    logs(args.complete)
