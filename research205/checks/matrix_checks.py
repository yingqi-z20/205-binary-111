"""Small exact tests of the window, Pluecker-coordinate and legal-square lemmas.
All calculations are deterministic and use only Python's standard library.
"""
from itertools import combinations, combinations_with_replacement, product
from functools import lru_cache
from random import Random
from math import comb,gcd
from fractions import Fraction as F

rng=Random(205512)
def legal(z):
    return not z&(z>>1)&(z>>2)

def constants():
    rows=((1,8,1,1,1,1),(1,9,5,1,1,1),(1,10,15,1,1,1),
          (3,8,261,51,5,21),(3,9,5,19,5,19),(3,10,15,51,15,1883))
    for z,e,A,B,C,D in rows:
        assert B%8==z and gcd(C,D)==1
        assert (205*A*A).bit_length()==e+2*(A.bit_length()-1)
        for x,y in combinations_with_replacement((A,B,C,D),2):
            t=205*x*y
            assert t<2**30 and legal(t)
        # a compact instance with the same nesting and spacing
        d=7
        for _ in range(12):
            shifts=[j*(2*d)+j*j%d for j in range(d)]
            V=B
            for i in (1,2,3):
                a=10000*shifts[i]+rng.randrange(-80,81)
                for j in rng.sample([1,2,3,4],2):
                    V+=[C,D][i%2]<<(a+64*shifts[j])
            assert all(legal(205*x*V) for x in (A,C,D,V))
        # check separation after evaluation with the smaller constant term
        V=B
        V+=C<<82
        V+=D<<256
        for u in [0,3,5]:
            H=2500;beta=23000
            U=V+(A<<(d*beta+u))
            for i in range(1,d):
                U+=C<<(i*beta+H*(i*i%d)+rng.randrange(26))
            k=U.bit_length()-1
            assert k==d*beta+u+A.bit_length()-1 and U%8==z
            assert legal(205*U*U) and (205*U*U).bit_length()==2*k+e
    print("six endpoint choices and separated squares OK")

def poly(v):
    v=list(v)
    while v and not v[-1]:
        v.pop()
    return tuple(v)
def add(x,y):
    return poly((x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0)
                for i in range(max(len(x),len(y))))
def prodpoly(a,b):
    if not a or not b:
        return ()
    c=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            c[i+j]+=u*v
    return poly(c)
def neg(a):return tuple(-x for x in a)
def det(a):
    if not a:return (1,)
    h=()
    for j,e in enumerate(a[0]):
        if not e:continue
        c=det([r[:j]+r[j+1:] for r in a[1:]])
        h=add(h,prodpoly(e,neg(c) if j%2 else c))
    return h

def basis(s,l=6):
    # A polynomial unimodular matrix, hence any ordered subset of its
    # columns is a saturated module basis.
    a=[[(1,) if i==j else () for j in range(s)] for i in range(s)]
    for _ in range(l):
        i,j=rng.sample(range(s),2)
        d=poly(rng.choices([-2,-1,0,1,2],k=rng.randrange(1,4)))
        a[i]=[add(u,prodpoly(d,v)) for u,v in zip(a[i],a[j])]
    return a

def kernel_tests():
    for _ in range(100):
        s=rng.randrange(2,6)
        a=basis(s)
        assert det(a)==(1,)
        E=[rng.randrange(6) for i in range(s)]
        B=[e+rng.randrange(1,5) for e in E]
        def space(cols):
            cols=sorted(cols)
            vals={}
            for I in combinations(range(s),len(cols)):
                D=det([[a[i][j] for j in cols] for i in I])
                if D: vals[I]=(len(D)-1-sum(B[i] for i in I),sum(E[i] for i in I))
            u=max(v[0] for v in vals.values())
            v=max(v[1] for v in vals.values())
            return u,v,[set(I) for I in vals if vals[I][0]==u]
        subsets=[frozenset(i for i in range(s) if (mask>>i)&1) for mask in range(1<<s)]
        sub={c:space(c) for c in subsets}
        for X,Y in product(subsets,repeat=2):
            for j in (0,1):
                assert sub[X][j]+sub[Y][j]>=sub[X|Y][j]+sub[X&Y][j]
            if X<=Y:
                assert all(any(I<=J for J in sub[Y][2]) for I in sub[X][2])
        # Exhaustively check the 2-adic index at small exponents.
        I=rng.choice(subsets[1:])
        c=sorted(I)
        q=2**max(E)
        W=rng.randrange(1,40,2)
        data=[[sum(v*W**j for j,v in enumerate(a[i][l])) for l in c] for i in range(s)]
        generators=[tuple(data[i][j]%(1<<E[i]) for i in range(s)) for j in range(len(I))]
        E0=2**sub[I][1]
        if E0<=6000:
            h={tuple([0]*s)}
            for g in generators:
                h={tuple((x[i]+m*g[i])%(1<<E[i]) for i in range(s))
                   for m in range(q) for x in h}
            assert len(h)<=E0
    print("weighted minors, submodularity, flags and congruence index OK")

def normalized_row_choice():
    # Costs and rank of the shifted polynomial rows via Gaussian elimination.
    for _ in range(70):
        s=rng.randrange(2,6)
        a=basis(s)
        v=rng.randrange(1,s)
        a=[row[:v] for row in a]
        minors={I:det([a[i] for i in I]) for I in combinations(range(s),v)}
        E=[rng.randrange(8) for i in range(s)]
        B=[e+rng.randrange(6) for e in E]
        l=16
        rows={(i,j):{(c,j+t):z for c,u in enumerate(row) for t,z in enumerate(u) if z}
              for i,row in enumerate(a) for j in range(l+1)}
        def weight(f):
            basis={}
            w=0
            for ij in sorted(rows,key=lambda h:f(*h)):
                r=rows[ij].copy()
                while r:
                    k=min(r)
                    if k not in basis:
                        basis[k]=r
                        w+=f(*ij)
                        break
                    b=basis[k]
                    z=F(r[k],b[k])
                    for c,d in b.items():
                        r[c]=r.get(c,0)-z*d
                        if not r[c]:del r[c]
            return len(basis),w
        n,a0=weight(lambda i,j:B[i]+j)
        n2,b0=weight(lambda i,j:-E[i])
        n3,c0=weight(lambda i,j:-j)
        g=n-(l+1)*v
        cost=v*l*(l+1)//2
        assert n==n2==n3 and g>=0
        A,I=max((len(t)-1-sum(B[i] for i in I),I) for I,t in minors.items() if t)
        f=len(minors[I])-1
        f0=max(len(t)-1 for t in minors.values())
        assert f<=g<=f0*v
        assert a0<=cost+(l+1)*sum(B[i] for i in I)+f*(max(B)+f)+(g-f)*(l+max(B))
        assert -b0>=(l+1)*max(sum(E[i] for i in I) for I,t in minors.items() if t)
        assert -c0>=cost+(l-f0-1)*g
    print("shifted polynomial bases and all three cost estimates OK")


def projected():
    def parts(slots,B):
        out=[]
        for i,row in enumerate(slots):
            d=0
            while d<B:
                e=rng.randrange(d+1,B+1)
                out.append((i,d,e))
                d=e
        return out
    for _ in range(80):
        B=rng.randrange(2,6)
        mod=1<<B
        W=rng.randrange(3,60,2)
        c=rng.randrange(-40,40)
        def rows(u,v):
            return u,v,((W+2)*u+W*W*v+c)%mod,((u+(W*W+2)*v)*pow(W+2,-1,mod))%mod
        a=parts(range(4),B)
        E={tuple((row[i]>>l)%(1<<(h-l)) for i,l,h in a)
            for row in (rows(u,v) for u in range(mod) for v in range(mod))}
        assert len(E)==mod**2
        for _ in range(10):
            p=rng.sample(range(len(a)),rng.randint(1,len(a)-1))
            q=[i for i in range(len(a)) if i not in p]
            d={}
            for t in E:
                d.setdefault(tuple(t[i] for i in p),set()).add(tuple(t[i] for i in q))
            n1=len(d)
            rect={frozenset(S) for S in d.values()}
            n2=len(set().union(*rect))
            assert sum(map(len,rect))==n2
            assert len(E)*len(rect)<=3**len(a)*n1*n2
    print("rational-function rows and disjoint constant rectangles OK")

if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions required")
    constants()
    kernel_tests()
    normalized_row_choice()
    projected()

