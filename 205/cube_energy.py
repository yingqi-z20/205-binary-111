"""Check the integer transfer for additive cubes and direct small lifts."""
from itertools import product
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


def matrix():
    empty=(0,)*12
    idx={empty:0}
    seq=[empty]
    rows=[]
    for s in seq:
        row=[]
        for x,a,b,c in product(range(2),repeat=4):
            z=(a+b-x+s[8],a+c-x+s[9],b+c-x+s[10],a+b+c-2*x+s[11])
            v=(x,a,b,c)+tuple(i%2 for i in z)
            runs=tuple((s[i]+1)*d for i,d in enumerate(v))
            if 3 in runs:
                continue
            t=runs+tuple(i//2 for i in z)
            if t not in idx:
                idx[t]=len(seq)
                seq.append(t)
            row.append(idx[t])
        rows.append(row)
    assert len(rows)==1693
    return rows


def allowed(x):
    return not x & (x>>1) & (x>>2)


def energy(A,n):
    sums=[0]*n
    for x in A:
        for y in A:
            sums[(x+y)%n]+=1
    return sum(t*t for t in sums)


def lines(k,c,h=0,odd=False):
    n=1<<k
    return energy([x for x in range(int(odd),n,1+int(odd)) if allowed(x)
                   and allowed((c*x+h)%n)],n)


def check():
    rows=matrix()
    values=[1]*len(rows)
    cube=[1]
    for i in range(13):
        y=[sum(values[j] for j in row) for row in rows]
        if i==12:
            assert all(1000*b<=8465*a for b,a in zip(y,values))
        values=y
        cube.append(y[0])
    t=F('.0486')+8*F('.87914')-4
    assert F('8.465')**t.denominator < (1<<t.numerator)
    print('states',len(rows),'cube counts',cube[1:6])
    # Independent checks: enumerate all additive parallelograms at small sizes.
    for j in range(1,6):
        n=1<<j
        A=[x for x in range(n) if allowed(x)]
        count=0
        for u,v in product(range(n),repeat=2):
            s=sum(allowed((x+u)%n) and allowed((x+v)%n)
                  and allowed((x+u+v)%n) for x in A)
            count+=s*s
        assert count==cube[j]
        for c in range(1,n,2):
            assert sum(lines(j,c,h) for h in range(n))<=cube[j]
    tested=0
    for k in range(1,6):
        for s in range(1,min(k,8-k)+1):
            for c in range(1,1<<k,2):
                lhs=sum(lines(k+s,c+(i<<k),odd=True) for i in range(1<<s))
                rhs=lines(k,c,odd=True)*cube[s]
                assert lhs<=rhs
                tested+=1
    print('odd line lifts checked',tested)


if __name__=='__main__':
    check()
