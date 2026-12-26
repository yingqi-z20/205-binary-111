"""Checks for the row, rational-tail, block and carry theorems.
All comparisons here are exact. These small-parameter tests are not
substitutes for the asymptotic arguments in the text.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod, factorial
from random import Random
from binomial_checks import v, u

rng=Random(205317)

def unit(x,q):
    return u(x.numerator)*pow(u(x.denominator),-1,q)%q

def val(x):
    if not x:
        return 10**8
    return v(x.numerator)-v(x.denominator)

def mixed():
    # Binomial units at huge indices computed via odd factorials, O(2^a log n).
    @lru_cache(None)
    def period(q):
        L=[1]
        for j in range(1,q+1):
            L.append(L[-1]*(j if j%2 else 1)%q)
        return L

    def parts(n,k,q):
        def of(z):
            P=period(q)
            a=1
            while z:
                a=a*P[z%q]*pow(P[-1],z//q,q)%q
                z//=2
            return a
        return ((n-k).bit_count()+k.bit_count()-n.bit_count(),
                of(n)*pow(of(k)*of(n-k),-1,q)%q)
    for _ in range(750):
        n=rng.randrange(2000)
        k=rng.randrange(n+1)
        q=1<<rng.randrange(2,11)
        b=comb(n,k)
        assert parts(n,k,q)==(v(b),u(b)%q)

    def check(n,i,l,h,a,more):
        H=h+more
        assert not i&(1<<l) and not i&(1<<H)
        q=2**a
        A,B,C,D=[parts(n,i+j,q) for j in (0,2**l,2**H,2**l+2**H)]
        assert A[0]+D[0]==B[0]+C[0]
        assert (A[1]*D[1]-(1+(0 if more else q//2))*B[1]*C[1])%q==0
    for _ in range(900):
        l=rng.randrange(1,90)
        a=rng.randrange(2,13)
        h=l+a
        more=rng.randrange(5)
        H=h+more
        n=(1<<(H+5))+rng.randrange(1<<(H+5))
        i=rng.randrange(1<<(H+1))&~(1<<l)&~(1<<H)
        y=(n-i)>>l
        n+=((2-y)%4)<<l
        check(n,i,l,h,a,more)
    # The constant-run proof only needs a-w-1>0 and the local conditions.
    # Use smaller conductors than the asymptotic selection argument.
    for _ in range(1400):
        a=rng.randrange(8,14)
        d=rng.randrange(32,4*a+1)
        e=rng.randrange(0,33)
        J=e+d
        w=rng.randrange(1,d//8+1)
        l=J-w
        h=J+a-1-2*w
        more=rng.randrange(6)
        H=h+more
        M=(1<<J)+(1<<(H+8))
        sign=rng.choice([-1,1])
        n=M-1+(rng.randrange(1,2**e+1) if sign==1 else -rng.randrange(2**e))
        mask=(1<<(d//3))-1
        while True:
            i=rng.randrange(1<<(H+5))&~(1<<l)&~(1<<H)
            if ((i>>e)&mask) not in (0,mask):
                break
        check(n,i,l,h,a,more)

    for _ in range(1200):
        a=rng.randrange(2,12);H=rng.randrange(2*a-1,8*a+3);d=H-a+1
        n=(rng.randrange(32)*2+1)*2**H-1
        i=rng.randrange(n+1)&~(1<<d)
        A,B=parts(n,i,1<<a),parts(n,i+(1<<d),1<<a)
        assert A[0]==B[0] and B[1]==A[1]*(1+2**(a-1))%(1<<a)
    print("odd factorial, both mixed ratios and long-run pairing OK")

def fractions():
    for _ in range(300):
        m=rng.randrange(1,75)
        w=[(2*rng.randrange(20)-15)<<j for j in range(m+1)]
        i=rng.randrange(m+1)
        left=F(sum(w[j]*comb(m,i+j) for j in range(m-i+1)),comb(m,i))
        right=sum((-1)**j*w[j] for j in range(m+1))
        for j in range(1,m+1):
            A=(-1)**(j-1)*j*comb(m+j,j)*sum(w[h]*comb(m,h-j) for h in range(j,m+1))
            assert val(A)>=j
            right+=F(A,i+j)
        assert left==right
        true=F(sum(comb(m,i+j)<<j for j in range(m-i+1)),comb(m,i))
        frac=F(1,3)+sum(F((-1)**(j-1)*2**j*j*comb(m+j,j)*3**m,i+j) for j in range(1,75))
        assert val(true-frac)>=65

    for _ in range(800):
        h=rng.randrange(2,16);jmax=4*h*h;i=rng.randrange(1<<25)
        s=[None]+[v(i+j) for j in range(1,jmax+1)]
        J=[j for j in range(1,jmax+1) if 2*j<=s[j]*(s[j]+1)]
        assert len(J)==len(set(s[j] for j in J))
        for j in range(1,jmax+1):
            if j not in J:
                assert j+sum(v(j-p) for p in J)-(len(J)+1)*s[j]>=1
    print("partial fractions and unit Taylor coefficient OK")

def actual_windows():
    for m in [62,64,66,86,126,172,182,192,254,512,766,809,1022,1024,1032,1534]:
        b=5
        A,B=divmod(m,2**b)
        for r in [2,3]:
            Q=2**r
            X=205*3**m
            D=0
            constants={}
            Gs={}
            for i in range(A*2**b):
                t,c=divmod(i,2**b)
                assert (X-D)%(2**i)==0
                T=(X-D)>>i
                n=v(T)
                C=(D>>(i+n))%Q
                assert (C+u(T))%Q==(X>>(i+n))%Q
                big=comb(m,i)
                high=comb(A-(c>B),t)
                key=t%Q,c
                ratio=F(big,high)
                data=(val(ratio),unit(ratio,Q))
                assert constants.setdefault(key,data)==data
                G=F(T,205*big)
                Gs.setdefault(c,set()).add((val(G),unit(G,Q)))
                D+=205*big*(1<<i)
            assert any(len(g)==1 for g in Gs.values())
    # For both signs, test the exact row-change formula.
    for _ in range(300):
        h=rng.randrange(0,6)
        M=1024
        d=rng.randrange(1<<h)
        e=rng.randrange(1,2**h+1)
        i=rng.randrange(1,M-e)
        assert F(comb(M+d,i),comb(M-1,i))==prod(F(M+j,M+j-i) for j in range(d+1))
        assert F(comb(M-e,i),comb(M-1,i))==prod(F(M-j-i,M-j) for j in range(1,e))
    print("carry identity, fixed residues and row-change formulas OK")

def slope_small():
    # Solve P_e(X)+2P_e(X+1)=(X+1)...(X+e-1) in descending degree.
    coeff=[1]
    maxima=[]
    for e in range(2,129):
        coeff=[(j and coeff[j-1] or 0)+(coeff[j]*(e-1) if j<len(coeff) else 0)
               for j in range(len(coeff)+1)]
        if e%2:
            continue
        P=[F(0) for j in range(e)]
        for j in reversed(range(e)):
            P[j]=(F(coeff[j])-2*sum(P[t]*comb(t,j) for t in range(j+1,e)))/3
        assert P[-1]==F(1,3)
        for x in range(5):
            assert sum(P[j]*(x**j+2*(x+1)**j) for j in range(e))==prod(x+j for j in range(1,e))
        # Choose a base point for the local linear term of the smoothed polynomial.
        maxima.append(min(max(val(sum(P[j]*x**j for j in range(e))),
                              val(sum(j*P[j]*x**(j-1) for j in range(1,e)))) for x in range(3)))
    assert max(maxima)<250
    print("negative short offsets, max tested slope threshold",max(maxima))

def arc():
    for d in range(3,14):
        n=1<<d
        for j in range(d):
            gap=1<<j
            s=0
            for w in range(1,n,2):
                a=(gap*w)%n
                s+=max(0,n-16*min(a,n-a))
            # integral of the pair-overlap, scaled by 16*n
            assert 256*s<=16*n*(n//2)
            if d-j>=5:
                assert 256*s==16*n*(n//2)
    print("dyadic midpoint overlap identity OK")

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    mixed()
    fractions()
    actual_windows()
    slope_small()
    arc()
