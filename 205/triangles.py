"""Exact cover and constant checks for triangles.md. Python 3, standard library."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError('Run with assertions enabled')


def intersect(A,B):
    """Closed intervals in increasing order. Merge touching endpoints."""
    R = []
    i = j = 0
    while i<len(A) and j<len(B):
        a,b = A[i]
        c,d = B[j]
        l,r = max(a,c),min(b,d)
        if l<=r:
            if R and R[-1][1]>=l:
                R[-1]=(R[-1][0],max(R[-1][1],r))
            else:
                R.append((l,r))
        if b<=d:
            i+=1
        if b>=d:
            j+=1
    return R


def pullback(B,D,factor,mult):
    # The old grid has denominator D and the new one has denominator mult*D.
    assert mult%factor==0
    q=mult//factor
    return [((a+j*D)*q,(b+j*D)*q) for j in range(factor) for a,b in B]


def cover():
    # E_i consists of those x whose images under every 2^a 3^b, a+b<=i,
    # avoid the open arc (7/8,1). Both 0 and 1 represent the same point.
    B=[(0,7),(8,8)]
    D=8
    C=695520
    for i in range(25):
        S=[(6*a,6*b) for a,b in B]
        for f in (2,3):
            S=intersect(S,pullback(B,D,f,6))
        B=S
        D*=6
        assert B[0][0]==0 and B[-1][1]==D
        assert all(0<=a<=b<=D for a,b in B)
        assert all(b<c for (_,b),(c,_) in zip(B,B[1:]))
    assert len(B)==835 and D==8*6**25
    r=0
    for a,b in B:
        q=(C*a+D//2)//D
        r=max(r,abs(C*a-q*D),abs(C*b-q*D))
    print('intervals',len(B),'denominator',D,'max numerator',r)
    print('distance <=',F(r,D))
    assert C==32*21735
    assert F(r,D)==F(111895,1549681956)<F(1,36*2**8)
    return B,D


def constants():
    # 1.58 < log_2(3) < 1.60.
    assert 2**79 < 3**50 and 3**5 < 2**8
    for x in (F(3,8),F(3,4)):
        assert (1-x/F(79,50))**5*x**3 > F(42,100)**5
    assert F(487,512)**2>F(9,10)
    assert F(42,100)*F(64,27)*F(9,10)/351>F(1,400)
    assert 512**3*3**5 < 400**5


def triangle_checks():
    # Diagnostics only. The identities for real parameters are proved in the text.
    pos=lambda x:max(x,0)
    for a in range(41):
        for h in range(84):
            area=pos(2*a-h)**2-3*pos(a-h)**2
            expected=2*a*a-h*h-(a-h)**2 if h<=a else pos(2*a-h)**2
            assert area==expected
            for w in range(a+2):
                s=a-w
                tail=pos(pos(s)**2-h**2)
                assert 0<=tail<=area
                assert tail<=pos(2*s-h)**2-3*pos(s-h)**2


def count111(x):
    return (x & (x>>1) & (x>>2)).bit_count()


def examples():
    # An exact check for a few intervals. The main proof covers all starting exponents.
    for m in (1,2,1024,2**100):
        for N in (128,512,1024,4096):
            R=2**N
            X=205*pow(3,m,R)%R
            total=0
            for j in range(N):
                total+=count111(X)
                X=3*X%R
            assert 400*total>3**(N.bit_length()-1)
            print('start',m,'length',N,'low-bit occurrences',total)


if __name__=='__main__':
    constants()
    cover()
    triangle_checks()
    examples()
    print('Checks passed.')
