"""Integer certificates for a four-factor Fourier sum with a parity constraint."""
from math import comb, isqrt
from pathlib import Path
from itertools import product
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Keep Python assertions enabled")
ROOT = Path(__file__).resolve().parent
N, W, U = 1024, 1 << 30, 1 << 96


def positive(d):
    # Hermitian, upper triangle (x+iy, u+iv, w+it).
    a,b,c,x,y,u,v,w,t = d
    m = a*b - x*x - y*y
    det = m*c - b*(u*u+v*v) - a*(w*w+t*t) + 2*((x*w-y*t)*u+(y*w+x*t)*v)
    return a>0 and m>0 and det>0


def roots():
    # Approximate e(j/N), unit 1/U. Half-angle, followed by multiplication.
    c = 0
    q = 4
    while q<N:
        s = isqrt((U-c)*U//2)
        c = isqrt((U+c)*U//2)
        q *= 2
    x,y = U,0
    ans = []
    for _ in range(N//2):
        ans.append((x,y))
        x,y = (c*x-s*y)//U, (s*x+c*y)//U
    assert abs(x+U)+abs(y) < 16*N*N
    return ans+[(-a,-b) for a,b in ans]


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def mult(a,c):
    return tuple(c*x for x in a)


def transform(D,z):
    # A(z)^* D A(z) on the unit circle, extended affinely in Re z, Im z.
    a,b,c,x,y,u,v,w,t = D
    r,s = z
    h = 2*U
    return ((a+b+c+2*(x+u+w))*h, a*h,b*h,
            r*(a+x+u)+s*(y+v), s*(a+x+u)-r*(y+v),
            r*(x+b+w)-s*(y-t), s*(x+b+w)+r*(y-t), x*h,y*h)


def pmul(A,B):
    C=[0]*(len(A)+len(B)-1)
    for i,a in enumerate(A):
        for j,b in enumerate(B):
            C[i+j] += a*b
    return C


def nonnegative(C,remaining=28):
    # Homogeneous polynomial on the positive quadrant. Split (x,y) into
    # (u+v,v) and (u,u+v), so both children keep integer coefficients.
    if min(C)>=0:
        return True
    if C[0]<0 or C[-1]<0 or remaining<=0:
        return False
    def shift(c):
        t=c.copy()
        for i in range(len(t)-1):
            for j in range(len(t)-2,i-1,-1):
                t[j]+=t[j+1]
        return t
    return nonnegative(shift(C),remaining-1) and nonnegative(shift(C[::-1]),remaining-1)


def scalar(a,b,q):
    if q==3:  # p=1, lambda=27/20: 4(as+bt)^2 >= (sqrt s+sqrt t)^4+...
        C=[-comb(4,i)*(20+(-1)**i*27)*W**2 for i in range(5)]
        C[0]+=80*a*a
        C[2]+=160*a*b
        C[4]+=80*b*b
    else:    # p=4/3: 16(a u^3 + b v^3)^8 >= ((u²+v²)^4+lambda*(u²-v²)^4)^3
        B=[0]*9
        for i in range(5):
            B[2*i]=comb(4,i)*(27+(-1)**i*20)
        C=[-v*W**8 for v in pmul(B,pmul(B,B))]
        for i in range(9):
            C[3*i]+=16*27**3*comb(8,i)*a**(8-i)*b**i
    assert nonnegative(C), (q,a,b)


def check(q,rnum):
    data=(ROOT/f'parity{q}.txt').read_text().splitlines()
    assert len(data)==N
    C=[];D=[]
    for line in data:
        c,*d=map(int,line.split())
        assert 0<c<=2*W and positive(d)
        assert max(d[:3])<=2*W
        assert all(d[i]**2+d[i+1]**2<=(2*W)**2 for i in (3,5,7))
        C.append(c)
        D.append(d)
    for j in range(N//2):
        scalar(C[j],C[j+N//2],q)
    Z=roots()
    for j in range(N):
        # Arc j/(2N) to (j+1)/(2N), doubled image spans two consecutive D nodes.
        i=j//2
        def endpoints(i):
            s=(i+(j&1))%N
            return [(i,s), (s,(i+1)%N)]
        def block(i):
            ind=endpoints(i)
            c=[C[s]+C[t] for s,t in ind]
            d=[add(D[s],D[t]) for s,t in ind]
            z=[add(Z[s],Z[t]) for s,t in ind]
            aa=[(0,)*9 for _ in range(4)]
            for a,b,h in product(range(2),repeat=3):
                aa[a+b+h]=add(aa[a+b+h],mult(transform(d[b],z[h]),c[a]))
            return aa
        p1=block(i);p2=block(i+N//2)
        for v in range(4):
            # Common denominator is 48 W^2 U * 1000 * N^2.
            left=mult(add(mult(D[j],3-v),mult(D[(j+1)%N],v)),
                      rnum*16*W*U*N*N)
            right=mult(add(p1[v],p2[v]), (3//comb(3,v))*1000*N*N)
            err=128*48*W*W*U*1000
            rem=[a-b-err*(k<3) for k,(a,b) in enumerate(zip(left,right))]
            assert positive(rem), (q,j,v)
    print(q,'verified:',N//2,'scalar inequalities,',4*N,'Hermitian controls')


if __name__=="__main__":
    check(3,1612)
    check(4,1698)
    # 3 - 14*alpha/3 + log2(R1) + (4/3)log2(R2) < .605
    x=F('.605')-3+F(14,3)*F('.87914')
    k=x.denominator
    assert F('1.612')**(3*k) * F('1.698')**(4*k)<(1 << (3*x.numerator))
    for q,R,H in [(3,F("1.612"),F(".862")), (4,F("1.698"),F(".349"))]:
        t=(H-3+4*F(".87914")*q/3)*3/(2*q)
        assert R**t.denominator < (1 << t.numerator)
    print("mixed exponent < 0.605")
