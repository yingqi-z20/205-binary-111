"""Integer/rational proof of 1024 one-step inequalities for the 111 automaton.

Run with Python >= 3.9, no third-party packages. A failed check raises an
exception even with python -O. Nothing here enumerates exponents m.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from itertools import product

N, P, Z = 1024, 10**6, 10**8
R, S = 317, 50   # squared norm factor R/S
ZERO = (0,0)

def require(test):
    if not test:
        raise ValueError("failed certificate check")

# Complex integers, stored as pairs
def add(x,y): return x[0]+y[0], x[1]+y[1]
def mul(x,y): return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]
def scale(k,x): return k*x[0],k*x[1]
def bar(x): return x[0],-x[1]
def sq(x): return x[0]**2+x[1]**2
def plus(A,B):
    return [[add(a,b) for a,b in zip(r,s)] for r,s in zip(A,B)]
def times(k,A):
    return [[scale(k,x) for x in r] for r in A]
def dot(a,b):
    z=ZERO
    for x,y in zip(a,b): z=add(z,mul(x,y))
    return z
def mm(A,B):
    return [[dot(row,col) for col in zip(*B)] for row in A]
def adj(A):
    return [[bar(x) for x in col] for col in zip(*A)]
def gram(Q,z):
    # Z times the transfer matrix, with argument z/Z
    M=[[(Z,0),z,ZERO],[(Z,0),ZERO,z],[(Z,0),ZERO,ZERO]]
    return mm(mm(adj(M),Q),M)

def positive(A):
    require(A==adj(A))
    a,b,c=[A[i][i][0] for i in range(3)]
    x,y,z=A[0][1],A[0][2],A[1][2]
    det2=a*b-sq(x)
    det3=c*det2-a*sq(z)-b*sq(y)+2*mul(mul(x,z),bar(y))[0]
    require(min(a,det2,det3)>0)

def atan_bounds(q):
    v=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(10))
    return v, v+F(1,21*q**21)

def prove_bounds():
    # Machin: pi=16 atan(1/5)-4 atan(1/239).
    low,high=atan_bounds(5)
    small,big=atan_bounds(239)
    pi=F(355,113)
    require(pi-F(1,10**6)<16*low-4*big<16*high-4*small<pi)
    require(pi**23/factorial(23)<F(1,10**9))
    require(pi/(2*N)+F(1,10**6)+F(1,10**9)+F(1,Z)<F(1,640))
    require(Z%640==0)
    # sqrt(R/S) / 2 < 2^(831/2500)
    require(R**1250 < 2**3331*S**1250)

def corners(i):
    # The complex Taylor polynomial has error at most t^23/23!,
    # coordinate by coordinate. The exponential is 1-Lipschitz on iR.
    t=F(355*(2*i+1),113*2*N)
    values=[round(Z*sum((-1)**(k//2)*t**k/factorial(k)
                        for k in range(j,23,2))) for j in (0,1)]
    for a,b in product((-1,1),repeat=2):
        yield values[0]+a*(Z//640), values[1]+b*(Z//640)

def verify():
    prove_bounds()
    data=Path(__file__).with_name("hermitian.txt").read_text(encoding="ascii")
    weights=[]
    forms=[]
    for row in data.splitlines():
        p,a,b,c,d,e,f,g,h,j=map(int,row.split())
        require(0<p<P)
        A=[[(a,0),(d,e),(f,g)],[(d,-e),(b,0),(h,j)],[(f,-g),(h,-j),(c,0)]]
        positive(A)
        forms.append(A)
        weights.append(p)
    require(len(forms)==N)
    count=0
    for i,(p,Q) in enumerate(zip(weights,forms)):
        for z in corners(i):
            A=gram(forms[i//2],z)
            B=gram(forms[(i+N)//2],scale(-1,z))
            lhs=times(R*p*(P-p)*Z**2,Q)
            rhs=plus(times((P-p)*S*P,A),times(p*S*P,B))
            positive(plus(lhs,times(-1,rhs)))
            count+=1
    print(f"Verified {N} positive forms and {count} corner inequalities, squared factor {R}/{S}.")
    low=F(18392867,10**7)
    high=F(183929,10**5)
    require(low**3<low**2+low+1 and low**10000>2**8791)
    require(high**3>high**2+high+1 and high**1250<2**1099)
    s,upper_s=F("0.8791"),F("0.8792")
    alpha=F(831,2500)
    delta=s/2-F(1,4)
    D=(5*s-3-2*alpha)/2
    rho=1-(s-alpha)/2
    sigma=1-(2*s-1+D)/4
    require(rho<F("0.72666")<F(8,11))
    require(sigma<F("0.71912")<F(8,11))
    save=F("0.01020")
    require(F("0.08")*delta>save)
    require(1-F("1.362")*F("0.72666")>save)
    require((1-F("1.362")*F("0.71914"))/2>save)
    require(1-F("0.16")-5*F("0.09804")>save)
    require(save-F("0.00902")-F("0.009")*(1-s)-F(1,200000)>F("0.00008"))
    require(1-F("1.38")*(1-upper_s)<F(5,6))
    require(1+2*alpha-2*s<0)
    require(1+alpha-s<F(33,67))
    require(F(9,8)-s<F(33,134))
    require(s+F(1,8)-2*alpha>0)
    require(1-(2-F(141422,100000))/high**3<F("0.97")**3)
    require(F(141422,100000)**2>2)
    print("Verified 0.8791 < s < 0.8792, gamma < 5/6 and all exponent margins.")

if __name__=='__main__':
    verify()

