"""Build or verify rational L^1, L^(6/5), L^(3/2) and L^(13/8) certificates and a fourth-moment bound.

'python3 moment_certificate.py' verifies with Python >= 3.9, using integers
and fractions. 'python3 moment_certificate.py --make' optionally searches
for weights and needs NumPy. No assertion relies on the search algorithm.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import factorial
import sys
import verify_certificate as v
from verify_certificate import require,positive,gram,scale,times,plus,Z

N = 16384
prec = 10**8
coeff = 10**9
D = 10000
pnum, pden = 13,8
Cnum, Cden = 40554,10000
path=Path(__file__).with_name("moment138.txt")

def search():
    import numpy as np
    def adj(a):
        return a.conj().swapaxes(-2,-1)
    pp = pnum/pden
    y = (np.arange(2*N).reshape(2,N)+0.5)/(2*N)
    M = np.zeros((2,N,3,3), complex)
    M[:,:,:,0] = 1
    M[:,:,0,1] = M[:,:,1,2] = np.exp(2j*np.pi*y)
    child = (N*y).astype(int)
    p = np.ones((2,N,1,1))/2
    Q = np.tile(np.eye(3,dtype=complex), (N,1,1))
    E = Q.copy()
    for step in range(210):
        A = adj(M) @ Q[child] @ M
        pw=p**(1-2/pp)
        Q = (A*pw).sum(axis=0)
        E = (M @ E @ adj(M)*pw).reshape(N,2,3,3).sum(axis=1)
        val=Q[:,0,0].real.mean()
        Q /= val
        E /= E[:,0,0].real.mean()
        if step%5 == 4:
            W = np.maximum(0,(A*E.conj()).real.sum(axis=(2,3)))**(pp/2)
            p = 0.5*p + 0.5*(W/W.sum(axis=0))[:,:,None,None]
    upper=0
    for sign in [1,-1,1j,-1j]:
        mm=M.copy()
        mm[:,:,0,1]+=sign*(1+1j)/D*np.array([1,-1])[:,None]
        mm[:,:,1,2]=mm[:,:,0,1]
        A=(adj(mm) @ Q[child] @ mm * (p**(1-2/pp))).sum(axis=0)
        upper=max(upper,np.max(np.linalg.eigvals(np.linalg.solve(Q,A)).real))
    print('Numerical search:',upper,np.log2(upper)/2-1/pp)
    with path.open("w",encoding="ascii") as f:
        for i,(t,M0) in enumerate(zip(p[0,:,0,0], Q)):
            row = [t]+list(np.diag(M0).real)
            for a,b in ((0,1),(0,2),(1,2)):
                row += [M0[a,b].real,M0[a,b].imag]
            print(*(round(prec*x) for x in row),file=f)

def power_weight(num):
    # smallest w with (w/coeff)^pnum >= (prec/num)^(2*pden-pnum)
    power=2*pden-pnum
    num=num**power
    target=prec**power * coeff**pnum
    low,high=0,coeff
    while num*high**pnum < target:
        high*=2
    while high-low>1:
        mid=(high+low)//2
        if num*mid**pnum>=target:
            high=mid
        else:
            low=mid
    return high

def checkp():
    v.prove_bounds()
    require(Z%D==0)
    require(F(355,113*2*N)+F(1,10**6)+F(1,10**9)+F(1,Z)<F(1,D))
    forms=[]
    wt=[]
    for row in path.read_text(encoding="ascii").splitlines():
        t,a,b,c,d,e,f,g,h,j=map(int,row.split())
        require(0<t<prec)
        A=[[(a,0),(d,e),(f,g)],[(d,-e),(b,0),(h,j)],[(f,-g),(h,-j),(c,0)]]
        positive(A)
        forms.append(A)
        wt.append((power_weight(t),power_weight(prec-t)))
    require(len(forms)==N)
    for i,Q in enumerate(forms):
        t=F(355*(2*i+1),113*2*N)
        vals=[round(Z*sum((-1)**(k//2)*t**k/factorial(k)
                           for k in range(j,23,2))) for j in (0,1)]
        for l,r in product((-1,1),repeat=2):
            z=vals[0]+l*(Z//D),vals[1]+r*(Z//D)
            A=gram(forms[i//2],z)
            B=gram(forms[(i+N)//2],scale(-1,z))
            lhs=times(Cnum*coeff*Z**2,Q)
            rhs=plus(times(wt[i][0]*Cden,A),times(wt[i][1]*Cden,B))
            positive(plus(lhs,times(-1,rhs)))
    print("Verified",N,"positive forms and",4*N,"corner inequalities for p =",pnum,"/",pden)

def energy():
    # Ordered quadruples with x+y-z-w = 0 mod 2^k. An integer comparison
    # at two consecutive powers of the transition proves the estimate.
    states=list(product(range(3),range(3),range(3),range(3),(-1,0,1)))
    edges={}
    for state in states:
        edges[state]=[]
        for digits in product((0,1),repeat=4):
            output=tuple(bit*(1+x) for x,bit in zip(state,digits))
            excess=state[-1]+sum(digits[:2])-sum(digits[2:])
            if max(output)<=2 and excess%2==0:
                edges[state].append(output+(excess//2,))
    old={state:1 for state in states}
    for i in range(25):
        prev=old
        old={s:sum(prev[y] for y in edges[s]) for s in states}
    require(all(1000*old[x]<=5736*prev[x] for x in states))
    print("Verified 243 inequalities for the fourth moment.")

def margins():
    lower,upper=F(18392867,10**7),F(18392868,10**7)
    require(lower**3<lower**2+lower+1 and upper**3>upper**2+upper+1)
    require(lower**50000>2**43957 and upper**20000<2**17583)
    s0,s1=F("0.87914"),F("0.87915")
    require(F(5736,1000)**5000<2**12601)
    eta=F("0.39460")
    alpha=F("0.3293")
    p=F(13,8)
    for hh,cc,dd in [(2*eta+2/p,40554,10000),(2*alpha+2,6312,1000)]:
        require(cc**hh.denominator<(2**hh.numerator)*(dd**hh.denominator))
    require(1-p*(s1-eta)>F("0.212"))
    require(1+(s1+F("2.5202"))/2-3*s0<F("0.063"))
    require((F(11,16)*s1+F(5,16)*F("2.5202"))-s0-p*eta<-F("0.12"))
    require(1-s0+F("0.5")-2*F("0.212")<F("0.197"))
    require(F("0.197")-2*(alpha-F("0.25"))-F("0.12")<=-F("0.081"))
    require(2*(alpha-F(1,4))>F("0.14"))
    u=F(1,4)+s0/4+alpha/2
    rate=s0-eta-(1-s0/2+(u-s0/2)*F(3,13))*F(4,5)
    require(rate>F("0.00021"))
    require(1-F(7,5)*(1-s1)==F("0.83081"))
    eta2=F("0.38045")
    p2=F(3,2)
    hh=2*eta2+2/p2
    require(42696**hh.denominator<(2**hh.numerator)*(10000**hh.denominator))
    require(1-p2*(s1-eta2)>F(1,4))
    require(F(3,4)*s1+F(1,4)*F("2.5202")-s0-p2*eta2<-F("0.160"))
    for exponent, rate, bound in [(F(3,2),F(".38"),F("4.2670")), (F(6,5),F(".348"),F("5.142"))]:
        hh=2*rate+2/exponent
        require(bound.numerator**hh.denominator<(2**hh.numerator)*(bound.denominator**hh.denominator))
    x=F("0.705")
    require(F("0.121")*(1-x)-F("0.16")*(2*x-1)+F("0.0807")*x/2<-F("0.0014"))
    a=s0-eta2-(1-s0/2+(u-s0/2)/3)*x
    require(a>F("0.05779"))
    saving=F("0.02888")
    require(F("0.05779")/2>saving)
    require((F("0.05779")+F("0.372")*F("0.013"))*F("1.30")/F("2.705")>saving)
    require((1-F("0.71914")*F("1.30"))/2>saving)
    require(1-F("0.72666")*F("1.30")>saving)
    require((s0/2-F(1,4))*F("0.153")>saving)
    require(1-(F("5.12")-(s0/2-F(1,4)))*F("0.153")-F("4.12")*F("0.05202")>saving)
    require((F("0.05152")+F("0.0515")*(1-s0))/2<saving)
    require(1-F("1.404")*(1-s1)<F("0.83033"))
    print("Verified exponent margins for the single and joint windows.")

if __name__=="__main__":
    if "--make" not in sys.argv:
        energy()
        margins()
    for pnum,pden,N,D,Cnum,Cden,fname in [
        (13,8,16384,10000,40554,10000,"moment138.txt"),
        (3,2,8192,5000,42696,10000,"moment32.txt"),
        (1,1,8192,5000,6312,1000,"moment1.txt"),
        (6,5,32768,20000,5142,1000,"moment65.txt"),
        (3,2,65536,40000,42670,10000,"moment32fine.txt")]:
        path=Path(__file__).with_name(fname)
        if "--make" in sys.argv:
            search()
        else:
            checkp()

