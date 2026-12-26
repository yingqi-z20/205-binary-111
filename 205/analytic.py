"""Small exact checks for the analytic changes of variable."""
from fractions import Fraction as Fr
from itertools import product

if not __debug__:
    raise RuntimeError("run without -O")

def nu(a):
    assert a
    return (a&-a).bit_length()-1

def check_transformation(bits,l,a,b,c):
    q=1<<bits
    def f(t):
        return (5+a*t+(b*t*t<<(l-1))+(c*t**3<<(l+1)))%q
    def slope(t):
        return a+(b*t<<l)+(3*c*t*t<<(l+1))
    inv=[-1]*q
    for z in range(q):
        y=f(z)
        assert inv[y]<0
        inv[y]=z
    g=[pow(slope(z),-1,1<<(bits+l)) for z in inv]
    for y in range(q):
        for h in [1,3,1<<(bits-1), *(1<<i for i in range(1,bits))]:
            z=(y+h)%q
            assert nu(g[z]-g[y])==l+nu(h)
            assert (inv[z]-inv[y]-g[y]*h)%(1<<min(2*nu(h)+l-1,bits))==0
    for j in range(l+1,bits+1):
        a0=(j-l+2)//2
        b0=j-l-a0
        assert 1<=a0-b0<=2
        assert 2*a0+l-1>=j
        for h in [1,3,-5]:
            mask=(1<<b0)-1
            pi=[((-h*g[y])>>l)&mask for y in range(1<<a0)]
            assert len(set(pi))==1<<b0
            for y in range(1<<a0):
                assert pi[y]==pi[y&mask]
                for i in range(b0):
                    assert nu(pi[y]-pi[y^(1<<i)])==i

def constants():
    theta=Fr(231,1000)
    lo,hi=Fr(87914,100000),Fr(87915,100000)
    assert lo-(1+Fr(2962,10000))/2>theta
    assert 1-(1-hi)/(1-theta)<Fr(8429,10000)
    assert hi*23/24<Fr(8429,10000)
    for i in range(1,40):
        for e in range(41):
            alpha=hi
            tau=1-(1-alpha)/(1-theta)
            sigma=alpha-tau
            assert sigma==(1-alpha)*theta/(1-theta)
            x=Fr(e,40)
            assert min(alpha*(1-x),tau*(1-x)+sigma*i*x)<=max(tau,alpha*i/(i+1))

if __name__=='__main__':
    constants()
    n=0
    for l,a,b,c in product(range(2,7),[1,3,-5],[1,-3],[0,1,-2]):
        check_transformation(9,l,a,b,c)
        n+=1
    print(f"Checked constants and {n} integral series on all 512 residues.")
