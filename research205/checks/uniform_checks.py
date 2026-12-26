"""Arithmetic tests of uniform.tex. No search over m or its multiples."""
from arithmetic_checks import check
from dual_checks import margins as old_margins
from fractions import Fraction as F
from random import Random
from collections import defaultdict, Counter


def margins():
    old_margins()
    eta=F(".38000")
    beta=F(".22")
    slope=F(".41")
    for s in [F(".8791464216"), F(".8791464217")]:
        xi=1-s
        for p, rate in [(F(6,5), F(".348")), (F(3,2),eta)]:
            check(1-p*(s-rate)>F(1,4))
            check((p-1)/2*(F("2.5202")-s)-p*rate<-F(".159"))
        check(F(".031")*(F(".5")+(4*s+F("2.5202"))/10-F(6,5)*F(".348")) < F(".02138"))
        check(F("1.5")*s-1>F(".708")*(F(".3293")+xi))
        check(F(".708")*xi/4>F(".02138"))
        check(xi/2+(s/2-xi)*F(".292")>F(".708")*xi)
        check(xi+F(".3293")-s+F(".5")>0)
        check(s-2*F(".3293")>beta)
        check(1-(1+slope)*xi<F(".829597"))
        check(F(4,3)+F(".23")/3>=1+slope)
        check((1+slope)*F(".23")<F(".325"))
        check((s-F(".5"))*F(".365")-s*F(".23")/2>F(".037"))
        check(s*F(".3375")>max(slope*xi,slope/2))
        check((s-F(".5"))*F(".541")-slope/2 > F(".00011"))
        check(xi*(slope-F(".082"))/2>F(".082")*beta)
        check((eta+xi/3-s)/2+(s-beta)/3 < -F(".009"))
        check(F(".00006")/(1+slope)>F(".00004"))
        for w in [0,F(".082")]:
            k=(1+w)/2
            j=k-slope
            check(k-w-2*j>=F(".197"))
            check(F(".121")*j-F(".159")*(k-w-2*j)<-F(".0154"))
            check(xi*j/4 < F(".0154")/2)
            check((eta+xi/3-s)*k+(s-beta)*w/3+slope*(1-s/2)+F(".031")*slope*(F(".348")-eta)<-F(".000062"))
    print("Fixed-prefix thresholds and endpoint inequalities verified with rational arithmetic.")


def centered(x,n):
    return (x+n//2)%n-n//2


def projected_pairs():
    rng=Random(738503)
    groups=Counter()
    cases=hits=0
    for r in range(3,10):
        for w in range(1,r//3+1):
            k=r+2
            R,W,Q=1<<r,1<<w,1<<k
            T=R//W
            M=1<<((r-w)//2)
            P=T//M
            for C in [1, -7, rng.randrange(1, Q*R, 2)]:
                seen=set()
                # Use all z at small moduli, and deterministic samples at larger ones.
                zz=range(1,Q,2) if r<=6 else sorted({1, Q-1}|{rng.randrange(1,Q,2) for i in range(12)})
                for z in zz:
                    U=C*pow(z,-1,Q*R)%(Q*R)
                    V=-C*pow(z*z,-1,2*R)%(2*R)
                    D=Q//2
                    th=U%D
                    f=[(U*v+D*V*v*v)%(Q*R) for v in range(R)]
                    low=defaultdict(list)
                    residue={}
                    for v in range(R):
                        x,y,u=v%M,v%T//M,v//T
                        for t in range(v):
                            cases+=1
                            num=centered(f[v]-f[t],Q*T)
                            if abs(num)>Q//2: continue
                            hits+=1
                            dt=v-t
                            E=dt&-dt
                            l=dt//E
                            if E>=T:
                                groups['top']+=1
                                check(abs(centered(U*(dt//T),D))*T<=D)
                                continue
                            check(abs(centered(U*l,D))*E<=D)
                            check(num%E==0 and (num//E)%2)
                            aa=num//E
                            vv=z+D*(v+t)
                            check(abs(aa)*2*E<=Q and (aa*vv-C*l)%(Q*T//E)==0)
                            code=(E,aa,l,vv)
                            check(code not in seen)
                            seen.add(code)
                            # Verify the uniqueness of v mod T/E given the difference.
                            m=T//E
                            if (dt,aa) in residue:
                                check(residue[dt,aa]==v%m)
                            residue[dt,aa]=v%m
                            if E>=M:
                                groups['large']+=1
                                continue
                            groups['small']+=1
                            xx,yy,uu=t%M,t%T//M,t//T
                            check((x-xx)%E==0)
                            base=(x-xx)//E
                            i=(l-base)//(M//E)
                            check(E*l==x-xx+i*M)
                            # Rotation after the lowest digits and the top segment are fixed.
                            rot=centered((D*V*(x+xx)+U)*base + U*(M//E)*i, D*(M//E))
                            check(abs(rot)*E<=D)
                            low[E,x,xx,u,uu].append((i,v))
                            check(abs(l-(M//E)*(y-yy+P*(u-uu)))<M//E)
                            check(0<=vv-D*M*(y+yy+P*(u+uu))<2*Q*M)
                    for (E,x,xx,u,uu),sub in low.items():
                        ii=Counter(i for i,v in sub)
                        check(max(ii)-min(ii)<4*M)
                        check(max(ii.values())<=3*E)
    check(all(groups[k]>0 for k in ['top','large','small']))
    print(f"Checked {cases} pairs. Collision counts by case: {dict(groups)} ({hits} total).")


def periods():
    count=0
    for w in range(2,8):
        for J in range(1,8):
            modulus=1<<(w+J)
            for g in range(1+(1<<w),min(3000,modulus*2),1<<(w+1)):
                vals=[(15*pow(g,i,modulus)%modulus)>>w for i in range(1<<J)]
                check(sorted(vals)==list(range(1<<J)))
                check(pow(g,1<<J,modulus)==1)
                count+=1
    print(f"Verified digit-window periods for {count} small unit progressions.")


if __name__=="__main__":
    margins()
    periods()
    projected_pairs()


