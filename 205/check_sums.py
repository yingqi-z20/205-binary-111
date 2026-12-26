"""Small independent walks with exact fractions and modular exponentiation."""
from fractions import Fraction
from check import first,word

if not __debug__:
    raise RuntimeError("Run Python without -O")


def trial(v, x):
    best = -1
    K = 512
    t = x.numerator*pow(x.denominator,-1,1<<K) % (1<<K)
    # Use at least 128 bits at the group threshold.
    while True:
        p = first(word(v,t % (1<<128),128))
        if p is None:
            p = first(word(v,t,K))
        assert p is not None
        best = max(best,p)
        if v<125 or p<=v:
            return best
        v += 1


def one_wide(v):
    visits = [0]*4
    mx = [0]*4
    def pos(depth,value):
        p = trial(v,Fraction(value))
        visits[depth] += 1
        mx[depth] = max(mx[depth],p)
        return p
    for sign in (1,-1):
        for a in range(1,1+pos(0,-sign)):
            w = sign*((1<<a)-1)
            for d in range(a+1,1+pos(1,w)):
                q = Fraction(w,1-(1<<d))
                for r in range(2,1+pos(2,q)//d):
                    pos(3,w*sum(1<<(d*j) for j in range(r)))
    return visits,mx


def two_narrow(v):
    visits = [0]*6
    mx = [0]*6
    def value(b,d,r):
        if not d:
            return Fraction(1<<b)
        if not r:
            return Fraction(1<<b,1-(1<<d))
        return Fraction(sum(1<<(b+d*j) for j in range(r)))
    def walk(depth,previous,parts):
        p = trial(v,sum(value(*x) for x in parts))
        visits[depth] += 1
        mx[depth] = max(mx[depth],p)
        for e in range(previous[0],p+1):
            for i in range(2):
                if (e,i)<=previous:
                    continue
                if i==len(parts):
                    if e:
                        walk(depth+1,(e,i),parts+[(e,0,0)])
                    continue
                b,d,r = parts[i]
                if not d and e>b:
                    action = (b,e-b,0)
                elif d and not r and e>=b+2*d and (e-b)%d==0:
                    action = (b,d,(e-b)//d)
                else:
                    continue
                walk(depth+1,(e,i),parts[:i]+[action]+parts[i+1:])
    walk(0,(0,0),[(0,0,0)])
    return visits,mx


if __name__ == '__main__':
    grouped = one_wide(125)
    pair = two_narrow(1)
    assert grouped == ([2,25,336,106],[23,69,156,177])
    assert pair == ([1,14,288,3777,16898,26516],[7,45,104,143,164,188])
    print('one wide signed v>=125',grouped)
    print('two narrow positive v=1',pair)
