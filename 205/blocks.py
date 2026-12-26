"""All m=2^v(2^a-1)(1+2^d+...+2^((r-1)d)), with d>a and r>=1."""
K=128
Q=1<<K

def p(v, q):
    mod = 1 << (K+v)
    z = (205*pow(3, (q % Q) << v, mod) % mod) >> v
    t = z & (z >> 1) & (z >> 2)
    if not t:
        raise ArithmeticError((v,q))
    return (t & -t).bit_length()-1

one, two, three, four = [], [], [], []
for v in range(1,K+1):
    x = p(v,-1)
    one.append(x)
    for a in range(1,x+1):
        A = (1<<a)-1
        y = p(v,A)
        two.append(y)
        for d in range(a+1,y+1):
            z = p(v,A*pow(1-(1<<d),-1,Q))
            three.append(z)
            for r in range(2,z//d+1):
                q = A * ((1<<(d*r))-1)//((1<<d)-1)
                four.append(p(v,q))
for entries in [one,two,three,four]:
    print(len(entries),max(entries))
