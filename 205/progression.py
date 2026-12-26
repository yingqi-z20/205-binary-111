"""Exclude m whose binary 1 positions form an arithmetic progression."""
K = 128
Q = 1 << K

def first(v, q):
    modulus = 1 << (v+K)
    x = (205 * pow(3, (q % Q) << v, modulus) % modulus) >> v
    hit = x & (x >> 1) & (x >> 2)
    if not hit:
        raise ValueError((v,q))
    return (hit & -hit).bit_length() - 1

p1, p2, p3 = [], [], []
for v in range(1, K+1):
    a = first(v, 1)
    p1.append(a)
    for d in range(1, a+1):
        b = first(v, pow(1-(1 << d), -1, Q))
        p2.append(b)
        for r in range(2, b//d+1):
            q = ((1 << (d*r))-1) // ((1 << d)-1)
            p3.append(first(v,q))
for stage in [p1, p2, p3]:
    print(len(stage), max(stage))
