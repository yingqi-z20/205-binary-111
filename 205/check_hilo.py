"""Independent small test and record checks for hilo.cpp. Python 3.9+."""
from decimal import Decimal, localcontext
from pathlib import Path
from math import gcd
from argparse import ArgumentParser
import re
from check import word, first

if not __debug__:
    raise RuntimeError("Please run without -O")


def allowed(x):
    return not x & (x >> 1) & (x >> 2)


def words_with_five(k):
    z = (0,1,0)
    for _ in range(3,k):
        z = (sum(z),z[0],z[1])
    return sum(z)


def recompute_constants(B,L,h,q,a,recip,step):
    with localcontext() as ctx:
        ctx.prec = 110
        b = Decimal(9).ln()/Decimal(2).ln()
        g = Decimal(1845).ln()/Decimal(2).ln()
        slope = b*(1 << (L-3)) % 1
        J = 1 << (B-L+3)
        assert 3*(1<<h)//4 <= q < 1 << h and gcd(q,a)==1 and (recip*a)%q==1
        assert abs(q*slope-a)*J < Decimal('0.126')
        delta = ((Decimal(2).ln()/q).exp()-1)*(1<<63)
        assert 0 <= delta-step < 2
        return int(b*(1<<128))%(1<<128),int(g*(1<<128))%(1<<128)


def sample():
    # Parameters for ./hilo 20 16 11 18 1
    B,L,A,h = 20,16,11,18
    q,a,inv,step = 261559,6699,239616,24442526518803
    beta,gamma = recompute_constants(B,L,h,q,a,inv,step)
    accept = bytearray(q)
    v = 1<<63
    for z in range(q):
        t = v >> (63-h)
        accept[z] = any('111' not in bin(i) for i in range(t-2,t+5))
        v = v*((1<<63)+step) >> 63
    assert sum(accept)==84606
    P = 1<<(L-3)
    # Direct sweep in increasing exponent order. Maintain a rigorous
    # 160-bit pair of lower and upper bounds on the unscaled mantissa.
    x = 205
    lo = hi = 205
    mod = 1<<512
    join = medium = survive128 = survive192 = 0
    join_ext = medium_ext = 0
    maximum = -1
    for i in range(1<<B):
        x = x*9 % mod
        lo *= 9
        hi *= 9
        if hi.bit_length() > 160:
            d = hi.bit_length()-160
            lo >>= d
            hi = (hi+(1<<d)-1)>>d
        r,j = i%P,i//P
        phase = ((gamma+r*beta) >> 64) % (1<<64)
        b = (q*phase+(1<<63))>>64
        z = (b+j*a)%q
        if not accept[z]:
            # A leading rejection must be visible in the actual mantissa.
            # No logarithms, approximate rotation or modular powers here.
            d = max(0,hi.bit_length()-h-1)
            assert all('111' in bin(y) for y in range(lo>>d,(hi>>d)+1)), i
            continue
        if not allowed(x%(1<<L)) or not allowed((x>>L)%(1<<A)):
            continue
        join += 1
        join_ext += allowed(x%(1<<(L+A)))
        medium_ext += allowed(x%(1<<min(L+62,3*L)))
        if not allowed(x%(1<<(2*L))):
            continue
        medium += 1
        if not allowed(x%(1<<128)):
            continue
        survive128 += 1
        survive192 += allowed(x%(1<<192))
        p = first(x)
        assert p is not None
        if p>maximum:
            maximum,example = p,2*(i+1)
    counts = (words_with_five(A),words_with_five(L),join,medium,
              survive128,survive192,maximum,example)
    assert counts == (125,2632,49356,28644,6,0,136,1610976)
    assert (join_ext,medium_ext)==(43475,7473)
    print("All 2^20 leading decisions and totals OK",counts)
    print("Boundary and quadratic checks in extend.cpp",join_ext,medium_ext)


def check_rows(cfg, stat):
    # For a fixed a the higher L-A bits run once through all choices.
    # Count extensions by the number of initial ones in the A-bit suffix.
    A, L = cfg['A'], cfg['L']
    choices = (1, 1, 1)
    for _ in range(L-A):
        x, y, z = choices
        choices = x+y, x+z, x
    y = 1845*pow(9,cfg['begin'],1 << A) % (1 << A)
    seeds = rows = 0
    for a in range(cfg['begin'],cfg['end']):
        if allowed(y):
            seeds += 1
            u = y >> (A-2)
            rows += choices[int(u>=2)+int(u==3)]
        y = y*9 % (1 << A)
    assert (seeds,rows)==(stat['seeds'],stat['rows'])


def read_run(path):
    rows = [s for s in path.read_text().splitlines() if
            s.startswith(('bits=', 'q=', 'seeds='))]
    if len(rows)<3:
        print(path.name, "incomplete")
        return None
    extract = lambda row: {k:int(v) for k,v in re.findall(r'(\w+)=(-?\d+)',row)}
    cfg,p,stat = map(extract,rows)
    B,L,A,h,q = cfg['bits'],cfg['L'],cfg['A'],cfg['lead'],p['q']
    assert cfg['J'] == 1<<(B-L+3)
    assert 3 < A < L and 0<=cfg['begin']<cfg['end']<=1<<(A-3)
    check_rows(cfg,stat)
    beta,gamma = recompute_constants(B,L,h,q,p['numerator'],p['inverse'],p['step'])
    assert stat['no512']==0 and stat['no128']>=stat['no192']>0
    m = stat['first_m']
    assert 0<m<=1<<(B+1) and m%2==0
    assert cfg['begin'] <= ((m//2-1)%(1<<(A-3))) < cfg['end']
    assert first(word(0,m,512))==stat['max']
    # Check the actual mantissa-cell constraint near the extremal example.
    i = m//2-1
    j,r = divmod(i,1<<(L-3))
    phase = ((gamma+r*beta)>>64)%(1<<64)
    b = (q*phase+(1<<63))>>64
    z = (b+j*p["numerator"])%q
    with localcontext() as ctx:
        ctx.prec = 80
        t = int((Decimal(2).ln()*z/q).exp()*(1<<h))
    # The table's downward rounding changes this by at most 2.
    assert any(allowed(k) for k in range(t-4,t+5))
    print(path.name, "parameters, initial counts and recorded example OK")
    return cfg,p,stat


def full_logs(complete):
    records = []
    for path in Path(__file__).parent.glob('hilo-*.log'):
        info = read_run(path)
        if not info:
            continue
        cfg,p,stat = info
        assert (cfg["bits"],cfg["L"],cfg["A"],cfg["lead"]) == (53,44,21,30)
        assert (p["q"],p["numerator"],p["inverse"],p["step"],p["allowed"]) == (
            1073727896,377982073,510103049,5954166179,127115168)
        assert cfg["end"] == cfg["begin"]+16384
        assert stat["rows"]*cfg["J"] >= stat["both"] >= stat["medium"] >= stat["no128"]
        records.append((cfg["begin"],stat))
    if complete or len(records)==16:
        assert sorted(b for b,_ in records) == list(range(0,1<<18,16384))
        totals = {k:sum(s[k] for _,s in records) for k in
                  ("seeds","rows","both","medium","no128","no192","no512")}
        assert totals["seeds"] == words_with_five(21)
        assert totals["rows"] == words_with_five(44)
        print("all batches",totals)
        p,neg = max((s["max"],-s["first_m"]) for _,s in records)
        print("retained maximum, first m",p,-neg)
    else:
        print("full-size batches checked",len(records),"of 16")


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--complete",action="store_true")
    args = parser.parse_args()
    sample()
    full_logs(args.complete)
