"""Coverage and sample checks for extend.cpp and the earlier hilo.cpp."""
from argparse import ArgumentParser
from pathlib import Path
from check_hilo import full_logs, read_run, sample, words_with_five
from check import word, first

ROOT = Path(__file__).parent
B, L, A = 56, 44, 23
START, MID, STOP = 4096, 22784, 32768


def check_quadratic():
    P = 1 << (L-3)
    step = pow(9, P, 1 << 128)
    C = (step-1) >> L
    assert step == 1+(C << L) and C%2
    count = 0
    for r in (0, 10, 1234567, P//7, P-1):
        z = word(0, 2*(r+1), 128)
        d = C*z
        inv = pow(d,-1,1 << A)
        base = z >> (L-2)
        j0 = ((z >> L)*inv) % (1 << A)
        for j in range(START, STOP):
            x = 205 * pow(3, 2*(r+P*j+1), 1 << 128) % (1 << 128)
            w = base+4*d*j+((C*4*d) << (L-1))*j*(j-1)
            assert w % (1 << 64) == (x >> (L-2)) % (1 << 64)
            assert d*(j+j0) % (1 << A) == (x >> L) % (1 << A)
            good = not (base & 2) or (
                not (j+j0)%2 if base&1 else (j+j0-3*inv)%4 != 0)
            assert good == (first((x >> (L-2))%16) is None)
            count += 1
    print("Direct low-bit, quadratic and boundary checks",count)


def verify(prefix, lower, upper, complete=False):
    parts = []
    for path in sorted(ROOT.glob(prefix+"-*.log")):
        info = read_run(path)
        if not info:
            continue
        cfg, param, s = info
        assert (cfg["bits"],cfg["L"],cfg["A"],cfg["lead"]) == (B,L,A,30)
        assert (param["q"],param["numerator"],param["inverse"],param["step"],param["allowed"]) == (
            1073505192,377903675,44866547,5955401401,127088694)
        assert (cfg["jfirst"],cfg["jlast"],cfg["slow"]) == (lower,upper,0)
        assert cfg["end"] == cfg["begin"]+8192
        assert 0 <= cfg["begin"] < 1 << (A-3)
        assert (s["first_m"]//2-1) >> (L-3) in range(lower,upper)
        assert s["rows"]*(upper-lower) >= s["both"] >= s["medium"] >= s["no128"]
        parts.append((cfg["begin"],s))
    assert len({p for p,_ in parts}) == len(parts)
    if complete or len(parts)==128:
        assert sorted(p for p,_ in parts)==list(range(0,1<<(A-3),8192))
        totals={k:sum(s[k] for _,s in parts) for k in
                ("seeds","rows","both","medium","no128","no192","no512")}
        assert totals["seeds"]==words_with_five(A)
        assert totals["rows"]==words_with_five(L)
        print(prefix, "all batches",totals)
        p,neg=max((s["max"],-s["first_m"]) for _,s in parts)
        print("retained maximum, first m",p,-neg)
        return True
    else:
        print(prefix, "batches checked",len(parts),"of 128")
        return False


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--complete",action="store_true")
    parser.add_argument("--logs-only",action="store_true")
    parser.add_argument("--through57",action="store_true",help="require both extension ranges")
    args = parser.parse_args()
    if not args.logs_only:
        sample()
        check_quadratic()
    assert START << (L-2) == 1 << 54
    assert MID << (L-2) == 100205091708993536
    assert STOP << (L-2) == 1 << 57
    first_ok=verify("extend",START,MID,args.complete or args.through57)
    last_ok=verify("final57",MID,STOP,args.through57)
    if first_ok:
        full_logs(True)
        print("verified endpoint",(STOP if last_ok else MID) << (L-2))
