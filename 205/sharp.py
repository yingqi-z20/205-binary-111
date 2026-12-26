"""Two integer moment certificates used in seven.md.  Run without -O."""
from pathlib import Path
from norm import Pol, grid_proof, mm, idx, S


def check(name, k, d, r, q):
    # The rational numbers R, Q have common denominator 100000.
    den = 100000
    data = [list(map(int,x.split())) for x in
            Path(__file__).with_name(name).read_text().splitlines()]
    p, coeff = data[0], data[1:]
    assert len(p) == k
    P = Pol({s*(2*j+1):v for j,v in enumerate(p) for s in (-1,1)})
    assert P.negate_arg() == (-1)*P
    print(name, "R", r, "Q", q, "denominator", den, flush=True)
    w = S + P
    grid_proof("w", [[w]])
    if q != den:
        scalar, coeff = coeff[0], coeff[1:]
        assert len(scalar) == d+1
        V = Pol({j:scalar[abs(j)] for j in range(-d,d+1)})
        grid_proof("V", [[V]])
        b = w*w*V
        grid_proof("scalar difference",
                   [[2*q*S*S*V.square_arg() - den*(b+b.negate_arg())]])
        # log_2(R^2 Q) < 4*0.3619 = 3619/2500.
        assert (r*r*q)**2500 < (1<<3619)*den**7500
    else:
        # w(y)+w(-y)=2S.  log_2 R < 2*0.32875 = 263/400.
        assert r**400 < (1<<263)*den**400
    assert len(coeff) == d+1 and all(len(row)==9 for row in coeff)
    def entry(i,j):
        return Pol({h:coeff[abs(h)][3*i+j if h>=0 else 3*j+i]
                    for h in range(-d,d+1)})
    D = [[entry(i,j) for j in idx] for i in idx]
    grid_proof("D", D)
    z, one, zero = Pol({1:1}), Pol({0:1}), Pol()
    A = [[one,z,zero],[one,zero,z],[one,zero,zero]]
    adj = [[A[j][i].conj() for j in idx] for i in idx]
    M = mm(adj,mm(D,A))
    common = 2*r*(S*S+(-1)*P*P)
    def diff(i,j):
        b = (S+(-1)*P)*M[i][j]
        return common*D[i][j].square_arg() - den*S*(b+b.negate_arg())
    E = [[None]*3 for _ in idx]
    for i in idx:
        for j in range(i,3):
            E[i][j] = diff(i,j)
            E[j][i] = E[i][j].conj()
    grid_proof("matrix difference",E)


if __name__ == "__main__":
    check("norm1plus.txt", 384, 1344, 157730, 100000)
    check("norm43.txt", 192, 640, 160576, 105777)
    # Restricted moment from tree.md.
    assert (1587*19)**2500 < (1<<1481)*(1000*20)**2500
    # 19 alpha / 2 - (6 + 9g/2 + 2 kappa + zeta/2) > 0.00055.
    assert 19*87914 - (1200000 + 9*32875 + 4*36190 + 29620) > 110
    print("OK")
