"""Integer certificate for the 3/2 Fourier moment. Run without -O."""
from fourier import Pol, idx, pcoef, leading_minors, positive

# D and V are both scaled by 10^7.  w is scaled by 10^8.
matrix = [
    [10000000, -1087095, -245961, -1087095, 6163830, -638127, -245961, -638127, 3798305],
    [98997, -488288, -553046, -83159, 70148, 33386, 12679, -58251, 44336],
    [30052, 14021, -41357, -91856, 20787, 20065, -21325, -28718, 12104],
    [16174, -42521, -54987, 23003, 5928, 4378, 12385, -2015, 3808],
    [9875, 23974, 11748, -46424, 4323, -1111, -23718, 1578, 2684],
    [21712, -46424, -23812, -2194, 9813, 1609, -462, -614, 6008],
    [148, -945, -1128, -626, -1, 185, 69, -214, 12],
    [2273, -6, -358, -365, 1168, 156, -62, -165, 736],
    [-680, -127, -199, 34, -433, 61, -15, 38, -265],
    [740, -32, 18, -170, 449, -44, -64, -44, 277],
    [52, -124, -89, 1, 25, 4, 4, -4, 16],
]
scalar = [10000000, 601214, 168137, 64785, 32745, 61398, 1003, 6897, -1820, 1969, 41]


def check():
    n = len(scalar)-1
    def entry(i, j):
        return Pol({k: matrix[abs(k)][3*i+j if k>=0 else 3*j+i]
                    for k in range(-n,n+1)})
    D = [[entry(i,j) for j in idx] for i in idx]
    V = Pol({k: scalar[abs(k)] for k in range(-n,n+1)})
    unit = 10**8
    p = Pol({s*(2*j+1): 47*a for j,a in enumerate(pcoef) for s in (-1,1)})
    assert sum(map(abs,p.values())) < unit and p.negate_arg()==(-1)*p
    one, z, zero = Pol({0:1}), Pol({1:1}), Pol()
    A = [[one,z,zero],[one,zero,z],[one,zero,zero]]
    print('D and V')
    leading_minors(D)
    positive(V)
    print('quadratic form bound')
    def diff(i, j):
        b = (unit+(-1)*p)*sum(A[k][i].conj()*D[k][l]*A[l][j]
                                for k in idx for l in idx)
        return (2*16492*(unit**2+(-1)*p*p)*D[i][j].square_arg()
                -10000*unit*(b+b.negate_arg()))
    leading_minors([[diff(i,j) for j in idx] for i in idx])
    print('cubic weight bound')
    w = unit+p
    b = w*w*w*V
    positive(2*10892*unit**3*V.square_arg()-10000*(b+b.negate_arg()))
    # 1/2 log_2(1.6492)+1/6 log_2(1.0892) < 763/2000.
    assert (16492**3*10892)**1000 < (1<<2289)*10000**4000
    print('OK')


if __name__ == '__main__':
    check()
