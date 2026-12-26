"""Optional numerical search for a norm. The verifier needs only the text output."""
from pathlib import Path
import numpy as np

N = 1024
SCALE = 10**6

def adj(a):
    return a.conj().swapaxes(-2, -1)

def search():
    y = (np.arange(2*N).reshape(2, N)+0.5)/(2*N)
    M = np.zeros((2,N,3,3), complex)
    M[:,:,:,0] = 1
    M[:,:,0,1] = M[:,:,1,2] = np.exp(2j*np.pi*y)
    child = (N*y).astype(int)
    p = np.ones((2,N,1,1))/2
    Q = np.tile(np.eye(3,dtype=complex), (N,1,1))
    R = Q.copy()
    # Alternate a positive transfer operator, its adjoint, and a damped
    # update of the Cauchy--Schwarz weights. Convergence is not assumed.
    for step in range(600):
        A = adj(M) @ Q[child] @ M
        Q = (A/p).sum(axis=0)
        R = (M @ R @ adj(M)/p).reshape(N,2,3,3).sum(axis=1)
        Q /= Q[:,0,0].real.mean()
        R /= R[:,0,0].real.mean()
        if step%10 == 9:
            W = np.sqrt(np.maximum(0, (A*R.conj()).real.sum(axis=(2,3))))
            p = 0.7*p + 0.3*(W/W.sum(axis=0))[:,:,None,None]
    return p[0,:,0,0], Q

if __name__ == '__main__':
    p, Q = search()
    out = Path(__file__).with_name("hermitian.txt")
    with out.open("w",encoding="ascii") as f:
        for t, mat in zip(p,Q):
            row = [t]+list(np.diag(mat).real)
            for i,j in ((0,1),(0,2),(1,2)):
                row += [mat[i,j].real,mat[i,j].imag]
            print(*(round(SCALE*x) for x in row),file=f)
    print(out)

