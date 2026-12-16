"""Finite physical matrices over Q. No eigenvalue sampling/rounding."""
from sympy import Rational as R, Matrix, eye, zeros, diag, kronecker_product as kron
from math import ceil, gcd
from functools import reduce


def params(q, s, beta, n):
    x, y = R(2*n, 1+n*n), R(n*n-1, 1+n*n)
    t = 2*s*x
    assert 0 < q <= R(1, 2) and 0 < s < 1-q
    assert R(1, 2) <= beta <= 1-q and 0 < t < min(s, beta/3, R(1, 4))
    b = beta-2*t
    a = 1-b
    c = min(a, b)
    D = b-c+q+2*t
    W, m = 3*(1+2/x**2), t/2
    delta = m**2/(4*(4+W))
    e = m**2/(4*(10+3*W+1/delta))
    M = ceil(max(1, 2*s/x**2, W+W*W/e))
    Q = Matrix([[x,y*y,-x*y],[0,x,y],[y,-x*y,x*x]])
    assert Q.T*Q == eye(3)
    return a, b, c, D, t, M, Q


def stable(Y, s):
    # All roots of det(z I + iH - s I) strictly in left half-plane?
    # Fraction-free Routh array, positive row scalings only.
    poly = (s*eye(Y.rows)-Y).charpoly()
    cs = list(map(int, poly.clear_denoms()[1].all_coeffs()))
    assert cs[0] > 0
    u, v = cs[::2], cs[1::2]
    if v[0] <= 0:
        return False
    for _ in range(Y.rows-1):
        row = [v[0]*a-u[0]*b for a,b in zip(u[1:], v[1:]+[0])]
        if row[0] <= 0:
            return False
        g = reduce(gcd, row)
        u, v = v, [k//g for k in row]
    return True


def run(spec, L):
    a,b,c,D,t,M,Q = params(*spec)
    S = eye(L).extract(range(1,L),range(L)).col_join(zeros(1,L))
    assert S[0,1] == 1 and S[L-1,0] == 0
    # Cell-major assembly from physical hoppings, with Y=iH.
    def build(rot):
        ap = rot * Matrix([[0,c,0],[a,0,0],[0,0,0]])
        bm = rot * Matrix([[0,-b,0],[0,0,0],[0,0,0]])
        C = rot * Matrix([[t,D,0],[0,t,0],[0,0,M]])
        return kron(S,ap)+kron(eye(L),C)+kron(S.T,bm)
    Y = build(Q.T)
    assert stable(Y,spec[1])
    # Compare both physical transfers by exact Gram matrices.
    inv = Y.inv()
    core = kron(eye(L), Matrix([[t,D],[0,t]])) + kron(S, Matrix([[0,c],[a,0]]))
    core += kron(S.T, Matrix([[0,-b],[0,0]]))
    cinv = core.inv()
    assert inv[0:3,-3:]*inv[0:3,-3:].T == diag(cinv[:2,-2:]*cinv[:2,-2:].T,0)
    assert inv[-3:,0:3]*inv[-3:,0:3].T == diag(cinv[-2:,:2]*cinv[-2:,:2].T,0)
    # Independent closed form by a weighted composition count
    from math import comb
    j, d = L-1, t*t+a*b
    p = sum(comb(j-k,k)*(a*D)**(j-2*k)*(a*c)**k/d**(j-k+1)
            for k in range(j//2+1))
    assert cinv[0,-2] == d*p/t
    # Failure controls: leave one slow channel unprotected or swap the rotation.
    x,y = Q[0,0],Q[1,2]
    one = Matrix([[x,0,-y],[0,1,0],[y,0,x]])
    assert not stable(build(one),spec[1])
    return M, stable(build(Q),spec[1])


if __name__ == "__main__":
    specs = [(R(1,2),R(1,4),R(1,2),10),
             (R(1,4),R(1,10),R(3,4),8),
             (R(1,5),R(7,10),R(3,5),40)]
    lengths = (2,3,4,7)
    for spec in specs:
        results = [run(spec,L) for L in lengths]
        print("q s beta n", spec, "M",results[0][0],"lengths",lengths)
        print("  physical stability, both end Grams, coefficient: exact pass")
        print("  single diagonal rotation rejected at all lengths tested")
        print("  transposed variant stable?",[v for _,v in results])
