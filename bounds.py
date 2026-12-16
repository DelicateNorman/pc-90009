"""Independent enclosures for (2), exact certificate margins, negative controls."""
from fractions import Fraction as F
from itertools import product
from flint import arb, ctx


def lower(q0,s0):
    q,s = arb(str(q0)), arb(str(s0))
    r = 2/(1+(1+4*q/(1-q)).sqrt())
    u = r/2
    K = 1/u+16/(q*u**4)
    eps = q*u*u/16
    assert (q-eps)*u**2/4 > eps and 2*eps/(q+eps)<u**2/4
    eta = q*(s**4/(K+1)**3)**2/3
    assert 0 < eta < eps
    p = q+eta
    # Positive root via quadratic formula; independently compare using
    # the defining monotone equation at both proposed endpoints.
    k = q+1-2*p
    R = ((k*k+4*p*(1-p)).sqrt()-k)/(2*p)
    assert u < R < r
    sep = (r/R).log()
    def residual(h):
        z = r*(-h).exp()
        return (1-z)*(p+(1-p)/z)-q
    if q0 == F(1,2) and s0 == F(1,4):
        lo,hi = arb("2.85e-28"),arb("2.86e-28")
        assert lo < sep < hi and residual(lo)<0<residual(hi)
        print("separation term", sep.str(22))
    return sep


def margins(q,s,beta,t,damage=None):
    if not (0 < q <= F(1,2) and 0 < s < 1-q and F(1,2) <= beta <= 1-q
            and 0 < t < min(s,beta/3,F(1,4))):
        return False
    b = beta-2*t
    a,c = 1-b,min(1-b,b)
    D = b-c+q+2*t
    x = t/(2*s)
    W = 3*(1+2/x**2)
    m = t-x*s
    delta = m**2/(4*(4+W))
    e = m**2/(4*(10+3*W+1/delta))
    M = W+W**2/e
    if damage == "no scaling":
        delta = F(1)
    if damage == "small M":
        M = W
    if damage == "lost gap":
        D -= 3*t
    if damage == "no rotation":
        x = F(1)
    if not (0 < x < 1 and t-x*s > 0 and M*x*x >= 2*s and M>=1):
        return False
    if not (b>0 and a+b==1 and 0<c<=a and b<=beta and
            min(a,D-abs(c-b))-t >= q and t+D+a+b<3):
        return False
    if not (0 < t*t+a*b < a*(D+c) and t*t+a*b+a*D-a*c>0):
        return False
    if not (M>W and e*(M-x*x*W) >= W*W):
        return False
    # Bound all perturbations at once, with the exact compression entry.
    loss = a*delta*(abs(D)+(1-x*x)*W+c*delta)
    loss += e*(2*(t+x*W)+(a+c)*delta+abs(D)+(1-x*x)*W+b/delta+2*e)
    return 0<e<m and loss < m*m


if __name__ == "__main__":
    ctx.prec = 768
    num = 0
    for q,frac in product([F(1,10**8),F(1,100),F(1,4),F(49999,100000),F(1,2)],
                          [F(1,10**9),F(1,3),F(1,2),1-F(1,10**9)]):
        s = (1-q)*frac
        assert lower(q,s)>0
        for beta in sorted({F(1,2), (F(1,2)+1-q)/2, 1-q}):
            for f in [F(1,10**7),F(1,3),1-F(1,10**8)]:
                t = min(s,beta/3,F(1,4))*f
                assert margins(q,s,beta,t)
                for failure in ["no scaling","small M","lost gap","no rotation"]:
                    assert not margins(q,s,beta,t,failure)
                num += 1
    print("20 Arb checks (768 bits),",num,"exact margins,",4*num,"rejected mutations")
    q,s,b = F(1,2),F(1,4),F(1,2)
    for args in [(q,s,b,0),(q,0,b,F(1,8)),(q,1-q,b,F(1,8)),
                 (q,s,b,b/3),(q,s,b+F(1,1000),F(1,8))]:
        assert not margins(*args)
    print("5 excluded parameter boundaries rejected")
