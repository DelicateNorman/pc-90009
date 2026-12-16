"""Entirely rational comparison: one fixed three-mode choice vs every two-mode one."""
from fractions import Fraction as F

q, s, beta = F(1,2), F(1,4), F(1,2)
t, M = F(1,10**30), 10**304
z = F("0.61803398874989484820458683434")
# Bracket the golden ratio inverse without computing a square root.
assert F(".618")**2+F(".618") < 1 < F(".620")**2+F(".620")
assert F(".31") < z
u = F(".309")  # strict lower bound on r*/2
K = 3600
assert 1/u+16/(q*u**4) < K
eta = F(1,10**27)
assert eta < min(q*u*u/16, q*s**8/(3*(K+1)**6))
p = q+eta
slack2 = q-(1-z)*(p+(1-p)/z)
assert slack2 > 0
# Physical construction. Bound M by coarse integer powers independently.
x = 2*t
W = 3+6/x**2
assert W < 151*10**58 and M*x**2 > 2*s
m2 = t*t/4
delta = m2/(16+4*W)
assert delta > F(4,10**122)
assert m2 > 4*F(2,10**183)*(10+3*W+1/delta)
assert (M-W)*F(2,10**183) > W**2
a, b = q+2*t, beta-2*t
assert 0 < b < a and 0 < t < min(s,beta/3,F(1,4))
slack3 = t*t+a*b-a*a*z-a*b*z*z
assert slack3 > 0
print("radius separator",z)
print("two-mode radial slack times 10^29 in", int(slack2*10**29), "to", int(slack2*10**29)+1)
print("three-mode polynomial times 10^29 in", int(slack3*10**29), "to", int(slack3*10**29)+1)
print("strict comparison certified with rational arithmetic")
