# Working notes · PC-90009 · 16 December 2026 UTC

12:50–12:53. Checked the problem and #309, #391, #625, #652,
#1537; compared Damböck's end bound, Nilsson's triangular core and
Tang's paper, especially the end-mode inequality and the small-gap
case. The optimization target here is dimension at fixed q and s.
Checked the context in Monkman–Sirker, Hu–Wang, Wanjura–Nunnenkamp,
and Wu–Zhang–Xu. No general claim of literature priority.

12:51–12:53. Attempt: rotating one diagonal coordinate into a fast
channel leaves an unprotected boundary eigenvalue t. Instead make
the slow compression upper triangular with both diagonals small
and one large upper entry, so its defect has rank one. The large
entry modifies only the upper shift product, not its diagonal.
Controlling a finite fast coordinate requires estimates uniform in
length, not convergence of individual spectra. Split off large
spectral parameters by a rank-one resolvent and rescale space
only on the remaining bounded region.

12:52–12:54. Lower obstruction: bounded onsite sequences would have
a singular finite limit at forward saturation. Unbounded two-mode
sequences reduce after two unitaries to a scalar Laurent symbol.
Replace this compactness argument by an explicit finite-length
determinant estimate from Tang's half-line inequality and a
quantitative scalar-root exclusion via Schur complement. In fact
the second smallest onsite singular value has to stay bounded,
even in higher dimension.

12:54–12:55. Derived (1) using the two-cell determinant and (2)
using the annulus from r*/2 to 1. Scalar root check uses the ray
of the *larger* root, including equal moduli and zero. Split the
uniform stability proof at W, working in the physical norm first.
After elimination the nonzero correction multiplies the enlarged
backward shift; keeping 1/delta in the bound is essential. Checked
D<=1, p not zero, SS* last diagonal zero, simple positive root,
both cap endpoints and the order L first, t second.

12:55–12:56. Direct cell-major finite matrices, exact rational Routh
array and inverse Gram tests, independent weighted compositions.
Both wrong orientation and a single diagonal rotation fail the
stability test. Boundary sweeps and deliberate perturbations in
bounds.py, and a 768-bit interval check against decimal arithmetic.
No reliance on Nilsson's auxiliary script (request rate limited);
the linked manuscript was read. This is a new proof and code,
not a reproduction claim about the other submissions.

12:56–12:57. Chose t=10^-30 by a high precision root comparison.
Eliminated the transcendental and square-root comparison for this
example using an intermediate rational radius and the monotonicity
test. witness.py checks both margins exactly without dependencies.
Read back the rendered four pages and compared #309, #391, #625,
#652 and #1537 again. The new claims concern the dimension, not
priority for the sharp exponent or the original counterexample.
