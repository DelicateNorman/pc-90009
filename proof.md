# Three modes are necessary and sufficient at small gap

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
16 December 2026 / [Physics Commons PC-90009](https://github.com/OpenRSI-Foundation/physics-commons/issues/298)

How many internal modes does it take to approach the sharp
directional amplification exponent? For $0<q\le 1/2$ and **every**
fixed $0<s<1-q$ we prove
$$
 a_1(q,s)\ \ge\ a_2(q,s)\ >\ a_3(q,s)
 =\inf_d a_d(q,s)=
 \log\frac{1+\sqrt{1+4q/(1-q)}}{2}.
$$
The strict separation is between **infima**, even allowing arbitrarily
large onsite entries. We give a positive, generally very small, explicit
lower bound on the separation. No single chain family with fixed
matrices attains the right hand side.

[Nilsson #625](https://github.com/OpenRSI-Foundation/physics-commons/issues/625)
already proved the value using four modes. Our new construction uses
just **one** extra onsite mode for his two-mode core. It also reduces
four to three for his backward caps $1/2\le\beta\le 1-q$.
The necessity proof here concerns the unrestricted optimum.
[Titov #309](https://github.com/OpenRSI-Foundation/physics-commons/issues/309)
showed that two modes already beat one. We use the half-line estimates
of [Damböck #391](https://github.com/OpenRSI-Foundation/physics-commons/issues/391)
and [Tang #652](https://github.com/OpenRSI-Foundation/physics-commons/issues/652);
the latter also gives nonattainment. We do not need the computer-assisted
part of #652.

## 1. A quantitative cost of bounded onsite terms

Use [Liu's conventions](https://github.com/OpenRSI-Foundation/physics-commons/issues/298):
$J=1$, $H(z)=Az+C+B/z$, $a=\|A\|$, $b=\|B\|$, $a+b\le1$.
The upper shift has symbol $z$. The circle gap is at least $q$,
winding is one and $\operatorname{Im}\lambda(H_L)\le-s$ for all
open lengths $L\ge2$. Write $\alpha$ for the liminf log gain per cell
with the larger of the two opposite-end inverse block norms.

Here are the details of the half-line input, following
[Tang, Section 2](https://github.com/abnormalphty/physics-commons-pc-90009/blob/0f3af95aad7139d337a8d4f56238062edca9813c/paper/main.tex).
There is a square-summable half-line zero mode $\psi$ with
$\|\psi_1\|=1$. Indeed $\det P$ for $P(z)=zH(z)$ has $d+1$ roots
inside the disk by winding. For the upper unilateral shift $S$,
each such root $\lambda$, counted with multiplicity, contributes
a kernel dimension to $P(S)$. Take a constant invertible change of
columns putting a null vector at $\lambda$ first, then factor
$z-\lambda$ out of this column on the right. The corresponding
diagonal operator is onto with a one-dimensional kernel since
$S-\lambda I=S(I-\lambda S^*)$. Iterate and impose that the first
cell of a resulting kernel vector vanish ($d$ scalar constraints).
Dropping this cell gives the required recurrence with open left
boundary. Discard further initial zeros and normalize.

Let $r_H$ be the largest internal root modulus of $\det P$.
The adjugate identity gives the scalar recurrence $\det P(S)$ on
each component (i.e. apply the scalar polynomial $\det P$ to $S$).
Summability removes growing solutions, so $\psi_j=O_\rho(\rho^j)$
for $r_H<\rho<1$. Roots at zero give only finite prefixes.
Truncating to $L$ leaves just $-A\psi_{L+1}$ at the last cell:
the residual cannot vanish by invertibility. Thus $r_H>0$ and
the first-from-last inverse norm is at least $1/(a\|\psi_{L+1}\|)$.
Hence $\alpha\ge-\log r_H$.

Extend by zero to the left instead. The only residual is $A\psi_1$
at zero. Parseval and the gap give $q\|\psi\|\le a$. But at $L=2$,
putting $M_0=\|C\|$, we have
$$
 a\|\psi_3\|\ge\sigma_{\min}(H_2)
 \ge\frac{|\det H_2|}{(M_0+1)^{2d-1}}
 \ge\frac{s^{2d}}{(M_0+1)^{2d-1}}=:h_d(M_0).
$$
Here $\|H_2\|\le M_0+1$, and each eigenvalue has modulus at
least $s$ even without normality. Thus
$$
 a\ge q\sqrt{1+h_d(M_0)^2}
 \ge q+q h_d(M_0)^2/3. \tag{1}
$$
We used $a\le1$ and $h_d\le1$. For $0\le p\le1$ define
$R(p)$ by $q=(1-R)(p+(1-p)/R)$, $0<R<1$.
The right side decreases strictly in both variables, so $R(p)$
decreases strictly. In a unit null direction at an inner root of
modulus $r_H$, comparison with the unit circle on the same ray gives
$$
 q\le(1-r_H)(a+b/r_H),\qquad r_H\le R(a)<R(q)=:r_*.
$$
Solving $qr_*^2=(1-q)(1-r_*)$ gives the stated exponent.
In any fixed dimension a sequence approaching this value must
have $a\to q$ and $\|C\|\to\infty$.

## 2. Eliminating all but one mode cannot work

In dimension $d\ge2$, write $m_2$ for the **second smallest**
singular value of $C$. Put
$$
 u=r_*/2,\qquad \epsilon=qu^2/16,\qquad
 K=1/u+16/(qu^4).
$$
We claim that $a\le q+\epsilon$ and $m_2\ge K$ imply $r_H<u$.
Apply constant left and right unitaries to put $C$ in ascending
singular-value order; this preserves the roots, winding and singular
values, and we do **not** use the transformed eigenvalues.
On $u\le|z|\le1$, the hopping part has norm at most $1/u$.
The bottom $(d-1)$-square block $D(z)$ is invertible there,
and has winding zero on the circle by scaling the hopping to zero.
Its scalar Schur complement $f(z)$ differs from the top left
entry $g(z)$ by at most
$$
 |f(z)-g(z)|\le \frac{u^{-2}}{K-1/u}=qu^2/16=\epsilon.
$$
On the circle $|f|\ge q$ by the top left entry of the inverse.
So $g$ has winding one and $|g|\ge q-\epsilon$. In particular
$zg(z)=c(z-z_1)(z-z_2)$ with $0<|c|\le a$ and both roots
inside the unit disk. Put $v=\max |z_j|$. Evaluating on the
ray of a largest root (any ray if $v=0$) yields
$$
 q-\epsilon\le |c|(1-v)(1+v)\le(q+\epsilon)(1-v^2).
$$
Consequently $|c|\ge q-\epsilon$ and $v^2\le2\epsilon/(q+\epsilon)
<u^2/4$. Throughout the annulus,
$|g|\ge(q-\epsilon)u^2/4>\epsilon$. Hence $\det D\cdot f$ cannot
vanish, proving the claim.

For $d=2$, $m_2=\|C\|$. Therefore with
$\eta=\min\{\epsilon,q h_2(K)^2/3\}>0$,
$$
 a_2(q,s)\ge-\log\max\{u,R(q+\eta)\}>-\log r_* . \tag{2}
$$
Indeed if $\|C\|<K$ use (1); otherwise either $a>q+\epsilon$
or the annulus argument applies. Padding by an uncoupled mode
at $-i$ gives $a_1\ge a_2$. More generally, in fixed dimension
any minimizing sequence for the radial bound must keep at least
two onsite singular values bounded, even though the largest diverges.

## 3. The physical three-mode family

We keep [Nilsson's core and notation](https://github.com/WillyNilsson/open-math-agents/tree/0b3c4a6673f3ab64d37325e2b4d854f2299ec1e8/PC90009)
with $1/2\le\beta\le1-q$. Take $\beta=1-q$ for the
unrestricted problem. Choose $0<t<\min(s,\beta/3,1/4)$ and put
$$
 b=\beta-2t,\quad a=1-b,\quad c=\min(a,b),\quad
 D=b-c+q+2t,\qquad
 F(z)=\begin{pmatrix}t&D+cz-b/z\\az&t\end{pmatrix}.
$$
Here $0<D\le1$ since $q+2t\le a$. The hopping norms are
$a,b$. The real part of the upper right entry is at least
$q+2t$ on the circle. The lower left entry has modulus
$a\ge q+2t$. Thus adding $tI$ to the off-diagonal core leaves
gap at least $q+t$ and preserves winding one.

Put $x=t/(2s)$, $y=\sqrt{1-x^2}$ and take
$$
 Q=\begin{pmatrix}x&y^2&-xy\\0&x&y\\ y&-xy&x^2\end{pmatrix},
 \qquad H(z)=-i Q^T\operatorname{diag}(F(z),M).
$$
$Q$ is orthogonal by direct multiplication. For any $M\ge1$
the gap requirement, winding and hopping norms persist.
For distinct cells the inverse block is
$i\operatorname{diag}((F_L^{-1})_{jk},0)Q$, once the inverses
exist. Thus its norm is exactly the physical core block norm.
The upper triangle of the slow compression allows *both* diagonals
to be small with only one extra mode. The entry $y^2$ is large;
its contribution will be strictly upper triangular in space
after taking a product.

### Uniform choice of a finite $M$

Write $S$ now for the $L$-cell upper shift. Define
$$
 m=t-xs=t/2,\quad W=3(1+2/x^2),\quad
 \delta=\frac{m^2}{4(4+W)},\qquad
 e=\frac{m^2}{4(10+3W+1/\delta)}.
$$
Choose $M\ge\max\{1,2s/x^2,W+W^2/e\}$. We show every
eigenvalue $w$ of $iH_L$ satisfies $\operatorname{Re} w>s$,
with no restriction on length. All internal matrices below act
identically at each cell.

First suppose $\operatorname{Re} w\le s$. In the physical norm,
$iH_L=M N+E$ with $N=Q^Te_3e_3^T$ tensored with identity
and $\|E\|=\|F_L\|\le t+D+a+b<3$. Since
$N^2=x^2 N$ and $\|N\|=1$, for $w\ne0$,
$$
 (wI-MN)^{-1}=\frac1w\left(I+\frac{M N}{w-Mx^2}\right),
 \qquad |w-Mx^2|\ge Mx^2/2.
$$
Thus $|w|\le W$, also trivially for $w=0$.

Left multiply the eigenvalue pencil by $Q$. Its fast block
$M-wx^2$ is invertible. Eliminating it adds a scalar two-by-two
matrix $(e_{ij})$ tensored with identity to the slow pencil,
of norm at most $|w|^2/|M-wx^2|\le e$, by the two off-diagonal
blocks of $Q$. Apply a spatial diagonal similarity with diagonal
$1,\delta,\ldots,\delta^{L-1}$ (inverse on the left), so
$S\mapsto\delta S$, $S^*\mapsto S^*/\delta$. The reduced pencil is
$$
 \begin{pmatrix}
 (p+e_{11})I&V+e_{12}I\\
 U+e_{21}I&(p+e_{22})I
 \end{pmatrix},\qquad
 \begin{aligned}
 p&=t-xw,\qquad U=a\delta S,\\
 V&=(D-y^2w)I+c\delta S-b S^*/\delta.
 \end{aligned}
$$
Its determinant is that of
$(p+e_{11})(p+e_{22})I-(U+e_{21}I)(V+e_{12}I)$
by scalar block elimination ($|p|\ge m>e$).

The diagonal part of $p^2I-UV$ is $p^2I+ab SS^*$.
Every diagonal entry has modulus at least $m^2$, since $\operatorname{Re}p\ge m$
and $p^2+ab=(p+i\sqrt{ab})(p-i\sqrt{ab})$.
The strictly upper part has norm at most
$a\delta(D+W+c\delta)<m^2/4$.
The terms containing $e_{ij}$ together have norm at most
$$
 e(2|p|+\|U\|+\|V\|+2e)
 \le e(10+3W+1/\delta)=m^2/4.
$$
The matrix is invertible by the singular value bound, a contradiction.
The similarity was used only to test invertibility, never to measure gain.

## 4. Rate and order of limits

We include the core calculation from #625 to specify both end
directions. With $U_0=aS$, $V_0=DI+cS-bS^*$ and
$$
 d_0=t^2+ab,\qquad P_t(z)=d_0-aDz-acz^2,
$$
$t^2I-V_0U_0$ is $P_t(S)$ with the first diagonal entry replaced
by $t^2$; $t^2I-U_0V_0$ replaces the last one instead.
Their inverses $X,Y$ are therefore $P_t(S)^{-1}$ with the first
row or last column, respectively, multiplied by $d_0/t^2$.
Direct multiplication gives
$$
 F_L^{-1}=\begin{pmatrix}tX&-V_0Y\\-U_0X&tY\end{pmatrix}.
$$
$P_t(0)>0$, $P_t(1)=t^2-a(q+2t)<0$ and $P_t(-1)>0$.
Hence its roots are $r_t\in(0,1)$ and a root below $-1$.
The coefficient of $z^j$ in $1/P_t$ is asymptotic to a positive
constant times $r_t^{-j}$ by partial fractions. These are precisely
the upper diagonals of $P_t(S)^{-1}$. All end entries are
$O_t(r_t^{-L})$ since the multipliers are banded; $tX_{1L}$ alone
gives the matching rate. Thus $\alpha=-\log r_t$.

Only now let $t\downarrow0$. Since $c\to1-\beta$, the limiting
positive root solves
$q=(1-r)(1-\beta+\beta/r)$, namely $r=R(1-\beta)$.
The radial bound with $b\le\beta$ gives $r_H\le R(1-\beta)$
since $a+b/r_H\le1-\beta+\beta/r_H$.
At $\beta=1-q$ this completes the unrestricted result, including
$q=1/2$. The onsite scale may grow as $t$ decreases, but is
fixed before taking the length limit. No assertion about the
minimum dimension for $q>1/2$ is made here.

## 5. One finite array beating every two-mode choice

At $q=\beta=1/2$, $s=1/4$, choose $t=10^{-30}$,
$M=10^{304}$ in Section 3 and put
$$
 z_0=0.61803398874989484820458683434
$$
exactly. Then $W<1.51\cdot10^{60}$, $\delta>4\cdot10^{-122}$
and $e>2\cdot10^{-183}$, so $M$ suffices. The scale is deliberately
conservative; this is an existence example.
Since $0.309<u<0.310$ by the golden-ratio quadratic, $K<3600$
and $\eta>10^{-27}$ in (2). At $p_0=q+10^{-27}$, direct rational
substitution gives
$$
\begin{aligned}
18 &<10^{29}[q-(1-z_0)(p_0+(1-p_0)/z_0)]<19,\\
1 &<10^{29}[t^2+ab-a^2z_0-abz_0^2]<2 .
\end{aligned}
$$
The second bracket is $P_t(z_0)$ because $D=a$, $c=b$. Hence
$\max\{u,R(q+\eta)\}<z_0<r_t$: this fixed three-mode family
has $\alpha<-\log z_0<a_2(q,s)$.

For comparison, the explicit separation
in (2) from the limiting three-mode exponent is between
$2.85\cdot10^{-28}$ and $2.86\cdot10^{-28}$. This is a bound,
not an estimate of the true difference. The accompanying scripts
check this number, parameter inequalities, finite matrices and
failure cases. The proof is analytic throughout.
The dimension refers to internal modes in each cell, not the
spatial dimension. The criterion is the physical end response,
not only the smallest singular value of the full chain. For broader
context see [Monkman and Sirker](https://arxiv.org/abs/2405.09728),
[Hu and Wang](https://arxiv.org/abs/2304.14438),
[Wanjura and Nunnenkamp](https://arxiv.org/abs/2509.19433)
and [Wu, Zhang and Xu](https://arxiv.org/abs/2611.23989).
