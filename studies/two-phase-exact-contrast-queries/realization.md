# From measured contrasts to a scalar Schur function and back

Let $x$ denote the conductivity or scalar stiffness of one phase, the other being one. The fraction of the $x$ phase is $f\in(0,1)$. Write $h(x)$ for the effective response, either along a fixed direction in dimension at least two or isotropic for all contrasts in two dimensions. We work in the quasistatic lamination closure. Set

$$
s=\sqrt{x},\quad t=\frac{1-s}{1+s},\quad p=1-2f,\qquad
g(t)=\frac{h(x)-s}{h(x)+s}.
$$

A real Schur function here means a holomorphic function bounded in modulus by one on the open unit disk, real on the real diameter.

## 1. Necessity

For $x$ off the negative real axis use the principal square root. If $0<\arg x<\pi$, the effective coefficient has argument between $0$ and $\arg x$. For the periodic cell problem the local coefficients rotate into a common strictly coercive half-plane, giving analytic dependence locally by the inverse operator identity. With a real unit imposed gradient, stationarity against the complex conjugate of the corrector expresses the effective quadratic form as a sum of local coefficients times nonnegative field energies. This gives the sector bound. Alternatively it follows termwise from the [directional spectral budget](../viscoelastic-fixed-volume-directional-spectral-budget/README.md), since the elementary series response is between those arguments. The lower half-plane follows by conjugacy. Thus $h/s$ has positive real part, and $g$ is Schur.

At equal phases $h(1)=1$ and $h'(1)=f$ by the uniform unperturbed field. Consequently $g(0)=0,\ g'(0)=p$. For planar isotropy at every contrast, rotating the current by a right angle makes it a potential gradient for the reciprocal conductor, and the rotated original gradient is its divergence-free current. Thus $h(1/x)=1/h(x)$ and $g$ is odd. These are the usual planar duality and fixed-fraction constraints.

Define $d=1$ for directional data and $d=2$ for planar isotropy. Schwarz's lemma gives $g=t Q(t^d)$ with $Q$ real Schur. Indeed for $d=2$ the quotient by $t$ is even. Since $Q(0)=p$, removing the known value by a disk automorphism and applying Schwarz's lemma once more gives the parametrization

$$
w=t^d,\qquad
g=t\,\frac{p+wP(w)}{1+p wP(w)},\qquad
h=s\,\frac{1+g}{1-g}.
$$

Every nonunit positive measurement of $h$ specifies the real value $P(w)$ uniquely. Equal phases carry no information. In the isotropic case reciprocal contrasts give the same $w$ and consistency requires reciprocal responses.

## 2. Sufficiency for the extremizers

Take any real finite disk Blaschke product for $P$, including the constants $\pm1$. The formulas give a real rational inner function $g(t)$ with $g(1/t)=1/g(t)$ as a rational identity. The last identity follows by reflection on the unit circle, or by pairing conjugate zeros. Changing the sign of $s$ in the formula for $h$ therefore leaves it invariant. Hence $h$ is rational in $x$.

It has the required sector bound. To see this, put $D=(1+g)/(1-g)$, a holomorphic self-map of the right half-plane in the variable $s$ that respects conjugation. Schwarz–Pick between $s$ and $\bar s$ gives
$|\sin(\arg D)|\le|\sin(\arg s)|$,
using the half-plane pseudohyperbolic distance $|z-u|/|z+\bar u|$. Since both arguments are in $(-\pi/2,\pi/2)$, $|\arg D|\le|\arg s|$. Thus $sD$ lies in the correct sector.

This real rational function, positive for $x>0$ and mapping the upper half-plane into itself, has only simple negative poles with negative residues. In fact it is analytic off the nonpositive axis. At a real pole the argument test in the upper half-disk rules out order larger than one and forces negative residue. A pole at zero would contradict positivity just to the right of it. The polynomial part has degree at most one with nonnegative slope, by the same test on large semicircles. It follows that

$$
h(x)=A+Bx+\sum_j C_j\,\frac{x}{x+r_j},
\qquad A,B\ge0,\quad C_j,r_j>0 .
$$

Here $A=h(0)$, and $h(1)=1$ makes $A,B,C_j/(1+r_j)$ sum to one. Use these numbers as outer weights of parallel blocks. The first two are pure phases with coefficients $1$ and $x$. For term $j$ use an inner series laminate of fraction $r_j/(1+r_j)$ in phase $x$. Its response is $(1+r_j)x/(x+r_j)$. The global fraction is $h'(1)=f$ exactly.

The orthogonal response of this two-dimensional laminate is $1/h(1/x)$, since the inner series operation becomes parallel and the outer parallel operation becomes series. When $d=2$ oddness of $g$ ensures $h(1/x)=1/h(x)$, so both diagonal entries agree identically and the off-diagonal entries are zero. Isotropy here is a property of the effective tensor, with no assumption of a statistically isotropic image. For background on the classical realization theory see [Milton and Putinar, section 2](https://arxiv.org/pdf/2206.02926). No finite minimum layer size is imposed.

For a general real Schur parameter, finite real inner interpolation preserves any finite list of real values, and if desired derivatives of finite order, by repeated Schur reduction and back-substitution starting from a constant sign. Repeated nodes are treated by continuing after a removable zero with the corresponding Taylor coefficients. Each step stays real. If a boundary value is reached the remaining function is constant. Thus the real finite data, including derivative targets, have the same attainable sets as in this parametrization. Locally uniform closure also follows by matching successively longer Taylor jets at zero and applying normal-family compactness. The [exact finite rules](README.md) need only finite products for their endpoint witnesses.
