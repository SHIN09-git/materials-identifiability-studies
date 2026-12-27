# Why one pair of curves suffices for a whole extrapolation interval

The [main result](README.md) concerns a known fraction $0<f<1$ and feasible independent interval constraints on $h(x_i)$. The word independent refers to the box of allowed values, with no distributional assumption. The argument uses the classical logarithmic phase representation and an alternation argument for Cauchy kernels.

## 1. Two problems with a common kernel

Use the following variables, with $u=v^d$ and $0\le v\le1$.

| Model | $d$ | $c$ | $-\log h$ | $W=x h'/h$ |
|---|---:|---|---|---|
| Directional | 1 | $1-x$ | $c M(c)$ | $(1-c)(M+cM')$ |
| Planar isotropic | 2 | $((1-x)/(1+x))^2$ | $2\alpha M(c)$, $\alpha=(1-x)/(1+x)$ | $(1-c)(M+2cM')$ |

In either case

$$
K_c(u)=\frac1{1-cu},\qquad M(c)=\int_0^1\theta(v)K_c(v^d)\,dv,\qquad
0\le\theta\le1,\quad M(0)=f.
$$

For the logarithmic representation see [the Poisson integral proof](../arrhenius-isotropic-planar-exact/README.md). In the directional case use $v=1/(1+s)$ for its positive integration variable $s$, without imposing inversion symmetry. In the isotropic case fold the symmetric density as there and use reciprocal contrasts to arrange $0<x_i<1$. Conversely the bounded density gives the sector condition by comparing its Poisson imaginary part with the full density. It therefore gives an admissible response in [lamination closure](../two-phase-exact-contrast-queries/realization.md). In particular a binary density with finitely many switches gives a rational function by integrating each interval and exponentiating, and hence a finite laminate.

Intersect duplicates and remove unit contrasts after checking them. The data give separate intervals for $M(c_i)$ at distinct $c_i<1$, $c_i\ne0$. In the directional case some $c_i$ can be negative. The target range is $\max(0,c_i)<c<1$, and we use $0<x<1$ to evaluate it. The conversion between the disk variable of the [solver](envelopes.py) and the present coordinate is $c=4w/(1+w)^2$, strictly increasing in $w=t^d$.

We first maximize $M(c_*)$ for one fixed $c_*$ in this target range. The same density will maximize **all** $M(c)$ and $M'(c)$ in the range. The minima follow by replacing $\theta$ by $1-\theta$, transforming the fraction and intervals accordingly. Equivalently this takes $h$ to $x/h$ and $W$ to $1-W$.

## 2. Number of switches and signs of active contacts

Initially suppose some density with the correct mass satisfies every interval strictly. It can be mixed a little with the constant $f$ to give a strictly feasible $\theta_s$ bounded away from zero and one. Weak-star compactness gives an optimizer. Finite-dimensional supporting hyperplane separation of the moment set gives multipliers $\lambda_i$ for the measured moments and a free multiplier $\lambda_0$ for the mass. There is no abnormal multiplier because of strict feasibility and the possibility of changing the mass slightly around $\theta_s$. Thus an optimizer must maximize the integral of $\theta$ against

$$
R(u)=K_{c_*}(u)-\lambda_0-\sum_i\lambda_i K_{c_i}(u)
$$

without further constraints. A positive $\lambda_i$ forces the upper moment endpoint, a negative one the lower. The distinct target pole makes $R$ nonzero. Therefore the optimizer is uniquely $\theta=1_{R>0}$ almost everywhere. Denote its $m\ge1$ interior switches in $u$ by $z_1<\cdots<z_m$. A constant density equal to zero or one would have the wrong mass.

Write $\Delta=\theta-\theta_s$. Its signs are those of $R$. Among nonzero measurement multipliers in increasing $c_i$ order let $\sigma_i=\operatorname{sign}(c_i\lambda_i)$, and let $L$ be the number of sign changes of this sequence. A positive $\sigma_i$ means that the **lower conductivity** endpoint is used, including at a negative directional $c_i$. Consider

$$
G(c)=\int_0^1\Delta(v)\frac{u}{1-cu}\,dv .
$$

The mass difference is zero. Consequently $G(c_i)$ has sign $\sigma_i$ and $G(c_*)>0$ by strict feasibility and the binary optimum.

**Fact A.** $G$ has at most $m-1$ distinct zeros for $c<1$. If there were $m$ distinct zeros $s_i$, the constant and the $m$ functions $u/(1-s_i u)$ span all polynomials of degree at most $m$ divided by $\prod_i(1-s_i u)$. This follows by distinct poles and dimension, also when one $s_i=0$ gives the function $u$. The numerator $\prod_j(u-z_j)$ makes the integral against $\Delta$ strictly one-signed, contradicting its vanishing.

**Fact B.** The number of distinct zeros of $R$ on $0<u<1/c_*$ is at most the sign-change count of its coefficients in increasing pole-parameter order, omitting zeros. Indeed the evaluation matrix of $K_c(u)$ is strictly totally positive there for these parameters. Its square determinants are

$$
\frac{\prod_{i<j}(u_j-u_i)(c_j-c_i)}
{\prod_{i,j}(1-c_j u_i)} >0 .
$$

If the coefficients changed sign $k$ times but $R$ had $k+1$ distinct zeros, take these zeros as rows and fix $k$ intermediate columns, one in each sign-change gap. Appending a last column at each original parameter gives determinants alternating exactly with the coefficient signs up to a common sign. Their coefficient-weighted sum cannot vanish, whereas expansion in the last column gives zero.

If there are no nonzero measurement multipliers, $R=K_{c_*}-\lambda_0$ increases, giving one switch with positive sign at the top. Otherwise Fact A gives
$m\ge1+L+1_{\{\sigma_{\rm last}<0\}}$.
For Fact B start from the signs $\sigma_i$ followed by $-1$. The actual coefficient signs are obtained by flipping the entire strictly positive parameter part including the target, and inserting the optional mass sign between the two parts. This increases variations by at most one, also if one part contains no measured parameters. Hence

$$
m\le L+1+1_{\{\sigma_{\rm last}>0\}} .
$$

It follows that $\sigma_{\rm last}>0$ and $m=L+1$ or $m=L+2$.

## 3. The upper end of the phase profile and the alternating subset

We claim $\Delta>0$ near $u=1$. For $m=L+2$ Fact B leaves no further root between the last switch and $1/c_*$. The target pole is positive when approached from below, proving the claim. For $m=L+1$, the sign changes supply $m-1$ distinct roots $s_i$ of $G$ below $c_*$. Interpolate $K_{c_*}$ at the $m$ switches by the span of one and $u/(1-s_i u)$. Subtracting the interpolant gives

$$
\frac{c_*\prod_i(c_*-s_i)}{\prod_j(1-c_* z_j)}
\frac{\prod_j(u-z_j)}{(1-c_*u)\prod_i(1-s_i u)} .
$$

This identity follows by clearing denominators and evaluating at $1/c_*$. Integration against $\Delta$ gives $c_*G(c_*)>0$, so $\Delta$ must have the positive orientation at the top. This includes $m=1$ with no $s_i$.

Now choose $m-1$ measurement multipliers in decreasing $c_i$ order with signs $\sigma_i$ alternating from positive, which is possible by the count just proved. If $m=1$ choose none. Append the mass parameter zero and call this $m$-element parameter set $S$. For any stronger $c>\max(0,c_i)$ interpolate $K_c$ at the same $m$ switches by $\sum_{s\in S}\beta_s(c)K_s$, where

$$
\beta_s(c)=\frac{\prod_j(1-s z_j)}{\prod_j(1-c z_j)}
\prod_{r\in S,\ r\ne s}\frac{c-r}{s-r}.
$$

This is polynomial interpolation in $c$ after multiplying by $\prod_j(1-c z_j)$. The residual is

$$
\frac{\prod_{s\in S}(c-s)}{\prod_j(1-c z_j)}
\frac{\prod_j(u-z_j)}{(1-cu)\prod_{s\in S}(1-su)}.
$$

The residual has exactly the signs of $\theta-\phi$ wherever this difference is nonzero, for any competing $0\le\phi\le1$. At a selected measurement $s$, the sign of $\beta_s$ equals that of its original multiplier: the number of larger selected measurements determines the alternating $\sigma$, and the mass point contributes one more sign reversal precisely for $s<0$. The mass difference itself is zero. Integrating the interpolation identity thus proves that $\theta$ maximizes $M(c)$ even with **only these selected contacts enforced** at their actual values.

Every positive-order derivative in $c$ of the residual has the same weak sign because its scalar factors $c-s$ and $(1-cu)^{-1},(1-c z_j)^{-1}$ have nonnegative derivatives for this range. Likewise each $\beta_s$ has derivatives of its original weak sign. Differentiating the identity and integrating proves simultaneous maximization of $M'(c)$ and in fact of all fixed nonnegative derivative orders. The table in section 1 gives the asserted common physical envelopes. No such sign argument is claimed when the target lies between measured parameters.

## 4. Reconstruction and limiting cases

At selected contacts the conductivity endpoints alternate low, high, low, … in **decreasing** $c_i$ order for the least-conductivity curve. Complete those exact readings by [real Schur reduction](../two-phase-exact-contrast-queries/README.md) with terminal sign $-1$, unless an earlier saturated step forces the tail. This gives the minimum conductivity at every stronger target because $t>0$, every disk factor for a selected node is then positive, and the inverse steps are increasing. The previous paragraph showed that the optimizer is already the minimum for the selected exact readings alone. Thus this completion attains it. For the greatest-conductivity curve reverse the endpoint choices and use $+1$.

If there is no strict feasible point, enlarge every interval by a vanishing amount preserving positivity. The fixed feasible model then satisfies the enlarged bounds strictly. There are finitely many ordered subsets. Pass to a constant-subset subsequence and a convergent subsequence of Schur functions by normality. All real values and finite derivatives converge on the interior. The limiting model satisfies every original interval and dominates every original competitor in the stated sense. If a limiting Schur step saturates, the remaining response is uniquely determined. Otherwise the finite recursion is continuous. Thus the limiting optimizer is still an enumerated completion. This also proves that absence of a feasible completion on either side rules out feasibility.

The solver keeps a feasible completion with best value at one test target beyond all inputs. To see that ties do not lose the common derivative bounds, note that any optimizer for that test target has the same response. One justification for boundary data is to take any feasible density with all **nonforced** interval inequalities strict. Such a density exists by averaging a feasible point with slack for each of the finitely many nonforced inequalities. Treat forced endpoints as equalities along with the mass. If their joint moment vector is on the boundary of the unrestricted moment body, a nonzero supporting combination of their independent kernels forces a unique binary density. If it is interior, the strict feasible point can be made uniformly interior in density while preserving forced equalities by mixing with a uniformly interior representative of that vector. Such a representative exists by extending the moment ray from the constant half-density slightly beyond the interior vector and mixing back. Supporting separation now works with free equality multipliers, and the distinct target pole again forces a unique binary optimizer. This proves the tie claim.

For a continuous compact interval of observations with continuous bounds, the common-envelope conclusion follows by using nested grids with dense union and taking a locally uniform limit of each family of Schur functions. This last compactness argument asserts the existence of joint extrema in closure, without a general finite complexity guarantee for arbitrary continuous bounds.
