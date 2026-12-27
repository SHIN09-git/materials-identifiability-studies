# Exact number of point measurements needed to match a full contrast sweep

This proves the count and common-schedule claims in [the main note](README.md). Let $x\in[X,1]$, $0<X<1$, and $0<x_0<X$. The allowed multiplicative error factor is $Q>1$. Write $T=(1-\sqrt X)/(1+\sqrt X)$, $S=T^d$, $w=t^d$, $\beta=(d+1)/d$ and $\tau=(Q-1)/(Q+1)$. The two models have equal phase volumes. Define

$$
m_j=\min_{z_1,\ldots,z_j\in[0,S]}
\max_{0\le w\le S}w^\beta\prod_{i=1}^j
\left|\frac{w-z_i}{1-wz_i}\right|,\qquad m_0=S^\beta.
$$

**Count theorem.** The minimum number of readings to attain the full-band minimax error for either $\log h(x_0)$ or $W(x_0)=x_0 h'(x_0)/h(x_0)$ is the same integer

$$
N=\min\{j\ge0:m_j\le\tau\}.
$$

One nonadaptive schedule of this size works for **all** $0<x_0<X$ and both objectives. No deterministic adaptive procedure with fewer readings attains the continuous-band error for either objective. If $\tau\ge m_0$, zero readings suffice. Below we treat $0<\tau<m_0$. The minimum exists since repeatedly using the factor $w$ drives the norm to zero.

## 1. Why the centered report is worst

For two models compatible with any common reports, their log responses differ by at most $2\log Q$ at each measured point. As in [the exact activation argument](../arrhenius-exact-activation-design/README.md), the analytic half-difference coordinate

$$
J=\tanh\big((\log h_1-\log h_2)/4\big)
=t^{d+1}P(w)
$$

has a real Schur parameter $P$, with $|J|\le\tau$ at all readings. Conversely every such $P$ gives the admissible pair

$$
h_\pm=\sqrt x\,\frac{1\pm J}{1\mp J}
$$

by the [fixed-fraction representation](../two-phase-exact-contrast-queries/realization.md) at fraction $1/2$. It has that same log difference, hence also the same difference of log derivatives. Each model fits the reports $\sqrt x$ within factor $Q$. Thus this one report realizes the full worst uncertainty for both quantities. The fixed-design minimax radii are half the corresponding maximum differences, achieved by taking compatible midpoints in the desired observable. The same conclusion holds for the continuous band by compactness. Along an adaptive decision tree answer $\sqrt x$ before taking an extremal pair for the resulting nodes.

For either a finite subset or the continuous band, [the interval-envelope theorem](../two-phase-interval-envelopes/proof.md) makes the same two extreme responses optimal for both objectives at every stronger target. In particular one can maximize $P(w_0)$ subject to $w^\beta |P(w)|\le\tau$ on the observed set. Write $B$ for a maximizer. Its centered low-conductivity response uses $J=-t^{d+1}B(w)$.

## 2. A finite certificate at an arbitrary cap

A maximizing real Schur function exists by normality and compactness on interior compact sets. It has positive target value by testing a sufficiently small positive constant. The active locations of the full-band problem are finite. Indeed $t^{d+1}P(t^d)$ is real analytic through $[0,T]$, vanishes at zero and cannot be identically $\pm\tau$. The optimizer already maximizes on these finitely many constraints alone. Otherwise take a better function, scale slightly to make all those inequalities strict, then take a small convex combination with the original optimizer. It improves the objective and is feasible near the contacts by strictness of the new function, and elsewhere by compact slack of the old one.

The [finite Schur argument](../separator-noisy-continuous-optimum/necessity.md) applies to these finitely many box constraints. For clarity, the target plus constrained value vector must be a boundary point of the feasible value body. Otherwise the target can increase. Schur reduction removes a datum $c$ at $z$ by applying $(P-c)/(1-cP)$ and dividing by $(w-z)/(1-zw)$. If all reductions are strict, nearby values are feasible. Saturation forces a constant of modulus one, so a boundary vector has a unique finite Blaschke interpolant of degree at most the number of constraints. Two different maximizers would have an average that is also finite inner, impossible by equality in the triangle inequality on the unit circle. Thus $B$ is unique, of degree $j\ge1$.

Its zeros are real and at most $S$. To prove this, use the coordinate $v=(w-w_0)/(1-w_0w)$ sending all observed points to the negative diameter. Move a disk zero $\zeta$ of the product in this coordinate to $-|\zeta|$. Each observed modulus can only fall, because the squared pseudohyperbolic distance at real negative $v$ is

$$
1-\frac{(1-v^2)(1-|\zeta|^2)}{|1-v\bar\zeta|^2}.
$$

The modulus at the target is unchanged. Move conjugate zeros together and fix the product sign to be positive at the target. Uniqueness forces all zeros already to be on this radius. A zero in $(S,w_0)$ could move to $S$, lowering measured moduli and increasing the target, which is impossible. Hence $B(w)=\prod_{i=1}^j b_{z_i}(w)$ with $b_z=(w-z)/(1-wz)$ and $-1<z_i\le S$.

### Alternating support

There are at least $j$ active points with signs alternating from positive when ordered from largest to smallest $w$. To see this, use finite-dimensional convex duality on the value body. The zero function is strictly feasible, so $B$ maximizes a linear functional $P(w_0)-\sum_i q_i P(w_i)$ over the whole Schur ball. Keep only nonzero coefficients. Their signs are the signs of $B(w_i)$ and their constraints are active.

In the coordinate $r=(1-w)/(1+w)$ the target comes first in increasing order. Write the finite inner function as $\pm p(r)/p(-r)$ with $p$ monic of degree $j$ and all roots in the open right half-plane. Vary its lower coefficients in a neighborhood. The functions remain real inner, including when roots initially coincide. The tangent functions have numerators spanning all odd polynomials through degree $2j-1$ over $p(-r)^2$. Indeed the linear map from coefficient variations is injective by coprimality, and the two vector spaces have dimension $j$. Stationarity says that the signed vector $(1,-q_1,\ldots)$ with positive column scalings annihilates every polynomial of degree below $j$ in the squared locations. It must change sign at least $j$ times. Otherwise a polynomial with a root in each sign-change gap gives a strictly one-signed sum. Take the first $j$ changes to obtain the required contacts.

### Why precisely $j$ locations suffice

At those $j$ contacts the candidate $B$ is extremal even with the other constraints removed. If a Schur function $P$ were strictly better at the target, scale it slightly below unit norm keeping the improvement. Then $B-P$ has alternating signs at the contacts, starting positive at the largest one, and is negative at the target. This gives $j$ real zeros. There is one more between the target and one since $B(1)=1$. Yet on a circle sufficiently close to the unit circle, $|B|>|P|$ uniformly, so Rouché's theorem gives only $j$ zeros. This contradiction proves sufficiency. Since the roots are all at most $S$, the argument works for every stronger target.

Projection of any negative roots to zero reduces the weighted band modulus. Hence $m_j\le\tau$. The $j$ strictly alternating contacts require $j-1$ distinct intermediate roots. Remove the one other root, counting multiplicity. The remaining product has strictly larger weighted magnitude than $\tau$ at all $j$ contacts, and alternates there. Hence $m_{j-1}>\tau$. For $j=1$ this is immediate. Otherwise any competitor of weighted norm at most $\tau$ would give $j-1$ positive zeros of the product difference after changing to the right half-plane. Clearing denominators gives an odd polynomial of degree at most $2(j-1)-1$, impossible by the reflected roots and zero. Thus $j=N$.

## 3. Strict loss with fewer readings

At any tuple with fewer than $j$ distinct informative readings, the degree-$j$ product cannot maximize the target, by the finite boundary degree bound. Thus the centered minimum conductivity is strictly smaller there than for continuous data. In the notation of [the envelope proof](../two-phase-interval-envelopes/proof.md) the finite-data maximizer of $M(c)$ has strictly larger $M(c_0)$ and no smaller $M'(c_0)$ than the continuous maximizer. Since $W=(1-c)(M+d c M')$, its share is strictly higher. The opposite endpoint is complementary by the centered symmetry. This proves strict loss for both objectives.

The gap cannot disappear along a sequence of shorter schedules. Pass to a convergent tuple of locations, allowing collisions. A strict improvement over the continuous limit at that tuple persists for all sufficiently close tuples by scaling its Schur parameter slightly toward zero. This keeps all constraints strictly feasible and changes the two target observables continuously. Compactness and the common adaptive report give the claim also for the infimum over adaptive strategies.

## 4. Growth as noise decreases

Let $m_j^0$ be the unweighted disk product optimum on $[0,S]$. Then
$m_{j+2}^0\le m_j\le S^\beta m_j^0$, since $w^2\le w^\beta$ here. Under $r=(1-w)/(1+w)$ the interval becomes $[l,1]$ with $l=(1-S)/(1+S)$. The [uniform product estimates](../separator-budget-noise-law/products.md) therefore give

$$
N=\frac{\log(1/\tau)}{\kappa(1)}+O(1),\qquad
\kappa(1)=\frac{\pi K(l^2)}{K(1-l^2)}
$$

in elliptic parameter notation. The integer rule via the weighted product is exact for every cap. This asymptotic expression alone would not certify an integer count.
