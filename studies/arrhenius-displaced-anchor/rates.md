# Joint law for the number of measurements, band noise and one auxiliary measurement

This part treats **arbitrary known fraction** $0<f<1$. Use the [two scalar models](../two-phase-exact-contrast-queries/realization.md) and a compact nondegenerate accessible contrast interval. The normalized response $h$ has bounded absolute reading error $\epsilon$, or equivalently for these rates bounded log error of that order, since $h$ is bounded above and away from zero. In the planar isotropic case the rate also applies to regular readings of
$M=-\log h/(2\alpha)$, $\alpha=(1-x)/(1+x)$, with its continuous value at one.

Take a nonunit target contrast exterior to the observed interval in $w=t^d$, where $t=(1-\sqrt x)/(1+\sqrt x)$, $d=1$ directional and $d=2$ planar isotropic. Use $r=(1-\sigma w)/(1+\sigma w)$ with $\sigma=1$ for a target above the $w$ band and $-1$ below. This maps the band onto $[l,u]$ and the target to $0<a<l$. For the movable-probe problem permit one auxiliary reading of $h$ with error cap $\xi$ at $b$ in a fixed compact interval $I'\subset(0,l)$ containing $a$ and a nonzero interval to its left. Take it inside the physically available $r$ range and away from unit contrast. Its **location is known exactly**. The allowance to go past the target in the $r$ coordinate is substantive.

## Statement

Let $L=\log(1/\epsilon)$, $k=1+\min(n,L)$, and define $V=e^{-D(n,L)}$ as in the [product rate calculation](../separator-budget-noise-law/products.md). Explicitly use elliptic parameter $m=(l/v)^2$ and

$$
\kappa(v)=\pi K(m)/K(1-m),\qquad
\gamma(v)=\pi F(\arcsin(a/l)\mid m)/K(1-m).
$$

If $n<L/\kappa(u)$ use $D=n\gamma(v)$ where $\kappa(v)=L/n$. Otherwise $D=L\gamma(u)/\kappa(u)$. Include $n=\infty$ when $\epsilon>0$. With $\epsilon=0$ and finite $n$ take $k=1+n$ and $V=((l-a)/(l+a))^n$.

For worst absolute share error, the deterministic minimax orders are as follows, uniformly as $k\to\infty$ and for $\xi\ge0$:

| Information | Minimax order |
|---|---|
| $n$ band readings alone | $k V$ |
| Also one reading at $a$ | $V[1+\min(k,k\xi/V)]$ |
| Also one reading at a freely chosen $b\in I'$ | $V\min\{k,\ k^{-1}+\log(1+k\xi/V)\}$ |

The same rates hold with adaptive choice of the regular and auxiliary locations. Constants depend on the fixed geometry, fraction and $I'$. For a value target $h(x_0)$, $\log h(x_0)$, or normalized $M(x_0)$ in the isotropic case, the band-only order is $V$. Thus this also gives two-sided bounds up to constants for [the former exponent-only isotropic question](../isotropic-viscoelastic-harmonic-measure-noise-exponent/README.md). The full-band exponent $\gamma(u)/\kappa(u)$ is the harmonic measure of the slit at the target by the normalized potential in the cited product calculation.

At equal band and auxiliary noise $\xi=\epsilon$, a movable reading achieves order $V/k$. Indeed $D\le L\gamma(u)/\kappa(u)$ with $\gamma(u)/\kappa(u)<1$. Thus $k^2\epsilon/V\to0$. For the on-target reading to attain its own best order $V$ one needs $\xi=O(V/k)$. To attain the better displaced order $V/k$ one needs $\xi=O(V/k^2)$. All statements concern deterministic errors and one additional **value**, with no access to slopes.

## 1. Reduction to bounded analytic functions

For two compatible models take $J=\tanh((\log h_1-\log h_2)/4)$. As in the [share proof](../arrhenius-exact-activation-design/README.md), it is Schur in $t$, odd for planar isotropy. Use $H=J$ for $d=1$ and $H=tJ$ for $d=2$. These are real Schur functions in $w$ and hence in the right half-plane coordinate $r$. The multiplication avoids dividing noisy reports by a small $t$. At regular nodes $|H|\le C\epsilon$, also for $M$ readings since $|\alpha|\le1$. At the auxiliary point $|H(b)|\le C\xi$. On a fixed neighborhood of the target the coordinate changes are smooth with nonzero derivative. Also $1-J^2$ is bounded away from zero at the real target by the phase bounds. The share difference is thus at most $C(|H(a)|+|H'(a)|)$, while the value difference costs just $C|H(a)|$. Upper bounds on these diameters give estimators by compatible midpoints.

## 2. Product design and the movable reading

Use the $m_*$ distinct product roots $s_i$ in the [rate-optimal design](../separator-budget-noise-law/products.md), with number $m_*\asymp k$. Write $B(r)=\prod_i(s_i-r)/(s_i+r)$, positive at $a$. The estimates there give

$$
B(a)\asymp V,\qquad \epsilon\sum_i |B'(s_i)|^{-1}\le C,\qquad
\Lambda(r)=-B'(r)/B(r)=\sum_i\frac{2s_i}{s_i^2-r^2}\asymp k
\quad(r\in I').
$$

With exact measurements cluster as in the cited design. The derivative interpolation estimate already gives $CkV$ with no extra measurement. For a probe at $b\le a$, write $h_0=a-b$ and $C_b(r)=B(r)(r-b)/(r+b)$. With the product $C_b$ in place of $B$, interpolation at all the roots, including $b$, bounds $|H(a)|+|H'(a)|$ by

$$
C\big(|C_b(a)|+|C_b'(a)|\big)
+C\xi\left(|L_b(a)|+|L_b'(a)|\right),
\qquad
L_b(r)=\frac{C_b(r)}{(r-b)C_b'(b)} .
$$

Here and below $C$ denotes a constant independent of the budgets. For detail, use the disk Cauchy interpolation formula in the cited calculation. Its remainder is $C_b$ times a function whose value and first derivative at $a$ are uniformly bounded, by using a fixed compact disk around $a$ after removing all interpolation poles. Band cardinal functions cost at most a constant times $(|C_b(a)|+|C_b'(a)|)/|B'(s_i)|$ because $s_i$ stay separated from $a,b$. Disk cardinal functions differ from the displayed half-plane expressions by a smooth nonzero coordinate ratio with uniformly bounded value and derivative, from the fixed Möbius change of variable. This proves the bound, also by a removable limit for $b=a$.

In particular $L_b(r)=2bB(r)/[(r+b)B(b)]$. It costs at most $Ck e^{-c k h_0}$ in value plus derivative for $b\le a$, since $B(b)/B(a)\ge e^{c k h_0}$. For $b=a$ obtain $C(V+k\xi)$, or ignore this reading and use $CkV$.

For a movable reading put $Z=k\xi/V$. If $Z\le1$ choose $b<a$ solving

$$
\frac{2b}{a^2-b^2}=\Lambda(a).
$$

This makes $C_b'(a)=0$ exactly with $h_0\asymp 1/k$ and $|C_b(a)|\le CV/k$. The error is at most $C(V/k+k\xi)$. If $Z>1$, take $h_0=A\log(1+Z)/k$ for a sufficiently large fixed $A$. Then $|C_b(a)|+|C_b'(a)|\le C V(1+kh_0)$ and the auxiliary cost is at most $CV$. If the chosen distance exceeds the available left interval, $\log(1+Z)$ is already bounded below by a positive constant times $k$ and the regular design suffices. Comparing with the band-only option proves the upper bounds.

## 3. Positive materials on a common transcript

Use the [response parametrization](../two-phase-exact-contrast-queries/realization.md) at the actual fixed $f$. Let $F(r,z)$ denote the physical $h$ at contrast coordinate $r$ with Schur value $z$. The reference reports are $F(r,0)$, or their normalized $M$ versions. Run the protocol on them to fix the locations. Two responses with parameters $\pm P$ meet the data if $|P(s_i)|\le c_0\epsilon$ and $|P(b)|\le c_0\xi$ with a sufficiently small fixed $c_0>0$. This follows by uniform Lipschitz continuity in $z$. Near $t=0$, $\partial_z\log F=O(|t|^{d+1})$, so division by $\alpha$ for $M$ presents no difficulty. At the nonunit target set $G(r,z)=\log F(r,z)-\log F(r,-z)$. We have
$|G_z(a,z)|\ge c>0$ and $|G_r(a,z)|\le C|z|$ on $-1\le z\le1$ from the explicit fractional-linear map. Thus a Schur test parameter $U$ gives a share separation bounded below by

$$
c|U'(a)|-C|U(a)|.
$$

All tests below are real finite inner functions or bounded parameters in lamination closure. When scaling a finite inner test by $\alpha\in[0,1)$ is convenient, one can instead multiply by the inner factor
$(\alpha+b_a^2 b_b^2)/(1+\alpha b_a^2 b_b^2)$, where $b_s(r)=(s-r)/(s+r)$, omitting $b_b$ when there is no auxiliary measurement. This matches the scale and zero factor derivative at the target and matches the scale at the auxiliary point, while increasing no band modulus relative to the unscaled inner product. Thus finite rational realizations also suffice.

Take a Schur product $P$ maximizing the target under just the regular homogeneous constraints. It has real roots $s_i'\ge l$ by the [finite analytic lemma](../separator-budget-noise-law/schur.md), also for exact readings by direct division. For all-band readings use the corresponding full-band extremizer. Set $p=P(a)>0$. By the uniform product bounds, or by scaling the feasible class by the fixed $c_0$, $p\ge cV$. The same product with no local constraint proves the value lower bound.

The logarithmic derivative $\lambda=-P'/P$ on $I'$ is comparable to $\log(1/p)$, since for each $s\ge l$ the positive functions $2s/(s^2-r^2)$ and $\log((s+a)/(s-a))$ are uniformly comparable there, including the limiting ratio as $s\to\infty$. In particular $\lambda\le Ck$. If a protocol asks no regular question one can pad with an arbitrary point. In the following bounds $V$ decays exponentially in $k$ up to constants, by the product law.

## 4. Lower bounds with or without the auxiliary observation

Let $T=k|a-b|$. The two tests $U=P b_b$ and $U=P b_b b_a$ fit even an exact reading at $b$. When $T$ is below a sufficiently small positive constant the first gives separation at least $cp$ because $|b_b'(a)|$ is bounded below, while $|b_b(a)|\le C T/k$. For greater $T$ the second has $U(a)=0$ and gives at least $cpT/k$. In particular there is always a lower bound $cp/k$. If $p>\sqrt V$ this already dominates $kV$ for large $k$. This reasoning also covers the baseline lower bound without an auxiliary reading, by ignoring the extra constraint.

It remains to take $p\le\sqrt V$, so $ck\le\lambda\le Ck$. Without an extra measurement $U=P$ now gives $ckV$. If $T$ exceeds a fixed large constant, the first test above gives at least $cpT$: the $P'$ term dominates the derivative of $b_b$ as well as the value term. For any $T$ use also the scaled test
$U=P\min(1,c_0\xi/P(b))$. Since $P(b)/p\le e^{CT}$, this gives at least

$$
cV\min(k,Z e^{-CT}),\qquad Z=k\xi/V.
$$

For $b=a$ combine this with the small-$T$ bound $cV$. For a movable $b$ combine it with $cV/k$ and the large-$T$ bound $cVT$. If $Z\le1$ these imply the required order immediately by splitting at a fixed large $T$. For $Z>1$, either $T$ is at least a small constant times $\log(1+Z)$ and above the fixed large threshold, or $Z e^{-CT}$ is at least a positive constant times $\log(1+Z)$. In the latter statement take the small constant at most $1/(2C)$ and absorb bounded $T$ into the prefactor. These are precisely the asserted lower bounds up to constants. All alternatives use the same reference reports, so the argument is valid for deterministic adaptive placement and arbitrary ordering of the measurements.
