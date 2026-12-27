# How many time readings resolve joint diffusion and reaction heterogeneity?

**结论。** 假设能按已知比例同时调节每个球形颗粒的界面反应速度，且不改变扩散、半径和各颗粒的容量权重。对任意联合分布，若每个归一化剩余容量读数的绝对误差不超过 $\varepsilon$，共可读 $M$ 个标量，则最佳最坏分辨率的量级为

$$
\max\left\{M^{-1/2},\,1/\log(1/\varepsilon)\right\}.
$$

这里的分辨率用一阶 Wasserstein 距离度量，即把估计分布搬到真实分布的最小平均参数距离。两种参数先在固定单位下表示。该结论给出理想模型内的渐近阶，常数依赖先验范围。有限个读数就能达到连续曲线的同阶精度，但证明中的直接插值算法极易放大噪声。[高精度反例检验](#numerical-stress-test)显示了这一点。

The [joint identifiability argument](../pitt-joint-heterogeneity-control/README.md) extracts each fixed moment from high-frequency coefficients with an order-dependent power loss. The [common-kinetics rate](../pitt-common-kinetics-minimax/README.md) instead treats a one-dimensional distribution. Here both diffusion and reaction coordinates vary together, with arbitrary correlation. The upper bound uses actual time readings. The lower sample-count bound allows adaptive, noiseless linear probes.

## Experiment and theorem

Adopt the linear small-step spherical model with a finite Robin surface reaction as in [Li et al.](https://www.sciencedirect.com/science/article/pii/S0013468612006068). Let $\lambda=\sqrt D/R$ and $a=k/\sqrt D$. The unknown active-volume law $\mu$ lies on a known compact **nondegenerate** rectangle in $(0,\infty)^2$ for $(\lambda,a)$. The known multiplier $c$ ranges in a fixed interval $[c_0,c_1]$ with $0<c_0<c_1$. It replaces every particle's own $k$ by $ck$ without changing any other parameter or the mixture weights. This control is a mathematical assumption. Changing temperature or state of charge need not implement it.

A query returns the normalized remaining step deficit $Q_\mu(t,c)$ plus an arbitrary error of absolute value at most $\varepsilon$, at a selected time $t\ge0$ and multiplier $c$. It is a single scalar and does not include a curve or a transform. For deterministic estimation of $\mu$ in $W_1$, Euclidean cost in fixed parameter units, there are prior-dependent positive constants $C_1,C_2$ such that, for $M$ large and $\varepsilon$ small,

$$
C_1\max\{M^{-1/2},1/\log(1/\varepsilon)\}
\le \inf_{\rm strategies}\sup_{\mu,\ \rm errors}W_1(\widehat\mu,\mu)
\le C_2\max\{M^{-1/2},1/\log(1/\varepsilon)\}.
$$

At zero noise read the second term as zero. A predetermined rectangular array with $O(n)$ times and $O(n)$ controls suffices for error $O(1/n)$ when $\varepsilon\le e^{-C n}$. The last time is $O(n)$ and the times may all be chosen late. No fixed maximum time or total experimental duration is imposed. The count concerns scalar reads, including multiple times from the same protocol. A single chemical scale cannot be recovered from these two coordinates without extra information.

## 1. The long-time polynomial that carries mixed moments

Change variables to

$$
U=3\lambda a=3k/R,\quad Y=\lambda^{-2},\quad Z=UY=3kR/D.
$$

The map $(\lambda,a)\leftrightarrow(U,Z)$ is bi-Lipschitz on the prior because $\lambda=\sqrt{U/Z}$ and $a=\sqrt{UZ}/3$. We use $W_1$ in either pair up to fixed constants.

For one particle the [radial Laplace solution](../pitt-robin-common-kinetics-identifiability/README.md) gives, at positive $s$,

$$
1-s\widehat Q(s,c)=\frac{c}{s/U+cG(sY)},\qquad
G(z)=\frac{z}{3(\sqrt z\coth\sqrt z-1)},\quad G(0)=1.
$$

One derivation is to solve the transformed uptake field by a multiple of $\sinh(\sqrt{s/D}\,r)/r$, impose the Robin flux at radius $R$ and multiply the flux by the area-to-volume ratio $3/R$. The expression on the left is the transform of uptake current. For $m\ge1$ expansion at **zero control** yields

$$
[c^m]\widehat Q(s,c)=(-1)^m U^m G(sY)^{m-1}/s^{m+1}.
$$

Zero control is used only for analysis. No such reading is required. Write $\gamma_{mj}=[z^j]G(z)^{m-1}$. The control coefficient of the ensemble at positive time satisfies

$$
[c^m]Q_\mu(t,c)
=(-1)^m\sum_{j=0}^m\gamma_{mj}\,\mathbb E_\mu[U^{m-j}Z^j]\,
\frac{t^{m-j}}{(m-j)!}+\mathcal R_m(t),\quad
|\mathcal R_m(t)|\le C^m e^{-\delta t}.
\tag{1}
$$

The key is exponential dependence on $m$ with fixed $\delta>0$.

**Justification of coefficient extraction.** In the unit radial coordinate the quadratic form for the transformed field on $v\in H^1(0,1)$ with $v(0)=0$ is
$\lambda^2(\int |v'|^2-|v(1)|^2)+c\lambda a|v(1)|^2$.
The deficit is the semigroup matrix element with $v_0(r)=r$, divided by $\|v_0\|^2$. On each bounded complex control disk the trace estimate $|v(1)|^2\le \theta\|v'\|^2+C_\theta\|v\|^2$ makes the polarized forms closed sectorial after a common shift. The shift depends only on that disk and the priors. The [holomorphic forms theorem of Vogt and Voigt](https://arxiv.org/abs/1707.00923) gives an entire dependence on $c$, with $|Q_\mu(t,c)|\le e^{C_{\rm disk} t}$ there. Thus coefficients commute with the Laplace transform on a sufficiently far right line.

**Contour estimate.** The [partial fractions for coth](https://dlmf.nist.gov/4.36.E3) give $1/G(z)=6\sum_{k\ge1}(z+\pi^2 k^2)^{-1}$. Its real part is positive for $\Re z>-\pi^2$. Choose $\delta>0$ with $\delta\max Y<\pi^2/2$. On the strip from $-\delta$ to the inversion line, $|G(sY)|\le C(1+|s|)^{1/2}$ uniformly, using the defining formula for large imaginary part and compactness elsewhere. The coefficient transform therefore decays as $O(C^m|s|^{-(m+3)/2})$ at infinity. Shift the Bromwich contour to $-\delta$. The pole at zero contributes exactly the polynomial in (1). Absolute integration on the new line gives the stated remainder, including $m=1$. All estimates are uniform under mixture integration.

## 2. A set of moments with no small divisors beyond exponential loss

It would be wrong to divide by every $\gamma_{mj}$, since $\gamma_{11}=0$. The following subset suffices,

$$
m\ge8j,\ m\ge1\quad\Longrightarrow\quad
\gamma_{mj}\ge(7/30)^j .
\tag{2}
$$

Write $G=\sum g_jz^j$. Differentiation gives $2zG'=3G-3G^2+z/3$. Thus $g_1=1/15,\ g_2=-1/525$ and $(2j+3)g_j=-3\sum_{i=1}^{j-1}g_i g_{j-i}$ for $j\ge2$. Induction gives $|g_j|\le 18^{2-j}/525$ for $j\ge2$. For $j\ge3$ the two end terms and the $j-3$ inner terms require only $6(18/15)+3(j-3)18^2/525\le 2j+3$.

Differentiate $G^{m-1}$ to obtain
$j\gamma_{mj}=\sum_{r=1}^j(mr-j)g_r\gamma_{m,j-r}$.
Inductively assume $\gamma_{mi}/\gamma_{m,i-1}\ge (m-i)/(30i)$ for $1\le i<j$. When $m\ge8j$, the sum of absolute values of terms $r\ge2$ divided by the positive first term is at most

$$
\frac87\frac{30}{7\cdot35}
\sum_{r\ge2} r\left(\frac{30}{7\cdot18}\right)^{r-2}
=\frac{333}{784}<1/2 .
$$

The first step has no tail. Retaining half of that first term proves the induction and (2).

## 3. A finite grid with controlled amplification

Fix an arbitrary desired exponent $A>0$. For any positive integer order budget $N$ we can estimate every moment in (2) with $m\le N$ to error at most

$$
C_A e^{-A N}+e^{C_A N}\varepsilon .
\tag{3}
$$

Constants may be large. The order of the choices below prevents a circular dependence.

1. Use the $N+1$ times $t_i=BN+i$, $0\le i\le N$, where $B$ is a large fixed constant. Interpolate the degree-$m$ polynomial in (1) in the variable $t/N$ using degree at most $N$. For these equispaced nodes the sum of the monomial coefficient norms of their cardinal polynomials is bounded by $(2+B)^N 2^N N^N/N!\le [2e(2+B)]^N$. This follows by bounding the numerator factors by $1+|t_i/N|$ and summing inverse products of spacings. To recover the moment multiply the coefficient of degree $m-j$ by $(-1)^m(m-j)!N^{-(m-j)}/\gamma_{mj}$. The factorial ratio is at most one and (2) costs at most $(30/7)^N$. Thus the error from the remainder in (1) is below $C_A e^{-AN}$ once $B$ is chosen large, since $\delta B$ dominates $\log(2+B)$.
2. At each time read $K+1$ equispaced controls in $[c_0,c_1]$ and interpolate in $c$. On $|c|=1$ the sum of absolute cardinal weights is at most $[2e(1+c_1)/(c_1-c_0)]^K$ by the same product argument. Choose a fixed circle $|c|=R_c$ with $(1+c_1)/(R_c-c_1)<1/2$ and $R_c>1$. Cauchy's interpolation remainder formula bounds the exact interpolation error on the unit circle by $C e^{C_{R_c}(B+1)N}2^{-K}$. By Cauchy's coefficient formula these bounds apply simultaneously to every required $[c^m]$. Taking $K=\lceil C' N\rceil$ sufficiently large **after** fixing $B$ absorbs the time amplification and proves (3).

## 4. Enough moments for every Lipschitz test

Enclose the $(U,Z)$ prior in a fixed positive rectangle. Extend an anchored unit Lipschitz test there with bounded norm. A degree at most $n$ in each variable polynomial $P_n$ approximates it to $C/n$ and has monomial coefficient norm at most $e^{Cn}$. For instance map each interval by an affine cosine, convolve the even extension in each angle with the normalized fourth power of the Dirichlet sine ratio $(\sin(m\theta/2)/\sin(\theta/2))^4$ at $m=\lfloor n/2\rfloor+1$. Its normalized first absolute moment is $O(1/m)$ by bounding the ratio by $\min(m,\pi/|\theta|)$ and integrating the central lobe for the normalization. The resulting cosine polynomials return to ordinary polynomials by the Chebyshev recurrence, which increases coefficient norms at most exponentially.

To reach only indices in (2), approximate $U^{-8n}$ on the fixed positive interval by a polynomial $B_n$ of degree $O(n)$ so that $\|1-U^{8n}B_n\|_\infty\le e^{-n}$. Expand at the midpoint on a fixed circle larger than the half-width but missing zero. The maximum on the circle is at most exponential in $n$ and the remainder geometric in degree. This gives the claimed degree and coefficient norm $e^{O(n)}$ by Cauchy's bound. Now $U^{8n}B_n P_n$ still approximates the test to $O(1/n)$. Every monomial $U^{m-j}Z^j$ in it has $m\ge8j$ and $m\le C_0 n$.

Set $N=\lceil C_0 n\rceil$ and take $A$ sufficiently large in (3). Two compatible laws differ on all anchored unit Lipschitz tests by at most $C/n+e^{Cn}\varepsilon$. Kantorovich duality and selection of any compatible probability give the upper bound with $n$ a small constant times $\min(\sqrt M,\log(1/\varepsilon))$. This is an information bound. It does not require solving the moment constraints efficiently. For broader background on polynomial tests and moment matching see [Han, Jiao and Weissman](https://proceedings.mlr.press/v75/han18b.html).

## 5. Matching lower bounds

**Noise, even with every time and control.** Fix one admissible $a$ and a nontrivial interval of $\lambda$. On a fixed complex ellipse about that interval with $\Re\lambda>0,\ \Re\lambda^2>0$, the two real forms $\int |v'|^2-|v(1)|^2$ and $|v(1)|^2$ are nonnegative and their sum controls the derivative. For $c\in[c_0,c_1]$ the complex semigroups are contractive and holomorphic in $\lambda$. Each time kernel is bounded by one, uniformly over all queried times and controls. Hence Chebyshev truncation to degree $n-1$ costs $O(\rho^{-n})$ for some $\rho>1$. Map $\lambda=m_0+h\cos\theta$ and take the two probabilities $(1\pm\cos n\theta)d\theta/\pi$ on $[0,\pi]$. They match those polynomial moments. Their $W_1$ distance equals
$2h(\pi n)^{-1}\int_0^\pi|\sin n\theta|\sin\theta\,d\theta\ge c'/n$ for $n$ large. Choose $n=O(\log(1/\varepsilon))$ making their entire responses within $2\varepsilon$. The common midpoint defeats adaptation.

**Count, even at zero noise.** Start a deterministic procedure on the uniform law on $J=2(M+1)$ points of the prior separated by $\gtrsim 1/\sqrt M$. Record all its queries along this history. Their $M$ linear constraints and the mass constraint leave a nullspace of dimension at least $J/2$. At a vertex of its intersection with $[-1,1]^J$ at least $J/2$ coordinates are saturated, since the active cube faces must span the dual of the nullspace. For such a vector $v$, the two laws with masses $(1\pm v_i)/J$ generate exactly that history by induction. Their total variation distance is $\sum|v_i|/J\ge1/2$, so at least half the mass must move the stated separation. This proves the count bound even for more general scalar linear measurements. The argument does not assert the same for randomized observation strategies.

## Numerical stress test

[stress.py](stress.py) uses two equally weighted laws, supported respectively on $\{(1,2),(2,3)\}$ and $\{(1,3),(2,2)\}$ in $(U,Z)$. Both marginals agree. It generates responses by solving the Robin eigenvalue equation directly, without using the moment formula. It interpolates their difference at 101 controls from $1/4$ to $1/2$ and 17 times from 16 to 32. These are illustrative choices, not the unspecified constants of the upper proof.

| $(m,j)$ | Exact moment difference | Estimate | Relative discrepancy | Absolute linear gain |
|---|---:|---:|---:|---:|
| (8,1) | 63.5 | 63.500002 | $2.78\cdot10^{-8}$ | $4.57\cdot10^{115}$ |
| (12,1) | 1023.5 | 1023.5043 | $4.23\cdot10^{-6}$ | $9.43\cdot10^{118}$ |
| (16,2) | 40957.5 | 40954.685 | $6.87\cdot10^{-5}$ | $5.23\cdot10^{121}$ |

The gain is the sum of absolute weights applied to the **difference** of the two sampled arrays. Independent bounded errors in each array can double the input bound. Three modes per particle suffice for this numerical check because the next root exceeds $3\pi$, $U/Z\ge1/3$ and the positive weights sum to one. The bound on the omitted difference is $2\exp[-16(3\pi)^2/3]$ before amplification. Repeating at 170 and 220 decimal digits checks numerical consistency, without certifying rounding or laboratory feasibility. The direct extrapolator is catastrophically ill-conditioned in this example. It does not establish that all estimators suffer that gain.

## Replay and scope

Run `python -B check.py` for [exact series, coefficient and polynomial tests](replay.txt). Run `python -B stress.py` with `mpmath==1.3.0` for the [high-precision forward experiment](stress.txt). Neither script proves the analytic estimates by sampling. No measured data, battery calibration, or peer review is claimed. The model excludes porous-electrode coupling, uncontrolled changes in active area and changes in capacity weights. This AI-assisted research note leaves the best finite-precision protocol and efficient reconstruction open.
