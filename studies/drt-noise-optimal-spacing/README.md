# Choosing two impedance frequencies when the readings have bounded error

**测量误差让最佳双频间距按立方根缩小。** 沿用[四倍弛豫时间空档](../drt-global-two-frequency/README.md)，把实、虚部各自的误差上限除以已知总极化电阻，记为 $\eta$。当 $\eta=10^{-4}$ 时，取无量纲角频率约 1.55621 和 2.12343，最坏区间宽度约为总极化电阻的 **8.42016%**。下文用有理数覆盖全部正频率对。给出的高精度方案距全局下确界不足 $10^{-14}$，这只表示数学模型内的优化精度。小噪声极限下，两频之差约为 $12.082\,\eta^{1/3}$，所以直接重复测量或把频率挤得极近都会损失信息。

This is an AI-assisted mathematical design study for the [positive Debye kernel](https://www.sciencedirect.com/science/article/pii/S0013468625012526). It continues the [global noiseless limit](../drt-global-two-frequency/README.md). The computational checks and the small-error proof are separate. No impedance trace is fitted and the error model has not been established for an instrument.

## Measurement and decision problem

The time support is $(0,\ell]\cup[4\ell,\infty)$. The series term is calibrated and the total polarization resistance $R>0$ known. Use $x=\tau/(2\ell)$ and $w=2\ell\omega$. Normalize the spectrum to a probability measure. The two kernels at frequency $w$ are
$r_w=(1+w^2x^2)^{-1}$ and $j_w=wx r_w$ (real and **negative** imaginary). A report differs from each of the four normalized components by at most $\eta$, with no independence assumption. The short-band fraction is the integral of $(1+g)/2$, where $g=1$ on $[0,1/2]$ and $g=-1$ on $[2,\infty]$.

Write $D_\eta(w_1,w_2)$ for the supremum, over common reports and compatible pairs of spectra, of the difference in short-band fractions. Let $D_\eta^*$ be its infimum over fixed positive frequency pairs. For the combined kernel vector $f=(r_1,r_2,j_1,j_2)$ the exact formula is

$$
D_\eta=\min_{c,v}\left\{\|g-c-v\cdot f\|_\infty+\eta\|v\|_1\right\}.
$$

Indeed a signed measure $\nu$ of total variation at most one and mass zero is half a difference of probabilities (add the same missing mass to both). A common report exists exactly when $|\int f_i\,d\nu|\le\eta$ for each component. The band difference equals $\int g\,d\nu$ up to ordering. For $\eta>0$, apply norm-distance duality in the direct sum of continuous functions and $\mathbb R^4$, with norm $\|h\|_\infty+\|z\|_1$, to $(g,0)$ and the subspace $(c+v\cdot f,\eta v)$. Its unit annihilators give precisely these signed-measure constraints. To move endpoint atoms to finite positive times, first shrink the signed witness by $1-\delta$, leaving strict slack, and then perturb the times within the respective bands. Take $\delta\downarrow0$. For zero noise use the [truncation proof](../drt-global-two-frequency/README.md). A point-estimation minimax error is half the compatible width.

## Concrete global enclosure at $\eta=10^{-4}$

$$
0.08420162576490 \ \le\ D_{10^{-4}}^* \ <\ 0.08420162576491 .
$$

The upper certificate uses the exact decimals in [check.py](check.py), with
$w_1=1.55620918111973314069$ and $w_2=2.12342877721253692636$.
Convert back with $\omega_i=w_i/(2\ell)$, or $f_i^{\rm Hz}=w_i/(4\pi\ell)$ for times in seconds. The code gives the offset and four coefficients for predicting by $(1+c+v\cdot{\rm report})/2$, optionally clipped to $[0,1]$. It subtracts $\eta\|v\|_1$ from the proposed width, clears the positive denominator, and proves the two residual inequalities over each continuous band. The two readings may be exchanged and the pair may be inverted, because replacing $x$ by $1/x$ complements each real part and preserves each $j$ after reciprocal frequency substitution.

### Lower certificate for arbitrary pairs

A repeat has width at least $1/4$ already at zero noise by the [single-frequency proof](../drt-band-identifiability/README.md). Order the frequencies and, by inversion, assume

$$
s=w_1w_2\ge1,\quad d=w_2-w_1>0,\quad L=w_1+w_2,\quad
b=2s+d^2,\quad s=(L^2-d^2)/4,\quad Q=1+b x^2+s^2x^4 .
$$

Every $c+v\cdot f$ equals $P/Q$ with a quartic numerator. Let $T_0=0.08420162576490$. For any row of six nodes with alternating signs $\sigma_i$, use the absolute divided-difference weights $\lambda_i$ of the [previous study](../drt-global-two-frequency/README.md). At infinity evaluate a quartic by its leading coefficient. The code explicitly checks the five annihilation identities. The noiseless test $\sum\lambda_i Q_i(\sigma_i g_i-T_0)>0$ suffices to exceed $T_0$ at positive noise too. It is linear in $b,s^2$. Three such tests restrict any possible improvement to $2<s<7/2$, $0<d<6/5$, hence $14/5<L<4$. The tests use the row $(0,1/4,1/2,2,4,\infty)$ starting positive and the following two rows.

Take the first and last six entries of `NODES` in the code. The seven signs start negative and alternate. For either row, write $Q_i=Q(x_i)$ and $N=\sum\lambda_i Q_i$. To build a noisy witness let

$$
T(P)=-bs^2 P_0+Ls^2P_1+2s^2P_2-LsP_3-bP_4,\quad P(x)=\sum_{k=0}^4P_kx^k.
$$

Substitution yields $T(P)=dLs^2(v_1-v_2-v_3+v_4)$ for the kernel order above. Interpolate $T(P)=\sum r_i P(x_i)$ on the first five nodes of the row, setting the last $r_i$ to zero. With $H=\sum\sigma_i r_i Q_i$, $m=\max(d,1/10)$ and $J=mLs^2$, define

$$
U_i=\lambda_i J+\eta(\sigma_i r_i N-\lambda_i H),\qquad
\nu_i=\frac{\sigma_i Q_i U_i}{JN}.
$$

The checker verifies $U_i>0$, $\sum Q_iU_i=JN$ and
$\sum \sigma_i U_i P(x_i)=\eta N T(P)$ coefficient by coefficient. Thus $\nu$ has unit variation, zero mass and its four kernel moments equal $\eta(d/m)(1,-1,-1,1)$. It suffices for one row to have

$$
F=\sum_i Q_i U_i(\sigma_i g_i-T_0)>0.
$$

On each side of $d=1/10$ the tests are polynomial in $L,d$. For the two tests $F_0,F_1$ the checker accepts a box when either is strictly positive, or when $\rho$ and $\rho F_0+F_1$ are both strictly positive for a chosen affine $\rho(L)$. This extra test makes it easier to certify the neighborhood where the two restrictions nearly meet. The multiplier does not change the conclusion.

[bernstein.py](bernstein.py) maps each box to the unit square, converts power coefficients to tensor Bernstein coefficients and clears denominators by a positive integer. The Bernstein basis is nonnegative and sums to one. Strict positivity of every coefficient is sufficient. For inconclusive boxes it bisects by de Casteljau with positive integer scaling, keeping **both** children. The upper tests use this same routine in one variable. All reported digits concern an objective value. This method does not prove uniqueness or as many digits of frequency localization.

## What happens as the component error tends to zero?

The [small-noise proof](small-noise.md) uses the limiting seven-contact approximation, with two consequences for asymptotically optimal fixed pairs, up to inversion,

$$
w_2-w_1\sim k\,\eta^{1/3},\qquad
D_\eta^*=E_*+A\,\eta^{2/3}+o(\eta^{2/3}),
\qquad 12.081<k<12.083,\quad 1.752<A<1.754 .
$$

These are leading asymptotics with no certified remainder at a particular noise level. The finite enclosure above is proved directly. Neither calculation addresses an uncertain series resistance, an unknown total, a filled time gap, relative error or adaptive frequency selection.

## Reproduce

From this directory on Python 3.10+ with assertions enabled, run

```sh
python -B check.py
python -B asymptotic.py
python -B test_certificate.py -v
```

The [finite replay](replay.txt) and [constant replay](asymptotic.txt) use only standard-library rational arithmetic. The second imports the neighboring noiseless checker. The tests evaluate the actual kernels against a witness, check the basis conversion and subdivision, and require failure on a polynomial with a narrow negative interval. The candidates came from numerical continuation of seven contacts followed by a one-dimensional noise tradeoff search. The proof does not assume that this search family contains an optimum. Independent mathematical review is still needed.
