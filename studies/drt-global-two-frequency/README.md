# The global two-frequency limit for a fourfold gap in relaxation time

**双频阻抗能把快过程占比限定到多准？** 在总极化电阻已知、串联电阻已扣除、弛豫时间只可能位于 $(0,\ell]$ 或 $[4\ell,\infty)$ 的正 Debye 谱模型中，两次无噪声复阻抗测量留下的最坏区间宽度，下确界为总极化电阻的 **8.0402941268%**。这是两个相容样品之间的差。用区间中点预测时，最坏绝对误差是它的一半。任意两个不同的频率都达不到这个极限。若要逼近它，两频都须接近同一个偏离中心的频率或其对称解。完全重复测量会失去信息。有噪声时不能直接照此选频。

This continues the [one-frequency calculation](../drt-band-identifiability/README.md) and the [asymmetric upper bound](../drt-asymmetric-two-frequency/README.md). The latter bounded one design by 8.5% and excluded all pairs symmetric on a log scale below 10%. Here two signed measures exclude **every** better fixed pair, including pairs on the same side of the center. The proof is specific to the stated gap. It uses no PEM observations and assigns no chemical process to a time interval.

## Target and normalization

Use a positive measure of mass $R$ on the allowed times. The measured complex impedance after calibration is
$Z(\omega)=\int(1+i\omega\tau)^{-1}\,d\mu(\tau)$.
This is the [positive relaxation kernel in Eq. 23 of the solid-state EIS guide](https://www.sciencedirect.com/science/article/pii/S0013468625012526). For the broader problem of recovering Stieltjes responses from finite samples see [Grabovsky](https://arxiv.org/abs/2101.02775). Here only the mass of the short-time band is sought.

Put $x=\tau/\sqrt{\ell u}$, $w=\omega\sqrt{\ell u}$, $u=4\ell$, $a=1/2$. Let $g$ equal $+1$ on $[0,a]$ and $-1$ on $[1/a,\infty]$. Limiting endpoints are used below. For distinct positive scaled frequencies $w_1,w_2$ set

$$
s=w_1w_2,\qquad b=w_1^2+w_2^2=2s+(w_1-w_2)^2,\qquad
Q=1+bx^2+s^2 x^4.
$$

Let $D$ be the largest compatible difference in short-band mass, as a supremum over all common data, divided by $R$. Then

$$
D=\min_{\deg P\le4}\|g-P/Q\|_\infty .
$$

Indeed the constant, real and negative imaginary kernels span these quotients by partial fractions. A difference of probability measures divided by two annihilates the span, has total variation at most one, and integrates $g$ to the difference in band fractions. Conversely an annihilating norm-one signed measure has positive and negative masses $1/2$. Uniform approximation duality gives the equality. To dispense with the ideal endpoints, take increasing finite-positive compact truncations exhausting the two bands. A bound on the error controls the coefficients by evaluation at five fixed distinct finite nodes. A convergent subsequence of minimizers then gives the full compactified bound by continuity. Inverting $x$ exchanges the bands, sends $w_i$ to $1/w_i$ and preserves the span after reflection. Assume $s\ge1$.

## The limiting experiment

Allow the enlarged space at $b=2s$. This adds the frequency derivative at a repeated frequency. True repeated readings supply a smaller space. Define $s_*,E_*,p_1,p_2,p_3,c,d,h$ by the root isolated in [check.py](check.py). Use

$$
Q_*=(1+s_*x^2)^2,\qquad
P_* = 1+E_*+p_1x+p_2x^2+p_3x^3+(E_*-1)s_*^2 x^4.
$$

The residual $g-P_*/Q_*$ takes the following alternating values, with zero derivative at the three interior contacts $c,d,1/h$.

| $x$ | $0$ | $c$ | $d$ | $a$ | $1/a$ | $1/h$ | $\infty$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| residual divided by $E_*$ | −1 | +1 | −1 | +1 | −1 | +1 | −1 |

The five nontrivial value conditions and three derivative conditions are polynomial after multiplying by $Q_*$, using the reversed quartics in $y=1/x$ on the long-time band. Approximate values are $c=0.106602$, $d=0.335744$, $h=0.239586$. The checker proves

$$
0.08040294126803681<E_*<0.08040294126803682,\quad
1.80504689972255495<\sqrt{s_*}<1.80504689972255496 .
$$

**How the certificate proves a uniform bound.** For the system $F=0$ take the exact inverse $B_0$ of the Jacobian at the rational seed. On a box of radius $10^{-30}$, the row sums of the interval enclosure of $I-B_0 F'$ are below one. The center displacement of $z\mapsto z-B_0 F(z)$ plus each row sum times the radius is strictly below the radius. The contraction therefore has one fixed point in the box. For each band $g$ and sign $\sigma$, the required polynomial is $\sigma[P_*-(g-\sigma E_*)Q_*]\ge0$. Divide out the exact roots with multiplicities given below, then check the remaining signed factor strictly on 32 closed subintervals by rational interval arithmetic. Each omitted remainder is zero at the exact root by the contact equations.

| Band coordinate | $\sigma$ | Factors removed |
|---|---:|---|
| $x$ | −1 | $x(x-d)^2$ |
| $x$ | +1 | $(x-c)^2(x-a)$ |
| $y$ | −1 | $y(y-a)$ |
| $y$ | +1 | $(y-h)^2$ |

Thus there are no other contacts. Taking distinct frequencies converging to $\sqrt{s_*}$ with numerator $P_*$ proves the upper limit by uniform convergence on the compactified bands.

## Two inequalities suffice for global optimality

Take the first six or the last six columns of the contact table, retaining their signs $\sigma_i$. For finite nodes let
$\lambda_i=1/\prod_{j\ne i,\ x_j<\infty}|x_i-x_j|$,
and give infinity weight one when present. Evaluation at infinity means the coefficient of $x^4$ for a polynomial, and its quotient by $s^2$ for $P/Q$. Alternating divided differences annihilate every quartic, including with infinity by interpolation of its leading coefficient from five finite points. Thus each row gives

$$
D-E_* \ \ge\
\frac{\sum_i\lambda_i(\sigma_i g_i-E_*) Q(x_i)}{\sum_i\lambda_i Q(x_i)}
=\frac{A+B b+C s^2}{\sum_i\lambda_i Q(x_i)}.
$$

The numerator vanishes at $(s_*,2s_*)$ by the exact contacts. Both $B$ are positive. The first row has $C>0$, hence is strictly positive for $s>s_*$ even at the smallest $b=2s$. In the second row $C<0$ and $A+2B+C>0$. Concavity at $b=2s$ gives strict positivity on $1\le s<s_*$. The signs are checked with the same enclosed nodes. At $s=s_*$ any $b>2s_*$ also forces a strict loss. These two inequalities cover the entire noncompact frequency domain. In particular a sequence approaching $E_*$ must have $s\to s_*$ and $b-2s\to0$ after inversion if needed. The first normalized row stays strictly positive as $b+s^2\to\infty$, since both leading coefficients are positive.

The limiting best numerator is unique. For instance equality in the first row forces its six signed contact values, already more than enough to determine a quartic. A literal repeat reduces to the single-frequency problem with minimum width $1/4$. The two optimal limits in physical angular frequency are therefore $\sqrt{s_*}/\sqrt{\ell u}$ and $1/(\sqrt{s_*}\sqrt{\ell u})$, approached by distinct frequencies. Near-coalescence is sensitive to instrument error.

## Replay and limits

Run `python -B check.py` here with Python 3.10+ and assertions enabled. [Expected output](replay.txt). The seed came from a discretized linear program followed by solving the contact equations. Only the eight rational seeds and the formulas enter the proof. No optimizer status or sampled-grid accuracy is used. AI-assisted mathematical research note with a computational certificate, pending independent review. No claim of priority, measured performance, or optimality for adaptive protocols.
