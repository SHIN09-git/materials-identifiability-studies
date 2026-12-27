# A displaced conductivity reading can beat a perfect reading at the activation target

**要估算某相承担多少耗散功率，额外一次电导率测在目标点以外可能更有用。** 两相各占一半、目标相对电导率为 $1/49$ 时，若常规测量限于 $[1/25,1]$，另一次只能测在目标点，那么即使两次都精确，最坏功率占比误差也至少为 $3/64=0.046875$。若设备能越过目标点，在更强的对比度下测一次，文中的双测点方案即使两次都有 1.001 倍的乘性误差，最坏误差仍小于 0.008276。

两种方案的**可测范围不同**。这个比较说明更强对比度的测量权限有多大价值。它不能证明越过目标条件具有相同实验成本，或样品在那里仍保持原有结构。文中的示例使用模型数据。

This continues the [local reading result](../arrhenius-outside-band-local-anchor/README.md), the [exact phase-power design](../arrhenius-exact-activation-design/README.md) and the [joint reading and noise law](../separator-budget-noise-law/README.md). It covers a fixed two-phase scalar geometry, with the fraction known. The quantity being predicted is $W=xh'(x)/h(x)$, the power fraction in the phase with conductivity $x$ when the other phase has conductivity one. A single point value does not directly measure this derivative.

## 1. Two finite noisy designs

Take the directional model with phase volumes $1/2,1/2$. Let $x_*=1/49$. Regular readings must have $x\in[1/25,1]$. Allow one extra reading at a stronger contrast $x<x_*$. At all readings the reported conductivity $y$ satisfies $h(x)/Q\le y\le Q h(x)$ with $Q=1.001$. The input coordinate is $t=(1-\sqrt x)/(1+\sqrt x)$.

| Regular count | Regular $t$ | Extra $t$ | Sharp worst share error for these settings | Best possible with those many regular readings and one on-target reading, all exact |
|---:|---|---:|---:|---:|
| 1 | $2/3$ | 0.8055 | 0.00827580815013 | $3/64$ |
| 2 | $0.545,\,2/3$ | 0.792 | 0.00430915082030 | $1/128$ |

The final column is the [exact anchored formula](../two-phase-exact-contrast-queries/README.md) with the regular locations tending toward $2/3$. Its value is $(9/32)6^{-n}$ even allowing adaptation. The first two designs reduce the worst error by over **82%** and **44%** respectively compared with that exact local benchmark. Their errors are sharp to the stated precision **at the listed settings**. No global noisy location optimum is claimed.

Use the rule $\widehat W=1/2+\sum_i b_i\log(\sqrt{x_i}/y_i)$. The weights are approximately $(-0.861598,0.843047)$ in the first case and $(0.248655,-1.306768,1.069715)$ in the second. Use the full rational decimals in [check.py](check.py) for the bounds.

```python
from math import sqrt
from check import law, estimate

xs, _, weights = law(2)
reports = [sqrt(float(x)) for x in xs]  # illustrative centered reports
print(estimate(2, reports))
```

### Proof of the finite certificates

Use the [directional phase representation](../two-phase-interval-envelopes/proof.md) with $\rho=\theta-1/2$, $|\rho|\le1/2$, $\int\rho=0$, $c_i=1-x_i$, $c_*=1-x_*$. Then

$$
\log(\sqrt{x_i}/h(x_i))=\int_0^1 \rho(v)\frac{c_i}{1-c_i v}\,dv,\qquad
W(x_*)-\frac12=\int_0^1 \rho(v)\frac{x_*}{(1-c_*v)^2}\,dv.
$$

For the exact constants $b_0,b_i$ in the checker let
$R(v)=x_* /(1-c_*v)^2-b_0-\sum_i b_i c_i/(1-c_i v)$.
The upper rule costs at most $\tfrac12\int |R|+(\log Q)\sum_i |b_i|$. The constant term costs nothing because the fraction is known.

For a lower bound the code constructs a sign function $s$ with alternating intervals $[l_j,u_j]$, fixing the last switch by $\int s=0$. Test $\rho=\pm s/2$. These are binary phase profiles with rational responses in lamination closure. Put
$D_i=\prod_j[(1-c_i l_j)/(1-c_i u_j)]^{s_j}$.
The checker proves $Q^{-2}\le D_i\le Q^2$ by rational arithmetic. Thus both specimens allow reports $\sqrt{x_i}$ at every measurement. Half their share gap is the exact rational lower bound

$$
B=\frac12\sum_j\frac{s_j x_*(u_j-l_j)}{(1-c_*l_j)(1-c_*u_j)} .
$$

To bound the gap between the upper rule and $B$, clear the positive denominator of $R$. Its numerator has degree at most the number of readings plus two. This many disjoint switch boxes, each of radius $10^{-23}$, have strict opposite endpoint signs matching $s$. No roots remain outside them. The residual term in the gap is at most the total box length times an explicit sup bound. For each measurement use

$$
|b_i|\left(\log Q-\tfrac12\operatorname{sign}(b_i)\log D_i\right)
\le\frac{|b_i|}2\left(\frac{Q^2}{D_i^{\operatorname{sign}(b_i)}}-1\right).
$$

Hence both sides of the certificate are rational. The [replay](replay.txt) encloses each radius to width $10^{-18}$. The search used discretized moment optimization followed by solving for switches and residual zeros. Only the final inequalities enter the proof. The convenience estimator evaluates logs in floating point, and its roundoff is separate from the mathematical certificate.

## 2. Exact placements and useful error scales

[Exact placement formulas](exact.md) at half volume give two additional results. With three regular exact readings and one noiseless extra reading, an optimally displaced probe brings the limiting directional radius down from $1/768$ to about $0.00006936$ for the same band and target. If the local probe must stay at the target but has error factor $10009/9991$, the best regular locations instead cluster at $x=9/196$, strictly inside the band.

[The joint law](rates.md) allows arbitrary known fractions, a noisy regular band, planar isotropy as well as directional response, and deterministic adaptive choices. In brief, let $V$ be the optimal **value** error scale from $n$ band measurements of error $\epsilon$, and $k=1+\min(n,\log(1/\epsilon))$. The exact elliptic formula for $V$ is given there. As $k$ grows:

- Without an auxiliary measurement the share error has order $kV$.
- A measurement at the target reduces this to order $V$ if its absolute error is $O(V/k)$.
- With permission to place it past the target, error $O(V/k^2)$ permits order $V/k$. This auxiliary precision is also necessary up to constants for that order.

The improvement comes from choosing a location where the derivative of the product of interpolation zeros vanishes at the prediction point. The proof also gives the transition when the auxiliary observation is less accurate, including a logarithmic regime. These rates do not require the regular band data to be exact.

Run `python -B check.py` (standard library, Python 3.10+). These AI-assisted calculations await independent review. The proofs assume known contrast settings, fixed intrinsic phase laws and the quasistatic lamination closure. They do not include cost, changes in material chemistry or errors in phase volume.
