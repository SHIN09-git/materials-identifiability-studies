# How many thickness measurements can replace a noisy continuum?

**含噪连续测量的最优误差可以用有限次固定测量达到。** 对指定的外推厚度和误差上限，最优仿射预测公式唯一，第一次有效测量放在离预测点最近的区间端点。若可测厚度比是 $[1/2,1]$，预测点是 $1/4$，测量绝对误差上限为 $10^{-3},10^{-4},10^{-5},10^{-6}$ 时，达到连续最优值最少分别要测 **3、4、5、6 次**。这比[此前的 1% 近似结果](../separator-noisy-continuous-optimum/README.md)更强。最优公式的存在性是严格结论，前文给出的有限小数测点仍按近似方案使用。

误差上限每降低一个数量级，长期平均增加约 0.938 次测量。这个斜率不等于每降低一档都恰好加一次。若测量次数不足，本文还给出由读数误差和次数共同决定的预测误差量级。所有结果限于已知孔隙率、直通面积和仿射压缩规律的模型，未用实验样品验证。

## Problem

Keep the [affine separator model and realizations](../separator-exact-adaptive-thickness/README.md). Pore conductivity is one, the solid is insulating, and $x$ is the remaining thickness ratio. Normalize through-plane conductivity $F$ by known porosity $A$ and straight-through area $H$, $0\le H<A<1$:

$$
f(x)=\frac{F(x^2)-H}{A-H}=\int_{[0,\infty]}\frac{x^2}{x^2+t}\,d\mu(t).
$$

Here $\mu$ is a probability on squared slopes. Infinite slope uses zero kernel. Each of at most $n$ measurements on $[l,u]$ has absolute error at most $\epsilon$, with arbitrary dependence. The goal is to estimate $f(a)$ for $0<a<l<u\le1$. Let $E_n$ denote the infimal worst absolute error allowing deterministic adaptive designs. Let $E_\infty$ use all allowed thicknesses. In conductivity units multiply errors by $A-H$ and likewise convert the measurement cap before using the result.

## 1. Exact reduction and four sharp counts

For $0<\epsilon<1/2$ a unique optimal affine rule on the band exists. Its nonzero weights alternate in sign, starting positive at $l$ in increasing location order. The count $N$ of these locations satisfies

$$
m_{N-1}(l,u)\ge 2\sqrt{l/u}\,\epsilon,\qquad
m_j(l,u)=\min_{r_i>0}\max_{x\in[l,u]}
\left|\prod_{i=1}^j\frac{r_i-x}{r_i+x}\right|.
$$

Any fixed schedule attaining $E_\infty$ must include these locations. This follows from [duality, a zero count for the squared Cauchy kernel, and an analytic transformation of positive pore laws](finite.md). No assumption that the optimal affine formula is the noiseless one is required.

For $a=1/4,l=1/2,u=1$, combine [exact rational upper tests on the required count](replay.txt) with the [adaptive lower tests](../separator-noisy-continuous-optimum/necessity.md):

| Cap | Minimum for $E_\infty$, allowing adaptation | $E_\infty$ to 8 decimal places | With one fewer reading |
|---:|---:|---:|---:|
| $10^{-3}$ | 3 | 0.05944436 | > 0.0738 |
| $10^{-4}$ | 4 | 0.02871801 | > 0.0336 |
| $10^{-5}$ | 5 | 0.01395563 | > 0.0157 |
| $10^{-6}$ | 6 | 0.00680836 | > 0.0074 |

The table proves existence of exact designs of these sizes. For actual computations use the [previously certified decimal settings](../separator-noisy-continuous-optimum/check.py) whose error is within $10^{-14}$ of the optimum. The precision refers to the optimization problem, not to a laboratory prediction.

## 2. Joint law for arbitrary budgets

Write $L=\log(1/\epsilon)$ using natural logarithms. With $m=(l/b)^2$ and elliptic integrals in **parameter** notation define

$$
\kappa(b)=\frac{\pi K(m)}{K(1-m)},\qquad
\gamma(b)=\frac{\pi F(\arcsin(a/l)\mid m)}{K(1-m)},\quad
\omega=\frac{\gamma(u)}{\kappa(u)},\qquad n_*=\frac{L}{\kappa(u)} .
$$

Uniformly for all $n\ge1$ as $\epsilon\downarrow0$,

$$
E_n\asymp e^{-D(n,L)},\qquad
D(n,L)=
\begin{cases}
n\gamma(\beta),\quad\kappa(\beta)=L/n, & n<n_*,\\
L\omega,& n\ge n_*.
\end{cases}
$$

Here $\asymp$ means two positive multiplicative bounds depending only on $a,l,u$. This does not give an exact leading prefactor. For $n<n_*$ the unique $\beta\in(l,u)$ gives a **shortened** design interval $[l,\beta]$. For $n/L\to0$ the per-reading log gain in the exponent tends to $\log((l+a)/(l-a))$, consistent with [exact readings](../separator-exact-adaptive-thickness/README.md). For $n\ge n_*$ the error scale is $\epsilon^\omega$, also the full-band scale.

In particular, for some $0<c<C$ depending only on the geometry,

$$
c\exp(c(n_*-n)_+)\ \le\ E_n/E_\infty\
\le C\exp(C(n_*-n)_+).
$$

The lower bound follows from the uniformly positive pre-saturation slope proved in [the rate calculation](products.md). Thus even a fixed-factor approximation to the continuous optimum needs $n\ge n_*-O(1)$, with the additive constant depending on that factor. Conversely the exact count bound in section 1 and $m_j(l,u)\le C_0 e^{-j\kappa(u)}$ give $N\le n_*+O(1)$. **The minimum count to reach the exact optimum is $L/\kappa(u)+O(1)$ even with adaptation.** The same holds for any fixed relative tolerance. For the table geometry $\omega\simeq0.31406111$, $\kappa(u)\simeq2.45578600$, and $\log(10)/\kappa(u)\simeq0.93761635$.

## 3. Why the positive spectrum has this rate

Let $V_n(\tau)$ be the optimal homogeneous bound on the target value of a real Schur function given $n$ locations where its modulus is at most $\tau$. The [finite analytic result](schur.md) computes it below the exact saturation threshold, and [uniform product estimates](products.md) yield $V_n(\epsilon)\asymp e^{-D(n,L)}$. To transfer the result,

$$
\tfrac12 V_n(\epsilon)\ \le E_n\ \le (u/a)V_n(\epsilon).
$$

For the lower bound answer the reference $f_0(x)=x/(x+a)$ along any adaptive transcript. For its final tuple take a maximizing finite Blaschke product $P$ in the analytic problem and form

$$
f_\pm(z)=\frac{z(1\pm P(z))}{z(1\pm P(z))+a(1\mp P(z))}.
$$

These are positive profiles by the [rational pole argument](../separator-exact-adaptive-thickness/README.md). They differ by $P(a)$ at the target, and at each queried point their deviation from the common answer is at most $x|P(x)|/(x+a)<\epsilon$. This strict slack allows actual finite chambers as before. For the upper bound use an optimal fixed Schur design. Map two compatible profiles by $S_a$ from [section 4 of the finite reduction](finite.md). Half the difference is Schur, at most $(2u/a)\epsilon$ at the nodes, and equals the profile difference at the target. Divide it by $2u/a$, then take the midpoint of compatible target values. This proves the comparison. Alternatively the explicit design below achieves the same rate.

## 4. Reproducible designs and limits

[design.py](design.py) uses the $n$ Zolotarev roots on $[l,\beta]$ below $n_*$, and $\lceil n_*\rceil$ roots on $[l,u]$ above. It returns the [noiseless affine weights](../separator-exact-adaptive-thickness/README.md), the noise gain and the corresponding worst-error upper bound. The root derivative estimate in [products.md](products.md) gives an upper bound $C B(a)(1+\epsilon e^{k\kappa(b)})$ for $k$ selected roots on $[l,b]$, of the required order. This simple prescription is for the rate, not the exact finite optimum. Across an integer change in design size its upper bound can rise. Earlier designs remain available when the budget increases.

```python
import mpmath as mp
from design import rule, predict

mp.mp.dps = 80
d = rule(".25", ".5", "1", "1e-4", 4)
print(d["xs"], d["upper"])
reports = [x/(x+mp.mpf(".25")) for x in d["xs"]]  # synthetic reference
print(predict(d, reports))
```

Run `python -B check.py` for the rational count bounds (standard library, Python 3.10+). Run `python -B design.py` for [numerical stress tests](design.txt) with `mpmath`. They test equioscillation, extreme noise directions and different count regimes. The latter tests use finite precision. The proofs do not depend on their rounding. [The derivative extension](products.md) also gives the exact additional powers of the useful reading count for fixed-order derivatives of bounded analytic functions. Those derivative estimates require a separate physical transfer for any new observable.

These are AI-assisted research notes pending independent review. The model assumes exact thickness settings and no connectivity changes, no positive minimum pore size, and adversarial bounded errors. It does not cover sampling costs with a minimum spacing or noise reduced by repeated averaging.
