# Exact noisy contrast sweeps with three or four scalar readings

**两相各占一半，电导率读数的乘性误差因子不超过 1.001。** 允许在相对电导率 $x\in[1/25,1]$ 测量，预测任意 $0<x_0<1/25$ 的有效电导率和相功率占比。要达到连续测量的最优最坏误差，固定方向模型最少需要 **4 次**，二维全对比度各向同性模型最少需要 **3 次**。两个预测量可以共用同一组测点。少测一次，即使根据前面的结果选择新测点，也达不到连续测量的最优误差。

这里的电导率按对数绝对误差评价，换算后给出乘性误差因子。功率占比用绝对误差评价。证明假设对比度设置准确、材料几何不变、两相体积分数精确已知，不涉及实际样品测试。

## Models and sharp count

The local phase coefficients are $1$ and $x$. Each occupies half the volume. Let $h(x)$ be the effective conductivity in a fixed direction ($d=1$), or the two-dimensional scalar effective response under isotropy at all contrasts ($d=2$). The class is the quasistatic lamination closure. A report $y$ satisfies $h(x)/Q\le y\le Qh(x)$ with $Q>1$. Repetition need not reduce noise. Estimate $\log h(x_0)$ and $W(x_0)=x_0 h'(x_0)/h(x_0)$ under worst absolute error.

For **any** measured range $[X,1]$ and $0<x_0<X$ put
$t=(1-\sqrt x)/(1+\sqrt x)$, $w=t^d$, $S=t(X)^d$, $\beta=(d+1)/d$, $\tau=(Q-1)/(Q+1)$. The exact number of effective readings needed for the continuous limit is the least nonnegative integer $j$ satisfying

$$
\min_{z_i\in[0,S]}\max_{w\in[0,S]}
w^\beta\prod_{i=1}^j\left|\frac{w-z_i}{1-wz_i}\right|\ \le\ \tau .
$$

An optimal schedule uses the alternating contacts of a constrained analytic function. The $z_i$ in the count test are **not** the measurement settings. [The proof](proof.md) also shows why this exact count is the same for either observable and remains necessary under deterministic adaptation. It combines [simultaneous interval envelopes](../two-phase-interval-envelopes/README.md) with bounded analytic interpolation.

## A certified design for $Q=1001/1000$, $X=1/25$

Use $x=((1-t)/(1+t))^2$. The first $t$ is exact and the others are rounded to ten decimal places.

| Model | Measurement settings in $t$, strongest first |
|---|---|
| Fixed direction | $2/3$, 0.6174798155, 0.4709710078, 0.2319009363 |
| Planar isotropic | $2/3$, 0.6134851379, 0.4340155245 |

| Model | Target $x_0$ | Optimal conductivity factor | Optimal share radius |
|---|---:|---:|---:|
| Fixed direction | $1/49$ | 1.0303962463 | 0.0806597342 |
| Fixed direction | $1/81$ | 1.0932690054 | 0.1575307930 |
| Planar isotropic | $1/49$ | 1.0281174590 | 0.0746789579 |
| Planar isotropic | $1/81$ | 1.0866415557 | 0.1484462697 |

The factor is the exponential of the minimax absolute log error. For instance the first row means the predicted conductivity is between the true response divided by 1.03039625 and the true response times that factor. The share radius is in units of the fraction of total dissipation. The increase in error at $1/81$ quantifies the added extrapolation risk for these same measurements. [Exact rational enclosures](replay.txt) give the values to within $10^{-18}$. At the two listed targets the rounded settings add less than $10^{-16}$ to either quantity in the table. This comparison concerns the computation, not instrument accuracy.

### Prediction with actual reports

The [interval solver](../two-phase-interval-envelopes/envelopes.py) gives both response curves for arbitrary consistent reports at the rounded settings. Take the geometric mean of compatible conductivity endpoints and the arithmetic mean of share endpoints:

```python
from fractions import Fraction as F
from math import sqrt
from check import Q, rounded_rule, envelopes

d = 1
ts, _ = rounded_rule(d)
reports = [(1-t)/(1+t) for t in ts]  # replace with positive rational reports
rows = [(t,y/Q,y*Q) for t,y in zip(ts, reports, strict=True)]
lower, upper = envelopes(rows, F(1,2), d)
hmin, wmax = lower.evaluate(F(3,4))    # x0 = 1/49
hmax, wmin = upper.evaluate(F(3,4))
print(sqrt(hmin*hmax), float((wmin+wmax)/2))
```

## How the finite numbers are certified

For a real disk product $B(w)=\prod_i(w-z_i)/(1-wz_i)$ write $A(t)=t^{d+1} B(t^d)$. Search for roots and contacts satisfying $A(t_i)=(-1)^i\tau$, with indices from zero, $t_0=2/3$, and the remaining contacts stationary. The roots are in **$w$** and the contacts in **$t$**. A negative last root is allowed for this constrained maximizer, distinct from the projected unweighted factors in the count test.

[check.py](check.py) starts from decimal rational centers of these unknowns, not an asserted optimizer. Its square system $F$ consists of the alternating equations and the vanishing of the logarithmic derivative in $w$ at interior contacts:

$$
L(w)=\frac\beta w+\sum_i\left(\frac{1}{w-z_i}+\frac{z_i}{1-wz_i}\right).
$$

Let $C$ be the exact inverse Jacobian at the center $v$. A rational interval calculation on the closed sup-norm box of radius $10^{-24}$ around $v$ proves $\|I-CF'\|_\infty<1/2$ throughout and $\|CF(v)\|_\infty<10^{-24}/4$. Thus $y\mapsto y-CF(y)$ is a contraction into the box and the equations have a solution there.

The checker verifies one negative root and interlacing of the others with the ordered contacts. The log derivative $L$ is strictly decreasing in every open gap because $|z_i(w-z_i)|<1-wz_i$ there. Thus each interior contact is the only absolute maximum in its gap. Above the last positive zero in increasing order, every term $(1-z_i^2)/((w-z_i)(1-wz_i))$ is positive, so the outer endpoint is the maximum. This proves the bound over the whole measured interval including zero. The alternating contacts and the degree prove optimality and the minimum count directly by [sections 2–3](proof.md).

At a stronger target the centered pair has conductivity factor $(1+A)/(1-A)$ and share radius

$$
\frac{(1-t^2)A\,d\,t^{d-1} L(t^d)}{2(1-A^2)}.
$$

The same interval box encloses these quantities. Separately, the code evaluates the rounded fixed schedule by the exact interval solver on the worst centered reports $\sqrt x$. It checks the multiplicative symmetry, complementary shares, and the full difference from the certified continuum limits.

Run `python -B check.py` on Python 3.10+ with the sibling interval and contrast modules. Only the standard library is used. This AI-assisted research is pending independent review. The exact physical count pertains to equal fractions and the stated common multiplicative cap. A linear absolute error cap on conductivity is a different design problem.
