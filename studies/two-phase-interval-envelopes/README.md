# Two laminates give sharp conductivity and phase-power envelopes beyond every measured contrast

**给定两相体积分数和若干电导率区间，向更强对比度外推时，只需找两件层合材料。** 一件在整个目标范围内同时给出最低电导率和最高相功率占比。另一件给出相反的两个边界。各测点的读数可以是精确值、误差区间或两者混合。每个极值结构在外推时保持不变。

例如两相各占一半，在六个条件下测得的归一化电导率落在几何平均值的 99.9% 至 100.1% 内。方向性模型只需其中四个测点就能确定同样的外推边界，二维全对比度各向同性模型只需三个。下面给出合成算例、精确有理求解器和证明。区间是逐点假设，不能直接代替带相关性约束的统计置信区间。

This extends the [one-anchor planar envelopes](../arrhenius-planar-multianchor-prediction/README.md), the [directional one-anchor prediction](../arrhenius-exact-two-phase-extrapolation/README.md) and the [exact share solver](../arrhenius-exact-activation-design/README.md) to arbitrary finite boxes of measurements. It asks for one pair of physical functions that simultaneously attain multiple kinds of extrema, without choosing a new material for each prediction.

## Result and range

The two phase coefficients are $1$ and $x>0$. The known fraction of the $x$ phase is $0<f<1$. The geometry stays fixed as contrast varies. Define

$$
t=\frac{1-\sqrt x}{1+\sqrt x},\qquad
h(x)=\text{effective scalar response},\qquad
W(x)=\frac{x h'(x)}{h(x)}.
$$

$W$ is the fraction of dissipation in the $x$ phase, or the corresponding intrinsic barrier weight for two Arrhenius conductors. Use one of these settings:

- For one fixed direction in dimension at least two, impose arbitrary positive intervals on $h(x_i)$ and predict at $0<x<\min(1,x_i)$. Inputs may lie on both sides of one. To treat $x>\max(1,x_i)$ exchange the phases, send $x$ to $1/x$ and $h$ to $h/x$, and use fraction $1-f$. Transform back using the complementary power share.
- For two-dimensional effective isotropy at every contrast, first fold reciprocal readings via $h(1/x)=1/h(x)$. Predict at a stronger contrast than every folded reading, i.e. $|t|>\max_i|t_i|$. The formulas and code give $h$ and $W$ on the $x<1$ side. On the reciprocal side $h$ inverts and $W$ is unchanged.

For either setting, feasible data admit two rational curves $h_-,h_+$ in scalar lamination closure such that simultaneously at every stated $x<1$

$$
h_-(x)\le h(x)\le h_+(x),\qquad
W_+(x)\le W(x)\le W_-(x).
$$

Every displayed endpoint is attained by its named curve. The curves can be chosen by enumerating **subsets** of the measurement locations. Sort the selected readings by decreasing $t$ after any folding. Use their lower, upper, lower, … conductivity endpoints for $h_-$ and the reverse for $h_+$. Complete the exact values by the [Schur recursion](../two-phase-exact-contrast-queries/README.md) with terminal sign $-1$ or $+1$ respectively. Discard infeasible completions, testing even the unselected measurements. Keep the least and greatest values at one auxiliary stronger contrast. Each resulting rational response yields a [finite hierarchical laminate recipe](../two-phase-exact-contrast-queries/realization.md) by partial fractions.

[The proof](proof.md) uses a signed Cauchy kernel interpolation identity. It explains why only alternating selections are needed even with unequal fractions, redundant box constraints, exact values and directional contrasts on both sides of one. The result concerns the stronger exterior range. The [weaker-side design example](../arrhenius-exact-activation-design/README.md) illustrates the importance of the order of contrasts.

## Six-reading example

Use $f=1/2$ and $t_i=1/7,1/5,1/4,1/3,1/2,2/3$. The bounds are $[0.999\sqrt{x_i},1.001\sqrt{x_i}]$. The following decimals summarize exact rational evaluations of the two curves per model.

| Model | Target $x$ | Conductivity range | Phase-power range |
|---|---:|---:|---:|
| Directional | $1/49$ | 0.13595621–0.15010852 | 0.37957155–0.62042425 |
| Directional | $1/81$ | 0.09746207–0.12667205 | 0.29513097–0.70486407 |
| Planar isotropic | $1/49$ | 0.13715248–0.14879846 | 0.39825591–0.60175110 |
| Planar isotropic | $1/81$ | 0.09937373–0.12423381 | 0.31799613–0.68201270 |

Keeping just $t=2/3,1/2,1/3,1/7$ in the directional model or $2/3,1/2,1/3$ in the isotropic model gives exactly the same corresponding curves. The fitted contacts are specific to these input boxes. They are not asserted to be universally optimal experimental locations.

```python
from fractions import Fraction as F
from envelopes import envelopes

ts = [F(1,7), F(1,5), F(1,4), F(1,3), F(1,2), F(2,3)]
rows = [(t, F(999,1000)*(1-t)/(1+t), F(1001,1000)*(1-t)/(1+t)) for t in ts]
low_h, high_h = envelopes(rows, fraction=F(1,2), degree=1)
for curve in (low_h, high_h):
    print(curve.contacts)
    print(curve.evaluate(F(3,4)))   # h and W at x=1/49
    print(curve.evaluate(F(4,5)))   # same curve at x=1/81
```

## Validation and limits

Use Python 3.10+ with rational inputs. Run `python -B check.py` here. The standard-library [solver](envelopes.py) uses the sibling [contrast module](../two-phase-exact-contrast-queries/contrast.py). Tests also use the [quadratic solver](../arrhenius-exact-activation-design/share.py). The [replay](replay.txt) covers 40 comparisons of exact and widened boxes, including mixed signs, and checks conflicts, reciprocal folding, saturation and the redundant readings above.

Subset enumeration costs up to $2^{n+1}$ Schur completions after deduplication. It is intended for small exact problems. Physical attainability means separated-scale lamination closure, without a lower bound on feature size. The inputs are illustrative, with no experimental validation. These AI-assisted results await independent review.
