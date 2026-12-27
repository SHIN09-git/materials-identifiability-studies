# Exact contrast-query radii for two-phase scalar composites

**任意一组精确读数能把预测区间缩短多少？** 在固定相分数的标量两相模型中，最坏情况下，电导率或标量模量的预测半径等于无数据半径乘以下文的距离乘积。测得具体数值后，还可以用有理递推计算该组数据对应的最窄区间。同样的结论适用于任意方向上的单个响应和二维全对比度下的各向同性响应，两者使用不同的距离坐标。

例如两相电导率为 $1,x$，相 $x$ 占 $1/3$。在 $x=1/4,1/9,1/25$ 测量，预测 $x=1/49$。方向性模型中最坏预测半径缩至原来的 $1/27$，二维各向同性模型中缩至原来的 $221/8019$。每种模型都给出了两件达到最坏分歧的层合材料，见[配比与响应函数](laminates.txt)。各向同性指有效张量在所有对比度下都各向同性。构造允许层级尺度分离。

This continues the [finite isotropic contrast problem](../isotropic-viscoelastic-finite-contrast-aliases/README.md), the [previous exact-query rate with an upper polynomial factor](../isotropic-viscoelastic-optimal-exact-query-rate/README.md), [directional activation bounds](../arrhenius-finite-reading-certificates/README.md) and [planar multi-anchor prediction](../arrhenius-planar-multianchor-prediction/README.md). The new comparison here is worst over possible readings at specified locations. The associated conditional solver uses no moment optimization or numerical differentiation.

## 1. Result

Take a fixed two-phase geometry in quasistatic lamination closure. Phase $x$ has known fraction $0<f<1$, the other phase has coefficient one. Write $h(x)$ for the effective scalar response, $x_0\ne1$ for the target, and set

$$
t(x)=\frac{1-\sqrt x}{1+\sqrt x},\qquad w=t^d,\qquad
d=\begin{cases}
1 & \text{fixed direction, dimension at least two},\\
2 & \text{planar effective isotropy for every contrast}.
\end{cases}
$$

Write $t_0=t(x_0), w_0=t_0^d$. Use the distinct nonzero measured $w_i$ to form

$$
D=\prod_i\left|\frac{w_0-w_i}{1-w_0 w_i}\right|.
$$

Discard unit contrasts. Deduplicate reciprocal data only in the isotropic case. At the target define the scalar fractional-linear function

$$
p=1-2f,\quad q(y)=\frac{p+w_0 y}{1+p w_0 y},\qquad
F_0(y)=\sqrt{x_0}\,\frac{1+t_0 q(y)}{1-t_0 q(y)} .
$$

Let $[L,U]$ be the ordered pair of $F_0(-1),F_0(1)$. These are the exact no-data bounds. For $d=1$ they reduce to the harmonic and arithmetic mixture bounds. Put $R=(\sqrt U-\sqrt L)/(\sqrt U+\sqrt L)$.

For exact measurements, the smallest worst absolute error over all estimators, including worst choice of physically possible data, is

| Target | Sharp radius |
|---|---:|
| $h(x_0)$ | $(U-L)D/2$ |
| $\log h(x_0)$ | $2\operatorname{atanh}(RD)$ |
| Isotropic $M=-\log h/(2\alpha)$, $\alpha=(1-x)/(1+x)$ | $\operatorname{atanh}(RD)/\lvert\alpha_0\rvert$ |
| Power share $x_0 h'(x_0)/h(x_0)$ with **one additional exact target value** | $2R\,\lvert\dot w_0\rvert D/(1-w_0^2)$ |

For the last line omit the local value and every equivalent reading from $D$. Here dots mean derivatives with respect to $\log x$, so $\dot w=-d\,t^{d-1}(1-t^2)/4$. At $x_0=1$ the response and power share are already known as $1,f$. If predicting $h$ or $\log h$ at any equivalent measured contrast, $D=0$.

For any nondegenerate allowed interval of $w$ exterior to the target, replace $D$ by the $n$th power of the distance factor at the nearest endpoint. This gives the infimal minimax radius with at most $n$ exact queries, **including deterministic adaptive choices**. If the endpoint is zero it can be approached with nonzero locations. Except for degeneracies, clustering distinct locations is a limiting prescription. It is sensitive to noise. For the normalized isotropic problem on $0\le\alpha^2\le b$ with $\alpha_0^2>b$, this removes the previous $n^2$ gap and determines the finite-$n$ infimum.

## 2. Proof by scalar disk interpolation

The [representation and realization proof](realization.md) shows that all responses are given by $h(x)=F_x(P(w))$, where $F_x$ is the preceding formula evaluated at $x$ instead of $x_0$, and $P$ is a real Schur function on the unit disk. Every finite real inner parameter in the construction gives a rational response with an explicit finite laminate recipe. Nonunit measurements determine $P(w_i)$.

For the first line define
$Y=(2F_0(P)-U-L)/(U-L)$.
For the logarithmic lines instead take

$$
Y=\frac{F_0(P)-\sqrt{UL}}{R(F_0(P)+\sqrt{UL})}.
$$

In both definitions the transformation uses the **fixed target** even when applied to other disk points. It is a real fractional-linear bijection of $[-1,1]$ onto itself, hence a disk automorphism, possibly reversing order on the diameter. The measured values determine $Y(w_i)$ in either coordinate.

Two such Schur functions agreeing on the measured points have half-difference bounded at $w_0$ by $D$, by dividing out disk Blaschke factors. This proves the linear bound. For the logarithmic bound use the stronger statement that their target values in the coordinate $\operatorname{atanh}Y$ have half-diameter at most $\operatorname{atanh}D$. Indeed for common datum $c$ at $v$ write

$$
Y(w)=\frac{c+b_v(w) Y_1(w)}{1+c\,b_v(w)Y_1(w)},
\qquad b_v(w)=\frac{w-v}{1-vw}.
$$

Here $Y_1$ is Schur by Schwarz's lemma. Unit-modulus $c$ forces a constant. Repeat at all nodes. In reverse order each automorphism is a translation in $\operatorname{atanh}$ coordinates. A multiplication by a number of modulus $r<1$ takes a half-diameter $s$ in those coordinates to at most $\operatorname{atanh}(r\tanh s)$. This follows because the derivative of $v\mapsto\operatorname{atanh}(r\tanh v)$ is even and decreasing for $v>0$. It is sharp on a centered interval, including the limit $s\to\infty$. Iteration gives the stronger statement. Apply the same contraction once more by $R$ since $\log F_0(P)=\log\sqrt{UL}+2\operatorname{atanh}(R Y)$.

For equality run the design on the common report $Y\equiv0$ in the appropriate coordinate. Then $Y_\pm=\pm\prod_i b_{w_i}$ give that same transcript and reach the claimed endpoints. The inverse automorphism and [finite realization](realization.md) produce admissible materials. The center report is independent of the schedule, which is essential for the adaptive lower bound. Every distance factor is at least the nearest-endpoint factor, and distinct nodes tending to that endpoint achieve its power in the limit. Midpoints of the compatible target intervals give matching upper rules.

### Local activation with a known target reading

Use the logarithmic coordinate above. Fix $Y(w_0)=c$ from the local measurement. Remove this datum first, giving $Y'(w_0)=(1-c^2)Y_1(w_0)/(1-w_0^2)$. The remaining measurements determine $Y_1$ at their own points. When comparing two target derivatives, explicit dependence of $F_x$ on $x$ cancels because $P(w_0)$ agrees. Thus the conditional half-width of the share is bounded by

$$
\frac{2R|\dot w_0|}{1-w_0^2}
\frac{1-c^2}{1-R^2 c^2}\,D .
$$

The extra ratio is at most one. At $c=0$ take $Y_\pm=\pm b_{w_0}\prod_i b_{w_i}$. They follow the same report, give identical target response, and attain equality. The case $|c|=1$ forces uniqueness.

## 3. Conditional solver and explicit recipes

[contrast.py](contrast.py) implements the exact disk recursion for rational $t$ and measurements, with feasibility checks for contradictions, repeated or reciprocal data and saturated interpolation steps. It gives intervals conditional on actual data, which may be narrower than the worst-case formulas. In this example the directional data have the largest possible interval:

```python
from fractions import Fraction as F
from contrast import predict, budget

nodes = [F(1,3), F(1,2), F(2,3)]  # contrasts 1/4, 1/9, 1/25
data = list(zip(nodes, [F(65,96), F(193,345), F(81,185)]))
print(predict(data, F(3,4), F(1,3), 1))  # 7979/22491 to 1213/3213
print(budget(nodes, F(3,4), F(1,3), 1))  # 256/22491
```

The extremal directional pair is

$$
\frac{510x^3+1841x^2+361x}{1964x^2+741x+7},\qquad
\frac{1157x^2+1281x+34}{420x^2+1931x+121}.
$$

Each uses three parallel blocks of series layers or pure phase. [laminates.py](laminates.py) also constructs the isotropic pair, with five blocks each. It checks the rational functions, fraction, pole and residue signs, measured equalities and target differences. The formulas in [laminates.txt](laminates.txt) are exact. The printed layer weights and fractions are rounded and reproduce the values approximately.

Run `python -B check.py` (standard library, Python 3.10+) for [rational regression tests](replay.txt), including comparison with the [one-reading directional share formula](../arrhenius-one-reading-power-share/README.md). Run `python -B laminates.py` with SymPy for the constructive replay. This AI-assisted research is pending independent review. The computations use model data and separated-scale realizations, with no claim of measured contrast accuracy or finite-resolution fabrication.
