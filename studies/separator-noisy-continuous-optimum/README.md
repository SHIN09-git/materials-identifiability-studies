# Three to six thickness readings attain the noisy affine separator limit within 1%

**预测隔膜压到原厚度的 25% 后还能导多少电。** 只允许在剩余厚度比 50% 至 100% 时测量，读数按下文归一化。每次绝对误差不超过万分之一时，4 次读数可把最坏预测误差控制在 0.0287181 以内。若只测 3 次，即使根据前次结果调整厚度，最坏误差仍超过 0.0336。当读数误差上限分别为 $10^{-3},10^{-4},10^{-5},10^{-6}$ 时，要达到全区间连续测量最优误差的 1.01 倍以内，最少分别需要 **3、4、5、6 次**。

The [noiseless product formula](../separator-exact-adaptive-thickness/README.md) recommends clustering exact readings at the nearer endpoint. Here the measurements have bounded additive error. The optimal tradeoff is resolved at four specified error caps by an upper rule, a physical pair for **all** allowed thicknesses, and a separate lower bound for one fewer reading. This is a model calculation with no experimental data.

## Model and results

The separator has unit-conducting pores, insulating solid, known porosity $A$ and straight-through area $H$ with $0\le H<A<1$. Phase labels and intrinsic conductivity stay fixed under affine compression. Write $x$ for the remaining thickness ratio. Predict the response
$f(x)=(F(x^2)-H)/(A-H)$ at $a=1/4$, where $F$ is through-plane conductivity. The positive spectrum gives $f(x)=\int x^2/(x^2+y^2)\,d\mu(y)$ for a probability measure, with any unused budget at infinity. Each report at $x\in[1/2,1]$ differs from $f(x)$ by at most $\epsilon$. There is no independence assumption. The absolute error in conductivity units is the reported error in $f$ multiplied by $A-H$.

Let $E_\infty$ be the infimal worst-case point error with access to the whole noisy band. The $k$-read rule and $E_\infty$ both lie strictly within the same numerical interval in each row. The final column is a separate impossibility result.

| Error cap $\epsilon$ | $k$ | Thickness ratios for the rule, rounded | Interval containing $E_\infty$ and the rule's worst error | Every deterministic protocol with at most $k-1$ readings |
|---:|---:|---|---|---:|
| $10^{-3}$ | 3 | 0.5, 0.620497, 1 | (0.05944436301224, 0.05944436301225) | > 0.0738 |
| $10^{-4}$ | 4 | 0.5, 0.566055, 0.769853, 1 | (0.02871801224232, 0.02871801224233) | > 0.0336 |
| $10^{-5}$ | 5 | 0.5, 0.541635, 0.668131, 0.865653, 1 | (0.01395562571988, 0.01395562571989) | > 0.0157 |
| $10^{-6}$ | 6 | 0.5, 0.528624, 0.614997, 0.755279, 0.917286, 1 | (0.00680835996082, 0.00680835996083) | > 0.0074 |

The narrow intervals quantify the optimization accuracy under the specified assumptions. They are not the uncertainty of an individual predicted conductivity. All thresholds use the exact decimals in [check.py](check.py). No intermediate error levels or universal count per decade are asserted.

## How to use the rule

From this directory use `rule(k)` with the cap $10^{-k}$ in the table. The reading locations are in increasing thickness order. For example,

```python
from check import rule
from fractions import Fraction as F

ratios, offset, weights = rule(4)
# Substitute the four normalized measured values in this order.
reports = [x/(x+F(1,4)) for x in ratios]  # illustrative synthetic curve
estimate = offset + sum(w*z for w,z in zip(weights, reports, strict=True))
print(float(estimate))
```

For $k=4$ the offset is about 0.019742 and the weights are about $(26.98735,-38.92210,18.37413,-5.47886)$. Opposite signs are important. With correct thickness settings the noiseless approximation error is bounded by the absolute offset. Add $\epsilon$ times the sum of absolute weights for measurement noise. This follows directly from the rational residual identity in the [preceding study](../separator-exact-adaptive-thickness/README.md). Exact settings are assumed. If each setting shifts by at most $\delta$ in log thickness, a separate upper allowance is $(\delta/2)\sum|w_i|$ since $|dK_x/d\log x|\le1/2$. The nominal count theorem does not account for such shifts.

## Lower bound for every noisy thickness in the interval

For each schedule the code gives $k+2$ strictly positive rational tilts $y_j$ and solves for signed coefficients $\rho_j$. It enforces
$\sum\rho_j=0$, $\sum(-1)^j\rho_j=1$, and
$\sum_j \rho_j K_{x_i}(y_j)=(-1)^i\epsilon$
with indices starting at zero. It checks the alternating signs, hence $\sum|\rho_j|=1$.

Set $s=1-10^{-16}$. Form two laws with weights $2s\rho_j^+$ and $2s\rho_j^-$, adding the same mass $1-s$ at tilt one to each. Their half-difference in response is $s\sum_j\rho_j K_x(y_j)$. Substituting $t=x^2$, clear the positive denominator $Q=\prod_j(t+y_j^2)$ and write $P=Q\sum_j\rho_j t/(t+y_j^2)$. The checker proves both $\epsilon Q\pm sP>0$ over the **entire** interval $[1/4,1]$ in $t$ by rational Bernstein coefficients and bisection. Every child interval is covered. Integer scaling in the midpoint recursion is positive, preserving signs.

Consequently the midpoint of the two curves is a possible noisy report at every accessible thickness, including any repeat or adaptive query. Half the target difference lower-bounds the worst prediction error. Both laws can be made by [finite periodic chambers with identical porosity and straight area](../separator-exact-adaptive-thickness/README.md). Their extreme slopes and arbitrarily thin walls are allowed by the model. No lower bound on feature size is assumed.

The schedules came from minimizing the explicit noiseless error plus the noise amplification over the interior settings. Near extrema of the noiseless residual gave trial tilts for the lower construction. All final inequalities are independent of solver status. The upper and lower results avoid any inference from a discretized thickness grid.

## Why the count is sharp

[The localization proof and adaptive adversary](necessity.md) show why **one fewer reading** cannot reach the same performance. The proof uses a real bounded analytic interpolation problem as an intermediate lower bound and converts the result back to positive pore spectra. [necessity.py](necessity.py) verifies its finite inequalities by exact rational products. The last column exceeds $1.01$ times the upper endpoint in every row, whereas the proposed rule is within $10^{-14}$ of the all-data limit.

## Replay and limits

Use Python 3.10+ with assertions enabled. Run `python -B check.py` for the [continuous certificates](replay.txt) and `python -B necessity.py` for the [count checks](necessity.txt). Only the standard library is required. This AI-assisted study is pending independent review. The assumptions exclude location-dependent pore damage, changing electrolyte properties and errors in the porosity normalization. The target thickness is deliberately far outside the observed band. The calculation does not recommend that amount of compression for any real separator.
