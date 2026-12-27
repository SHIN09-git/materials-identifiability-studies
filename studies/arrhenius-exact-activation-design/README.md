# Exact phase-power prediction without a reading at the target

**只测电导率，也能算出目标条件下各相耗散功率占比的最窄区间。** 在固定相分数的标量两相模型中，任意有限组精确读数都可以化为两个一元二次式之比的极值问题。下面的程序用有理数给出端点包围，目标点可以没有读数。

当两相各占一半时，还能在读数未知前选测点。预测比测量区间更强的对比度时，最优测点趋近最近端点。反向外推时，最近端点可以失去最优性。文中的双测点例子把最坏功率占比误差从约 0.006652 降到 0.005655，降幅超过 14%。这是假定读数完全精确的极限设计，两个测点极近，不适合作为有噪实验的直接处方。

The earlier [finite reading certificates](../arrhenius-finite-reading-certificates/README.md) used a moment program for directional data. The [contrast-query formulas](../two-phase-exact-contrast-queries/README.md) give exact worst radii when the local conductivity is supplied. We remove that requirement, give a low-dimensional conditional algorithm for arbitrary known fraction, and solve the external interval design problem at equal fractions.

## 1. Physical quantity and conditional solver

Let $h(x)$ denote normalized effective conductivity, with phases $1,x>0$ and fixed fraction $f$ of phase $x$. The phase's share of total dissipation under imposed macroscopic field is

$$
W(x)=\frac{x h'(x)}{h(x)}=\frac{d\log h}{d\log x},
$$

by differentiating the minimized cell energy. With Arrhenius intrinsic laws the effective local activation energy is the corresponding weighted mean of the two phase barriers. This presumes a fixed geometry and known intrinsic laws. We treat a specified direction in dimension at least two ($d=1$ below), or two-dimensional effective isotropy at every contrast ($d=2$). The index $d$ denotes a coordinate power.

Use $t=(1-\sqrt x)/(1+\sqrt x)$ and $w=t^d$. The [representation and realization argument](../two-phase-exact-contrast-queries/realization.md) writes

$$
h(x)=\sqrt x\,\frac{1+g}{1-g},\qquad
g=t\frac{p+wP(w)}{1+p wP(w)},\qquad p=1-2f ,
$$

where $P$ is real Schur on the disk. Nonunit exact readings determine $P$ at their corresponding nodes. At a node $r$ with value $c$, remove the datum by writing $P=(c+b_r Y)/(1+c b_r Y)$ where $b_r(w)=(w-r)/(1-rw)$ and $Y$ is Schur. Continue with the remaining data, stopping if $|c|=1$ forces a constant.

After these steps the response, at any contrast, is a real fractional-linear function of the last free parameter $Y(w)$. Write it as $(a+bY)/(c+eY)$ with coefficients depending on $x$. Dots denote derivatives with respect to $\log x$. At the target $w_0$ let $y=Y(w_0)\in[-1,1]$. The sharp allowable derivatives are

$$
|Y'(w_0)|\le\frac{1-y^2}{1-w_0^2},
$$

by Schwarz–Pick, with equality from real disk automorphisms or constant signs. Hence the extreme shares are the maximum and minimum over $y\in[-1,1]$ and the two signs of

$$
\frac{(\dot a+\dot b y)(c+e y)-(a+b y)(\dot c+\dot e y)
\ \pm (bc-ae)\dot w_0(1-y^2)/(1-w_0^2)}
{(a+b y)(c+e y)} .
$$

All coefficients here are evaluated at the target. Both numerator and denominator are at most quadratic. The denominator is positive, since the factors arising from the Schur recursion are nonvanishing at real interior contrast and $h>0$. If a boundary datum forced a unique parameter, just differentiate that response. Unit target contrast always gives $f$.

The real inner extremizers have laminate realizations by the cited construction. Continuous interpolation of the free real value and allowed derivative gives every intermediate share in closure. The algorithm [share.py](share.py) propagates the two linear polynomials and their derivatives. For a trial upper value $m$ it checks whether the numerator minus $m$ times the denominator has nonpositive maximum, using endpoints and the quadratic vertex. Bisection on $[0,1]$ gives rational enclosures of both extrema of width at most $2^{-\mathrm{bits}}$.

### Example with unequal fractions

```python
from fractions import Fraction as F
from share import share_boxes

# Entries are (t, h). The physical contrasts are 1/4, 1/9 and 1/25.
data = [(F(1,3), F(65,96)), (F(1,2), F(193,345)), (F(2,3), F(81,185))]
low, high = share_boxes(data, F(3,4), F(1,3), 1, bits=90)
print(float(low[0]), float(high[1]))
```

For these synthetic directional readings and target $x_0=1/49$, the share ranges from approximately **0.19953613 to 0.36476107**. Thus the phase with fraction $1/3$ cannot dissipate the majority of power in any compatible model. The analytic algorithm covers arbitrary known $0<f<1$. The following design theorem assumes $f=1/2$.

## 2. Exact worst radius at equal fractions

For a nonunit target that is not a measured node or equivalent to one, let

$$
B(w)=\prod_i\frac{w-w_i}{1-w_i w},\qquad
A=t^{d+1}B(w),\quad
a=|\dot A_0|,\quad b=|A_0\dot w_0|/(1-w_0^2).
$$

Use distinct nonzero $w_i$ only, $\dot t=-(1-t^2)/4$ and $\dot w=d t^{d-1}\dot t$. Then the exact minimax absolute error for $W(x_0)$ at these locations, over all possible exact readings, equals

$$
\boxed{\ \max_{0\le y\le1}\ \frac{2[a y+b(1-y^2)]}{1-A_0^2 y^2}\ } .
$$

If the target is measured, use the [anchored formula](../two-phase-exact-contrast-queries/README.md). The derivative expression with a simple zero in $B$ gives the same result.

**Upper bound.** Take two compatible models and form

$$
J(t)=\frac{\sqrt{h_1}-\sqrt{h_2}}{\sqrt{h_1}+\sqrt{h_2}}
=\tanh\!\left(\frac{\log h_1-\log h_2}{4}\right).
$$

Both effective arguments lie between the phase arguments on the slit contrast plane. Hence the ratio of their square roots has positive real part and $J$ is real Schur. The common value and slope at unit contrast force a double zero at $t=0$. In the planar isotropic case $J$ is odd by reciprocity, giving a triple zero. Successive division by $t$, passage to $w$ and removal of measurement zeros give $J=A Y(w)$ with $Y$ real Schur. The half-difference in the desired share is $2\dot J/(1-J^2)$. Schwarz–Pick now gives the displayed upper bound, and the midpoint of compatible shares is a valid estimator.

**Sharpness, also for adaptive selection.** Answer every reading with $\sqrt x$. Given the resulting tuple, take

$$
h_\pm=\sqrt x\,\frac{1\pm A Y}{1\mp A Y}.
$$

These are admissible since the Schur parameters are $\pm B Y$ at $p=0$. At the target take an automorphism with value $y$ and the derivative sign aligning the two contributions to $\dot J$, or the appropriate constant for $y=1$. The candidates attain the half-gap and give exactly the common reports. Thus the smallest radius over fixed schedules is also the deterministic adaptive infimum. This proof uses no continuity of the design rule.

## 3. Choosing all locations

[The optimization proof](design.md) reduces either direction of extrapolation to at most two candidate clusters on a single interval in $w$. A cluster always means a limit of **distinct** probes. Repeating an exact observation adds nothing.

For a stronger target than the band, move all the probes toward the nearest endpoint. In the example $x_0=1/49$ with three fixed readings at $1/4,1/9,1/25$ and $f=1/2$, the worst-case power-share radii are about 0.10780142 in the directional model and 0.06698018 under planar isotropy. Adding one exact reading at $x_0$ reduces these to $1/96$ and $221/39600$ respectively, by [the local-value calculation](../two-phase-exact-contrast-queries/replay.txt).

For a **weaker** target, let $x_0=1/4$ and allow two directional measurements at $x\in[1/81,81/961]$. The optimal common limiting contrast is strictly interior:

| Quantity | Rationally certified interval |
|---|---|
| Optimal cluster $x$ | (0.07085644165706903, 0.07085644165706904) |
| Infimal worst share error | (0.00565524921400729, 0.00565524921400730) |
| Cluster at the nearer endpoint $81/961$ | (0.00665189235844239, 0.00665189235844240) |

The distinct settings $t=0.57954335$ and $0.57954336$ come within $10^{-14}$ of this infimum. They exploit cancellation in the derivative, which is why a design optimized for the value alone can be suboptimal.

## Replay and scope

Run `python -B check.py` on Python 3.10+ with the sibling [contrast module](../two-phase-exact-contrast-queries/contrast.py) in place. [The replay](replay.txt) checks the rational inequalities, compares independent formulas on centered data, and tests anchored, inconsistent, saturated and permuted observations. The model uses exact real measurements and scale-separated closure geometries. The example does not estimate a particular specimen. These AI-assisted results await independent review.
