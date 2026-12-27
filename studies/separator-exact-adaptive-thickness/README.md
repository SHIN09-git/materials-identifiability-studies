# Exact thickness-query limits for affine separator transport

**任意多个精确厚度读数都有一个简单的最坏误差公式。** 设 $a$ 是要预测的剩余厚度比，$x_i$ 是互不相同的测量厚度比。在固定孔隙率、直通孔面积已知的仿射模型中，相容样品在 $a$ 处的最大归一化导电率差的上确界是

$$
\prod_i \left|\frac{a-x_i}{a+x_i}\right|.
$$

这里使用厚度比本身。若孔隙率为 $A$，直通面积分数为 $H$，孔内电导率为 1，实际最坏绝对预测误差等于该式乘 $(A-H)/2$。在可测厚度区间外预测一个指定厚度时，根据前几次结果临时选择下一厚度也不能降低最坏误差的下确界。

This extends the [positive affine spectrum](../separator-affine-spectral-prediction/README.md), [sharp bounds conditional on two readings](../separator-porosity-two-reading-sharp/README.md) and [finite feasibility test](../separator-affine-multireading-test/README.md). Here the data values are **not** prescribed in advance. We ask how unfavorable they can be for a measurement schedule. For actual compression, changes in pore morphology and connectivity are a separate issue, as in [Lagadec, Zahn and Wood](https://doi.org/10.1149/2.0041809jes).

## Setting

Consider periodic media with an insulating solid, unit liquid conductivity and phase labels transported by a purely affine thickness change. Let $0\le H<A<1$ be known. Write $F(t)$ for through-plane conductivity at squared thickness ratio $t$. For $x>0$ define

$$
f(x)=\frac{F(x^2)-H}{A-H}=\int K_x(y)\,d\mu(y),\qquad
K_x(y)=\frac{x^2}{x^2+y^2}.
$$

Here $y=\sqrt p$ in the earlier spectral measure. Fill unused mass at $y=\infty$ to make $\mu$ a probability. A mass at zero in this residual measure is allowed in the compactified model and will be approximated by positive tilts while keeping $H$ fixed. This distinction matters because a genuinely vertical open column contributes to $H$. If $A=H$ there is nothing to predict.

## 1. A direct predictor for any fixed schedule

Let $B(z)=\prod_i(z-x_i)/(z+x_i)$ over distinct readings and assume $a$ was not read. With $R=\{a,x_1,\ldots,x_n\}$ and $B_{-r}(z)=\prod_{u\in R\setminus\{r\}}(z-u)/(z+u)$, predict

$$
\widehat f(a)=\frac{B(a)}2-B(a)\sum_{i=1}^n\frac{f(x_i)}{B_{-x_i}(x_i)} .
$$

If $a$ was read return its value. The key identity for real $y$ is

$$
\Re\prod_{r\in R}\frac{y-ir}{y+ir}
=1-2\sum_{r\in R}\frac{K_r(y)}{B_{-r}(r)} .
$$

Indeed write the real part as half the sum of the rational product and its reciprocal. Both sides are even, have the same value at infinity and the same residues at $\pm ir$. The left side has magnitude at most one. Integration proves $|\widehat f(a)-f(a)|\le |B(a)|/2$. This also gives the uniform upper bound on a whole curve by applying the formula at each thickness.

## 2. Two positive spectra follow one common history

For **any** reference parameter $h>0$ define

$$
f_\pm(z)=\frac{z(1\pm B(z))}{z(1\pm B(z))+h(1\mp B(z))}.
$$

Both agree with $f_0(z)=z/(z+h)$ at every queried thickness. With $h=a$ their values at the target are $(1\pm B(a))/2$. This proves sharpness once the two functions are admissible.

For $n\ge1$, $|B(z)|<1$ in the open right half-plane. The rational functions
$P_\pm=f_\pm/z=1/[z+h(1\mp B)/(1\pm B)]$
have positive real part there and are odd since $B(-z)=1/B(z)$. Every finite pole must lie on the imaginary axis by oddness. At each such pole, approach through a half-disk on the right. A pole of order at least two would give a negative real part in some direction, and a simple pole must have positive real residue by the same angular test. For real positive $z$ we have $0<zP_\pm(z)<1$, so they are strictly proper. Combining conjugate poles gives

$$
P_\pm(z)=m_0/z+\sum_j m_j z/(z^2+y_j^2),\qquad
m_j\ge0,\quad m_0+\sum_jm_j\le1,
$$

with the last inequality from the limit of $zP_\pm(z)$ at positive infinity. Fill any missing mass at infinity. For zero queries take the constant profiles 0 and 1. This argument constructs the witnesses without assuming a sign-changing pore measure.

## 3. Exact measurements on actual periodic pores

The supremum is unchanged if residual spectra must be finite mixtures of **positive rational** tilts. First the common data vector at distinct nodes is interior to the moment hull. Indeed $f_0$ corresponds to the full-support density $2h/[\pi(h^2+y^2)]$ on $y>0$, by partial fractions. A supporting hyperplane at its vector would give an affine combination of the kernels that is one-signed and integrates to zero. It would vanish identically, impossible by the distinct poles and the constant term at infinity. Thus a small ball about the data vector lies in the convex hull of finitely many positive rational-tilt vectors. To see this, inscribe a simplex around the vector inside the hull, then approximate its vertices by finite rational-tilt mixtures.

Approximate either witness on the nodes and target by such a finite mixture. If its data error in norm is $e>0$, mix it with weight $\sqrt e$ of a correcting mixture. The required correcting vector is only $(1-\sqrt e)\sqrt e$ from the reference data and hence available for all sufficiently small $e$. If $e=0$ no correction is needed. The target change tends to zero while every measured value is exactly the reference value. Thus even discontinuous choices based on exact readings follow the same history.

For realization choose any internal pore fraction $\theta$ strictly between $A$ and one. Use disjoint parallel chambers in a transverse coordinate, separated by insulating walls. Allocate width $H/\theta$ to a vertical stripe chamber and width $(A-H)m_j/\theta$ to each tilted pore class, with the remaining $1-A/\theta$ available for walls. In the other horizontal coordinate and the vertical coordinate use periodic stripes parallel to $(y_j,1)$, with fraction $\theta$ in each class. A rational slope permits exactly periodic stripes. Positive tilt crosses at least one solid gap along every vertical line in that chamber. Upon compression the pore tangent becomes $(y_j,x)$, giving projection factor $K_x(y_j)$.

For clarity, in each chamber project the vertical unit vector onto the layer tangent in pore. Its normal component can be canceled there by a periodic one-dimensional corrector whose derivative is compensated in the solid. The projected current in pore and zero outside is divergence-free, tangent to all insulating boundaries, and realizes that energy. The correctors can be joined through the finite insulating walls. This proves equality in the through-plane variational problem. Pair the two opposite tilts at equal width to make mixed entries vanish for a zero-transverse-current experiment as well. Both specimens have the prescribed $A,H$. This construction does not impose a finite minimum pore feature or bicontinuity.

## 4. Adaptive readings and optimal fixed schedules

For an exterior target $a$ and an allowed nondegenerate compact interval $I=[l,u]\subset(0,1]$, let $r$ be the nearest endpoint to $a$. The infimum of worst absolute error in $f(a)$ over deterministic strategies with at most $n$ exact readings is

$$
\frac12\left|\frac{a-r}{a+r}\right|^n.
$$

Run a proposed strategy on $x/(x+a)$ and record the distinct queried nodes. Sections 2–3 force this same transcript, while every factor of $|B(a)|$ is at least the one at $r$. Clustering $n$ distinct fixed nodes toward $r$ attains the infimum in the limit. For $n>1$ no actual finite schedule attains it on the reference path because duplicate exact readings add no information. The interval must stay away from the target for this statement. Close readings can amplify noise strongly.

For predicting the **whole** interval $I$ in sup norm with a fixed schedule, the best normalized error is $\tfrac12\min\|B\|_I$. No outside node helps, since projection onto the interval reduces each absolute factor. This is the classical Zolotarev product problem. See [Danczul, Hofreither and Schöberl, equations 21–26 and Theorem 3](https://arxiv.org/pdf/2103.13068). In modulus notation the optimal nodes are $u\,\mathrm{dn}((2j-1)K(k)/(2n),k)$ for $k=\sqrt{1-(l/u)^2}$, $1\le j\le n$. For the interval $[1/4,1]$ this gives

| Exact readings | Best worst compatible width in $f$ |
|---:|---:|
| 1 | 0.33333333 |
| 2 | 0.05572809 |
| 3 | 0.00930244 |
| 5 | 0.000259204 |
| 8 | 0.00000120562 |

The [rational verification](bands.py) does not rely on an elliptic-function library. It encloses all peaks of each proposed rational product by bisection of the strictly decreasing logarithmic derivative between consecutive zeros. The two exterior maxima are at the endpoints. The smallest alternating peak magnitude lower-bounds the best possible sup norm. Otherwise subtract the two rational products after clearing their positive denominators. The resulting odd polynomial of degree at most $2n-1$ would have at least $n$ distinct positive roots, their negatives and zero. The largest peak gives the upper bound. [Enclosures](bands.txt) refer to the full optimum, allowing all positive nodes.

For the whole-interval adaptive problem, use one reference $h=\sqrt{lu}$ and the same two profiles. At any target $a$ their absolute gap is
$4ah |B(a)|/[(a+h)^2-(a-h)^2 B(a)^2]$.
Thus even the adaptive minimax error is at least $4h l/(l+h)^2$ times the optimal fixed-design error. This factor is $8/9$ on the tabulated interval. This comparison leaves the exact whole-curve adaptive constant open.

## Example and replay

With readings at $1/2,1$ and target $1/4$, the predictor is $1/10+(9/5)f(1/2)-f(1)$. For data $2/3,4/5$ the target can approach both $2/5$ and $3/5$. The checker builds two finite mixtures with three rational positive tilts each, exactly matching the data and separating the target by more than $0.199999999$.

Run `python -B check.py` and `python -B bands.py` here on Python 3.10+. Both use standard-library rational arithmetic. The [first replay](replay.txt) checks the residual and witness identities at sample inputs and the explicit finite construction. These are AI-assisted mathematical research notes pending independent review. There is no inference that a laboratory membrane preserves labels or tolerates any stated compression.
