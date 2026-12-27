# Seven controlled PITT readings nearly attain the all-time minimax limit

**七次读数能估计两种慢过程是否集中在同一批颗粒上。** 以一个固定时间为参照，令 $X=R^2/(15D)$ 表示颗粒内扩散的平均延迟，$V=R/(3k)$ 表示表面反应的平均延迟。二者均以该时间为单位，且都在 $[0.5,1.5]$ 内。考察指标 $S=4\mathbb E[(X-1)(V-1)]$。两者同时高于或同时低于参照值时，乘积为正。均值未知时，这个指标不能直接解释为协方差或相关系数。

在下述受控球形颗粒模型里，每次剩余容量读数的归一化误差不超过 $10^{-4}$。给出的 7 次读数方案，指标绝对误差小于 **0.0595402**。即使能得到所有时刻、所有允许控制下的读数，也无法保证误差小于 **0.0595401**。二者相差不到 $10^{-7}$。该差值只描述方案距模型内最优值有多近，预测误差本身约为 0.06。

The [whole-distribution theorem](../pitt-joint-finite-sampling/README.md) includes a highly noise-sensitive extrapolation. Estimating one prespecified physical functional directly is easier. This result gives a usable affine rule and two opposing populations that bound even unrestricted acquisition in the same deterministic error model.

## Setting and seven-read rule

Assume the [linear spherical PITT model with finite surface reaction](https://www.sciencedirect.com/science/article/pii/S0013468612006068), independent particles, normalized active-volume weights, and a [calibrated common multiplier](../pitt-joint-heterogeneity-control/README.md). Divide both time coordinates above and the read times by a fixed reference time. The control **divides** every surface rate by $q\in[1/4,4]$, so the reaction delay becomes $qV$ and the diffusion delay stays $X$. Neither the weights nor other material parameters change. The occupation law may be any probability on the full square. With $Q(t,q)$ the normalized remaining step deficit, $\int_0^\infty Q(t,q)\,dt=\mathbb E[X+qV]$ by the small-$s$ expansion in the [joint sampling study](../pitt-joint-finite-sampling/README.md). The target uses the unscaled $V$.

| Time $t$ | Inverse multiplier $q$ | Weight |
|---:|---:|---:|
| 1.0354585982 | 0.25 | 25.94680416 |
| 1.1696742036 | 1.0782022610 | −55.60922205 |
| 1.3208265736 | 4 | 23.17702547 |
| 3.0734587714 | 0.25 | 48.02249584 |
| 5.0718555317 | 1.2376150058 | −114.75098752 |
| 9.6696702897 | 4 | 69.93241576 |
| 16.1838109909 | 1.6211335473 | 108.98091128 |

Use the exact decimal values in [design.py](design.py). The table is rounded for reading. Multiply the seven deficits in order by their weights, add $-0.7806242919322524$ and clip to $[-1,1]$. This requires seven scalar readings at **five** settings, three of which are used at a single time. For example, from this directory the standard-library helper accepts a list in row order,

```python
from design import estimate
predicted = estimate([0.3477188661, 0.4806019932, 0.7055748251,
                      0.1120002450, 0.1199771396, 0.1491281374, 0.0099848244])
print(predicted)  # about 0.996874
```

The displayed inputs are synthetic. In [examples.py](examples.py), $X,V$ each take $0.5$ and $1.5$ with equal probabilities. Matching high with high, independent pairing and matching high with low give true scores $+1,0,-1$ and estimates about $0.996874,-0.003860,-1$ after clipping. The marginals alone agree exactly.

## The two bounds

Let each reported deficit differ by at most $\epsilon=10^{-4}$ in absolute value, with no stochastic cancellation. Denote by $\mathcal E_\infty$ the optimal worst-case absolute error for the score from the whole reported surface and by $\mathcal E_7$ that for seven scalar readings with freely chosen times and controls. For deterministic strategies,

$$
0.0595401<\mathcal E_\infty\le\mathcal E_7<0.0595402 .
$$

**Upper.** Write $K(t,q;x,v)$ for the one-particle deficit. The checker bounds the absolute value of the affine rule on this kernel minus $4(x-1)(v-1)$ uniformly on the prior square. Integration gives the identical bound for every law. Add $\epsilon\sum|w_i|$ for reading error, with $\sum|w_i|=446.419862077191895$. Clipping cannot increase error. The [interval proof](certificate.md) checks the residual against $0.0595402-\epsilon\sum|w_i|$, including interpolation and omitted modes.

**Lower.** The eleven signed entries in [design.py](design.py) are normalized so each sign has absolute mass $1/2$, defining $\nu$. Put $b=1.0000002$. The proof verifies

$$
\frac{1}{b}\int 4(x-1)(v-1)\,d\nu>0.0595401,\qquad
\sup_{t\ge0,\ 1/4\le q\le4}\left|\int K(t,q;x,v)\,d\nu\right|< b\,10^{-4}.
$$

Make two genuine probability laws $2\nu^+/b+(1-1/b)\delta_{(1,1)}$ and $2\nu^-/b+(1-1/b)\delta_{(1,1)}$. The midpoint of their complete deficit surfaces is a valid common report. The scores differ by more than twice the lower bound. Any deterministic predictor on this report must therefore incur an absolute error greater than 0.0595401 on at least one law, even with repeated or adaptive queries. This does not establish that seven is the minimum number of readings.

**Setting precision.** The bound still stays below 0.06 if both $|\Delta\log t|$ and $|\Delta\log q|$ are at most $10^{-6}$ in addition to the reading error. The log-time derivative of a positive exponential mixture of unit mass has magnitude at most $1/e<3/8$. For the log-control derivative, the positive quadratic form of the reaction term $B$ satisfies $B\le A$ for the full generator form $A$. Duhamel differentiation gives the integral of $B(e^{-sA}u,e^{-(t-s)A}u)$ over $0<s<t$ for a unit initial vector $u$. Cauchy–Schwarz and $\int_0^t A(e^{-sA}u,e^{-sA}u)\,ds\le1/2$ bound it by $1/2$. Equivalently, first differentiate the pairing of two solutions at different controls in the intermediate time, integrate, divide by the log-control difference and take the limit. The worst extra cost is $(3/8+1/2)10^{-6}\sum|w_i|$. This tolerance is a mathematical sufficient condition, with no assertion of device capability.

## Verification

Use Python 3.11 with `python-flint==0.9.0`. Run `python -B check.py` and `python -B examples.py` from this directory with assertions enabled. The [proof notes](certificate.md) explain the six time panels, spectral tails and continuous estimates. See the [certificate replay](replay.txt) and [synthetic examples](examples.txt). The estimation helper itself requires no third-party packages.

These are conditional model predictions and an AI-assisted computational proof, pending independent review. The method assumes the controls are calibrated and leave diffusion and electrochemical accessibility unchanged. It does not cover a porous electrode with coupled electrolyte transport, errors in the normalization, or an unmodeled response transient. No experimental measurement was carried out.
