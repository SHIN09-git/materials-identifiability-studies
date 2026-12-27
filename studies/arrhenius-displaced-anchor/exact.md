# Exact placement formulas at half volume

Take equal fractions, $w=t^d$, $t=(1-\sqrt x)/(1+\sqrt x)>0$, with $d=1$ for directional data and $d=2$ for planar isotropic data. Let $0<w_0<1$ be the target, with all $n$ regular probes in a fixed nondegenerate interval $[w_L,w_U]$ satisfying $0\le w_L<w_U<w_0$. The $n$ regular readings in this file are exact. At zero use limits of positive locations, and interpret clusters as limits of distinct locations.

For a fixed set of distinct positive regular probes define

$$
\begin{aligned}
p&=(d+1)/d,\quad c=|\dot w_0|/(1-w_0^2),\quad \lambda_0=-\log w_0,\\
\lambda_i&=-\log\frac{w_0-w_i}{1-w_0 w_i},\quad
\ell=p\lambda_0+\sum_i\lambda_i,\qquad
T=p\sinh\lambda_0+\sum_i\sinh\lambda_i,\qquad A=e^{-\ell}.
\end{aligned}
$$

Dots denote derivatives with respect to $\log x$. Here $T\ge\ell>0$. The [exact share formula](../arrhenius-exact-activation-design/README.md) gives

$$
2cA\max_{0\le y\le1}\frac{1+2Ty-y^2}{1-A^2 y^2}.
$$

It follows by writing the half-difference coordinate $J=\tanh((\log h_1-\log h_2)/4)$ as $t^{d+1}$ times the product of reading zeros and a free real Schur function of $w$, with $y$ the magnitude of its target value. Opposite extremal choices share the reports $\sqrt x$, so adaptive choice gives no lower infimum than fixed design.

## 1. An imperfect reading exactly at the target

For a local multiplicative cap $Q_0$ write $\tau_0=(Q_0-1)/(Q_0+1)$. This adds the constraint $Ay\le\tau_0$. It is sufficient as well as necessary, since the centered extremal pair has that same local deviation in $J$ coordinates. The maximand is increasing for $y\le1$ because $T>\tanh\ell$. Thus substitute

$$
y=\min(1,\tau_0/A).
$$

For a fixed sum of the regular $\lambda_i$, minimizing the bound requires the smallest $T$. By convexity of $\sinh$ this uses a common $\lambda$, interpreted by a limiting cluster. Write $q=e^{-\lambda}$ with attainable interval $[q_{\min},q_{\max}]$, where the nearest endpoint gives $q_{\min}$. For $\tau_0=0$ the answer is $2cA$ and one uses $q_{\min}$. Otherwise compare just

$$
q_{\min},\qquad
\operatorname{clamp}_{[q_{\min},q_{\max}]}
\left(\frac{\tau_0}{w_0^p}\right)^{1/(n+1)} .
$$

Indeed when $A\le\tau_0$ the radius is the unanchored one, decreasing in $\lambda$ by the [strong-target derivative calculation](../arrhenius-exact-activation-design/design.md). When $A>\tau_0$ it is

$$
\frac{2c}{1-\tau_0^2}\left(A-\frac{\tau_0^2}{A}+2\tau_0 T\right),
$$

whose derivative in $\lambda$ has sign $2\tau_0\cosh\lambda-A-\tau_0^2/A$. This changes from negative to positive at $q=\tau_0/A$ as $\lambda$ increases, giving the second candidate. The crossover to the unanchored expression cannot create an extra minimum.

For $d=1,t_0=3/4$, three exact regular measurements in $0\le t\le2/3$ and $Q_0=10009/9991$, the second candidate gives $q=1/5$, a limiting cluster at $x=9/196$. Its error is $916500/99999919$ compared with $2863969/299999757$ at the usual nearest endpoint. The natural choice of regular settings can thus change even when the additional instrument stays at the target.

## 2. One movable exact probe

Allow one extra exact reading on the **stronger** side $w_s>w_0$. Write
$q=(w_s-w_0)/(1-w_sw_0)=e^{-\lambda}$.
The same fixed-design formula applies after the replacements

$$
\ell\longmapsto\ell+\lambda,\qquad
T\longmapsto |T-\sinh\lambda| .
$$

At $q=0$ the limiting error is $2cA$, the exact on-target value. The unconstrained minimizing offset is the unique root $q\in(0,1)$ of

$$
\frac{1/q-q}{2}-T
=q\,\frac{1-A^2q^2}{1+A^2q^4}.
$$

For a restricted offset interval project this root onto it. Indeed the [weaker-side calculation](../arrhenius-exact-activation-design/design.md) with one moving factor and fixed positive base terms $\ell,T$ gives a unique minimum in the interior-Schur-value regime. After switching to the endpoint regime the radius increases with $\lambda$: the derivative sign is that of $\cosh\lambda\tanh(\ell+\lambda)-\sinh\lambda+T>0$. Before $\sinh\lambda=T$ increasing $\lambda$ strictly lowers the radius. At the minimizing root the free Schur value has magnitude $q$ and the radius equals
$2cAq[1+q(\sinh\lambda-T)]$.
An exact probe on the weaker side can do no better than an exact probe at the target by the strong-target monotonicity.

For unrestricted stronger locations, the joint optimum over regular probes still takes every regular $\lambda_i$ to its largest allowed value. To see this, start at the optimizing extra location. Increasing a regular $\lambda_i$ raises both $T$ and $\ell$. Increase the extra $\lambda$ to preserve $\sinh\lambda-T$. The absolute signed sum stays fixed while the product decreases. This improves the radius. This argument concerns the unrestricted offset interval, and also applies if arbitrarily small offsets are allowed and the optimizing offset fits.

With $d=1,t_0=3/4$ and three regular locations tending to $2/3$, the minimizing distance is approximately $0.053117970205$. The share radius is about $0.000069359171$ compared with $1/768$ for an on-target reading. The exact optimizer lies slightly closer to the target than the location giving perfect derivative cancellation $\sinh\lambda=T$. As $n$ increases with the band fixed, $T$ grows linearly in $n$, the best $q$ is asymptotic to $1/(2T)$ and the extra offset removes a further factor of order $n$. The [joint noise law](rates.md) shows when this gain survives errors.
