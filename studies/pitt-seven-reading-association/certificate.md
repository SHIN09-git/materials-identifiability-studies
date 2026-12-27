# Continuous verification of the seven-read bound

See the [measurement assumptions and minimax argument](README.md). All decimals defining the candidate and witnesses are exact input strings. [Arb real balls](https://python-flint.readthedocs.io/en/latest/arb.html) at 128-bit working precision enclose transcendental quantities. The proof separates approximation error from rounding and from acquisition error.

## Sphere kernel and the two time tails

For one particle put $\beta=5x/(qv)$. The eigenfunctions in the transformed radial coordinate are sines. Their exponents and weights from the [Robin spectrum](../pitt-log-time-sharp-resolution/README.md) are

$$
K=\sum_{k\ge0}w_k e^{-s_k t},\quad
s_k=\alpha_k^2/(15x),\quad
w_k=\frac{6\beta^2}{\alpha_k^2(\alpha_k^2+\beta^2-\beta)},\quad
\alpha_k\cot\alpha_k=1-\beta,\quad k\pi<\alpha_k<(k+1)\pi.
$$

The weights are nonnegative and sum to one by expansion of the initial state. In [sphere.py](sphere.py) a double-precision seed is refined when useful. Acceptance always requires strict endpoint signs within the proper branch. The function $\alpha\cot\alpha$ decreases there since $\sin\alpha\cos\alpha-\alpha<0$. Ordinary floating point choices of mode counts are also checked by inequalities.

Truncating before mode $m$ costs at most $\exp[-(m\pi)^2t/22.5]$. In the upper design and the later three time panels the chosen $m$ makes this at most $e^{-45}$. For the three earlier panels the global weight tail gives the following uniform bound on the signed sum, with $m=300$,

$$
\sum_i|\nu_i|\sum_{k\ge m}w_{ik}
\le \frac{2\sum_i|\nu_i|(20x_i/v_i)^2}
{\pi^4(m-1)^3(1-1/(4m^2\pi^2))}.
$$

Indeed $\beta_i\le20x_i/v_i$, $\beta_i^2-\beta_i\ge-1/4$ and $\sum_{k\ge m}k^{-4}\le1/[3(m-1)^3]$. These tails are used for **node values only**. Interpolation approximates the full kernel.

At $t\le2^{-17}$ the mass-zero sum of deficits has magnitude at most $8t$ since $1-K\le t\sum w_k s_k=t/(qv)$ by the form evaluated on the normalized initial state. At $t\ge128$ it is at most $\exp[-t/(22.5/\pi^2+6)]$. To see this, write the transformed form on functions with $u(0)=0$ as

$$
A(u,u)=\frac{\|u'\|_2^2-|u(1)|^2}{15x}+\frac{|u(1)|^2}{3qv}.
$$

With $h(r)=u(r)-ru(1)$ the first numerator is $\|h'\|_2^2$. Poincaré on the zero-endpoint $h$ gives $\|u\|_2\le\|h'\|_2/\pi+|u(1)|/\sqrt3$. Cauchy–Schwarz yields $\|u\|_2^2\le(15x/\pi^2+qv)A(u,u)$. This proves the exponential estimate. Both tails are below $10^{-4}$.

## Why complex neighborhoods can be used

The full deficit is the matrix element of $e^{-t A}$ on the unit vector $\sqrt3\,r$, with the polarized form above. For one complex parameter $x,v$ or $q$ in its right half-plane and all others real positive, the real parts of both coefficients stay positive. The two nonnegative component forms together control the derivative norm. Thus the forms are closed sectorial and the [holomorphic semigroup theorem](https://arxiv.org/abs/1707.00923) gives a holomorphic response bounded by one at real positive times. For complex time with positive real part and real parameters the spectral sum gives the same bound. We only need **one complex variable at a time**.

For the upper bound map $u\in[-1,1]$ to $1+u/2$ in each prior coordinate. The Bernstein ellipse with parameter $\rho=3.5$ stays in the right half-plane after that map. For either complexified coordinate the target contributes at most $(\rho+\rho^{-1})/2$, since the other coordinate is real. Add the absolute offset and sum of absolute weights to get the bound on the full residual.

For the lower bound set $q=2^{2u}$ and $t=2^{k+2+2z}$ for $u,z\in[-1,1]$ and $k=-17,-13,-9,-5,-1,3$. Each variable separately maps the $\rho=2.5$ ellipse into the right half-plane since $(\rho-1/\rho)\log 2<\pi/2$. Unit total variation gives the analytic bound one. The panels and the two external time tails cover every allowed time and control.

## From finitely many samples to a uniform bound

In either direction use $n$ Chebyshev roots, $\cos((2j+1)\pi/(2n))$. The cardinal interpolation norm is at most $\Lambda=\sqrt{2n-1}$. Indeed the discrete cosine vectors normalized by $1/\sqrt n$ for the constant and $\sqrt{2/n}$ for the other modes are orthonormal. At a real evaluation point the squared norm of the evaluation row is at most $(2n-1)/n$. Cauchy–Schwarz gives the claimed bound.

For an analytic bound $B$ on the ellipse the degree-$(n-1)$ truncation error is at most $2B\rho^{1-n}/(\rho-1)$ by Cauchy's coefficient estimate on the Joukowski circle. Interpolation costs an additional factor $1+\Lambda$. Applying the two interpolations successively and writing $I-I_x I_y=(I-I_x)+I_x(I-I_y)$ gives a total error at most

$$
(1+\Lambda)^2\frac{2B\rho^{1-n}}{\rho-1}+\Lambda^2 e_{\rm node},
$$

where the last term allows the uniform omitted-mode error at sample nodes. All computed truncated values and the two cosine transforms are enclosed by ball arithmetic.

[chebyshev.py](chebyshev.py) checks the interpolant itself on $[0,\pi]^2$. With coefficients $C_{ij}$ in the basis $\cos(i\theta)\cos(j\phi)$, the sum of the two pure second-derivative sup norms is at most $\sum(i^2+j^2)|C_{ij}|$. On a square of angular side $h$ bilinear interpolation from the four corners has error at most $h^2/8$ times this sum, by applying the one-variable linear interpolation bound twice. The maximum absolute corner value plus both margins must pass the requested threshold. On failure all four children are checked. No local maximum search is trusted.

## Candidate search versus proof

A discretized linear program fitted a uniform affine predictor with the component-error penalty. Its dual supplied a signed particle cloud. Alternating searches added large residuals in particle space and large witness differences in time and control. Merging nearby active sites and solving the contact and stationarity equations suggested the seven coefficients and eleven atoms in [design.py](design.py). One computed boundary coordinate just above 1.5 was set to exactly 1.5 and the two signs were normalized separately **before** certification. The checker starts from these final constants. It needs no optimizer, no assumed number of extremal contacts and no approximate dual-feasibility tolerance.
