# Uniform estimates, including short design intervals and derivative targets

This supplies the rates in [the main study](README.md). We give the details because a bound with an extra power of the reading count would not determine that count up to a bounded additive error.

## 1. Product data

Use **parameter** notation for elliptic integrals:
$F(\phi\mid m)=\int_0^\phi(1-m\sin^2 t)^{-1/2}dt$ and $K(m)=F(\pi/2\mid m)$. Set $m=(l/b)^2$, $l<b\le u$, and

$$
\kappa(b)=\frac{\pi K(m)}{K(1-m)},\quad
\gamma(b)=\frac{\pi F(\arcsin(a/l)\mid m)}{K(1-m)},\qquad
G=\log\frac{l+a}{l-a}.
$$

Take $\theta_i=(i-1/2)\pi/n$, $v_i=\cos\theta_i$ for $1\le i\le n$. The real minimizing product $B_{n,b}$ for $m_n(l,b)$ has roots

$$
r_i=\chi_b(v_i),\qquad
\chi_b(\cos\theta)=b\,\mathrm{dn}\!\left(\frac{K(1-m)}{\pi}\theta\,\middle|\,1-m\right).
$$

This is the classical Zolotarev product theorem in [Danczul, Hofreither and Schöberl, equations 21–26 and Theorem 3](https://arxiv.org/pdf/2103.13068), with the modulus squared for the parameter convention. Take factors $(r_i-z)/(r_i+z)$. We will use the following uniform estimates, where all constants may depend on the fixed $a,l,u$:

$$
\begin{aligned}
m_n(l,b)&=2\exp(-n\kappa(b)+O(1/n)),\\
B_{n,b}(a)&=\exp(-n\gamma(b)+O(1/n)),\\
|B_{n,b}'(r_i)|&=\frac{2n\exp(-n\kappa(b)+O(1/n))}
{\sin\theta_i\,\chi_b'(v_i)} .
\end{aligned}
$$

These estimates are uniform even as $b\downarrow l$.

### Proof by a regularized midpoint sum

Under uniform $d\theta/\pi$ on $[0,\pi]$, $s=\chi_b(\cos\theta)$ has density

$$
d\nu_b(s)=\frac{b}{K(1-m)}
\frac{ds}{\sqrt{(s^2-l^2)(b^2-s^2)}}.
$$

This follows by setting $s^2=b^2-(b^2-l^2)\sin^2(\phi/2)$ and
$\theta=\pi F(\phi/2\mid 1-m)/K(1-m)$.
Define $U(x)=\int\log((s+x)/|s-x|)\,d\nu_b(s)$. Differentiating gives the integral of $2s/(s^2-x^2)$ against the density, in principal value inside the interval. For interior $x$ the differentiation follows by subtracting the value of the smooth density at $x$ locally before integrating the logarithmic singularity. With $t=s^2$ the remaining integral is the arcsine Cauchy integral. Substituting $t=l^2+(b^2-l^2)\sin^2 v$ and then $\tan v$ gives

$$
U'(x)=
\begin{cases}
\displaystyle\frac{\pi b}{K(1-m)\sqrt{(l^2-x^2)(b^2-x^2)}} & 0<x<l,\\
0 & l<x<b .
\end{cases}
$$

$U$ is continuous at the endpoints by integrability of a log against an inverse square root. Integrating from $U(0)=0$ yields $U(a)=\gamma(b)$ and $U(x)=\kappa(b)$ throughout $[l,b]$.

Write $\chi=\chi_b$. The normalized map $(\chi(v)-l)/(b-l)$ is smooth on $[-1,1]$ with strictly positive derivative, uniformly including $b=l$ by continuation. Indeed the angular change above is smooth with positive derivative and odd local expansions at zero and about the other endpoint. Thus the cosine coordinates extend smoothly at both endpoints. More explicitly,

$$
\frac{\chi'(\cos\theta)}{b-l}=
\frac{b+l}{4s}\frac{\sin\phi}{\sin\theta}\frac{d\phi}{d\theta}
$$

has a smooth strictly positive extension, tending to $1/2$ when $b\downarrow l$. The same angular formulas give jointly bounded derivatives of each fixed order by compactness since $1-m$ stays below one.

Factor the kernel on the band as

$$
\frac{\chi(v)-\chi(t)}{\chi(v)+\chi(t)}
=(v-t)h_b(v,t).
$$

Then $h_b/(b-l)$ is smooth and uniformly positive, including on the diagonal by divided differences. The midpoint sum of $\log h_b(v,\cos\theta)$ differs from $n$ times its angular mean by $O(1/n)$ uniformly in $v,b$ since the constant $\log(b-l)$ contributes no error. The angular mean of $\log|v-\cos\theta|$ is $-\log 2$ for $|v|\le1$, by the cosine difference identity and the integral of $\log|\sin|$. Hence the mean of $\log h_b$ is $\log 2-\kappa(b)$. Using the exact polynomial identity $\prod_i(v-v_i)=2^{1-n}T_n(v)$ gives

$$
|B_{n,b}(\chi(v))|
=2e^{-n\kappa(b)+O(1/n)}|T_n(v)|.
$$

The remaining factor is positive and smooth, so the derivative estimate follows by taking a limit at each zero using $|T'_n(v_i)|=n/\sin\theta_i$. At $a$ no regularization is needed and ordinary midpoint quadrature proves the second estimate.

## 2. Uniform scalar law

For $L=\log(1/\tau)$, define $k_*=L/\kappa(u)$. Write

$$
D(n,L)=
\begin{cases}
n\gamma(\beta),\quad \kappa(\beta)=L/n, & 1\le n<k_* ,\\
L\gamma(u)/\kappa(u),& n\ge k_* .
\end{cases}
$$

The function $\kappa$ decreases strictly from infinity and $\gamma(l+)=G$. As functions of $\kappa$, the values of $\gamma$ are uniformly Lipschitz. Indeed $\gamma$ extends smoothly to $b=l$ from its integral with upper angle below $\pi/2$, and $\kappa'$ never vanishes and tends to $-\infty$ as $b\downarrow l$. To see the last behavior directly, with $d=1-m\downarrow0$ the integral for $K(m)$ near $\pi/2$ is comparable to $\int_0^1(d+t^2)^{-1/2}dt$, while its parameter derivative is comparable to $\int_0^1(d+t^2)^{-3/2}dt$. Thus $\kappa=O(1+|\log d|)$ and $|\kappa'|\gtrsim 1/d$.

We claim $\log V_n(\tau)=-D(n,L)+O(1)$ uniformly for $n\ge1$ and $\tau\downarrow0$. In the unsaturated case of [the exact analytic result](schur.md), $n\kappa(b_n)=L+\log 2+O(1/n)$, so
$\log V_n=-n\gamma(b_n)+O(1/n)$. If $n<k_*$, Lipschitz continuity permits substitution of $\beta$ at a bounded cost. The analytic saturation index $n_0$ satisfies $n_0=k_*+O(1)$ by the product estimates. For any fixed bounded distance of $n$ from $k_*$ the same substitution using $u$ changes the exponent by $O(1)$ whenever $n<n_0$. A uniform lower bound for every $n$ follows by testing the full band with $B_{n_0,u}$, whose norm is at most $\tau$ and whose target log is $-L\gamma(u)/\kappa(u)+O(1)$. Monotonicity using $n_0-1$ supplies the remaining upper bound for all $n\ge n_0$ as $L\to\infty$. This proves the claim, including $n=\infty$.

Before saturation the slope of $D$ in a real-valued budget $n$ is

$$
\gamma-\kappa\frac{\gamma'}{\kappa'}>0 .
$$

In fact $\gamma/\kappa=F(\arcsin(a/l)\mid m)/K(m)$ increases strictly with $b$ and has strictly positive derivative. Differentiation with respect to $m$ weights the angular integrand by $\sin^2 t/[2(1-m\sin^2 t)]$, whose average on the shorter integration interval is strictly smaller than on the full one. Since $m$ decreases with $b$, the ratio increases. The displayed slope tends to $G>0$ as $b\downarrow l$ by the bounds above. It is bounded above and away from zero uniformly. This proves the exponential penalty in the number of missing readings stated in the main result.

## 3. A sampling rule for values and derivatives

For any fixed derivative order $j\ge0$ the deterministic minimax error for recovering $P^{(j)}(a)$ on the real Schur class from $n$ scalar readings with cap $\tau$ is

$$
\asymp (1+\min(n,L))^j\,e^{-D(n,L)} .
$$

Constants depend on $j,a,l,u$, and we take $L$ sufficiently large. For $\tau=0$ replace the expression by $(1+n)^j e^{-nG}$.

For an upper rule below $k_*$ use the $n$ product roots on $[l,\beta]$. Above it use $\lceil k_*\rceil$ roots on $[l,u]$. Call their number $k$ and their upper design endpoint $b$. Work on the unit disk in $w=(z-a)/(z+a)$, and use tildes for functions in that variable. For $w_i=w(r_i)$, the interpolating part is

$$
\widetilde B(w)\sum_i \frac{\mathrm{report}_i}
{(w-w_i)\widetilde B'(w_i)} .
$$

Use the desired derivative after composing back to $z$. For exact values the remainder is $\widetilde B(w)$ times the Cauchy integral of $\widetilde P/\widetilde B$ with the Cauchy kernel, obtained by the residue theorem on a circle enclosing the $w_i$ and $w$. Taking the circle radius to one bounds that integral by $1/(1-|w|)$ since the finite product has unit boundary modulus. On $|w|\le c/k$ with sufficiently small fixed $c$, the $w_i$ stay a fixed distance away and $|\widetilde B(w)|\le C B(a)$ by the log derivatives of the factors. Also $\sum_i1/|\widetilde B'(w_i)|\le C e^{k\kappa(b)}$ by section 1 and the bounded coordinate changes. Thus the total error there is at most

$$
C B(a)(1+\tau e^{k\kappa(b)})\le C' e^{-D(n,L)} .
$$

A circle around $a$ of radius proportional to $1/k$ fits inside that disk in the original coordinate. Cauchy's estimate supplies $C_j k^j$. With zero noise instead choose a shrinking interval with $n|\gamma(b)-G|\le1$. For a compatible-set proof, apply the same estimates to half a difference using zero reports. The estimates also apply if a fixed multiple of the noise cap occurs at the nodes.

For a lower bound answer zero and use the maximizing product from [the analytic lemma](schur.md), or the product on distinct queried nodes when $\tau=0$. Pad any shorter transcript with extra locations to ensure a nonempty tuple. Let $p=P(a)>0$ and write its roots as $s_i\ge l$. The factors of $P(a-t)/p$ have constant term one and coefficient of $t^h$, $h\ge1$, equal to

$$
d_i(s_i+a)^{1-h},\qquad d_i=\frac{2s_i}{s_i^2-a^2}.
$$

This is at least $d_i^h ((l-a)/(2l))^{h-1}$. All terms are positive, and $\sum d_i\ge a^{-1}\log(1/p)$ by $\operatorname{arctanh}(x)\le x/(1-x^2)$. Multiplication and the multinomial formula therefore give
$|P^{(j)}(a)|\ge c_j p(\log(1/p))^j$.
Here $p$ is bounded away from one uniformly by a single observation no farther than $u$ and Schwarz–Pick for small $\tau$. For $p\in[V_n,p_{\max}]$ with $p_{\max}<1$, the last lower bound is at least a fixed positive multiple of $V_n(1+\log(1/V_n))^j$ by minimizing $e^{-s}s^j$ on the corresponding log interval. The zero-noise infimum works the same way. Since $D$ is comparable to $\min(n,L)$, testing the two opposite signs proves the claim.
