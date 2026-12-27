# Optimizing the exact external activation design

Use [the fixed-schedule formula](README.md), with $f=1/2$ and $n\ge1$. By reflecting the directional disk if necessary take the target coordinate $w_0>0$. In the isotropic case it is already positive. Suppose the available nondegenerate closed interval of $w$ lies strictly to one side of $w_0$ and inside $(-1,1)$, with isotropic coordinates nonnegative. An isolated zero coordinate inside the interval is uninformative and can be avoided by a limit.

Let $p=(d+1)/d$ in this proof only, and define

$$
\lambda_0=-\log w_0,\quad
\lambda_i=-\log\left|\frac{w_0-w_i}{1-w_i w_0}\right|,\quad
c=\frac{|\dot w_0|}{1-w_0^2},\quad
\ell=p\lambda_0+\sum_i\lambda_i,\qquad r=e^{-\ell}.
$$

Put $T_0=p\sinh\lambda_0$ and
$T=T_0+\sum_i\operatorname{sign}(w_0-w_i)\sinh\lambda_i$.
The absolute product at the target is $r$. Differentiating its log gives $a=2cr|T|$ and $b=cr$ in [the radius formula](README.md), using
$(1-w_0^2)b'_{w_i}(w_0)=1-b_{w_i}(w_0)^2$.
Thus minimize

$$
\mathcal E(\ell,T)=2cr\max_{0\le y\le1}
  \frac{1+2|T|y-y^2}{1-r^2 y^2}.
$$

The infimum can be taken over $n$ continuous coordinates in the log-distance interval $[L,U]$, including coincidences. Such values are limits of distinct informative coordinates by continuity of the formula with all $n$ factors present. Any shorter design can be extended by distinct probes without increasing error, so deliberately wasting a reading cannot improve the infimum.

The derivative of the maximand in $y$ has sign
$|T|(1+r^2y^2)-(1-r^2)y$. Thus the maximizing $y$ equals one if $|T|\ge\tanh\ell$ and otherwise is the unique $y\in[0,1)$ satisfying

$$
|T|=\frac{(1-r^2)y}{1+r^2y^2}.
$$

In the first case $\mathcal E=2c|T|/\sinh\ell$. In the second case $\mathcal E=2cr(1+|T|y)$, understood as the value after maximizing.

## 1. Target beyond the stronger end

If every $w_i<w_0$, then $T\ge\ell>\tanh\ell$, so $y=1$. The derivative of $T/\sinh\ell$ in each $\lambda_i$, multiplied by $\sinh^2\ell$, is

$$
\sinh(\ell-\lambda_i)-(T-\sinh\lambda_i)\cosh\ell<0 .
$$

Indeed $T-\sinh\lambda_i\ge\ell-\lambda_i>0$. Therefore the infimum uses $\lambda_i=U$, the nearest endpoint, for every $i$. This sign condition on the oriented coordinates, rather than the order of physical $x$, is what is needed.

## 2. Target on the weaker side

Now every $w_i>w_0$. Hold $S=\sum_i\sinh\lambda_i$ fixed. Then $T=T_0-S$ is fixed. The error decreases strictly with $\ell$ for fixed $T$, directly from the maximand including its leading factor. By concavity of $\operatorname{arsinh}$ the largest possible $\ell$ occurs at a common
$\lambda=\operatorname{arsinh}(S/n)$, which belongs to $[L,U]$.

For this common coordinate use $\ell=p\lambda_0+n\lambda$ and $H=n\sinh\lambda-T_0=-T$. The optimal $\lambda$ is found by comparing just two candidates:

1. The unique positive solution $\lambda_c$ of
   $$
   n\sinh\lambda_c-T_0=\frac{\sinh(p\lambda_0+n\lambda_c)}
   {\cosh(p\lambda_0+(n+1)\lambda_c)}
   $$
   projected onto $[L,U]$.
2. $U$, the nearest-endpoint cluster.

### Proof of the two-candidate rule

While $H\le0$ the error decreases, since $|T|$ falls and $\ell$ rises. With $0<H<\tanh\ell$, differentiate the maximand at its optimizing $y$, treating $y$ as fixed by stationarity. The derivative in $\lambda$ has sign

$$
2\cosh\lambda\,y-(1+y^2).
$$

Indeed after clearing positive factors the expression before using stationarity is
$2\cosh\lambda\,y(1-r^2y^2)-(1+2Hy-y^2)(1+r^2y^2)$.
In $0<y<1$ the sign switches from negative to positive precisely at $y=e^{-\lambda}$. Substitution into the stationary equation gives
$H=\sinh\ell/\cosh(\ell+\lambda)$.
The difference of left and right sides starts negative at zero, tends to infinity and has derivative

$$
n\cosh\lambda-
\frac{n\cosh\lambda-\sinh\ell\,\sinh(\ell+\lambda)}
{\cosh^2(\ell+\lambda)}>0 .
$$

Thus there is a unique crossing, inside the stationary regime because the right-hand side lies strictly between zero and $\tanh\ell$ at positive $\lambda$. The transition to $H\ge\tanh\ell$ occurs only once since $H-\tanh\ell$ is strictly increasing.

In that final regime the error is $2cH/\sinh\ell$. Its derivative has the **opposite** sign to
$H-\cosh\lambda\tanh\ell$, which increases strictly because its derivative is
$\tanh\ell\,(n\cosh\lambda\tanh\ell-\sinh\lambda)>0$.
It starts negative at the transition. Hence this regime contains no interior minimum. Combining the regimes gives exactly the two-candidate comparison, allowing a tie.

## 3. Rational certificate in the example

For $t_0=w_0=1/3$, $n=2$, $p=2$, the allowed $t$ interval is $[11/20,4/5]$. Let $q=e^{-\lambda}$, so $q\in[13/49,7/11]$. The physical location follows from $t=(1+3q)/(3+q)$ and $x=((1-t)/(1+t))^2$. Here

$$
r=q^2/9,\quad H=1/q-q-8/3,\quad c=1/4.
$$

The interior critical equation is
$H=q(1-r^2)/(1+r^2q^2)$.
[check.py](check.py) brackets the root by rational sign tests, bounds $\mathcal E=r(1+Hq)/2$ there, and compares it to the other candidate through a quadratic inequality. A final check evaluates the fixed-schedule formula at two distinct finite settings and independently recovers the same uncertainty from [the conditional solver](share.py) on the common reports.
