# Exact finite reduction of a continuum of thickness readings

Use the notation of [the main result](README.md). Write $t=y^2\in T=[0,\infty]$ and $K_x(t)=x^2/(x^2+t)$, with $K_x(\infty)=0$. Here $\epsilon\in(0,1/2)$ and $0<a<l<u$. Observing the entire interval $I=[l,u]$ with uniform error cap $\epsilon$ has the same minimax error as a **finite, unique optimal affine rule**. We prove this and bound the number of its distinct nonzero coefficients.

## 1. Duality and support

Write $g(x)=\int K_x(t)\,d\rho(t)$ and take real signed measures. We claim

$$
\begin{aligned}
E_\infty
&=\max\{g(a):\rho(T)=0,\ \|\rho\|_{\rm TV}\le1,\ \|g\|_I\le\epsilon\}\\
&=\min_{c,\lambda}\left[
 \left\|K_a-c-\int_I K_x\,d\lambda(x)\right\|_T
 +\epsilon\|\lambda\|_{\rm TV}\right].
\end{aligned}
$$

Indeed a feasible $\rho$ is half the difference of two probabilities (fill any missing mass equally). Their midpoint data hide the difference over the whole band, so every rule incurs at least $g(a)$ in the worst case. For finite rational-tilt chambers first contract $\rho$ by a factor below one. Then approximate the two laws uniformly in their responses on $I\cup\{a\}$ by finite positive rational tilts. This follows from joint continuity on a compact set, and the strict noise slack preserves feasibility. Take limits as in the [pore construction](../separator-exact-adaptive-thickness/README.md).

For the equality of the two optimization values, the set of pairs $(g|_I,g(a))$ before imposing the noise cap is compact convex in $C(I)\times\mathbb R$ by weak-star compactness and uniform equicontinuity. Denote the maximum in the first line by $D$. Separate this set from $\{(h,v):\|h\|_I<\epsilon,\ v>D\}$. The coefficient of $v$ is nonnegative and cannot vanish because the first set includes zero and $\epsilon>0$. Normalize to one and write the separating functional as $v-\int h\,d\lambda$. Its supremum on the first set is half the oscillation of $K_a-\int K_x\,d\lambda$ on $T$, by taking two point masses. Its infimum on the second is $D-\epsilon\|\lambda\|_{\rm TV}$. Centering the oscillation at $c$ gives the second line and attains it. Weak duality follows by integration. The finite support proved below means the upper rule $c+\int \text{report}\,d\lambda$ works even for nonmeasurable report functions.

The value is strictly between $\epsilon$ and $1/2$. For the lower inequality use
$g(x)=\epsilon+\delta(K_l(t_0)-K_x(t_0))$
with $0<t_0<\infty$ and sufficiently small $\delta>0$. The constant is implemented with mass at zero and any imbalance is corrected at infinity. For the upper inequality use a single weight $0<w<a^2/l^2$ at $l$. The residual $K_a-w K_l$ lies in $[0,1-w]$, and its centered radius plus $w\epsilon$ is below $1/2$.

Fix any optimal primal and dual pair. Equality forces $\lambda$ to live on $|g|=\epsilon$ with sign $g$ there. This set is finite because $g$ is real analytic on the positive axis and $g(a)>\epsilon$. It is nonempty because $E_\infty<1/2$. Thus $\lambda=\sum_{i=1}^N w_i\delta_{x_i}$ at increasingly ordered nodes with $w_i\ne0$. The centered residual

$$
R(t)=K_a(t)-c-\sum_{i=1}^N w_i K_{x_i}(t)
$$

is a nonconstant rational function by its pole at $-a^2$. Now $\rho$ is supported on the finite set $|R|=\|R\|_T$, with sign $R$ and total variation one. Let $M$ be its support size and $J$ the number of atoms in $(0,\infty)$. We have $J\ge1$, since $g$ is nonconstant.

## 2. A zero count and alternation

For ordered positive $r_i$, the number of distinct positive zeros of a nontrivial sum $\sum_i c_i/(v+r_i)^2$ is at most the number of sign changes of its nonzero coefficients. Here is a proof.

First the matrix $((v_i+r_j)^{-p})$ has positive determinant for any equally long strictly increasing positive lists, $p>0$. A sum of $m$ such functions has at most $m-1$ distinct zeros. Multiply by $(v+r_1)^p$ and differentiate. Removing a positive common factor gives a sum with one fewer term and exponent $p+1$, so Rolle's theorem gives the assertion inductively. Thus the determinant never vanishes. Its sign is positive by letting the $v_i$ coalesce in order. The derivative rows give a Vandermonde in decreasing reciprocals, with the row signs $(-1)^i$ for derivative orders $i=0,1,\ldots$ canceling its sign.

If there were $s+1$ zeros with just $s$ sign changes, take those zeros as rows. Choose $s$ intermediate column positions, one strictly inside each sign-change gap in the $r_i$. The determinant with these fixed columns and a final variable column at $r_i$ changes sign precisely at the chosen positions. Its values weighted by $c_i$ therefore sum to a nonzero number. Expansion along the last column instead gives zero, a contradiction.

Apply this to $R'(t)$. There are at least $J$ zeros because every interior supporting atom is at an extremum. Thus $J$ is at most the sign-change count of $(1,-w_1,\ldots,-w_N)$, in particular $J\le N$. Meanwhile $g$ differentiated with respect to $x^2$ is a combination of the same kernels with $J$ terms, so it has at most $J-1$ stationary points on the positive axis.

For $N\ge2$, at least $N-2$ stationary points come from interior reading locations. If two consecutive coefficients had the same sign, the equal values of $g$ give one more stationary point between them. This would force $J\ge N$ while the sign-change count for $R'$ would be at most $N-1$. Hence signs alternate. If the first coefficient were negative, $g(a)>\epsilon$, $g(x_1)=-\epsilon$ and $g(x_2)=\epsilon$ require an extra stationary point strictly between $a$ and $x_2$ by the mean-value theorem, with the same contradiction. For $N=1$ the fact $J\ge1$ already forces a positive sign.

Also $x_1=l$. Otherwise at least $N-1$ locations are stationary, including $x_1$ if it is interior. Some $x\in(l,x_1)$ has $g(x)<\epsilon=g(x_1)$ by analyticity. Since $g(a)>\epsilon$, this gives a further stationary point strictly before $x_1$, impossible. This reasoning includes $N=1$ with $x_1=u$.

## 3. Uniqueness of the optimal affine rule

If two optimal rules exist, average them. Their signs at any shared node agree by the same primal maximizer. Thus the average uses the union of their supports. Apply section 2 to that union of size $N$. Its alternation gives at least $N-1$ zeros of $g$ on the positive axis. As a rational function of $x^2$, $g$ has at most $M-2$ positive zeros. Indeed, in $g/x^2$ the finite atoms give simple fractions, and the leading numerator coefficient cancels by zero total mass if infinity is absent. Hence $M\ge N+1$. Also $J\ge N-1$ for $N\ge2$.

Normalize each centered residual by its own positive sup norm. Their difference vanishes on all $M$ supporting atoms of $\rho$, and to order at least two on the $J$ interior ones. After clearing the common denominator of degree $N+1$, the numerator has degree at most $N+1$. A zero at infinity counts by reducing that degree. Since $M+J\ge N+2$ (also for $N=1$), the difference is identically zero. Comparing residues at $-a^2$ fixes the same scale, and the remaining residues and constant fix the same rule.

The same duality works with any finite permitted subset of $I$. Thus any fixed schedule achieving the continuous minimax value, even with nonlinear postprocessing, must include every node of this rule. This uniqueness argument concerns the affine coefficients and the indispensable **fixed** locations. It does not assert uniqueness of estimators on all report vectors.

## 4. A nonasymptotic count bound

For any profile $f(z)$, write $A(z)=f(z)/z$ in the right half-plane. It averages $1/(z\pm i\sqrt t)$ with paired signs (zero function at infinity). Cauchy–Schwarz gives
$\Re A\ge(\Re z)|A|^2$. Except for the identically zero case $A$ has positive real part, so $R_f=1/A-z$ has nonnegative real part. Therefore for $h>0$

$$
S_h[f]=\frac{h-R_f}{h+R_f}
=\frac{h f-z(1-f)}{h f+z(1-f)}
$$

is real Schur, meaning analytic and bounded by one in the right half-plane, real on the positive axis. Use $S_h[0]=-1$. On the real interval the derivative in $f$ is $2hx/(hf+x(1-f))^2$, between $2\min(h/x,x/h)$ and $2\max(h/x,x/h)$.

Take $h=\sqrt{lu}$ and $H=(S_h[f_+]-S_h[f_-])/2$ for the two laws representing $\rho$. Then $H$ is real Schur, alternates in sign on the $N$ locations, and $|H(x_i)|\ge 2\sqrt{l/u}\,\epsilon$. Choose a real zero in each successive gap. Dividing $H$ by the corresponding $N-1$ half-plane Blaschke factors leaves another Schur function by Schwarz's lemma. Thus the product has alternating values at these locations of magnitude at least $2\sqrt{l/u}\,\epsilon$.

No product of that degree can have strictly smaller sup norm than this last bound. After clearing denominators the difference of two equally oriented degree-$j$ products has odd numerator of degree at most $2j-1$. Strict alternation would give $j$ positive zeros, their negatives and zero. For $j=0$ use the empty product. Consequently

$$
m_{N-1}(l,u)\ \ge\ 2\sqrt{l/u}\,\epsilon.
$$

The [rational checker](check.py) uses trial products to upper-bound $m_k(1/2,1)$ by less than $\sqrt2\,10^{-k}$ for $k=3,4,5,6$. As $m_j$ is nonincreasing in $j$, this proves $N\le k$ in each case. The [earlier adaptive lower bounds](../separator-noisy-continuous-optimum/necessity.md) show that $k-1$ readings cannot even reach $1.01 E_\infty$. Hence **exactly** $k$ are necessary and sufficient for $E_\infty$, including deterministic adaptive strategies.
