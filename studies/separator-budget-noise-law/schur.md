# The bounded analytic problem, including its finite saturation threshold

Let $\mathcal S$ denote the unit ball of real-symmetric analytic functions in the open right half-plane, bounded in absolute value by one. Fix $0<a<l<u$. For $X=(x_1,\ldots,x_n)\in[l,u]^n$ and $0<\tau<1$, put

$$
V(X)=\max_{P\in\mathcal S,\ |P(x_i)|\le\tau} P(a),\qquad
V_n(\tau)=\min_X V(X).
$$

Define $V_\infty$ by enforcing the bound throughout $[l,u]$. Write $m_0=1$ and for $j\ge1$

$$
m_j(l,b)=\min_{r_i>0}\max_{l\le x\le b}
\left|\prod_{i=1}^j \frac{r_i-x}{r_i+x}\right|.
$$

The minimum uses roots in $[l,b]$ by projection. It is positive for $b>l$, strictly decreasing to zero in $j$ by adding a fixed root, and continuous and strictly increasing from zero in $b$ for fixed $j$. For the last claim compress the logarithmic interval about $\log l$, moving the minimizing roots along with it. Each nonzero factor shrinks by a uniform ratio below one because it is $\tanh(|\log(r_i/x)|/2)$. Continuity follows by compact rescaling.

Set $n_0=\min\{j:m_j(l,u)\le\tau\}$. The following statements apply to the analytic class. For the separator we use a two-sided comparison, not an identification of the two optimization problems.

1. If $1\le n<n_0$, let $b_n\in(l,u)$ solve $m_n(l,b_n)=\tau$. For the minimizing product $B_{n,b_n}$ on $[l,b_n]$, positive at $a$, we have
   $V_n(\tau)=B_{n,b_n}(a)>V_\infty(\tau)$.
   The optimal nodes are $l$ and its $n-1$ interior stationary points on that shorter interval. These are **extrema**, distinct from the roots used in the explicit rate-optimal interpolation scheme.
2. If $n\ge n_0$, then $V_n=V_\infty$.
3. For any nonempty tuple the maximizing product has only real zeros in $[l,\infty)$. This last fact will also control target derivatives.

## Proof

The compactness, duality, one-sided derivative and alternation arguments in [the localization lemma](../separator-noisy-continuous-optimum/necessity.md) are used here. In particular every nonempty fixed tuple has a unique constrained maximizer, a finite half-plane Blaschke product of degree at most the number of distinct nodes, with $P(a)>\tau$.

To prove statement 3 map to the disk by $w=(z-a)/(z+a)$. A zero $\alpha$ of an inner factor becomes $\xi=w(\alpha)$. Replace $\xi$ by $|\xi|$, keeping the product positive at the center. The modulus at zero is unchanged. For each real $s=w(x_i)\in(0,1)$, the squared modulus of that factor is

$$
1-\frac{(1-s^2)(1-|\xi|^2)}{|1-s\bar\xi|^2},
$$

which cannot increase. Uniqueness therefore forces real nonnegative disk zeros. There is no zero at the center. A corresponding half-plane root strictly below $l$ could be moved to $l$, increasing $P(a)$ while decreasing every constrained modulus. This proves the claim.

For statement 1 the hypothesis of the localization lemma holds with $b=u$. Its proof gives degree $n$, distinct active nodes starting at $l$, the other $n-1$ being simple stationary points, and alternating values beginning at $+\tau$. All positive stationary points have now been used. From the last node onward the product moves monotonically toward the opposite sign and has limiting magnitude one. For $n=1$ this follows from the initial decrease from $P(a)>\tau$. There is a unique subsequent point $b$ with the opposite value of magnitude $\tau$. It must occur before $u$ since otherwise the whole interval would have norm at most $\tau$, contradicting $m_n(l,u)>\tau$.

This gives $n+1$ alternating contacts on $[l,b]$ and one real root in each gap. It is the unique minimizer there. Indeed the numerator of the difference from another product, after clearing positive denominators, is $xQ(x^2)$ with $\deg Q\le n-1$. If the competitor had norm at most $\tau$, then $Q$ at the squared contact points would have alternating weak signs. Its divided difference of order $n$ vanishes and each summand has the same weak sign. Thus all values vanish and so does $Q$. It follows that $b=b_n$. The maximizing product violates the bound beyond $b_n$, so by uniqueness and compactness $V_n>V_\infty$.

For statement 2 it suffices to treat $n=n_0$. Suppose $V_n>V_\infty$. A maximizing function for an optimal $(n-1)$-tuple must then violate the band condition somewhere. Adding such a point strictly improves its objective by uniqueness and compactness, also for the zero-tuple whose maximizer is one. Thus no node is redundant and every optimal dual coefficient is nonzero. The endpoint argument of the localization lemma now applies with just one change. Whenever it concludes $|P|\le\tau$ on the whole interval, that contradicts our assumption $V_n>V_\infty$ directly. In detail, degree below $n$ would force both endpoints with monotonicity between successive nodes. For degree $n$, the tangent-space sign argument forces alternation. Including both endpoints again bounds the whole interval by the stationary-point count and endpoint derivative signs. Using only $u$ as an endpoint is impossible by the initial descent, and all-interior would require too many stationary points. We are left with $l$ and $n-1$ stationary points. The next opposite contact must again lie at $b<u$ by the alleged violation. This implies $m_n(l,u)>m_n(l,b)=\tau$, impossible by definition of $n_0$.

## Realization as scalar recovery

For a real Schur unknown with bounded additive errors, the best deterministic $n$-reading worst error in its value at $a$ is precisely $V_n$. A fixed optimal design and the midpoint of compatible values suffice, since half a difference of compatible functions is a feasible Schur function for the homogeneous constraints. Conversely answer zero along any adaptive protocol and then take the maximizing product and its negative. No regularity of the protocol is needed.

At zero noise use distinct nodes and Schwarz's lemma after dividing out each real zero. The best value is the infimum $((l-a)/(l+a))^n$, approached by clustering. The minimum at positive noise and this zero-noise infimum should be distinguished.
