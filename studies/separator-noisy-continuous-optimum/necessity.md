# Why one fewer reading fails, even with adaptation

This proves the query-count lower bounds in the [main table](README.md). It uses the real Schur class $\mathcal S$ of analytic functions mapping the open right half-plane to the closed unit disk and taking real values on its positive diameter. The elementary proof below includes the finite extremal facts it needs. For context on the connection between bounded analytic recovery and finite Blaschke products see [Blaschke products and optimal recovery in H-infinity](https://research.ibm.com/publications/blaschke-products-and-optimal-recovery-in-hlesssupgreater-infinitylesssupgreater).

## 1. A localization lemma for noisy extrapolation

Fix $0<a<l<b\le u$, $\tau\in(0,1)$. For $n$ arbitrary nodes $x_j\in[l,u]$ set

$$
V(X)=\max\{P(a):P\in\mathcal S,\ |P(x_j)|\le\tau\},\qquad V_n=\min_X V(X).
$$

Let $m_n(l,b)$ be the least possible sup norm on $[l,b]$ of a product of $n$ real factors $(r-z)/(r+z)$ with $r>0$. Roots can be projected onto the interval without increasing the absolute product there.

**Lemma.** If $m_n(l,b)>\tau$, every optimal $n$-node configuration has distinct nodes and all its nodes lie in $[l,b)$. A maximizing function for any fixed nonempty configuration is a real-symmetric finite Blaschke product. The minimizing configuration starts at $l$ and its other nodes are interior stationary points of its maximizing product.

### Finite extremizers and differentiation

For distinct real nodes, the feasible real value vectors of $\mathcal S$ form a compact convex body by normal families. Every boundary vector on $r$ points has a unique interpolant, a real-symmetric finite Blaschke product of degree at most $r-1$. To see this, remove one value $w=P(s)$ at a time. If $|w|=1$ the function is constant. Otherwise

$$
P_1(z)=\frac{P(z)-w}{1-wP(z)}\frac{z+s}{z-s}
$$

is Schur by Schwarz's lemma, and the step is reversible with arbitrary Schur remainder. If every step is strict, the same recursion works in a neighborhood of the value vector, contradicting boundary membership. Back-substitution from the first saturated step gives uniqueness and the degree bound. Coincident data locations may first be deduplicated.

For any fixed distinct tuple the unconstrained linear support function

$$
h(X,q)=\max_{P\in\mathcal S}\left[P(a)-\sum_jq_j P(x_j)\right]
$$

has a unique maximizing function. Any maximizer is a boundary interpolant by the nonzero coefficient at $a$. If two maximizers existed, their average would also be a finite inner function. Equality in the disk triangle inequality on the imaginary boundary then forces the two rational functions to coincide.

Finite-dimensional convex duality gives $V(X)=\min_q[h(X,q)+\tau\sum|q_j|]$. There is no gap because the zero function satisfies strict box inequalities and the value set is compact convex. The minimizing $q$ stays bounded since $h\ge0$ and $q=0$ costs one. This representation also gives continuity at collisions, by uniform continuity of evaluation over the compact real interval for the unit Schur ball. A global minimizing tuple and coefficients exist. For a minimizing $q$ the maximizing constrained function also maximizes $h$ and has $P(x_j)=\tau\,\mathrm{sign}(q_j)$ whenever $q_j\ne0$. In particular the constrained maximizer is unique. At distinct locations the derivative of $h$ in $x_j$ is $-q_j P'(x_j)$. Indeed bound the difference quotient using the old and new maximizers. By compactness, uniqueness and local uniform convergence of analytic derivatives both bounds have the same limit.

### No wasted nodes

Any nonconstant real-symmetric half-plane Blaschke product of degree $d$ can be written $\pm p(z)/p(-z)$ with $p$ real monic, all roots strictly in the right half-plane. Its positive real stationary points number at most $d-1$ counting multiplicity, since the numerator of its derivative is even of degree at most $2d-2$. Its absolute value on the positive axis dominates a real-factor product of degree $d$. Each complex zero $\alpha$ can be replaced by $|\alpha|$ because

$$
\left|\frac{x-\alpha}{x+\bar\alpha}\right|\ge
\left|\frac{x-|\alpha|}{x+|\alpha|}\right|\quad(x>0).
$$

Also $m_j(l,b)\ge m_n(l,b)$ for $j\le n$, by appending factors.

The best $n-1$ readings have a unique maximizing product of degree at most $n-1$ (for no readings use the constant one). This product exceeds $\tau$ in magnitude somewhere in $[l,b]$. Adding such a reading strictly lowers its maximum by compactness and uniqueness. Consequently no optimal $n$-tuple repeats a location and no optimal dual coefficient vanishes, since omitting either would preserve the best value. The maximizing function is nonconstant and has $P(a)>\tau$, using the feasible comparison $\tau+\delta(l-z)/(l+z)$ for small positive $\delta$.

### The endpoint argument

Every interior node is stationary by the derivative formula. At $l$ we have $q_jP'(l)\le0$ if that endpoint is used, and at $u$ we have $q_jP'(u)\ge0$. Write $d\le n$ for the degree. If $d<n$, the stationary count forces both endpoints to be present and all stationary points to be the $n-2$ interior nodes. Monotonicity between them gives $|P|\le\tau$ on the whole interval, impossible by the product bound. Therefore $d=n$.

Order the nodes increasingly. The signs of the coefficients must alternate starting positive. Indeed, perturb the real monic polynomial $p$ by any polynomial of degree below $n$. Its roots remain in the open half-plane for small perturbations. The tangent variations of $P$ span all odd polynomials through degree $2n-1$ divided by $p(-z)^2$. The numerator map is injective by coprimality of $p(z),p(-z)$, and both spaces have dimension $n$. The functional defining $h$ annihilates these variations at its maximum. At the ordered positive locations $a,x_1,\ldots,x_n$ the resulting matrix is a Vandermonde matrix in squared locations with positive column scalings. Its one-dimensional null vector alternates in sign by the divided-difference identity. Hence $(1,-q_1,\ldots,-q_n)$ alternates, proving the assertion.

Both endpoints cannot occur. Otherwise the $n$ alternating values $\pm\tau$ give derivative samples of alternating signs by the mean-value theorem, one in each open gap, starting negative. Between consecutive samples there must be an odd total multiplicity of derivative zeros, including their shared stationary node. The budget $n-1$ permits just one simple zero in each such interval because $n-2$ are already required. Between the first endpoint and the first sample, a derivative of the opposite sign would cost two more zeros counting a possible endpoint zero, by the one-sided sign condition. The same holds at the other end. Thus $P$ stays between $\pm\tau$ on every gap, again impossible.

All nodes interior would need $n$ stationary points. If only $u$ were present, all other nodes would be simple stationary points. For $n\ge2$ the descent from $P(a)>\tau$ to $P(x_1)=\tau$ and from there to $P(x_2)=-\tau$ requires a negative derivative somewhere on both sides of that first simple stationary point, with no additional zero available. For $n=1$ descent contradicts the upper-endpoint derivative condition. Only $l$ remains. Now the $n-1$ interior nodes use every stationary point, so $|P|\le\tau$ throughout $[l,x_n]$. This forces $x_n<b$ and proves the lemma.

## 2. Exact arithmetic for each reading budget

Use $a=1/4,l=1/2,u=1$, $\epsilon=10^{-k}$, $n=k-1$ and $\tau=1.9\epsilon$. For each row [necessity.py](necessity.py) lists a short interval $[l,b]$, zeros of a trial product $T$ and interlaced sample locations. At $n+1$ locations the product alternates with magnitudes **above** $\tau$. No other degree-$n$ product can have norm at most $\tau$ there. Otherwise, after clearing denominators the difference gives an odd polynomial of degree at most $2n-1$ with $n$ distinct positive roots, their negatives and zero. This proves the strict hypothesis in the lemma.

Bisection of the logarithmic derivative as in the [exact schedule proof](../separator-exact-adaptive-thickness/README.md) bounds $\|T\|_{[l,b]}\le U$. All optimal nodes lie in that interval, so the Schur test $\tau T/U$ is feasible for them. Every possible $n$-tuple therefore has a maximizing finite product with $P(a)\ge V_n\ge\tau T(a)/U$. The rational script verifies the strict numerical bounds for half that quantity.

## 3. Return to real pore geometries and arbitrary adaptive strategies

Run the proposed protocol on the common report $f_0(x)=x/(x+a)$. Record the chosen nodes, padding with duplicates or arbitrary extra locations if necessary. Choose the signed extremal product $P$ just proved for this fixed tuple. Its value at $a$ is positive. Substitute $\pm P$ for the two signs in the [positive profile construction](../separator-exact-adaptive-thickness/README.md),

$$
f_\pm(z)=\frac{z(1\pm P(z))}{z(1\pm P(z))+a(1\mp P(z))}.
$$

That proof applies also to complex conjugate pairs of zeros because $P$ is rational, bounded by one and satisfies $P(-z)=1/P(z)$. At the target the difference is $P(a)$. At each queried point

$$
|f_\pm(x)-f_0(x)|\le
\frac{2ax}{(x+a)^2}\frac{\tau}{1-\tau}
\le\frac{\tau}{2(1-\tau)}<\epsilon.
$$

The strict slack permits approximation by positive rational tilts without upsetting any observation, while retaining the stated strict target lower bound. Thus both finite periodic specimens generate the **same reported adaptive transcript**. No regularity of the decision tree is needed. The maximum point error is at least half their target separation. This argument covers deterministic strategies with bounded adversarial reading errors.
