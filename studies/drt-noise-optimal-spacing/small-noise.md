# Why the two frequencies separate on a cube-root scale

Use the [measurement model and dual norm](README.md). Let $D_0$ be the noiseless width, $s=w_1w_2\ge1$ after inversion, $d=w_2-w_1>0$, $t=d^2$, $b=2s+t$. Write $s_*,E_*,P_*$ for the [certified limiting solution](../drt-global-two-frequency/README.md) and $\Delta=s-s_*$. Its two rows of six alternating contacts give

$$
D_0-E_* \ge \max_{i=0,1}
\frac{A_i+B_i(2s+t)+C_i s^2}{N_i(s,t)}
= \max_i\{r_i\Delta+b_i t\}+O((|\Delta|+t)^2)
$$

near $(s_*,0)$, where $N_i$ is the sum of absolute divided-difference weights times $Q$ in that row. Here $r_i=(2B_i+2s_*C_i)/N_i(s_*,0)$ and $b_i=B_i/N_i(s_*,0)$. The noiseless checker proves $r_0>0>r_1$ and $b_i>0$. The piecewise linear term controls $|\Delta|+t$ from below by a positive multiple. At fixed $t$ its minimum is $Ct$ at $\Delta=\alpha t$ with

$$
\alpha=\frac{b_1-b_0}{r_0-r_1},\qquad
C=\frac{r_0b_1-r_1 b_0}{r_0-r_1}>0.
$$

## A matching first variation

Along $\Delta=\alpha t$, let $\dot Q$ denote the denominator derivative at zero. We seek $P=P_*+tV$ giving signed residual derivative $C$ at all seven contacts. With signs $\sigma_j$ and the same convention at infinity this requires

$$
V(x_j)=(g_j-\sigma_j E_*)\dot Q(x_j)-\sigma_j C Q_*(x_j).
$$

These seven evaluations have rank five on quartics. The left nullspace is spanned by the two rows $\lambda_j\sigma_j$ extended by a zero at opposite ends, since they are independent and annihilate all quartics. The two compatibility conditions are precisely $r_i\alpha+b_i=C$. A quartic $V$ therefore exists. On each compactified band the residual and its expansion are uniform since the denominators are bounded away from zero in their respective coordinates. Its supremum norm is $E_*+Ct+o(t)$. To see the upper bound, take any sequence of maximizing points as $t\downarrow0$. A subsequence converges to a contact, the limiting residual there is nonzero, and the signed first derivative tends to $C$. The exact seven-contact list matters here.

## The price of subtracting close readings

Let $v$ be the four kernel coefficients of $P/Q$ and $c=P_4/s^2$. Write $U=P_0-c$ and $V_2=P_2-bc$. Then

$$
v_1=\frac{V_2-w_1^2 U}{d(w_1+w_2)},\quad
v_2=U-v_1,\quad
v_3=\frac{P_3-w_1^2 P_1}{w_1 d(w_1+w_2)},\quad
v_4=\frac{w_2^2 P_1-P_3}{w_2 d(w_1+w_2)}.
$$

Along any sequence with $(P,s,t)\to(P_*,s_*,0)$, using $p_1,p_2,p_3$ from $P_*$ gives

$$
d\|v\|_1\longrightarrow
M=\frac{|p_2-2s_* E_*|}{\sqrt{s_*}}+\frac{|p_3-s_*p_1|}{s_*}>0.
$$

The upper construction with $d=k\eta^{1/3}$ therefore has excess at most $(Ck^2+M/k)\eta^{2/3}+o(\eta^{2/3})$ for any constant $k>0$.

## Why no other designs improve the leading order

It suffices to consider pairs within $o(\eta^{2/3})$ of the infimum. By the upper bound they have excess $O(\eta^{2/3})$. The global noiseless exclusion forces $s\to s_*$ and $t\to0$, with literal repeats excluded. Take a minimizing approximant for the noisy norm. Values at five fixed finite points bound its numerator coefficients since $s,b$ stay bounded. Every limit is optimal for the enlarged noiseless space, hence equals $P_*$ by its uniqueness. Thus the cost $\eta\|v\|_1$ is $(M+o(1))\eta/d$. Nonnegativity of this cost and the local two-row bound force $|\Delta|+t=O(\eta^{2/3})$, while $M>0$ forces $d$ to be bounded below by a positive multiple of $\eta^{1/3}$.

Along any subsequence with $d/\eta^{1/3}\to k$, the lower bound on scaled excess is $C k^2+M/k$. Its unique minimizer is $k_*=(M/(2C))^{1/3}$, proving

$$
D_\eta^*=E_*+3 C k_*^2\eta^{2/3}+o(\eta^{2/3}),\quad
d\sim k_*\eta^{1/3},\qquad
s=s_*+\alpha d^2+o(d^2).
$$

The last assertion follows because the two linear lower bounds have strictly opposite slopes, so deviating from $\alpha t$ by a nonvanishing multiple of $t$ incurs a positive leading loss. [asymptotic.py](asymptotic.py) encloses the constants. It uses the same zero-noise certificate and does not infer a rate by fitting sampled results.
