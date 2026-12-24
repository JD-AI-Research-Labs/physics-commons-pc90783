# Sharp superlinear deviations at a single integer

In either ensemble about any [allowed bulk center](bulk.md), let $U=R^2$, $j\ge0$ an integer, $Q=|j-U|$ and $Q/R\to\infty$. Using [the main proof](proof.md) for notation, we have
$$
      -\log P(X(D_R)=j)=(\beta+o(1))J_\pm(U,Q),
                   \qquad \pm=\operatorname{sign}(j-U),         \tag{S1}
$$
for every fixed $\beta>0$, with the particle limit taken first in both limsup and liminf. In particular this covers $j/U\to0$, including any fixed number left inside the disk, and $j/U\to\infty$.

The probability upper bound follows from the corresponding signed tail bounds of the main proof. When $j/U\to0$ use the tail at $(1-\eta)U$ and then let $\eta\downarrow0$, since $J_-(U,U-j)/U^2\to1/8$ by dominated convergence. For the reverse bounds we divide into three cases, which suffice by extraction of subsequences. All particle positions and radii used in tests are relative to the bulk center. The Gibbs energy still uses the original quadratic confinement.

## 1. Comparable squared radius and count

Suppose $\eta U\le j\le C U$, where $\eta>0$ and $C$ are fixed. Fix $\delta>0$ sufficiently small depending on these constants. Use the profiles from §3 of [the main proof](proof.md), with the following minor modification to place the target count exactly at the comparison mean. Write $Z$ for the smoothing variable with a smooth density supported in $(0,1)$, and take
$$
  Q'=\frac{Q}{1-\delta}+\delta Q\,\mathbb E Z,\qquad
  D(u)=(1-\delta)\,\mathbb E D_\pm^{Q'}(u\pm\delta Q Z),
$$
where $D_\pm^{Q'}$ is the ideal profile with $Q'$ in place of $Q$. Then $D(U)=j-U$, $1+D'\ge\delta$, and (6) and (9) hold with constants allowed to depend on $\eta,C$. Indeed $Q'=Q+O(\delta Q)$ and the same estimate away from and near the jump applies. In particular
$$
               J(D)=J_\pm(U,Q)+O(\sqrt\delta\, Q^3/U).           \tag{S2}
$$

Under the tilt $P_D$ take a large fixed $K$ depending on $\delta,\eta,C,\beta$. The comparison mean $\mu(r)=r^2+D(r^2)$ obeys
$$
     \mu(R-K)\le j-\delta K R,\qquad
     \mu(R+K)\ge j+\delta K R .
$$
By (5) and Markov's inequality we can make the probability of
$$
        X(D_{R-K})<j,\qquad X(D_{R+K})\ge j+1                     \tag{S3}
$$
at least $9/10$ for large $R$. The first two factorial densities under this tilt are bounded near the testing region with constants depending on the fixed parameters. This follows exactly as in [linear, §1](linear.md) using the uniform upper bound for the Laplacian of the tilted confinement and the count moments. In particular the expected number of pairs of radii in $[R-K,R+K]$ at distance below $R^{-4}$ is $O_K(R^2 R^{-4})$ with the other fixed parameters understood. Thus with probability tending to one there is no such pair.

We will move a circle of radius $r\in[R-K,R+K]$ to radius $R$. Let $T_r$ add to each radius $u$ the displacement $(R-r)\psi(u-r)$, with $\psi$ a smooth compactly supported profile between zero and one with $\psi(0)=1$ and $K\|\psi'\|_\infty\le1/2$. Angles are fixed. These maps are uniformly bi-Lipschitz, supported in a common fixed-width ring about radius $R$, and have uniformly bounded log Jacobians per moved point. Define the cost for the **original** Gibbs law by
$$
           \Lambda_r=\beta(H_N\circ T_r-H_N)
                               -\sum_i\log\det DT_r(x_i).
$$
We claim, with constants allowed to depend on the fixed parameters, that
$$
                 \mathbb E_{P_D}\sup_{|r-R|\le K}|\Lambda_r|
                               \le C_\delta(R+Q).                \tag{S4}
$$

Here is the bound in detail. We use the remote-field estimate [(15)](linear.md) at a fixed scale, now under $P_D$. In its proof the integrated field of $H=g*(X-b)$ with $b$ the original uniform background has $L^2(P_D)$ norm on unit squares at most $C_\delta(1+Q/R)$. Indeed by [(3)](proof.md) and [bulk, §1](bulk.md), the correction to the field relative to the thermal measure consists of a uniformly bounded logarithmic gradient and the tilt gradient, bounded by $C_\delta Q/R$ by (6). Thus (15) at fixed scale has the same extra factor.

Cover the support ring by $O_\delta(R)$ unit squares. For each square with center $p$ take a smooth cutoff $\chi_p$ zero on $D_L(p)$ and one off $D_{2L}(p)$, where $L$ is a fixed distance much larger than $1+K$ and the support width. In absolute coordinates
$$
              H_p(z)=g*(\chi_p X)(z)+|z|^2/2
$$
has gradient supremum on $D_{L/2}(p)$ bounded in $L^2(P_D)$ by $C_\delta(1+Q/R)$. The background potential cancels the confinement gradient inside the original disk, with only a bounded local cutoff potential gradient left. This also handles displaced bulk centers.

For a moved point $x$ in this square take the increment $H_p(T_r x)-H_p(x)$. The sum of the suprema of these single-point terms costs at most $C_\delta R(1+Q/R)$ in expectation by Cauchy–Schwarz with the square counts. For pairs whose separation is bounded by $4L$, the original increments are uniformly bounded by bi-Lipschitz continuity, and any subtracted cutoff terms are bounded since they only occur at separations much larger than the displacement. Their total expected absolute cost is $O_\delta(R)$ by the two-point bound. For pairs beyond $4L$, the remaining mixed increment vanishes unless both endpoints are in the support ring and is bounded by $C_\delta/|x-y|^2$ by the Hessian bound. At distances between $s$ and $2s$ the ring has area $O_\delta(s)$ about each point, so these terms cost $O_\delta(R)$ by dyadic summation. The log Jacobian costs $O_\delta(R)$ in expected absolute value by the first moment bound. All these estimates use the same majorants for every $r$. This proves (S4).

Let $G$ be the intersection of (S3), the separation event above,
$\sup_r|\Lambda_r|\le C'_\delta(R+Q)$ and $\log(dP_D/dP)\le\beta J(D)+\delta Q^3/U$. By (S4) with Markov and [(8)](proof.md) this has $P_D$ probability at least $1/2$ for a suitable constant and all large radii and then large $N$. On $G$ the interval between the $j$-th and $(j+1)$-st radii has length at least $R^{-4}$ inside the given window. Hence by integration in $r$ some deterministic $r$ in this window has
$$
                   P_D(G,\ X(D_r)=j)\ge R^{-4}/(4K).
$$
The value may depend on $N$. The change of variables by $T_r$ and removal of the tilt yield
$$
 P(X(D_R)=j)\ge\frac{R^{-4}}{4K}
           \exp[-\beta J(D)-\delta Q^3/U-C'_\delta(R+Q)] .
$$
Since $R+Q+\log R=o(Q^3/U)$ and $J_\pm(U,Q)$ is comparable to $Q^3/U$, (S2) and then $\delta\downarrow0$ give the lower bound in (S1).

## 2. A vanishing fraction left inside

Suppose $j=o(U)$. Use the hole tilt and good set of [the main proof, §5](proof.md), with $s^2=(1+\delta/2)U$ and $\lambda=1-R/s$. We can additionally insist on $n=X(D_s)\ge j$ with probability tending to one under that tilt. Indeed the tilted comparison count at $s$ is at least $\delta s^2$, since the profile there satisfies $D(u)\ge-(1-\delta)u$. Apply (5) and $j=o(U)$.

Order the radii, ignoring null ties. For the first $j$ particles send the radius $u$ to $u/2$. For the other particles inside $D_s$ send it to $R+\lambda u$, leaving exterior points fixed. This is injective on the good set, since radial order is preserved and the inverse is determined by the output ranks and the cutoff $s$. As $s/2<R$ the resulting count is exactly $j$. For small $\delta$ both the ratios of new to old radii and the ratios of new to old radial differences are at least $\lambda$, including across the rank cutoff where there is an upward jump. Therefore every distance is at least $\lambda$ times the original distance, and the Jacobian per moved point is at least $\lambda^2$.

There are at most $5\delta U$ moved particles on the good set. The same near-pair, exterior-potential and confinement estimates as in the hole proof give total additional cost at most $C_\beta\delta\log(1/\delta)U^2$. The map is smooth on each ordering cell, whose images are disjoint up to null sets. Applying (12) and then sending $\delta$ to zero gives the required upper cost $\beta U^2/8$ to leading order.

## 3. Large overcrowding

Suppose $j/U\to\infty$. Use $s^2=(1+\delta)j$ and $\lambda=R/s$ in [the main proof, §6](proof.md). In addition to $n=X(D_s)\ge j$, $X(D_{2s})\le5s^2$ and (11), we may assume $X(D_R)\le j$ with probability tending to one by (5) at zero tilt. Contract just the first $j$ particles in radial order by $\lambda$. This preserves the order and is injective on the good set, and the new disk count is exactly $j$. For a contracted point $x$ and an uncontracted point $y$ with $|y|\le2s$ we have $|x|\le|y|$ and $|\lambda x-y|\ge|y|/2$ for large $R$. Their interaction therefore increases by at most $\log4$. The exterior and confinement terms are handled by (11) and [bulk, §2](bulk.md). The cost including the Jacobian is at most
$$
           \left(\beta\binom j2+2j\right)\log(s/R)+O_\beta(s^4).
$$
Since $Q\sim j$ and $\log(j/U)\to\infty$, this gives $(\beta/4+o(1))Q^2\log(Q/U)$, as required.
