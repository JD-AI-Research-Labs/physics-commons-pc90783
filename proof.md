# Sharp superlinear charge deviations at all fixed temperatures

We consider the soft gas of [PC-90783](https://github.com/OpenRSI-Foundation/physics-commons/issues/5786). Write $g(z)=-\log|z|$, $X=\sum_i\delta_{x_i}$ and let $P$ denote the probability on $N$ planar particles with density proportional to
$$
 \exp\left[-\beta\left(\sum_{i<j}g(x_i-x_j)+\sum_i |x_i|^2/2\right)\right].
$$
Set $D_R=\{|x|<R\}$, $U=R^2$, $\nu=X(D_R)-U$. Fix any $\beta>0$.

**Result.** For $Q=x R^\alpha$, $x>0$ fixed and $\alpha>1$, let
$$
 J_\pm(U,Q)=\frac14\int_0^Q\frac{(Q-v)^2}{U\pm v}\,dv,
$$
where $J_-$ is used only for $Q\le U$ and the endpoint at equality is removable. Then
$$
 -\log P(\pm\nu\ge Q)=(\beta+o(1))J_\pm(U,Q).                 \tag{1}
$$
This means that after division by $J_\pm$ both the $\limsup$ and $\liminf$ in $N$ at fixed $R$ tend to $\beta$ as $R\to\infty$. We do not assume convergence of the local gas. The negative tail for $Q>U$ is empty.

Since $J_+\le J_-$, the two-sided event has the same leading cost as the positive event. For $1<\alpha<2$ this gives $\beta Q^3/(12R^2)$, for $\alpha=2$ it gives $\beta R^4 J_+(1,x)$, and for $\alpha>2$ it gives $(\beta/4) Q^2\log(Q/R^2)$. In particular the hole has cost $\beta R^4/8$. The first two conclusions also follow with $Q/R\to\infty$ and $Q/R^2$ respectively tending to zero or to a finite positive value, away from the deficit endpoint, by the same argument. These estimates concern the leading logarithm, without a claim about a multiplicative prefactor in the probability.

[Submission #6452](https://github.com/OpenRSI-Foundation/physics-commons/issues/6452) treats the full exponent law for $0<\beta\le2$ and includes all-temperature lower bounds for $\alpha\ge1$. The upper bound for $\alpha>4/3$ already follows at every temperature from Armstrong and Serfaty as noted in the problem. Here we reach the range $1<\alpha\le4/3$ at every temperature and obtain the sharp rates, including the matching lower constant in the overcrowding regime. We use only local laws for the original and **tilted** gases. In differentiating a log partition function, only an expectation at the current tilt is needed. This lets us add first-moment estimates along the annulus without multiplying exponential moments on separate patches.

## 1. Uniform local input under radial tilts

Let the microscopic confinement be a smooth radial $V$ equal to $|x|^2/2$ off a compact set. Assume
$$
 0<a\le\Delta V\le b<\infty .
$$
We record the uniformity needed when the tilts change. Let $m$ be the thermal equilibrium density in microscopic coordinates, of mass $N$. With $h=g*(X-m)$ it obeys
$$
 g*m+V+\beta^{-1}\log m=\mathrm{constant},\qquad
 \Delta\log m=\beta(2\pi m-\Delta V).                         \tag{2}
$$
Existence, uniqueness, positivity and the first equation follow from [Armstrong–Serfaty, *Thermal approximation of the equilibrium measure and obstacle problem*, Lemmas 2.1–2.2](https://arxiv.org/pdf/1912.13018). The rescaling uses the probability density $m(\sqrt N\,\cdot)$, potential $V(\sqrt N\,\cdot)/N$, and thermal parameter $\beta N$. The potential is smooth and quadratic at infinity. Rotation invariance follows by uniqueness and smoothness by (2) and local elliptic regularity.

Hereafter constants in the local bounds may depend on $a,b,\beta$. The maximum principle gives $m\le b/(2\pi)$, since $m$ tends to zero at infinity by (2) and radiality. Put $m_*=a/(4\pi)$. The superlevel set $m\ge m_*$ is a disk of radius $s$ for all large $N$. In fact, a hole or intermediate gap in this set would give an interior minimum with $\Delta\log m<0$. If it were empty, integrating $\Delta\log m\le-\beta a/2$ radially would bound the total mass by a constant. For $r\ge s$, the same inequality and $(\log m)'(s)\le0$ give
$$
 m(r)\le m_*\exp[-\beta a(r-s)^2/8].
$$
Consequently $s\asymp\sqrt N$, the exterior mass is $O(\sqrt N)$ and $\int |x|^2m(x)dx=O(N^2)$. In particular $\iint g(x-y)m(x)m(y)dx\,dy\ge-CN^2\log N$ by Jensen's inequality, and the logarithmic moment exists.

These are precisely the bulk and tail conditions (1.11)–(1.13) of [Armstrong–Serfaty, *Local laws and rigidity for Coulomb gases at any temperature*](https://arxiv.org/pdf/1906.09848v3), denoted AS below. We use Theorem 1 there on fixed-size squares deep in the disk, so (1.15)–(1.16) hold after taking the square size sufficiently large and $N$ sufficiently large. All regions tested below are bounded for fixed $R$ before $N\to\infty$. The constants of that theorem depend here only on $a,b,\beta$, not on higher derivatives of the rescaled confinement.

In particular for each unit square $C$ in these regions,
$$
 \mathbb E_V\!\left[X(C)^2+
                 \left(\int_C|\nabla h|\right)^2\right]\le C_0.   \tag{3}
$$
Indeed, take a fixed larger square with at least two units of margin. AS (1.18) bounds its second count moment and (1.17) gives an upper bound on the mean localized energy. AS Lemma B.2, (B.8), thus controls the expected squared $L^2$ norm of the truncated field there. Removing the truncations costs at most a constant times the count in the larger square in $L^1(C)$, since a radius $\eta\le1/4$ truncation removes $1/r$ inside that disk, with integral $2\pi\eta$. This proves (3).

For a smooth test $f$ supported in the bulk, integration by parts using $-\Delta h=2\pi(X-m)$ and (2) gives
$$
 \mathbb E_V\left|\int f\,dX-\int f\,\frac{\Delta V}{2\pi}\right|
 \le C\left(\sum_C\sup_C|\nabla f|+\|\Delta f\|_{L^1}\right),     \tag{4}
$$
using a unit grid. The second term uses the boundedness of $\log m$ on the tested region. Smoothing a disk indicator at width one also gives, for $r\ge2$,
$$
 \mathbb E_V\left|X(D_r)-\int_{D_r}\frac{\Delta V}{2\pi}\right|
 \le C r.                                                       \tag{5}
$$
Indeed the correction is bounded by the count and background mass of a width-two annulus, controlled by (3) and the upper bound on $\Delta V$.

## 2. Radial profiles and log partition functions

Write $u=|z|^2$, so uniform density $1/\pi$ pushes forward to $du$. For a smooth compactly supported profile $D$ on $(0,\infty)$ put
$$
 p(u)=\int_u^\infty\frac{D(v)}{2v}\,dv,\qquad
 \phi(z)=p(|z|^2),\qquad
 J(D)=\frac14\int_0^\infty D(v)^2\,\frac{dv}{v}.
$$
Then $\Delta\phi=-2D'(u)$ and $(4\pi)^{-1}\int|\nabla\phi|^2=J(D)$. Under $V_t=|z|^2/2-t\phi$ the comparison density $\Delta V_t/(2\pi)$ has mass $u+tD(u)$ up to squared radius $u$.

For now $Q/R\to\infty$, $Q=O(U)$. Use profiles with
$$
 -1+\delta\le D'\le C_\delta,\qquad |D|\le C Q,\qquad
 \operatorname{supp}D\subset [c_\delta U,C U]\cap[U-CQ,U+CQ],   \tag{6}
$$
for fixed small $\delta>0$. Constants may also depend on a fixed bound on $Q/U$ and, for the deficit below, its separation from one. The local estimates apply uniformly for $0\le t\le1$. The gradients are $O_\delta(Q/R)$ on an annulus covered by $O(Q)$ unit squares, and $\|\Delta\phi\|_1=O_\delta(Q)$. With
$$
 Y=\int\phi\,dX-\int_0^\infty p(u)\,du
$$
we thus have
$$
 \mathbb E_{V_t}|Y-2tJ(D)|\le C_\delta Q^2/R,\qquad
 \log\mathbb E_P e^{\beta Y}=\beta J(D)+O_\delta(Q^2/R).         \tag{7}
$$
For the first identity use (4) and $\int p D'=2J(D)$. For the second integrate the derivative of $\log\mathbb E_P e^{\beta tY}$ from zero to one. The tilt is bounded for fixed $R,N$, so differentiation is legitimate. In particular with $P_D$ the law at $t=1$,
$$
 \mathbb E_{P_D}\left|\log\frac{dP_D}{dP}-\beta J(D)\right|
 \le C_\delta Q^2/R=o_\delta(Q^3/U).                            \tag{8}
$$
The subscript on the little-oh means that $\delta$ is held fixed as $R\to\infty$. Equations (7)–(8) are uniform for all sufficiently large $N$ depending on $R,\delta$.

## 3. Upper and lower bounds from the same two profiles

Consider first $Q=O(U)$ and exclude the endpoint $Q=U$ in the deficit case by requiring $Q/U\le 1-\eta$ there for fixed $\eta>0$. Define
$$
 D_+(u)=(U+Q-u)\,\mathbf1_{[U,U+Q]}(u),\qquad
 D_-(u)=-(u-U+Q)\,\mathbf1_{[U-Q,U]}(u).
$$
These are the signed cumulative charges of a boundary layer compensated by a depleted annulus. Direct substitution yields $J(D_\pm)=J_\pm(U,Q)$, both comparable to $Q^3/U$ in this range. Their distributional derivatives consist of a positive jump of size $Q$ and a slope of $-1$ on one interval of length $Q$.

Take a random variable $Z$ with a fixed smooth probability density compactly supported in $(0,1)$, used only for deterministic smoothing. For upper bounds let $D_\pm^0$ denote the corresponding ideal profile with $Q$ replaced by $(1-\delta)Q$, and take
$$
 D(u)=(1-\delta)\,\mathbb E_Z D_\pm^0(u\mp\delta Q Z).
$$
The shortening before smoothing ensures that the support stays inside the original one-sided interval of length $Q$. The slope and jump description gives (6) for sufficiently small $\delta$. Also
$$
 J(D-D_\pm)\le C\delta\, Q^3/U.                                 \tag{9}
$$
In fact the error is $O(\delta Q)$ off a set of length $O(\delta Q)$ about the jump, and $O(Q)$ everywhere on a total support of length $O(Q)$ at squared radii comparable to $U$.

For excess, $p$ is nonnegative, constant on $[0,U]$ and nonincreasing. For deficit it is nonpositive, zero on $[U,\infty)$ and nondecreasing. Thus in either case on the event $\pm\nu\ge Q$,
$$
 Y\ge p(0)(U\pm Q)-\int p
   = \int_0^\infty \frac{D_\pm(v)D(v)}{2v}\,dv.
$$
The equality follows by exchanging the integrals in $p$ and using the one-sided support of $D$. Markov's inequality and (7) now give
$$
 \log P(\pm\nu\ge Q)
 \le -\beta J_\pm(U,Q)+\beta J(D-D_\pm)+O_\delta(Q^2/R).         \tag{10}
$$

For the matching lower bounds let $D_\pm^*$ be the corresponding ideal profile with $Q$ replaced by $(1+4\delta)Q$. Smooth to the **opposite** side,
$$
 D(u)=(1-\delta)\,\mathbb E_Z D_\pm^*(u\pm\delta Q Z).
$$
Again (6) and (9) hold relative to the original target $Q$. This time $\pm D(U)\ge (1-\delta)(1+3\delta)Q\ge (1+\delta)Q$ for $\delta$ small. Under $P_D$ the desired event has probability tending to one by (5), since $R=o(Q)$. By (8) the same holds for
$\log(dP_D/dP)\le\beta J(D)+\delta Q^3/U$. Restrict the change of measure to this intersection to obtain
$$
 P(\pm\nu\ge Q)\ge (1-o_\delta(1)) e^{-\beta J(D)-\delta Q^3/U}.
$$
By (9) and the triangle inequality for $\sqrt{J}$, $J(D)=J_\pm(U,Q)+O(\sqrt\delta\,Q^3/U)$. Taking the large-$R$ limits first and then $\delta\downarrow0$ proves (1) in this range.

## 4. A harmonic estimate for the two endpoints

We will modify the radii of particles inside a disk $D_s$, leaving all others fixed. In the applications $s\to\infty$ and all the local bounds above are used with $N$ sufficiently large. Define the exterior potential
$$
 H_{\rm out}(z)=\int_{|y|>2s}g(z-y)\,dX(y).
$$
With probability tending to one under the original or tilted laws used below,
$$
 \sup_{D_s}|\nabla H_{\rm out}|\le C s,                         \tag{11}
$$
with $C$ independent of $\delta$ even for the hole tilt below. Here are the details. In either application the tilt vanishes near and beyond radius $2s$, so (5) gives $X(D_{2s})\le5s^2$ with probability tending to one for each fixed $\delta$. The thermal mass of $D_{2s}$ is also at most $5s^2$ for large $s$, by (2) tested against a smooth upper cutoff of width one as in (5). By (3) and Markov's inequality, $\int_{D_{3s/2}}|\nabla h|\le s^3$ with probability tending to one. The thermal exterior has constant potential on $D_{2s}$ by the circular mean formula. Each particle or unit of thermal mass inside $D_{2s}$ contributes at most $C s$ to the integrated absolute field on $D_{3s/2}$ by integrability of $1/|z|$. Subtracting these fields from $\nabla h$ gives an $O(s^3)$ bound on the integral of $|\nabla H_{\rm out}|$ in that disk. The harmonic mean-value formula on balls of radius $s/2$ proves (11).

For any injective piecewise smooth radial change $T$ of the indicated kind with positive Jacobian almost everywhere, and any good set $G$ mapped into an event $E$, change of variables gives
$$
 P(E)\ge \int_G \exp\left[-\beta(H_N(TX)-H_N(X))
              +\sum_i\log\det DT(x_i)\right]\,dP(X).            \tag{12}
$$
Here $T$ is applied to all labeled particles and $H_N$ is the original Hamiltonian. We use only maps smooth on each of the two open pieces, ignoring null boundaries and the origin. They need not be onto. By (11) interactions with particles outside $D_{2s}$ change by at most $Cs^2$ per moved particle.

## 5. The hole

At $Q=U$ the desired negative event is $X(D_R)=0$. For an upper bound apply (10) with threshold $(1-\eta)U$, then send $\eta$ to zero. This yields cost at least $\beta J_-(U,U)=\beta U^2/8$ to leading order.

For a lower bound use $D_-(u)=-u\,\mathbf1_{[0,U]}(u)$ and
$$
 D(u)=(1-\delta)\mathbb E_Z D_-(u-\delta U(1+Z)),\qquad
 s^2=U(1+\delta/2).
$$
For each small fixed $\delta>0$ this satisfies (6). Also $|D(u)|\le u$, so after scaling $u$ by $U$ dominated convergence gives $J(D)/U^2\to1/8$ as $\delta\downarrow0$. At $s$ the predicted count is $s^2+D(s^2)\le4\delta U$. Under $P_D$ the following set $G$ has probability tending to one, by (5), (8) and the estimates in §4,
$$
 X(D_s)\le5\delta U,\quad X(D_{2s})\le5s^2,\quad
 \text{(11) holds},\qquad \log(dP_D/dP)\le\beta J(D)+\delta U^2.
$$
Map each radius $0<r<s$ to $R+\lambda r$ with $\lambda=1-R/s\asymp\delta$ and leave the exterior fixed. This sends $G$ into the hole event. Both radial and tangential stretch are at least $\lambda$, and distances of all pairs are at least $\lambda$ times their original distance. Indeed use
$|z-w|^2=(r_1-r_2)^2+4r_1r_2\sin^2((\theta_1-\theta_2)/2)$
and the monotone piecewise linear radial map. For each of at most $5\delta U$ moved particles there are at most $5s^2$ near partners, each costing at most $\log(1/\lambda)$, and (11) controls the far partners. The confinement increase is at most $s^2/2$ per moved particle and the Jacobian is at least $\lambda^2$ there. Using (12) and the lower bound on $P(G)$ from the likelihood ratio gives
$$
 P(X(D_R)=0)\ge (1-o_\delta(1))
 \exp[-\beta J(D)-C_\beta\delta\log(1/\delta) U^2].
$$
Sending $\delta$ to zero after the stated limits proves the hole formula.

## 6. Overcrowding

Suppose $Q/U\to\infty$. The upper bound with leading cost $(\beta/4)Q^2\log(Q/U)$ follows from [Thoma, *Overcrowding and separation estimates for the Coulomb gas*, Theorem 1, (1.13) and the display immediately following it](https://arxiv.org/pdf/2210.05902v2). Indeed the confinement has Laplacian two, the count threshold is $\lceil U+Q\rceil$, and the $O_\beta((U+Q)^2)$ error is lower order.

For the sharp lower constant use the radial contraction idea of [#6452, Theorem 5.3](https://github.com/wwwbxy123/physics-commons-solutions/blob/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783/PROOF.md). We contract a precisely sized disk and count the logarithmic cost only for pairs internal to it. Fix $\delta>0$, set $s^2=(1+\delta)(U+Q)$, and use (5) and §4 for the original law. With probability tending to one
$$
 U+Q\le n=X(D_s)\le(1+2\delta)(U+Q),\qquad
 X(D_{2s})\le5s^2,\quad\text{(11) holds}.
$$
Contract every radius inside $D_s$ by $\lambda=R/s$ and leave all exterior radii fixed. This injective map produces the required excess, reduces confinement energy and has log Jacobian $2n\log\lambda$. Each internal pair costs exactly $\log(1/\lambda)$. For $|z|<s\le |w|\le 2s$, $|\lambda z-w|\ge |w|/2$ for all large $R$, whereas $|z-w|\le2|w|$. Thus the remaining near pairs cost at most $\log4$ each. Including far pairs by (11), the Hamiltonian increase is at most
$$
 \binom n2\log(s/R)+O(s^4).
$$
Now (12) gives an upper bound on the limiting negative log probability divided by $Q^2\log(Q/U)$ of $\beta(1+2\delta)^2/4$, since $\log(s/R)=\tfrac12\log(Q/U)+O_\delta(1)$. Send $\delta$ to zero. Finally $J_+(U,Q)\sim(Q^2/4)\log(Q/U)$ by elementary integration. This completes the proof.
