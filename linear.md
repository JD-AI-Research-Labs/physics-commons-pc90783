# The linear threshold and a moderate-deviation lower bound

Under the assumptions and notation of [the main proof](proof.md), for each fixed $\beta>0$ and $x>0$ we obtain
$$
 \limsup_{N\to\infty}P(|\nu|\ge xR)\le e^{-c_{\beta,x}R},        \tag{13}
$$
and for $\tfrac12<\alpha\le1$,
$$
 \liminf_{N\to\infty}P(|\nu|\ge x R^\alpha)
 \ge e^{-C_{\beta,x} R^{2\alpha-1}}                              \tag{14}
$$
for all sufficiently large $R$ (the threshold may also depend on $\alpha$). Thus the exponent at $\alpha=1$ holds without a temperature restriction. At $\alpha<1$ we do not prove the matching upper bound for $\beta>2$.

The lower transport strategy is related to [#6452, Theorem 5.2](https://github.com/wwwbxy123/physics-commons-solutions/blob/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783/PROOF.md). For (13) we need a response estimate under vanishing smooth perturbations. We use localized translations, motivated by [Leblé, §8](https://arxiv.org/pdf/2410.04958), directly on the finite soft gas. We give the field bounds and the multiscale argument because translation invariance of an unperturbed infinite-volume limit alone would not give the needed uniformity.

## 1. Fields near the boundary being counted

Throughout the argument we may take $N\ge R^4$ and $R$ large. In addition to $P$ consider the radial perturbation
$$
 V=|z|^2/2-t f_R(z)
$$
where $f_R$ is a smooth disk cutoff constant on $D_{R-1}$, vanishing outside $D_{R+1}$, with bounded first and second derivatives uniformly in $R$. Take $|t|$ small enough that $1\le\Delta V\le3$. We write $\mathbb E_t$ for expectations in this gas. Set
$$
 b=\mathbf1_{D_{\sqrt N}}/\pi,\qquad \sigma=X-b,\qquad H=g*\sigma .
$$
For any unit square $C$ in $D_{6R}$, (3) of the main proof holds also with $H$ in place of $h$. Indeed
$$
 \nabla(H-h)=t\nabla f_R-\beta^{-1}\nabla\log m
$$
there, by (2) and the uniform disk potential. The gradient of $\log m$ is bounded by the usual interior estimate for the Poisson equation on unit balls, as both $\log m$ and $\Delta\log m$ are bounded there.

The first two factorial densities of $X$ are uniformly bounded in $D_{5R}$. To see this, condition the joint density on the remaining variables and vary one or two of the positions. In each such coordinate the logarithm of the density plus $3\beta|z-z_0|^2/4$ is subharmonic, since $\Delta V\le3$ and the logarithmic repulsions have positive distributional Laplacian in the log density. The exponential is also subharmonic. The value at each center is bounded by a constant times the average over the unit disk, successively in the chosen coordinates. Integrating out the others reduces the desired bounds to second moments of counts in unit disks, which follow from (3).

We will repeatedly use a derivative estimate for the remote field. Let $p\in D_{2R}$, $1\le l\le R/4$ and let $w$ be a bounded smooth scalar function zero in $D_l(p)$ with $|\nabla w|\le C/l$ and constant outside $D_{2l}(p)$. For each integer $j\ge0$,
$$
 \left\|\sup_{D_{l/2}(p)}|\nabla^{j+1}g*(w\sigma)|\right\|_{L^2(P_t)}
 \le C_j l^{-j}.                                                \tag{15}
$$
Indeed, the potential is harmonic on $D_l(p)$. Mollify there by a radial smooth unit-mass kernel $\chi$ at scale $l/4$, which changes nothing on the smaller ball. Decompose $w$ into its constant value at infinity and a compactly supported remainder. For the constant part factor out the constant. Then the mollified derivative is $(\nabla^j\chi)*\nabla H$, bounded by $C_j l^{-2-j}\int_{D_l(p)}|\nabla H|$ on the smaller ball. Integrate the compact part against $\sigma=-\Delta H/(2\pi)$ by parts once. The derivative in the source variable of its kernel times the compact weight is bounded by $C_j l^{-2-j}$, using scaling of the mollified log kernel. This gives the same bound with $D_{2l}(p)$ in the integral. The $L^2$ norm now follows by the unit-square estimate and the triangle inequality.

## 2. First and second variations

For a smooth real vector field $v$ supported inside the background disk let $L_v=\sum_i v(x_i)\cdot\nabla_i$, and let $H_N$ again denote the unperturbed Hamiltonian. For $r=x-y$ define
$$
 A_v=\frac12\iint_{x\ne y}\nabla g(r)\cdot(v(x)-v(y))\,d\sigma(x)d\sigma(y).
$$
All particle self-pairs are omitted. Expanding the signed measure, using that $\nabla g*b=-x$ inside the disk, gives
$$
 L_v H_N=A_v+\int v\cdot\nabla H\, b.                            \tag{16}
$$
In particular for divergence-free $v$ the second term vanishes. For such $v$ its flow leaves $b$ invariant. Differentiating $A_v$ along the simultaneous flow of the two variables gives
$$
 L_v^2H_N=A_{Dv\,v}+
 \tfrac12\iint_{x\ne y}D^2g(r)[v(x)-v(y),v(x)-v(y)]\,d\sigma(x)d\sigma(y).       \tag{17}
$$
These derivatives are ordinary finite-particle derivatives. In the background integrals differentiation is justified by boundedness of the difference kernels near the diagonal, by smoothness of the fields.

We need the following estimates. Suppose $v$ is supported in $D_{2l}(p)$ and $|\nabla^j v|\le C_j l^{-j}$ for $0\le j\le3$, with $p$ as in §1 and $1\le l\le R/32$. Then
$$
 \mathbb E_t |A_v|\le C l\log(2l),\qquad
 \mathbb E_t |L_v^2 H_N|\le C\log(2l)\quad(\operatorname{div}v=0). \tag{18}
$$

For details, use a smooth cutoff $\xi$ equal to one on $D_{4l}(p)$, zero off $D_{8l}(p)$, with derivatives at scale $l$. First multiply the kernels by $\xi(x)\xi(y)$. The near-diagonal part $|x-y|\le2$ contributes $O(l^{2-k})$ in mean absolute value, with $k=1$ for (16)'s $A_v$ and $k=2$ for the two kernels of (17). Indeed the kernels are $O(l^{-k})$ there and local count second moments are bounded. For the remaining part use a smooth partition into dyadic shells $s\le |x-y|\le4s$, $s\ge1$ up to $16l$, with derivatives of order $j$ bounded by $C_j s^{-j}$. Including both cutoffs, each shell kernel $K_s$ satisfies
$$
 |\nabla_x\nabla_y K_s|\le C l^{-k}s^{-2}.
$$
This follows by the product rule using $|\nabla^j g(r)|\le C_j |r|^{-j}$ for $j\ge1$, $|v(x)-v(y)|\le C s/l$, and the analogous bound $C s/l^2$ for $Dv\,v$. Integrate by parts once in each variable against $\sigma$. In the resulting integral of $\nabla_x\nabla_y K_s$ against two copies of $\nabla H$, at most $O(l^2s^2)$ pairs of unit squares contribute. Their expected products of integrated absolute fields are bounded by Cauchy–Schwarz. This gives $O(l^{2-k})$ per shell.

In the far part exactly one variable can have nonzero $v$ or $Dv\,v$. By symmetry the integrals become sums of integrals in $x$ against $d\sigma(x)$ of
$$
 v\cdot\nabla H_e,\quad (Dv\,v)\cdot\nabla H_e,\quad D^2H_e[v,v],
 \qquad H_e=g*((1-\xi)\sigma).
$$
Their first derivatives have suprema on the support with $L^2(P_t)$ norm $O(l^{-k})$ by (15) at scale $4l$. Integrate by parts once against $\sigma$ and apply (3) for $H$ to obtain $O(l^{2-k})$. This completes (18).

We also need the mixed variation when $v_l,v_m$ have the indicated scale bounds, are divergence-free and equal to the same constant unit vector $e$ inside their respective inner disks of radii $l,m$ about $p$, with $m\ge8l$. Here the subscript $m$ denotes a length, unrelated to the thermal density. Differentiating $A_{v_m}$ along the flow of $v_l$ gives
$$
 L_{v_l}L_{v_m}H_N
 =\int d\sigma(x)\int d\sigma(y)\,
 D^2g(x-y)[v_l(x),e-v_m(y)].
$$
Indeed $Dv_m\,v_l=0$ everywhere, and $v_m$ is constant throughout the support of $v_l$. The inner potential derivatives use (15) with each component of $e-v_m$. After one integration by parts in $x$ this gives
$$
 \mathbb E_t |L_{v_l}L_{v_m}H_N|
 \le C l^2((lm)^{-1}+m^{-2})\le C' l/m.                        \tag{19}
$$
No singularity is present in this mixed integral.


## 3. Local translation tests

For a compactly supported divergence-free field $v$, the simultaneous point flow preserves Lebesgue measure. Writing $H_t=H_N-t\int f_R\,dX$, differentiation of the invariant integral gives
$$
 \mathbb E_t L_v Y=\beta\,\mathbb E_t Y L_vH_t,\qquad
 \beta\,\mathbb E_t (L_vH_t)^2=\mathbb E_t L_v^2H_t.             \tag{20}
$$
In the second equality use $Y=L_v H_t$. At fixed $N$ the derivatives of the log pair interactions along the flow are bounded, since all differences of the velocities and of their accelerations are Lipschitz differences. This justifies differentiation even near collisions, with the collision locus itself null.

Fix a unit vector $e$ and choose $v_l$ by scaling a smooth divergence-free compactly supported field equal to $e$ on the unit disk and zero off the disk of radius two. For instance, take the perpendicular gradient of a linear function times a cutoff. Center at $p=(R,0)$. For a large fixed scale $l_0$, take $l_j=8^j l_0$ and
$$
 v=\frac{1}{H_M}\sum_{j=1}^M\frac{v_{l_j}}{j},\qquad H_M=\sum_{j=1}^M\frac1j .
$$
For each fixed $M$, take $R$ sufficiently large. This field equals $e$ on $D_{l_0}(p)$. Equations (18)–(20) give
$$
 \mathbb E_t (L_v H_t)^2
 \le C_{l_0}/H_M+C_{l_0,M}|t|.                                 \tag{21}
$$
Indeed, the diagonal sum is bounded by $C_{l_0}\sum_{j\le M} j/j^2$. The mixed sum is bounded by $C\sum_{j<k}8^{j-k}/(jk)=O(1)$. Only the order with the smaller field differentiating the larger field's variation is needed. Indeed (20) gives $\mathbb E_t L_{v_l}L_{v_m}H_t=\beta\mathbb E_t (L_{v_l}H_t)(L_{v_m}H_t)$, which is symmetric. The perturbation term in either used order costs $O_{l_0,M}(|t|)$ by the uniform derivatives and expected counts on the fixed support.

For every fixed $K>0$, denote by $\lambda_t(r)$ the radial mean particle density per unit area. We claim that
$$
 \sup_{|u|\le K}|\lambda_t(R+u)-1/\pi|\longrightarrow0
 \quad\text{as }R\to\infty,\ N\ge R^4,\ t\to0.                 \tag{22}
$$
Use $e=(1,0)$ and take $l_0>10(K+2)$. In Cartesian coordinates $(x,y)$ take a smooth nonnegative $w$ supported on $|y|<1$ of integral one, a smooth cutoff $\zeta(x-R)$ equal to one for $|x-R|\le K+1$ and zero beyond $K+2$, and a test $F\in C_c^\infty((-K,K))$. Put
$$
 Y=\int\zeta(x-R)w(y)F(|(x,y)|-R)\,dX(x,y).
$$
The factorial density bounds in §1 give $\mathbb E_t |Y|^2\le C_K\|F\|_2^2$. On this patch the velocity is $e$, and for large $R$ the derivative of $\zeta$ does not meet the support of the other factors. Changing from $x$ to $u=|(x,y)|-R$ cancels the factor $x/|(x,y)|$ in the derivative. Thus (20)–(21) give
$$
 \left|\int_{-K}^K F'(u)\lambda_t(R+u)\,du\right|
 \le C_K\|F\|_2 (C_{l_0}/H_M+C_{l_0,M}|t|)^{1/2}.
$$
Along any of the stated sequences, first holding $M$ fixed and then letting it grow, the weak derivative of this density tends to zero in $L^2(-K,K)$. Hence its oscillation tends to zero by the one-dimensional Sobolev inequality. The continuous representative agrees with the finite-dimensional density by dominated convergence at fixed $N$.

To identify the constant, apply the same oscillation estimate on $[-D,D]$ for any fixed $D>K+2$. The disk of radius $D$ about $p$ has expected count $D^2+O(D)$ with a constant independent of $D$. This follows by smoothing at width one and using $-\Delta H=2\pi\sigma$ and the uniform unit-square estimates from §1, as in (5). By radiality all densities on this disk differ by $o_D(1)$ as $R$ grows and $t$ vanishes. Thus their common limiting value differs from $1/\pi$ by at most $C/D$. Let $D$ grow to prove (22).

## 4. Upper bound at linear scale

For any of the cutoff families above, we now have
$$
 \mathbb E_t X(D_R)-R^2=o(R)\quad (R\to\infty,\ N\ge R^4,\ t\to0). \tag{23}
$$
In fact let $F_D$ be a smooth disk cutoff with transition on $[R-D,R+D]$ and derivative bounds $C_jD^{-j}$ for $j=1,\ldots,4$, using a fixed rescaled profile and $D\ge2$ fixed. Use the first variation for $v=\nabla F_D$, which need not preserve area. The change-of-variables identity is $\beta\mathbb E_t L_v H_t=\mathbb E_t\int\operatorname{div}v\,dX$. In (16) the second term is $2\int F_D\,d\sigma$, by integration by parts. The divergence contributes $O(R/D)$ in expected absolute value by the count bounds. The perturbation contributes $O(|t|R/D)$ by the width-one support of $\nabla f_R$. For $A_v$ use linearity and a smooth partition of unity at scale $D$. One can translate a nonnegative bump positive on $[-1/2,1/2]^2$ and supported in the disk of radius two on a unit grid, divide by the sum of translates, and rescale. There are $O(R/D)$ relevant patches. On each, $D$ times the vector field piece satisfies the scale-$D$ bounds of (18). Hence
$$
 \left|\mathbb E_t\int F_D\,d\sigma\right|\le C R\,\log(2D)/D.
$$
Replacing $F_D$ by the sharp disk costs $o_D(R)$ in the signed expectation by (22) at fixed $D$. Letting $D\to\infty$ proves (23).

Use two smooth cutoffs $f_R^+\ge\mathbf1_{D_R}\ge f_R^-$ in $[0,1]$ whose transition widths are a small fixed $\lambda\le1$. By (22)–(23) their expected counts under their own tilts differ from $R^2$ by at most $(3\lambda+o(1))R$ along every such sequence. Choose $3\lambda<x/4$. It follows that for some $t_*>0$ and all sufficiently large $R$, $N\ge R^4$ and $|t|\le t_*$, these expected counts differ from $R^2$ by at most $xR/2$. Otherwise there would be a violating sequence with $t\to0$. Integrate the derivative of the log moment generating function as in (7) to $+t_*$ for $f_R^+$ and $-t_*$ for $f_R^-$. Markov's inequality yields $P(|\nu|\ge xR)\le2e^{-\beta t_* xR/2}$, proving (13).


## 5. Lower bounds including shrinking annuli

Take $q=xR^\alpha$, $\lambda=4q/R$, and $Z=X(D_{R+\lambda}\setminus D_R)$. By (22) at zero tilt,
$$
 \mathbb E Z\sim2R\lambda=8q,\qquad \mathbb E Z^2\le C_x(q+q^2)
$$
where expectations are under $P$ and the second estimate follows from the factorial density bounds. Thus $P(Z\ge 2q)\ge c_x>0$ by the second moment inequality. If $P(|\nu|\ge q)\ge c_x/2$ we are done. Otherwise the event
$$
 |\nu|<q,\qquad Z\ge2q
$$
has probability at least $c_x/2$.

Let $v(z)$ point radially inward with magnitude a smooth cutoff equal to one for $||z|-R|\le W/2$ and zero beyond $W$. Choose $W$ fixed sufficiently large in terms of $x$ so $\lambda\le W/4$, $\lambda\|Dv\|_\infty\le1/2$ for all large $R$. Both maps $T_\pm=I\pm\lambda v$ are diffeomorphisms, and $T_+$ takes $D_{R+\lambda}$ onto $D_R$. Thus $P_+=(T_+)_\#P$ gives $|\nu|\ge q$ probability at least $c_x/2$. Pushforwards act on all particles.

We claim
$$
 D_{\rm KL}(P_+\Vert P)\le C_x\lambda^2 R.                      \tag{24}
$$
Sum the divergences for the two signs, which are nonnegative individually. By change of variables this sum is the expectation of the two Hamiltonian increments times $\beta$, minus the two log Jacobians. The confinement and Jacobian terms are bounded in absolute value in expectation by $C_x\lambda^2 R$, by cancellation of the linear terms, uniform bounds on $v,Dv$ and (3) on the support annulus. For the interaction term, pairs with separation at most $100W$ likewise cost $O_x(\lambda^2 R)$ in total expected absolute symmetrized increment. Indeed a single such pair costs at most $C\lambda^2\|Dv\|_\infty^2$ by the Hessian bound and the Lipschitz estimate along the straight paths. At least one point must belong to the support annulus, and the expected number of these pairs is $O_x(R)$.

At separation $r>100W$ split the increment into the change moving only the first point, the change moving only the second point and a mixed difference. For each sign the latter is bounded by $C\lambda^2/r^2$ and is zero unless both points lie in the annulus. Its expectation summed over pairs is $O_x(\lambda^2 R)$. Indeed for fixed first point there is annular area $O_x(s)$ at distances between $s$ and $2s$ for $s\ge100W$, by polar coordinates (the angular difference is $O(s/R)$). Sum over dyadic $s$ and use the bounded two-point intensity.

For the single-point differences cover the support annulus by $O_x(R)$ unit squares. For each such square centered at $p$ replace the indicator $r>100W$ by a smooth weight $w(y)$ on the other point, zero on $D_{20W}(p)$ and one off $D_{40W}(p)$, with derivative $O(1/W)$. The change costs $O_x(\lambda^2 R)$ in expected absolute value by the same bounded-distance argument, since the affected pairs stay at least $10W$ apart. The weighted single-point second difference is now that of $g*(wX)$ at the moved point. By (15) with $j=1$, the Hessian of $g*(w\sigma)$ has uniformly bounded $L^2(P)$ supremum on $D_{10W}(p)$, which contains all displacement paths from the square. For the background, $D^2g*b=-I$ here and $D^2g*((1-w)b)$ is uniformly bounded by integrating one derivative onto the smooth local cutoff. The supremum for the full weighted potential has the same $L^2(P)$ bound. Thus the sum of absolute second differences for that square has expectation $O_x(\lambda^2)$ by Taylor's theorem and Cauchy–Schwarz with the count bound (3). Summing over the squares proves (24).

Finally for $E=\{|\nu|\ge q\}$ the binary relative entropy inequality gives
$$
 P_+(E)\log(1/P(E))\le D_{\rm KL}(P_+\Vert P)+\log 2.
$$
Since $P_+(E)\ge c_x/2$ and $\lambda^2 R=16x^2 R^{2\alpha-1}$, this proves (14).
