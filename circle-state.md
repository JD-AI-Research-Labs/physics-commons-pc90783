# Random local laws observed from a large circle

We use the normalization of [the disk estimates](sign.md), at intensity $\rho=1/\pi$. For each $R$, let $P_R$ be any subsequential bulk limit in either ensemble at an [allowed center](bulk.md). The law $P_R$ may vary with $R$. Write $\tau_b X=X-b$ for translation and $U_\theta$ for rotation by $\theta$. Let $n_\theta=U_\theta e_1$. With $X$ sampled from $P_R$, define the random probability measure on configurations
$$
     \Theta_R=\int_0^{2\pi}
          \delta_{U_{-\theta}\tau_{R n_\theta}X}\,\frac{d\theta}{2\pi}.
                                                                    \tag{S1}
$$
This is the empirical law seen in coordinates normal and tangential to the observation circle. It keeps the orientation of the normal in the first coordinate in each patch.

## 1. Stationarity and free energy

Pass to a subsequence with $P_R\Rightarrow P$. The limit is itself a subsequential bulk limit, by diagonal choice of particle numbers for local convergence. The mean of $\Theta_R$ is the rotation average of $P_R$ by stationarity. These means are tight and converge to the rotation average $\bar P$ of $P$. The laws of the random measures are tight too. Indeed use compact configuration sets with arbitrarily small summable bounds on their expected outside masses, then Markov's inequality and tightness of families of probability measures. Take any weak limit $\Theta$ of the random measures. Then $\mathbb E\Theta=\bar P$.

**Almost surely $\Theta$ is stationary.** To prove it, take a fixed translation $b$ in the moving frame and a bounded smooth cylinder function $F$ of finitely many integrals against smooth compactly supported tests, with bounded first derivatives in these coordinates. We show that
$$
           \Theta_R(F\circ\tau_b-F)\longrightarrow0
                      \qquad\text{in }L^2.                       \tag{S2}
$$
Divide the angle interval into finitely many arcs of length at most $\delta$. In an arc replace the frame rotation $U_{-\theta}$ and the extra translation $U_\theta b$ by their values at its midpoint $\theta_0$, keeping the center $R n_\theta$ unchanged. The error in $L^2$ after averaging is $O_{b,F}(\delta)$ by uniform local second moments and smoothness of the tests. On this arc the difference now concerns a stationary bounded random field
$$
          Z(x)=F(U_{-\theta_0}\tau_x X)
$$
at $x+U_{\theta_0}b$ and $x$. Its spectral measure is finite with mass bounded by $\|F\|_\infty^2$. The squared norm of the arc average with measure $d\theta/(2\pi)$ is bounded by that mass times
$$
 C\sup_{\xi\in\mathbb R^2}
       \min(1,|b|^2|\xi|^2)\,(1+R|\xi|)^{-1}=O_b(R^{-1}).
$$
Indeed the oscillatory integral of $e^{iR \xi\cdot n_\theta}$ on any arc has magnitude at most $C(1+R|\xi|)^{-1/2}$ by splitting at distance $(R|\xi|)^{-1/2}$ from the two stationary points and integrating by parts on the remaining pieces when $R|\xi|\ge1$. Sum over the fixed partition and then take $\delta\downarrow0$. This proves (S2). Countably many determining tests and rational translations suffice, by continuity.

Almost surely the intensity is $\rho$. It is finite by $\mathbb E\Theta=\bar P$. Its variance times $|D_l|^2$ is at most the variance of $X(D_l)$ under $\bar P$, which is $O(l)$ by [(27)](sign.md). Send $l\to\infty$.

The following uniform consequence will be useful. For **any** random weight $0\le H\le1$ with $\mathbb EH>0$ the law
$$
                    Q=\mathbb E[H\Theta]/\mathbb EH              \tag{S3}
$$
is stationary of intensity $\rho$ and minimizes the free energy in the units of [the minimization argument](minimize.md). Indeed $\bar P$ minimizes it and is a binary mixture of $Q$ and the law defined using $1-H$ when both weights are nonzero. The same affinity argument applies. The electric energy is bounded below uniformly and the specific entropy is affine, by [Leblé and Serfaty, proof of Lemma 3.9 and Lemma 2.4](https://arxiv.org/pdf/1502.02970). In particular for every fixed square $B$,
$$
        \operatorname{Ent}(Q_B\mid\operatorname{Pois}_{\rho,B})
                                                   \le C_\beta |B|. \tag{S4}
$$
After the fixed scaling to unit intensity, the specific entropy is uniformly bounded because the free energy is minimal. The entropy per area of any square is bounded by the specific entropy, by tiling a large square and using superadditivity relative to the product Poisson law. Scaling back gives (S4), independent of $H$ and of the choice of limits.


## 2. Locality of the limiting tangential costs

Use a real smooth compactly supported profile $u$ and the tangential field $W=u(r-R)e_\theta$ of [the perpendicular transports](gaussian-floor.md). Let $B_0(W)$ denote the finite-system second log cost in that note. Take the iterated joint limits of $B_0(W)/R$ and $\Theta_R$, passing to further subsequences as needed. In the first limit one may form (S1) directly on the finite recentered configuration, since this map is continuous in the vague topology at fixed $R$. The resulting cost $C^\perp(u)$ is a measurable function of $\Theta$. More explicitly, define
$$
  T(b)=\frac{2bb^\top/|b|^2-I_2}{|b|^2}\quad(b\ne0)
$$
and take a smooth radial cutoff $\eta_l$ equal to one up to distance $l$ and zero beyond $2l$ with derivatives at scale $l$. Fix a nonnegative smooth compactly supported $\chi$ on the line with integral one. For a configuration $\zeta$ set
$$
 \begin{split}
 D_l(\zeta;u)
 &=2\pi\beta\sum_{x\in\zeta}\chi(x_2)u(x_1)^2\\
 &\quad+\pi\beta\sum_{\substack{x,y\in\zeta\\ x\ne y}}
    \chi(x_2)\eta_l(x-y)T_{22}(x-y)
                  (u(x_1)-u(y_1))^2 .
 \end{split}
$$
The second sum is ordered. Then
$$
       C^\perp(u)=\lim_{l\to\infty}\Theta(D_l(\cdot;u))
                         \qquad\text{in }L^1.                     \tag{S5}
$$
In particular this representation does not require the random limiting state to be rotation invariant.

For the proof the one-body Jacobian term $\operatorname{tr}((DW)^2)=-2u'u/r$ contributes $o_{L^1}(1)$ after division by $R$. The confinement term is $\beta X(u^2)$. In the pair term insert $\eta_l$. The discarded single-endpoint terms at each moving $x$ use the remote Hessian in [the proof of (Co4)](collars.md). Its contribution in absolute expectation, after dividing by $R$, is at most $C/l$, uniformly for large $R$ after the particle limit. Indeed for each of $O(R)$ unit squares the estimate [(15)](linear.md) costs $O(l^{-1})$ in second moment norm, including the cost of shifting the cutoff center by a bounded amount. The background part vanishes by radial integration in the interior. Multiply by the local count and use Cauchy–Schwarz. The discarded mixed term has both points in the collar, separated by at least $l$. For each first square, a dyadic shell of radius $s\ge l$ meets at most $O(s)$ collar squares and the kernel costs $O(s^{-2})$. Local count moments again give $O(1/l)$ after normalization. These estimates concern the random cost itself in $L^1$, not just its signed mean.

For fixed $l$ the retained terms converge after normalization to the expression in (S5) before the limit in $l$. To see this, assign a patch weight to the first point. If $x=U_{-\theta}z-Re_1$ are its moving coordinates, use $\chi(x_2)$ with a smooth compact cutoff in $x_1$ equal to one on a sufficiently large interval depending on $l,u,\chi$. For a point $z$ in the relevant collar, the integral of this weight against $R\,d\theta$ is $1+O_l(1/R)$. Indeed the cutoff removes the opposite arc, and the change of variable to $x_2$ on the near arc has derivative of magnitude $R+O_l(1)$. Choose the cutoff to cover also the first endpoints within $2l$ of the support. In this patch the rotated field becomes $u(x_1)e_2+O_l(1/R)$ in $C^1$ on the required compact set. Thus the error in the pair integrand is $O_l(1/R)$ even at small nonzero distances by the two velocity differences. The averaged error vanishes by local count moments. The factor $2\pi$ for the patch average and the unordered pair factor $1/2$ give exactly $D_l$.

The apparent discontinuity of its bounded pair kernel at coincidence is harmless. One may cut off distances below $\epsilon$, with $O_l(\epsilon^2)$ expected error by the two-point density bound, then truncate large local counts by uniform higher moments to pass to the weak limit. The bounded second moments of the normalized costs give uniform integrability. This proves (S5). The construction works jointly for finitely many profiles and their polarizations.
