# Curved boundaries and different transition widths

We extend [the disk result](smooth-edge.md) to smooth bounded planar domains with nowhere vanishing boundary curvature, without assuming isotropy of the plasma. We also obtain independence across widely separated smoothing scales on the **same** boundary.

Keep the ensembles, centers, inverse temperature and limiting conventions of (Ed1). Let $A$ be such a domain with compact smooth embedded boundary and signed distance $d_A$, negative inside. The following formula uses $d_A$ only in a tubular neighborhood, with the test constant elsewhere on each side. Let $w\to\infty$ and $w/R\to0$, and $f$ be as in (Ed1). Put
$$
          F(x)=\sqrt{w/R}\ f(d_{RA}(x)/w),\qquad
          d_{RA}(x)=R d_A(x/R).
$$
Then the centered statistic satisfies
$$
     Z(F)\ \Longrightarrow\
       \mathcal N\!\left(0,\frac{|\partial A|}{2\pi\beta}
                                     \int f'(s)^2\,ds\right)        \tag{Cu1}
$$
with convergence of the variance. In a finite collection of these statistics one can vary the domains, profiles and widths. If the deterministic covariances
$$
          \frac1{2\pi\beta}\int\nabla F_i\cdot\nabla F_j             \tag{Cu2}
$$
have limits, the joint limit is centered Gaussian with those covariances. In particular groups whose widths have ratios tending to zero or infinity are independent in the limit. The Gaussian vector is again independent in the joint limit of any finite collection of centered counts divided by $\sqrt R$ in domains $RB$ with bounded smooth $B$, whenever these latter statistics converge in law. The sharp boundaries in this independence statement do not need a curvature condition.

## 1. A spectral measure without angle averaging

We use the same score error $D(F)$ as in [smooth.md](smooth.md). For any particle limit $P$, the quadratic form
$$
          \mathcal V_P(F)=\lim_{N\to\infty}\mathbb E |D(F)|^2
$$
along the corresponding subsequence exists for all smooth compactly supported tests, extended complex linearly inside $D$. It has a positive spectral measure $\omega_P$ whose rotation average is (Ed3).

To verify this it suffices to treat the second moment of $J(v)$ for smooth compactly supported real $v$. The cross term with $Z(F)$ is given by integration by parts and the intensity. For the score use (G3) or the change-of-variables identity preceding it. The limiting one-body terms are translation invariant. For the pair Hessian use the radial cutoff argument of [(Co4)](collars.md) before angular averaging. It used no symmetry of the field up to that step. At fixed support the remote error is bounded by $C_v/l$ at cutoff radius $l$ larger than twice the support diameter and larger than a fixed constant. The interior expression passes to the particle limit, with the near-coincidence issue disposed of by the bounded difference kernel and the two-point bound. The resulting limit is translation invariant because the cutoff depends only on the separation. This argument also gives continuity of the quadratic form on any fixed compact support, with a bound by the squared $C^2$ norm of the scalar test: use a fixed enclosing box, the local Lipschitz bound and local moments for the interior, and the same remote error estimate with a fixed cutoff.

For clarity one can apply Bochner–Schwartz as follows. Polarize the quadratic form to get a translation-invariant positive sesquilinear form. The compact-support bound just proved on each translate of a unit box and the triangle inequality for the seminorm give continuity on Schwartz space by a smooth partition into unit boxes and summation. Its distribution kernel depends only on the difference of the arguments. Indeed after the linear change to difference and base coordinates the latter derivatives of the kernel are zero by translation invariance, so testing in the base variable depends only on the integral in that variable. This gives a positive-definite tempered distribution in the difference variable. Thus
$$
             \mathcal V_P(F)=\int |\widehat F|^2\,d\omega_P .
$$
For radial tests it has already been calculated in (Ed3). By radial Schwartz approximation and polarization the rotation average of the measure equals $\omega$ there, including at the origin. In particular (Ed5) applies to $\omega_P$ on disks **without any angular restriction**.

## 2. Fourier and variance estimates

The bound (Ed8) holds for the new $F$. For its proof integrate by parts once along the Fourier direction $k/t$. This costs $1/t$ and leaves a first derivative supported in the collar. Parameterize it by $x=R\gamma(v)+w s\,n(v)$ using unit-speed boundary coordinates and the outer normal. The area element is $Rw(1+O(w/R))\,dv\,ds$. The derivative is of scale $1/\sqrt{Rw}$ with fixed bounded $v$ derivatives after scaling. For fixed $s$ in the derivative support, oscillation in $v$ gives a factor $C(1+Rt)^{-1/2}$ uniformly in the frequency direction. Indeed the parallel curves after division by $R$ have speeds bounded below, uniformly bounded derivatives of each fixed order, and absolute curvature bounded below. Split into finitely many short arcs on which either the first phase derivative is bounded away from zero or the second has constant sign and magnitude bounded below, factoring out $Rt$. Such bounds follow from the tangent and normal components of the direction and compactness. One integration by parts or the second derivative van der Corput estimate gives the stated factor, using the trivial bound for $Rt\le1$. This proves (Ed8) at $m=0$. The same argument for $\Delta^m F$ has the additional factor $w^{-2m}$ from the derivatives. In the collar coordinates differentiation in the normal direction costs $w^{-1}$ and in the tangential direction $O(R^{-1})$, with the metric factors and their fixed $(v,s)$ derivatives uniformly bounded after taking out these scales. Divide by $t^{2m}$ as before.

By (Ed5) and the same shell sum this proves (Ed9), also for finite linear combinations by the triangle inequality. Formula (Cu2) for the limiting covariances now follows from integration by parts as in §3 of [smooth-edge.md](smooth-edge.md). The diagonal value in (Cu1) follows from the area element. For widths $w_i\le w_j$, the overlap has area at most $C Rw_i$, giving a bound $C\sqrt{w_i/w_j}$ for (Cu2).

## 3. Random terms in the characteristic function identity

For use in (Ed10) we verify concentration of $X(\nabla F_i\cdot\nabla F_j)$ even on intersecting collars. Let $h=\nabla F_i\cdot\nabla F_j$ and $m=\min(w_i,w_j)$. It is supported in the narrower collar and
$$
             |\partial^\alpha h|\le
           C_\alpha(R\sqrt{w_iw_j})^{-1} m^{-|\alpha|}.
$$
Partition that collar with smooth cutoffs on squares of scale $m$, with the corresponding derivative bounds. There are $O(R/m)$ squares since the area of an enlarged collar is $O(Rm)$. By (26) with the uniform seminorm bound in (Sm3), summing the second norms of the centered pieces costs at most
$$
                 C\,\frac{\log(2m)}{m\sqrt{w_iw_j}}=o(1) .
$$
The estimate for differentiating a sharp indicator in (Ed10) uses only its boundary length $O(R)$, via smooth transitions along the normal, and the uniform gradient bound on the test. It therefore applies to the present sharp counts, giving $o(1)$ for every finite linear combination of the smooth statistics. Repeating the characteristic function argument proves the joint assertions by taking arbitrary linear combinations. For the independence statement only the bounded characteristic functions of the sharp statistics and their assumed convergence in law are needed.
