# A strictly larger independent Gaussian component

In the setting of [the Gaussian component theorem](gaussian-floor.md), at each fixed $\beta>0$ and each fixed list of distinct offsets $s_1,\ldots,s_m$, there is $\delta>0$ such that every weak limit in (G1) has an independent Gaussian component with covariance
$$
                  \Sigma+\delta I_m .                            \tag{Pr1}
$$
This strengthens the variance implication of (G1). The gain here is existential. It does not assert a larger component than the separate [even-coupling bound](orbitals.md) when that bound applies.

The key is an almost sure lower bound on the tangential quadratic cost. We work with the random stationary laws from [the circle averages](circle-state.md). Their local entropy bound permits one common compact test for all the laws produced by localization. Two complex integrations by parts detect the response of the tangential score on an isolated pair.

## 1. A local test

Let $u_0$ be a reference profile smooth on a bounded open interval $I$ where its derivative has constant sign and magnitude bounded below by a positive constant. Only this part of $u_0$ will be used until §5. Choose a closed rectangle $K$ with first projection compactly contained in $I$, sufficiently long in the second coordinate that $\rho |K|>4$, with $\rho=1/\pi$. Choose a smooth compactly supported bump $b$ taking values in $[0,1]$, equal to one on $K$, with support in $I\times\mathbb R$. Choose a larger square $B$ and a smooth function $0\le q\le1$ supported in $B$ and equal to one on a fixed neighborhood of $\operatorname{supp} b$.

For all laws $Q$ in [(S3)](circle-state.md), there are common constants $M<\infty$, $\eta>0$ and $p_0>0$ such that with probability at least $p_0$ there are at least two points in $K$, at most $M$ in $B$, and all points in $B$ have second coordinates separated by more than $2\eta$. In fact (S4) gives uniform integrability of $X(B)$ by the entropy inequality applied to $\tfrac12 X(B)\log(2+X(B))$, which has finite exponential moment under the reference Poisson law. The mean count in $K$ therefore ensures positive probability of two or more points there with at most $M$ in $B$, uniformly for some fixed $M$. The separation restriction can then be imposed by decreasing $\eta$. The excluded event has Poisson probability tending to zero, hence uniformly small probability under the entropy bound by binary relative entropy. Take $\eta$ also so small that $q=1$ throughout the $2\eta$-neighborhood of $\operatorname{supp} b$.

For two distinct marked points $z,w$ in a patch, let $h(z,w;\zeta)$ be the following smooth nonnegative weight bounded by one, for the configuration $\zeta$ including both points. Multiply $b(z)b(w)$ by

* a smooth cutoff equal to one at $\zeta(q)\le M$ and zero at $\zeta(q)\ge M+1$,
* a smooth cutoff equal to one at $|z_2-w_2|\ge 2\eta$ and zero at $|z_2-w_2|\le\eta$,
* for each other particle, two smooth distance cutoffs equal to one at distances at least $2\eta$ from the marked points and zero at distances at most $\eta$.

Only particles where $q=1$ can contribute to the last restriction for marks in the support of $b$. We obtain a bounded continuous local function
$$
             H(\zeta)=\sum_{z\ne w\in\zeta}h(z,w;\zeta),
        \qquad       Q(H)\ge p_0.                                \tag{Pr2}
$$
The sum is ordered. Continuity also holds on point configurations allowing multiplicities by counting labels, as the mark and isolation cutoffs remove coincidences.

For a real tangential profile $u$ on the straight patch use velocity $i u(z_1)$ in complex notation $z=z_1+i z_2$. With $D_z=\partial_{\bar z}$, the mixed derivative of the logarithmic pair score is
$$
 \begin{split}
 K_u(z,w)&=D_zD_w\left[-\beta\,\operatorname{Re}
                \frac{i(u(z_1)-u(w_1))}{z-w}\right]\\
 &=\frac{i\beta}{2(\bar z-\bar w)^2}
       \left[\frac{u'(z_1)+u'(w_1)}2
                  -2\frac{u(z_1)-u(w_1)}{\bar z-\bar w}\right].
 \end{split}                                                       \tag{Pr3}
$$
This formula follows by differentiating the conjugate fraction. On the compact pair support of the weight, $K_{u_0}$ never vanishes. If $z_1\ne w_1$, the second term in brackets has nonzero imaginary part by strict monotonicity and tangential separation. If $z_1=w_1$ the first term is nonzero and the second zero. Hence throughout a neighborhood of $u_0$ in $C^1$ on a compact subinterval of $I$ containing the first projection of the bump support,
$$
             \operatorname{Re}\overline{K_{u_0}}K_u\ge c_0>0      \tag{Pr4}
$$
on that support.

## 2. A two-derivative estimate

Work in the finite particle systems before taking the iterated limits. Write $D_i=\partial_{\bar z_i}$ for particle $i$ and use the adjoint
$$
             D_i^*=-\partial_{z_i}+\beta\,\partial_{z_i}H_N .
$$
Away from collisions, $[D_i,D_k^*]=(\beta/2)\mathbf1_{\{i=k\}}$ since the interactions are harmonic there, with mixed holomorphic and antiholomorphic derivatives also zero. For any smooth array $G_{ij}$, $i\ne j$, supported away from collisions involving either mark and with both marks compactly supported in the interior, we have
$$
 \mathbb E\left|\sum_{i\ne j} D_i^*D_j^*G_{ij}\right|^2
       \le C_\beta\,\mathbb E\,\mathcal N(G),\qquad
 \mathcal N(G)=\sum_{i\ne j}
    \left(|G_{ij}|^2+\sum_k |D_k G_{ij}|^2
                 +\sum_{k\ne l}|D_kD_l G_{ij}|^2\right).          \tag{Pr5}
$$
We only need arrays with bounded derivatives at fixed particle number. Indeed in the norm expansion move the two adjoints on the first factor to the other factor, then commute $D_iD_j$ past $D_k^*D_l^*$ and integrate the remaining adjoints back. The no-commutator sum is the expectation of
$\sum_{i\ne j,k\ne l}\overline{D_lD_kG_{ij}}D_iD_jG_{kl}$.
Each single commutator identifies one index pair and gives, up to relabeling, $(\beta/2)\sum_{i,j,l}\overline{D_lG_{ij}}D_jG_{il}$ with the original pair restrictions. Each double commutator gives a scalar multiple of the undifferentiated array norm or its transpose pairing. Cauchy–Schwarz proves (Pr5). For every integration by parts the coordinate being integrated is compactly supported and separated from all other points by its corresponding marked factor or a derivative of that factor. Collisions between the remaining points have measure zero and are not differentiated. In particular there is no contact term in this argument.

## 3. Averaging the probes and localizing the law

Use recentered coordinates and set $z_{i,\theta}=e^{-i\theta}z_i-R$, $\zeta_\theta=\sum_i\delta_{z_{i,\theta}}$. Define
$$
 F_{ij}=R\int_0^{2\pi} e^{2i\theta}
    K_{u_0}(z_{i,\theta},z_{j,\theta})
    h(z_{i,\theta},z_{j,\theta};\zeta_\theta)\,\frac{d\theta}{2\pi}.
                                                                    \tag{Pr6}
$$
The pair kernel times its weight is extended by zero outside the patch. This array is supported on marks in a fixed collar at distance at most a fixed constant from each other and isolated from all others. We have the deterministic estimate
$$
                          \mathcal N(F)\le C R.                    \tag{Pr7}
$$
Indeed in one patch, before averaging, the analogous squared norm is bounded independently of the configuration. The count cutoff leaves at most $M+1$ possible marked points or neighbors entering the distance cutoffs. The only other particle derivatives arise from the cutoff in $\zeta_\theta(q)$. They have bounded square sums because $|\nabla q|^2\le C q$ for a nonnegative smooth function with bounded second derivatives, and $\zeta_\theta(q)\le M+1$ on the support of the cutoff and its derivatives. For mixed derivatives in distinct indices use the product of those square-sum bounds. For each fixed pair of labels, all terms, including derivatives, are supported in an angular set of length at most $C/R$ since the first particle must lie in the patch. Cauchy–Schwarz in this angular set and summation prove (Pr7).

Let $A$ be a real function of finitely many averages $\Theta_R(f)$, with values in $[0,1]$. Take the outer function and each local cylinder function $f$ smooth bounded with bounded derivatives through order two in the respective finite collections of arguments, using smooth compactly supported single-particle tests as in (S2). Here use the finite configuration in (S1). With $\mathcal B$ a fixed-width collar and $C_A$ fixed, deterministic bounds for the first and mixed derivatives are
$$
 \begin{split}
   |\nabla_i A| &\le C_A R^{-1}\mathbf1_{\mathcal B}(z_i),\\
   |\nabla_i\nabla_j A| &\le C_A\mathbf1_{\mathcal B}(z_i)\mathbf1_{\mathcal B}(z_j)
    (R^{-2}+R^{-1}\mathbf1_{\{|z_i-z_j|\le C_A\}})\qquad(i\ne j).
 \end{split}                                                       \tag{Pr8}
$$
Each differentiated average restricts the angle to a set of size $O(1/R)$. Differentiating twice within the same average requires both labels in one patch. By the local count moments, the expected sums of squares in (Pr8) are both $O_A(1/R)$, since the expected number of nearby pairs in the collar is $O_A(R)$. The product rule and (Pr7) then give
$$
       \mathbb E\left|\sum_{i\ne j} D_i^*D_j^*(A F_{ij})\right|^2
                 \le C R\,\mathbb E A^2+O_A(1).                   \tag{Pr9}
$$
In detail the terms with no derivatives on $A$ in $\mathcal N(AF)$ cost at most $CR A^2$. For the other terms multiply the deterministic bound (Pr7) by a constant times the two sums of squares from (Pr8), then take expectations. The leading constant in (Pr9) is independent of the localization $A$.

## 4. A lower bound on every limiting tangential cost

Let $u$ be a smooth compactly supported profile satisfying the neighborhood condition in (Pr4), and $W=u(r-R)e_\theta$ its tangential field. Write $J=J(W)$ and $B=B_0(W)$ for the score and second log cost in [the perpendicular transports](gaussian-floor.md). With $L_W$ the simultaneous derivative in these velocities, integration by parts gives
$$
 \mathbb E[A^2 J^2]
       = \mathbb E[A^2 B]+o(R).                                   \tag{Pr10}
$$
In fact $L_W J=B+J(DW\,W)$ by the flow acceleration formula. The acceleration is of size $O(1/R)$ in the fixed smooth profile norms, so its score has norm $O(R^{-1/2})$ by (G5). The term $\mathbb E[J L_W(A^2)]$ is $O_A(\sqrt R)$ by (Pr8), the collar counts and (G5).

Pair $A J$ with the double adjoint in (Pr9). By two integrations by parts as in (Pr5) we have
$$
 \begin{split}
 \operatorname{Re}\mathbb E
   \left[\overline{\sum_{i\ne j}D_i^*D_j^*(A F_{ij})}\,A J\right]
    &=\operatorname{Re}\mathbb E\sum_{i\ne j}
                      A^2\overline{F_{ij}}D_iD_j J +o(R)\\
    &\ge c_0 R\,\mathbb E[A^2\Theta_R(H)]+o(R).
 \end{split}                                                       \tag{Pr11}
$$
For the inequality note that only the interaction of $i,j$ contributes to $D_iD_j J$. In the local coordinates its mixed derivative equals $e^{2i\theta}(K_u(z_{i,\theta},z_{j,\theta})+O(1/R))$ on the support in (Pr6). This uses the rotation of the two Wirtinger derivatives and $C^1$ convergence of the local velocity field, with fixed separation. Apply (Pr4) and the bounded patch sum of weights.

We justify the product-rule error in the first equality. When both derivatives hit $A$, Cauchy–Schwarz for the arrays, (Pr7), (Pr8) and $\|J\|_2=O(\sqrt R)$ give an error $O_A(\sqrt R)$. For one derivative on $A$ use (Pr8) and
$$
         \mathbb E\sum_{i\ne j}|F_{ij}|\,(|D_iJ|+|D_jJ|)=O(R).
$$
Indeed $|F_{ij}|\le C$ and the marks are isolated by at least $\eta$ and within bounded distance of one another. On a marked unit square the local part of $D_i J$ is bounded by a constant times one plus the count on a fixed enlarged square, by separation of the marked point. For the remote part differentiate the score in the marked coordinate. The coefficient from differentiating the velocity multiplies the remote force including the confinement. The terms where the Hessian multiplies the marked velocity use the remote Hessian. Their suprema have bounded moments by [(15)](linear.md) and the background formula as in [(Q8)](local-lower.md). The remaining remote terms have velocities at other moving points with a kernel bounded by $C/(1+|z_i-z_l|^2)$, summable in fixed moment norms along the collar by the same dyadic estimate. Summing with local count factors for the marks gives the asserted bound. This proves (Pr11).

Take joint limits as in [(S5)](circle-state.md) with $A$ converging to the same test $A_\infty$ of $\Theta$. All errors above tend to zero after division by $R$, with the particle limit first. The array Cauchy–Schwarz bound from (Pr9)–(Pr11), followed by (Pr2) for the weighted mixture (S3) with weight $A_\infty^2$, yields
$$
  c_0^2p_0^2(\mathbb E A_\infty^2)^2
    \le C\,\mathbb E A_\infty^2\,
                   \mathbb E[A_\infty^2 C^\perp(u)] .
$$
Here uniform integrability on the right follows from (G5). The localization functions approximate indicators of all events measurable with respect to $\Theta$ in $L^2$. A countable family of bounded smooth cylinder tests determines the measure, and finite-dimensional bounded measurable tests of their integrals can be approximated in $L^2$ by smooth functions in $[0,1]$ for indicator approximation. Since $C^\perp(u)$ is measurable with respect to $\Theta$ by (S5), this gives
$$
                  C^\perp(u)\ge d>0\quad\text{almost surely}.      \tag{Pr12}
$$
The lower bound $d=c_0^2p_0^2/C$ is common to all smooth profiles in the specified neighborhood. The negligible errors may depend on the full profile, which is held fixed until after taking the two limits.

## 5. Matrix consequence

Approximate $u_j(s)=e^{-a|s-s_j|}$ as in [the proof of (G1)](gaussian-floor.md), taking the approximations to converge also in $C^1$ on compact intervals off the offsets. Every nonzero linear combination of the limiting profiles has a derivative with fixed nonzero sign on some bounded interval avoiding all the offsets. Otherwise it would be constant on the complementary intervals, hence identically zero by continuity and decay, contrary to linear independence. Apply §§1–4 at each such reference combination with coefficient vector on the unit sphere. The neighborhoods of (Pr4) cover that sphere. By compactness choose finitely many, shrinking them first to half the tolerance, so that all sufficiently accurate smooth approximations satisfy one of the original neighborhood conditions in every unit direction. Thus the same positive $d$ works in (Pr12) for all these directions. Using first a countable dense set and then continuity of the quadratic form, the limiting tangential matrix satisfies $C^\perp\ge d I_m$ almost surely.

In the notation of (G6), $C\le L-d I_m$. Decrease $d$ if necessary so that $L-d I_m$ is positive definite with a uniform lower bound for sufficiently accurate approximations. The same completion by an independent normal in that proof now uses $L-d I_m$ instead of $L$, giving covariance $K(L-d I_m)^{-1}K^\top$. With $D_{ij}=e^{-a|s_i-s_j|}$, pass to the profile limit to obtain
$$
                  4D(4aD-d I_m)^{-1}D .
$$
This exceeds $D/a=\Sigma$ by a positive definite matrix because $D$ is positive definite. Split off a smaller independent Gaussian with covariance $\Sigma+\delta I_m$ for some $\delta>0$. This proves (Pr1).
