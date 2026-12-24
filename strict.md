# A strict gain beyond the higher derivative and orbital components

Use [the higher derivative construction](higher-score.md) at $\beta>2$. Set $\kappa=\beta/2$. For **noninteger** $\kappa$ use $m=\lceil\kappa\rceil$. For **integer** $\kappa=p$ use $m=\infty$ and $E_\infty(x)=\exp(x)$, via [the extension to every order](all-orders.md). Write $V^{(m)}$ for (Hd1) with these conventions. We prove that for any fixed distinct offsets there is $\eta>0$ such that every weak limit of the vector of sharp counts in (Hd1) admits an independent Gaussian component of covariance
$$
                         V^{(m)}+\eta I .                          \tag{Ex1}
$$
In particular for even couplings $\beta=2p>2$, the independent component for one count is strictly larger than the orbital variance $1/\sqrt{\pi p}$. This implies a strict gap in the variance coefficient even for $p=2$. There is no such gap above the orbital variance at $p=1$. The argument below concerns **weak limits** and gives no corresponding strict improvement to the log costs of moderate tails.

## 1. The seminorm of the missing variance

Keep the random law $\Theta$ of [circle-state.md](circle-state.md). In the notation of (Hd2), (Hd11) write $J=2\operatorname{Re}T$, $J^\perp=2\operatorname{Im}T$. For a finite list $f$ of real smooth profiles of compact support (at most $m$ profiles), let
$$
       \|f\|_L^2=8\int G_t(P_f(t,\cdot))\,\frac{dt}{2\pi},
       \qquad B(f)=\|f\|_L^2-C(f,f)
$$
where $C$ is the limiting conditional matrix of differentiated scores. In particular $0\le B(f)\le\|f\|_L^2$ and $\sqrt{B}$ is a seminorm. For each smooth localization $A$ of the form in (Hd5), with limiting value $A_\infty$,
$$
      \lim R^{-1}\mathbb E[A^2 (J^\perp)^2]
                   =\mathbb E[A_\infty^2 B(f)] .                   \tag{Ex2}
$$
Indeed $(J^\perp)^2=4|T|^2-J^2$. Apply (Hd6) and the localized replacement just after (Hd11). These quantities depend on a subsequence but the deterministic estimates below will be uniform.

We can work on one probability-one set with a continuous quadratic form $B$ on the $L$ completion. Use a countable dense collection at all permitted finite orders, including any needed profiles below and their rational translates, then a diagonal subsequence. By (Hd11) the inequalities and polarization hold simultaneously on its rational span. Both quadratic forms extend by continuity. The form $B$ is invariant under translation of the profiles by the same real amount. For $L$ this is Plancherel. For $C$ use its construction from (Hd8) by local integration against $\Theta$. Translating the profiles simply changes the patch center in the first coordinate, and $\Theta$ is stationary. In making this argument one can first translate the cutoff for the remote force as well. The same approximation by (31) applies to either cutoff at a fixed displacement, so their difference vanishes in the limit. The pair separation cutoff and the patch weight in the second coordinate are unchanged. This gives invariance first at rational displacements and then at all displacements by strong continuity in $L$.

## 2. A strain on a wide interval of offsets

Take real $g\in C^\infty_c(\mathbb R)$ equal to $s^2/2$ on $[-1,1]$ and put $g_l(s)=l^2g(s/l)$. Use just two profiles
$$
    f^{[l]}_1=g_l'/(2\kappa),\qquad
    f^{[l]}_2=-g_l''/(8\kappa^2).                                   \tag{Ex3}
$$
For all sufficiently large fixed integers $l$ we claim
$$
                        B(f^{[l]})\ge d>0                          \tag{Ex4}
$$
almost surely, with $d$ independent of $l$ and of the limit. The leading nonzero term in the pair probe will be proportional to $\kappa-1$.

Use the fixed isolated-mark test $h$ and the function $H$ from [(Pr2)](pair-probe.md) with an arbitrary bounded first-coordinate interval containing zero, choosing its rectangle long enough as there. Take the whole patch in a fixed disk. In particular the distances of either marked point from all others are bounded below by the fixed isolation cutoff on the support. In the complex coordinate of a patch consider the holomorphic derivatives $\partial_i=\partial_{z_i}$, keeping conjugate variables fixed in differentiating real smooth expressions. We claim that for marks $z_i,z_j$ in this patch, $b=z_i-z_j$,
$$
   \partial_i\partial_j T
       =\frac{3(\kappa-1)}{2\kappa b^4}
                       +\mathcal R_{ij}.                           \tag{Ex5}
$$
The equality is in rotated coordinates with the same score, and the error will be controlled **after** patch averaging. Here are the calculation and the bounds.

Up to errors tending to zero at fixed $l$ on the patch, the first profile in the moving frame is $x_1/(2\kappa)$ and the second is the constant $c=-1/(8\kappa^2)$. First do the calculation with these replacements at the two marks, and use the same constant $c$ for the second profile at *every* particle. This replacement outside the patch is used only to compute a finite algebraic derivative. The first-order score contributes just
$$
  \partial_i\partial_j\left(-\kappa
                   \frac{f_1(z_i)-f_1(z_j)}{b}\right)
                              =\frac{\bar b}{2 b^3}.
$$
For the second-order score the constant coefficient multiplies $\sum_k(\omega_k^2-\partial_k\omega_k)$ in rotated coordinates. Up to one-particle terms this sum is
$$
            -2\kappa^2\sum_{k<h}\frac{\bar z_k-\bar z_h}{z_k-z_h}
                +2\kappa(\kappa-1)\sum_{k<h}\frac1{(z_k-z_h)^2}.
$$
Indeed the constant shift of the confining gradient drops out of differences, and the three-particle terms cancel by the sum of the three simple partial fractions $\sum_{\rm cyc}1/((z_i-z_j)(z_i-z_k))=0$. The mixed derivative times $c$ is
$$
             c\left(4\kappa^2\frac{\bar b}{b^3}
                                -12\kappa(\kappa-1)b^{-4}\right).
$$
Adding the first-order term proves the displayed main term. Also $D_iD_j T=0$ off collisions by (Hd4), since the indices are distinct. Hence $D_iD_j J^\perp=i\,\overline{\partial_i\partial_j T}$ in patch coordinates.

Let $F_{ij}$ be the array of (Pr6), using in place of its $K_{u_0}$ the function
$$
             K_*(b)=i\,\frac{3(\kappa-1)}{2\kappa\bar b^4}.
$$
The phase $e^{2i\theta}$ accounts for the two derivatives $D_iD_j$ in absolute coordinates. Its modulus is one. On the fixed support of the pair probe $|K_*|$ has a strictly positive lower bound. Equations (Pr5)–(Pr9) apply verbatim, with leading constants independent of $l$.

At the two marked particles the profile replacements above have errors $O_l(1/R)$ in all required derivatives, by smooth convergence of the local frames. In the mixed derivative these errors multiply bounded functions of the separated pair and polynomials in the two forces and their fixed same-mark derivatives. Their absolute expectations summed over the marked pairs in a fixed patch are $O_l(1/R)$ by isolation, the local count bounds and (15) with a fixed cutoff. Indeed the full force and its derivatives at an isolated mark have all fixed moments in such sums, separating off the other points within a fixed neighborhood and applying the remote estimate including confinement as in (Hd9). In particular no large deterministic shift of the confining gradient remains in the error estimate.

At a third particle $k$ only the square of its force contributes to the mixed derivative. The remaining error is exactly
$$
   2\kappa^2\sum_{k\ne i,j}
      \frac{f_{2,R}^{\rm rot}(z_k)-c}
           {(z_k-z_i)^2(z_k-z_j)^2},                               \tag{Ex6}
$$
where $f_{2,R}^{\rm rot}$ is the second profile in the rotated frame including its angular factor relative to that frame. Its supremum is bounded independently of $l$. On $|z_k|\le l/2$ its difference from $c$ is $O_l(1/R)$ in patch coordinates. The contribution from there vanishes in the averaged expectation by isolation. For $l$ much larger than the fixed patch the rest is bounded by $C\sum_{|z_k|>l/2}|z_k|^{-4}$ for each marked pair. Multiply by $A^2$ and the patch weights and average in angle. The total weight of the marked pairs in a patch is bounded deterministically. In the limit this tail costs at most
$$
                     C l^{-2}\,\mathbb E A_\infty^2.               \tag{Ex7}
$$
For details, first cut off at fixed radius $M>l$ and pass to the joint limit with $\Theta_R$ using the local moment estimates. Circles are null under its mean. The weighted mixture with weight $A_\infty^2$ has intensity $\rho$ after normalization by [circle-state.md, §1](circle-state.md), giving the bound by integrating $|z|^{-4}$. It also holds if the weight has mean zero. We spell out the remote truncation to avoid any requirement at the physical wall. If $b_N=\sqrt N-|z_N^{\rm ctr}|$, use the bulk intensity bound up to $b_N/2$ about the patch center for $N$ sufficiently large at fixed $R$. Outside that distance the whole contribution is $O(N/b_N^4)=o(1)$ by the bulk margin. Thus the tail estimate requires no assumption about the wall region.

Pair $A J^\perp$ with the double adjoint of $A F_{ij}$ as in (Pr11). The product-rule errors are $o(R)$ at fixed $l$ also for these scores. For two derivatives on $A$ use (Pr7)–(Pr8) and $\|J^\perp\|_2=O_l(\sqrt R)$. For one derivative on $A$ it suffices to have
$$
               \mathbb E\sum_{i\ne j}|F_{ij}|\,
                        (|D_i J^\perp|+|D_j J^\perp|)=O_l(R).
$$
For the same-mark term use isolation as above. For contributions from a different particle $k$ in the collar use the bound after (Hd9) with order two. Close distances to the mark are bounded below by the isolation cutoff and the force at $k$ is needed only to the first power. At distances above one the bound is $C_l(1+\xi_k)/|z_i-z_k|^2$. The dyadic sum over the fixed-width collar and the local moment bounds in (Hd9) give the required estimate. The two integrations themselves cause no collision term, since the derivatives transferred to the score act at isolated marks and the other possible singularities are integrable.

The normalized pairing has real part at least
$$
           \big((\inf |K_*|)^2 p_0-C l^{-2}\big)
                                     \mathbb E A_\infty^2
$$
in the limit inferior by (Pr2), (Ex5) and (Ex7), the infimum taken on the support. Choose $l$ large enough to retain half the positive term. Now Cauchy–Schwarz, (Pr9) and (Ex2) give
$$
              \mathbb E[A_\infty^2 B(f^{[l]})]
                                \ge d\,\mathbb E A_\infty^2
$$
with a common $d>0$. The localization argument following (Pr11) proves (Ex4). All these inequalities can be imposed simultaneously for integer $l$ sufficiently large.

## 3. Transfer of the gain by translation invariance

Let $\mathcal P(g)$ denote the element of the completed score space represented by the optimal polynomial (Hd13) for a profile $g$. Here we allow both smooth compactly supported $g$ and finite linear combinations of sharp half-lines. For $m=\infty$ use the limit of the optimal polynomials at orders $n\to\infty$. These are the projections of one onto the nested subspaces of degree at most $n$ and zero constant term, times the prefactor in (Hd13). The difference of their squared norms thus gives the squared norm of the difference. Since $0\le M_n(t)\le\min(1,t^2/(4\kappa))$, dominated convergence gives convergence in the integrated norm even for the half-lines. The value in the completion does not require the use of an infinite-order differential operator. At each finite order, smooth approximation of the half-lines and the profile approximation in (Hd13) suffice.

For the compactly supported $g_l$ above we compare with **half** the trial profiles, because the evaluation pairing of (Hd13) has a factor one half. We have
$$
            \|\mathcal P(g_l)- \tfrac12 f^{[l]}\|_L^2
               \le C_\kappa \int (|t|^6+|t|^8) |\widehat {g_l}(t)|^2\,dt
               =O_\kappa(l^{-1}).                                  \tag{Ex8}
$$
In fact write $q_t=it/2$. Relative to the scalar factor $\overline{\widehat {g_l}(t)}/2$ the polynomial for half of (Ex3) is
$$
          \overline{q_t}\,z/\kappa-
                          \overline{q_t}^{\,2}z^2/(2\kappa^2).
$$
For $|t|\le1$ it differs from $B_t$ in the proof of (Hd13) by $O_\kappa(|t|^3)$ in the $G_t$ norm. For order two expand the displayed formula there. For any higher order the squared distance between the order-two and the higher projections is $M_m(t)-M_2(t)=O_\kappa(t^6)$, uniformly up to the infinite limit. For $|t|>1$ the optimum has norm at most one. The trial polynomial has norm bounded by $C_\kappa(1+|t|^4)$ there, so for this range we use the additional $|t|^8$ in the integrand in (Ex8). Its contribution is $O_\kappa(l^{-3})$ by scaling. Thus the asserted decay follows. By (Ex4), $B(f^{[l]}/2)\ge d/4$. Using the triangle inequality for $\sqrt B$, fix one sufficiently large $l$ with
$$
                     B(\mathcal P(g_l))\ge d/16                     \tag{Ex9}
$$
uniformly almost surely.

Now take any nonzero real vector $x$ and let $G(s)=\sum_j x_j\mathbf1_{\{s\le s_j\}}$. The multiplier $\widehat{G'}(t)/(it)$ is smooth and nonzero off zero and a discrete set, by linear independence of the exponentials. Approximate $\widehat {g_l}$ by multiplying it by an even smooth cutoff of compact support avoiding zero and those zeros. This approximates $\mathcal P(g_l)$ arbitrarily closely in $L$, by dominated convergence. Each such approximant is a real convolution of translates of $\mathcal P(G)$: the Fourier multiplier in the underlying profiles is the cut-off transform divided by $\widehat{G'}(t)/(it)$. It is smooth, compactly supported and conjugate symmetric, hence its inverse transform $h$ is real and integrable. In the polynomial convention of (Hd13) the multiplier is conjugated, just as a translation by $v$ multiplies the polynomial by $e^{itv}$. Thus the approximation is the integral against $h(v)\,dv$ of the translates by $v$ in the completed real Hilbert space.

Choose a fixed approximation with $L$ error below $\sqrt d/8$. By translation invariance and (Ex9) the seminorm of the approximant is at least $\sqrt d/8$ and at most $\|h\|_1\sqrt{B(\mathcal P(G))}$. This gives a deterministic strictly positive lower bound for $B(\mathcal P(G))$ for each fixed $x\ne0$. Continuity, with modulus controlled by the deterministic $L$ norm, and a finite covering of the unit sphere give a single lower bound $d_*>0$ there. The bound is uniform over the chosen weak limits.

## 4. Return to the law of sharp counts

Approximate the $b$ optimal half-line vectors by finite-order score profiles of compact support, and simultaneously approximate the indicators by the smooth statistics following (Hd13). The deterministic score matrix $L$ tends to $V^{(m)}$ by the projection identities there. So does $K$, since the evaluation pairings in (Hd7) for any score of finite order are the real $L$ inner products with the optimal vectors for the smoothed statistics, including when those vectors are defined by the infinite-order limit. For sufficiently accurate approximations the conditional score matrix obeys
$$
                         C\le L-(d_*/2)I
$$
by the uniform seminorm bound just proved. Decrease $d_*$ if needed for positivity of the right side, using strict positive definiteness of $V^{(m)}$ as in (Hd13). For these finitely many statistics apply (Hd12) and the Gaussian completion with $L-(d_*/2)I$ in place of $L$. Passing to the sharp limits by the tightness argument of [higher-score.md, §5](higher-score.md) gives an independent Gaussian component of covariance
$$
       V^{(m)}\big(V^{(m)}-(d_*/2)I\big)^{-1}V^{(m)} .
$$
This exceeds $V^{(m)}$ by a positive definite matrix. Splitting off a smaller independent Gaussian gives (Ex1). For $m=\infty$ the diagonal entry of $V^{(m)}$ is $1/\sqrt{\pi\kappa}$ by integration by parts in (Hd1). The gain comes from the isolated pair term proportional to $\kappa-1$ and hence does not extend by this argument to the exactly solvable case $\beta=2$.
