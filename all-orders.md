# Arbitrary score orders at even coupling

Let $\beta=2p$ with $p$ a positive integer. Use the normalization, iterated bulk limits and profile notation of [higher-score.md](higher-score.md), so $\kappa=p$. **For every fixed finite $m$**, formulas (Hd5)–(Hd8) and the conditional conclusions (Hd11)–(Hd12) remain true with the definitions (Hd2), (Hd4), (Hd6), (Hd7) at that $m$. In particular the independent Gaussian component in (Hd1) holds with
$$
                      M_\infty(t)=1-e^{-t^2/(4p)} .               \tag{Ao1}
$$
We will also keep the conditional covariance as a single translation-invariant form on the profiles. The argument for this last property applies at all positive $\beta$ within the orders of [higher-score.md](higher-score.md).

## 1. Removing the singularities in the adjoint calculation

At finite particle number write $c=z_N^{\rm ctr}$ and $\Delta=\prod_{i<j}(z_i-z_j)$. The density is proportional to $|\Delta^p|^2$ times the Gaussian weight $\exp(-p\sum_i|z_i+c|^2)$ on the admissible product domain. In the Gaussian space use
$$
 B_i^*=-\partial_{z_i}+p\overline{z_i+c}.
$$
Multiplication by $\Delta^p$ intertwines $D_i^*$ with $B_i^*$ off the diagonals, and commutes with $D_i=\partial_{\bar z_i}$. In particular
$$
     \Delta^p (D_i^*)^n f_{n,R}(z_i)
                           =(B_i^*)^n(\Delta^p f_{n,R}(z_i)).      \tag{Ao2}
$$
The right side is smooth everywhere. Compute $\mathbb E[A |T|^2]$ in this Gaussian space with the same localization $A$ as in (Hd5). Moving adjoints and using $[D_i,B_j^*]=p\mathbf1_{\{i=j\}}$ gives (Hd4) with $B_i^*$ in place of $D_i^*$. Derivatives $D_i$ never differentiate the holomorphic factor. In particular any positive number of them on the tested term at $j\ne i$ gives zero. The test in the integration coordinate is supported away from the wall at each step. No diagonal truncation is needed.

After moving the remaining adjoints back, the undifferentiated copies of $\Delta^p$ restore the particle density. This proves the unweighted identity of §2 of [higher-score.md](higher-score.md) first, hence $\|T\|_2=O_m(\sqrt R)$. In the weighted calculation the terms with all initial derivatives on $A$ are again bounded by this norm times $O_A(1)$, and the other terms with differentiated $A$ cost $O_A(1)$ in total by the collar count bound. This proves (Hd5) and hence (Hd6). The same multiplication on both sides of the pairing for $\mathbb E[A\sum_i\overline{U_i}D_i g_R]$ proves (Hd7).

## 2. Integrability of the ordinary derivatives

On each fixed bulk patch $B$ and for every fixed $k$ the factorial density satisfies
$$
      \rho_N^{(k)}(w_1,\ldots,w_k)
           \le C_{B,k,p}\prod_{a<b}|w_a-w_b|^{2p}.                \tag{Ao3}
$$
Constants are uniform in the position of the patch in the iterated limits. Indeed take a disk about $w_*$ containing the patch. In the joint density before integrating the other labels, divide out the mutual factors of these $k$ marks and multiply by $\exp(p\sum_a |w_a-w_*|^2)$. The resulting function extends across the diagonals and is separately subharmonic, being a squared holomorphic modulus in each mark up to constant factors. For each variable bound its value by a constant times its integral on a surrounding concentric annulus, choosing the $k$ annuli mutually separated with positive gaps. This follows by the subharmonic Poisson inequality on each surrounding circle, whose kernel is bounded on the inner disk, followed by radial integration. All radii are fixed and eventually lie inside the wall. On these annuli the factors divided out are bounded below and the Gaussian correction is bounded above. Integrating out the other particles and summing distinct labels now costs at most a fixed local count moment, available by [local.md, §1](local.md) and [bulk.md](bulk.md).

We describe a substitute for (Hd9). At a mark $i$ and for a fixed smooth profile $f$ the coefficient of $u^n/n!$ in the following formal Taylor expression is $(D_i^*)^n f(z_i)$,
$$
  e^{p\overline{z_i+c}\,u}
     f(z_i-u,\bar z_i)
        \prod_{j\ne i}\left(1-\frac{u}{z_i-z_j}\right)^p .         \tag{Ao4}
$$
Here the notation for $f$ uses its finite Taylor jet with $\bar z_i$ held fixed. This is (Ao2) with the Gaussian factor included in the differentiation. Split the product at distance one, freezing the split before taking a derivative. For close particles each monomial uses at most $n$ neighbors and each edge $\{i,j\}$ with exponent at most $p$. One extra ordinary derivative can raise the exponent by one on **one** edge. The far coefficients are polynomials in the logarithmic Taylor coefficients
$$
 p\overline{z_i+c}-p\sum_{\rm far}(z_i-z_j)^{-1},
 \qquad -\frac p r\sum_{\rm far}(z_i-z_j)^{-r},\quad r\ge2.
$$
These coefficients and their derivatives in the mark, including the supremum for marks in any unit square, have all fixed moments bounded uniformly. Indeed one can replace the split by a fixed smooth cutoff based at the square with error bounded by a constant times a fixed enlarged count. The remaining fields combine with the confinement as in [local-lower.md, (Q8)](local-lower.md), using the disk background. Apply the deterministic estimate in the proof of [(15)](linear.md) and the integrated field moments of [local.md, §1](local.md). A derivative in a different far particle $j$ contributes a factor bounded by $C_m |z_i-z_j|^{-2}$ times bounded-moment coefficients.

For clarity, sums of absolute values over one bounded patch of any of the following types have the indicated norm bounds for some $\eta>0$ depending on $m,p$.

* A single marked velocity or score has bounded $L^{2+\eta}$ norm.
* A product of two such terms with at most one ordinary derivative in total has bounded $L^{1+\eta}$ norm. This includes coinciding marks, distinct marks in the patch, and additional fixed powers of its count.

Indeed expand the finite sums of near monomials, grouping equal labels. Each product then involves boundedly many distinct labels, all in a fixed enlargement of the patch. For a single term raised to power two or for a product of two terms, the inverse exponent on each edge is at most $2p$, except for a possible additional one on the single differentiated edge of the product. By (Ao3) the density cancels all but that one. Increasing the moment by $\gamma>0$ adds at most $(2m+1)\gamma$ to the sum of positive inverse exponents after cancellation, since the total degree before the moment is at most $2m+1$. Choose $(2m+1)\gamma<1$. The integrand on the enlarged patch is bounded by a constant times one plus the corresponding power of the inverse minimum separation, integrable by summing over pairs. To pass from monomials to their sum use $(\sum_{j=1}^n a_j)^q\le n^{q-1}\sum_j a_j^q$ for $a_j\ge0$. The polynomial count factors can be handled by expanding an integer power of the count as additional marks or by Hölder with the available spare exponent. The same Hölder argument handles the bounded-moment coefficients, decreasing $\eta$ below $\gamma$ if needed. This proves the two bounds.

At distance greater than one the two-mark derivative in (Hd8) is bounded by the product of two single-mark majorants of the first type times $C |z_i-z_j|^{-2}$, by differentiation of the far coefficients in (Ao4). Here a single-mark majorant means the finite sum of absolute near monomials times a polynomial in the absolute far coefficients and the profile derivative bounds. Hölder gives the second type of estimate per pair of unit squares after taking out the kernel. The fixed-width collar shell summation of §3 of [higher-score.md](higher-score.md) therefore discards distances above $L$ at cost $O(1/L)$ in some $L^{1+\eta'}$ after division by $R$, with $\eta'>0$. This proves the uniform integrability in (Hd8). The first bound also gives $\|L_U A\|_2=O_A(1)$ by the collar covering and the $O_A(1/R)$ derivative bound.

For the first-order integrations of §4 of [higher-score.md](higher-score.md), insert smooth cutoffs excluding pair distances below $a$ and equal to one beyond $2a$. At fixed $N$ each velocity and score has exponent at most $p$ on each pair by (Ao4), so a product of two multiplied by the density is locally bounded. On a cutoff derivative its integral costs $O_N(a)$, using area $O(a^2)$ and derivative $O(1/a)$. Polynomial growth at infinity is absorbed by the Gaussian. Products with one ordinary derivative on the score are integrable as proved above, or directly at fixed $N$ by the single leftover inverse power. These are all the terms needed for (Hd11)–(Hd12), including the derivative of a bounded smooth function of the normalized statistics and scores. The ordinary first-order integrations therefore have no boundary contribution on the diagonals either.

## 3. A common stationary conditional form

Here and below keep a limiting random law $\Theta$ from [(S1)](circle-state.md). We give details of the passage to the local representation since the field in (Hd10) is centered at a chosen point. The proof also covers the admissible orders at other $\beta$ using (Hd9) in place of §2 here.

Fix the marked-pair cutoff $L$ as above. In moving coordinates $x=e^{-i\theta}z-R$ assign the first mark a smooth compact tangential weight of integral one as in (S5), and a normal cutoff one on the support in question. In the straightened profile expressions use the local force
$$
       \kappa\left(\overline{x_i-b}
          -\sum_{j\ne i}\frac{\chi((x_j-b)/l)}{x_i-x_j}\right),
                \qquad b\in\mathbb R,                              \tag{Ao5}
$$
where $b$ is any fixed normal displacement and $l$ is sufficiently large for the entire patch. This gives (Hd10) at $b=0$. The background contribution is exactly $\overline{x_i-b}$ by the same radial disk calculation. Derivatives in the evaluation position hold the other sources fixed. All derivatives in different marked particles use the plateau of the cutoff. The remote-field difference and its needed derivatives converge to zero in every fixed finite moment by [(31)](dlr.md), (15) and interpolation as in the proof of (Hd10). Translation of the cutoff center by any fixed $b$ preserves these estimates. At even coupling apply this substitution to the far logarithmic coefficients in (Ao4), retaining the near factors exactly. In particular no derivative of a cutoff on a distant source is being used in the near expansion. Differences of far polynomials tend to zero in all fixed moments and the inverse-distance factors allow Hölder by §2. Hence for either statistic in (Hd8) the normalized replacement costs $o_l(1)$ in $L^1$ in the iterated limits at fixed $L$.

The rotation and straightening in §3 of [higher-score.md](higher-score.md) now apply. The $O_L(1/R)$ errors in the fixed smooth profile jets are harmless by the same moment bounds, and the normalization is $2\pi$ times the patch average. The split at distance one was only used to estimate the monomials. The actual localized expression is smooth off the diagonals by its definition using (Ao5). At fixed $L,l$ first truncate counts and exclude small separations as there to pass to bounded continuous tests of $\Theta_R$. Removing these restrictions is valid in $L^1$ by the local bounds and (Ao3), or (Hd9) at the other couplings. It follows that the limits in (Hd8) are the $L^1$ limits of these patch integrals against $\Theta$, first as $l\to\infty$ at fixed $L$ and then as $L\to\infty$. More precisely one may take any sequence of successive approximations whose $L^1$ errors tend to zero. At fixed $L$ existence of the intermediate limit follows by applying the same bounds to the difference of two cutoff replacements. These formulas identify the limits jointly with any other variables under consideration and depend only on $\Theta$ and the profiles. In particular (Hd7) identifies the first one with $K(g,f)$ by localization.

Write $C_\Theta(f,h)$ for the limit of $R^{-1}L_{U(f)}J_{U(h)}$. By the first-order integrations and the localization proof in §4 of [higher-score.md](higher-score.md), (Hd11) and (Hd12) hold. In particular this is a symmetric real bilinear form with
$$
          0\le C_\Theta(f,f)\le
          \|f\|_{\mathcal L}^2
               :=8\int G_t(P_f(t,\cdot))\,\frac{dt}{2\pi}.          \tag{Ao6}
$$
If $\sigma_b f$ denotes the list $f_n(\cdot-b)$, use (Ao5) with center $b$ for the shifted pair of lists. The localized integrand is exactly the original one with center zero applied to $\tau_{b e_1}X$. Indeed the normal cutoff can be shifted as well, the tangential weight is unchanged, and the marked-pair cutoff depends only on the difference. By almost sure stationarity in (S2) the patch integrals agree for every fixed pair of cutoffs and then in the limits. Hence
$$
                   C_\Theta(\sigma_b f,\sigma_b h)
                               =C_\Theta(f,h).                     \tag{Ao7}
$$

To make the versions simultaneous take all finite lists, padding by zeros, with only the allowed orders at the other couplings. The norm in (Ao6) is unchanged by padding. It is a norm by the polynomial sum of squares. Its completion is a separable real Hilbert space, since at each fixed order the norm is controlled by finitely many ordinary Sobolev norms. Translations are strongly continuous isometries by the Fourier formula. First take a countable dense rational vector space of smooth compactly supported lists stable under rational translations. All the above bilinear identities and inequalities hold on it on a common probability-one set, by joint finite-list identification and countability. Cauchy–Schwarz for the positive form gives a unique bounded bilinear extension there, satisfying (Ao6)–(Ao7) for all lists and real shifts. For any further prescribed finite list the version agrees almost surely with the one from its joint limits, by applying (Ao6) also on its span with the countable family and approximating in norm. Thus this same measurable random form may be used in (Hd12) for every finite choice of tests. No simultaneous sample continuity of all the Gaussian scores is required.

## 4. Independent component

Apply (Hd13) and the Gaussian completion there for each fixed $m$. Let $m$ increase. The multipliers increase to (Ao1) and $M_\infty(t)/t^2$ is integrable. The covariance matrices therefore converge, and tightness of the remainder laws gives the independent component with the limiting matrix, by the same convolution argument as for (Hd1). Its diagonal is $1/\sqrt{\pi p}$ by elementary Gaussian integration, in agreement with [the orbital calculation](orbitals.md). This argument gives the conditional identity and the stationary form in addition to that numerical bound.
