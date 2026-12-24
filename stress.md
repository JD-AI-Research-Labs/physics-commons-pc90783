# Vanishing of the averaged shear stress at all temperatures

Here we prove an input for [smooth linear statistics](smooth.md). No decay of local correlations or rotation invariance of the state is assumed.

Use a stationary bulk limit $P$ of either model in [bulk.md](bulk.md), at any fixed $\beta>0$. Use the coordinates of [uniqueness.md](uniqueness.md) for now, with intensity one. Let $Q$ be any stationary probability law satisfying $Q\le c P$ for some finite $c$. The identity below is needed for such laws **before** rotation averaging. Write $Z=X-dx$, $\Gamma_Q$ for its reduced covariance and $\Gamma_Q^o$ for that measure minus the unit atom at zero. Fix a radial smooth compactly supported cutoff $\chi$ equal to one on the unit disk. Then
$$
     \lim_{M\to\infty}
       \int \chi(b/M)\,\frac{bb^\top}{|b|^2}\,d\Gamma_Q^o(b)
                    =-\tfrac12 I_2.                                \tag{St1}
$$
This remains true with right side $-\rho I_2/2$ on scaling back to intensity $\rho=1/\pi$, with $Z=X-\rho\,dx$ and diagonal atom $\rho$. The convergence is uniform for $c$ bounded, over the choice of $P,Q$. We use the variational comparison in [uniqueness.md](uniqueness.md) and a homogeneous deformation of determinant one.

## 1. An intrinsic functional

Stationarity and domination imply that $Q$ has intensity one. Indeed its mean disk discrepancy divided by the area tends to zero by (U1) and Cauchy–Schwarz. Its two-point intensity is bounded and its centered spectral measure satisfies $\mu_Q\le c\mu_P$, by testing squared smooth linear statistics. The latter inequality follows also for Schwartz tests by approximation, hence for measures by taking arbitrary smooth Fourier tests. The same growth bounds (U1) on the spectral measure hold for $BQ$, the law after applying a matrix $B$ of determinant one to all positions, with constants uniform on compact matrix sets. The spectral transformation is the pushforward by $B^{-\top}$. The reduced covariance is pushed forward by $B$. Averaging rotated copies preserves the growth bounds.

For all these laws $S$ define
$$
   e(S)=\lim_{M\to\infty}\frac12
             \int \chi(b/M)\, g(b)\,d\Gamma_S^o(b),\qquad
                  g(b)=-\log|b| .                                  \tag{St2}
$$
The limit exists. For a smooth shell test $h$ supported on a fixed compact annulus the estimate
$$
 \left|\int h(b/M)\,d\Gamma_S(b)\right|
    \le C_h M^{-2}\log^2(2M)\qquad(M\ge1)                          \tag{St3}
$$
follows by integrating $M^2|\widehat h(Mk)|$ against $\mu_S$ using (U1)–(U2). The bound needs only finitely many uniformly bounded derivatives. Differences of comparable cutoffs, with or without the logarithm, obey this estimate with at most an extra factor $C\log(2M)$. Sum dyadically. At zero the off-diagonal density is bounded. This proves existence and cutoff independence, including for nonradial smooth cutoffs equal to one near zero. It also proves existence and uniform tail control for the matrix integral in (St1). Its limiting trace is $-1$ by applying the same Fourier estimate to $\chi$ itself and removing the atom.

In the notation of [uniqueness.md](uniqueness.md) the disk energy per area converges to $e(S)$. Indeed its integral uses $b_{\rm disk}(b/M)$ instead of $\chi(b/M)$, regardless of rotation invariance. Apply the proof of (U4) with $h=b_{\rm disk}-\chi$. It uses only radiality, $h(0)=0$, bounded right derivatives near zero and an integrable second derivative singularity at the edge. The difference costs $O(M^{-1/2}\log(2M))$ by (U1)–(U2). This also gives the limit for the square energies of the rotation average $\bar S$. In particular by (U5),
$$
                    W(\bar S)\le e(\bar S)=e(S).
$$

## 2. Minimizing the sum with the entropy

Use $\mathcal E$ for specific entropy relative to the unit Poisson process. It satisfies $\mathcal E(BS)=\mathcal E(S)$ for determinant-one $B$. Indeed the finite entropy on a square after transformation equals that on its inverse-image parallelogram before transformation. The limiting entropy per area is the same on expanding copies of either tile. Relative entropy with respect to a product is superadditive on disjoint regions. Tiling a large square with fixed parallelograms up to a boundary strip and using stationarity bounds every parallelogram entropy per area by the limiting square value. Tiling the other way gives the reverse limiting inequality. This proves the assertion, including for rotations. Convexity at finite volume on disks gives $\mathcal E(\bar S)\le\mathcal E(S)$, using the disk limit as in [uniqueness.md, §4](uniqueness.md).

Put $m_\beta=\min\mathcal F_\beta$ in those conventions. It follows that
$$
                \mathcal E(S)+\beta e(S)\ge m_\beta .              \tag{St4}
$$
There is equality for $P$. Indeed the finite-disk entropy bound in [uniqueness.md, §§2,4](uniqueness.md) is available **before** rotation averaging. In (U3) take $P$ itself. The disk count, the energy per area and the entropy chain rule used there have the same bounds, so that along integer-area disks the reverse inequality follows. For precision, the upper bound on the conditional entropy relative to the radial reference there is an expectation for the unaveraged conditional kernel and uses only (U1) and the DLR property. No uniqueness theorem is used in this argument.

Now write $P=\lambda Q+(1-\lambda)Q'$ for $0<\lambda<1/c$ and $\lambda<1$. The second law is again stationary and dominated by a finite multiple of $P$. Both have intensity one. The intrinsic energy (St2) is affine on this mixture, as is specific entropy by the binary entropy bound recalled in [minimize.md](minimize.md). Therefore (St4) is an equality also for $Q$. Applying (St4) to $BQ$ yields $e(BQ)\ge e(Q)$.

## 3. First variation and uniformity

Let $B=\exp(tD)$ with $D$ any symmetric traceless matrix. In (St2) for $BQ$ change variables and use the admissible cutoff $\chi(B^{-1}\cdot/M)$. We obtain
$$
   2(e(BQ)-e(Q))=\lim_{M\to\infty}
        \int \chi(b/M)\big(g(Bb)-g(b)\big)\,d\Gamma_Q^o(b).
$$
The angular difference and its $t$ derivatives are bounded and smooth off zero, homogeneous of degree zero with uniform derivative bounds on the unit circle for bounded $t$. Thus (St3) allows differentiation by dyadic summation. The derivative at zero must vanish. It is the negative pairing of $D$ with the matrix in (St1). Since the trace is known, this proves (St1).

The argument also applies if $P$ is a weak limit of laws selected from the family of bulk limits. One can realize such a $P$ as a bulk limit by choosing a finite-system approximation at each step with particle number tending to infinity and the bulk margin ratio tending to infinity. The finite-system local moment bounds hold uniformly, so all the estimates for fixed tests pass to this limit. The only constants needed for uniformity in (St1) are those in the spectral bounds and in the two-point bound, uniform when $c$ is bounded.
