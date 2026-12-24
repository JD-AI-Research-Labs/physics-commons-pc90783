# From the collision estimate to charge statistics above two

Take $2<\beta\le2+\delta$ with $\delta$ as in [the coercivity estimate](beyond-two.md). In this note $P$ may initially be **any** particle limit of the soft gas observed at the origin. It has intensity $1/\pi$ and is stationary by [the translation argument](sign.md). It is invariant under rotations and reflections by the finite laws. All constants in the following estimates can be taken independently of the chosen subsequence.

We prove the moderate upper bound in the question, independently of any uniqueness argument. We also obtain the interface and relative probability formulas near zero tilt. We specify precisely where the range of activities must be restricted. In this range of inverse temperatures we use neither the Lorentzian polynomial assertion nor the sub-Poisson estimate of [submission #6452](https://github.com/OpenRSI-Foundation/physics-commons/issues/6452).

## 1. Removing the projection

Use the notation of [covariance.md](covariance.md), with $s=2-\beta<0$ and regularization as in (B1). At fixed $N$, physical expectations of polynomially bounded continuous functions converge as $\epsilon\downarrow0$. Indeed the regularized pair factor in the physical density is bounded by $C |z|^2(1+|z|)^{\beta-2}$ for $\epsilon\le1$ by the support of the mollifier. The resulting product times the Gaussian is integrable even after multiplication by any fixed polynomial and a bounded tilt at fixed $N$. The limit has positive normalizing integral.

First at $g=0$ we have a Poincaré inequality
$$
     \operatorname{Var}_{\epsilon,0} F
       \le C\mathbb E_{\epsilon,0}\sum_i|\nabla_i F|^2               \tag{B15}
$$
for smooth symmetric real tests of at most polynomial growth with their first derivatives. Center $F$ and take $B$ to be the sum of its nonpositive angular modes for common rotations, initially truncated at degree $-M$. The projection of $VB$ is zero. For negative degrees this follows by holomorphic division by $V$ as in (C12). In degree zero the only alternating homogeneous holomorphic polynomial of degree $\deg V$ is a multiple of $V$ and the pairing vanishes by centering. Use (B5) with $H=B$ and $m=1$. Differentiation by $d_i$ sends angular mode $l$ into mode $l+1$, so by orthogonality the squared derivative norm is bounded by that of $F$. As $M\to\infty$ the squared norm of $VB$ accounts for at least half the variance by reality. This proves (B15), also at $\epsilon=0$ by the preceding domination. Real and imaginary parts suffice for complex tests.

Consequently (C11) holds by exactly the argument of §4 of the covariance proof, with (B15) at $\epsilon=0$ in place of the Poincaré inequality there. The change of variables, rotation, growth and polynomial identities there hold at every fixed $\beta>0$. Another input for §§5–6 there is uniform exponential integrability of the count of each fixed disk for every fixed parameter in the untilted gas. This follows directly by enclosing it in a sufficiently large fixed square and using [Armstrong and Serfaty, Theorem 1, (1.18)](https://arxiv.org/pdf/1906.09848v3), with the hypotheses checked in [the local estimates](proof.md). This bounds an exponential of a positive constant times the squared discrepancy, and the thermal mass of that square is bounded.

Now use (B5) in place of (C9)–(C10). In the proof of (C12) use $g=0$ in the measure, $B=(A_\epsilon)_{-m}$, $H=\overline{P_*(p)}$. The first projection vanishes as above. The source derivative is supported in the differentiated coordinate in the fixed enclosing disk. The test derivative norm with the exponential distance weight tending to zero at infinity vanishes in the iterated limit by (C11) and the disk count moments, just as in (C12). This gives (C12). The rest of §5 including the angular tail estimate now proves (C13) unchanged. For the tilted covariance take $B,H$ to be centered real linear statistics and let $\epsilon\downarrow0$ first. The projection of $VH$ has norm at most the physical standard deviation, bounded in the iterated limits by the same count estimates. By (C13) the product of projections disappears. The other terms converge on the chosen particle subsequence as in §6. We conclude that **(C1) holds whenever $\|g\|_\infty\le1$**, including the measurable fields by approximation.

## 2. Activity estimates for small amplitudes

Follow the notation of [activities.md](activities.md). For $e^{-1}\le b\le e$ a compact perturbation of one, use $M=1+\sup_z\mathbb E_b X(B_1(z))$. The second moment of a count in a fixed-size disk is at most $C M^2$. Indeed dominate the count by a smooth cutoff on a slightly larger disk. Its variance is at most $C M$ by (C1) and its mean is at most $C M$ by covering. This proves the moment input to (A4) for $k=1,2$. Apply the holomorphic argument of §1 there and the two-bump argument of §2 to obtain (A8). The differentiation identities on compact supports use only the fixed-disk exponential moments already proved.

For $g=\log b$ use $b_s=e^{sg}$ on $0\le s\le1$. Write $M_s$ for its value of $M$. By (A7)–(A8) and the first moment bound,
$$
      \left|\frac{d}{ds}\mathbb E_{b_s}X(B_1(z))\right|
            =|\operatorname{Cov}_{b_s}(X(B_1(z)),X(g))|
            \le C M_s^2 .
$$
Here the integral of the exponential in the second variable is bounded without any support factor. For each fixed support, $M_s$ is bounded by Cauchy–Schwarz in the original stationary law and the exponential moments, hence is Lipschitz by this estimate. Since $M_0=2$, comparison with $y'=C y^2$ bounds $M_s$ by four for $0\le s\le s_0$ with some fixed $0<s_0<1$. This applies to every field of norm at most $s_0$ by rescaling $g$.

For $\|\log b\|_\infty\le s_0/2$, adding $u\mathbf1_{B_1(z)}$ to the log activity from $u=0$ to $s_0/2$ gives
$$
      \log\mathbb E_b\exp((s_0/2)X(B_1(z)))\le 2s_0
$$
by integrating the mean along this path. This gives uniform local moments of every fixed order. Thus (A4)–(A6) have uniform bounds for all fixed orders. For the finite-difference induction of §3 there, use the open interval of log amplitudes less than $s_0/2$. More precisely prove the estimate for each closed bound $T<s_0/2$, using it at the preceding order with any $T'$ strictly between $T$ and $s_0/2$. There is room for the additive perturbation in that argument. This proves exponential decay in (A2) for every fixed $k\ge2$ on the same open interval.

Equations (A9)–(A12) and the lower bound in (A2) follow as in §§4–5 there. In (A10) require both $\log b$ and $\log(ab)$ to have norms strictly less than $s_0/2$. This suffices for the smooth cutoff path and, for truncations to one, $|\log a|$ can initially be taken small enough to stay inside the interval. For larger scalar changes within the stated bounds use finitely many smaller changes. The limit in the holomorphic compactness argument for the lower bound can throughout be taken along the chosen subsequence.

## 3. Screening, the interface and the missing exponent

In particular for $D=D_R$ and $b=\exp(t\mathbf1_D)$, $|t|\le T<s_0/2$, (A7) and (A11) give
$$
 \operatorname{Var}_b X(D)
    =-\iint_{D\times D^c} b(x)b(y)U_2^b(x,y)\,dx\,dy \le C_T R
                    \quad(R\ge1).                                  \tag{B16}
$$
For each $x$ the absolute integral in $y$ is bounded by a constant times an exponential in minus the distance to the boundary. The log moment generating function of $\nu=X(D_R)-R^2$ therefore satisfies $L_R(t)\le C_T Rt^2/2$. At $Q=x R^\alpha$, $1/2<\alpha<1$, $x>0$, take $|t|=Q/(C_T R)$ for each sign. The result is
$$
          \limsup_{N\to\infty}P_{N,\beta}(|\nu_N(R)|\ge Q)
                            \le 2\exp[-Q^2/(2 C_T R)]                 \tag{B17}
$$
for all sufficiently large $R$. Indeed every subsequence of the original laws has a further particle limit at fixed $R$. Boundary circles have zero intensity and the count is integer-valued, so probabilities pass to that limit. The constants are common to all such limits. Together with [the lower bound](sign.md), [linear scale](linear.md) and [superlinear tails](proof.md), this proves all the requested exponents on the additional open interval to the right of two.

The whole proof of [(I1)](interface.md) applies for $|t|\le T<s_0/2$, with one substitution. In the lower variance proof use (A7) and integrability of the uniform exponential in (A2) to give $\operatorname{Var}_b X(f)\le C_T\int f^2$ by $2|f(x)f(y)|\le f(x)^2+f(y)^2$, in place of (A3). This proves the parity and strict convexity in (I2). We make no assertion about the range of $p'$ outside this interval. In particular $p'$ covers some neighborhood of zero. The same variance identification (M15) follows by (A2) at activity one and (A11).


## 4. Local probabilities

Here and below keep $|t|\le T<s_0/2$, enlarging $T$ slightly within this interval for shifted real arguments. We explain how to derive the full [(E1)](edgeworth.md). We replace (E3) by an exceptional probability $O_{m,T}(R^{-m})$ for **every** fixed $m$. Let
$$
          Y_i=N_i'-N_i(N_i-1),\qquad S=\sum_{i=1}^n Y_i
$$
with disks and parameters as in §2 there. Pointwise $Y_i\le\mathbf1_{\{N_i=N_i'=1\}}$. By (A2) and (A5), $\mathbb E_t Y_i\ge c_T b^2-C_T b^4\ge 2\gamma$ for $b$ sufficiently small and $\gamma=c_T b^2/4$, using the small radius $b$ of that section.

For every fixed order $k\ge2$,
$$
             |\kappa_k(S)|\le C_{k,T} n .                            \tag{B18}
$$
In fact, for any tuple of indices $i_1,\ldots,i_k$, the joint cumulant of their $Y$'s is at most $C_{k,T}\exp[-c_{k,T}(\max i_l-\min i_l)]$ in absolute value. For all equal indices use uniform moments. Otherwise split at the largest gap between consecutive sorted indices, of size at least the span divided by $k-1$. Any mixed moment of a subtuple differs from its factorization between the groups by $O_{k,T}(\exp[-c_{k,T}\,\mathrm{span}])$. To see this expand products as sums over distinct particles by grouping coincident labels. No shared label can occur across the two groups since their disks are disjoint. In each resulting factorial moment integral, use the inverse of (A5), the sum of products of $U$'s over partitions, times the activity factors. Terms with only blocks internal to the groups give the product of moments. Every other term contains a kernel crossing the gap and so has the stated bound by (A2), separation of the centers and bounded integration volumes. Replacing all moments by their factorizations in the joint cumulant gives zero, the cumulant for independent groups. Equivalently, the formal logarithm of the factored moment series has no mixed terms. This proves the claimed bound. Summation gives (B18) since the number of tuples of given span is at most $n k(1+\mathrm{span})^{k-1}$.

The centered $2m$-th moment of $S$ is $O_{m,T}(n^m)$ by the moment-cumulant formula with no singletons. Markov's inequality at $\gamma n$ proves the replacement for (E3). Consequently the argument of §3 there gives
$$
       |\mathbb E_t e^{i\theta Z_R}|
              \le e^{-c R\sin^2(\theta/2)}+C_{m,T}R^{-m}.
$$
Indeed the remaining exceptional probabilities from the conditional half-disk and edge estimates are still exponentially small. The upper cumulant bounds in (E2) hold as before, and the variance lower bound was also obtained in §3 above. Thus §4 of the Edgeworth proof is unchanged. For the large frequencies in §5 there, the additional error has integral $O(R^{1/2-m})$ on the Fourier interval in the standardized variable. We may choose $m$ arbitrarily large before inversion. This proves (E1) for every fixed pair of orders and hence (E6)–(E7) with the tilt restriction.

Finally take $|x|=|j-\mu_R|/(R\ell_A)$ in a sufficiently small fixed neighborhood of zero. The solution $p'(t)=x$ stays in a closed subinterval of the admissible tilts. Then [(D1)](precise.md) holds with the same relative precision. In place of the log-concavity argument for (D3), apply (E1) at order zero. The exact mean is $j+O(1)$ and the exact variance is $s^2+O(1)$ by (I1). Replacing the centered and scaled Gaussian by the one centered at $j$ with scale $s$ costs $o(1)$ uniformly in the scaled masses, by the boundedness of $\phi'$ and $x\phi'(x)$. Weak convergence with this scaling follows as well by summing on compact intervals. The remaining change of measure is identical. In particular (D2) holds for sufficiently small fixed positive coefficients and (D4) holds in its entire stated deviation regime. We have used no large-tilt matching argument here.

## 5. All bulk centers and continuity across two

Decrease $\delta$ if necessary to the common interval of this note and [the uniqueness proof](unique-two.md). The latter uses only (B15) from here. Its conclusion identifies $P$ uniquely, including arbitrary [allowed centers and both ensembles](bulk.md). Thus the results above depend only on $\beta$ and transfer to all those limits. In particular (M1)–(M2), (M15) and (P3)–(P4) apply throughout $0<\beta\le2+\delta$.

In fact the fourth derivative $c_4(\beta)$ of [(E8)](edgeworth.md) is continuous across two and throughout this extended interval. To verify the additional right-hand assertion, apply the same minimizing inequalities and lower semicontinuity as in §7 there on $[2,2+\delta]$, using the just-proved uniqueness. The constants for (B5), hence for (C1), are uniform on this interval. In §§1–2 here the projection errors may be sent to zero separately at each $\beta$. The local cutoff, (A4) for $k\le2$, (A8) and scalar comparison therefore yield a common $s_0>0$ and uniform small-amplitude moment bounds. The choice of $s_0$ includes the endpoint $\beta=2$ since (B5) and the same proof work there too. In particular at zero field the uniform exponential moment for unit disks gives uniform integrability on every fixed larger disk to every fixed polynomial order by covering. This suffices for preservation of intensity and for continuity of all the zero-tilt cumulants at fixed $R$. Uniform bounds for all fixed orders in (A2) on every smaller closed interval of amplitudes follow by the induction in §2. Here only the upper and Hölder bounds are needed. Consequently the passage from $L_R^{(4)}(0)/(R\ell_A)$ to $c_4(\beta)$ by the interface expansion is uniform, as in the proof of (E8). This gives continuity. In particular the sharpness at scale $R^{3/4}$ proved there holds in a two-sided neighborhood of two.
