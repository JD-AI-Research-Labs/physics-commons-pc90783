# The leading constant for moderate deviations up to inverse temperature two

Fix $0<\beta\le2$. Consider either ensemble and any of [the bulk centers](bulk.md), in the units of [PC-90783](https://github.com/OpenRSI-Foundation/physics-commons/issues/5786). Write $\nu=X(D_R)-R^2$ in recentered coordinates and put
$$
 v_\beta=\lim_{R\to\infty}\lim_{N\to\infty}
           \frac{\operatorname{Var}X(D_R)}{R}
        =\frac{4\pi}{\sqrt\pi}\int |k|^{-3}\,d\mu(k)\in(0,\infty),
 \tag{M1}
$$
where $\mu$ is the intensity-one spectral measure of [the variational argument](uniqueness.md). The limit follows from [the variance calculation](boundary.md), local convergence, and uniform integrability at fixed radius. Lengths in intensity-one coordinates are divided by $\sqrt\pi$.

**Theorem.** For any $q=q(R)$ with $q/\sqrt R\to\infty$ and $q/R\to0$, and each $x>0$,
$$
 \lim_{R\to\infty}\lim_{N\to\infty}\frac{R}{q^2}
       \log P(\pm\nu\ge x q)=-\frac{x^2}{2v_\beta}.
 \tag{M2}
$$
The same limit holds for the two-sided event. In addition $\nu/\sqrt R$ converges in law in these iterated limits to a centered Gaussian of variance $v_\beta$.

This addresses the moderate regime of question 4(a). At $\beta=2$ see [Fenzl and Lambert](https://arxiv.org/abs/2003.07776). We use [Boursier and Leblé, arXiv:2611.17174v1](https://arxiv.org/pdf/2611.17174v1), denoted BL, and [the earlier submission by Xinyi Bai](https://github.com/OpenRSI-Foundation/physics-commons/issues/6452).

Here is the deduction from the sharp-interface calculation. In [(I1)](interface.md) for a disk, the variance coefficient is $2\pi p''(0)=v_\beta$ by (M1). Also by (I1)–(I2) the third cumulant at zero is bounded by parity and the fourth cumulant is $O(R)$ on a fixed neighborhood of zero. Thus by (M15) below, for small real $t$,
$$
  L_R(t)= v_\beta R t^2/2+O_\beta(t^2/R+|t|^3+R t^4).
$$
At $t=u/\sqrt R$ this gives convergence of moment generating functions to the Gaussian ones. For $q$ as in (M2), [the estimate after (D4)](precise.md) at the rounded integer threshold gives (M2) since $2\pi R p''(0)=R v_\beta$. Taking the union changes the log estimate at most by an additive constant relative to the larger probability. Both deductions work whenever the interface results hold near tilt zero. In particular they apply in [the additional interval above two](transfer.md) using the variance of the relevant limit law.

## 1. The variance coefficient at high temperature

Two evaluations of (M1) help fix the length convention. In intensity-one coordinates let $\Gamma=\delta_0+(\rho_{2,\beta}(0,x)-1)\,dx$ denote the reduced covariance measure. By [(A2)](activities.md) the reduced covariance density away from zero decays exponentially. This also follows from BL Theorem 1(i) up to inverse temperature two. The variance of the count of a disk of radius $s$ is the integral against $\Gamma$ of its overlap area with its translate by $x$. Dividing by $s^2$ and using (M1) gives $\int d\Gamma=0$. The overlap area is $\pi s^2-2s|x|+O(|x|^3/s)$, valid with the same bound also for $|x|\ge s$ by enlarging the constant. This follows by rescaling the derivative of the overlap deficit in [the boundary calculation](boundary.md). Substituting $s=R/\sqrt\pi$ gives
$$
 \operatorname{Var}X(D_R)=v_\beta R+O_\beta(R^{-1}),\qquad
 v_\beta=-\frac{2}{\sqrt\pi}\int_{\mathbb R^2}
                   |x|(\rho_{2,\beta}(0,x)-1)\,dx .               \tag{M15}
$$
In particular the Ginibre formula $\rho_{2,2}(0,x)-1=-e^{-\pi |x|^2}$ gives $v_2=1/\sqrt\pi$.

For $\beta\downarrow0$ we obtain
$$
                       v_\beta\sim (2\beta)^{-1/2}.                 \tag{M16}
$$
Use [BL Proposition 8.2](https://arxiv.org/pdf/2611.17174v1) with $\ell_D=(2\pi\beta)^{-1/2}$. In its normalization $d\mu(k)=(2\pi)^{-2}\sigma_\beta(k)\,dk$, and $\sigma_\beta(p/\ell_D)$ tends in tempered distributions to $|p|^2/(1+|p|^2)$, with $0\le\sigma_\beta(p/\ell_D)\le |p|^2$. We also have $\sigma_\beta\le1$ by the sub-Poisson variance bound of Bai (Theorem 2.2), passed to the unit-intensity limit on compactly supported smooth tests. Indeed the variance of a linear statistic is at most the integral of the squared test against mean intensity. Combining the bounds on real and imaginary parts gives the same for complex tests. Fourier transformation and continuity imply the density bound, by testing a smooth bump dilated to larger and larger disks and modulated at any fixed frequency. The known polynomial bound on $\sigma_\beta$ justifies this approximate identity.

We may thus integrate the distributional limit against $|p|^{-3}$, using smooth cutoffs on annuli and the integrable majorant $|p|^{-3}\min(1,|p|^2)$. In (M1) the substitution $k=p/\ell_D$ gives
$$
 \lim_{\beta\downarrow0}\frac{v_\beta}{\ell_D}
   =\frac{4\pi}{\sqrt\pi(2\pi)^2}
       \int_{\mathbb R^2}\frac{|p|^{-1}}{1+|p|^2}\,dp
   =\sqrt\pi ,
$$
which proves (M16).
