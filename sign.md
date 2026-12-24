# Separate moderate tails and surface-order number variance

This note strengthens [equation (14)](linear.md) to either sign, for every fixed $\beta>0$, $x>0$ and $1/2<\alpha\le1$,
$$
 \liminf_{N\to\infty}P(\pm\nu\ge xR^\alpha)
 \ge \exp(-C_{\beta,x}R^{2\alpha-1}).                         \tag{25}
$$
We use a variance-transfer argument in the spirit of [Lachièze-Rey, Theorem 4.1](https://arxiv.org/pdf/2606.22940v3). To avoid invoking a hard-wall limit theorem for the soft model, we give the short derivation under the same local laws as above. Write $\sigma=X-b$ and $H=g*\sigma$ as in [the linear-scale proof](linear.md), always at zero tilt. The estimates there at zero tilt hold about any fixed center on any fixed finite range of scales for all sufficiently large $N$, with constants independent of the range. Indeed one can take the auxiliary radius used for bulk margins there to be $N^{1/4}$.

## Stationarity

Along any sequence $N\to\infty$ the point measures have subsequential limits in the vague topology by the count bounds. All moments of the local counts and integrated absolute field in (3) are uniformly bounded on unit squares in the bulk. The same proof as for (3) applies using the exponential moments in AS (1.17) and (1.18), since the deterministic upper bound in (B.8) is linear in localized energy and count.

Every such limit is stationary. For a smooth compactly supported nonnegative function $f$ and unit vector $e$, test (20) with $Y=\exp[-\int f(z-se)\,dX(z)]$. Choose $l_0$ so the supports for $s$ in any fixed bounded interval lie in the disk of radius $l_0$ around the origin. In (21) center the fields there. The derivative in $s$ of $\mathbb E Y$ is $-\mathbb E L_v Y$, bounded by $C_{l_0}/\sqrt{H_M}$ uniformly on the interval for each fixed $M$ and all sufficiently large $N$. Integrate in $s$, take the subsequential limit, then let $M\to\infty$. Translation invariance follows because the Laplace functionals determine the law. The intensity is $1/\pi$ by (5), dividing by disk area and sending the radius to infinity. In passing to the limit at fixed radius use the local count moments for uniform integrability and the fact that a stationary locally finite intensity is a multiple of area and does not charge circles.

## Smooth statistics

For a fixed smooth real $f$ supported in the unit disk, $f_l(z)=f(z/l)$, $l\ge1$, we claim
$$
 \limsup_{N\to\infty}\left\|\int f_l\,d\sigma\right\|_{L^2(P)}
 \le C_f\log(2l).                                              \tag{26}
$$
Put $v=\nabla f_l$. In (16) the second term is $2\int f_l\,d\sigma$. The proof of (18) for $A_v$ works also in $L^2(P)$ using fourth moments in every Cauchy–Schwarz bound on products. In particular (15) holds in $L^4$ by the same reasoning. Applying this to $lv$ gives $\|A_v\|_2\le C_f\log(2l)$.

To bound $L_v H_N$ put $B_v=\int\operatorname{div}v\,dX$. Its second moment is bounded since $\operatorname{div}v=O(l^{-2})$ on the disk. Change of variables as in (20), retaining the divergence, gives
$$
 \beta\,\mathbb E(L_vH_N-\beta^{-1} B_v)^2
    =\mathbb E\big[L_v^2H_N-\beta^{-1}L_vB_v\big].
$$
The expectation of $|L_vB_v|$ is $O(1)$ by counting. In $L_v^2H_N$ the acceleration contributes $L_{Dv\,v}H_N$, with expectation $\beta^{-1}\mathbb E B_{Dv\,v}=O(1)$ by the same integration by parts. The confinement Hessian contributes $\int |v|^2\,dX$, of bounded mean. It remains to estimate the sum over unordered pairs of $D^2g(z-w)[v(z)-v(w),v(z)-v(w)]$.

Use a smooth cutoff equal to one on the disk of radius $4l$ and zero beyond $8l$, with gradient $O(1/l)$, on both points. This part is at most $C l^{-4} X(D_{8l})^2$ in absolute value by the Lipschitz bound and has bounded mean. For the remaining part only one point can have nonzero velocity. The Hessian of the exterior potential of $X$ on $D_l$ has bounded $L^2(P)$ supremum. Indeed for $\sigma$ apply (15) at scale $4l$, $j=1$, with the complementary cutoff. For the background use $D^2(g*b)=-I$ and integrate one derivative of the inner cutoff potential onto that cutoff, giving $O(1)$ by scaling. Multiply by $\int |v|^2\,dX$, bounded in $L^2(P)$. This proves (26).

## Transfer and signs

For any subsequential limit write $Z$ for its point measure centered by uniform density $1/\pi$. By stationarity and the standard spectral representation of stationary random distributions (the Bochner–Schwartz theorem applied to the covariance), there is a positive spectral measure $\mu$ with
$$
 \mathbb E|\langle Z,F\rangle|^2=\int|\widehat F(\xi)|^2\,d\mu(\xi)
$$
for smooth compactly supported $F$, with Fourier convention $e^{-i z\cdot \xi}$. The covariance is tempered by the uniform second moments of unit-square counts and summation against rapidly decreasing functions. Take $f$ in (26) with nonzero integral. Since $\widehat f_l=l^2\widehat f(l\,\cdot)$, (26) gives $\mu(D_s)\le C s^4\log^2(2/s)$ for $0<s\le1$, adjusting the constant on bounded intermediate scales. For $s\ge1$, $\mu(D_s)\le C s^2$ follows by testing $f_l$ at $l=c/s$ for small $c$, since the first and second factorial densities bound $\mathbb E|\langle Z,f_l\rangle|^2\le C l^2$ when $l\le1$. These bounds on tests pass from the finite systems by the local moment bounds.

The Fourier transform of a radius-$R$ disk indicator is bounded by $C R^2(1+R|\xi|)^{-3/2}$ by the standard Bessel $J_1$ formula. The squared spectral integral is therefore $O(R)$ uniformly in the chosen limit. The central disk of frequencies $|\xi|\le 1/R$ costs $O(\log^2(2R))$. A dyadic shell of scale $s$ between $1/R$ and one costs $O(Rs\log^2(2/s))$, and above one costs $O(R/s)$. The formula applies to the indicator by convolution with smooth probability kernels and convergence in $L^2$ of the count statistics, since circles have zero expected count and local second moments are finite. Passing the second moment at fixed $R$ along every subsequence now gives
$$
 \limsup_{N\to\infty}\mathbb E\,\nu^2\le C R\qquad (R\ge2).       \tag{27}
$$

With $q=xR^\alpha$ and $\lambda=4q/R$ as in §5 of the linear-scale proof, (27) and Chebyshev at radii $R\pm\lambda$ give
$$
 \liminf_{N\to\infty}P\!\left(\pm[X(D_{R\pm\lambda})-R^2]\ge q\right)
 \ge 1-O(R/q^2).
$$
Indeed the mean-area shifts have magnitude $(8+o(1))q$. The two transformations of that proof send $D_{R\pm\lambda}$ to $D_R$ respectively. Each satisfies (24) by the same sum-of-divergences estimate. Applying the binary relative entropy inequality for each sign separately proves (25).
