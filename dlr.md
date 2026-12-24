# Conditional laws for the recentered limits

In both ensembles of [bulk.md](bulk.md), at every fixed $\beta>0$, any subsequential limit after recentering at $z_N$ satisfies the canonical DLR equations of [Boursier–Leblé, §2.4, (2.8)–(2.12)](https://arxiv.org/pdf/2611.17174v1) after the change of density. As in that reference we use smooth dyadic truncations of the move function. These equations prescribe the law on a bounded set given the exterior and the number inside. We prove them directly to account for the soft wall and for moving centers.

## 1. A distant field estimate including its constant part

Work in recentered coordinates and at zero tilt. Write $\sigma=X-b$ where $b$ is the translated background disk of density $1/\pi$, and $H=g*\sigma$. For a fixed smooth unit-mass radial mollifier $\chi$ supported in the unit disk, put $\chi_l=l^{-2}\chi(\cdot/l)$. For any scale $l\ge1$ fixed before sending $N$ to infinity,
$$
 \limsup_N\left\|\int \chi_l\,\nabla H\right\|_{L^2(P)}
 \le C\log(2l)/l.                                                        \tag{30}
$$
This controls even a locally constant field, which a count estimate alone could miss.

Indeed take $v=\chi_l e$ for a unit vector $e$ in the [proof of (26)](sign.md). The bounds there on $L_vH_N$ and $A_v$ use only support, smoothness and derivative estimates, not the gradient form of the test field. With $lv$ in place of that proof's $\nabla f_l$, the same argument gives $\|L_{lv}H_N\|_2=O(1)$ and $\|A_{lv}\|_2=O(\log(2l))$ in limsup. To spell out the scaling, the first field has sup norm $O(l^{-1})$ and derivatives at scale $l$, so the divergence and Hessian terms in the score estimate are bounded. For the second estimate use the product bound on the two integrated absolute fields in the proof of (18), in $L^2$ via their fourth moments. That bound gives $O(l\log(2l))$ for a field of size one, hence $O(\log(2l))$ for $lv$. Dividing the two estimates for $lv$ by $l$ and using (16), whose background term for $v$ is $\pi^{-1}\int\chi_l e\cdot\nabla H$, proves (30).

Let $a_l$ be a smooth cutoff equal to one on the disk of radius $l$, supported on the disk of radius $2l$ and with the usual derivative bounds at scale $l$. Denote
$$
                      W_l=g*((1-a_l)\sigma).
$$
It is harmonic in the first disk. The radial average of $\nabla W_l$ against $\chi_l$ equals its value at zero. Thus
$$
 \nabla W_l(0)=\int\chi_l\nabla H
    -\int a_l(y)\left(\int\chi_l(x)\nabla g(x-y)\,dx\right)d\sigma(y).
$$
The second test is $l^{-1}$ times a smooth profile at scale $l$, supported in the disk of radius $2l$. The profile and each fixed number of derivatives are bounded by scaling and smoothing, so (26) applies with uniform constants. By [the remote derivative estimate (15)](linear.md) at $j=1$ the supremum of $|D^2W_l|$ on the disk of radius $l/2$ has $L^2$ norm $O(1/l)$ in limsup. Hence for each fixed $d$ and $l>2d$,
$$
 \limsup_N\left\|\sup_{|x|\le d}|\nabla W_l(x)|\right\|_{L^2(P)}
       \le C_d\log(2l)/l .                                       \tag{31}
$$

## 2. Passing the resampling identity to the limit

Let $\Lambda$ be a fixed disk centered at zero with radius $d$. For large $N$ it is contained strictly in the physical background disk and in the allowed region in either ensemble. Conditionally on the exterior and the number $n$ inside, the finite law resamples the $n$ points using their mutual and background energy inside $\Lambda$ and their interaction with $\sigma$ outside. This follows by expanding the energy of $X-b$, since $-g*b$ agrees with the confinement up to a constant on $\Lambda$. Terms depending only on the exterior cancel. This also holds if some exterior points are outside the background disk.

Truncate the exterior signed measure by $a_l$. Moving the $n$ interior points changes the discarded contribution by at most
$$
                     2dn \sup_{|x|\le d}|\nabla W_l(x)|.
$$
The expected bound tends to zero in iterated limsup by (31) and the uniform local second count moment. If the oscillation of an energy change is at most $\delta$, normalization changes the corresponding density ratio by a factor between $e^{-\beta\delta}$ and $e^{\beta\delta}$. Thus the expected total variation distance of the two resampling laws tends to zero, by first restricting to small oscillations and bounding the distance by one otherwise.

At fixed cutoff the truncated identity passes to any subsequential limit, up to that error, against bounded continuous tests of the configuration. In fact the kernel applied to such a test is continuous at simple configurations with no point on the disk boundary. Counts inside are then locally constant under vague convergence, and the finitely many exterior factors in the bounded region of interest converge. One can choose an outer radius beyond the cutoff carrying no point. The Gibbs weights integrated over the $n$ new points converge by dominated convergence: the particle factors are nonnegative powers of bounded distances, and the background integrals are continuous by local integrability. The normalizer is positive since coincidences have zero volume. Simplicity and absence of boundary points hold almost surely by the local factorial density bounds and stationarity.

For the limiting process use the uniform infinite background. The gradient contributed by a single shell $a_{2l}-a_l$ is a difference of two distant fields. It is a continuous local statistic on the disk of radius $d$, also in supremum norm, for $l>2d$. The same bound in (31) up to a constant passes to this shell by taking the finite limits and using the second-moment inequality for nonnegative lower semicontinuous functions. The bound is summable for dyadic $l$. Consequently the move function converges almost surely uniformly over all replacements at the given count. This applies to the partial sums of the smooth dyadic partition of §2.4, adjusting the radii by a fixed factor if needed. The normalized resampling kernels converge as well. Letting $l\to\infty$ in the identity proves it for centered disks. Bounded continuous tests determine the probability law, hence it holds for all bounded measurable tests.

Finally, any bounded Borel set can be placed inside a larger such disk. Condition the disk kernel further on the points outside the smaller set. The conditional density is the same canonical kernel on the smaller set, by splitting the finite inner energy and keeping the same exterior move function. Sets of zero area contain no points almost surely. This proves the claimed DLR equations. Scaling to intensity one changes logarithmic potentials by additive constants, which cancel for equal-count replacements. The truncations after scaling have the same uniform derivative bounds used in (31).
