# Joint local limits at several fixed radial offsets

Use either ensemble and [bulk center](bulk.md), fixed $\beta>0$ and fixed real $s_1<\cdots<s_m$. Put
$$
     r_i=R+s_i,\quad Z_i=X(D_{r_i}),\quad
     x_{j,i}=(j_i-r_i^2)/\sqrt R,\quad j\in\mathbb Z^m .
$$
As in [the Gaussian component result](gaussian-floor.md), take the particle limit first, with arbitrary subsequences. Then
$$
                 \sup_j P(Z=j)\le C R^{-m/2}.                    \tag{L1}
$$
Along every convergent subsequence of the tight laws of $x_Z$, the limit has a strictly positive smooth density $F$ and
$$
        \sup_j|R^{m/2}P(Z=j)-F(x_j)|\longrightarrow0.             \tag{L2}
$$
Thus on every fixed bounded range of $x_j$ there is a uniform lower bound $c R^{-m/2}$. These results require positive fixed separations between the offsets. For separations shrinking with $R$ see instead [the thin-ring results](rings-local.md).

## 1. Mixed flux

Take a fixed smooth radial velocity profile of speed one at zero, supported on a small interval about zero. Center copies at the $r_i$ so that the resulting radial vector fields $V_i$ have disjoint supports. At finite $N$ denote the simultaneous directional derivatives and the scores of [(P5)](local.md) by $L_i,J_i$, respectively. For smooth bounded tests with bounded derivatives,
$$
        \mathbb E L_1\cdots L_m f=\mathbb E W f,
        \qquad \|W\|_2=O(R^{m/2}).                                \tag{L3}
$$
In fact the adjoint acting on a test is $J_i-L_i$. For distinct indices $i,k$, the term $L_iJ_k=L_kJ_i$ contains only the interaction Hessian between the two collars. Further differentiation by an index different from both vanishes. The expansion of $W$ consists of a term for each partition into singletons and pairs, with factors $J_i$ at singletons and $-L_iJ_k$ at pairs. By [(P6)](local.md) the first factors are $O(\sqrt R)$ in every fixed finite moment norm. The second factors are $O(R)$ in the same norms. Indeed the collars are separated by a fixed distance, and the absolute kernel is bounded by $C/(1+|x-y|^2)$. Cover each collar by $O(R)$ unit squares. For each square of the first collar the kernel bounds to squares of the second collar sum to $O(1)$ by the dyadic annulus count of [(Q8)](local-lower.md). Hölder's inequality and the unit-square count moments therefore give (L3). At fixed particle number the differentiated scores in distinct collars are bounded, as are the original scores since velocities are Lipschitz. Integration by parts follows by the simultaneous flows, which preserve the collision locus and are supported away from the wall.

Set $p_j=P(Z=j)$ and
$$
         A_j=\mathbb E\left[W\prod_{i=1}^m\mathbf1_{\{Z_i\le j_i\}}\right].
$$
The mixed surface integral for $A_j$ has one distinct marked point on each circle of radius $r_i$, integrated in arc length against the joint density and summed over all ordered choices of these points. The remaining points must have counts $j_i-(i-1)$ in the respective disks. Indeed, as in [(P5)](local.md), unit speed on a circle gives the density of a crossing with exactly $j_i$ other points inside. Of the other marked points precisely the $i-1$ on smaller circles are inside that disk.

To justify the product identity, smooth the single-disk threshold in the particle coordinates by convolution in each coordinate with an independent smooth probability bump of sufficiently small radius. Each derivative $L_i$ hits only the factor for its own disk, because all other circles are separated from its support. The distributional derivative of the individual threshold in one particle coordinate is outward surface measure on that particle's circle, times the indicator of the prescribed count for the remaining particles. The smoothed products thus sum over distinct marked labels, since the thin neighborhoods are disjoint. Send the smoothing radius to zero at fixed $N,R$. Surface factors converge by continuity of the joint density and the velocities, with the remaining indicators converging off the circles for unmarked particles. For example in each term one can integrate first over the surface positions and the smoothing displacements of the marked labels, using the boundedness of the density near the product of circles at fixed other coordinates. The bounds are integrable over the unmarked coordinates by polynomial growth times Gaussian decay at fixed $N$. The score side converges by dominated convergence. This gives the identity, including zero when a residual count is infeasible.

## 2. Comparing to probabilities

All estimates here are after the particle limit. More precisely, for each fixed $R$ realize the chosen particle law and pass to a further subsequence on which $A_j$ has a limit for every $j$ by (L3). We retain the notation $A_j$. At each fixed width the counts of annuli about the $r_i$ differ from their background masses by at most $\epsilon R$ outside an event of probability at most $e^{-c_\epsilon R}$ for every fixed $\epsilon>0$. This follows by subtraction of the disk estimates [(13)](linear.md) at the endpoints. All fixed moment norms of the counts are $O(R)$ by covering with unit squares. Products of any fixed number of these counts on the exceptional events therefore have exponentially small expectations with adjusted exponent. The same moment bounds justify taking the particle limit for the count tests below.

Write $B_i=\{r_i<|z|<r_i+\delta\}$, with $\delta>0$ small and fixed. We claim, with $\tau=\min(1,\beta)$,
$$
 \left|A_j-\delta^{-m}
       \mathbb E\!\left[\mathbf1_{\{Z=j\}}
           \prod_i X\!\left(\mathbf1_{B_i}r_i/|z|\right)\right]\right|
     \le C\delta^\tau R^m\sup_k p_k + O(e^{-cR}).                   \tag{L4}
$$
Here $C$ is independent of small $\delta$. To see this, move each marked point radially outwards by an independent uniform distance in $(0,\delta)$. The displaced surface integral equals the displayed comparison term, by the radial Jacobians and the disjoint annuli. Indeed each displaced point is outside its own disk and still inside every larger one. The mark condition on the unmarked points is unchanged throughout this motion.

For the comparison error freeze the unmarked points and write $P(y_1,\ldots,y_m)$ for their joint density with the marked points at $y_i$. For $x_i$ on the circles, $|x_i-y_i|\le\delta$, the bound used in [the conditional smoothing argument](rings.md) gives
$$
          |P(x)-P(y)|\le C\delta^\tau
               \int_{\prod_i D_2(x_i)} P(z)\,dz .
$$
Indeed telescope in the marked coordinates, apply that bound in the varied coordinate and use the local subharmonic value bound in every other marked coordinate. The estimates hold even at mutual collisions since the corresponding holomorphic factor vanishes. Integrate in the surface positions. Each intersection of a radius-two disk and a testing circle has bounded arc length. Thus the total error is at most
$$
     C\delta^\tau\mathbb E\!\left[
         \mathbf1_{\{\max_i|Z_i-j_i|\le m\}}
          \prod_i X(\{||z|-r_i|\le2\})\right].
$$
In this upper bound the marked points can move across other circles, changing counts by at most $m$. Replacing sums over distinct labels by products of counts only increases it. This proves (L4) by the concentration and moment bounds.

For any fixed small $\eta>0$, outside another exponentially rare event each $X(B_i)/\delta$ is within $\eta R$ of $2R$ for large $R$, by the same concentration with tolerance proportional to $\eta\delta$. The factors $r_i/|z|$ differ from one by $O(\delta/R)$. It follows that
$$
       \sup_j|A_j-(2R)^m p_j|
          \le C(\eta+\delta^\tau) R^m\sup_j p_j+O_{\eta,\delta}(e^{-c_{\eta,\delta}R}).
                                                                    \tag{L5}
$$
First take fixed $\eta,\delta$ small enough to absorb the first term, using $|A_j|\le C R^{m/2}$ from (L3). This proves (L1). Then let $\eta,\delta$ decrease after taking the limit in $R$ to obtain
$$
        \sup_j\big|A_j/(2\sqrt R)^m-R^{m/2}p_j\big|\to0 .
$$

## 3. Identification

Changing one threshold from $j_i$ to $k_i$ changes $A_j/R^{m/2}$ by at most $C(|j_i-k_i|/\sqrt R)^{1/2}$ by Cauchy–Schwarz, (L3) and the one-dimensional estimate [(P1)](local.md). If a threshold is far from its center we may use the smaller of the two tail probabilities in Cauchy–Schwarz, since dropping the corresponding indicator gives zero in the mixed identity. The variance bound [(27)](sign.md) thus gives $|A_j|/R^{m/2}\le C/(1+\max_i |x_{j,i}|)$. Interpolating on the mesh of spacing $1/\sqrt R$ gives compactness in the uniform norm. Each subsequential limit of the scaled probabilities is the density of the weak count limit by Riemann sums. This density is unique, smooth and strictly positive by the nondegenerate Gaussian component [(G1)](gaussian-floor.md). This proves (L2) and the compact-range lower bound by subsequence extraction.
