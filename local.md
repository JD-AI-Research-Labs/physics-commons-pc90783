# A disk local limit theorem and moderate point probabilities

Write $Z=X(D_R)$, $p_j=P(Z=j)$, $x_j=(j-R^2)/\sqrt R$ in the common normalization. We take $N\to\infty$ first and allow either wall model and any of [the bulk centers](bulk.md).

**Every fixed $\beta>0$.** In every subsequential particle limit,
$$
       \sup_j p_j\le C_\beta/\sqrt R .
                                                                  \tag{P1}
$$
The laws of $(Z-R^2)/\sqrt R$ are tight. Along each weakly convergent sequence the limit has a continuous, strictly positive density $F$ on the entire real line and
$$
          \sup_j |\sqrt R\,p_j-F(x_j)|\longrightarrow0.             \tag{P2}
$$
Thus on every fixed bounded range of $x_j$ one has a matching uniform lower bound $c/\sqrt R$. The proof of these statements does not require Gaussianity. Put $\tau=\min(1,\beta)$ for all inverse temperatures.

**For $0<\beta\le2$.** With $v=v_\beta$ from [(M1)](leading.md) and $\varphi_v$ the centered Gaussian density of variance $v$,
$$
 \sup_j(1+|x_j|)^4\left|\sqrt R\,p_j-\varphi_v(x_j)\right|
                         \le C_\beta R^{-1}.                        \tag{P3}
$$
Indeed use [(E1)](edgeworth.md) at $a=1,s=4,t=0$. The third cumulant is bounded by (I1) and the parity of $p$. Its standardized contribution is $O(R^{-3/2})$ even with the polynomial weight, since it multiplies a Hermite polynomial times the Gaussian. By (M15), replacing the exact standard deviation by $\sqrt{vR}$ costs $O(R^{-2})$ in the scaled masses with this weight, by differentiation of the Gaussian in its scale. Both the Kolmogorov distance and the first Wasserstein distance between the law of $x_Z$ and this Gaussian are $O_\beta(R^{-1/2})$. In fact the Gaussian masses of centered mesh bins differ from the center values times mesh by $O(R^{-3/2}(1+|x_j|)^{-4})$ by Taylor's theorem. Summation using (P3), also with weight $1+|x_j|$, costs $O(R^{-1})$. Rounding the Gaussian itself to this mesh costs at most half the mesh in transportation distance, and at most a constant times the mesh in distribution functions by its bounded density.

Whenever $q=|j-R^2|$ satisfies $q/\sqrt R\to\infty$, $q/R\to0$, we have
$$
       \log(\sqrt R\,p_j)=-\left(\frac1{2v}+o(1)\right)\frac{q^2}{R}.
                                                                  \tag{P4}
$$
This is the consequence of [(D1)](precise.md) proved after (D4) there. The normalization inside the logarithm matters when $q^2/R$ grows more slowly than $\log R$. Relative Gaussian asymptotics hold for points and outward tails for $0\le q=o(R^{3/4})$. These deductions also apply under the [extension past two](transfer.md).

For context, [Leblé and Zeitouni](https://arxiv.org/abs/2005.12163) prove a local central limit theorem for smooth linear statistics of two-dimensional Coulomb gases. The observable here is an integer count with a jump at the circle. At $\beta=2$ see [Fenzl and Lambert](https://arxiv.org/abs/2003.07776) for precise deviations of disk counts.

## 1. Flux through the counting circle

Take a smooth radial velocity field $V$ supported on $||z|-R|<1$, of speed one outward at $|z|=R$, with all fixed derivatives uniformly bounded, obtained by translating a fixed smooth speed profile in the radial coordinate. Write $L=L_V$ and
$$
          J=\beta L H_N-X(\operatorname{div} V).
$$
At finite $N$ denote by $a_j$ the sum over particles of the integrals of their joint probability density on the circle for that particle, integrating all others on the event that exactly $j$ of them are in $D_R$. Use arc length on the circle and ordinary area for the rest. Set $a_j=0$ outside $0\le j<N$. We have
$$
      a_j=\mathbb E[J\mathbf1_{\{Z\le j\}}],
      \qquad a_j-a_{j-1}=\mathbb E[J\mathbf1_{\{Z=j\}}].            \tag{P5}
$$
Indeed, the integration by parts $\mathbb E LY=\mathbb E JY$ gives unit outward flux for $\mathbf1_{\{Z\le j\}}$ precisely when the other particles have count $j$. Equivalently integrate the divergence of $V$ times the Gibbs density separately inside and outside the disk in each coordinate. At fixed $N$ singular first derivatives of distance powers are locally integrable and the density is continuous on the testing circle. There is no wall contribution.

For all sufficiently large $N$ we need
$$
                     \|J\|_{L^p}\le C_\beta p\sqrt R
                       \qquad (p\ge2).                           \tag{P6}
$$
Here are details on the growth with $p$. With $H=g*(X-b)$ as in [linear.md](linear.md) and a fixed-size square $Q$ near the testing region,
$$
       \left\|X(Q)+\int_Q|\nabla H|\right\|_{L^p}\le C_\beta\sqrt p.
$$
This is the exponential version of [(3)](proof.md). The count has a Gaussian upper tail by [Armstrong–Serfaty, (1.19)](https://arxiv.org/pdf/1906.09848v3) on a sufficiently large fixed square. The localized energy has an exponential upper tail by (1.17), and (B.8) bounds the squared truncated field norm by a constant times the energy plus count and a fixed constant. More explicitly, on the larger fixed square $Q'$ the two random quantities $X(Q')^2$ and the positive part of the local energy $F_{Q'}$ have bounded exponential moments at some fixed positive parameter, independent of $p$. For the latter use $e^{a x_+}\le1+e^{ax}$ with $a=\beta/2$. By Lemma B.2, (B.8), the squared truncated field norm is bounded by $4c_2 F_{Q'}+C X(Q')$, with $C$ depending only on the dimension and the thermal density upper bound. Restoring the truncations on $Q$ in $L^1$ costs at most a constant times $X(Q')$ by the margin around $Q$. These bounds and Cauchy–Schwarz give a bounded exponential moment of the square of the integrated absolute field at a fixed smaller parameter, which yields the stated $\sqrt p$ by integration of the tail. The bounded gradient correction and passage to the wall are as in [bulk, §1](bulk.md), using the approximations at fixed $N$. The same bounds hold under small smooth tilts with uniformly bounded gradients and Laplacians in the ranges used there.

It follows that $\|LJ\|_p\le C_\beta pR$. To spell this out, the term $L X(\operatorname{div}V)$ is bounded by a constant times a fixed-width count. In $L^2H_N$ the acceleration term $L_{DV\,V}H_N$ is estimated by [(16), (18)](linear.md) after splitting the smooth acceleration into $O(R)$ pieces at fixed scale. Each piece costs $O(p)$ in $L^p$, since every product of two local counts or integrated fields in those bounds uses their $L^{2p}$ norms. The remote estimate (15) at fixed scale likewise has $L^{2p}$ bound $O(\sqrt p)$ by its deterministic field estimate. For the Hessian term use the argument of [(T7)](rings.md) at fixed width and bounded velocity. At bounded distance the pair kernel is bounded and costs $O(p)$ per unit square. For the mixed far term sum the products of two unit-square counts with weights $C/r^2$ along the fixed-width ring, giving $O(p)$ per first square by the dyadic bound there. The single-point term uses one count and the remote Hessian supremum, again costing $O(p)$ per square. The confinement Hessian uses only the count. Thus the claimed bound on $LJ$ holds. For integers $n\ge1$ integration by parts gives
$$
   \mathbb E J^{2n}=(2n-1)\mathbb E[J^{2n-2}LJ].
$$
This is justified at fixed $N$ because differences of velocities and of accelerations cancel the singularities along the simultaneous flow. Hölder gives $\|J\|_{2n}^2\le(2n-1)\|LJ\|_n$, proving (P6).

## 2. Comparing the flux to a point probability

Along any particle subsequence with a point-process limit, pass to a further subsequence on which $a_j$ converges for every $j$, using (P5)–(P6). Use the same symbols for the limits. For $0<\delta<1$,
$$
 |a_j-2R p_j|\le C\sqrt{R p_j/\delta}
       + C\delta^\tau\big(R(p_j+p_{j+1})+\sqrt{R(p_j+p_{j+1})}\big).
                                                                  \tag{P7}
$$
To prove it, hold the other particles fixed as in [the conditional smoothing bound](rings.md). Compare the density at a circle point $x$ with its value at $x+u x/R$ for $0<u<\delta$. Integrate in arc length and average over $u$, retaining the indicator that exactly $j$ of the other points are inside. The comparison quantity is
$$
           \delta^{-1}\mathbb E\left[\mathbf1_{\{Z=j\}}
                      \int_{R<|z|<R+\delta}\frac R{|z|}\,dX(z)\right].
$$
In the local error estimate the integral over the radius-two disk about $x$ costs at most
$C\delta^\tau\mathbb E[(\mathbf1_{\{Z=j\}}+\mathbf1_{\{Z=j+1\}})X(A_2)]$
after summing and integrating in $x$, since the relevant arc lengths are bounded. Here $A_2$ is the width-two neighborhood of the circle. Pass to the particle limit. The weighted thin count has mean $2R\delta$ and variance at most $C R\delta$ by the Fourier bound following (T5), using the uniformly bounded variation of the scaled profile. The thick count has mean $O(R)$ and variance $O(R)$ by the same calculation at fixed width. Cauchy–Schwarz gives (P7).

By (P5)–(P6), $|a_j|\le C\sqrt R$. Take the supremum in (P7) at fixed sufficiently small $\delta$ and absorb the term $2C\delta^\tau R\sup p_j$. This proves (P1). Now take $\delta=R^{-1/(4\tau+2)}$. With $A_j=a_j/(2\sqrt R)$,
$$
 \sup_j |A_j-\sqrt R\,p_j|\le C R^{-\tau/(4\tau+2)},\qquad
 |A_k-A_j|\le C |x_k-x_j|^{1/2}.                                 \tag{P8}
$$
The second estimate is (P5) on an interval, using Cauchy–Schwarz and (P1). The same inequality before bounding the interval probability, together with $\mathbb E J=0$ and [(27)](sign.md), gives $|A_j|\le C/(1+|x_j|)$ using the shorter tail in probability.

Tightness follows from (27). Linear interpolation of $A_j$ now gives uniform subsequential compactness, and (P8) identifies any limit by Riemann sums as a continuous density of the weak count limit. This proves (P2) with a nonnegative density, uniformly on the whole real line.

## 3. Strict positivity of every limiting density

Under the joint law of $x_Z$ and $J/(2\sqrt R)$ at finite $N$ take joint subsequential limits, first in $N$ at fixed $R$, then as $R$ grows. Tightness and uniform exponential integrability of the second coordinate at some positive parameter follow from (P6). Let the final pair be $(Y,W)$ with density $F$ for $Y$. By (P5) and continuity of this marginal,
$$
        F(x)=\mathbb E[W\mathbf1_{\{Y\le x\}}] .
$$
Indeed the threshold $x_j$ may be taken to approach any given $x$, and (P8) gives the left side. At fixed $R$ the integer event can be tested using a half-integer cutoff. Consequently $F$ is locally absolutely continuous and $F'=uF$ almost everywhere, where $u(x)=\mathbb E[W\mid Y=x]$. Jensen gives $\int e^{c|u|} F<\infty$ for some $c>0$.

On any component where $F>0$ put $G=F e^{c|u|}$. Then
$$
          c|(\log F)'|\le|\log F|+\log_+ G .
$$
Since $\log_+ G$ is locally integrable, Gronwall's inequality starting at an interior point bounds $|\log F|$ up to any finite endpoint, contradicting continuity and vanishing there. There is at least one such component by total mass one, so $F$ is positive everywhere. Uniform lower bounds on compact ranges in (P2) follow by subsequence extraction.
