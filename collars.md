# Strict gain in the cost bound and simultaneous point probabilities

Take either ensemble of [PC-90783](https://github.com/OpenRSI-Foundation/physics-commons/issues/5786), any [allowed bulk center](bulk.md), fixed $\beta>0$, $a=\sqrt{2\beta}$ and distinct fixed shifts $s_1,\ldots,s_m$. Put $r_i=R+s_i$, $Z_i=X(D_{r_i})$, and
$$
     \Sigma_{ij}=\frac1a e^{-a|s_i-s_j|}.
$$
The particle number tends to infinity first. Suppose $\sqrt R\ll q\ll R$ and $j_i$ are integers with $(j_i-r_i^2)/q\to x_i$, $x\ne0$. Then
$$
 \limsup_{R\to\infty}
    -\frac{R}{q^2}\log\left(R^{m/2}
        \liminf_{N\to\infty}P(Z_i=j_i,\ 1\le i\le m)\right)
        <\tfrac12 x^\top\Sigma^{-1}x.                             \tag{Co1}
$$
In addition, for every nonzero real vector $x$,
$$
  \liminf_{R\to\infty}\liminf_{N\to\infty}
        R^{-1}\operatorname{Var}\left(\sum_i x_i Z_i\right)
                    > x^\top\Sigma x .                             \tag{Co2}
$$
For one disk these give a strict gain over $a/2$ in the point and both tail costs in [(G2)](gaussian-floor.md) and over $1/a$ in the variance coefficient. The gain can depend on $\beta$ and the shifts. It need not improve on the separate [even-coupling bound](orbitals.md). This is an upper bound on the **cost**. We do not obtain the missing probability upper bound at arbitrary large $\beta$. Nor does the strict variance gain alone enlarge the guaranteed independent Gaussian component.

Two observations give the strict inequality. A tangential change of variables uses a positive part of the total second variation at high frequencies. And the unconditional cost bound can be used at a prescribed lattice point by adjusting the initial radii within windows of order $1/\sqrt R$. The second observation avoids assuming a conditional local limit for the transport cost.

## 1. The tangential cost

Use $V=u(r-R)e_r$, $V^\perp=u(r-R)e_\theta$ and $J,B_h$ as in [gaussian-floor.md](gaussian-floor.md) with $u\in C^\infty_c(\mathbb R)$ real. Denote by $\rho_0=1/\pi$ the intensity of a stationary particle limit. Write $\rho_0^2 g(b)$ for the circular average of the second factorial density at displacement of length $b$. For almost every $b$,
$$
               0\le g(b)\le C_\beta\min(1,b^\beta).               \tag{Co3}
$$
Indeed the uniform two-point bound is proved in [linear.md, §1](linear.md). For $b<1/2$ fix one position $y$ and all particles other than the one at $x$. Its density near $y$ has the form $e^{-\beta |x-y|^2/2}|x-y|^\beta |G(x)|^\beta$ up to a constant by the same calculation as in [rings.md](rings.md). Bound $|G(x)|^\beta$ by its integral on $1<|x'-y|<2$ times a constant using the Poisson formula for subharmonic functions on the intervening circles and averaging the radius. There the other factors are bounded below. Integrating out the remaining variables and using the two-point bound at these separations proves (Co3). The bounds pass to any particle limit. The limit need not be rotation invariant.

For a fixed $R$, pass to a subsequence giving such a particle limit. Write $\mathbb E_\infty B_0$ for the limit of finite expectations along that subsequence. Use Fourier transform with phase $-ix\cdot k$, and $J_2$ for the Bessel function. We claim
$$
 \begin{split}
 \mathbb E_\infty B_0(V^\perp)
      &=\rho_0\beta\int_{\mathbb R^2}
         (1-I(|k|))|\widehat {V^\perp}(k)|^2\,\frac{dk}{(2\pi)^2},\\
 I(t)&=2\int_0^\infty J_2(t b)\,g(b)\,\frac{db}{b}.
 \end{split}                                                       \tag{Co4}
$$
The multiplier is uniformly bounded, and $I(t)\to0$ as $t\to\infty$ **uniformly** over particle limits. Indeed after the substitution $y=tb$, the majorant $C\min(y^2,y^{-1/2})/y$ is integrable and (Co3) gives uniform decay on bounded $y$ intervals.

To verify (Co4), let $W=V^\perp$. The expected Jacobian term tends to $\rho_0\int\operatorname{tr}((DW)^2)=\rho_0\int(\operatorname{div}W)^2=0$ by integration by parts. The quadratic confinement contributes $\rho_0\beta\int |W|^2$. The pair term uses the matrix
$$
              T(b)=\frac{2\hat b\hat b^\top-I_2}{|b|^2},\qquad
              \hat b=b/|b|,\quad b\in\mathbb R^2\setminus\{0\}.
$$
One can first truncate it by a smooth radial factor equal to one up to $l$ and zero beyond $2l$ with derivatives at that scale. Here $l$ tends to infinity **after** the particle limit and at fixed $R$. To see this, take $l$ larger than twice the diameter of the support. Each discarded pair has at most one moving endpoint. At that endpoint $x$ the remaining sum of matrices is a remote Hessian. For the background measure the discarded part is zero. Indeed the full background potential has Hessian $-I_2$ in the interior, and the convolution with the retained radial part gives the same value at $x$, since the angular average off the origin is zero and the distributional contact term is $-\pi I_2$. Equivalently evaluate the remote derivative with the source cutoff frozen at $x$.

For the centered measure apply [(15)](linear.md) at the center of each of finitely many unit squares in the support. Moving the cutoff center by a bounded amount to $x$ costs at most $C l^{-3}$ times the count and background mass in a disk of radius $3l$. Its $L^2$ norm is $O(l^{-1})$ by the local moment estimates. Cauchy–Schwarz against the unit-square count gives discarded expectation $O_R(l^{-1})$. For fixed $l$ the retained kernel applied to $W(x)-W(y)$ twice is bounded off the diagonal, with only a possible discontinuity on the diagonal, negligible by the factorial density bounds. This proves passage to the particle limit.

Now integrate over the first position and then the displacement. The integral in the first position of the pair kernel depends only on the displacement length by rotation equivariance of $W$. We may therefore replace the factorial density by its angular average. Plancherel gives a factor $2(1-\cos(k\cdot b))$ for the squared difference. The factor two cancels unordered pair counting. Since $\widehat W(k)$ is perpendicular to $k$, the angular integral of the scalar multiplier from $T$ against $1-\cos(k\cdot b)$ is $-2\pi J_2(|k|\,|b|)/|b|^2$ with unnormalized angular measure. This follows by integrating $-\cos(2\theta)(1-\cos(|k|\,|b|\cos\theta))$. The integral with a fixed cutoff is justified by the Lipschitz cancellation, or first cut off at small separations and then use that cancellation. The bound following (Co4) permits removing the large cutoff by dominated convergence. Since $2\pi\rho_0=2$, this proves (Co4).

For each particle limit $1-I(t)\ge0$ for $t>0$. Indeed the calculation works for any smooth compactly supported rotation-equivariant tangential field. The finite second variation has nonnegative expectation, equal to $\mathbb E J(W)^2$. Take $W=\nabla^\perp\phi$ for real radial $\phi$. By density the inequality holds for radial Schwartz functions, using boundedness of the multiplier and truncating $\phi$ in physical space. Frequency tests supported in any radial annulus and continuity of $I$ on $(0,\infty)$ give the claim.

Choose a fixed $k_0=k_0(\beta)$ so that $1-I(t)\ge1/2$ at $t\ge k_0$ for every limit. Take any even, smooth nonzero multiplier $\psi$ with values in $[0,1]$ supported in $k_0<|t|<k_0+1$. Then
$$
 \limsup_{R\to\infty}\limsup_{N\to\infty}
   \frac{\mathbb E B_0(V)}R\le
       L(u)-d(u),\qquad
 L(u)=2\int(a^2u^2+u'^2),\quad
 d(u)=\beta\int_{\mathbb R}\psi(t)|\widehat u(t)|^2\frac{dt}{2\pi}.
                                                                    \tag{Co5}
$$
In fact (G3)–(G4) subtract the tangential cost from $L$. For the multiplier $\psi(|k|)$, the integral of $|\widehat W|^2$ with this multiplier and measure $dk/(2\pi)^2$, divided by $R$, converges to $2\pi\int\psi|\widehat u|^2\,dt/(2\pi)$. To verify it, let $K_0$ be the two-dimensional inverse transform of the multiplier. Integrate $W(x)\cdot W(x-b)K_0(b)$ over $x,b$, writing $x=(R+s)e_\theta^{\,r}$ with radial unit vector at angle $\theta$. For fixed $b,s,\theta$ the second radial offset tends to $s-b\cdot e_\theta^{\,r}$, and the unit tangents have limiting dot product one. Dominated convergence applies by compact support of $u$ in the first factor and rapid decay of $K_0$. Fourier transformation in $s$ gives the asserted limit and hence (Co5).

## 2. Selecting initial radii at prescribed counts

We first prove a selection fact for any events $\mathcal A$ of probability at least $p>0$, allowed to depend on $N,R$. Put $t_i=\sqrt{j_i}$. For constants $C,c>0$ depending on $p,\beta,m$ there exist deterministic radii $b_i$ with $|b_i-t_i|\le C/\sqrt R$ such that
$$
     P\big(\mathcal A,\ X(D_{b_i})=j_i\ \text{for all }i\big)
                          \ \ge\ c R^{-m/2}.                       \tag{Co6}
$$
This holds for all large $R$ and then all sufficiently large $N$ at each $R$. These radii may depend on $N$. The fact uses only that $t_i=R+O(1)$ and that $j_i$ are strictly ordered along the ordered shifts for large $R$.

Write $r_{(k)}$ for the ordered particle radii measured from the tested center. There are almost surely no ties. By (27) and stationarity in every particle limit, with probability at least $1-p/4$ all pairs $r_{(j_i)},r_{(j_i+1)}$ lie in their respective intervals
$$
                   I_i=[t_i-C/\sqrt R,t_i+C/\sqrt R]
$$
for $C$ sufficiently large. Indeed the endpoints have limiting mean counts differing from $j_i$ by at least $C\sqrt R$ in the two directions and variances $O(R)$, uniformly for those radii. Use the fixed-radius moment convergence along subsequences.

For $0<\lambda\le1$ the probability for a given $i$ that the first radius lies in $I_i$ and the gap is at most $\lambda/R$ is at most $C'\lambda$, uniformly for all sufficiently large $N$ at fixed $R$. To see this, integrate over two distinct particles at positions $x,y$ with $|x|\in I_i$, $|x|<|y|\le |x|+\lambda/R$ in recentered coordinates and with $j_i-1$ **other** particles in $D_{|x|}$. In the density for these two positions, keep this latter condition fixed on the remaining particles. The two successive submean bounds of [linear.md, §1](linear.md) give the following upper bound for the resulting factorial density at $x,y$,
$$
 C\,\mathbb E\left[X(D_1(x))X(D_1(y))\,
           \mathbf1_{\{j_i-1\le X(D_{|x|})\le j_i+1\}}\right].
                                                                    \tag{Co7}
$$
Indeed when averaging the two tested positions over unit disks, the radius of the counting disk in the condition stays fixed. Reinserting those two particles changes the count by at most two.

To estimate (Co7) integrate first over the two angular variables using arc length. With $t=|x|$, the integral is at most
$$
 C\,\mathbb E[X(A)^2\mathbf1_{\{j_i-1\le X(D_t)\le j_i+1\}}] \lesssim R^{3/2},\qquad A=\{z:\big||z|-t\big|\le 2\}.
$$
Each particle can be in either of the two unit disks only on arcs of bounded length. For the last bound split about the mean count of the annulus. Its mean is $O(R)$ and its variance $O(R)$ by (27) for its two bounding disks and stationarity in every particle limit. The event has probability $O(R^{-1/2})$ by the scalar point bound [(P1)](local.md). The bounds hold uniformly for the moving radii when $N$ is sufficiently large at fixed $R$. Otherwise take a converging subsequence of radii and a particle limit. All the counts and moments in question converge by local moment bounds and absence of fixed circle masses.

The two radial integrations cost $O_C(R^{-1/2})$ and $O(\lambda/R)$ respectively, proving the gap bound. Choose $\lambda$ small enough so that with probability at least $p/2$ the event $\mathcal A$ holds, all the pairs lie in their intervals and the gaps exceed $\lambda/R$. On each such configuration the product volume of admissible $b_i$ in $\prod I_i$ is at least $(\lambda/R)^m$. Integrate the probability over that box, then divide by $(2C/\sqrt R)^m$. This proves (Co6).

## 3. Spending the mean transport cost

Take any fixed smooth compactly supported profile $u$ with
$$
                        u(s_i)=-x_i/2.
$$
Write $h=q/R$. For any fixed $\eta>0$, we may find events of probability at least $p_\eta>0$ such that
$$
 \frac{B_0(V)}R\le L(u)-d(u)+\eta,
 \qquad |J(V)|\le C_\eta\sqrt R .                                  \tag{Co8}
$$
Indeed (Co5) gives the first bound with $\eta/2$ in expectation, and the second moment bound of (G5) gives the positive probability by Cauchy–Schwarz applied to the positive part of the threshold minus the random cost. Then use (G5) for the score.

We need the same events to allow small adjustments of $u$. Fix disjoint smooth compactly supported bumps equal to one near the respective $s_i$. Write $u_c$ for $u$ plus a linear combination with coefficients $c_i$ of absolute value at most one, and $V_c$ for the associated field. Shrinking the event probability bound by a fixed factor if necessary, require in addition
$$
 \sup_c|J(V_c)|\le C_\eta\sqrt R,\qquad
 |B_0(V_c)-B_0(V)|\le C_\eta R |c|,\qquad
 \sup_{c,\,|b|\le h_0}|\partial_b B_b(V_c)|\le C_\eta R             \tag{Co9}
$$
for sufficiently small $h_0>0$. The first two bounds follow from a finite number of moment estimates by linearity and polarization. For the last, (G5) can be used uniformly before taking expectation of the supremum. Here are details. In the third derivative of the variable-change cost the Jacobian and nearby pairs have a common bound by a constant per moving particle and per nearby ordered pair meeting the fixed collar, respectively, by the common Lipschitz bound and bi-Lipschitz lower bound. For pairs a fixed large distance apart, split off the terms with just one moving endpoint as in (G5). The mixed remainder has common majorant $C(1+|x-y|^2)^{-1}$ for two endpoints in the fixed collar, with expectation $O(R)$ after summation. The single-endpoint terms use, in each unit square, the supremum of the third derivative of the remote potential over a fixed enlarged square containing every moved position. The cutoff is independent of the parameters, with the change of cutoff charged to bounded-distance pairs. The square supremum has bounded second moment by (15) and the background formula, as for (G5). Cauchy–Schwarz with the square count and summation give $O(R)$ in expectation. Thus (Co9) follows by Markov's inequality.

Use (Co6) with the resulting event, then choose $c$ deterministically so the map $I+hV_c$ sends every $D_{b_i}$ onto $D_{r_i}$. In fact
$$
                 c_i=(r_i-b_i)/h-u(b_i-R)=o(1),
$$
since $t_i-r_i\sim x_i q/(2R)$ for nonzero $x_i$, is $o(q/R)$ for zero $x_i$, and $R^{-1/2}=o(h)$. The map is radial increasing for all large $R$. Thus
$$
\begin{split}
 P(Z_i=j_i,\ 1\le i\le m)
 &\ge c_\eta R^{-m/2}\exp\left(-C_\eta h\sqrt R
       -\tfrac12 R h^2(L(u)-d(u)+\eta+o(1))-C_\eta R h^3\right).
\end{split}
$$
Here $c_\eta>0$ is a constant, unrelated to the profile coefficients. This follows by the change of variables, bounding the log cost on the selected event by Taylor's formula and (Co8)–(Co9). Since $h\sqrt R\to\infty$ and $h\to0$, the left side in (Co1) is at most $(L(u)-d(u))/2$ by taking $\eta\downarrow0$.

## 4. Optimization and variance

The last estimate extends by approximation to $H^1$ profiles with the prescribed values, using the fixed bumps to adjust the values exactly. Take $u$ in the span of $e^{-a|s-s_i|}$ with those values. By the Gram computation following (G6), $L(u)=x^\top\Sigma^{-1}x$. Moreover $d(u)>0$ because the transform of a nonzero such linear combination is $2a/(a^2+t^2)$ times an exponential polynomial that cannot vanish on an interval. This proves (Co1). As in (G2) the tail costs follow by summing $\lfloor\sqrt R\rfloor$ adjacent masses in one dimension. The proof also gives the non-strict bound with the same gain $d(u)/2$ on the right, with $u$ the specified exponential combination.

For the variance, take first a smooth compactly supported real $u$. The mean derivative of the count under the inward inverse map, or integration by parts on the counting circle, gives
$$
 \left|\lim_{N\to\infty}\mathbb E\left[J(V)\sum_i x_i(Z_i-r_i^2)\right]\right|
                        =2\left|\sum_i r_i x_i u(s_i)\right| .
$$
One can use smooth approximations of the indicators first. At fixed $R$ the error after taking the particle limit tends to zero by the annulus estimate and the score second moment bound. The integrated directional derivatives of the smooth approximations converge by stationarity with intensity $1/\pi$, then ordinary one-dimensional integration. Since $\mathbb E J(V)=0$ and $\mathbb E J(V)^2=\mathbb E B_0(V)$, Cauchy–Schwarz and (Co5) imply
$$
   \left(2\sum_i x_i u(s_i)\right)^2\le
        \left(\liminf_{R\to\infty}\liminf_N
          R^{-1}\operatorname{Var}\left(\sum_i x_i Z_i\right)\right)
                                     (L(u)-d(u)).
$$
The variances divided by $R$ are bounded by (27). Use the same approximation now with $u(s)=\sum_i x_i e^{-a|s-s_i|}$. Then $L(u)=4a^2 x^\top\Sigma x$, the squared numerator is $4a^2(x^\top\Sigma x)^2$ and $d(u)>0$. The last factor on the right is positive by the inequality. This proves (Co2).
