# Relative asymptotics for counts through the linear scale

Keep $0<\beta\le2$, and the domain $A$, count $Z_R$, mean $\mu_R$ and functions $p,q$ of [the interface expansion](interface.md). We take the particle limit first, in either ensemble at any of [the allowed bulk centers](bulk.md). All probabilities below are in that limit. The count takes integer values and the boundary has zero probability of containing a particle, so point and tail probabilities pass to this limit at each fixed $R$. For the disk at $\beta=2$ see [Fenzl and Lambert, Proposition 1.2 and Theorem 2.7](https://arxiv.org/pdf/2003.07776).

Set $n=R\ell_A$. For integers $j$ with $|j-\mu_R|\le C R$ define
$$
     x=(j-\mu_R)/n,\qquad p'(t)=x,\qquad
     I(x)=t x-p(t),\qquad s^2=n p''(t).
$$
The solution $t=t(x)$ exists uniquely by (I2). The following formulas have relative error tending uniformly to zero for every fixed $C$. For $\varepsilon\in\{-1,1\}$ with $\varepsilon x\ge0$,
$$
 \begin{aligned}
 P(Z_R=j)&=(1+o(1))\frac{\exp[-n I(x)+K_A q(t)]}{\sqrt{2\pi}\,s},\\
 P(\varepsilon(Z_R-j)\ge0)&=(1+o(1))
       \frac{\exp[-n I(x)+K_A q(t)]}{\sqrt{2\pi}\,s}
           \sum_{k\ge0}\exp\left(-|t|k-\frac{k^2}{2 s^2}\right).
 \end{aligned}                                                         \tag{D1}
$$
In the entire range $|j-\mu_R|/\sqrt R\to\infty$ of these formulas, the sum is asymptotic to $(1-e^{-|t|})^{-1}$. In particular the linear-scale cost in a disk for either sign of a threshold $yR$, $y>0$, is
$$
     -\log P(\pm(Z_R-R^2)\ge yR)
                    \sim 2\pi R\, I\left(\frac{y}{2\pi}\right) .       \tag{D2}
$$
The same leading cost holds for the absolute deviation. For relative estimates one uses the appropriate integer threshold in (D1), which preserves lattice rounding. The functions in (D1)–(D2) are characterized by the convergent flat-interface expressions (I3). No closed form for general $\beta$ is assumed.

## 1. Log-concavity of the count law

The count probabilities are log-concave with no internal zeros. To check this in the centered finite soft gas first replace single-particle integration by a finite positive quadrature on distinct sites $z_a$ with weights $w_a$ including the one-body density. Repeated sites contribute zero. By [Bai, Theorem 2.2(1)](https://github.com/wwwbxy123/physics-commons-solutions/blob/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783/PROOF.md), the degree-$N$ polynomial in the $w_a$,
$$
                 \sum_{|S|=N}\prod_{a\in S}w_a
                                   \prod_{\substack{a,b\in S\\a<b}}|z_a-z_b|^\beta
$$
with the product over unordered pairs of $S$, is Lorentzian. Choose at least $N$ sites on each side and substitute $w_a u$ inside $D=RA$ and $w_a v$ outside. By [Brändén and Huh, Theorem 2.10](https://arxiv.org/pdf/1902.03719), the bivariate polynomial is still Lorentzian. Its coefficients $c_j$ of $u^jv^{N-j}$ are proportional to the count probabilities. In fact $c_j/\binom Nj$ are log-concave. By their Theorem 2.25 the quadratic form after $j-1$ derivatives in $u$ and $N-j-1$ in $v$ has at most one positive eigenvalue. The determinant inequality is exactly the log-concavity assertion at $j$, $1\le j<N$. Thus $c_j$ itself is log-concave.

Take Riemann sums on expanding squares, first passing to the integral on each square with sufficient sites on both sides. The boundary has zero area and the pair factors are continuous, so this gives the desired finite soft law. Then let $N\to\infty$ at fixed $R$. Every log-concave sequence with interval support satisfies the geometric interpolation inequality between any two positive values. That inequality passes to the limit and ensures no gaps between positive values. Multiplication by $e^{tj}$ and normalization preserve it for every real tilt.

## 2. A local limit under the sharp tilt

Write $P_t$ for the tilt by $e^{t Z_R}$. Along any sequence of the specified integers, $t$ stays in a compact interval and $s$ is bounded above and below by positive multiples of $\sqrt R$. From (I1)–(I2),
$$
      L_R'(t)=j-\mu_R+O(1),\qquad L_R''(t)=s^2+O(1),
            \qquad L_R'''(u)=O(R)
$$
uniformly for $u$ on a slightly larger compact interval. Taylor's formula for the log moment generating function at increments $\theta/s$ shows $(Z_R-j)/s$ under $P_t$ converges in law to a standard normal random variable. In fact the log moment generating functions tend to $\theta^2/2$ for every fixed real $\theta$.

Let $\varphi$ be the standard normal density. Log-concavity promotes the last convergence to
$$
             \sup_{k\in\mathbb Z}
        |s P_t(Z_R=j+k)-\varphi(k/s)|\longrightarrow0 .             \tag{D3}
$$
Here are details. On the mesh $k/s$ use the values $h_k=sP_t(Z_R=j+k)$. For any $M>2$, on each of $[-M-4,-M-3]$ and $[M+3,M+4]$ there is a mesh point with value at least $c_M>0$ by weak convergence. Geometric interpolation gives this lower bound throughout $[-M-2,M+2]$. There is also an upper bound there. Indeed on the first half of the segment from any such point with value $H\ge c_M$ to the right reference point the mesh values are at least $\sqrt{H c_M}$. The segment has length at least one, so the total mass bound yields $H\le C_M$. Consequently the linearly interpolated logarithms are uniformly bounded on $[-M-1,M+1]$ and equi-Lipschitz on $[-M,M]$ by concavity. Every locally uniform subsequential limit of the exponentiated interpolants agrees with $\varphi$ by weak convergence and Riemann sums. Beyond either end of this compact interval, the mesh values are eventually decreasing outward by log-concavity and the strict decrease of $\varphi$ in $|x|$ away from zero. Let $M\to\infty$ to obtain (D3).

## 3. Undoing the tilt

For the point and the specified tail the common exponential factor on returning from $P_t$ to $P$ is
$$
     \exp[L_R(t)-t(j-\mu_R)]
                         =(1+o(1))\exp[-n I(x)+K_A q(t)]
$$
by (I1). The point now follows by (D3). For the tail one must additionally evaluate
$$
                \sum_{k\ge0}e^{-|t|k}\,P_t(Z_R=j+\varepsilon k).
$$
If $|t|s\to\infty$, (D3) gives an absolute error $o(1)/(s(1-e^{-|t|}))$ in replacing the probabilities by $\varphi(k/s)/s$. A geometric variable of ratio $e^{-|t|}$ divided by $s$ tends to zero in probability, so the resulting sum is asymptotic to $1/(\sqrt{2\pi}s(1-e^{-|t|}))$. If $|t|s$ has a finite limit $b\ge0$, weak convergence gives the positive limit $\int_0^\infty e^{-b y}\varphi(y)\,dy$. The Gaussian sum has the same limit by Riemann sums. This proves relative equivalence along every sequence, including $t=0$, hence uniformity in (D1). Since $p''$ is bounded above and below on the relevant compact interval, the condition $|t|s\to\infty$ is equivalent to $|j-\mu_R|/\sqrt R\to\infty$. Equation (D2) follows by evenness and strict convexity of $I$.

## 4. Gaussian range and its first correction

Let $v=p''(0)>0$, $c_4=p^{(4)}(0)$ and $d=j-\mu_R$. If $|d|=O(R^{3/4})$, the point probability divided by the Gaussian density at $d$ of variance $n v$, and the outward tail divided by the corresponding Gaussian tail, both equal
$$
          (1+o(1))\exp\left(\frac{c_4\,d^4}{24\,n^3 v^4}\right).     \tag{D4}
$$
In particular the uncorrected relative Gaussian estimates hold for $|d|=o(R^{3/4})$. Indeed (I2) and inversion at zero give
$$
 I(x)=x^2/(2v)-c_4 x^4/(24v^4)+O(x^6),\qquad
           t=x/v+O(x^3),\qquad p''(t)=v+O(t^2).
$$
Thus the point formula follows using $q(t)\to0$. For the tail at $|d|/\sqrt R\to\infty$ use the geometric equivalent above and the Gaussian tail asymptotic. For bounded $|d|/\sqrt R$ use convergence in law at zero tilt by (I1) and the same Taylor argument. These two cases suffice by extraction.

For $|d|/\sqrt R\to\infty$ and $|d|/R\to0$ without the additional restriction of (D4), equation (D1) gives
$$
         \log\big(\sqrt R\,P(Z_R=j)\big)
                   \sim \log P(\varepsilon(Z_R-j)\ge0)
                   \sim -d^2/(2 n v).
$$
Indeed the logarithmic prefactor of the tail has size $O(1+\log(|d|/\sqrt R))$. The estimates therefore apply to the entire moderate regime.

## 5. Matching to the superlinear regime

The rate and pressure satisfy
$$
          I(x)\sim\frac{\beta\pi^2}3 |x|^3,\qquad
          p(t)\sim\frac{2}{3\pi\sqrt\beta}|t|^{3/2}
                  \quad (|x|,|t|\to\infty\text{ respectively}).
$$
Indeed, take any sequence $x_m\to+\infty$. At each fixed $x_m$ choose a disk radius $R_m\ge m(1+x_m)$ so large that the positive tail cost at threshold $Q_m=2\pi x_m R_m$ agrees with (D2) to relative error at most $1/m$. Since $Q_m/R_m\to\infty$ and $Q_m/R_m^2\to0$, [the superlinear bound](proof.md) applied to this sequence gives the equivalent $\beta Q_m^3/(12R_m^2)$. This proves the assertion for $I$, using evenness. The second follows by Legendre duality, bounding $I$ above and below by cubics with coefficients arbitrarily close to $\beta\pi^2/3$ and an additive constant. This argument makes no assertion of a uniform relative estimate in (D1) at unbounded $x$.

## 6. Check at inverse temperature two

At $\beta=2$ the functions in (I1) admit direct expressions from the disk. In the notation $\Phi(u)=\int_{-\infty}^u\varphi(v)\,dv$ and $H_t(a)=\log(1+(e^t-1)a)-ta$,
$$
 \begin{aligned}
             2\pi p(t)&=\int_{\mathbb R} H_t(\Phi(-u))\,du,\\
             2\pi q(t)&=\int_{\mathbb R} H_t'(\Phi(-u))
                                      \frac{u^2+2}{6}\varphi(u)\,du .
 \end{aligned}                                                         \tag{D5}
$$
The prime on $H_t$ differentiates its argument. As a check on the convention for curvature, here is the derivation using [Kostlan's theorem as stated by Fenzl and Lambert, Theorem 1.1](https://arxiv.org/pdf/2003.07776). The disk count is a sum of independent Bernoulli variables of parameters
$a_j=P(\operatorname{Poi}(R^2)\ge j)$, $j\ge1$, by the integer gamma distribution formula. The centered log moment generating function is $\sum_{j\ge1}H_t(a_j)$.

Write $u_j=(j-R^2)/R$. For $|u_j|\le W=B\sqrt{\log R}$ with $B$ sufficiently large, Stirling's formula and summation give
$$
          a_j=\Phi(-u_j)+\frac{u_j^2+2}{6R}\varphi(u_j)
                            +O(R^{-2}(1+W)^7).
$$
Indeed at $|u_k|\le2W$ the Poisson mass at $k$ equals
$$
 R^{-1}\varphi(u_k)
   \left(1+\frac{u_k^3-3u_k}{6R}+O(R^{-2}(1+W)^6)\right).
$$
Summing from $j$ includes the half-endpoint contribution $\varphi(u_j)/(2R)$ by the trapezoidal formula, and the integral of the cubic term adds $(u_j^2-1)\varphi(u_j)/(6R)$. The trapezoidal error is bounded by the squared mesh times a constant times the $L^1$ norm of the second derivative. The remaining tails use the Poisson Chernoff bound and the Gaussian tails. In the full sum of $H_t$ the range $|u_j|>W$ costs $o(1)$, since $|H_t(a)|\le C_t\min(a,1-a)$ and the sum of those tail probabilities is bounded by a constant times
$\mathbb E[(1+|Y-R^2|)\mathbf1_{\{|Y-R^2|\ge R W-1\}}]$
for $Y\sim\operatorname{Poi}(R^2)$. Use Cauchy–Schwarz and take $B$ large. Expanding $H_t$ to first order and applying the full-line trapezoidal estimate on the shifted mesh gives (D5) by comparison with (I1) for the unit disk, which has $\ell_A=K_A=2\pi$. In particular $2\pi p''(0)=\int\Phi(-u)\Phi(u)\,du=1/\sqrt\pi$, the mean positive part of the difference of two independent standard normals.

For an optional numerical check of the sign and factor of the curvature term, run `python3 ginibre-check.py`. It compares truncated quadrature for (D5) with direct Bernoulli sums at $t=\pm1.2$. The numerical comparison is independent of the proofs.
