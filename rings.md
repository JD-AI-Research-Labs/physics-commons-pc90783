# Thin rings at every inverse temperature

Here we consider a related boundary statistic. It counts points gained when the disk radius increases by a vanishing amount. Fix $\beta>0$ in either ensemble and at any of [the bulk centers](bulk.md). Coordinates are recentered. Always take $N\to\infty$ first and $R\to\infty$ second. All assertions hold along **every** choice of a subsequential particle limit at each $R$, equivalently with vanishing errors in iterated limsup where appropriate.

Let $w=w(R)>0$ tend to zero. Set
$$
     m=2Rw,\quad A=\{R<|z|<R+w\},\quad Z=X(A),\quad M=m+w^2.
$$
The limiting mean is $M$. We obtain the following conclusions.

* For any fixed real $\theta$,
$$
  \log \mathbb E e^{\theta Z} = M(e^\theta-1)+o(M),\qquad
  \log P(Z=0)=-M+o(M).                                         \tag{T1}
$$
In particular $Z$ tends to a Poisson variable of mean $a$ if $M\to a<\infty$. When $M\to\infty$ the upper tail $Z\ge xM$ for fixed $x>1$ and lower tail $Z\le xM$ for $0\le x<1$ have log probability
$$
              -M(x\log x-x+1)+o(M),                            \tag{T2}
$$
using $0\log 0=0$.
* For every choice of widths,
$$
 \operatorname{Var}Z\sim M .
$$
If $M\to\infty$ then $(Z-M)/\sqrt M$ tends to a standard normal. More generally, for a real compactly supported piecewise $C^1$ profile $f$ with finitely many pieces and bounded one-sided derivatives write
$$
 h(z)=f((|z|-R)/w),\qquad
 D_f=\frac{X(h)-\pi^{-1}\int h}{\sqrt m}.
$$
The variance tends to $\int f^2$ even without $M\to\infty$. When $M\to\infty$, for fixed real $t$ and **any** observable $|U|\le1$ of the points outside $\{||z|-R|\le 3\sqrt w\}$,
$$
        \mathbb E[Ue^{itD_f}]
             =\mathbb E[U]\exp[-t^2\textstyle\int f^2/2]+o(1).   \tag{T3}
$$
This includes joint Gaussian convergence with covariance $\int f g$ by taking linear combinations. The error in (T3) is uniform over these exterior observables, including bounded measurable functions at finite $N$ in the same order of limits. The omitted collar is wider than the tested rings.

Below we use only the estimates of [linear.md](linear.md), [sign.md](sign.md) and their translation to [both bulk models](bulk.md). In particular we need neither uniqueness nor a decay rate for correlations. In §5 we give the moderate leading constant for rings for $0<\beta\le2$ using [Bai's finite inequality](moderate.md).

## 1. Conditional smoothing proves the Poisson rate

Hold all but one particle fixed. Up to normalization the remaining one-particle density $P(y)$ is, on $D_2(x)$ near the ring, of the form
$$
                e^{-\beta |y-x|^2/2}|G(y)|^\beta
$$
for a holomorphic function $G$. Indeed the interaction gives a product of absolute powers of linear factors and the remaining linear term in the confinement enters a holomorphic exponential. The disk is inside the wall for large $N$. By subharmonicity of $|G|^\beta$ and Cauchy's derivative estimate, both $|G|$ and $|G'|$ on $D_1(x)$ are at most $C_\beta(\int_{D_2(x)}P)^{1/\beta}$. Thus for $|y-x|\le\delta<1$,
$$
       |P(y)-P(x)|\le C_\beta\delta^\tau\int_{D_2(x)}P,
               \qquad \tau=\min(1,\beta).
$$
All constants here are independent of the frozen configuration.

Let $I=\mathbf1_A$ and $I_\delta$ its convolution with a smooth radial probability bump of radius $\delta$. Since each radius-two disk meets $A$ in area $O(w)$, integrating the preceding inequality gives
$$
 \left|\int(I-I_\delta)P\right|
            \le C_\beta w\delta^\tau \int b_R P ,
$$
where $b_R$ is a fixed smooth nonnegative profile in $|z|-R$, equal to one for $||z|-R|\le3$ and zero beyond four. For fixed $s\ge-1$ the factors
$$
       a_\pm=1+sI_\delta\ \pm C_\beta |s|w\delta^\tau b_R
$$
are positive for small $w$ at fixed $\delta$, since $\|I_\delta\|_{C^2}\le C_\delta w$. Replacing one coordinate at a time gives
$$
 \mathbb E\prod_i a_-(z_i)
 \le\mathbb E\prod_i(1+s I(z_i))\le\mathbb E\prod_i a_+(z_i).     \tag{T4}
$$
At each step the other factors are nonnegative and frozen.

For $l=\log a_\pm$ the $C^2$ norm is $O_{\delta,s}(w)$. The tilt by $\exp(u X(l))$, $0\le u\le1$, therefore has circularly averaged one-point density $1/\pi+o(1)$ throughout this fixed-width region in the indicated limits, uniformly in $u$. This is precisely the argument of [(22)](linear.md) and [bulk, §3](bulk.md). The perturbation $ul/\beta$ has a vanishing $C^2$ norm, so its contribution to (21) vanishes at fixed flow scales, and the same local field estimates identify the limiting constant. Integrate the tilted mean of $X(l)$ from zero to one. We get
$$
 \log\mathbb E\prod_i a_\pm(z_i)
      =\pi^{-1}\int l+o_{\delta,s}(m)
      =s M +O_s(\delta^\tau m)+o_{\delta,s}(m).
$$
In the last step use $\int I_\delta=\pi M$ and the $O_{\delta,s}(Rw^2)$ error for the logarithm. Send $\delta\downarrow0$ after the two limits. This proves (T1), taking $s=e^\theta-1$ or $s=-1$. Exponential moments at each fixed radius pass to particle limits by the local count bounds. The same proof with a bounded step profile $s((|z|-R)/w)\ge-1$ equal to zero outside a compact interval gives the leading log generating functional $m\int s+o(m)$. In the bounded-mean regime this gives independent Poisson limits on disjoint scaled intervals, of means $a$ times their lengths.

For (T2) at $x>0$, optimize the exponential Markov bound at $\theta=\log x$. For the reverse bound tilt at $\theta=\log y$ with $y>0$ strictly on the requested side of $x$. Under this tilt $Z/M$ tends to $y$ in probability by (T1) at small increments of both signs. On a small interval about $y$ undo the tilt, shrink the interval and let $y\to x$. At zero use the explicit hole formula.

## 2. A variance identity using a localized radial flow

Write $\rho=1/\pi$. In any stationary particle limit the spectral measure $\mu$ of the centered count in the convention of [sign.md](sign.md) satisfies
$$
     \mu(D_s)\le C s^2\qquad(s>0).                               \tag{T5}
$$
Consequently for any fixed profile as above and $0<b\le1$, the variance for the profile at width $b$ is $O_f(Rb)$. Indeed its Fourier transform is bounded at $s=|\xi|$ by
$$
    C_f R b (1+Rs)^{-1/2}\min(1,(bs)^{-1}).
$$
The first bound follows by the annulus integral with $J_0$ and $|J_0(t)|\le C(1+t)^{-1/2}$. For the second, integrate once by parts against the bounded variation profile using $(rJ_1(rs))'=rsJ_0(rs)$ and the same bound on $J_1$. Sum the squares on dyadic shells using (T5). Bounded discontinuities cause no issue by smoothing, since fixed circles have zero expected count and local counts have finite second moments.

First take $f$ smooth. Put $b=\sqrt w$, take a fixed nonnegative nonzero smooth bump $\psi$ on $(1,2)$, and choose $c$ with
$$
    d(z)=h(z)-c\,\psi((|z|-R)/b),\qquad \int d=0 .
$$
We have $c=O_f(w/b)$. Let $v$ be radial outward with signed speed $r^{-1}\int_0^r s d(s)\,ds$ in radial notation. It has divergence $d$, support in $||z|-R|\le3b$, sup norm $O_f(w)$ and Lipschitz constant $O_f(1)$. Write $L=L_v$ for the simultaneous derivative in these velocities, $B=X(d)$ and $S=\beta L H_N$ at finite $N$. Integration by parts gives
$$
        \mathbb E LY=\mathbb E Y(S-B),\qquad
        \mathbb E S^2=\mathbb E B^2+\mathbb E LB+\beta \mathbb E L^2 H_N .
                                                                  \tag{T6}
$$
The second identity uses the first with $Y=S$ and $Y=B$. All derivatives are integrable since the field is smooth and differences of velocities are Lipschitz differences. The wall is outside the support.

At fixed $R,w$ the term $\mathbb E LB$ tends to $\rho\int v\cdot\nabla d=-\rho\int d^2$. The acceleration term of $\beta\mathbb E L^2H_N$ equals $\mathbb E X(\operatorname{div}(Dv\,v))$ and tends to zero. This uses the same integration by parts with velocity $Dv\,v$ and stationary intensity. The remaining Hessian term satisfies
$$
 \left|\mathbb E D^2H_N[v,v]\right|\le C_f R w^2(1+|\log w|).        \tag{T7}
$$

Here and below constants can depend on $\beta$. The same bound in (T7) applies to the expected remainder $H_N\circ(I+v)-H_N-L H_N$ if $v$ is supported in a ring of fixed width at most four, $\|v\|_\infty\le Cw$, $\|Dv\|_\infty\le C$, and all the interpolations $I+u v$ for $0\le u\le1$ have a common lower Lipschitz bound. If both upper bounds on $v,Dv$ have an extra factor $a$ the error has an extra factor $a^2$. The constant in this statement is uniform for bounded $a$ and fixed lower Lipschitz bound.

To verify these estimates, the quadratic confinement costs $O(R w^2)$. At particle separation $r\le100$ the log kernel costs $C\min(1,w^2/r^2)$ by the Lipschitz bound and Hessian estimate. The bounded two-point intensity on interior patches yields $O(Rw^2(1+|\log w|))$ after integration, since at least one endpoint is in the support. For $r>100$ split the Hessian or Taylor remainder into two single-point terms and a mixed term as in [the proof of (24)](linear.md). The mixed term costs $C w^2/r^2$ and both points must belong to the ring. At distances between $s$ and $2s$ from a fixed point this ring has area $O(s)$ for $s\ge100$, so the sum over dyadic distances costs $O(R w^2)$. For the single-point terms split the moving points into $O(R)$ unit squares. For each such square with center $p$ replace the far cutoff by a smooth cutoff on the other point, zero on $D_{20}(p)$ and one off $D_{40}(p)$. Its bounded-distance error is $O(R w^2)$ in expected absolute value. The weighted remote potential has Hessian supremum on $D_{10}(p)$ bounded in $L^2$ by [(15)](linear.md) with $j=1$ for the centered measure, and by the disk potential formula and one integration by parts on the cutoff for the background. Cauchy–Schwarz with the square count bounds the expected absolute contribution after summing the remote particles by $O(w^2)$ per square. All these estimates retain the extra factor $a^2$ if present.

By (T5) the compensating term in $B$ has standard deviation $O_f(\sqrt{Rb}\,w/b)=o(\sqrt m)$. Also $\rho\int d^2=m\int f^2+o(m)$. Using the zero limiting mean of $B$ in (T6), we obtain along each particle limit
$$
      \limsup_{N\to\infty}\left|\mathbb E S^2/m
                    -\operatorname{Var}D_f+\int f^2\right|=o(1)   \tag{T8}
$$
where $\operatorname{Var}D_f$ refers to the chosen particle limit and the limsup is along its defining subsequence. The error tends to zero as $R\to\infty$. In particular
$$
                     \liminf_{R\to\infty}\operatorname{Var}D_f
                                      \ \ge\int f^2
                                                                  \tag{T9}
$$
for every real smooth compactly supported profile.

## 3. A complementary profile removes the oscillations

To obtain the matching upper bound, dilate the spectral measure by $\mu_w(E)=w^2\mu(E/w)$. Uniformly for the particle limits under consideration,
$$
                     \mu_w \longrightarrow \rho(2\pi)^{-2}dp
                          \quad\text{vaguely on }\mathbb R^2 .     \tag{T10}
$$
Indeed for a compactly supported smooth planar test $g$, the integral of $|\widehat g|^2$ against $\mu_w$ is $w^{-2}$ times the variance of $X(g(\cdot/w))$. The diagonal term is $\rho\int |g|^2$ after rescaling, and the other terms are $O_g(w^2)$ by the bounded second factorial density. The growth bound (T5) passes unchanged to $\mu_w$. It gives subsequential compactness and convergence on Schwartz functions along vaguely convergent subsequences. Polarization and density of compactly supported smooth functions in Schwartz space identify any limit by Plancherel. For example, products of two Fourier transforms of Schwartz functions, allowing one conjugation, include every compactly supported smooth function in frequency space.

Write $\widetilde f(s)=\int e^{isu}f(u)\,du$. For $p=w\xi$ and $s=|p|$, the $J_0$ formula gives
$$
 \operatorname{Var}D_f=
  4\pi \int\frac{1}{s}
      \big(\operatorname{Re}[e^{i(Rs/w-\pi/4)}\widetilde f(s)]\big)^2
                  \,d\mu_w(p)+o(1).                              \tag{T11}
$$
Indeed $\widehat h(\xi)=2\pi w\int (R+wu)f(u)J_0((R+wu)|\xi|)\,du$. Use $J_0(t)=\sqrt{2/(\pi t)}\cos(t-\pi/4)+O(t^{-3/2})$ uniformly on fixed compact annuli of $p$ in this limit, and divide the square by $m w^2$. Both exact and approximating normalized integrands are bounded by $C_f s^{-1}\min(1,s^{-2})$ by §2 and bounded variation. With (T5) the contributions near zero and infinity are uniformly negligible. This also applies to the piecewise smooth profiles of the statement.

Since $(\operatorname{Re}z)^2=(|z|^2+\operatorname{Re}z^2)/2$, the nonoscillating term of (T11) tends by (T10) to $\rho\int_0^\infty|\widetilde f(s)|^2\,ds=\int f^2$. Vague convergence by itself does not control the other term. Take a real smooth compactly supported profile $k$ approximating in $L^2$ the real function with transform $i\operatorname{sgn}(s)\widetilde f(s)$. Such approximants exist by reflection symmetry and Plancherel. The sum of the two oscillating terms for $f,k$ has absolute value bounded by
$$
  2\pi\int \frac{|\widetilde f(s)^2+\widetilde k(s)^2|}{s}\,d\mu_w(p)
         \longrightarrow
           \rho\int_0^\infty|\widetilde f(s)^2+\widetilde k(s)^2|\,ds .
$$
For each fixed approximation the convergence uses precisely the tail bounds in (T11). The last integral tends to zero as the approximation improves, by Cauchy–Schwarz. Now (T9) for $k$ gives the upper variance bound for $f$. For the lower bound in the piecewise smooth case, first approximate $f$ in $L^2$ by smooth compactly supported profiles $g$. Equation (T11) and (T10) give $\limsup_R\operatorname{Var}D_{f-g}\le2\int(f-g)^2$ for each such approximation. This transfers (T9) and proves
$$
      \operatorname{Var}D_f\longrightarrow\int f^2,\qquad
      \limsup_N\mathbb E S^2=o(m) \quad(f\text{ smooth}).          \tag{T12}
$$
The second conclusion follows from (T8), uniformly over particle limits by subsequence extraction. This argument allows the two scales $R$ and $1/w$ to grow at arbitrary relative rates.

## 4. Gaussian fluctuations given the exterior

Assume $M\to\infty$ and initially take $f$ smooth. The function $L X(h)=X(v\cdot\nabla h)$ has limiting expectation
$$
            -\rho\int d h=-m\int f^2+o(m)
$$
and variance $O_f(m)$ by (T5) and the Fourier bound of §2. Indeed $v\cdot\nabla h$ is a profile at width $w$ with uniformly bounded support in scaled coordinates, sup norm and variation by the bounds on $v,Dv$. Therefore $L X(h)/m$ tends in $L^1$ to $-\int f^2$ in the indicated limits.

Let $\varphi(t)=\mathbb E[Ue^{itD_f}]$ at finite $N$. The flow used in (T6) leaves $U$ unchanged, so the change of variables applies even for bounded measurable $U$. In that formula take $Y=Ue^{itD_f}$ and divide by $\sqrt m$. By (T12) the term with $S$ vanishes. The difference $B/\sqrt m-D_f$ tends to zero in $L^2$ by the compensation estimate after (T7) and the exact limiting mean. Hence
$$
                 \varphi'(t)=-t\left(\int f^2\right)\varphi(t)+o(1)
$$
uniformly on compact $t$ intervals. Integration proves (T3), including uniformity for $|U|\le1$. For a piecewise smooth $f$, use smooth approximation, (T12) and the Lipschitz bound for $e^{itx}$. For an infinite particle limit the statement for bounded exterior observables follows first for continuous bounded tests of the exterior configuration by weak convergence, since the fixed boundary circles carry zero expected count. Such tests are dense in $L^1$ of its exterior law and the bounds are uniform, so the same holds for all bounded measurable tests.

## 5. Moderate deviations in thin rings

Let $M\to\infty$ and $\sqrt M\ll q\ll M$, where both ratios tend to zero in the displayed order. For fixed $x>0$ and $0<\beta\le2$,
$$
       \log P(\pm(Z-M)\ge xq)
                  =-\left(\frac{x^2}{2}+o(1)\right)\frac{q^2}{M}.   \tag{T13}
$$
The lower bound holds for every $\beta>0$.

For the upper bound use [Bai, Corollary 2.3, (32)](https://github.com/wwwbxy123/physics-commons-solutions/blob/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783/PROOF.md). This gives $\log\mathbb E e^{\theta Z}\le M(e^\theta-1)$ for either sign of $\theta$ in the particle limit. It holds already at finite $N$ with $M$ replaced by the mean, for any Borel one-body factor in the hypotheses, including restriction to a disk. Apply exponential Markov at $\theta=\pm xq/M$.

Here are details on the lower bound. In the radial area coordinate $u=(r^2-R^2)/(2R)$ the ring is $(0,l)$ with $l=M/(2R)$. Fix a smooth nonnegative probability bump $\psi$ on $(1,2)$. For $|\theta|\le C_0$, take the density multiplier
$$
      \gamma(u)=1+(e^\theta-1)\big(\mathbf1_{(0,l)}(u)-l\psi(u)\big).
$$
It is bounded above and away from zero for all sufficiently small $w$. Define a radial transport $T$ by giving its inverse in this coordinate,
$$
                  u\longmapsto u+\int_{-\infty}^u(\gamma(s)-1)\,ds .
$$
It leaves angles fixed. Thus $T$ pushes area to $\gamma$ times area, is the identity off $0\le u\le2$ and has displacement $v=T-I$ with $\|v\|_\infty\le C|\theta|w$, $\|Dv\|_\infty\le C|\theta|$. Indeed the radial derivative of $T$ is the ratio of source to target radii times $1/\gamma$ at the target, and the tangential derivative is the reciprocal radius ratio. Both derivatives are positive and uniformly bounded above and below, so $I+s v$, $0\le s\le1$, has a uniform lower Lipschitz bound by integration along line segments. The maps are piecewise smooth and agree across their interfaces.

Put $Q=T_\#P$ at finite $N$, with every particle moved. We have
$$
 \limsup_N D_{\rm KL}(Q\Vert P)
 \le M(\theta e^\theta-e^\theta+1)
               +C M w(1+|\log w|)\theta^2 .                     \tag{T14}
$$
In the change-of-variables identity for the divergence, the energy term is $\beta\mathbb E(H_N\circ T-H_N)$. Its linear part $\beta\mathbb E L_vH_N=\mathbb E X(\operatorname{div}v)$ tends to zero by stationarity. Integration by parts for the Lipschitz field follows by smoothing at fixed $N$, with bounded velocity differences divided by separation. The remainder is bounded as in (T7). For the Jacobian term use boundedness and piecewise continuity at fixed $R,w$ to get the limiting value
$$
       -\rho\int\log\det DT=\rho\int\gamma\log\gamma
                            =M(\theta e^\theta-e^\theta+1)+O(Mw\theta^2).
$$
Here subtract the zero integral of $\gamma-1$ and use Taylor's theorem on the compensating strip. Combined with (T7) this proves (T14).

Now $\mathbb E_Q Z$ tends to $e^\theta M$, and the variance in any particle limit is $O(M)$ since the preimage is a ring of width comparable to $w$, by §2. Choose $e^\theta=1\pm(x+\varepsilon)q/M$ for fixed $\varepsilon>0$. For the requested event $E$ the iterated lower limit of $Q(E)$ tends to one by Chebyshev. Apply $Q(E)\log(1/P(E))\le D_{\rm KL}(Q\Vert P)+\log2$ and let $\varepsilon\downarrow0$. This gives the lower bound of (T13).

In fact $\log\mathbb E e^{\theta Z}\ge\theta\mathbb E_Q Z-D_{\rm KL}(Q\Vert P)$ at finite $N$ by Jensen's inequality. Thus for $0<\beta\le2$ the error in (T1) at bounded real $\theta$ satisfies
$$
       0\le M(e^\theta-1)-\log\mathbb E e^{\theta Z}
                \le C M w(1+|\log w|)\theta^2 .
$$
These are assertions for thinning rings. An expansion of the error and the moderate estimate slightly past two follow in [the next note](second-ring.md).
