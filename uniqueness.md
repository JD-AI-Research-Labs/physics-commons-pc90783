# A variational argument for arbitrary bulk centers

We work in the two ensembles and with the moving centers of [the bulk estimates](bulk.md). For $0<\beta\le2$ the recentered local configurations in **both** ensembles converge in distribution to the same process, namely $\mathrm{Gin}_\beta$ in the units of [Boursier and Leblé, arXiv:2611.17174v1](https://arxiv.org/pdf/2611.17174v1), denoted BL below. In the units of PC-90783 multiply the coordinates of that process by $\sqrt\pi$. In particular the moderate upper bound for $1/2<\alpha<1$ in the centered soft model passes to both ensembles at all these centers.

BL Corollary 3 covers bounded deterministic centers in the hard-wall model. Their §1.3 specifically raises the problem of centers escaping to infinity in the bulk. Their Theorem 2 gives uniqueness of the **free energy minimizer**, as well as uniqueness in a class of DLR states satisfying condition (G3) on two-point correlations. We use the first assertion. We show directly that the rotational average of a bulk limit minimizes the free energy, replacing the uses of (G3) in the variational argument of BL §6. This also supplies a minimizer conclusion about the rotational average for every $\beta>0$.

## 1. Input on a limit point

Divide coordinates relative to the observation center by $\sqrt\pi$, so intensity is one. Let $P$ be any subsequential limit. We use the following inputs from [the bulk estimates](bulk.md), [the smooth-statistic and stationarity argument](sign.md) and [the conditional law](dlr.md).

* $P$ is stationary, with intensity one, bounded two-point intensity and finite second moments of local counts.
* Writing $Z=X-dx$, the spectral measure $\mu$ of $Z$ is normalized by $\mathbb E_P|Z(f)|^2=\int|\widehat f|^2\,d\mu$ with Fourier phase $e^{-ix\cdot k}$. It satisfies
$$
 \mu(B_s)\le C\begin{cases}s^4\log^2(2/s)&0<s\le1,\\ s^2&s\ge1,\end{cases}
 \qquad \operatorname{Var}_P X(B_R)\le CR\quad(R\ge2).             \tag{U1}
$$
Here $B_s$ denotes a radius-$s$ disk about zero. The first estimate also gives
$\int |k|^{-5/2}\,d\mu(k)<\infty$ by dyadic summation.
* The conditional law in $B_R$ given the exterior and the number $n$ of interior points is the background law in BL (6.4)–(6.5), tilted by the exterior potential as in their §6.5. We only need this conditional law on disks.

Write $\Gamma=\delta_0+(\rho_2(0,u)-1)\,du$ for the reduced covariance measure in stationary coordinates. For a smooth compactly supported test $J$,
$$
                  \int J\,d\Gamma=\int \widehat J\,d\mu.           \tag{U2}
$$
This is the covariance spectral identity by polarization and approximation of the identity in one argument. Both measures are even. We will also use (U2) for continuous compactly supported kernels with $\mu$-integrable Fourier transform. Convolve with a smooth compactly supported probability kernel and use uniform convergence on a common compact set and dominated convergence on the Fourier side. The convention for $\mu$ absorbs the factor $(2\pi)^{-2}$ in BL.

## 2. Boundary entropy without a correlation integrability assumption

Write $F_{B_R}$ for the background energy in BL (6.4), including the factor $1/2$ on the ordered pair sum and excluding particle self-interactions. Write $\mathrm{Bin}_n$ for $n$ independent uniform points in $B_R$ and
$$
      G_n=K_n^{-1}e^{-\beta F_{B_R}}\mathrm{Bin}_n,\qquad
      \nu_R=\sum_n P(X(B_R)=n)G_n .
$$
The exterior potential is
$$
 h_R(x)=\int_{|y|>R}\log\frac{|y|}{|y-x|}\,dZ(y),\qquad x\in B_R,
$$
with smooth dyadic truncation. It is harmonic and vanishes at zero. Put $Y=X_{B_R}(h_R)$, where the subscript restricts the point measure. Given the exterior and $n$, the conditional density with respect to $G_n$ is proportional to $e^{-\beta Y}$. Rotation invariance of $G_n$ and the mean-value property give mean zero of $Y$ under $G_n$ for each such exterior. Jensen's inequality for the conditional normalizer, followed by convexity of relative entropy, gives as in BL §6.5
$$
           \operatorname{Ent}(P_{B_R}\mid\nu_R)
                       \le -\beta\,\mathbb E_P Y .               \tag{U3}
$$

Here is the integrability and boundary calculation. Take smooth cutoffs $\theta_M(y)=\theta(y/M)$ along dyadic $M$, equal to one for $|y|\le M$ and zero beyond $2M$, and denote the truncated variable by $Y_M$. On any fixed bounded region the two-point bound makes the logarithmic singularity integrable. In an exterior dyadic shell of scale $M\gg R$, the kernel including the shell cutoff, with up to two derivatives in $x$, has derivatives in $y$ of order $j$ bounded by $C_{R,j}M^{-1-j}$. Its Fourier transform in $y$ is bounded by $C_{R,b}M(1+M|k|)^{-b}$ for any fixed $b$. Thus by (U1) the shell potential and the indicated $x$ derivatives have $L^2(P)$ norms at most $C_R M^{-1}\log(2M)$, uniformly on $B_R$. Integrating their squares in $x$ and using $H^2(B_R)\subset L^\infty(B_R)$ proves the same bound for the supremum of the shell potential. Cauchy–Schwarz with $X(B_R)$ proves summability in $L^1(P)$ of the shell contributions to $Y$. The far series is uniformly convergent almost surely and no point lies on the boundary almost surely. This justifies (U3) and $Y_M\to Y$ in $L^1$.

Stationarity gives
$$
 \mathbb E_P Y_M =\int J_{R,M}(u)\,d\Gamma(u),\qquad
 J_{R,M}(u)=\int_{\substack{x\in B_R\\x+u\notin B_R}}
             \theta_M(x+u)\log\frac{|x+u|}{|u|}\,dx ,
$$
setting the kernel to zero at zero. Let $J_R$ be the corresponding kernel with cutoff one. By BL Lemma 6.4 it is continuous, supported in $B_{2R}$ up to its boundary, and $J_R(0)=0$. For fixed $R$ and $M>4R$ the difference $J_{R,M}-J_R$ is supported on $M-R\le|u|\le 2M+R$. In fact it vanishes below that range by the plateau of the cutoff, and above it by the support of $J_R$. In this shell the integral is over all of $B_R$. The difference is smooth, and its derivatives of order $j$ are bounded by $C_{R,j}M^{-1-j}$ since $|u|\asymp M$ there. Hence by (U2) and (U1)
$$
 \left|\int (J_{R,M}-J_R)\,d\Gamma\right|
 \le C_{R,b}M\int(1+M|k|)^{-b}\,d\mu(k)
 =O_R(M^{-3}\log^2(2M)) \quad (b\ge 6).
$$
This is the step that avoids absolute integrability of the pair correlation at infinity. Now BL Lemma 6.4 gives
$$
 |\widehat J_R(k)|\le C R^2 |k|^{-2}(1+R|k|)^{-1/2}
                \le C R^{3/2}|k|^{-5/2},\qquad k\ne0 .
$$
Consequently $\mathbb E_P Y=\int\widehat J_R\,d\mu=O(R^{3/2})$. This proves the bound $\operatorname{Ent}(P_{B_R}\mid\nu_R)=O(R^{3/2})$.

## 3. Comparing squares and disks after rotation averaging

Let $\bar P$ be the mixture of the rotations of $P$ with uniform angle. It is stationary, with the same disk count law and the same expected disk energy as $P$. The disk entropy bound just proved holds for $\bar P$ by convexity and rotational invariance of $\nu_R$. Its covariance and spectral measures $\bar\Gamma,\bar\mu$ are the rotation averages, so (U1) is unchanged.

For $A$ the unit disk or the centered unit-side square define the normalized overlap
$$
 a_A(u)=\frac{|A\cap(A-u)|}{|A|},\qquad
 b_A(r)=\frac1{2\pi}\int_0^{2\pi}a_A(r\cos t,r\sin t)\,dt .
$$
Writing $h(r)=b_{\rm square}(r)-b_{\rm disk}(r)$, we claim, as functions on the plane with radial argument,
$$
  |\widehat h(k)| + |\widehat{g h}(k)| \le C(1+|k|)^{-5/2},
  \qquad g(u)=-\log|u|.                                         \tag{U4}
$$
The same estimate holds for each $b_A$ without $g$. Here are details. The disk overlap is zero beyond two, and its derivative for $0<r<2$ is $-\sqrt{4-r^2}/\pi$. For the square,
$$
 b_{\rm square}(r)=\frac{2}{\pi}\int_0^{\pi/2}
               (1-r\cos t)_+(1-r\sin t)_+\,dt .
$$
For $r<1$ this is a quadratic polynomial. For $1<r<\sqrt2$ the active interval is $[\arccos(1/r),\arcsin(1/r)]$, and beyond $\sqrt2$ it is empty. The integrand vanishes at the moving endpoints. Thus the first derivative is continuous for positive $r$, and the second derivative has at worst an integrable inverse-square-root singularity at one. The disk has the same type of singularity at two. At zero each overlap has value one and bounded right derivatives of orders one and two. Therefore $h(r)=O(r)$, so $gh$ extends continuously by zero. For any of these functions $b$ the radial distributional Laplacian is the ordinary piecewise expression $b''+b'/r$, with no circle or point mass by continuity of the first derivative away from zero and $rb'(r)\to0$ at zero. It satisfies
$$
               \int_0^\infty |\Delta b(r)|\,r^{1/2}dr<\infty
$$
since at zero the worst singularity is $O((1+|\log r|)/r)$. The radial Fourier formula with $|J_0(t)|\le C(1+t)^{-1/2}$ bounds $\widehat{\Delta b}$ at high frequency by $C|k|^{-1/2}$, proving (U4).

For a region $D$ write $e(D)=\mathbb E_{\bar P}F_D/|D|$. Let $C_R$ be the centered square of side $R$. By stationary pair integration and rotation invariance,
$$
 2(e(C_R)-e(B_R))=\int g(u)h(|u|/R)\,d\bar\Gamma(u).
$$
Indeed $h(0)=0$ removes the diagonal after multiplying by the logarithm. The Fourier transform of this kernel is
$R^2[\widehat{gh}(Rk)-(\log R)\widehat h(Rk)]$.
By (U2)–(U4) the difference is $O(R^{-1/2}\log(2R))$. Also
$$
 \operatorname{Var}_{\bar P}X(C_R)=R^2\int b_{\rm square}(|u|/R)\,d\bar\Gamma(u)
                                   = O(R^{3/2}).
$$
In particular $\log R\,\operatorname{Var}_{\bar P} X(C_R)/R^2\to0$. This is the discrepancy condition in [Leblé, Theorem 1 and (1.8)](https://arxiv.org/pdf/1509.05253). Applying its electric-intrinsic inequality with both energies divided by two as in BL Corollary 6.2 gives
$$
 W(\bar P)\le \liminf_{R\to\infty} e(C_R)
             \le\liminf_{\substack{R\to\infty\\ \pi R^2\in\mathbb N}} e(B_R).
                                                                    \tag{U5}
$$
Finiteness is checked below. Thus no absolute large-distance logarithmic integral or existence of a separate limit of intrinsic energies is required.

## 4. Free energy and identification of the limit

For clarity, we complete the entropy argument, restricting to $\pi R^2=m\in\mathbb N$ here. Write $p_n=\bar P(X(B_R)=n)$. The chain rule and the definition of $G_n$ give
$$
 \operatorname{Ent}(\bar P_{B_R}\mid\mathrm{PPP}_{B_R})
       +\beta\,\mathbb E_{\bar P}F_{B_R}
 = \operatorname{Ent}(\bar P_{B_R}\mid\nu_R)
     +\operatorname{Ent}(p\mid\mathrm{Poi}_m)-\sum_n p_n\log K_n .
$$
Here the reference process is Poisson of intensity one. All finite-disk terms are integrable. The count entropy is $O(\log R)$ by Stirling's bound and (U1), as in BL (6.16). At fixed $R$, $\log K_n$ is bounded in absolute value by $C_R(1+n^2)$ using the lower bound on $g$ on the difference disk and Jensen under the uniform points. BL Proposition 6.3 gives
$\sum_n p_n\log K_n\ge \log K_m-o(m)$
since the count mean is $m$ and the variance is $O(R)$. The neutral pressure satisfies $m^{-1}\log K_m\to-\min\mathcal F_\beta$ and the specific relative entropy is computed along disks as in BL §6.6.

For completeness the disk energies per area are bounded below here, also without requiring integer area. Smear each point uniformly on its unit circle. This can only decrease each pair interaction by the circle mean formula, has zero self-energy and changes the background interaction by $O(1)$ per point, since only distances below one contribute to that change. Neutralize the resulting signed charge $n-|B_R|$ by a uniform circle of radius $R+2$. Positivity of the logarithmic energy of a neutral compact measure then gives $F_{B_R}\ge-C n-\tfrac12(n-|B_R|)^2\log(R+2)$. With (U1) this excludes a negative infinite limit, and the entropy identity bounds the disk energy from above along the integer-area sequence and the specific entropy by finite constants. The square estimates apply in the same normalization.

Together with (U3)–(U5), division of the entropy identity by $m$ yields
$$
 \mathcal F_\beta(\bar P)=\mathcal E(\bar P)+\beta W(\bar P)
                              \le\min\mathcal F_\beta .
$$
By BL Theorem 2(i), for $0<\beta\le2$ we have $\bar P=\mathrm{Gin}_\beta$. The latter is ergodic and thus extremal among stationary processes by BL §7.4. Every rotated copy of $P$ is stationary. Almost every such copy must therefore equal $\mathrm{Gin}_\beta$, and rotating back gives $P=\mathrm{Gin}_\beta$. Tightness and this identification of every subsequential limit prove convergence.

## 5. Moderate upper bounds

The count in a fixed disk converges in law since the limiting process charges its boundary with probability zero. Probabilities of any given subset of integer counts converge as well, by putting interval endpoints at half-integers. Returning to the original coordinates, these limiting probabilities coincide with those of the centered soft model. The [centered proof using two finite inequalities](moderate.md) therefore transfers to these limits for any fixed multiplier in the range of that proof. For the original centered result and its explicit constant see [submission #6452, Theorem 4.1](https://github.com/wwwbxy123/physics-commons-solutions/blob/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783/PROOF.md). The argument for this transfer uses BL's uniqueness theorem and does not settle the moderate upper bound for $\beta>2$.
