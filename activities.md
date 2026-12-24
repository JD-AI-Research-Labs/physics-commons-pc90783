# Pointwise estimates under bounded changes of activity

Keep $0<\beta\le2$ and the law $P$ of [the covariance estimate](covariance.md), of intensity $\rho=1/\pi$. Use a positive measurable activity $b$ with $e^{-T}\le b\le e^T$, initially equal to one outside a compact set. Write $\mathbb E_b$ for the tilt by $\prod_i b(z_i)$. Thus the field in (C1) is $\log b$. One can approximate this field almost everywhere by smooth fields of the same bound on a common compact set. Let
$$
                 L(b)=\log\mathbb E_P\prod_i b(z_i).
$$
A variation of $b$ below is additive. This avoids contact terms in derivatives of $L$.

We prove bounds for the continuous kernels $U_k^b$ defined by
$$
 D^k L(b)[h_1,\ldots,h_k]
    =\int U_k^b(x_1,\ldots,x_k)\prod_i h_i(x_i)\,dx_1\cdots dx_k.       \tag{A1}
$$
Tests in (A1) are bounded and compactly supported. In particular write $\rho_b=bU_1^b$ for the intensity density. Up to factors of $b$, these are the truncated factorial correlation functions. For $k\ge2$,
$$
       |U_k^b(x_1,\ldots,x_k)|\le C_{k,T}\exp[-c_{k,T}
                                      \operatorname{diam}\{x_1,\ldots,x_k\}],
        \qquad 0<c_T\le U_1^b(x)\le C_T.                               \tag{A2}
$$
All these kernels are uniformly Hölder continuous of exponent $\tau=\min(1,\beta)$. Constants also depend on $\beta$. The bounds are independent of the size and geometry of the support of $b-1$. We will give a meaning to the kernels even for a noncompact change of activity, without postulating an infinite-volume tilted Gibbs state.

## 1. Local bounds with an initial dependence on the intensity

We use [Bai, Theorem 2.2 and Corollary 2.3](https://github.com/wwwbxy123/physics-commons-solutions/blob/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783/PROOF.md). For any bounded compactly supported real $f$,
$$
             \operatorname{Var}_b X(f)\le\mathbb E_b X(f^2).            \tag{A3}
$$
For a bounded Borel set $D$, counts have the Poisson upper bound on the moment generating function with parameter $\mathbb E_b X(D)$ for positive arguments. These statements pass from the centered finite soft gas since the original counts in a fixed disk have uniformly bounded exponential moments of every fixed order. For this use [the local estimates](proof.md) and Bai at zero tilt. First work with tests and tilts continuous almost everywhere for Lebesgue measure. The process has intensity $\rho$, so the exceptional sets have no particles almost surely. Bounded almost-everywhere approximation and the same exponential moments give the assertions for arbitrary measurable tests and tilts. In particular for each fixed $k$,
$$
                 \mathbb E_b X(D)^k\le C_k (1+\mathbb E_b X(D))^k
$$
by taking the exponential parameter $(1+\mathbb E_b X(D))^{-1}$.

Set $M=1+\sup_{z\in\mathbb R^2}\mathbb E_b X(B_1(z))$. It is finite for fixed compact perturbation by Cauchy–Schwarz and stationarity before the tilt. Define $R_k^b$ as the factorial density of order $k$, using ordered distinct particles, divided by $\prod_{i=1}^k b(x_i)$. Then
$$
 \|R_k^b\|_\infty+
 \sup_{0<|x-y|\le1}\frac{|R_k^b(x)-R_k^b(y)|}{|x-y|^\tau}
                          \le C_{k,T} M^k .                            \tag{A4}
$$
Here $x,y$ denote tuples. We give details justifying the existence of the continuous versions.

In the finite soft gas with the same tilt, freeze all variables except one and remove its activity factor. As a function of $z$ in a disk of radius two about $p$ the remaining density has the form
$$
              W(z)=e^{-\beta |z-p|^2/2}|H(z)|^\beta
$$
with $H$ holomorphic. The linear term from recentering is a holomorphic exponential inside the absolute power, and the pair factors use the polynomial in $z$ with zeros at the other positions. Subharmonicity and Cauchy's estimate bound $|H|+|H'|$ on the unit disk by $C_\beta(\int_{B_2(p)}W)^{1/\beta}$. It follows that
$$
 |W(p)|\le C_\beta\int_{B_2(p)} W,\qquad
 |W(z)-W(p)|\le C_\beta |z-p|^\tau \int_{B_2(p)} W
                      \quad(|z-p|\le1).
$$
Apply the bounds in each marked coordinate, using the difference estimate in one at a time for the Hölder bound. This controls the quantities in (A4) locally by a constant times the expected product of counts on a fixed enlargement of the tested disks, since the removed factors are bounded below. For an almost-everywhere continuous activity, those moments converge at fixed disks in the particle limit and are bounded as required by Hölder and the preceding count bounds. Local uniform compactness identifies the limits of the divided densities by factorial moments on continuous tests. For a general measurable activity, use the same local compactness along smooth approximations and convergence of all count moments on each fixed bounded set by domination under $P$. The limiting divided densities are unique as continuous functions because $b$ is bounded below. This proves (A4).

All derivatives in (A1) now follow by expansion of the product on the supports of the perturbations. Exponential moments allow differentiation to any fixed order. In particular
$$
 U_k^b(x)=\sum_{\pi}(-1)^{|\pi|-1}(|\pi|-1)!
                   \prod_{B\in\pi}R_{|B|}^b(x_B),                    \tag{A5}
$$
summed over the set partitions of $\{1,\ldots,k\}$. This yields (A4) also for $U_k^b$. For compactly supported $h$ the identity
$$
          D U_k^b(x)[h]=\int U_{k+1}^b(x,y)h(y)\,dy                  \tag{A6}
$$
holds pointwise. One may first use the integrated difference identity following from (A1). On a compactly supported segment of activities bounded above and below, the kernels vary locally uniformly by (A4) and convergence of factorial moments, as their local count moments are uniformly bounded on that segment. This promotes the difference identity to continuous versions and gives (A6).

## 2. Removing the dependence on $M$

The covariance identity from (A5) for any two bounded compactly supported tests is
$$
 \operatorname{Cov}_b(X(f),X(h))
  =\int f h\,\rho_b +\iint f(x)h(y)b(x)b(y)U_2^b(x,y)\,dx\,dy .          \tag{A7}
$$
At $D=|x-y|\ge4$ choose nonnegative smooth test bumps supported in the radius-$\delta$ disks at $x,y$, $0<\delta<1$. Use translates of a fixed profile scaled to radius $\delta$ and normalized so that each integrates to one against $b(z)dz$. Their gradients are bounded by $C_T\delta^{-3}$. Applying (C1) with distance to the first disk and using (A4), the integral average of $U_2^b$ in (A7) has absolute value at most
$C_T M\delta^{-4}e^{-\eta D}$. By (A4)–(A5) its difference from $U_2^b(x,y)$ is at most $C_T M^2\delta^\tau$. Taking $\delta=e^{-\eta D/8}$ and enlarging constants for bounded $D$ gives
$$
                        |U_2^b(x,y)|\le C_T M^2 e^{-c_T D}.           \tag{A8}
$$

Now vary $b$ along $b_s=b^s$, $0\le s\le1$, and write $M_s$ for the corresponding $M$. The derivative of the expected count of $B=B_1(p)$ is the covariance with $X(\log b)$. Split this latter test at distance $D\ge3$ from $p$. For the inner part (A3) and Cauchy–Schwarz give a bound $C_T M_s D$ by covering with $O(D^2)$ unit disks. For the outer part (A7)–(A8) give $C_T M_s^2 e^{-c_T D/2}$. Choose $D=C'_T(1+\log M_s)$ sufficiently large to obtain
$$
             \left|\frac{d}{ds}\mathbb E_{b_s} X(B)\right|
                       \le C_T M_s(1+\log M_s).
$$
For fixed compact support $M_s$ is bounded on $[0,1]$ by Cauchy–Schwarz in the original law. Thus it is Lipschitz by the last estimate, uniformly in the center before taking the supremum. Integration and the scalar comparison for $y'=C_T y(1+\log y)$, with $M_0=2$, give $M_1\le C''_T$ independently of the support. This proves the asserted uniform Hölder bounds for all kernels, their uniform upper bounds and (A2) for $k=2$.

## 3. Exponential decay of all the higher kernels

Induct from $k\ge2$ to $k+1$. Label the points so the first $k$ contain a pair realizing the diameter $D$. Vary $b$ additively by $r\mathbf1_{B_\delta(x_{k+1})}$ for small $0\le r\le r_0(T)$, keeping both bounds within $e^{\pm(T+1)}$. As a function of $r$, $U_k$ at the first $k$ points is $O(e^{-cD})$ by induction at $T+1$, and its second derivative is bounded by the uniform upper bound for $U_{k+2}$ and (A6). By a forward difference with step $r_0e^{-cD/2}$ the first derivative at zero is $O(e^{-cD/2})$. This is the integral of $U_{k+1}$ in its last coordinate over the radius-$\delta$ disk. Divide by the area and take $\delta=e^{-cD/8}$. The error from replacing the average by its central value is $O(\delta^\tau)$. This proves (A2) for all $k\ge2$. No estimates as $k\to\infty$ are needed.

## 4. Infinite interfaces and screening

For an arbitrary measurable $b$ in the indicated bounds take compact perturbations converging to it in $L^1_{\rm loc}$. The resulting $U_k^b$ have unique locally uniform limits. Indeed by (A6) and exponential decay along the line segment between two such activities,
$$
 |U_k^b(x)-U_k^{\tilde b}(x)|
      \le C_{k,T}\int e^{-c_{k,T}\operatorname{diam}\{x_1,\ldots,x_k,y\}}
                                   |b(y)-\tilde b(y)|\,dy .          \tag{A9}
$$
This first holds for compact perturbations. Local uniform convergence extends it to all $b$, as well as (A2) apart from the lower bound still to be proved. The derivative formula (A6) continues to hold along uniformly norm-differentiable paths with bounded derivative even for noncompact perturbations. This follows by passing in the integrated identity by dominated convergence and then differentiating. It may be iterated for smooth paths, since (A2) controls every fixed number of integrations. Isometries of the plane act covariantly on these kernels by the corresponding symmetry of $P$.

Multiplication of the activity everywhere by a constant $a>0$ gives
$$
            U_k^{a b}=a^{-k}U_k^b,\qquad \rho_{a b}=\rho_b.           \tag{A10}
$$
To see this first let $b-1$ have compact support. Take a smooth cutoff $\chi_D$ equal to one on the radius-$D$ disk and zero outside radius $D+1$, of bounded gradient. Along $b e^{s\chi_D}$ the derivative of the mean of a fixed smooth local test is its covariance with $X(\chi_D)$. By (C1), with $d$ the distance to the test support, and the uniform intensity bound the derivative is $O(\sqrt D\,e^{-\eta D})$ uniformly for $s$ between zero and $\log a$, with constants enlarged for the test. Letting $D\to\infty$ gives (A10) for intensity and hence for $U_1$ by continuity of the divided kernels. General $b$ follow by truncation. Differentiating with compact perturbations and using (A6) gives (A10) for all $k$. Differentiation in $a$ at one yields the sum rule
$$
                  \int U_{k+1}^b(x,y)b(y)\,dy=-k\,U_k^b(x).          \tag{A11}
$$
In particular for any compact perturbation,
$$
                       \int (\rho_b-\rho)=0 .                       \tag{A12}
$$
Indeed the integral converges absolutely by (A9), and its derivative along the line from one to $b$ vanishes by (A11) and Fubini, justified by the exponential bounds.

## 5. A positive lower bound at every point

By (A7) and (A11), varying a compact perturbation along $b_s=b^s$ gives for a disk $D$ of radius $L\ge1$
$$
 \frac{d}{ds}\int_D\rho_{b_s}
   =\iint_{D\times D^c} b_s(x)b_s(y) U_2^{b_s}(x,y)
                              [\log b(y)-\log b(x)]\,dx\,dy .
$$
The part with both variables in $D$ cancels by symmetry. The bound is $C_T L$ by exponential decay, uniformly in the center. Thus for $L$ sufficiently large depending only on $T,\beta$, the expected count in the disk of radius $L/2$ about any $p$ is bounded below by a positive constant depending on $L$. The expected count on the radius-$L$ disk $D$ is bounded above by another such constant.

We justify that no depletion to zero can occur at $p$ even though a lower count bound on a large disk alone would not ensure this. Work first with an almost-everywhere continuous compact perturbation in the finite soft gas. At fixed $p,b,L$ the last two count bounds and the upper factorial density bounds on $D$ hold for all sufficiently large $N$ with slightly enlarged constants by the local convergence in §1. Integrate over the other particles in the expression for the intensity on $D$, including the choice of a labeled particle. More explicitly, in the joint density of the tilted law write $N$ times the density as $b(z)W_Y(z)$ where $Y$ denotes the other coordinates. Normalize each $W_Y$ by $\int_D W_Y$, absorbing that integral into the measure $d\gamma(Y)=(\int_D W_Y)dY$. Then
$$
 U_{1,N}^b(z)=\int e^{-\beta |z-p|^2/2}|H_Y(z)|^\beta\,d\gamma(Y),
 \qquad
     \int_D e^{-\beta |z-p|^2/2}|H_Y(z)|^\beta dz=1 .
$$
The zeros of $H_Y$ are the other particles. The total mass of $\gamma$ is bounded by $C_{T,L}$ by the count upper bound. The integral under $\gamma$ of the inner half-radius mass of the normalized densities is bounded below by $c_{T,L}>0$. Therefore a set of $\gamma$-mass bounded below has inner mass at least some fixed $\delta_0>0$. Also the $\gamma$-mass of environments containing a particle in $B_\delta(p)$ is at most $C_{T,L}\delta^2$ by integrating the second factorial density over $D\times B_\delta(p)$ and using $b\ge e^{-T}$. Choose $\delta>0$ small to retain a set of mass bounded below with no such particle.

On this set $|H_Y(p)|$ is uniformly bounded below. Otherwise, after translating $p$ to zero, local holomorphic compactness from the mass normalization gives a subsequential limit on the open disk of radius $L$. The limit is nonzero as a function by the inner mass bound, but vanishes at zero. This contradicts Hurwitz's theorem on the zero-free radius-$\delta$ disk. Integration over the retained set proves $U_{1,N}^b(p)\ge c_T>0$ with uniform constants. Let $N$ tend to infinity, then use (A9) to remove any continuity and support restrictions on $b$. This completes (A2).
