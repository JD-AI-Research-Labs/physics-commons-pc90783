# Local Edgeworth expansions under a jump in the activity

Let $0<\beta\le2$. Use the common particle limit $P$ of [the bulk identification](uniqueness.md) at intensity $\rho=1/\pi$. Let $D=RA$ with $A$ a nonempty bounded planar domain with compact embedded $C^3$ boundary as in [the interface formula](interface.md), $Z_R=X(D)$, $\mu_R=\rho |D|$, and
$$
 L_R(t)=\log\mathbb E_P e^{t(Z_R-\mu_R)},\qquad
 dP_t=e^{t(Z_R-\mu_R)-L_R(t)}dP .
$$
Work uniformly for real $|t|\le T$ with $T$ arbitrary but fixed. Put
$$
 m_t=\mu_R+L_R'(t),\qquad \kappa_k=L_R^{(k)}(t)\quad(k\ge2),\qquad
 \sigma=\sqrt{\kappa_2},\qquad x_j=(j-m_t)/\sigma .
$$
We use the exact finite-radius cumulants. The result complements [the interface approximation](precise.md), which uses coefficients defined on a half-plane.

**Expansion.** Let $\phi$ denote the standard normal density and $H_l=(-1)^l\phi^{(l)}/\phi$ the probabilists' Hermite polynomials. For any fixed nonnegative integers $a,s$,
$$
 \begin{split}
 \mathcal P_a(x)
 &=\sum_{\sum_{k\ge3}(k-2)n_k\le a}
         H_{\sum k n_k}(x)
             \prod_{k\ge3}\frac{1}{n_k!}
                         \left(\frac{\kappa_k}{k!\,\sigma^k}\right)^{n_k},\\
 \sup_{j\in\mathbb Z}(1+|x_j|)^s
    \big|\sigma P_t(Z_R=j)-\phi(x_j)\mathcal P_a(x_j)\big|
 &\le C_{a,s,T} R^{-(a+1)/2}.                                      \tag{E1}
 \end{split}
$$
The sum runs over nonnegative integer indices and includes the constant one. Constants may depend on the fixed shape and on $\beta$. We prove (E1) using only [the activity estimates](activities.md) and the representation by the centered soft gas. In particular the proof of the positive variance bound here is independent of the interface response. All probabilities use the particle limit first. There is no assertion of a uniform error for finite particle number as the radius grows.

## 1. Cumulants and the lattice frequencies

For all large radii we prove
$$
 \begin{split}
     cR\ \le\ \sigma^2,\qquad
           |\kappa_k|&\le C_{k,T} R\quad(k\ge2),\\
     \left|\mathbb E_t e^{i\theta Z_R}\right|
       &\le e^{-cR\sin^2(\theta/2)}
                          \quad (\theta\in\mathbb R).
 \end{split}                                                       \tag{E2}
$$
Here $k$ is an arbitrary fixed integer. The upper cumulant bounds have a short proof. For $b_t=e^{t\mathbf1_D}$ the mean shift is the integral over $D$ of $e^t U_1^{b_t}-\rho$. At distance $r$ from the boundary this expression and every fixed-order derivative in $t$ are $O(e^{-c r})$. In fact the constant activity $e^t$ has intensity $\rho$ by (A10). Interpolate the two activities by a straight segment in (A6). Differentiating a fixed number of times, each term contains an activity difference or its derivative supported in $D^c$. The integral of the higher kernel is exponentially small by (A2), retaining half of the decay to integrate in the remaining variables. The boundary has a collar of width $c_A R$ whose parallel curves have length $O_A(R)$ by compactness, regularity and scaling. Beyond it use the area bound $O_A(R^2)$. Integration gives the upper bounds.

For the other estimates we find many separated disks along the boundary in which one particle can move to either side. Its conditional probabilities need care because the field from the other particles can be large. We also need to control the dependence among the chosen particles.

## 2. Occupied disks

Fix a small radius $b>0$. On a regular subarc of the dilated boundary choose points $p_1,\ldots,p_n$ with
$$
       n\asymp R,\qquad |p_i-p_j|\ge L|i-j|
$$
for a sufficiently large fixed $L$ to be chosen. For example take a subarc that is a graph in an orthogonal coordinate system and use disjoint steps of length $L$ in the horizontal coordinate. For all large $R$ each disk $B_i=B_b(p_i)$ contains, inside $B_{b/2}(p_i)$, subdisks of radius $b/16$ in $D$ and in $D^c$, by the uniform local graph description after rotation and scaling. Write $N_i=X(B_i)$, $N_i'=X(B_{b/2}(p_i))$. By (A2), for fixed $T$ we have constants independent of $b,L$ such that
$$
     \mathbb E_t N_i\le C_T b^2,\qquad
                  \mathbb E_t N_i'\ge c_T b^2 .
$$
We will choose $b$ sufficiently small and $\gamma=c_T b^2/4$ so that
$$
 P_t\left(\#\{i:N_i=N_i'=1\}<\gamma n\right)\le C e^{-c n}.           \tag{E3}
$$

The variance inequality (A3) gives a joint exponential estimate. For any bounded, compactly supported real $h$,
$$
       \log\mathbb E_t e^{X(h)}
                 \le \mathbb E_t X(e^h-1).
$$
Indeed $F(u)=\log\mathbb E_t\prod_j(1+u(e^{h(z_j)}-1))$ is concave on $[0,1]$. Its second derivative is the variance of $X(g_u)$ minus the mean of $X(g_u^2)$ in the corresponding tilted law, with $g_u=(e^h-1)/(1+u(e^h-1))$. All activities stay bounded and bounded below for each fixed test. Apply (A3) and use the tangent at zero.

In particular $\sum_i N_i'\ge 2\gamma n$ except with probability exponentially small in $n$, by testing with the negative indicator of the union of the smaller disks. For any subset $J$ and integers $k_i\ge2$,
$$
    P_t(N_i\ge k_i\ \text{for all }i\in J)
                  \le\prod_{i\in J}(e C_T b^2/k_i)^{k_i}.
$$
Here use the joint bound with $h=\sum_{i\in J}\log(k_i/(C_T b^2))\mathbf1_{B_i}$, choosing $C_T b^2<1$. Summing over the set of multiply occupied disks and their exact counts, then using this upper estimate, gives
$$
 P_t\left(\sum_i N_i\mathbf1_{\{N_i\ge2\}}\ge\gamma n\right)
  \le e^{-\gamma n}
       \left(1+\sum_{k\ge2}(e^2C_T b^2/k)^k\right)^n .
$$
The series is $O_T(b^4)$ whereas $\gamma$ is a fixed positive multiple of $b^2$. Thus this probability is exponentially small for a sufficiently small fixed $b$. On the two favorable events at least $\gamma n$ of the inner particles are alone in their full disks. This proves (E3).

## 3. Conditional probabilities and pair interactions

Work in the **finite** centered soft gas tilted by $e^{tZ_R}$. At fixed $R,t$ the probability of the event in (E3) converges to the one there as $N\to\infty$ by convergence of the disk counts and exponential integrability as in [activities.md, §1](activities.md). All the remaining estimates in this step are independent of $N$.

Choose the particle of smallest label in each occupied $B_i$. Condition on the occupied indices $I$, the chosen labels and the positions of all other particles. For every allowable conditioning, up to null sets, the only restriction on the chosen position $z_i$ is $z_i\in B_i$. Put $g(x)=\log|x|$ in this step and
$$
 W_{ij}(z_i,z_j)=\beta\big[g(z_i-z_j)-g(z_i-p_j)
                             -g(p_i-z_j)+g(p_i-p_j)\big].
$$
The conditional density is proportional to
$$
        \prod_{i\in I}q_i(z_i)
             \prod_{\substack{i<j\\i,j\in I}}\exp W_{ij}(z_i,z_j).
$$
Here $q_i$ is a probability density on $B_i$ of the form
$$
       q_i(z)=b_t(z)e^{-\beta|z-p_i|^2/2}|F_i(z)|^\beta
$$
with $F_i$ holomorphic on $B_i$. Indeed the remaining pair factors for this coordinate are distances to frozen particles and to the points $p_j$ of the other occupied disks. The linear part of the recentered confinement enters a holomorphic exponential, and the normalization is included in $F_i$. By the mixed difference and the Hessian bound for $g$,
$$
    \|W_{ij}\|_\infty\le C_\beta b^2/(L^2|i-j|^2),\qquad
      \sup_i\sum_{j\ne i}\|W_{ij}\|_\infty\le C'_\beta b^2/L^2=:u .
$$

Call an occupied index good if $q_i(B_{b/2}(p_i))\ge\alpha$ for a small positive constant $\alpha$. This is determined by the conditioning alone. At any good index,
$$
                \min(q_i(D),q_i(D^c))\ge c_{\alpha,b,T}>0 .           \tag{E4}
$$
Otherwise translate the centers to zero. The normalization, bounded lower weight and subharmonicity of $|F_i|^\beta$ give a normal family on the open disk. A subsequential limit is nonzero as a function by the lower mass in the half-radius disk and the uniform upper weight. Each of the two regions contains a subdisk of fixed radius with center in that smaller disk. Pass to limits of their centers and use smaller concentric disks. Zero limiting mass on either side would force the holomorphic limit to vanish identically, a contradiction.

Take $L$ so large that $u\le1$. For a bad occupied index the conditional chance of being in its half-radius disk, even with all other chosen positions fixed, is at most $e^{2u}\alpha$. This follows by the row sum bound on the pair terms. For any set of bad indices the chance that all are in their half-radius disks is bounded by the product of these bounds by successive conditioning. Hence the probability that at least $\gamma n/2$ bad indices are in their smaller disks is at most
$2^n(e^2\alpha)^{\lceil\gamma n/2\rceil}$, exponentially small for a fixed sufficiently small $\alpha$. Whenever at least $\gamma n$ disks satisfy $N_i=N_i'=1$ at least $\gamma n$ chosen particles are in the smaller disks. Thus, except with limiting upper probability $O(e^{-c n})$, at least $\gamma n/2$ indices are good.

To obtain conditional independence, expand each pair weight as a sum of the positive constant $\exp(-\|W_{ij}\|_\infty)$ and a nonnegative remainder. Attach an edge to that pair when the remainder is used. Given the positions, these extra choices can be made independently with probabilities
$$
      1-\exp(-\|W_{ij}\|_\infty-W_{ij})\le2\|W_{ij}\|_\infty .
$$
Their sum is bounded by $nu$. Increase $L$ so $u$ is sufficiently small depending on $\gamma$. The probability of more than $\gamma n/8$ edges is exponentially small by exponential Markov, since the conditional exponential moment at parameter one is at most $\exp((e-1)nu)$. Thus at least $\gamma n/4$ good indices are isolated except with limiting upper probability $O(e^{-c n})$.

Given the original conditioning, this edge set and all nonisolated positions, the isolated positions are independent with densities $q_i$, by the expansion of the joint density. The number of isolated good indices is known under that conditioning. The corresponding contributions to the count are independent Bernoulli variables with probabilities satisfying (E4). This gives a conditional variance at least a positive constant times their number. Each contributes a characteristic factor of modulus at most $\exp[-c_{\alpha,b,T}\sin^2(\theta/2)]$ by the Bernoulli formula. Averaging, taking the particle limit and using $n\asymp R$ proves the variance bound in (E2). For $x=R\sin^2(\theta/2)$ the limiting modulus is bounded by $p+(1-p)e^{-c_0 x}$ for $p=C e^{-c_1 R}$ and some $c_0,c_1>0$. The logarithm of this bound is convex on $[0,R]$, equals zero at zero and is at most $-c R$ at $R$ for all large radii and some fixed $c>0$. The chord bound proves (E2). The estimates in that limit are uniform over $|t|\le T$ because all constants are uniform and the argument works at each fixed $R,t$.

## 4. Small frequencies without uniform estimates in the cumulant order

Define the entire moment generating function
$$
      M_t(z)=\mathbb E_t\exp(z(Z_R-m_t)/\sigma),\qquad
      Q_p(z)=\frac{z^2}{2}+\sum_{k=3}^p
                         \frac{\kappa_k z^k}{k!\,\sigma^k}.
$$
For each fixed $B,D_0>0$ we can choose a **fixed** integer $p$ arbitrarily large beyond a threshold depending on $B,D_0,T$ such that
$$
   \sup_{|v|\le B\sqrt{\log R}}
        |M_t(iv)-\exp Q_p(iv)|=O_{p,B,D_0,T}(R^{-D_0}).             \tag{E5}
$$
This avoids a zero-free region assumption for the logarithm at complex values.

Put $r=2B\sqrt{\log R}$. For $|z|\le r$ we have $|M_t(z)|\le M_t(\operatorname{Re}z)\le\exp(C_T r^2)$ by Taylor's theorem at real arguments and (E2) at tilts in $[-T-1,T+1]$. Also $|Q_p(z)-z^2/2|=o(1)$ on the disk by (E2) for each fixed $p$. Thus the difference in (E5), viewed as a holomorphic function of $z$, is bounded throughout the disk by $R^{C_{B,T}}$ with the exponent independent of $p$. On the real diameter Taylor's theorem at order $p$ gives
$$
     |\log M_t(z)-Q_p(z)|
         \le C_{p,T} R^{-(p-1)/2} r^{p+1}.
$$
Indeed the derivative at order $p+1$ uses $\sigma^{-p-1}$ times the cumulant at the shifted real tilt. After exponentiation the difference on this diameter is at most $C_{p,T}R^{C_{B,T}-(p-1)/2}r^{p+1}$, enlarging $C_{B,T}$ independently of $p$ if needed.

Use the subharmonic maximum principle for the log modulus of the difference on the upper half-disk. The harmonic measure of the diameter at $iv$, $0<v\le r/2$, is
$1-(4/\pi)\arctan(v/r)$, bounded below by a positive constant. This follows by the map $(r+z)/(r-z)$ to a quadrant and the harmonic function linear in the argument. The two endpoints have zero harmonic measure. The bound at $iv$ is therefore at most the geometric interpolation of the bounds on the diameter and semicircle with this weight on the diameter. Taking $p$ large proves (E5), by conjugation also for negative $v$.

## 5. Fourier inversion

First prove (E1) for $s=0$. On $B\sqrt{\log R}\le |v|\le\pi\sigma$, (E2) with $\theta=v/\sigma$ gives
$$
                    |M_t(iv)|\le e^{-c'v^2}.
$$
Choose $B$ sufficiently large depending on $a,T$ so the integral over this range is $O(R^{-(a+1)/2})$. On the smaller range use (E5) with $D_0>a+2$ and $p\ge a+2$. In $\exp Q_p(iv)$ retain the factor $e^{-v^2/2}$ and expand the remaining exponential, retaining terms of weight at most $a$ where each term of index $k$ has weight $k-2$. This gives the polynomial in (E1) with $H_j$ replaced by $(iv)^j$.

The error in that expansion, including the Gaussian, has an integral of order $O(R^{-(a+1)/2})$. In detail each term in the exponent after extracting the Gaussian has magnitude at most $C_{p,T}R^{-(k-2)/2}|v|^k$ and their sum of magnitudes is $o(1)$ on the smaller range. Taylor expansion through ordinary power $a$ has remainder bounded by $C_{p,a,T}R^{-(a+1)/2}(1+|v|)^{p(a+1)}$ before restoring the Gaussian. Each discarded monomial in the finite sum admits the same bound. The Gaussian times the retained polynomial integrates beyond the smaller range to an error of the required size by increasing $B$ at the start, since its degree is at most $3a$ and its coefficients are bounded.

Lattice inversion gives
$$
  \sigma P_t(Z_R=j)=\frac1{2\pi}\int_{-\pi\sigma}^{\pi\sigma}
                              e^{-ivx_j} M_t(iv)\,dv .
$$
On the full line the inverse transform of $(iv)^k e^{-v^2/2}$ is $\phi H_k$. This proves (E1) for $s=0$. For $|x_j|\le R$ apply that result with order $a+2s$ and remove the extra terms by the Gaussian bound on each weighted polynomial. For $|x_j|>R$ use $P_t(Z_R=j)\le C_T e^{-|x_j|}$ by the real moment estimates at $z=\pm1$. This proves (E1) for every stated $s$.

## 6. Consequences for probabilities

If $t$ is chosen so that $m_t=j$ is an integer, (E1) with $a=3$ gives
$$
 P(Z_R=j)=
   \frac{\exp(L_R(t)-t(j-\mu_R))}{\sqrt{2\pi}\,\sigma}
   \left(1+\frac{\kappa_4}{8\sigma^4}
             -\frac{5\kappa_3^2}{24\sigma^6}
             +O_T(R^{-2})\right).                                   \tag{E6}
$$
Indeed odd weights give odd Hermite degrees and vanish at zero. The same procedure gives the relative expansion at every fixed order. The real tilts here can be chosen uniformly bounded for $|j-\mu_R|=O(R)$ by (I1)–(I2) of [interface.md](interface.md) and strict monotonicity of $m_t$. This last assertion uses those results only for the range of tilts.

For $\iota=\pm1$, $\iota t\ge0$ and $m_t=j$, put
$$
 G_a=\sum_{l\ge0}e^{-|t|l}\phi(l/\sigma)
                                      \mathcal P_a(\iota l/\sigma).
$$
Then the tail has the uniform relative estimate
$$
 P(\iota(Z_R-j)\ge0)=
 \frac{\exp(L_R(t)-t(j-\mu_R))}{\sigma}\,
                    G_a\big(1+O_{a,T}(R^{-(a+1)/2})\big).              \tag{E7}
$$
To check the uniformity through $t=0$, use (E1) with $s=2$ and sum after undoing the tilt. Both the sum of the error weights $\sum_{l\ge0}e^{-|t|l}(1+l/\sigma)^{-2}$ and $G_0$ are comparable to $\min(\sigma,(1-e^{-|t|})^{-1})$, using the infinite value in the second entry at zero. For the upper bound sum with each factor separately, and for the lower bound retain $0\le l\le\sigma$. Also $G_a/G_0=1+O_{a,T}(R^{-1/2})$ since the Gaussian times each fixed polynomial is bounded by a constant times $(1+|x|)^{-2}$. These facts give (E7).

At $t=0$, the evenness of $p$ in (I1)–(I2) implies $\kappa_3=O(1)$. In particular (E1) with $a=2$ reduces to
$$
 \sigma P(Z_R=j)=\phi(x_j)\left(1+\frac{\kappa_4}{24\sigma^4}H_4(x_j)\right)
                   +O_s\big(R^{-3/2}(1+|x_j|)^{-s}\big).
$$
This improves the absolute local approximation at zero tilt. The coefficients in (E6)–(E7) and in this last estimate use the exact finite-radius cumulants. Substituting only the first two geometric terms of (I1) into the exponent would in general give a different error bound.

## 7. Sharpness of the relative Gaussian range near inverse temperature two

Write $p_\beta,q_\beta$ for the functions in (I1) and $c_4(\beta)=p_\beta^{(4)}(0)$. We have
$$
      2\pi c_4(2)=\frac{-2+(18/\pi)\arcsin(1/3)}{\sqrt\pi}<0,\qquad
                  c_4\in C((0,2]).                                  \tag{E8}
$$
In particular the relative Gaussian range $|j-\mu_R|=o(R^{3/4})$ of [(D4)](precise.md) is sharp for every $\beta$ in some interval $(2-\eta,2]$, $\eta>0$. This assertion does not specify the size of the interval.

**Continuity.** We first check weak continuity of the particle limit in $\beta$. For this paragraph divide lengths by $\sqrt\pi$ and denote the resulting intensity-one minimizer by $P^{(\beta)}$. Use [Boursier and Leblé, §6.1 and Theorem 2(i)](https://arxiv.org/pdf/2611.17174v1) and [the bulk identification](uniqueness.md). The functional on stationary processes of intensity one is
$$
              \mathcal F_\beta(P)=\beta W(P)+\mathcal E(P),
$$
where $\mathcal E$ is specific relative entropy with respect to the unit Poisson process and $W$ is one half of the unit-background process energy of [Leblé and Serfaty, §§2.7–2.8](https://arxiv.org/pdf/1502.02970). In particular in the field convention $-\operatorname{div} E=2\pi(X-dx)$ the renormalized expression before taking the infimum over compatible fields and averaging in the configuration is
$$
  \frac1{4\pi}\lim_{\alpha\downarrow0}
   \left(\limsup_{H\to\infty}
    \frac1{H^2}\int_{[-H/2,H/2]^2}|E_\alpha|^2\,dx
                       -2\pi\log(1/\alpha)\right).
$$
Here $E_\alpha$ has the truncation in their (2.23). We use the free energy itself, without subtracting its minimum. The energy is bounded below, and both terms are lower semicontinuous on stationary laws by [Leblé and Serfaty, Lemmas 2.4 and 3.9](https://arxiv.org/pdf/1502.02970). Both terms are finite at these minimizers as in [uniqueness.md, §4](uniqueness.md).

For $0<\beta_1<\beta_2\le2$, adding the two minimizing inequalities gives
$W(P^{(\beta_2)})\le W(P^{(\beta_1)})$.
Thus these energies are uniformly bounded on any closed interval $[\beta_*,2]$ with $\beta_*>0$. For $\beta\to b$ within this interval,
$$
  \mathcal F_b(P^{(\beta)})
    \le \mathcal F_b(P^{(b)})
           +(\beta-b)\big[W(P^{(b)})-W(P^{(\beta)})\big]
    =\min\mathcal F_b+o(1).
$$
These processes are tight by the fixed intensity. The local exponential moments are uniformly bounded at every fixed parameter by the joint estimate of §2 at zero tilt, so limits still have intensity one. Every subsequential limit minimizes $\mathcal F_b$ by lower semicontinuity and therefore equals $P^{(b)}$ by uniqueness. This proves weak continuity.

Return to the original length units. For every fixed $R,t$ all derivatives of $L_R(t)$ are continuous in $\beta$ since the boundary has zero intensity and disk counts on an enclosing disk have uniform exponential moments. For the leading coefficient in (I1) we may take the limit of $L_R^{(k)}(t)/(R\ell_A)$ uniformly over $\beta\in[\beta_*,2]$ at any fixed $t,k$. Here is the constant check.

* In [the covariance estimate](covariance.md), after passing through collisions at each fixed $\beta$, (C8) has coefficient at least $(\beta_*/2)e^{-2T}$. In (C9) choose the same positive exponent and norm bound for all these $\beta$. The projection remainder is sent to zero separately for each $\beta$. Hence (C1) has uniform constants. No uniformity of the auxiliary collision estimates as $\beta\uparrow2$ is needed.
* In [the activity estimates](activities.md) the holomorphic estimates leading to (A4) are uniform on this interval, using exponent $\min(1,\beta_*)$. The normalized holomorphic functions are bounded on smaller disks by subharmonicity with the power $1/\beta$ bounded, and the difference estimate for the absolute powers follows with this common exponent. Equations (A3) and (A7)–(A9), the scalar comparison for the local means, and the fixed-order induction therefore give uniform upper, Hölder and exponential bounds. The lower bound in (A2) is unnecessary here.
* The estimates in [interface.md, §§1–2](interface.md) now use only these uniform bounds, (A10) and the fixed geometry. This proves the claimed uniformity, also for the constant term after subtracting the leading term.

In particular $c_4(\beta)$ is a uniform limit of continuous functions on each such interval, proving continuity.

**Ginibre value.** Differentiate [(D5)](precise.md) for the unit disk four times at zero. The derivatives through order four on a compact tilt interval are dominated by a constant times $\Phi(u)\Phi(-u)$ for the centered integrand, by smoothness and vanishing at both endpoint probabilities. With $\Phi$ the standard normal distribution function put $B(u)=\Phi(u)(1-\Phi(u))$. We obtain
$$
        2\pi c_4(2)=\int_{\mathbb R}(B-6B^2)\,du .
$$
This is consistent with the earlier Ginibre coefficient in [Lacroix-A-Chez-Toine, Majumdar and Schehr, (54)](https://arxiv.org/pdf/1809.05835). In their notation the coefficient per radius is $\sqrt2\,\kappa_4$. Substituting $u=\sqrt2 x$ and $a=\Phi(u)$ there gives this same integral since $\operatorname{erfc}(-x)/\operatorname{erfc}(x)=a/(1-a)$ and $-\operatorname{Li}_{-3}(-a/(1-a))=a(1-a)(1-6a(1-a))$, the rational identity obtained by differentiating a geometric series.

Here $\int B=1/\sqrt\pi$ as in (D5). For independent standard normals with order statistics $X_{(1)}\le\cdots\le X_{(4)}$, the probability of exactly two observations below $u$ is $6B(u)^2$. Therefore
$$
 \begin{split}
       6\int B^2
       &=\mathbb E(X_{(3)}-X_{(2)})=2\mathbb E X_{(3)}\\
       &=24\int u\phi(u)\Phi(u)^2(1-\Phi(u))\,du\\
       &=24\int \phi(u)^2(2\Phi(u)-3\Phi(u)^2)\,du .
 \end{split}
$$
The last step is integration by parts. The normalized density proportional to $\phi^2$ is that of $Y\sim N(0,1/2)$ and $\int\phi^2=1/(2\sqrt\pi)$. We have $\mathbb E\Phi(Y)=1/2$ and $\mathbb E\Phi(Y)^2=1/4+\arcsin(1/3)/(2\pi)$. Indeed subtract two independent standard normals from the same independent $Y$. The probability that both differences are positive is the required expectation. Their correlation is $1/3$, so in an isotropic Gaussian plane the two defining unit normals have angle $\arccos(1/3)$ and the wedge has angle $\pi-\arccos(1/3)$. This gives (E8). For the sign, $3\arcsin(1/3)<\pi/2$ and its sine $23/27$ is less than $\sqrt3/2$, so $\arcsin(1/3)<\pi/9$.

By (E8) the factor in (D4) differs from one in the limit whenever $|j-\mu_R|/R^{3/4}$ tends to a strictly positive finite constant and $\beta$ lies in the stated interval. If $d=j-\mu_R$ satisfies $|d|/R^{3/4}\to\infty$ and $|d|/R\to0$, the ratios of the point and outward tail probabilities to their respective Gaussian approximations in (D4) even tend to zero. In fact their logarithms are both asymptotic to $c_4(\beta)d^4/(24 n^3 v^4)$, with $n=R\ell_A$, $v=p_\beta''(0)$. Use (D1) with the Taylor expansion of $I$ in §4 there. The sixth-order remainder relative to the quartic term is $O((d/n)^2)$, the curvature term tends to zero and the prefactor ratios tend to one, using $1-e^{-|t|}\sim |d|/(nv)$ for the tail.
