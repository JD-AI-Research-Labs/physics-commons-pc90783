# Locality in the presence of a bounded external field

Take $0<\beta\le2$. Let $P$ denote the common bulk limit in [the variational argument](uniqueness.md), multiplied in space by $\sqrt\pi$, so the intensity is $1/\pi$. Write $X(f)=\sum_i f(z_i)$. For a compactly supported real field $g$ set
$$
          P_g=\frac{\exp X(g)}{\mathbb E_P\exp X(g)}P .
$$
The field may be large and concentrated on a thin set. Our estimate depends only on its amplitude. All statements are in the units of [PC-90783](https://github.com/OpenRSI-Foundation/physics-commons/issues/5786).

**Covariance estimate.** Suppose $\|g\|_\infty\le T$ and $g$ is smooth or a bounded almost-everywhere limit of smooth fields of the same bound on a common compact set. For real smooth compactly supported $f,h$ and any 1-Lipschitz function $d$ on the plane, there are $C,\eta>0$ depending only on $\beta,T$ such that
$$
 |\operatorname{Cov}_{P_g}(X(f),X(h))|
  \le C\big(\mathbb E_g X(e^{2\eta d}|\nabla f|^2)\big)^{1/2}
        \big(\mathbb E_g X(e^{-2\eta d}|\nabla h|^2)\big)^{1/2}.     \tag{C1}
$$
In particular one can measure distance from the support of the *gradient*. The lack of any derivative restriction on $g$ will be useful at a jump of the external field.

We use two main ideas. For the centered finite soft gas we show that the holomorphic projection obstruction in the shifted complex derivative method of [Boursier and Leblé, arXiv:2611.17174v1](https://arxiv.org/pdf/2611.17174v1), abbreviated BL, disappears for fixed local observables as the particle number tends to infinity, even under a local tilt. We also change the metric for the derivative in coordinate $i$ by $e^{-g(z_i)}$. This makes it possible to use the untilted curvature in that coordinate. The proof of the second step requires care with the traces at collisions.

## 1. Finite measures and the equation

Write $V=\prod_{i<j}(z_i-z_j)$, $Z=(z_1,\ldots,z_N)$, $s=2-\beta$, $a=\beta/2$. In the finite soft gas we put
$$
 \Phi_0(Z)=a|Z|^2+s\sum_{j<k}(\log|\cdot|*\psi_\epsilon)(z_j-z_k),
 \quad G=X(g),\qquad \Phi=\Phi_0-G .
$$
The dependence on $\epsilon$ is suppressed in the potentials. Here $\psi_\epsilon=\epsilon^{-2}\psi(\cdot/\epsilon)$ with $\psi$ smooth, radial, nonnegative, of mass one and supported in the unit disk, $0<\epsilon<1$. Choose it positive on $1/2\le |z|\le3/4$. The case $\epsilon=0$ means the unregularized logarithm. Let $K=\int |V|^2e^{-\Phi}\,dZ$, $d\lambda=K^{-1}e^{-\Phi}\,dZ$, and write $\mathbb E_{\epsilon,g}$ for the physical probability $|V|^2d\lambda$. Norms without a subscript use $\lambda$. At fixed $N$ we first take $\epsilon\downarrow0$. The unnormalized physical density is dominated by that at $\epsilon=0$ by the circle mean inequality. This also handles any fixed polynomial moments.

For fixed smooth $g$ and $\epsilon>0$ use
$$
 d_i=\partial_{\bar z_i},\quad d_i^*=-\partial_{z_i}+\partial_{z_i}\Phi,
 \quad b_i=e^{-g(z_i)},\quad F=X(f).
$$
Let $\Pi$ be orthogonal projection in $L^2(\lambda)$ onto entire holomorphic functions, and $B=F-\mathbb E_{\epsilon,g}F$. Solve orthogonally to this kernel
$$
 \sum_i d_i^*v_i=(1-\Pi)(VB),\qquad u_i=d_i\phi,\qquad v_i=b_i u_i.      \tag{C2}
$$
At $g=0$ the scalar form $\sum\|d_i\phi\|^2$ has a gap at least $a$ off the kernel by the weighted $\bar\partial$ estimate of Hörmander, as in BL §§4–5. Indeed the Levi matrix of $\Phi_0$ is bounded below by $aI$, and the minimal-norm solution estimate applied to $\bar\partial\phi$ is exactly the squared distance bound to the kernel. For fixed $N$ the norms and forms with $g$ are equivalent to the original ones, uniformly in $\epsilon$. The comparison constants at this point may depend on $N,T$. Taking distances to the common kernel gives a gap for the form $\sum\int b_i|d_i\phi|^2 d\lambda$ and hence the inverse used in (C2). In particular $\|u\|+\|v\|$ is bounded at fixed $N,g,f$ uniformly in $\epsilon$. The kernel consists of entire functions by the distributional holomorphy criterion. Local elliptic regularity gives smoothness at fixed $\epsilon>0$. By uniqueness, permutations of the coordinates act by the sign on $\phi$ and by the sign together with the corresponding permutation of indices on $u,v$.

Differentiation of (C2) yields
$$
 \sum_i d_i^* d_j v_i+
   (a-\Delta g(z_j)/4)v_j+
     \sum_{i\ne j}\omega_{ij}(v_j-v_i)=V d_j F,\qquad
 \omega_{ij}=\tfrac{\pi s}{2}\psi_\epsilon(z_i-z_j).                    \tag{C3}
$$
This uses the commutator of BL Proposition 5.2 and Appendix B.1. In particular the projected term differentiates to zero. For $i\ne j$ one has $d_j v_i=b_i d_i u_j$. Take the real part of (C3) against $m_j^2v_j$, where $m_j=m(z_j)$ and $m$ is a bounded positive Lipschitz function with bounded inverse. We obtain
$$
\begin{aligned}
 &\sum_j\int\big[ |d_j(m_jv_j)|^2+
                (a-\Delta g(z_j)/4)|m_jv_j|^2\big]\,d\lambda\\
 &\quad+\sum_{i,j:\,i\ne j}\int m_j^2 b_i b_j |d_i u_j|^2\,d\lambda
       +\sum_{i<j}\int\omega_{ij}|m_iv_i-m_jv_j|^2\,d\lambda \\
 &\le \|m VdF\|\|m v\|+\sum_j\int|d_jm_j|^2|v_j|^2\,d\lambda\\
 &\quad+\tfrac12\sum_{i<j}\int\omega_{ij}(m_i-m_j)^2
                  (|v_i|^2+|v_j|^2)\,d\lambda .                       \tag{C4}
\end{aligned}
$$
Here $m$ on an array multiplies component $j$ by $m_j$. In the diagonal term we used
$\operatorname{Re}(d_j v_j\,\overline{d_j(m_j^2v_j)})=|d_j(m_jv_j)|^2-|d_j m_j|^2|v_j|^2$.
The last error is the elementary identity for a weighted graph Laplacian as in BL Lemma 5.4. No derivative of $b_i$ occurs in the terms with $j\ne i$.

For justification, first take $m=1$ and include a common compact cutoff squared. For a common real multiplier $M$ with bounded gradient, the mixed terms are then
$$
 b_i b_j\big(|d_i(Mu_j)|^2-|d_i M|^2|u_j|^2\big),\qquad i\ne j.
$$
This also proves the corresponding identity with $M$ times $m_j$ by using $d_i m_j=0$ for $i\ne j$. Taking compact cutoffs increasing to one with uniformly vanishing gradients gives, at fixed $N,f,g$,
$$
 \sup_{\epsilon>0,\ \epsilon<1}
 \left(\|v\|^2+\sum_{i,j}\|d_i v_j\|^2+
             \sum_{i<j}\int\omega_{ij}|v_i-v_j|^2\,d\lambda\right)<\infty .    \tag{C5}
$$
Here only boundedness of the derivatives of the fixed field $g$ is needed. This justifies (C4). In passing to limits we will keep a common compact cutoff through the removal of $\epsilon$.

## 2. Passing through collisions

For $\beta=2$ the graph is absent and all weights are regular. Proceed straight to §3, using ordinary one-variable integration by parts. In this section take $0<\beta<2$. By (C5), the $v_j$ admit subsequences converging strongly in ordinary local $L^2$ to limits, still denoted by $v_j$. Indeed the shifted density has a uniform positive lower bound on each compact set. For functions $w$ localized by a smooth cutoff, $\|\nabla w\|_{L^2(dZ)}^2=4\sum_i\|d_iw\|_{L^2(dZ)}^2$ by Fourier transformation. Use local compactness of the Sobolev embedding. Away from the collision set $\mathcal D$, the shifted densities converge smoothly to the one at $\epsilon=0$ and the derivative norms are lower semicontinuous on compact subregions. Thus $v_j,d_i v_j$ are square-integrable for the limiting shifted weight off $\mathcal D$.

For clarity we include the compact no-concentration argument of BL Appendix B.3 in the present setting. At a point $Z^0\in\mathcal D$ partition the coordinates by equality. Take $r>0$ small enough to prevent any two distinct groups from meeting in $B(Z^0,4r)$. Project the regularized $v_j$ onto the holomorphic functions for the weight
$e^{-|Z-Z^0|^2/r^2}d\lambda$, obtaining $h$. By decreasing $r$ the Levi matrix is at least $(2r^2)^{-1} I$ since the negative part coming from $g$ is bounded. The weighted $\bar\partial$ estimate gives
$$
 \int_{B(Z^0,2r)}|v_j-h|^2\,d\lambda
   \le 2 e^4 r^2\int e^{-|Z-Z^0|^2/r^2}\sum_i|d_i v_j|^2\,d\lambda .
$$
The projection preserves antisymmetry under exchanges of any two indices other than $j$ in the same group. The positive lower bound for the weight on the larger ball gives ordinary uniform local $L^2$ bounds for $h$ there, for fixed $Z^0,r$. Holomorphic interior estimates and successive division by each within-group difference not involving $j$ therefore give a uniformly bounded quotient on $B(Z^0,2r)$. Indeed each division uses one derivative on a slightly larger ball, and the next vanishing on a hyperplane follows by continuity from the complement of the previous hyperplanes. By the circle mean inequality the density of $|h|^2d\lambda$ on that ball is bounded by a constant times
$\prod_{i\ne j,\ i\ \text{in the group of }j}|z_i-z_j|^{-s}$. These differences are independent coordinates and $s<2$.

Let $\mu,\xi$ be simultaneous subsequential weak limits on tests vanishing at infinity of the measures $|v_j|^2d\lambda$ and $\sum_i|d_i v_j|^2d\lambda$ before removal of $\epsilon$. Testing with continuous functions shrinking to $\mathcal D$ inside $B(Z^0,2r)$ shows
$$
 \mu(\mathcal D\cap B(Z^0,r))
       \le 4 e^4 r^2\int e^{-|Z-Z^0|^2/r^2}d\xi .
$$
On compact subsets of each stratum with intergroup separation bounded below, cover by radius-$r$ balls with $r$-separated centers in the subset. The sum of the Gaussian weights is uniformly bounded by Euclidean packing at fixed $N$. Let $r\downarrow0$ and exhaust the strata. Hence $\mu(\mathcal D)=0$. This gives convergence of the local norm measures to those of the limiting $v_j$ including across $\mathcal D$. In particular the last error in (C4) with common compact cutoff tends to zero, since $\omega_{ij}(m_i-m_j)^2\le C_m\mathbf1_{\{|z_i-z_j|\le\epsilon\}}$. Indeed, on the fixed compact support of the cutoff first dominate this indicator for $\epsilon<\delta$ by a continuous bump on the $2\delta$ neighborhood of the collision hyperplane, equal to one on the $\delta$ neighborhood. Pass to the norm measures just obtained and let $\delta\downarrow0$. This argument uses no global tightness of the regularized shifted measures.

We next show the additional **zero trace** needed for the diagonal term. Fix $i\ne j$, set $z_j=z_i+r e^{i\theta}$, and write $Y$ for all coordinates except $j$. Work on a relatively compact open patch of $Y$ where the remaining coordinates are separated by a fixed positive distance, and take $r<r_0$ small enough. The shifted density is comparable to $(r+\epsilon)^{-s}$ there for sufficiently small $\epsilon$, by scaling and the circle mean formula. Write $M_\epsilon(r,Y)$ for the angular mean of the regularized $v_j$. In polar coordinates $2 e^{-i\theta} d_j=\partial_r+i r^{-1}\partial_\theta$. Cauchy–Schwarz and (C5) give
$$
 \|M_\epsilon(r,\cdot)-M_\epsilon(q,\cdot)\|_{L^2(dY)}
        \le C r^{s/2}\qquad (\epsilon/2\le q\le r<r_0),
                                                                    \tag{C6}
$$
using $\int_q^r(\ell+\epsilon)^s\,d\ell/\ell\le C r^s$.

Average $M_\epsilon(q,Y)$ on $\epsilon/2\le q\le3\epsilon/4$ with normalized planar area, and pair with a smooth compactly supported test $\chi(Y)$. The contribution from $v_j-v_i$ tends to zero by (C5), since $\omega_{ij}\ge c\epsilon^{-2}$ on this shell and the squared difference averaged with unweighted normalized area and $dY$ is $O(\epsilon^s)$. For $v_j+v_i$ exchange $i$ and $j$. The sum changes sign, so one may replace the test by half the difference of the two tests, of size $O(\epsilon)$. Its product with the averaged absolute sum is $O(\epsilon^{s/2})$ by (C5). In this argument extend $\chi$ by zero and slightly enlarge the separated patch. Thus the averaged pairing tends to zero. By ordinary local $L^2$ convergence on annuli and (C6), the angular mean of the limiting $v_j$ has trace zero as $r\downarrow0$ in $L^2(dY)$ on smaller patches. Indeed the means are Cauchy there by (C6) in the limit, and the trace pairs to zero with every test. For almost every fixed $Y$ the same Cauchy argument with the finite one-variable derivative integral gives a trace, necessarily zero. Countably many patches suffice.

For almost every such $Y$ we then have
$$
          \int_{|z_j-z_i|<r_0/2}|v_j|^2 |z_j-z_i|^{-s-2}\,d^2z_j<\infty .
                                                                    \tag{C7}
$$
To verify this, multiply by a smooth radial cutoff supported inside $r_0$ and equal to one on the smaller disk. For each angular mode $m\in\mathbb Z$ of the result, with radial coefficient $w_m(r)$, set $\tau=-\log r$, $H_m(\tau)=e^{s\tau/2} w_m(e^{-\tau})$. The weighted squared $\bar\partial$ norm gives
$$
             \sum_m \int_{\mathbb R}|H_m'+(m-s/2)H_m|^2\,d\tau<\infty
$$
by Parseval. The desired bound is $\sum_m\|H_m\|_2^2<\infty$. For $m\ge1$ integrate from $-\infty$ where the cutoff vanishes, using the decaying exponential solution kernel. For $m\le0$ integrate from $+\infty$ with the other decaying kernel. The growing homogeneous term is excluded for $m<0$ by $\int e^{-2\tau}|H_m|^2d\tau<\infty$ at $+\infty$, and for $m=0$ by the zero trace of $w_0$. Indeed the convolution solution is bounded by Cauchy–Schwarz and contributes zero to that trace. The kernels have $L^1$ norms at most $1/\min(s/2,1-s/2)$. This proves (C7). The restriction $0<s<2$ enters in this step as well as in the trace and concentration arguments.

## 3. Recovering a uniform estimate

Write $\lambda_0$ here for the limiting shifted measure **with** the given field $g$. Consider a compactly supported scalar multiplier $M=M(Z)$ and $W_j=M m_j v_j$ for the limiting array. We claim
$$
 \int \big[|d_j W_j|^2+(a-\Delta g(z_j)/4)|W_j|^2\big]\,d\lambda_0
          \ \ge\ a e^{-2T}\int |W_j|^2\,d\lambda_0 .                  \tag{C8}
$$
The density of $\lambda_0$ itself need not be locally integrable at multiple collisions. The integrals in (C8) are finite by (C5), lower semicontinuity off $\mathcal D$ and exhaustion. We give $\mathcal D$ zero measure. Take $M$ smooth. Fix all coordinates except $z_j$ at almost every separated choice. By (C7), $W_j$ can be cut off around each of the finitely many punctures with error tending to zero in its one-variable weighted $L^2$ and $d_j$ norms. Use cutoffs at radius $\delta$ with derivative $O(\delta^{-1})$ in the annulus $[\delta,2\delta]$. For $\beta=2$ no cutoffs are needed. After cutoff the following integrations by parts hold by ordinary local Sobolev approximation.

Up to a constant in the fixed other variables let $d\lambda_0=e^{g(z_j)}d\lambda_*$ in this coordinate. The single-variable weight $\lambda_*$ has potential of curvature $a$ away from the punctures. Denote the two formal adjoints by $d_{j,g}^*,d_{j,*}^*$. For a cut-off function $W$ the left side in this coordinate is
$$
 \int|d_{j,g}^*W|^2e^{g(z_j)}d\lambda_*
   =\int e^{-g(z_j)}|d_{j,*}^*(e^{g(z_j)}W)|^2\,d\lambda_*
   \ge e^{-T}a \int |e^{g(z_j)}W|^2d\lambda_* .
$$
Both the equality with the diagonal form and the inequality use the one-variable commutator $[d_j,d_j^*]=\Delta\Phi/4$ for the corresponding weight. The last expression dominates $a e^{-2T}\int |W|^2e^{g(z_j)}d\lambda_*$. Remove the cutoffs in the diagonal form first for fixed other variables, then integrate them out. This proves (C8) without a simultaneous cutoff near multiple collisions.

Now in (C4) use the additional common compact cutoff $M=M_B$, equal to one for $|Z|\le B$, zero beyond $2B$, and with real gradient $O(1/B)$. The right side uses the source norm product with $M$ in each factor and the derivative error from differentiating $M m_j$. The latter is bounded by
$$
      2\sum_j\int M^2 |d_jm_j|^2 |v_j|^2 d\lambda
              +C_T B^{-2}\|m v\|^2 .
$$
Indeed the off-index derivatives of $M$ contribute with $b_i b_j |u_j|^2\le e^{2T}|v_j|^2$. The graph error includes $M^2$. Drop the nonnegative second line of (C4) and take $\epsilon\downarrow0$ along a convergent subsequence. For the positive diagonal derivative term use lower semicontinuity off collisions and exhaustion. All bounded compactly supported coefficient terms pass by §2, initially with smooth $m$. The error $O(B^{-2})$ has a uniform bound at fixed $N,f,g,m$ by (C5). Apply (C8), then let $B\to\infty$. For $m=e^{\eta d}$ with $d$ bounded and 1-Lipschitz, first smoothed if needed, $2|d_j m_j|^2\le\eta^2 m_j^2/2$. Taking $\eta>0$ sufficiently small gives
$$
        \|m v\|_{\lambda_0}
           \le C_{\beta,T}\big(\mathbb E_{0,g}\sum_j m_j^2 |d_jF|^2\big)^{1/2}.
                                                                    \tag{C9}
$$
Only the limiting array appears on the left. Truncated and smooth approximations of $d$ suffice for all uses below.

Testing (C2) against $V(X(h)-\mathbb E_{\epsilon,g}X(h))$ now gives (C1) at fixed $N$ after removal of $\epsilon$, with the additional error
$$
       \big(\limsup_{\epsilon\downarrow0}\|\Pi(VB)\|\big)
                              \operatorname{Var}_{0,g}(X(h))^{1/2}. \tag{C10}
$$
In the derivative pairing the term is $\int\sum_i v_i\,\overline{V d_i X(h)}d\lambda$ in the convention of a first argument linear. Convergence follows off collisions by local convergence, and on the discarded parts by Cauchy–Schwarz, (C5) and the uniform physical majorant. This last assertion also holds for smooth tests of polynomial growth with polynomially bounded first derivatives, at fixed $N$. The choice of subsequence for the array is immaterial to the bound.

## 4. Fixed angular degrees of the untilted gas

Here all expectations are in the original centered soft gas $\mathbb E_{0,0}$ unless stated otherwise. Write
$$
                 p_k=\sum_i (z_i/\sqrt N)^k,\qquad k\ge1 .
$$
For each fixed $M$, let $\mathcal P_M$ be the space of polynomials in $p_1,\ldots,p_M$ with weighted degree at most $M$, giving $p_k$ weight $k$. We need
$$
      c_M \|P_*\|_{\rm coeff}
         \le \|P_*(p)\|_2 \le \|P_*(p)\|_4
         \le C_M\|P_*\|_{\rm coeff}\qquad (N\text{ sufficiently large}),    \tag{C11}
$$
where the coefficient norm is Euclidean in the monomial basis.

First, the Poincaré inequality of BL Proposition 4.17 gives
$\operatorname{Var}(A)\le a^{-1}\mathbb E\sum_i|\nabla_i A|^2$
for smooth symmetric real functions in this soft model. Apply the finite-ball result first on a ball of radius $L$ for each particle with parameter $a$, then let $L$ grow by dominated convergence at fixed $N$. Polynomial growth of the test and its derivatives is sufficient. Apply this inequality to real and imaginary parts for complex tests.

The single-coordinate variables $w_i=z_i/\sqrt N$ have uniformly bounded moments of every fixed order. Indeed apply integration by parts to the velocity $z|z|^{2k-2}$ in the plane, summing over particles. The divergence is $2k|z|^{2k-2}$ and the pair derivative is bounded by $C_k(|z_i|^{2k-2}+|z_j|^{2k-2})$ by the difference of the two velocities. The confinement contribution is $\sum_i|z_i|^{2k}$. Hence $\mathbb E|z_1|^{2k}\le C_{k,\beta}N\mathbb E|z_1|^{2k-2}$ and
$\mathbb E|w_1|^2=2/(\beta N)+(N-1)/(2N)$. These integrations can be made with radial cutoffs at infinity and by a common smooth velocity flow, which preserves noncollision. Gaussian tails and the velocity difference bound justify the limit.

Since $\mathbb E p_k=0$ by rotation and $\sum_i|\nabla_i p_k|^2\le C_k N^{-1}\sum_i|w_i|^{2k-2}$ has all fixed moments bounded, Poincaré gives uniform moments of every fixed order for $p_k$. In detail, apply it to $|p_k|^\ell$ for $\ell=2,4,8,\ldots$. By Hölder the derivative term is at most $C_\ell(\mathbb E|p_k|^{2\ell})^{1-1/\ell}$ and the squared mean is bounded by the previous step. This proves the upper bound in (C11).

For the lower bound choose a radial smooth cutoff $\chi$ equal to one on a sufficiently large disk and zero outside twice that disk, with $0\le\chi\le1$. For $1\le j\le M$ use the real two-dimensional velocity, written as a complex number,
$$
            U_j(z)=N^{-1/2}\chi(w)\bar w^{\,j-1},\qquad w=z/\sqrt N ,
$$
and let $D_j$ differentiate all particles along this velocity. For the Hamiltonian $H_N$ of the problem set
$S_j=\beta D_jH_N-\sum_i\operatorname{div}U_j(z_i)$.
Then $\mathbb E D_j A=\mathbb E A S_j$ and
$$
                        \mathbb E S_j^2=\mathbb E D_j S_j=O(1).
$$
Indeed $\|\nabla^l U_j\|_\infty=O(N^{-(l+1)/2})$ for $0\le l\le2$. Each pair second derivative along the flow is $O(N^{-2})$, using the Lipschitz bounds for the velocity and the acceleration $(\nabla U_j) U_j$. The confinement second derivative per particle is $O(1/N)$ using the support. Differentiating the divergence costs $O(N^{-2})$ per particle. These bounds justify the flow identities also at short separations.

Directly
$$
 D_j p_k=\frac{k}{N}\sum_i\chi(w_i)\bar w_i^{\,j-1} w_i^{k-1}.
$$
Each is uniformly bounded, with variance $O(N^{-2})$ by Poincaré. The mean is zero off the diagonal by rotation. The diagonal mean is bounded below for all sufficiently large $N$ by choosing the cutoff disk large enough. This follows from the second moment above, Jensen for the higher even powers and the uniform tail moment bounds. Thus along any subsequence we can further extract $D_j p_k\to c_j\mathbf1_{\{j=k\}}$ in every fixed $L^r$, with $c_j>0$.

If the lower bound in (C11) failed, compactness of the coefficient unit sphere and the upper bound would give a fixed nonzero polynomial $P_*$ tending to zero in $L^2$ along a subsequence. Choose such a polynomial of minimal ordinary degree along the last extracted subsequence, and put $Q=\partial P_*/\partial p_j$. Interpolation gives $\|P_*(p)\|_4\to0$ by the higher moment bounds. Applying the flow identity to $P_*(p)\overline{Q(p)}$ now gives
$$
 \mathbb E (D_jP_*(p))\overline{Q(p)}
    =\mathbb E P_*(p)\overline{Q(p)}S_j
       -\mathbb E P_*(p)D_j\overline{Q(p)}\ \longrightarrow\ 0 .
$$
The left side of this last display is $c_j\mathbb E|Q(p)|^2+o(1)$. Minimality forces every partial derivative to be the zero polynomial, and a nonzero constant cannot tend to zero. This proves (C11).

## 5. The projection disappears

Fix compactly supported smooth $g,f$ and put $A_\epsilon=e^G(F-\mathbb E_{\epsilon,g}F)$, real. Subscripts $m$ on functions below denote angular Fourier components of character $m$ for the common rotation $Z\mapsto e^{i\theta} Z$. For $m\ge1$ fixed and $P_*(p)$ homogeneous of weighted degree $m$ with coefficient norm at most one, we have
$$
              \mathbb E_{0,0} A_0 P_*(p) \longrightarrow 0
                                      \qquad(N\to\infty).            \tag{C12}
$$
Only $(A_\epsilon)_{-m}$ contributes to this pairing in the regularized untilted gas. The function $V(A_\epsilon)_{-m}$ has zero holomorphic projection there. Indeed the projection preserves permutation sign and angular degree. Every antisymmetric entire function is divisible by $V$ by successive division on the collision hyperplanes, and the degree here is strictly smaller than $\deg V$. Use (C2)–(C9) with $g=0$ in the measure, source $(A_\epsilon)_{-m}$ and test $\overline{P_*(p)}$. The estimates hold for this complex source as well. They used only symmetry, smoothness and differentiation of the source times $V$. At fixed $N$ the source and its first derivatives are bounded and converge uniformly as $\epsilon\downarrow0$. Its derivatives are supported, in the differentiated coordinate, in a fixed disk containing the supports of $f,g$ and their rotations. Take $d$ equal to distance from that disk, first truncated, then remove the truncation.

The squared source derivative norm is uniformly bounded after $\epsilon\downarrow0$ as $N\to\infty$. In fact it is bounded by the expectation of a polynomial in the count of that disk times a fixed exponential of the count. Here and below we use the bounded means in [the local estimates](proof.md) and [Bai, Corollary 2.3](https://github.com/wwwbxy123/physics-commons-solutions/blob/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783/PROOF.md) for all fixed exponential parameters. The normalization $\mathbb E_{0,0}e^G$ is bounded below by Jensen. The angular projection preserves the support statement in the differentiated coordinate and satisfies the same estimate by averaging. On the test side we have
$$
                \mathbb E_{0,0}\sum_i e^{-2\eta d(z_i)}
                       |d_i\overline{P_*(p)}|^2\longrightarrow0 .
$$
Inside each fixed disk each squared derivative is bounded by $C/N$ times a fixed polynomial in the absolute values of the power sums for all large $N$. Use the bounded second count moment and §4. Outside that disk use the exponential factor and the bounded expected full derivative energy from §4 and the polynomial chain rule. Let the disk grow. The pairing estimate after (C9) proves (C12).

We claim
$$
       \lim_{N\to\infty}\limsup_{\epsilon\downarrow0}\|\Pi(VB)\|=0 .
                                                                    \tag{C13}
$$
By antisymmetry and holomorphic division it is sufficient to pair $VB$ with $Vq$ where $q$ is any symmetric entire function satisfying $\mathbb E_{\epsilon,g}|q|^2\le1$. Put $Z_{\epsilon,g}=\mathbb E_{\epsilon,0}e^G$. The pairing is
$\mathbb E_{\epsilon,0}A_\epsilon\bar q/Z_{\epsilon,g}$.
All uniform assertions below take $\epsilon\downarrow0$ before $N\to\infty$. The normalizers and their inverses are bounded in this order.

At fixed $N$ the function $q$ is also square-integrable under the untilted probability by norm comparison. Its angular modes are homogeneous polynomials of nonnegative degree, by restricting its entire series to common rotations. The truncation $q_{\le M}$ to degrees at most $M$ belongs to $\mathcal P_M$ by the fundamental theorem of symmetric polynomials and Newton's identities. Orthogonality in the untilted space gives
$$
 \|q_{\le M}\|_{2,\epsilon,0}^2
   = \mathbb E_{\epsilon,0}q\overline{q_{\le M}}
   \le Z_{\epsilon,g}^{1/2}
      (\mathbb E_{\epsilon,0} e^{-2G})^{1/4}\|q_{\le M}\|_{4,\epsilon,0}.
$$
At each fixed sufficiently large $N$, (C11) continues to hold with slightly enlarged constants for all sufficiently small $\epsilon$ by convergence of the finitely many polynomial moments. Thus the coefficients of $q_{\le M}$ are uniformly bounded for fixed $M$. The pairing with that polynomial tends to zero by (C12), conjugation and centering, since the finite set of coefficient pairings converges as $\epsilon\downarrow0$.

The remaining numerator is bounded by
$$
 Z_{\epsilon,g}^{1/2}
  \left(\mathbb E_{\epsilon,0}e^{-G}
        |A_\epsilon-(A_\epsilon)_{|m|\le M}|^2\right)^{1/2}.
$$
This uses orthogonality of modes under the untilted law. Pointwise the tail of the angular series is at most $C/M$ times the maximum absolute second angular derivative, by two integrations by parts. That derivative is bounded by a fixed polynomial in the count of the support disk times a fixed exponential of the count, with uniformly bounded centering in the specified limits. The same moment bounds as above give $O_{f,g}(M^{-1})$ for the displayed error. Let $M\to\infty$ to conclude (C13).

## 6. Passage to the process

For fixed $g,f,h$ the physical covariance and the expectations in (C9)–(C10) converge as $N\to\infty$ to those of $P_g$ by [bulk convergence](uniqueness.md) and the uniform exponential moments on fixed disks. Equation (C13) removes the projection term. This gives (C1) for smooth compactly supported fields, using truncations of $d$ equal to $d$ on the tested supports. The general field in the statement follows by dominated convergence using the exponential moments on its fixed support and the absolute continuity of the intensity of $P$. Constants in (C1) are independent of that support and of all derivatives of the external field.
