# A coercivity estimate past inverse temperature two

We work in the centered finite soft gas. We give constants $\delta>0,\eta>0,C<\infty$ independent of $N$ for the following result. They are qualitative. In particular we do not assert that this method works up to any specified inverse temperature above two.

Take $2\le\beta\le2+\delta$ and a smooth compactly supported real one-body field $g$ of supremum norm at most one. Use the regularized shifted equation [(C2)](covariance.md) with $a=\beta/2$, $\gamma=\beta-2$ and
$$
 \Phi_0=a|Z|^2-\gamma\sum_{i<j} l_\epsilon(z_i-z_j),
 \quad l_\epsilon=\log|\cdot|*\psi_\epsilon,\quad
 G=\sum_i g(z_i),\quad \Phi=\Phi_0-G,\quad b_i=e^{-g(z_i)} .
$$
Here $\psi$ is a fixed smooth nonnegative radial mollifier of mass one supported in the unit disk, with $\psi_\epsilon(z)=\epsilon^{-2}\psi(z/\epsilon)$. Recall $V=\prod_{i<j}(z_i-z_j)$, $d_i=\partial_{\bar z_i}$ and $d_i^*=-\partial_{z_i}+\partial_{z_i}\Phi$. Use $L^2(\lambda)$ norms with $d\lambda=K^{-1}e^{-\Phi}dZ$, $K=\int |V|^2e^{-\Phi}dZ$, summing over indices of arrays. Let $\Pi$ project onto the entire holomorphic functions in this space.

**Estimate.** For a smooth symmetric complex test $B$ of at most polynomial growth with its first derivatives, solve
$$
       \sum_i d_i^* v_i=(1-\Pi)(VB),\qquad u_i=d_i\phi,\qquad v_i=b_i u_i
                                                                    \tag{B1}
$$
orthogonally to the kernel in the scalar unknown $\phi$. For any smooth bounded real 1-Lipschitz $d$ on the plane put $m_i=e^{\eta d(z_i)}$. Then for all sufficiently small $\epsilon>0$,
$$
                         \|m u\|\le C\|m Vd B\|.                      \tag{B2}
$$
Here $m$ multiplies component $i$ by $m_i$ and $(d B)_i=d_i B$. The estimate is independent of the derivatives of $g$ and of the bound on $d$.

The difficulty is the **negative** graph term in the differentiated equation. At an isolated collision its full singular coefficient must be kept. A one-coordinate weighted integration by parts removes this term, at the price of an error proportional to $\gamma$ times the inverse square of a second-neighbor distance. To control this error we use permutation sign on the remaining coordinates and a local magnetic kinetic estimate. Radii, cutoff parameters and the smallness of $\gamma$ will be chosen in that order.

## 1. Reduction to a scalar estimate with a distinguished index

For every fixed $N,\epsilon$, (B1) exists. Indeed replace $l_\epsilon$ by $l_L$ at a sufficiently large scale $L=L(N)$ in $\Phi_0$. The negative graph matrix now has norm at most $C\gamma N/L^2$, hence the Levi matrix is at least $a I/2$. Apply the weighted $\bar\partial$ estimate as in (C2). The difference $l_L-l_\epsilon$ is bounded, since both functions are $\log|z|$ outside their smoothing disks. Thus, by equivalence of the norms and forms, including the $b_i$, the scalar gap off the kernel persists with constants allowed here to depend on $N,\epsilon$. The orthogonal solution is smooth by local elliptic regularity and has permutation sign. In particular $u_i$ is antisymmetric in all indices except $i$.

Write
$$
 w=e^{-\Phi_0},\quad d\Lambda_i=b_i\,d\lambda,\quad
 Q_{ij}=\frac{\pi\gamma}{2}\psi_\epsilon(z_i-z_j),\qquad
 n_i(\epsilon)=\#\{j\ne i:|z_j-z_i|\le\epsilon\}.
$$
For a smooth scalar $F$ antisymmetric in all variables other than $i$ consider the form
$$
 \begin{aligned}
 \mathcal B_i(F)={}&e^{-1}\int \left(|d_i F|^2+
                 (a-\sum_{j\ne i} Q_{ij})|F|^2\right)d\Lambda_i\\
    &+\sum_{j\ne i}\int \left(|d_jF|^2-Q_{ij}|F|^2\right)b_j\,d\Lambda_i .
 \end{aligned}                                                        \tag{B3}
$$
We will show, for any fixed $C_*>0$ and sufficiently small $\gamma$ depending on $C_*$,
$$
     \mathcal B_i(F)-C_*\gamma\int n_i(\epsilon)|F|^2d\Lambda_i
                           \ge \tfrac1{2e}\int |F|^2d\Lambda_i .       \tag{B4}
$$
It suffices to prove (B4) for compactly supported $F$. Symmetric smooth compact cutoffs in the whole configuration extend it to smooth functions with $F,dF$ square-integrable at fixed $N,\epsilon$. All the potentials in (B3) and (B4) are bounded at this stage.

Here is the deduction from (B4). Differentiate (B1) by $d_i$ as in (C3), now with graph weights $-Q_{ij}$, and test with $m_i^2 v_i$. As in (C4), at fixed $N,\epsilon,g$ the graph is bounded and the derivative terms with a common compact cutoff first give square-integrability of $d_j v_i$ and $d_j u_i$. Thus one may remove the common cutoff. We take real parts. Set $F_i=m_i u_i$. The on-index derivative and diagonal curvature terms, including the negative graph diagonal, combine to
$$
     \|d_i^*(m_i v_i)\|^2-\|v_i d_i m_i\|^2 .
$$
Indeed the single-variable commutator is $a-\Delta g(z_i)/4-\sum_{j\ne i}Q_{ij}$. Write $d_{i,0}^*$ for the adjoint without $G$. Then $d_i^*(m_i v_i)=b_i d_{i,0}^*F_i$. Consequently
$$
 \|d_i^*(m_i v_i)\|^2
  \ge e^{-1}\int |d_{i,0}^*F_i|^2d\Lambda_i
  =e^{-1}\int\left(|d_i F_i|^2+(a-\sum_{j\ne i}Q_{ij})|F_i|^2\right)d\Lambda_i .
$$
Here $d\Lambda_i$ contains no tilt in coordinate $i$, and the identity follows first for compact cutoffs and then by convergence of the adjoint norms via the same formula on differences of cutoffs.

The derivative terms for $j\ne i$ give $\int b_i b_j|d_j F_i|^2d\lambda$ since $d_i u_j=d_j u_i$. The off-diagonal graph terms for an unordered pair give
$$
 Q_{ij} b_i b_j(m_i^2+m_j^2)\operatorname{Re}(u_i\bar u_j)
    \ge - Q_{ij} b_i b_j (1+C\epsilon^2)(|F_i|^2+|F_j|^2)
$$
pointwise, by $(m_i^2+m_j^2)/(2m_i m_j)\le\cosh(\eta\epsilon)$ on the support, with $0<\eta\le1$. The error is covered by the term with $C_*$ in (B4), as $\epsilon^2Q_{ij}\le C\gamma\mathbf1_{\{|z_i-z_j|\le\epsilon\}}$. The remaining error $\sum_i\|v_i d_i m_i\|^2$ is at most $C\eta^2\sum_i\int|F_i|^2d\Lambda_i$. Take $\eta>0$ small. The source pairing is at most $\|m Vd B\|\|m v\|$, giving (B2).

In particular for arbitrary smooth symmetric complex $B,H$ as above there is the estimate
$$
 \left|\int |V|^2 B\bar H\,d\lambda-
             \langle\Pi(VB),\Pi(VH)\rangle\right|
              \le C\|m Vd B\|\,\|m^{-1}Vd H\|,                    \tag{B5}
$$
by testing (B1) against $VH$. The inner product is linear in its first argument. One may center the observables in the physical law. No rotation condition is needed for (B5), and the projection term is retained.

## 2. A one-coordinate estimate

We give details of the local cancellation and the estimates left after using it. In this section let $0<d\le1$ denote a radius, unrelated to the distance function above. Use $0<\lambda_*<1/256$ as an inner radius fraction, $h=\lambda_* d$, and $\epsilon<h/4$. We take $1\le a\le2$ and $0\le\gamma\le1/4$, decreasing the latter upper bound by an absolute constant when necessary. In the complex variable $z$, with $r=|z|$, consider
$$
   W(r)=\exp(\gamma l_\epsilon(r)-a r^2),\qquad
   Q(r)=\frac{\gamma}{4}\Delta l_\epsilon(r)=\frac{\pi\gamma}{2}\psi_\epsilon(r).
$$
We have $0\le r l_\epsilon'(r)\le1$ by the radial mass formula. For a smooth complex $f$ on the disk of radius $d/3$ write $f=\sum_{n\in\mathbb Z} f_n(r)e^{in\theta}$. The unmodified energy is
$$
        \int_{r<d/3}|\bar\partial f|^2 W\,dz
             =\frac{\pi}2\sum_n\int_0^{d/3}
                                |f_n'-n f_n/r|^2 rW\,dr
$$
Define $\mathcal A(f)$ by a single change in the sum on the right. In the zero mode on $r<h$ replace $f_0'$ by $f_0'+\gamma l_\epsilon' f_0$. Write $\mathcal A_{\rm in}$ for its restriction to $r<h$. We will use
$$
 \int_{r<h} (|\bar\partial f|^2-Q|f|^2)W\,dz
 \ge \tfrac14\mathcal A_{\rm in}(f)
            -C\gamma h^{-2}\int_{r<h}|f|^2W\,dz .                  \tag{B6}
$$

For $n\ne0$ and $u$ equal to $f_n$ times a smooth radial cutoff supported below $d/3$,
$$
 \int |u'-nu/r|^2 rW\,dr
    =\int \left(|u'|^2+(n^2+n r W'/W)|u|^2/r^2\right)rW\,dr .
$$
There is no endpoint term since $f_n(0)=0$. Here $|r W'/W|\le1/2$. Taking a cutoff equal to one for $r<h/2$ and supported in $r<h$ proves (B6) for the nonzero modes, since $Q(r)\le C\gamma/r^2$ and $\gamma$ is small enough.

In the zero mode write $u=f_0$ and $l=l_\epsilon$. For $h/2\le t\le h$ direct integration by parts gives
$$
 \begin{aligned}
 \int_0^t (|u'|^2-\gamma\Delta l\,|u|^2)rW\,dr
      &=\int_0^t |u'+\gamma l'u|^2rW\,dr\\
      &\quad-\gamma t l'(t)|u(t)|^2 W(t)
             -2a\gamma\int_0^t r l' |u|^2 rW\,dr .
 \end{aligned}
$$
This has precisely the coefficient in (B6) after multiplication by $\pi/2$. On $t<r<h$ there is no potential $Q$, and $|u'|^2\ge\tfrac12|u'+\gamma l'u|^2-4\gamma^2 h^{-2}|u|^2$. Average the identity uniformly in $t\in[h/2,h]$ to bound the endpoint cost by $C\gamma h^{-2}\int_{h/2}^h |u|^2 rW\,dr$. This proves (B6).

Two additional bounds, uniform even as $\lambda_*$ becomes small, are
$$
 \begin{aligned}
 &d^{-2}\int_{r<d/8}|f|^2W\,dz
    +\int_{h<r<d/64}\frac{|f|^2 W}{r^2(1+\log(d/r))^2}\,dz\\
 &\hspace{20mm}\le C\left(\mathcal A(f)+
                    d^{-2}\int_{d/8<r<d/4}|f|^2 W\,dz\right).
 \end{aligned}                                                       \tag{B7}
$$
For nonzero modes use the preceding cutoff identity with the cutoff equal to one on $r\le d/8$ and zero beyond $d/4$, with derivative $O(1/d)$. For the zero mode in the first integral set
$$
       v(r)=f_0(r)e^{\gamma l(\min(r,h))},\qquad
       P(r)=W(r)e^{-2\gamma l(\min(r,h))}.
$$
Then $|v|^2P=|f_0|^2W$ and $\int |v'|^2rP\,dr$ uses exactly the modified derivative. For $r\le t\le d/4$ one has $P(r)/P(t)\le C(t/r)^\gamma$ by $0\le r l'\le1$, splitting at $h$ if needed. Thus
$$
 |v(r)|^2P(r)\le C(t/r)^\gamma |v(t)|^2P(t)
             + C(t/r)^{1/2}\int_r^t |v'|^2 s P(s)\,ds,
$$
by Cauchy–Schwarz and $\int_r^t(s/r)^\gamma ds/s\le 2(t/r)^{1/2}$. Integrate against $r\,dr/d^2$ on $r<d/8$ and average $t$ in $[d/8,d/4]$.

For the other integral put $u=\log(d/r)$, $H(u)=f_0(de^{-u})$ and $p(u)=e^{\gamma l(de^{-u})}$, which is nonincreasing. The factor $e^{-a r^2}$ is comparable to one here. From $\alpha\in[\log4,\log8]$ up to $U=\log(d/h)$, integrate using $-(p/(1+u))'\ge p/(1+u)^2$ to obtain
$$
 \int_\alpha^U |H|^2\frac{p}{(1+u)^2}\,du
      \le C |H(\alpha)|^2p(\alpha)+C\int_\alpha^U |H'|^2p\,du .
$$
Indeed the cross term is bounded by twice the geometric mean of the left integral and the derivative integral. Average $\alpha$ in this fixed interval. The derivative integral only uses $r\ge h$ where the zero mode is unchanged. This proves (B7).

## 3. Separating isolated pairs

Fix the marked index $i$ and use distances $r_j=|z_j-z_i|$ for $j\ne i$. Denote their two smallest values by $r_{(1)},r_{(2)}$, setting missing distances to infinity. Take
$$
      K_0=8/\lambda_*,\qquad \epsilon<1/(4K_0),\qquad b=K_0\epsilon .
$$
Here $b$ is a radius, distinct from the coefficients $b_i$. Let $N_b=\#\{j\ne i:r_j\le b\}$ and introduce
$$
 H(Z)=
 \begin{cases}
     N_b/b^2, &r_{(2)}\le b,\\
     1/\min(1,r_{(2)})^2, &r_{(2)}> b .
 \end{cases}
 \quad
 \mathcal H=\int H|F|^2\,d\Lambda_i,\qquad
 \mathcal M=\int |F|^2\,d\Lambda_i .                               \tag{B8}
$$
In particular $H\ge 1$ and $H\ge n_i(\epsilon)$.

For the term indexed by $j\ne i$ in (B3) freeze all variables except $z_j$. Set
$$
                    d_j'=\min(1,\min_{k\ne i,j} r_k).
$$
If $d_j'>b$, use (B6) centered at $z_i$ with $d=d_j'$. Indeed the conditional measure $b_jd\Lambda_i$ in that variable is a constant times $W(r_j)$ times the squared modulus of a nonvanishing holomorphic function on $r_j<d/3$. The tilt in that variable has disappeared. Each other interaction is harmonic there because the other distances exceed $\epsilon$ and $l_\epsilon$ is logarithmic there. The recentering of the quadratic weight contributes a harmonic linear term. Absorb the holomorphic factor in $F$ to form $f$ in (B6) and (B7), retaining the constant in the integrals. This preserves the $\bar\partial$ norm with the transformed weight.

Define $\mathcal A_j$ by modifying the integral $\int |d_jF|^2 b_jd\Lambda_i$ just in this core $r_j<\lambda_*d_j'$ when $d_j'>b$, using the zero-mode modification in §2 in the indicated holomorphic gauge. Elsewhere, including the case $d_j'\le b$, leave the derivative unchanged. Set $\mathcal A=\sum_{j\ne i}\mathcal A_j$. The choice of holomorphic phase is immaterial. The formulas can be made measurable, for instance by choosing the holomorphic multiplier real positive at the center. On the core $j$ is the unique nearest unmarked particle and $d_j'=\min(1,r_{(2)})$. Thus the total cost of the errors in (B6) is bounded by $C_{\lambda_*}\gamma\mathcal H$. If $d_j'\le b$ and $Q_{ij}\ne0$ then $r_{(2)}\le b$, and summing the unremoved potentials also costs at most $C_{\lambda_*}\gamma\mathcal H$ since $Q_{ij}\le C\gamma\epsilon^{-2}\mathbf1_{\{r_j\le\epsilon\}}$.

For the first line of (B3) freeze the unmarked coordinates instead. Around each $z_j$ take
$$
              d_j''=\min(1,\min_{k\ne i,j}|z_k-z_j|).
$$
For $d_j''>(K_0-1)\epsilon$ apply (B6) to the $z_i$ variable centered at $z_j$ with $d=d_j''$. These cores are disjoint, and the same holomorphic reduction applies because $d\Lambda_i$ has no tilt in $z_i$. In the core, $j$ is nearest and $d_j''$ is comparable to $\min(1,r_{(2)})$ by the triangle inequality. If $r_{(2)}\le b$, the lower bound $d_j''>(K_0-1)\epsilon$ alone controls the error by $C_{\lambda_*}\gamma H$ times the squared function. If $d_j''\le(K_0-1)\epsilon$ and $Q_{ij}\ne0$, again $r_{(2)}\le b$. Dropping the remaining nonnegative derivative energies in this coordinate therefore gives
$$
 \mathcal B_i(F)-C_*\gamma\int n_i(\epsilon)|F|^2d\Lambda_i
       \ge e^{-1} a\mathcal M+\tfrac14\mathcal A
                                  -C_{\lambda_*,C_*}\gamma\mathcal H . \tag{B9}
$$
We now prove $\mathcal H\le C(\mathcal A+\mathcal M)$ by choosing a sufficiently small fixed $\lambda_*$. In this proof the constants for the choice of $\lambda_*$ will be independent of that fraction, of $N$ and of $\epsilon$.

## 4. Local magnetic exclusion

Use real two-coordinate gradients and let $J$ denote rotation through $\pi/2$. Define
$$
      D_j=\nabla_{z_j}-i\,\tfrac12 J\nabla_{z_j}\Phi_0,\qquad
      \Psi=w^{1/2}F,\qquad
      d\nu_i=K^{-1}\prod_{l\ne i} e^{g(z_l)}\,dZ .
$$
Thus $|\Psi|^2d\nu_i=|F|^2d\Lambda_i$. Consider a planar disk, square or circular annulus $S$ of size $l$ with fixed shape. We will use annuli with ratio of outer to inner radius fixed. If two unmarked coordinates $z_j,z_k$ lie in $S$, freeze all others. Then for all sufficiently small $\gamma$ depending only on the shape,
$$
  \int_{S^2} (|D_j\Psi|^2+|D_k\Psi|^2)\,dz_j dz_k
          \ge c\,l^{-2}\int_{S^2}|\Psi|^2\,dz_j dz_k .              \tag{B10}
$$
This is a Neumann estimate. There are no boundary restrictions on the function.

Here is a direct proof. Rescale to unit size. Each magnetic potential is the sum of an arbitrary common one-body vector field applied to the coordinate in question and a mutual term bounded by $C\gamma/|z_j-z_k|$, by the radial mass formula. Take a small disk inside the fixed reference shape. Inside that disk choose a center $o_0$ and three points $a_0,b_0,c_0$ equally spaced on a smaller concentric circle. Draw independently uniform points $o,a,b,c$ in sufficiently small fixed neighborhoods of these four respective points. Exchange the positions $(a,b)$ by the following path of straight segments, moving just one point at a time.
$$
         (a,b)\to(o,b)\to(c,b)\to(c,o)\to(c,a)\to(o,a)\to(b,a).
$$
At every step the separation is bounded below by a fixed positive number. Each arm of the three-spoke path is traversed once in each direction, so the common one-body line integral is zero. The remaining magnetic phase has absolute value at most $C\gamma$, hence is at most $\pi/2$ for the chosen small $\gamma$. Integrate the covariant derivative along the path after removing its phase by parallel transport. Antisymmetry of $\Psi$ in the two unmarked positions gives a squared endpoint difference at least $2|\Psi(a,b)|^2$. By Cauchy–Schwarz this is at most a constant times the sum over the six segments of the integrals of the squared magnetic gradients in the linear segment parameter. Averaging the path, each intermediate pair has a uniformly bounded joint density on $S^2$. Indeed the moving point is a convex combination of two independent uniform points with at least one coefficient at least $1/2$, and the stationary point is independent of them. Thus the mass of $|\Psi|^2$ on the product of the two small endpoint disks is controlled by the whole kinetic integral. The ordinary Poincaré inequality on the connected bounded Lipschitz set $S^2$ in unit scale, applied to $|\Psi|$ with $|\nabla|\Psi||\le|D\Psi|$, controls the remaining mass. More explicitly the constant mean of the modulus is controlled by its mass on the endpoint patch and the squared fluctuation about that mean. Scaling back gives (B10).

We use an occupation consequence. A set $S$ may depend on the frozen $z_i$ by translation or dilation with a deterministic size. Write $n_S$ for its unmarked count. Suppose multipliers $\theta_j\ge0$ satisfy $\theta_j\ge c_0>0$ whenever $z_j\in S$ and $n_S\ge2$. Then
$$
 l^{-2}\int n_S\mathbf1_{\{n_S\ge2\}}|F|^2d\Lambda_i
      \le C_{c_0}\sum_{j\ne i}\int_{\{z_j\in S\}}
                           \theta_j^2 |D_j\Psi|^2 d\nu_i .           \tag{B11}
$$
To see this, condition in the integral on the exact subset of unmarked indices in $S$. For subset size $m\ge2$, integrate (B10) for each pair in that subset, freezing the other coordinates, and divide the sum by $m-1$. The two variable tilt factors $e^{g(z_j)+g(z_k)}$ are bounded above and below uniformly, so (B10) holds with these factors at a constant cost. No comparison involving a product over all $m$ is required. The same proof permits extra restrictions on the frozen coordinates outside $S$.

## 5. Kinetic bound for the second-neighbor cost

Fix a small $\xi>0$. Choose a Lipschitz function $\zeta:[0,\infty)\to[0,1]$ equal to one for $r\ge1/64$, zero for $r\le\lambda_*$, and satisfying
$$
          |\zeta'(r)|\le \frac{\xi}{r(1+\log(1/r))}
                 \qquad(\lambda_*<r<1/64).
$$
This is possible with $\lambda_*$ sufficiently small because the integral of the right side diverges at zero. Use
$$
 \theta_j=e^{-r_j}
  \begin{cases}
     1,&d_j'\le b,\\
     \zeta(r_j/d_j'),&d_j'>b ,
  \end{cases}
 \qquad
 \mathcal K=\sum_{j\ne i}\int \theta_j^2|D_j\Psi|^2\,d\nu_i .
$$
Only differentiation in $z_j$ of $\theta_j$ will be used. The parameter $d_j'$ is independent of that variable.

First,
$$
                         \mathcal H\le C(\mathcal K+\mathcal A+\mathcal M).
                                                                    \tag{B12}
$$
For $r_{(2)}\le b$ apply (B11) on the radius-$b$ disk about $z_i$. Every unmarked particle in it then has $d_j'\le b$. For $b<r_{(2)}<1$ and $r_{(1)}\ge r_{(2)}/8$, use the annuli
$$
            2^{-l}/16\le |z-z_i|\le2^{-l},\qquad l=0,1,\ldots .
$$
Whenever two particles are in the same such annulus, the cutoff $\zeta$ for either equals one if used, since their radii differ by a factor at most 16. The two nearest particles are in a common annulus of this list with outer radius at most $2 r_{(2)}$. Summing (B11) costs bounded overlap on the right. Boundary equalities may be ignored as null sets.

In the remaining case $b<r_{(2)}<1$, $r_{(1)}<r_{(2)}/8$, freeze all except the unique nearest particle $j$. For clarity, integrate for each $j$ on the slices $b<d_j'<1$ over $r_j<d_j'/8$. On these slices $r_{(2)}=d_j'$ in the region of integration. The first term of (B7) in the gauge of §3 bounds the cost by $C\mathcal A_j$ after integration, plus the corresponding mass with factor $(d_j')^{-2}$ on $d_j'/8<r_j<d_j'/4$. The measure $b_jd\Lambda_i$ is comparable to $d\Lambda_i$ with a fixed factor. In the new annulus $j$ is still the nearest particle, so this mass summed over $j$ is covered by the preceding comparable-radii case with no multiplicity. For $r_{(2)}\ge1$ simply use $\mathcal M$. This proves (B12).

Next set
$$
                     \mathcal L=\int \sum_{j\ne i}e^{-2r_j}|F|^2d\Lambda_i .
$$
For every fixed sufficiently small $s>0$,
$$
               \mathcal L\le C_s\mathcal M+C s^2(\mathcal K+\mathcal H).
                                                                    \tag{B13}
$$
Impose $b<s$, which holds for all sufficiently small $\epsilon$ after the constants are chosen. On $r_{(2)}\le b$ the count in the radius-$b$ disk costs at most $s^2H$. Subdivide $b<r_j\le s$ into dyadic shells, using shells $s 2^{-l-1}<r_j\le s2^{-l}$ with outer radius above $b$ and including the entire last shell for upper bounds. On $r_{(2)}> b$ use these same shells and count at most one point of radius at most $b$ separately. For shells containing at least two particles, the total integral of the counts is bounded by $C s^2\mathcal K$ by (B11), since every such shell has bounded ratio of radii. For single-occupancy shells at most one point is the nearest. The other occupied shells have outer radii at least $\max(b,r_{(2)})$ and their number is bounded by $C s^2 H$ by a geometric sum, whenever $r_{(2)}\le s$. If $r_{(2)}>s$ there is no second point to count inside. This proves the claimed integrated bound for the inner part.

Outside radius $s$ use squares of side $s/10$ on a translated grid centered at $z_i$, including every square meeting that exterior. All radii in one such square differ by a factor at most two and $e^{-2r_j}$ is comparable throughout. For a multiply occupied square use (B10) and the pair summation in (B11) with the weight $e^{-2r_j}$, comparable to a constant on that square and equal to $\theta_j^2$ there on this event. This costs $C s^2\mathcal K$ after summing. The total weight of singly occupied squares is bounded by $C_s$ by summability of the exponential. This proves (B13).

## 6. Controlling the kinetic term

We show
$$
          \mathcal K\le C(\mathcal A+\mathcal L)+C\xi^2(\mathcal A+\mathcal H).
                                                                    \tag{B14}
$$
The crucial point is that $\theta_j$ vanishes on the core where the zero-mode derivative was modified. In the $z_j$ variable write $D_j=(D_{j,x},D_{j,y})$. The identities
$$
 (D_{j,x}+iD_{j,y})(w^{1/2}f)=2w^{1/2}d_j f,\qquad
 \int |D_j(w^{1/2}f)|^2\,dz_j
    =4\int |d_j f|^2 w\,dz_j
                +\int \tfrac12\Delta_j\Phi_0\, |f|^2 w\,dz_j
$$
follow by direct multiplication and integration by parts for compactly supported $f$. Here $\Delta_j$ is the real planar Laplacian. Since $\gamma\ge0$, $\Delta_j\Phi_0\le4a$. Apply these formulas to $f=\theta_j F$ with the other variables frozen, using smooth approximation in that variable. In integrating over the remaining variables use $b_jd\nu_i$, whose density does not depend on $z_j$. This measure and $d\nu_i$ are comparable. The product rule then gives
$$
 \mathcal K\le C(\mathcal A+\mathcal L)+
  C\xi^2\sum_{j\ne i}
   \int_{\substack{d_j'>b\\ \lambda_* d_j'<r_j<d_j'/64}}
      \frac{|F|^2}{r_j^2(1+\log(d_j'/r_j))^2}\,d\Lambda_i .
$$
Indeed, the derivative of the factor $e^{-r_j}$ is covered by $\mathcal L$, the differentiated $\zeta$ gives the last integral, and $\theta_j d_j F$ is controlled in the original derivative region of $\mathcal A_j$. For the last sum apply the second term of (B7) in the same gauge as in §3. The comparison annulus $d_j'/8<r_j<d_j'/4$ again makes $j$ the unique nearest particle, with $(d_j')^{-2}=H$ there since $d_j'>b$. Thus the sum is bounded by $C(\mathcal A+\mathcal H)$ including the case $d_j'=1$. This proves (B14).

To close the bounds, all constants multiplying $\mathcal K$ and $\mathcal H$ in (B12)–(B14), apart from the displayed small factors, can be taken independent of $s,\xi,\lambda_*,\epsilon,N$ and of sufficiently small $\gamma$. In particular the constants in (B11) only use the fixed shapes of a disk, two annuli of ratios 2 and 16, and a square. Choose $s,\xi$ sufficiently small so that after inserting (B12) and (B13) in (B14) the total coefficient on $\mathcal K$ on the right is at most $1/2$. Fix $\lambda_*$ sufficiently small for the cutoff and require $K_0\epsilon<s$. We get
$$
                \mathcal K+\mathcal H\le C'(\mathcal A+\mathcal M).
$$
Finally fix $C_*$ as needed in §1 and take $\gamma$ sufficiently small that
$C_{\lambda_*,C_*}\gamma C'\le\min(1/4,1/(2e))$
in (B9). Since $a\ge1$, this proves (B4), and hence (B2) and (B5). All estimates used positive regularization scale. There was no passage to a singular adjoint at a collision.
