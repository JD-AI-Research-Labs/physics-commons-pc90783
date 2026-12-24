# A pointwise lower bound up to the linear scale at every temperature

Fix $\beta>0$ and $A>0$. Use either ensemble at any [allowed bulk center](bulk.md), and take the particle limit first. For all sufficiently large $R$ and every integer $j$ with $q=|j-R^2|\le A R$,
$$
 \liminf_{N\to\infty} P(X(D_R)=j)
           \ \ge\ \frac{c_{\beta,A}}{\sqrt R}
                           \exp(-C_{\beta,A}q^2/R).                 \tag{Q1}
$$
This extends the compact-range lower bound in [the local limit theorem](local.md) to the moderate and linear scales. The constant in the exponent here is an estimate. For $0<\beta\le2$ and $\sqrt R\ll q\ll R$ the more precise result is (P4).

The idea is to move a disk of radius $r=\sqrt j$ to radius $R$ and estimate the transport cost **conditioned on** $X(D_r)=j$. An unconditional relative entropy estimate would lose a factor of order $\sqrt R$ in the exponent. To control this conditioning we use a weighted version of the circle flux argument.

## 1. Weighted flux

Use $Z=X(D_r)$. Take a smooth radial field $V$ of unit outward speed at radius $r$, supported on a ring $||z|-r|\le K$ of fixed width, with derivatives of all fixed orders bounded. We can choose its radial speed as a translate of a fixed profile, and $K$ so large depending on $A$ that
$$
      A\|DV\|_\infty\le1/2,\qquad \|V\|_\infty\le1.
$$
This holds for all large $r$, since the tangential derivative of a radial unit vector decays as the reciprocal radius. As in (P5), write $L=L_V$ and $J=\beta LH_N-X(\operatorname{div}V)$. The proof of (P6) applies with this fixed width. In particular
$$
      \|J\|_2\le C\sqrt r,\qquad \|LJ\|_1\le Cr .                  \tag{Q2}
$$

Consider a nonnegative smooth weight $W$ on configurations off the diagonals. It suffices here to consider weights bounded at fixed $N,r$ with bounded derivative along the simultaneous flow at fixed $N,r$. Suppose
$$
                    \|W\|_2\le C,\qquad \|LW\|_1\le C\sqrt r.       \tag{Q3}
$$
We also require a bound on changing one point near the counting circle. Cover it by $O(r)$ unit squares with centers $p$. For a configuration $\zeta$ of the other points and $y,y'\in D_4(p)$ assume
$$
  |W(\zeta+\delta_y)-W(\zeta+\delta_{y'})|
            \le C r^{-1/2} M_p(\zeta),\qquad
  \mathbb E\sum_{x\in X\cap D_4(p)}M_p(X-\delta_x)\le C,         \tag{Q4}
$$
where $M_p\ge0$. We use symmetric weights and omit the collision sets. All bounds are uniform for large $N$ at each $r$.

Under these conditions
$$
              \limsup_N\sup_k \mathbb E[W\mathbf1_{\{Z=k\}}]
                            \le C/\sqrt r .                       \tag{Q5}
$$
Indeed, let $a_k^W$ be the flux of (P5) with density multiplied by $W$. By integration along the flow,
$$
                a_k^W=\mathbb E[(JW-LW)\mathbf1_{\{Z\le k\}}],
                \qquad |a_k^W|\le C\sqrt r.
$$
One can first insert a smooth cutoff at pair distances below $\epsilon$, equal to one beyond $2\epsilon$ for each pair. The simultaneous derivative on each transition is bounded at fixed $N,r$ by Lipschitz continuity of $V$ and vanishes in the limit almost everywhere. Dominated convergence removes the cutoff from both the ordinary and the surface integrals. This justifies the identity without separate bounds on individual coordinate derivatives at collisions.

Write $b_k=\mathbb E[W\mathbf1_{\{Z=k\}}]$ at finite $N$. For fixed $0<\delta<1$ we claim
$$
 \left|a_k^W-2r b_k\right|
       \le C_\delta\sqrt r+C\delta^\tau r (b_k+b_{k+1})+o_N(1)
           \qquad\big(\tau=\min(1,\beta)\big).                   \tag{Q6}
$$
Here the error tends to zero at fixed $r,\delta$, uniformly in $k$. For $x$ on the circle in a square centered at $p$, let $x'=x+u x/r$ for $0<u<\delta$. Freeze the other particles $\zeta$ as in [the conditional density bound](rings.md), and write $P(y)$ for the remaining one-particle factor and $W(y)=W(\zeta+\delta_y)$. Then
$$
  |W(x)P(x)-W(x')P(x')|
   \le C\delta^\tau\int_{D_2(x)} WP
        + C r^{-1/2} M_p(\zeta)\int_{D_2(x)}P .
$$
Indeed, first freeze the weight at $x$ and use the Hölder bound for $P$. Replace $W(x)$ by $W(y)$ under the integral with (Q4), and use $P(x')\le C\int_{D_2(x)}P$ for the remaining difference of weights.

Integrate as in (P7), averaging over $u$, with $k$ of the other points in the disk. The last term costs $O(\sqrt r)$ after summing particles and squares by (Q4). For the first term the relevant arc lengths are bounded, so its contribution is at most
$$
 C\delta^\tau\mathbb E[W(\mathbf1_{\{Z=k\}}+\mathbf1_{\{Z=k+1\}})
                           X(\{||z|-r|\le2\})].
$$
The thick count has limiting mean $O(r)$ and variance $O(r)$ by the annulus estimate following [(T5)](rings.md). Its centered contribution is $O(\sqrt r)$ by (Q3). At the translated point $x'$ the comparison quantity is the expectation with $W\mathbf1_{\{Z=k\}}$ of the count on $r<|z|<r+\delta$ weighted by $r/(\delta |z|)$. Its limiting mean before multiplication by $W\mathbf1_{\{Z=k\}}$ is $2r$, and its variance is $O(r/\delta)$. Another application of (Q3) gives (Q6). These statements on means and upper bounds on variances hold along every subsequence by the moment estimates, without taking any point-process limit of the weight itself.

Choose $\delta$ small enough to absorb the term $2C\delta^\tau r\sup_k b_k$ after taking the supremum. This proves (Q5).

## 2. The weights of the transport

For $|s|\le A$ put $T_s(z)=z+sV(z)$, applied to all particles. Both $T_s$ and its inverse are uniformly Lipschitz. Define the log cost
$$
 \Lambda_s=\beta(H_N\circ T_s-H_N)
                 -\sum_i\log\det(I+sDV(z_i)).
$$
Thus $\Lambda'_0=J$. Write $B_s=\Lambda''_s$. We claim that (Q3) and (Q4) hold uniformly for
$$
        W_1=(1+J^2/r)^{1/2},\qquad
        W_{2,s}=(1+B_s^2/r^2)^{1/2}.                             \tag{Q7}
$$
For $W_1$ condition (Q3) follows from (Q2). We give details for both weights in (Q4), and for the derivative needed for $W_{2,s}$.

Use $g(z)=-\log|z|$ as in [the field estimates](linear.md). In formulas with an absolute particle coordinate we retain the original confinement $|z|^2/2$, translating the support of $V$ to the tested center. The pair part of $B_s/\beta$ is a sum over unordered pairs of
$$
      D^2g(d+s h)[h,h],\qquad d=x-y,\quad h=V(x)-V(y).
$$
Its simultaneous derivative under $L$ is
$$
      D^3g(d+s h)[h+s k,h,h]+2D^2g(d+s h)[k,h],
          \qquad k=DV(x)V(x)-DV(y)V(y).
$$
The remaining terms of $B_s$ and $LB_s$ are sums of bounded one-body functions supported on the ring, by the quadratic confinement and uniform bounds on $(I+sDV)^{-1}$. These formulas also show boundedness at fixed $N,r$ of the two weights and their flow derivatives. In the first derivative $J$ the confinement gradient on the ring can be large for a moving center, and is combined with the remote background below.

For clarity fix $D>20(1+A+K)$ and a smooth radial cutoff $\chi_p$ zero on $D_D(p)$ and one off $D_{2D}(p)$, with derivatives at scale $D$. For any particle configuration $\zeta$ use the remote potential
$$
             H_p^\zeta(z)= g*(\chi_p\zeta)(z)+|z|^2/2.
$$
The suprema of its first three derivatives on $D_{D/2}(p)$ have bounded $L^a$ norms for every fixed finite $a$ under the original gas. Indeed, apply [(15)](linear.md) at scale $D$ to the centered measure, using local moments of corresponding order as in [(P6)](local.md). The uniform background potential cancels the confinement gradient exactly inside the original disk. The remaining potential of the smooth compactly supported local background has bounded derivatives by integrating derivatives onto the cutoff down to an integrable first derivative of $g$. This explains the uniformity in the center.

Now take
$$
 M_p(\zeta)=1+\zeta(D_{2D}(p))
       +\sum_{i=1}^3 \sup_{D_{D/2}(p)}|D^i H_p^\zeta|
       +\int_{\operatorname{supp} V}\frac{d\zeta(y)}{1+|y-p|^2}.
$$
Each term for $\zeta=X$ has uniformly bounded $L^a$ norm for fixed $a$. For the last term sum the unit-square count bounds over dyadic distances, with $O(t)$ squares in a shell from $t$ to $2t$ along a fixed-width ring for $t\ge1$. Removing a point of $D_4(p)$ leaves the potential unchanged and can only decrease the other terms. Hence the expectation in (Q4) is bounded by Cauchy–Schwarz with the local count.

To verify the first inequality in (Q4) it suffices to bound the oscillation of $J$ and of $B_s$ on moving one marked point $x\in D_4(p)$ by $C M_p(\zeta)$. Pairs with the other point $y$ weighted by $1-\chi_p(y)$ cost a constant per pair, using $|h|,|k|\le C|d|$ and $|d+s h|\ge|d|/2$. For the remote part of $J$ combine the term with $V(x)$ and the confinement into
$\beta V(x)\cdot\nabla H_p^\zeta(x)$. The other remote term contains $\nabla g(x-y)\cdot V(y)$. Its **difference** between two positions of $x$ costs at most $C |y-p|^{-2}$ for each $y$ in the support of $V$. This is precisely why (Q4) uses oscillation. For the remote part of $B_s$, first set $V(y)=0$ in the pair expression. Summing now uses the Hessian of the remote potential at $x+sV(x)$, bounded as above. Restoring $V(y)$ changes a term only if $y$ is in the support of $V$, and by at most $C|y-p|^{-2}$. These estimates give (Q4) for (Q7) since $u\mapsto(1+u^2)^{1/2}$ is one-Lipschitz.

Finally,
$$
           \|B_s\|_2+\|LB_s\|_2\le Cr                           \tag{Q8}
$$
by the same remote and local estimates. In detail, assign the pair expressions to moving endpoints. For an endpoint in the support of $V$ use the expression with the other endpoint's velocity and acceleration set to zero for the remote part only, with cutoff $\chi_p$ based on the endpoint's unit square. These terms sum using the second and third derivatives of the remote potential at $x+sV(x)$, with the bounded background Hessian correction if needed. If just one endpoint is in the support, the remaining terms have bounded separation and the original pair expressions are bounded. For pairs with both endpoints in the support, subtract both assigned remote terms. The difference is bounded by $C/(1+|x-y|^2)$, using boundedness at short distance and the derivative formulas at long distance. Hence the absolute value after summation is bounded by a constant times $\sum_p X(Q_p) M_p(X)$ on the $O(r)$ unit squares $Q_p$ covering the support. Hölder with fourth moments gives (Q8), proving (Q3) also for $W_{2,s}$.

## 3. Conditioning on the central integer

Set $\lambda=R-r$, so $|\lambda|\le q/R\le A$. Since the radial map $T_\lambda$ preserves the testing center and is strictly increasing in radius, it sends $D_r$ onto $D_R$. It is the identity outside a bulk region, so the change of variables applies also for the hard wall. Consequently
$$
      P(X(D_R)=j)=\mathbb E[\mathbf1_{\{Z=j\}}e^{-\Lambda_\lambda}].
$$
By the strictly positive local limits in [(P2)](local.md), $\liminf_N P(Z=j)\ge c/\sqrt r$ since $j=r^2$. Apply (Q5) with (Q7). The estimates for $W_{2,s}$ are uniform in $|s|\le A$, since the only finite-$N$ errors in (Q6) came from unweighted count moments. Thus, for all sufficiently large $N$,
$$
     \mathbb E[|J|\mid Z=j]\le C\sqrt r,\qquad
     \sup_{|s|\le A}\mathbb E[|B_s|\mid Z=j]\le Cr .
$$
Taylor's formula along the displacement gives
$$
 \mathbb E[\Lambda_\lambda\mid Z=j]
       \le C(|\lambda|\sqrt r+\lambda^2r)
       \le C'(1+q^2/R).
$$
Conditional Jensen and the lower bound on $P(Z=j)$ prove (Q1). In particular no factor growing like $\log R$ is needed in the exponent.
