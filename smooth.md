# A uniform approximation by scores for smooth statistics

Fix $\beta>0$ in [either ensemble](bulk.md), with intensity $\rho=1/\pi$ in the particle limit. For a real smooth compactly supported test $F$, write
$$
     Z(F)=X(F)-\rho\int F,\qquad
     J(v)=\beta L_v H_N-X(\operatorname{div}v),\qquad
     D(F)=J(\nabla F)-2\beta Z(F).
$$
Take $F(x)=f(x/l)$ with $f$ fixed and $l\to\infty$ after the particle limit, in recentered coordinates. We claim
$$
             \lim_{l\to\infty}\limsup_{N\to\infty}
                         \mathbb E |D(F)|^2=0.                     \tag{Sm1}
$$
This strengthens (26) at the level of random variables. It also permits a transfer to smoothly counted disks even with a transition width growing arbitrarily slowly compared with the radius, in [the boundary application](smooth-edge.md). For earlier Gaussian limits of smooth statistics see [Serfaty, Theorem 3 and Corollary 2.3](https://arxiv.org/pdf/2003.11704). We give a proof for both ensembles using the [variational identity](stress.md). There is no uniqueness assumption.

## 1. Moment estimates

Use [the field bounds and notation](linear.md), with no tilt. All estimates at any fixed $l$ hold for $N$ sufficiently large. We may assume the support of $f$ is in the unit disk by changing $l$ by a fixed factor. For $v=\nabla F$ one has
$$
  L_v H_N=A_v+2Z(F),\qquad D(F)=\beta A_v-X(\Delta F)               \tag{Sm2}
$$
by (16). We record the fourth moment form of (26),
$$
      \|Z(F)\|_4\le C_f\log(2l)\qquad(l\ge1).                       \tag{Sm3}
$$
Here and below the constant is bounded by a constant times a finite sum of suprema of fixed derivatives of $f$ including order zero. The same bounds hold uniformly at centers within any fixed distance of the observation center, with the finite-system threshold allowed to depend on this distance. In estimating $\|A_v\|_4$ in the proof of (26) replace every fourth moment of a local count or integrated absolute field by an eighth moment, available by [sign.md](sign.md). In particular (15) holds in every fixed finite moment by the proof there. The term $X(\Delta F)$ is bounded in fourth moment by summing unit-square counts with weight $O(l^{-2})$.

To bound $J$ use integration by parts at finite $N$,
$$
        \mathbb E J(v)^4=3\mathbb E[J(v)^2 L_v J(v)] .
$$
The differentiated pair terms are bounded near the collision sets by the Lipschitz bound and its version for the acceleration, justifying the identity by exclusion of small tubes or by the smooth flow. We have $\|L_vJ(v)\|_2=O(1)$. For clarity, $L_vJ(v)$ consists of a divergence derivative bounded by $C l^{-4}$ per point, confinement and pair Hessians multiplied by $\beta$, and $\beta L_{Dv\,v}H_N$. For the Hessians use the last paragraph before “Transfer and signs” in [sign.md](sign.md). The nearby bound is $Cl^{-4}X(D_{8l})^2$ and the remote bound uses (15) in fourth moment together with the fourth moment of $l^{-2}X(D_l)$. For the acceleration put $w=Dv\,v$. The $A_w$ estimate in (18), in second moment as in (26), costs $O(l^{-2}\log(2l))$, since $w$ has size $O(l^{-3})$ with derivatives at scale $l$. The integral of $w\cdot\nabla H$ in (16) costs $O(l^{-1})$ in second moment by (3). Thus Cauchy–Schwarz bounds $\|J(v)\|_4$ by a constant. These estimates give (Sm3), with the asserted seminorm control by homogeneity.

## 2. Localization of the signed pair integral

For a fixed dyadic $M\ge1$ put
$$
 A_v^{M}=\tfrac12\iint_{x\ne y}\chi((x-y)/M)
       \nabla g(x-y)\cdot(v(x)-v(y))\,d\sigma(x)d\sigma(y),
$$
using a smooth radial cutoff equal to one up to radius one and zero after radius two, and $\sigma=X-b$ from (16). We have
$$
 \limsup_N\|A_v-A_v^M\|_2
    \le C_f\big(M^{-2}\log^2(2M)+l^{-1}\log(2l)\big)
                                      \qquad(l\ge 4M).              \tag{Sm4}
$$
Insert the two cutoffs on the individual positions from the proof of (18), equal to one up to $4l$ and supported up to $8l$. Within this truncation use the dyadic separation shells of that proof, now with $s\ge M$, $s\le16l$. Partition the two positions smoothly into squares of scale $s$ with bounded overlap. Only $O((l/s)^2)$ ordered pairs of squares can contribute, adjusting a fixed constant when $s>l$. In their rescaled unit coordinates the shell kernel has all fixed derivatives bounded by $C_f l^{-2}$. Indeed the first derivative of $v$ is $O(l^{-2})$, and the kernel has a factor of the velocity difference divided by the separation.

On one such pair of squares expand the smooth localized kernel as a Fourier series on a larger product box, inserting fixed smooth one-variable cutoffs equal to one on the two original supports and supported in the larger boxes. By integration by parts the coefficients are bounded by $C_{f,n}l^{-2}(1+|p|+|q|)^{-n}$ in the two integer frequencies $p,q$, for arbitrarily large fixed $n$. Each tensor product integrates to a product of two statistics of (Sm3), with fourth norm bounds $C(1+|p|)^j\log(2s)$ and $C(1+|q|)^j\log(2s)$ for a fixed $j$. The shell avoids the diagonal, so the full product measure including self-pairs may be used. Choose $n>2j+5$ and apply Hölder and the triangle inequality. The shell costs $O(s^{-2}\log^2(2s))$ in second norm. Summation gives the first term of (Sm4).

Outside the individual cutoffs the integral is $\int v\cdot\nabla H_e\,d\sigma$ as in (18). The random smooth function $l v\cdot\nabla H_e$ in coordinates scaled by $l$ has all fixed derivative suprema bounded in fourth norm by (15). Use the same Fourier expansion on one box. The coefficients now have fourth norms $O_{f,n}((1+|p|)^{-n})$ by integration by parts, and the statistics multiplying them obey (Sm3). Hölder therefore gives the second term of (Sm4), including the factor $l^{-1}$. These Fourier bounds are direct at fixed finite $N$, with thresholds depending only on the scales and the bulk margin. In particular no independence of the random coefficients is required.

## 3. Excluding a coherent contribution at bounded separations

First pass to a particle limit at fixed $l$ and $M$. The second moments of $A_v^M$ pass by the local count bounds, simplicity of the limit and the bounded kernel away from its removable integration ambiguity at the diagonal. More explicitly, on converging simple configurations, in any compact box with no point on the boundary, the finitely many distinct particles match up and their minimum separation stays positive. The background integrals converge by bounded convergence. Thus it suffices to show
$$
      \lim_{M\to\infty}\limsup_{l\to\infty}
                       \sup_P\|A_v^M\|_{L^2(P)}=0,                \tag{Sm5}
$$
where $P$ ranges over all the bulk limits. We give details of the order of the two limits.

Write $T(b)=bb^\top/|b|^2$ for $b\ne0$, $T(0)=0$. For fixed $M$, Taylor expansion of the velocity gives
$$
 A_v^M=-\frac1{2l^2}\iint_{x\ne y}\chi((x-y)/M)
            \big[D^2 f(x/l):T(x-y)\big]\,dZ(x)dZ(y)+o_{L^2}(1)
$$
uniformly in $P$. The error is bounded by $C_{f,M}l^{-3}$ per pair in a fixed range with one endpoint in $D_{l+2M}$. Sum over unit squares using fourth moments of their counts. Here $Z=X-\rho\,dx$ and the colon means the sum of entrywise products. Take a nonnegative smooth unit-mass bump $\phi$ on the unit disk and define
$$
  T_M(X)=\iint_{x\ne y}\phi(x)\chi((x-y)/M)
                               T(x-y)\,dZ(x)dZ(y).
$$
For translations $\tau_u$ recentering at $u$ the last display for $A_v^M$ becomes
$$
  -\tfrac12\int D^2 f(z):T_M(\tau_{lz}X)\,dz+o_{L^2}(1).             \tag{Sm6}
$$
Indeed replacing $D^2 f(x/l)$ by its average with those translates costs $O_f(l^{-1})$ in the bracket, which is negligible as above.

Consider a sequence $l\to\infty$ of scales, laws $P_l$ and arbitrary events $E_l$ with $P_l(E_l)\ge p>0$. For fixed $M$, approximate $D^2 f$ in (Sm6) by step functions on a fine partition of a fixed box containing its support into squares $B$. Use cell averages of the Hessian, so that the integral remains zero. For each fixed $M$ the conditional expectation error tends to zero as the mesh tends to zero, uniformly in $l$, by stationarity and bounded local moments. For each square use the averaged conditional law
$$
     Q_{l,B}=|B|^{-1}\int_B
                \mathcal L_{P_l}(\tau_{lz}X\mid E_l)\,dz .
$$
It is dominated by $P_l/p$. Along a subsequence $P_l\to P$, each of the finitely many averaged laws has a further weak limit $Q_B\le P/p$. Each such limit is stationary, since translating the averaging square $lB$ by a fixed vector changes only a vanishing fraction of its area. Local moments and expectations of $T_M$ pass to the limits by the same argument as for $A_v^M$. By (St1) and $\int\phi=1$,
$$
       \big|\mathbb E_{Q_B}T_M+\rho I_2/2\big|\le e_p(M),
       \qquad e_p(M)\longrightarrow0 .
$$
Crucially this error is uniform over the cells and the subsequences. The constant term pairs to zero with the integral of the step function. The sum of absolute cell weights is bounded by the integrated norm of $D^2 f$. Taking the mesh to zero after the limsup therefore gives
$$
   \limsup_{l\to\infty}
       |\mathbb E_{P_l}[A_v^M\mid E_l]|\le C_f e_p(M) .
$$
This bound holds also with the supremum over all the indicated laws and events, by the subsequence argument. Testing positive and negative threshold events proves convergence to zero in probability in the order of (Sm5).

For passage to second moments, fix a smaller dyadic $M_0$. The finite-shell estimate in (Sm4) gives
$$
  \limsup_{l\to\infty}\sup_P \|A_v^M-A_v^{M_0}\|_2
     \le C_f M_0^{-2}\log^2(2M_0)
$$
uniformly for dyadic $M\ge M_0$. At fixed $M_0$, the fourth moments of $A_v^{M_0}$ are bounded independently of $l$ by the local eighth moments and the $O(l^{-2})$ per-pair bound. On a threshold event for $|A_v^M|$, split the square using this difference estimate and Cauchy–Schwarz for the $M_0$ term. First send $l$ and $M$ to infinity in the indicated order, then $M_0$ to infinity and the threshold to zero. This proves (Sm5).

Finally $X(\Delta F)=Z(\Delta F)$ tends to zero in second norm by (26) with the extra factor $l^{-2}$. Equations (Sm2), (Sm4) and (Sm5) prove (Sm1).
