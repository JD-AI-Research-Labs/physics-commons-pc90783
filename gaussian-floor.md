# An independent Gaussian component at every inverse temperature

Fix $\beta>0$ and write $a=\sqrt{2\beta}$. In either ensemble and about any [allowed bulk center](bulk.md), take the particle limit first, with arbitrary subsequences. In recentered coordinates put
$$
     Y_R(s)=\frac{X(D_{R+s})-(R+s)^2}{\sqrt R}.
$$

**Gaussian component.** Fix any distinct real numbers $s_1,\ldots,s_m$. The vectors $(Y_R(s_i))_{1\le i\le m}$ are tight. Every weak limit has the law of $Y_*+G$, where $G$ is Gaussian independent of $Y_*$ with mean zero and covariance
$$
              \Sigma_{ij}=\frac1a e^{-a|s_i-s_j|}.               \tag{G1}
$$
In particular this gives the lower bound $1/a$ for the liminf of the disk variance divided by $R$, and a Gaussian convolution representation for each [limiting local density](local.md). The remainder need not be identified. No Gaussian limit for the full count is assumed.

**Moderate cost.** For $\sqrt R\ll q\ll R$, write $\nu=X(D_R)-R^2$. Then for either sign
$$
\begin{split}
 \limsup_{R\to\infty} -\frac R{q^2}\log P(\pm\nu\ge q)
     &\le \frac a2,\\
 \limsup_{R\to\infty} -\frac R{q^2}\log\big(\sqrt R\,P(X(D_R)=j)\big)
     &\le \frac a2\qquad(q=|j-R^2|).
\end{split}                                                       \tag{G2}
$$
Here and below probability lower bounds apply also with the liminf over particle numbers. The constants are one-sided estimates. At even inverse temperatures [the orbital decomposition](orbitals.md) improves them.

## 1. Two perpendicular changes of variables

Let $u$ be real, smooth and compactly supported on the line. For $r=|z|$ set
$$
       V(z)=u(r-R)e_r,\qquad V^\perp(z)=u(r-R)e_\theta
$$
in the usual polar frame. With $W$ equal to either field, set $T_h=I+hW$ and
$$
 \Lambda_h(W)=\beta(H_N\circ T_h-H_N)-X(\log\det(I+hDW)),
 \quad J(W)=\Lambda'_0(W),\quad B_h(W)=\Lambda''_h(W).
$$
The map acts on all points, and $X(f)$ denotes the sum of $f$ over them. Work at finite $N$ large at each $R$. For $|h|\le h_0$ with $h_0>0$ small and fixed the maps are uniformly bi-Lipschitz diffeomorphisms, supported strictly inside the wall if present. Change of variables gives
$$
          \mathbb E e^{-\Lambda_h(W)}=1,\quad
          \mathbb E J(W)=0,\quad \mathbb E J(W)^2=\mathbb E B_0(W).
$$
The derivatives at fixed $N$ are bounded off the collisions because velocities are Lipschitz and the support is bounded.

The two second derivatives satisfy the exact identity
$$
 B_0(V)+B_0(V^\perp)
      = X\!\left(2\beta u^2+(u'-u/r)^2\right).                    \tag{G3}
$$
Here the profiles on the right are evaluated at $r-R$. Indeed, for each pair the two velocity differences are perpendicular with equal norm. The Hessian of $-\log|z|$ has trace zero off the diagonal. The confinement gives $\beta u^2$ twice. The Jacobian terms are traces of squares of the two derivative matrices, whose sum is $(u'-u/r)^2$ since $DV$ has entries $u',u/r$ on the diagonal in the moving frame and $DV^\perp$ is its left rotation by a quarter turn.

Dividing (G3) by $R$ gives convergence in $L^2$ to
$$
       L(u)=2\int_{\mathbb R}(a^2u^2+u'^2)\,ds .                  \tag{G4}
$$
Indeed the limiting intensity is $1/\pi$ and fixed-width radial profiles have variance $O(R)$ by [(T5) and the annulus estimate](rings.md). The terms containing $1/r$ can also be bounded by $C/R$ times a fixed-width count before division by $R$.

We need the following uniform estimates.
$$
 \|J(W)\|_2=O(\sqrt R),\qquad
 \sup_{|h|\le h_0}\big(\|B_h(W)\|_2+\|\partial_h B_h(W)\|_2\big)=O(R).  \tag{G5}
$$
These also hold for smooth fields supported in a fixed-width collar with uniformly bounded derivatives through order two. For $B_h$ this is the remote-potential proof of [(Q8)](local-lower.md). For $\partial_h B_h$ the pair kernel is
$$
        D^3 g(d+h b)[b,b,b],\qquad
        g(d)=-\log|d|,\quad d=x-y,\quad b=W(x)-W(y).
$$
It is bounded for nearby pairs. For separated pairs split off the terms with only one moving endpoint, using the cutoff of [(Q8)](local-lower.md). These terms use the third derivatives of the same remote potential at $x+hW(x)$. The mixed remainder vanishes unless both velocities can be nonzero and is bounded by $C/(1+|x-y|^2)$, summable along the collar in the moment estimate there. Confinement and Jacobian terms are bounded per moving point. This proves the second estimate, and the change-of-variables identity gives the first.

## 2. A joint limit of scores and quadratic costs

For fixed test profiles $u_1,\ldots,u_k$ with positive definite Gram matrix $L$ for (G4), use their linear combination $u=\sum t_j u_j$ for $t\in\mathbb R^k$. For radial fields define the score vector $A_R$ and symmetric matrix $C_R$ by
$$
    J(V)/\sqrt R=t^\top A_R,\qquad B_0(V)/R=t^\top C_R t.
$$
Define $A_R^\perp,C_R^\perp$ in the same way. These vectors and matrices are tight by (G5) and polarization. The count vectors are tight by [(27)](sign.md). Start with any chosen limiting count law, working on a diagonal sequence of finite systems realizing it, with $N$ sufficiently large at each $R$ to realize the iterated moment bounds for the finitely many test profiles. Pass to joint limits, denoting them by $Y,A,C,A^\perp,C^\perp$. Then $C+C^\perp=L$ almost surely by (G3)–(G4).

At $h=1/\sqrt R$ Taylor's formula and (G5) give
$$
             \Lambda_h(V)=t^\top A_R+\tfrac12 t^\top C_R t+o_{L^1}(1).
$$
The same holds for $V^\perp$. For each fixed $t$ the corresponding densities $e^{-\Lambda_h}$ are uniformly integrable. In fact their entropies relative to the original law equal $\mathbb E\Lambda(T_h^{-1})$ where $\Lambda$ denotes the log cost of the indicated map. Write the inverse as $I+hU_h$ with $U_h=-W\circ T_h^{-1}$. These fields have the uniform bounds needed in (G5). Since $\mathbb E J(U_h)=0$, Taylor's formula gives $\mathbb E\Lambda(T_h^{-1})=O(Rh^2)=O(1)$. Consequently
$$
       \mathbb E e^{-t^\top A-t^\top C t/2}=1
$$
for each $t$, and likewise for the perpendicular pair. This implies $C,C^\perp\ge0$ almost surely. For any rational direction with negative quadratic form on a positive-probability event, one could bound that form strictly away from zero and the score in magnitude on a smaller such event. Taking arbitrarily large multiples of the direction would contradict the identity. Thus $0\le C\le L$.

Let $F$ be any bounded continuous test function on $\mathbb R^m$ and put $K_{ij}=2u_j(s_i)$. A radial $T_h$ sends $D_{R+s_i}$ exactly to $D_{R+s_i+h u(s_i)}$. The centered count of the thin difference annulus divided by $\sqrt R$ tends to zero in $L^2$ by the width-dependent estimate following (T5). The change in background mass divided by $\sqrt R$ tends to $(Kt)_i$. Therefore the change of variables with test $F$ gives
$$
      \mathbb E[e^{-t^\top A-t^\top C t/2} F(Y)]
                    =\mathbb E F(Y+Kt).                          \tag{G6}
$$
In this diagonal argument one may first take rational $t$ and include just the corresponding countable family of shell estimates, by successive finite requirements. The identity extends to all real $t$ by continuity. Indeed $C$ is bounded and the exponential moments of $A$ in rational directions control every compact set of real parameters by convexity.

Add an independent standard Gaussian vector $H$ and set $Z=-A+(L-C)^{1/2}H$. By (G6),
$$
       \mathbb E[e^{t^\top Z}F(Y)]
             = e^{t^\top L t/2}\mathbb E F(Y+Kt).
$$
In particular $Z$ is Gaussian with covariance $L$. Taking $F$ a characteristic function test and continuing in $t$ to imaginary values, justified by the Gaussian exponential moments, gives independence of $Y-KL^{-1}Z$ and $Z$. Thus $Y$ admits a Gaussian component of covariance $KL^{-1}K^\top$.

Approximate $u_j(s)=e^{-a|s-s_j|}$ in $H^1(\mathbb R)$ by smooth compactly supported profiles. Point evaluations converge by the one-dimensional Sobolev inequality. With $D_{ij}=e^{-a|s_i-s_j|}$, the matrices tend to $K=2D$ and $L=4aD$ by $(-d^2/ds^2+a^2)u_j=2a\delta_{s_j}$. The latter Gram matrix is positive definite since the point masses are linearly independent. The Gaussian covariances tend to (G1). The corresponding remainder laws are tight since the full law is fixed and the Gaussian terms are tight. Taking a subsequential limit proves (G1). The variance bound follows from lower semicontinuity of the second moment and the zero means of the normalized counts.

## 3. Moderate costs conditioned on a central count

Use a smooth compactly supported radial speed profile $u$ with $u(0)=1$ and $0\le u\le1$. Set $r=\sqrt j$ and use the preceding fields with radius $r$ in place of $R$. Write $E=\{X(D_r)=j\}$. By [(P2)](local.md), $P(E)\ge c/\sqrt r$ for large $r$ and then large $N$. The score estimate in [(Q7)](local-lower.md) gives $\mathbb E(|J(V)|\mid E)=O(\sqrt r)$. We also need
$$
      \sup_{|h|\le h_0}\mathbb E(|\partial_h B_h(V)|\mid E)=O(r).   \tag{G7}
$$
Here are details for this further application of [(Q5)](local-lower.md). Use weight $(1+|\partial_h B_h|^2/r^2)^{1/2}$. Its second moment is bounded by (G5). The simultaneous derivative of the third derivative pair kernel in §1 is a sum of
$$
 D^4g(d+h b)[b+h c,b,b,b],\qquad 3D^3g(d+h b)[c,b,b],
 \quad c=(DV\,V)(x)-(DV\,V)(y).
$$
Near pairs these are bounded, since $b,c=O(|d|)$ and $|d+h b|\ge |d|/2$. For separated pairs use exactly the single-endpoint and mixed split of §1, now through fourth derivatives. The remote estimate [(15)](linear.md) at a fixed cutoff, with up to three derivatives on the gradient, gives the same bounded moments. This gives $O(r)$ in $L^1$ before the factor $1/r$ from differentiating the weight, verifying (Q3). For (Q4), moving one point within a fixed neighborhood costs at most $C M_p$ in $\partial_h B_h$ with $M_p$ as in [(Q8)](local-lower.md), where $p$ labels the square. Indeed, compare the affected pairs before and after the move by the near bound and the same remote third derivative and mixed bounds used in (G5). The factor $1/r$ in the weight suffices. All estimates are uniform for small $h$. This proves (G7).

Conditionally on $E$, the right side of (G3) has expectation $r L(u)+o(r)$. The variance is $O(r)$ before conditioning, so the deviation from its mean costs only $O(r^{3/4})$ by Cauchy–Schwarz. For the tangential field use its actual flow, which preserves every radius and hence $E$. The second derivative of its log cost at zero equals
$$
       B_0(V^\perp)+J(DV^\perp V^\perp).
$$
This follows by the chain rule, since the acceleration of a point on the flow is $DV^\perp V^\perp$. The conditional expectation of the sum is nonnegative by the same normalized change of variables, now within $E$. The acceleration is $-u^2 e_r/r'$ at distance $r'$ from the center with the shifted argument of the profile understood. Its score has $L^2$ norm $O(r^{-1/2})$ by scaling (G5), so its conditional mean is $o(r)$. It follows that
$$
                  \mathbb E(B_0(V)\mid E)\le r L(u)+o(r).
$$

Set $\lambda=R-r$, so $|\lambda|=q/(R+r)=o(1)$. The radial $T_\lambda$ sends $D_r$ onto $D_R$. By conditional Jensen and Taylor expansion using (G7),
$$
\begin{split}
 \log P(X(D_R)=j)
 &\ge \log P(E)-\mathbb E(\Lambda_\lambda(V)\mid E)\\
 &\ge \log(c/\sqrt r) - O(|\lambda|\sqrt r)
              -\tfrac12\lambda^2 r(L(u)+o(1))-O(|\lambda|^3 r).
\end{split}
$$
Since $q/\sqrt R\to\infty$, the upper bound on the normalized point cost is $L(u)/8$. Use the smooth approximations from §2 for $s_1=0$, normalized to value one at zero. They can be taken between zero and one by first cutting off with an even nonincreasing profile on the positive half-line, then smoothing with an even nonincreasing mollifier before normalization. The convolution is again nonincreasing there by the interval layer representation. Then $L(u)\to4a$, proving the point estimate in (G2). Summing over the first $\lfloor\sqrt R\rfloor$ integers beyond the desired threshold proves the tail estimates. Indeed the point bound is uniform on that range by its sequential formulation, and the relative variation of $q$ is $o(1)$.
