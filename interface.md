# Pressure at a sharp interface and its curvature correction

Fix $0<\beta\le2$. Work in the common particle limit $P$ of [the bulk identification](uniqueness.md) in the units of PC-90783, of intensity $\rho=1/\pi$. Let $A$ be a nonempty bounded planar domain with compact embedded $C^3$ boundary, allowing finitely many components and holes. Use a one-sided domain locally at each boundary point. Denote the boundary length by $\ell_A$, the inward unit normal by $n$ and the curvature vector by $\kappa n$ with $\kappa=1$ for the unit disk. Put $K_A=\int_{\partial A}\kappa\,ds$, $D=R A$ and
$$
          Z_R=X(D),\qquad \mu_R=\rho |D|,\qquad
          L_R(t)=\log\mathbb E_P e^{t(Z_R-\mu_R)} .
$$

**Theorem.** There are smooth functions $p,q$ depending only on $\beta$ such that
$$
             L_R(t)= R\ell_A p(t)+K_A q(t)+o(1) .                     \tag{I1}
$$
This holds with all derivatives of any fixed order uniformly for $t$ in compact real intervals. The functions satisfy
$$
 p(0)=q(0)=p'(0)=q'(0)=0,\qquad p(-t)=p(t),\quad q(-t)=-q(t),
 \qquad p''(t)>0,\qquad p'(\mathbb R)=\mathbb R.                     \tag{I2}
$$
We characterize both functions by convergent expressions on a flat interface. In particular $p$ determines the leading linear-scale rate, and the term $K_A q$ matters for [relative probability estimates](precise.md).

## 1. The flat interface

Use the [activity kernels](activities.md) and coordinates $(v,y)$ tangential and inward. Set $H=\{y>0\}$, $b_t=1+(e^t-1)\mathbf1_H$. For $r\ge0$ define
$$
 \begin{aligned}
 P_t(r)&=e^t U_1^{b_t}((0,r))-\rho,\\
 Q_t(r)&=-\frac{e^t(e^t-1)}2\int_{\mathbb R} v^2
                         U_2^{b_t}((0,r),(v,0))\,dv,\\
 p'(t)&=\int_0^\infty P_t(r)\,dr,\qquad
 q'(t)=\int_0^\infty\big(Q_t(r)-rP_t(r)\big)\,dr .
 \end{aligned}                                                         \tag{I3}
$$
Take the primitives vanishing at zero. Values on the dividing line in these formulas use the continuous divided kernels. Both profiles decay exponentially in $r$, by (A2) and by comparison in (A9) with constant activity $e^t$, using (A10).

We record how derivatives will be estimated. Consider paths of activities $b=b(t)$ on a compact $t$ interval, with uniform positive lower and upper bounds and fixed-order derivatives bounded in supremum norm. By (A6), $\partial_t^j U_k^{b(t)}$ is a finite sum of integrals of higher kernels times products of derivatives of the activity. For $k\ge2$ these derivatives still decay exponentially in the diameter of the $k$ points, by retaining half the exponential and integrating the rest in the extra variables. For $k=1$ they are bounded. The same estimates give Hölder continuity in the displayed variables with exponent $\sigma=\min(1,\beta)/2$. For a difference bounded both by the uniform Hölder estimate and by a sum of exponentials, use the geometric mean of the bounds before integrating. The term without extra variables satisfies the same estimate directly.

For two such paths coinciding on a radius-$r$ disk through the whole parameter interval, the difference of $U_1$ at the center and each fixed number of its derivatives is $O(e^{-c r})$. Indeed interpolate linearly in activity in (A6), keeping the factor of the activity difference or its derivative supported off that disk. It follows that the exponential decay of both profiles in (I3) holds with any fixed number of $t$ derivatives. In particular $p,q$ are smooth.

## 2. First variation of shape

Write $b_{D,t}=1+(e^t-1)\mathbf1_D$. Then
$$
                 L_R'(t)=\int_D(\rho_{b_{D,t}}-\rho)\,dx .           \tag{I4}
$$
The integrand and its fixed-order $t$ derivatives are exponentially small in the distance from $\partial D$ by the comparison with constant activity. In the following estimates fix a compact real $t$ interval and a finite number of derivatives. Set $W=B\log R$, taking $B$ sufficiently large. We may restrict (I4) to distance at most $W$ from the boundary with error $o(1)$ even after these derivatives. The same estimates hold for the integral on the exterior, since points outside a disk of radius $C_A R$ containing $D$ have distance at least their radius minus $C_A R$.

For $s\in\partial A$, use coordinates $(v,y)$ about $R s$ in an orthonormal tangent and inward normal frame. In $|v|,|y|\le 3W$ the region $D$ is above the graph
$$
                y=h_s(v)=\frac{\kappa(s)}{2R}v^2+
                                      O_A(|v|^3/R^2).               \tag{I5}
$$
All constants are uniform on the compact smooth boundary. Its tubular neighborhood has positive width before dilation. At $(0,r)$, $0<r\le W$, compare the activity of $D$ to $b_t$ in these coordinates. By (A6), expansion in the activity difference $\Delta b=(e^t-1)(\mathbf1_D-\mathbf1_H)$ gives
$$
 \begin{aligned}
 U_1^{b_{D,t}}((0,r)) - U_1^{b_t}((0,r))
  &=\int U_2^{b_t}((0,r),z)\,\Delta b(z)\,dz\\
  &\quad+\int_0^1(1-u)\iint U_3^{b_t+u\Delta b}((0,r),z,z')
                      \Delta b(z)\Delta b(z')\,dz\,dz'\,du .
 \end{aligned}                                                        \tag{I6}
$$
Using (A2) and the derivative estimates in §1, the contribution with any integration variable outside the coordinate box is $O(e^{-cW})$ with all specified derivatives. In the box the support of $\Delta b$ has area $O_A(W^3/R)$ by (I5), so the second line costs $O(W^6/R^2)$ there.

For the first line integrate in $y$ over the oriented interval from zero to $h_s(v)$, with coefficient $-(e^t-1)$. Replacing the second point in the kernel by $(v,0)$ costs
$O(W^{3+2\sigma}R^{-1-\sigma})$ by the Hölder bound, since $|h_s|\le C_A W^2/R$. Substituting the leading term of (I5) costs $O(W^4/R^2)$, and extending the final tangential integral to the whole line has an exponentially small cost. Multiplying by $e^t$ and restoring physical coordinates proves
$$
 \rho_{b_{D,t}}(R s+r n(s))-\rho
     =P_t(r)+\frac{\kappa(s)}R Q_t(r)
          +O\big(W^6 R^{-2}+W^{3+2\sigma}R^{-1-\sigma}+e^{-cW}\big) .  \tag{I7}
$$
The same expansion holds under the specified derivatives.

The area element in the inner tube is $(R-\kappa(s)r)\,ds\,dr$. Upon integration the error in (I7) is $o(1)$, including the factor $R W$. The product of the two first-order curvature terms costs $O(1/R)$ by exponential decay. Extending the profile integrals to infinity, we obtain
$$
                       L_R'(t)=R\ell_A p'(t)+K_A q'(t)+o(1) .        \tag{I8}
$$
This proves (I1) by integration and the derivative statements above. The initial derivatives vanish by (I3).

## 3. Symmetry and strict convexity

By (A10) and (A12),
$$
               L_R'(t)=-\int_{D^c}(\rho_{b_{D^c,-t}}-\rho)\,dx .
$$
The right side has the same expansion as (I8) with $t$ replaced by $-t$, curvature reversed and an overall minus sign. The calculation of the integral in §2 works for the exterior by the stated tail estimate. Using a disk and comparing first the order-$R$ and then the constant terms shows $p'(t)=-p'(-t)$ and $q'(t)=q'(-t)$. This proves the claimed parity.

We give a uniform lower bound for $L_R''$ on each compact interval $[-T,T]$. For $b=b_{D,t}$ put
$$
      J(x)=\mathbf1_D(x)U_1^b(x)+e^t\int_D U_2^b(x,y)\,dy .
$$
By (A7), $\operatorname{Cov}_b(X(f),Z_R)=\int f(x)b(x)J(x)\,dx$. The second term of $J$ is bounded and uniformly Hölder continuous independently of the size of $D$, by the same geometric mean estimate as in §1. The first term has a jump bounded below by (A2). Hence for some $\delta>0$ depending only on $T,\beta$, all large $R$ and $0<r<\delta$,
$$
                 J(Rs+r n(s))-J(Rs-r n(s))\ge c_T>0
                         \qquad(s\in\partial A).
$$
Use the test $f$ equal to $1/b$ in the inner layer of thickness $\delta$, $-1/b$ in the outer layer of thickness $\delta$, and zero elsewhere. The preceding difference and boundedness of $J$ give a covariance at least $c_{T,A}R$ by the tube area elements $R\mp\kappa r$. But (A3) gives $\operatorname{Var}_b X(f)\le C_{T,A}R$. Thus Cauchy–Schwarz yields $L_R''(t)=\operatorname{Var}_b Z_R\ge c'_{T,A} R$. This proves $p''>0$ by (I1).

Finally for the unit disk, [the separate linear lower bounds](sign.md) imply, for every $x>0$ and all $t>0$,
$$
                    2\pi p(t)\ge x t-C_{\beta,x}.
$$
Indeed use the event $Z_R-R^2\ge xR$ inside the exponential moment and take the radius limit. Since $x$ is arbitrary, $p'(t)$ is unbounded on the positive ray and by symmetry on the negative one. This proves (I2). For the variance at zero the normalization agrees with [the disk result](leading.md),
$$
             2\pi p''(0)=v_\beta
                  =-\frac{2}{\sqrt\pi}\int_{\mathbb R^2}
                      |z|\,(\rho_{2,\beta}(0,z)-1)\,dz ,
$$
where $\rho_{2,\beta}$ is the two-point density in **intensity-one** coordinates. This last identification only uses the variance computation, independently of any moderate tail formula.
