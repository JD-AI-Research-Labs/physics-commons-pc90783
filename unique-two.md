# Uniqueness for a right neighborhood of two

There exists an absolute $\delta>0$ such that, for $2\le\beta\le2+\delta$, the stationary unit-intensity free energy
$$
                      \mathcal F_\beta(P)=\beta W(P)+\mathcal E(P)
$$
in [the variational argument](uniqueness.md) has a unique minimizer. Consequently the bulk limits in [bulk.md](bulk.md), after division of lengths by $\sqrt\pi$, are identical in both ensembles and for every allowed sequence of centers. Convergence holds without taking subsequences. The limiting process is stationary, isotropic and ergodic. Throughout, take $\delta$ no larger than the absolute constant from [the coercivity estimate](beyond-two.md).

We follow the strategy of [Boursier and Leblé, arXiv:2611.17174v1](https://arxiv.org/pdf/2611.17174v1) (BL), especially §§4.7 and 7. Their uniqueness theorem is stated for $0<\beta\le2$. For the interval above two we use a **soft** finite system and the collision estimate, with an additional argument for a global many-particle tilt. The empirical field large deviation principle is due to [Leblé and Serfaty](https://arxiv.org/pdf/1502.02970) (LS). We state explicitly which empirical fields and which normalization we use.

## 1. Stability under a smooth many-particle tilt

Use the notation of [the coercivity proof](beyond-two.md), in the original problem units. Replace the additive tilt $G$ by a smooth real symmetric $T=T(Z)$, bounded with its first two derivatives at each fixed $N$, and take $b_i=m_i=1$. Suppose
$$
 \max_i\Big(\|\nabla_i T\|_\infty+
         \sup_{Z,Z'\ \mathrm{differing\ only\ at}\ i}|T(Z)-T(Z')|\Big)
    \le\tau,\qquad
 \sup_Z\|(\partial_{\bar z_i}\partial_{z_j}T)_{ij}\|_{\rm op}\le\tau . \tag{J1}
$$
Here $\tau>0$ is an absolute sufficiently small constant. This allows $\|T\|_\infty$ of order $N$. Put $d\lambda_T=K_T^{-1}e^T w\,dZ$, where $w=e^{-\Phi_0}$ and $K_T=\int |V|^2 e^T w\,dZ$. Use norms in this measure and write $\Pi_T$ for its holomorphic projection. We claim the unweighted estimate
$$
                \|(1-\Pi_T)(VB)\|^2\le C\|VdB\|^2                    \tag{J2}
$$
for symmetric complex tests as in (B1). All constants in (J2), including the allowable $\delta$, are independent of $N,T$ and sufficiently small $\epsilon$.

Here are details. In the proof of (B4) replace $d\Lambda_i$ by $d\lambda_T$, $b_j$ by one, and $e^{-1}$ by one. We will obtain
$$
 \int\Big(\sum_j |d_jF|^2+
             \big(a-2\sum_{j\ne i}Q_{ij}\big)|F|^2\Big)d\lambda_T
                     \ge \tfrac12\int |F|^2d\lambda_T               \tag{J3}
$$
for $F$ antisymmetric in the unmarked coordinates. We bound each of the two negative terms per pair by (B6) in its own coordinate. Comparing the tilted and untilted weights by a fixed factor directly in (B6) would lose its cancellation. We first prove the needed stability inside a core.

In the one-coordinate notation of (B6), including the holomorphic change of gauge from §3 there, we have
$$
 \int_{r<h} r^{-1}|f|^2W\,dz
     \le C h\,\mathcal A_{\rm in}(f)+C h^{-1}\int_{r<h}|f|^2W\,dz . \tag{J4}
$$
Indeed on $h/2\le r<h$ this is immediate. On $r<h/2$ apply the cutoff identity in the proof of (B6) for the nonzero modes with $r^{-1}\le h r^{-2}$. For the zero mode take $v=f_0 e^{\gamma l_\epsilon}$, $P=W e^{-2\gamma l_\epsilon}$ on $r<h$. Use the bound for $|v(r)|^2P(r)$ in the proof of (B7), now integrating in $dr$ on $0<r<h/2$ and averaging the endpoint in $[h/2,h]$. Both powers $(t/r)^\gamma$ and $(t/r)^{1/2}$ integrate to at most $C h$ there. This gives (J4) with no dependence on $h$ in the constant. Thus
$$
 \begin{aligned}
 \int_{r<h}r\big(|\bar\partial f|^2+Q|f|^2\big)W\,dz
 &\le C h\,\mathcal A_{\rm in}(f)
               +C(\gamma^2+\gamma)\int_{r<h}r^{-1}|f|^2W\,dz\\
 &\le C h\,\mathcal A_{\rm in}(f)
               +C\gamma h^{-1}\int_{r<h}|f|^2W\,dz .
 \end{aligned}                                                       \tag{J5}
$$
This uses $|l_\epsilon'|\le 1/r$ to undo the zero-mode modification and $Q\le C\gamma/r^2$.

Let $T_0$ denote the tilt with that variable set to the core center. Since $|e^{T-T_0}-1|\le C\tau r$, (J5) bounds the absolute error of replacing $e^{T-T_0}$ by one on the left of (B6). Choose $\tau$ sufficiently small. For the actual tilted weight the lower bound is now
$$
 \frac18 e^{T_0}\mathcal A_{\rm in}(f)
                 -C\gamma h^{-2}\int_{r<h}|f|^2 e^T W\,dz .          \tag{J6}
$$
Define $\mathcal A_j$ for $j\ne i$ by the rule of §3 there, using the factor $e^{T_0}$ in each modified core energy and the actual $e^T$ elsewhere, retaining $K_T^{-1}$ and all frozen-coordinate constants. We have the following changes to (B9)–(B14).

* The cores, the distance $d$, the geometric cost $H$ and the estimates for unremoved potentials are unchanged. Apply (J6) in both choices of the moving variable. The left side of (J3) is bounded below by $a\mathcal M+\mathcal A/8-C_{\lambda_*}\gamma\mathcal H$, the analogue of (B9).
* Put $d\nu_i=K_T^{-1}e^T\,dZ$, leaving $\Psi$ and the magnetic derivatives as in (B10). In (B11) compare $e^T$ to a constant conditional on all but the moving pair. Their ratio is between $e^{-2\tau}$ and $e^{2\tau}$ by changing two coordinates in succession. Thus exactly the same occupation bound applies, including its use on the exterior squares of (B13).
* The one-coordinate comparisons in (B12) and (B14) use the positive quantities in (B7). They are valid with the chosen energies by comparing $e^T$ and $e^{T_0}$ at a cost at most $e^\tau$ in either direction. For the magnetic identity of (B14) first use the untilted weight in the moving coordinate, then compare the nonnegative energies and mass terms at this same cost, after using $\Delta_j\Phi_0\le4a$. There is no differentiated $T$ in that estimate.

All constants for the choice of $s,\xi,\lambda_*$ remain uniform. Hence $\mathcal H\le C'(\mathcal A+\mathcal M)$ by (B12)–(B14). Choosing $\gamma$ sufficiently small after fixing these parameters proves (J3).

At fixed $N,\epsilon$ the equation (B1) with the new weight and $v=u$ is justified by the same norm equivalence, ellipticity and compact cutoffs in §1 there. Differentiating and pairing with $u$ gives derivative energy $\sum_{i,j}\|d_j u_i\|^2$, diagonal term $a\|u\|^2$, and the negative graph term
$$
      -\int\sum_{i<j}Q_{ij}|u_i-u_j|^2d\lambda_T
          \ \ge\ -2\int\sum_i\sum_{j\ne i}Q_{ij}|u_i|^2 d\lambda_T .
$$
The remaining Levi term is bounded below by $-\tau\|u\|^2$ by (J1). Each $u_i$ has the required antisymmetry by uniqueness of the solution orthogonal to the kernel. By (J3),
$$
                (1/2-\tau)\|u\|^2\le\|u\|\,\|VdB\| .
$$
Take $\tau\le1/4$. Testing the original equation against $VB$ proves (J2).

## 2. Global concentration at speed $N$

For $0\le f\in C_c^\infty(\mathbb R^2)$ put
$$
 f_{x,\theta}(z)=f\big(e^{-i\theta}(z-x)/\sqrt\pi\big),\qquad
 S_f(Z)=\int_{|x|\le\sqrt N}\int_0^{2\pi}
          \exp\Big[-\sum_i f_{x,\theta}(z_i)\Big]\,
                          \frac{d\theta}{2\pi}\frac{dx}{\pi}.
$$
This is BL's rotation-averaged Laplace statistic in the present soft system, with $f$ given in unit-intensity coordinates. It is smooth, permutation symmetric, invariant under common rotation, and between zero and $N$. The estimates below give (J1) for $T=tS_f$ with $|t|\le t_f$ for some $t_f>0$ depending only on $f$ and $\tau$.

Take a fixed disk containing the support of $f$. In $(x,\theta)$ the set where any one specified particle falls in the transformed disk has measure bounded by $C_f$. Thus changing that particle arbitrarily changes $S_f$ by at most $2C_f$, and $\sup_i|\nabla_i S_f|\le C'_f$. For the Hessian, fix $x,\theta$ and abbreviate $q_i=f_{x,\theta}(z_i)$, $q=\sum_i q_i$. Write $\chi_i$ for the indicator of the transformed disk at $z_i$. Nonnegativity and the second derivative bound give $|\nabla_i q_i|^2\le C_f q_i$ by Taylor's inequality in the downhill direction. For a real displacement $h=(h_i)_i$,
$$
 |D^2 e^{-q}[h,h]|
   \le e^{-q}\Big(\big|\sum_i\nabla_i q_i\cdot h_i\big|^2+
                                 \sum_i |D^2 q_i[h_i,h_i]|\Big)
   \le C_f e^{-q}(1+q)\sum_i \chi_i|h_i|^2 .
$$
Integrating gives a dimension-independent bound on the real Hessian and hence also the complex Levi matrix. This is the derivative mechanism in BL §4.7.

In the regularized tilted probability $|V|^2d\lambda_T$, take $B$ to be $S_f$ centered in that law. Then $\Pi_T(VB)=0$. Indeed the projection is alternating and has common angular degree $\deg V$ by rotation covariance. An entire holomorphic function with this angular degree is a homogeneous polynomial by its Taylor expansion. An alternating one is divisible by $V$, so only the multiple of $V$ is possible and centering kills it. Therefore (J2) gives
$$
                 \operatorname{Var}_{\epsilon,t} S_f\le C_f N
                    \qquad(|t|\le t_f).                            \tag{J7}
$$
Remove $\epsilon$ at fixed $N,t$ by dominated convergence. The regularized pair factor is bounded by $C|z|^2(1+|z|)^\gamma$ for $\epsilon\le1$, and the Gaussian ensures integrability. This proves (J7) for the soft gas tilted by $\exp(tS_f)$. Integrate twice in $t$ to bound the centered log moment generating function by $C_f Nt^2$ for $|t|\le t_f$. For every fixed $s>0$ the two Chernoff bounds at sufficiently small opposite parameters give
$$
      \Pr\big(|S_f/N-\mathbb E(S_f/N)|>s\big)
                            \le 2\exp(-c_{f,s}N),\qquad c_{f,s}>0 . \tag{J8}
$$

## 3. Rotation averages of all minimizers

Use LS Theorem 1 in the planar logarithmic case with $y_i=z_i/\sqrt{\pi N}$, confining potential $V_{\rm LS}(y)=\pi |y|^2$ and the same $\beta$. The density in $y$ is proportional to
$$
 \exp\left[-\frac\beta2\left(
       -\sum_{i\ne j}\log|y_i-y_j|+N\sum_i V_{\rm LS}(y_i)\right)\right].
$$
The equilibrium measure is $dy$ on the disk $\Sigma=\{|y|\le1/\sqrt\pi\}$ of area one. Its logarithmic potential plus $V_{\rm LS}/2$ has radial derivative zero inside and $\pi r-1/r>0$ outside. This is the quadratic example of LS §§2.1–2.2. The potential is continuous, bounded below and finite everywhere including on disks of positive logarithmic capacity. Its quadratic growth gives both the growth and tail integrability hypotheses. The density is constant on the support with smooth boundary and boundary exponent zero. These verify (H1)–(H5) there.

With $\tau_x X$ denoting translation of a configuration by $-x$, define the tagged empirical field of LS (1.6) by
$$
          \bar L_N=\int_\Sigma
            \delta_{(y,\ \tau_{\sqrt N y}\{\sqrt N y_i\}_i)}\,dy .
$$
For a stationary tagged law $dy\,P^y$ the functional in the rate is
$$
 \overline{\mathcal F}_\beta=\int_\Sigma
            \left(\tfrac{\beta}{2}\widetilde{\mathbb W}(P^y,1)
                         +\operatorname{ent}[P^y\mid\Pi^1]\right)dy
                   =\int_\Sigma \mathcal F_\beta(P^y)\,dy .         \tag{J9}
$$
This uses LS (1.8), §§2.7.4 and 2.8, in particular $\widetilde{\mathbb W}(P,1)=2W(P)$ in our normalization. The electric energy is bounded below (LS, proof of Lemma 3.9). Finiteness forces intensity one for almost every fiber by LS Lemma 3.2. Thus the infimum in the tagged rate equals the stationary unit-intensity minimum, and every constant family $dy\,P$ with $P$ a minimizer has rate zero. Here the fibers must be stationary for finite rate, as in the domain of the specific entropy. Existence of a stationary minimizer in our setting also follows from [the bulk variational argument](minimize.md).

Set $\Psi_f(X)=\int e^{-X(f(e^{-i\theta}\cdot))}d\theta/(2\pi)$ with angles integrated over a full turn. This is bounded and continuous for the vague topology by dominated convergence. The continuous functional $G_f(\bar L)=\int\Psi_f(X)\,d\bar L(y,X)$ satisfies $G_f(\bar L_N)=S_f/N$ by $x=\sqrt{\pi N}y$. At any constant minimizing family $dy\,P$, every open neighborhood has lower exponential rate at least zero at speed $N$ by the large deviation lower bound. If $\mathbb E(S_f/N)$ stayed at distance $>2s$ from $P(\Psi_f)$ along a subsequence, the neighborhood
$$
                   |G_f(\bar L)-P(\Psi_f)|<s
$$
would instead have strictly negative upper exponential rate along that subsequence by (J8). This is the argument of BL Lemma 7.1. Consequently $P(\Psi_f)$ is the same for all minimizers, for every such $f$. These values are the Laplace functional of the rotation mixture $\operatorname{Rot}(P)$. Smooth nonnegative tests suffice by uniform approximation with common compact support, followed by uniqueness of the joint Laplace transforms of finitely many integrals against nonnegative tests. Hence every minimizer has the same rotation mixture.

## 4. Extremality and the bulk conclusion

Let $P_*$ be a limit of the centered soft gas in unit-intensity coordinates. It is stationary and minimizes $\mathcal F_\beta$ by [the variational argument](minimize.md). It is rotation invariant by the finite laws. For the unrotated test $F(X)=e^{-X(f)}$ put
$$
           A_R(X)=\frac{1}{|B_R|}\int_{B_R} F(\tau_x X)\,dx .
$$
Apply the untilted Poincaré estimate [(B15)](transfer.md) in the centered finite soft system to $A_R$ for fixed $R$. At $\beta=2$ the proof of (B15) by nonpositive angular modes and (B5) applies verbatim because (B5) includes $\gamma=0$. The fixed scaling by $1/\sqrt\pi$ only changes the constant. In unit-intensity coordinates with $K$ a compact disk containing the support of $f$, Cauchy–Schwarz gives
$$
      \sum_i|\nabla_i A_R|^2
       \le \frac{|K|}{|B_R|^2}\int_{B_R} \sum_i
                          |\nabla_i F(\tau_x X)|^2\,dx
       \le \frac{C_f |K|}{|B_R|}.
$$
Indeed only an area at most $|K|$ of translations contributes to each derivative, and the sum of squared derivatives at a given translation is bounded deterministically by $C_f q e^{-2q}$ for $q=(\tau_xX)(f)$. Since $A_R$ is bounded continuous, passage to $P_*$ gives $\operatorname{Var}_{P_*} A_R\le C'_f/|B_R|$.

This proves extremality among stationary laws as in BL §7.3. In a mixture of stationary laws the variance of $A_R$ dominates the variance across components of their expectations of $F$, independent of $R$. Send $R$ to infinity. A countable determining family of these Laplace tests thus gives equality of the components with $P_*$ almost surely. For example take a countable dense family of nonnegative smooth tests on each integer disk, approximating continuous tests with common compact support. This also proves ergodicity by conditioning on any putative nontrivial translation-invariant event.

Now any minimizer $P$ satisfies $\operatorname{Rot}(P)=\operatorname{Rot}(P_*)=P_*$. Its rotations are stationary, so by extremality almost every rotation equals $P_*$. Undoing one such rotation gives $P=P_*$. Finally every subsequential limit from either geometry and any center allowed in [the bulk estimates](bulk.md) is a stationary minimizer by [minimize.md](minimize.md). Tightness there gives the asserted convergence. This conclusion uses the empirical field principle only for the soft gas. It does not infer a local limit at a prescribed center from an empirical average alone.

For comparison with the uniqueness question in BL, the identified unit-intensity law also occurs as the hard-wall limit at the origin. By [BL §2.4](https://arxiv.org/pdf/2611.17174v1) every such limit has the DLR property and the regularity of Leblé's class there, including (G1)–(G2), for every $\beta>0$. The remaining condition (G3) follows from (A2) in [the transfer proof](transfer.md) at unit activity, since the logarithmic weight is locally integrable and the truncated pair density has exponential decay. This gives existence of a good DLR state. Conversely BL Proposition 1.1 at this $\beta$ sends every good DLR state to a minimizer, hence to this one. This makes no uniqueness assertion for DLR states outside that class.
