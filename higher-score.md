# Explicit Gaussian components from higher derivatives

Fix $\beta>0$ and use the particle limits, radii and normalization of [the independent component result](gaussian-floor.md). Define
$$
 \kappa=\frac{\beta}{2},\qquad m=\lceil \kappa\rceil,\qquad
 E_m(x)=\sum_{j=0}^m\frac{x^j}{j!},\qquad
 M_m(t)=1-\frac{1}{E_m(t^2/(4\kappa))}.
$$
For each finite list of distinct real $s_1,\ldots,s_b$, every weak limit of $(Y_R(s_i))_{1\le i\le b}$ has an independent centered Gaussian component with covariance
$$
              V_{ij}=2\int_{\mathbb R}
               e^{it(s_i-s_j)}\frac{M_m(t)}{t^2}\,\frac{dt}{2\pi}.
                                                                    \tag{Hd1}
$$
This is (G1) when $0<\beta\le2$. At $\beta>2$ it is a strict, explicit improvement over (G1) since the difference of the multipliers is strictly positive away from zero. At even couplings the single-radius bound from [the orbital calculation](orbitals.md) is stronger. The real difficulty at large $\beta$ remains an **upper** tail estimate for the additional fluctuation.

Here we prove (Hd1) by an integration-by-parts identity for each subsequential limit. We use only the compactness and the patch approximation method of [the circle averages](circle-state.md), without a minimizer assumption or the pair test. All limits below are iterated, first in the particle number, then in $R$.

## 1. Scores at finite particle number

In recentered complex coordinates use
$$
       D_i=\partial_{\bar z_i},\quad
       D_i^*=-\partial_{z_i}+\omega_i,\quad
       \omega_i=\beta \partial_{z_i} H_N
        =\kappa\left(\overline{z_i+z_N^{\rm ctr}}-
                        \sum_{j\ne i}\frac{1}{z_i-z_j}\right).
$$
Here $z_N^{\rm ctr}$ is the observation center in absolute coordinates. Off collisions $[D_i,D_j^*]=\kappa\mathbf1_{\{i=j\}}$. The adjoint notation refers to the Gibbs density. The complex derivative is half the corresponding real derivative combination.

Let $f_n$ be real smooth compactly supported profiles on the line, $1\le n\le m$. Set
$$
 \begin{split}
 f_{n,R}(z)&=e^{in\arg z}f_n(|z|-R),\\
 U_i&=\sum_{n=1}^m (D_i^*)^{n-1} f_{n,R}(z_i),\\
 T&=\sum_i D_i^* U_i,\qquad J=2\operatorname{Re}T,\qquad
 L_U=\sum_i (U_i\partial_{z_i}+\overline U_i D_i).
 \end{split}                                                       \tag{Hd2}
$$
Thus for real tests $\mathbb E L_U H=\mathbb E JH$, with complex linear extension, in the uses justified below. These velocities may depend on the configuration. The profiles are zero near the origin at large $R$, and their collar lies strictly inside either bulk region at fixed $R$ for sufficiently large $N$.

The available derivative orders satisfy exactly
$$
                         2m<\beta+2 .                              \tag{Hd3}
$$
We record the finite-system justification for integrations at these orders. Near a collision at fixed $N$ a marked term $(D_i^*)^n f_{n,R}(z_i)$ has at most inverse-distance order $n$ to the nearest other point, by the product rule. Each additional ordinary derivative raises the order by at most one. A product with total order at most $2m$ is integrable. Indeed split space according to a closest pair, use its distance power $\beta$ in the density, and bound the other powers by polynomial growth against Gaussian decay. Insert cutoffs excluding pair distances below $\epsilon$, with derivatives of order $j$ bounded by $C_{N,j}\epsilon^{-j}$ on transition regions. Terms with derivatives on these cutoffs in the integrations below have total inverse-distance order at most $2m$, supported where the minimum distance is comparable with $\epsilon$. Each integration step trades one adjoint or ordinary derivative for another one, so even before using cancellations no more than $n+k\le 2m$ factors of inverse distance arise in (Hd5) below. In the first-order score identities the corresponding total is at most $(m-1)+1+m=2m$. The integrals of cutoff errors are thus $O_N(\epsilon^{\beta+2-2m})$, tending to zero by (Hd3). This applies also to one integration against a bounded test of $J/\sqrt R$ with bounded first derivatives in test space, since the velocity has order at most $m-1$ and the derivative of $J$ at most $m+1$. Only marked coordinates are integrated by parts, with support away from the wall. Thus the commutations used under the integral carry no diagonal or wall contributions.

## 2. A deterministic upper bound for the localized score variance

For the auxiliary localization $A$ use any nonnegative smooth bounded function, valued in $[0,1]$, of finitely many averages $\Theta_R(H)$ from [(S1)](circle-state.md), here formed on the finite recentered configuration. Use smooth bounded local cylinder functions $H$ of integrals against smooth compactly supported tests, with bounded derivatives of every required order for both the inner and outer functions. For every fixed $j\ge1$ all order-$j$ derivatives of $A$ in a single particle coordinate are bounded by $C_{A,j}/R$, vanishing outside a fixed-width collar. Indeed each differentiated patch average restricts the angle to a set of length $O(1/R)$.

First compute with $A=1$. In $\mathbb E|T|^2$ move $(D_i^*)^n$ on the conjugated side to the other factor. For $i\ne j$,
$$
       D_i^n (D_j^*)^k f_{k,R}(z_j)=0
$$
off the diagonals. For equal indices use
$$
   D_i^n(D_i^*)^k
     =\sum_{h=0}^{\min(n,k)}
           c_{nkh}(D_i^*)^{k-h} D_i^{n-h},
 \qquad
     c_{nkh}=\binom nh\binom kh h!\,\kappa^h .                     \tag{Hd4}
$$
This follows by induction from the constant commutator. Integrating the remaining adjoints back gives an exact expectation of a one-particle sum, bounded by $C R$ from the local count estimates.

With a weight $A$, the same argument gives
$$
 \mathbb E[A |T|^2]
   =\sum_{n,k,h}c_{nkh}\,
       \mathbb E\left[A\sum_i
         \overline{D_i^{k-h} f_{n,R}(z_i)}
                      D_i^{n-h} f_{k,R}(z_i)\right] +o(R),         \tag{Hd5}
$$
where $1\le n,k\le m$ and $0\le h\le\min(n,k)$. When all first $n$ derivatives fall on $A$, the term involves $T$ times $\sum_i\overline{f_{n,R}(z_i)}D_i^n A$, with second norm $O(1)$ for that sum. The cost is $O(\sqrt R)$. In the other terms at least one of the first $n$ derivatives hits the test with index $j$, enforcing $i=j$. Commuting and integrating back leaves a bounded product of profile derivatives and derivatives of $A$. Terms still involving a derivative of $A$ cost $O(1)$ by its bound and the expected count of the collar. This proves (Hd5).

Write $\widehat f(t)=\int e^{-its} f(s)\,ds$ and put
$$
 q_t=it/2,\qquad P_f(t,z)=\sum_{n=1}^m \overline{\widehat f_n(t)}z^n,
 \qquad
 G_t(P)=\sum_{h=0}^m \frac{\kappa^h}{h!}|P^{(h)}(q_t)|^2
$$
with differentiation in $z$. If $A_\infty$ denotes the limiting localization in a joint limit, (Hd5) gives
$$
   \lim R^{-1}\mathbb E[A |T|^2]
          = 2\,\mathbb E[A_\infty]\int G_t(P_f(t,\cdot))\,
                                                     \frac{dt}{2\pi}.
                                                                    \tag{Hd6}
$$
Indeed $D^j f_{n,R}$ equals $2^{-j}e^{i(n+j)\arg z} f_n^{(j)}(|z|-R)+O(1/R)$ uniformly on the collar. The phases cancel in (Hd5). By [(T5)](rings.md) the normalized radial sums converge in second norm to twice the integrals of their profiles. Plancherel turns the products with coefficients $c_{nkh}$ into precisely the indicated finite sum of squares.

For a real smooth profile $g$ with compactly supported derivative, vanishing far to the right, set
$$
    g_R(z)=g(|z|-R),\qquad
    Y_g=R^{-1/2}(X(g_R)-\rho\int g_R),\qquad \rho=1/\pi.
$$
The second moments in the iterated limits are bounded by the disk variance estimate and integration against $g'$. In the same way, moving $(D_i^*)^{n-1}$ by integration by parts, one obtains
$$
 \begin{split}
   \lim R^{-1}\mathbb E[A L_U X(g_R)]
       &=K(g,f)\,\mathbb E A_\infty,\\
   K(g,f)&=4\operatorname{Re}\int P_f(t,q_t)\,
                         \frac{\widehat {g'}(t)}{it}\,\frac{dt}{2\pi}.
 \end{split}                                                       \tag{Hd7}
$$
In fact the summands before radial averaging are twice the real parts of $\overline{f_{n,R}}D^n g_R$, up to terms with differentiated $A$. The quotient at zero in the integral is paired with a polynomial vanishing there.

## 3. Locality and integrability of the differentiated scores

For two lists of test profiles denote the associated velocities and scores by $U,V$ and $J_U,J_V$. We claim that all joint subsequential limits of
$$
      R^{-1} L_U X(g_R),\qquad R^{-1}L_U J_V                         \tag{Hd8}
$$
together with $\Theta_R$ are measurable functions of the limiting $\Theta$ and are uniformly integrable before the limit. The first is therefore the deterministic $K(g,f)$ by (Hd7), since the smooth localizations determine the law of $\Theta$.

Here are the details. For each marked particle in a fixed-width collar use
$$
   \xi_i=1+\sum_{j\ne i,\, |z_i-z_j|\le1}|z_i-z_j|^{-1}
                  +\sum_{a=0}^m|\partial_{z_i}^a\omega_i|^{1/(a+1)}.
$$
For any unit square $B$ meeting the collar, any $s\ge0$, $p\ge1$ with $sp<\beta+2$, we have
$$
                   \left\|\sum_{z_i\in B}\xi_i^s\right\|_p\le C_{s,p}.
                                                                    \tag{Hd9}
$$
To prove it, local contributions to the derivatives of the force, taken within a fixed large distance, are bounded by sums of corresponding inverse powers of pair distances. For distances below one, the finite two-point bound $C|z_i-z_j|^\beta$ near collisions from [(Co3)](collars.md) integrates every inverse power strictly below $\beta+2$. More explicitly, on a fixed enlarged box the sum on the left before taking the norm is bounded for the local terms by a fixed polynomial of the enlarged count times $1+d^{-s}$ where $d$ is the smallest particle separation in that box capped at one. Use Hölder with the available spare exponent for $d^{-sp}$ and the local count moments for the polynomial. Multiple close pairs are covered since $d^{-u}$ is at most one plus the sum of inverse $u$-powers at distances below one. For the remote part combine the confinement with the background as in [(Q8)](local-lower.md). All fixed moments of the required derivative suprema are bounded by the fixed-cutoff estimate [(15)](linear.md) and its proof. This gives (Hd9).

Each summand in $J_V$ marked at $i$ has size at most $C\xi_i^m$, and the corresponding velocity has size at most $C\xi_i^{m-1}$. A real coordinate derivative of the score summand at the same mark costs at most $C\xi_i^{m+1}$. Indeed each holomorphic derivative of order $a$ of $\omega_i$ has degree $a+1$ in this bound, and antiholomorphic differentiation of $\omega_i$ gives the constant $\kappa$. For a derivative in a different particle $j$, the bound is
$$
      C\sum_{a=0}^{m-1} \xi_i^{m-1-a}|z_i-z_j|^{-a-2}.
$$
This follows by differentiating the individual pole terms. After multiplying by the velocity at $j$, nearby pairs cost at most $C(\xi_i^{2m}+\xi_j^{2m})$ per pair by the weighted arithmetic-geometric mean inequality. At distance $d\ge1$ the bound is $C d^{-2}\xi_i^{m-1}\xi_j^{m-1}$. Both endpoints must lie in the fixed-width collars. In products of local sums with counts or with a second sum use Hölder in (Hd9), with room by (Hd3). Thus each normalized quantity in (Hd8) is bounded in some $L^{1+\epsilon}$, with $\epsilon>0$. For the pair sum, cover the collars with $O(R)$ unit squares. Per first square a shell of radius between $l$ and $2l$ for $l\ge1$ meets $O(l)$ squares, so the part at distances beyond $L$ costs $O(1/L)$ in this norm after dividing by $R$.

It remains to show that the limits in (Hd8) can be read from $\Theta$. Fix first a smooth cutoff on the marked-pair separations in the last bounds, equal to one up to $L$ and zero beyond $2L$. This cutoff is applied **after** differentiation. Assign the first mark to patches as in [(S5)](circle-state.md), using a compact normal cutoff and a tangential weight of integral one. Its integral against $R\,d\theta$ is $1+O_L(1/R)$ for marks in the relevant collar. The resulting replacement error tends to zero by the preceding bounds.

In a patch of fixed size depending on $L$, replace the force and its derivatives at every needed mark by their local versions with larger cutoff $l$. In the local coordinates $x=e^{-i\theta}z-R$, for $l$ large compared with that patch the complex force in this frame is approximated by
$$
       \kappa\left(\bar x_i-\sum_{j\ne i}
                   \frac{\chi(x_j/l)}{x_i-x_j}\right),            \tag{Hd10}
$$
where $\chi$ is smooth radial, one on the unit disk and zero outside radius two. For derivatives use the corresponding derivatives at the evaluation position with sources fixed. Indeed the background in this cutoff contributes exactly $\bar x_i$ in the interior, by the radial disk field formula. The omitted part is a derivative of the remote potential of the centered configuration, with the source cutoff frozen at the patch center. Its first derivative supremum on this patch tends to zero in second norm in the iterated limits by [(31)](dlr.md). Higher derivatives use (15). The constants are uniform in the center and angle after the particle limit, since at each fixed $R,L,l$ the entire family is in the allowed bulk region and the proofs of (15), (26) and (31) use uniform local estimates. The omitted quantities have bounded moments of every fixed order uniformly for large $l$ by the proof of (15) at the larger scale. Hence the errors also tend to zero in every fixed finite moment by interpolation. Together with (Hd9) this justifies these replacements in the normalized expressions in $L^1$, by Hölder on the fixed patch and then averaging. The extra derivative acting on a different source uses the explicit pole formula above, inside the plateau of the cutoff.

The profile in rotated coordinates is $e^{in\theta}(f_n(x_1)+O_L(1/R))$ in every fixed smooth norm in the patch. Each $D_i^*$ transforms with factor $e^{-i\theta}$, including the rotated force, so the velocities transform as vectors and the marked score sums as scalars. Thus the remaining approximation, with (Hd10) and the straight profiles, is a fixed local function integrated against $\Theta_R$, up to a vanishing error by (Hd9). At fixed cutoffs its integrands are smooth off coincidences. Truncate large counts and exclude pairs at distances below $\delta$ in a fixed enlarged patch by continuous cutoffs. The errors vanish in $L^1$ as the count cutoff grows and $\delta\downarrow0$, by the uniform higher-than-first moment bounds just proved and the local factorial density estimate. The truncated functions are bounded continuous local tests. We have therefore approximated (Hd8) by functions of $\Theta_R$ in $L^1$ to arbitrary accuracy in iterated limsup. Passing jointly to the limit and using the triangle inequality gives the claimed measurability and uniform integrability.

## 4. Conditional score identity

Choose finitely many real profiles $g_\alpha$ and finitely many lists $f^j$ as above. Write $Y$ for the vector of their limiting $Y_{g_\alpha}$ and $S$ for the vector of limiting scores $J_{U^j}/\sqrt R$ in a joint subsequential limit with (Hd8) and $\Theta_R$. All these variables are tight by the preceding estimates. Define the constant matrix $K_{\alpha j}=K(g_\alpha,f^j)$ and let
$$
      C_{jk}=\lim R^{-1} L_{U^j}J_{U^k}
$$
in this joint limit. Then $C$ is symmetric and satisfies almost surely
$$
      0\le C\le L,\qquad
      v^\top L v=8\int G_t\left(\sum_j v_jP_{f^j}(t,\cdot)\right)
                                                     \frac{dt}{2\pi}
                    \quad(v\text{ real}).                          \tag{Hd11}
$$
Indeed, in an expectation weighted by $A$, $R^{-1} L_{U^j}J_{U^k}$ can be replaced by $R^{-1}J_{U^j}J_{U^k}$ with vanishing error. The error by integration by parts is at most $R^{-1}\|J_{U^k}\|_2\|L_{U^j} A\|_2=O_A(R^{-1/2})$, since (Hd9) bounds the second factor by a constant using the $O(1/R)$ first derivatives of $A$. Squared real scores are bounded by $4|T|^2$. Apply (Hd6) to each linear combination. Since $C$ is measurable with respect to $\Theta$, extension from the localizations to all events of $\Theta$ gives (Hd11). For instance bounded smooth functions of a countable determining family of cylinder averages determine the integrals of all bounded measurable tests of $\Theta$, by finite-dimensional approximation and a monotone class argument. A countable dense set of $v$ suffices.

For a bounded smooth test $\varphi(Y,S)$ with bounded first derivatives, finite integration by parts against the product with $A$ now gives
$$
 \mathbb E[S_j\varphi(Y,S)\mid\Theta]
   =\sum_\alpha K_{\alpha j}\mathbb E[\partial_{Y_\alpha}\varphi(Y,S)\mid\Theta]
      +\sum_k C_{jk}\mathbb E[\partial_{S_k}\varphi(Y,S)\mid\Theta].
                                                                    \tag{Hd12}
$$
Indeed the differentiated localization costs $O_A(1/\sqrt R)$. The differentiated statistics have the limits in (Hd7)–(Hd8), with uniform integrability. Scores times bounded tests pass to the limit by the second moment bound. As above, localization gives the conditional identity.

Let $\varphi_\Theta(v,w)$ denote the conditional characteristic function of $(Y,S)$. Equation (Hd12) and differentiation in $w$ give
$$
      \varphi_\Theta(v,w)
       =\varphi_\Theta(v,0)\exp(-v^\top K w-w^\top Cw/2).
$$
One can first take rational parameters on a common probability-one set, then use continuity and conditional integrability of $S$. Add to $S$ the vector $(L-C)^{1/2}H$ with $H$ a fresh independent standard normal vector and call the sum $S'$. The unconditional identity for $(Y,S')$ now has the deterministic matrix $L$ in the exponent. If $L$ is positive definite, $S'$ is normal with covariance $L$ and independent of $Y-KL^{-1}S'$ by this characteristic function identity. In particular we have obtained an independent Gaussian component with covariance $KL^{-1}K^\top$.

## 5. Optimizing and taking the sharp limit

For fixed $t$ consider the inner product on complex polynomials of degree at most $m$ with squared norm $G_t$. On the subspace $P(0)=0$ the representer of evaluation at $q_t$, with the inner product linear in the first variable, is the orthogonal projection of the constant one to this subspace. Explicitly it is
$$
       B_t(z)=1-\frac{\sum_{h=0}^m
                (-\overline{q_t})^h(z-q_t)^h/(\kappa^h h!)}
                         {E_m(|q_t|^2/\kappa)}.
$$
Indeed the polynomial in the numerator of the fraction represents evaluation at zero by Taylor's formula at $q_t$, and its squared norm is the denominator. Hence $G_t(B_t)=B_t(q_t)=M_m(t)$.

For each $g_j$ take a score with limiting polynomial
$$
          P_j(t,z)=\tfrac12\overline{\frac{\widehat {g_j'}(t)}{it}}
                                                 \, B_t(z).         \tag{Hd13}
$$
This is attainable by approximation with the admissible profiles. In fact its constant coefficient in $z$ is zero and all coefficients of $B_t$ vanish at $t=0$, so the apparent singularity at zero is removable. The coefficients in (Hd13) are Schwartz functions of $t$ with conjugate symmetry, by the real profiles and the rational formulas with no real denominator zeros apart from that removable factor. Their complex conjugates are Fourier transforms of real Schwartz profiles. Truncating the latter smoothly gives the required compactly supported profiles with convergence in Schwartz norms. This gives convergence in both (Hd7) and (Hd11), since the profiles enter with only polynomial frequency weights and the apparent single pole in (Hd7) is canceled by the missing constant term.

In the limit the two matrices $L,K$ coincide and equal
$$
           2\,\operatorname{Re}\int \overline{\widehat {g_j'}(t)}
                      \widehat {g_\alpha'}(t)\frac{M_m(t)}{t^2}
                      \,\frac{dt}{2\pi}
$$
in entry $\alpha,j$. This follows from (Hd7), (Hd11) and the two identities for $B_t$. Choose the $g_j$ to be smooth approximations of $\mathbf1_{\{s\le s_j\}}$ by convolution with the same nonnegative compactly supported probability bump at width $\epsilon$. Their derivatives are negative translates of that bump. The displayed matrix is positive definite for distinct offsets, since the Fourier transform of the bump is nonzero near zero and the distinct exponentials are linearly independent on every interval. It tends to (Hd1) by dominated convergence, as $M_m(t)/t^2$ is integrable. In particular the approximating score matrices are invertible for sufficiently accurate approximations at each fixed width.

At fixed width, along any subsequence realizing the desired weak limit of the smoothed statistics, the argument of §4 applies with each finite choice of score profiles, taking further subsequences as necessary. Pass to (Hd13) by tightness of the remainder laws as in (G1). Finally the normalized difference between smooth and sharp statistics has second norm at most $C\sqrt\epsilon$ by the thin annulus variance bound following [(T5)](rings.md), applied to the difference profile. Along a subsequence realizing any sharp count limit, take joint limits also for a sequence of positive widths tending to zero. The smooth limiting laws converge to the chosen sharp law, and the same tightness argument for Gaussian convolutions proves (Hd1).
