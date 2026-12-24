# Several radii at even coupling

Take $\beta=2p$ with a positive integer $p$, and fix distinct real $s_1<\cdots<s_b$. Put $r_i=R+s_i$, $Z_i=X(D_{r_i})$, $\nu_i=Z_i-r_i^2$. Use either ensemble at any [allowed center](bulk.md), with the particle limit first and arbitrary subsequences. Then every weak limit of $\nu/\sqrt R$ has an independent centered Gaussian component with covariance
$$
     V^\infty_{ij}=2\int_{\mathbb R}
             e^{it(s_i-s_j)}\frac{1-e^{-t^2/(4p)}}{t^2}\,
                                                  \frac{dt}{2\pi}. \tag{Ev1}
$$
This has diagonal $1/\sqrt{\pi p}$. It is the limit of the matrices on the right of [(Hd1)](higher-score.md) as the **formal** order tends to infinity at fixed $\beta$. We use the [orbital representation](orbitals.md) directly here.

For $\sqrt R\ll q\ll R$ and integer vectors $j$ with $(j_i-r_i^2)/q\to x_i$ we have
$$
 \limsup_{R\to\infty}
    -\frac{R}{q^2}\log\left(R^{b/2}
        \liminf_{N\to\infty}P(Z_i=j_i,\ 1\le i\le b)\right)
        \le \tfrac12 x^\top(V^\infty)^{-1}x.                       \tag{Ev2}
$$
Even when some of the specified shifts are negative, the counts remain ordered for all sufficiently large $R$ since $q=o(R)$. The proof makes no assertion about equality in (Ev2).

## 1. Conditional increments

Use the occupation numbers $n_k$ of (O4). A gamma draw from exponent $k$ contributes one of the vectors
$$
      v_l=e_l+\cdots+e_b\quad(1\le l\le b),\qquad v_{b+1}=0
$$
to the counts, where $e_l$ are the standard coordinate vectors. Write $a_i=2\sqrt p\,s_i$, $U=pR^2$, $U_i=pr_i^2=U+\sqrt U\,a_i+p s_i^2$. Its probabilities $\pi_{k,l}$ equal the successive differences, in the indicated order, of
$$
                  0,\ \gamma_k([0,U_1]),\ldots,
                        \gamma_k([0,U_b]),\ 1 .
$$
For $s=(k-U)/\sqrt U$ in compact intervals these probabilities converge uniformly to the corresponding differences $\pi_l(s)$ formed with $\Phi(a_i-s)$, by (O7). Every $\pi_l(s)$ is strictly positive for finite $s$.

For each continuous real function $h$ on the probability simplex satisfying $|h(y)|\le C(1-\max_l y_l)$, the sum
$$
        \frac1R\sum_k n_k h(\pi_{k,\cdot})
               \longrightarrow \frac1{\sqrt p}\int h(\pi(s))\,ds \tag{Ev3}
$$
has deviations of any fixed positive size with probability at most $e^{-cR}$ for large $R$. This is the proof of (O8) with an interval $B=[-D,D]$ containing all $a_i$ strictly in its interior. In detail the ratio $h(\pi(s))/g_B(s)$ tends to zero at both infinities since at large positive $s$ its numerator is bounded by $C\Phi(a_b-s)$, and at large negative $s$ by $C(1-\Phi(a_1-s))$. Use the same uniform approximation by linear combinations of $g_I/g_B$. On the high-$k$ side at finite $R$, the numerator is bounded by $C\gamma_k([0,U_b])$. Compare this and the finitely many interval probabilities with a right end interval inside $B$ separated from all the intervals and from $a_b$. The gap to $(U_b-U)/\sqrt U$ remains positive for large $R$. The gamma likelihood-ratio comparison in (O8) therefore applies. Use $C(1-\gamma_k([0,U_1]))$ and a left end interval for low $k$. The compact comparison follows by uniform convergence and continuity of $h$. Summing the approximations and using the physical interval concentration proved in §2 of [the orbital argument](orbitals.md) gives (Ev3).

Let $M=\mathbb E(\nu\mid n)$, a vector of quantities as in (O5), and put
$$
   K_R(t)=\log\mathbb E[e^{t^\top(\nu-M)}\mid n]
          =\sum_k n_k\left[
             \log\sum_l\pi_{k,l}e^{t^\top v_l}
                  -\sum_l\pi_{k,l} t^\top v_l\right].
$$
The series and its derivatives converge on bounded sets since the conditional total mean of the largest count is finite. Every fixed derivative of the bracketed expression, including order zero, satisfies the hypothesis of (Ev3) uniformly for $t$ in a compact set. Indeed these functions are smooth on the simplex and vanish at every vertex.

For the conditional covariance (Ev3) gives
$$
          \frac1R K_R''(0)\longrightarrow
           \frac1{\sqrt p}\int_{\mathbb R}
             \operatorname{Cov}\big((\mathbf1_{\{s+G\le a_i\}})_i\big)\,ds,
                                                                    \tag{Ev4}
$$
where $G$ is standard normal. To compute the integral use an independent copy $G'$ and half the expected product of the differences of the two indicators for entries $i,j$. These differences are square-integrable functions of $s$ with expected squared norm $\mathbb E|G-G'|$. Plancherel and $\mathbb E|e^{itG}-e^{itG'}|^2=2(1-e^{-t^2})$ give for the $ij$ entry
$$
      \frac1{\sqrt p}\int e^{it(a_i-a_j)}
                    \frac{1-e^{-t^2}}{t^2}\,\frac{dt}{2\pi}.
$$
Changing frequency by the factor $2\sqrt p$ gives (Ev1). The diagonal value follows as in (O9). This matrix is positive definite by positivity of the integrand weight and linear independence of the distinct exponential functions.


## 2. A joint lattice estimate

Under a conditional tilt by $t^\top\nu$, let $\pi_{k,l}(t)$ denote the category probabilities proportional to $\pi_{k,l}e^{t^\top v_l}$. Work with $|t|\le1$. Except on an event of probability at most $e^{-cR}$,
$$
  \sum_k n_k(1-\max_l \pi_{k,l})\le C R,
    \qquad
  \sum_k n_k\pi_{k,l}(t)\pi_{k,l+1}(t)\ge cR\quad (1\le l\le b) .   \tag{Ev5}
$$
This is (Ev3) at $t=0$, since each adjacent product has strictly positive integral. The tilted probabilities differ by bounded factors. On this event the eigenvalues of $H_t=K_R''(t)$ lie between $cR$ and $CR$, by writing the one-draw variance in direction $u$ as $\sum_{l<j}\pi_{k,l}(t)\pi_{k,j}(t)(u^\top(v_l-v_j))^2$ and using $v_l-v_{l+1}=e_l$. The third derivatives are $O(R)$ by (Ev5) and the simplex bound above.

For $\theta\in[-\pi,\pi]^b$ the modulus of the joint characteristic function under this tilt is bounded by
$$
       \exp\left(-2\sum_{k,l} n_k\pi_{k,l}(t)\pi_{k,l+1}(t)
                                      \sin^2(\theta_l/2)\right)
       \le e^{-cR|\theta|^2},                                     \tag{Ev6}
$$
where $l$ runs from $1$ to $b$. Indeed the squared modulus of each one-draw factor is one minus four times the sum over unordered pairs of categories of the product of their probabilities times the squared half-angle sine for their difference. Retain the adjacent differences. For sufficiently small $|\theta|$, the logarithm after centering is
$$
              -\theta^\top H_t\theta/2+O(R|\theta|^3)
$$
uniformly on (Ev5). For a single draw its characteristic function stays in a fixed neighborhood of one there, so all third log derivatives are smooth in the original probabilities, vanish at vertices and have the same bound as before. For countably many draws one can sum the logarithms by these bounds and finite total mean.

Consequently, whenever the tilted mean vector equals an integer vector $j$, Fourier inversion gives
$$
       P_t(Z=j\mid n)
           =\frac{1+o(1)}{(2\pi)^{b/2}\sqrt{\det H_t}}              \tag{Ev7}
$$
uniformly over the indicated good arrays and tilts. Indeed put $\theta=\zeta/\sqrt R$, use the expansion on each bounded set, and control the remaining integral by (Ev6) and the uniform positive lower bound on $H_t/R$. At $t=0$ the centered expansion and (Ev4) show that the conditional characteristic functions of $(\nu-M)/\sqrt R$ converge in probability, hence in $L^1$, to those of the normal with covariance (Ev1). Since $\mathbb E|M|^2=O(R)$ by (27), this proves the independent component assertion as in the one-dimensional proof.

## 3. Joint moderate costs

Intersect (Ev5) with $|M|\le C\sqrt R$ and $\|H_0/R-V^\infty\|\le\epsilon_R$ for a sufficiently large $C$ and a sufficiently slowly vanishing $\epsilon_R$. The intersection has probability at least $1/2$ for all large $R$ by (Ev4) and the second moment bound. On this event put $d_i=j_i-r_i^2-M_i$, so $d/q\to x$ uniformly. There exists $t$ with $|t|=O(q/R)$ satisfying $\nabla K_R(t)=d$. Indeed minimize $K_R(t)-t^\top d$ on the unit ball. The Hessian lower bound in (Ev5) and $\nabla K_R(0)=0$ force the minimum into the interior and bound its distance to zero by $C|d|/R$.

Taylor expansion, the third derivative bound and the inverse Hessian estimate give
$$
       t^\top d-K_R(t)
            =\tfrac12 d^\top H_0^{-1}d + O(|d|^3/R^2)
            =\frac{q^2}{R}\left(\tfrac12 x^\top(V^\infty)^{-1}x+o(1)\right).
$$
For example $\nabla K_R(t)=H_0t+O(R|t|^2)$ gives $t=H_0^{-1}d+O(|d|^2/R^2)$. The tilt centers $Z$ at $j$, so (Ev7) applies. Multiply that formula by $\exp(K_R(t)-t^\top d)$ and average over the good event. The measure of the event is bounded below and the determinant is of order $R^b$, proving (Ev2) even for arbitrarily slowly diverging $q^2/R$. The particle liminf follows by the uniformity of the argument over subsequential limits at fixed $R$ and convergence of the lattice probabilities there.
