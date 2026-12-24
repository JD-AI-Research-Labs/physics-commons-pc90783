# Even inverse temperatures and an exact reduction of moderate upper bounds

Assume $\beta=2p$ with a positive integer $p$. Work in any subsequential bulk limit in the normalization of [the disk estimates](sign.md), for either wall model and any [allowed center](bulk.md). The limit can vary with $R$. Write $Z_R=X(D_R)$ and $\nu_R=Z_R-R^2$. All conclusions below are uniform over these limits.

The radial monomial expansion for even coupling is classical. See [Téllez and Forrester, 2012](https://arxiv.org/abs/1204.6003). We use a local version, followed by concentration of the **conditional** edge cost and a coupling at moderate scales. The conditional law uses random occupation numbers $n_k$ of the monomials $z^k$.

**Results.** Let $\Phi,\phi$ be the standard normal distribution function and density. Define
$$
 \begin{split}
 v_p&=\frac{1}{\sqrt{\pi p}},\\
 \Lambda_p(t)&=\frac1{\sqrt p}\int_{\mathbb R}
    \left[\log(1+(e^t-1)\Phi(-s))-t\Phi(-s)\right]\,ds,\\
 I_p(x)&=\sup_{t\in\mathbb R}(t x-\Lambda_p(t)).
 \end{split}                                                       \tag{O1}
$$
In each weak limit of $\nu_R/\sqrt R$ there is an independent centered Gaussian component of variance $v_p$. In particular $\liminf\operatorname{Var}(\nu_R)/R\ge v_p$. At $\sqrt R\ll q\ll R$ we have for either sign
$$
 \begin{split}
 \limsup -\frac{R}{q^2}\log P(\pm\nu_R\ge q)&\le\frac{1}{2v_p},\\
 \limsup -\frac{R}{q^2}\log(\sqrt R\,P(Z_R=j))&\le\frac{1}{2v_p}
                    \qquad(q=|j-R^2|).
 \end{split}                                                       \tag{O2}
$$
At linear scale, for $x>0$,
$$
 \begin{split}
 \limsup -R^{-1}\log P(\pm\nu_R\ge xR)&\le I_p(x),\\
 \limsup -R^{-1}\log P(Z_R=j)&\le I_p(x)
                  \qquad(|j-R^2|/R\to x).
 \end{split}                                                       \tag{O3}
$$
These are explicit upper bounds on costs. The projection onto the random occupations leaves another fluctuation which the bounds need not capture. In particular we do **not** assert the matching moderate probability upper bound for all even couplings. Section 5 shows this remaining bound is equivalent to one for a single smoothed statistic of the occupation numbers. The estimates on the physical counts apply to the liminf of their probabilities in the particle limit, by compactness, stationarity and absence of boundary mass.

## 1. Radial mixing on the full plane in any bulk limit

There exist nonnegative integer random variables $(n_k)_{k\ge0}$ with
$$
        \mathbb E n_k=1/p
$$
such that the entire radial point measure in the coordinate $s=p|z|^2$ can be sampled by taking, conditional on $n$, independent variables of laws
$$
            \gamma_k(ds)=e^{-s}s^k\,ds/k!,\qquad s\ge0,             \tag{O4}
$$
with multiplicity $n_k$. For odd $p$, $n_k\le1$.

Indeed in each finite system take a disk about the testing center inside the wall, with scaled squared radius $U_N\to\infty$ in the $s$ coordinate. Condition on the labels inside and on all exterior positions. For the inside coordinates $w_i$ relative to the center $z_N$, the conditional density is proportional to
$$
    \exp(-p\sum_i |w_i|^2)
    \left|\Delta(w)^p\prod_i G(w_i)\right|^2
$$
on the product disk. Here $\Delta(w)=\prod_{i<j}(w_i-w_j)$ and $G$ is entire, incorporating $e^{-p\overline{z_N} w}$ and the exterior factors to power $p$. Expand the holomorphic factor in monomials and integrate against the product angular Lebesgue measure. Distinct multi-indices are orthogonal. The resulting mixture has weights proportional to the squared coefficient times the product of the monomial squared norms on the disk with the Gaussian weight. The expansion converges on the closed product disk. Given the multiset of exponents the unordered scaled squared radii are therefore the independent gamma variables in (O4) conditioned individually on $s\le U_N$. Antisymmetry excludes repeated exponents when $p$ is odd.

For each fixed $k$ the finite occupation numbers are tight, since each corresponding draw has a fixed positive probability of lying in $[0,1]$ and the expected count there stays bounded. Extract a joint subsequential limit of the occupations. To pass to the radial point law, fix $0<b<c<d$. The probability for any one truncated draw from exponent $k$ to lie in $[0,b]$ is bounded by $C_{b,c,d}(b/c)^k$ times its probability of lying in $[c,d]$, whenever $U_N\ge d$. Thus all contributions from exponents above a fixed cutoff are negligible on $[0,b]$ as the cutoff grows, by the expected count bound on $[c,d]$. The same estimate passes to the limit by first considering finitely many indices and Fatou's lemma. For finitely many indices, occupation convergence and removal of the truncation give the required independent mixture. This proves (O4) for all compact tests and hence for the full radial law.

The intensity $1/\pi$ gives radial intensity $ds/p$. Consequently
$$
            \sum_{k\ge0}(\mathbb E n_k)\, s^k/k!=e^s/p
$$
almost everywhere on the positive axis. Nonnegative coefficients give convergence at all finite arguments by comparison with larger ones, proving the mean formula.

Put $U=pR^2$, $F_k=\gamma_k([0,U])$, and define the latent discrepancy
$$
             M_R=\sum_k n_k F_k-R^2=\mathbb E(\nu_R\mid n).          \tag{O5}
$$
The sum is almost surely finite by its finite expectation. Conditional on $n$, $Z_R$ is a sum of independent Bernoulli variables. Its log moment generating function after conditional centering is
$$
    K_R(t)=\sum_k n_k h_t(F_k),\qquad
    h_t(y)=\log(1+(e^t-1)y)-ty.
$$
This series can be differentiated any fixed number of times on compact real intervals by domination by $C F_k$ before summing against $n_k$. The variance bound [(27)](sign.md) gives $\mathbb E M_R^2\le C R$ by contraction.

## 2. Conditional costs concentrate with exponentially small exceptions

For any fixed $T,\epsilon>0$ and integer $m\ge0$ there is $c>0$ such that
$$
 P\left(\max_{0\le l\le m}\sup_{|t|\le T}
   |K_R^{(l)}(t)/R-\Lambda_p^{(l)}(t)|>\epsilon\right)\le e^{-cR}
                                                                    \tag{O6}
$$
for large $R$. We prove this from the linear-scale bound for physical counts.

For a fixed bounded nondegenerate interval $I$ define
$$
      P_{k,R}(I)=\gamma_k(U+\sqrt U\, I),\qquad
      D_R(I)=\sum_k n_k P_{k,R}(I).
$$
The corresponding physical annulus has expected count $R|I|/\sqrt p$. Its count differs from this by at most $\delta R$ outside an event of probability at most $e^{-c_\delta R}$, for each fixed $\delta>0$, by the disk bound [(13)](linear.md) at the two radii $R+O(1)$. The same conclusion holds for $D_R(I)$, with adjusted constants. Indeed the conditional count has mean $D_R(I)$ and variance at most that mean. On a deviation of the conditional mean of size at least $\delta R$, Chebyshev gives probability at least $1-O_\delta(1/R)$ of a physical deviation of size at least $\delta R/2$. This uses the bound $4d/(d-R|I|/\sqrt p)^2=O_\delta(1/R)$ in the indicated range of $d=D_R(I)$.

Write $s_k=(k-U)/\sqrt U$. Uniformly for $s_k$ in any fixed compact interval, the ordinary central limit theorem for the sums of $k+1$ independent unit exponentials gives
$$
       F_k=\Phi(-s_k)+o(1),\qquad
       P_{k,R}(I)=g_I(s_k)+o(1),\quad
       g_I(s)=\int_I\phi(v-s)\,dv.                                 \tag{O7}
$$
Uniformity follows by taking subsequences with $s_k$ convergent.

We detail the approximation needed to sum (O7) without imposing any independence of the $n_k$. Fix $b>0$, $B=[-b,b]$, $g=g_B$. The functions $g_I/g$ for intervals with closure inside $(-b,b)$ have dense linear span in $C_0(\mathbb R)$ with the uniform norm. In fact if a finite signed measure $\mu$ annihilates this span, then
$$
               \int e^{v s}\frac{\phi(s)}{g(s)}\,d\mu(s)=0
                   \qquad(|v|<b).
$$
To see this integrate over $I$ with weight $e^{-v^2/2}$ and use continuity. The ratio $\phi(s)/g(s)$ is bounded by $C_{b'}e^{-b'|s|}$ for every $0<b'<b$, by integrating over a short interval near the appropriate endpoint. The bilateral Laplace transform is analytic in the strip $|\operatorname{Re}v|<b$. Its vanishing there and uniqueness of Fourier transforms of finite measures give $\mu=0$. Duality proves density.

For any continuous $h$ on $[0,1]$ satisfying $|h(y)|\le C y(1-y)$, the function $h(\Phi(-s))/g(s)$ vanishes at infinity. For example $\Phi(-s)\le\phi(s)/s$ for $s>0$. Choose a finite combination $\sum c_I g_I/g$ approximating it within $\delta$. Then for all sufficiently large $R$,
$$
           \left|h(F_k)-\sum c_I P_{k,R}(I)\right|
                       \le 2\delta P_{k,R}(B) \qquad(k\ge0).     \tag{O8}
$$
To justify the tails in this uniform statement, for high $k$ compare $F_k$ and all $P_{k,R}(I)$ to $P_{k,R}([b',b])$ for $b'<b$ above the right endpoints and above zero. Each such ratio is decreasing in $k$ since the gamma density ratio for consecutive shapes is an increasing function of the argument. At $k=\lceil U+A\sqrt U\rceil$, (O7) shows that the limiting ratios tend to zero as $A\to\infty$, by separation of the intervals or half-lines. For low $k$ compare $1-F_k$ and the interval probabilities with a left end interval in $B$ below zero and all left endpoints. The ratios now increase in $k$ and the same argument applies at $\lfloor U-A\sqrt U\rfloor$. On the resulting compact range (O7) and the strict positivity of $g$ suffice. This proves (O8).

On summing (O8), the error after division by $R$ is at most $2\delta D_R(B)/R$. In the integral the corresponding error is at most $\delta |B|/\sqrt p$, since $\int g_I=|I|$. Use the concentration of the finitely many $D_R(I)$ and then the arbitrariness of $\delta$. This proves (O6) at fixed $t,l$ by taking $h=\partial_t^l h_t$. These functions and one additional derivative satisfy $|h(y)|\le C_{l,T} y(1-y)$ by smoothness and vanishing at both endpoints. For uniformity in $t$, use the result for $h(y)=y(1-y)$ to bound the Lipschitz constants outside another exponentially small event and use a fixed finite mesh.

The function $\Lambda_p$ is even by reflection of $s$. Its second derivative is strictly positive and
$$
 \Lambda_p''(0)=\frac{1}{\sqrt p}\int\Phi(-s)\Phi(s)\,ds
      =\frac{1}{\sqrt{\pi p}}=v_p.                                 \tag{O9}
$$
The integral is the expected positive part of the difference of two independent standard normals. The derivative $\Lambda_p'$ has full real range by monotone convergence, since as $t\to\infty$ the derivative of the integrand increases to $\Phi(s)$. Thus $I_p$ is finite and even with a unique optimizing $t$ at every finite $x$.

## 3. Conditional local limits

For bounded $t$, the law tilted conditionally by $\exp[t(\nu_R-M_R)-K_R(t)]$ consists of independent Bernoulli variables with probabilities
$$
          y_t=\frac{e^t y}{1+(e^t-1)y},\qquad y=F_k.
$$
Write $V_t=K_R''(t)=\sum n_k (F_k)_t(1-(F_k)_t)$. When $V_t\to\infty$ the conditional probabilities of the integer counts satisfy, with $m_t=R^2+M_R+K_R'(t)$,
$$
      \sup_{j\in\mathbb Z}
       \left|\sqrt{V_t}\,P_t(Z_R=j\mid n)
                      -\phi((j-m_t)/\sqrt{V_t})\right|\to0.       \tag{O10}
$$
This is uniform in the arrays, including countably many summands of finite total mean. Indeed the modulus of the characteristic function on $[-\pi,\pi]$ is bounded by $e^{-2V_t\sin^2(\theta/2)}$ by the Bernoulli factors. After centering, its logarithm at small $\theta$ is $-V_t\theta^2/2+O(V_t|\theta|^3)$, since each factor's third log derivative is bounded by a constant times its variance there. Fourier inversion with $\theta=s/\sqrt{V_t}$ and dominated convergence prove (O10). The same expansion gives the conditional Gaussian weak limit.

In particular $(\nu_R-M_R)/\sqrt R$ is asymptotically Gaussian of variance $v_p$ independently of the occupations, in the sense that its conditional characteristic functions tend in $L^1$ to the deterministic Gaussian ones by (O6) and (O9). Since $M_R/\sqrt R$ is tight this proves the independent component assertion and the variance bound. In fact (O6) and (O10) give
$$
   \sup_j\left|\sqrt R\,P(Z_R=j)
      -\mathbb E\!\left[\frac1{\sqrt{v_p}}
          \phi\!\left(\frac{j-R^2-M_R}{\sqrt{v_p R}}\right)\right]\right|\to0
$$
because the exceptional probability in (O6) with a fixed small tolerance is $o(1/\sqrt R)$.

## 4. Explicit one-sided costs

Let $b=j-R^2-M_R$. Conditionally, choose $t$ with $K_R'(t)=b$. For $|b|\le AR$ with any fixed $A$, this is possible with $|t|\le T_A$ except on an exponentially small event by (O6) and the range of $\Lambda_p'$. The conditional variance throughout this interval is bounded above and below by positive multiples of $R$ outside another such event. By (O10),
$$
      P(Z_R=j\mid n)=
       \frac{\exp(K_R(t)-tb)}{\sqrt{2\pi K_R''(t)}}(1+o(1)).      \tag{O11}
$$
For $|b|=o(R)$, Taylor's formula and the bound on $K_R'''$ give
$$
                 tb-K_R(t)=\frac{b^2}{2K_R''(0)}+O(|b|^3/R^2).
$$
For $b/R$ in a fixed compact interval, the same cost divided by $R$ differs from $I_p(b/R)$ by $o(1)$ in probability uniformly, by (O6) on a sufficiently large bounded interval of $t$. This follows also by taking suprema on that interval for the two Legendre transforms.

The event $|M_R|\le C\sqrt R$ has probability at least $3/4$ at a large fixed $C$. Intersect it with the above high probability estimates, using a tolerance tending to zero sufficiently slowly in (O6). On this event in the moderate regime $b^2\sim q^2$, so (O11) gives the point lower bound in (O2) after averaging. For the tail sum the first $\lfloor\sqrt R\rfloor$ point bounds beyond the threshold, with the same estimates uniformly. At linear scale use the continuity and evenness of $I_p$ in (O11) to obtain the point inequality of (O3), and just the first point beyond the threshold suffices for its tail inequality.

## 5. Exponentially accurate coupling and the remaining task

At every scale $\sqrt R\ll q\ll R$ set $d_R=q^2/R$. One can couple the conditional count and a single standard normal $G_R$ independent of $n$ so that for every $\epsilon>0$
$$
    \limsup\frac1{d_R}\log P\left(
            |\nu_R-M_R-\sqrt{v_p R}\,G_R|>\epsilon q\right)=-\infty .
                                                                    \tag{O12}
$$
This includes arbitrarily slowly diverging $d_R$. Take the increasing quantile coupling using $\Phi(G_R)$ conditionally on the occupations. To verify the claim, for any fixed $s>0$ the two conditional tails of $\nu_R-M_R$ at magnitude $sq$ have log probability divided by $d_R$ within any prescribed positive tolerance of $-s^2/(2v_p)$, outside an event of probability at most $e^{-cR}$ for large $R$. For the upper estimate use exponential Markov with $t=\pm sq/(v_p R)$ and Taylor's formula with (O6) to order three, taking a fixed sufficiently small tolerance there. For the lower estimate sum (O11) over $\lfloor\sqrt R\rfloor$ integers strictly on the requested side, again with a sufficiently small fixed tolerance in (O6). These statements hold for either strict or weak tails.

Here are details on converting finitely many such comparisons to (O12). For a fixed $A>0$ partition $[-A,A]$ into finitely many intervals $[l,r]$ of length below $\epsilon/3$. For the normalized Gaussian $\sqrt{v_p R}G_R/q$ in this interval, monotonicity of the quantile guarantees that $(\nu_R-M_R)/q$ is between $l-\epsilon/2$ and $r+\epsilon/2$ if the conditional distribution function just below $l-\epsilon/2$ is smaller than the Gaussian distribution function at $l$, and the conditional distribution function at $r+\epsilon/2$ is larger than the Gaussian one at $r$. On either side of zero these comparisons follow from the strict gaps in the quadratic rates at the separated endpoints, using left tails on the negative side and right tails on the positive side. Across zero they follow from concentration, choosing a partition avoiding zero among the compared endpoints if necessary. There are finitely many comparisons so the exceptional probability is bounded by $e^{-cR}$. Outside the Gaussian range the cost divided by $d_R$ tends to $A^2/(2v_p)$. Since $R/d_R\to\infty$, sending $A$ to infinity proves (O12).

In particular for **either sign** the following two families of estimates are equivalent, with potentially different positive constants.
$$
 \begin{array}{ll}
 P(\pm\nu_R\ge x q)\le e^{-c_x d_R}
       &\text{for each fixed }x>0\text{ and all large }R,\\
 P(\pm M_R\ge x q)\le e^{-c'_x d_R}
       &\text{for each fixed }x>0\text{ and all large }R .
 \end{array}                                                       \tag{O13}
$$
Use (O12) at tolerance $x/4$, a Gaussian tail at $xq/4$ in the unscaled coordinates, and the other estimate at $x/2$. More generally a large-deviation principle with good rate $J$ at speed $d_R$ for $M_R/q$ would give one for $\nu_R/q$ with rate $\inf_y[J(y)+(x-y)^2/(2v_p)]$, by the independent product, contraction and exponential equivalence principles. The estimate for $M_R$ in (O13) remains a separate problem. Neither stationarity of the physical process nor the mean occupation constraint by itself supplies the required control of the random occupations.
