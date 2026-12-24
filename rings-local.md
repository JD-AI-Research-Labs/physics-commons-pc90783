# A conditional Poisson approximation in total variation

Consider [the thin rings](rings.md) for arbitrary $\beta>0$, either wall model and any [allowed bulk center](bulk.md). Use the same iterated limits. Let $w\to0$, $m=2Rw$, $M=m+w^2$, $Z=X(\{R<|z|<R+w\})$. Choose any $b\to0$ with $w/b\to0$. Observe all the particles in
$$
          \mathcal E=\{|z|\le R\}\cup\{|z|\ge R+3b\}
$$
and denote this restricted point measure by $Y$. In particular the entire inner disk is observed. Then
$$
 d_{\rm TV}\big(\operatorname{Law}(Z,Y),
        \operatorname{Poisson}(M)\otimes\operatorname{Law}(Y)\big)
                                      \longrightarrow0.          \tag{R1}
$$
This is also the expected total variation distance of the conditional law of $Z$ given $Y$ from $\operatorname{Poisson}(M)$. The extra unobserved region to the outside of the thin ring is essential to our argument. At finite particle number, observing the whole complement would determine $Z$.

We prove the stronger local estimate when $m\to\infty$. Write $\phi$ for the standard normal density. Uniformly in integers $j$ and measurable $U=U(Y)$ of absolute value at most one,
$$
      \sqrt m\,\mathbb E[U\mathbf1_{\{Z=j\}}]
           =\mathbb E[U]\,\phi\big((j-M)/\sqrt m\big)+o(1).
                                                                  \tag{R2}
$$
We work at finite $N$ and the estimates hold with errors vanishing as $R\to\infty$ after limsup in $N$. They also hold for every choice of subsequential particle limit. Indeed bounded continuous observables of the restriction suffice by $L^1$ approximation, and the deterministic boundary circles carry zero expected count.

## 1. Conditional flux at the outer edge

Fix a nonnegative smooth probability density $f$ compactly supported in $(0,1)$, and put $h(z)=f((|z|-R)/w)$. Use the field $v$ of [the proof of (T6)](rings.md) with the present $b$ in place of $\sqrt w$. Thus $\operatorname{div} v=h-c\psi((|z|-R)/b)$ where $\psi$ is the fixed compensating bump on $(1,2)$. The radial velocity vanishes on $\mathcal E$. At $r_0=R+w$ its speed is
$$
        a=r_0^{-1}\int_R^{r_0} r f((r-R)/w)\,dr,\qquad
        m_f=2r_0 a=m+O(w^2).
$$
All estimates (T6)–(T8) still hold since $c=O(w/b)$, the compensating count after multiplication by $c$ has variance $O(mw/b)=o(m)$, and the velocity and its first derivatives still have suprema $O(w)$ and $O(1)$ respectively. In particular with $J=\beta L_v H_N-X(\operatorname{div}v)$ we have
$$
      \|J/\sqrt m+D_f\|_2=o(1),\qquad \|J\|_2=O_f(\sqrt m)        \tag{R3}
$$
by (T12) and the limiting mean. If $m\to\infty$, (T3) also holds for this $U$ and for profiles supported in $(0,1)$. Its proof uses only that $U$ is invariant under the flow, and profiles with jumps at the endpoints may be approximated in $L^2$ by profiles supported strictly inside as in §4 there.

For $p_j=P(Z=j)$, $p_j^U=\mathbb E[U\mathbf1_{\{Z=j\}}]$, let
$$
      A_j^U=\mathbb E[UJ\mathbf1_{\{Z\le j\}}].
$$
By the same integration by parts as in [(P5)](local.md), this equals $a$ times the outer circle integral with $j$ of the other points in the ring and weight $U$. The inner speed is zero. For measurable $U$ this follows by the simultaneous flow, or by first holding fixed the labels and positions in $\mathcal E$ and integrating by parts in the remaining region, where the flow vanishes at its boundaries. At the outer circle the moving particle is unobserved and $U$ depends only on the remaining particles.

For $p=p_j+p_{j+1}$ we have
$$
  |A_j^U-m_f p_j^U|
    \le C_f\sqrt{m(w/b)p_j}
        +C_f b^\tau\big(m p+\sqrt{m w p}\big)+o_N(1),
                      \qquad \tau=\min(1,\beta).                  \tag{R4}
$$
Here and below $o_N(1)$ at fixed $R$ can be taken uniformly in $j,U$. Compare the circle point with its translate radially outward by $0<u<b$ and average over $u$. Both points are outside $\mathcal E$, so the mark $U$ is unchanged. For the Hölder error, bound $|U|$ by one before integrating the local one-particle majorant. As in (P7) the resulting bound is $C_f w b^\tau$ times the mean of a fixed-width count restricted to $Z\in\{j,j+1\}$. This gives the second term by the mean and variance bounds for that count. At the translated point the comparison observable is the count in $r_0<|z|<r_0+b$ weighted by $a r_0/(b|z|)$. Its limiting mean is $m_f$, and the variance is $O_f(Rb(w/b)^2)$ by the annulus estimate following (T5). Cauchy–Schwarz gives the first term.

## 2. Diverging mean

Suppose $m\to\infty$. From (R3) the flux is $O_f(\sqrt m)$. Use (R4) with $U=1$, take a supremum over $j$, and absorb $2C_f b^\tau m\sup_j p_j$ into the left side since $m_f/m\to1$. This gives $\sup_j p_j=O_f(m^{-1/2})$. Returning to (R4) for general $U$ now gives
$$
     \sqrt m\,p_j^U
         =A_j^U/\sqrt m+o(1)
         =-\mathbb E[U D_f\mathbf1_{\{Z\le j\}}]+o(1).             \tag{R5}
$$
In the last expression we can replace $D_f$ by $(Z-M)/\sqrt m$ with an error bounded in the limit by $\|f-\mathbf1_{(0,1)}\|_{L^2}$, by (T12). Take $f$ arbitrarily close in that norm after taking the limits.

By (T3) in the form recalled after (R3), $D=(Z-M)/\sqrt m$ converges to a standard Gaussian even when tested with the marks. More precisely for any fixed bounded continuous $g$,
$$
            \mathbb E[U g(D)]-\mathbb E[U]\int g\,\phi\to0
$$
uniformly in $U$. For $0\le U\le1$ this follows by taking a subsequence on which $\mathbb E U$ converges, and applying convergence of characteristic functions to the positive measures $\mathbb E[U\mathbf1_{\{D\in\cdot\}}]$. Split general bounded marks into positive and negative parts, and real and imaginary parts if necessary. The same holds for $g(x)=-x\mathbf1_{\{x\le y\}}$ uniformly over $y$. To see this, truncate the tails using the bounded second moment of $D$, extract subsequences where the threshold converges in the extended real line and use continuity of the limiting Gaussian law at finite thresholds. Since $\int_{-\infty}^y -x\phi(x)\,dx=\phi(y)$, (R5) proves (R2).

For each fixed $K$ the Poisson mass at any $|j-M|\le K\sqrt m$ equals $m^{-1/2}(\phi((j-M)/\sqrt m)+o(1))$ uniformly by Stirling's formula and $M/m\to1$. Sum the errors from (R2) over these $O_K(\sqrt m)$ indices, allowing a different mark at each index. The complementary tails of both laws are $O(K^{-2})$ by the variance estimate and the Poisson variance. Sending $K\to\infty$ proves (R1).

## 3. Bounded mean

It suffices by subsequences to take $m\to m_0<\infty$. Equation (R4) gives
$$
                       m p_j^U=A_j^U+o(1).
$$
By (R3) the right-hand side equals
$-\mathbb E[U(X(h)-m_f)\mathbf1_{\{Z\le j\}}]+o(1)$.
Here $m_f=\pi^{-1}\int h$. As in §2 approximate $\mathbf1_{(0,1)}$ by the smooth probability profiles, using (T12) and boundedness of $m$. This yields
$$
                  m p_j^U=\mathbb E[U(m-Z)\mathbf1_{\{Z\le j\}}]+o(1).
$$
Subtract consecutive identities. For each fixed $j\ge1$ this gives
$$
                         j p_j^U=m p_{j-1}^U+o(1).
$$
It follows that $p_j^U=(m^j/j!)p_0^U+o(1)$ for each fixed $j$. Sum to a fixed cutoff and then let it grow, using bounded first moments to control the omitted terms. We obtain $p_0^U=e^{-m}\mathbb E U+o(1)$ uniformly in $U$. Since $M-m\to0$, this gives the Poisson approximation for every fixed index, and another truncation gives (R1).

Finally, the total variation interpretation follows by conditioning on $Y$ and summing the absolute differences of the conditional masses with the usual factor $1/2$. This also explains why the uniformity over marks, including marks which depend on the index, suffices.
