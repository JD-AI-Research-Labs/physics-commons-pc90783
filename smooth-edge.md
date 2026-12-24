# Gaussian fluctuations across a widening disk boundary

Use either ensemble, any [allowed center](bulk.md), fixed $\beta>0$ and intensity $\rho=1/\pi$ in the bulk. Let $w\to\infty$ with $w/R\to0$, at **any** relative rate. For a smooth real $f$ with compactly supported derivative, vanishing sufficiently far to the right, put
$$
      F(x)=\sqrt{w/R}\ f((|x|-R)/w),\qquad
      Z(F)=X(F)-\rho\int_{\mathbb R^2}F .
$$
Thus the inside can have a constant weight, or one may count in a smooth band. As usual take $N\to\infty$ first. We have
$$
       Z(F)\ \Longrightarrow\ \mathcal N(0,v_f),\qquad
       v_f=\frac1\beta\int_{\mathbb R} f'(s)^2\,ds ,               \tag{Ed1}
$$
with convergence of the variance. The convergence holds along any choices of bulk limits as $R$ varies, and jointly for finitely many $f$ with the same width, by polarization and linear combination.

Moreover the Gaussian vector in (Ed1) is independent in the joint limit of any finite collection of **sharp** counts
$$
     \left(\frac{X(D_{r_i})-r_i^2}{\sqrt R}\right)_i ,
          \qquad 0<c\le r_i/R\le C .
$$
This means that along every subsequence on which the latter vector converges in law the joint law tends to the product. This assertion requires no Gaussian hypothesis on the sharp counts. Neither (Ed1) nor independence gives the missing upper bound for sharp moderate tails.

The two main ingredients are the [approximation by scores at a single scale](smooth.md) and spectral transfer from smooth tests at that scale to an entire large perimeter. We also obtain a bound and a small-frequency identity for the angle-averaged structure factor, allowing singular spectral measures.

## 1. A nonnegative spectral error measure

Use a particle limit $P$, and let $\bar\mu$ denote the rotational average of the spectral measure in [sign.md](sign.md) in the original coordinates. Write $d\lambda(k)=dk/(2\pi)^2$, $t=|k|$, and $I$ as in [(Co4)](collars.md). For each smooth radial real compactly supported $F$,
$$
 \begin{split}
 \lim_{N\to\infty}\mathbb E J(\nabla F)^2
    &=\rho\int t^2 C(t)|\widehat F|^2\,d\lambda,\qquad
                  C(t)=t^2+\beta(1+I(t)),\\
 \lim_{N\to\infty}\mathbb E J(\nabla F)Z(F)
    &=\rho\int t^2|\widehat F|^2\,d\lambda .                       \tag{Ed2}
 \end{split}
$$
Here and below such limits follow the subsequence giving $P$. The second identity is integration by parts. For the first use (G3) on $\nabla F$ and its rotation by $\pi/2$. The Hessian terms for each pair cancel in the sum, the confinement gives $2\rho\beta\int|\nabla F|^2$, and the integrated Jacobian gives $\rho\int(\Delta F)^2$. Subtract (Co4) for the rotation. The proof of (Co4) applies to any such field, since it is smooth, compactly supported and rotation equivariant.

Consequently
$$
  d\omega=4\beta^2 d\bar\mu+
             \rho\,t^2\big(C(t)-4\beta\big)\,d\lambda             \tag{Ed3}
$$
is a **nonnegative** measure. Its integral against $|\widehat F|^2$ is the limiting second moment of $D(F)$ from [smooth.md](smooth.md). For nonnegativity test also radial Schwartz $F$, by smooth physical truncation and the polynomial growth bounds on the measures. This allows arbitrary smooth real radial Fourier tests away from zero, where a negative part could then be detected. There is no atom at zero by (U1). The same argument for $J(\nabla F)-b Z(F)$ with each rational $b$ gives $C(t)>0$ for almost every $t>0$ and the measure inequality
$$
                d\bar\mu\ \ge\ \rho\frac{t^2}{C(t)}\,d\lambda.     \tag{Ed4}
$$
Indeed minimize the quadratic inequality for the Lebesgue densities after discarding a common null set. The density of $\bar\mu$ must be strictly positive almost everywhere off the origin owing to the nonzero linear term. Its singular part is nonnegative.

Most importantly, uniformly over particle limits,
$$
         \omega(D_t)=o(t^4)\quad(t\downarrow0),\qquad
         \omega(D_t)\le C_\beta t^6\quad(t\ge1).                   \tag{Ed5}
$$
For the first bound take a fixed smooth radial test of nonzero integral in (Sm1), scaled by $l=c/t$ with $c>0$ sufficiently small. Its Fourier transform has absolute value at least a constant times $l^2$ on the disk. Use positivity in (Ed3). The second follows from boundedness of $I$ and the high-frequency estimate in [sign.md](sign.md).

## 2. Feedback from the structure factor

For $\psi_t(k)=(1-|k|^2/t^2)_+$ one has
$$
 \begin{split}
       I(t)&=1-t^2/8+\rho^{-2}\int\psi_t\,d\bar\mu\\
           &=1-t^2/8+t^4/(48\beta)+o(t^4)
                                     \qquad(t\downarrow0).         \tag{Ed6}
 \end{split}
$$
For the identity use the inverse transform $J_2(t|x|)/(\pi|x|^2)$ of $\psi_t$, obtained by two Bessel integrations or by integrating $(u^{n+1}J_{n+1}(u))'=u^{n+1}J_n(u)$ twice. It is absolutely integrable and has value $t^2/(8\pi)$ at zero and integral one. Pair with the covariance, whose rotational average is $\rho\delta_0+\rho^2(g(|x|)-1)\,dx$ using (Co3). The pairing gives the first line by (Co4). For justification convolve $\psi_t$ with smooth radial approximate identities of compact support on the Fourier side. The inverse transforms are bounded in modulus by the integrable displayed kernel in absolute value, and the smoothed tests converge uniformly on a common compact set. For the asymptotic first use (U1) to obtain $I(t)=1+O(t^2)$. Now (Ed3) and (Ed5) give
$$
       \big\|\bar\mu-\rho |k|^2\lambda/(2\beta)\big\|_{\rm TV}(D_t)
                         =o(t^4) .                                \tag{Ed7}
$$
Here the norm is the mass of the absolute variation on the disk. Since $\int |k|^2\psi_t\,d\lambda=t^4/(24\pi)$, (Ed6) follows. The bounds are uniform over $P$. Equation (Ed7) is an integrated small-frequency statement. It does not assert existence of a continuous structure factor at arbitrary temperature.

## 3. Transfer to the perimeter

Let $F$ now be the test in (Ed1). For each fixed nonnegative integer $m$,
$$
      |\widehat F(k)|\le C_{f,m}\sqrt{w}\ t^{-3/2}
                                (1+wt)^{-2m}\qquad(t>0).          \tag{Ed8}
$$
In the radial transform integrate by parts using $(rJ_1(tr))'=trJ_0(tr)$, giving a factor $1/t$ and an integral of $rF'(r)J_1(tr)$. Use $|J_1(u)|\le C u^{-1/2}$ and $\int |F'|\le C\sqrt{w/R}$ on the collar where $r\asymp R$. This proves the bound for $m=0$. Repeat with $\Delta^m F$, whose derivative has integral of its absolute value bounded by $C_{f,m}\sqrt{w/R}\ w^{-2m}$ because $w/R\to0$. Division by $t^{2m}$ and combination with the first bound give (Ed8).

By (Ed3), (Ed5) and (Ed8),
$$
       \lim_{R\to\infty}\limsup_N\mathbb E |D(F)|^2=0.             \tag{Ed9}
$$
Indeed, a dyadic shell $t\asymp s$ up to small fixed $\eta$ costs at most $c(\eta)ws(1+ws)^{-4m}$ with $c(\eta)\to0$. Sum the geometric bounds on both sides of $1/w$. The higher shells cost $o(1)$ in total at fixed $\eta$ by (Ed5) with $m=2$. All estimates apply to arbitrary particle limits at each $R$, which suffices by subsequence extraction. The second identity of (Ed2) and Cauchy–Schwarz now give
$$
          2\beta\,\mathbb E Z(F)^2
            =\rho\int|\nabla F|^2+o(1)=2\beta v_f+o(1)
$$
in the iterated limit. Indeed the error from $D(F)$ is at most its second norm times that of $Z(F)$, which first bounds the latter norm. Here and below a fixed $F$ at each $R$ has mean-zero centered statistic in the particle limit.

## 4. The law and independence

Put $Y_i=(X(D_{r_i})-r_i^2)/\sqrt R$ and $H=\exp(iu Z(F)+i b\cdot Y)$ for real $u,b$. Apply finite-system integration by parts with $v=\nabla F$ to obtain, in the iterated limit,
$$
     \mathbb E[J(v)H]
           =iu\,\mathbb E[H X(|\nabla F|^2)]+o(1).                \tag{Ed10}
$$
To justify the sharp counts, use smooth monotone transitions instead of each disk indicator, passing first to the particle limit. The terms differentiating these transitions have absolute expectations at most
$$
    \frac{C_b}{\sqrt R}\|\nabla F\|_\infty\,R=O_b(w^{-1/2})
$$
there, by the constant intensity and the total variation one of each transition. For fixed $R$ let the transition widths tend to zero. On the left this is justified by (Ed2), Cauchy–Schwarz and convergence of the local counts, since fixed circles are null almost surely. On the right use local moment bounds. Thus (Ed10) holds with error tending to zero, also uniformly for $u$ in compact intervals.

The count $X(|\nabla F|^2)$ converges in second norm to $2\beta v_f$. Its limiting expectation at fixed $R$ is the Dirichlet integral multiplied by $\rho$. The radial weight has total variation $O((Rw)^{-1})$. Integrating the centered disk counts against its derivative and using (27) gives second norm $O(\sqrt R/(Rw))$ for the centered statistic. By (Ed9)–(Ed10), along limits in law of $(Z(F),Y)$ the joint characteristic function $\Phi$ satisfies
$$
                    \partial_u\Phi(u,b)=-u v_f\Phi(u,b).
$$
Here first moments with bounded continuous multipliers pass by the second moment bounds, and the same bounds give tightness. Integration gives $\Phi(u,b)=e^{-u^2v_f/2}\Phi(0,b)$, as required.
