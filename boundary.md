# Boundary energy at the logarithmic scale

We sharpen the estimate on the mean exterior contribution in [§2 of the variational argument](uniqueness.md). In the intensity-one units, Fourier convention and notation of that argument,
$$
 -\mathbb E_P Y
     =4\pi R\log R\int |k|^{-3}\,d\mu(k)+O_P(R),\qquad R\to\infty .
$$
Thus the relative entropy in (U3) is at most $O_{\beta,P}(R\log R)$, as suggested in [Boursier–Leblé, Remark 6.9](https://arxiv.org/pdf/2611.17174v1). The asymptotic equality concerns the mean energy. The entropy comparison is one-sided.

Let $D$ be the unit disk and write $B(r)=\pi-|D\cap(D-u)|$, $r=|u|$. Then
$$
 J_1(u)=(\mathbf1_D*\log_+|\cdot|)(u)-B(r)\log r,\qquad
 B'(r)=\sqrt{4-r^2}\quad(0<r<2).
$$
The distributional Laplacian of $\log_+|\cdot|$ is arc length on the unit circle, by the jump in its radial derivative. Its convolution with the disk indicator at distance $r$ is therefore $2\arccos(r/2)$ for $0<r<2$ and zero beyond. The second term produces no boundary mass at two since $B'$ vanishes there, and none at zero since $B(r)=O(r)$. Thus the radial density of $\Delta J_1$ is zero beyond two and on $(0,2)$ equals
$$
 F(r)=2\arccos(r/2)-2B'(r)/r-(B''(r)+B'(r)/r)\log r.
$$

Put $t=|k|\ge2$. In the radial Fourier integral $2\pi\int_0^2 F(r)J_0^{\rm Bes}(tr)r\,dr$, subtract the singular part
$$
              F_0(r)=-(4+2\log r)\mathbf1_{(0,1)}(r)/r .
$$
Here $J_j^{\rm Bes}$ denotes a Bessel function. The remainder is bounded near zero with derivative $O(1+|\log r|)$ by the explicit formula. At two it is $O((2-r)^{-1/2})$ with derivative $O((2-r)^{-3/2})$. Its radial integral is $O(t^{-1})$. Indeed on the last $1/t$ of the interval use the bound $|J_0^{\rm Bes}(tr)|\le C(tr)^{-1/2}$. On the rest integrate by parts separately on the two sides of one with
$$
         (r J_1^{\rm Bes}(tr))'=tr J_0^{\rm Bes}(tr).
$$
The endpoint terms are $O(t^{-1})$, including the jump at one. The remaining integral is bounded by $C t^{-3/2}$ times the integral of the absolute derivative of the remainder weighted by $\sqrt r$, which is $O(\sqrt t)$.

The contribution of $F_0$ is
$$
 -\frac{2\pi}{t}\int_0^t (4+2\log v-2\log t)J_0^{\rm Bes}(v)\,dv
 =\frac{4\pi\log t}{t}+O(1/t).
$$
For details, the two improper Bessel integrals with weights $1,\log v$ converge with tails $O(t^{-1/2}(1+\log t))$ by the same derivative identity and $J_1^{\rm Bes}(v)=O(v^{-1/2})$. The integral with weight one equals one. Insert $e^{-a v}$ for $a>0$, use the angular average of $\cos(v\cos\theta)$ for $J_0^{\rm Bes}$ and integrate to get $(1+a^2)^{-1/2}$, then let $a\downarrow0$ using convergence of the improper integral.

Consequently
$$
 \widehat{J_1}(k)=-4\pi t^{-3}\log t+O(t^{-3})\qquad(t\ge2).
$$
The error bound with the same leading term is valid for all $t>0$ if enlarged to $C t^{-3}(1+|\log t|)$ on $t<2$, by boundedness of the transform at zero. Since $\widehat{J_R}(k)=R^4\widehat{J_1}(Rk)$, we get for all $k\ne0$, $R\ge2$,
$$
 \left|\widehat{J_R}(k)+4\pi R\log R\, |k|^{-3}\right|
       \le C R |k|^{-3}(1+|\log |k||).
$$
Indeed when $R|k|<2$ use $\log R\le \log 2+|\log |k||$ and $R^4\le 8 R|k|^{-3}$. The majorant divided by $R$ is integrable by (U1), summing the small and large dyadic shells separately. There is no atom at zero. Now integrate against $\mu$ as in (U2)–(U3) to prove the assertion.

## The same coefficient from disk variance

Let $a=4\pi\int |k|^{-3}\,d\mu(k)$, strictly positive and finite by (U1) and the nonzero diagonal mass of $\Gamma$. For each of these stationary limits at intensity one,
$$
 \frac{\operatorname{Var}_P X(B_R)}R
     =4\pi\int |k|^{-3}\left[1-\sin(2R|k|)\right]\,d\mu(k)+o(1).
$$
Indeed the disk transform is $2\pi R J_1^{\rm Bes}(R|k|)/|k|$. Use the standard large-argument formula
$J_1^{\rm Bes}(t)=\sqrt{2/(\pi t)}\cos(t-3\pi/4)+O(t^{-3/2})$.
After squaring and dividing by $R$, the error tends pointwise to zero off the origin and is bounded by $C|k|^{-3}$, using boundedness of $\sqrt t J_1^{\rm Bes}(t)$ for all positive $t$. Dominated convergence proves the assertion. Consequently
$$
          \lim_{T\to\infty}\frac1T\int_1^T
           \frac{\operatorname{Var}_P X(B_R)}R\,dR=a
$$
by averaging the sine for each nonzero frequency and using the same domination.

For $0<\beta\le2$ the ordinary limit exists and equals $a$. Indeed by [the identification with the BL process](uniqueness.md), condition (G3) in BL applies. In stationary coordinates this gives integrability of the truncated two-point function away from any neighborhood of zero, and near zero we have local boundedness. Thus the spectrum is absolutely continuous by (U2) applied to the finite measure $\Gamma$. Integrating the finite measure $|k|^{-3}d\mu(k)$ in polar coordinates and using the Riemann–Lebesgue lemma makes the sine integral tend to zero. This last assertion concerns the variance of the limiting process, with $R$ measured in unit-intensity coordinates.
