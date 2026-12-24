# Centered moderate upper bound at inverse temperatures up to two

This short argument records exactly how we use [Xinyi Bai's earlier result, #6452](https://github.com/OpenRSI-Foundation/physics-commons/issues/6452). The bound in this note is already in that work. We replace its passage between wall models and the estimate on a tilted count with the direct local estimates above. This isolates what is needed for a transfer to moving centers. Only the finite inequalities below are imported from the submission. We do not use its Lemma 3.3.

Fix $0<\beta\le2$. Consider first the original **soft ensemble centered at zero**. For fixed $R\ge4$ we have
$$
 \limsup_N P(|\nu|\ge q)\le4\exp[-c_\beta\min(q^2/R,q)]\qquad (q>0).
$$
Indeed, the mean disk count converges to $R^2$ by stationarity and intensity in [sign.md](sign.md). Split the indicator into a smooth radial cutoff $f$, changing from one to zero between $R-1$ and $R+1$, and the signed remainder $w$. Use a fixed smooth transition with bounded derivatives, valued in $[0,1]$. Both $\nabla f$ and $w$ are supported in that annulus $A$.

Use [Bai, Proposition 3.1 and Corollary 2.3](https://github.com/wwwbxy123/physics-commons-solutions/blob/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783/PROOF.md). We state the inputs to indicate the role of the restriction on $\beta$.

* Under the tilt by $\exp[t X(f)]$ with $|t|\|\Delta f\|_\infty\le\beta$, the variance of $X(f)$ is at most $\beta^{-1}\mathbb E_t X(|\nabla f|^2)$. This uses the smooth weighted complex derivative estimate after multiplication by the holomorphic Vandermonde. The coefficient of the regularized plurisubharmonic log term is $(2-\beta)/2$. The centered observable times the Vandermonde has zero holomorphic projection by simultaneous rotation and antisymmetry, which explains the centering requirement here.
* For $|w|\le\mathbf1_A$ the log moment generating function of $X(w)-\mathbb E X(w)$ is bounded by $(e^{|t|}-1-|t|)\mathbb E X(A)$. The finite Lorentzian polynomial argument in that work uses [Brändén–Huh, Theorems 2.25 and 2.30](https://arxiv.org/abs/1902.03719) and the negative type of the distance raised to $\beta$ in this range.

For $|t|\le t_0(\beta)$ sufficiently small, the tilt is precisely a confinement change by $-tf/\beta$ with Laplacian of the resulting confinement between one and three. The bound (3) in [the main proof](proof.md) applied to a covering of the annulus gives $\mathbb E_t X(A)\le C_\beta R$ for all large $N$ uniformly at these tilts. Thus the log moment generating function of $X(f)-\mathbb E X(f)$ has second derivative at most $C_\beta R$ and vanishes with its first derivative at zero. Both centered log moments are therefore at most $C_\beta R t^2$ on the indicated interval. For either sign apply Markov's inequality at a sufficiently small positive constant times $\min(q/R,1)$ for each term with threshold $q/4$. The remaining mean error is below $q/2$ for all sufficiently large $N$. The union bound proves the assertion.

As usual, for any fixed threshold and radius the probability passes to a point-process limit by absence of boundary points. The count takes integer values, so the event can be represented using half-integer cuts. This transfers the estimate whenever the recentered limit is identified with the centered soft limit.
