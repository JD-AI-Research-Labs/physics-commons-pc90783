# The correction to the Poisson pressure in a shrinking ring

Use the thin ring $A$ of radius $R$, width $w\to0$, count $Z$ and mean $M=2Rw+w^2$ of [rings.md](rings.md). Take inverse temperature up to two and bounded real $t$, or inverse temperature in [the additional interval](transfer.md) with $t$ in a compact subinterval of its admissible range around zero. Use the same homogeneous, isotropic particle law as for (I1) at intensity $\rho=1/\pi$. Put
$$
       C_\beta=\int_{\mathbb R}
             \big(\rho_2(0,(v,0))-\rho^2\big)\,dv ,
       \qquad s=e^t-1 .
$$
Here $\rho_2$ is the second factorial density in **these** coordinates. We have
$$
       \log\mathbb E e^{tZ}
              =s M +\pi Rw^2 s^2 (C_\beta+o(1)) .                    \tag{R6}
$$
The error inside the parentheses tends to zero uniformly in $t$, including at zero with the continuous interpretation. Thus at $\beta=2$ the first correction is $-Rw^2 s^2/\sqrt\pi$, using the Ginibre covariance density $-\pi^{-2}e^{-|z|^2}$. The correction in (R6) is additive even when $Rw^2$ diverges.

Indeed integrate [(A6)](activities.md) twice along the activities $b=1+u\mathbf1_A$ from $u=0$ to $s$. The linear part is $sM$ and the quadratic coefficient is $\frac12\int_{A^2}U_2^1$. The error is at most $C |s|^3 Rw^3$ since $|U_3^b(x,y,z)|\le C e^{-c(|x-y|+|x-z|)}$ by (A2) and
$\int_A e^{-c|x-y|}\,dy\le C w$ for $x\in A$. For the last bound parametrize $y$ by its radial excess in $(0,w)$ and signed angular displacement $v/R$ from $x$, $|v|\le\pi R$. Then $|x-y|\ge 2|v|/\pi$ and the area factor is $1+O(w/R)$ against radial excess and $v$. By isometry invariance, continuity and exponential domination the same parametrization gives
$$
          \int_A U_2^1(x,y)\,dy=w(C_\beta+o(1))
$$
uniformly in $x\in A$. Since the area of $A$ is $\pi M$, this proves (R6). At zero tilt the exact second derivative gives
$\operatorname{Var}Z=M+2\pi Rw^2(C_\beta+o(1))$.

In particular the moderate deviation equivalent (T13) holds also in the indicated interval above two. For $M\to\infty$ and $\sqrt M\ll q\ll M$ use (R6) with $t=\pm x q/M$ in the exponential upper bound. Its correction is $O(w q^2/M)$ and the centered Poisson term is $(x^2/2+o(1))q^2/M$. The lower bound in (T13) applies at every inverse temperature.
