# Arbitrary bulk centers and the hard wall

The estimates [(1)](proof.md), [(13)–(14)](linear.md) and [(25)–(27)](sign.md) hold unchanged at any sequence of centers $z_N$ with
$$
 (\sqrt N-|z_N|)/N^{1/4}\longrightarrow\infty .
$$
In particular this covers $|z_N|\le(1-\delta)\sqrt N$ for any fixed $\delta>0$. The same conclusions hold with a hard wall at $\sqrt N$. The order of limits is unchanged. For (26) and the stationary limits, recenter the tests and configurations at $z_N$. This argument supplies the same ranges of exponents as those estimates. It leaves the upper bound at $1/2<\alpha<1$ for $\beta>2$ open.

We use the normalization of [the main proof](proof.md) in both ensembles. In the hard-wall model restrict all particle positions to the disk of radius $\sqrt N$. The negative potential of its neutralizing background $b=\pi^{-1}\mathbf1_{D_{\sqrt N}}$ is $|z|^2/2$ plus a constant inside. [Leblé, §1.1](https://arxiv.org/pdf/2104.05109v4) uses unit density. Multiplying those coordinates by $\sqrt\pi$ produces our normalization, since a dilation changes the logarithmic energy by a constant for fixed particle number.

## 1. Uniformity under tilts

Let $\phi$ be any perturbation used in the proofs, now centered at $z_N$. For fixed $R$ its support is within a fixed distance of $z_N$. We include its tilt parameter in $\phi$, so the confinement is $V_0-\phi$. In particular
$$
 0<a\le 2-\Delta\phi\le b_*<\infty .
$$
The constants here can depend on the fixed smoothing parameters. We verify the same local input with constants depending on $a,b_*,\beta$.

First consider the soft gas. Write $m_0$ for the thermal density for $V_0=|z|^2/2$. In §1 of the main proof we have $m_0\le 1/\pi$ and a disk of radius $s$ on which $m_0\ge1/(2\pi)$, with exterior mass $O(\sqrt N)$. Thus $s\ge\sqrt N-O(1)$. In fact $m_0\to1/\pi$ uniformly at diverging distance inside that disk. Set $u=-\log(\pi m_0)$ there. Then $0\le u\le\log 2$ and $\Delta u=2\beta(1-e^{-u})\ge c u$. On a square of half-width $d$ contained in that disk, centered at the evaluation point, compare $u$ with
$$
 \log(2)\,\frac{\cosh(\sqrt c\,x_1)+\cosh(\sqrt c\,x_2)}{\cosh(\sqrt c\,d)}
$$
in coordinates relative to the center of the square. The maximum principle gives the assertion.

For the hard wall it is convenient to approximate it at fixed $N$. Put
$$
 m_0(z)=\frac{c_k}{\pi}\exp[-k(|z|-\sqrt N)_+^4],\qquad
 V_0=-g*m_0-\beta^{-1}\log m_0+\mathrm{constant}
$$
where $c_k$ gives mass $N$ and the constant fixes $V_0(0)=0$. Then $c_k\uparrow1$ as $k\to\infty$. The equation and convexity of the thermal functional give exactly this thermal density. Indeed, relative to this density the functional difference at fixed mass is a nonnegative entropy plus the nonnegative Coulomb quadratic form of a zero-mass difference. Inside the disk $V_0=c_k|z|^2/2$. Outside, the negative logarithmic potential of the radial density is nondecreasing and the extra potential grows as $k(|z|-\sqrt N)^4/\beta$. Thus at fixed $N$ the particle laws, with or without the bounded tilt, converge in total variation to their hard-wall versions by dominated convergence. The Vandermonde factor has at most polynomial growth. The exterior mass of $m_0$ is $O(\sqrt N)$ uniformly for $k\ge1$.

Let $m$ be the thermal density with the tilt in either construction, which exists by the thermal result cited in the main proof. There are constants $0<c<1<C$ depending only on the indicated bounds such that
$$
 c\le 1-\Delta\phi/(2\pi m_0)\le C
$$
everywhere for sufficiently large $N$ and, for the wall approximation, sufficiently large $k$. This follows from the bulk convergence of $m_0$ on the perturbation support. We claim
$$
                         c\,m_0\le m\le C\,m_0 .                 \tag{28}
$$
For $w=\log(m/m_0)$ one has
$$
 \Delta w=\beta[2\pi m_0(e^w-1)+\Delta\phi].
$$
The function $w$ is bounded for each fixed model. Indeed the Euler equations express it up to a constant by $\beta(\phi-g*(m-m_0))$. Both densities have finite log moment and tails bounded by a constant times $(1+|z|)^{\beta N}e^{-\beta V_0(z)}$, by the same equations and $|z-y|\le(1+|z|)(1+|y|)$. Thus the leading $-N\log |z|$ terms of the two potentials cancel at infinity, with bounded remainder by splitting at $|y|=|z|/2$ and using local integrability of the log singularity. Now $(w-\log C)_+$ is subharmonic and bounded on the plane, hence constant. It cannot be a positive constant by the strict inequality for the Laplacian where $w>\log C$. Apply the same reasoning to $(\log c-w)_+$ to prove (28).

Consequently all the local-law hypotheses used for (3) are uniform. The bulk set is the superlevel disk for the unperturbed soft density or the physical disk for the approximating density. Its exterior mass and the second moment have the required bounds by (28), and the center condition gives (1.16) of [Armstrong–Serfaty](https://arxiv.org/pdf/1906.09848v3) on each region needed at fixed $R$. In particular we can use arbitrary fixed local moments as in the proof of (26). The same estimates (4) and (5) with comparison density $(2-\Delta\phi)/(2\pi)$ follow. For the approximants replace 2 by $2c_k$ before taking $k\to\infty$.

Here are details on the field used after that limit. Throughout the tested regions let $H=g*(X-b)$. Then
$$
 \nabla(H-h)=\nabla\phi-\beta^{-1}\nabla\log m+(1-c_k)z
$$
with $c_k=1$ in the soft case. The logarithmic gradient is uniformly bounded there by (28), the local equation for $\Delta\log m$ and interior estimates. The last term vanishes uniformly at fixed $N$ as $k\to\infty$. Thus the integrated absolute field of $H$ on each unit square has any fixed moment bounded by the corresponding constant times $(1+\sup|\nabla\phi|)$ raised to that power. At fixed $N$ these local field moments pass to the hard law: the integral of each particle's absolute field on any unit square is bounded by an absolute constant. Count estimates and those for any fixed bounded test also pass by total variation. Subsequent arguments can therefore use $H$ and the actual hard-wall Gibbs density.

## 2. Superlinear deviations

The radial profile argument up to (10) is now unchanged in coordinates relative to $z_N$. For the endpoint arguments write $z=z_N+y$ and take $H_{\rm out}$ using positions at relative distance greater than $2s$. In (11) use the harmonic function
$$
                 H_{\rm out}(z_N+y)+z_N\cdot y
$$
in place of $H_{\rm out}$ alone. Its gradient on the relative disk of radius $3s/2$ is the gradient of $H$ minus the field of the particles at relative distance at most $2s$, minus $y$. This follows from $\nabla(g*b)(z)=-z$ there. The latter two terms have integrated magnitude at most $C s^3$ on the count event in §4 of the main proof. The first term does too with probability tending to one, with a choice of $C$ independent of the smoothing parameter. Indeed the integral of $|\nabla h|+|\nabla\log m|/\beta$ has expectation $O_\delta(s^2)$ and can be restricted to at most $s^3$ with high probability. The tilt gradient in the hole proof is at most $|y|$ by $|D(u)|\le u$. For the approximants the additional gradient term vanishes at fixed $N$, so the bound for $H$ with this deterministic tilt term subtracted passes to the limit. The mean-value argument proves (11) for the combined function. This absorbs exactly the linear term in the displaced confinement $|z_N+y|^2/2$. The remaining confinement change uses $|y|^2/2$ as before. Both radial maps stay inside the container.

For completeness the overcrowding upper bound also has a direct version for either ensemble. Let $n=\lceil U+Q\rceil$, $s=\sqrt n$ and write $X_r=X(D_r(z_N))$. For $s>R$,
$$
 \mathbb E\binom{X_R}n
 \le (R/s)^{2n+\beta n(n-1)/2}\,e^{\beta n s^2/2}
        \mathbb E\binom{X_s}n.                                  \tag{29}
$$
To see this, integrate over any $n$ labeled particles with the others held fixed. Substitute their positions $z_N+r y_i$ with $|y_i|<1$. The Jacobian and their mutual interaction give the displayed power of $r$. The quadratic parts in $y_i$ cost the displayed exponential in comparison. The remaining variable factor is a product of absolute powers of affine functions of a common complex dilation $\zeta$ times the exponential of a real linear function of $\zeta$, evaluated at $\zeta=r$. It is subharmonic because its logarithm is. The common rotation average changes neither integral and is nondecreasing in $r$. The full disk of radius $s$ lies inside the wall. Summing over choices proves (29).

For a square containing that disk of side comparable to $s$, AS (1.19) applied without tilt gives a count tail bounded by $\exp(Cn-cj^2)$ above $j\ge C'n$, since its thermal mass is $O(n)$. This passes to the hard limit at fixed $N$. In particular $\mathbb E\binom{X_s}n\le\mathbb E 2^{X_s}\le e^{C''n}$. Equation (29) and Markov give the upper bound with leading cost $(\beta/4)Q^2\log(Q/U)$ whenever $Q/U\to\infty$.

## 3. Linear and smaller deviations

The identities for flows use the **original** uniform background, with $\nabla(g*b)(z)=-z$ at every tested point. All vector fields and maps are supported strictly inside the disk for sufficiently large $N$. There is no wall term. The estimates for the far field, the local variations and the smooth-statistic argument apply with translated centers. In particular (15) uses the global identity $-\Delta H=2\pi(X-b)$ and only local field moments. The first two factorial density bounds follow on interior patches as before.

There is one symmetry issue in the proof of (22). Average the particle configurations over rotations **about the testing center** before taking the one-point expectation there. For each fixed rotation, the estimate on $\mathbb E_t L_v Y$ follows by rotating the field and the test back to the original coordinates and applying (20)–(21). The constants are uniform in the rotation, since the base estimates hold throughout the relevant neighborhood and all perturbations are radial around the testing center. Average this inequality. The patch argument now bounds the oscillation of the circularly averaged intensity and (5) fixes its common limit. This is exactly the intensity needed in all radial mean formulas. No rotation invariance of the actual displaced gas is assumed.

Consequently (23) and the finite-tilt argument give the linear upper tail, and the relative entropy estimate (24) also holds for both displacements. The compactness and stationarity proof in [sign.md](sign.md) uses local estimates only, applied now in recentered coordinates. The limiting intensity and spectral argument therefore yield (25)–(27) as claimed.
