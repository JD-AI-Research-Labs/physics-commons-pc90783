# The unaveraged bulk limit minimizes free energy at all temperatures

For every fixed $\beta>0$, any subsequential bulk limit $P$ of either model in [bulk.md](bulk.md), scaled to intensity one as in [uniqueness.md](uniqueness.md), minimizes $\mathcal F_\beta$. We only use the conclusion about the rotational average from §§1–4 of that proof, before invoking uniqueness at high temperature.

We recall three points from [Leblé and Serfaty, *Large deviation principle for empirical fields of log and Riesz gases*](https://arxiv.org/pdf/1502.02970). In the normalization of Boursier and Leblé §6.1 the electric term $W$ is one half of the unit-background functional in Leblé and Serfaty §2.7.4. That functional is the expectation of the configuration energy. In particular it is affine on finite mixtures where the energies are finite. Its lower semicontinuity on stationary processes is Lemma 3.9 there. The specific entropy $\mathcal E$ relative to the unit Poisson process is nonnegative, affine and lower semicontinuous on stationary processes by their Lemma 2.4. The affinity applies to the entropy **per area in the limit**. At finite volume the difference between the mixture of the two relative entropies and the relative entropy of the mixture is bounded by the binary entropy of the mixing weights, by the entropy chain rule.

Let $P_\theta$ be the law obtained by rotating a configuration from $P$ through angle $\theta$. All these laws are stationary of intensity one. Write $m$ for uniform probability on the circle, $\bar P=\int P_\theta\,dm(\theta)$, and for an arc $I$ of mass $t\in(0,1)$ let $Q_I=t^{-1}\int_I P_\theta\,dm(\theta)$. Then
$$
          \bar P=tQ_I+(1-t)Q_{I^c}.
$$
The preceding variational argument gives finite $W(\bar P)$ and $\mathcal E(\bar P)$ and $\mathcal F_\beta(\bar P)=\min\mathcal F_\beta$. The configuration energy is integrable under $\bar P$, hence also under the two components, whose densities relative to $\bar P$ are bounded by $1/t$ and $1/(1-t)$ respectively. The two specific entropies are finite by affinity and nonnegativity. Since both components are admissible, the identity
$$
 \min\mathcal F_\beta
     =t\mathcal F_\beta(Q_I)+(1-t)\mathcal F_\beta(Q_{I^c})
$$
forces **each** to minimize the free energy.

Take arcs shrinking to the identity angle. Rotation is continuous for the vague topology on locally finite configurations, so testing against bounded continuous functions and using dominated convergence gives $Q_I\Rightarrow P$. The two lower semicontinuity statements now give $\mathcal F_\beta(P)\le\min\mathcal F_\beta$. This proves the claim without requiring rotation invariance of $P$ or continuity of the free energy under arbitrary mixtures. It does not assert uniqueness of the minimizer at $\beta>2$.
