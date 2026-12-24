# Both signs at the square-root scale

Here is one consequence of [the surface variance and entropy estimates](sign.md) for all fixed $\beta>0$. It applies in either model at all [the bulk centers](bulk.md). For $R$ sufficiently large and all $\sqrt R\le q\le R$,
$$
 \liminf_{N\to\infty} P(\pm\nu\ge q)
       \ge \exp(-C_\beta q^2/R).                                    \tag{32}
$$
In particular for **every** fixed $x>0$ each of the tails beyond $x\sqrt R$ is bounded below by a strictly positive constant, uniformly at large $R$ in the indicated particle limit.

Indeed choose $A\ge2$ fixed and large, and use the maps in [§5 of the linear bound](linear.md) with displacement $\lambda=Aq/R$ and a fixed width $W$ sufficiently large in terms of $A$. The absolute area-count changes at $R\pm\lambda$ are at least $(2A-1)q$ for all large $R$. By (27) the probability of missing the threshold in the desired direction after the displacement has limsup at most
$$
 \frac{2C_\beta R}{(2A-2)^2 q^2}\le\frac{2C_\beta}{(2A-2)^2}.
$$
Take $A$ large enough to make this less than $1/2$. By (24), with this fixed width, each relative entropy is at most $C_A\lambda^2 R$ in limsup. The binary entropy inequality gives (32), absorbing the additive constant since $q^2/R\ge1$. For $x<1$ use monotonicity at $q=\sqrt R$.

For example, (27) and (32) imply
$$
 c_\beta R\le\liminf_N\operatorname{Var}X(D_R)
 \le\limsup_N\operatorname{Var}X(D_R)\le C_\beta R .
$$
For the lower bound take independent copies of the count and use half the expected squared difference, restricting to copies on opposite sides at distance at least $2\sqrt R$. For $0<\beta\le2$ the [centered upper estimate](moderate.md) and [transfer to the bulk](uniqueness.md) give the matching exponential order for (32) when $q/\sqrt R$ tends to infinity. The lower bound (32) uses neither uniqueness nor a comparison of wall models.
