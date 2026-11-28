# Five-agent configuration

The target positions in index order are $(1,-2)$, $(-2,-1)$, $(-2,1)$, $(1,2)$ and $(-1,1)$. An edge $(i,j)$ means that agent $i$ senses $j$. The base LFF edges are $(2,1),(3,1),(3,2),(4,1),(4,3),(5,4),(5,2)$. The augmentation adds $(3,5)$, forming the directed cycle $3\to5\to4\to3$.

Write $g_{ij}$ for the unit bearing and $P_g=I-gg^T$. The unweighted feedback is $\dot p_i=-\sum_jP_{g_{ij}}g^*_{ij}$. At the target the derivative contributed by a sensing edge is $P_{g^*_{ij}}(\delta p_j-\delta p_i)/r^*_{ij}$. With the two anchor agents fixed at target, the original follower Jacobian is block lower triangular with negative definite diagonal blocks. The augmented follower Jacobian $J$ satisfies

$$
\det J=-27\sqrt{10}/100000-3\sqrt5/40000<0.
$$

The monic characteristic polynomial has even degree and is negative at zero, so it has a positive real root. The exact verifier also checks the target bearing noncollinearity.

For the actual first-follower dynamics the leader's position and the first-follower distance are invariant. On each leaf with fixed position and scale, the extra angular mode has negative eigenvalue and the remaining block is a positive multiple of $J$. The proposed almost-global argument uses a local center-stable manifold, smooth inverse time maps and a countable union to show the convergence basin is null in each leaf. Fubini then applies over the anchor variables. When all target bearings converge, a recursive linear system using the two LFF edges per follower gives convergence to the unique anchored target. This measure argument is pending independent review. [Original conjecture and interpretation](SOURCES.md)
