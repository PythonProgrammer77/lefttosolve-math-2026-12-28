# Guide to the formal reduction

The reduction is for [arxiv-2108.02185](https://lefttosolve.com/p/arxiv-2108.02185), using the exact definition of the maximum likelihood threshold in the catalogue. The Lean theorem checks the deduction from H1 through H4. The following is the mathematical justification of the hypotheses, which remain open in Lean.

## H1. Upper bound and the meaning of dependence

Use [Bernstein et al.](https://arxiv.org/abs/2108.02185), Theorems 1.5, 1.11 and 1.19. If the generic completion rank is d+2 then the generic rigidity matrix in dimension d has dependent rows. Their nonzero dependence is the symmetric stress in the definition of dep. A generic placement exists over the reals because only finitely many coordinates are required and the base field is countable.

## H2. A vertex-redundantly rigid subgraph

Every generic placement satisfies the additional direction condition in general. Among any d neighbors, the determinant of their directions is nonzero by algebraic independence, as one sees by specializing to the coordinate basis. The implication on velocities says that the complete graph equations hold on the remaining vertices after each deletion. This is generic rigidity. Apply [Tanigawa, Theorem 4.3](https://arxiv.org/abs/1403.3742) and then Bernstein et al., Theorem 1.18. Using placements of the entire graph does not change this argument since restricting generic coordinates to a subset preserves genericity.

## H3. A complete-graph motion up to a small exception set

Apply Sections 3 through 6 of the paper for each of the finitely many dimensions. Below core emergence use independence as explained in Section 2. On dependence, after deleting the vertices in C outside U and then one additional vertex x, the deletion budget of Section 6 is respected. There is a clique in the closure missing at most the prescribed fraction of the host order. It has linear order, so any motion restricts on it to a trivial infinitesimal Euclidean motion. Extend that translation and skew-symmetric linear map to all the vertices to obtain w. This also works for any positive tolerance by applying the argument with a smaller tolerance first.

## H4. Small remainders in the pruned core

Choose a fixed dimension m in which the graph is independent with high probability by [Peled's Theorem 1.1](https://arxiv.org/abs/2605.25711). Higher dimensions are then independent too, since a full row rank minor stays nonzero as a polynomial after extending the dimension. Work in all the remaining dimensions simultaneously. On dependence take C to be the core and U the set left by the pruning in Section 8. The number removed is tight. The small-set argument there precludes every nonempty small remainder after deleting x with fewer than d external neighbors at every vertex, with a common positive tolerance by taking a finite minimum. The size condition follows from the linear core size.

## What the kernel checks

For any proposed motion the reduction considers the set S where it differs from w. If S is nonempty, H4 supplies a vertex in S with at least d neighbors outside S in the surviving graph. Subtract the two velocity equations on these edges. The difference vector at that vertex is perpendicular to all these directions, hence zero, a contradiction. H2 now applies. The reduction combines the two probability estimates by a weighted union bound, including the graph-weight normalization adapted from [@dzako's accepted calculation](https://github.com/lefttosolve2/open-math-agents/blob/main/proofs/arxiv-2108.02185.R1.H1.lean), and squeezes the stated probability to one.
