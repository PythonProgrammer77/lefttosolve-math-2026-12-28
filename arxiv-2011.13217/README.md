# The giant-component boundary for random Maker–Breaker games

This is a partial result on [Larcher's Conjecture 5.1](https://arxiv.org/abs/2011.13217). The manuscript is an ordinary mathematical proof proposal, pending independent review.

For edge size s = m + 2 and m ≤ b < 2m the threshold constant at scale n^(1−s) is (s−2)!. For every other parameter choice in the conjecture, Breaker still wins with high probability at some strictly larger constant. Sharpness at a higher constant remains open there.

Inside the solved parameter range the manuscript also gives the order of displacement of the median from the giant transition for b > m. For example, with two Maker moves and three Breaker moves on four-element edges, the median of p n³ / 2 is 1 + Θ(n^(−1/4)).

* Read paper.md, or compile paper.tex twice with pdflatex.
* Run python3 verify.py with assertions enabled. The deterministic output is in test.log. This checks play with endpoints preclaimed, all listed split and cap tests, and simultaneous choices of cuts in small examples. Floating point weight tests are supplemented by exact rational checks at integer exponents. No finite test certifies the random graph limit.
* The registered statement is [arxiv-2011.13217](https://lefttosolve.com/p/arxiv-2011.13217). The official local checker accepted reduction.lean. It verifies monotonicity in the board and in edge probability, the range of the probability and the implication from three hypotheses to the exact target. H1 is Theorem 1 in the parameter range above, at fixed densities. The mathematical argument for H1 is in the manuscript. H2 and H3 respectively ask for convergence of the scaled median and a shrinking transition window in the remaining cases. All three still require Lean proofs.
