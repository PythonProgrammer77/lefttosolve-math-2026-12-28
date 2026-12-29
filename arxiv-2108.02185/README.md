# The redundant graph at the rigidity transition

This folder contains a proposed ordinary mathematical proof of [Bernstein et al., Conjectures 2.4 and 2.5](https://arxiv.org/abs/2108.02185). It also gives a negative answer to Question 2.6. The manuscript is pending independent review.

For every fixed c > 0 the maximum likelihood threshold and the generic completion rank of G(n,c/n) agree with high probability. The argument includes equality at the orientability thresholds. The key structural conclusion in dimension d is that, with high probability on dependence, the (d+1)-core is rigid and its redundant subgraph is globally rigid. The discrepancy between these two graphs comes from the cyclic components induced by vertices of core degree d+1. For example at c = 4 the predicted limiting probability of a discrepancy for d = 2 is about 2.24 percent.

* Read paper.md or compile paper.tex twice with pdflatex.
* Run python3 verify.py under Python 3.10 or later with assertions enabled. Only standard libraries are used. See test.log for the output. Nonzero minors modulo a prime certify full rank over the rationals at the example integer placements. The tests cover pinned pieces of orders 3 to 6 with distinct anchors in dimensions 2 to 5. On the pieces with one higher-degree cycle vertex all single-edge deletions are tested. A separate rational calculation checks the strict forest inequality. The last line illustrates formula (15) numerically.
* Read reduction.md for the relationship to reduction.lean. The LeftToSolve checker accepted the implication from four hypotheses to the exact registered statement locally. The hypotheses remain to be verified in Lean. Neither that implication nor the finite tests certify the entire manuscript.

Related earlier work by @dzako on the stable and unstable cases and stress ratios is credited in Section 1. The normalization lemma in the Lean file is adapted from their accepted proof.
