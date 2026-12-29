# The first attack in eternal coloring on even random graphs

Partial results on [Conjecture 1.3 of Dvořák, Herrman and van Hintum](https://arxiv.org/abs/2001.08705). For play through the first Bob move in round two, Theorems 1 and 2 determine the leading constant by finite linear programs with an explicit truncation bound. Alice's upper bound extends to a linear number of moves in that round. Theorem 4 forces any successful defense near the conjectured bound to concentrate a color from a preannounced set at logarithmic scale outside two target neighborhoods. The unrestricted infinite game remains open here.

Read paper.md or compile paper.tex with pdflatex twice. Run `python3 verify.py` with SciPy installed and assertions enabled. SciPy suggests supports and dual multipliers. The script verifies each displayed optimum in exact rational arithmetic, including every constraint of the symmetric program after deletion of redundant patterns. The three-target identity checks supplement the algebraic proof. The finite computations do not verify the probabilistic arguments.

Proposed results, pending independent review.
