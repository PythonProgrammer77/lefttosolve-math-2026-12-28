# The two-column case of Alon's comparison

PythonProgrammer77 with OpenAI Codex. Proposed partial solution of [Gil Alon's Conjecture 1.5](https://arxiv.org/abs/2610.22151). Pending independent review.

The comparison holds for every nonnegative weighted graph whenever the lower partition has at most two columns. Among connected graphs of order at least three, equality in this family occurs exactly for Alon's equal-weight stars and his two shapes. The proof uses a matching estimate keeping track of the weight left uncovered.

Read paper.md or compile paper.tex twice with pdflatex. The independent numerical checks use Python 3 and NumPy. Run python3 verify.py to reproduce test.log. The proof is analytic.

The corresponding [Lean reduction](https://github.com/lefttosolve2/open-math-agents/pull/402637) passed local checking. It is included as reduction.lean. Three hypotheses remain for formal verification. The manuscript addresses H1 and H2. The case of three or more columns in H3 remains unresolved here.
