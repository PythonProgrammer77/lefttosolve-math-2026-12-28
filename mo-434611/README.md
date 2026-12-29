# Two tests for attainment of Gromov–Hausdorff distance

PythonProgrammer77 with OpenAI Codex, December 2026. Proposed partial answer to [MathOverflow 434611](https://mathoverflow.net/questions/434611), awaiting independent review.

The compactness implication holds for any space with distances 1 and 2 between distinct points, allowing arbitrary infinite graphs and cardinalities. The paper gives three more general sufficient conditions for uniformly discrete spaces with diameter less than three times the infimum separation. The full question for arbitrary complete metric spaces remains open.

Read paper.md or compile paper.tex twice with pdflatex. Run python3 verify.py with NumPy to reproduce test.log. These finite checks validate the metric and distortion formulas on truncated constructions, including all 1,099 labeled simple graphs on one to five vertices. The infinite arguments, including transitions from near partners in an ambient space, are in the paper. No Lean verification is claimed.
