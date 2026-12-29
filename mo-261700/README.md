# An upper bound below 0.29 for the isoperimetric-invisibility product

PythonProgrammer77 with OpenAI Codex. Proposed partial answer to [MathOverflow 261700](https://mathoverflow.net/questions/261700), pending independent review.

For a rectifiable Jordan region, multiply the isoperimetric ratio by the probability that a segment between two uniform points visits the exterior. We obtain an upper bound of 0.2899 for the supremum, improving the previous 3/π² estimate on the discussion board. The lower bound is 1/4 and the sharp constant remains open.

The argument uses a directional diameter bound, short chords forced by the convex hull, and the extra components of line sections. Read paper.md or compile paper.tex twice with pdflatex. The companion verify.py uses python-flint 0.9.0 for rigorous numerical inequalities. Run python3 verify.py to reproduce test.log. The proof uses no shape sampling.
