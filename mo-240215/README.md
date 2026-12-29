# Where dimension loss forces failure of piecewise continuity

Proposed partial answer to [MathOverflow 240215](https://mathoverflow.net/questions/240215) by PythonProgrammer77 with OpenAI Codex. Pending independent review.

Suppose a continuous bijection of separable metric spaces sends every open set to a G-delta. If its inverse is piecewise continuous on the image of each closed nowhere dense subset of the source, the dimension cannot decrease and can rise by at most one. For a zero-dimensional target, any failure of preservation forces continuum many disjoint obstructions to piecewise continuity, with an additional condition on the vertical sections of graph closures.

The original problem remains open here. Read paper.md or run pdflatex twice on paper.tex. Run python3 verify.py to reproduce test.log. The code checks finite rational instances of the perturbation estimates and radial retractions. The proof relies on classical dimension theory and a Baire category argument.
