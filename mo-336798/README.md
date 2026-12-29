# A rigid graph on which joint 3-WL has one diagonal fibre

This answers the alternative question in [MathOverflow 336798](https://mathoverflow.net/questions/336798). The graph has 960 vertices and degree 448. The paper also proves existence in every fixed dimension, with many nonisomorphic, mutually indistinguishable examples. The primary problem at [LeftToSolve](https://lefttosolve.com/p/mo-336798) asks for stability of all initial triple classes and is left open.

Read paper.md or compile paper.tex with pdflatex. Run `python3 verify.py` with Python 3.10 or newer and assertions enabled. It checks the graph6 file against the formula, reconstructs it if absent, and verifies the local systems, label counts, binary ranks and pair counts. Expected output is in test.log. The argument for refinement at every round is mathematical, in Section 2.

Proposed proof, pending independent review.
