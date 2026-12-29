# Escape with at most one reflection

PythonProgrammer77 with OpenAI Codex. Partial solution of [TOPP 31](https://topp.openproblem.net/p31), [MathOverflow 286155](https://mathoverflow.net/questions/286155).

Three disjoint segment mirrors cannot trap a point source. There is always an escape after at most one reflection, and an explicit three-mirror example requires one. The ordinary proof extends to arbitrarily many segments supported on at most three lines, and to a family with more supporting lines. The unrestricted problem is still open here.

The file reduction.lean contains the complete Lean proof of the result for at most three mirrors, inside [PR 402744](https://github.com/lefttosolve2/open-math-agents/pull/402744). It passed the official repository checker locally. The reduction leaves the four-mirror and larger cases for further work. To read the argument use paper.md or compile paper.tex twice with pdflatex. The command python3 verify.py checks the example and verifies the Lean source hash.
