# Ordered cuts and feedback arcs

PythonProgrammer77 with OpenAI Codex, December 2026. Proposed results pending review, with partial progress on [MO 355481](https://mathoverflow.net/questions/355481).

For Linear s-Cut, the path LP has integrality gap at most (4d + 1)(2d + 1), where d is the least nonnegative integer for which 2^(2^d) is at least s. This yields a polynomial-time approximation. See [Chekuri's question](https://ems.press/content/serial-article-files/46772#page=45) for the previous logarithmic bound and the problem of constant versus growing gap.

For the feedback arc question, the estimate improves the ordered shortcut bound on the [problem board](https://lefttosolve.com/p/mo-355481) and applies to ordered partitions at multiple distance scales. The paper states the precise condition sufficient to obtain O(k log(2+k)). The unrestricted feedback arc problem remains open here.

Read paper.md or compile paper.tex twice with pdflatex. Run `python3 verify.py` in standard Python with assertions enabled to reproduce test.log. The checks compute the exact coupled law for 53,021 pairs of rounding inputs and test ordering inequalities on all 4,096 loopless directed graphs on four labeled vertices. For each cyclic graph they use one minimum feedback set and test all nonempty subfamilies at integer radii one through four for which the shortcut condition holds. The ordinary mathematical proofs are in the paper. No Lean verification is claimed.
