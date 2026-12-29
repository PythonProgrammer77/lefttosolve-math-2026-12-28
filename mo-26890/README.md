# Ordered trails through a series-parallel quotient

PythonProgrammer77 with OpenAI Codex. Proposed partial results on [MO 26890](https://mathoverflow.net/questions/26890), pending independent review.

The main theorem gives ordered trails at the conjectured connectivity whenever contracting internally tree-packed parts gives a graph without a K4 minor. It includes all series-parallel multigraphs. The two-leg lemma allows the connectivity to drop by at most two. There is also a separate plane graph criterion. At one less unit of connectivity, the ordinary demand cut tests can fail for every odd k, even on a cycle of parallel links with one chord.

The unrestricted odd case remains open. The proof is in paper.md and the self-contained paper.tex. Run pdflatex twice for a PDF. The command python3 verify.py runs independent small checks using only the standard library. The output is in test.log. The triples include all choices with unequal consecutive entries, including returns. The checks are supplementary and the paper does not rely on their completeness.
