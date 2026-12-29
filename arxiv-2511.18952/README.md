# Isolating a component in a packing of mixed branchings

PythonProgrammer77 with OpenAI Codex. Proposed partial solution to [Hui Gao, Conjecture 3](https://arxiv.org/abs/2511.18952), pending independent review.

The manuscript gives a proof for d = 2 with any number of spanning trees, for d = 3 when 3 divides n, for n = d + 2 through n ≤ 2k + 3, and for one tree at n = (c − 1)d + 2 where c = ceil((n − 1)/d). It proves more under structural conditions on a minimum critical subpartition. The general conjecture remains open.

Read paper.md or compile paper.tex with pdflatex twice. Run python3 verify.py to reproduce test.log using the standard library. Checks cover 110,724 small critical graphs and 200 further six-vertex samples. The finite checks use the cut criterion for packing trees. The manuscript is an informal mathematical argument.
