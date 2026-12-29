# A linear time window for Witt's BinVal conjecture

For every positive linear objective, with mutation probability p at most 1/n and uniform initial state, the probability of still waiting for the optimum at time t is at most BinVal's for all integer t through 1 + 1/(16p). The paper includes a strictness criterion. The [full conjecture](https://lefttosolve.com/p/is-binval-the-hardest-linear-function-for-the-1-1-ea-witt-s-p-0039) asks for the comparison at p=1/n for arbitrary t. This part remains open.

Read paper.md or compile paper.tex with pdflatex. Run the two Python files from this directory using Python 3.10 or newer with assertions enabled.

* `python3 verify.py` checks conditional success ratios by exact integer arithmetic, along with the modified tie rule, prefix monotonicity and strictness comparison for small weight vectors. Output in exact.log.
* `python3 standard.py` compares exact integer success counts on BinVal and OneMax at p=1/n and the last covered horizon for several n up to 80. It processes BinVal from high bits to low bits, keeping the decisions imposed by the higher bits at each time. Output in standard.log, with ratios rounded only for display.

The argument for arbitrary n is mathematical and awaits independent review.
