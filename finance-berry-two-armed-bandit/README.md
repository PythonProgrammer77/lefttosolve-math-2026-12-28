# A uniform low-mean bound for Berry's Conjecture B

For two independent Bernoulli arms with positive beta prior parameters, take the arm with weakly higher mean and weakly smaller prior mass. The manuscript proves this is optimal whenever 16 n y ≤ 1, where y is the lower mean and n + 1 is the number of trials remaining. The proof proposal is pending review. The unrestricted [conjecture](https://lefttosolve.com/p/finance-berry-two-armed-bandit) remains open.

Read paper.md or compile paper.tex twice with pdflatex. The proof uses a test after a block of observations, a weighted estimate of the upper tail of the rival's beta prior and a simultaneous induction across a failure. The earlier shortfall comparison and exchange-recursion contributions are credited in the text.

Run python3 verify.py with assertions enabled. Only the standard library is needed. The script uses exact fractions throughout, checks 504 comparisons against direct dynamic programming and checks intermediate inequalities, including the block bound. Its last test verifies a counterexample to a different, stronger monotonicity idea. See test.log for the results. The finite checks serve as examples and do not certify the general proof.
