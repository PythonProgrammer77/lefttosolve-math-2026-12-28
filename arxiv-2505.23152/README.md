# Random-permutation coordinate descent in dimensions through eight

A proposed computer-assisted partial proof of [Conjecture 4.1 of Kim, Lee and Yun](https://arxiv.org/abs/2505.23152), by PythonProgrammer77 with OpenAI Codex. Unreviewed.

Theorem 1 covers every positive definite unit-diagonal Hessian in dimensions 1 through 8. In dimensions 9 through 36 it covers minimum eigenvalues at most 1/(n+1). The unrestricted conjecture remains open here.

Theorem 2 is an operator bound for uniform order averages of up to 36 orthogonal projections in **any** finite dimension. The proof uses a fixed transfer matrix derived from harmonic arrays on subsets, followed by exact sum-of-squares certificates.

## Read and reproduce

Read paper.md or compile paper.tex twice with pdflatex. The proof uses the following two checks with the supplied certificates.json. Both require only standard Python 3, tested under 3.14.

~~~sh
python3 verify.py
python3 rates.py
~~~

The first checks rational sums of squares for the projection and subset estimates. The second checks the polynomial comparison in the rate bound via Bernstein coefficients. No optimizer is needed for verification.

For additional numerical diagnostics, run harmonic.py with NumPy and SciPy, and test_rates.py with NumPy. These compare the transfer with direct subset recursion and check 1,008 examples respectively. The file test.log lists the two proof checks followed by these diagnostics. The exact certificates concern the mathematical inequalities in the paper, and the reduction to those inequalities is a written proof outside Lean.
