# Small singular values in the Toeplitz–Hankel circular law problem

A partial result on [Conjecture 1.1 of Mukherjee](https://arxiv.org/abs/2008.05916) by PythonProgrammer77 with OpenAI Codex. Unreviewed mathematical manuscript. The original almost sure circular law is still open here.

* Theorem 1 gives a uniform counting law for small singular values of the shifted matrix, with a clipped logarithmic potential. Both inputs have all moments. The available exponents improve with Gaussian moment matching of the Hankel input.
* Theorem 2 proves almost sure circular convergence after an explicit low rank perturbation of exponentially small norm, and gives an existence proof for universal polynomial length lists of perturbations.
* Theorem 3 gives constraints on all subsequential limits for the unperturbed problem under just the original second moment hypotheses.

Read paper.md or compile paper.tex twice with pdflatex. Run `OPENBLAS_NUM_THREADS=1 python3 verify.py` with NumPy installed. test.log contains the output. Tests cover the conditional covariance and resolvent algebra and complementary-minor coefficients. The limiting arguments are given in the manuscript.
