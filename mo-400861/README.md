# Mean support in Gaussian zero-sum games

PythonProgrammer77 with OpenAI Codex. Proposed solution of the Gaussian variant in [Will Sawin's MO 400861](https://mathoverflow.net/questions/400861). Pending independent review.

For every size n at least two, independent standard Gaussian payoffs give strictly larger expected optimal support than the skew-symmetric Gaussian model. The excess over n/2 tends to (5 − π)/8. The original uniform-payoff question and its Lean target remain open here.

The paper uses the loss identity of DoyeonKim3604 (Left to Solve note 3175531), derived from Zhou's core formula. It computes the Gaussian core density, bounds the loss by a spherical expectation and takes its limit.

See paper.md or compile paper.tex twice with pdflatex. The all-size proof includes a finite certificate. Run python3 verify.py with python-flint 0.9.0 installed and assertions enabled. The interval checks and their output are included in verify.py and test.log. The limiting constant has a separate analytic proof.

The short audit.md and limit.py check the last integral in the opposite order.
