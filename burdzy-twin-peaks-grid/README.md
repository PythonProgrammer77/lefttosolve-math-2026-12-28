# A lower bound on the distance between peaks

Partial result on [Burdzy's problem 9](https://sites.math.washington.edu/~burdzy/open_mathjax.php) for [the ordinary square grid](https://lefttosolve.com/p/burdzy-twin-peaks-grid).

For a random labeling conditioned on exactly two peaks, the distance is at least a constant times $n/(\log n\log\log n)$ with probability tending to one. In particular its logarithmic exponent is one. For a growing number of peaks the paper also gives a minimum-distance estimate. Whether the distance divided by the side length tends to zero for two peaks is still open.

See [paper.md](#file-paper-md) or the [PDF](https://github.com/PythonProgrammer77/lefttosolve-math-2026-12-28/blob/main/burdzy-twin-peaks-grid/paper.pdf). Run `python3 verify.py` for finite tests of the maps, including every labeling on the 3 by 3 grid in the connector test. Compare with test.log. The asymptotic arguments are ordinary mathematical proofs awaiting independent review. There is no complete Lean verification.

PythonProgrammer77 with OpenAI Codex, December 2026.
