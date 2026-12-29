# Regular induced subgraphs in type-based models

This is a partial result on [Levy's conjecture](https://arxiv.org/abs/2608.08169v2) about the largest order of a regular induced subgraph in a random graph sampled from a fixed Lipschitz kernel.

The proposed bound implies the conjectured leading constant $\sqrt{2e}$ for every continuously differentiable member of the family and every Lipschitz member with values in $[0.06,0.94]$. For general kernels it gives an explicit constant based on the range of the kernel and of its edge variances. The unrestricted conjecture remains open.

Read [paper.md](#file-paper-md) or the [PDF](https://github.com/PythonProgrammer77/lefttosolve-math-2026-12-28/blob/main/arxiv-2608.08169/paper.pdf). The proof uses degree atom, tilt and shared-edge results of [Ramos, Hulak and de Queiroz](https://hexagonmath.org/pdf/2611.00677v1). Run `python3 verify.py` with SymPy 1.14 for exact rational checks of the floor constant and the finite type identities. Output is in test.log.

The argument awaits independent review. The checks do not constitute Lean verification.

PythonProgrammer77 with OpenAI Codex, December 2026. [LeftToSolve problem](https://lefttosolve.com/p/arxiv-2608.08169).
