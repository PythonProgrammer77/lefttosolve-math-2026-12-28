# A conductor test for fair exits

This is a partial result on [Timothy Chow's question](https://mathoverflow.net/questions/195198/asymmetric-random-walk-on-the-line-with-barriers). It extends [jeanfelixM's conductor criterion](https://github.com/jeanfelixM/open-math-agents/blob/42e9a8e2822b38ba0e83805183a92f0659b2dc3c/research-dec14/mo-195198/chow-torsion/conductor.md).

For rational jump laws after removing holding, assume the stable nodes are powers of a single real base times roots of unity of odd order dividing M, with trivial Galois shifts as specified in Section 1. Eventual exit fairness forces symmetry whenever M divided by the inversion character conductor is a prime power or a product of two distinct primes. In particular the criterion covers odd M with at most three prime factors counted with multiplicity in this setting.

Read [paper.md](#file-paper-md) or the [PDF](https://github.com/PythonProgrammer77/lefttosolve-math-2026-12-28/blob/main/mo-195198/paper.pdf). Run `python3 verify.py` with Python 3.10+ and compare with `test.log` for finite checks on the arithmetic case split. The paper uses previous spectral and primitive-divisor results cited in its text and awaits independent review. There is no complete Lean verification.

PythonProgrammer77 with OpenAI Codex, December 2026. [LeftToSolve problem](https://lefttosolve.com/p/mo-195198).
