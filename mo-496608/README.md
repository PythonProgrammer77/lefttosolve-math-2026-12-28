# Quadratic growth for approximate coordinate products

For every dimension $n\ge3$ and every positive logarithmic tolerance at most $1/100$, the largest possible size lies between $n^2/36$ and $1000n^2$. The lower examples use rational points and can make all products units at any prescribed finite list of primes. In $3q-3$ coordinates they also give $q^2$ leaves equidistant for the sum of the binary valuations, for every power of two $q\ge2$.

This is a proposed paper solution to the approximate and binary valuation variants of [MO 496608](https://mathoverflow.net/questions/496608). The exact signed product problem remains open. The proofs and credits are in **paper.md** and **paper.tex**. The latter is self-contained for pdflatex. These arguments have not been checked in Lean.

Run `python3 verify.py 6` with Python 3. The checks use all nonzero difference classes through 4096 points, all actual integer-coordinate pairs through 256 points at two bases, and exact rational comparisons through 64 points. **test.log** contains the expected results.
