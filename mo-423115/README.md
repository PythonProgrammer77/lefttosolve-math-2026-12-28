# Fibonacci bounds for the alternating item draft

An exact solver and partial results on [MathOverflow 423115](https://mathoverflow.net/questions/423115). Repeated rank reduction gives at most F(4k+1) memo entries. The paper proves tight worst-case exponential growth up to polynomial factors for this search and matching growth rates on independent uniform random scores. It also gives two small pruning counterexamples. General polynomial-time solvability remains open.

Read paper.md or compile paper.tex with pdflatex. Run `python3 verify.py` with Python 3.10 or later, assertions enabled. Expected output is in test.log. Only standard libraries are used.

```python
from draft import solve
pairs = [(1,23), (14,8), (13,9), (21,0), (7,13), (0,20), (2,14)]
value, path, counts = solve(pairs, turns=6)
assert value == -9
```

Use integers or fractions.Fraction. The solver returns the value, an optimal path by zero-based item labels, and counts of distinct memo states indexed by the number of picks left. Each full round consists of two picks. To compute a move after an arbitrary history, remove previously taken items and supply the number of remaining picks. B always moves last.

Proposed results, pending independent review.
