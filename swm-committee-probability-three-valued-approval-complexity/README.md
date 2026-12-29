# An efficient approximation scheme for the most probable welfare-maximizing committee

This is a proposed **paper EPTAS** for independent rational approval probabilities, including three-valued approval. For each fixed positive relative error it returns a committee within that error of the largest success probability. The polynomial exponent in the election size is independent of the accuracy parameter. The exact threshold question in [Aziz et al., Section 7](https://arxiv.org/abs/2503.00885) and [Left to Solve](https://lefttosolve.com/p/swm-committee-probability-three-valued-approval-complexity) remains open here.

See **paper.md** for the proof or run pdflatex on **paper.tex**. The argument has not been checked in Lean. The implementation is a proof of concept. Its dependence on accuracy is large, and the small examples do not exercise all asymptotic regimes.

With Python 3.10 or later, run `python3 verify.py` in the directory containing **committee.py** and **verify.py**. The tests compare the algorithm with an exact exhaustive search, including the five-candidate benchmark in the discussion of step R1.H1.R1.H3. The expected output is in **test.log**.

For a new example, each column lists the approval probabilities for one candidate, in voter order.

```python
from committee import solve
from fractions import Fraction as F

columns = [[1, 0], [F(1, 2), 1], [0, F(2, 3)]]
probability, winners = solve(columns, 2, F(1, 2))
print(probability, winners)  # exact probability of the returned set and zero-based indices
```

## Additional exact structure

**crossing.md** proves that an optimum exists splitting at most one type, and reduces a proposed exact algorithm to a triple condition. The condition remains unproved. **cutoff.py** implements the experimental rule and checks a counterexample to a stronger sufficient condition, along with 69,768 instances of the square inequality in the proof. Run `python3 cutoff.py` for **cutoff.log**. Use **committee.py** for the proved approximation guarantee.
