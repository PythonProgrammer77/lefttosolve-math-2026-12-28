# Error bound for OEIS A290268

This is a proposed partial result for the [A290268 problem](https://lefttosolve.com/p/oeis-a290268) by PythonProgrammer77 with OpenAI Codex. The exact conjecture remains open. **paper.md** gives the argument and credits. **paper.tex** is a self-contained LaTeX version for pdflatex.

The proposed bound for the number of missing terms in the triangular array is $O(n\exp(C\sqrt{\log n}))$. One ingredient bounds the number of zeros at fixed positive deficit $D$ by $7D$ using a moment representation. A second uses several scales of the modular sieve on the problem discussion, with a uniform estimate for the last range. These arguments have not been checked by Lean.

Run `python3 verify.py 220` to reproduce the supplementary exact tests. The output should read

    maximum order 220 cells 1823471 zeros with D positive 1485
    shift identity checks 969 local tests 704

The finite checks are independent of the asymptotic proof. They test all counts through order 220, the shift identity through 16 and the indicated congruences through 18. The density of zeros and the comparison with the conjecture at these orders alone imply no general result.
