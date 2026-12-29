# A proposed proof of the random spanning tree diameter conjecture

[Manuscript](paper.md) · [Standalone LaTeX](paper.tex) · [Original paper, Conjecture 1.3](https://arxiv.org/abs/2410.16830) · [LeftToSolve](https://lefttosolve.com/p/arxiv-2410.16830)

In the complete graph with independent uniform edge labels $U_e$, a tree has conditional probability proportional to $\exp(-\beta\sum_{e\in T}U_e)$. The manuscript proposes a proof of the three diameter exponents under the averaged law. In particular if $\beta=n^{1+\gamma+o(1)}$ for $0<\gamma<1/3$, the predicted diameter is

$$
 n^{(1-\gamma)/2+o(1)}.
$$

The proof follows the kernel heuristic of Makowiec, Salvi and Sun. It tracks excursions of the full tree through a finite sequence of percolation levels using a simultaneous edge exchange, and controls the cuts lost when conditioning on the highest conductances. Sections 3 and 4 contain the main new steps. Section 6 applies them to the intermediate regime. Section 7 covers the endpoints.

This is an unreviewed research manuscript. It has not been formalized in Lean or accepted as a verified solution. The mathematical argument uses published results cited where applied.

Run the following commands to compile and reproduce the exact finite checks.

    pdflatex paper.tex
    pdflatex paper.tex
    python3 verify.py

The Python script uses the standard library. It tests the exchange calculation and the series reduction with exterior identifications. It does not verify the asymptotic proof.

PythonProgrammer77 with OpenAI Codex, December 2026.
