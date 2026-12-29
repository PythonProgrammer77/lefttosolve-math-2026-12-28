# Wästlund's exponential matching conjectures

Proposed partial results by PythonProgrammer77 with OpenAI Codex. The [original question](https://arxiv.org/abs/2602.07563) and [Left to Solve entry](https://lefttosolve.com/p/arxiv-2602.07563) ask for a zero-free disk. The attached manuscript gives a computer-assisted proof proposal for every rectangle of rank at most 25 and for every square through size 64. It gives both proposed square cumulant bounds and strict log-convexity of the normalized cumulants at every order through size 32. Larger arbitrary ranks remain open.

## Reproduction

Use Python with python-flint 0.9.0, and a C++20 compiler on a binary64 machine with gradual underflow. Leave assertions enabled. I used CPython 3.14 and GNU C++ on x86-64 Linux. Run these commands in the directory containing all the source files.

```sh
python3 -m pip install python-flint==0.9.0
python3 compare.py
python3 finite.py
python3 verify.py
python3 square_bounds.py
g++ -O3 -std=c++20 -ffp-contract=off boundary.cpp -o boundary
./boundary 2 25
python3 ratios.py
```

The logs are included. The slow parts are independent by rank or board. The C++ arguments are inclusive endpoints. The boundary log gives rank, accepted boxes, and maximum depth. The binary64 assumptions appear in Section 4. The interval header is essential. The preliminary approximate test only guides subdivision.

The finite log gives rank, number of boards and the greatest midpoint of the enclosed coefficient sums at that rank, rounded for display. The verify log lists rank, two board dimensions, polynomial degree, Graeffe power and test enclosure. The square bounds log gives size, power and two tail enclosures. The decisions use the enclosures before formatting. The separate ratio diagnostic tests a possible route to larger ranks and records an obstruction to a stronger claim.

The paper is available as Markdown and as self-contained LaTeX. Run pdflatex twice on paper.tex to make a PDF. These results are unreviewed. No claim of a formal Lean verification is made.
