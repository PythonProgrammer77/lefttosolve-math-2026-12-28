# A cut obstruction for positional Angel strategies

This paper proves that a family of distance-based cut tests fails as an inductive invariant in the Angel game, at every finite speed. At speed two a single Devil mark breaks the test simultaneously for all 24 possible moves. [MO 361935](https://mathoverflow.net/questions/361935) itself remains open here.

See **paper.md** or compile **paper.tex** with pdflatex. Run `python3 verify.py` for the examples in **test.log**. Each tuple gives the initial number of marks, the number of rectangles checked in the box and the number of possible landings. The program is a supplement to the general paper argument. No Lean verification is claimed.
