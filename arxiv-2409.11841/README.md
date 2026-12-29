# Holes and connected components in super-Brownian motion

Proposed partial results for [Perkins and Sénizergues, Remark 1.11](https://arxiv.org/abs/2409.11841). The planar theorem gives a sharp exponent 1/2 for the size of the largest local hole around a terminal-mass-typical point. In three dimensions, points belonging to components of positive diameter have packing dimension strictly below two. Both connectedness questions remain open here.

Read paper.md or compile paper.tex twice with pdflatex. Run `python3 verify.py` with standard Python and assertions enabled. The script checks the second-moment normalization (17) at rational parameters and simulates the finite branching genealogy without using the distinguished-line change of law. The example log reports each sample mean and its estimated standard error. These tests check finite identities and implementation details. The geometric and asymptotic proofs are in the manuscript and await independent review.
