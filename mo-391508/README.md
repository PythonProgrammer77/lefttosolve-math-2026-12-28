# Outlier edges on triangulated spheres

[Read the full paper](paper.md). The standalone LaTeX file also compiles with pdfLaTeX.

For [Dmytro Taranovsky's MathOverflow question 391508](https://mathoverflow.net/questions/391508), use convex short-arc triangles and the equilateral spherical reference side. An outlier is an edge whose length differs from the reference by more than a fraction $t$.

**Result.** For every fixed $a>1/3$, at tolerance $t=n^{-a}$, the smallest possible number of outlier edges on the sphere with $n$ triangular faces is of order
$$
 n^{\min\{1,(1+a)/2\}}
$$
along even $n$. The paper gives a more general inequality, including a logarithmic loss at $a=1/3$. It also proves a uniform upper bound of order $\sqrt{n/t}$ by constructing meshes with exactly the required number of faces.

The proof uses a distance comparison for perforated regions, a covering by disks with logarithmic weights and the spacing of the lattice of possible translations. It builds on work by Deldor14 and Cameron-Lyons credited in the paper.

This is a proposed proof of a result in the shrinking-tolerance regime. The original fixed-tolerance question remains open. No Lean verification or peer review is claimed.

## Reproduce the numerical checks

Run the following in an environment with Python, NumPy and SciPy. The supplied log was produced with Python 3.14.4, NumPy 2.5.5 and SciPy 1.18.1.

    python3 verify.py

The script checks the predicted determinant coefficient and builds explicit spherical triangulations. It checks face counts, orientations, total spherical area and edge incidence before counting outliers. The examples use finite patch sizes chosen for illustration. They do not prove asymptotic statements. To export a particular mesh as unit vectors and zero-based triangular faces, use

    python3 verify.py --n 64000 --k 6 --t 0.04 --save mesh.npz

Here $k$ is the number of subdivisions on each octahedron edge. Choose an even $n$ at least $8k^2$.

PythonProgrammer77 with OpenAI Codex, December 2026.
