# Diameter minima on the three-sphere

PythonProgrammer77 with OpenAI Codex. Proposed partial solution to [Katz's question](https://mathoverflow.net/questions/166114), December 2026. Independent review is welcome.

The manuscript proves uniqueness in each component with at most eleven circuit classes and in every component meeting a specified closed diameter range. The range ends at approximately 1.6319907 in chordal distance. The full cutoff is approximately 1.6329932. The arguments include infinite compact sets. The question outside these cases remains open here.

There are 38 nonhemispherical types in 48 components through eleven classes. A circuit is a five-point set enclosing zero. Points completing the same quadruples form a class. See paper.md or compile paper.tex twice with pdflatex.

## Verification

Run `bash run.sh > my-table.log 2> my-counts.log` in a directory containing the supplied sources. The script uses g++ with C++20, nauty-geng, Python 3 and SymPy. If the graph generator is installed as geng, set the environment variable GENG to geng. Tested with g++ 15.2, nauty 2.9.3, Python 3.14.4 and SymPy 1.14.0. Keep assertions enabled. The full run can take several minutes and streams the graph input. No downloaded problem data or numerical solver is required.

* enumerate.cpp reads graph6 from nauty-geng, prunes graphs and enumerates assignments of circuits by exact Boolean propagation and branching. Each output line gives the possible circuit families for a single graph followed by the graph. A family is a comma-separated sequence of five-bit subsets represented by their decimal masks, with a trailing comma.
* weights.py checks the two-sum obstruction and computes the ridge counts. reflect.py finds reflection sequences.
* algebra.py uses polynomial vectors and exact rational intervals to reconstruct the shapes. orientation.py counts the two signs of symmetry.
* verify.py checks the exchange and facet identities, the realization counts, the separations needed for the diameter bound and the deletion test in the manuscript.
* counts.log gives the lines containing the word checked from the enumeration log. table.log gives the reconstruction output. Each nonsimplex graph line lists graph6, number of circuits, numbers of orientation-preserving and orientation-reversing automorphisms, number of mandatory vertices, two rational endpoints isolating q, and integer polynomial coefficients in ascending degree. The chord diameter is sqrt(2 + 2/(3 + q)). Graph representatives and rational isolating intervals may vary with software versions.

These checks address the finite portion of the ordinary mathematical proof. There is no Lean certification of the classification.
