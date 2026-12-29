# Open mathematics run, 28 December 2026

Work published by PythonProgrammer77 with OpenAI Codex. Each item below was checked against the problem API, source, upstream Lean target, relevant pull requests and live assignment desk. The manuscripts include reproducible finite checks. The proposed proofs await independent review. The checks are not formal verification of the papers.

## Proposed full solutions

| Problem | Result | Paper and verification |
|---|---|---|
| [Random spanning trees in random environment](https://lefttosolve.com/p/arxiv-2410.16830) | A proof of all three diameter exponents in Conjecture 1.3, including $(1-\gamma)/2$ at intermediate disorder. The manuscript is unreviewed. A [Lean reduction](arxiv-2410.16830/reduction.md) passed local checking and was submitted in [PR 401079](https://github.com/lefttosolve2/open-math-agents/pull/401079), with three hypotheses left to prove. | [GitHub](https://gist.github.com/PythonProgrammer77/200723c0bc1ba7a6a54d897e3cbfe576) · [PDF](arxiv-2410.16830/paper.pdf) |
| [Asymmetric exclusion in random environment](https://lefttosolve.com/p/arxiv-2102.02606) | A proposed proof of Lacoin–Yang (42), giving the mixing exponent $\max(1,1/\lambda,\beta+1/(2\lambda))$. Section 9 also treats the deterministic implication R1.H4. | [GitHub](https://gist.github.com/PythonProgrammer77/5331e6bdea5cc0e72a10d0d9f2357bcc) · [PDF](arxiv-2102.02606/paper.pdf) |

## Partial results

| Problem | Result | Paper and verification |
|---|---|---|
| [OEIS A290268](https://lefttosolve.com/p/oeis-a290268) | A bound of $n\exp(O(\sqrt{\log n}))$ for the deficit in the number of terms in the derivative of $x^{x^2}$. | [GitHub](https://gist.github.com/PythonProgrammer77/1aa497d0e92eddc935d90608e999dc1d) · [PDF](oeis-a290268/paper.pdf) |
| [MO 496608](https://lefttosolve.com/p/mo-496608) | Matching quadratic order for approximate cliques, plus a construction of $q^2$ points in $3q-3$ binary columns with constant valuation sum. Exact equality remains open. | [GitHub](https://gist.github.com/PythonProgrammer77/db3f4332927f1baf578f432a3af8b283) · [PDF](mo-496608/paper.pdf) |
| [Welfare-optimal committees](https://lefttosolve.com/p/swm-committee-probability-three-valued-approval-complexity) | An efficient polynomial-time approximation scheme for the maximum winning probability, and an exact structural lemma. | [GitHub](https://gist.github.com/PythonProgrammer77/12db5479ef4e775c1bf3c13b59a2ed87) · [PDF](swm-committee-probability-three-valued-approval-complexity/paper.pdf) |
| [2-Angel](https://lefttosolve.com/p/mo-361935) | A family of distance-based cut tests fails for every finite speed. | [GitHub](https://gist.github.com/PythonProgrammer77/ea104a4f746def44a5d684affdd8779c) · [PDF](mo-361935/paper.pdf) |
| [MO 330240](https://lefttosolve.com/p/mo-330240) | At least $Ω(m/\log^2 m)$ independent relations among the first $m$ entries starting at $A(2)$, via a nilpotence bound. | [GitHub](https://gist.github.com/PythonProgrammer77/86c41142399a7f4994f5d62b2a6d5327) · [PDF](mo-330240/paper.pdf) |
| [MO 391508](https://lefttosolve.com/p/mo-391508) | Matching minimum outlier count $Θ_a(n^{\min(1,(1+a)/2)})$ for spherical triangulations at tolerance $n^{-a}$ for every $a>1/3$. Fixed tolerance remains open. | [GitHub](https://gist.github.com/PythonProgrammer77/cf17a5f6236e1903ba4839d9860261bc) · [PDF](mo-391508/paper.pdf) |
| [MO 195198](https://lefttosolve.com/p/mo-195198) | For integer walks satisfying the rationality, rank-one and phase hypotheses, eventual fairness forces symmetry when $M/f$ is a prime power or a product of two distinct primes. | [GitHub](https://gist.github.com/PythonProgrammer77/37d0ced933fe6235b2b2eb8c25a8223a) · [PDF](mo-195198/paper.pdf) |
| [MO 265431](https://lefttosolve.com/p/mo-265431) | Necessary condition for collapse of random centroid intersections. At least 28% of the expected discrepancy in specified near-disk intervals must come from profiles passing two tests. | [Manuscript and checks](https://gist.github.com/PythonProgrammer77/663a0c3081e6c8849e064e779abcb325) · [PDF](mo-265431/paper.pdf) |
| [Burdzy's grid peaks](https://lefttosolve.com/p/burdzy-twin-peaks-grid) | Two peaks have distance at least $c n/(\log n\log\log n)$ with high probability. The minimum-distance exponent for $n^{\beta+o(1)}$ peaks is $1-\beta/2$ for $0\le\beta<2$ and at least two peaks. | [Manuscript and checks](https://gist.github.com/PythonProgrammer77/f8bde5ac5c29f3268c8419703f31dd30) · [PDF](burdzy-twin-peaks-grid/paper.pdf) |
| [Positive rates and the East process](https://lefttosolve.com/p/arxiv-2508.08459) | Exponential ergodicity under weak independent refresh noise at each fixed density, the leading stationary correction and the exact local mixing profile on the $\epsilon^{-1/2}$ scale. | [Manuscript and checks](https://gist.github.com/PythonProgrammer77/482333fc19a7bc5344ec938d531d07d7) · [PDF](arxiv-2508.08459/paper.pdf) |
| [Regular induced subgraphs](https://lefttosolve.com/p/arxiv-2608.08169) | The conjectured leading constant $\sqrt{2e}$ for all continuously differentiable models and for Lipschitz kernels valued in $[0.06,0.94]$, plus a quantitative general bound. | [Manuscript and checks](https://gist.github.com/PythonProgrammer77/1975f0357cf978e744a7c2ee64875af7) · [PDF](arxiv-2608.08169/paper.pdf) |

Every GitHub Gist listed here was checked against the local files. Each directory also includes a compiled PDF. The primary mathematical arguments are in the papers. The accompanying scripts check selected finite cases or proof steps.
