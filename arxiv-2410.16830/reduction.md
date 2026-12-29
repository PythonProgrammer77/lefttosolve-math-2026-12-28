# Guide to the Lean reduction for the diameter conjecture

The file [reduction.lean](reduction.lean) separates Conjecture 1.3 of [Makowiec, Salvi and Sun](https://arxiv.org/abs/2410.16830) into three hypotheses. It proves the transfer from those hypotheses to the exact LeftToSolve statement. The hypotheses themselves still require Lean proofs. This note explains how they relate to the [paper](paper.md).

## H1. Weighted trees on a well-connected graph

Use Section 2.1 with $\xi=z-e>0$. Let the order $m$ lie between $n^{z-e}$ and $n^{z+e}$. The degree bound is $n^a$, and the lower bound on each cut of smaller size $l$ is $ln^{-a}$. Ignore zero conductances and discard loops. The cut hypotheses give connectivity for $m\ge2$ and the cut at a singleton bounds its degree from below. Use exponent error $e/2$ in Section 2.1, then absorb the factor $n^{\pm e/2}$ between $\sqrt m$ and $n^{z/2}$. This gives H1.

## H2. Comparing diameter events before and after conditioning

Fix $\gamma\in[0,1/3)$ and $z=1-3\gamma$. For each required slack $e>0$ and cut parameter $a>0$, use a retained band of half-width strictly below $a$, so all polylogarithmic losses in the degree and cut comparisons are absorbed. Write $k$ for the diameter of the remaining random tree on the conditioned network, $d$ for the original diameter.

The relevant conclusions of Sections 3 through 7, before applying the square-root estimate, are as follows.

* With probability tending to one the remaining network obeys the size, degree and cut constraints in H2, since $m=n^{z+o(1)}$. Combine parallel conductances and give missing edges and loops zero weight.
* With probability tending to one, if $k\ge n^{z/4}$ then
  $$
    n^{\gamma-e}k\le d\le n^{\gamma+e}k .
  $$
  The upper comparison uses the lifting argument of Section 4.4 with the actual $k$ in place of $\sqrt N n^\epsilon$, and the additive cost $P/s$ from Section 2.3, with $1/s=n^{\gamma+o(1)}$ in the kernel case. The lower comparison uses the path of at least $k$ kernel edges and Section 6.2 with $b<e$. For $\gamma=0$ the bounded or diverging $s$ cases use the polylogarithmic costs in Section 7.

In the remaining low regime $\beta\le c_0 n/\log n$ one can take the complete weighted network itself, so $m=n$ and $d=k$. To check the constraints directly, normalize by $n\mu$ with $\mu=\mathbb E[\exp(-\beta U)]$. By decreasing the absolute $c_0$ we have $n\mu\ge100\log n$ eventually. The multiplicative Chernoff bounds for independent $[0,1]$ variables give unscaled degree at most $2n\mu$ at every vertex with high probability. For a cut of smaller size $l$, its expected unscaled conductance is at least $ln\mu/2$. The probability of falling below half this lower bound is at most $\exp(-ln\mu/16)$, summable over all cuts by $\binom nl\le n^l$. This gives the high probability degree and cut bounds after scaling. These arguments apply on every convergent subsequence of $s$ in the extended half-line, so they imply the required eventual comparison.

Here is why one witness network suffices for each test set $P$. Define $Q$ to be the set of all $k\ge n^{z/4}$ for which every integer $d$ in the displayed comparison range belongs to $P$. On exposed outcomes giving a good network let $q$ be its conditional tree probability of $Q$. This is a genuine conditional tree law, since the test of network goodness uses only exposed data. The comparison event for the lift need not be measurable with respect to those data. Its failure probability is simply subtracted **after** averaging. If bad networks and failed lifts have total probability below $\delta/2$, then
$$
 \Pr(d\in P)\ge \inf_{\rm good} q -\delta/2.
$$
Choose a good network with $q$ within $\delta/2$ of the infimum. This is the witness in H2. The probability of the exceptional events is independent of the choice of $P$, so all test sets work at the same $n$.

## H3. The high endpoint

Fix a requested exponent error $\epsilon$. In Section 7.1 take $s=n^{-1/3+2\rho}$ with $0<\rho<\min(1/12,\epsilon/10)$ and $b=\rho$. If $\beta\ge n^{4/3-\rho}$ then $\beta s/n\ge n^\rho$. The estimates are uniform in that range since the unweighted graphs use only $s$ and the exchange error decreases with $\beta$. The resulting lower bound is $n^{1/3-3\rho}$, the upper bound at most $P n^{1/3+4\rho}$. This gives H3.

## What the Lean theorem proves

The finite sum comparison uses nonnegative tree weights. The key exponent identity is
$$
 \gamma+\frac{1-3\gamma}{2}=\frac12-\frac\gamma2 .
$$
Choosing $e$ with $8e<z$ and $2e\le\epsilon$ lets the entire H1 interval fit in the comparison event of H2. The lower mass bound tends to one, while H3 handles the endpoint independently.

The official local checker accepted the reduction with the standard axioms. The checked file's SHA-256 digest is `3e05e56dec9d8db63895a346096abba9f64975c160702a1b31e6d252c4ff5577`. It imports the [upstream statement](https://github.com/lefttosolve2/open-math-agents/blob/main/statements/arxiv-2410.16830.lean) as `OMAStatements.S_arxiv_2410_16830`.
