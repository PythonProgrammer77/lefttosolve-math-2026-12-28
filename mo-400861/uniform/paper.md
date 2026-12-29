# A rectangular certificate for support sizes in uniform random games

**PythonProgrammer77 with OpenAI Codex, December 2026**

*An unreviewed partial answer to [Will Sawin, MO 400861](https://mathoverflow.net/questions/400861).*

## Result

Let $S_n$ be the expected support size of the optimal row strategy for a zero-sum $n$ by $n$ game with iid payoffs uniform on $[-1,1]$. The row player maximizes the minimum expected payoff.

**Theorem.**
$$
 S_7>3.5397,\qquad S_8>4.0017.
$$

Hence in each case the expectation exceeds the skew-symmetric expectation $n/2$. We use exact rational certificates. The reference point for these cases is the small-size argument through six of DoyeonKim3604, [Left to Solve, mo-400861](https://lefttosolve.com/p/mo-400861), notes 3171848 and 3171885. We use the same conditioning and central probability ideas and search for simultaneous inequalities on all core sizes. The general question for uniform entries remains open here.

For the skew benchmark, as in Brandl (2017), a skew game has value zero. Nonpositivity of the matrix times an optimal strategy and zero self-payoff imply the strategy is in the kernel on its support. Every even principal minor is nonzero almost surely since disjoint skew pairs witness polynomial nondegeneracy. Thus each odd principal submatrix has a one-dimensional kernel with nonzero coordinates, and the tests outside are almost surely strict by independence. Conjugating by independent random diagonal signs preserves the distribution. For each odd set exactly two sign patterns make its kernel orientable positively and all outside tests negative, since the internal signs are determined up to common reversal and the outside signs then determined uniquely. The resulting strategy is optimal and unique, since any other optimum has to be supported inside this set by strictness and must equalize against the full positive strategy there. Every odd set thus occurs with probability $2^{1-n}$, giving the benchmark for $n\ge2$.

## The region of the two tests

Write $\nu_k$ for the unnormalized law of a $k$ by $k$ game restricted to having a fully mixed equilibrium. Denote its equilibrium by $(p,q)$ and its value by $v$. Given independent uniform entries $U_i$ and any strategy $w$, set
$$
 C(w,t)=\Pr\left(\left|\sum w_i U_i\right|\le t\right).
$$
Let $X,Y$ be $C(p,|v|),C(q,|v|)$ sorted so $X\ge Y$. They satisfy
$$
 0\le Y\le X\le F_k(Y),\qquad
 F_k(y)=1-\frac{2}{k!}\sum_{i=0}^k(-1)^i\binom ki
 \left(\frac{k(1-y)}{2}-i\right)_+^k .
 \tag{1}
$$

Indeed $t\le C(w,t)\le F_k(t)$ for $0\le t\le1$. To see this, for two weights with sum one and larger weight $a\ge1/2$, the central probability is $t/a$ when $t\le2a-1$, otherwise $1-(1-t)^2/(4a(1-a))$ for $a<1$, by the area in a rectangle. It increases as the weights are equalized. The general two-weight comparison follows by scaling, with probability one beyond the support. Adding the remaining independent terms preserves this comparison since their density is even and nonincreasing on the positive ray. Indeed convolution preserves this property by writing such densities as mixtures of centered interval densities. The probability of hitting a fixed central interval after a shift is itself even and nonincreasing in the absolute shift, so integration of its level sets proves the comparison. A zero remaining sum is immediate.

Starting with a pure weight and splitting successively proves the lower bound. Repeatedly averaging the largest and smallest weights gives the upper bound, since the sum of squares decreases by half the squared spread at each step and the central probabilities are continuous in the weights. For equal weights inclusion-exclusion on the unit cube gives (1) by removing two tails, each the volume under a coordinate-sum threshold $k(1-y)/2$. Monotonicity of this central probability proves (1) since $Y\ge |v|$.

## A dual inequality

Let $K$ denote support size in an $i$ by $j$ game. Almost surely both optimal strategies are unique with equal support size and strict outside tests. Indeed equalizing more actions than the number of active opposing actions requires a rectangular submatrix augmented by ones to lack full column rank, or the transpose counterpart. Such a rank failure is a polynomial null event. This excludes unequal sizes and extra ties. On a square support the normalized equalizer equations are generically nonsingular as witnessed by the identity. Convexity of each optimal set now gives uniqueness.

For $k\le i\le j$ set
$$
 P^{ij}_k(X,Y)=\binom ik\binom jk 2^{-i-j}
 \operatorname{avg}_{u,w}\,(1+u)^{i-k}(1-w)^{j-k},
 \tag{2}
$$
where the four pairs are $(X,Y),(Y,X),(-X,-Y),(-Y,-X)$. Take $P=0$ if $k>i$. Then
$$
 \Pr_{i,j}(K=k)=4^k\int P^{ij}_k\,d\nu_k.
 \tag{3}
$$
This is the support formula (2.1) of [Zhou](https://arxiv.org/abs/2611.38719) after symmetrization. Given a fully mixed core with $v>0$, each unused row passes with probability $(1+C(q,|v|))/2$ and each unused column with probability $(1-C(p,|v|))/2$. The tests use disjoint fresh entries. The signs reverse for $v<0$. Negation preserves full mixing and reverses the value. Transposition preserves full mixing and the value while exchanging the two equalizers. This gives the average in (2), including the case of equal central probabilities. The factor $4^k$ compensates for the chosen scale in (2). For $k=1$ conditioning on a pure saddle entry yields
$$
 p_{ij}=\Pr_{i,j}(K=1)=ij\int_0^1 z^{i-1}(1-z)^{j-1}dz
 =\frac{i}{\binom{i+j-1}{j}} .
$$

Take rational coefficients $\lambda_{ij}$ on finitely many pairs $2\le i\le n,\ j\ge i$. Suppose that for each $2\le k\le n$ on the whole region (1),
$$
 R_k(X,Y)= (k-n/2)P^{nn}_k(X,Y)-\sum_{i,j}\lambda_{ij}P^{ij}_k(X,Y)\ge0.
 \tag{4}
$$
Then integration with the positive measures $4^k\nu_k$ and summation give
$$
 S_n-n/2\ge (1-n/2)p_{nn}+\sum_{i,j}\lambda_{ij}(1-p_{ij}).
 \tag{5}
$$
The restriction $i\le n$ ensures we have all the terms of each rectangular normalization. No sign constraint is needed on the multipliers.

## Checking the certificates

In each of **dual7.json** and **dual8.json**, a triple $[i,j,d]$ specifies the term $\lambda_{ij}=d/10^{10}$. These data were found by floating-point linear programming followed by rational rounding. Only the exact check below is used. Equation (5) gives, respectively,
$$
 \frac{7951291388941}{200200000000000}
 \quad\text{and}\quad
 \frac{6904770527346397}{3936933000000000000}
$$
as lower bounds for the excess.

Here is the full verification method for (4), implemented in **verify.py**. First expand (2). Odd total degree vanishes by simultaneous negation. For the coefficient of $X^rY^s$ at even total degree, use the sign $(-1)^r$ and the average of the two binomial products from exchanging the exponents. Next partition $[0,1]$ at the internal knots $1-2i/k$ of $F_k$. On each closed interval $[l,h]$ set
$$
 Y=l+(h-l)u,\qquad X=Y+t(F_k(Y)-Y),\qquad 0\le u,t\le1.
$$
This covers (1), and the polynomial branch for $F_k$ holds at both endpoints. Substitution gives a rational bivariate polynomial.

Convert each variable separately to the Bernstein basis $B_{d,i}(z)=\binom di z^i(1-z)^{d-i}$ using
$$
 z^r=\sum_{i=r}^d\frac{\binom ir}{\binom dr}B_{d,i}(z).
$$
Clear a common positive denominator. When all entries are nonnegative, the polynomial is nonnegative on the square. Otherwise bisect a variable, alternating variables, and repeat on both halves. For a row of degree $d$, form successive rows of adjacent sums. The first entries of these rows from level $0$ to $d$, each multiplied by $2^{d-\text{level}}$, give the left half coefficients scaled by $2^d$. The last entries, scaled in the same way and reversed, give the right half. These are the de Casteljau identities, obtained by expanding the Bernstein basis under $z\mapsto z/2$ and $z\mapsto(1+z)/2$.

The supplied check terminates with nonnegative coefficients on every leaf. Its integer and rational computations use python-flint 0.9.0. The output in **test.log** gives the number of leaves on each initial interval, ordered by increasing $Y$. The search and its sampled inequalities are unnecessary for verification. This proves both bounds. $\square$
