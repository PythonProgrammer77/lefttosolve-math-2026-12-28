# A quantitative lower bound for regular induced subgraphs of type-based random graphs

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial solution of [Levy's Conjecture 1.3, arXiv:2608.08169v2](https://arxiv.org/abs/2608.08169v2). This proposed proof awaits independent review. It uses degree probability estimates from a recent preprint.*

## 1. Result

Let $W$ be a fixed symmetric Lipschitz kernel on the unit square with values bounded away from zero and one. Sample $n$ independent uniform types on $[0,1]$. Given the types $x_i$, put in the edges independently with probabilities $W(x_i,x_j)$. Write $F$ for the largest order of a regular induced subgraph.

Set $w=W(1-W)$ and use the parameters
$$
 m=\max W-\min W,\quad a=\min w,\quad b=\max w,\quad R=\frac{b-a}{b+a},
$$
$$
 M=1+\frac14\min\left\{\frac{(b-a)^2}{4a^2},
             \max\left(\frac12,\frac{R^2}{1-R}\right)\right\}.
$$

**Theorem 1.** If $m>0$, then for every fixed $c$ with
$$
 0<c<\sqrt{\frac{2e}{m\sqrt M}},
 \qquad \Pr\{F\ge c\sqrt n\}\longrightarrow 1. \tag{1}
$$
The threshold for $c$ may also be computed on any fixed subinterval $J$ of positive length, using extrema on $J^2$ and multiplying the result by $\sqrt{|J|}$. A constant restriction gives every fixed $c$.

In particular this proves the conjectured lower bound $(\sqrt{2e}-o(1))\sqrt n$ in each of the following cases.

* The kernel has values in $[0.06,0.94]$. Indeed $a\ge0.0564$, $b\le1/4$, $m\le0.88$ give $m\sqrt M<0.993$.
* There are intervals $J$ of arbitrarily small length with $\operatorname{osc}_{J^2}W\le(1+o(1))|J|$. In this case $M$ for the restricted kernel tends to one.
* The diagonal function is monotone and $W$ is differentiable as a function of two variables at almost every point of the diagonal, with respect to length on the diagonal. To see this, the Lipschitz function $x\mapsto W(x,x)$ need not have small absolute derivative if it oscillates. When it is monotone, however, its average absolute derivative is strictly less than one. At a differentiability point with absolute diagonal derivative at most one, symmetry makes the two partial derivatives equal. First-order approximation on shrinking centered squares gives the preceding condition.

For a continuously differentiable kernel, the required point exists by the mean value theorem even if the diagonal function oscillates.

The question was motivated by [Dyson and McKay's upper bound](https://arxiv.org/abs/2604.08215). The earlier version of Levy's preprint was superseded by v2, which states the leading constant as a conjecture. [Ramos, Hulak and de Queiroz, *Regular induced subgraphs in bounded independent-edge arrays*](https://hexagonmath.org/pdf/2611.00677v1), abbreviated RHQ, proved the square-root order in this family. We use their full degree atom lower bound, tilt and shared-edge estimate (Lemmas 2.1, 2.4 and 3.1), and their method of weighting a success by its reciprocal probability. Our new ingredients are a path of type distributions with uniform average, a differential entropy estimate retaining the Gaussian constant, and the passage from the resulting profiles to high probability with the leading constant. The case where (1) and all its restrictions fall below the conjectured value remains open here.

## 2. Profiles and a path with uniform average

For a probability law $\mu$ on the type interval define
$$
 f(x)=\int W(x,y)d\mu(y),\quad v(x)=\int w(x,y)d\mu(y),\quad
 (Cg)(x)=v(x)g(x)+\int w(x,y)g(y)d\mu(y).
$$
Inner products in this section use $\mu$. We have
$$
 \langle g,Cg\rangle=\tfrac12\iint w(x,y)(g(x)+g(y))^2\,d\mu(x)d\mu(y)
 \in [a\|g\|_2^2,2b\|g\|_2^2].
$$
Write
$$
 E(\mu)=\min_{\lambda\in\mathbb R}\langle f-\lambda,C^{-1}(f-\lambda)\rangle,
 \qquad g=C^{-1}(f-\lambda)
$$
using the minimizing $\lambda$. Thus $\int g\,d\mu=0$. The normal equation for the minimizer gives
$$
 \lambda=\frac{\langle 1,C^{-1}f\rangle}{\langle 1,C^{-1}1\rangle}.
$$
In particular $|\lambda|$ is bounded by a constant depending only on $a,b$. For bounded data the inverse has a bounded representative in the uniform norm, since $g=(f-\lambda-\int w(\cdot,y)g(y)d\mu(y))/v$ and its $L^2$ norm is bounded. Here and below constants may depend on the fixed kernel.

Fix an integer $k$ tending to infinity. There is a positive continuous density $\rho(t,x)$, $0\le t,x\le1$, with both one-dimensional marginals uniform, such that for $\mu_t(dx)=\rho(t,x)dx$,
$$
 s(t,x):=\partial_t\log\rho(t,x)=\frac{mk}{2}g_t(x). \tag{2}
$$
The subscript indicates use of $\mu_t$.

Here is an existence argument. For any continuous path of probability laws in the weak topology form the positive kernel
$$
 A(t,x)=\exp\left(\tfrac{mk}{2}\int_0^t g_r(x)\,dr\right).
$$
The functions $g$ are uniformly bounded and uniformly Lipschitz in $x$ by the inverse formula. They depend continuously in uniform norm on the law in weak topology. Indeed, along a convergent sequence of laws take a uniformly convergent subsequence of the $g$ and a convergent subsequence of the scalars. The limit solves the same inverse equation and has zero mean, so uniqueness identifies it. Compactness then gives the assertion for the sequence.

Scale $A$ by a positive function of each variable to give it both marginals one. For completeness, start with a continuous nonnegative multiplier $h(x)$ of integral one, set $l(t)=1/\int A(t,x)h(x)dx$, and return $1/\int l(t)A(t,x)dt$ normalized to have integral one. This is a continuous compact self-map of the closed convex set of such $h$ in the uniform norm, since $A$ is bounded above and away from zero. Schauder's theorem gives a fixed point. The kernel $lAh$ has row sums one and constant column sums, hence both are one. Two such scaled densities agree, since integrating their difference times their log ratio gives zero by the matching marginals and the separated form of the log ratio. The scaling is continuous under uniform kernel convergence with a common positive lower bound, by compactness of the normalized multipliers and uniqueness.

Now start with a continuous nonnegative density with both marginals one and return this scaled $A$. For fixed $k$ all the $A$ have common bounds above and away from zero and are equicontinuous in both variables. The resulting map is continuous and compact on the closed convex set of such densities. A second application of Schauder gives a fixed point. Taking its logarithmic time derivative subtracts the current mean of $mk g_t/2$ through row normalization. This mean is zero, proving (2).

Let $d(t)=\iint W\,d\mu_t d\mu_t$. Symmetry and (2) give
$$
 d'(t)=2\langle f_t,s_t\rangle=mk E(\mu_t),\qquad
 \int_0^1 k E(\mu_t)\,dt\le1,\qquad
 \int_0^1\langle s_t,C_t s_t\rangle dt\le m^2 k/4. \tag{3}
$$
The first inequality follows because $d$ lies in an interval of length $m$.

## 3. A conditional entropy inequality

For $\eta>0$ put
$$
 B_\eta(\mu)= -\int \log\left((\rho/\sqrt k+\eta)\sqrt v\right)d\mu
                       -\tfrac{k}{2}E(\mu)
$$
when $\mu$ has density $\rho$. We claim that along (2)
$$
 \liminf_{k\to\infty}\int_0^1 B_\eta(\mu_t)\,dt
 \ \ge\ \log\frac{2\sqrt{2\pi}}{m\sqrt M}-o_{\eta\downarrow0}(1). \tag{4}
$$
The positive addition inside the logarithm bounds $B_\eta$ above uniformly in $k$. It will also help in making independent trials.

Fix $x$. In the conditional distribution of time given $x$, change coordinate by $dy=dt/\sqrt{v_t(x)}$ starting at zero. The density in this coordinate is $p_x(y)=\rho(t,x)\sqrt{v_t(x)}$ and integrates to one. The Fisher information of these densities averaged over $x$ is
$$
 \begin{aligned}
 I&=\int_0^1\int v_t\left(s_t+\frac{\dot v_t}{2v_t}\right)^2 d\mu_t\,dt\\
  &=\int_0^1\left(\langle s_t,C_t s_t\rangle+
            \frac14\int \dot v_t^2/v_t\,d\mu_t\right)dt
   \le M m^2 k/4. 
 \end{aligned}\tag{5}
$$
Indeed $\dot v_t(x)=\int w(x,y)s_t(y)d\mu_t(y)$. Subtracting $(a+b)/2$ from $w$ in this integral bounds the last integral of $\dot v_t^2/v_t$ by $(b-a)^2\langle s_t,C_t s_t\rangle/(4a^2)$.

For the other bound in the definition of $M$, fix the time and let $T$ be the reversible Markov operator with rows $w(x,y)d\mu(y)/v(x)$. In $L^2(v\,d\mu)$ it is compact self-adjoint. Its spectrum other than the constant eigenvalue is contained in $[-R,R]$. Indeed the total variation distance between any two rows is at most $R$. The likelihood ratio lies in $[l,h]$ with $h/l\le (b/a)^2$ and has mean one. Its mean positive excess over one is at most $(h-1)(1-l)/(h-l)$ by the chord bound, at most $(\sqrt{h/l}-1)/(\sqrt{h/l}+1)$ by maximizing over $l$ for fixed ratio. Identical rows give zero. This gives the required contraction of oscillation, applicable to the continuous representatives of all eigenfunctions with nonzero eigenvalue. In this Hilbert space the numerator $\int\dot v^2/v\,d\mu$ is $\|Ts\|^2$, and the denominator $\langle s,Cs\rangle$ in the original space is the form of $I_{\rm op}+T$, with $I_{\rm op}$ the identity. The spectral bound follows by maximizing $r^2/(1+r)$ on $[-R,R]\cup\{1\}$.

We give the endpoint and truncation details for passing from (5) to entropy. Extend each $p_x$ at both ends of its interval by letting its square root decrease linearly to zero over length $k^{-1/2}$, and zero thereafter. Use $p_x$ also for this extension and let $A_x$ be its mass. Since $\int \rho(t,x)dx=1$ also at $t=0,1$, we have
$$
 A_x\ge1,\qquad \int (A_x-1)dx=O(k^{-1/2}),\qquad
 \int\int (p_x')^2/p_x\,dy\,dx=I+O(\sqrt k).
$$
Integrands at zero are put equal to zero. Write $\phi,\Phi$ for standard Gaussian density and distribution function. On the interior of the extended support define
$$
 q_x(y)=\Phi^{-1}\left(A_x^{-1}\int_{-\infty}^y p_x(r)\,dr\right).
$$
Then $p_x=A_x\phi(q_x)q_x'$. By integration by parts and Cauchy-Schwarz,
$$
 \int\int p_x q_x'\,dy\,dx
 =-\int\int p_x' q_x\,dy\,dx
 \le \sqrt{(I+O(\sqrt k))\int A_x dx}.
$$
Boundary terms vanish since $p_x$ vanishes quadratically and the normal quantiles grow only as the square root of an absolute logarithm. Equivalently one may first integrate with clipped quantiles and then take limits.

Denote by $\mathbb E$ integration over the original intervals with density $p_x(y)dy\,dx$. We have $\mathbb E q_x^2=1+o(1)$ because on the extension the integral of $q_x^2$ is $\int A_xdx$ and the added parts contribute $o(1)$ by the fourth moment $3\int A_xdx$ and Cauchy-Schwarz. Pointwise on the original support,
$$
 p_x/\sqrt k+\eta\sqrt{v_t(x)}
 \le A_x\big(\phi(q_x)+\sqrt\eta\big)
           \big(q_x'/\sqrt k+\sqrt\eta\big).
$$
Here $v_t(x)\le1$. Take expected logarithms. The first term $\int\log A_x dx$ is $o(1)$. The second is at most
$$
 -\tfrac12\log(2\pi e)+o(1)+
 \left(\int A_xdx\right)\int_\mathbb R\phi(r)\log(1+\sqrt\eta/\phi(r))\,dr .
$$
The last integral tends to zero by dominated convergence. For the third term use Jensen and (5) to obtain the upper bound $\log(m\sqrt M/2+\sqrt\eta+o(1))$. Combining with the cost bound (3) proves (4).

Fix $c$ strictly inside (1), and take $k$ even with $k/\sqrt n\to c$. The argument so far implies that there are constants $\eta,\gamma,\beta>0$ independent of $n$ such that the set of times satisfying
$$
 B_\eta(\mu_t)\ge \log(c^2\sqrt{2\pi}/e)+5\gamma \tag{6}
$$
has measure at least $\beta$ for large $n$. Indeed the gap between the right side of (4) at $\eta=0$ and $\log(c^2\sqrt{2\pi}/e)$ is positive. Fix small $\gamma$, then small $\eta$, and use the upper bound $B_\eta\le-\log(\eta\sqrt a)$. These times all satisfy $E(\mu_t)\le C/k$, and their minimizing constants obey $|\lambda-d(t)|=O(k^{-1/2})$ by the quadratic form bound.

## 4. Selecting type distributions for independent trials

We need arbitrarily many trials, each having a success probability bounded below independently of the number of trials. All constants in the profiles below will be independent of that number.

At each time satisfying (6), keep its scalar $\lambda$ fixed and denote the cost with that scalar by $E_\lambda$. Trim away all types with $|f-\lambda|>A k^{-1/4}$ and renormalize, for a large fixed $A$. The removed mass $p$ is at most $C/(A^2\sqrt k)$, since $\int(f-\lambda)^2d\mu\le 2b E_\lambda(\mu)$. We record why the new cost is at most
$$
 E_\lambda(\mu)+O(p/\sqrt k).
$$
For the new law $\nu$, the drift $f_\nu-\lambda$ has $L^2(\nu)$ norm $O(k^{-1/2})$ since its change in uniform norm is $O(p)$. Write the cost in the variational form
$$
 E_\lambda(\nu)=\sup_h \left[2\langle f_\nu-\lambda,h\rangle_\nu
           -\langle h,C_\nu h\rangle_\nu\right]. \tag{7}
$$
The optimizer has $L^2(\nu)$ norm $O(k^{-1/2})$. Extend it by zero to the removed set and test it in (7) for $\mu$. The linear term changes by $O(p/\sqrt k)$, while the quadratic changes by $O(p/k)$ by its double-integral form. This proves the assertion. The logarithmic term in (6) changes by $o(1)$. Indeed the untrimmed density is at most $Ck$ since $|\partial_t\log\rho|\le Ck$ and the time integral at each $x$ is one. Thus the removed contribution is $O(p\log k)$, the normalization changes the log density term by $O(p)$, and $v$ changes uniformly by $O(p)$.

Partition the type interval into $B=\lceil\sqrt k/\tau\rceil$ equal bins with small fixed $\tau>0$. Smooth the trimmed law by making its density constant on each bin, preserving the mass. The displacement is at most $\tau/\sqrt k$. The integral of $\rho\log(\rho/\sqrt k+\eta)$ cannot increase by convexity. We give a useful comparison for the other terms.

If two type variables are coupled and the $L^2$ distance between them is $d_2$, their two functions $f$ evaluated on the coupling space differ in $L^2$ by $O(d_2)$ by Lipschitz continuity. The same holds for $v$, hence also for $\log v$. If the displacement is bounded by $d_\infty$, the operators $C$ on that space differ in operator norm by $O(d_\infty)$ by the double-integral form. One may compute either cost on the coupling space, since the solution of the inverse equation lifts to the solution there. Consequently if $d_2=O(k^{-1/2})$ and the original cost is $O(1/k)$, the change of $k E_\lambda$ is bounded by
$$
 C(\sqrt k\,d_2+d_\infty) . \tag{8}
$$
This follows from (7) in both directions, using the $O(k^{-1/2})$ norms of the optimizers. In particular smoothing costs $O(\tau)$ in this scale.

Choose $A$ large and $\tau$ small. Denote the resulting law again by $\mu$ and density by $\rho$. Uniformly over the selected times, with a fixed $C_0$,
$$
 \begin{gathered}
 0\le\rho\le C_0\sqrt k,\quad k E_\lambda\le C_0,\quad
 |f-\lambda|\le C_0 k^{-1/4}\quad\text{on occupied bins},\\
 -\int\log\left((\rho/\sqrt k+\eta)\sqrt v\right)d\mu
       -\tfrac k2 E_\lambda
       \ge \log(c^2\sqrt{2\pi}/e)+3\gamma. \tag{9}
 \end{gathered}
$$
For the pointwise bound, each occupied bin contained a retained type, and the change in $f$ plus its oscillation on the bin is $O(k^{-1/2})$.

Fix any positive integer $h$. We can select $h$ profiles from (9) so that, writing $d_i=\rho_i/\sqrt k$, on every bin
$$
 \sum_{i=1}^h \frac{d_i}{d_i+\eta}\le 1. \tag{10}
$$
Draw their original times independently and uniformly among the good times. On each fixed bin the expected density after trimming and smoothing is at most $2/\beta$ since before trimming the average over all times is one. For any fixed $\sigma>0$ the probability that two of the $h$ densities exceed $\sigma\sqrt k$ on the same bin is $O_{h,\sigma}(B/k)=o(1)$, by independence and a union bound. Since $d_i\le C_0$, take $\sigma$ so small that $C_0/(C_0+\eta)+h\sigma/\eta<1$. This proves (10), with a fixed positive slack independent of $k$.

Allocate each vertex independently to one trial according to its bin, using probabilities $q_i(x)$ constant on the bins and satisfying $q_i\ge d_i/(d_i+\eta)$, by sharing the slack equally. In particular $q_i$ has a positive lower bound for each fixed $h$. The important uniform inequality is
$$
 \rho_i/q_i\le \rho_i+\eta\sqrt k. \tag{11}
$$
The subgraphs used by the trials are disjoint. We condition on the types and allocations throughout the next two sections.

## 5. Candidate counting and the leading atom exponent

In one trial suppress the subscript $i$. Subdivide each bin into $\lceil k^{1/4}\rceil$ equal cells. Their common length is $\Delta=\Theta(k^{-3/4})$. Write $N_j$ for the number of trial vertices in the $j$th cell, $q_j$ for its allocation probability, and $\rho_j$ for the profile density there. By Chernoff bounds with a union bound, with probability tending to one simultaneously in every trial,
$$
 N_j=(1+o(1))n q_j\Delta
$$
uniformly. Fix such a realization. Choose all $k$-sets with prescribed cell counts $r_j$ obtained by rounding down the cumulative sums of $k\rho_j\Delta$ and differencing. In particular no empty profile cell is used, $|r_j-k\rho_j\Delta|\le1$, and $\sum r_j=k$. Write $\mathcal F$ for these sets. From (11) and $n=\Theta(k^2)$,
$$
 r_j/N_j\le C/\sqrt k \tag{12}
$$
for all large $k$, with $C$ independent of the number of trials. The rounding term $1/N_j=O_h(k^{-5/4})$ is negligible.

For $S\in\mathcal F$ consider its empirical law. To avoid a uniform-displacement issue at gaps in the support, the following more precise comparison will be used. First round the profile to the cell counts while retaining uniform density within each cell. This alters total variation by $O(k^{-1/4})$, but the cumulative probability at every position by at most $1/k$ because the distribution functions are linear on each cell. In particular its $L^1$ transport distance is at most $1/k$. Then move within cells to the empirical atoms. Thus $f,v$ as functions of type change uniformly by $O(k^{-3/4})$. The cost comparison for this rounding needs some additional care, given next.

For the rounding of masses alone, the new $L^2$ drift is $O(k^{-1/2})$. Indeed the old squared drift is $O(1/k)$ in integral and has Lipschitz constant $O(k^{-1/4})$ on the union of occupied cells, by (9). Use the $1/k$ transport bound and the $O(1/k)$ uniform change of $f$ at this stage. The new inverse solution has $L^2$ norm $O(k^{-1/2})$, uniform size $O(k^{-1/4})$ on that union, and uniformly bounded Lipschitz constant, all by its inverse equation. Test this same function in (7) before rounding. Both the linear and quadratic integrands have Lipschitz constants $O(k^{-1/4})$ on the occupied support, with the quadratic integrand considered on the product. Thus moving the masses changes the value by $O(k^{-5/4})$, including the separate uniform change of $f$. Finally (8) applies to displacements within cells. Writing $\nu_S$ for the empirical law gives
$$
 k E_\lambda(\nu_S)\le k E_\lambda(\mu)+o(1),\qquad
 \int\log v_{\nu_S}\,d\nu_S=\int\log v\,d\mu+o(1). \tag{13}
$$
The pointwise drift on $S$ is still $O(k^{-1/4})$.

The family size satisfies
$$
 \frac1k\log|\mathcal F|
 =1+\log(n/k)-\int \log(\rho/q)\,d\mu+o(1). \tag{14}
$$
Indeed $|\mathcal F|=\prod_j\binom{N_j}{r_j}$. The replacement of falling powers by powers costs $O(\sum r_j^2/N_j)=O(\sqrt k)$ in the log. Stirling errors are $O(k^{3/4}\log k)=o(k)$. Replacing $r_j$ by $k\rho_j\Delta$ in $r_j\log(N_j/r_j)$ costs $O(\log n)$ per cell, including cells with mass below one count, using $0\log0=0$. This gives (14).

Take the target degree $d$ nearest to $k\lambda$, in $[0,k-1]$ for large $k$ since $\lambda$ is within $O(k^{-1/2})$ of the mean edge probability. The even order ensures parity. Let $p_S$ be the conditional probability of this degree at all vertices of $S$. We need the uniform lower estimate
$$
 \frac1k\log p_S\ge
 -\tfrac12\log(2\pi k)-\tfrac12\int\log v\,d\mu
 -\tfrac k2 E_\lambda(\mu)-o(1). \tag{15}
$$

Let $r$ now denote the vector of expected degrees minus $d$, and $Q$ their covariance matrix. Then $r/k$ differs from the empirical drift by $O(1/k)$ per entry, and $Q/k$ differs in operator norm from $C_{\nu_S}$ by $O(1/k)$, due to the diagonal pairs. Consequently
$$
 k^{-1}r^\top Q^{-1}r=k E_\lambda(\nu_S)+o(1).
$$
Here the empirical inner product has the factor $1/k$. By RHQ Lemma 2.4 a tilt by $\theta_i+\theta_j$ on edge logits makes the means exactly $d$, with $\|\theta\|_\infty=O(k^{-1/4})$ and $\|\theta\|_2=O(1)$ in the ordinary Euclidean norm. Along this tilt the covariance changes from $Q$ by $o(k)$ in operator norm, by the edge variance formula. Integration of the mean derivative gives $r+Q\theta=o(k)$ in Euclidean norm, hence $\theta=-Q^{-1}r+o(1)$ in that norm. The relative entropy of the tilted law with respect to the original is $\tfrac12 r^\top Q^{-1}r+o(k)$ by integrating the covariance quadratic form with weight $t$ along the tilt $t\theta$, $0\le t\le1$.

The likelihood is constant on the event of degree vector $d{\bf1}$, with log likelihood equal to that relative entropy. RHQ Lemma 2.1 gives the tilted event probability at least a fixed constant times $(2\pi)^{-k/2}(\det Q_{\rm tilted})^{-1/2}$. Hadamard's inequality bounds the determinant above by the product of its diagonal entries, each $k(v_{\nu_S}(x_i)+o(1))$. Combining with (13) proves (15).

By (9), (11), (14), (15) and $n/k^2\to1/c^2$,
$$
 \min_{S\in\mathcal F}|\mathcal F|p_S\ \ge\ e^{2\gamma k} \tag{16}
$$
for all sufficiently large $k$. This retains the full exponential rate needed near complete overlap.

## 6. Overlaps and amplification

Use the random count $Z=\sum_{S\in\mathcal F}{\bf1}_{E_S}/p_S$, where $E_S$ is the prescribed degree event. Its normalized second moment is the average, over two independent uniform candidates $S,T$, of
$$
 H_{ST}=\Pr(E_S\cap E_T)/(p_Sp_T).
$$
Write $J=S\cap T$, $j=|J|$, $X_S(J)=\sum_{i\in J}(\theta_i^S)^2$ and likewise for $T$. For $j\le3k/4$, RHQ Lemma 3.1 gives
$$
 H_{ST}\le C\exp\left(Cj^2/k+\tfrac j4(X_S(J)+X_T(J))\right). \tag{17}
$$
Its proof uses only the tilt, floor and overlap range, so applies to our family. Constants in these estimates can be taken independent of the fixed number $h$ of trials for all sufficiently large $n$.

With $S$ fixed, any particular $l$ distinct vertices belong to $T$ with probability at most $(C/\sqrt k)^l$ by (12), sampling without replacement independently across cells. Hence $\Pr(j=l)\le(C'\sqrt k/l)^l$ for $l\ge1$. As $\|\theta\|_2^2$ is bounded, (17) is at most $C e^{C'' j}$ in its range. Taking a sufficiently large fixed $D$, the contribution of $D\sqrt k<j\le3k/4$ is $o(1)$.

For $j\le D\sqrt k$, use the arithmetic-geometric mean inequality in (17) and exchange $S,T$. It suffices to bound
$$
 \mathbb E_T\exp\left(\tfrac D2\sqrt k\sum_{i\in S\cap T}(\theta_i^S)^2\right)
 \le\prod_{i\in S}\left(1+\frac{C}{\sqrt k}
       \left(e^{D\sqrt k(\theta_i^S)^2/2}-1\right)\right).
$$
Expand the product before expectation and use the simultaneous inclusion bound. The right side is bounded because all exponents are bounded by the maximum-norm estimate and $\sum_i(\theta_i^S)^2=O(1)$.

For $j>3k/4$ let $l=k-j$. Conditional on edges of $S$, the $j$ vertices of $J$ need prescribed sums of $l$ distinct fresh Bernoulli variables, using disjoint edges for different vertices. Each atom is at most $\min(1,C/\sqrt{l+1})$, by the elementary Fourier bound RHQ (3.3). There are at most $\binom{k}{l}\binom{n}{l}$ choices of $T$. Thus by (16) the contribution with this $l$ for fixed $S$ is at most
$$
 e^{-2\gamma k}\binom{k}{l}\binom{n}{l}
       \min(1,C/\sqrt{l+1})^{k-l}.
$$
For $l\le k/(\log k)^2$ the product of the binomials is $\exp(o(k))$ uniformly. Above this cutoff and up to $k/4$ its log is at most $l\log k+O(k)$ since $n=O(k^2)$ and $l\log(k/l)=O(k)$. The last factor contributes at most $-(k-l)(\log k)/2+O(k\log\log k)$ to the log. Since $l-(k-l)/2\le-k/8$, summing over all $l$ gives $o(1)$.

We have bounded the normalized second moment by a constant independent of $h$, so Cauchy-Schwarz gives a conditional success probability at least $p_*>0$ independent of $h$. Conditional independence of the edge sets in the $h$ trials gives limiting failure probability at most $(1-p_*)^h$. Let $h$ tend to infinity. Taking $k$ to be the least even integer at least $c\sqrt n$ proves (1).

For a fixed restriction $J$, the number of sampled types there is $(|J|+o(1))n$ with high probability and they are conditionally independent uniform types on $J$ given their number and indices. Rescale $J$ and apply (1) with a strict margin. For constant restrictions RHQ Theorem 1.1 on equal expected degrees gives, for example, order at least $\lfloor n^{3/5}\rfloor$ with high probability. This proves the remaining assertions.

## 7. Scope

The principal loss is in (5), from the time variation of the conditional variance function. For example the formula based on the full interval can have $m\sqrt M>1$ when the probability floor is small. The restriction principle repairs this in many examples. A general proof that some interval or some other choice of profile always recovers the conjectured constant is missing. The argument assumes the cited degree estimates in RHQ and does not independently verify their Fourier analysis.
