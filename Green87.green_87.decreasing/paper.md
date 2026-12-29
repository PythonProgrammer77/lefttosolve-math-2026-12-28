# A decreasing component of the probability of fixing a set

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial results on Cameron's conjecture, [Green's problem 87](https://people.maths.ox.ac.uk/greenbj/papers/open-problems.pdf#page=41). The strict decrease of the full probability at every step remains open here.*

## 1. Main results

Let $p(k)$ be the limiting probability that a uniform random permutation preserves some $k$-element set as the degree tends to infinity. Write $I_k$ for the indicator in the standard limit model with independent $\mathrm{Pois}(1/j)$ counts of parts of size $j\ge1$. Thus $I_k=1$ if some submultiset sums to $k$, and $I_0=1$. We call the individual parts cycles and such a submultiset a witness. The model follows from the joint limit for the first $k$ cycle counts, or directly by counting ordered lists of disjoint cycles to obtain the Poisson factorial moments. See [Britnell and Wildon, Section 2](https://arxiv.org/abs/1511.04106).

For an integer $k\ge1$, mark each cycle of length $j$ with $k/2<j\le k$ independently with probability
$$
 \lambda\frac{j}{k}\left(\frac{2j}{k}-1\right).
$$
Let $H_\lambda(k)$ be the probability that some witness contains a marked cycle. Equivalently this is the limiting probability for the same test on finite permutations. A witness can contain at most one such cycle. Different witnesses may use different ones.

**Theorem 1.** For every $0<\lambda<\sqrt{2}/e$, $H_\lambda(k)$ is strictly decreasing on the positive integers and
$$
 H_\lambda(k)-H_\lambda(k+1)\asymp_\lambda\frac{p(k)}{k}.
$$
For $\lambda=1/2$ and all $k\ge1$,
$$
 0.11p(k)<\tfrac12(1-e^{-1/4})p(k)\le H_{1/2}(k)\le p(k).
$$
The strict decrease and the fraction estimate are elementary. We use a known asymptotic for $p$ to identify the order of the adjacent drop.

**Theorem 2.** At large distances one has the uniform bounds, as $k\to\infty$ and for all integers $m\ge k$,
$$
 (1-o(1))\left(\frac{k}{m}\right)^{0.09}
 \left(\frac{\log k}{\log m}\right)^{3/2}
 \le \frac{p(m)}{p(k)}\le
 (1+o(1))\left(\frac{k}{m}\right)^{0.08}
 \left(\frac{\log k}{\log m}\right)^{3/2}.
$$
Thus even an arbitrarily small fixed proportional increase of the argument eventually gives strict decrease, uniformly in the phase of $\log_2 k$. This is a consequence of the periodic convolution formula of [Green and Sawhney, Theorem 1.1](https://arxiv.org/abs/2604.28116). It does not resolve adjacent comparisons.

## 2. Second moments and excess

For real $u>0$ and positive integer $j$ put
$$
 S(u)=\sum_{0\le r<u}I_r,\quad
 P_j=\mathbb E S(j),\quad M_j=\mathbb E S(j)^2,\quad
 D_j=P_j-jp(j),\quad h_j=\lceil j/2\rceil .
$$
We take $S(0)=0$. The observation that $D_j$ measures the expected excess in the union of witnesses is due to [irreg on the LeftToSolve desk, note 1280225](https://lefttosolve.com/p/Green87.green_87.decreasing). We give the argument because the same deletion also leads to a second moment estimate.

Let $U_j$ be the total length of all cycles belonging to at least one $j$-witness. For any length $l\le j$, a cycle belongs to this union precisely if its removal leaves a witness for $r=j-l$. The elementary Poisson identity $\mathbb E[X f(X-1)]=\mu\mathbb E f(X)$ for $X$ of mean $\mu$ shows that
$$
 \mathbb E U_j=\sum_{r<j}p(r)=P_j,\qquad
 D_j=\mathbb E(U_j-j I_j)\ge0.
$$
Here and below indices in sums of probabilities or indicators start at zero unless specified. In particular $P_j/j$ is nonincreasing, since $p(j)\le P_j/j$.

**Lemma 3.** For all positive integers $j$,
$$
 M_{j+1}\le (1+3/j) M_j,\qquad
 D_j\ge \frac{M_{h_j}}{e j}. \tag{1}
$$

*Proof.* Multiplying $j I_j\le U_j$ by $S(j)$ and deleting a used cycle of size $j-r$ gives
$$
 j\mathbb E[I_j S(j)]\le
 \mathbb E\sum_{r<j} I_r\big(S(j)+S(r)\big)=(3M_j-P_j)/2.
$$
Indeed adding that cycle back can add at most $S(r)$ sums below $j$. Also $\sum_{r<j} I_r S(r)=\binom{S(j)}2$. Expanding $S(j+1)^2$ and using $p(j)\le P_j/j$ proves the first bound.

For the second, condition on all cycles of sizes at most $j/2$. The usable cycles longer than $j/2$ have lengths $j-r$ with $0\le r<j/2$ and $I_r=1$. Their total count $Q$ is conditionally Poisson of mean
$$
 \Lambda=\sum_{0\le r<j/2}\frac{I_r}{j-r}.
$$
Here $S(j/2)/j\le\Lambda\le 1$ since every denominator is at least $h_j$ and there are at most $h_j$ terms. Given $Q=q>0$ their lengths are independent draws with mean $S(j/2)/\Lambda$. A witness through the shortest avoids all the other long cycles. Thus $U_j-jI_j$ is at least the sum of the lengths of the other $q-1$ cycles. The expected minimum is at most the mean. Averaging over $Q$, the conditional expected excess is at least
$$
 \frac{S(j/2)}{\Lambda}(\Lambda-1+e^{-\Lambda})
 \ge \frac{S(j/2)\Lambda}{e}
 \ge \frac{S(j/2)^2}{e j}.
$$
In fact $(x-1+e^{-x})/x^2=\int_0^1(1-v)e^{-vx}\,dv$ is decreasing and equals $1/e$ at 1. Since $S(j/2)=S(h_j)$, this proves (1). $\square$

In particular every $D_j$ is strictly positive. Iteration of the first estimate gives
$$
 M_j\le f_j M_{h_j},\qquad f_j=\frac{j(j+1)(j+2)}{h_j(h_j+1)(h_j+2)}.
 \tag{2}
$$

## 3. Interpolating the marked event

For $x\ge1$, write $t=x/2$ and
$$
 R=R(t)=\sum_{r\ge0}(1-r/t)_+I_r=\frac1t\int_0^t S(u)\,du,\qquad
 H_\lambda(x)=\mathbb E[1-\exp(-\lambda R/x)].
$$
At $x=k$ this agrees with the event in Section 1. Given the cycles of size at most $k/2$, the number of marked usable cycles is Poisson with mean $\lambda R/k$ by thinning.

This interpolation is continuous and smooth between consecutive even integers, with differentiation under the expectation justified by local finite sums of bounded random variables. There
$$
 -H_\lambda'(x)=\frac{\lambda}{x^2}
 \mathbb E[B\exp(-\lambda R/x)],\qquad B=2R-S(t).
 \tag{3}
$$
For $t<1$ we have $B=R=1$. For $n<t<n+1$, with $n\ge1$ and $\alpha=t-n$, summation gives
$$
 t \mathbb E B=\sum_{r=0}^n(t-2r)p(r)=
 \sum_{j=1}^n D_j+\alpha P_{n+1}=:W. \tag{4}
$$
The first term on the right comes from $\sum_{j=1}^n D_j=\sum_{r=0}^n(n-2r)p(r)$. We next control how much the exponential in (3) can reduce this positive mean.

**Lemma 4.** For $n<t<n+1$ with $n\ge1$ one has
$$
 \mathbb E[R B_+]\le\sqrt{2} e W.
 \tag{5}
$$

*Proof.* By dropping negative terms in the sum defining $B$,
$$
 B_+\le\sum_{r\ge0}(1-2r/t)_+ I_r
 =\frac1t\int_0^t S(u/2)\,du .
$$
On the interval $(j-1,j)$ the two integrands $S(u/2), S(u)$ are $S(h_j),S(j)$. By the triangle inequality in $L^2$ and Cauchy-Schwarz with weights $D_j$ and $\alpha P_{n+1}$, we get
$$
\begin{aligned}
 t^2\|B_+\|_2^2
 &\le \left(\sum_{j=1}^n\sqrt{M_{h_j}}+\alpha\sqrt{M_{h_{n+1}}}\right)^2
 \le W J,\\
 t^2\|R\|_2^2
 &\le \left(\sum_{j=1}^n\sqrt{M_j}+\alpha\sqrt{M_{n+1}}\right)^2
 \le W K,
\end{aligned}
$$
where
$$
 J=e\sum_{j=1}^n j+\alpha h_{n+1},\qquad
 K=e\sum_{j=1}^n j f_j+\alpha (n+1).
$$
These bounds use (1), (2) and $M_l\le l P_{n+1}$ for $l\le n+1$.

It suffices to prove $\sqrt{JK}/t^2\le e\sqrt2$. For fixed $n$ the logarithmic derivative of the left side in $\alpha$ is at most $2/(en)-2/(n+\alpha)<0$, using $f_j\ge1$. At $\alpha=0$ the square divided by $e^2$ is
$$
 \frac{n(n+1)}{2n^4}\sum_{j=1}^n j f_j.
$$
For $n=1,2,3$ these values are $1,27/16,11/9$. For $n\ge4$, $f_j\le8(j+1)/(j+4)\le8(n+1)/(n+4)$ by $h_j\ge j/2$. This gives at most $2(n+1)^3/(n^2(n+4))\le2$, as required. Cauchy-Schwarz on $\mathbb E[R B_+]$ now proves (5). $\square$

*Proof of the elementary assertions in Theorem 1.* The loss on the positive part of $B$ is at most $\lambda R B_+/x$, and the negative part can only improve. By (4) and (5),
$$
 \mathbb E[B\exp(-\lambda R/x)]\ge
 (1-\lambda e/\sqrt{2})\mathbb E B>0.
 \tag{6}
$$
Equation (3) proves strict decrease, including across the break points by continuity.

For $k\ge2$, $t=k/2$, we have $R\le t$. Indeed for $n=\lfloor t\rfloor\ge1$ the deterministic upper bound $n+1-n(n+1)/(2t)$ is at most $t$, since $2t^2-2(n+1)t+n(n+1)\ge0$ for $t\ge n$. Moreover for $0<u\le t$ we have $\mathbb E S(u)=P_{\lceil u\rceil}\ge u p(k)$ by the monotonicity of $P_j/j$. Thus $\mathbb E R\ge t p(k)/2$. Concavity on $[0,1]$ gives
$$
 H_\lambda(k)\ge (1-e^{-\lambda/2})\mathbb E[R/t]\ge
 \tfrac12(1-e^{-\lambda/2})p(k).
$$
At $k=1$ we have $H_\lambda(1)=1-e^{-\lambda}$, so the bound still holds. Taking $\lambda=1/2$ gives the claim. $\square$

## 4. A bound uniform in the logarithmic phase

We record the details to distinguish a fixed relative change from the adjacent comparison. Green and Sawhney give
$$
 p(k)=(1+o(1))f(\log_2 k) k^{-\delta}(\log k)^{-3/2},
 \qquad \delta=1-\frac{1+\log\log2}{\log 2},
$$
where $f$ is positive, smooth and 1-periodic. By their Theorem 1.1, up to a positive constant $f$ is the convolution of two positive finite measures on the circle with
$$
 g(v)=\sum_{D\in\mathbb Z}(\log2)^{D-v}(1-\exp(-2^{D-v})),
 \qquad \max g/\min g<1+2\cdot10^{-7}.
$$
The slight oscillation in the values must be combined with control of a derivative.

Set $a=-\log\log 2$ and $b=\log2$. For a summand $q=e^{a(v-D)}(1-e^{-y})$ with $y=2^{D-v}$,
$$
 q''=a^2 q+ e^{a(v-D)}\big(-2ab y+b^2(y-y^2)\big)e^{-y}.
$$
Since $y\le e^y-1$ and $y^2\le 2(e^y-1)$, we have $|q''|\le(a^2+2ab+3b^2)q<3q$. These series and the corresponding first derivatives converge locally uniformly by geometric decay on both tails. The positive convolution gives $|f''|\le3\max f$ and $\max f/\min f<1+2\cdot10^{-7}$. Applying Taylor's theorem with increment $4\cdot10^{-4}$ now gives
$$
 |f'|\le \frac{\max f-\min f}{4\cdot10^{-4}}
       +6\cdot10^{-4}\max f
 <0.0012\min f .
$$
Consequently the logarithmic derivative of $f(\log_2 x)x^{-\delta}$ with respect to $\log x$ lies between $-0.09$ and $-0.08$, since $0.0860<\delta<0.0861$. Integration proves Theorem 2. Uniformity follows by bounding the relative error in the cited asymptotic by its supremum in absolute value over the whole tail.

## 5. Size of the marked drop

Theorem 2 implies $P_j\ll j p(j)$. Indeed for $\sqrt j\le r<j$ the ratio $p(r)/p(j)\ll (j/r)^{0.09}$, and the earlier terms contribute at most $O(\sqrt j)$. Also $D_j\gg j p(j)$ eventually. To see this, use Theorem 2 with $r$ in $[\eta j,j]$ for a small fixed $\eta>0$. Then
$$
 \liminf_{j\to\infty}\frac{P_j}{j p(j)}
 \ge \int_\eta^1 v^{-0.08}\,dv.
$$
The integral exceeds 1 for sufficiently small $\eta$. In particular, for large $k$ and $k<x<k+1$, taking the terms $t/2\le j\le \lfloor t\rfloor$ in (4) yields $\mathbb E B\gg k p(k)$, uniformly in $x$. Conversely $\mathbb E|B|\le\mathbb E S(t)\ll k p(k)$, since $0\le R\le S(t)$. Now (3) and (6) give the asserted order after integrating over $(k,k+1)$. The finitely many small cases are covered by strict decrease and positivity.

The missing comparison concerns $p(k)-H_\lambda(k)$, which counts hits with no marked witness. This includes all configurations where no cycle larger than $k/2$ can participate. A one-sided upper bound on the increase of this remainder smaller than the proved marked drop would settle the conjecture. Its size bound alone does not provide that control.
