# Holes and connected components in the fixed-time support of super-Brownian motion

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial results on [Perkins and Sénizergues, Remark 1.11](https://arxiv.org/abs/2409.11841). We obtain a sharp planar exponent for the largest local hole around a point sampled from the terminal mass. In three dimensions we bound the packing dimension of the exceptional set of points in nonsingleton components. The two qualitative connectedness questions remain open here.*

## 1. Results

Let $X$ be the time-one measure of super-Brownian motion started at a unit atom at the origin, with Brownian generator $\Delta/2$ and branching mechanism $\gamma u^2/2$, $\gamma>0$. Set $S=\operatorname{supp}X$. Use Euclidean distance, natural logarithms, and open balls. For $x\in S$ put
$$
 D(x,r)=\sup_{|z-x|\le r}\operatorname{dist}(z,S).
$$
Thus we allow the center of an empty ball to be anywhere within $r$ of $x$. Restricting the whole empty ball to lie within that radius gives the same exponent by comparison at $r/2$ and $r$.

**Theorem 1 (two dimensions).** Almost surely, for $X$-almost every $x$,
$$
 \lim_{r\downarrow0}\frac{\log\log(r/D(x,r))}{\log\log(1/r)}=\frac12 .
 \tag{1}
$$
In particular the logarithms are defined for all small $r$. Equivalently,
$$
 D(x,r)=r\exp\big(-(\log(1/r))^{1/2+o(1)}\big).
$$
Every blow-up of the support at such a point fills the plane in the local distance-function sense. At each small scale $r$, straight segments in $B(x,r)$ can be followed by finite chains in the support with steps of size at most $3D(x,r)$, by subdivision and nearest-point projection.

**Theorem 2 (three dimensions).** There is an absolute $\xi>0$ such that almost surely
$$
 \dim_{\rm P}\{x\in S:\operatorname{diam}\operatorname{Comp}_S(x)>0\}
 \le 2-\xi,
 \tag{2}
$$
where $\dim_{\rm P}$ is packing dimension. In fact, except on a set of **Hausdorff** dimension at most $2-\xi$, a positive fraction of the first $N$ dyadic scales have empty annuli of fixed relative width about $x$, for every sufficiently large $N$. For each fixed positive diameter threshold, the union of components of at least that diameter has **upper box dimension** at most $2-\xi$.

Theorem 2 gives a dimension bound in the setting of [Tribe's typical singleton theorem](https://link.springer.com/article/10.1007/BF01225826). The source of the question proves a connectedness dichotomy under conditions on a related discrete model. Here the displacement of a whole family is Brownian, with substantial correlations within each generation. In the plane our lower bound on hole size uses a two-ball hitting estimate and many spatially separated tests. In three dimensions the main step is an exponential estimate for the failure of isolation along a distinguished line of descent.

## 2. The surviving genealogy

We specify our probabilistic input. Use the historical cluster representation in Section 3 of [Perkins and Sénizergues](https://arxiv.org/pdf/2409.11841), in particular (3.3), Propositions 3.1 and 3.3 and Theorem 3.7, based on Dawson and Perkins. Conditional on $k$ initial clusters, where $k$ has Poisson law of mean $2/\gamma$, the measure $(2/\gamma)X$ is a sum of $k$ independent normalized terminal clusters. Write $M$ for this sum, and work with any fixed $k\ge1$. The case $k=0$ is vacuous. Constants may depend on $k$ unless stated otherwise. The terminal law is equivalently given by the usual bounded nonnegative mild log-Laplace equation. Uniqueness of its bounded solution follows by taking suprema in the difference equation and using Gronwall's inequality. The Laplace functional on bounded continuous nonnegative functions determines the measure law.

Each cluster starts from one particle at time zero. A particle moves as Brownian motion and splits into two at rate $dt/(1-t)$, with independent evolution thereafter. Write $r_n=2^{-n}$, $t_n=1-r_n^2$ and let $Z_n$ be the multiset of particle positions at $t_n$, with $\mathcal F_n$ the history to that time. A particle at $u\in Z_n$ contributes to $M$ an independent copy of a one-root terminal measure, translated by $u$, contracted spatially by $r_n$ and multiplied by $4^{-n}$. This follows by the branching property and the normalized empirical limit $4^{-j}\sum_{v\in Z_j}\delta_v\to M$. The single-root mass has exponential law of mean one by the geometric population law, and its expectation measure is standard Gaussian by the first moment and uniform integrability of total masses. The support is the finite union of the descendant supports at each level. Between successive levels the offspring count is geometric on the positive integers with mean 4. Conditional on the branching times and tree, each individual displacement in parent units is Gaussian with covariance $3I/4$. Siblings need not be spatially independent.

For a single root at zero let $R$ be the maximum radius of the terminal support. In either dimension
$$
 \Pr(R>v)\le C e^{-c v^2},\qquad v\ge1.
 \tag{3}
$$
Indeed the expected number of displacements between levels $i$ and $i+1$ longer than $c_0 v\,2^{-i/2}$ is at most $C4^{i+1}\exp(-c v^2 2^i)$. Choose $c_0$ so the lengths sum to $v$ and sum over $i$. The empirical limit is supported in the resulting closed ball. In particular no boundedness of Brownian steps is required.

## 3. Planar estimates

Until Section 6 take $d=2$ and write $g$ for the standard Gaussian density. Define
$$
 H_n(z)=\sum_{u\in Z_n}g((z-u)/r_n),\qquad
 Y_n(z)=r_n^{-2} M(B(z,r_n)).
$$
The conditional expectation measure of $M$ given $\mathcal F_n$ has density $H_n$. In particular $H_n(z)$ is a nonnegative martingale for fixed $z$. For each fixed positive integer $j$,
$$
 \mathbb E H_n(z)^j+\mathbb E Y_n(z)^j
 \le C_{j,k}(n+1)^{j-1}\, g_*(z),
 \tag{4}
$$
where $g_*$ is the centered Gaussian density of covariance $2I$. For $H_n$ alone one can replace $g_*$ by $g$.

Here are details of the induction. It suffices to work with one root by the power sum inequality. At $n=0$ use Hölder with respect to $M$ in the form $M(B)^j\le M(\mathbb R^2)^{j-1}M(B)$. Given the genealogical tree the conditional mean of $M(B)$ is the total mass times the Gaussian probability of $B$. Indeed this holds for the empirical sums, and for bounded continuous tests passes to the limit by uniform integrability, hence holds for Borel sets. The Gaussian probability of $B(z,1)$ is at most $C g_*(z)$.

For either field at $n+1$ the branching identity gives a sum of copies of the level $n$ field evaluated at $2(z-u)$ for $u\in Z_1$, independent given $\mathcal F_1$. Their normalization has no extra factor in dimension two. The expectation of the sum of an envelope $f$ over the children is
$$
 (Lf)(z)=4\,\mathbb E f(2(z-G)),\qquad G\sim N(0,3I/4).
$$
Thus $L^i g=g$ and $L^i g_*$ has covariance $(1+4^{-i})I$, bounded in density by $2g_*$. For the $j$th moment the single-child terms give $L$ applied to the preceding $j$th moment. Products involving $b\ge2$ children are bounded by induction by $C_j(n+1)^{j-b}$ times a product of envelopes. Keep just one envelope and bound the others by constants. Conditional on the tree each displacement has the stated Gaussian law and the count has finite moments, so the total of these terms is bounded by $C_j(n+1)^{j-2}L g_*$. Iterating the inequality proves (4), with the same argument for $g$ in the case of $H_n$.

For a single cluster with support $S_1$ set
$$
 f_l(z)=\Pr\{S_1\cap B(z,2^{-l})\ne\varnothing\},\qquad A_l=\int f_l(z)\,dz .
$$
We will use
$$
 A_l\le C/(l+1),\quad
 f_l(z)\le \min\{C/(l+1), C e^{-c|z|^2}\},\quad
 f_l(z)\ge \frac{c\,g(z)}{l+1}\quad (|z|\le 2^{l/2}).
 \tag{5}
$$
For the last bound use $Y_l$ directly as follows. Its mean is at least $c g(z)$, by integrating symmetrically over the ball. Its second moment is at most $C(l+1)g(z)$ in the indicated region. Indeed in the proof of (4) the initial second-moment term after $l$ steps is bounded by $C L^l g_*(z)$, and the cross terms at each step have a product of two conditional **means**. Each mean at level $i$ is a Gaussian averaged over a ball of radius $2^{-i}$, times $\pi$. Bounding one mean by a constant, the other propagates under $L^{l-i}$ to the mean at level $l$, which is at most $C g(z)$ when $|z|\le 2^{l/2}$. The same holds for $L^l g_*(z)$. Cauchy-Schwarz now proves the lower bound.

For the upper estimates, (3) gives the Gaussian tail. The union bound over first-level families gives $f_{l+1}\le L f_l$, so $A_l$ decreases and $\|f_{l+1}\|_\infty\le C A_l$. The loss $A_l-A_{l+1}$ dominates
$$
 c \iint_{|z-w|\le 2} f_l(z) f_l(w)\,dz\,dw .
 \tag{6}
$$
To see this, restrict to exactly two children with split time before $1/2$, an event of positive probability. The loss there is exactly the integrated product of the two hit probabilities. In child coordinates their difference has a Gaussian density bounded below on the disk of radius 2, uniformly in those split times. Conditional independence of future clusters and a change of variables give (6).

If $A_l$ had positive limit, a fixed disk would contain half of each integral by the uniform tail. Partitioning it into finitely many sets of diameter at most 2 would give a fixed positive loss by Cauchy-Schwarz. Thus $A_l\to0$. Furthermore $A_{l+1}\ge (1-C\|f_l\|_\infty)A_l$ by the two-term inclusion-exclusion bound, integrating one factor of each pair and using the offspring second moment. Consequently $A_{l+1}/A_l\to1$. With $B_l=\int |z|^2 f_l(z)\,dz$ we have
$$
 B_{l+1}\le B_l/4+(3/2) A_l
$$
by $L$. Hence $B_l/A_l$ stays bounded, and a fixed disk still contains half the integral at every level. Now (6) yields $A_l-A_{l+1}\ge c A_l^2$. Taking reciprocals proves (5).

We record the two-ball bound needed to find holes. For two centers $z,w$ let $b=|z-w|$. If $l\ge2$ and $b\ge 2^{-l/2}$, the probability that a single cluster hits both open balls of radius $2^{-l}$ is at most
$$
 \frac{C\log^2(l+2)}{l^2}\big(1+\log^+(1/b)+\log(l+2)\big).
 \tag{7}
$$
Take $J=\lfloor3l/4\rfloor$. Either some one level-$J$ family hits both or two lineages hitting the two balls separate into distinct children between levels $i$ and $i+1$, for some $0\le i<J$. Count these possibilities by first moments. For a parent at $u$ at level $i$, the expected number of successful ordered pairs of distinct children is bounded by each of
$$
 C/l^2,\qquad
 C\exp\big(-c4^i(|z-u|^2+|w-u|^2)\big).
$$
The first uses (5) at the remaining level $l-i-1$ and the offspring second moment. For the second use the Gaussian tail in (5) and Cauchy-Schwarz over the two child displacements conditional on the tree. Integrating against the mean parent density, bounded by $C4^i$ when $i\ge1$, gives both $C\exp(-c'4^i b^2)$ and $C\log(l+2)/l^2$. For the latter integrate the constant bound on $|z-u|\le C_0 2^{-i}\sqrt{\log(l+2)}$ and the tail outside. At $i=0$ the same bounds follow at the fixed root. Summing until $2^i b$ exceeds $C_1\sqrt{\log(l+2)}$ and then summing the Gaussian tail proves the claimed bound for these separations. The single-family alternative at $J$ costs at most $C4^J\exp(-c4^J b^2)$ by (3) for large $l$. This proves (7), increasing constants for bounded $l$.

## 4. Suppression of large holes in the plane

Consider the probability law on outcomes and points defined by $k^{-1}\mathbb E M(dx)$. Conditional on a specified point $x$, on $\mathcal F_n$ the change of density relative to the original law is $H_n(x)/(kg(x))$, for almost every $x$. Thus $1/H_n(x)$ is a nonnegative martingale under this rooted law, and $V_n=\min(1,1/H_n(x))$ is a supermartingale. We claim
$$
 \mathbb E_{\rm rooted} V_n
 =k^{-1}\int\mathbb E\min(1,H_n(z))\,dz\le C/n,\qquad n\ge1 .
 \tag{8}
$$
For particles with $|u-z|>n r_n$ the integrated contribution of the sum is at most $k\int_{|y|>n}g(y)\,dy$, since $\mathbb E|Z_n|=k4^n$. If a nearer particle exists, choose one by any fixed ordering. Its continuation has a uniformly positive probability of hitting $B(z,(n+1)r_n)$, by positivity of the expected mass in a unit ball about its starting location in rescaled units. Integrating the probability of this event and using the union bound over $k$ roots and (5) with $l=n-\lceil\log_2(n+1)\rceil$ proves (8).

For every $\alpha>0$ the maximal inequality on $2^i\le n\le2^{i+1}$, applied to (8) with threshold $2^{-i(1-\alpha)}$ for $0<\alpha<1$, gives summable error $O(2^{-i\alpha})$. Therefore almost surely at $M$-almost every $x$,
$$
 H_n(x)\ge n^{1-\alpha}\quad\text{eventually}.
 \tag{9}
$$

We use a transfer observation to avoid conditioning future clusters on the sampled terminal point. On an auxiliary bounded disk $K$ let $E_n$ be any random set of centers. By (4) and Cauchy-Schwarz,
$$
 \mathbb E\int_K Y_j(z){\bf1}_{E_n}(z)\,dz
 \le C\sqrt{(j+1)\int_K\Pr(z\in E_n)\,dz}.
 \tag{10}
$$
By Fubini the left side is at least $\pi$ times the expected $M$-mass of points whose entire open $r_j$-ball is in $K\cap E_n$. One can equivalently use (10) with any measurable set of such points.

Fix $0<\varepsilon<1/4$, put $\alpha=\varepsilon$, $r=r_n$ and $l=\lfloor n^{1/2-\varepsilon}\rfloor$. Let $E_n$ consist of centers $z$ satisfying
$$
 H_n(z)\ge c_0 n^{1-\alpha},\quad |Z_n|\le 8^n,\quad
 D(z,r/n)>r\,2^{-l}.
$$
Here extend $D$ to all centers by the same formula. For any $y\in B(z,2r/n)$, the particles within $nr$ of $z$ have total Gaussian weight at $y$ at least a constant times $n^{1-\alpha}$. Indeed the discarded weight at $z$ is at most $C8^n e^{-n^2/2}$ and on the retained range the Gaussian density ratio is bounded below. For large $n$, $n+1\le 2^{(l+1)/2}$. Applying (5) and independence of the future clusters, the conditional probability of missing $B(y,r2^{-l-1})$ is at most
$$
 \exp(-c n^{1-\alpha}/(l+2)).
$$
A net of mesh at most $r2^{-l-2}$ covering the closed $r/n$ disk has size $O(4^l)$. Thus $\Pr(z\in E_n)\le C4^l\exp(-c n^{1-\alpha}/(l+2))$, smaller than every inverse power of $n$.

Almost surely $|Z_n|\le8^n$ eventually by Markov's inequality. If a point satisfying (9) at level $n$ then has $D(x,r/(2n))>r2^{-l}$, every $z$ within $r/(4n)$ is in $E_n$ for small enough fixed $c_0$, by the same Gaussian comparison. Apply (10) with $j=n+\lceil\log_2(4n)\rceil$, then sum over $n$ and exhaust the plane by disks. We have proved almost surely at $M$-almost every $x$,
$$
 D(x,r_n/(2n))\le r_n 2^{-\lfloor n^{1/2-\varepsilon}\rfloor}
 \quad\text{eventually}.
 \tag{11}
$$

## 5. Existence of holes in the plane

The key local test is uniform in the locations of the roots. Take $L=\lceil n^{1/2+\varepsilon}\rceil$ and at most $C n^{1+\varepsilon}\log(n+2)$ independent translated unit clusters. With probability at least $1/2$ for all large $n$, some open ball of radius $2^{-L}$ centered within the unit disk misses their union. To prove this, denote by $p(z)>0$ the probability of missing at center $z$, positive by (5) and independence. Integrate the miss indicator divided by $p(z)$ against normalized area on the disk. This variable has mean one. For the second moment, the two-point ratio of probabilities for each single cluster is at most
$$
 1+4\Pr(\text{that cluster hits both balls}),
$$
since each individual miss has probability at least $1/2$. Multiply over the $m$ clusters. For separation $b\ge 2^{-L/2}$, (7) bounds this product by
$$
 \exp\big(o(1)(1+\log^+(1/b))\big)
$$
uniformly, since $m\log^3(L+2)/L^2=o(1)$. This is dominated by an integrable function and its integral is at most $1+o(1)$. On the remaining pairs the ratio is bounded by $\exp(Cm/L)$ by (5), and their area fraction is at most $C2^{-L}$. This contribution vanishes, since $m=o(L^2)$. Cauchy-Schwarz proves the local test.

Now set $r=r_n$, $m_0=\lceil4\log_2 n\rceil$, $h=r_{n+m_0}$, $w=A\sqrt{\log n}$ with $A$ sufficiently large. Fix a center $z$. Choose
$$
 J\asymp 4^{m_0}/w^2
$$
test centers in $B(z,r/3)$ at mutual distances at least $4wh$ by a square grid. At each use the local test at scale $h$, with just those particles of $Z_{n+m_0}$ within $wh$ of its center. These tests are independent given $\mathcal F_{n+m_0}$. If
$$
 |Z_{n+m_0}\cap B(z,2r)|\le 4^{m_0}n^{1+\varepsilon},
 \tag{12}
$$
then at least half the tests use at most $C w^2 n^{1+\varepsilon}$ particles. The conditional probability of no local success on (12) is at most $2^{-J/2}$.

Two possible errors need bounds, which we give integrated over $z$.

* The probability of failure of (12) has integral $O_j(n^{-1-j\varepsilon})$ for every fixed positive integer $j$. Indeed, the count times $h^2$ is bounded by a constant times the integral of $H_{n+m_0}$ over $B(z,3r)$, by integrating each Gaussian kernel within $h$ of its center. Failure forces the spatial average to be at least $c n^{1+\varepsilon}$. Use Jensen's inequality, (4), Fubini and Markov's inequality.
* For a test center $v$ a particle at $u$ farther than $wh$ away can affect a test only if its support reaches $B(v,2h)$. By (3) this has probability at most $C\exp(-c|u-v|^2/h^2)$. Integrate over $z$, taking all test offsets from $z$ fixed, and sum over particles and tests. Since $\mathbb E|Z_{n+m_0}|=k h^{-2}$ the result is at most $C J e^{-c' w^2}$, at most $n^{-10}$ for large enough $A$.

Let $E_n$ be the event at the center $z$ that $D(z,r/2)<h 2^{-L}$. A successful local test without interference precludes this event. The preceding estimates, with $j\varepsilon>10$, give $\int_K\Pr(z\in E_n)\,dz=O_K(n^{-10})$ on each bounded disk. If $D(x,r)<h2^{-L}$, then every $z$ within $r/4$ of $x$ belongs to $E_n$. Apply (10) with index $n+2$ and sum over levels to conclude that almost surely for $M$-almost every $x$,
$$
 D(x,r_n)\ge 2^{-n-\lceil4\log_2 n\rceil-\lceil n^{1/2+\varepsilon}\rceil}
 \quad\text{eventually}.
 \tag{13}
$$
Since $D$ is nondecreasing in its second variable and the consecutive radii of both sequences in (11) and (13) have bounded ratios, these estimates imply (1) by taking a countable sequence of $\varepsilon$ tending to zero. $\square$

## 6. An isolation estimate in three dimensions

For $d=3$, a one-root support hits any closed ball of radius $\rho\le1$ with probability at most $C\rho$, uniformly in the center. Indeed choose $i$ with $r_i$ comparable to $\rho$, using $i\ge1$. The mean particle density at $t_i$ is bounded by $C4^i$. By (3) a family reaching the ball from a particle at distance $s$ from its center has probability at most $C\exp(-c s^2/r_i^2)$, giving $C4^i r_i^3=C r_i$. This argument needs no estimates on intersections between distinct clusters.

Use the probability law of a distinguished particle at level $N$ defined by summing over all particles and dividing the expectation by $k4^N$. Let $z$ be its position. Trace its ancestral path, called the spine, to time $t_N$. The root index is uniform. In logarithmic time $-\log(1-t)$ the split process on this line has rate 2 up to level $N$, the spatial path is ordinary Brownian motion, and each split starts an independent ordinary side family. Beyond the cut, the distinguished particle starts an ordinary independent terminal family. To verify the rate, follow one uniformly chosen daughter at each split under the original law. Weight the path by $2^b$ if it saw $b$ splits. This sums over all particles. The normalized weight $2^b/4^N$ doubles the Poisson rate from 1 to 2 on a time interval of length $N\log 4$. It leaves the Brownian motion and the conditional off-path laws unchanged.

Consider indices $N/4\le j\le N/2$, and the closed annuli about $z$ with radii $r_j/2$ and $r_j$. We prove that for absolute $c,\theta>0$ and all sufficiently large $N$,
$$
 \Pr_{\rm distinguished}
 \{\text{fewer than }\theta N\text{ of these annuli are empty of }S\}
 \le C_k e^{-cN}.
 \tag{14}
$$
We may omit the other initial roots, since their probability of hitting even the largest outer ball is at most $C k 2^{-N/4}$ by the ball estimate and independence. We may omit the distinguished particle's terminal family, since by (3) it is contained in $B(z,r_N^{3/4})$ except with probability at most $C\exp(-c\,2^{N/2})$.

Condition on the spine's spatial path $W$. For $0\le i<N$ put
$$
 Z_i^*=\sup_{t_i\le s\le t_{i+1}} |W_s-z|/r_i .
$$
Outside an event of probability $C e^{-cN}$,
$$
 \sum_{i<N}(Z_i^*)^2\le C_0 N .
 \tag{15}
$$
Indeed the random variables $A_i=r_i^{-1}\sup_{t_i\le s\le t_{i+1}}|W_s-W_{t_i}|$ are independent with a common Gaussian tail by Brownian scaling and the reflection principle. We have $Z_i^*\le2\sum_{m=i}^{N-1}2^{i-m}A_m$, so the sum of squares is bounded by $16\sum A_i^2$ by weighted Cauchy-Schwarz. Use an exponential moment.

For a side family born at time $s\in[t_i,t_{i+1})$ let $B$ be the set of tested annulus indices it meets and let
$$
 L=1+\max(\{0\}\cup\{|j-i|:j\in B\}).
$$
For all spatial paths and birth times,
$$
 \mathbb E[2^{L/2}\mid W,s]\le C(1+Z_i^*)^2
 \tag{16}
$$
Indeed the scale factor of the family is $\sqrt{1-s}\in[r_i/2,r_i]$. To meet any annulus with $j\ge i+h$ it must come within $2^{-h}r_i$ of $z$, with probability at most $C2^{-h}$ by the ball bound, uniformly in the relative position. To meet one with $j\le i-h$ it needs $2^{h-1}\le Z_i^*+R$ with $R$ as in (3). These two estimates give the stated exponential moment by summation for the inward direction and the radius bound for the outward one.

We give details of the concentration step, since even one side family may intersect many successive annuli. Conditional on $W$, the births and their marks form a Poisson process with intensity measure $\mu$, of birth mass $2\log 4$ in each interval $i$. On (15),
$$
 \int 2^{L/2}\,d\mu\le C_2 N,\qquad
 \sum_j \mu\{j\in B\}=\int |B|\,d\mu\le C_3 N.
$$
Thus at least $c_1 N$ tested indices have $\mu\{j\in B\}\le C_4$, for absolute constants. Each such annulus has probability at least $p_0=e^{-C_4}>0$ of being missed by all marks.

Temporarily retain only marks with $L\le K$, for a fixed large integer $K$. The miss probabilities only increase. Divide the selected indices into residue classes modulo $2K+1$. Within each class the miss indicators for retained marks are independent, since the birth intervals capable of covering two different indices in that class are disjoint. In each class of size at least $c_1 N/(2(2K+1))$ the number missed is at least $p_0/2$ times its size except with probability $\exp(-c_K N)$ by a binomial bound. Summing these classes, at least $\eta N$ are missed, $\eta=p_0 c_1/4$, with exponentially small error.

The discarded marks cover at most the sum of $2L$ over those marks. For $0<\lambda<(\log 2)/8$ the logarithm of the conditional exponential moment of that sum at $\lambda$ is
$$
 \int_{L>K} (e^{2\lambda L}-1)\,d\mu
 \le C_2 N\,2^{-K/4}.
$$
Choose $K$ so this is below $\lambda\eta N/4$. Except with exponentially small probability fewer than $\eta N/2$ of the missed indices can be lost. This proves (14), also after removing the conditioning. All exponential rates can be fixed independently of $k$.

## 7. From a typical branch to exceptional dimensions

Call a level-$N$ particle bad if fewer than $\theta N$ tested annuli about it are empty or its descendant support is not contained in its ball of radius $N r_N$. By (14) and (3), the expected bad count is at most $C_k4^N e^{-cN}$, decreasing $c>0$ if necessary. Moreover the probability that **any** level-$N$ family exceeds the radius $N r_N$ about its particle is at most $C k 4^N e^{-c' N^2}$. Hence almost surely for every sufficiently large $N$ all radii satisfy the bound and the bad count is at most $4^N e^{-cN/2}$ by Markov's inequality and Borel-Cantelli.

Each point $x$ of the support in a good family then has at least $\theta N$ empty annuli
$$
 \{y: 5 r_j/8\le |y-x|\le 7 r_j/8\},\qquad N/4\le j\le N/2 ,
$$
because $N r_N<r_j/8$ for large $N$. Thus points failing this conclusion infinitely often are covered infinitely often by the bad family balls. For clarity, the limsup cover alone controls Hausdorff dimension. To obtain packing dimension for points with **eventually** insufficient frequency, use the following countable union. Let $F_m$ consist of points having fewer than $\theta N$ such empty annuli among indices $1$ through $N$ for every $N\ge m$. For each fixed $m$, $F_m$ is covered at every sufficiently fine level by the bad family balls. The ratio of consecutive radii $N r_N$ is bounded, so
$$
 \overline{\dim}_{\rm B} F_m\le 2-c/(2\log 2).
$$
Every point in a nonsingleton component has only finitely many empty annuli by connectedness and continuity of distance, and hence belongs to some $F_m$. For all components with diameter at least a fixed $d_0>0$ one can take the same $m$, since from any point one reaches distances at least $d_0/3$. This gives the stated upper box bound. Countable stability of packing dimension gives (2).

Finally the limsup cover already obtained has finite sum of diameter powers for each exponent strictly above $2-c/(2\log 2)$. Hence the set failing the positive frequency conclusion infinitely often has Hausdorff dimension at most that bound. This proves Theorem 2, for example with $\xi=\min(1/2,c/(4\log 2))$. $\square$

## 8. A normalization check and the remaining gap

Here is an exact check on the scale in (4). In the plane
$$
 4\pi\int \mathbb E H_n(z)^2\,dz = k^2+2k n\log 4 .
 \tag{17}
$$
The diagonal terms give $k$ on this scale and distinct initial roots give $k(k-1)$. For one initial root the expected number of ordered pairs at time $t_n$ splitting in $dt$ about time $t<t_n$ is
$$
 \frac{1}{1-t}\frac{dt}{1-t}\,2\left(\frac{1-t}{1-t_n}\right)^2
 =2\cdot 16^n\,dt .
$$
For such a pair the difference of locations has Gaussian covariance $2(t_n-t)I$. The expected integrated product of the two kernels in $H_n$ is $16^{-n}/(4\pi(1-t))$ by convolution. Integration proves (17). In particular sampling by the terminal mass makes the expected $H_n$ grow linearly.

A fine chain whose extent and steps both shrink does not give a continuum of fixed positive diameter. In dimension three the proven dimension deficit need not push the exceptional set below dimension one, which would rule out every nontrivial component. These are the limitations relative to Remark 1.11.

## References

* E. Perkins and D. Sénizergues, [Total disconnectedness and percolation for the supports of super-tree random measures](https://arxiv.org/abs/2409.11841), especially Remark 1.11 and Section 3.
* R. Tribe, [The connected components of the closed support of super Brownian motion](https://doi.org/10.1007/BF01225826), *Probability Theory and Related Fields* **89** (1991), 75–87.
* D. Dawson and E. Perkins, *Historical Processes*, Memoirs of the AMS **93**, no. 454 (1991), as used in the representation in the first reference.
