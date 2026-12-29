# The mixing exponent of asymmetric exclusion in an independent random environment

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed proof of the conjecture of Lacoin and Yang, equation (42) in the published paper. This manuscript awaits independent review.*

## 1. Statement

On the integer segment $[1,N]$ put $k$ particles, with $1\le k\le N/2$. A particle at $i$ jumps right at rate $p_i$ and left at rate $1-p_i$ if the destination belongs to the segment and is vacant. The $p_i$ are iid, lie almost surely in $[\alpha,1-\alpha]$ for some $\alpha>0$, and satisfy
$$
 X_i=\log((1-p_i)/p_i),\qquad \mathbb E X_i<0.
$$
Let $\lambda$ be the positive root of $\mathbb E e^{\lambda X_i}=1$ when it exists, and $\infty$ otherwise. Strict convexity gives a unique positive root when $\mathbb P(X_i>0)>0$. In an environment $p$ let $t_{\rm mix}$ be the worst-initial-state total variation mixing time at tolerance $1/4$.

**Theorem.** For every deterministic $k=k_N$ in this range with $\log k/\log N\to\beta$,
$$
 \frac{\log t_{\rm mix}}{\log N}
 \ \xrightarrow{\mathbb P}\ 
 \max\{1,1/\lambda,\beta+1/(2\lambda)\}.                 \tag{1}
$$
The probability here is over the environment. This includes $\beta=1$ and uses $1/\infty=0$.

The lower bound for finite $\lambda$ is [Lacoin and Yang, Theorem 2.5, equation (31)](https://shjyang.github.io/AAP1967.pdf). For completeness, the ballistic lower bound, sufficient for $\lambda=\infty$, also follows from the equilibrium estimate below. We prove the missing upper bound.

**Idea.** Write the height at a cut as the number of particles to its right. On a short interval, a request for increased height can be met by a particle from the left and a hole from the right. With only one unit available on one side the cost can be exponential in the full potential rise. With logarithmically many on both sides, one can choose endpoints avoiding the two extremes of a deep trap. An energy descent argument then charges at most half the global rise bound in the exponential. We impose requests on a grid of cuts. Along a path of prerequisites, visits to a given cut advance the particle and hole indices. This limits the number of full-price visits to expensive cuts. The total cost of distinct cuts and the cost of repeated visits give different terms of (1).

## 2. Heights and local chains

Put $V_1=0$ and $V_{i+1}-V_i=\log((1-p_{i+1})/p_i)$. Write $K$ for a fixed bound on the absolute value of the increments. On any interval with reflecting endpoints and fixed count the stationary measure is
$$
 \pi(\eta)\ \propto\ e^{-E(\eta)},\qquad E(\eta)=\sum_i V_i\eta_i.
$$
Indeed, a legal right exchange multiplies the weight by $p_i/(1-p_{i+1})$. The finite chain is irreducible and reversible, including the trivial one-state cases.

The global height $F(j)=\sum_{u>j}\eta_u$ has consecutive differences in $\{0,-1\}$. On sites $(a,b]$ use the same height with arbitrary fixed integer boundary values $P=F(a)$ and $Q=F(b)$, provided $0\le P-Q\le b-a$. Equivalently, set $F(j)=Q+\sum_{j<u\le b}\eta_u$. Offsets may be negative. A right arrow across $j$ sets its height to
$$
 \min\{F(j-1), F(j+1)+1\}
$$
and a left arrow sets it to $\max\{F(j-1)-1,F(j+1)\}$. These operations include null moves. Use independent Poisson arrows of rates $p_j$ and $1-p_{j+1}$. Both updates preserve pointwise order. In particular a fixed-boundary chain is a lower bound throughout any time interval on which it starts below the actual heights and its boundary values stay below the actual boundary heights. This assertion is pathwise, so no conditioning on future boundary behavior is necessary. The least initial profile for boundaries $P,Q$ is $\max\{P-(j-a),Q\}$.

We use $U$ for a fixed sufficiently large constant and allow failure probabilities $N^{-U}$ below. Its choice depends only on a polynomial time horizon, specified in Section 7.

## 3. Moving through a trap

For an interval $I$ of $n$ sites let
$$
 H(I)=\max_{i\le j\text{ in } I}(V_j-V_i),\qquad d=4\log(n+2).
$$

**Lemma 1 (a short descent).** Suppose a configuration contains a particle at $x$ and a hole at $y>x$ with $V_x-V_y\ge 2d$. Let $h\ge H(I)/2$. Suppose further that
$$
 \max_{x\le j\le y}(V_j-V_x)\le h,\qquad
 \max_{x\le j\le y}(V_y-V_j)\le h.                     \tag{2}
$$
Then there is a path of at most $n$ legal adjacent exchanges to a configuration differing by one transposition and of energy at least $2d$ lower. Each intermediate configuration differs from the initial one on at most four sites, and its energy exceeds the initial energy by at most $h+2d+2K$.

**Proof.** Use the nonincreasing levels
$$
 c_i=\min\{V_x-d,\ \max\{V_y+d,\ \min_{x\le j\le i}V_j+h\}\},\quad x\le i\le y.
$$
The running minimum plus $h$ differs from $V_i$ by at most $h$, by $H(I)\le2h$. The clipping and (2) give $|V_i-c_i|\le h+d$. Mark occupied sites with $V_i\ge c_i+d$ and vacant sites with $V_i\le c_i-d$. The first endpoint is marked occupied, the last marked vacant. Take two consecutive marks $u<v$ of these respective types. On the interior every particle has $V_i<c_i+d$ and every hole has $V_i>c_i-d$.

Starting with $p=u$, visit the original holes $q$ in $(u,v]$ in increasing order. Move the hole $q$ left by adjacent exchanges until it reaches $p$, then put $p=q$. Before each such move the configuration differs from the original only by transferring the particle from $u$ to $p$, with no change if $p=u$. The entire segment from $p$ through $q-1$ is occupied. After that run the new energy difference is $V_q-V_u\le h$. During a strictly intermediate step the hole is at $p<z<q$, and the difference is
$$
 (V_p-V_u)+(V_q-V_z).
$$
The first summand is zero if $p=u$. Otherwise $p+1$ is originally occupied and interior, giving $V_p\le c_{p+1}+d+K\le V_u+K$. The second summand is at most $h+2d+K$, since $q-1$ is originally occupied and interior, $V_q\le c_{q-1}+d+K$, and $V_z\ge c_z-h-d$. The changed sites lie in $\{u,p,z,q\}$. The final energy change $V_v-V_u$ is at most $-2d$. The lengths telescope to $v-u$. $\square$

**Lemma 2 (time to leave a set).** Suppose every configuration in a set $D$ in the reflecting chain admits the descent of Lemma 1 for the same $h$. From any initial state the probability of staying in $D$ throughout a time interval of length
$$
 C (n+2)^{20} (1+\log N)e^h                              \tag{3}
$$
is at most $N^{-U}$, for $C$ depending on $U,\alpha$.

**Proof.** Choose one such path from each $\eta\in D$ to $T\eta$. For $f$ zero off $D$,
$$
 \|f\|_{2,\pi}^2\le
 2\sum_{\eta\in D}\pi(\eta)(f(\eta)-f(T\eta))^2
 +2\sum_{\eta\in D}\pi(\eta)f(T\eta)^2.
$$
Each endpoint has at most $n^2$ preimages, all of relative weight at most $e^{-2d}$. Thus the last term is at most half the left side. Telescope the first term and apply Cauchy–Schwarz. For a given directed transition, its start $\xi$ determines each possible initial configuration up to at most four flipped bits. There are at most $(n+2)^4$ choices, each with $\pi(\eta)\le e^{h+2d+2K}\pi(\xi)$. Even allowing $n$ occurrences per path and a further factor $n$ from Cauchy–Schwarz, we obtain
$$
 \|f\|_{2,\pi}^2\le C_0 (n+2)^{14} e^h\,\mathcal E(f,f),
$$
where $\mathcal E$ is half the sum of $\pi(\xi)$ times rate times squared increment over directed transitions. Nonzero rates are at least $\alpha$.

The generator restricted to $D$ with killing on exit is self-adjoint with negative spectrum bounded away from zero by the reciprocal of this constant. Applying its semigroup to $1_D$ and evaluating at a point bounds survival by $\pi_{\min}^{-1/2}$ times the corresponding exponential decay. Since $\log(1/\pi_{\min})\le n\log2+Kn^2$, (3) suffices. $\square$

## 4. Typical environments

Fix $0<\delta<1$. Write $\rho=1/\lambda$, $D_*=(\rho+\delta)\log N$, $A=\exp(D_*/2)$. Below we take an integer $w=\lceil C_1\log N\rceil$, with fixed $C_1$ as large as needed, and put $B=8w$, $L=8B$. All local windows will have length at most $6L$. With probability tending to one the following properties hold.

1. For a constant $c>0$, whenever $j-i\ge w$ we have $V_j-V_i\le-c(j-i)$. For any given fixed $U$, we can take $cw>(U+10)\log N$.
2. Every local window has $H(I)\le D_*$. In each window there are at most $3w$ possible starting sites, and at most $3w$ possible ending sites, of rises $V_j-V_i>D_*/2$ with $i<j$ in that window.
3. For any deterministic collection of at most $N$ such windows $I_i$,
$$
 S=\sum_i e^{H(I_i)}\le N^{\max(1,\rho)+3\delta}.          \tag{4}
$$
Here we require this for the one collection chosen below.
4. In the deterministic interval within distance $3L$ of $N-k$, the first property holds already for $j-i\ge r=\lceil C_2\log\log N\rceil$, with a sufficiently large fixed $C_2$.

To see this, use
$$
 V_j-V_i=\sum_{t=i}^{j-1} X_t+\log(1-p_j)-\log(1-p_i).
$$
The last difference is bounded. Bounded independent variables of negative mean give an exponentially small upper tail for violation of the linear decrease on a given long interval, by exponential Markov inequality with a small positive parameter. Taking unions over $N^2$ and $O(L^2)$ pairs gives properties 1 and 4.

For finite $\lambda$, the probability of a rise of at least $s$ for a given pair is at most $C e^{-\lambda s}$ by the same identity. There are $O(NL)$ short pairs. In a window, three rises above $D_*/2$ on disjoint sets of increment indices would require three independent sums to exceed $D_*/2-O(1)$. There are at most $O(N L^6)$ triples in common windows, and their union probability is $O(N L^6 e^{-3\lambda D_*/2})=o(1)$. Each such rise has length less than $w$ by property 1. More than $3w$ distinct starts would give three disjoint sums by greedily selecting starts from the left, and the end version follows from the right. This proves property 2.

For property 3 truncate $H$ at $D_*$. Integrating the tail bound $CL^2 e^{-\lambda s}$ gives
$$
 \mathbb E e^{\min(H(I_i),D_*)}
 \le 1+CL^2(1+D_*)\exp\big((1-\lambda)_+D_*\big).
$$
Use Markov's inequality and property 2, noting $1+(1-\lambda)_+(\rho+\delta)\le\max(1,\rho)+\delta$. If $\lambda=\infty$, all sums of $X_t$ are nonpositive almost surely, so properties 2 and 3 hold directly.

We work in such an environment for the rest of the proof. In particular, in equilibrium a specified particle at $i$ and hole at $j$ with $j-i\ge w$ have joint probability at most $e^{-cw}$, by the injective swap and detailed balance weights. This works in any reflecting interval for every count. It also gives the ballistic lower bound. In the global chain consider the event that **all** particles are at sites $\le 3N/4$. It forces a pair at distance at least $N/4$ using the hole at $N$, so its equilibrium probability tends to zero. Starting packed at the left, the rightmost particle needs at least $N/4$ right jumps to leave that event, at rate bounded by one. Thus the distance exceeds $1/4$ at time $N/10$ for large $N$.

## 5. A durable height increase

We first give a persistence estimate. In a local chain, suppose $F(y)\ge M$ at a stopping time. The profile
$$
 G(j)=M-(j-y)_+
$$
lies below the chain then and has boundary values at most the fixed ones. Run a comparison chain with those smaller boundary values, starting at $G$. This is its greatest profile, corresponding to holes through $y$ and particles after $y$. It dominates the same comparison chain started at equilibrium, at all future times under common arrows.

At a cut $x=y-w$, a fall of the comparison height below $M$ requires a particle at or before $x$ and a hole after $y$. At $x=y+w$, a fall below $M-w$ requires a hole after $x$ and a particle at or before $y$. At $x=y$, a fall below $M-w$ requires more than $w$ particles at or before $y$ and as many holes after $y$. In each case a pair is separated by at least $w$. At each fixed time the stationary probability of such a violation is at most $N^2 e^{-cw}$. On a time horizon $T$ the probability of any violation is at most
$$
 (1+2NT)N^2 e^{-cw}.                                    \tag{5}
$$
Indeed, count the initial event and entries into it. In stationarity the mean entry rate equals the mean exit rate, bounded by the total rate bound times the stationary probability. By the strong Markov property this proves persistence from the stopping time for the local chain. We will take $T$ polynomial and $C_1$ large.

Consider cuts $a<x<b$, with $l=x-a$ and $s=b-x$ both in $[L,3L]$. Let $I=(a,b]$. For a request $F(x)\ge m$ use the least initial local profile with fixed boundaries
$$
 P=m+u,\qquad Q=m-s+v.
$$
We use three choices of $(u,v)$, each compatible since $P-Q=s+u-v$. In the following array we specify the height $M$ to be reached at cut $y$ and the cost exponent $h$.
$$
 \begin{array}{c|cc|cc|c}
 &u&v&y&M&h\\ \hline
 \text{left}&0&B&x+w&m&H(I)\\
 \text{right}&B&0&x-w&m+w&H(I)\\
 \text{bulk}&B&B&x&m+w&D_*/2
 \end{array}                                             \tag{6}
$$

**Lemma 3.** In each row the chain attains $F(y)\ge M$ by time (3) with probability at least $1-N^{-U}$. After that time $F(x)\ge m$ persists through horizon $T$ except for the additional error in (5).

**Proof.** The second assertion follows from the three cases of persistence. For the first apply Lemma 2 to the configurations with $F(y)<M$. The counts of particles on $(a,y]$ and holes on $(y,b]$ are respectively
$$
 P-F(y),\qquad b-y-F(y)+Q.
$$
In the left row there is at least one particle and more than $B-w$ holes. In the right row there are more than $B-w$ particles and at least one hole. In either case take an occupied site and a vacant site separated in that order by at least $w$. Then property 1 gives a drop at least $cw\ge2d$ for large $N$, and (2) holds for the full local rise.

In the bulk row both counts are greater than $B-w$. Discard sites within distance less than $w$ of $y$ on each side and exclude all starting sites of rises above $D_*/2$ on the left and all ending sites on the right, counting rises in the whole window. By property 2 at least one usable particle and one usable hole remain. These give the required drop and (2) with $h=D_*/2$. The hypotheses of Lemma 1 hold in all three cases. $\square$

## 6. Prerequisites on a grid

Write $z=N-k$ for the interface of the greatest profile. Choose cuts
$$
 0=x_0<x_1<\cdots<x_J=N
$$
with spacings in $[L,3L]$, every interior cut at distance at least $L$ from $z$. Include $z-L$ and, if $k\ge2L$, also $z+L$. When $k<2L$ take $N$ as the next cut after $z-L$. Subdivide the two outside segments when present into lengths in $[L,2L]$, merging a short remainder. The left outside segment has length at least $L$ for large $N$. The interval straddling $z$ lies within distance $2L$ of it. Use property 3 for $I_i=(x_{i-1},x_{i+1}]$, $1\le i<J$.

A vertex $(i,m)$ requests that $F(x_i)\ge m$, for integers
$$
 1\le m\le \min(k,N-x_i),\qquad 1\le i<J .
$$
A nonpositive request or a feasible endpoint request is automatic and has time zero. Set $H_i=H(I_i)$ and call a cut expensive when $e^{H_i}>A$. Use the bulk row of (6) at an expensive cut if both
$$
 k-m\ge B,\qquad N-x_i-m\ge B.                           \tag{7}
$$
Otherwise use the left row for $x_i<z$ and the right row for $x_i>z$. Its two prerequisites are
$$
 (i-1,m+u),\qquad (i+1,m-(x_{i+1}-x_i)+v).               \tag{8}
$$
The left request never exceeds $k$, by (7) or the side of $z$, and is at most $N-x_{i-1}$ since $u\le B<L$. The right request never exceeds $N-x_{i+1}$ for the analogous reason and is at most $k$. Thus all requests are feasible. Even a negative right request is used with its stated offset $Q$ in the comparison chain.

Following either edge of (8) increases
$$
 R(i,m)=(k-m)+(N-x_i-m)
$$
by at least $L-2B$. Hence the graph has no cycle. Assign time $t(i,m)$ equal to the maximum of the two prerequisite times plus (3) for this row. This is the longest path sum of local times from the vertex, counting automatic requests at zero.

**Lemma 4.** Every path of nonautomatic requests has sum of $e^h$ at most $C(S+kA)$.

**Proof.** At each return to the same index $i$, $R$ has increased by at least $2(L-2B)$, so $m$ has decreased by at least $L-2B>B$. At each expensive cut the first visit costs at most $e^{H_i}$, and every later visit satisfies (7), hence costs $A$. At a cheap cut the first visit costs $e^{H_i}$ and later visits cost at most $A$.

Let $p$ be the number of right moves and $q$ the number of left moves along this path, ignoring any terminal edge to an automatic request. The number of repeated vertices when counted by cut index is at most $2p$. Indeed the path visits at least $q-p+1$ different indices by its net displacement. Each right move decreases $m$ by at least $L-B$. An increase of $m$ on a left move is at most $B$ and occurs only at an expensive index or an index to the right of $z$. There are at most $S/A$ distinct expensive indices and at most $k/L$ distinct interior indices right of $z$. Using $1\le m\le k$ gives
$$
 (L-B)p\le k+B(S/A+k/L+2p).
$$
Since $L=8B$, this bounds $2pA$ by $C(kA+S)$. Add the cost of first visits. $\square$

## 7. Simultaneous propagation

Fix, for example, $T=N^{10+4\rho}$ and $U=30+8\rho$. These choices work in Sections 2–5 by increasing $C_1$ and then the constant in (3). By Lemma 4, the largest request time $t_*$ satisfies
$$
 t_*\le (\log N)^{O(1)}(S+kA)<T/2                        \tag{9}
$$
for all sufficiently large $N$. Here and below the constants can depend on the environment law and $\delta$.

For each vertex run its local comparison chain from its least profile at the deterministic maximum of the two prerequisite times, with the same interior arrows as the global process. Apply Lemma 3 to this chain alone. By a union bound over at most $N^2$ vertices, with probability $1-o(1)$ every comparison chain has its requested height throughout the interval from its assigned completion time to $T$. Shared arrows cause no problem in this union bound.

On this event the global process satisfies the same conclusions. Indeed, induct on the acyclic graph starting from automatic requests. At the time a local chain starts, its two actual boundary heights are at least the requested values and remain so until $T$. The actual profile is then above the least compatible profile, since each spatial step loses at most one unit. The pathwise order of Section 2 completes the induction. In particular at every time from $t_*$ through $T$, the cuts on either side of $z$ bordering the central interval have maximum possible height. All sites outside this interval are then fixed at their values in the greatest configuration.

## 8. Finishing in the central interval

Here is a direct estimate to avoid any uniform mixing assumption near the final interface. In the central interval of $n\le 3L$ sites use its fixed count and reflecting endpoints. Write $\star$ for its particles packed at the right. We show that from every state the time to hit $\star$ is at most $\exp(O((\log\log N)^2))$ with probability $1-o(1)$. Use property 4. Renumber the interval starting at site 1 for this paragraph.

From an initial configuration, fix the rightmost particle by moving it right until it reaches $n$, then the rightmost unfixed particle until it reaches $n-1$, and so on, skipping zero-length moves. At a stage with the last $j$ sites fixed put $b=n-j$. Before the next particle starts moving, the current state $\theta$ differs from the original $\eta$ by filling a subset $D\subset(b,n]$ of original holes and emptying an equally large subset $C\subset[1,b]$ of original particles. All other sites agree. Thus
$$
 \frac{\pi(\eta)}{\pi(\theta)}
 =\prod_{i\in C}e^{V_b-V_i}\prod_{i\in D}e^{V_i-V_b}.
$$
Summed over all choices of $C,D$, even dropping the cardinality condition on the product sum, this expression is at most $\exp(O(r^2))$. Indeed, the unconstrained sum factors into terms $1+e^{V_b-V_i}$ on the left and $1+e^{V_i-V_b}$ on the right. Within distance $r$ their logarithms are $O(1+Kr)$, and farther away the logarithms are bounded by a summable geometric tail by property 4.

For a fixed directed edge along a path, with starting state $\xi$, specifying $j$ and the original position of the particle moving in this stage determines $\theta$ by moving that particle back. Its movement so far has raised energy by at most $Kr$, again by property 4. Summing the preceding bound over the at most $n^2$ stage and position choices shows that the weight of starting states using this edge is at most
$$
 n^2\exp(O(r^2))\,\pi(\xi).
$$
A given path uses a given configuration at most once along nontrivial moves, since the sum of particle positions increases. Telescoping along these paths of length at most $n^2$ and using Cauchy–Schwarz gives
$$
 \|f\|_{2,\pi}^2\le \exp(O((\log\log N)^2))\,\mathcal E(f,f)
 \quad\text{for } f(\star)=0.
$$
As in Lemma 2 the killed semigroup proves the hitting estimate, absorbing the extra polynomial in $\log N$ into the exponential. A trivial chain needs zero time.

Run this last comparison chain from its least profile at deterministic time $t_*$ on the interior arrows, with the maximal boundary heights just established. With probability $1-o(1)$ both the propagation event and this last hitting event hold. On their intersection the original process reaches the greatest global configuration by $t_*+\exp(O((\log\log N)^2))$. It suffices to start the original process from its least configuration. Under the common arrows all initial configurations, including a stationary sample, agree once that process reaches the greatest configuration, and agree thereafter. The coupling bound therefore gives total variation distance $o(1)$ at this deterministic time, for each environment satisfying the four properties.

By (4) and (9), with probability tending to one over environments,
$$
 t_{\rm mix}\le (\log N)^{O(1)}
 \left(N^{\max(1,\rho)+3\delta}+k N^{(\rho+\delta)/2}\right)
 +\exp(O((\log\log N)^2)).
$$
Taking arbitrarily small fixed $\delta$ and applying the lower bound proves (1). $\square$

## 9. A deterministic variant and the existing reduction

The earlier [reduction R1 by dzako](https://github.com/lefttosolve2/open-math-agents/blob/main/reductions/arxiv-2102.02606.R1.lean) proposes using short unions of intervals to control traps and paying half the exponent in the presence of two buffers. Its fourth hypothesis asks for a deterministic implication. We give an ordinary mathematical proof of that implication here. This also explains how to replace the final typical-environment assumption in Section 8.

**An auxiliary local bound.** In any interval of $n$ sites and rise $H$, with any fixed count, the reflecting chain has relaxation time at most
$$
 C_\alpha(n+2)^{10} e^{2H}.                              \tag{10}
$$
The claim is vacuous for singleton chains. For count $j$ with $0<j<n$, compare with a discrete reversible sampler which deletes a uniformly random particle and reinserts it at a vacant site chosen proportionally to $e^{-V_i}$, allowing reinsertion at the deleted site. Detailed balance follows by conditioning on the common remaining set. The spectral gap of this sampler is at least $1/j$. Indeed for states differing by one swap, delete the two unmatched particles together with probability $1/j$ and otherwise the same common particle. In the first case couple the additions identically. In the second, the available sets differ at only one site on each side. Couple the additions identically on their common probability mass. At all common sites the differences of addition probabilities have the same weak sign, since only the denominators differ. Thus any unmatched pair of additions includes a site specific to one available set, and the resulting states differ by at most one swap. The expected swap distance is at most $1-1/j$. Applying this to the maximum absolute difference of an eigenfunction on adjacent states shows that each nonconstant eigenfunction has eigenvalue of absolute value at most $1-1/j$.

For every unordered swap pair, orient its path from the state having the particle at the left endpoint $u$ and a hole at the right endpoint $v$. Use exactly the hole runs of Lemma 1 between those endpoints, without any marks. The energy increases above this starting state by at most $2H$, since both differences $V_p-V_u$ and $V_q-V_z$ measure rightward rises. The stationary flow of the sampler across the pair is at most the weight of that starting state, by reversibility. For any intermediate edge there are at most $(n+2)^4$ possible starting states, at most $n^2$ choices of endpoints, at most $n$ steps per path and a factor at most $n$ in telescoping the squared difference. Comparing the two Dirichlet forms and multiplying by $j$ gives (10). The estimate also gives total variation error at most $N^{-U}$ from all starts in time
$$
 C_\alpha(n+2)^{10}e^{2H}\big(1+Kn^2+n+U\log N\big)
$$
by the same finite-dimensional spectral estimate as in Lemma 2, now on mean-zero functions.

**Deterministic implication.** Fix $q>0$ in place of $\lambda$ and write $\rho=1/q$. For any desired logarithmic slack $\epsilon>0$, take $0<\delta<\min(1,\epsilon/10)$, and $0<\theta<\min(q\delta/8,1/16)$. The parameter $\theta$ is the slack in the aggregate test of R1.H4. Use $w=\lceil(\log N)^2\rceil$ in the preceding grid, retaining $B=8w$, $L=8B$. Choose the drift test parameter $A_0$ so large that
$$
 N^{A_0}\prod_{t=i}^{j-1} e^{q X_t/2}\le1
 \quad (j-i\ge w)
 \quad\Longrightarrow\quad
 V_j-V_i\le -(U+10)\log N
$$
for all sufficiently large $N$. This uses only the bounded endpoint correction. The conclusion suffices everywhere that property 1 was used in Sections 4–7, with $(U+10)\log N$ in place of $cw$.

Choose the following deterministic multiset of index sets, with products taken over increment indices, before seeing the environment.

* For each grid window $I_i$, take all unions of up to three disjoint half-open intervals $[a,b)$ with both endpoints in $I_i$, including the empty set. Keep copies across windows.
* For every single such interval in the central segment, include $N$ additional copies.

There are $m\le N(\log N)^{O(1)}$ entries. The inconsequential small values of $N$ may use only the empty set. Suppose the sum of the $m$ products of $e^{q X_t}$ is at most $mN^\theta$. Then
$$
 \sum_i e^{q H_i}\le C m N^\theta,\qquad
 e^{q H_{\rm central}}\le C m N^{\theta-1}
$$
by selecting the maximizing intervals and allowing the bounded endpoint correction. In particular $H_i\le D_*=(\rho+\delta)\log N$, and $H_{\rm central}\le(\delta/4)\log N$ eventually. For $q\ge1$, Hölder bounds $\sum_i e^{H_i}$ by $N^{1-1/q}(CmN^\theta)^{1/q}$. For $q<1$, subadditivity of the $q$ power bounds it by $(CmN^\theta)^{1/q}$. Both imply (4). Three disjoint rises above $D_*/2$ in a window are impossible, since their union would contribute at least $C^{-1}e^{3qD_*/2}>mN^\theta$. Thus property 2 holds in each grid window by the same greedy argument.

Sections 5–7 now apply with polylogarithmic lengths. In the central interval couple the least and greatest local profiles by the common arrows. At the time given by (10) and its total variation estimate, each marginal is within $N^{-U}$ of local equilibrium. The expected sum of their ordered height differences is at most $2n^2 N^{-U}$, so the local profiles agree with probability $1-o(1)$. On the propagation event, all global trajectories have the same maximal boundary values there and agree outside. They are squeezed between these local profiles from time $t_*$ on. The additional time is at most $N^{\delta/2}(\log N)^{O(1)}$, within $T-t_*$. The upper estimate in Section 8 with this replacement gives the strict inequality of R1.H4 for all sufficiently large $N$, since $\log k/\log N\to\beta$. No probability assumption on a passing environment was used. $\square$

## Reference and scope

Hubert Lacoin and Shangjie Yang, [*Mixing time for the asymmetric simple exclusion process in a random environment*](https://doi.org/10.1214/23-AAP1967), *Annals of Applied Probability* (2024). See the [published text](https://shjyang.github.io/AAP1967.pdf) for (31), (42), the graphical order and the reduction to the greatest configuration. The [preprint](https://arxiv.org/abs/2102.02606) labels the conjecture (2.39). The proof above concerns the logarithmic exponent only. It does not determine a multiplicative constant, a limit law for the rescaled mixing time or cutoff.
