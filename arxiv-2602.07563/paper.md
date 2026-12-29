# Zero-free matching transforms through rank 25 and square cumulants at every order

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed computer-assisted partial results. The proofs and programs await independent review.*

## 1. Statements

On an $m$ by $n$ board of independent exponential costs of rate one, let $C$ be the least total cost of a matching of size $k$, with $1\le k\le m\le n$. Write
$$
R=mn/k,\qquad F(u)=\mathbb E\exp(Ru C),\qquad
b_p=p[u^p]\log F(u)=\frac{R^p\kappa_p(C)}{(p-1)!}.
$$
The restriction $m\le n$ costs nothing by transposition.

**Theorem 1.** For $k\le25$, $F$ has no zero in $|u|<1$ for **all** $m,n$. If $n<3k$, all cumulants are positive in this rank range.

**Theorem 2.** On the square $m=n=k$ the same zero exclusion holds through $k=64$, and $b_p\ge k$ for every $p\ge1$ through that size. For every square through size 32, simultaneously for all orders,
$$
 k\le b_p<2k,\qquad
 \left(\frac{\kappa_p}{p!}\right)^2
 <
 \frac{\kappa_{p-1}}{(p-1)!}\frac{\kappa_{p+1}}{(p+1)!}
 \quad(p\ge2\text{ for the second inequality}).
$$
The lower bound is strict for $k>1$. The same full disk and strict positivity of all cumulants also hold for $2\le k\le30$ and $n\le k+2$.

The bounds on $b_p$ address the addendum following Conjecture 10 in [Wästlund, arXiv:2602.07563](https://arxiv.org/abs/2602.07563). The disk is his Conjecture 11. In particular the upper bound on squares is $\kappa_p<2(p-1)!/k^{p-1}$. No assertion here settles the general rank problem.

**Context.** I use Wästlund's Theorem 8 and its queue reformulation in [the research notes of @tharunekam](https://github.com/tharunekam/math-work/tree/ce124cf/research/lefttosolve/arxiv-2602.07563) and [T. Atashbar, Section 8.1, Proposition 2](https://hexagonmath.org/pdf/2612.02578v1). Atashbar reviews earlier full-disk results through rank 14, proves strict log-convexity in several families including all rectangles of ranks $1,2,3,7,8,9$, and gives asymptotic results for squares. His strict log-convexity corrects the suggested direction in the original paper. The notes also give a linear sufficient bound with unspecified constant for the longer side and many other results. I borrow in particular the forward normalization in [uniform-quadratic-rectangles](https://github.com/tharunekam/math-work/blob/ce124cf/research/lefttosolve/arxiv-2602.07563/uniform-quadratic-rectangles.md). I also consulted the Left to Solve discussion, including @MattGaiser's work on queue transforms. The methods used here are a one-polynomial certificate for products of the largest reciprocal zeros, a disk calculation carried continuously to infinite side lengths, and a dyadic logarithmic derivative calculation for the square inequalities.

## 2. The polynomials

For $i=k,\ldots,1$ and $1\le r\le i$ put
$$
 \lambda_{ir}=\frac{mnr}{k(m-k+i)(n-i+r)}.
$$
All scales are in $(0,1]$, since the row maximum is $mi/[k(m-k+i)]\le1$. With $f_{k+1}(r)=1$ use
$$
 f_i(0)=f_{i+1}(1),\qquad
 (n-i+r)(1-\lambda_{ir}u) f_i(r)
 =(n-i)f_{i+1}(r+1)+r f_i(r-1).
 \tag{1}
$$
The cited queue identity gives $F=f_1(1)$. It applies also when $n=k$ and the last row opens no further label. A formal identity suffices since the moment series has nonnegative coefficients and the rational right side is analytic in the unit disk. Monotone convergence for positive real $u$ there gives exponential integrability, hence the complex identity by absolute convergence. The case $k=1$ is simply $F=(1-u)^{-1}$ and satisfies the stated conclusions directly.

Let $D=\prod_{i,r}(1-\lambda_{ir}u)$ and $P=DF$. We retain all common factors. In (1) each dependency path visits a positive-$r$ state at most once and visits at least one per row. Thus $P$ is a polynomial of degree at most $d=k(k-1)/2$ with $P(0)=1$. Write
$$
 P(u)=\prod_{a=1}^d(1-\rho_a u),\qquad
 b_p=\sum_{i,r}\lambda_{ir}^p-\sum_a\rho_a^p.
 \tag{2}
$$
Pad by zeros if necessary. The sum over $\rho_a$ is real.

The function **numerator** in **verify.py** uses integer arithmetic. For each row write $c/b=k(m-k+i)/(mn)$ in lowest terms and multiply (1) by $c$. The new denominator factor is $c(n-i+r)-bru$. During the row the running denominator is the old common one times the prefix of these factors up to $r$. Thus the old-row term in the numerator needs the prefix through $r-1$ and the same-row term already has it. A reverse pass attaches the remaining suffix. The returned numerator is its constant term times $P$, checked against the denominator at zero.

## 3. One coefficient test for all orders

Let $T$ be a power of two. Define $P_T(u)=\prod_a(1-\rho_a^T u)$ and let $g_j=[u^j]P_T$. Starting at $P_1=P$, each step takes the even and odd parts $E(u^2)+uO(u^2)$ to $E(u)^2-uO(u)^2$. This is Graeffe iteration.

**Lemma.** Suppose $B_1\ge\cdots\ge B_d>0$ and
$$
 \sum_{j=1}^d \frac{2^j |g_j|}{B_1\cdots B_j}<1.                 \tag{3}
$$
Then, sorting the $\rho_a$ by decreasing modulus, $\prod_{a\le l}|\rho_a|^T<\prod_{a\le l}B_a$ for every $1\le l\le d$. In particular for every $s>0$,
$$
 \sum_a|\rho_a|^{Ts}<\sum_a B_a^s .
 \tag{4}
$$

**Proof.** On radius $L=2/B_l$, put $M=\prod_{a\le l}B_a/B_l^l\ge1$. The largest of $\prod_{a\le j}B_a/B_l^j$ is $M$. Thus (3) gives $\max_{|u|=L}|P_T(u)|<1+M\le2^l M$. The exponential of the circular mean of $\log |P_T|$ is $\prod_a\max(1,L|\rho_a|^T)$ by Jensen's formula. It dominates $L^l\prod_{a\le l}|\rho_a|^T$. Cancellation gives the claim. For the last assertion take logarithms of the product comparisons. Subtract $t$ from each logarithm and maximize partial sums including the empty sum. This compares the sums of the positive parts for every real $t$, strictly on an interval just below $\log B_1$. Integrate with weight $s^2 e^{st}$, with zero factors contributing zero. $\square$

Use (3) with $B_j=\beta_j^T$, where the $\beta_j$ are a decreasing list of $d$ of the scales in (2). It follows that each $|\rho_a|<1$ and
$$
 b_p>\sum_{\text{omitted scales}}\lambda_{ir}^p,\qquad p\ge1.  \tag{5}
$$
This argument bounds every order using the same finite test and avoids locating or separating individual roots.

* **finite.py** retains the $d$ largest scales. The strict test passes on all 11,372 boards $2\le k\le25$, $k\le m\le n<3k$. For fixed $k$ there are $k(2k+1)$ boards. The power used is the least power of two strictly exceeding $6k^2$.
* **verify.py** instead omits all $r=i$. On a square these are $k$ unit scales. It checks all 63 squares from 2 to 64 plus the five additional boards per rank for $2\le k\le30$, $k<n\le k+2$. For the additional boards the power is increased by a factor 32. Inequality (5) gives the square lower bound. At size 64 the degree is 2016 and the test sum is less than $0.0041$.

Both programs use Arb balls after the exact numerator computation. Every test uses a strict comparison on the enclosure. Arbitrary-precision choices affect whether the calculation succeeds. They do not supply any presumed error tolerance.

## 4. A continuous test for all longer rectangles

Assume $n\ge3k$. Put $x=k/m,\ y=k/n,\ H_j=k-(k-j)x$, $a_j=j/H_j$. For $1\le d\le j$ define $Q_{j,d}$ in order of increasing $j$, then increasing $d$, with $Q_{j,0}=1$ and $Q_{j-1,j}=0$:
$$
 \big[H_j(1-dy/k)-(j-d)u\big]Q_{j,d}
 =(H_j-ju)Q_{j-1,d}+\frac{(j-d+1)yH_j}{k}Q_{j,d-1}.
 \tag{6}
$$
The normalized forward form of (1) is
$$
 F(u)=\prod_{j=1}^k \frac{1-j/n}{1-a_j u}\ S(u),\qquad
 S(u)=\sum_{d=0}^k Q_{k,d}.                                  \tag{7}
$$
Indeed, expand (1) into paths, calling the step to the next row an opening and the step reducing $r$ a death. At row $j$ after $d$ deaths, $r=j-d$. The opening weight is $(1-j/n)/D_{j,d}$ and the death weight is $(j-d)/(nD_{j,d})$ where $D_{j,d}=1-d/n-(j-d)u/H_j$. At $r=0$ the opening weight is one. Divide the weight of all paths exiting row $j$ after $d$ deaths by the weight of the path exiting it without any death so far. The two possibilities on entry to the last state are opening from the previous row and dying in the same row. Their contributions give (6) by canceling the opening factors. Summing the exits gives (7).

We extend the parameters in (6) to the entire rectangle $0\le x\le1$, $0\le y\le171/512$, which contains all the long boards. The factors on the left of (6) have positive real part for $|u|\le1$ since $H_j\ge j$ and $j(1-dy/k)-(j-d)\ge d(1-y)>0$. For $y=0$ one has $S=1$. Thus for each $x$ it suffices to certify that $S$ never vanishes on the unit circle throughout this rectangle. Its number of zeros inside is then constant as $y$ increases from zero by the argument principle. The prefactor in (7) is zero-free in the open disk.

### The boundary certificate

By conjugation it suffices to use two quarter arcs with
$$
 u(t)=\frac{\sigma(1-t^2)+2it}{1+t^2},\quad 0\le t\le1,\quad \sigma\in\{-1,1\}.
$$
On any box in $x,y,t$, denote center values by the same letters. Write $h_x,h_y,h_t$ for the half-widths, $h=(k-j)h_x$ and $h_u=2h_t$ since $|u'(t)|\le2$. For one update write
$$
 H=H_j,\quad v=d/k,\quad b=(j-d+1)/k,\quad s=1-vy,
 \quad A=H-ju,\quad B=byH,\quad D=Hs-(j-d)u.
$$
Suppose the inputs $Q_{j-1,d},Q_{j,d-1}$ on this box are within $e_l,e_f$ of complex centers $l,f$. Take any complex center $q$ for the new value. A lower bound for the denominator modulus is
$$
 D_* = |D|-sh-(H+h)v h_y-(j-d)h_u .
$$
If this is positive an error radius for $q$ is the following quantity divided by $D_*$:
$$
\begin{aligned}
 &(|A|+h+jh_u)e_l + b(H+h)(y+h_y)e_f + |Al+Bf-Dq|\\
 &\quad{}+h|l+byf-sq|+h_y(H+h)|bf+v q|+h_u|(j-d)q-jl|.
\end{aligned}                                                    \tag{8}
$$
To see this, first bound the effect of changing the inputs at the displaced parameters. For the remaining residual with inputs frozen, vary $H$ first, then $y$ at the displaced $H$, then $u$. Each change is linear with the other variables fixed. This gives the second line, including the mixed term in the first two parameters.

The code in **boundary.cpp** bisects one coordinate at a time, using an approximate calculation only to propose subdivisions. A box is accepted exclusively by **certify** in **interval.hpp**. It evaluates (8), including the residual of the chosen dyadic $q$, with outward interval arithmetic. The lower bound for the modulus of the sum of final centers must strictly exceed the sum of the radii. If any denominator lower bound is nonpositive the test fails for that box. For each sign the initial box has center and half-width vector $(1/2,171/1024,1/2)$. The largest total bisection depth in the logs is 25. Thus every endpoint and midpoint is exactly representable in binary64. The two children cover their parent.

The certificate uses normal IEEE binary64 evaluation with gradual underflow, nearest rounding, correctly rounded square root and no contraction or fast-math. The interval operations step outward to the adjacent number after each elementary endpoint operation. Negation and selection of minima and maxima are exact. The product uses all endpoint pairs. For a complex modulus, squaring intervals and adding gives an enclosure of the squared modulus, with lower endpoint clipped at zero before taking square roots. The interval used for the center of the arc encloses the exact rational formula there. The choice of approximate $q$ has no accuracy requirement. These checks passed on a total of 883,108 terminal boxes for $k=2,\ldots,25$, the largest single count being 176,756 for $k=25$. This completes Theorem 1.

## 5. Both square bounds and strict log-convexity

For $2\le k\le32$ exactly $2k-1$ scales are one, those with $r=i$ or $i=k$. Let $D_0$ be the product over the others. Set $M=2k-1$ and let $T$ be the least power of two strictly greater than $42k^2$. Then
$$
 b_p=M+[u^{p-1}]\left(\frac{P'}P-\frac{D_0'}{D_0}\right).       \tag{9}
$$

**Initial segment.** For each $V=P,D_0$, normalize the constant term to one and denote the Graeffe transforms by $V_B$. The identity
$$
 \frac{V'(u)}{V(u)}\equiv
 V'(u)\prod_{B=1,2,4,\ldots,T/2} V_B(-u^B)\pmod {u^T}
$$
follows by telescoping, since the final denominator is $V_T(u^T)\equiv1$. Calculation in residue classes modulo $B$ keeps each multiplication small. The program **square_bounds.py** checks
$$
 k<b_p<2k\quad(1\le p\le T),\qquad
 p^2 b_{p-1}b_{p+1}>(p^2-1)b_p^2\quad(2\le p<T).
 \tag{10}
$$
The latter is exactly strict log-convexity of $\kappa_p/p!$ after canceling the exponential scaling.

**Tail.** For each of the two polynomials the same program verifies (3) with
$$
 B_j=\frac{1}{64T^2j^2}.
$$
There is no test needed for a constant polynomial. For $p\ge T$, (4) applied to each with $s=p/T$ bounds the total error in (9) by
$$
 |b_p-M|\le 4(64T^2)^{-p/T}\le\frac1{16p^2}.
$$
Here $\sum j^{-2}<2$ and $s^2\le64^{s-1}$ for $s\ge1$. This proves the two bounds in the tail. For $p\ge T+1$ each of the three neighboring values is within $a=1/(4p^2)$ of $M$. The difference of the two sides of (10) is at least
$$
 p^2(M-a)^2-(p^2-1)(M+a)^2\ge M^2-M>0.
$$
At $p=T$ the initial segment as described needs one more neighbor. We use the initial values for $b_{T-1},b_T$ and the lower bound $M-1/(16(T+1)^2)$ for $b_{T+1}$, with a separate strict check in the program. This finishes Theorem 2.

## 6. An open ratio question

There is also a triangular series with a useful factorization on squares. Let $g_i(X)$ be the generating polynomial of active labels just before opening $i+1$, with the weights from (1) accumulated through the waiting period before that opening. Thus $g_0=1$. For $i<k$, $a=k-i$, the forward rule is
$$
 a g_i+\big((1-ku/i)X-1\big)g_i'=aXg_{i-1}.
$$
Indeed the factor on coefficient $r$ on the left before the derivative transfer is $a+r(1-ku/i)$, and the inflow by a death is $(r+1)[X^{r+1}]g_i$. The inflow by opening is $a[X^{r-1}]g_{i-1}$ after including the outgoing opening weight in $g_i$. In the last row all active labels die with one factor $(1-u)^{-1}$ each. Thus $F=(1-u)^{-1}g_{k-1}((1-u)^{-1})$.

Put
$$
 p_{ih}=\binom ih^{-1}[Y^h](1-u)^i g_i((1+Y)/(1-u)).
$$
Expansion gives $p_{00}=1$, zero outside each row, and
$$
 (i(a+h)-khu)p_{ih}
 =a\big((i-h)(p_{i-1,h}+u p_{i,h+1})+h p_{i-1,h-1}\big).
$$
All in-range constant coefficients are positive by induction. In particular with $r_{ih}=p_{ih}/p_{i,h-1}$ one gets
$$
 F=(1-u)^{-k}\prod_{i=1}^{k-1}(1-u r_{i1})^{-1}.
$$
Nonnegative Taylor coefficients of $r_{i1}$ would give the lower bound on every square directly by taking logarithms. Via Pringsheim's theorem they would also give the disk, since $F$ is positive and analytic on $[0,1)$ and its logarithm has no singularity there.

The diagnostic **ratios.py** finds positive coefficients at all in-range $i,h\ge1$ through degrees $16,128,99,64,15,50$ respectively for sizes $48,64,125,200,320,450$. The stronger assertion for positive-degree coefficients of the logarithms fails already at
$$
 [u^3]\log r_{45,1}\in(-0.001212,-0.001211)\qquad(k=48).
$$
These finite checks do not prove positivity of the ratios in general. No part of Theorems 1 or 2 assumes it.

## 7. Reproduction and scope

The accompanying README gives the exact commands. The separate check **compare.py** evaluates (1) via the integer polynomials and compares to Wästlund's original equation (41) at three rational arguments on 140 boards, also testing the transformed recurrence on the included squares. The certificate calculations rely on exact integers, python-flint 0.9.0 with Arb enclosures, and the specified binary64 model for the parameter covering. Printed decimal summaries serve only as records. The programs make the required decisions before decimal formatting. These are ordinary mathematical arguments with reproducible computational steps. They have not been formally verified in Lean.
