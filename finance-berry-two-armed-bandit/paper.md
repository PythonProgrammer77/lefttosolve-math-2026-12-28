# Berry's bandit conjecture for rare successes, uniformly in both prior masses

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed partial result on Berry's Conjecture B. This ordinary mathematical manuscript awaits independent review.*

## 1. Result and context

Each of two arms has a fixed unknown Bernoulli success probability. The independent priors are $A=\mathrm{Beta}(a,b)$ and $B=\mathrm{Beta}(c,d)$ with all four parameters real and positive. A success pays one, a failure zero. With a finite number of trials remaining, the objective is to maximize the expected total reward. Write
$$
      u=a+b,\qquad v=c+d,\qquad x=a/u,\qquad y=c/v.
$$

**Theorem.** Suppose $u\le v$ and $x\ge y$. With $n+1$ trials remaining, the first arm is an optimal choice whenever
$$
                              16ny\le1.                     \tag{1}
$$
The bound holds simultaneously for all prior masses, including arbitrarily small positive differences between them.

[Berry's conjecture](https://www.dpmms.cam.ac.uk/~rrw1/research/unsolved.html) asks for this conclusion without (1). For instance, with 1001 trials, equal means $1/16000$ and prior masses 10 and $10.001$ are covered. Small mean alone, with no relation to the horizon, is outside this theorem.

**Prior work.** The problem is Berry's 1972 Conjecture B for beta priors. See also [Zhang and Wu, 2023](https://www.mdpi.com/2227-7390/11/3/733) for partial results. We use the exchange recursion and monotonicity appearing in [the registered problem and its first reduction](https://lefttosolve.com/p/finance-berry-two-armed-bandit). The comparison of common observation histories is related to work by @TommyMaHaoKun and @JasonZhu314 (desk note 3250546). The posterior upper bound from @JasonZhu314 (note 3251380) will be important. The low-mean shortfall method, the large-mass comparison using an extra failure, and the free-information bound follow the approach of Liuning Peng, @Magicalliuning, [linear concentration criterion](https://github.com/Magicalliuning/math-research-supplements/blob/26e0138e04bf336a67511b54c6978cd0b3322e51/increments/berry/linear.md), note 3320010. That criterion includes $ny\le1$ when $v\ge 3n-24$. We supply proofs of the ingredients we need.

The new step is a comparison across a single failure, proved together with a quantitative error bound in Section 4. A loss of positive advantage from one more trial can only come from a rival success if the comparison value after failure was positive. Also, at a tie one can test the rival after a whole block of observations. This second bound makes a small tail probability effective even for very long horizons.

## 2. Basic inequalities

Write $A^+$ and $A^-$ for increments of $a$ and $b$ by one, respectively, with means $x^+$ and $x^-$. Use the same conventions for $B$. Operators $P_A,P_B$ average over one observation of the indicated arm, updating just that arm. Let $V_j$ be the optimal value with $j$ trials, $V_0=0$, and define
$$
 G_j(A,B)=x+P_A V_j-y-P_B V_j,\qquad
 J_j=(G_j)_+,\qquad F_j=(-G_j)_+ .
$$
Thus $j$ counts trials **after** the first. The shortfall $F_j$ is the cost of forcing the first arm now. Independence gives
$$
   G_0=x-y,\qquad G_{j+1}=P_A J_j-P_B F_j.                 \tag{2}
$$
Indeed use $V_{j+1}=y+P_B V_j+J_j$ under $P_A$ and $V_{j+1}=x+P_A V_j+F_j$ under $P_B$. The two mixed terms cancel.

All these functions are continuous. The gap is nondecreasing in $a,d$ and nonincreasing in $b,c$. Improving $A$ by increasing $a$ or decreasing $b$ improves both posterior states and puts more weight on the better state. Induct in (2) and use antisymmetry for the other arm. The same induction shows $V_j$ increases weakly with either arm's improvement, using the original optimality recursion.

We also use a finite-horizon version. If an assignment of priors gives at least as large a first mean and at most as large a second mean after every pair of identical histories under the two assignments, through total length $j$, its $G_j$ is at least as large. Work backwards from $G_0$. At each step compare child values by induction, then use coordinate monotonicity within one assignment to compare the success weights.

**One-sided bound.** Let $\phi$ denote the latent success probability of $B$. Then
$$
 F_j(A,B)\le \mathbb E(\phi-x)_+,\qquad J_j(A,B)\le x.   \tag{3}
$$
Indeed $F_{j+1}\le P_B F_j$, and conditional Jensen applies to the posterior mean. Interchange the arms for the second bound.

**Free information.** We have
$$
             G_j(A,B)\le x-y+jx x^+.                       \tag{4}
$$
An extra free observation of $B$ before the $j$ trials can be ignored, so $P_B V_j\ge V_j$. Also $V_j(A^-,B)\le V_j(A,B)$. Hence
$$
      G_j(A,B)\le x-y+x\big(V_j(A^+,B)-j y\big).
$$
Each trial on average pays at most the sum of the initial means, since both posterior means are martingales under adaptive sampling. This proves (4). If throughout the $j$ trials from $(A^+,B)$ both means stay at least $l$ on every history, the sum of the means minus $l$ still bounds the larger. Thus (4) improves to
$$
             G_j(A,B)\le x-y+jx(x^+-l).                    \tag{5}
$$

**A block test.** Let $Y_k$ be the posterior mean after $k$ observations exclusively of $B$. For any $0\le k\le h$ and $l\ge x+hx x^+$,
$$
 F_h(A,B)\ge \mathbb E(Y_k-l)_+ -x-kx x^+.                 \tag{6}
$$
Use induction on $h$, simultaneously for every $k$ and admissible $l$. For $k=0$, (4) suffices. Otherwise assume the right hand side is positive. When $k<h$, apply (6) at $(A^-,B)$ with the same $k,l$ and index $h-1$. The subtracted terms can only decrease, so $F_{h-1}(A^-,B)>0$. When $k=h$, positivity implies $y>x+hx x^+$ since $\mathbb E Y_k=y$. This time (4) also gives $F_{h-1}(A^-,B)>0$. Thus in either case the failure branch contributes zero to $P_A J_{h-1}$. By (2) and (3),
$$
             F_h(A,B)\ge P_B F_{h-1}-x x^+ .
$$
Apply the induction hypothesis under $P_B$ at $k-1$ to finish. It is essential in the first use of induction to keep $k$ fixed.

## 3. A weighted tail estimate

For $i=0,1,2$ and $L\in(0,1)$ write
$$
             D_i(B,L)=\mathbb E\big[\phi^i(\phi-L)_+\big].
$$
These quantities average to themselves under observations of $B$ and satisfy $yD_i(B^+,L)=D_{i+1}(B,L)$ for $i=0,1$. They decrease on a failure, since reweighting a distribution by $1-\phi$ lowers the expectation of an increasing function.

**Lemma 1.** For any $A,B$,
$$
 J_{j+1}(A,B)\ge J_j(A^-,B)-D_1(B,x).                     \tag{7}
$$
Moreover when $y\le L$,
$$
 J_j(A,B)\ge x-L-jD_1(B,L).                              \tag{8}
$$

For (7) we may suppose $J_j(A^-,B)>0$. Then $F_j(A,B^-)=0$ by monotonicity. Both $A$ children have $J_j$ at least $J_j(A^-,B)$, and the only possible cost is $yF_j(A,B^+)\le D_1(B,x)$ by (3).

For (8), the base case is immediate. If the desired bound at $j+1$ is positive, then $x>L$, and (8) at $j$ applied to $(A,B^-)$ gives $J_j(A,B^-)>0$. Apply (8) also at each of the two $A$ children and average. Equation (2) now gives (8) at $j+1$ since the success cost is bounded by $D_1(B,x)\le D_1(B,L)$.

Fix $n\ge1$ and $0<p\le1/(16n)$. In Sections 3 and 4 consider the following domain for an integer $1\le r\le n$.
$$
 \begin{split}
  &x\le p,\qquad u+r\le 15n/14,\\
  &c\ge 1,\qquad c\ge pv+1-p(n-r).
 \end{split}                                                \tag{9}
$$
The conditions are preserved with index $r-1$ by an $A$ failure or either $B$ observation. They also survive an increase of $y$ at fixed $v$.

**Lemma 2 (tail at indifference).** Suppose (9) holds and
$$
 G_{r-1}(A^-,B)=0 .
$$
Let $w=u+1$, $L=1/(2w)$ and abbreviate $D_i=D_i(B,L)$. Then
$$
      y\le L,\qquad rwD_1<1/4,\qquad
      rw^2D_2<1/8,\qquad w^2D_1<1/100.                   \tag{10}
$$

Write $h=r-1$ and $z=\operatorname{mean}(A^{-+})=(a+1)/(u+2)$. Starting at $(A^{-+},B)$ the posterior means after any at most $h$ observations are both at least $x$. For the first arm use $1\ge x(h+2)$, for the second use (9). By (5) at the tie,
$$
  y\le x^-+hx^-(z-x)\le x+\frac{hx}{u+2}.
                                                               \tag{11}
$$
Thus $yw\le p(u+r)\le 15/224<1/14$, and $V=v/w>14$ because $c\ge1$. In fact $V\ge15$, since
$$
  \frac {15}{16v}\le y-p\le \frac{hx}{u+2}\le\frac1{16(u+2)} .
$$

Write $f$ for the beta density of $B$. For $\theta\in[L,1)$,
$$
  \frac{2 f(\theta)}{f(\theta/2)}
   =2^c \left(\frac{1-\theta}{1-\theta/2}\right)^{d-1}
   \le \exp\big(c\log 2-(d-1)\theta/2\big)
   \le \exp(-8v\theta/25).
$$
Indeed $c\le v\theta/7$, $d-1\ge v(1-1/14-1/15)$, and $\log 2<7/10$. For $i=1,2$, the function $\theta^i\exp(-8v\theta/25)$ is decreasing above $L$ because $8vL/25\ge 12/5$. Hence with $U=\mathbb E(\phi-L/2)_+$, substitution of $\theta/2$ gives
$$
              D_i\le 2L^i e^{-4V/25} U .                   \tag{12}
$$
We show $r e^{-4V/25} U<1/4$. If $h<v$, use $U\le y$ to bound this by $(V+1)e^{-4V/25}/14$. If $h\ge v$, let $k=\lceil v\rceil$. In (6) use $A^-$ and $l=L/4=1/(8w)$. This is admissible since
$$
 w(x^-+h x^-z)\le p\big(u+h(1+pu)\big)
      \le (15/224)(1+15/224)<1/8 .
$$
At the tie $F_h(A^-,B)=0$. Conditional on $\phi$ the mean of $Y_k$ is $(c+k\phi)/(v+k)\ge\phi/2$. Thus (6) and Jensen give
$$
 U\le2\mathbb E(Y_k-L/4)_+
   \le 2x^-(1+kz)
   \le 2p\big(1+(V+1)(1+1/14)\big)\le (5/2)pV.
$$
Therefore $r e^{-4V/25} U\le (5/32) V e^{-4V/25}$. Both upper bounds are decreasing for $V\ge15$ and are below $1/4$ there, using $e^{-12/5}<1/10$. Equations (12) and $U\le y$ prove all of (10), including $w^2D_1\le e^{-4V/25}wy<1/100$.

## 4. A comparison across a failure

**Lemma 3.** Throughout (9),
$$
 G_{r-1}(A^-,B)\ge0\ \Longrightarrow\ G_r(A,B)>0,       \tag{13}
$$
$$
 F_r(A,B)\le F_{r-1}(A^-,B)+r x D_1(B,x^+).             \tag{14}
$$

Prove these simultaneously by induction. At $r=1$, the antecedent of (13) is impossible since $y>x$. Both posterior means of $B$ are above $x$ by (9). Hence (2) gives $G_1(A,B)\ge x-y\ge x^- -y$, proving (14).

For $r\ge2$ first prove (13). It suffices to work at the tie $G_{r-1}(A^-,B)=0$. If positive, raise $y$ at fixed $v$ until reaching such a tie. Continuity suffices, since the gap is negative as $y$ tends to one. For the latter observation, the second arm can be played throughout for an expected $r y$, whereas playing $A^-$ first gives at most $x^-+r-1$. Monotonicity transfers strict positivity back to the original $y$.

At this tie, (13) at the preceding index applied to $(A^-,B)$ forces $G_{r-2}(A^{--},B)<0$. Also $F_{r-1}(A,B^-)=0$ by monotonicity. Equation (2) at the tie gives
$$
              y F_{r-2}(A^-,B^+)\le x^- J_{r-2}(A^{-+},B).
$$
Use this inequality and (14) at $(A,B^+)$ to obtain, with $W=J_{r-1}(A^+,B)$,
$$
\begin{split}
 G_r(A,B)
 &\ge xW-y F_{r-1}(A,B^+)\\
 &\ge xW-x^- J_{r-2}(A^{-+},B)-(r-1)xD_2(B,x^+)\\
 &\ge (x-x^-)W-x^- D_1(B,x^+)-(r-1)xD_2(B,x^+) .
\end{split}
$$
The last step uses (7) at $A^+$. By (8) and Lemma 2,
$$
 W\ge x^+-L-(r-1)D_1(B,L)>1/(4w).
$$
Since $x-x^-=x/w$ and $x^+\ge 1/w>L$, the lower bound for $G_r$ is strictly greater than
$$
           \frac{x}{w^2}\big(1/4-1/100-1/8\big)>0 .
$$

For (14) only $G_r(A,B)<0$ needs consideration. Then $G_{r-1}(A^-,B)<0$ by (13) just proved, and $G_{r-2}(A^{--},B)<0$ by (13) at the preceding index. Apply (2) and the preceding (14) under $P_B$. This gives
$$
\begin{split}
 F_r(A,B)
 &\le P_B F_{r-2}(A^-,B)+(r-1)x D_1(B,x^+)-xJ_{r-1}(A^+,B)\\
 &= F_{r-1}(A^-,B)+x^-J_{r-2}(A^{-+},B)
         +(r-1)x D_1(B,x^+)-xJ_{r-1}(A^+,B).
\end{split}
$$
Use (7) again and $x^-\le x$ to conclude. In particular (14) has been invoked at the smaller index only when deriving (13). There is no circularity.

## 5. The remaining masses

We need the weak implication $G_r(A,B)<0\Rightarrow J_{r-1}(A^-,B)=0$ without the upper bound on $u+r$. Keep all the other hypotheses of (9). If $u+r>15n/14$ then $u>n/14$. If $G_{r-1}(A^-,B)\ge0$, (11) and its proof still apply and give $v\ge15(u+2)$. In particular $v\ge u+r$.

For completeness, when $v\ge u+r-1$ the raw comparison
$$
                     G_r(A,B)\ge G_{r-1}(A^-,B)              \tag{15}
$$
holds without mean restrictions. For $r=1$ let $Y_1$ be as in Section 2. If $x\le y$, (2) gives $G_1\ge x-y-\mathbb E(x-Y_1)_+$. The error is at most $x/(v+1)$ since $y^-=vy/(v+1)$. If $x\ge y$, then $G_1\ge x-y-y(y^+-x)_+$ and the error again is at most $x/(v+1)$. Either suffices because $x-x^-=x/(u+1)$. Induct for $r\ge2$ by (2). Under a first-arm observation use the comparison for both children and reduce the weight on the larger positive part from $x$ to $x^-$. Under a second-arm observation just use the comparison on both children. The mass condition holds in every invocation. This proves (15), yielding the required weak implication.

## 6. From a single failure to the original conjecture in range (1)

Write $X_s=(ps,(1-p)s)$. Fix the second mass $t>0$. For any $j\ge1$ and any posterior $B$ obtained from $X_t$ after $j$ trials containing at least one success, we claim that
$$
        u\ \longmapsto\ F_r(X_u,B)\quad
        \text{is nondecreasing on }(0,t],\qquad j+r\le n.     \tag{16}
$$
We have $c\ge pt+1$, $v=t+j$, verifying the last two inequalities of (9). Throughout this step $p$ is fixed.

Induct on $r$. At zero the claim is immediate. For positive $r$ the function in (16) is continuous. Wherever it is positive, the weak implication from Sections 4 and 5 gives $J_{r-1}(X_u^-,B)=0$. At all such points its value is therefore
$$
          P_B F_{r-1}(X_u,B) - pJ_{r-1}(X_u^+,B).
$$
The first term is nondecreasing by induction. For the second, after a total of $i\le n$ observations of the first arm including the indicated success, with $k\ge1$ successes, the mean is
$$
                       p+\frac{k-ip}{u+i}.
$$
It is nonincreasing in $u$ since $np<1$. The matched-history comparison in Section 2 shows that $J_{r-1}(X_u^+,B)$ is nonincreasing. Thus the displayed expression is nondecreasing. By continuity a positive value cannot later fall to zero, which proves (16).

Finally induct on the total horizon to prove the theorem, the single-trial case being immediate. By coordinate monotonicity at fixed masses we may lower the first mean to the second mean $p=y$. The inductive theorem applied after a failure on $X_t$ gives $F_{n-1}(X_s,X_t^-)=0$ for $s\le t$, since the second mean has decreased and its mass has increased. Formula (2) therefore gives
$$
\begin{split}
  G_n(X_s,X_t)
   &\ge p\big(J_{n-1}(X_s^+,X_t)-F_{n-1}(X_s,X_t^+)\big)\\
   &\ge p\big(J_{n-1}(X_t^+,X_t)-F_{n-1}(X_t,X_t^+)\big)=0 .
\end{split}
$$
In the second inequality use the matched-history comparison and (16) at $j=1$. The final equality is antisymmetry. This proves (1).

The restriction to rare successes enters in controlling the rival tail at a tie and in the common-history comparison after one success. The proof gives no corresponding claim at arbitrary prior means.

## Appendix. A stronger monotonicity fails

There is a tempting alternative to the shortfall comparison. Let $C_H(B,A)$ denote expected successes if we play $B$ through its first failure, then optimize, within $H$ total pulls. This type of commitment appears in [Peng's run comparison](https://github.com/lefttosolve2/open-math-agents/pull/400524). Consider its loss $V_H(A,B)-C_H(B,A)$ at fixed means as the mass of $B$ increases. One might hope that forcing a less variable arm for a whole run becomes monotonically more costly.

This fails at $H=18$. Use $x=453/10000$, $u=1/1000$, $y=16/35$. At $v=48$ and $v=49$ the two losses, multiplied by $10^{12}$ and rounded down, are respectively
$$
                      5533145016,\qquad 5533142931.
$$
The exact computation in verify.py uses $C_0=0$ and
$$
 C_H(B,A)=y(1+C_{H-1}(B^+,A))+(1-y)V_{H-1}(A,B^-).
$$
These means and masses are outside the joint ordering in Berry's conjecture. The calculation rules out only the unrestricted monotonicity of this auxiliary loss.
