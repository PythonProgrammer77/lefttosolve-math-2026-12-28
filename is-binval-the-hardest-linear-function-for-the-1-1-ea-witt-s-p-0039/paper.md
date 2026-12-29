# A linear time window for Witt's BinVal conjecture

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial result for [Witt's stochastic comparison](https://arxiv.org/abs/1108.4386). The conjecture for arbitrary horizons remains open here.*

## 1. Result

Write the state of the $(1+1)$ evolutionary algorithm as the set of correct bits in $\{0,\ldots,n-1\}$. Start uniformly. Each step flips each bit independently with probability $p$, then accepts if the sum of the weights of the correct bits has not decreased. All weights are positive, and we order the indices so $w_0\le\cdots\le w_{n-1}$. BinVal has weights $2^i$. The optimum is absorbing, and $T_w$ denotes its first hitting time, starting at time zero.

**Theorem 1.** If $0<p\le 1/n$, then
$$
 \Pr(T_w>t)\le\Pr(T_{\rm BinVal}>t)
 \qquad\text{for every integer }0\le t\le 1+\frac1{16p}.
$$
In particular at the standard rate $1/n$ the comparison holds through $\lfloor n/16\rfloor+1$. Within this window, if $t\ge2$ the comparison is strict unless every bit outweighs all its predecessors together, after disregarding exchanges that only permute bits of identical weight. More precisely, strictness holds exactly when $w_h\le\sum_{j<h} w_j$ for at least one $h\ge2$.

Witt asked for the comparison for **all** $t$. See also [Kaufmann, Larcher, Lengler and Sieberling](https://arxiv.org/abs/2311.07438). This paper builds on research notes on the [LeftToSolve discussion](https://lefttosolve.com/p/is-binval-the-hardest-linear-function-for-the-1-1-ea-witt-s-p-0039), especially vavo's grouping argument and horizon of order $\sqrt{n\log n}$ (3123706, 3123782), the competing prefix method of bobjones523 (3207085) and IvanTrendafilov's handling of ties and additional losses (3215201).

The main estimate below concerns the probability of success after $r$ BinVal steps. At each state, making one bit wrong multiplies the success probability by a factor between $rp/4$ and $7rp/6$ throughout our window. The estimate compares neighboring states directly, so there is no accumulated approximation error exponential in $r^2/n$.

## 2. Uniform ratios at a bit

Write $q=1-p$. Let $U_r(X)$ be the probability of reaching the optimum within $r$ BinVal steps from $X$. For a bit $i$ let $U_r^1,U_r^0$ be the two slices with this bit correct and wrong respectively, as functions of all other bits.

**Lemma 2.** For every integer $0\le r\le 1/(16p)$ and every bit,
$$
 \frac{rp}{4} U_r^1 \le U_r^0 \le \frac{7rp}{6}U_r^1.
 \tag{1}
$$

*Proof.* At $r=0$ this holds even when both sides vanish. Suppose it holds at $r$ and that $(r+1)p\le1/16$. Write
$$
 m=rp/4,\quad M=7rp/6,\quad g=U_r^1.
$$
In particular $m\le1/64$, $M\le7/96$, $p\le1/16$ and $q\ge15/16$. Classify the first mutation by its highest flipped bit $h$. When $h$ is correct the proposal is rejected. When wrong it is corrected, all higher bits stay fixed and the lower bits receive independent noise of rate $p$.

**Higher wrong bit.** For each $h>i$ initially wrong, the two contributions to the updated slices have ratio bounded below and above by
$$
 \phi(m),\ \phi(M),\qquad \phi(z)=\frac{p+qz}{q+pz}.
$$
Indeed, bit $i$ receives independent noise and we can first average over all the other noises. This ratio statement and all that follow mean cross-multiplied inequalities, valid also for zero contributions. Since $\phi(z)-z=p(1-z^2)/(q+p z)$, we have
$\phi(m)\ge m+p/4$ and $\phi(M)\le M+7p/6$.

**Remaining cases.** Let $N$ be independent noise of rate $p$ on the $i$ lower bits, and $B$ the BinVal step on those bits at the same rate, including its rejection rule. The probability of highest flip $i$ is $a=p q^{n-1-i}$. Write $c$ for the probability of a higher correct highest flip. The contributions to the updated correct and wrong slices are respectively
$$
 D=(c+a)g+q^{n-i} B g,\qquad
 E=c U_r^0+q^{n-i} B U_r^0+aN g .
$$
Consequently
$$
 m(D-a g)+a N g\le E\le M(D-a g)+aN g. \tag{2}
$$

For the lower bound, $Bg\le g+Ng$ and $c+a+q^{n-i}\le1$, so $D\le g+q^{n-i} N g$. Also $Ng\ge q^i g$ by no flips. These imply
$$
 a(Ng-mg)\ge p\frac{q^{n-1}-m q^{n-1-i}}{1+q^n}D
 \ge p\frac{q^{n-1}-m}{1+q^{n-1}}D\ge \frac p4 D.
$$
Indeed $q^{n-1}\ge e^{-1}$ by $p\le1/n$ (also true at $n=1$ here) and $(e^{-1}-1/64)/(1+e^{-1})>1/4$.

For the upper bound, fix the coordinates other than $i$. Separate the lower bits into the correct set $C$ and wrong set $W$. Every proposal correcting a subset $A$ of $W$ and losing nothing is accepted. Thus, with $\rho=p/q$ and writing $g(A)$ for the value after just these corrections,
$$
 Bg\ge q^i\sum_{A\subseteq W}\rho^{|A|}g(A).
$$
For the noisy update, additionally losing a set $L\subseteq C$ gives at most $M^{|L|}g(A)$ by (1) at time $r$ successively on those bits. Hence
$$
 Ng\le (1+\rho M)^{|C|} Bg\le (1+\rho M)^i Bg.
$$
This gives
$$
 aNg\le\frac{p}{q}(1+\rho M)^i D
 \le p\frac{16}{15}\exp(7/90)D < \frac{7p}{6}D,
$$
where $ip\le1$ and $M/q\le7/90$. Combining with (2) and adding the higher wrong contributions proves both inequalities for $r+1$. $\square$

## 3. Ties and the law of the competing process

The histogram of a string counts the correct bits in each equal-weight class. Modify the competitor only when the offspring has exactly the parent's histogram, then choose the BinVal winner. The histogram transition probabilities are unaffected. Indeed mutation is invariant under permutations within each class, and both possible outputs have the same histogram in the modified comparisons. By induction this preserves the success probability at every time. Denote the modified kernel by $K$ and the BinVal kernel by $K_*$.

**Lemma 3.** The mass function after any number of $K$ steps from uniform for $p\le1/2$ is increasing under inclusion of correct sets.

*Proof.* Let $\mu$ be increasing. For target $z$ and a possible other string $y$ the contribution to the next mass at $z$, apart from the symmetric mutation probability, equals
$$
 0,\qquad \mu(y),\qquad \mu(z)+\mu(y)
$$
respectively when $z$ loses, ties with both directions accepting, or wins. Use the middle case for $z=y$. This expression is nondecreasing in the comparison outcome.

Compare targets $z^1,z^0$ and pair the other strings $y^1,y^0$, superscripts giving a particular bit. For $z^1$ against $y^1$ and $z^0$ against $y^0$ the outcomes are identical, since only differences of bits matter. The comparison $z^1$ against $y^0$ is at least as favorable to the target, and $z^0$ against $y^1$ at most as favorable, by strict positivity of this bit's weight. Replacing both cross outcomes by the common direct outcome therefore gives a lower bound on the difference of next masses.

Ignoring the common mutation factor on the other bits, the direct terms have multiplier $q$ and the cross terms $p$. After the replacement the difference is zero for a loss, $(q-p)(\mu(y^1)-\mu(y^0))$ for a tie, and
$$
 \mu(z^1)-\mu(z^0)+(q-p)(\mu(y^1)-\mu(y^0))
$$
for a win. All are nonnegative when $p\le1/2$. In the application of this lemma $p\le1/16$. The uniform initial mass is constant. $\square$

## 4. Summing a single change of selection rule

Let $\mu$ be the law of any modified competitor prefix. We show that
$$
 \mu(K-K_*)U_r\ge0 \quad(0\le rp\le1/16,\ p\le1/16).
 \tag{3}
$$
For $r=0$ there is equality since both rules always select the optimum if proposed. For $r\ge1$ pair opposite proposals. Call the BinVal winner $X$ and write the other string as $Y\setminus L$, where
$$
 Y=(X\setminus\{h\})\cup G .
$$
Here $h\in X$ is the highest changed bit, $G$ consists of gains below $h$ outside $X$, and $L$ consists of further losses below $h$ in $X$. Write $w(Z)=\sum_{i\in Z} w_i$. For any disagreement necessarily $|G|\ge2$. Indeed one gain cannot outweigh $h$ and can match it only with identical weight and no further loss, in which case the histogram rule agrees with BinVal.

Group by $X,h,G$. Apart from a common positive factor the contribution of the group is
$$
 \sum_L \rho^{|L|} b_L \big(U_r(Y\setminus L)-U_r(X)\big),\quad \rho=p/q,
$$
where
$$
 b_L=\mu(X){\bf1}_{\{w(Y\setminus L)\ge w(X)\}}
     +\mu(Y\setminus L){\bf1}_{\{w(Y\setminus L)>w(X)\}} .
$$
Set $b_L=0$ if the two histograms are identical. When any term has positive coefficient, the empty loss has different histograms (its cardinalities differ), and $b_L\le b_\varnothing$ by Lemma 3 and the positivity of all weights. Thus the empty loss takes at least the fraction $(1+\rho)^{-n}=q^n$ of the total weight.

Put $Z=X\cup G$, $m=rp/4$, $M=7rp/6$. By Lemma 2,
$$
 U_r(X)\le M^{|G|}U_r(Z)\le M^2 U_r(Z),
 \qquad U_r(Y)\ge m U_r(Z).
$$
The other payoffs are nonnegative. The empty loss alone suffices since
$$
 \frac{M^2}{m}=\frac{49}{9}rp\le\frac{49}{144}
 <(15/16)^{16}\le q^n.
$$
For the last inequality use $np\le1$ and that $(1-p)^{1/p}$ decreases with $p$. This proves (3), strictly if there is any disagreement of positive probability since $U_r(Z)>0$ when $r\ge1$.

Finally, with $\nu$ the uniform starting law and $u$ the indicator of the optimum,
$$
 \nu(K^t-K_*^t)u=\sum_{s=0}^{t-1}\nu K^s(K-K_*)U_{t-1-s}.
$$
For $t\ge2$ in the asserted window, $p\le1/16$ and every term satisfies (3). When $w_h\le\sum_{j<h} w_j$ for some $h\ge2$, take $X=\{h\}$ and $G$ all its predecessors. This gives a disagreement at the uniform prefix, so the comparison is strict. Conversely any disagreement requires such an $h$. The trivial cases $t=0,1$ also give equality, completing Theorem 1.

The comparison leaves an extensive range of times open. In particular the factor $M^2/m$ increases with $rp$, so retaining only the empty additional loss cannot justify the same argument at the usual optimization time scale $n\log n$.
