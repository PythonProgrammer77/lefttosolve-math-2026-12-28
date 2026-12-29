# The mean support of a Gaussian matrix game

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed solution of the Gaussian variant explicitly asked for by [Will Sawin, MO 400861](https://mathoverflow.net/questions/400861). The question for uniform entries remains open here. This manuscript awaits independent review.*

## 1. Statement

Let $S_n$ be the expected number of positive coordinates of the optimal row strategy in a zero-sum $n$ by $n$ game with independent standard Gaussian entries. The row player maximizes the worst-case expected payoff. Optimal strategies are almost surely unique.

**Theorem.** For every $n\ge2$,
$$
 S_n>n/2.
$$
The quantity on the right is exactly the expected support size for a skew-symmetric game with independent standard Gaussian entries above the diagonal. Moreover
$$
 S_n=\frac n2+\frac{5-\pi}{8}+o(1).
 \tag{1}
$$

The additive correction matters. Neither the first-order asymptotic of Jonasson nor the fluctuation scale $\sqrt{n}$ in Zhou implies the sign. We use a loss identity of DoyeonKim3604, calculate the full Gaussian core measure, and control a weighted difference of two spherical norms. A short interval computation is used in the all-size assertion. The asymptotic formula has a purely analytic proof.

For the skew-symmetric expectation, recall Brandl's argument. The value is zero by skew symmetry and minimax. A candidate optimal strategy on a set $I$ must be in the kernel of the corresponding principal submatrix, by nonpositivity of all coordinates of the matrix times the strategy and zero self-payoff. Almost surely every even principal submatrix is nonsingular and every odd one has nullity one with all kernel coordinates nonzero. This follows from polynomial nondegeneracy on the even sets, witnessed by disjoint skew pairs. The tests outside any odd set are nonzero almost surely by independence. Under conjugation by independent random diagonal signs the matrix law is unchanged. For odd $I$, exactly two of the $2^n$ sign patterns make its kernel vector orientable positively with every outside test negative. Indeed the internal signs are forced up to global reversal, then the outside signs are forced. The support events are disjoint since any two optima have an optimal midpoint and each has strict tests off its support. Thus each odd set occurs with probability $2^{1-n}$ and each coordinate occurs half the time for $n\ge2$.

## 2. The loss identity

We include the argument of [DoyeonKim3604, desk note 3175531](https://lefttosolve.com/p/mo-400861) to specify the normalization. It applies also to iid symmetric atomless entries. Let $S(a,b)$ be the mean support in a rectangular game. Both supports have the same size almost surely. Indeed, if one side has more active actions than the other, equalizing payoffs on the larger side requires a rectangular submatrix augmented by a column of ones to have deficient column rank, or the transposed condition. Almost surely none does, by conditioning on individual entries in nonzero polynomial tests. The same argument excludes extra ties. On equal supports the linear equations with normalization have unique solutions generically, as seen by testing an identity matrix. Convexity of each optimal set then gives uniqueness.

Use the unnormalized law $\nu_k$ of a $k$ by $k$ game restricted to both strategies having full support. Write $\alpha,\beta$ for the row and column strategies, $v$ for the value, and set
$$
 q=\Pr(A^\top\beta\le v),\qquad r=\Pr(\alpha^\top B\ge v),
 \qquad u=q+r-1
$$
for fresh payoff vectors, with game fixed. In an $a$ by $b$ game the law on size $k$ and its active submatrix is
$$
 \binom ak\binom bk q^{a-k}r^{b-k}\,d\nu_k.
 \tag{2}
$$
This is Zhou's (2.1), since unused row and column tests are independent given the core. Define
$$
 V(a,b)=\frac12\sum_{k=1}^{\min(a,b)}
 \binom ak\binom bk\int u^2\int_0^1
 (q-\theta u)^{a-k}(r-\theta u)^{b-k}\,d\theta\,d\nu_k.
$$
Then
$$
 \frac{S(a+1,b+1)}{(a+1)(b+1)}
 =\frac{1}{a+b+1}-V(a,b).
 \tag{3}
$$

Indeed, denoting the left side by $F(a,b)$, exchangeability gives
$$
 aF(a-1,b)+bF(a,b-1)=1-\mathbb E_{a,b} u
$$
for $a,b>0$. Adding a new row, it is active precisely when it fails the old pass test, almost surely. Passing leaves the old pair optimal. If it fails yet is unused, restricting the new equilibrium to the old game gives the original pair by uniqueness, a contradiction. The column test works the same way. Transposing a fully mixed square core exchanges the two strategies while preserving its value since they equalize every action. Hence $(q,r,u)$ is equidistributed under $\nu_k$ with $(1-r,1-q,-u)$. In (2) average the two expressions for the integral of $u$. The fundamental theorem of calculus on the segment between the two endpoints and $(a-k)\binom ak=a\binom{a-1}k$ give
$$
 \mathbb E_{a,b}u=a V(a-1,b)+b V(a,b-1).
$$
This recurrence for $F+V$, together with $(F+V)(0,b)=1/(b+1)$, proves (3) by induction on the first index.

Write $m=n-1$ and $B_m=2(m+1)(2m+1)V(m,m)$. Thus
$$
 S_n-\frac n2=\frac{n}{2(2n-1)}(1-B_m).
 \tag{4}
$$
The $k=1$ term vanishes. We must show $B_m<1$.

## 3. Computing the Gaussian core law

Now work with independent Gaussian entries. Parametrize by the positive Euclidean unit vectors $p,z$ in the directions of $\alpha,\beta$. Use
$$
 X=\|p\|_1,\quad Y=\|z\|_1,\quad x=X/\sqrt{k},\quad y=Y/\sqrt{k},
 \quad D=Y-X,\quad A=x^2+y^2-x^2 y^2,\quad t=kv .
$$
In what follows $\mathbb E$ without subscripts integrates against two **independent uniform positive spherical directions**. This is a reference measure, before imposing the game density.

**Density lemma.** For $k\ge2$, relative to that reference and $dt$, the pushforward of $\nu_k$ has density
$$
 4^{-k}c_k xy\,e^{-A t^2/2}
 \left(1+\frac{(1-A)t^2}{k-1}\right),
 \qquad c_k=2\sqrt2\,\frac{\Gamma((k+1)/2)}{\Gamma(k/2)}.
 \tag{5}
$$
In particular $c_k\le 2\sqrt{k}$ by Jensen's inequality for the length of a standard Gaussian.

**Proof.** Use orthonormal frames beginning with $p,z$ in the output and input spaces. Write $\ell_p,\ell_z$ for the tangent coordinates of the respective all-ones vectors. The equalities $Mz=vY\mathbf 1$ and $M^\top p=vX\mathbf 1$ give the block matrix
$$
 \begin{pmatrix} vXY & vX\ell_z^\top \\ vY\ell_p & C \end{pmatrix}.
$$
Conversely these constraints give an equilibrium with positive strategies. The absolute Jacobian for the two surface elements, $dv$ and Lebesgue measure on $C$, is
$$
 XY\det(C-v\ell_p\ell_z^\top)^2.
$$
Indeed $p^\top dM z=XY\,dv$ by differentiating the constraints. After removing the $dv$ term, the tangent coordinates of $dM z$ equal $-(C-v\ell_p\ell_z^\top)dz$, using tangent coordinates for $dz$. The other off-diagonal differential gives the transposed map on $dp$. The final block has identity derivative in $C$. This calculation uses the fixed frames at the point to measure $dM$. Local smooth frames suffice, with the singular set negligible by the determinant test. Off that set the equalizing strategies are unique since the kernel of $M-v\mathbf1\mathbf1^\top$ is one-dimensional on both sides. Thus ordinary change of variables counts each game once.

The three fixed blocks have total squared norm $At^2$. On integrating against the Gaussian in $C$, the squared determinant has mean
$$
 (k-1)!\left(1+\frac{v^2(k-X^2)(k-Y^2)}{k-1}\right).
$$
Rotate the shift into a single entry and expand there. The cross term has zero expectation, and the mean squared determinant in dimension $d$ is $d!$ by the permutation formula. Multiplying by $(2\pi)^{-k+1/2}$, the two orthant areas $(2^{1-k}\pi^{k/2}/\Gamma(k/2))^2$ and $XY/k$ gives (5) by duplication. $\square$

## 4. Bounding the loss by a spherical average

Let $s=\min(x,y)$, $j=m-k$, and put
$$
 \begin{split}
 A_s&=s^2(2-s^2),\qquad J_j(L)=\frac{1+L+\cdots+L^j}{j+1},\\
 L(s)&=\begin{cases}2(1-s)&0\le s\le1/3,\\
 (1+s)^2/(4s)&1/3\le s\le1,\end{cases}\\
 H_k(s)&=\frac{\max\{1,1/[s(2-s^2)^{3/2}]\}}{(1+2s^2/k)^{3/2}}
 \left(1+\frac{3(1-A_s)}{(k-1)(A_s+2s^2/k)}\right).
 \end{split}
$$
Both $H_k,L$ are nonincreasing on their respective domains in $(0,1]$. For the maximum in $H_k$, the denominator $s(2-s^2)^{3/2}$ first increases and then decreases to 1.

For $\lambda=\min\{L(s),1+D^2/(4kxy)\}$ and $a=\sqrt{2/\pi}$ we have
$$
 B_m\le(m+1)(2m+1)\sum_{k=2}^m
 \binom mk^2 4^{-m}\frac{a}{k^{3/2}}
 \mathbb E[D^2 H_k(s)J_j(\lambda)] .
 \tag{6}
$$
This bound holds separately on any measurable subset of the two directions.

To prove it, $q=\Phi(vY),\,r=\Phi(-vX)$ for the standard normal CDF $\Phi$. The mean value theorem gives
$$
 u^2\le \frac{D^2t^2}{2\pi k^2}e^{-s^2 t^2/k}.
 \tag{7}
$$
The product $4(q-\theta u)(r-\theta u)$ is convex in $\theta$. At the endpoints it takes values $(1+f)(1-g),(1-f)(1+g)$ in some order, where $f\ge g\ge0$ are the values of $2\Phi-1$ on the larger and smaller of $|v|X,|v|Y$. The smaller product is at most one. Concavity gives $g\ge f\,s/\max(x,y)$. The maximum of $(1+f)(1-cf)$ for $0\le f\le1$ is $L(c)$, also bounded by $(1+c)^2/(4c)$. Taking $c=s/\max(x,y)$ proves the larger endpoint is at most $\lambda$. Integrating the $j$th power of the linear chord bound gives $J_j(\lambda)$.

Put $T=A+2s^2/k$. By (5), (7) and Gaussian integration the remaining geometric factor is bounded by
$$
 \frac{xy}{T^{3/2}}\left(1+\frac{3(1-A)}{(k-1)T}\right)\le H_k(s).
$$
Indeed $A_s\le A\le1$ and $A\ge xy(2-xy)$. For $s^2\le P=xy\le1$, the maximum of $1/(\sqrt{P}(2-P)^{3/2})$ occurs at an endpoint. This proves (6).

## 5. A bound near the center

For $b=2/3$ we claim that whenever $k\ge40$ and $k\ge 9m/25$,
$$
 \mathbb E[D^2 H_k(s)J_j(\lambda)\,\mathbf1_{s\ge b}]<0.175.
 \tag{8}
$$

Here are the needed estimates on the difference $D$. Let $G$ be a scalar standard normal, and let $W=|G|-a(G^2+1)/2$. Write $Z=W'-W$ for the difference of independent copies. With independent standard normal vectors of length $k$, use their normalized absolute coordinates as $p,z$. Write $\eta=\mathbb E\|\mathbf G\|_2/\sqrt{k}$. The radial parts are independent of the directions. Conditional on the directions, the sum of $k$ corresponding independent $Z_i$ has mean $\eta\sqrt{k}\,D$. Thus for any convex function $\psi$ for which the right side exists,
$$
 \mathbb E\psi(D)\le
 \mathbb E\psi\left(\frac{1}{\eta\sqrt{k}}\sum_{i=1}^k Z_i\right).
 \tag{9}
$$
The chi density gives $\mathbb E\|\mathbf G\|_2=(k-1)\mathbb E[1/\|\mathbf G\|_2]$, so $\eta^2\ge (k-1)/k$.

Write $v_i=\mathbb E Z^i$. Expanding the even moments using symmetry gives for $h=39/40$ and $k\ge40$
$$
 \begin{split}
 \mathbb E D^2&\le v_2/h<0.094,\\
 \mathbb E D^4&\le (v_4/40+3v_2^2)/h^2<0.029,\\
 \mathbb E D^6&\le (v_6/1600+15v_4v_2/40+15v_2^3)/h^3<0.017 .
 \end{split}
 \tag{10}
$$
For all $k\ge2$ we also have $\mathbb E D^2\le 2v_2<1$. All decimal constants denote rationals. The indicated moment evaluations use $\mathbb E|G|^i=(i-1)\mathbb E|G|^{i-2}$ for $i\ge2$.

Completing the square gives
$$
 M(t)=\mathbb E e^{tW}=
 \frac{\exp(t^2/(2(1+at))-at/2)}{\sqrt{1+at}}
 \left(1+\operatorname{erf}\frac{t}{\sqrt{2(1+at)}}\right).
$$
At $t_0=1.2$ we have $M(t_0)M(-t_0)<1+0.052t_0^2$. Since the even series of $\mathbb E\cosh(tZ)$ has nonnegative coefficients,
$$
 \mathbb E e^{tZ}\le e^{0.052t^2}\qquad(|t|\le1.2).
$$
For $0\le r\le\sqrt k/3$, use (9) with the exponential of parameter $\eta\sqrt k\,t$, $t=3.6r/\sqrt k$. The two one-sided bounds give
$$
 \Pr(|D|\ge r)\le 2e^{-2.8r^2},
$$
since $3.6\sqrt h-0.052(3.6)^2>2.8$. On $s\ge b$ we have $|D|\le\sqrt k/3$, so
$$
 \mathbb E[D^{2i}\mathbf1_{s\ge b}]\le 2i!/(2.8)^i,\qquad i\ge1.
$$

On this same event $H_k(s)\le1+3(1-A_b)/(39A_b)<1.04$. Bound $\lambda$ by $\exp(D^2/(4kb^2))$ and upper bound the resulting sum of exponentials by the integral over $[0,j+1]$. Since $(j+1)/(4kb^2)\le (16/9+1/40)/(4b^2)<c=1.02$, this gives
$$
 D^2J_j(\lambda)\le \frac{e^{cD^2}-1}{c}.
$$
After restricting to $s\ge b$, the expectation of the right side is bounded by
$$
 0.094+0.029c/2+0.017c^2/6+
 \frac{2c^3}{(2.8)^4(1-c/2.8)}<0.167,
$$
using (10) for the first three terms. Multiplication by $1.04$ proves (8).

## 6. All large sizes

Suppose $m\ge600$. On $s\ge b$, $k\ge9m/25$, apply (8) in (6) and use
$$
 \sum_k 4^{-m}\binom mk^2=4^{-m}\binom{2m}m\le(\pi m)^{-1/2}.
$$
The last inequality follows from the Wallis integral and $\cos x\le e^{-x^2/2}$ on $[0,\pi/2]$. Since $(m+1)(2m+1)\le2.01m^2$, the contribution is at most
$$
 2.01\,\frac{\sqrt2}{\pi}(9/25)^{-3/2}\,0.175<0.74.
$$

On $s\ge b$, $k<pm$ with $p=9/25$, we have $H_k(s)\le 1+3(1-A_b)/A_b<3$, $\mathbb E D^2<1$ and $J_j\le L(b)^j$. To bound the sum over $k$, insert $\tau^{2(k-pm)}\ge1$ for $\tau=p\sqrt{L(b)}/(1-p)<1$ and bound the sum of squares by the squared sum. The total here is at most
$$
 2.01m^2\cdot3\left(\frac{(\tau+\sqrt{L(b)})^2}{4\tau^{2p}}\right)^m
 <2.01m^2\cdot3(0.949)^m .
$$

Finally, for $s<b$ use
$$
 \Pr(x\le w)\le(a\sqrt e\,w)^k\qquad(w>0).
 \tag{11}
$$
Indeed the event implies $\sum|G_i|\le w(\sum G_i^2+k)/2$ by the arithmetic-geometric mean inequality. Exponentiate the difference after dividing by $w$ and take expectations. Each factor is $\mathbb E e^{1/2+G^2/2-|G|/w}=a\sqrt e\,w$.

Throughout the support $s\ge1/\sqrt{k}$ we have $H_k(s)\le7\sqrt{k}$ because $A_s\ge1/k$. Also $D^2\le k$. On the interval $i/36\le s<(i+1)/36$ use (11) for each direction, and $J_j\le L(i/36)^j$. The sum of binomial squares is bounded as before by a squared binomial sum, giving a contribution at most
$$
 2.01m^2\cdot14\left(\frac{\sqrt{a\sqrt e\,(i+1)/36}
 +\sqrt{L(i/36)}}2\right)^{2m}.
$$
For $0\le i<24$ the base inside parentheses squared is less than $0.963$. The combined contribution of the last two regions is below
$$
 2.01m^2[3(0.949)^m+24\cdot14(0.963)^m]<0.04
$$
at $m=600$ and decreases thereafter. This proves the strict comparison in this range.

## 7. Finite certificate

For $2\le m<600$ we evaluate an upper sum in (6). Define
$$
 \mu=\mathbb E X=\frac{k\Gamma(k/2)}{\sqrt{\pi}\Gamma((k+1)/2)},\quad
 \sigma^2=\operatorname{Var}X=1+\frac{2(k-1)}{\pi}-\mu^2 .
$$
These follow by factoring the Gaussian into radius and direction in the first two moments of $\sum |G_i|$.

Let $U(w)=\mathbb E[D^2\mathbf1_{s\le w}]$. Always $U(w)\le2\sigma^2$. If $y_0=w\sqrt k\le\mu$, a second upper bound is
$$
 2C_k w^k
 \left(\sigma^2+(\mu-y_0)^2+
 \frac{2(\mu-y_0)y_0}{k+1}+\frac{2y_0^2}{(k+1)(k+2)}\right),
 \qquad C_k=\left(2\sqrt{k/\pi}\right)^k
 \frac{\Gamma(1+k/2)}{k!}.
 \tag{12}
$$
To see it, $\Pr(x\le w)\le C_k w^k$ by comparing the volume in the positive unit ball swept out by these directions with the simplex of coordinate sum at most $w\sqrt{k}$. By a union bound and independence,
$$
 U(w)\le2\mathbb E[(\sigma^2+(\mu-X)^2)\mathbf1_{X\le y_0}].
$$
The integrand is nonnegative and decreasing on the interval, so integration by parts against the volume bound gives (12).

Take $e_0=b$ if (8) applies, and $e_0=1$ otherwise. Partition $[1/\sqrt k,e_0]$ into 96 equal intervals. At the right endpoints take the running maximum of the available upper bounds after taking the smaller bound at each endpoint. Start at zero, since the initial point has probability zero. Call the increments of these running bounds $\delta_i$. For left endpoints $w_i$ an upper bound on the expectation in (6) is
$$
 \sum_i \delta_i H_k(w_i) J_j(L(w_i))
 +0.175\,\mathbf1_{\{e_0=b\}} .
$$
This follows by summation by parts since the integrand multiplying $D^2$ is bounded by a nonnegative decreasing function of $s$. In particular the increments need not individually bound the masses of the intervals.

The companion **verify.py** uses Arb ball arithmetic through python-flint 0.9.0, at 144 bits. It checks the strict estimates in Sections 5 and 6 and evaluates these upper sums, including all binomial and size factors. For the finite calculation the maxima are enclosed from above as follows.

$$
 \begin{array}{r|c}
 \text{Range of }m & \text{Upper bound}\\ \hline
 2\text{ through }39 &0.895\\
 40\text{ through }99 &0.523\\
 100\text{ through }199 &0.488\\
 200\text{ through }399 &0.452\\
 400\text{ through }599 &0.449
 \end{array}
$$

The script asserts a common bound of $0.95$. The case $m=1$ is immediate from (3). This completes the all-size assertion.

## 8. The additive constant

We return to the **exact** loss. Under the normalized weights proportional to $\binom mk^2$, the random index $k$ satisfies $k/m\to1/2$ in probability, for example by its hypergeometric law. The last two regions of Section 6 give $o(1)$ in $B_m$. In the remaining region write
$$
 B_m=(m+1)(2m+1)\sum_{k\ge9m/25}
 \binom mk^2 4^{-m} k^{-3/2} C_{k,m}+o(1),
$$
where
$$
 \begin{split}
 C_{k,m}={}&k^{3/2} c_k
 \int_{\mathbb R}\int_0^1 \mathbb E\left[
 \mathbf1_{s\ge b}xy e^{-At^2/2}
 \left(1+\frac{(1-A)t^2}{k-1}\right)u^2 P_\theta^j
 \right]d\theta\,dt,\\
 P_\theta={}&4(q-\theta u)(r-\theta u).
 \end{split}
$$
By (6) and (8) these coefficients are bounded. Along any sequence $k/m\to1/2$ we have
$$
 x,y\ \longrightarrow\ a,\qquad D\ \Longrightarrow\
 D_\infty\sim N(0,2\omega),\qquad \omega=1-3/\pi.
$$
Indeed $x$ is the sample mean of $|G_i|$ divided by the square root of the sample mean of $G_i^2$. Linearizing at $(a,1)$ gives $X-a\sqrt k=k^{-1/2}\sum W_i+o_{\Pr}(1)$ and $\operatorname{Var}W=\omega$.

On bounded $t,D$ the expansion $2\Phi(z)-1=az+O(z^3)$ yields
$$
 ku=\tfrac12 atD+o(1),\qquad
 k(P_\theta-1)=a(1-2\theta)tD-a^2 t^2xy+o(1)
$$
uniformly in $\theta$. Here the leading cross product in $P_\theta$ comes from the two opposite deviations of $q,r$ from $1/2$. Since $c_k/\sqrt{k}\to2$ and $j/k\to1$, the limiting integral is, with $H=2a^2+a^4$,
$$
 C_*=\frac{a^4}{2}\int_{\mathbb R}\int_0^1
 t^2 e^{-Ht^2/2}
 \mathbb E[D_\infty^2 e^{a(1-2\theta)tD_\infty}]\,d\theta\,dt .
 \tag{13}
$$

For rigor, first truncate $|D|\le R$. Then $P_\theta^j\le e^{1.02R^2}$ on the remaining directions and (7) gives an integrable polynomial times $e^{-A_b t^2/2}$ after including $k^{3/2}c_k$. The normal limit has no atom at the cutoff. The removed integral tends to zero uniformly as $R\to\infty$ by the restricted form of (6), the exponential bound on $J_j$ and the tail $2e^{-2.8r^2}$ on $s\ge b$. This justifies (13).

Integrating in $\theta$ gives $\sinh(a t D_\infty)/(a t D_\infty)$. The Gaussian integral in $t$ then yields
$$
 C_*=\frac{a^4\sqrt{2\pi}}{2H^{3/2}}
 \mathbb E[D_\infty^2 e^{a^2 D_\infty^2/(2H)}]
 =\frac{a^4\sqrt{2\pi}}2\,
 \frac{2\omega}{(H-2\omega a^2)^{3/2}} .
$$
Since $H-2\omega a^2=4a^4$, Stirling's formula for $4^{-m}\binom{2m}m$ and bounded convergence under the concentrating weights give
$$
 B_m\longrightarrow\frac{2^{5/2}}{\sqrt{\pi}}C_*=
 \frac{\omega}{a^2}=\frac{\pi-3}2 .
$$
Equation (4) proves (1). $\square$

## References and scope

* W. Sawin, [MathOverflow 400861](https://mathoverflow.net/questions/400861), 2021. The Gaussian alternative is in the paragraph following the main question.
* F. Brandl, *The distribution of optimal strategies in symmetric zero-sum games*, Games and Economic Behavior 104 (2017), 674–680.
* J. Jonasson, *On the optimal strategy in a random game*, Electronic Communications in Probability 9 (2004), 132–139.
* H. Zhou, [Equilibrium Fluctuations and Exact Ties in Random Matrix Games](https://arxiv.org/abs/2611.38719), especially (2.1).
* DoyeonKim3604, [Left to Solve, mo-400861](https://lefttosolve.com/p/mo-400861), note 3175531, for the exact loss identity and its recurrence proof.

For uniform payoffs the constraints still give the block Jacobian of Section 3. However, the allowed tangent block is a translated section of a cube. Its determinant integral need not coincide with (5). The all-size comparison here concerns the Gaussian variant alone.
