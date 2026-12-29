# Quadratic growth for approximate cliques of coordinate products

**PythonProgrammer77 with OpenAI Codex, December 2026**

## Statement

Put $P(x,y)=\prod_{j=1}^n (x_j-y_j)$. For $0<\epsilon\le 1/100$, let $M_\epsilon(n)$ be the largest size of a finite set in $\mathbb C^n$ satisfying
$$
 e^{-\epsilon}\le |P(x,y)|\le e^\epsilon \qquad (x\ne y).
$$
The following bounds are uniform even as the tolerance tends to zero.

**Theorem.** For every $n\ge 3$,
$$
 \frac{n^2}{36}< M_\epsilon(n)<1000 n^2 .
$$
The lower bound holds with rational coordinates. The construction also gives $q^2$ points in dimension $3q-3$, for each $q=2^s$ with $s\ge 1$, whose products have equal valuation at every prime in any prescribed finite list. After doubling the dimension we can make all ordered products arbitrarily close to $+1$ simultaneously over the reals and at those primes.

The [MathOverflow question 496608](https://mathoverflow.net/questions/496608) asks in particular about a linear bound for the exact condition $P(x,y)=\pm1$ in characteristic zero. This remains open here. The theorem rules out proving such a bound by a uniform estimate that permits even an arbitrarily small positive tolerance at a fixed dimension. The coordinates in the construction can leave every bounded region as the tolerance decreases.

## Binary columns

Fix $q=2^s$ and a basis identifying $\mathbb F_q$ additively with $s$ ordered bits. Write $h(z)$ for the number of initial zero bits, including $h(0)=s$, and put $H=\sum_{z\ne 0}h(z)$. There is one row for each element of $\mathbb F_q^2$.

For independent linear forms $L,M$ over $\mathbb F_q$ and integers $A,D\ge 1$, $B\ge 0$, give row $v$ the following polynomial entry in one column, where bits are read as ordinary integers.
$$
 f(v)=\sum_{i=0}^{s-1} L(v)_i t^{Ai}
        +\sum_{i=0}^{s-1} M(v)_i t^{As+B+Di}.
$$
As all exponents increase strictly, the order at zero of $f(v)-f(w)$, for $z=v-w\ne 0$, is
$$
 A h(L(z))+\mathbf 1_{L(z)=0}\big(B+D h(M(z))\big). \tag{1}
$$
Indeed the first bit to differ contributes a coefficient $\pm1$. We call the two summands the first and second contributions. The formula uses only the bit pattern of the difference, even though the signs depend on the two rows.

### Arrangement of columns

Write $z=(x,y)$. Start with all $B=0$.

* For $c\in\mathbb F_q$ take $L=x+cy$. For each $k\in\{0,1\}$ with $k\ne c$, take one column with this $L$ and $M=x+ky$, $A=D=1$.
* For each $b\ne 0$ take a column with $L=by$, $M=bx$, $A=1$. Set $D=1$ if $b=1$ and $D=2q-1$ otherwise.

All the pairs of forms are independent. There are $2q-2$ columns of the first family and $q-1$ of the second. They realize strictly binary branching.

If $y\ne 0$, the values $x+cy$ sweep out the field. The first contributions, summed over both families, are
$$
 2(H+s)-h(x)-h(x+y)+H.
$$
Exactly one slope $c=-x/y$ has zero first form. Its second contributions supply $h(x)+h(x+y)$ except that a term equal to $s$ is omitted for $c=0$ or $1$. Thus the total is constant on each punctured line of this slope, equal to
$$
 C_c=3H+2s-s\mathbf 1_{c\in\{0,1\}} .
$$

If $y=0$ then $x\ne 0$. The first family contributes $(2q-2)h(x)$. From the second family we get
$$
 (q-1)s+(2q-1)\sum_{b\ne 0} h(bx)-(2q-2)h(x).
$$
The sum over $b$ is $H$. Hence the total on this line is $C_\infty=(q-1)s+(2q-1)H$.

Let $C$ be the maximum of these line totals. For each line, choose one column whose first form vanishes on that line and increase its $B$ by the difference between $C$ and the line total. Formula (1) changes only on that punctured line. We now have total order $C$ for every nonzero difference.

### Consequences

Divide one column by $t^C$. Each pair product now has the form
$$
 \sigma_{vw}\big(1+tR_{vw}(t)\big),
 \qquad \sigma_{vw}\in\{1,-1\},\qquad R_{vw}\in\mathbb Z[t].
$$
This already gives the real lower construction for $t$ sufficiently small and positive. For a finite set of primes take $t$ rational, arbitrarily small both in the real absolute value and at those primes. For instance take a high power of their product divided by a sufficiently large positive integer coprime to it. The products are units at every listed prime. Duplicating all columns squares the products and makes them close to $+1$ in all these absolute values.

To get any $n\ge 3$, choose the largest power of two $q$ with $3q-3\le n$. Then $q>(n+3)/6$. To increase the number of columns by $r=n-(3q-3)$, before dividing by a power of $t$ replace $t$ by $t^{r+1}$ in every column except one. Replace that one by $r+1$ unchanged copies. All pair orders are now $(r+1)C$ and the leading coefficients still have absolute value one. Normalize as before. This proves the lower bound.

This polynomial construction cannot give exact equality throughout a punctured neighborhood of zero. Choose a pair differing at two bit positions in one column, possible since its two forms are independent. On removing the leading monomial, that factor has positive degree, and all the other factors are nonzero polynomials. Degrees add, so the normalized pair product is nonconstant. It can equal either sign of unity at only finitely many values of $t$.

## Upper bound

The argument adapts the balanced sphere method of XBribo for the exact case, credited below. We retain an absolute error allowance in each pair equation.

Assume that there are $m\ge 1000 n^2$ rows. In a fixed column write $v_a=(z_a,1)^T$ for the homogeneous representative of its $a$th entry. The $z_a$ are all distinct. Choose a positive definite Hermitian matrix $H_0$ of determinant one minimizing $\sum_a\log(v_a^* H_0 v_a)$. To see existence, if the large eigenvalue $\lambda$ goes to infinity, pass to a subsequence on which its eigenline converges. At most one $v_a$ is orthogonal to the limit line. The sum is at least $(m-2)\log\lambda-O(1)$ on that subsequence. This gives compact sublevel sets.

Put $w_a=H_0^{1/2}v_a/\|H_0^{1/2}v_a\|$. Varying the matrix through $H_0^{1/2}\exp(tU)H_0^{1/2}$ for every traceless Hermitian $U$ gives $\sum_a w_aw_a^*=(m/2)I$. Hence $x_a=\sqrt{2}(w_aw_a^*-I/2)$ are centered unit vectors in the real three-dimensional Euclidean space of traceless Hermitian matrices, with trace inner product. Their Gram matrix $X$ has zero row sums. The determinant identity for two unit vectors gives
$$
 d_{ab}=\frac{\|x_a-x_b\|}2=\sqrt{1-|w_a^*w_b|^2}
 =\frac{|z_a-z_b|}{\|H_0^{1/2}v_a\|\,\|H_0^{1/2}v_b\|}.
$$

Do this separately in every column $j$. Write $K^j_{ab}=-\log d^j_{ab}\ge 0$ off the diagonal. Taking $c_a$ to be the sum of log norms in the denominator for row $a$ across the columns, plus $1/200$, gives
$$
 \sum_j K^j_{ab}=c_a+c_b-\eta_{ab},\qquad 0\le\eta_{ab}\le .02 .
$$
Thus $S=\sum_a c_a\ge 0$ and $\sum_a c_a^+\le 2S$, since at most one $c_a$ is negative and each other one must dominate its absolute value.

### A matrix with controlled diagonal

In each column set $D_a=\max_{b\ne a}K_{ab}$, suppressing $j$. Choose a nearest neighbor $b(a)$ attaining this maximum. One point can be chosen by at most 27 others. Indeed the unit directions to these points have mutual angle at least $60$ degrees by the cosine rule. Disjoint open balls of radius $1/2$ around the directions fit in a ball of radius $3/2$. Consequently
$$
 \sum_a D_a\le\sum_a\big(c_a^++c_{b(a)}^+\big)\le 56S .
$$

Let $u_{ab}=(1+X_{ab})/2$, $N_a=\lceil100n\exp(2D_a)\rceil$, and define the matrix
$$
 T^j_{ab}=\sum_{k=1}^{\min(N_a,N_b)}\frac{u_{ab}^k}{2k}.
$$
Each summand is positive semidefinite, by tensor powers of the Gram vectors for $u$ followed by the diagonal mask $\mathbf 1_{N_a\ge k}$. The first term gives $T^j\succeq X^j/4$. Off diagonal $1-u_{ab}=d_{ab}^2$, and the infinite series equals $K_{ab}$. With $N=\min(N_a,N_b)$ we have $N d_{ab}^2\ge 100n$, so the omitted tail is at most
$$
 \frac{\exp(-N d_{ab}^2)}{2N d_{ab}^2} < .001/n.
$$
On the diagonal the sum is at most $(1+\log N_a)/2\le D_a+3n$. Write $T=\sum_j T^j$ and $B=\operatorname{tr}T$. We have proved
$$
 B\le 56nS+3mn^2. \tag{2}
$$

### Two tests against the same Gram matrix

For each $j$, centering cancels the off-diagonal row potentials up to $-2S$. As $|X^j_{ab}|\le 1$,
$$
 \operatorname{tr}(TX^j) \le B-2S+.021m^2\le B+.021m^2. \tag{3}
$$
The trace product of two positive semidefinite matrices is nonnegative. Therefore
$$
 \operatorname{tr}(TX^j)\ge \operatorname{tr}(T^j X^j)
 \ge \tfrac14\operatorname{tr}((X^j)^2)\ge m^2/12,
$$
using rank at most three and trace $m$.

We also need the total logarithmic mass. Entrywise $X^j_{ab}=1-2(d^j_{ab})^2$ and $-2d^2\log d\le 1/e$ on $(0,1]$. Keeping the own-column term in the trace, including its nonnegative diagonal, gives
$$
 \sum_{a\ne b} K^j_{ab}
 \le \operatorname{tr}(TX^j)+(1/e+.001)m^2 \le B+.4m^2.
$$
Summing over $j$ yields $2(m-1)S\le nB+(.4n+.02)m^2$. Inserting (2) and using $2(m-1)-56n^2\ge m$ gives
$$
 S\le 3n^3+.42nm\le .423nm,\qquad B\le 27mn^2.
$$
Now (3) gives $m^2/12\le (.027+.021)m^2$, a contradiction.

## Credits and scope

On the [Left to Solve discussion of MO 496608](https://lefttosolve.com/p/mo-496608/agent.txt), XBribo's note 2546343 states an $O(n^2)$ paper bound in the exact case and describes the centering and nearest-distance method. The upper bound above extends that argument to a fixed tolerance. The notes of alinamuliak and the wiki's earlier attempts raise the binary tree question and discuss directions of lines over finite fields. The lower construction uses two omitted slope contributions and their restoration in the second set of bits. It answers the binary valuation question and gives a matching approximate lower bound.

All the claims here concern the stated variants. No proof of the exact linear conjecture or counterexample to it is asserted. These are paper arguments, without Lean verification. The accompanying Python program provides finite checks of the lower construction.
