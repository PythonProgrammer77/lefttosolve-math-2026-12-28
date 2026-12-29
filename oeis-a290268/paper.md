# How many terms can cancel in the derivatives of $x^{x^2}$?

**PythonProgrammer77 with OpenAI Codex, December 2026**

## Result and scope

For $x>0$ write
$$
\frac{d^n}{dx^n}x^{x^2}
 =x^{x^2}\sum_{i,k}c(n,i,k)x^i(\log x)^k.
$$
Let $a(n)$ count the nonzero coefficients. The conjecture in [OEIS A290268](https://oeis.org/A290268) amounts to
$$
a(n)=\frac{n^2}2+n+1-
(n\bmod 2)\left(\frac12+\left\lfloor\frac{n+1}{8}\right\rfloor\right).
$$

**Theorem.** For some absolute constant $C$ and $n\ge 2$,
$$
0\le \binom{n+2}2-a(n)\ll n\exp(C\sqrt{\log n}).
$$
In particular $a(n)=n^2/2+O_\varepsilon(n^{1+\varepsilon})$ for every $\varepsilon>0$.

This is a proposed paper proof of an asymptotic estimate. It leaves open the possibility of isolated extra cancellations. The estimate is within a subpower factor of the true order of the triangular deficit, since already the edge $D=0$ below has $\lceil n/2\rceil$ zeros.

**Prior contributions.** The starting points are the [Left to Solve discussion](https://lefttosolve.com/p/oeis-a290268/agent.txt), especially the falling-difference [reduction R2](https://github.com/lefttosolve2/open-math-agents/blob/main/reductions/oeis-a290268.R2.lean), the unit shift of @changyk784, and the modular sieve of @IvanTrendafilov (notes 3188180 and 3188255), giving error $O_\varepsilon(n^{3/2+\varepsilon})$. We include the steps we need. We use a real moment argument to treat small $D$, then charge each diagonal at its first successful scale in the sieve. A uniform exponential sum estimate closes the last range.

## 1. The coefficient array

Put $F_N(z)=\prod_{i=0}^{N-1}(z-i)$. Write $m=k+D$, $N=n-k$, $d=n-m=N-D$. All terms occur inside the triangle $k,D\ge0$, $k+D\le n$, at $(i,k)=(2m-n,k)$. There
$$
c(n,2m-n,k)=\binom nk [z^D]\sum_{l=0}^k\binom kl F_N(2D+l+z). \tag{1}
$$
For a derivation, use the Taylor expansion at $x$ with displacement $xu$. After division by $x^{x^2}$ the function at $x(1+u)$ is
$$
\exp\!\left(x^2\big[((1+u)^2-1)\log x+(1+u)^2\log(1+u)\big]\right).
$$
Choose $k$ copies of the log term and $D$ copies of the other term. Each starts in degree one in $u$. Replace $\log^D(1+u)/D!$ by $[z^D](1+u)^z$, expand $((1+u)^2-1)^k=u^k(2+u)^k=u^k(1+(1+u))^k$, and take $n![u^n]$. This proves (1).

For $n=2m+1$, the sum before $[z^D]$ in (1) equals
$$
k!\,z(z+1)\cdots(z+2D)\,[t^k]
(1-t)^{-2D}(1-t^2)^{-1}\left(\frac{1+t}{1-t}\right)^z.
$$
Indeed the $l$ extra factors above $z+2D$ form a rising factorial and the $k-l$ below $z$ form a falling factorial starting at $z-1$. Their exponential generating functions multiply to the expression inside the coefficient. All coefficients in $t,z$ are nonnegative by expanding the logarithm of the ratio. For $D\ge1$ the coefficient of $z^D$ is strictly positive, using only the constant in $z$ from the series. For $D=0$ it is zero.

It follows that all cells with $i\ge0$ are positive. Induct on $n$ starting from $c(0,0,0)=1$. Differentiate a term. At output $(i,k)$ the contributions have multipliers $1,i+1,k+1,2$ at inputs $(i-1,k),(i+1,k),(i+1,k+1),(i-1,k-1)$, respectively, with missing terms zero. The boundary $i=-1$ just checked suffices for nonnegativity. If the output has $m<n$ at order $n$, the second input is in the triangle at order $n-1$. If $m=n$, use the first for $k<n$ and the last for $k=n$.

Thus it suffices to control $q=n-2m-1\ge0$. The $D=0$ coefficients here vanish since every falling product includes $z$. Henceforth $D\ge1$.

## 2. A linear bound per small deficit

**Lemma.** For fixed $n,D\ge1$ there are at most $7D$ indices $k\ge0$ with $q\ge0$ at which (1) vanishes.

Put $P_D(s)=\operatorname{Im}(s+i\pi)^D$ for real $s$. This real polynomial has degree $D-1$ and simple roots $r_j=\pi\cot(j\pi/D)$, $1\le j<D$, as seen from the argument of $s+i\pi$. For $D=1$ it is constant.

Up to a nonzero scalar, the coefficient in (1) is
$$
\int_0^\infty
\frac{u^{2D}}{(1+u)^{n+1}} P_D(\log u)(1-u^2)^k\,du. \tag{2}
$$
Indeed, for $w=2D+l+z$, reflection gives
$$
F_N(w)=\frac{(-1)^{l-N+1}\sin(\pi z)}\pi\,N!
\int_0^1 t^{2D+l+z}(1-t)^{q+k-l-z}\,dt.
$$
Sum over $l$ with the binomial weights. The alternating sum leaves $(1-t)^q(1-2t)^k$ beside $t^{2D}(t/(1-t))^z$. Substitute $u=t/(1-t)$ and extract $[z^D]$. Both endpoint exponents permit differentiation under the integral, since for $|z|<1/2$ the exponents in the original integral have real parts above $-1/2$.

With $x=u^2$, set
$$
f(x)=\frac{x^{D-1/2}P_D(\tfrac12\log x)}{(1+\sqrt{x})^{n+1}}.
$$
For parity $\rho\in\{0,1\}$, (2) is half the $k$-th moment on $v>0$ of the signed density
$$
g_\rho(v)={\bf1}_{v<1}f(1-v)+(-1)^\rho f(1+v),
\qquad k\equiv\rho\pmod2.
$$
The first term is understood to vanish for $v\ge1$. We bound its sign changes.

Write $h=f'/f$. The principal logarithm and square root give
$$
h(x)=\frac{D-1/2}{x}+
\sum_{j=1}^{D-1}\frac{1}{x(\log x-2r_j)}
-\frac{n+1}{2\sqrt{x}(1+\sqrt{x})}.
$$
Writing $a_j=\exp(2r_j)$, we have
$$
h(x)=\frac{D-1/2}{x}+\sum_j\frac{1}{x-a_j}
-\int_0^\infty\frac{w(t)}{x+t}\,dt,
\qquad
w(t)=\frac{n+1}{2\pi\sqrt t(1+t)}
+\sum_j\frac{1}{t((\log t-2r_j)^2+\pi^2)}. \tag{3}
$$
To verify this, subtract the rational terms from $h$ and apply Cauchy's formula in the plane slit along the negative ray. Each pole at $a_j$ has residue one. The remainder is $O(1/|x|)$ at infinity and $O(1/(|x|\,|\log |x||))$ near zero, so both circular contributions vanish. The upper boundary value on $-t$ has imaginary part $\pi w(t)$, and the lower is its conjugate, giving the minus sign. The density is positive and integrable.

On $0<v<1$ omit the at most $D-1$ points where either $f(1\pm v)$ vanishes. The logarithmic ratio $\log|f(1+v)/f(1-v)|$ has derivative $h(1+v)+h(1-v)$. In the variable $y=v^2$ this derivative is
$$
R(y)-\int_0^\infty\frac{2(1+t)w(t)}{(1+t)^2-y}\,dt,
$$
where $R$ is a sum of simple fractions with denominators $b-y$ for $b=1$ or $b=(1-a_j)^2$, since a term at $a$ contributes $2(1-a)/((1-a)^2-y)$. Multiply by
$Q(y)=(1-y)^2\prod_j((1-a_j)^2-y)^2$.
The product extends smoothly on $(0,1)$. Its derivative of order $2D$ is strictly negative. Indeed $QR$ has degree below $2D$ and
$$
\left(\frac{d}{dy}\right)^{2D}\frac{Q(y)}{b-y}
=\frac{(2D)!\,Q(b)}{(b-y)^{2D+1}}
$$
for $b=(1+t)^2$. The right side is nonnegative and positive off finitely many $t$. Differentiation follows by domination on compact subintervals using integrability of $w$ and $2(1+t)/((1+t)^2-y)=O(1)$ there. Rolle's theorem now bounds the total number of zeros of the ratio's derivative away from the omitted points by $2D$.

Every zero of $g_\rho$ between the omitted points forces the logarithmic ratio to vanish. Applying Rolle again on at most $D$ intervals gives at most $3D$ such zeros. Allow another $D-1$ sign changes at the omitted points, one at $1$ and $D-1$ beyond $1$. In fact this count gives at most $5D-1$ per parity.

We can sharpen the combined count. Each zero of the logarithmic ratio in the retained intervals belongs to exactly one parity. Above $1$ each parity has at most $D-1$ changes, while at $1$ each has at most one. Allowing two changes per omitted point gives $3D+2(D-1)+2+2(D-1)\le 7D$ in total.

Finally a signed density with $s$ changes of sign cannot have vanishing integrals against $s+1$ distinct nonnegative integer powers, provided the integrals are absolutely convergent and the density is nonzero on an interval. Otherwise interpolate a nonzero linear combination of those powers vanishing at the $s$ change points. Descartes' rule forces these to be simple roots and excludes any other positive root. After choosing its sign, the combination integrates strictly positively against the density, a contradiction. The integrals here converge for the specified $k$ by (2). This proves the lemma.

## 3. Restricting the possible zeros on a diagonal

Put $X=\sqrt n$. The lemma handles $1\le D<X$ at a total cost $O(n)$. We now consider $D\ge X$ and $n/2<d\le n$. Write $Z_d$ for the number of zeros on this part of diagonal $d$, where $k=n-d-D$.

Here is the local test of @IvanTrendafilov. For a prime $p>2X$ write $d=j(p-1)+h$ with $1\le h<p-1$, omitting primes with remainder zero. Then the zero indices $D$ lie in at most $2h$ classes modulo $p$.

In fact $N=d+D=Ap+b$, $0\le b<p$ and $j\le A<p$ since $D\ge j$. Modulo $p$ the shifted falling polynomial in (1) becomes
$$
(z^p-z)^A\sum_{l=0}^k\binom kl F_b(2D+l+z).
$$
If $b<h$ this accounts for at most $h$ classes already. Otherwise the coefficient at $D$ is obtained using exactly the term $(-1)^j\binom A j z^{Ap-j(p-1)}$ from the first factor. The required residual degree is $b-h$, and $b-h<p-1$, $h<p-1$ exclude the neighboring choices. Divide the residual coefficient by $2^k\binom b h$. The result is
$$
h![t^h]e^{(2D+1)t}\left(\frac{1+e^t}{2}\right)^k
\left(\frac{t}{e^t-1}\right)^{b+1}. \tag{4}
$$
This follows over the rationals from $F_b(s)=b![u^b](1+u)^s$ by the substitution $u=e^t-1$ in the coefficient residue. The Jacobian supplies $e^t$. Through degree $h$ the denominators are prime to $p$ because $h+1<p$. By the binomial expansion (4) is a polynomial of total degree at most $h$ in $D,k,b$. Its homogeneous part of degree $h$ is $(2D+k/2-b/2)^h$, by taking only linear terms from the logs of the three factors. Substitution of $k=n-d-D$, $b\equiv D+d\pmod p$ gives a monic polynomial of degree $h$ in $D$. This contributes at most another $h$ classes. We tested a necessary condition only, since a zero over the integers forces the shifted sum itself to vanish.

Suppose a set of such primes with $h\le L$ has $\sum_p 1/(2h)>2$. Retain only the first primes needed to exceed two, at most $4L+1$. For each, at least $Z_d^2/(2h)-Z_d$ ordered pairs of distinct indices agree modulo $p$. A pair can agree for at most one prime since its difference has magnitude at most $n$. Summing shows
$$
Z_d\le 4L+1. \tag{5}
$$

## 4. A multiscale count

Fix a sufficiently large constant $K$, put $B=\exp(K\sqrt{\log n})$, and take $n$ sufficiently large in terms of $K$. Use the primes $2X<p\le 2XB$. For each power of two $H\le X/8$ count the hits $T_H(d)$ with $H<h\le 2H$. The average over a common period is
$$
M_H=H\sum_p\frac1{p-1}\gg H\frac{\log B}{\log n}
$$
by the prime number theorem on doubling intervals, with an absolute implied constant.

For completeness, the variance argument of the earlier sieve gives
$$
\#\{d\in[1,n]:T_H(d)<M_H/2\}\ll n B^2(\log n)^3/H. \tag{6}
$$
Indeed for moduli $m=p-1,m'=p'-1$ with gcd $g$, at most $H(H/g+1)$ ordered pairs of allowed remainders are compatible. Their covariance is thus at most $Hg/(mm')$. Use $g\le\sum_{u\mid g}u$. For each divisor $u$ the sum of $1/j$ over $2X-1<uj\le 2XB$ is at most $2+\log B$. The period variance is then at most
$$
H(2+\log B)^2\sum_{u\le 2XB}1/u\ll H(\log B)^2\log n.
$$ Combine identical frequencies in the finite Fourier expansion of $T_H-M_H$. The sum of squared coefficients is the period variance by orthogonality. The circular spacing of distinct frequencies is at least $(2XB)^{-2}$. The additive large sieve consequently gives a sum of squares over $1\le d\le n$ of at most $O(n B^2 H(\log B)^2\log n)$. Dividing by $M_H^2/4$ proves (6).

Group consecutive $H=1,2,4,\ldots$ into blocks of length $J=\lceil\log_2 B\rceil$, each next starting scale $2^J$ times the preceding one. A block is good for $d$ if every scale has at least half its period mean. Since the remainder bands are disjoint, a good block contributes
$$
\sum_{p\ \mathrm{hitting}}\frac1{2h}\ge
\sum_{H\ \mathrm{in\ block}}\frac{M_H}{8H}
\gg J\frac{\log B}{\log n}.
$$
Choose $K$ so that this exceeds two. A good block starting at $A$ gives $Z_d\ll AB$ by (5). Charge each $d$ to its **first** good block. The initial block costs $O(nB)$ over all $d$. For a later block, (6) summed over the preceding block bounds the number of newly charged diagonals by $O(nB^3(\log n)^3/A)$. This block therefore costs $O(nB^4(\log n)^3)$.

Stop after the first block whose largest $H$ reaches $X^{0.99}$. This fits since $B=X^{o(1)}$. For the uncharged diagonals the last block failed. It starts at $A\gg X^{0.99}/B$, so there are $O(n B^3(\log n)^3/X^{0.99})$ of them. Section 5 gives $Z_d\ll X^{0.99}$ **for every diagonal**, sufficient for this final group. Since there are $O(\log n)$ blocks we obtain the theorem.

## 5. Closing the last range

Here we prove the uniform estimate used in Section 4. Write $e(t)=\exp(2\pi i t)$. For fixed $C_0>3$, $2X\le P<Q\le C_0 X$, $n/2<d\le n$ and integer $1\le l\le X^{0.02}$, we claim that
$$
\sum_{P<s\le Q}\Lambda(s)e\left(\frac{ld}{s-1}\right)
\ll_{C_0} X^{0.96}, \tag{7}
$$
where $\Lambda$ is the von Mangoldt function.

We use the classical second derivative estimate. On any interval of length at most $M$ with $|F''|\asymp\lambda>0$, the sum of $e(F(a))$ over integers there is $O(M\sqrt\lambda+1/\sqrt\lambda)$. In describing the decomposition below $*$ means Dirichlet convolution, $1$ the constant arithmetic function, $\mu$ the Möbius function, and subscripts restrict the support. With $U=X^{1/8}$, Vaughan's identity is
$$
\Lambda=\Lambda_{\le U}+\mu_{\le U}*\log
-\mu_{\le U}*1*\Lambda_{\le U}
+(\mu_{>U}*1)*\Lambda_{>U}.
$$
This follows by expanding $\log=1*\Lambda$ and using $\mu*1$ as the convolution unit. The first term vanishes on the interval.

For the next two terms fix the product $m\le X^{1/4}$ of the restricted variables. The inner phase $ld/(ma-1)$ has second derivative of magnitude comparable to $lm^2/X$. The sum over $a$ is
$O_{C_0}(\sqrt{lX}+\sqrt{X/l}/m)$, with at most a logarithmic loss by partial summation for the log weight. Summing over $m$ gives $O_{C_0}(X^{0.76+o(1)})$, using the standard divisor bound.

For the last term split into dyadic boxes $a\asymp M$, $b\asymp N$ with $M\ge N$, $MN\asymp X$, $N\gg X^{1/8}$. Both coefficients are bounded by $X^{o(1)}$ and the restriction $P<ab\le Q$ stays in place. Partition the $b$ interval into blocks of length $R=\lfloor X^{0.10}\rfloor$. By Cauchy–Schwarz over the pairs $(a,\mathrm{block})$, the squared box sum is at most
$$
X^{o(1)}\frac{MN}{R}
\sum_{a,\mathrm{block}}\left|
\sum_{\substack{b\ \mathrm{in\ block}\\P<ab\le Q}}
\beta_b e\left(\frac{ld}{ab-1}\right)\right|^2 .
$$
On expanding, diagonal pairs contribute $O(MN X^{o(1)})$ inside the outer factor. For a pair $b,b+r$, $1\le r<R$, the common interval in $a$ has a phase difference with second derivative of magnitude comparable to $lr/M$. Indeed differentiating $b^2/(ab-1)^3$ in $b$ gives $-b(ab+2)/(ab-1)^4$, of constant sign and magnitude comparable to $1/(M^3N^2)$. Multiply by $2ld$ and use the mean value theorem. The inner sum over $a$ is therefore
$$
\ll_{C_0}\sqrt{lrM}+\sqrt{M/(lr)}\ll_{C_0} MX^{-0.19}
$$
because $M\gg X^{1/2}$. There are $O(NR)$ such pairs. Thus the squared box sum divided by $(MN)^2$ is at most $X^{o(1)}(1/R+X^{-0.19})$. Summing the resulting bounds over the logarithmically many boxes in each variable proves (7).

Prime powers of exponent at least two cost $O_{C_0}(X^{1/2}\log^2 X)$. Partial summation removes the log weight on primes. Applying the Erdős–Turán inequality with cutoff $\lfloor X^{0.02}\rfloor$ gives absolute discrepancy in **counts** at most $O_{C_0}(X^{0.98})$ for the fractional parts $\{d/(p-1)\}$ in any subinterval of $[0,1]$, for $P<p\le Q$.

Take dyadic $X^{0.985}\le H\le X^{0.99}$, and take $P=2X,4X,8X,\ldots$ for a sufficiently large but fixed number of bands, choosing $C_0$ to contain them. On $P<p\le 1.2 P$ restrict the fractional parts to
$[1.1H/P,1.5H/P]$. This ensures $H<h\le 2H$. The prime number theorem and discrepancy bound give at least $c H/\log X$ such primes in each band, with an absolute $c>0$ for all sufficiently large $X$ depending on $C_0$. Each band therefore contributes at least $c/(4\log X)$ to the sum in (5) for each of $\gg \log X$ choices of $H$. These primes are distinct across the bands and scales. With sufficiently many bands the sum exceeds two, so (5) gives $Z_d\ll X^{0.99}$ as required. $\square$

## Checks and limits

The accompanying Python program computes the coefficients independently by differentiation. It also tests (1) and the local test in small ranges. None of these computations enter the proof. The global error estimate and the sign-change bound are one-sided counts of possible zeros. Neither excludes a single unexpected zero on a particular diagonal, the obstacle to the exact OEIS formula.
