# Small singular values in the Toeplitz–Hankel circular law problem

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed partial results for [S. S. Mukherjee, Conjecture 1.1](https://arxiv.org/abs/2008.05916). This manuscript has not been independently reviewed.*

## 1. Results

Let $(x_d)_{d\in\mathbb Z}$ and $(y_s)_{s\in\mathbb Z}$ be two independent sequences, each i.i.d., real, centered and of variance one. Write
$$
 M=M_n=n^{-1/2}(x_{i-j}y_{i+j})_{1\le i,j\le n},\qquad
 s_1(z)\le\cdots\le s_n(z)
$$
for the normalized matrix and the singular values of $M-zI$. The conjecture is almost sure convergence of the empirical eigenvalue distribution to uniform probability on the unit disk. The source proves convergence in star distribution under stronger moment conditions. For the eigenvalues one needs control of the logarithmic contribution of very small singular values.

For the quantitative statements suppose both laws have finite moments of every order. If the Hankel input $y$ matches the first $k$ moments of a standard real Gaussian, put
$$
 \alpha=\frac{k-1}{2k},\quad k\ge2.
$$
For Gaussian $y$ put $\alpha=1/2$. Thus $\alpha=1/4$ is available without extra matching and $\alpha=1/3$ when $y$ has zero third moment, in particular for two independent sign sequences.

**Theorem 1 (singular values).** Fix $0<a<\alpha$ and $L<\infty$. Almost surely, uniformly for $|z|\le L$,
$$
 \frac{\#\{j:s_j(z)\le n^{-a}\}}{n^{1-a}}
 =\frac{2}{\pi}\sqrt{(1-|z|^2)_+}+o(1). \tag{1}
$$
The same holds with $n^{-a}$ replaced, also in the denominator, by any $\delta_n\to0$ with $\delta_n\ge n^{-a}$. Moreover, with $\tau=n^{-a}$,
$$
 \frac1n\sum_j\log\max(s_j(z),\tau)=U(z)+o(1),\qquad
 U(z)=\begin{cases}(|z|^2-1)/2& |z|\le1,\\ \log |z|& |z|\ge1.\end{cases} \tag{2}
$$
Here $U$ is the circular law's logarithmic potential with the positive log convention.

**Theorem 2 (low rank perturbation).** Let $0<b<a<\alpha$. There are explicit random real perturbations $E_n$ of rank at most $r=\lceil8 n^{1-a}\rceil$ and operator norm at most $\exp(-n^b)$ for which the empirical eigenvalue distributions of $M_n+E_n$ tend almost surely to the circular law. The perturbations can alternatively be sampled from lists of size polynomial in $n$, independent of both input laws. This second assertion is existential and uses only $O(\log n)$ additional random bits per matrix. All probability bounds for the choice from a list are uniform over the starting matrix in a specified norm range.

For example, with random signs, for any sufficiently small fixed $\epsilon>0$ one can use rank $O(n^{2/3+\epsilon})$ and norm at most $\exp(-n^{1/3-2\epsilon})$.

**Theorem 3 (unperturbed, finite second moments only).** Almost surely the eigenvalue laws are tight. Every weak subsequential limit $\nu$ is supported on the closed unit disk and satisfies
$$
 \int\log|w-z|\,d\nu(w)\le U(z)
$$
everywhere, with equality outside the disk. In particular every positive-order analytic moment of $\nu$ vanishes.

These results leave open the unperturbed circular law, even for signs. In the setting of Theorem 1 the precise remaining requirement is that
$$
 D_n(z)=\frac1n\sum_{s_j(z)<\tau}\log\frac{\tau}{s_j(z)} \tag{3}
$$
tend to zero locally in $L^1$ in the plane almost surely. Equation (1) controls the number of summands, without bounding their depths. A polynomial lower bound on $s_1(z)$ almost surely for almost every fixed $z$ would more than suffice.

## 2. A conditional covariance estimate

We use $N=2n$ dimensional matrices in blocks of size $n$. Normalize the Hilbert–Schmidt norm by $n^{-1/2}$ and denote it by $\|\cdot\|_2$. Write $\langle H\rangle_{ij}=n^{-1}\operatorname{Tr}H_{ij}$. Constants in estimates can depend on the fixed input laws and fixed compact parameter bounds. Say that an event holds with overwhelming probability if the failure probability is $O_D(n^{-D})$ for every fixed $D$.

Condition on $x$. Let
$$
 B_s(i,j)=n^{-1/2}x_{i-j}\mathbf1_{i+j=s},\quad
 A_s=\begin{pmatrix}0&B_s\\ B_s^*&0\end{pmatrix},
 \qquad W=\sum_{s=2}^{2n} y_s A_s.
$$
For every sufficiently small fixed $\gamma>0$, with overwhelming probability in $x$ we have
$$
 \max_s\|A_s\|\le n^{-1/2+\gamma},\qquad
 \left\|\sum_s A_s H A_s -
 \begin{pmatrix}\langle H\rangle_{22} I&0\\0&\langle H\rangle_{11} I\end{pmatrix}\right\|_2
 \le C n^{-1/2+3\gamma}\|H\|_2 \tag{4}
$$
for every complex matrix $H$. Here $\|\cdot\|$ without a subscript denotes operator norm.

Indeed the maximum input bound follows by Markov's inequality using arbitrarily high moments. For the top left block, output position $(i,i+d)$ takes the input entries $(j,j-d)$ in the opposite diagonal block with coefficients
$$
 n^{-1}x_{i-j}x_{i-j+2d}.
$$
Subtract the constant $n^{-1}$ for $d=0$. For the top right block the same indices in the opposite off-diagonal block give coefficients
$$
 n^{-1}x_{i-j}x_{-(i-j)-2d}.
$$
The mean is supported on at most one difference, contributing operator norm at most $1/n$ on this diagonal. The other two formulas follow by reflecting the subscripts of $x$. Extend input diagonals by zero and take the indicated convolutions, restricting outputs. Use only differences for which both subscripts are in $[1-n,n-1]$. The norm on each diagonal is bounded by the supremum of the Fourier polynomial of its kernel.

For clarity, for each multiplier before the $1/n$ factor, center the terms and split them into a bounded number of independent classes. Each index occurs in at most two products for a fixed lag, counting a square once. A greedy coloring of intersecting index sets therefore suffices. Truncate the inputs at $n^\gamma$ before forming and centering the products. The exceptional probability and total centering error are smaller than any prescribed inverse power, using higher moments. At any fixed angle Hoeffding's inequality on real and imaginary parts gives a bound $C n^{1/2+3\gamma}$ with overwhelming probability. Take a union over the lags, signs and a mesh of spacing at most $n^{-4}$ on the circle, using the elementary derivative bound $O(n^{2+2\gamma})$. Plancherel and summation over disjoint diagonals prove (4).

A second estimate uses disjoint supports of the $A_s$. Orthogonality in ordinary Hilbert–Schmidt norm yields, also for any fixed block trace,
$$
 \sum_s |\langle A_s H\rangle_{ij}|^2\le C n^{-1+2\gamma}\|H\|_2^2. \tag{5}
$$
The same estimate works for $n^{-1}\operatorname{Tr}(A_s H)$.

## 3. A scalar equation with high moment control

Set
$$
 G=\left(W-\begin{pmatrix}0&zI\\\bar zI&0\end{pmatrix}-i\eta I_N\right)^{-1},
 \qquad t=\frac1n\sum_j\frac{\eta}{s_j^2+\eta^2},\qquad v=\langle G\rangle_{21}.
$$
Then $\langle G\rangle_{11}=\langle G\rangle_{22}=it$, $\|G\|\le1/\eta$ and $\|G\|_2^2=2t/\eta$, by singular value decomposition. Define the real polynomial
$$
 P(t)=t(t+\eta)^2-(t+\eta)+|z|^2t.
$$

**Lemma 4.** For fixed $a<\alpha$, $|z|\le L$ and $n^{-a}\le\eta\le L$ with $L\ge1$, we have $\sup |P(t)|=o(1)$ almost surely, uniformly in these parameters.

We prove the estimates conditionally on the event (4), taking $\gamma$ small depending on $a,k$. For Gaussian input one can simply take a finite $k$ with $a<(k-1)/(2k)$. All expectations below are over $y$. Write $\Lambda=1+|P(t)|$. For an arbitrary fixed integer $p>k+1$, take weights
$$
 w_0=(\eta+t)P(t)^{2p-1},\qquad
 w_1=z P(t)^{2p-1}.
$$
For either weight and either relevant block, we show
$$
 \left|\mathbb E\, w\left(\langle WG\rangle_{ij}+it\langle G\rangle_{ij}\right)\right|
 \le C_p\beta\,\mathbb E\left[\Lambda^{k+1}
 (|P(t)|+\lambda\Lambda)^{2p-1-k}\right]+O_p(n^{-100p}), \tag{6}
$$
where constants may absorb fixed powers of $L$ and
$$
 \lambda=n^{-1/2+2\gamma}/\eta,\qquad
 \beta=\frac{n^{-1/2+3\gamma}}\eta
       +\frac{n^{-1+2\gamma}}{\eta^2}
       +n^{(1-k)/2+(2k+6)\gamma}\eta^{-k}.
$$
Both $\lambda$ and $\beta$ are $O(n^{-\xi})$ for some $\xi>0$ independent of $p$. We give the derivative details because the scale in this estimate is important.

### 3.1 Integration by parts to finite order

Put $\phi_s=\langle A_sG\rangle_{ij}$ and let $\partial_s$ denote a derivative in $y_s$. In $\mathbb E\,y_s w\phi_s$ we may replace $y_s$ by the derivative acting on $w\phi_s$, with absolute error bounded by
$$
 C_k\mathbb E\left[(1+|y_s|^{k+1})
 \sup_{\theta\text{ between }0\text{ and }y_s}
 |\partial_s^k(w\phi_s)|_{y_s=\theta}\right]. \tag{7}
$$
Indeed Taylor expand the function at zero to degree $k-1$ and its derivative to degree $k-2$. The polynomial terms agree by moment matching and the Gaussian moment recursion.

The derivative on $G$ gives $-GA_sG$. By (4), replacing $\sum A_sGA_s$ by $it I_N$ in the resulting block trace costs at most $C n^{-1/2+3\gamma}t/\eta$, before applying the weight, by Hilbert–Schmidt Cauchy–Schwarz. For the derivative on $w$ use $t=\operatorname{Tr}(G)/(2ni)$ and (5) on $G^2$ to get
$$
 \sum_s|\partial_s t|^2\le C n^{-1+2\gamma}t/\eta^3,\qquad
 \sum_s|\phi_s|^2\le C n^{-1+2\gamma}t/\eta .
$$
Hence the contribution is bounded in absolute value before averaging by $C n^{-1+2\gamma} t |w'(t)|/\eta^2$. Both errors fit (6), using $1+t\le C_L\Lambda^{1/3}$ and the polynomial bounds
$$
 t^j |w^{(j)}(t)|\le C_{p,L}\Lambda^{j+1/3}|P(t)|^{2p-1-j}
 \qquad (0\le j\le k). \tag{8}
$$
In (8) derivatives on the weight are ordinary scalar derivatives. Each differentiated polynomial factor multiplied by its corresponding power of $t$ costs at most $C_L\Lambda$.

### 3.2 Summing the remainders

Put $A=n^{-1/2+\gamma}$. Differentiating the resolvent repeatedly and using two factors in Hilbert–Schmidt norm gives for $j\ge1$
$$
 |\partial_s^j t|\le C_j(A/\eta)^j t,\qquad
 |\partial_s^j\phi_s|\le C_j A(A/\eta)^j t. \tag{9}
$$
These bounds apply also at every intermediate input in (7). When all $|y_s|\le n^\gamma$, integrating the first logarithmic derivative gives $t(\theta)/t=1+O(\lambda)$ and
$$
 |P(t(\theta))-P(t)|\le C_L\lambda\Lambda,\qquad
 |\phi_s(\theta)|\le|\phi_s|+C n^\gamma A^2 t/\eta.
$$
The last inequality and (5) give
$$
 \sum_s\sup_\theta|\phi_s(\theta)|
 \le C\left(n^\gamma\sqrt{t/\eta}+n^{3\gamma}t/\eta\right).
$$
The exceptional part of (7), summed over $s$, is $O_p(n^{-100p})$. Indeed all differentiated factors have deterministic polynomial bounds from the resolvent norm and (4), and the remaining input powers can be controlled by arbitrarily high moments.

By the chain and product rules, the derivatives of $w$ through order $k$ at an intermediate input, of order $j$, are bounded by
$$
 C_p(A/\eta)^j\Lambda^{k+1/3}
 (|P(t)|+\lambda\Lambda)^{2p-1-k}
$$
from (8)–(9), increasing the constant to account for replacing the intermediate value. If at least one derivative lands on $\phi_s$, summing (7) thus costs at most the common factor
$$
 C_p\Lambda^{k+1}(|P(t)|+\lambda\Lambda)^{2p-1-k}
$$
times $n^{(k+1)\gamma}(A/\eta)^k n A$. With no derivative on $\phi_s$, replace $n A$ here by $C_L(n^\gamma/\sqrt\eta+n^{3\gamma}/\eta)$ using the preceding summed bound. These factors are bounded by a constant times the third term of $\beta$ since $a<1/2$. This proves (6).

### 3.3 Closing the estimate

The $(1,1)$ and $(2,1)$ block trace identities of the resolvent equation are
$$
 \langle WG\rangle_{11}=1+zv-\eta t,\qquad
 \langle WG\rangle_{21}=i\bar z t+i\eta v .
$$
In (6) take the negative of the first weighted expression with $w_0$ and $1/i$ times the second with $w_1$. The terms containing $v$ cancel. The sum is exactly $\mathbb E|P(t)|^{2p}$. If $B=\|P(t)\|_{L^{2p}}$, Hölder gives
$$
 B^{2p}\le C_p\beta(1+B)^{k+1}(B+\lambda(1+B))^{2p-1-k}
 +O_p(n^{-100p}).
$$
Divide by $(1+B)^{2p}$. Either $B/(1+B)\le\lambda$, or the right side is bounded by $C_p\beta (B/(1+B))^{2p-1-k}+O_p(n^{-100p})$. Thus $B=O_p(n^{-\zeta})$ for some $\zeta>0$ independent of $p$ (decrease $\zeta$ if necessary). The subscript on constants here denotes dependence on the fixed moment order.

Markov with arbitrarily large fixed $p$ proves the residual bound with overwhelming probability on any fixed polynomial-sized mesh. For interpolation use the resolvent identity, which gives a Lipschitz bound $C\eta_{\min}^{-2}$ for $t$ in $z,\eta$, and $t\le1/\eta$. A mesh of spacing $n^{-10}$ suffices. Borel–Cantelli proves Lemma 4.

## 4. From the equation to a counting law

For $r=|z|$, let $t_*(r,\eta)$ be the unique positive solution of
$$
 t(t+\eta)+r^2t/(t+\eta)=1 \qquad(\eta>0).
$$
The left side increases strictly from zero to infinity. Extend the solution to $\eta=0$ by $t_*(r,0)=\sqrt{(1-r^2)_+}$. It is continuous, since any limit solves the limiting cubic and the positive solution stays away from zero for $r$ bounded strictly below one. For the last fact, $t(t+\eta)\ge1-r^2$.

Lemma 4 implies $t-t_*=o(1)$ uniformly on its domains. Indeed $t$ stays bounded by the monic cubic. For $\eta$ bounded away from zero use uniqueness. Along sequences with $\eta\to0$ and limiting $r\ge1$ the only nonnegative limiting root is zero. If the limiting $r$ is below one, the other candidate zero is excluded by continuity in $\eta$. For this sequence of $r$'s a fixed sufficiently small positive value of $t$, strictly below the limiting positive root, has polynomial bounded strictly below zero on a fixed small interval $0\le\eta\le\eta_0$. At $\eta_0$ the actual trace is above this value eventually by fixed-scale convergence. It cannot cross that value. This also proves uniformity by taking subsequences.

For any bounded sequence of shifts converging to $z$ and any scales $\delta_n$ in Theorem 1 define
$$
 \nu_n=\frac1{n\delta_n}\sum_j\delta_{s_j/\delta_n}.
$$
For each fixed $v>0$, the integral of $v/(x^2+v^2)$ against $\nu_n$ tends to $\sqrt{(1-|z|^2)_+}$. Here one uses Lemma 4 at a slightly larger exponent still below $\alpha$. These transforms imply vague convergence to constant density $2\sqrt{(1-|z|^2)_+}/\pi$ on $[0,\infty)$. To check uniqueness, weight the measures by $1/(1+x^2)$ and push to $u=1/(1+x^2)$ in $[0,1]$. They have bounded mass. The test functions become $v/(1+(v^2-1)u)$, determining every moment by expansion near $v^2=1$. The stated density has the required transforms by elementary integration. Thus the mass on $[0,1]$ converges, proving (1) by subsequences.

For the potential, differentiate
$$
 L_n(z,\eta)=\frac1{2n}\sum_j \log(s_j^2+\eta^2)
$$
in $\eta$ to obtain $t$. The primitive of $t_*$ normalized to $\log\eta+o(1)$ at infinity is
$$
 L_*(z,\eta)=\tfrac12\log((t_*+\eta)^2+|z|^2)-\tfrac12t_*^2
$$
by substitution. The averaged squared singular value is bounded almost surely on bounded $z$ sets, since
$$
 \frac{\|M\|_{\rm F}^2}{n}
 \le\left(\frac1n\sum_{|d|<n}x_d^2\right)
     \left(\frac1n\sum_{s=2}^{2n}y_s^2\right) \tag{10}
$$
by injectivity of the index pair and the strong law. Here $\|\cdot\|_{\rm F}$ is unnormalized Frobenius norm. Hence $0\le L_n(z,L)-\log L\le O(1/L^2)$ uniformly on compact shift sets. Integrate from a large fixed $L$ down to $\tau$ and then take $L\to\infty$. This gives $L_n(z,\tau)=U(z)+o(1)$ using $L_*(z,0)=U(z)$. Replacing the smooth logarithm by $\log\max(s,\tau)$ changes the average by at most $C\tau t(z,\tau)$, by comparison with $\tau^2/(s^2+\tau^2)$. This proves (2).

## 5. What passes to the unperturbed spectrum

First consider the original finite-variance assumptions without higher moments. Truncate each input at an integer level, recenter and normalize to variance one, starting at a sufficiently large level. For each fixed level the result of Section 4 at fixed $\eta>0$ holds simultaneously on compact shift sets. Applying (10) to the two terms in the difference of the products gives
$$
 \lim_{T\to\infty}\limsup_{n\to\infty}
 n^{-1/2}\|M_n-M_n^{(T)}\|_{\rm F}=0\quad\text{almost surely}.
$$
This uses the strong law at countably many levels and convergence of the standardized truncations in $L^2$. The singular value Hoffman–Wielandt inequality and the Lipschitz bound $1/\eta$ for the smooth logarithm imply $L_n(z,\eta)\to L_*(z,\eta)$ locally uniformly in $z$ for each fixed positive rational $\eta$.

Here are details on the potential argument. For matrices with uniformly bounded normalized squared Frobenius norm, the eigenvalue laws have bounded second moments by Schur triangularization. Thus they are tight. Along any weakly converging subsequence their logarithmic potentials converge in $L^1_{\rm loc}$ to the potential of the limit. Indeed clip the kernel from below at $\log\varepsilon$. The omitted negative part has planar $L^1$ norm at most $2\pi\int_0^\varepsilon t\log(\varepsilon/t)\,dt$ per unit mass. At infinity the logarithm is uniformly integrable by the second moment bound, and on bounded sets the clipped kernel is continuous. This proves the assertion by truncation.

The eigenvalue potential is $n^{-1}\log|\det(M-zI)|$ and is bounded above by $L_n(z,\eta)$. Passing to the limit and then letting rational $\eta$ decrease to zero gives the bound by $U$ almost everywhere, hence everywhere by the submean inequality and continuity of $U$. For every radius $r>1$ the circle average of the limiting potential is
$$
 \int \log\max(r,|w|)\,d\nu(w)\ge\log r.
$$
This is the elementary logarithmic circle mean identity (the singularity on the circle is integrable). The upper bound forces equality and $\nu\{|w|>r\}=0$. Take $r\downarrow1$. Harmonicity outside the closed disk now gives pointwise equality there, and the expansion at infinity gives all the stated moments. This proves Theorem 3.

Under Theorem 1, (2) and the preceding local $L^1$ convergence establish the equivalence with disappearance of (3). Equality of potentials determines the measure by $\Delta\log|z|=2\pi\delta_0$. Even pointwise disappearance almost everywhere would be sufficient, by taking a further subsequence of any locally $L^1$ convergent sequence.

## 6. A perturbation using rectangular factors

We give the details of a separate regularization argument. All constants can be chosen independent of the input laws. For large $n$ put $r=\lceil 8 n^{1-a}\rceil<n$. For the finitely many remaining sizes use the zero perturbation. For a deterministic complex matrix $B$ write
$$
 Q_r(B)=\prod_{j=r+1}^n s_j(B)
$$
with singular values ordered increasingly. Let $U_1,U_2$ be independent real $n$ by $r$ arrays of independent entries, uniform on the grid of $n^{16}$ equally spaced points of $[-1,1]$, and set
$$
 \theta=\frac{\exp(-n^b)}{nr},\qquad E=\theta U_1U_2^{\mathsf T}.
$$
This has the promised norm and rank. For each fixed $B$, with failure probability at most $C n^{-12}$,
$$
 |\det(B+E)|\ \ge\
 \theta^r n^{-28r}\binom nr^{-1} Q_r(B). \tag{11}
$$

To prove this, some $(n-r)$-minor has absolute value at least $Q_r(B)/\binom nr$, by the operator norm of the exterior power, or by summing squares of minors. In the determinant polynomial that minor, up to sign and the factor $\theta^r$, is the coefficient of a particular monomial in $2r$ distinct entries. Take the complementary rows for $U_1$, complementary columns for $U_2$, and match each ordered list in increasing order to factor columns $1,\ldots,r$. This follows by multilinearity, or by the expansion in minors followed by Cauchy–Binet. The polynomial is affine in every individual variable and has total degree at most $2r$, so the coefficient remains fixed after freezing every other variable.

For a complex affine function $at+b$ with $a\ne0$, the event $|at+b|<n^{-14}|a|$ on the grid has probability at most $2n^{-14}+2n^{-16}$. Extract the chosen variables one by one, applying this bound conditionally to the current polynomial compared to its coefficient in the next variable. A zero coefficient imposes no condition for that step. The union bound gives (11).

### A single list for all starting matrices

There is a deterministic list of polynomial length, a power of two, with the following property. For **each** $\|B\|\le n^2$ and a uniform index from the list the lower bound (11) holds with its right side halved, except with probability $O(n^{-4})$, provided $Q_r(B)\ge e^{-n^2}$. The exceptional indices may depend on $B$.

To see this, take a net of mesh $e^{-n^4}$ in Frobenius norm in the indicated operator norm ball, of cardinality at most $\exp(Cn^6)$ by a volume bound. Take $N$ independent copies of $E$, where $n^{18}\le N<2n^{18}$ is a power of two. Hoeffding and a union bound show positive probability that the failure frequency of (11) at every net point is at most $2n^{-4}$. Indeed the exponent in the tail bound is of order $N n^{-8}$. Both $|\det(B+E)|$ and $Q_r(B)$ change by at most $n(n^2+2)^n e^{-n^4}$ between neighboring matrices and net points, by the singular value perturbation bound and telescoping products. This is negligible even after division by $\theta^r n^{-28r}\binom nr^{-1}e^{-n^2}$, proving the assertion. The list may be fixed once $a,b,n$ are specified. This is a bound on fresh randomness and does not give an efficient construction of the list.

### Convergence

Apply either scheme independently of the input to $B=M_n-zI$. Almost surely on a compact shift set, eventually $\|B\|\le n^2$ by (10) and at most $r$ singular values are below $\tau=n^{-a}$ by (1). Thus $Q_r(B)\ge\tau^{n-r}\ge e^{-n^2}$. Further,
$$
 \log Q_r(B)\ \ge\ \sum_j \log\max(s_j(B),\tau)-O(r\log n)
$$
by dropping the first $r$ clipped terms. The loss in (11), even with the additional factor $1/2$, is $O(r n^b+r\log n)=o(n)$. Conditional on the input, the exceptional probabilities for any fixed $z$ are summable. Fubini and Borel–Cantelli give almost surely, for planar almost every $z$,
$$
 \liminf_n\frac1n\log|\det(M_n+E_n-zI)|\ge U(z).
$$
The opposite bound follows by clipping at $\tau$ and using $\|E_n\|/\tau\to0$ in the Lipschitz estimate for the clipped log. Tightness and the potential argument in Section 5 prove almost sure weak convergence. This proves Theorem 2.

The lower bound uses independent choices in the perturbation. An argument simply sending this perturbation to zero at each fixed matrix size loses the factor $\theta^r$. It gives no estimate for the unperturbed deficit (3).
