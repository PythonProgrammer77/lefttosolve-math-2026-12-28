# Random-permutation coordinate descent in dimensions through eight

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Computer-assisted partial results on [Kim, Lee and Yun, Conjecture 4.1](https://arxiv.org/abs/2505.23152). This work has not been independently reviewed. The finite certificates use rational arithmetic.*

## 1. Results and background

Let $A$ be any real symmetric positive definite $n\times n$ matrix with unit diagonal. Write $s=\lambda_{\min}(A)$, so $0<s\le1$. In each epoch take a fresh independent uniform permutation of the coordinates, and, once in this order, replace $x_i$ by $x_i-(Ax)_i$ using the current vector. These are exact coordinate minimizations of $x^TAx/2$. Write $x_K$ for the result after $K$ epochs.

**Theorem 1.** For every $x_0\ne0$,
$$
 \lim_{K\to\infty}\left(\frac{\mathbb E\|x_K\|^2}{\|x_0\|^2}\right)^{1/K}
 \le \max\{(1-1/n)^n,(1-s/n)^{2n}\}                                      \tag{1}
$$
in each of the following ranges.

* $1\le n\le8$, with **no restriction on $s$**.
* $9\le n\le36$ and $0<s\le1/(n+1)$.

These are cases of the exact conjectured inequality. We do not prove that a permutation-invariant matrix is an optimizer. The limit exists for all $n$. We give a self-contained proof of the facts we use about the iteration.

A second result concerns averaging ordered products of projections. Write $\preceq$ for the positive semidefinite order.

**Theorem 2.** For $1\le n\le36$ let $P_1,\ldots,P_n$ be any orthogonal projections on a common finite-dimensional real Hilbert space, of arbitrary ranks. Set $D=\sum_i(I-P_i)$. Then
$$
 \mathbb E_\pi P_{\pi_n}\cdots P_{\pi_1}
 \preceq (I-D/n)(I+D)^{-1}.                                                \tag{2}
$$
The number of projections is bounded here. Their ambient dimension is unrestricted.

Kim, Lee and Yun prove the rate bound on a permutation-invariant class in their Theorem 3.3. See also [Li and Sun, Proposition 4.1](https://arxiv.org/abs/2612.09654) for a general estimate on expected energy with a different constant. We credit the [Left to Solve discussion](https://lefttosolve.com/p/arxiv-2505.23152), particularly @jamesrandolph31-maker's note 2192672 for proposing the first-moment inequality (4) below and recording the orthogonal-matrix identity, and notes 2195753 and 2201309 for earlier low-dimensional work. The limit argument is standard and also appears in the discussion, including @cjct-dev's note 1236753. The approach here uses a transfer between levels of the subset lattice, sum-of-squares certificates for products of projections, and a second-moment estimate that retains both ends of each sweep.

Here is the proof order. Sections 2–4 prove Theorem 1 given two first-moment inequalities. Sections 5–7 prove those inequalities and Theorem 2. Section 8 gives the reproducible certificate checks.

## 2. Sweeps, orthogonality and the rate

For an order $\pi$ write $L_\pi$ for the strictly lower triangular part of $A$ in that order, with entries returned to their original positions. Put
$$
 C=I+A,\quad N_\pi=(I+L_\pi)^{-1},\quad \bar N(A)=\mathbb E N_\pi.
$$
This notation makes sense also for a positive semidefinite $A$ with unit diagonal. Reversing the order transposes $N_\pi$. Writing $d$ for the vector of coordinate decrements gives $d=Ax-L_\pi d$ and hence the sweep matrix $I-N_\pi A$. Also
$$
 N_\pi+N_\pi^T=N_\pi^T C N_\pi,\qquad
 O_\pi=C^{1/2}N_\pi C^{1/2}-I\ \text{ is orthogonal}.                      \tag{3}
$$
Indeed $N_\pi^{-1}+N_\pi^{-T}=C$. Our first input, for $n\le36$, will be
$$
 \bar N(A)\succeq(1+1/n)C^{-1}.                                            \tag{4}
$$

Use the coordinates $z=A^{1/2}x$ and write
$$
 M_\pi=I-A^{1/2}N_\pi A^{1/2}=C^{-1}-B O_\pi B,\qquad
 B=A^{1/2} C^{-1/2},\quad R=B^2=I-C^{-1}.
$$
Under reversal $M_\pi$ becomes its transpose. Thus the operator
$\mathcal T(X)=\mathbb E M_\pi X M_\pi^T$ is self-adjoint on real symmetric matrices with the Frobenius inner product. The expected covariance after $K$ epochs is $\mathcal T^K(z_0z_0^T)$. Its trace is between its Frobenius norm and $\sqrt n$ times that norm by positivity. Equivalence of the two vector norms for fixed $A$ and the spectral theorem now prove existence of the limit in (1), even if the covariance becomes zero. The largest absolute eigenvalue of $\mathcal T$ equals its top eigenvalue. Indeed in an eigenbasis of $X$, the quadratic form is a sum of products of two eigenvalues of $X$ with weights $\mathbb E (M_\pi)_{ij}^2$, so
$|\langle X,\mathcal T X\rangle|\le\langle |X|,\mathcal T |X|\rangle$.

For symmetric $X$ put $K_0=BXB$. Direct expansion gives the following exact identity:
$$
\begin{aligned}
 \|X\|_F^2-\langle X,\mathcal T X\rangle
 &=2\operatorname{tr}\left(A^{1/2}\bar N(A)A^{1/2} X C^{-1} X\right)\\
 &\quad+\tfrac12\mathbb E\|O_\pi K_0-K_0 O_\pi\|_F^2.                     
\end{aligned}\tag{5}
$$
To see it, subtract $\operatorname{tr}(C^{-1}X C^{-1}X)+\operatorname{tr}(K_0^2)$ from $\|X\|_F^2$, leaving $2\operatorname{tr}(R X C^{-1}X)$. The two mixed terms add the contribution of $\mathbb E O_\pi$ to this expression. The remaining difference is the commutator square by orthogonality.

For the second range in Theorem 1, use (4) and discard the square. In an eigenbasis of $A$, the resulting coefficient of $X_{ij}^2$, symmetrized in the two eigenvalues $x,y$, is
$$
 (1+1/n)\frac{x+y}{(1+x)(1+y)}
 \ge 2(1+1/n)\frac{s}{(1+s)^2}.
$$
In fact the fraction is $r_x+r_y-2r_xr_y$ with $r_x=x/(1+x)$. It is at least the average of its two diagonal values, since the difference is $(r_x-r_y)^2$. Here $s\le x,y\le n\le1/s$. For $s\le1/(n+1)$ and $n\ge9$, Taylor's inequality gives
$$
 \frac{1-(1-s/n)^{2n}}{2s}
 \le1-(1-1/(2n))s+\tfrac23s^2
 \le\frac{1+1/n}{(1+s)^2}.
$$
For the last step, multiplication by $(1+s)^2$ gives coefficients $1,1+1/(2n),-1/3+1/n,1/3+1/(2n),2/3$. The terms of degrees two through four have nonpositive sum on this interval. This proves the small-$s$ assertion.

For $n=1$ or $s=1$ the sweep is zero. For $n=2$ each sweep satisfies $\|x'\|_\infty\le(1-s)\|x\|_\infty$, since $|A_{12}|=1-s$. Thus the rate is at most $(1-s)^2\le(1-s/2)^4$.

## 3. The two ends of a sweep

Suppress $\pi$ and write $H=O K_0-K_0 O$. Set
$$
 p=1-s,\quad L=1+(n-1)p,\quad
 w_i=C^{-1/2}e_i,\quad v_i=A w_i,\quad
 \kappa=\frac{1+L-p}{(1+s)(1+L)} .
$$
The eigenvalues of $A$ lie in $[s,L]$ by trace. We have $1/2\le\|w_i\|^2\le\kappa$ by Jensen and the secant bound for $x\mapsto(1+x)^{-1}$ on this interval, since $A_{ii}=1$.

If $i$ is last and $j$ is first, the column $N_\pi e_i=e_i$ and the row $e_j^T N_\pi=e_j^T$ give
$$
 O w_i=v_i,\qquad O^T w_j=v_j.
$$
For $u_i=w_i/\|w_i\|$, counting a column and a row of $H$ with their overlap removed gives
$$
 \|H\|_F^2\ge\|H u_i\|^2+\|H^T u_j\|^2-|u_j^T H u_i|^2.                 \tag{6}
$$
The first two terms have equal expectation by reversal. For the first one use
$$
 \|H u_i\|^2
 \ge \kappa^{-1}\|O K_0 w_i-K_0 v_i\|^2
 \ge \kappa^{-1}\big((1-c)\|K_0 w_i\|^2+(1-1/c)\|K_0 v_i\|^2\big)
$$
for any $c>0$. Importantly the replacement of the denominator precedes the signed lower bound. For the overlap,
$$
 w_j^T H w_i=w_j^T(AK_0-K_0 A)w_i .
$$
The ordered pair $(j,i)$ is uniform among distinct indices. Therefore the contribution of the commutator in (5) is at least
$$
\begin{aligned}
 &\frac1{n\kappa}\operatorname{tr}\big(K_0^2 C^{-1}[(1-c)I+(1-1/c)A^2]\big)\\
 &\hspace{8mm} -\frac{2}{n(n-1)}\|C^{-1/2}(A K_0-K_0 A)C^{-1/2}\|_F^2.     
\end{aligned}\tag{7}
$$
This step uses the full matrix square in (5). Bounding the mean sweep alone would lose this information.

## 4. A first-moment bound by subset size

Take $3\le n\le8$ and $s<1$, and write $A=sI+pG$. Then $G$ is positive semidefinite with unit diagonal. For each $1\le m\le n$ let $S$ be a uniformly random $m$-element subset. Use a hat for embedding a submatrix by zero outside $S$. Put
$$
 F_m=\frac nm\,\mathbb E_S\,\widehat{\bar N(G_{SS})}.
$$
Our second input for $4\le m<n$ is
$$
 F_m\succeq \alpha_m (I+\beta_m G)^{-1},\qquad
 \alpha_m=\frac{mn-1}{m(n-1)},\qquad \beta_m=\frac{m-1}{n-1}.               \tag{8}
$$
For $m=n$ this is (4).

Write $J=G-I$. Expanding the finite inverse series in strictly lower triangular parts shows that $\bar N(G)$ is a sum of path matrices. A path of length $l$ uses $l+1$ distinct labels and contributes the product of its $J$ entries with multiplier $(-1)^l/(l+1)!$, the sign from inversion and the probability of the required order. The term for $l=0$ is $I$. In $F_m$ this is further multiplied by
$\binom{m-1}l/\binom{n-1}l$ by inclusion of those labels. Averaging with $m-1$ binomial of parameters $n-1,p$ replaces this ratio by $p^l$. Hence
$$
 \bar N(A)=\sum_{k=0}^{n-1}\binom{n-1}k s^{n-1-k} p^k F_{k+1}.              \tag{9}
$$
For $k=0,1,2$ the respective formulas are $I$, $I-J/(2(n-1))$ and
$$
 I-\frac{J}{n-1}+\frac{J^2-\operatorname{diag}(J^2)}{3(n-1)(n-2)} .
$$
Every entry of $G$ has modulus at most one, so $\operatorname{diag}(J^2)\preceq(n-1)I$.

Define $f(x)$ for $x=1+p z$, $-1\le z\le n-1$, by replacing $F_{k+1}$ on the right of (9) by
$$
 h_k(z)=
 \begin{cases}
  1-\dfrac{kz}{2(n-1)}
       +{\bf1}_{k=2}\dfrac{z^2-(n-1)}{3(n-1)(n-2)}& k\le2,\\
  \alpha_{k+1}/(1+\beta_{k+1}(z+1))& k\ge3 .
 \end{cases}
$$
This proves $\bar N(A)\succeq f(A)$ by functional calculus, with (4) and (8). In (5) the matrix paired with $\bar N(A)$ is positive semidefinite, so the substitution is valid without a commutation assumption.

Write $h(x)=(1-c)+(1-1/c)x^2$. By (5) and (7) a lower bound on the coefficient of $X_{ij}^2$ in the eigenbasis, after symmetrization, is
$$
\begin{aligned}
 g(x,y)&=\frac{x f(x)}{1+y}+\frac{y f(y)}{1+x}\\
 &\quad+\frac{xy}{(1+x)(1+y)}
 \left[\frac{h(x)/(1+x)+h(y)/(1+y)}{2n\kappa}
 -\frac{2(x-y)^2}{n(n-1)(1+x)(1+y)}\right].                              
\end{aligned}\tag{10}
$$
Here $x,y$ are the corresponding eigenvalues. This follows directly from $(K_0)_{ij}=\sqrt{r_x r_y}X_{ij}$. The scalar checks of Section 8 give, throughout the square $[s,L]^2$,
$$
\begin{array}{c|c|c}
 s & c & \text{lower bound on }g(x,y)\\\hline
 {}[0,\,2/5] & 2 & 1-(1-s/n)^{2n}\\
 {}[2/5,\,13/25] &3&1-(1-s/n)^{2n}\\
 {}[13/25,\,1] &3&1-(1-1/n)^n .
\end{array}
$$
Each row suffices for (1). This completes the deduction of Theorem 1.

## 5. Averaging without replacement by one matrix power

This section derives the finite transfer used in the proof. It applies to arbitrary orthogonal projections on a common real Hilbert space $V$. All spaces in the proof are finite-dimensional.

### Harmonic coordinates on subsets

On an $N$-element set let $\mathcal H_j(N)$ be the space of $V$-valued arrays $h$ on $j$-element subsets such that for every $(j-1)$-set $U$,
$$
 \sum_{i\notin U} h(U\cup\{i\})=0.
$$
Take $\mathcal H_0(N)=V$ and use counting norms on coefficients. Write
$h[S]=\sum_{T\subseteq S,\,|T|=j}h(T)$. On $k$-sets these functions from degrees $0\le j\le\min(k,N-k)$ give an orthogonal decomposition, with
$$
 \sum_{|S|=k}\|h[S]\|^2=\binom{N-2j}{k-j}\|h\|^2.                          \tag{11}
$$

Here are details. Let $U$ also denote the one-level up operator summing over immediate subsets and let $\partial=U^*$ sum over immediate supersets. Counting the terms gives $\partial U-U\partial=(N-2j)I$ at level $j$. In particular $U$ is injective below the middle level. For $h\in\ker\partial$ of degree $j$, induction gives
$\partial U^r h=r(N-2j-r+1)U^{r-1}h$. Since $U^{k-j}h=(k-j)!\,h[\cdot]$, this proves (11), with the raising chain vanishing after level $N-j$. Moving powers of $U$ across an inner product proves orthogonality of different starting degrees. Summing the dimensions $(\binom Nj-\binom N{j-1})\dim V$ up to $\min(k,N-k)$ gives the full dimension.

A marked state at step $k$ consists of the current label $i$ and the set $S$ of $k-1$ earlier labels. Both are uniformly sampled without replacement. Decompose functions of this pair by (11) for each $i$ on the ground set excluding $i$. The marked coefficient space of degree $j$ is
$$
 \mathcal E_j=\bigoplus_{i=1}^n\mathcal H_j([n]\setminus\{i\}),
 \quad 0\le j\le \lfloor(n-1)/2\rfloor ,
$$
where we use a set in place of its size to specify the labels. Normalize all syntheses from coefficients to functions to be isometries for uniform probability on the corresponding states, using (11). Thus at marked step $k$ the raw synthesis is divided by
$\sqrt{\binom{n-1-2j}{k-1-j}/(n\binom{n-1}{k-1})}$ for a present degree $j$. Applying $P_i$ to the value at the mark is an orthogonal projection $Q_j$ on $\mathcal E_j$, independent of $k$. Write $\mathcal W_j=\operatorname{ran}Q_j$.

### Splitting at the mark

Write $\mathcal K_j=\mathcal H_j(n)$. An unmarked $h\in\mathcal K_j$ splits into two marked arrays. For $j\ge1$ put
$$
 b_i(T)=h(T\cup\{i\}),\qquad
 a_i(U)=h(U)+\frac1{n-2j+1}\sum_{\ell\in U} b_i(U\setminus\{\ell\}),
$$
where $|T|=j-1$, $|U|=j$, $i\notin T\cup U$. At $j=0$ use $a_i=h$ and omit $b_i$. The harmonic condition implies that $b_i$ and $a_i$ are harmonic on the reduced set. Indeed the down sum of the restriction of $h$ is $-b_i$, and $\partial U b_i=(n-2j+1)b_i$. Thus $a_i$ is the orthogonal projection of the restriction onto the harmonic subspace. We have
$$
 \sum_i\|b_i\|^2=j\|h\|^2,\qquad
 \sum_i\|a_i\|^2=\left(n-j-\frac j{n-2j+1}\right)\|h\|^2 .
$$
The first count marks one of $j$ elements. The second subtracts the squared norm of the up component from the total squared norm of the restrictions.

Normalize the nonzero maps $h\mapsto a$ and $h\mapsto b$ by these factors to get isometries
$\mathcal K_j\to\mathcal E_j$ and $\mathcal K_j\to\mathcal E_{j-1}$. In each $\mathcal E_j$ their images from degrees $j$ and $j+1$ are orthogonal. Indeed in pairing the first array against a harmonic second array we may drop the up correction, then the sum over possible marks vanishes. We call the two components of a marked vector $a_j\in\mathcal K_j$ and $b_j\in\mathcal K_{j+1}$ by identifying the images with their domains. Keep the remaining orthogonal component $e_j$ as well. For $j=0$ there is no remainder, by dimensions. Missing spaces are always omitted.

### The transition

To pass from step $k$ to $k+1$, first average over the choice of the old mark given the $k$-set of labels used. Then regard that function as depending on the previous set at the new marked state, and project at the new mark. This computes the conditional means of successive products, since given the used set the earlier order is uniform and independent of the next mark.

Before the new projection, this map factors through the unmarked level $k$. For degree $j\ge1$ the two coefficients of the normalized unmarked synthesis, lifted to the old marked state, are
$$
 \left(q,\sqrt{1-q^2}\right),\qquad
 q^2=\frac{j(n-k-j+1)}{(n-2j+1)k}
$$
in the order $(b_{j-1},a_j)$. Lifted to the new marked state they are
$$
 \left(-r,\sqrt{1-r^2}\right),\qquad
 r^2=\frac{j(k-j+1)}{(n-2j+1)(n-k)}.
$$
For verification, before normalization the two evaluations are
$$
 h[S\cup\{i\}]=a_i[S]+\frac{n-k-j+1}{n-2j+1}b_i[S],\quad |S|=k-1,
$$
$$
 h[T]=a_i[T]-\frac{k-j+1}{n-2j+1}b_i[T],\quad |T|=k,\ i\notin T .
$$
These follow by counting the repeated $(j-1)$-subsets. Inserting (11) and the norms above gives $q,r$. At degree zero the coefficient is one. Conditional averaging is the adjoint of lifting, so the transition on this pair is the column of new coefficients times the row of old coefficients.

Multiply the degree-$j$ marked coordinates at step $k$ by
$$
 \gamma_{k,j}=\sqrt{\frac{\binom{k-1}j}{\binom{n-k}j\binom nj}}.
$$
Use this only in the range $j\le\min(k-1,n-k)$. The rescaling commutes with $Q_j$. Substitution in the two-by-two transition gives the **same map at every step**. In the new coordinates the map $R_0$ fixes $a_0$, vanishes on the remainders, and for $1\le j\le\lfloor n/2\rfloor$ acts on $(b_{j-1},a_j)$ by
$$
 \frac1{n-2j+1}
 \begin{pmatrix}
 -j&-(n-j+1)\\ j& n-j+1
 \end{pmatrix}.                                                           \tag{12}
$$
For instance the top left entry is $-rq\gamma_{k+1,j-1}/\gamma_{k,j-1}=-j/(n-2j+1)$. Delete rows and columns for absent components. Put $Q=\bigoplus Q_j$ and $T=Q R_0|_{\oplus\mathcal W_j}$.

We will use matrix elements from degree zero back to degree zero after $l\le n-1$ transitions. The fixed power $T^l$ is valid even at the moving boundaries. A path contributing to such a matrix element changes degree by at most one each step, hence at step $k$ has degree at most $\min(k-1,l+1-k)$. Each contributing unmarked intermediate degree at level $k$ is at most $\min(k,l+1-k)$ because it can increase by at most one from the old mark and must decrease to zero by the end. Thus all needed coefficients are in range. Also $\gamma_{k,0}=1$.

More explicitly, if the initial and terminal marked values are $u_i,v_i'\in\operatorname{ran}P_i$, identify them with vectors $u,v'$ in $\mathcal W_0$ by dividing their arrays by $\sqrt n$. Then
$$
 \langle v',T^l u\rangle
 =\mathbb E\langle v'_{\pi_{l+1}},P_{\pi_{l+1}}\cdots P_{\pi_2} u_{\pi_1}\rangle .    \tag{13}
$$
The middle product is empty at $l=0$. This identity requires no commutation of the projections.

## 6. Two certificate targets

Let $U:\mathcal W_0\to V$ take the $a_0$ component and put $Z=U^*U$. Thus $UU^*=\sum_i P_i/n$. For the first use of (13) take $u_i=P_i x$ and $v_i'=P_i y$, with $l=n-1$. This identifies the product average with $U T^{n-1}U^*$, where $U$ reads degree zero. We certify the quadratic form
$$
 \langle u,T^{n-1}u\rangle\le
 \langle u,(I+n(I-Z))^{-1}u\rangle,\qquad u\in\mathcal W_0.                \tag{14}
$$
Multiplying on the two sides by $U,U^*$ gives (2) since $UU^*=I-D/n$. For $n=1$ (2) is immediate. When $n=2$ the average is $2M^2-M$, $M=(P_1+P_2)/2$, and $2x^2-x\le x/(3-2x)$ for $0\le x\le1$ by $4x(1-x)^2\ge0$. For $3\le n\le36$ use the checks in Section 7.

To deduce (4), first suppose $A$ is positive definite. With $P_i=I-A^{1/2}e_i e_i^T A^{1/2}$ the ordered product is $M_\pi$ by individual coordinate minimization. Now $D=A$ and (2) gives
$$
 A^{1/2}\bar N(A) A^{1/2}
 \succeq I-(I-A/n)(I+A)^{-1}=(1+1/n)A(I+A)^{-1}.
$$
Congruence proves the claim. Apply this result to $(1-\epsilon)A+\epsilon I$ and pass to the limit to include the semidefinite case. The inverses in $\bar N$ are finite polynomials in the strictly lower parts.

For the second use of (13), realize $G$ as the Gram matrix of unit vectors $g_i$, and use $P_i=g_i g_i^T$. Identify $b\in\mathbb R^n$ isometrically with the marked coefficient array $(b_i g_i)_i$ in $\mathcal W_0$. This means taking initial values $\sqrt n\,b_i g_i$ in (13). Now $Z=G/n$ under this identification. For $l\ge0$, the compression of $T^l$ to this space is the distinct-label path matrix of length $l$ divided by $(n-1)(n-2)\cdots(n-l)$, with value $I$ for $l=0$. In fact the product of inner products of consecutive unit vectors gives exactly the path weight, and the initial and terminal normalizations supply a factor of $n$.

Comparing with the expansion preceding (9), we get the quadratic form of $F_m$ from the polynomial
$$
 \Phi_m(T)=\sum_{l=0}^{m-1}\frac{(-1)^l}{l+1}\binom{m-1}l T^l .
$$
Accordingly we certify
$$
 \langle u,\Phi_m(T)u\rangle\ge
 \alpha_m\langle u,(I+n\beta_m Z)^{-1}u\rangle                            \tag{15}
$$
for $4\le m<n\le8$. This gives (8).

## 7. Exact sum-of-squares verification

We spell out the finite certificate so that its verification does not require a semidefinite optimizer. The supplied rational numbers are multipliers of identities, not approximate eigenvalues.

Equip the direct sum of the marked spaces with the signed bilinear form
$$
 [v,w]=\sum_j(-1)^j\binom nj\langle v_j,w_j\rangle .
$$
By (12), $R_0$ is self-adjoint for this form, using $j\binom nj=(n-j+1)\binom n{j-1}$. So is $Q$, hence $T$ is self-adjoint on the projected space for this form.

Take the desired polynomial degree $d=n-1$ in (14) and $d=m-1$ in (15). Put $h=\lfloor d/2\rfloor$, $v(t)=T^t u$ for $0\le t\le h$. Only levels $j\le t$ occur. For a power with exponent $2t$ its quadratic form at $u$ is $[v(t),v(t)]$, and for $2t+1$ the form is $[v(t),R_0 v(t)]$. This uses degree zero of $u$ and the orthogonality of the projection at each level. Introduce $v_0(-1)$ equal to the inverse on the right of (14) or (15) applied to $u$. In (14) take the right side minus the left, in (15) the left minus the right. The preceding formulas make the difference a quadratic form in the components of $v_j(t)$.

For every available $v_j(s')$ add multiples of the following zero forms:
$$
 \langle v_j(s'),v_j(t+1)-(R_0 v(t))_j\rangle=0,\qquad
 0\le t<h,\quad j\le t+1 .
$$
For $t=-1$, $j=0$, the zero form instead is
$$
 \langle v_0(s'),v_0(0)-v_0(-1)\rangle -
 \begin{cases}
 n\langle b_0(s'), b_0(-1)\rangle &\text{in (14)},\\
 n\beta_m\langle a_0(s'),a_0(-1)\rangle &\text{in (15)}.
 \end{cases}
$$
These identities follow from $Q_j v_j(s')=v_j(s')$, $Z=U^*U$, and the lack of a remainder in degree zero.

The file **verify.py** generates exactly these forms. Its order of keys is increasing $j$, then increasing time, starting at $j$ except that level zero starts at $-1$. For each test key $(j,s')$ it takes the transition times $j,\ldots,h-1$, preceded by $-1$ at level zero. For $j>0$ it then includes $t=j-1$, where only the lower neighboring level can contribute to the new level. The multipliers in **certificates.json** use this order. Single keys in the JSON are for (14), pairs for (15).

The resulting form separates into real symmetric coefficient matrices for each $\mathcal K_j$ and each remaining orthogonal space in $\mathcal E_j$. Each coefficient matrix acts identically on every scalar coordinate in that space. An inner product with coefficient $c$ adds $c/2$ to each of the two transposed entries, including both additions if the indices coincide. The verifier proves all these matrices positive semidefinite by exact elimination. A positive pivot splits off a square, a zero pivot requires a vanishing remaining row, and a negative pivot rejects the certificate. This proves (14) and (15). In particular the certificate size is independent of $\dim V$.

## 8. Scalar verification and reproduction

The file **rates.py** checks (10) against the stated table. Write $z=nu-1$, $z'=nv-1$, $x=1+pz$, $y=1+pz'$ for $u,v$ in the unit interval, and parametrize $s$ affinely over each interval in the table. All three parameters are now in $[0,1]$. Let
$$
 D(z)=\prod_{k=3}^{n-1}\left(1+\frac{k}{n-1}(z+1)\right).
$$
Multiply (10) minus the tabulated lower bound by the positive expression
$$
 D(z)D(z')(1+x)^2(1+y)^2(1+L-p).
$$
The code forms this three-variable polynomial by sparse rational arithmetic.

On a unit interval a monomial $t^h$ has Bernstein coefficients $\binom{k}h/\binom{d}h$ in degree $d\ge h$, by the binomial theorem. The tensor product conversion in the verifier uses this formula, clearing positive denominators. Nonnegative coefficients imply a nonnegative polynomial because every Bernstein basis function is nonnegative. If needed, the verifier bisects an interval using repeated neighbor averages, retaining the two boundary sequences of the averaging triangle. This is the standard Bernstein subdivision rule at $1/2$, with powers of two cleared. It follows also by substituting $t/2$ and $(1+t)/2$ in the basis polynomials. Only the last two rows for $n=8$ require subdivision, each into four boxes. This proves the scalar assertions and finishes the proof of Theorem 1.

For reproduction, run **python3 verify.py** with **certificates.json** beside it, then **python3 rates.py**. Both checks use only the Python standard library. The first checks 34 instances of (14) and 10 of (15). The second checks 18 boxes before subdivision. The final lines of **test.log** additionally record numerical comparisons of (12) with direct averaging and of the covariance operator with explicit sweeps. These are independent diagnostics and play no part in the proof.

The restrictions here reflect the available certificates. The extension of (14) to all numbers of projections would in particular give the small-$s$ estimate above without a dimension cutoff. A proof of (1) throughout the complementary range would still be required.
