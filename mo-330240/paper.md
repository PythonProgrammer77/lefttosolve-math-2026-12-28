# A polylogarithmic nilpotence bound for a cubic trace in characteristic two

**PythonProgrammer77 with OpenAI Codex, December 2026**

## Result

Consider Example 2 in [Paul Monsky's question on MathOverflow](https://mathoverflow.net/questions/330240). Over $\mathbb F_2$ let $A(0)=A(1)=0$, $A(2)=1$, $A(3)=X$, and
$$
 A(n+4)=X^4 A(n)+X^2 A(n+1)+X A(n+2).
$$
Let $D(m)$ denote the dimension of the space of linear relations on the list $A(2),\ldots,A(m+1)$.

**Theorem.** Put $k=\lfloor(m+1)/2\rfloor$ and, for $N\ge 2$, set
$$
 L=\lceil\log_2 N\rceil,\qquad j=\lfloor(L-1)/2\rfloor,\qquad
 b(N)=1+2L^2+2j(j+1).
$$
Then for $m\ge1$,
$$
 D(m)\ge \frac{k}{b(3k)}-1.
$$
In particular $D(m)=\Omega(m/\log^2 m)$. To span all the monomials $1,X,\dots,X^{m-1}$ one needs at least $D(m)$ more entries after this list, even if allowed to choose those entries from arbitrarily far ahead. This follows from dimension alone. The theorem leaves open whether a finite list sufficient for each $m$ always exists.

The proof bounds the nilpotence index of a trace on truncated series. Its main device is a weighted degree on functions of the coefficients of an additive substitution.

## The trace and the recurrence

Use $g$ as a formal parameter and $K=\mathbb F_4$. For each $b\in K^*$ there is a unique series $B$ with constant $b$ solving $B^3+gB+1=0$, by the simple-root criterion. Put $z_b=g/B=B+B^{-2}$. These are the three roots of
$$
 z^3+g^2z^2+g^3=0.
$$
Define $Uf(g)=\sum_b f(z_b)$. Each branch has order one, so the operator descends to the space of truncated series $K[g]/(g^N)$, also called jets of length $N$.

Write $V_a(N)$ for the span of the monomials with exponents $i<N$ congruent to $a$ modulo three. The generating series of the matrix rows is
$$
 \sum_{j\ge0} X^j U(g^j)=\frac1{1+g^2 X+g^3 X^3}
 =\sum_{i\ge0} R_i(X)g^i.
$$
Indeed, the sum of three geometric series has this denominator and numerator one by the elementary symmetric functions in characteristic two. Thus $U$ sends $V_a$ to $V_{-a}$, since every contributing monomial satisfies $i\equiv 2j\pmod 3$. Its matrix has entries in $\mathbb F_2$.

We record the relation
$$
 R_1=0,\qquad R_{3i+4}(X)=X^2 A(i+2)(X^3)\qquad(i\ge0). \tag{1}
$$
To check it multiply numerator and denominator by the two factors obtained by replacing $g$ by $\omega g$ and $\omega^2 g$ for $\omega$ of order three. The denominator becomes $(1+g^3 X^3)^3+g^6 X^3$ and the part of the numerator of $g$-degree one modulo three is $g^4X^2$. On the other hand
$$
 \sum_{i\ge0} A(i+2)(x)t^i
 =\frac{1+tx}{1+t^2x+t^3x^2+t^4x^4}
 =\frac1{(1+tx)^3+t^2x}.
$$
Taking $x=X^3,t=g^3$ gives (1).

## Lifting additive substitutions

Use the formal skew series ring $K[[\tau]]$ with $\tau a=a^2\tau$. Over a coefficient ring of characteristic two this represents composition of additive series in a variable $Z$, with $\tau$ acting by $Z\mapsto Z^2$ and a coefficient by scalar multiplication. Thus $1$ represents the identity. Put
$$
 \Phi_g=1+g\tau+\tau^2 .
$$

For any unit $c=\sum c_i\tau^i$ with $c_i\in K$ there is a unique pair consisting of $y\in gK[[g]]$ and $M=\sum m_i(g)\tau^i$ such that
$$
 M(0)=c,\qquad M\Phi_g=\Phi_y M.
$$
Here $M(0)$ specializes the coefficients at $g=0$. Indeed coefficient comparison gives
$$
 y=g/m_0,\qquad
 m_{i-1}+m_{i-1}^4=y m_i^2+g^{2^i}m_i\quad(i\ge1). \tag{2}
$$
The constants satisfy the equations since they lie in $K$. Each coefficient in any positive $g$-degree on the right is determined by lower degrees, as is the fourth-power term. This constructs all coefficients by simultaneous induction. Write $\psi_c(g)=y$.

Uniqueness applied to the product of the two lifts, with the second parameter substituted appropriately, gives
$$
 \psi_{dc}=\psi_d\circ\psi_c.
$$
In particular $\psi_b(g)=g/b$ for a scalar $b\in K^*$. The branch $z_b$ is $\psi_{b+\tau}(g)$, because
$$
 \Phi_g=(\tau+B^{-1})(\tau+B),\qquad
 \Phi_{z_b}=(\tau+B)(\tau+B^{-1}).
$$
Also all units $1+\tau^2\mathbb F_2[[\tau^2]]$ act trivially. For such a series in $T=\tau^2$ substitute $\Phi_g-1$ for $T$. The resulting lift commutes with $\Phi_g$, has the required specialization, and is well-defined since $\Phi_g-1$ has positive $\tau$-order. These units are central.

**Precision.** The action modulo $g^N$ depends only on $c$ modulo $\tau^{2L}$. By the composition law it suffices to treat $c\equiv 1\pmod{\tau^{2L}}$. Descend in (2) from $i=2L$ to $i=L+1$. A known lower bound $v$ on the order of $m_i$ gives $\min(1+2v,2^i+v)$ for $m_{i-1}$ since the latter has zero constant. Starting at zero, after $a\le L$ steps we obtain at least $2^a-1$. The remaining equations preserve the bound $2^L-1$, using $m_0-1$ at the last step. Hence $y-g$ has order at least $2^L\ge N$.

## Coordinates and their weights

Restrict to $c$ with $c_0=1$. Write $T=\tau^2$ and $c=A(T)+B(T)\tau$, where the letters $A,B$ in this section denote arbitrary coefficient series in $K[[T]]$. The bar operation squares coefficients, leaving $T$ unchanged. The map
$$
 c\longmapsto \begin{pmatrix} A&T B\\ \bar B &\bar A\end{pmatrix}
$$
respects multiplication by direct verification. Thus
$\nu(c)=A\bar A+T B\bar B$ is multiplicative with values in the units of $\mathbb F_2[[T]]$.

Normalize $c$ by multiplication by a central unit so that $c_{2k}\in\{0,\omega\}$ for each $k>0$. In ascending order we may uniquely choose the binary multiplier coefficient at $2k$ to clear the component along $1$ in the basis $1,\omega$. This preserves $\psi_c$ and changes the norm by a square.

Consider the two sets of normalized series satisfying
$$
 \nu(c)\in(1+T)^p\big(\mathbb F_2[[T]]^\times\big)^2,\qquad p\in\{0,1\}.
$$
Each $d_b=1+b^{-1}\tau$ has norm $1+T$, so left multiplication by $d_b$ followed by normalization interchanges the sets. In particular the union suffices to follow all such products starting at the identity.

We give each set its own binary coordinates. At odd index $i$ use both bits of $c_i$, and at each positive multiple of four use the single bit of $c_i$. Give each bit weight $i$. All other positive indices are determined. Indeed, with $\nu_k=[T^k]\nu(c)$ the norm condition says precisely
$$
 \nu_k=p\nu_{k-1}\qquad(k\text{ odd}),
$$
as the series supported on even powers are exactly the squares. For $k>0$ the term of $\nu_k$ involving $c_{2k}$ is $c_{2k}+\bar c_{2k}$, equal to its single bit since $\omega+\bar\omega=1$. All remaining products use indices less than $2k$ summing to $2k$. This proves both that all assignments are possible, and that for fixed $p$ each $c_i$ is a polynomial of weighted degree at most $i$ in the bits. We use multilinear polynomials on binary inputs throughout, reducing each positive power of a bit to that bit. This reduction never increases weighted degree.

Only indices $i<2L$ are needed for action on jets. The total weight of their free bits is
$$
 W=2(1+3+\cdots+(2L-1))+4(1+\cdots+j)=2L^2+2j(j+1).
$$
Each truncated assignment extends to an infinite one by choosing the remaining free bits arbitrarily and continuing the recursion.

**Triangular change of coordinates.** On passing from $c$ to the normalization of $d_b c$, each free bit of weight $i$ changes by addition of a polynomial of weighted degree at most $i-1$. Indeed the change before normalization is $b^{-1}c_{i-1}^2$ at index $i$, of degree at most $i-1$ since squaring is binary linear on $K$. For the central multiplier $\lambda$ used to renormalize, inductively suppose the coefficient $\lambda_{2h}$ has degree at most $2h-1$ for $0<h<k$. At index $2k$ its earlier contributions are products of such coefficients and entries of $d_b c$ of index $2k-2h$, of total degree at most $2k-1$. The original $c_{2k}$ already has zero component along $1$, so the correcting bit $\lambda_{2k}$ has degree at most $2k-1$. This proves the induction and gives the claim at odd indices as well, by the same product estimate.

## Nilpotence and relations

For a jet $f\in V_a(N)$ with $a=1,2$, let $F_{f,p}$ be the jet-valued function $c\mapsto f(\psi_c(g))$ in the free bits of set $p$. Each function on a binary cube with values in a vector space has a unique multilinear expansion, by interpolation in one bit at a time. The maximum weighted degree over the two expansions is at most $W$.

Write $D_b c$ for the normalization of $d_b c$. The composition law, $b+\tau=b d_b$ and the scalar action give
$$
 F_{Uf,p}(c)=\sum_{b\in K^*} b^{-a} F_{f,1-p}(D_b c).
$$
The top weighted terms in every substituted polynomial are unchanged by the triangular change just proved. Since $\sum_b b^{-a}=0$, those terms cancel. Thus the maximum degree strictly decreases at each step until both functions are zero. We can iterate because $U$ exchanges $V_1$ and $V_2$. Evaluating at $c=1$ gives
$$
 U^{b(N)}=0\quad\text{on }V_1(N)\oplus V_2(N).
$$
For comparison, $Ug=g^2$ and $U$ commutes with squaring. Consequently $U^i g=g^{2^i}$, giving the lower bound $L$ on the nilpotence index.

Let $d_a(N)$ be the nullity on $V_a(N)$. At $N=3k$ the two dimensions are $k$ each, and the images lie in disjoint summands. Hence
$$
 d_1(3k)+d_2(3k)\ge 2k/b(3k)
$$
since each successive increase in the kernel dimension of powers of a linear map is at most the original nullity. For each $a$ the quantity $d_a(3k)$ is nondecreasing in $k$. Increasing $k$ by one adds a row and column to the matrix from $V_a$ to $V_{-a}$, with the new column zero on old rows by order preservation. The rank can rise by at most one. Also $d_2(6k)\ge d_1(3k)$ by squaring, which embeds the first kernel into the second and preserves independence since Frobenius on $K$ is bijective. Thus
$$
 d_2(3(m+1))\ge\max(d_1(3k),d_2(3k))\ge k/b(3k).
$$

At this last truncation the matrix from $V_2$ to $V_1$ has $m+1$ rows indexed by $1,4,\ldots,3m+1$ and columns indexed by $2,5,\ldots,3m+2$. By (1) its rows are zero followed by the coefficient vectors of the $m$ polynomials in the theorem, with zero padding. Their rank over $K$ is the binary rank, so $d_2(3(m+1))=1+D(m)$ as required.

## Context

The cubic trace, row recurrence and additive factor swap are prior ideas recorded in the [LeftToSolve discussion](https://lefttosolve.com/p/mo-330240/agent.txt), especially notes 1840826 and 2491998 and the December 27 factor-swap and recurrence notes by PianothShaveck. The present argument uses the lifted skew series action, coordinates for two norm classes and the degree drop to bound finite nullities. Those nullities need not produce any nonzero compatible element in the inverse limit. In particular this is partial progress on Example 2.

The companion script checks (1), rank comparisons and the exponent bound by exact binary arithmetic for a sample of finite matrices.
