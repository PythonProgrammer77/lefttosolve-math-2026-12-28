# Short chords and invisible pairs in Jordan regions

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed partial answer to Joseph O'Rourke's [MathOverflow question 261700](https://mathoverflow.net/questions/261700). Awaiting independent review.*

## 1. Result

For the closed region $S$ enclosed by a rectifiable Jordan curve let $A,L$ be area and perimeter. Put
$$
 r=\frac{4\pi A}{L^2},\qquad
 P=r\,\Pr([x,y]\not\subset S)
$$
for independent uniform points $x,y$ of $S$.

**Theorem.** For every such region
$$
 P<0.2899 .
$$
Consequently the supremum is in $[1/4,0.2899]$. The conjectured sharp upper bound $1/4$ remains open here.

For the lower bound take two unit disks with centers on the horizontal axis at $(\pm c,0)$, $0<c<1$, and their union. As $c\uparrow1$ the perimeter tends to $4\pi$ and the area to $2\pi$. Almost every pair in different limiting disks has a segment missing the point of tangency and hence an exterior point. Pairs interior to one limiting disk are eventually visible. Dominated convergence gives the lower bound, the figure-eight limit proposed by Gerhard Paseman in the source discussion.

Start from the component chord calculation of RGerhardt-Pressmind [2], which gives $P\le 3/\pi^2$. We show that a large score forces short chords near the convex hull, and also limits the diameter. The short chords consume most of the third moment available above its tangent-line estimate. For the remaining long chords we use the fact that a line must have multiple components to contribute any invisible pairs.

## 2. Chords and normalizations

Use unoriented lines with normal angle $\theta\in[0,\pi)$ and signed offset $p$, with measure $d\theta\,dp$. For each such line take all positive-length component intervals of $S$ on it. The integral of their count is at most $L$. Indeed the rectifiable boundary has a finite intersection with almost every line by Crofton's formula, and each component interval uses two distinct boundary intersections. The count is measurable, for instance by testing containment of rational subintervals in the closed slices. The length of the intersection in each direction integrates to $A$ by Fubini.

Set
$$
 m=\pi A/L=rL/4.
$$
Use the component measure divided by $L$, padding by mass at zero to total one if necessary, and let $X$ be the component length divided by $m$. Write $B$ for the fraction of ordered pairs that are visible. Then
$$
 \mathbb E X=1,\qquad M=\mathbb E X^3=\frac{3BA^2}{Lm^3}
 =\frac{12B}{\pi^2r},\qquad P=r-\frac{\pi^2}{12}r^2 M.
 \tag{1}
$$
To see the third moment, pass from two plane points to their common line and their signed positions along it. The Jacobian is the absolute difference of those positions, by differentiation. The integral on the square of an interval of length $\ell$ is $\ell^3/3$. A pair is visible exactly when its points are in the same component interval, apart from null cases. In particular the formula also counts correctly any segment touching the boundary but staying in the region.

Use coordinates measured in units of $m$ on each line and let $I$ be the integral of the absolute position difference over ordered pairs from distinct component intervals, in those units. Then
$$
 \frac{1}{L}\int I\,dp\,d\theta=\frac{(1-B)A^2}{Lm^3}
 =\frac{4P}{\pi^2 r^2}.
 \tag{2}
$$

Suppose henceforth that $P\ge a=0.2899$. Jensen gives $M\ge1$, so (1) implies
$$
 0.47<r<0.74,\qquad M\le\frac{3}{\pi^2a}.
 \tag{3}
$$
The second inequality follows by maximizing the quadratic in $r$ at fixed $M$.

Let $K$ be the convex hull of $S$, with perimeter $hL$, and write $w(\theta)$ for its width in the normal direction. By Cauchy's perimeter formula $\int_0^\pi w=hL$. Connectedness gives an important fact. For every direction, every line at offset strictly between the two supporting offsets meets the interior of $S$, since the projection of that connected open interior is the full open interval. Thus the number $N$ of components is at least one on those lines. In particular $h\le1$ and
$$
 \frac1L\int (N-1)_+\,dp\,d\theta\le1-h .
 \tag{4}
$$

## 3. A diameter constraint

Let $D$ be the diameter and $q=\pi D/L$. We claim $q<1.24$. For each direction put $b_\theta=\pi\int N\,dp/L$. Then $\pi\int\sum X_i\,dp/L=1$, with $X_i$ the actual normalized component lengths on the line. Taking angles relative to a diameter,
$$
 b_\theta\ge\pi w(\theta)/L\ge q|\cos\theta|.
$$
The directional mean of the cubes with this same scaling is at least $b_\theta^{-2}$ by Jensen. Therefore, for any $c>0$,
$$
 M\ge3c^2-2c^3+\frac1\pi\int_0^\pi
 (b_\theta^{-2}-3c^2+2c^3 b_\theta)\,d\theta .
$$
Here the directional count averages to at most one. The integrand is nonnegative and increases for $b_\theta\ge1/c$. Take $c=1.13$, $u=0.75$, $q_0=1.24$. Since $q_0\cos u>1/c$, if $q\ge q_0$ we obtain by integrating just over angles within $u$ of the diameter modulo $\pi$,
$$
 M\ge3c^2-2c^3+\frac2\pi
 \left(\frac{\tan u}{q_0^2}-3c^2u+2c^3q_0\sin u\right)
 >1.0544>\frac3{\pi^2a}.
$$
This contradicts (3). In particular
$$
 D/m\le d/r,\qquad d=1.59.
 \tag{5}
$$

## 4. The short-chord estimate

Let $H(\theta)$ denote the support function of $K$ and fix $s>0$. If a line of angle $\theta$ and offset $p$ contains a chord of $K$ of length at least $sm$, its endpoint projections onto the two normals at $\theta\pm\beta$ imply
$$
 2p\cos\beta+sm\sin\beta\le H(\theta+\beta)+H(\theta-\beta)
$$
for $0<\beta<\pi/2$. Use opposite endpoints in the two support tests. The same holds for $-p$ and opposite normals. Thus, provided $\min_\theta w(\theta)\ge sm\sin\beta$, the total offset length in this direction admitting such long chords is at most
$$
 \frac{w(\theta+\beta)+w(\theta-\beta)-2sm\sin\beta}{2\cos\beta}.
$$
The width condition ensures that the displayed bound is nonnegative even when there are no such chords. Subtract this quantity from $w(\theta)$. Every remaining line through the interior of $K$ has at least one component of $S$ and every such component is shorter than $sm$. Integrating, using the $\pi$-periodicity of widths, gives
$$
 \Pr(X<s)\ge h(1-\sec\beta)+\frac{\pi r s}{4}\tan\beta .
 \tag{6}
$$

Use $t=1.04$ and choose an auxiliary parameter $z>0$ with
$$
 \sin\beta=\pi r s/(4z),\qquad 0<s\le t .
$$
For admissibility it suffices that $\pi r t/(4z)<1$ and $\pi r t^2/(4z)\le2/\pi$. Indeed $A\le w(\theta)D$ and $D\le L/2$ by the two boundary arcs between a diametral pair, so $\min w\ge2m/\pi$. Now (6) reads
$$
 \Pr(X<s)\ge z(1-\cos\beta)-(h-z)(\sec\beta-1).
 \tag{7}
$$
Let
$$
 E=\mathbb E[(X-t)_+^2(X+2t)] .
$$
The exact tangent expansion of the cubic at $t$, integrating the remainder on $X<t$ by layers, gives
$$
 M=3t^2-2t^3+E+\int_0^t 3(t^2-s^2)\Pr(X<s)\,ds .
$$
Using $1-\sqrt{1-y}\ge y/2+y^2/8+y^3/16$ for $0\le y\le1$ in (7) now yields
$$
 M\ge G(r,z)+E-(h-z)_+\,J(r,z),
 \tag{8}
$$
where $b=(\pi/(4z))^2$ and
$$
 \begin{split}
 G(r,z)&=3t^2-2t^3+z\left(\frac{bt^5r^2}{5}+
 \frac{3b^2t^7r^4}{140}+\frac{b^3t^9r^6}{168}\right),\\
 J(r,z)&=2t^3\left((1-br^2t^2)^{-1/2}-1\right).
 \end{split}
$$

Write $U_z(r)=r-\pi^2 r^2 G(r,z)/12$, a concave polynomial on the positive ray. First take $z=1$, admissible throughout (3). Since $h\le1$, (1) gives $a\le U_1(r)$. We have
$$
 U_1(0.52)<0.28950,\quad U_1'(0.52)>0,\qquad
 U_1(0.60)<0.28894,\quad U_1'(0.60)<0 .
$$
This forces $0.52<r<0.60$.

Now take $z=0.915$, admissible on this smaller interval. Here $J(r,z)<1/2$. Also $U_z(0.55284)<0.289753$ and $|U_z'(0.55284)|<0.000018$. The supporting tangent therefore gives $U_z(r)<a$ throughout. By (1) we must have $M<G(r,z)$. Substituting into (8) proves
$$
 h>0.915,\qquad E<(h-0.915)/2 .
 \tag{9}
$$

## 5. Multiple components

We bound the contribution of an individual line to (2). With $C=1.35$ we claim
$$
 I\le \frac{C}{r^2}(N-1)_++6\sum_i(X_i-t)_+^2(X_i+2t).
 \tag{10}
$$
This is immediate if $N\le1$. Put $D_0=d/r$, an upper bound on the normalized span by (5). If $N\ge3$, fill the gaps and assign each filled point to an adjacent interval, making $N$ consecutive intervals. The original cross contributions remain. The full integral minus the within-interval integrals is at most $D_0^3(1-1/N^2)/3$ by convexity of the cube. Dividing by $N-1$ gives at most $4D_0^3/27<C/r^2$ since $r>0.52$.

For $N=2$ write $x=(X_1+X_2)/2$. The midpoint separation is at most $D_0-x$, hence
$$
 I\le 2(D_0-x)X_1 X_2\le 2(D_0-x)x^2 .
$$
The function $f(x)=(x-t)_+^2(x+2t)$ is convex for $x\ge0$. It suffices to bound $2(D_0-x)x^2-12f(x)$ by $C/r^2$. For $x\le t$ the maximum is at $t$, since $2D_0>3t$. For $x\ge t$ expand about $t$ and discard the nonpositive cubic term. Maximizing the remaining quadratic gives at most
$$
 2(D_0-t)t^2+\frac{t^2(4D_0-6t)^2}{4(42t-2D_0)} .
$$
Multiply by $r^2$. The first term increases up to $r=0.60$ on our interval, and the second decreases. Their sum is bounded by
$$
 2t^2(0.60d-t\cdot0.60^2)
 +\frac{t^2(4d-6t\cdot0.52)^2}{4(42t-2d/0.52)}
 <1.324<C.
$$
This proves (10).

Integrate (10) and use (2), (4), (9). We obtain
$$
 \frac{4a}{\pi^2}\le\frac{4P}{\pi^2}
 \le C(1-h)+6r^2E
 \le C(1-0.915)=0.11475 ,
$$
since $6r^2/2<C$. But $4a/\pi^2>0.1174$. This contradiction proves the theorem. $\square$

## Checks and sources

The companion **verify.py** checks the numerical inequalities using Arb balls at 144 bits in python-flint 0.9.0. All finite decimals in the argument are rational constants. The only transcendental functions needed for the check are trigonometric functions of the single angle $0.75$ and the constant $\pi$. The tangent tests exploit concavity and require no sampling of regions or of the parameter $r$.

1. Joseph O'Rourke, [Shape that balances isoperimetric ratio with invisibility](https://mathoverflow.net/questions/261700), and the comments of Gerhard Paseman.
2. RGerhardt-Pressmind, [Left to Solve, mo-261700](https://lefttosolve.com/p/mo-261700), note 1207644, for the component chord identity and the bound $3/\pi^2$.
