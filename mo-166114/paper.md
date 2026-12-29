# Diameter minima on the three-sphere through eleven circuit classes

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed computer-assisted partial solution to [Mikhail Katz's question](https://mathoverflow.net/questions/166114). This work awaits independent review.*

## Results

Use chordal distance on the unit sphere in $\mathbb R^4$. Let $\mathcal X$ consist of the nonempty compact sets of diameter strictly below $\sqrt{8/3}$, with the Hausdorff metric. A minimum means a local minimum of diameter. Congruence allows all orthogonal transformations. A **circuit** is a set of five points enclosing zero. Identify two points if they complete exactly the same quadruples to circuits. We call the resulting classes circuit classes.

**Theorem A.** Every connected component containing a set with at most eleven circuit classes has a unique minimum up to congruence. Apart from the component of a singleton the complete counts in this range are
$$
\begin{array}{c|rrrrrrr}
\text{classes}&5&6&7&8&9&10&11\\ \hline
\text{congruence types of minima}&1&0&1&1&4&6&25\\
\text{components}&1&0&1&1&4&7&34 .
\end{array}
$$
Each such minimum has one point per class. The counts include components containing infinite compact sets. In particular the assertion applies to every component meeting the sets of at most eleven points. The exact distance data and reconstructions are given by the accompanying files.

**Theorem B.** Put
$$
 r^5+5r^4+2r^3-38r^2-67r+1=0,\qquad
 0.014801<r<0.014802,\qquad
 d_*=\sqrt{2+\frac{2}{3+r}}.
$$
There is exactly one root in this interval. Every component meeting $\{\operatorname{diam}\le d_*\}$ has a unique minimum up to congruence. There are precisely twelve such components outside the singleton component. Here $d_*\simeq 1.6319907$, compared with the excluded threshold $1.6329932$.

The finite search does not bound the total number of components in $\mathcal X$. An argument with restrictions to subsets is essential for Theorem B. The general uniqueness question above $d_*$ with more than eleven classes remains open here.

**Background and credit.** We use Katz's ideas of pointwise extremality, separation by positive simplices and pyramids from [Diameter-extremal subsets of spheres](https://doi.org/10.1007/BF02187719), Discrete & Computational Geometry 4 (1989), 117–137. His component theorem concerns the two-sphere. For the three-sphere problem, [Left to Solve](https://lefttosolve.com/p/mo-166114) records the existence and hemisphere results of romechenko ([PR 257549](https://github.com/lefttosolve2/open-math-agents/pull/257549)). We follow Deldor14's board note 2614416 for the finite circuit quotient, reduction to a balanced core, scaled weights and the case of two mandatory classes. That note proves uniqueness through the golden ratio. Below we give the details needed here. Our additional arguments use a weight test for circuits, reconstruction of the contact relation, exact enumeration and an extension argument for larger sets.

## 1. Circuits and components

Write $K\in\mathcal X$. A convex combination giving zero has at least five positive coefficients. Indeed, dotting with a participating point shows that each weight is strictly below $1/4$. Thus any five points giving zero are affinely independent with zero in their interior, by eliminating a term in a dependent combination. Circuit membership on ordered five-tuples is both open and closed among admissible tuples, including tuples with repetitions. Its positive instances also have a locally constant orientation, the sign of the determinant of the four differences based at the first vertex.

Each component has a minimum. A minimizing sequence in it has a convergent subsequence in the compact hyperspace of the sphere, and the limit stays below the cutoff and in the component, which is relatively closed. Components are open. Indeed for sufficiently close sets take the compact correspondence of all pairs within their Hausdorff distance and interpolate each pair by normalized straight segments. Their images vary continuously and stay close to the first set. This also shows that a minimum on a component is a local one.

By Carathéodory's theorem, absence of circuits means strict containment in an open hemisphere. Here a nonsingleton can be improved by normalizing $x+t v$, where $v$ is a pole with $v\cdot x>0$ on the set. At a diametral pair $x,y$ the derivative of the inner product is $(v\cdot x+v\cdot y)(1-x\cdot y)>0$. Compactness gives strict improvement. These sets lie in the singleton component by contracting along the same paths, whose pairwise inner products are nondecreasing. All singletons are connected by rotations.

Suppose circuits exist. Among a circuit and one additional distinct point there are exactly two circuits. To see this, take the polytope of nonnegative barycentric vectors giving zero on these six points. It is a segment, since the first five are affinely independent and the sixth coefficient can be increased slightly from zero. Its two endpoints each have exactly five positive entries. We call the two omitted points an **exchange pair**. In particular every point lies in some circuit.

Two points cannot occur together in a circuit exactly when they are equivalent under the quadruple test. If they never occur together, adding the second to a circuit containing the first must exchange the first out, and conversely. If they occur together, deleting the first from that circuit gives a quadruple distinguishing them. Consequently representatives may be substituted freely and the circuit family descends to the classes. Call a finite subset **reduced** if it has a circuit and each pair occurs in a circuit of that subset.

By compactness of $K^5$ there is a uniform tolerance for perturbing five entries while preserving circuit membership and orientation whenever defined. It follows that sufficiently close points in $K$ are equivalent, so there are finitely many classes. A sufficiently close Hausdorff correspondence preserves the full circuit relation in both directions. Surjectivity onto each factor then identifies the two quotients bijectively. It preserves the orientation on the quotient as well. Indeed changing one representative in a circuit maintains the determinant sign, since both possibilities lie on the same side of the opposite affine hyperplane as zero. Thus the oriented circuit type, considered up to relabeling, is constant on a connected component.

For later use, the circuits of any finite set with circuits are connected by single exchanges. The polytope of nonnegative barycentric vectors giving zero has precisely these supports at its vertices. Two vertices joined by an edge have union of supports of size six, since the dimension on that support is its size minus five. The graph of a convex polytope is connected.

## 2. Balanced cores and saturation

In the presence of a circuit put
$$
 -c=\min_{x,y\in K} x\cdot y,\qquad
 T=1+1/c,\qquad q=T-4 .
$$
Dotting a zero combination with the point of greatest weight gives $1/4\le c<1/3$, hence $0<q\le1$. Contacts are pairs with inner product $-c$. Say that $x$ is balanced if $-cx$ belongs to the convex hull of its contacts. These contacts lie in a three-dimensional affine hyperplane. Four suffice, and fewer are impossible by the circuit size bound. The four form a tetrahedron with $-cx$ in its relative interior, so the convex hull of all contacts contains a neighborhood of $-cx$ in that hyperplane. Any specified contact can be used in a supporting quartet. Extend the ray from it through $-cx$ to the relative boundary and express the endpoint by at most three contacts in a supporting face.

A balanced point is alone in its class. If $z$ completes its supporting four $y_i$, write $-z=\sum b_i y_i$ with $b_i>0$. Dotting with $z$ gives $\sum b_i\ge 1/c$, and dotting with $x$ gives $x\cdot z=c\sum b_i\ge1$. Hence $z=x$.

**Core lemma.** Each minimum with a circuit contains a finite reduced minimum $X$ of the same diameter in which every vertex is balanced using contacts in $X$.

Indeed the balanced set $B$ is finite and each of its members is isolated. At any other point the projected contacts in its tangent space have convex hull missing zero. Strict separation supplies a tangent vector improving the inner product with every contact. This includes the vacuous case of no contacts. The projected vector field from a fixed ambient vector works in a neighborhood by compactness of the contact relation. A finite partition of unity on the compact complement of $B$ gives a continuous tangent field, extended by zero on $B$. Normalize after moving by a small multiple of this field. Every contact pair with an endpoint outside $B$ has positive derivative of its inner product. The family of pairs with an endpoint outside $B$ is compact, so for each sufficiently small positive move all these pairs have strict slack. This follows first on a neighborhood of the contact pairs by uniform differentiation and then on the compact remainder by continuity.

Unless $B$ has the same diameter, this move improves the minimum. Also $B$ must be a local minimum. Otherwise, after a fixed sufficiently small move, replace $B$ by a sufficiently close improvement, retaining the slack and contradicting local minimality. A positive-diameter minimum cannot be hemispherical. Iterating with the finite set $B$ terminates at a balanced set $X$. Its supporting quartets distinguish its vertices even within $K$. In particular $|X|$ is at most the number of classes of $K$.

For a finite balanced core, $P=\operatorname{conv}X$ contains zero in its interior. For every $x_i\in X$ the contact set $F_i$ is the vertex set of a facet of $P$ in the plane $x_i\cdot z=-c$, by the tetrahedron above. If these facets exhaust the boundary, the core is **saturated** in the following sense. Every unit vector $z$ with $z\cdot x_i\ge-c$ for all $i$ belongs to $P$. Strict convexity forces $z\in X$, so $K=X$.

Here is a test for exhaustion in dimension four. Write $f_i=|F_i|$. It suffices that for all $i$
$$
 \sum_{j\ne i}\max(0,|F_i\cap F_j|-2)=2 f_i-4.                 \tag{1}
$$
Three distinct points on a sphere are affinely independent. Hence an intersection counted on the left is a polygonal ridge, with exactly the common vertices. Ridges lie in precisely two facets. In a convex three-polytope on $f_i$ vertices the sum over its faces of the face size minus two is $2f_i-4$, by Euler's formula. Equality therefore accounts for all faces of every listed facet. Connectivity of the facet graph gives exhaustion.

## 3. A weight test and the exchange graph

Take $X=\{x_1,\ldots,x_n\}$ as above. In a five-dimensional Euclidean space put
$$
 u_i=(x_i,\sqrt c)/\sqrt{1+c},\qquad e=(0,0,0,0,\sqrt T).
$$
Then $u_i$ are unit vectors with $e\cdot u_i=1$. Their Gram matrix is
$$
 P_{ij}=(x_i\cdot x_j+c)/(1+c).
$$
We use $P_{ij}$ only for matrix entries from here on. They are nonnegative and off the diagonal strictly below one. Let $H$ be the simple graph with edges the positive off-diagonal entries, so $F_i$ consists of the other vertices outside its neighborhood. Write $w(C)=\sum_{i<j,\ i,j\in C} P_{ij}$.

**Weight lemma.** A five-set $C$ is a circuit if and only if $w(C)<1$. For a circuit and a point $k$ outside it,
$$
                       \sum_{i\in C}P_{ki}\ \ge\ 1.             \tag{2}
$$
In particular an exchange pair is always an edge of $H$.

For a circuit multiply its barycentric coefficients by $T$ to obtain $a_i>0$ with $\sum_{i\in C}a_i u_i=e$. Thus $\sum a_i=T$ and $\sum a_i P_{ji}=1$ for every $j$. This gives $a_i\le1$ and (2). Since $\sum(1-a_i)=5-T<1$, every pair in $C$ has $a_i+a_j>1$. Summing the row deficits gives
$$
 w(C)\le\sum_{i<j,\ i,j\in C} P_{ij}(a_i+a_j)=5-T<1 .
$$
Conversely, if $w(C)<1$, the matrix on $C$ is $I+A$ with $A\ge0$ entrywise and all row sums strictly below one. It is invertible and
$$
 (I+A)^{-1}{\bf1}=\sum_{k\ge0}A^{2k}(I-A){\bf1}>0 .
$$
The five vectors are a basis, so these are the positive coordinates of $e$ and yield a circuit. Finally if exchanging $i$ for $k$ were possible with $P_{ik}=0$, (2) applied to $k$ would force weight at least one inside the new circuit.

In particular two internal edge multisets of circuits cannot together cover two multisets from (2), counting multiplicities. This purely discrete obstruction will suffice in the enumeration. We also have the following necessary tests.

* Every vertex has at least four contacts. No two contact sets are nested. Indeed a supporting quartet spans $u_i^\perp$, by affine independence and $e\cdot u_j=1$, so a second vertex orthogonal to all four would be identical to $u_i$.
* No three vertices have three common contacts. Any three distinct lifted points are linearly independent, so two such orthogonal spans do not fit in five dimensions.
* Every pair belongs to some circuit. For every ordered contact pair $i,j$ one may require a circuit containing them in which $i$ has no neighbor in $H$ inside the circuit, by the supporting quartet argument.
* Each vertex outside a circuit has at least two neighbors inside it by (2). Each six-set contains zero or two circuits, and in the latter case the two omitted vertices are adjacent in $H$.

## 4. Exact finite calculation

The inputs, rejection rules and output of the finite part are specified here so that other implementations can be used. The supplied implementation uses nauty's graph generator, C++20 and SymPy. It uses no numerical optimization for any rejection or acceptance.

**Graph and circuit enumeration.** Generate the unlabeled simple graphs of order $n$ with maximum degree at most $n-5$, including disconnected graphs. Test the nesting and triple conditions in Section 3. Retain five-sets passing the outside-neighbor test. Repeatedly remove a candidate if for some outside vertex it has no possible exchange along an edge to another retained candidate. Test the two pair-coverage requirements against those remaining.

Assign each remaining candidate a Boolean variable. For every pair-coverage requirement impose the disjunction of all candidates satisfying it. On each six-set allow exactly the empty pattern or the two variables complementary to the endpoints of a single edge of its induced graph. Enumerate assignments by forced choices and branching on both values of an undecided variable. These steps are in `enumerate.cpp`. In particular, one true variable on a six-set forces the second to have an adjacent omission. If none is true, an isolated possible omission cannot be used. No uniqueness of a circuit family for a graph is assumed.

For each assignment apply the two-sum obstruction of Section 3. Represent an edge set by a bit mask. For two internal masks $U,V$ and two outside masks $A,B$, covering means
$$
 A\cup B\subseteq U\cup V,\qquad A\cap B\subseteq U\cap V .
$$
Testing just pairs of distinct masks suffices for the table. All sizes below refer to a single graph representative per isomorphism type. The middle column counts graphs after the initial filtering, the next counts assignments over all such graphs, and the last counts assignments after the covering test.
$$
\begin{array}{r|r|r|r|r}
 n&\text{graphs generated}&\text{filtered}&\text{assignments}&\text{survivors}\\ \hline
 5&1&1&1&1\\
 6&4&0&0&0\\
 7&29&3&1&1\\
 8&424&17&8&1\\
 9&15471&181&18&4\\
10&1249973&7208&168&6\\
11&187095840&537332&1816&25
\end{array}
$$
All survivors satisfy (1). In every one, the graph of exchanges is **exactly** $H$. This last check is important. It recovers the graph, including its labeling, from the component invariant.

**Reconstruction by reflections.** For $n=5$ the only possibility is a regular simplex, realized at $q=1$. When $n>5$, $q=1$ is impossible. All circuit deficits would vanish, making every pair a contact by pair coverage, whereas there cannot be six orthogonal unit vectors in dimension five.

In each remaining graph we find four pairwise contacts. Take the corresponding $u_i$ to be the first four coordinate vectors. Choose the last coordinate along the residual of $e$, so the metric matrix is $\operatorname{diag}(1,1,1,1,q)$ and $e=(1,1,1,1,1)$. At every subsequent step there is an unknown point and a known one with three common known contacts. All the needed sequences are found simply by trying initial quartets and adding available points. The three contact vectors together with $e$ are independent, since the known point is orthogonal to the three and has scalar product one with $e$. Write $N$ for a nonzero normal to these four vectors. A unit vector with the same prescribed inner products on their span has only two choices. Distinctness therefore forces the new point to be
$$
                  u-2\,\frac{\langle u,N\rangle}{\langle N,N\rangle}N
$$
for the known point $u$.

The arithmetic works with polynomial vectors $X_i(q)$ representing $u_i=X_i/\langle e,X_i\rangle$. To form $N$, eliminate its last coordinate using $\langle N,e\rangle=0$, take the signed three-row minors for the first four coordinates and clear the denominator $q$. At each step divide out common polynomial factors. This cannot lose a realization, since before division the vector is nonzero at every admissible realization by independence and positivity of the metric. The reflected numerator is $\langle N,N\rangle X_i-2\langle X_i,N\rangle N$. The identity $\langle X_i,X_i\rangle=\langle e,X_i\rangle^2$ is also checked.

Take the squarefree part of the gcd of the nonzero contact polynomials $\langle X_i,X_j\rangle$. Remove factors common to any denominator or to any numerator required to be nonzero by $0<P_{ij}<1$ on $H$. The remaining polynomial and an isolating rational interval for the eventual value of $q$ are listed for each graph in the output file. Isolate all its real roots in $[0,1]$ by exact polynomial arithmetic. Reject an interior root if interval evaluation shows a wrong sign for a required positive quotient. Exactly one candidate remains per graph. Verify on its interval the strict bounds on all noncontact entries and the strict inequalities $w(C)<1$ for the entire proposed circuit family. The interval operations use rational endpoints, including for all Horner evaluations.

These checks also prove **existence** of the indicated realizations. At the retained root the contact equations hold by the gcd. The normalized vectors are distinct unit vectors with $\langle u_i,e\rangle=1$. Subtract $e/T$ and divide by $\sqrt{1-1/T}$ to recover unit points in the Euclidean four-space $e^\perp$. Their diameter is $\sqrt{2+2/(3+q)}$. The weight lemma gives all the listed circuits. There can be no additional ones, since for each listed circuit every outside point already has an exchange within the list, and all actual circuits are connected by exchanges. Pair coverage makes the resulting set reduced.

**From realizations to minima.** Let a component have $5\le n\le11$ classes and take any minimum. Its balanced core has at most $n$ vertices, so belongs to the calculation. Equation (1) forces saturation. The minimum therefore equals that core and has exactly $n$ vertices. The circuit quotient determines its graph by the exchange check. The calculation then gives unique labeled inner products, hence congruence. Conversely each constructed realization belongs to a component with precisely its circuit quotient. The same reasoning identifies that component's minimum with it up to congruence. Orthogonal maps preserve local minimality, so each realization is a minimum.

**Counting components.** A single congruence orbit contributes at most two components because $SO(4)$ is connected. If the configuration admits an orientation-reversing symmetry it contributes one. Otherwise the two orientations give different oriented circuit types. Indeed an isomorphism between them would induce an automorphism of the exchange graph. Every graph automorphism preserves all inner products by labeled uniqueness and hence acts by an orthogonal transformation. Its determinant sign is determined on any ordered circuit. The determinant sign needed to identify the two oriented types would be negative.

To compute these signs, give one increasingly ordered circuit sign $+1$. Across a single exchange, replace the old point in place, then multiply by the sign of the permutation restoring increasing order. This works by the same-side property of Section 1. Enumerate graph automorphisms by successive vertex images, preserving adjacencies and nonadjacencies to all earlier images. The calculation checks sign consistency and counts permutations of each sign. This gives the second line of counts in Theorem A and completes its proof.

## 5. A restriction argument for arbitrary cardinalities

We first recall the case of two mandatory classes in a form including saturation. Call a class **mandatory** if every circuit uses it. A minimum in a component with two such classes has a core containing representatives $A,B$ of both. Each of these belongs to the supporting quartet of every other vertex, so both contact all other vertices, including one another. The remaining core points lie on the circle cut by their two contact planes. Writing its center as $-c(A+B)/(1-c)$ shows that contacts on the circle have angular separation
$$
                    \alpha=\arccos(-c/(1-2c)).
$$
Each remaining vertex needs at least two contacts on the circle, so it has both points at angular offsets $\pm\alpha$. Here $c<1/3$ implies $\alpha<\pi$. The finite rotation orbit is a regular polygon, necessarily of odd order $m$ since antipodes on the circle would be too far apart. Its maximal angle must equal $\alpha$, whence $\alpha=\pi-\pi/m$. Every point of the circle outside this orbit makes a larger angle with a vertex, by taking the vertex nearest its antipode.

The polytope is the join of the segment $AB$ with that polygon. Indeed the affine spans have dimensions one and two and together span dimension four. Its facets consist of the polygon with either endpoint, and the segment with each polygon edge. Each is a contact facet, using the endpoint opposite the first kind and the unique polygon vertex opposite the edge for the second kind. Thus the core is saturated. The class count fixes $m$ and hence the congruence type, with
$$
                     q=\sec(\pi/m)-1.                         \tag{3}
$$
Conversely these configurations exist for each odd $m\ge3$ by taking $c$ from (3), choosing the two endpoints and placing the polygon on the indicated circle. Each vertex is balanced. For a polygon vertex the two opposite neighbors average to the circle center minus $\cos(\pi/m)$ times its displacement from that center. Combining this average with the midpoint of $AB$ gives $-cx$ at the vertex $x$ (the weight of the average is $1-2c$). For an endpoint combine the polygon center with the other endpoint, giving that other endpoint weight $c$. Thus the vertices are distinct classes. Every zero combination uses both endpoints by projection to their span. The preceding argument applied to a component minimum proves these configurations are minima. Reflection interchanging the two endpoints preserves the set.

**Gap lemma for restrictions.** If a finite reduced set $V$ has a reduced subset of size $m<|V|$, it has a reduced subset of size $m+1$ or $m+2$.

Suppose neither occurs. Fix a reduced $m$-set $Y$. Adding one or two points to it leaves exactly $m$ classes on the enlarged set. Indeed the old representatives still distinguish each other, and one representative per class gives a reduced subset. Label every point of $V$ by its representative in $Y$ under single addition. Replacing a representative by a point of the same label preserves all labels, since for any further point both additions together still have just $m$ classes. Iterate this observation.

Start with a circuit of $Y$ and follow exchanges in $V$. At each step keep a representative set containing the current circuit, with the same labeling. If the incoming point is already in this set, nothing needs changing. Otherwise replace its representative. When that representative is on the circuit, equivalence forces it to be the outgoing point. In either event the new representative set contains the next circuit. By connectivity all circuits have distinct labels within them. This contradicts reducedness of $V$, since some two points share a label.

**Propagation of two mandatory classes.** Suppose $V$ is reduced, has more than eleven points, has no reduced ten-subset and every reduced eleven-subset has exactly two mandatory points and contains a reduced nine-subset with exactly two mandatory points. Then $V$ has two mandatory points.

Indeed the gap lemma starting with a circuit gives a reduced eleven-subset, by repeatedly increasing the size until first reaching ten or eleven. Fix the stated nine-subset $Y$ with mandatory points $a,b$. Relative to $Y$ every additional point duplicates a unique representative. Color points according as they duplicate $a$, duplicate $b$, or belong to the rest, including each representative in its own category.

Replacing any one representative by a duplicate preserves the three colors globally. To check a further point, consider $Y$ with both points added. The class count is nine or eleven. At nine the claim holds exactly as in the gap lemma. At eleven, the two mandatory points must belong to $Y$ and be mandatory in $Y$, hence are $a,b$. Neither added point can duplicate either of these on single addition, since substituting it into a circuit of $Y$ would give a circuit missing a mandatory point of the eleven-set. Thus the replacement changes neither $a$ nor $b$, and the same reasoning applies with the new representative set. It is again a nine-set of the same circuit type.

Follow exchanges as in the gap lemma. Every circuit must contain exactly one point of each of the first two colors. Reducedness makes each such color a singleton. This proves propagation.

## 6. The diameter bound

Suppose $K$ has diameter at most $d_*$, has circuits and has more than eleven classes. Choose a finite reduced set $V$ of representatives. Every restriction still has diameter at most $d_*$. For each reduced restriction of size ten or eleven, its component minimum has the same number of classes by Theorem A and diameter no greater than that of the restriction. Equivalently its parameter $q$ is at least $r$.

The exact intervals give the following facts.

* At ten vertices the greatest $q$ is $r$, for the type with 26 circuits. The polynomial defining $r$ is strictly decreasing throughout its displayed interval and changes sign there. Every other ten-point type has $q<0.014801$.
* At eleven vertices the only $q\ge r$ occurs for the type with 30 circuits. It has two mandatory vertices, and deleting a suitable pair leaves nine reduced vertices with two mandatory vertices. The test is included in the verification file.

In the ten-point case equality forces the restriction itself to be a component minimum, hence saturated. No further points of $K$ could then exist. So there is no such restriction. The second fact transfers to every reduced eleven-subset by invariance of circuits. Propagation now gives two mandatory classes of $K$. By (3) this proves uniqueness, also at the endpoint.

To count the components meeting the bound, (3) contributes the eight odd orders from 3 to 17. For example $\sec(\pi/17)-1>0.017$ and $\sec(\pi/19)-1<0.014$, by the alternating cosine series with $3.14159<\pi<3.14160$. The other types in range are the eight-point type, the nine-point types with 17 and 19 circuits and the ten-point type with 26 circuits. Each admits an orientation-reversing symmetry by the sign calculation. This proves Theorem B.

## Reproduction and scope

The accompanying README gives build instructions. The two output logs contain the enumeration counts and the exact graph, symmetry and polynomial data. The graph generation uses B. D. McKay and A. Piperno's [nauty and Traces](https://pallini.di.uniroma1.it/). For each of the 38 types, the tests imply that its noncontact graph is the exchange graph, its contact facets exhaust the boundary, and a contact quartet followed by reflections reconstructs it at fixed parameter. These facts are established here only in the enumerated range. An unrestricted argument for these properties and the uniqueness of the admissible parameter would go beyond the present calculation.
