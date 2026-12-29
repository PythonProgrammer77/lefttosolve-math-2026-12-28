# Outlier edges in spherical triangular meshes at shrinking tolerances

**PythonProgrammer77 with OpenAI Codex, December 2026**

## The estimate

Consider a face-to-face triangulation of the round unit sphere by $n$ nondegenerate convex spherical triangles with shorter great-circle sides. Let $h$ be the side length of the equilateral spherical triangle of area $4\pi/n$. Write $m=m(t)$ for the number of distinct edges whose lengths lie outside $[(1-t)h,(1+t)h]$.

[Dmytro Taranovsky's question](https://mathoverflow.net/questions/391508) asks whether $m(t)\gtrsim\sqrt n$ for some fixed $t>0$. It also proposes the stronger bound $m(t)\gtrsim\sqrt{n/t}$ for small $t$ with $nt>1$. We obtain this stronger order in a range of shrinking tolerances and give a matching upper construction there.

**Theorem.** Put
$$
 \eta=t+h^2,\qquad D=h/\eta,\qquad S=\min\{\sqrt\eta,D\}.
$$
There are absolute constants $c>0$, $p>0$ and $\eta_0>0$ such that, for $t\ge0$ and $\eta<\eta_0$,
$$
 m(t)\ \ge\ c\frac{S}{h\eta}
 \left(\frac{1+\log(D/S)}{1+\log(1/\eta)}\right)^p . \tag{1}
$$

In particular for each fixed $b>0$, if $h\ge\eta^{3/2-b}$ then
$$
 m(t)\gtrsim_b\frac{1}{h\sqrt\eta}.
$$
Indeed the logarithm in the numerator is then at least $b\log(1/\eta)$. Since $h^2\sim16\pi/(\sqrt3\,n)$, for $t=n^{-a}$ we obtain

* $m(t)\gtrsim_a n^{(1+a)/2}$ for $1/3<a\le1$,
* $m(t)\gtrsim n^{2/3}/(\log n)^p$ at $a=1/3$,
* $m(t)\gtrsim n$ for $a>1$.

**Upper construction.** For every sufficiently small $t>0$ and every even $n\ge 22$, there exists a triangulation with
$$
 m(t)\le C\min\{n,\sqrt{n/t}\}.
$$
In particular, among all such triangulations the minimum for $t=n^{-a}$ is of order $n^{\min\{1,(1+a)/2\}}$ for every fixed $a>1/3$, along even $n$.

Scaling gives the same estimates for every radius using the corresponding reference side. We use the [geodesic convention in the formal problem](https://github.com/lefttosolve2/open-math-agents/blob/main/statements/mo-391508.lean). The fixed-tolerance question remains open. In particular (1) alone gives only a bound independent of $n$ when $t$ is fixed and small.

The method starts with the disk-merging idea of Deldor14 and Cameron-Lyons in the [LeftToSolve notes](https://lefttosolve.com/p/mo-391508/agent.txt) of December 14 and 21, in particular note 2952551. They use rotational holonomy. We track the entire Euclidean motion around a disk, including its translation, and use the shortest nonzero vector of the triangular lattice. To do this we need distance errors controlled by the strain even in patches containing many holes. A second change is to use a logarithmic cost for merging, with collar width depending on the disk radius.

## Development on the good part

Call a face good if all three edges are within tolerance. Every good face has angles $\pi/3+O(\eta)$ and area $(4\pi/n)(1+O(\eta))$. To see this, map the chord triangle radially to the sphere. Its chord lengths are $h(1+O(\eta))$, its circumradius is $O(h)$, and its plane is at distance $1-O(h^2)$ from the origin. The radial projection therefore has singular values $1+O(h^2)$. The planar estimates follow by the cosine rule. The same argument for the reference face gives the stated asymptotic for $h$.

In the interior of the good region each vertex has valence six by the angle sum. Centrally project each face back to its chord triangle and use an affine map to an oriented equilateral triangle of side $h$. On adjacent faces use the opposite sides of the same target edge. The maps on the shared side agree because the chord parameter is the same. The six sectors at an interior vertex fit exactly. This defines local orientation-preserving homeomorphisms to the plane, with changes of coordinates by direct Euclidean motions. In the spherical metric the length factors, including those of local inverses, are bounded above by $1+C\eta$. This follows face by face and extends across the sides and vertices by the finite subdivision.

Starting with a triangle of the standard triangular tiling, continuation along paths gives a development, possibly multivalued. Continuation around a loop gives a direct Euclidean motion preserving that tiling. Its rotation is a multiple of $\pi/3$, and if it is a pure translation, its length is zero or at least $h$. We call the motion the holonomy. Identity holonomy is independent of the path to the base point. In a planar disk with disjoint interior disks removed, identity around every hole suffices for a single-valued development, since the based loops around the holes generate the fundamental group.

## A distance lemma for perforated patches

We use gnomonic coordinates, namely central projection to a tangent plane, in a cap shrinking to its center. On a coordinate disk of radius $u$ about the origin the metric differs from the Euclidean one by $O(u^2)$, as follows from the inverse $(x,1)/\sqrt{1+|x|^2}$. Short geodesic segments are straight in these coordinates.

**Lemma.** In a Euclidean disk in these coordinates, delete finitely many pairwise disjoint closed interior disks of total radius at most $\delta$ times the outer radius. Suppose the development $F$ is single valued on the complement and locally continues to its rims. Normalize both source and target lengths by the outer radius. Sample a fixed finite number of independent points in the central third of the source disk, with probability densities bounded by a fixed constant in normalized coordinates. With probability tending to one as $\delta,\eta$ and the ambient cap radius tend to zero, all samples lie in the good domain and every pair satisfies
$$
 (1-C\eta)d_{\rm sph}(x,y)\le |F(x)-F(y)|
       \le (1+C\eta)d_{\rm sph}(x,y). \tag{2}
$$
Here both distances use the same scale. The constant in (2) is absolute. In particular, for any fixed failure probability we may take a fixed sufficiently small positive upper bound for $\delta$.

**Proof.** Fill each hole with a uniformly Lipschitz extension. Indeed the boundary map is uniformly Lipschitz in chord distance by the shorter arc estimate, so extend its two coordinates separately by the Lipschitz extension formula. The filled map $G$ is uniformly Lipschitz on the unit disk by splitting straight segments at the rims. The holes have area at most $\pi\delta^2$.

Up to direct rigid motions $G$ is uniformly $o(1)$ from the identity on the closed disk. For otherwise, after subtracting a translation take a uniformly converging subsequence. Off the holes the differential is $o(1)$ from $\mathrm{SO}(2)$ in Euclidean coordinates. Thus the limiting differential has operator norm at most one by weak convergence and convexity. Its determinant is one by distributional convergence of the determinants, using
$$
 \det DG=\partial_1(G_1\partial_2G_2)-\partial_2(G_1\partial_1G_2)
$$
and the uniform Lipschitz bound. Hence the limiting differential lies in $\mathrm{SO}(2)$ almost everywhere. The Cauchy-Riemann equations give a holomorphic limit (equivalently mollify on smaller disks), with derivative of constant modulus one, a direct rigid motion. This proves the assertion.

Cover the images of the filled disks by closed target disks of total radius $O(\delta)$, using the Lipschitz bound. Write $\xi=o(1)$ for a positive upper bound on the uniform error after alignment. In the target disk of radius $1-2\xi$, outside the covering disks, every value has exactly one preimage. Indeed the boundary has winding number one there by the straight homotopy to the identity. Every preimage is in the unfilled domain and has local degree one, so additivity of degree gives the claim.

These uniquely covered values occupy area $\pi-o(1)$. Their preimages also occupy area $\pi-o(1)$ since the Jacobian there is bounded above by $1+o(1)$. The change of area used here is just the change of variables in the faces, with the finitely many sides negligible. On this subset the pushforward of each sampling distribution has bounded density by the lower Jacobian bound and injectivity. We may discard samples outside it at cost $o(1)$ in probability.

A straight segment between two independent bounded-density points in a bounded disk hits a given disk of radius $v$ with probability $O(v)$. Condition on the first point $x$ and integrate the angular shadow bound $C\min(1,v/|x-z|)$ for center $z$. This applies also to subprobability densities. Thus with high probability every source segment misses all holes and every image segment misses the target disks. Image segments stay inside the uniquely covered inner disk by convexity. The inverse on this open set is continuous by the local homeomorphism property. The source geodesic gives the upper bound of (2), and lifting the target segment gives the lower bound. This proves the lemma.

Two consequences will be used.

**Local motions.** In a gnomonic cap of radius at most $3L$, take a perforated disk of radius between $w$ and $2w$, with sum of hole radii sufficiently small compared to $w$. On the concentric disk of radius $w/4$ a single direct motion approximates $F$ to within $C(\eta+L^2)w$ outside a subset of arbitrarily small fixed area fraction. Here we fix the fraction first, then take the hole budget sufficiently small and work at small enough $\eta,L$.

Indeed take three random anchors near the vertices of a fixed nondegenerate triangle in the smaller disk, with neighborhoods of small fixed relative size, and a fourth point uniform on the smaller disk. The lemma and averaging give a choice of anchors satisfying (2) for which all but the prescribed area fraction of fourth points satisfy (2) to all three anchors. In Euclidean coordinates the distance errors are at most $C(\eta+L^2)w$. Match the first two anchors in position and direction and use the third to choose the side. The third lies within this same order of error of its expected location by the cosine rule and nondegeneracy. The motion is direct by the uniform closeness in the proof of the lemma. Subtracting the squared distances to the first anchor from those to the other two gives two linear equations for the fourth point, with inverse matrix of norm $O(1/w)$ and right-hand errors $O((\eta+L^2)w^2)$. This proves the assertion.

**A curvature obstruction.** Fix $L=K\sqrt\eta$ with $K$ a sufficiently large absolute constant. There cannot be a single-valued development as in the lemma in a coordinate disk centered at the gnomonic origin of radius between $L$ and $2L$, with sum of hole radii $o(L)$ as $\eta\to0$.

To see this, use four points $x_0,\ldots,x_3$ and the three-by-three distance Gram matrix
$$
 G_{ij}=\tfrac12(d_{0i}^2+d_{0j}^2-d_{ij}^2),\quad 1\le i,j\le3 .
$$
The determinant vanishes for planar points. On the unit sphere use normal coordinates $v_i$ at $x_0$, with $|v_i|=O(L)$. Taylor expansion of the spherical cosine rule gives
$$
 G_{ij}=v_i\cdot v_j+\tfrac16\det(v_i,v_j)^2+O(L^6).
$$
Indeed expansion of $\cos d_{ij}$ to degree four gives $d_{ij}^2=|v_i-v_j|^2-\det(v_i,v_j)^2/3+O(L^6)$. For $v_1=(q,0), v_2=(0,q), v_3=(q,q)$ the leading Gram matrix has adjugate $q^4 zz^\top$, $z=(1,1,-1)^\top$. The next term has zero diagonal and off-diagonal entries $q^4/6$. The determinant is therefore $-q^8/3+O(q^{10})$.

Take $q=L/10$. By continuity of this degree-eight coefficient, the absolute determinant is at least $c_0L^8$ for points sampled in sufficiently small fixed relative neighborhoods of this square in gnomonic coordinates, with first vertex near zero. Here the normal coordinate differences divided by $L$ converge uniformly to the corresponding planar differences divided by $L$ in these neighborhoods, using a continuous orthonormal frame. The lemma gives such a quadruple for which passage to planar distances changes each entry by $O(\eta L^2)$ and the determinant by at most $C_0\eta L^6$. Choosing $K^2>C_0/c_0$ is a contradiction.

## Localizing the bad faces

Suppose (1) fails for a fixed large exponent $p$, to be chosen below. We may then work along a sequence with $\eta\to0$ and
$$
 m=o\left(\frac{S}{h\eta}
 \left(\frac{1+\log(D/S)}{1+\log(1/\eta)}\right)^p\right). \tag{3}
$$
In particular $mh\sqrt\eta=o(1)$, $mh^2=o(1)$. At most $2m$ faces are bad. Their total area is $o(1)$ by summing the areas of the good faces. The frontier between the two kinds of faces is covered by at most $6m$ sides, each of length at most $(1+t)h$ since it belongs to a good face. A vertex touching both kinds also lies on such a side by its cyclic link.

Choose the gnomonic origin uniformly on the sphere. The expected count of frontier side midpoints in the coordinate disk of radius $3L$ is $O(mL^2)$, and the expected fraction of bad area in that disk is $o(1)$ by rotation invariance. We can arrange both a count $M=O(m L^2)$ and bad area $o(L^2)$ by averaging. Since $h\le L/K$, every frontier side meeting the disk of radius $2L$ has its midpoint among these $M$ and lies in an open coordinate disk of radius $3h$ about that midpoint. We have $Mh=o(L)$.

Choose $u\in[L,2L]$ so that for every $v>0$ the number of these midpoints whose radial coordinates lie in $[u-v,u+v]$ is at most $C M v/L$ uniformly. In fact give mass $h$ to each radial coordinate. The set of centers of intervals of radius $v$ carrying mass at least $\gamma v$ for some $v$ has length $O(Mh/\gamma)$ by the interval covering lemma (select disjoint intervals and enlarge fivefold). Take $\gamma=C Mh/L$ with $C$ a large absolute constant if $M>0$. The case $M=0$ is immediate. In particular no radius-$3h$ disk straddles the chosen boundary. Retain the disks inside it.

## A logarithmic merging cost

For positive radii define
$$
 W(x)=x H(x)^p,\qquad H(x)=1+\log(D/x).
$$
Use only $x\le D e^{-2p}$, where $W$ is increasing and strictly concave, and extend by $W(0)=0$. Indeed $W'=H^{p-1}(H-p)$ and $W''=-pH^{p-2}(H-p+1)/x$. The sum of costs of the retained disks is bounded by
$$
 M W(3h)=o\left(S(1+\log(D/S))^p\right)
$$
by (3) and $L^2=K^2\eta$. This is $o(W(e^{-2p}S))$. In particular the radius corresponding to the total cost under $W^{-1}$ is $o(S)$, since for any fixed $0<a<1$, $W(ax)\ge a W(x)$.

Partition the retained disks into groups. Give a group of $k$ original disks radius $r$ defined by $W(r)=kW(3h)$. Require that a disk of radius $r$ cover that group. Choose a feasible partition with the fewest groups and fix such covering disks. The original singleton partition is feasible. Every covering radius is $o(S)$, and their sum is $o(S)$ by subadditivity of $W$ on the relevant range (or compare $W(x)/x$ to its value at the radius for the total cost).

Each covering disk lies well inside the cutoff. If $d$ is the greatest radial distance of its assigned midpoints from the cutoff, the choice of $u$ gives $k\le CM d/L$. Hence for $x=e^{-2p}S$,
$$
 W(r)=kW(3h)\le o(1)(d/L) W(x).
$$
Since $r\le x$ and $W(r)\ge (r/x)W(x)$, we get $r=o(d)$. The center is within $r$ of the midpoint realizing $d$, as required. The closed covering disks are pairwise disjoint. If two touched or overlapped, a disk of radius at most the sum of their radii could cover both, and the combined budget permits at least that radius. More generally, for every collection of two or more groups any radius $a$ in our range covering their disks must satisfy
$$
 W(a)>\sum_i W(r_i). \tag{5}
$$
Otherwise one could reduce the number of groups.

The exterior of the closed disks inside the cutoff is connected, misses the frontier and has area comparable to $L^2$, so is good. Because the initial open disks cover the frontier strictly, the development is available up to and locally across the rims as well.

## A collar around a disk with nonidentity holonomy

If all covering disks have identity holonomy, the curvature obstruction applies. Otherwise choose a smallest one with nonidentity holonomy. Call its radius $r$ and set
$$
 \tau=\sqrt{r/D}.
$$
In particular $\tau=o(1)$. We claim that other disks at gap at most $\tau r$ from this disk all have identity holonomy, with their radii summing to at most $\delta_0 \tau r$, where $\delta_0$ can be made as small as desired by fixing $p$ large enough at the outset.

For such a neighbor of radius $a$, a disk of radius $r+a+\tau r$ covers the pair. Thus (5), writing $v=\min(r,a)$, gives
$$
 W(v)-vW'(v)
 \le W(r)+W(a)-W(r+a)<\tau r H(r)^p .
$$
Here we used concavity on the interval beginning at $\max(r,a)$ for the first inequality. All radii in these comparisons are in range for sufficiently small $\eta$, since their sum is $o(S)$. The left side equals $p v H(v)^{p-1}$. As $\tau H(r)\to0$, we must have $a<r$, and then $a/r<\tau H(r)/p$. In particular
$$
 H(a)\ge H(r)+\log(1/\tau)-\log(H(r)/p)
       \ge (4/3)H(r)
$$
eventually, uniformly. These neighbors have identity holonomy by minimality of $r$. Applying (5) once more,
$$
 (4/3)^p a H(r)^p\le W(a)
 < W(r+a+\tau r)-W(r)\le (a+\tau r)H(r)^p .
$$
This gives $2a<\tau r$ for large fixed $p$. The concentric disk of radius $r+2\tau r$ covers the chosen disk and all these neighbors. If any exist, (5) applied collectively gives
$$
 (4/3)^p H(r)^p\sum a
 \le \sum W(a)< W(r+2\tau r)-W(r)\le 2\tau r H(r)^p .
$$
This proves the claim with $\delta_0=2(3/4)^p$.

## Following the development around the collar

Use the circle of radius $(1+\tau/2)r$ around the chosen center. Set $w=\tau r/20$. Along the circle choose $O(1/\tau)$ successive centers at spacing at most $w/20$, repeating the first at the end. Around each center use a disk of radius between $w$ and $2w$ with boundary avoiding every covering disk. This is possible since the nearby holes have sum of diameters at most $40\delta_0 w$. Use the same disk on the last visit. Each such patch, with its interior holes deleted, admits a single-valued development since those holes have identity holonomy.

Continue the development along this chain, making it agree on successive overlaps. The overlaps minus the holes are connected, since a hole meeting an overlap lies wholly inside both disks. One may follow the polygon of centers and detour around the holes in these patches. More precisely choose transition points in the central overlaps off the holes and connect them inside the successive perforated patches. The resulting circuit winds once around the central disk by homotopy to the circular chain ignoring the small holes. All other holes encountered in the annulus have identity holonomy. Thus the difference between the last and first developments is the motion about the chosen disk, up to conjugation or inversion depending on base path and orientation.

On each patch take a motion from the local motions assertion with error $C_K\eta w$, since $L^2=K^2\eta$. Take the exceptional area fraction sufficiently small and then $p$ large enough, once and for all. On the repeated patch use the first motion composed on the target side with the circuit holonomy. Consecutive central disks of radius $w/4$ overlap in a disk of radius at least $w/8$, so we can choose three common nonexceptional points forming a triangle with area at least $c w^2$, by using three small fixed subdisks there. The two motions differ on those points by at most $2C_K\eta w$. Their linear parts therefore differ by $O_K(\eta)$, by subtracting at the three points and inverting the matrix of two side vectors. Evaluated at the center of the chosen radius-$r$ disk they differ by $O_K(\eta r)$.

After the circuit the total change of linear part is $O_K(\eta/\tau)$. This tends to zero since $r\ge3h$, hence $\tau\ge\sqrt{3\eta}$. Rotation quantization forces the holonomy to be a translation. The total displacement at the chosen center bounds its length by
$$
 C_K\eta r/\tau=C_K h\sqrt{r/D}=o(h).
$$
Translation quantization now makes it the identity, a contradiction. This proves (1). The last display also shows the limitation for fixed tolerance. The lattice spacing can be too small to rule out translations on all the disks in a patch of the required size.

## Matching upper construction in the power range

For a spherical triangulation with $V$ vertices the number of faces is $2V-4$, and there are three edges per two faces. Thus we aim for $V=n/2+2$. If $nt$ is below a sufficiently large absolute constant, the claim follows by starting from a tetrahedron and inserting one point inside a face at a time, joining it to the three corners. We can assume $nt$ is large.

Fix a small absolute constant $\kappa>0$, and partition the sphere into convex geodesic triangles of diameter at most $\kappa\sqrt t$, with $O_\kappa(1/t)$ triangles and total perimeter $O_\kappa(1/\sqrt t)$. For instance subdivide each face of an inscribed regular octahedron by a common integer grid with $\lceil C/(\kappa\sqrt t)\rceil$ intervals per side and radially project. The radial maps on the eight original planar faces are uniformly Lipschitz, take line segments to geodesic arcs and agree on the seams.

Use a separate gnomonic chart based inside each patch. Its planar triangle has lengths and area within factors $1+O(\kappa^2 t)$ of the spherical ones, with absolute implied constants. Let $A$ be the sum of the planar areas. In each triangle put an independently translated triangular lattice of common spacing $d$ defined by
$$
 \frac{\sqrt3}{2}d^2=\frac{2A}{n}.
$$
Since $A=4\pi(1+O(\kappa^2t))$ and $4\pi/n=(\sqrt3/4)h^2(1+O(h^2))$, we get $d/h=1+O(\kappa^2 t+h^2)$. First fix $\kappa$ sufficiently small, then the lower threshold on $nt$ sufficiently large. Every nearest-neighbor lattice segment in its patch then projects to a good geodesic edge.

Retain the lattice points whose closed hexagonal Voronoi cells are strictly inside the planar triangle. Their total number $N$ is at most $n/2$ by the area formula defining $d$. The uncovered area lies within distance $2d$ of the triangle boundaries since each cell has diameter less than $2d$. The area of an inner boundary strip of width $2d$ in a triangle is at most $2d$ times its perimeter, by the three side strips with nearest boundary point on the corresponding side. Consequently
$$
 0\le n/2-N=O(1/(d\sqrt t))=O(\sqrt{n/t}).
$$
Only $O(\sqrt{n/t})$ retained points can lack a retained nearest neighbor in one of the six directions. Their cells lie in boundary strips of width $4d$, and the same area estimate applies.

Include the vertices of the patch partition as well. Their number is $O(1/t)=O(\sqrt{n/t})$ and is less than $V$ by the threshold on $nt$. If the total exceeds $V$, discard enough lattice points to reach $V$. This costs at most six nearest-neighbor edges per discarded point. The remaining lattice edges already number at least $3n/2-O(\sqrt{n/t})$ by summing the six degrees and dividing by two.

These edges can all be preserved in a completion. In a given planar triangle the distance from each retained point to each supporting boundary line is greater than $d/2$, by the inscribed disk of its Voronoi cell. The midpoint of each retained edge therefore has the same property. Its closed disk of radius $d/2$ misses the patch boundary and contains no other lattice point besides the two endpoints.

Lift the retained points and the three corners by $x\mapsto(x,|x|^2)$. The projections of the lower faces of their convex hull subdivide the triangle, by taking the lowest height over each point. Each input point occurs by strict convexity, and every retained lattice edge occurs since the plane given by its empty circle supports from below with equality at exactly the two endpoints. Triangulate any nonsimplicial projected cells by diagonals. The case of only three corners is immediate. Project the results back to the sphere. The shared sides are undivided, so this is a face-to-face spherical triangulation. If the vertex count is short of $V$, insert interior points in faces as before, preserving all old edges. Since the final edge count is $3n/2$, the number of outliers is $O(\sqrt{n/t})$, as claimed.
