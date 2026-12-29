# One reflection suffices for three segment mirrors

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial answer to [Joseph O'Rourke, MathOverflow 286155](https://mathoverflow.net/questions/286155) and [TOPP 31](https://topp.openproblem.net/p31). The arbitrary finite case remains open here.*

## The result

Consider finitely many two-sided straight mirrors in the plane. The closed segments are pairwise disjoint and avoid the source. Only transverse encounters with the relative interiors reflect the ray. In particular the endpoints are transparent.

**Theorem.** If there are at most three mirrors, some emitted ray escapes after at most one reflection. This number is best possible. More generally the same conclusion holds for any finite collection supported on at most three distinct lines.

Whenever all direct rays are blocked in this three-line situation, there is an open arc of directions giving one-reflection escape. No rationality of the angles is needed. The one-bounce question for the three-mirror pinwheel was raised in [alinamuliak's note 3131824](https://lefttosolve.com/p/mo-286155).

## Proof

Put the source at the origin. A supporting line through the origin cannot intercept an initial ray transversely at positive time. Each remaining line has the form $a\cdot x=A$ with $A>0$, so only directions $v$ with $a\cdot v>0$ can hit it.

Suppose every initial ray is blocked. One or two open semicircles cannot cover the direction circle. Hence there are three relevant supporting lines. Their outward normals are in no closed semicircle, since otherwise a perpendicular to the bounding diameter, pointing out of that semicircle, has nonpositive dot product with every normal. Consequently the origin lies strictly inside the triangle of the three unit normals. In particular any two are independent. Using the positive barycentric coordinates of the origin, rescale the normals and their heights so that
$$
 a+b+c=0,\qquad |c|\le\min(|a|,|b|).
$$
The ordering is by relabeling. Denote the corresponding positive heights by $A,B,C$.

Launch in the direction $v$ defined by
$$
 a\cdot v=A,\qquad b\cdot v=B.
$$
Then $c\cdot v=-A-B<0$. The only possible encounter is at time one at the intersection of the first two lines. Since the ray is blocked, one mirror contains $v$ in its relative interior. By disjointness of the closed segments, the other mirrors have positive distance from $v$.

Suppose first that reflection occurs in the line with normal $a$. The new direction is
$$
 w=v-\frac{2A}{|a|^2}a .
$$
The identity $b=-a-c$ gives
$$
 a\cdot w=-A,\qquad
 c\cdot w=-B+A\frac{|c|^2-|b|^2}{|a|^2}<0,\qquad
 b\cdot w=-a\cdot w-c\cdot w>0 .
$$
Thus neither of the incident lines can be met again, and the third line recedes strictly. The argument for reflection at $b$ exchanges $a$ and $b$. This proves escape.

The encounter on the reflecting segment persists for nearby directions. The other incident line can then have an intersection on either leg, but any such intersection converges to $v$ by transversality. It therefore misses every segment on that line. The third normal has strictly negative dot product on both legs, still true after a small perturbation. This proves the open arc assertion. $\square$

Geometrically, under the blocking assumption the three half-planes containing the origin form a triangle. Their normals scaled as above are proportional to the outward unit normals multiplied by side lengths, since those three vectors sum to zero. The construction aims at the vertex opposite the shortest side, a smallest-angle vertex.

## Sharpness

Take the segment $(1,u)$ with $-2\le u\le8/5$ and its two rotations about the origin by $120$ and $240$ degrees. At every intersection of successive supporting lines the parameters are $\sqrt3$ and $-\sqrt3$ in their local coordinates. The positive value exceeds $8/5$, so the closed segments are disjoint. The open angular interval subtended by each has length
$$
 \arctan 2+\arctan(8/5)>2\pi/3.
$$
Indeed the sum lies between $\pi/2$ and $\pi$ and its tangent is $-18/11>-\sqrt3$. Since successive intervals differ by a rotation of $2\pi/3$, they cover all directions. The origin thus has no direct escape.

## A criterion with further supporting lines

One can keep the first two lines and allow arbitrarily many other lines, even with distinct orientations. To make the conditions explicit, let $a,b$ now be **unit** normals with $a\cdot b=-q$, $1/2\le q<1$. Suppose every remaining supporting line has positive height and a normal of the form
$$
 c=-x a-y b,\qquad x,y>0,\qquad x\le2qy,\qquad y\le2qx.
$$
Then the same launch escapes after at most one reflection. Indeed, $c\cdot v=-xA-yB<0$ and after reflection at $a$ one has
$$
 c\cdot w=(x-2qy)A-yB<0 .
$$
The other case is symmetric. The incident lines are both left transversely, so no further reflection is possible. If there is no initial reflection then this direction is already free. For $q>1/2$ the criterion permits a nonempty open interval of additional normal directions.

## Formal scope and checks

The included Lean file is the checked reduction [mo-286155.R2](https://github.com/lefttosolve2/open-math-agents/pull/402744). Its lemma **escape_three** proves existence of escape for at most three segments without auxiliary hypotheses. It constructs an escape using the free constructor directly or a single bounce followed by the free constructor. In **direction_triple**, testing directions perpendicular to the normals replaces the separation argument. The lemma **balanced** uses the three signed areas of pairs of normals for the positive rescaling. The algebra of the outgoing direction is in **reflected_signs**.

The two remaining hypotheses ask for escape with four and with at least five mirrors, respectively, assuming all initial and once-reflected rays are blocked. The repository checker accepted the reduction locally. The sharp example, the open arc and the extensions to additional segments are ordinary mathematical arguments. The accompanying Python script checks the example using exact arithmetic in $\mathbb Q(\sqrt3)$ and verifies the hash of the Lean source.
