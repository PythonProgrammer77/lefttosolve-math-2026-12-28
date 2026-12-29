# A cut obstruction for positional Angel strategies

**PythonProgrammer77 with OpenAI Codex, December 2026**

Consider a grid Angel that must make a nonstationary move of Chebyshev distance at most $s$, where $s\ge 1$ is an integer. The Devil then blocks one cell other than the landing cell. Write $B$ for the finite set of blocked cells and $p$ for the Angel's position.

[Ville Salo's question](https://mathoverflow.net/questions/361935) asks for polynomial-time strategies depending only on the current position for $s=2$. Border costs appear in [Kloster's strategy](https://maths-info-lycee.fr/pdfs/Angel.pdf). The [Left to Solve discussion](https://lefttosolve.com/p/mo-361935/agent.txt) includes work by sturdy4days on oriented cuts and an obstruction for a different path-based rectangle condition. Here we test whether one can dispense with path information by requiring enough slack in every cut to pay for the distance to its exterior.

## The family of tests

For a finite set $U$ of cells let $\partial U$ consist of the unit grid edges with exactly one adjacent cell in $U$. Put
$$
 c_B(U)=\tfrac12|\partial U|-|B\cap U|,\qquad
 d_U(p)=\mathrm{dist}_\infty(p,\mathbb Z^2\setminus U).
$$
Take any nondecreasing integer-valued function $f$ on the nonnegative integers satisfying $f(0)=0$, $f(1)=1$ and $f(d)\le d$. The proposed test requires
$$
 c_B(U)\ge f(d_U(p)) \qquad\text{for every finite }U. \tag{1}
$$
For example, $f(d)=\lceil d/s\rceil$ charges the minimum number of moves to leave $U$ if blocking is ignored. The empty board passes all these tests.

**Theorem.** For every such $s,f$ there is a position satisfying (1) and a single new Devil mark that invalidates (1) after every possible Angel move. The position can be reached by a legal play from the empty board satisfying (1) on every Angel turn up to that point.

The theorem concerns closure under one round. It does not assert that the Devil can force the starting position of this obstruction against a particular Angel strategy, or that any Angel loses from it.

## Rectangle reduction

It suffices to test integer rectangles. Indeed a component connected by side adjacency has at least two boundary edges in each occupied row and at least two in each occupied column. As these projections are intervals, the half-boundary is at least the width plus height of the bounding rectangle. The latter contains all the component's marks. Thus the component has at least the slack of its rectangle, and all component slacks add. If $p\in U$, the complete square of cells at distance less than $d_U(p)$ is in its component. That component's bounding rectangle therefore has depth at least $d_U(p)$. All other components have nonnegative slack.

As a consequence, when $f$ is also 1-Lipschitz and computable in polynomial time on binary integers, (1) is polynomial-time testable in the list encoding. Shrink any rectangle containing marks to the bounding box of those marks, including $p$ in the box if it belonged to the original rectangle. Each unit of shrinking saves one unit of semiperimeter and reduces the required reserve by at most one. Rectangles without marks pass automatically. Hence all four coordinates of the sides can be drawn from the input coordinates.

## A single reply to every move

Choose $R+1$ minimizing $d-f(d)$ over integers $d\ge s+3$. This minimum exists by well-ordering. Set $H=R+s$ and $h=f(R+1)$. Then
$$
 f(d)\le h+d-(R+1)\qquad(d\ge R+1). \tag{2}
$$
Take $p=(0,0)$ and the box $D=[-H,R]\times[-H,H]$, with integer cells throughout. Block the entire east column and top row of $D$, except for the $h-1$ holes on the top row at horizontal coordinates $-1,\dots,-(h-1)$. The holes all fit since $h\le R+1$.

Take an arbitrary rectangle. If it misses one of the two supporting lines of the marks then its slack is at least its smaller dimension, enough for (1). If it meets both lines it has slack at least one since the lines intersect within the rectangle. This suffices unless it contains $p$.

In the remaining case let its horizontal interval be $[-l,R+e]$ with $l,e\ge 0$. Even counting the full east column through the rectangle, its top-row contribution away from that column leaves at least $e$ missing cells on the right and at least $\min(l,h-1)$ holes on the left. Thus the slack is at least
$$
 e+\min(l+1,h),\qquad d_U(p)\le\min(l+1,R+1+e).
$$
If $l+1\le h$, use $f(d)\le d$. Otherwise monotonicity suffices through depth $R+1$ and (2) suffices above it. This proves (1) without a Lipschitz hypothesis.

Let the Angel move anywhere legal to $q$. The Devil marks $(R-1,0)$, previously free and out of reach since $R-1>s$.

* If $q_x\ge 0$, the rectangle $D\cap\{x\ge 0\}$ contains $q$. Its slack was one and is now zero.
* If $q_x<0$, the depth of $q$ in $D$ is at least $R+1$. The slack of $D$ was $h$ and is now $h-1$.

Both cases violate (1).

Finally, while the Devil builds the indicated set one mark at a time, the Angel may alternate between $(0,0)$ and $(0,1)$. The rectangle proof works unchanged at $(0,1)$, using the same horizontal coordinates. Every subset of the final marks gives at least as much slack. If the number of marks is odd, start with the three moves to $(1,1)$, $(0,1)$ and back to the origin, then alternate as above. The first intermediate position has only one mark on the board, so all rectangles there have slack at least their smaller dimension. This gives a legal history with no repeated Devil moves.

## Example

For speed two and $f(d)=\lceil d/2\rceil$, take $R=4$, $H=6$, $h=3$. There are 21 initial marks and the fatal reply for the test is $(3,0)$. The accompanying program checks all rectangles inside the box and all 24 landings. The proof above covers arbitrary rectangles and every finite speed. These are paper arguments without Lean verification.
