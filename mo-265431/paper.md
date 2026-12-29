# What a collapsing sequence of random centroid intersections would have to do

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial result for Joseph O'Rourke's [MathOverflow question 265431](https://mathoverflow.net/questions/265431) and its [convex version](https://lefttosolve.com/p/mo-265431). This is a paper proof awaiting review. The full noncollapse problem remains open.*

## 1. The result

Start with any compact planar convex body with interior. At each step intersect it with a copy rotated about its current area centroid by an independent uniform angle. A collapse means that the limiting intersection has zero area.

I prove a restriction on a possible collapse. There is a sequence of increasingly round stages, with an observation interval starting at each stage. On collapse, **at least 28 percent of the cumulative expected angular discrepancy in those intervals must come from profiles satisfying two simultaneous restrictions**. They must produce large centroid displacement in the linearized step, and they must be separated in relative $L^1$ from every constant plus first harmonic even after deleting a set of angles of measure $1/40$. The weight in this statement is specified below. It is not a count of steps.

The new estimates use a trimmed average. The drift calculation works in one step even for profiles that vary on the entire circle. No assumption is made that the class under study persists after an intersection.

Write $u_x=(\cos x,\sin x)$ and use probability measure on the circle throughout. At each step take polar coordinates about the current centroid. For radial function $\rho$ put $f=-\rho^3/3$. Thus $\int u_x f(x)\,dx=0$, by polar integration. Define
$$
 d(f)=\tfrac12\mathbb E_{x,y}|f(x)-f(y)|,\qquad
 a_\theta(f)=\mathbb E_x u_x|f(x)-f(x-\theta)|,\qquad
 Q(f)=\mathbb E_\theta |a_\theta(f)|.
$$
The two angles $x,y$ here are independent. The same is true of $x,\theta$. Put
$$
 R(f)=\inf_{m,b,E}\int_{E^c}|f(x)-m-b\cdot u_x|\,dx ,
 \qquad |E|\le 1/40,\quad m\in\mathbb R,\quad b\in\mathbb R^2 .
$$
Both $R$ and $d$ are Lipschitz in $L^1$ with constant one. Call a step exceptional if
$$
 Q(f)>\tfrac34 d(f)\qquad\text{and}\qquad R(f)>\tfrac1{100}d(f). \tag{1}
$$

**Theorem.** For successive integers $j$ starting sufficiently large, wait for a body with ratio of largest to smallest centroid radius at most $1+j^{-2}$. Scale the whole coming interval by the reciprocal of that smallest radius. Observe the steps up to and including the first for which the running sum of the pre-step $d(f)$ in these units reaches $1/j$. Begin the next wait at the resulting body. Almost surely on collapse all these intervals finish. With $S_J$ the sum of these weights through interval $J$ and $B_J$ their sum over exceptional steps only,
$$
 \liminf_{J\to\infty} B_J/S_J\ \ge\ 155/552\ >\ 0.28 .
$$
In particular almost surely a trajectory with only finitely many steps of type (1) has a positive-radius disk limit. The tests in (1) are invariant under scaling and rotations.

The starting points are the radial-cube drift method of Cameron-Lyons (LeftToSolve desk note 2952672), the sharp angular estimate in note 2952730 by the same author, and the earlier disk-or-point and round-start argument credited there to accorneroluca. Note 3175161 by DoyeonKim3604 gives a two-step estimate for centered profiles constant off a set of size $1/60$. Here the background harmonic can have arbitrary amplitude and the profile may have an additional integrable error. Sections 2 and 3 give the new drift bound, Section 4 the probabilistic argument. Section 5 recalls the sharp angular estimate with proof.

## 2. A trimmed average

Set
$$
 s=1/40,\quad w=1-3s,\quad k=3s/w=3/37,\quad c=2/3 .
$$
For integrable real $f$ let $M(f)$ be the average of its increasing quantile function over $[s,1-2s]$. Equivalently discard the bottom $s$ and the top $2s$, dividing the remaining integral by $w$. Ties can always be split. Let
$$
 L(f)=(1+c)\mathbb E f-cM(f),\qquad V(f)=\max f-L(f)
$$
with essential supremum if needed. The quantile weight of $L$ is $1+c$ on the removed parts and $1-ck$ elsewhere. These are positive and integrate to one. Thus $V\ge0$, and $L$ is monotone and $1$-Lipschitz in the uniform norm.

Quantiles preserve pointwise order. Consequently
$$
 |M(f)-M(h)|\le w^{-1}\mathbb E|f-h|.
$$
Indeed the integral of the absolute difference of their quantile functions is bounded by the integral of the difference between the quantiles of $\max(f,h)$ and $\min(f,h)$, which equals $\mathbb E|f-h|$. Also, for a first harmonic $r=b\cdot u$,
$$
 |M(f+r)-M(f)|\le k|b|.
$$
The total integral is unchanged, and on the discarded quantile intervals the pointwise change is bounded by $|b|$.

Write $g=\max(f(x),f(x-\theta))$, $a=a_\theta(f)$, $H=g-a\cdot u$. Use this definition even for uncentered comparison functions. For centered $f$, $a=2\mathbb E_x u_xg(x)$, so $H$ is precisely the projection removing the first harmonic. We have $\mathbb E_{\theta,x}(g-f)=d$. Put
$$
 D(f)=\mathbb E_\theta[L(H)-L(f)-|a|]
 =(1+c)d-Q-c\mathbb E_\theta[M(H)-M(f)] .
$$
Since $\max H\le\max f+|a|$, this gives $\mathbb E_\theta V(H)\le V(f)-D(f)$.

**Drift bounds.** For all integrable profiles,
$$
 D(f)\ge -0.397 d,\qquad
 D(f)\ge 0.155d\quad\text{if (1) fails}. \tag{2}
$$
First, monotonicity of the quantiles from $f$ to $g$ and the harmonic estimate give
$$
 D(f)\ \ge\ (1-ck)d-(1+ck)Q .
$$
Use $Q\le(4/\pi)d$ from Section 5 for the first bound and $Q\le 3d/4$ for the second when applicable. It remains to treat $R(f)\le d/100$.

## 3. A harmonic background with arbitrary defects

Constants have no effect on $D$. First take $f=h+e$ with $h=b\cdot u$, $|b|=B$, $e$ supported on a set of measure at most $s$, and $\mathbb E|e|=T$. No centering is needed. Put $\alpha=4/\pi^2$. The distribution of the cosine gives $d(h)=\alpha B$ by the product formula for a difference of cosines. The half-sum and half-difference sines have product of absolute values averaging $(2/\pi)^2$, for instance by conditioning on the difference of the angles.

Define the loss
$$
 \eta=T+\alpha B-d(f).
$$
Then
$$
 0\le\eta\le sT+2sB,\qquad Q(f)\le (4/\pi)T+2\eta . \tag{3}
$$
Indeed, replace $|f(x)-f(y)|$ by the majorant
$$
 W=|h(x)-h(y)|+|e(x)|+|e(y)|.
$$
The mean excess is $2\eta$. Passing first to $|h(x)-h(y)|+|e(x)-e(y)|$ costs at most $2\min(|e(x)|,|e(y)|)$, with mean at most $2sT$. The remaining loss is at most $2|h(x)-h(y)|$ when either argument belongs to the exceptional support and is zero otherwise. For each $x$, $\mathbb E_y|h(x)-h(y)|\le B$ by convexity in $h(x)$ and evaluation at $\pm B$. This gives (3)'s bound on $\eta$. At $y=x-\theta$ the harmonic part of $W$ has zero first moment by antipodal symmetry. Its other terms have vector moment $(I+U_\theta)\mathbb E u_x|e(x)|$, where $U_\theta$ denotes rotation. The mean operator norm of $I+U_\theta$ is $4/\pi$. Adding back the mean error $2\eta$ proves the other bound.

We next estimate the trimmed mean. Removing the lowest $s$ values of $f$ maximizes the remaining integral. Discarding a set of measure $s$ containing all defects leaves at least $-sB$, so the same lower bound holds for this maximum. The top $2s$ removed from this remainder may contain large positive defects, so for the lower bound first replace $e$ by $\min(e,0)$. Now this second removal costs at most $2sB$. Hence $M(f)\ge-kB$.

For $H$ the defects occupy at most $2s$. Off them it equals
$$
 r_\theta(x)+t_\theta(x),\quad
 r_\theta=\big((b+U_\theta b)/2-a\big)\cdot u_x,\quad
 t_\theta=\tfrac12 |(b-U_\theta b)\cdot u_x| .
$$
Removing the highest $2s$ minimizes the remaining integral. We can bound this integral above by discarding any set of that measure containing all defects. For the subsequent bottom removal one can first increase $H$ on the defects to at least the regular value $r_\theta+t_\theta$. Then every point is bounded below by $-\|(b+U_\theta b)/2-a\|$, and the same upper integral bound still holds. Thus
$$
 M(H)\le k|(b+U_\theta b)/2-a|+w^{-1}\mathbb E_x t_\theta.
$$
Averaging yields
$$
 \mathbb E[M(H)-M(f)]\le kQ+\lambda B,\qquad
 \lambda=k(1+2/\pi)+\alpha/w .
$$
Combining this with (3) gives $D(f)\ge A T+C B$, where
$$
 \begin{aligned}
 A&=(1+c)(1-s)-(1+ck)(4/\pi+2s)>0.230,\\
 C&=(1+c)(\alpha-2s)-(1+ck)4s-c\lambda>0.106 .
 \end{aligned}
$$
In particular $D(f)\ge0.230(T+\alpha B)\ge0.230d(f)$.

For general $f$ take any comparison profile $F$ of the preceding type, including an arbitrary constant. Write $\epsilon=\mathbb E|f-F|$. The changes of $d,Q$ are at most $\epsilon,2\epsilon$, respectively. The expected $L^1$ change of $g$ is at most $2\epsilon$, and that of $H$ at most $(2+4/\pi)\epsilon$, using the mean absolute projection of a vector. It follows that
$$
 |D(f)-D(F)|\le [1+c+2+c(3+4/\pi)/w]\epsilon < 6.75\epsilon
$$
for $\epsilon>0$. Taking the infimum over $F$ gives
$$
 D(f)\ge0.230d(f)-6.98 R(f).
$$
This proves (2). All numerical bounds here and in (2) follow already from $3.14159<\pi<3.14160$.

## 4. From the circle to the paths

**Round starts.** Every finite iterate has interior, since the centroid is interior. We record why a body with any prescribed roundness ratio $1+\delta>1$ occurs almost surely after every fixed time.

Let the minimum width be $m$. The centroid has distance at least $m/3$ from each supporting line. Indeed in the width coordinate normalized to $[0,1]$ the section length is a concave nonnegative function $l(t)$. The ratio $l(t)/(1-t)$ is nondecreasing by concavity, so weighting by this ratio increases the mean under density $2(1-t)$ from $1/3$ or leaves it unchanged. This follows by integrating the product of the differences of the two increasing functions at two independent samples. Reflect to get the other bound. Hence a disk of radius $m/3$ survives the next step. With positive fixed probability the rotation has absolute sine at least $1/2$. Two width-$m$ strips then confine the intersection to diameter at most $4m$, by the parallelogram side lengths.

Consequently after scaling by $1/m$ and translating, we can work in the compact family of convex bodies between the disks of radii $1/3$ and $4$ about the origin. Compactness follows also from uniform boundedness and equicontinuity of their support functions. Centroids vary continuously here and throughout the space of convex bodies with interior, by convergence of indicators off the boundary. The one-step operation is continuous there, jointly in body and angle. Indeed the two intersected bodies share an interior ball locally. Points of the limiting intersection can be approximated from the common interior by moving toward that ball, and all limit points satisfy both constraints. The centered radius ratio is continuous for the same reasons, or by taking the extremes of the support function about the centroid.

An exact half-turn first makes the body centrally symmetric. Then turns by $\pi/2,\pi/4,\ldots,\pi/2^l$ keep the center fixed and impose rotational symmetry through $\pi/2^l$. This follows inductively by squaring each new rotation. The orbit of a farthest point gives an inscribed regular polygon, hence a ratio at most $\sec(\pi/2^{l+1})$. Take $l$ large enough for strict inequality with $1+\delta$. Compactness and continuity give a common neighborhood of this finite angle list that still works. Disjoint blocks therefore have conditional success probability uniformly bounded below for fixed $\delta$. This proves the round-start assertion, simultaneously for all the countably many roundness tests we need.

**Local approximation.** Suppose the current body about its centroid lies between the radii $1-\xi,1+\xi$ for small $\xi$. Let $d_\theta=\mathbb E_x(g-f)$. The rotated intersection $J$ has radial cube profile $g$ before recentering. Its centroid $z$ satisfies
$$
 z=-\pi a/|J|=-a+O(\xi |a|),\qquad
 |a|\le 2d_\theta,\quad d_\theta\le 2d .
$$
The last inequality follows by inserting an independent copy of $f$ in the absolute difference and using the triangle inequality. Thus moving the center can shrink the inner radius or increase the outer radius by at most $6d$ in this step.

For clarity, the centered profile $f_{\rm new}$ satisfies
$$
 \|f_{\rm new}-H\|_\infty=O(\sqrt{\xi}\,d).
$$
Indeed the radial function $P$ of $J$ is Lipschitz as the reciprocal support function of its polar. Wherever differentiable, its tangent has normal making angle $O(\sqrt{\xi})$ with the radial direction, since the supporting distance is at least $1-\xi$ and the radius at most $1+\xi$. Thus $|P'|=O(\sqrt{\xi})$ almost everywhere. The boundary point seen in direction $u_x$ from $z$ has old angle $x+O(|z|)$. Projecting on $u_x$ gives new radius $P(x)-z\cdot u_x+O(\sqrt{\xi}|z|+|z|^2)$. Cubing gives the assertion since $|z|=O(d)=O(\xi)$. Uniform Lipschitz continuity of $L$ and (2) imply the conditional estimate
$$
 \mathbb E[\Delta V\mid\text{past}]
 \le -0.155d+0.552d\,{\bf1}_{(1)}+O(\sqrt{\xi}\,d). \tag{4}
$$
Also $|\Delta V|\le C_0d$ for an absolute $C_0$. In fact the maximum of $g$ equals that of $f$, the change of the integral is $d_\theta$, and the change of the trimmed average before centering is at most $d_\theta/w$. The rotation-dependent correction is uniformly $O(d)$.

**Summation.** In the observation interval indexed by $j$, before the last step we have spent less than $1/j$. The radius bounds above give $\xi\le j^{-2}+6/j$ at each pre-step, by induction for large $j$. Thus $d=O(1/j)$ and the sum of $d$ in the interval is $O(1/j)$ even including overshoot. If the interval never finishes the inner radius remains bounded below, ruling out collapse by continuity of area from above. These arguments prove the claimed existence on collapse.

Take the martingale differences of $\Delta V$ for steps inside the intervals and zero outside. Choice of interval and scale for a step is made before drawing its angle. Even including an unfinished interval, the sum of squared difference bounds is at most a deterministic constant times $\sum_j j^{-2}$, by the maximum and sum estimates for $d$. Therefore the partial sums converge almost surely by the $L^2$ martingale convergence theorem. The errors in (4) are absolutely summable since $\sum_j j^{-3/2}<\infty$. Initial $V$ in each interval is $O(j^{-2})$ by the starting radius ratio and final $V$ is nonnegative. Summing (4) with the martingale differences restored gives on collapse
$$
 0.155 S_J\le 0.552 B_J+O_\omega(1).
$$
As $S_J$ diverges by construction this proves the theorem. Finally, when the limit has positive area it has interior, and the nested bodies converge to it in Hausdorff distance by compactness. The round starts along a subsequence and continuity of the radius ratio then force the limit to be a disk.

## 5. The input on angular discrepancy

Here are details of Cameron-Lyons's bound $Q\le(4/\pi)d$ from desk note 2952730. Treat vectors as complex numbers. Integrating the absolute difference of threshold indicators gives the absolute difference of the original values. The triangle inequality therefore reduces the bound to an indicator of a set $A$. After complementation if necessary let $p=|A|\le1/2$, $d=p(1-p)$, $z_j=\int_A e^{ijx}\,dx$, and $b_1=|z_1|$.

For $b_1^2\ge3p^2/4$, take $|\theta|\le\pi$ and write $q(\theta)=|A\cap(A+\theta)|$. Expanding the mismatch indicator gives
$$
 e^{-i\theta/2}a_\theta/2
 =\int_A e^{ix}\big(\cos(\theta/2)-e^{-i\theta/2}{\bf1}_A(x-\theta)\big)\,dx .
$$
The factor in parentheses has modulus $|\sin(\theta/2)|$ on the overlap and $\cos(\theta/2)$ elsewhere. The difference $\cos(\theta/2)-|\sin(\theta/2)|$ has cosine coefficients $8/(\pi(4j^2-1))$ for positive odd $j$, with all other coefficients including the constant term zero. This follows by direct integration, and the series converges absolutely. Since $\mathbb E q(\theta)\cos(j\theta)=|z_j|^2$, the expected modulus of the integral is at most
$$
 (2/\pi)p-8b_1^2/(3\pi)\ \le\ (2/\pi)d .
$$

Otherwise the Fourier coefficients in $\theta$ of $a_\theta$ are $(1-2p)z_1$ for both indices $0,1$ and $-2z_j z_{1-j}$ for the remaining indices, by the same overlap expansion. Put $t_j=|z_j|^2$. Parseval gives $\sum_{j\ge1} t_j=d/2$ and
$$
 \mathbb E|a_\theta|^2=2(1-2p)^2t_1+8\sum_{j\ge2}t_jt_{j-1}.
$$
For $p\le1/4$ bound the sum by $p^2(d/2-t_1)$. The right hand side is then at most
$$
 2(1-4p)t_1+4p^2d\le(14/9)d^2 ,
$$
where substituting $3p^2/4$ for $t_1$ leaves slack $p^2(10p-1)^2/18$. For $p\ge1/4$ the sum is bounded by the product of the sums over odd and positive even indices, at most $d^2/16$. The first term is at most $8d^2/9$ since $t_1\le p^2$ and $(1-2p)/(1-p)\le2/3$. Both second-moment estimates suffice by Cauchy-Schwarz.

## 6. Scope

The numerical fraction concerns pre-step expected discrepancies in consistently rescaled intervals. On a collapsing path the weighted restriction must recur even arbitrarily near a circle. We have no bound preventing that recurrence. A proof excluding the required frequency of (1), or a drift estimate covering those remaining profiles, would close this approach to the convex question.
