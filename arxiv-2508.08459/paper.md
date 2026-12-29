# The East process with weak independent refresh noise

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed partial solution of the positive-rates conjecture for simple spin systems. This manuscript is an ordinary proof awaiting review.*

## 1. Theorem and context

Spins are indexed by the integers. Write $1$ for the facilitating spin. Independently at each site there are two kinds of Poisson marks.

* A rate-one mark refreshes the spin from $\operatorname{Bern}(z)$ if the site immediately to its right has spin $1$.
* A rate-$\epsilon$ mark always refreshes it from $\operatorname{Bern}(u)$.

All refresh coins are independent. Fix $0<z<1$ and $u_0>0$. We allow $u_0\le u\le1$. Put $\delta=\sqrt{\epsilon}$ and let $\pi_z$ be the product law with density $z$.

**Theorem 1.** There exist $\epsilon_0,a,b,C>0$ depending only on $z,u_0$ such that for $0<\epsilon<\epsilon_0$ the process has a unique invariant probability law $\mu_{\epsilon,u}$. For any initial laws $\lambda,\lambda'$, any bounded function $f$ of an interval of $k\ge1$ spins, and $t\ge0$,
$$
 | \mathbb E_\lambda f(X(t))-\mathbb E_{\lambda'} f(X(t)) |
 \le C\delta^{-1}\exp(a\delta k-b\delta t)\|f\|_\infty . \tag{1}
$$
There are also constants $C_1,c_1>0$ such that
$$
 \begin{aligned}
 | \mathbb E_\lambda f(X(t))-\pi_z(f) |
    &\le C_1 k\|f\|_\infty (e^{-c_1\delta t}+\delta),\\
 | \mu_{\epsilon,u}(f)-\pi_z(f) |&\le C_1 k\epsilon\|f\|_\infty .
 \end{aligned} \tag{2}
$$
For fixed $k\ge1$ and fixed total variation tolerance in $(0,z/2)$, the worst-case time for the marginal on $k$ consecutive sites to be within tolerance of stationarity is of order $\epsilon^{-1/2}$. Section 6 gives the first-order stationary response. Section 7 identifies the exact limiting mixing profile at this scale.

In the notation of [Głuchowski and Menz, arXiv:2611.17861v4](https://arxiv.org/abs/2611.17861v4), the states are exchanged, $p=1-z$ and $s=1-u$. Theorem 1 applies in particular with $u_0=z$ to the full range $s<p$ singled out in their Conjecture 1.2 and Remark 3.18, **for sufficiently small noise at each fixed density**. This includes $s=0$ (pure deaths in their notation). In original positive-rate coordinates, for instance, one can take any $0<z<1/3$ and $2z<u<1$ fixed and let $\epsilon$ decrease to zero. In this example rescale time so that the fastest death rate is one. The four update probabilities on the face of Figure 1 of that paper are
$$
 p_{1|11}=0,\quad p_{1|10}=1-\epsilon(1-u)/D,\quad
 p_{1|01}=(z+\epsilon u)/D,\quad p_{1|00}=\epsilon u/D,\qquad
 D=1-z+\epsilon(1-u).
$$
For small $\epsilon$ these violate (3.12) and the sufficient conditions in the figure caption, including the long-lived-state criterion of [arXiv:2508.08459](https://arxiv.org/abs/2508.08459). The general positive-rates conjecture for all noise strengths remains unresolved by this argument.

The proof combines the ballistic estimate for an East front with a weighted norm on differences of finite marginals. The norm permits a large test function on a long initial string of nonfacilitating spins. This makes a killed transition operator small in the norm. Successively averaging the test's leftmost variables against product equilibrium keeps the total price of this permission small.

## 2. Uniform bounds for a killed transition

All assertions about a right half-line use the same dynamics there. For the half-line $1,2,\ldots$ put
$$
 F_t=\exp\left(-\int_0^t X_1(v)\,dv\right),\qquad
 (G_t h)(x)=\mathbb E_x[F_t h(X(t))].
$$
This is the probability weight for no legal East mark at site $0$, averaged over its independent rate-one clock. We can leave the actual site $0$ out of the system.

We use two facts about the graphical construction. The influence of sites beyond an interval's right end extended by $m$ sites, on the original interval up to time $t$, requires a time-ordered sequence of rate-one marks at $m$ successive sites. Its probability is at most $t^m/m!$, by integrating over their ordered times. Hence it is at most $e^{-m}$ for $m\ge 8t$. Independent noise marks cannot transmit information between sites. The estimate also gives the Feller process by truncating at a frozen right boundary and passing to the limit, uniformly in the initial state for each fixed bounded time interval. Continuous cylinder functions are dense in continuous functions on the compact configuration space.

The second input is [Blondel, *Front progression for the East model*, Lemma 3.2](https://arxiv.org/pdf/1212.4435). In the pure process, if the leftmost facilitating spin is at $j$, then for large $t$ the front is at or to the left of $j-vt$ except on an event of probability at most $C e^{-\gamma t}$, for $v,\gamma>0$ depending on $z$, uniformly in the configuration to the right. We use only this coarse bound. Start the sites at and to the left of zero nonfacilitating. For $j\le vt/2$, reaching zero requires a legal mark there. Consequently the pure process satisfies
$$
 \mathbb E_x^0 F_t\le C e^{-\gamma t}
 \quad\text{if some site in }[1,vt/2]\text{ facilitates}. \tag{3}
$$

**Lemma 2.** Uniformly over the parameters in Theorem 1 and all starting configurations,
$$
 \sup_x\mathbb E_x F_t\le C_2 e^{-c_2\delta t}. \tag{4}
$$
For each fixed $K$, uniformly over configurations with a facilitating spin among the first $K$ sites,
$$
 \mathbb E_x F_{\delta^{-1/2}}=o(1) \quad(\delta\downarrow0). \tag{5}
$$

**Proof.** Take $T=\delta^{-1}$, $m=\lceil 12 T\rceil$ and reduce $v$ to at most one. In the rectangle of sites $1,\ldots,m$ and times $[0,T]$, ask for exactly one noise mark, lying among the first $\lfloor vT/8\rfloor$ sites and before time $T/3$, with refresh value one. Its probability is
$$
 e^{-\epsilon mT}\epsilon\lfloor vT/8\rfloor(T/3)u ,
$$
bounded below by a positive constant. Given the mark and the history through that instant, use the same rate-one marks afterward to compare to pure East started in the resulting configuration. Future rate-one marks retain their law. Noise beyond the rectangle affects site 1 by time $T$ with probability at most $e^{-m}$ by the ordered path estimate. For the pure process (3) applies over the remaining time. Dropping the factor of $F_T$ accumulated before the mark only increases it. This gives $\sup_x\mathbb E_x F_T\le1-\xi$ for some $\xi>0$. The Markov property and multiplication of the weights over successive intervals imply (4).

For (5) put $t=\delta^{-1/2}$. The probability of any noise in a rectangle of width $\lceil12t\rceil$ is $O(\epsilon t^2)=O(\delta)$. Again use finite propagation and (3). More generally, for large $t$ and any initial state with a facilitating spin by $vt/2$,
$$
 \mathbb E_x F_t\le C_3(e^{-c_3t}+\epsilon t^2). \tag{6}
$$
This proves the lemma.

## 3. Removing the leftmost variable

For convenience take the block of $f$ to be $[1,k]$. Integrate the first $j-1$ variables against independent $\operatorname{Bern}(z)$ spins, then subtract the version integrating the first $j$. Telescoping gives exactly
$$
 f-\pi_z(f)=\sum_{j=1}^k (X_j-z)h_j(X_{j+1},\ldots,X_k), \tag{7}
$$
where $h_j$ is the difference of the two prefix-averaged functions with bit $j$ set to one and zero. In particular $\|h_j\|_\infty\le2\|f\|_\infty$.

For initial law $\lambda$ let $\lambda^{>j}_t$ denote the law of the sites strictly to the right of $j$ at time $t$, reindexed from 1. For the $j$th summand in (7), its expectation at time $t$ is
$$
 B_j^\lambda(t)+\epsilon(u-z)\int_0^t e^{-\epsilon r}
    \lambda^{>j}_{t-r}(G_r h_j)\,dr,\qquad
 |B_j^\lambda(t)|\le C_2 e^{-c_2\delta t}\|h_j\|_\infty. \tag{8}
$$
In fact, conditional on the initial configuration and the whole right trajectory, the centered mean $m$ at site $j$ solves
$$
 m'=-(\epsilon+X_{j+1})m+\epsilon(u-z).
$$
The clocks at $j$ are independent of that trajectory by orientation. Solve this equation, multiply by $h_j$ of the final suffix and average. The initial term has the displayed bound by (4), and the integral takes the stated form by the Markov property of the suffix. This argument includes $j=k$, with constant $h_k$. Equations (4), (7) and (8) already imply the first inequality of (2).

## 4. The norm estimate

Choose fixed small $a,b>0$ with $8a+b<c_2/2$ and $a<1/4$. Two other constants $L>1$ and integer $K\ge1$ will be fixed before taking $\epsilon$ small. On any block of length $k$ use the envelope
$$
 w_k(x)=
 \begin{cases}
 L,&k<K\ \text{or all first } K\text{ spins are zero},\\
 1,&\text{otherwise}.
 \end{cases}
$$
Write $w$ for its half-line version. For $k\ge K$ the envelope is the same function $w$ of the first $K$ spins. Require $L(1-z)^K\le1$. For $|f|\le w_k$ the decomposition (7) satisfies
$$
 \|h_j\|_\infty\le
 \begin{cases}
 2L,&j\le K,\\
 4,&j>K .
 \end{cases} \tag{9}
$$
Indeed the first $K$ bits have already been averaged in the latter case, leaving the envelope with mean at most two.

For any finite horizon $T_0$ define
$$
 M=\sup e^{b\delta t-a\delta k}
   |\mathbb E_\lambda f(X(t))-\mathbb E_{\lambda'} f(X(t))| ,
$$
taking all initial laws, $0\le t\le T_0$, all blocks and $|f|\le w_k$. This quantity is finite since $T_0,L$ are finite. It controls suffix tests since those may start at any site. Use $\Delta_\tau$ for the difference of two suffix laws at time $\tau$.

**Lemma 3.** For $0\le t\le T_0$ and $h$ depending on the first $l\ge0$ suffix sites,
$$
 e^{b\delta t-a\delta l}
 \int_0^t e^{-\epsilon r}|\Delta_{t-r}(G_r h)|\,dr
 \ \le\ M\|h\|_\infty\,\delta^{-1}
    \big(C_4/L+o(1)\big). \tag{10}
$$
Here $C_4$ is independent of $K,L,l,T_0$, and $o(1)$ is uniform in $l,T_0,u$ for fixed $K,L$.

**Proof.** Normalize $\|h\|_\infty=1$. Put
$$
 U(r)=\sup_x \frac{\mathbb E_x F_r}{w(x)} .
$$
By (4), the contribution to the supremum from a zero prefix is at most $C_2 e^{-c_2\delta r}/L$. On the other configurations (5) and the Markov property bound the supremum for $r\ge t_*=\delta^{-1/2}$ by $o(1)C_2 e^{-c_2\delta(r-t_*)}$. Below $t_*$ use 1. Consequently
$$
 \delta\int_0^\infty e^{(8a+b)\delta r} U(r)\,dr
 \le \frac{C_2}{(c_2-8a-b)L}+o(1). \tag{11}
$$

For $m\ge m_0=K+2+\lceil8r\rceil$, let $g_m$ be $G_rh$ evaluated after padding the initial suffix beyond site $l+m$ by zeros. This is a cylinder function of length $l+m$, with $|g_m|\le w_{l+m} U(r)$. The ordered path bound implies $\|G_rh-g_m\|_\infty\le 2e^{-(m-1)}$, since $F_r$ also uses site 1, even if $l=0$. Thus
$$
 G_rh=g_{m_0}+\sum_{m\ge m_0}(g_{m+1}-g_m)
$$
uniformly, with successive differences bounded by $C e^{-m}$. Apply the definition of $M$ separately to the first term and the differences, using $w_{l+m}\ge1$. The integrand on the left of (10), including its outside exponential, is bounded by
$$
 M e^{b\delta r}\left(
  e^{a\delta m_0} U(r)+ C\sum_{m\ge m_0} e^{a\delta(m+1)-m}
 \right).
$$
The last sum after multiplication by $e^{b\delta r}$ has bounded integral for small $\delta$. For the first term use $m_0\le K+3+8r$ and (11). Since $e^{a\delta(K+3)}\to1$ at fixed $K$, this proves (10).

## 5. Closing the estimate

For $|f|\le w_k$,
$$
 S=\sum_{j=1}^k e^{-a\delta j}\|h_j\|_\infty
 \le 2KL+\frac4{a\delta}. \tag{12}
$$
This follows from (9) and the geometric series. Apply (7) and (8) for both initial laws, multiply their difference by $e^{b\delta t-a\delta k}$ and use (10) with $l=k-j$. The initial terms contribute at most $2 C_2 S$ since $b<c_2$ and $k\ge j$. The integral terms contribute at most
$$
 \epsilon M S\delta^{-1}\big(C_4/L+o(1)\big).
$$
Taking the supremum and using $\epsilon=\delta^2$ yields
$$
 M\le 2C_2\left(2KL+\frac4{a\delta}\right)
     +M(2KL\delta+4/a)(C_4/L+o(1)).
$$
First choose $L$ so large that $4 C_4/(a L)<1/4$. Next fix $K$ as in Section 4. Then take $\epsilon$ sufficiently small that the coefficient of $M$ is below $1/2$. This proves $M\le C/\delta$ independently of $T_0$. Since $w_k\ge1$, (1) follows. Existence of an invariant law follows by compactness and time averaging for the Feller process. Equation (1) implies uniqueness and convergence of every cylinder marginal to that law.

For the local mixing lower bound, start all spins zero. A given site is still zero at time $t$ if there were no noise marks in its rightward rectangle of width $\lceil12t\rceil+1$ and the pure process there has been insulated from the exterior. The probability it is one is thus at most $C\epsilon t^2+Ce^{-c t}$ for $t\ge1$. At $t=\eta/\delta$ take $\eta>0$ sufficiently small. The stationary probability is $z+O(\delta)$ by the first part of (2). The marginal difference exceeds $z/2$ for small $\delta$. The upper bound at any fixed accuracy follows directly from that same part of (2), uniformly at all later times.

## 6. Stationary response

In stationarity the probability that the first $m$ spins are all zero is at most $(1-\min(z,u_0))^m$. To see this, condition on the initial state and the right trajectories in turn, starting with site 1. The chance of a one at time $t$ at that site is at least $\min(z,u_0)(1-e^{-\epsilon t})$, since a noise mark suffices to ensure at least one refresh and the last refresh has parameter at least $\min(z,u_0)$. Peel off successive sites and let $t\to\infty$ at fixed $\epsilon$. The same argument works at every spatial shift.

Write $\mu=\mu_{\epsilon,u}$, and use the same symbol on reindexed suffixes by translation invariance, which follows from uniqueness. Equations (6) and the zero-string estimate show
$$
 \mu(G_t1)\le C (e^{-c t}+\epsilon t^2)
$$
with adjusted constants. Put $t_0=A\log(1/\delta)$ for fixed large $A$. Beyond $t_0$ the integral of $\mu(G_t1)$ is at most
$$
 (C_2/(c_2\delta))\mu(G_{t_0}1)=o(1)
$$
by (4) and the Markov property, choosing $c A>1$. Up to $t_0$ the term $\epsilon t^2$ has vanishing integral. In particular the full integral is bounded uniformly, and its tail beyond a fixed $R$ has limsup at most $C'e^{-cR}$ as $\epsilon\downarrow0$.

Apply (8) in stationarity and send $t$ to infinity. Summation gives
$$
 \mu(f)-\pi_z(f)=\epsilon(u-z)\sum_{j=1}^k
   \int_0^\infty e^{-\epsilon r}\mu(G_r h_j)\,dr . \tag{13}
$$
The uniform integral bound gives the second assertion in (2). Moreover for each fixed $r$, the ordered path estimate and a finite-rectangle coupling with pure East give uniform convergence of $G_r h_j$ to its pure version $G_r^0 h_j$. The latter is a uniform limit of cylinder functions. By (2) the initial law in (13) can therefore be replaced in the limit by $\pi_z$. The tail estimate just proved and bounded convergence on finite intervals give, for every fixed cylinder $f$,
$$
 \mu_{\epsilon,u}(f)=\pi_z(f)+\epsilon(u-z)
    \sum_{j=1}^k\int_0^\infty\pi_z(G_r^0 h_j)\,dr+o(\epsilon).
$$
The error is uniform for $u_0\le u\le1$. In particular the first-order change in the one-site density is $\epsilon(u-z)$ times the mean waiting time for a legal East mark at equilibrium in the pure process.

## 7. The exact profile on a fixed block

A more precise result is possible on the $\epsilon^{-1/2}$ time scale. Let $v_z>0$ be the propagation speed of the pure East front at facilitating density $z$. Write $d_k(t)$ for the supremum over initial configurations of the total variation distance between the law on $[1,k]$ at time $t$ and the corresponding marginal of $\mu_{\epsilon,u}$. We use total variation with values in $[0,1]$.

**Theorem 4.** For fixed $x>0$, fixed $k\ge1$ and fixed $u>0$,
$$
 \lim_{\epsilon\downarrow0} d_k(x/\sqrt\epsilon)
 =\left[1-(1-z)^{k-1}\min(z,1-z)\right] e^{-u v_z x^2/2}. \tag{14}
$$
Thus, writing $D_k$ for the square bracket, the worst-case mixing time for $0<\eta<D_k$ is asymptotic to
$$
 \epsilon^{-1/2}\sqrt{\frac{2\log(D_k/\eta)}{u v_z}} .
$$
Indeed $d_k$ is nonincreasing by the Markov property and convexity, and the limiting profile is continuous and strictly decreasing.

**Pure front input.** For pure East started with a leftmost facilitator, write $J(t)$ for its leftmost facilitating position. For fixed $x$ and $\delta\downarrow0$ we use
$$
 \sup_{0\le r\le x/\delta}
 \delta |J(r)-J(0)+v_z r|\ \longrightarrow\ 0
 \quad\text{in probability, uniformly in the initial right tail}. \tag{15}
$$
For detail, reflect space and interchange spin labels in [Ganguly, Lubetzky and Martinelli, *Cutoff for the East process*, Theorem 3.1](https://arxiv.org/pdf/1312.7863). The law seen from the front converges on any fixed window to the stationary front law with a uniform stretched exponential error. The local drift of the position is
$$
 b(\xi)=-z+(1-z){\bf1}_{\{\text{the site just right of the front facilitates}\}} .
$$
Both possible jumps have size one, with rates summing to at most one. The stationary mean of $b$ is $-v_z$ by the speed formula there. The displacement minus the time integral of $b$ is a martingale with second moment at most the elapsed time. By the Markov property and that uniform convergence, the expectation of the product of $b+v_z$ at times $r,s$ is bounded in absolute value by $C\exp(-c|r-s|^\alpha)$ for some $\alpha>0$. Thus the squared centered displacement has expectation $O(1+t)$ at time $t$, uniformly. Apply this on a fixed fine mesh in rescaled time and use Poisson domination of the jump count between mesh points. Taking the mesh size to zero gives (15).

**Influence of the rare marks.** Fix $t=x/\delta$. For the block law we can discard all noise on the block, and all noise beyond $k+m$ on the right with $m=\lceil 12t\rceil$. The probability of a discarded mark on the block is at most $k\epsilon t$, and the effect of removing all farther noise is bounded by $e^{-m}$ using the ordered path bound. We may set all initial spins beyond $k+m$ to zero for the same reason. Use the pure process on the remaining right tail with the independent added marks on $k+1,\ldots,k+m$ only.

Call an added mark successful if its refresh coin is one. Let $E$ be the event of at least one successful mark at a site $y>k$ and time $r$ with
$$
 y-k < v_z(t-r).
$$
Since $v_z\le1$ the retained region contains this triangle. By Poisson thinning,
$$
 \Pr(E^c)=\exp\left(-\epsilon u\sum_{j=1}^m(t-j/v_z)_+\right)
    \longrightarrow e^{-u v_z x^2/2}. \tag{16}
$$

We spell out two consequences of (15).

* On $E$, except for probability $o(1)$ uniformly over initial configurations, every block site receives at least one legal East mark by $t$.
* On $E^c$, if the sites to the right of the block start all zero, then except for probability $o(1)$ site $k+1$ stays zero through time $t$.

To verify these, temporarily start all sites up to and including a specified $i\le k$ at zero, retaining the given spins to its right. On the full line track the leftmost facilitator, using $+\infty$ in the absence of any. Its position between the retained marks follows (15) whenever finite. At a successful mark the position becomes its minimum with the mark location. A zero mark changes the front only if it hits the front exactly. The number of marks is tight, with bounded mean $\epsilon mt$. Conditional on their number and times, each next location is independent of the past and uniform among $m$ sites, so the probability of any such zero hit is $o(1)$.

Consequently up to an error $o_{\Pr}(1)$ in rescaled distance, uniformly over the time interval, the front at time $s$ is the minimum of the initial position moved left by $v_z s$ and all $y-v_z(s-r)$ for successful marks with $r\le s$. An empty minimum stays infinite until the first seed. This follows by restricting to bounded mark count, applying (15) conditionally on each successive starting configuration, and using that taking a minimum cannot enlarge a uniform error. The probability of any retained mark satisfying $|\delta(y-k-v_z(t-r))|\le\lambda$ is $O_x(\lambda+\delta)$ by its Poisson mean. Thus one can first stay a positive rescaled distance from the boundary of the triangle and then send $\lambda$ to zero.

On $E$ the artificial front therefore passes $i$ by time $t$ with probability $1-o(1)$, requiring a legal mark at $i$. Legality there depends only on the clock and on sites strictly to the right, so the same mark is legal for the actual initial spins. Use this argument for each $i$ separately. On $E^c$ with an empty initial right tail use $i=k$. Every finite line in the minimum stays to the right of $k+1$ throughout its lifetime, with probability tending to one by the boundary estimate. This proves the two consequences.

**The block law.** Conditional on either $E$ or $E^c$ and on the right trajectories of a block site, its last legal refresh, if any, has parameter $z$. The conditioning event concerns only outside noise. More explicitly, a summand of (7) has conditional expectation bounded in modulus by $\|h_j\|_\infty$ times the conditional probability of no legal mark at $j$. This follows by conditioning on the trajectory to the right and the rate-one clock at $j$. Thus on $E$ the law is within $o(1)$ of $\pi_z$ on the block, uniformly.

On $E^c$, suppose the rightmost initial facilitator in the block is at $j$. The first $j-1$ sites have a legal mark with probability tending to one, uniformly. To see this, apply (3) for time $\delta^{-1/2}$ with the same finite-rectangle comparison as in (5), then divide the failure probability by $\Pr(E^c)$, which has a positive limit. Hence (7) restricted to the first $j-1$ summands shows that this prefix is asymptotically a product of density $z$ independent of the suffix, in total variation. The suffix $[j,k]$ has probability at least $z(1-z)^{k-j}$ of retaining its initial pattern. Indeed at each site its initial value is either retained or sampled anew, and the probability of matching is at least its product-law probability even conditional on all trajectories to its right and $E^c$. Iterate from left to right. Its overlap with the product law is therefore at least $z(1-z)^{k-j}$. If the block has no initial facilitator the same argument gives overlap at least $(1-z)^k$ on the full block. Thus conditional total variation is at most $D_k+o(1)$ in all cases.

For the matching lower bound start either all zero or with a single one at site 1 and zeros elsewhere, choosing the less probable of the two block patterns under $\pi_z$. On $E^c$ the chosen block stays unchanged with probability tending to one by the second front consequence. On $E$ its law tends to $\pi_z$. The resulting mixture, (16), and the convergence of the stationary marginal from (2) prove (14).

## 8. Scope and reproducibility

The estimates are uniform at fixed $z,u_0$. They do not give a noise threshold independent of $z$. The smallness condition in Section 5 is where a general result for arbitrary $\epsilon$ would need additional work. For the [LeftToSolve formulation](https://lefttosolve.com/p/arxiv-2508.08459), the ordered path estimate gives the fixed-time finite-window limit with a frozen boundary. Time rescaling and exchanging the spin names preserve the large-time assertion. The proof only covers the stated parameter range of the conjecture.

The accompanying finite-chain checks compare the leftmost-variable identity and the stationary response with direct matrix calculations. The proof of the infinite-volume estimate uses (3) and the uniform bounds above.
