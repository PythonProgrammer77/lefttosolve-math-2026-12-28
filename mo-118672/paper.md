# Angular oscillation and local rigidity of geodesically reversible Finsler two-spheres

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed partial answer to [MathOverflow 118672](https://mathoverflow.net/questions/118672), pending independent review.*

## 1. Results

Does a smooth Finsler metric $F$ on $S^2$ exist for which reversing any length extremal again gives an extremal, but which cannot be written as a reversible metric plus an exact form? See [Álvarez Paiva, Rigidity results for geodesically reversible Finsler metrics](https://arxiv.org/abs/2106.10095) for background. We exclude two classes of examples. Throughout, smoothness of length integrands is required off the zero section.

Write
$$
 F_e(x,v)=\tfrac12(F(x,v)+F(x,-v)),\qquad L=F-F_e .
$$
Fix an auxiliary smooth Riemannian metric $g$ and use its oriented unit circles to measure angular frequencies. On $S_gS^2$ set $h=L|_{S_gS^2}$ and $D=h+h_{\theta\theta}$, where $\theta$ is the oriented angle. Count cyclic sign changes of $D$ ignoring zeros. Equivalently take the largest even length of a cyclically ordered list of points with nonzero alternating signs, with zero for an identically vanishing function and infinity if unbounded.

**Theorem 1.** Suppose $F$ is geodesically reversible. Either of the following conditions implies $F=F_e+df$ for a smooth real function $f$.

* On every unit circle $D$ has at most six sign changes.
* For some $g$, the odd part $h$ on each unit circle has trigonometric degree at most five.

There is no degree bound on the even part. In fact a nontrivial example must have an open set of fibers with at least ten sign changes where the angular velocity of the paths has a harmonic of order greater than one, in any fixed conformal structure.

**Theorem 2.** Let $g$ be a smooth Riemannian metric on $S^2$. Suppose every complete unit-speed $g$-geodesic has a pair of conjugate points somewhere on it. There is a $C^{10}$ neighborhood of the Riemannian norm on $S_gS^2$ such that every smooth geodesically reversible $F$ whose **even part** belongs to that neighborhood has the form $F_e+df$. In particular this holds around every Riemannian metric of strictly positive Gaussian curvature. There is no restriction on the frequencies of $h$ or on the size of $h$ beyond the metric hypotheses.

Theorem 3 in Section 8 trades the conjugate-point condition for any fixed bound on the number of sign changes. We also obtain finite dimensionality modulo exact differentials for a class of fixed path equations, by a positive multiplier test. An important distinction in Theorem 2 is that the nearby even metrics can be genuinely Finsler. The proof needs no statement about persistence of first integrals under perturbation.

Our starting point is the transport argument of Cameron-Lyons, [Left to Solve discussion 3285001](https://lefttosolve.com/p/mo-118672), proving the result for Weyl paths by the first nonzero harmonic. For the surface frame and Fourier operators see also [Paternain, Salo and Uhlmann, Tensor tomography on surfaces](https://users.jyu.fi/~salomi/pub/surveychina16.pdf). We use $H=[V,X]$, the negative of the convention $X_\perp=[X,V]$.

## 2. The transport equation

Put $M=S_gS^2$. Let $X$ be the unit-speed geodesic field of $g$, $V=\partial_\theta$ the vertical rotation generator, and $H=[V,X]$. Write $K$ for the Gaussian curvature pulled back to $M$. The frame obeys
$$
 [V,H]=-X,\qquad [X,H]=K V.
$$
The three fields have zero divergence for the Riemannian area times angular measure $\mu$. For example in an oriented orthonormal frame with connection form $\omega$ defined by $\nabla e_1=\omega e_2$, the horizontal lifts are $X=v-\omega(v)V$, $H=Jv-\omega(Jv)V$, where $J$ is the positive quarter-turn. These formulas and $d\omega=-K\,d\mathrm{area}$ give the stated signs.

Reversal interchanges the equations for $F$ and $F(x,-v)$. Thus regular extremals of $F$ satisfy the length equations of $F_e$ and $L$ by linearity. The averaged norm $F_e$ is Finsler. Indeed both summands have positive transverse velocity Hessian and positive values, which gives a positive definite Hessian of the squared average divided by two. The paths through each direction are therefore just those of $F_e$, by uniqueness with $g$-unit parametrization.

Let $l=F_e|_M$, $E=l+V^2l>0$. The common path field in this parametrization is
$$
 Z=X+qV,\qquad q=(Hl-XVl)/E .
$$
For a degree-one Lagrangian with restriction $h$, its velocity differential is represented by $hv+(Vh)Jv$. Taking the $Jv$ component of the length equation gives
$$
 XVh-Hh+qD=0.
$$
The same equation applied to $l$ gives the formula for $q$. In particular $q$ is odd under velocity reversal. Apply $V$ and use the commutators to get
$$
 XD+V(qD)=0,\qquad XE+V(qE)=0.                 \tag{1}
$$
The real function $D$ is odd and has no frequencies $\pm1$. If $D=0$, $h$ is a first harmonic, so $L$ is a smooth one-form. Its length equation in every direction means that its exterior derivative is zero. It is exact on $S^2$.

## 3. A lowest-mode estimate

For an angular function write $u_m$ for its $m$-th Fourier mode, or its scalar coefficient when an angular coordinate has been fixed. Suppose the modes of $D$ below positive odd $m\ge3$ vanish, in absolute order. A sufficient condition for $D_m=0$ identically is
$$
 |(qD)_{m-1}|\le C |D_m|.                       \tag{2}
$$
We allow local constants in smooth oriented frames.

Here are details. In an oriented conformal coordinate $z$ with metric $\lambda^2|dz|^2$ the coefficient of frequency $m-1$ of $XD$ is $\lambda^{-1}\partial_{\bar z} D_m$ plus a smooth multiple of $D_m$. Indeed $X$ has just the raising and lowering parts and the base derivative is $\lambda^{-1}(e^{i\theta}\partial_z+e^{-i\theta}\partial_{\bar z})$. By (1) and (2),
$$
 |\partial_{\bar z}D_m|\le C'|D_m|.
$$
Locally $D_m$ is a nonvanishing continuous factor times a holomorphic function. To verify this, put $b=(\partial_{\bar z}D_m)/D_m$ off the zero set and zero on it. Solve $\partial_{\bar z}u=b$ locally by the Cauchy transform after a cutoff. The solution is continuous and locally in $W^{1,p}$ for finite $1<p<\infty$ by the standard interior estimates for $\bar\partial$ and Sobolev embedding. Then $e^{-u}D_m$ has distributional $\bar\partial$ zero, as required.

Consequently either the section vanishes identically or all its zeros are isolated with positive local index. Under an oriented conformal change $\zeta=\zeta(z)$ the coefficient transforms by $e^{-im\arg\zeta'}$. Multiplication by $\lambda^m$ thus gives the coefficients of a section of the $m$-th tensor power of the canonical bundle. Its degree is $-2m$, contradicting the index sum in the latter case.

We shall also use the elementary weak version when $q=0$. If $D\in L^2$ solves (1) in distributions and has the same missing low modes, the lowest-mode equation is a scalar $\bar\partial$ equation with a smooth zeroth-order coefficient. A smooth local integrating factor makes it holomorphic. The same degree argument gives vanishing, successively at every order.

## 4. Sign changes and low angular degree

**Interpolation lemma.** Let $d$ be a real smooth antipodally odd function on the circle with no first harmonic and at most six cyclic sign changes. Then for any smooth odd test function $\phi$, possibly complex,
$$
 \left|\int_0^{2\pi} d(\theta)\phi(\theta)\,d\theta\right|
 \le C\|\phi\|_{C^5}|d_3|.                       \tag{3}
$$

If $d$ is nonzero, oddness implies that half its cyclic sign count is odd. Indeed start at a nonzero point and read the successive signs up to the antipode. The second half repeats them negated. Two total changes are impossible, since a first harmonic with zeros in the two transition gaps could then be chosen with the sign of $d$. Thus there are six. Choose three transitions $\alpha_1,\alpha_2,\alpha_3$ modulo $\pi$, using any point in a zero gap where necessary. They are distinct modulo $\pi$, and
$$
 B(\theta)=\prod_{j=1}^3\sin(\theta-\alpha_j)
$$
has, up to a global sign, the sign of $d$ where $d\ne0$. Therefore $\int |dB|=|\int dB|\le C_0|d_3|$, by the frequencies of $B$.

Set $z=e^{2i\theta}$, $z_j=e^{2i\alpha_j}$ and interpolate $\Phi(z)=e^{3i\theta}\phi(\theta)$ at the three nodes by a quadratic polynomial $P$. This is well defined by oddness. Uniformly even for nearly coincident nodes,
$$
 \|P\|_{\rm coeff}\le C_1\|\phi\|_{C^5},
 \qquad |\Phi(z)-P(z)|\le C_1\|\phi\|_{C^5}\prod_j |z-z_j|.
$$
Indeed divided differences of order $k\le3$ of a Laurent monomial $z^r$ on the unit circle are bounded by $C(1+|r|)^k$. For $r\ge0$ the divided difference is the complete homogeneous sum of degree $r-k$ in the $k+1$ nodes (zero if $r<k$). For $r=-l<0$ it is $(-1)^k$ times the product of the inverse nodes times the complete homogeneous sum of degree $l-1$ in the inverse nodes. Both follow by the divided difference recursion. Summing the Fourier series uses only $\sum_r(1+|r|)^3|\widehat\Phi(r)|\le C\|\phi\|_{C^5}$. Newton interpolation now gives both estimates. The error is bounded by a multiple of $|B|$, and $e^{-3i\theta}P(z)$ has frequencies $-3,-1,1$. This proves (3).

Apply the lemma to $d=D(x,\cdot)$ and $\phi=q e^{-2i\theta}$. This proves (2) at $m=3$ on the fibers with at most six changes. It also holds wherever $q$ has only frequencies $\pm1$, regardless of the number of changes. If these cases cover all fibers, $D_3$ vanishes. By (3) the low-change fibers now vanish entirely. On every remaining fiber $q$ has only frequencies $\pm1$, so (2) holds successively for $m=5,7,\ldots$ and $D=0$. The complementary condition of at least ten changes and some nonzero higher harmonic of $q$ is open, as witnessed by ten strict alternating signs and one nonzero coefficient.

Finally assume $h$ has degree at most five. On a fiber with at least ten changes, $D$ has degree five with ten distinct unit-circle zeros. By (1), $qD$ has degree at most six, since $XD$ does and angular differentiation loses only the constant. Here the degree bound is imposed on all fibers, so horizontal differentiation has the claimed bound. Writing $\xi=e^{i\theta}$, the polynomial $\xi^6 qD$ is divisible by $\xi^5D$, which has degree ten, since the ten roots are shared. The quotient has degree at most two. Thus $q$ has degree at most one there, using continuity through the zeros. This proves Theorem 1.

## 5. Controlling the derivative lost by taking positive frequencies

We now allow arbitrarily many sign changes. All norms without subscripts are $L^2(M,\mu)$. Define a scale of norms in the angular variable by
$$
 \|w\|_{(s)}^2=\sum_{j\in\mathbb Z}(1+|j|)^{2s}\|w_j\|^2 .
$$
Multiplication by a function with uniformly bounded vertical derivatives through order three is bounded on $(3)$ and $(-3)$, by the product rule and duality.

For smooth real $D$ satisfying the first equation in (1), odd with missing first mode, put
$$
 u=\sum_{j\ge3}D_j,\qquad D=u+\bar u,\qquad
 r=Xu+V(qu).
$$
In particular $\|D\|^2=2\|u\|^2$. We claim
$$
 \|Hu\|_{(-3)}\le C\|D\|,\qquad
 \|r\|_{(3)}\le C\|D\|.                           \tag{4}
$$
Constants in this section are uniform for fixed $g$ and bounded $C^6$ norm of $q$.

Put $\eta_\pm=(X\mp iH)/2$. They shift frequency by $\pm1$, have adjoints $-\eta_\mp$, and $[\eta_+,\eta_-]=iKV/2$. Thus
$$
 \|\eta_- u_j\|^2-\|\eta_+ u_j\|^2
 =\frac j2\int_M K |u_j|^2\,d\mu .
$$
For odd $j\ge3$, the $(j-1)$ equation in (1) says
$$
 \eta_- u_j=-\eta_+u_{j-2}-i(j-1)(qD)_{j-1},
$$
starting with $u_1=0$. Consequently
$$
 \|\eta_+ u_j\|\le\|\eta_+u_{j-2}\|+
 \big((j-1)\|q\|_\infty+\sqrt{j\|K\|_\infty/2}\big)\|D\|.
$$
Summing gives $\|\eta_\pm u_j\|\le C j^2\|D\|$. The shifted outputs at a fixed frequency come from at most two indices, so this gives the first part of (4).

For the second part, $Xu$ has only positive frequencies and $X\bar u$ only negative ones. Thus
$$
 r_j=\begin{cases}
 -ij(q\bar u)_j&j>0,\\
 ij(qu)_j&j<0,\\
 0&j=0 .
 \end{cases}
$$
Every term couples opposite sides of the frequency origin. For $j>0$, for example,
$$
 \|r_j\|\le C j\sum_{m\ge3}(1+j+m)^{-6}\|u_m\|
          \le C' (1+j)^{-9/2}\|D\|
$$
by Cauchy–Schwarz and six vertical derivatives of $q$. The same bound holds for $j<0$ with $|j|$. This proves (4).

## 6. A positive multiplier

Let $\rho$ be a smooth positive function on $M$, and put
$$
 a=Vq+Z\log\rho,\qquad W=H+aV,\qquad
 B=K+Za-Hq+q^2-aVq+a^2.
$$
Suppose $B>0$ everywhere. We show
$$
 \sum_{j\ge3} j\|u_j\|^2\le C\|D\|^2 .              \tag{5}
$$
Only finitely many derivatives of the coefficients enter. In particular for fixed $g,\rho$ this is uniform with $q,E$ bounded in $C^7$ and $B,E$ bounded below by positive constants.

Divide by the positive transported density, putting $U=u/E$. Equation (1) gives $ZU=r/E$. The frame identities imply
$$
 [Z,W]=BV-qZ-aW .
$$
In the measure $d\nu=\rho\,d\mu$, $Z$ has divergence $a$ and $W$ has divergence $b=Va+W\log\rho$. Integrating the commutator against $\bar U$ cancels the entire $aW$ term. In detail,
$$
 \int B(VU)\bar U\,d\nu
 =\int\left((ZU)\overline{WU}-(WU)\overline{ZU}
                  +(b+q)(ZU)\bar U\right)d\nu .       \tag{6}
$$
The right side has absolute value at most $C\|D\|^2$. Indeed $ZU$ is bounded in $(3)$ by (4). The product rule for $WU$ and (4) bound it in $(-3)$ since $\|Vu\|_{(-3)}\le\|u\|$. Pair these norms using duality, absorbing the factor $\rho$ into the first argument. The last term needs only $L^2$.

On taking imaginary parts, the left side is
$$
 \operatorname{Im}\int A(Vu)\bar u\,d\mu,\qquad A=\rho B/E^2>0 ,
$$
since differentiation of the real denominator contributes a real term. If $Ru=\sum_{j\ge3}\sqrt j\,u_j$, then
$$
 \left|\operatorname{Im}\int A(Vu)\bar u\,d\mu
       -\int A|Ru|^2\,d\mu\right|
 \le C_A\|u\|^2 .
$$
Indeed symmetrizing the first form supplies $(j+k)/2$ on an index pair $j,k$, whereas the second has $\sqrt{jk}$. The difference is at most $|j-k|/2$. For each fixed difference, sum absolute products by Cauchy–Schwarz, then use $\sum_n |n|\|A_n\|_\infty<\infty$ by three vertical derivatives. This proves (5).

For clarity, expanding the coefficient of $V$ in the commutator gives $K+Za-Hq-aVq$ before expressing the horizontal part $-qX-aH$ in the new frame. The two squares in $B$ arise from that substitution. The positive multiplier condition is equivalently
$$
 B=K+Z(Vq)-Hq+q^2+\frac{Z^2\rho+(Vq)Z\rho}{\rho}>0 .       \tag{7}
$$

**Compactness consequence.** For a family as above the smooth solutions $D$ of norm one form a precompact subset of $L^2$. By (5) the squared $L^2$ tail after order $J$ is $O(J^{-1})$. For a fixed order, the two derivative bounds in Section 5 bound both horizontal derivatives, and $V$ acts by a fixed scalar. Since the fields constitute a frame on the compact manifold $M$, Rellich compactness applies to that order. A diagonal subsequence and the uniform tail bound prove the assertion.

In particular, for fixed $q,E$ satisfying (7) and (1) for $E$, the real space of smooth odd solutions $D$ with missing first modes is finite dimensional. Otherwise it would contain an infinite orthonormal sequence. Thus the possible smooth odd length summands solving the common Euler–Lagrange equation, modulo exact forms, span a finite-dimensional space by the kernel argument in Section 2.

## 7. Producing the multiplier and proving Theorem 2

At the Riemannian norm we have $q=0$, $E=1$. The condition needed is
$$
 \rho>0,\qquad X^2\rho+K\rho>0.                  \tag{8}
$$
For strictly positive curvature take $\rho=1$. We give the construction under the more general hypothesis of Theorem 2.

Write $\varphi_t$ for the flow of $X$. For each $p\in M$ there is a finite interval $[a_0,b_0]$ with $0$ in its interior on which the Dirichlet operator
$$
 -\frac{d^2}{dt^2}-K(\varphi_t p)
$$
has strictly negative first eigenvalue. Indeed take a nonzero normal Jacobi field between two conjugate points, in scalar form in a parallel frame, and extend by zero to an interval strictly larger on both ends, also containing zero in its interior. This $H^1_0$ test function has Rayleigh quotient zero. If the first eigenvalue were zero it would minimize the quotient and so solve the differential equation on the enlarged interval, impossible by uniqueness. Let $y$ be a positive first eigenfunction there, normalized arbitrarily. Thus $y''+K(\varphi_t p)y=c y$ with $c>0$ and $y'(a_0)>0>y'(b_0)$.

On a neighborhood of $p$ we have
$$
 y''(t)+K(\varphi_t z)y(t)\ge(c/2)y(t)
                    \quad(a_0\le t\le b_0).
$$
Take a smooth nonnegative cutoff $\psi$ supported in this neighborhood and positive at $p$. Define
$$
 \rho_p(x)=\int_{a_0}^{b_0} y(t)\psi(\varphi_{-t}x)\,dt.
$$
This is smooth, nonnegative, and positive near $p$. Integrating twice by parts in $t$ shows
$$
 (X^2+K)\rho_p(x)
 = y'(a_0)\psi(\varphi_{-a_0}x)-y'(b_0)\psi(\varphi_{-b_0}x)
   +\int_{a_0}^{b_0}(y''(t)+K(x)y(t))\psi(\varphi_{-t}x)\,dt
 \ge (c/2)\rho_p(x).
$$
Here the neighborhood estimate is applied at $z=\varphi_{-t}x$. A finite sum covering $M$ gives (8).

Keep this fixed $\rho$. If the conclusion of Theorem 2 were false we could take a sequence with $l\to 1$ in $C^{10}$, and nonzero $D$ normalized to $L^2$ norm one by scaling just the transport solution. The formulas of Section 2 give $q\to0$, $E\to1$ in $C^8$. In particular (7) holds with a uniform positive lower bound for all sufficiently late terms. By Section 6 a subsequence of $D$ converges strongly in $L^2$ to a real odd norm-one function without first modes. The distributional limit of (1) is $XD=0$. The weak lowest-mode argument of Section 3 forces this limit to be zero, a contradiction. This proves Theorem 2.

## 8. Bounded sign complexity without a curvature condition

**Theorem 3.** Fix any smooth Riemannian metric $g$ on the two-sphere, a smooth real angular velocity $q^0$ having only first harmonics, and a positive odd integer $M_0\ge 3$. There exists $\delta>0$ such that a geodesically reversible metric has the reversible-plus-exact decomposition whenever
$$
 \max_{0\le j\le M_0+2}\|V^j(q-q^0)\|_\infty<\delta
$$
and $D$ has at most $2M_0$ cyclic sign changes on every fiber.

In particular, near any Riemannian metric in the smooth topology, examples converging to it would require unbounded angular sign complexity. We can take $q^0=0$ for this application.

First, the interpolation proof of Section 4 works for $s$ transitions modulo $\pi$, $s\le M_0$ odd, by using $s$ nodes and interpolating $e^{is\theta}\phi(\theta)$ as a function of $e^{2i\theta}$. Divided differences through order $s$ are bounded by the $C^{s+2}$ norm. The product of $s$ sine factors and the interpolant times $e^{-is\theta}$ have only modes of absolute order at most $s$. Consequently, putting $p=q-q^0$, we have for every odd $m$ from $3$ to $M_0$
$$
 \|(pD)_{m-1}\|\le C_{M_0}\delta
       \sum_{3\le j\le M_0,\ j\ {\rm odd}}\|D_j\|
$$
by taking the test function $p e^{-i(m-1)\theta}$. The zero fibers contribute nothing.

The operator $A_m=\eta_-+i(m-1)q^0_{-1}$ from mode $m$ to mode $m-1$ is elliptic on the base, with zero kernel by the integrating factor and degree argument of Section 3. Thus
$$
 \|u_m\|_{H^1}\le C_m\|A_m u_m\|.
$$
Indeed the usual first-order elliptic estimate includes an extra $L^2$ term on the right, which can be dropped by compactness of $H^1$ in $L^2$ and the trivial weak kernel. Here one may use any fixed smooth bundle norms. The $(m-1)$ equation is
$$
 A_m u_m=-(\eta_++i(m-1)q^0_1)u_{m-2}
                         -i(m-1)(pD)_{m-1}.
$$
Starting at $u_1=0$, the finite induction bounds the sum of the $H^1$ norms by a fixed constant times $\delta$ times the sum of the $L^2$ norms. Taking $\delta$ sufficiently small gives vanishing through order $M_0$. The interpolation bound for arbitrary smooth odd tests now gives $D=0$, as claimed.

## 9. Scope

Neither the positive multiplier estimate nor the angular sign argument excludes all possible smooth sprays. Finite dimensionality by itself does not show that the solution space vanishes. An example, if one exists, must get outside the neighborhoods in Theorem 2 and exhibit the higher angular oscillations of Theorem 1. The unrestricted existence question remains open.
