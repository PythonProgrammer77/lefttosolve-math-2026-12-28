# Two extensions of a conductor test for fair exits of integer walks

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial result for Timothy Chow's [MathOverflow question 195198](https://mathoverflow.net/questions/195198). The general question remains open. This is an ordinary mathematical proof awaiting review.*

## 1. Result

Let a random walk on the integers start at zero, take independent steps with a fixed finite law, and stop on first leaving $(-n,n)$. Call it eventually fair if the two exit sides are equiprobable for every sufficiently large integer $n$. Discard holding steps and divide the jump sizes by their gcd. These operations preserve eventual fairness, using barriers divisible by the gcd for the second operation. We consider nontrivial walks and assume that the remaining probabilities are rational. Write $P(z)=\mathbb E z^X$ for the resulting step law and $[-a,b]$ for its extreme range.

Under eventual fairness the drift is zero by the strong law, and $a,b>0$. Among the roots of $z^a(1-P(z))$, the only one on the unit circle is the double root at $1$, by the gcd condition and positive variance. Retain the inside roots and replace the outside roots by their reciprocals, keeping the two multisets separate. These are the stable nodes. Suppose they have the form
$$
 x^k\eta,\qquad 0<x<1,\qquad k\in\mathbb Z_{>0},\qquad \eta^M=1
$$
with $M$ odd and minimal. Normalize the gcd of the occurring $k$ to one. Assume the conjugates of $x$ are confined to $x,x^{-1}$. This last condition is the trivial Galois shift assumption in [jeanfelixM's conductor criterion](https://github.com/jeanfelixM/open-math-agents/blob/42e9a8e2822b38ba0e83805183a92f0659b2dc3c/research-dec14/mo-195198/chow-torsion/conductor.md).

Here is the setup of that criterion. If $x$ is rational, symmetry already follows by [the local arithmetic criterion](https://github.com/jeanfelixM/open-math-agents/blob/42e9a8e2822b38ba0e83805183a92f0659b2dc3c/research-dec14/mo-195198/chow-torsion/arithmetic.md). Otherwise $x$ is quadratic of norm one. If an automorphism fixing the phases inverts $x$, the two multisets coincide by rationality of the walk and complex conjugation. Equality of the multisets implies symmetry by factoring $1-P$, since its number of inside roots is $a-1$ and of outside roots is $b-1$. These counts follow from the zero winding number of $(1-P(z))/((1-z)(1-z^{-1}))$ on the unit circle, where its real part is positive.

In the remaining case inversion of $x$ acts through a nontrivial even quadratic character $\chi$ of the units modulo $M$. Denote its conductor by $f$. It is the product of the odd primes on which the quadratic character is nontrivial, because the kernels of reduction from odd prime powers to primes have odd order. In particular $f$ has a prime factor at least five, since the character modulo three alone would be odd.

**Theorem.** With these hypotheses, eventual fairness forces symmetry if $M/f$ is any power of an odd prime or the product of two distinct odd primes. In particular this covers all odd $M$ with at most three prime factors counted with multiplicity, under the stated trivial shift and rationality hypotheses.

The cited conductor criterion covers $M/f$ equal to one or prime. We use its spectral and arithmetic inputs. Our additional arguments select the largest possible residue order on either side of the product test, separate simultaneous contributions by varying a phase, and use the larger of two primes to resolve a possible tie at the smaller one. No layer is required to carry a phase of order $M$.

## 2. Inputs and notation

Assume asymmetry. Let $F_k(\eta)$ be the multiplicity of $x^k\eta$ on the inside list minus its multiplicity on the inverted outside list. For any unit $j$ modulo $M$,
$$
 F_k(\eta^j)=\chi(j) F_k(\eta).
$$
Indeed an automorphism either preserves the two lists or exchanges them, and conjugation removes the possible sign reversal on the phase exponent. Thus a discrepancy occurs at every primitive phase of its order, or at none. An order supporting one must be divisible by $f$, since its stabilizer lies in the kernel of $\chi$. Denote an orbit with discrepancies by $(k,u)$ if the phase order is $fu$, where $u\mid M/f$. There is at least one such orbit.

We record the precise previous inputs.

* Write $g$ for the first occupied layer. All phases at layers $k<2g$ are matched, meaning equal multiplicities and equal local interpolation functionals. Also, at the first layer having phases outside any fixed subgroup, all phases there outside that subgroup are matched. These statements follow from the singleton terms of [the spectral expansion, Sections 1 and 3](https://github.com/jeanfelixM/open-math-agents/blob/42e9a8e2822b38ba0e83805183a92f0659b2dc3c/research-dec14/mo-195198/walkinverse_spectral.md). Any other contribution to that frequency uses products from earlier layers, with at least two factors counted with repetition. At a matched sample $x^h\theta$ all primitive phases of order $s=\operatorname{ord}(\theta)$ are available in the two instances of matching just described. We may vary $\theta$ over this orbit.
* As in [the product test, Section 2](https://github.com/jeanfelixM/open-math-agents/blob/42e9a8e2822b38ba0e83805183a92f0659b2dc3c/research-dec14/mo-195198/chow-torsion/prime-power.md), equality of leading interpolation coefficients gives
$$
 \prod_{k,\eta}(1-\eta x^k)^{F_k(\eta)}
 =
 \prod_{k,\eta}(1-\eta\theta^{-1}x^{k-h})^{F_k(\eta)}.      \tag{1}
$$
Only nonzero exponents occur. To see the formula, divide the two normalized products of linear factors $(1-x^k\eta z)/(1-x^k\eta)$ over the two lists. The common zero at $1/(x^h\theta)$ cancels, and the remaining ratio there equals one by matching. Equality of the derivatives of the two normalized products at $1$ also gives
$$
 \sum_{k,\eta} F_k(\eta)\frac{\eta x^k}{1-\eta x^k}=0.     \tag{2}
$$
* By the quadratic residue-order estimate in [Section 5 of the same work](https://github.com/jeanfelixM/open-math-agents/blob/42e9a8e2822b38ba0e83805183a92f0659b2dc3c/research-dec14/mo-195198/chow-torsion/prime-power.md), for any positive $D$ divisible by $f$ there is a prime of the number field at which $x$ reduces to an element of multiplicative order exactly $D$, except possibly $D=10$ and $x+x^{-1}=3$. Extend the prime to contain the phases. Its residue characteristic cannot divide $D$, and reduction is injective on the $D$-th roots of unity.

## 3. Testing the maximal period

For a sample put $b_0=\operatorname{lcm}(s,f)/f$. Define
$$
 N=\max_{(k,u)} ku,\qquad
 R=\max_{(k,u)} |k-h|\operatorname{lcm}(u,b_0),\qquad
 D=f\max(N,R).                                            \tag{3}
$$
These maxima use the discrepant orbits only. All $k\ge2g$. If $fN=10$, the only possible discrepancy is at layer $2$ and order $5$. In the exceptional case $x+x^{-1}=3$, (2) rules it out. Indeed the contribution is a nonzero multiple of the quadratic Gauss sum modulo five times $\sum_{j\ge1}\chi(j)(x^2)^j$, nonzero since $x^2<1/2$ and the first term dominates. Thus we can use the residue-order estimate whenever needed.

At a prime of order $D$, a factor $1-\xi x^t$ for $t\ne0$ and $\xi^L=1$ can have positive valuation only if $D\mid |t|L$. At equality $D=|t|L$ the phase giving positive valuation is unique and primitive of order $L$. In particular if $R<N$ and exactly one orbit attains $N$, the left side has nonzero valuation and the right side has zero valuation, provided terms with $k=h$ are units.

We use only the sample at $g$, with no discrepancies at that layer, or a first sample acquiring a specified new prime power in its phase order. In the latter case, if that prime divides $D$ and every discrepant phase at $h$ lacks that power, the $k=h$ terms are units. In fact $\eta/\theta$ then has order divisible by that prime, which survives reduction. We check this condition when using such samples.

Suppose $R\ge N$. For an orbit attaining $R$ with $k>h$, necessarily $b_0\nmid u$, since $(k-h)u< N$. Write
$$
 L=f\operatorname{lcm}(u,b_0),\qquad
 \eta=\theta\,\xi,\qquad
 \overline{\xi}=\overline{x}^{-(k-h)},\quad \xi^L=1.        \tag{4}
$$
The bar here means reduction. Equation (4) specifies the only phase that could contribute on the right. It contributes precisely when its order is $fu$. For a negative offset the same description holds with the opposite exponent. All possible contributions below have the stated $L$ and $|k-h|L=D$. The left valuation is constant as the sample varies, and zero if $R>N$.

Here are useful details on varying the sample. At any prime $\ell$ where $\theta$ has the full $\ell$-part of $L$, one can select the $\ell$-part of the order of $\theta\xi$ to be any power from one through that full part. In additive coordinates modulo $\ell^e$ the exponent of $\xi$ is a unit. Add a unit that cancels to the required precision, or avoid cancellation for full order, possible since $\ell$ is odd. If the sample has a smaller part, the full part of $\xi$ persists. Choices at different primes are independent. For several orbits with the same $L$ and the same signed offset, $\xi$ is the same, so prescribing the resulting order selects at most one orbit. At primes of $f$ outside the varying extra factors, always keep full order when selecting a desired orbit.

## 4. A prime power beyond the conductor

Let $M/f=p^e$, with $p$ odd and $e\ge1$. First sample at $g$. If $R\ge N$, every maximizing orbit has $u<b_0$ and hence $L=fb_0$, and the positive offset $k-g$ is fixed. By varying the $p$-part in (4) we can make the resonant phase have the full order $fb_0$, giving no contribution, or give it the order $fu$ of any maximizing orbit, giving just one nonzero contribution. This contradicts constancy. The same argument works at another matched sample if all maximizing offsets are positive, $R>N$, and zero offsets are units.

Consequently $R<N$ at $g$, and at least two distinct orbits tie for $N$. Write $ku=k'u'=N$ with $u<u'$, so $k\ge p k'$. Take the first sample whose phase order does not divide $fu$. Its layer $h$ is at most $k'$, and $b_0>u$. All phases at earlier layers, and all discrepant phases at layer $h$, have orders dividing $fu$. Thus
$$
 R\ge(k-h)b_0\ge (1-1/p) p N>N.
$$
Negative offsets give at most $h b_0$, strictly smaller than $(k-h)b_0$. The prime $p$ divides $D$ because positive maximizers have $L=fb_0$. This verifies the unit condition for zero offsets. The same variation now gives a contradiction. For $M=f$ the first sample has $R<N$ with a unique left maximizer, which suffices directly.

## 5. Two distinct primes beyond the conductor

Write $M/f=pr$, where $3\le p<r$ are primes. The letters $p,r$ are allowed to divide $f$. Let $A,B,C,E$ be the greatest discrepant layer of relative order $u=1,p,r,pr$, respectively, using zero if absent. Thus
$$
 N=\max(A,pB,rC,prE).
$$
Let $h_p,h_r$ be the first layers acquiring respectively the full $p$-part and full $r$-part of $M$. Both exist by minimality of $M$. At either layer use a phase acquiring that power. In particular $b_0$ is either the corresponding prime or $pr$. At the layer itself no discrepancy has that full prime power, and $D$ is divisible by the prime whenever $R\ge N$, because it then divides every maximizing $L$. This verifies the zero-offset condition at all uses of these samples.

We detail three separation rules for $R\ge N$.

1. **Sample with $b_0=pr$.** If all maximizing offsets are positive, they have common $L=fpr$ and common offset. Prescribe full order in (4) to kill all contributions, or prescribe one maximizing order to get just that orbit. If $R>N$ and both signs are possible but all maximizers lack the extra $r$-power, first select the $r$-part for a desired sign and orbit. For the opposite sign the unit exponent of $\xi$ changes to its negative, so there is no cancellation modulo $r$ for that sign. It cannot contribute. Complete the selection at $p$ and the other primes. As the left valuation is zero, the resulting single contribution is impossible.
2. **Sample with $b_0=r$.** Suppose all maximizing orbits have $u=1$ or $p$. The possible values of $L$ are $fr$ and $fpr$. A contribution requires cancellation modulo $r$ in the full $r$-primary component. These cancellation residues of the sample are distinct for different pairs of sign and $L$. Indeed for the same sign the root of order $fr$ in (4) is the $p$-th power of the one of order $fpr$ when both occur, by the equality $|k-h|L=D$. Changing the sign inverts the root. The four multipliers $1,-1,p,-p$ are distinct modulo $r$, since $p\le r-2$. Thus we can isolate a desired contribution, adjusting its order precisely by Section 3. If $R>N$, this suffices. If $R=N$ and only positive offsets occur, one can also avoid both cancellation residues, since $r-1\ge4$. This contradicts constancy.
3. **Sample with $b_0=p$ and only positive maximizing offsets.** The only possible maximizing relative orders are $1,r$. A single such orbit is impossible by varying the $p$-part to give it either zero or nonzero valuation. Thus a tie would require
$$
 p(A-h)=pr(C-h)\ge N,\qquad C>h.                         \tag{5}
$$

In fact (5) is impossible for any positive $h$. Write $t=C-h$. Then $A=C+(r-1)t$ and $pt\ge C$ since $N\ge rC$. Hence $A>2C$. Use the sample at $h_r\le C$. The orbit of layer $A$ gives
$$
 R\ge r(A-h_r)\ge r(r-1)t>prt\ge N.
$$
For $b_0=pr$ all maximizers have positive offset, since $A>2h_r$ and all multipliers are $pr$. For $b_0=r$ a negative offset necessarily lacks the extra $r$-power, and positive maximizers also lack it by $R>N$. Rule 1 or 2 gives the contradiction.

Now apply the rules at $g$. All offsets are positive. When $b_0=1$, $R<N$ automatically. Otherwise the rules and the exclusion of (5) also give $R<N$. Thus at least two of $A,pB,rC,prE$ equal $N$. We consider all ties.

* If $A=N$ and $C$ or $E$ is positive, then $h_r\le N/r$ and $R\ge r(A-h_r)>N$. For $b_0=pr$ all maximizing offsets are positive since $A>2h_r$. For $b_0=r$ all maximizers lack the extra $r$-power, by first occurrence for negative offsets and by $R>N$ for positive ones. Both alternatives are impossible. If $C=E=0$, then $pB=N$. Sample at $h_p\le B=N/p$. We have $R\ge p(A-h_p)>N$ and all maximizing offsets are positive, since all multipliers equal $b_0$ and $A>2h_p$. Rules 1 and 3 finish this case.
* Suppose $pB=N=prE$. Then $h_r\le E=B/r$ gives $R\ge pr(B-h_r)>N$. For $b_0=pr$, $B>2h_r$ excludes negative maximizers. For $b_0=r$, all maximizers lack the extra $r$-power as before.
* Suppose $rC=N=prE$. Sample at $h_p\le E=C/p$. Now $R\ge pr(C-h_p)>N$. Even a multiplier of $pr$ on a negative offset gives at most $prh_p$, strictly smaller. Apply rule 1 or 3.
* The remaining tie is $pB=N=rC$. Sample at $h_r\le C$. Then
$$
 R\ge pr(B-h_r)\ge pr(B-C)=(r-p)N>N.
$$
For $b_0=r$ apply rule 2 as before. For $b_0=pr$, a positive maximizing layer must be at least $B$ since all multipliers are equal. Both $C$ and $E$ are strictly smaller than $B$. Negative offsets also lack the extra $r$-power by first occurrence. Thus the signed part of rule 1 applies.

All ties are impossible. This proves the theorem. $\square$

## Scope of the checks

The accompanying script checks the period comparisons on small integer data, including both signs, and the local choices of phase residues. The proof handles unbounded layers and arbitrary multiplicities. It uses the earlier spectral and primitive-divisor results cited above. No assertion is made here for general higher multiplicative rank, nontrivial Galois shifts, or arbitrary real jump probabilities.
