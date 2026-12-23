# An exponent of 79/119 for the partial Hadamard deficit


**Theorem.** For every $\epsilon>0$, all positive multiples of four satisfy
\[
                   n-R(n)\ll_\epsilon n^{79/119+\epsilon}.
\]
Here $R(n)$ denotes the largest number of mutually orthogonal real sign rows of length $n$. In particular $n-R(n)\ll n^{83/125}$. The latter fixed exponent corresponds to $\delta=1/21$ below. No full Hadamard order outside the cited inputs is asserted.

The algebra is in [Two_cores.md](Two_cores.md), based on the block assertion and width conditions in [Power_saving.md](Power_saving.md). We prove the following analytic statement. Throughout, constants may depend on fixed exponents. Write $e(u)=\exp(2\pi i u)$.

**Quotient lemma.** Put $0<\delta<1/20$, $Q=n^{1/(6-\delta)}$, $N(u)=n/(4u^2+2)$, $X=n/Q^2=Q^{4-\delta}$. Let $K$ be a power of two at most $\log Q$, and let $a,h_*$ be any integers with $a$ odd. For all sufficiently large $n$ there exist an integer $q\in[Q,2Q]$, an integer $h$ and a prime $p$ satisfying
\[
 \begin{gathered}
 q\equiv-1\bmod 256K,\quad h\equiv h_*\bmod 8K,\qquad
 p\equiv a\bmod32K,\\
  Q^\delta(N(q)-h)\in I,\qquad Q^2\log(p/N(q))\in J,
 \end{gathered}
\]
where $I,J$ are any fixed closed positive intervals of nonzero length.

Using the intervals in [Coupled_primes.md](Coupled_primes.md), take $h_*=d+B_0+B_1$, $a=-4B_0-1$. For $n$ with small two-part, the widths there and the construction in [Two_cores.md](Two_cores.md) yield $n-R(n)\ll n/Q^2=n^{1-2/(6-\delta)}$. Large two-parts give the full order as before. Taking $\delta$ sufficiently close to $1/20$ proves the theorem.

The quotient lemma improves the earlier prime-pair method in two respects. We can use unrestricted integer exponential sums for the first step. For zeros close to one we include a direct proof of a classical type of density estimate at small conductor. This avoids a power loss from the thin set and makes the second step applicable to an **arbitrary** sufficiently large subset of the interval.

## First restriction

Choose $\lambda>0$ so small that $(1-\lambda)/20>\delta$. For any integer $j$ with $0<|j|\le Q^{\delta+\lambda}$ the fifth derivative of $jN(u)/(8K)$ has constant sign and magnitude comparable to
\[
                 \Lambda=|j|X/(K Q^5),\qquad
           Q^{-1-\delta}/\log Q\le\Lambda\le Q^{-1+\lambda}.
\]
Apply [D. R. Heath-Brown, *A new $k$-th derivative estimate*, Theorem 1](https://arxiv.org/pdf/1601.04493) with $k=5$, reversing the sign if necessary. On $[Q,2Q]$ this bounds the sum of $e(jN(u)/(8K)+bu)$ over integers $u$, uniformly in real $b$, by
\[
 \ll_\zeta Q^{1+\zeta}
        (\Lambda^{1/20}+Q^{-1/20}+Q^{-1/10}\Lambda^{-1/50})
           \ll Q^{1-\delta-\lambda'}
\]
for some $\lambda'>0$ on taking $\zeta$ sufficiently small. The same holds in our class modulo $256K$ by averaging additive twists.

Choose a fixed nonnegative smooth bump $\psi$ supported in the interior of $I$ with positive integral. The periodic weight
$\sum_{h\equiv h_*\ (8K)}\psi(Q^\delta(N(q)-h))$
has constant coefficient $Q^{-\delta}\int\psi/(8K)$, bounded absolute Fourier sum and tail $O(Q^{-10})$ for $|j|>Q^{\delta+\lambda}$ by repeated integration by parts. Hence the set $\mathcal A$ of suitable $q$ has size
\[
                      A\gg Q^{1-\delta}/\log^2 Q .              \tag{1}
\]
Only the size and the constraint $q\in[Q,2Q]$ will matter in finding the prime $p$.

## A density bound near one

For a primitive character $\chi$ of conductor $D_0\le(\log T)^2$ (including conductor one), and $37/40\le \alpha\le1$, we need
\[
 \#\{\rho=\beta+i\gamma:L(\rho,\chi)=0,\ \beta\ge\alpha,\
                    T\le|\gamma|\le2T\}
         \ll T^{1.92(1-\alpha)}\log^C T.                       \tag{2}
\]
All $C$ in log losses here and below denote absolute constants, allowed to change. We give the argument for uniformity. Assume $T$ large.

At such a zero
\[
 L(\rho,\chi)=\sum_{m\le T^{3/5}}\chi(m)m^{-\rho}
                              +O(T^{-0.055}\log^C T).
\]
Indeed split the range from $T^{3/5}$ to $T^2$ into dyadic segments $m\asymp V$. The exponential sum for $m^{-i\gamma}$ on each subinterval, twisted by $\chi$, is $O(D_0(\sqrt T+V/\sqrt T))$ by finite additive Fourier expansion and the second derivative test. Partial summation gives the stated bound, since $1/2-(3/5)(37/40)=-0.055$. Beyond $T^2$ use periodic summation by parts, costing $O(D_0(1+T)(T^2)^{-\beta})$, with an additional integral term $O((T^2)^{1-\beta}/T)$ for zeta by Euler summation.

Multiply by $\sum_{l\le T^{3/20}}\mu(l)\chi(l)l^{-\rho}$, of size $O(T^{(3/20)(1-\beta)}\log T)$. The error is $o(1)$. The product of the two polynomials has constant term one, all coefficients between 2 and $T^{3/20}$ zero, length at most $T^{3/4}$ and coefficients bounded in absolute value by the divisor function. For each zero choose a dyadic segment $V<m\le 2V$, $T^{3/20}\le V\le T^{3/4}$ (start the subdivision at $T^{3/20}$), on which the polynomial has absolute value $\gg1/\log T$.

For each segment raise its polynomial to the least positive integer power $k$ such that $L=V^k\ge T^{0.48}$. Then $k\le4$ and $L\le T^{0.96}$, the upper bound following from minimality if $k\ge2$. The resulting coefficients $a_m$ are supported on $L<m\le 2^k L$ and bounded by $d_{2k}(m)$, so $\sum |a_m|^2\ll L\log^C T$ by $d_r^2\le d_{r^2}$ and the elementary divisor sum bound. The prime-power inequality follows by assigning a nonnegative integral table to each pair of weak compositions with the same sum, using the two compositions as margins.

Let $R$ count the zeros assigned to this segment. For each, the scalar product of the coefficient vector and the vector with conjugate entries $(m/L)^{-\beta}m^{-i\gamma}$ has magnitude $\gg L^\alpha/\log^4 T$. Make the products positive by phases and use Cauchy–Schwarz on their sum. For each pair of ordinates with difference $t$ the inner product of the corresponding vectors is bounded by
\[
                  \ll L/(1+|t|)+L^{1/2}T^{1/6}.
\]
Indeed partial summation removes the real powers. For $|t|\le1$ use the trivial bound, and for $1<|t|\le L$ use the first derivative test for $-(t/2\pi)\log m$, whose derivative stays away from integers by $\gg |t|/L$. For $L<|t|\le L^{3/2}$ use the second derivative estimate $O(\sqrt{|t|}+L/\sqrt{|t|})$. For $|t|>L^{3/2}$ use the classical third derivative estimate $O(L^{1/2}|t|^{1/6}+L|t|^{-1/6})$.

The local zero count per unit interval is $O(\log T)$ including multiplicity. Hence
\[
            R^2 L^{2\alpha}\ll L\log^C T
                   (RL+R^2 L^{1/2} T^{1/6}).
\]
The second term is absorbed because $0.48(2\alpha-3/2)\ge0.168>1/6$. This gives $R\ll L^{2(1-\alpha)}\log^C T$. Summing over the segments proves (2).

## The short prime interval

Use the normalized sum $\mathcal P$ and formula (3) of [Coupled_primes.md](Coupled_primes.md) with $w_q=\mathbf1_{\mathcal A}(q)$ on **integers**, $S=A$, $D=32K$, and a smooth nonnegative $W$ of positive integral supported inside $J$. Explicitly, up to $o(A)$,
\[
 \begin{split}
 \varphi(D)\mathcal P
   &= V(1)A-\sum_{\chi\bmod D}\overline{\chi(a)}
           \sum_{\rho_{\chi^*}} V(\rho_{\chi^*})
                              \sum_{q\in\mathcal A}N(q)^{\rho_{\chi^*}-1},\\
 \mathcal P&=\sum_{q\in\mathcal A}\frac{Q^2}{N(q)}
     \sum_{l\equiv a\ (D)}\Lambda(l)W(Q^2\log(l/N(q))),\qquad
 V(s)=\int W(v)\exp(sv/Q^2)\,dv.
 \end{split}
\]
Here $\Lambda(l)$ is the von Mangoldt function, distinct from the earlier derivative scale. Restrict to $|\gamma|\le Q^{2.01}$ by rapid decay. Split into dyadic heights (including $|\gamma|\le2$) with upper endpoint $T$, and strips in $\beta$ of width at most $1/\log Q$ with upper endpoint $\sigma$, cutting also at $37/40$. All $\beta\le1/2$ are grouped together with $\sigma=1/2$.

For $\beta\le37/40$ apply the fourth moment calculation (4)–(5) of [Coupled_primes.md](Coupled_primes.md), using again the bound $c=2.41$ in the density estimate recalled in [Koukoulopoulos, (1.2)](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf). For composite $q$ the coefficients on squaring the partial polynomial obey
\[
   \sum_m |d_m|^2 \le \max_{m\le 4Q^2} d_2(m)\, A^2\ll_\zeta Q^\zeta A^2
\]
for each $\zeta>0$, by Cauchy and the divisor bound. This is the only change. The resulting error per group divided by $A$ is
\[
        \ll_\zeta Q^{-(4-\delta-1.5c)(1-\sigma)+\delta/2+\zeta}.
\]
Indeed the sampled fourth moment supplies $Q^{1/2} A^{-1/2}$ up to $Q^\zeta$ and powers of $1+T/Q^2$, the latter absorbed by $V$. The exponent is strictly negative for small enough $\zeta$ since $0.335\cdot0.075=0.025125>0.025$.

For $\beta>37/40$ simply bound each inner sum by $O(A X^{\sigma-1})$. For $T\le Q^{3/2}$ the same density estimate counts the zeros by $O(Q^{3.615(1-\sigma)}\log^C Q)$. For greater heights, (2) applies to each primitive character since $D\ll\log Q$. Allowing for decay of $V$, the weighted count is $O(Q^{3.84(1-\sigma)}\log^C Q)$. Since $X\ge Q^{3.95}$, the error per group divided by $A$ is at most
\[
                 \ll Q^{-0.11(1-\sigma)}\log^C Q .
\]
The Vinogradov–Korobov region and small-height discussion in §4 of [Coupled_primes.md](Coupled_primes.md) show that this saves every power of $\log Q$ in each nonempty group. Summing the errors, then removing higher prime powers as there, proves the quotient lemma.

### Uniformity for applications

The proof allows $n=Q^{6-\delta}$ with $-o(1)\le\delta\le1/20-\epsilon_1$ for fixed $\epsilon_1>0$, including varying $\delta$. One can shrink either interval by a factor $Q^{o(1)}$ in a fixed compact set, subject for the prime interval to the more precise restriction below. For the first restriction use a smooth bump inside a subinterval of length $\min(1,Q^\delta)$ times the original length to ensure bounded overlap in the $h$-sum. The resulting first set has size at least $Q^{1-\max(0,\delta)-o(1)}$ and the harmonic cutoff can be $Q^{\max(0,\delta)+\lambda}$. The fifth derivative estimates acquire at most a factor $Q^{o(1)}$. 

For the prime interval $J$, any shrinking by at most a fixed power of $\log Q$ is allowed. Normalize the bump to fixed integral. Its derivative bounds cost only powers of $\log Q$ in every use of Mellin decay, including near one. The number of squares in each prime interval is $O(1+\sqrt X/Q^2)$ and the same upper bound holds separately for every higher power. This is negligible in the normalization even when $\delta\le0$. The moduli may also have any fixed polylogarithmic size if powers of two. In that case the conductor limit in (2) may be enlarged to $(\log T)^B$ for any fixed $B$ by the same proof.

