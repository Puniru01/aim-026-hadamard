# Choosing the widths for scalar packet filling


This note supplies the arithmetic parameters in [Scalar packet filling](Packet_filling.md). It uses the small-conductor zero detector of [Stage XXXIV, EX](../../StageXXXIV/Maximum/Exponent_194_299.md), with a finer choice of its parameters. No prime or second power-sized variable is required in the long coordinate. A lower sieve restricts its number of prime factors to a fixed bound.

Fix $0<\theta<4/21$ sufficiently close to $4/21$. Write
\[
      N=U^{3-\theta},\qquad X=N/U=U^{2-\theta}.
\]
Suppose $K,W$ are powers of two with $KW=o(\log\log U)$. Use distinct primes $q,t$ between $(\log U)^{1/10}$ and twice that size satisfying
\[
                q\equiv-1,\quad t\equiv1\pmod{256KW}.
\]
They exist by Siegel–Walfisz, since $256KW$ is at most a fixed power of the logarithm of this smaller scale. Put $Q=qt$.

**Width lemma.** For any integer $h_*$ and odd integer $B_0$, there exist an integer $l$, a positive integer $h$ and a prime $\pi$ satisfying
\[
 \begin{gathered}
     l\equiv-1\pmod{256KW},\qquad
     U\le P=Ql\le1.005\,U,\qquad h\equiv h_*\pmod{8KW},\\
     0.038\le\frac{U^\theta}Q
              \left(\frac{N}{4P+Q+2}-h\right)\le0.039,              \tag{1}\\
     \pi\equiv4qB_0-1\pmod{32KqW},\qquad
     -0.04\le\frac Uq\log\left(\frac{\pi}{N/(4P+4q)}\right)
                     \le-0.02 .                                   \tag{2}
 \end{gathered}
\]
The number of prime factors of $l$, counted with multiplicity, is bounded by a constant depending only on $\theta$. The choices of $K,W$ may depend on this bound.

## 1. Sifting the long coordinate

Weight each possible $l$ in the stated progression and interval by periodizing a fixed nonnegative smooth bump $\psi$ of positive integral supported inside the interval in (1). That is, sum the value at the middle argument of (1) over $h$ in its progression. The Fourier expansion in $N/(4P+Q+2)$ has constant coefficient
\[
             c_0=\frac{Q U^{-\theta}}{8KW}\int\psi ,
\]
absolute coefficient sum $O(1)$ and negligible tail $O(U^{-10})$ above $|j|=U^{\theta+\lambda}$ for any fixed $\lambda>0$. This follows by rapid decay. Each weight is bounded by a constant.

For any odd divisor test $b\mid l$, $b\le U^\xi$, let $A_b$ be the weighted count. There exist sufficiently small positive $\lambda,\xi$ depending only on $\theta$ for which
\[
 A_b=\frac{Y}{b}+O(U^{1-\theta-2\xi}),\qquad
             Y=c_0\frac{0.005 U}{256KW Q}=U^{1-\theta-o(1)}.      \tag{3}
\]
Indeed the summation progression has step $256KW b$. In its integer parameter of scale $V\asymp U/(256KW Qb)$ each nonzero Fourier phase in cycles is a reciprocal monomial with shift $O(1)$, on phase scale $T\asymp |j|X/(8KW)\le U^{2+\lambda}$. Apply [Bourgain, Theorem 6](https://arxiv.org/pdf/1408.5794) with exponent pair $(13/84+\eta,55/84+\eta)$, as in EX (3). The fixed-order derivatives have the monomial form with relative errors $O(1/V)$, and $T/V$ is large. The resulting sum is
\[
                \ll V^{1/2} T^{13/84+\eta}
                  \ll U^{17/21+13\lambda/84+(2+\lambda)\eta}.
\]
Since $1-\theta>17/21$, the parameters can be chosen as asserted.

Here are details of a lower sieve using just (3). Let $z=U^\alpha$ for a sufficiently small constant $\alpha>0$. Split odd primes up to $z$ into the intervals
\[
                    (z^{2^{-i-1}},z^{2^{-i}}],\qquad i\ge0,
\]
omitting empty intervals. In each block let $U_i$ be inclusion-exclusion through the even order $2(H+i)$, with $H$ a large fixed integer. Write $L_i$ for the truncation one order earlier. The indicator of having no such prime divisor is between $L_i$ and $U_i$, with $U_i\ge0$. A lower bound for the joint indicator is
\[
          \prod_i U_i-\sum_i(U_i-L_i)\prod_{j\ne i}U_j .           \tag{4}
\]
This follows by telescoping between the upper product and the true product. Every divisor appearing is at most $z^{4H+4}$, taken below $U^\xi$. Its absolute coefficient is bounded by one plus the number of blocks, $O(\log\log U)$. Hence the total error from (3) is negligible.

In the main terms this computation is independent divisibility with probabilities $1/p$ for primes $p$. Mertens' estimates give an absolute upper bound $C$ for the sum of the probabilities in each block and an absolute lower bound $c>0$ for the no-divisor probability there. The expected value of $U_i-L_i$ is at most $C^{2(H+i)}/(2(H+i))!$. Taking $H$ sufficiently large makes the sum of these estimates less than $c/2$. By independence the expectation of (4) is at least half the product of the no-divisor probabilities, hence $\gg1/\log U$. We obtain a set of distinct successful $P$ of cardinality
\[
                           A\ge U^{1-\theta-o(1)} .                 \tag{5}
\]
Every prime factor of $l$ exceeds $z$, so $2/\alpha$ suffices for the promised bound.

## 2. The short prime interval

The denominators $D_P=4P+4q$ are distinct integers of size comparable to $U$. Put $Z_P=N/D_P$, modulus $D=32KqW\le (\log U)^{0.12}$ and $b_0=4qB_0-1$. This is a reduced class, as $D$ is supported on $2$ and $q$. Use a nonnegative smooth weight $w$ of positive integral supported in $(-0.04,-0.02)$ and put
\[
               V(s)=\int w(v)e^{s v q/U}\,dv .
\]
As in [Coupled Primes, §2](../../StageXXXIV/Maximum/Coupled_primes.md), after multiplying by $\varphi(D)$ the sum
\[
       \sum_{P}\frac U{qZ_P}
        \sum_{j\equiv b_0\bmod D}\Lambda(j)
                            w\left(\frac Uq\log(j/Z_P)\right)
\]
equals $V(1)A+o(A)$ plus a zero term bounded in absolute value by
\[
 \sum_{\chi\bmod D}\sum_{\rho_{\chi^*}} |V(\rho_{\chi^*})|
                         \left|\sum_P Z_P^{\rho_{\chi^*}-1}\right|. \tag{6}
\]
Here the outer sum uses the set of (5) and $\rho_{\chi^*}$ are nontrivial zeros of the inducing primitive characters, counted with multiplicity. Mellin inversion now has cutoff $U/q$. In the same contour argument, replacing characters by primitive ones removes only powers of $2,q$, and the resulting errors are $o(A)$ since $X/U=U^{1-\theta}$. The transform decays faster than any power of $1+|\Im s|/U$ on fixed vertical strips, allowing truncation at height $U^{1.01}$. Prime powers with exponent at least two are also negligible, since the window length $O(Xq/U)$ is $o(\sqrt X)$.

We give the needed zero estimates. For dyadic heights $T\le U^{1.01}$ write $c$ for a density exponent, giving
\[
          \#\{\rho:\Re\rho\ge\sigma,\ T\le|\Im\rho|\le2T\}
                             \le T^{c(1-\sigma)+o(1)}
\]
when $T\ge U^{1/2}$. The [classical estimate in Koukoulopoulos (1.2)](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf) permits $c=2.41$ at all heights with an extra power of $\log U$ in place of $T^{o(1)}$, as in Coupled Primes §4. At heights at least $U^{1/2}$ the primitive conductors are at most $(\log T)^3$. Use the following additional exponents, with parameters for the detector in EX.
 
| lower endpoint $\sigma_0$ | $b'$ | $\nu$ | $c$ |
|---:|---:|---:|---:|
| 0.83 | 0.51 | 0.70 | 2.10 |
| 0.85 | 0.48 | 0.65 | 1.95 |
| 0.88 | 0.445 | 0.622 | 1.866 |
| 0.89 | 0.44 | 0.60 | 1.80 |

For clarity, on $T^{b'}\le V_0\le T^{0.8}$ the third derivative estimate for the Dirichlet series on each dyadic piece has exponents at most $1/6-b'(\sigma_0-1/2)$ and $0.8(1-\sigma_0)-1/6$, both strictly below $-0.001$. On $T^{0.8}\le V_0\le T^2$ use the second derivative bound $O(T^{o(1)}V_0^{-\sigma}(\sqrt T+V_0/\sqrt T))$. The remaining tail by periodic summation, including the integral for zeta, gives a larger saving. This verifies the truncation in EX, splitting the derivative ranges a little earlier. Multiply by the Möbius polynomial through $T^{0.001}$. This costs at most $T^{0.001(1-\sigma_0)+o(1)}$. At a zero some segment of scale $T^{0.001}\ll V_0\ll T^{b'+0.001}$ detects a value $\gg1/\log T$. Raising to the least positive integer power $k$ with $V_0^k\ge T^\nu$ gives $k\ge2$ bounded and
\[
           V_0^k\le T^{\omega+o(1)},\qquad
                 \omega=\max(2b'+0.002,3\nu/2)=c/2 .
\]
The coefficient and real-power separation and the one-separated ordinate subdivision are precisely those of EX. The classical large-value estimate [as stated by Guth–Maynard (1.1)](https://arxiv.org/pdf/2405.20552) gives
\[
      T^{o(1)}(T^{2\omega(1-\sigma)}+T^{1+\nu(4-6\sigma)}).
\]
In all four rows $1+\nu(4-6\sigma_0)<c(1-\sigma_0)$ and $6\nu>c$, verifying the claimed exponents. For $\sigma\ge0.99$ use $c=1.2$ with only logarithmic losses, as in EX and [Almost 5/9](../../StageXXXIV/Maximum/Almost_5_9.md).

Divide the heights into dyadic ranges and real parts into strips of width at most $1/\log U$ with upper endpoint $\sigma$, cutting also at the table endpoints and $0.99$. For real parts below $1/2$ use one group with $\sigma=1/2$ and the local zero count. For $T\ge U^{1/2}$ and $\sigma\le0.89$, Cauchy and the sampled second moment of EX give, after division by $A$, at most
\[
              U^{-(2-\theta-c/2)(1-\sigma)+\theta/2+o(1)} .       \tag{7}
\]
Indeed after removing $X^{\sigma-1}$ the sum of squared inner absolute values is $O((U+T)A\log^C U)$ by spacing of the $\log D_P$, partial summation and the local zero count. Rapid decay of $V$ absorbs the excess height powers. The exponent is negative even at $\theta=4/21$. Check successively $(c,\sigma)=(2.41,0.83),(2.10,0.85),(1.95,0.88),(1.866,0.89)$. For $0.89<\sigma\le0.99$ use the trivial inner estimate and $c=1.80<2-\theta$, saving a fixed power.

For the remaining high strips and for $T<U^{1/2}$ the trivial inner bound also suffices, using $c=1.2$ or $2.41/2<2-\theta$ respectively in the exponent of $U$, with only logarithmic losses. Throughout the truncation the [Vinogradov–Korobov region of Khale](https://arxiv.org/pdf/2210.06457) gives $(1-\Re\rho)\log U\gg(\log U/\log\log U)^{1/3}$ at heights at least ten. At lower heights use the classical region and, for a possible exceptional real zero, [the lower bound for its distance to one of order $D^{-1/2}(\log D)^{-2}$](https://arxiv.org/pdf/2109.03288#page=33). Thus the savings beat all powers of $\log U$, including the cost of grouping. Formula (6) is $o(A)$ and proves (2) for some $P$ satisfying (1).
