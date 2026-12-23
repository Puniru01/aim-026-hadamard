# A uniform deficit exponent of 194/299


**Theorem.** Let $R(N)$ be the largest number of pairwise orthogonal sign rows of length $N$. For all positive multiples of four,
\[
               N-R(N)\ll_\epsilon N^{194/299+\epsilon}
                          \qquad(\epsilon>0).                   \tag{1}
\]
This is a bound for every width, not an assertion of a full matrix at any particular open order. The proof uses [Long Coordinate](Long_coordinate.md), hence the recent external matrix inputs in [Two Cores](Two_cores.md), [Power Saving](Power_saving.md), and the skew-component rule of [Unequal Cores](../General/Unequal_Cores.tex). The analytic strategy modifies [Auxiliary Quotient](../General/Auxiliary_Quotient.tex). No deletion argument for prescribed sizes is used here.

Take a fixed $0<\delta<32/105$ sufficiently close to $32/105$ and put
\[
  N=Q^{6-\delta},\qquad X=N/Q^2,\qquad
  b=194/105,\qquad c=16/105,\qquad b+c=2 .
\]
For any power of two $K\le\log Q$, any integer $h_*$ and any odd integer $a_*$ we will find $p,q,h,\pi$ with
\[
 \begin{gathered}
 Q^b\le p\le2Q^b,\quad Q^c\le q\le2Q^c,\quad q\text{ prime},
 \quad p\equiv q\equiv-1\bmod256K,\quad q\equiv1\bmod3,\\
 D=4pq+2,\quad Z_D=N/D,\quad h\equiv h_*\bmod8K,\quad
               Q^\delta(Z_D-h)\in[10^{-5},2\cdot10^{-5}],\\
 \pi\text{ prime},\qquad\pi\equiv a_*\bmod32K,\qquad
               Q^2\log(\pi/Z_D)\in[10^{-6},10^{-5}].           \tag{2}
 \end{gathered}
\]
Indeed $p\ge q^2$ for large $Q$ and $p^3 q\ll Q^{2+2b}=Q^{6-32/105}$. Thus (1) of Long Coordinate holds for a fixed $\epsilon_0>0$. Use the masks there and assume $\nu_2(N/4)<k/2$, the complementary case giving a full order already by [Two Thirds](Two_thirds.md). With $h_*=d+B_0+B_1$ and $a_*=-4B_0-1$, take $t=4pq$, $s_0=\pi+1$, $s_1=N-th-s_0$. Since $4Q^2\le t\le16Q^2$, the width checks in [Power Saving](Power_saving.md) apply verbatim. Thus the deficit is at most $s_0+s_1\ll N/Q^2$. Taking $\delta$ arbitrarily close to $32/105$ gives (1).

## A long exponential sum

The prime number theorem in progressions of polylogarithmic modulus (Siegel–Walfisz) gives $Q^{c-o(1)}$ choices of $q$. For each such choice and $0<|j|\le Q^{\delta+\lambda}$ use [Bourgain, Theorem 6](https://arxiv.org/pdf/1408.5794) with exponent pair $(13/84+\zeta,55/84+\zeta)$, $\zeta>0$ arbitrarily small. In the $p$ progression of (2),
\[
 \left|\sum_p e^{2\pi i j Z_D/(8K)}\right|
       \ll Q^{b/2+13(4+\lambda)/84+o(1)}
       = Q^{b-32/105+13\lambda/84+o(1)} .                     \tag{3}
\]
Indeed with $p=256K v-1$ the phase in cycles is a constant times $(v-\theta)^{-1}$ with $|\theta|\le1$. Every fixed derivative has the reciprocal monomial form with relative error $O(1/v)$, on a scale $Q^{b-o(1)}$ in the variable and between $Q^{4-\delta-o(1)}$ and $O(Q^{4+\lambda})$ in phase. Throughout, losses denoted by $Q^{o(1)}$ allow $O_\zeta(Q^\zeta)$ for each fixed $\zeta>0$.

Take $\lambda>0$ small enough that $32/105-13\lambda/84>\delta$. Periodize a fixed smooth bump of positive integral supported inside the first interval in (2) by summing $\psi(Q^\delta(Z_D-h))$ over $h\equiv h_*\bmod8K$. Its constant coefficient is $Q^{-\delta}\int\psi/(8K)$, its absolute Fourier sum is bounded, and the tail beyond $Q^{\delta+\lambda}$ costs $O(Q^{-10})$. By (3) there are $\gg Q^{b-\delta}/K^2$ successful integers $p$ for each prime $q$. Retain just one pair for every distinct $D$, costing $Q^{o(1)}$ by the divisor bound. The resulting set $\mathcal A$ has size
\[
                         A\ge Q^{2-\delta-o(1)} .               \tag{4}
\]

## Small-conductor density estimates

For $T$ large and any primitive character of conductor at most $(\log T)^3$, bound the number of zeros with $\Re\rho\ge\sigma$ and $T\le|\Im\rho|\le2T$ by
\[
 \begin{array}{c|c}
       0.86\le\sigma\le0.90 &T^{1.95(1-\sigma)+o(1)}\\
       0.90\le\sigma\le0.99 &T^{1.77(1-\sigma)+o(1)}\\
       0.99\le\sigma\le1 &T^{1.2(1-\sigma)}\log^C T .
 \end{array}                                                    \tag{5}
\]
The last line was proved in [Almost 5/9](Almost_5_9.md). For the first two use the detector in [Unequal Quotient, §3](../General/Unequal_Quotient.tex). Here are the parameters and checks to avoid requiring a sharper density theorem.

For the respective ranges take $(b',\nu)=(0.47,0.65),(0.42,0.59)$. Approximate the function at the zero by its series through $T^{b'}$. The error is $O(T^{-0.001})$. Indeed the same third derivative calculation as in Almost 5/9 gives the exponents $1/6-b'(\sigma-1/2)$ and $2(1-\sigma)-1/6$ if run up to $T^2$. For the second term run this calculation only to $T$ instead, giving $1-\sigma-1/6$, and use the second derivative bound
$O(T^{o(1)}V^{-\sigma}(\sqrt T+V/\sqrt T))$ on scales $T\le V\le T^2$. The first exponent is at most $1/6-0.42\cdot0.40<-0.0013$. The tail beyond $T^2$ is as in [Exponent 79/119](Exponent_79_119.md).

Multiply by the Möbius polynomial through $T^{0.001}$ and use a detected dyadic segment of scale $V$ between $T^{0.001}$ and $T^{b'+0.001}$. Raise it to the least positive power $k$ with $L=V^k\ge T^\nu$. Then $k\ge2$ is bounded and
\[
      L\le T^\omega,\qquad \omega=\max(2b'+0.002,3\nu/2)
                   =0.975,\ 0.885
\]
respectively. As in Unequal Quotient one obtains large values $\ge L^\sigma T^{-o(1)}$ of one of $\log^{O(1)} T$ Dirichlet polynomials with coefficients bounded by $T^{o(1)}$, and ordinates partitioned into $O(\log T)$ one-separated sets. Indeed the coefficients before removing the real powers are bounded by a fixed-order divisor function. On the scale $L<m\le 2^kL$, expand $(m/L)^{-\Re\rho}$ in powers of $\Re\rho$ through $\lceil10\log T\rceil$. The factorial tail is negligible, and one of the resulting terms on a dyadic subinterval suffices.

The classical large-value estimate [as in Guth–Maynard (1.1)](https://arxiv.org/pdf/2405.20552) gives the bound
\[
       T^{o(1)}\left(T^{2\omega(1-\sigma)}
                           +T^{1+\nu(4-6\sigma)}\right).
\]
At the left endpoints $1+\nu(4-6\sigma)$ is respectively $0.246$ and $0.174$, less than $1.95(0.14)$ and $1.77(0.10)$. Its slope is more negative than that of $2\omega(1-\sigma)$ in both ranges. This proves (5).

## The tail prime

Use the smoothed explicit formula in [Coupled Primes, §2](Coupled_primes.md), with modulus $32K$, centers $Z_D$ for $D\in\mathcal A$ and a fixed nonnegative smooth bump $W$ of positive integral inside the last interval in (2). The prime-power and contour errors are $o(A)$ by $X=Q^{4-\delta}$. The main term, after the factor $\varphi(32K)$, is $V(1)A$ with $V(s)=\int W(v)e^{sv/Q^2}\,dv$. We must bound the sum over the nontrivial zeros of the inducing characters of
\[
                |V(\rho)|\left|\sum_{D\in\mathcal A} Z_D^{\rho-1}\right|
\]
by $o(A)$. Truncate at $|\Im\rho|\le Q^{2.01}$, splitting into dyadic heights $T$ and real-part strips of width at most $1/\log Q$ with upper endpoint $\sigma$, cutting also at the thresholds of (5). Group real parts $\le1/2$ together with $\sigma=1/2$. Rapid decay of $V$ absorbs fixed powers of $1+T/Q^2$.

At heights $T\le Q$ the trivial inner bound $O(A X^{\sigma-1})$ and the classical density exponent $2.41$ as recalled in Coupled Primes suffice. For greater heights the conductor limit in (5) holds. When $\sigma\le0.90$, Cauchy and the sampled second moment in [Auxiliary Quotient](../General/Auxiliary_Quotient.tex) bound the contribution per group divided by $A$ by
\[
  \ll Q^{-(4-\delta-c_*)(1-\sigma)+\delta/2+o(1)},\qquad
  c_*=\begin{cases}
        2.41&\sigma\le0.86,\\
        1.95&0.86<\sigma\le0.90 .
       \end{cases}
\]
Indeed the second moment after removing $X^{\sigma-1}$ is at most $(Q^2+T)A\log^C Q$ by spacing of $\log D$, partial summation and the local zero count, giving a factor $Q A^{-1/2}$ after decay. Use (4). Both exponents are strictly negative by
\[
    (4-32/105-2.41)0.14>16/105,\qquad
    (4-32/105-1.95)0.10>16/105 .
\]
For $0.90<\sigma\le0.99$ use the trivial inner bound with (5), saving a fixed power as $4-\delta>3.54$. For the remaining groups use the same bound with the last line of (5), keeping only logarithmic losses. These and the low-height estimates save all powers of $\log Q$ by the zero-free argument of Coupled Primes, §4. Summation and removal of higher prime powers now prove (2) and the theorem.

