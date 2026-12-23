# A deficit exponent of 5/9 outside a power-saving exceptional set


**Theorem.** For every $0<\epsilon<1/20$, all but $O_\epsilon(x^{1-\kappa})$ multiples of four up to $x$ have the following property, with for example $\kappa=\min(\epsilon,10^{-3})/40$. Every integer
\[
           C\frac{\log\log n}{\log\log\log n}
             \ \le m\le\ n-n^{5/9+\epsilon}
\]
is the size of a maximal family of orthogonal sign rows of length $n$. Here $C$ is absolute. In particular $n-R(n)\ll n^{5/9+\epsilon}$ off the exceptional set. The row bound by itself uses neither the reflection proofs nor the lower part of the interval.

The matrix input is [Split Cores](Split_cores.md), with the hypotheses and references there. The main analytic point is to retain the very thin quotient restriction when excluding the bad prime intervals. We give the details, including a power saving for those intervals.

## Prime intervals with room to move

Let $Q^{5/2}\le X\le Q^5$, $D$ a power of two at most $(\log Q)^3$ and $a$ odd. Let $J$ be a fixed closed positive interval of nonzero length. For $u\asymp X$, outside a set of Lebesgue measure $O(XQ^{-0.001})$, there is a prime $\pi$ such that
\[
                  \pi\equiv a\bmod D,\qquad Q^2\log(\pi/u)\in J . \tag{1}
\]
The constants may depend on the fixed comparability factors and $J$.

We use the density bound with $c=2.41$ at [(1.2) of Koukoulopoulos](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf) and the zero-free estimates recalled in [Coupled Primes, §4](Coupled_primes.md). We need one variant near the line one. For each primitive character of conductor at most $(\log T)^4$ and $0.99\le\alpha\le1$,
\[
 \#\{\rho=\beta+i\gamma:\beta\ge\alpha,\ T\le|\gamma|\le 2T\}
                \ll T^{1.2(1-\alpha)}\log^C T.                  \tag{2}
\]
Here and below an absolute constant in a logarithm may vary.

Follow [Exponent 79/119](Exponent_79_119.md), changing scales as follows. Approximate the $L$-function at the zero by its series through $T^{0.45}$, with error $O(T^{-0.04})$. On $V\le m\le2V$ between $T^{0.45}$ and $T^2$, the classical third derivative estimate for $m^{-i\gamma}$ (also with a linear phase twist) gives
$O(V^{1/2}T^{1/6}+V T^{-1/6})$ on subintervals. The character costs only logarithms. After partial summation the two exponents are at most $1/6-0.49(0.45)$ and $0.02-1/6$. Beyond $T^2$ use periodic summation as in that note. Multiply by the Möbius polynomial through $T^{0.1}$, of size $O(T^{0.001}\log T)$. At each zero a segment $V<m\le2V$ between $T^{0.1}$ and $T^{0.55}$ has polynomial of size $\gg1/\log T$. Raise it to the first power $k\ge1$ with $L=V^k\ge T^{0.3}$, so $k\le3$ and $L\le T^{0.6}$ (use exact real cutoffs). Its coefficient square sum is $\ll L\log^C T$ by the same divisor estimate.

For the scalar products in that argument, with $t$ the difference of ordinates, the required bound is
\[
              \ll L/(1+|t|)+ L T^{-1/70}.
\]
Remove the real powers by partial summation. For $|t|\le L$ use the first derivative bound or the trivial bound. On $L<|t|\le L^{3/2}$ the second derivative bound is $O(L^{3/4})$. On $L^{3/2}<|t|\le L^{5/2}$ the third derivative bound saves a factor $L^{1/12}$. Beyond this apply [Heath-Brown, Theorem 1](https://arxiv.org/pdf/1601.04493) with $k=4$, $\lambda\asymp |t|/L^4$, $L^{-3/2}\ll\lambda\ll T^{-0.2}$. Relative to $L^{1+\zeta}$ the bound is
\[
           \ll_\zeta \lambda^{1/12}+L^{-1/12}+L^{-1/6}\lambda^{-1/24}.
\]
These estimates for subintervals follow also by applying the length-dependent bounds to the actual length, as all its powers are positive. Taking $\zeta$ sufficiently small proves the claim. Cauchy and the local zero count now give for the number $R$ assigned to this segment
\[
              R^2 L^{2\alpha}\ll L^2\log^C T
                       (R+R^2 T^{-1/70}).
\]
Since $L^{2(1-\alpha)}\le T^{0.012}$, the second term is absorbed. Summing the resulting bound proves (2).

Use the smoothed explicit formula of [Coupled Primes, §2](Coupled_primes.md) for a single $u$, with $W$ nonnegative smooth of positive integral supported inside $J$. It gives, uniformly,
\[
 \varphi(D)\frac{Q^2}{u}\sum_{l\equiv a\ (D)}\Lambda(l)W(Q^2\log(l/u))
   = V(1)-\sum_{\chi\bmod D}\overline{\chi(a)}
                   \sum_{\rho_{\chi^*}} V(\rho_{\chi^*})u^{\rho_{\chi^*}-1}+o(1),
 \quad V(s)=\int W(v)e^{sv/Q^2}\,dv .
\]
The elementary errors there are $o(1)$ since $X/Q^2\ge Q^{1/2}$. The contribution of higher prime powers to the left is $o(1)$ as there are $O((1+\sqrt X/Q^2)\log X)$ of them in the interval. By rapid decay restrict to $|\gamma|\le Q^{2.01}$.

Group zeros as in §4 of that note in dyadic heights and real-part strips of width $1/\log Q$ or less, with upper endpoint $\sigma$, cutting also at $0.99$ and combining all $\beta\le1/2$ with $\sigma=1/2$. For $\beta>0.99$ use absolute values. Up to height $Q$ the bound with $c=2.41$ gives at most $Q^{2.41(1-\sigma)}\log^C Q$ zeros per group. Above this use (2), costing at most $Q^{2.412(1-\sigma)}\log^C Q$ per group including all characters. The factor $X^{\sigma-1}$ dominates both counts by the Vinogradov–Korobov region and the small-height argument in §4. Thus the contribution near one is uniformly $o(1)$.

For the remaining groups take mean squares over $u\asymp X$. For each group of height at most $T$ the mean square is
\[
 \ll X^{2(\sigma-1)}(1+T/Q^2)^{-10}
                T^{2.41(1-\sigma)}\log^C Q.
\]
Indeed, after expanding the square and writing $u=Xe^v$, integration over the fixed $v$ interval costs $O((1+|\gamma-\gamma'|)^{-1})$ per pair apart from the explicit real powers. There are $O(D\log Q)$ ordinates per unit interval. Use the same density bound for the number of zeros, or the total count for the bottom group. This is
$\ll Q^{-(5-4.82)(1-\sigma)}\log^C Q\le Q^{-0.0018}\log^C Q$.
There are only logarithmically many groups to a fixed power. Chebyshev's inequality now proves (1).

## The quotient restriction

Let $0<\eta<1/10$ be fixed, $Q^{9/2+\eta}\le Y\le Q^7$, $X=Y/Q^2$, and $K$ a power of two at most $\log Q$. Fix a class $h_*\bmod8K$ and an odd class $a\bmod32K$. We take integers $N\in[Y,2Y]$ and seek $p,q$ as in (1) of Split Cores, more specifically
\[
 1.1Q\le p<q\le1.2Q,\quad q-p\le\sqrt p/20,\quad
 p\equiv q\equiv-1\bmod256K,\quad \gcd(p-1,q(q+1))=2 .
\]
There are $Q^{3/2-o(1)}$ **distinct** $P=pq$ available. Indeed choose $1.13Q\le q\le1.18Q$ in the prescribed class and $p$ in its class with $\sqrt Q/50\le q-p\le\sqrt Q/30$. Exclude one forbidden residue for $p$ at each odd prime dividing $q(q+1)$, with cost at most $Q^{o(1)}$ by elementary inclusion-exclusion (error $\le 2^{\omega(q(q+1))}$, density $\ge 2^{-\omega(q(q+1))}$). The two-part of $p-1$ is exactly two. Each product occurs $Q^{o(1)}$ times by the divisor bound. Use just one pair per product.

Write $t=4P$, $u=N/(t+2)$ and $\rho=Y/Q^6$. The desired conditions are
\[
 \begin{split}
 &h\equiv h_*\bmod 8K,\qquad
      u-h\in [10^{-5},2\cdot10^{-5}]\rho,\\
 &\pi\text{ prime},\quad \pi\equiv a\bmod32K,\quad
      Q^2\log(\pi/u)\in [10^{-6},10^{-5}].                       \tag{3}
 \end{split}
\]
For the first interval take a subinterval with the same lower endpoint and length $10^{-5}\lambda$ where $\lambda=\min(1,\rho)$. Weight this subinterval with a smooth function between zero and one of integral $c_0\lambda$ for a fixed $c_0>0$, obtained by translating and scaling a fixed bump. Periodize it by summing over $h\equiv h_*\bmod 8K$.

For each product $P$, the Fourier frequencies as a function of integer $N$ are $j/m_P$ with $m_P=8K(t+2)$. The coefficients are bounded by
\[
       \ll_A (\lambda/K)(1+|j|\lambda/K)^{-A},
\]
and the zero coefficient is $c_0\lambda/(8K)$. Let $F(N)$ be the sum over the $U=Q^{3/2-o(1)}$ products. The constant terms sum to $\mu=c_0 U\lambda/(8K)\ge Q^{\eta-o(1)}$.

We claim that
\[
      \sum_{Y\le N\le 2Y}|F(N)-\mu|^2
                        \ll_\zeta Y U\lambda Q^\zeta             \tag{4}
\]
for each fixed $\zeta>0$. Truncate at $J_0=K Q^{\zeta'}/\lambda$ with $\zeta'>0$ small enough, at cost $O(Q^{-10})$ by taking $A$ large. This is $o(Q^2)$. Group the nonzero frequencies by equality modulo one. For a fixed $(j,m_P)$ there are at most $O(\gcd(j,m_P))$ partners, since their denominators must be multiples of $m_P/\gcd(j,m_P)$ in a range of size $O(KQ^2)$ and the numerator is then unique. Moreover
\[
             \sum_{j=1}^{\lfloor J_0\rfloor}\gcd(j,m_P)
                     \le J_0\,d_2(m_P)\ll J_0 Q^{o(1)}.
\]
The grouped coefficients therefore have square sum $\ll U(\lambda/K)^2 J_0 Q^{o(1)}$. The remaining distinct frequencies have circular separation $\gg(KQ^2)^{-2}$. On expanding the square their contribution costs at most $O(Y+K^2 Q^4\log Q)=O(Y)$ times that square sum, by the geometric sum bound and summing the reciprocal distances in each row. This proves (4). Thus $F(N)\ge\mu/2$ except at $O(Y Q^{-\eta/2})$ integers.

For each $P$ subdivide the $u$ range into cells of length $8K$. If any point in a cell fails the prime condition in (3), every point of that cell fails the corresponding condition for the middle half of the prime interval, since $KQ^2/X=o(1)$. By (1) the union of such cells has length $O(XQ^{-0.001})$, allowing the range of $u\asymp X$ to expand slightly. In each such cell the first weight can be nonzero at only $O((t+2)\lambda+1)=O(Q^2\lambda)$ integers $N$, by its support and $Q^2\lambda\ge Q^{1/2+\eta}$. Thus the total loss from discarding these cells, summed over $P,N$, is
\[
                  \ll U(XQ^{-0.001}/K)Q^2\lambda
                    \ll Y\mu Q^{-0.001}.
\]
In particular all but $O(Y(Q^{-\eta/2}+Q^{-0.001}))$ integers $N$ have a solution of (3). This estimate is uniform in the specified classes. A union bound allows them and $K$ to depend on $N$, at polylogarithmic cost.

## Application to the rows

Use $h_*=d+B_0+B_1$, $a_{\rm prime}=-4B_0-1$ for the two classes of (3), and set
\[
                s_0=\pi+1,\qquad s_1=N-th-s_0 .
\]
The first order is Paley, and $s_j\equiv-4B_j\bmod32K$ since $N\equiv4d\bmod128K$ and $t\equiv4\bmod32K$. Thus $s_1$ is a multiple of $g$ and a Hadamard order by [Two Thirds](Two_thirds.md). To check the inequalities put $\Delta=N/t^2$ and $r=N-(t+2)h$. Directly from (3) and $4Q^2\le t\le16Q^2$,
\[
 4\cdot10^{-5}Y/Q^4\le r\le3.3\cdot10^{-4}Y/Q^4<\Delta/10,\qquad
                0<s_0-u\le 6\cdot10^{-6}Y/Q^4 .
\]
Now $u-h=o(Y/Q^4)$, so both $s_j$ lie in $[h,u+\Delta/10]$ and satisfy (2) of Split Cores. The partial array follows for every successful width.

For the entire interval take dyadic $n\in[x,2x]$ and use [PI](../General/Power_Interval.tex) for the lower range and for the large-two-part case there. In the remaining range $n=aN$, $N\equiv4\bmod8$, $a$ a power of two of size $o(\log n)$. We may assume
\[
             n^{-4/9+\epsilon}\le y=1-m/n\le n^{-1/3}
\]
by PI (or the preceding two-thirds result). For each $a$ take $Y=x/a$ and a geometric grid of $Q$ with consecutive ratio $1.2$, covering $4/\sqrt y$ from above, so
\[
                  4/\sqrt y\le Q\le4.8/\sqrt y .
\]
Every scale needed satisfies $Q^{9/2+\epsilon}\le Y\le Q^7$ and $Q\ge N^{1/7}$ for large $x$. Apply (3) with $\eta=\epsilon$ simultaneously on these $O(\log x)$ scales. Here $64\le ty\le 4(1.2)^2(4.8)^2<134$. Since $s_j/h=1+o(1)$, this implies
\[
             60\le (ath-m)/(ah)=ty-(1-y)(s_0+s_1)/h\le 256.
\]
The interval in Split Cores applies. Summing the exceptional bounds over the scales, classes, powers of two and dyadic ranges gives the asserted $\kappa$, absorbing logarithms. No hypothesis on a specific small width follows from this asymptotic result.

