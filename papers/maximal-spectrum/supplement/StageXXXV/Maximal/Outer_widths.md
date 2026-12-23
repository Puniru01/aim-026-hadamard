# Widths with a large prescribed power of two in the outer order


This note gives the input in [Outer binary](Outer_binary.md). Write $N=U^{2+\beta}$ with $\beta=17/25$ and $X=N/U=U^{1+\beta}$. The same proof works for fixed $\beta\in[17/25,4/5]$. The notation $o(1)$ in bounds for exponents allows an arbitrarily small fixed positive loss.

The tolerance on the rank and the tolerance on the prime have quite different roles. First select the odd part $v$ of a multiple $h=2KR v$ of a large binary factor, with a short restriction on $N/(4h)$ and a lower sieve on $l$. Then seek a prime at distance $O(q_0 h/P)$ from a prescribed center for one of these $v$. Those centers lie very close to a dilation of the integers $v$, allowing a large-values bound for an ordinary Dirichlet polynomial even after all the restrictions in the first step.

## 1. Selecting the outer orders

Use the powers of two $K,W,R_0,C,R$ of Outer binary, with $KW$ smaller than every fixed iterated logarithm. Choose distinct $q_0,t$ in $[(\log U)^{1/10},2(\log U)^{1/10}]$ and $q_1$ in $[(\log U)^{6/5},2(\log U)^{6/5}]$, prime and $-1\bmod 256KW$. Require $q_1\nmid N-1$. These choices exist by Siegel–Walfisz since $256KW$ is smaller than any fixed positive power of $\log\log U$ for sufficiently large $U$, and there are more than $\log N$ candidates for $q_1$. The constants determining the packet size and $K$ can use the numerical bound for the number of prime factors of $P$ obtained below.

Let $Q=q_0q_1t$, $V=N/(8KRU)=U^{\beta+o(1)}$. Take $V/1.008\le v\le V/1.002$, $v\equiv1\bmod4W$. For $h=2KR v$ put
\[
                       f(v)=N/(4Qh)-1/(2Q).
\]
We require $f(v)-l\in[0.10,0.14]$, $l\equiv-1\bmod256KW$. These imply $0.40\le p_0\le0.56$ and $U\le P=Ql\le1.01U$.

Weight by a fixed smooth nonnegative bump $\psi$ of positive integral supported inside $(0.10,0.14)$, evaluated at $f(v)-l$. For an additional odd divisor condition $b\mid l$, $b\le U^{0.01}$, the $l$ progression has modulus $D_b=256KW b$ and some residue $\ell_b$. Periodizing the bump gives a Fourier expansion with constant term $D_b^{-1}\int\psi$, absolute coefficient sum $O(1)$, and negligible tail $O(U^{-10})$ beyond $|j|\le D_b U^{0.01}$. The phase in cycles on the $v$ progression is $j(f(v)-\ell_b)/D_b$. Its second derivative in the progression parameter has absolute size comparable to
\[
               T/(V/(4W))^2,\qquad T=|j|U/(Q D_b).
\]
For nonzero frequencies in this range $U^{0.99-o(1)}\le T\le U^{1.01}$. The second derivative bound gives a sum of size
\[
          O\big(\sqrt T+(V/(4W))/\sqrt T\big)\ll U^{0.51}
\]
throughout the stated range of $\beta$. Thus the weighted count is $Y/b+O(U^{0.51})$, where $Y$ is the number of $v$ in the original progression times $(256KW)^{-1}\int\psi$, so $Y=U^{\beta-o(1)}$.

Apply the elementary lower sieve in [Packet widths](Packet_widths.md) §1, cutting off odd primes at $U^\xi$ with $\xi>0$ small enough that the divisors in its (4) are at most $U^{0.01}$. The total error $O(U^{0.52}\log\log U)$ is negligible. This gives a set $\mathcal V$ of
\[
                  A_*:=|\mathcal V|\ \ge U^{\beta-o(1)}
\]
different $v$ with all prime factors of $l$ above $U^\xi$. Indeed $l$ is odd and for each $v$ at most one $l$ is possible, with bounded weight. The fixed bound $z=3+\lceil 2/\xi\rceil$ suffices for the number of prime factors of $P$, counted with multiplicity.

## 2. Prime detection

Set $Z_v=N/(4P+4q_0)$ for this choice of $l=l(v)$, and put $M=32Kq_0q_1W$. For the prime $\pi$ use the progression
\[
              \pi\equiv 4q_0B_0-1\bmod32Kq_0W,\qquad
              \pi\equiv N-1\bmod q_1.
\]
It is a reduced class $a$ modulo $M$. We have
\[
         Z_v\asymp X,\qquad Z_v=(2KR)v\exp(\delta_v),\qquad
                              |\delta_v|\ll Q/U.                    \tag{1}
\]
This is immediate from $N/h=4P+2+p_0 Q$.

For a smooth nonnegative bump $w$ of positive integral supported inside $(-0.035,-0.025)$, define
\[
                       B(s)=\int w(u)e^{s u q_0/U}\,du .
\]
We claim that
\[
 \sum_{v\in\mathcal V}\frac U{q_0 Z_v}
   \sum_{\substack{\pi\equiv a\bmod M\\\pi\ \mathrm{prime}}}
       (\log\pi)\,w\left(\frac U{q_0}\log(\pi/Z_v)\right)
        =\frac{A_* B(1)}{\varphi(M)}
                           +O_J(A_*(\log U)^{-J})                  \tag{2}
\]
for every fixed $J$. The margins in the bump allow changing $\pi$ to $\pi+1$ for the interval in Outer binary. The same formula holds for any reduced class and any modulus at most a fixed power of $\log U$.

As in [Packet widths](Packet_widths.md) §2, the smooth explicit formula reduces (2) to bounding
\[
              \sum_{\chi\bmod M}\sum_{\rho_{\chi^*}}
                  |B(\rho_{\chi^*})|
                  \left|\sum_{v\in\mathcal V}Z_v^{\rho_{\chi^*}-1}\right|           \tag{3}
\]
by $O_J(A_*(\log U)^{-J})$. Here $\chi^*$ is the inducing primitive character and the zeros are nontrivial. The intervals have length $O(Xq_0/U)=o(\sqrt X)$ for $\beta\le4/5$, so powers of primes of exponent at least two are harmless, as are the finitely many prime divisors of the modulus. The transform decays faster than any fixed power of $1+|\Im s|/U$ on fixed strips, so it suffices to consider $|\Im\rho|\le U^{1+\eta}$ with arbitrarily small fixed $\eta>0$.

### Sampling the Dirichlet polynomial

Use strips of real width at most $1/\log U$ with upper endpoint $\sigma$ between $1/2$ and $0.99$, splitting also at $11/16$. The real parts below $1/2$ may be reflected to $1-\Re\rho$ for counting, or treated together with $\sigma=1/2$ using the local zero count and partial summation on the coefficient side. Write $\tau=1-\sigma$. For $|\Im\rho|\le U^{1+\eta}$ in any one of the indicated strips we have, with $c=7/3$,
\[
                 Z:=\#\{\rho\}\ \le U^{c\tau+O(\eta)+o(1)}
\]
by [Chen, Gupta and Li, Theorem 1.2](https://arxiv.org/pdf/2507.08296#page=3) (in fact it gives $30/13$ at these moduli). At $\sigma=1/2$ use the ordinary total count. The same estimates hold with a logarithmic factor if using lower endpoints for the count. We split into one-separated ordinates at a cost of logarithmic powers by the local zero count, including the characters. Real parts below $1/2$ can alternatively be split into the same narrow strips, using $U^{1+\eta+o(1)}$ for the count and $X^{-1/2}$ as the maximum scale.

For precision we reduce the inner polynomial to ordinary integer frequencies. For any fixed reference real part $\sigma_0$ in a strip, separate
$Z_v^{\Re\rho-1}=X^{\Re\rho-1}(Z_v/X)^{\Re\rho-1}$
and expand the second factor in $\Re\rho-\sigma_0$. Since $Z_v/X$ is bounded above and below, this costs at most fixed factors after summing the Taylor coefficients in absolute value. For the imaginary part divide the range of ordinates into $O(U^{\eta+o(1)})$ intervals with centers $\gamma_0$ and length $\ll U/Q$ so that $|(\Im\rho-\gamma_0)\delta_v|\le1$ by (1). Separate $e^{i\gamma_0\delta_v}$ and expand the remaining exponential. Both expansions may be truncated after $\lceil(\log U)^2\rceil$ terms with error $O(U^{-10})$ per coefficient. After factoring out fixed bounds on the coefficients, each sum to be estimated is of the form
\[
                    D(\gamma)=\sum_{v\asymp V} a_v v^{i\gamma},
                             \qquad |a_v|\le1 ,
\]
times a factor $O(X^{-\tau})$ and bounded summable weights. The $a_v$ are fixed within each such group. Here the short original $v$ range fits in one dyadic interval and the phase of $(2KR)^{i\gamma}$ can be ignored. All these subdivisions cost $U^{O(\eta)+o(1)}$. The following estimates normalize the sums by $A_*=U^{\beta+o(1)}$.

First, by Cauchy and the mean-value bound on a one-separated set (or (1.1) in [Guth and Maynard](https://arxiv.org/pdf/2405.20552)),
\[
            \frac{X^{-\tau}}{A_*}\sum_{\gamma}|D(\gamma)|
       \le U^{-(1+\beta-c/2)\tau+(1-\beta)/2+O(\eta)+o(1)}.       \tag{4}
\]
The second moment here is $\ll (V+U^{1+\eta})V U^{o(1)}$.

Next, for $|D(\gamma)|\ge bV$, [Guth and Maynard, Theorem 1.1](https://arxiv.org/pdf/2405.20552#page=1) bounds the number of these ordinates by
\[
              U^{O(\eta)+o(1)}
                  \big[b^{-2}+ U^{1-8\beta/5} b^{-4}\big].
\]
Indeed the other term $V^{-2/5} b^{-4}$ is smaller for $\beta\le4/5$. Combine with the count $Z$ and sum dyadically, using $\min(Z,b^{-2})b\le Z^{1/2}$ and the analogous bound $Z^{3/4}U^{(1-8\beta/5)/4}$ for the second term. Values $b<U^{-4}$ are negligible. We obtain
\[
 \frac{X^{-\tau}}{A_*}\sum_{\gamma}|D(\gamma)|
 \le U^{O(\eta)+o(1)}
 \left[U^{-(1+\beta-c/2)\tau}
      +U^{(3c/4-1-\beta)\tau+(1-8\beta/5)/4}\right].               \tag{5}
\]
At $\beta=17/25$ and $\tau=5/16$ the exponent in (4) before losses is $-1/2400$, and the second exponent of (5) is $-1/8000$. Thus use (4) for $\tau\ge5/16$ and (5) for $0.01\le\tau\le5/16$. The bounds improve as $\beta$ increases. Choosing $\eta$ small enough gives a fixed power saving over this entire range.

For real parts above $0.99$ use the small-conductor estimate with exponent $1.2$ and only logarithmic losses from [Almost 5/9](../../StageXXXIV/Maximum/Almost_5_9.md) as in PF's width input. For conductors bounded by any fixed power of $\log U$, the character expansion and local zero counts in that argument still cost at most fixed powers of $\log U$. At heights below $U^{1/2}$ one may just use the classical exponent $2.41$ at this smaller height. Since $1+\beta>\max(1.2(1+\eta),2.41/2)$, the trivial inner bound suffices here. As in [Packet widths](Packet_widths.md), the Vinogradov–Korobov region above height ten, and the classical region with Siegel's theorem at lower heights, give $(1-\Re\rho)\log U\gg(\log U/\log\log U)^{1/3}$ for such moduli. All the resulting savings exceed arbitrary logarithmic powers. This proves (3), hence (2) and the required existence.

The argument is uniform if $U$ is specified independently with $N=U^{2+\beta}$ in the displayed range. The use of the recent zero-density theorem can also be avoided with a small change of the power. For example at $\beta=3/4$ both (4) and (5) work with $c=2.41$ at the same split, by the classical density result quoted in [Packet widths](Packet_widths.md).
