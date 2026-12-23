# Arithmetic for the many-factor masks


The result here is an input to [CRT masks](CRT_masks.md). Compared with [Square interval](Square_interval.md), §§1–2, the available outer orders have much higher density at their natural scale. A short prime polynomial for the first tail makes this density sufficient even with a prescribed large prime divisor for one of the switches.

## 1. Statement

Fix $0<\beta_0<0.9$ and take $N\equiv4\bmod8$ large, $N=U^{2+\beta}$ with $\beta_0\le\beta\le0.9$. The bounds are uniform in this interval. The primes on logarithmic scales can be fixed before setting $U$. Let $\mathcal L=\log N$, $d_0>6/\beta_0$ a fixed integer, $B$ a fixed power of two at least $8d_0$. Use the powers of two $W,g,K=g^2$ of the matrix construction, smaller than any fixed iterated logarithm, with $g$ divisible by $8W$. Their definitions may use the constant $z$ bounding the number of prime factors of $P$ below.

Choose distinct primes $q_0,t\asymp\mathcal L^{1.2}$ and $q_1\asymp\mathcal L^{1.6}$, all $-1\bmod 256KW$ and coprime to $N$, with $q_1\nmid N-18$. Choose distinct primes $u_0,u_1\asymp\mathcal L^6$ coprime to $N$. Siegel–Walfisz and the count of prime divisors give these choices. Write $Q=q_0q_1t$, $x=U^{1/d_0}(\log U)^{6/d_0}$. We can take
\[
\begin{gathered}
 t_i=g p_i,\quad p_i\in[x,1.01x]\text{ distinct primes }(1\le i\le d_0),
 \qquad 1.02gx\le L\le1.03gx,\quad g\mid L,\\
 R=B^2 L\prod_{i=1}^{d_0}t_i,\quad h=2KvR,\quad v\equiv1\bmod4W,
 \qquad v=U^{\beta-1/d_0+o(1)},\\
 P=lQ\in[U,1.01U],\qquad l\equiv-1\bmod256KW,
 \quad \Omega(P)\le z,\qquad u_i\mid P/q_i+1\ (i=0,1),\\
 b\mid l,\quad b\equiv3\bmod4\text{ prime},\quad U^\xi\le b\le2U^\xi,
 \qquad 0.40\le (N/h-4P-2)/Q\le0.56,\\
                       (hP,N/4)=1.
\end{gathered}                                                     \tag{1}
\]
Here $\xi>0$ can be arbitrarily small in terms of $\beta_0$, and $z$ is a sufficiently large constant depending on $\beta_0,\xi$. In particular $R=U^{1+1/d_0+o(1)}$.

Fix any odd class $B_0\bmod8KW$. Allow **any** prescribed integer $S$ for each admissible tuple of (1), chosen before the tail primes, subject to $3\mid4Ph+S$ when $3\mid N$. For some such tuple there is a real Hadamard order $s_0$ with
\[
\begin{gathered}
 Z=N/(4P+4q_0),\qquad
       -0.04\le(U/q_0)\log(s_0/Z)\le-0.02,\qquad
 s_0\equiv4q_0B_0\bmod32Kq_0W,\quad s_0\equiv N\bmod q_1,\\
                   (s_0s_1,N/4)=1,\qquad s_1=N-4Ph-S-s_0 .
\end{gathered}                                                     \tag{2}
\]
The mask calculation supplies the remaining restrictions on $S,s_1$, including the second window.

## 2. Many outer orders

There are $U^{1+1/d_0-o(1)}$ choices of the $p_i$ and $L$ satisfying $(R,N/4)=1$. The primes can be chosen by the prime number theorem. In the interval for $L/g$ exclusion of divisors of $N/4$ costs a main factor $\varphi(N/4)/(N/4)=U^{-o(1)}$ and an additive error $O(\tau(N/4))=U^{o(1)}$. Use a single $b$ coprime to $N$ throughout, available by the prime number theorem in progressions.

For fixed $R$ put $\nu=\beta-1/d_0>5\beta_0/6$ and $V=N/(8KRU)=U^{\nu+o(1)}$. As in [Outer widths](Outer_widths.md) §1 take
\[
     V/1.008\le v\le V/1.002,\qquad
           f(v)=N/(8KQRv)-1/(2Q).
\]
Weight $l$ by a smooth nonnegative bump $\psi(f(v)-l)$ supported in $(0.10,0.14)$ with positive integral. At most one integer $l$ can contribute at each $v$, and it satisfies the interval restrictions in (1). To sieve $l$, test divisibility by odd squarefree $e\le U^\delta$ prime to $b u_0u_1$ with $0<\delta<\xi/4$. There is one class for $l$ modulo
\[
              D_e=256KW u_0u_1 b e
\]
including the divisibility by $b$ and the two reduced classes modulo $u_i$. Expand coprimality of $v$ to $N/4$ by Möbius inversion. The terms with divisor $d'>U^{3\xi}$ cost $O(U^{o(1)}(V U^{-3\xi}+1))$ per $e$ by the multiple count. For smaller $d'$ the progression in $v$ has step $4W d'$, with parameter length comparable to $V'=V/(4W d')$.

Periodizing the bump as in Outer widths gives constant Fourier coefficient $D_e^{-1}\int\psi$, bounded absolute coefficient sum and negligible tail beyond $|j|=D_e U^\delta$. For each retained nonzero frequency the phase in cycles has $k$th derivative of absolute size comparable to $T/(V')^k$, where
\[
             T=|j|U/(QD_e),\qquad
        U^{1-\xi-\delta-o(1)}\le T\le U^{1+\delta}.
\]
The same estimate with $T\ge U^{\beta_0/5}$ suffices. Fix $k>6/\beta_0+3$. By [Heath-Brown, Theorem 1](https://arxiv.org/pdf/1601.04493) (reverse the sign if needed), up to an arbitrarily small power loss the bounds relative to $V'$ are
\[
 (T/(V')^k)^{1/(k(k-1))},\qquad
 (V')^{-1/(k(k-1))},\qquad T^{-2/(k^2(k-1))}.
\]
All save a power bounded away from zero in terms of $\beta_0$ for sufficiently small $\xi$. We may therefore choose $\xi$ so that the total nonconstant contribution at each $e$ is $O(U^{\nu-4\xi})$ for the small divisors, even after summing $U^{o(1)}$ terms. Extending the main term in $d'$ back to all divisors, the count is
\[
 \frac{Y}{e}+O(U^{\nu-3\xi+o(1)}),\qquad
 Y=\frac{V(1/1.002-1/1.008)\int\psi}{4W D_1}\,
                     \frac{\varphi(N/4)}{N/4}=U^{\nu-\xi-o(1)} .
\]
Apply the elementary lower sieve in [Packet widths](Packet_widths.md) §1, (4), with primes up to $U^\alpha$ for some sufficiently small fixed $\alpha$ so all tested divisors are $\le U^\delta$. The omitted $u_i$ cannot divide $l$ and $b>U^\alpha$. We retain $\ge U^{\nu-\xi-o(1)}$ choices, giving e.g. $z=3+\lceil2/\alpha\rceil$.

Exclude also any $p\mid N/4$, $p>U^\alpha$, dividing $l$. For $p\le U^{1-\beta_0/4}$ repeat the upper count with $e=p$ and omit the coprimality condition on $v$. Then $T\ge U^{\beta_0/5}$ for small enough $\xi$, so the cost is $O(U^{\nu-\xi-\alpha+o(1)}+U^{\nu-4\xi})$. For $p>U^{1-\beta_0/4}$ there are $O(U^{\beta_0/4})$ multiples and each occurs at most once, since $|f'(v)|=U^{1-\nu+o(1)}$ tends to infinity. Summing over $O(\log U)$ primes costs a negligible fraction.

Thus we have a collection $\mathcal B$ of tuples, with
\[
         A_*=|\mathcal B|\ge U^{1+\beta-\xi-o(1)},\qquad
     X=N/U=U^{1+\beta},\quad Z\asymp X,\quad Z=h\exp(O(Q/U)).
                                                                    \tag{3}
\]
The multiplicity at a given integer $h$ is $U^{o(1)}$ by the divisor bound with fixed $d_0$ and uniqueness of $l$.

## 3. Averaged detection for arbitrary subsets

Set $\rho=\beta_0/8$, $Y_r=U^\rho$, $Y_\pi=X/Y_r^2$, $\lambda=q_0/U$. In this section take primes $r,\pi$ in arbitrary reduced residue classes $a_r,a_\pi$ modulo $D_r,D_\pi\le(\log U)^A$, respectively. The constant $A$ can be fixed in advance from the elementary sieve of §4. For any subset $\mathcal C\subseteq\mathcal B$ write
\[
 D(\tau)=\frac1{A_*}\sum_{\mathcal C}(2X/Z)^{i\tau}.
\]
With $T=U^{1+\eta}$, $0<\eta<\beta_0/4$, we have
\[
                \int_{-T}^T |D(\tau)|^2\,d\tau
                             \ll U^{\xi+\eta+o(1)}.                 \tag{4}
\]
Indeed an interval of length $1/T$ in $\log Z$ contains at most $U^{o(1)}(1+XQ/U)$ tuples, by (3). On expanding the integral each frequency in the same or an adjacent interval costs at most $2T$, with a further reciprocal distance factor for intervals farther away. The harmonic sum and (3) give (4).

Use smooth nonnegative compactly supported weights $w$ on $(1,2)$ of positive integral and $v_*$ on $(0,\infty)$ equal to one on $[1/100,2]$. Put
\[
 \begin{split}
 G(\tau)&=\frac{\varphi(D_r)}{Y_r}
          \sum_{r\equiv a_r\ (D_r)}(\log r)w(r/Y_r)(r/Y_r)^{2i\tau},\\
 F(\tau)&=\frac{\varphi(D_\pi)}{Y_\pi}
          \sum_{\pi\equiv a_\pi\ (D_\pi)}(\log\pi)
             v_*((\pi+1)/Y_\pi)((\pi+1)/Y_\pi)^{i\tau}.
 \end{split}
\]
Both are trivially polylogarithmic. Since $T<Y_\pi$, the estimate by off-diagonal summation in [Tail products](../../StageXXXIV/Maximum/Tail_products.md) (TP) §3 gives
$\int_{-T}^T|F|^2\ll(\log U)^{O_A(1)}$.

For $G$ use TP (4) with ambient variable $U$. We give the modulus detail since TP states its result for powers of two. On $|\tau|\le T$ we have
\[
  G(\tau)=\int w(x)x^{2i\tau}\,dx+G_1(\tau)+G_2(\tau),\qquad
        \|G_1\|_1\ll_J(\log U)^{-J},\quad
        \|G_2\|_\infty\ll U^{-\kappa}                            \tag{5}
\]
for every fixed $J$ and some $\kappa=\kappa(A,\beta_0)>0$. In the explicit formula of TP §2 replace the character factor $\overline{\chi(3)}$ by $\overline{\chi(a_r)}$. The bound TP (5) for zeros of height at least $\exp((\log U)^{1/5})$ is already for general primitive characters of polylogarithmic conductor. The same Vinogradov–Korobov region applies at heights at least ten. At low height use the classical zero-free region and Siegel's theorem for a possible exceptional real zero, taking the exponent in the latter smaller than $1/(3A+3)$. This gives at least $(1-\Re s)\log U\gg(\log U/\log\log U)^{1/3}$ for all zeros used there, with an ineffective constant. All conductor and character counts cost only fixed log powers. The remainder of the proof of TP (4) applies verbatim, taking its parameter $e$ so small that $12e<\rho/2$.

Take a smooth nonnegative $\psi_*$ of positive integral supported inside $(-0.04,-0.02)$ and $k_\lambda(u)=\lambda^{-1}\psi_*(u/\lambda)$. Fourier inversion with transform using $e^{-i\tau u}$ gives for the normalized prime pair count
\[
 \begin{split}
 I_{\mathcal C}&=\frac1{2\pi}\int_{\mathbb R}
               \widehat k_\lambda(\tau)D(\tau)F(\tau)G(\tau)\,d\tau\\
      &=\frac1{A_*}\sum_{\mathcal C} c(Z)+O_J((\log U)^{-J}),\qquad
 c(Z)=\frac{Z}{2X}\int_1^2\frac{w(x)}{x^2}\,dx\int\psi_* .         \tag{6}
 \end{split}
\]
In the prime expansion the summand has exactly the window weight
$k_\lambda(\log(2r^2(\pi+1)/Z))$, in addition to the weights displayed in $F,G$. For the estimate, truncate at $T$ by rapid decay. In (5) use $|D|\le1$ for $G_1$. For $G_2$ Cauchy and (4) bound the contribution by $U^{-\kappa+(\xi+\eta)/2+o(1)}$, negligible on fixing $\eta,\xi$ sufficiently small. For the integral in (5), extend the Fourier integral back by rapid decay. The kernel for $y=(\pi+1)/Y_\pi$ is
\[
     \int w(x) k_\lambda(\log(2Xyx^2/Z))\,dx
       =\tfrac12 x_*w(x_*)\int\psi_*+O(\lambda),\qquad
                         x_*=\sqrt{Z/(2Xy)} .
\]
Use Siegel–Walfisz and partial summation on the resulting uniformly smooth weight in $y$. Its support lies where $v_*=1$ by (1). Substituting $y=Z/(2Xx_*^2)$ gives the stated main term, uniformly positive and bounded. This proves (6) with an absolute error independent of the subset, essential below.

## 4. The coupled sieve

Let $M=32Kq_0q_1W\le(\log U)^3$. Use
\[
   r\equiv3\bmod M,\qquad
   \pi\equiv(2q_0B_0)9^{-1}-1\bmod16Kq_0 W,\qquad
               \pi\equiv N\,18^{-1}-1\bmod q_1 .
\]
These are reduced classes modulo $M$ and $M/2$, respectively, by the choice of $q_1$. In particular $r\equiv3\bmod8$ and $\pi\equiv1\bmod4$. By the design and Williamson argument of TP §1, $s_0=2r^2(\pi+1)$ is a real Hadamard order. It has the two required residues in (2).

For clarity, remove $\varphi(D_r)\varphi(D_\pi)$ from the prime weights in (6). For each $p\mid N/4$ up to $(\log U)^{10}$, both primes being larger, the bad reduced residue pairs are given by
\[
         \pi\equiv-1\quad\text{or}\quad
           \pi\equiv -1-(4Ph+S)(2r^2)^{-1}\pmod p .
\]
The proportion $\omega_p$ of bad pairs among the $(p-1)^2$ reduced pairs depends on the tuple. It is at most $2/(p-1)$, and at most $1/2$ for $p=3$ by the choice of $S$. Since $(M,N/4)=1$, for each squarefree test divisor $d'$ in Packet widths §1 (4) we can append a pair of reduced classes modulo $d'$ to the two base progressions. Group tuples by taking as $\mathcal C$ all those on which that class pair is bad at every $p\mid d'$. Sum (6) over the pairs. Its main term with the totients removed is
\[
        \frac1{A_*\varphi(M)\varphi(M/2)}
                    \sum_{\mathcal B} c(Z)\prod_{p\mid d'}\omega_p .
\]
All tested divisors are at most $(\log U)^{10(4H+4)}$ for a fixed sufficiently large $H$ as in that sieve. Thus the required $A$ in §3 is an absolute constant, and all errors together are smaller than any fixed reciprocal logarithmic power. The choice of $H$ can be made uniformly, since each block sum of probabilities is bounded and its no-event probability is bounded below. For each tuple separately the sieve lower bound is at least half the independent no-event probability. Mertens' estimates give
$\prod_p(1-\omega_p)\gg(\log\log U)^{-2}$
over the primes tested. The resulting weight is therefore
\[
                     \gg \frac1{\varphi(M)\varphi(M/2)(\log\log U)^2}.
\]

Finally discard $r\mid N/4$ with $r$ prime, at cost $O((\log U)^3/Y_r)$ by counting the $O(\log U)$ possible $r$ and the $O(1+\lambda Y_\pi)$ integers in the window for $\pi$. For each remaining $r$ and tuple, every large prime divisor $p$ of $N/4$ removes at most $O(1+\lambda Y_\pi/p)$ integers $\pi$. Even ignoring both base progressions this costs a total
\[
        \ll(\log U)^3\big((\log U)^{-10}+(\lambda Y_\pi)^{-1}\big)
\]
in the normalized weight without totients. Here the logarithms pay for two prime weights and the number of prime divisors, and $\lambda Y_\pi\ge U^{\beta_0-2\rho}$. Both losses are negligible since $M\le(\log U)^3$. This proves (1)–(2). $\square$

