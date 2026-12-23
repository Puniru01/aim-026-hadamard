# Hadamard orders in short intervals with a prescribed odd part modulo a power of two


**Theorem.** Fix $0<\theta<1$, $A>0$, two constants $0<c<C$, and a bounded real interval $J$ of positive length. Let $X$ be large, $D$ a power of two with $8\le D\le(\log X)^A$, and $b\equiv4\bmod8$. Except on a subset of $[cX,CX]$ of measure $O(X^{1-\kappa})$, there is a real Hadamard order $s$ with
\[
                    s\equiv b\pmod D,\qquad
             X^{1-\theta}\log(s/u)\in J .                      \tag{1}
\]
Here $\kappa>0$ can depend on the fixed parameters. Arbitrary subintervals of comparable or greater logarithmic width work by containment. The order has the form
\[
                s=2r^2(\pi+1),\quad
                r,\pi\ \text{prime},\quad r\equiv3\pmod8,\quad
                                       \pi\equiv1\pmod4 .
                                                               \tag{2}
\]
In particular the assertion is in a class with exact two-part four, where using highly divisible orders does not suffice.

The two primes have different roles. The short factor $r^2$ permits smoothing in the multiplicative variable while the long polynomial on $\pi+1$ has length larger than the Fourier cutoff. The shifted prime does not have to be found in a prescribed interval of length $X^\theta$.

## 1. The orders

By [Xia, Xia, Seberry and Zuo, Theorem 7](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf), there are $T$-matrices of order $r^2$ for the indicated $r$. These are the four disjoint ternary group matrices $T_i$ on the abelian additive group of $\mathbb F_{r^2}$ whose supports partition the array and with $\sum T_iT_i^\top=r^2 I$. As usual they give an orthogonal design on four variables of order $4r^2$ and type $(r^2,r^2,r^2,r^2)$. For completeness take the four entries of the product of a quaternion on four commuting variables with the quaternion on the $T_i$, getting $U_i$. Each entry of each $U_i$ is one signed variable. The signed coefficient matrix in this product is the ordinary four-square matrix, so $\sum U_iU_i^\top=r^2(\sum x_i^2)I$. With $R$ the permutation of group inversion the Goethals–Seidel array is
\[
 \begin{pmatrix}
 U_1 & U_2R & U_3R & U_4R\\
 -U_2R & U_1 & -U_4^\top R & U_3^\top R\\
 -U_3R & U_4^\top R & U_1 & -U_2^\top R\\
 -U_4R & -U_3^\top R & U_2^\top R & U_1
 \end{pmatrix}.
\]
The off-diagonal Gram blocks cancel using commutativity of the group algebra and $R U_i R=U_i^\top$.

We recall the Paley–Turyn Williamson input to specify exactly the parity needed. On the projective line over $\mathbb F_\pi$ use representatives $e_i=\alpha^{2i}$ and $f_i=\alpha^m e_i$ in $\mathbb F_{\pi^2}$, with $m=(\pi+1)/2$ odd, $0\le i<m$, and $\alpha$ primitive. They give all the lines since projective exponents are taken modulo $2m$. Use the symmetric conference matrix on these vectors with entries $\chi(\det(v,w))$, where $\chi$ is the quadratic character extended by zero. Its square is $\pi I$ by projective character orthogonality. Multiplying both arguments by $\alpha^m$ negates the character since its norm is nonsquare. Also $f_i\alpha^m=\alpha^{\pi+1}e_i$, a nonsquare scalar times $e_i$. The two negations show that the off-diagonal blocks agree. Thus it is
\[
            \begin{pmatrix}A&B\\ B&-A\end{pmatrix},\qquad
           A^2+B^2=\pi I,\quad AB=BA .
\]
The four matrices $I+A,I-A,B,B$ are commuting symmetric signs with sum of squares $4mI$. Substituting them in the design gives exactly (2). For the two classical ingredients see also the [Paley–Williamson discussion](https://www.sciencedirect.com/science/article/pii/S0166218X99002309) and [orthogonal design substitution](https://encyclopediaofmath.org/wiki/Williamson_matrices).

Require
\[
          r\equiv3\pmod D,\qquad
          \pi\equiv (b/2)9^{-1}-1 \pmod{D/2}.                  \tag{3}
\]
The second class is $1\bmod4$, and these choices give the required order class.

## 2. A short prime polynomial

We need the following smoothed decomposition. Write $R=X^\beta$ for some fixed $0<\beta<1/4$, take nonnegative smooth $w$ compactly supported in $(1,2)$ and not identically zero, and put
\[
 G(t)=\frac{\varphi(D)}{R}\sum_{r\equiv3\ (D)\ {\rm prime}}
                  (\log r) w(r/R)(r/R)^{2it}.
\]
Uniformly on $|t|\le X^2$,
\[
  G(t)=\int w(x)x^{2it}\,dx + G_1(t)+G_2(t),\qquad
  \int_{-X^2}^{X^2}|G_1(t)|\,dt\ll_B(\log X)^{-B},\qquad
  \sup |G_2(t)|\ll X^{-\xi}                                  \tag{4}
\]
for every fixed $B$ and some $\xi=\xi(\beta,A)>0$.

Here are details of the zero-density input so the dependence on a small $\beta$ in (4) is unambiguous. For each $0<e<1/10$ and fixed $A'>0$ there is $\delta>0$ such that a primitive Dirichlet $L$-function of conductor $\le(\log T)^{A'}$ satisfies
\[
  \#\{\rho:\Re\rho\ge\sigma,\ T\le|\Im\rho|\le2T\}
      \ll T^{4e(1-\sigma)}(\log T)^{C_e}
                        \quad(1-\delta\le\sigma\le1).          \tag{5}
\]
This very near one variant of the argument of [Almost 5/9](Almost_5_9.md) is sufficient. For clarity, on any dyadic scale $T^e\ll V\le T^2$ and $T^{e/2}\le |t|\le 4T$, sums of $m^{-it}$ with an optional linear phase on subintervals of $[V,2V]$ are $O(V T^{-\gamma})$ for some fixed $\gamma(e)>0$. Use [Heath-Brown, Theorem 1](https://arxiv.org/pdf/1601.04493) with fixed $k>2/e+2$, and $\lambda\asymp |t|/V^k$ for the absolute value of the $k$th derivative, changing sign if necessary. Up to an arbitrarily small $V^\zeta$ loss the relative bounds are
\[
     \lambda^{1/(k(k-1))},\qquad V^{-1/(k(k-1))},\qquad
               (V^k\lambda)^{-2/(k^2(k-1))}.
\]
All are power savings, and for shorter subintervals the exponents of the actual length in the absolute estimates are positive.

At a zero in (5) truncate the Dirichlet series at $T^e$. The error is $O(T^{-\gamma'})$ for some $\gamma'>0$ if $\delta$ is small enough. For the portion up to $T^2$ use the preceding estimate, finite Fourier expansion of the character and partial summation. For the rest, periodic summation at $T^2$ costs $O((\log T)^{A'} T(T^2)^{-\sigma})$ plus, for zeta, the mean term of size $O((T^2)^{1-\sigma}/T)$. Multiply the truncation by the Möbius polynomial of the same length with the same character. Its size is at most $T^{e\delta}\log T$, so the multiplication preserves a power saving after reducing $\delta$. The convolution starts with 1 and vanishes on $2\le m\le T^e$. Hence each zero is detected on a dyadic segment of scale $T^e\ll V\le T^{2e}$ by a sum $\sum a_m m^{-\rho}$ of modulus $\gg1/\log T$, with $\sum|a_m|^2\ll V\log^3 T$ by the divisor square bound.

For $Z$ zeros assigned to one segment, Cauchy–Schwarz with phases aligning the detected sums, scaling each sum by $V^\rho$, gives
\[
        Z^2 V^{2\sigma}\ll V^2(\log T)^{C}
                         \big(Z+Z^2 T^{-\gamma''}\big).
\]
Indeed the scalar products on the segment, after removal of smooth real powers, cost $O(V/(1+|t|)+V T^{-\gamma''})$ at ordinate difference $t$. Use the derivative bound above for $|t|\ge T^{e/2}$, and the first derivative bound or the trivial estimate below that. The local zero count $O(\log T)$ per unit interval suffices for the first term. Reduce $\delta$ once more so $4e\delta<\gamma''$. Absorbing the quadratic error proves (5), also after the dyadic summation.

Let $\widehat w(s)=\int_0^\infty w(x)x^{s-1}\,dx$. The smooth explicit formula, as in [Coupled Primes, §2](Coupled_primes.md), gives the main term in (4) and the zero terms
\[
        -\sum_{\chi\bmod D}\overline{\chi(3)}
           \sum_{\rho_{\chi^*}} R^{\rho_{\chi^*}-1}
                             \widehat w(\rho_{\chi^*}+2it).
\]
Indeed shift the Mellin line for $-L'/L$ of the inducing primitive character to real part $-1/2$. The trivial term at zero and the shifted integral cost $O(R^{-1}(\log X)^{O_A(1)})$, uniformly in $t$ here, by the functional equation, rapid decay and the local zero count. Prime powers of exponent at least two and imprimitive Euler factors cost $\ll R^{-1/2}(\log X)^{O_A(1)}$. The tail at heights beyond $X^3$ is negligible by rapid decay. The zeros with $\Re\rho\le1-\delta$ contribute $O(R^{-\delta}(\log X)^{O_A(1)})$ pointwise, again by the local count. Put these errors into $G_2$.

The remaining zeros give $G_1$. Each transform translate has bounded $L^1$ norm. For all zeros under consideration we have
\[
            (1-\Re\rho)\log X\gg(\log X/\log\log X)^{1/3}.
\]
This follows from the [Vinogradov–Korobov region of Khale](https://arxiv.org/pdf/2210.06457) and the low height argument in Coupled Primes §4 for powers of two. Thus heights below $\exp((\log X)^{1/5})$ cost less than any reciprocal power of $\log X$ even by trivial counting. Above this threshold use (5) with $A'=5A+5$ and $e$ so small that $12e<\beta/2$. Dyadic summation up to $X^3$, in real part strips of length $1/\log X$, costs a logarithmic power times a bound of the form $X^{-(\beta-12e)(1-\sigma)}$ per nonempty strip, where $\sigma$ is its upper endpoint. This is again smaller than every reciprocal log power. This proves (4).

## 3. Smoothing the long polynomial

Take $0<\beta<\theta/4$, $P=X/R^2$, $\lambda=X^{\theta-1}$. Choose a fixed nonnegative smooth weight $v$ of compact support in the positive half-line equal to one on $[c/16,2C+1]$. Put
\[
 F(t)=\frac{\varphi(D/2)}{P}
       \sum_{\pi\ {\rm prime\ in}\ (3)}
           (\log\pi)\,v((\pi+1)/P)
                              ((\pi+1)/P)^{it}.
\]
Here the notation on the sum means the second congruence of (3). We have $F(t)\ll(\log X)^{O_A(1)}$ and
\[
              \int_{-T}^T|F(t)|^2\,dt
               \ll (1+T/P)(\log X)^{O_A(1)} .
\]
Indeed expansion and the bound $O(P/|m-n|)$ for the integral of an off-diagonal term before normalization prove this directly.

For a nonnegative smooth bump $\psi$ of positive integral supported inside $J$, write $k_\lambda(z)=\lambda^{-1}\psi(z/\lambda)$, with Fourier transform using $e^{-itz}$. Consider
\[
 I(u)=\frac1{2\pi}\int_{\mathbb R}
       \widehat k_\lambda(t)\,(2X/u)^{it} F(t)G(t)\,dt.        \tag{6}
\]
The weights are nonnegative in the prime-pair expansion by Fourier inversion. Every contributing pair gives (1). Cut the integral at $T=X^{1-\theta/2}$ with negligible error. Indeed $\lambda T=X^{\theta/2}$ and both polynomials are trivially polylogarithmic. We have $T\le P$.

In (4) the $G_1$ term contributes $o(1)$ uniformly. The $G_2$ term in (6) has squared integral in $\log u$ at most $X^{-2\xi}(\log X)^{O_A(1)}$ by Plancherel and the mean square above. It is $o(1)$ off a set of $u$ of measure $O(X^{1-\xi})$, decreasing $\xi$ if necessary. For the integral term in (4), extend back to the whole real line by rapid decay. For each prime in $F$ its kernel is
\[
       \int w(x) k_\lambda\!\left(\log\frac{2(\pi+1)R^2 x^2}{u}\right)dx
        =\frac{x_0 w(x_0)}{2}\int\psi+O(\lambda),
        \qquad x_0=\sqrt{\frac{u}{2R^2(\pi+1)}}.
\]
This is uniform on the stated supports. Summing by Siegel–Walfisz and partial summation gives a positive lower bound independent of $u\in[cX,CX]$, since after scaling by $P$ the prime variable ranges over a fixed interval covering all $x_0$ in the support of $w$, with $v=1$ there. This use of the prime number theorem only needs smooth weights on the full scale $P$. It follows that $I(u)\gg1$ outside the stated exceptional set. This proves (1). $\square$

In fact, for any fixed $0<\theta'<\theta$, the intervals in (1) contain at least $X^{\theta'}$ **distinct** such orders off a power-saving exceptional set (allow a smaller $\kappa$). Each pair has weight at most $X^{o(1)}/(PR\lambda)$ and each order has at most $X^{o(1)}$ pairs by the divisor bound. Use also $\beta<\theta-\theta'$ above. The union over all indicated moduli and classes costs only logarithmic powers.

