# Two primes and a constrained quotient


All logarithms below are natural. The target is simultaneous. A short interval estimate for almost all centers would not automatically apply after the first restriction on $q$.

**Lemma.** Fix $\delta=10^{-8}$, $Q=n^{1/(6-\delta)}$ and $N(u)=n/(4u^2+2)$. Let $K$ be a power of two at most $\log Q$, and let $h_*,a$ be arbitrary integers with $a$ odd. For sufficiently large $n$ there are primes $q,p$ and an integer $h$ with
\[
 \begin{gathered}
 Q\le q\le 2Q,\qquad q\equiv-1\bmod 256K,\qquad h\equiv h_*\bmod 8K,\\
 10^{-5}Q^{-\delta}\le N(q)-h\le 2\cdot10^{-5}Q^{-\delta},\\
 p\equiv a\bmod32K,\qquad
 10^{-6} Q^{-2}\le \log(p/N(q))\le 10^{-5} Q^{-2}.
 \end{gathered}
\]
The same argument works with any two fixed closed positive intervals of nonzero length in the two scaled conditions. We include the details to indicate where power losses would cause a problem. Write $e(x)=\exp(2\pi i x)$ and $X=n/Q^2=Q^{4-\delta}$, so $N(u)\asymp X$ on $[Q,2Q]$. Letters $C$ in logarithmic losses denote absolute constants which can change.

## 1. Oscillation at nonzero harmonics

Uniformly for real $b$, $|\tau|\le Q^{2+\delta}$, $0<|j|\le Q^{2\delta}$ integral, and intervals $I\subset[Q,2Q]$, we claim
\[
 \left|\sum_{q\in I\ \mathrm{prime}}(\log q)
         e\!\left(bq+\frac{jN(q)}{8K}\right)N(q)^{i\tau}\right|
       \ll Q^{1-\eta},\qquad \eta= 0.00005.                    \tag{1}
\]
Primes can first be replaced by the von Mangoldt weight, as prime powers with exponent at least two contribute $O(Q^{1/2}\log^2 Q)$. Put
$f(v)=bv+jN(v)/(8K)+(\tau/2\pi)\log N(v)$, $F=|j|X/(8K)$.

Use Vaughan's identity with truncation $U=V=Q^{1/10}$. For clarity, with $*$ denoting convolution and subscripts denoting truncation, the identity is
\[
 \Lambda=\Lambda_{\le V}+\mu_{\le U}*\log
          -\mu_{\le U}*\Lambda_{\le V}*1
          +\mu_{>U}*(\Lambda_{>V}*1).
\]
The first term vanishes on $I$. In the next two terms the outer variable is at most $Q^{1/5}$, with coefficient bounded by $1+\log Q$, and the inner variable has at most a log weight removed by partial summation. In the last term both factors exceed $Q^{1/10}$ and both coefficients are bounded by $1+\log(2Q)$. Split the variables dyadically with $m\asymp M$ the longer and $x\asymp L$ the shorter in this last term, so $M\gg Q^{1/2}$ and $ML\asymp Q$. Cauchy in $m$ followed by expansion reduces the off-diagonal to unweighted sums over an interval of $m$ with phase $f(mx)-f(my)$ for $x\ne y$, $x,y\asymp L$. The product restrictions just intersect intervals. The diagonal costs $O((ML)^2 L^{-1}\log^4 Q)$ in the squared bound.

In either case the phase $g(m)$ of the inner sum, single $f(mx)$ or differenced, has
\[
        |g^{(11)}(m)|\asymp F'M^{-11},\quad
        F'=F\quad\text{or}\quad F|x-y|/L,\qquad
        Q^{3.4}\le F'\le Q^{4.1}.
\]
Indeed, in variables $s=m/M,z=x/L$ bounded above and away from zero, $N(mx)$ is $n/(4M^2 L^2)$ times $s^{-2}z^{-2}+O(Q^{-2})$, with the same error after any fixed number of derivatives. The eleventh $s$-derivative of the leading term without its prefactor and also its $z$-derivative are bounded away from zero. Apply the mean value theorem in $z$ for the difference. The logarithmic term after derivatives is $O(|\tau|)$, or $O(|\tau||x-y|/L)$, and the linear term disappears.

Here is the differencing estimate with explicit slack. Put $H=\lfloor M(F')^{-1/10}\rfloor\gg Q^{0.09}$. Nine applications of the van der Corput inequality, with Cauchy or Jensen at each iteration, bound the $512$th power of the normalized sum $|\sum e(g(m))|/M$ by a constant times
\[
    H^{-1}+H^{-9}\sum_{1\le h_1,\ldots,h_9\le H}
          \frac1M\left|\sum e(\Delta_{h_1}\cdots\Delta_{h_9} g(m))\right|.
\]
Here each inner interval is the intersection of the shifted original intervals. This also covers intervals shorter than $H$ by zero extension. The second derivative inside has size comparable to $M^{-2}D$ with $D=F'\prod(h_i/M)$, by integration of the constant-sign eleventh derivative. The classical second derivative bound for the normalized sum is $O(\sqrt D/M+1/\sqrt D)$. Averaging gives
\[
 \ll H^{-1}+(F')^{1/20}/M+(F')^{-1/20}\ll Q^{-0.08},
\]
since $H^{-1}\sum_{h\le H}(h/H)^{-1/2}\le 2$. Thus the inner saving is $Q^{-0.08/512}$. Even after square rooting for the bilinear term and absorbing dyadic and logarithmic losses, (1) follows. The same bound holds with the additional restriction $q\equiv -1\bmod 256K$ by averaging additive twists $b$.

## 2. Selection and the prime sum

Choose fixed nonnegative smooth functions $\psi,W$ of positive integral supported in the interiors of $[10^{-5},2\cdot10^{-5}]$ and $[10^{-6},10^{-5}]$ respectively. For primes $Q\le q\le2Q$ in class $-1\bmod 256K$ put
\[
 A_q=\log q,\quad w_q=A_q\sum_{h\equiv h_*\ (8K)}
                 \psi(Q^\delta(N(q)-h)),\quad S=\sum_q w_q.
\]
Use zero weights outside this set. The periodic factor has Fourier expansion with terms $c_j e(jN(q)/(8K))$, where
\[
 c_0=\frac{Q^{-\delta}}{8K}\int\psi,\qquad
 |c_j|\ll_B c_0(1+|j| Q^{-\delta}/(8K))^{-B}
\]
for each fixed $B$. Its coefficients have bounded absolute sum, and the tail $|j|>Q^{2\delta}$ is $O(Q^{-10})$ by taking $B$ sufficiently large. From (1), Siegel–Walfisz and partial summation we obtain
\[
 S\sim c_0 Q/\varphi(256K),\qquad
 \sum_q w_q N(q)^{\rho-1}=
 c_0\sum_q A_q N(q)^{\rho-1}
       +O(X^{\beta-1}Q^{1-\eta})                               \tag{2}
\]
for $0\le\beta=\Re\rho\le1$, $|\Im\rho|\le Q^{2+\delta}$. Partial summation here removes only the real power, whose total variation is $O(X^{\beta-1})$.

Let $D=32K$ and consider
\[
  \mathcal P=\sum_q w_q\,\frac{Q^2}{N(q)}
        \sum_{l\equiv a\ (D)}\Lambda(l)W(Q^2\log(l/N(q))) .
\]
For $Z>0$ define $V(s)=\int W(v)\exp(sv/Q^2)\,dv$, so the Mellin transform of $W(Q^2\log(u/Z))$ is $Z^s V(s)/Q^2$. For $-1/2\le\Re s\le2$ we have $V(s)\ll_B(1+|\Im s|/Q^2)^{-B}$ by integration by parts.

Dirichlet character orthogonality and the smoothed explicit formula give
\[
 \varphi(D)\mathcal P= V(1)S
 -\sum_{\chi\bmod D}\overline{\chi(a)}
       \sum_{\rho_{\chi^*}} V(\rho_{\chi^*})\sum_q w_q N(q)^{\rho_{\chi^*}-1}
 +o(S),                                                        \tag{3}
\]
where $\chi^*$ is the inducing primitive character, and the zeros are nontrivial and counted with multiplicities. Indeed, primitive replacement changes terms only at powers of two, costing $O(D S Q^2\log^2 X/X)$. Mellin inversion against $-L'/L$ and shifting the line from 2 to $-1/2$ gives the pole at one for the principal character, the zeros, and a possible residue at zero $O(1/X)$ per normalized sum. The new integral costs $O(Q^2 X^{-3/2}\log^2 Q)$ per normalized sum by the functional equation and the decay of $V$. The shift can be taken along heights avoiding zeros by $\gg1/\log^2(D(|t|+3))$, using the classical local zero count $O(\log(D(|t|+3)))$ per unit for each character and the local partial fraction expansion for $L'/L$. These bounds give the error in (3). The same zero count and arbitrary decay allow restriction to $|\Im\rho|\le Q^{2+\delta}$ with $o(S)$ error.

## 3. A fourth moment for the variable centers

For a multiset $\mathcal Z$ of the above zeros with $\Re\rho\le\sigma$ and $|\Im\rho|\le T$, $2\le T\le 2Q^{2+\delta}$, and arbitrary weights $b_q$ on these primes,
\[
 \begin{split}
 \sum_{\rho\in\mathcal Z}\left|\sum_q b_q N(q)^{\rho-1}\right|
 &\ll X^{\sigma-1}|\mathcal Z|^{3/4}
   (Q^2+T)^{1/4}(1+T/Q^2)
    \left(\sum_q |b_q|^2\right)^{1/2}\log^C Q .                \tag{4}
 \end{split}
\]
In fact, up to a factor of unit modulus, $N(q)^{\rho-1}$ is
\[
      q^{-2i\gamma}N(q)^{\beta-1}
                   (1+1/(2q^2))^{-i\gamma},\quad\gamma=\Im\rho .
\]
The factor after $q^{-2i\gamma}$ is bounded by $O(X^{\sigma-1})$ with derivative $O(X^{\sigma-1}(1+T/Q^2)/Q)$ on the whole interval. Partial summation and the triangle inequality for the fourth norm therefore reduce (4), via Hölder, to the uniform bound for each cutoff $u$
\[
   \sum_{\rho\in\mathcal Z}\left|\sum_{q\le u} b_q q^{-2i\gamma}\right|^4
        \ll (Q^2+T)\log^C Q\left(\sum_q |b_q|^2\right)^2 .
\]
Squaring the polynomial produces $B(t)=\sum_{m\le 4Q^2}d_m m^{-2it}$ with $\sum |d_m|^2\le2(\sum|b_q|^2)^2$ by uniqueness of prime factorization. Integrating $|B|^2$ over $[-T-1,T+1]$ costs $O((T+Q^2\log Q)\sum|d_m|^2)$ by expansion and $|\log(m/l)|^{-1}\le 4Q^2/|m-l|$ off the diagonal. The same bound times $O(\log^2 Q)$ holds for $|B'|^2$. Each sampled value $|B(t)|^2$ is bounded by a constant times the integral of $|B|^2+|B'|^2$ over $[t-1,t+1]$. There are $O(D\log Q)$ samples per unit, giving the claim.

## 4. Density and the change of weights near one

Use two unconditional bounds.

* The density estimate recalled at (1.2) of [Koukoulopoulos, *Primes in short arithmetic progressions*](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf), with $c=2.41$, bounds the number of zeros in (3) of real part at least $\alpha\in[1/2,1]$ up to height $T$ by $(D^2T)^{c(1-\alpha)}\log^C Q$. Each primitive character of conductor dividing $D$ induces just one character at modulus $D$.
* Throughout the truncated sum,
\[
      1-\beta\gg(\log Q)^{-2/3}(\log\log Q)^{-1/3}.
\]
For heights at least 10 this is the Vinogradov–Korobov region for Dirichlet $L$-functions, e.g. [Khale, Theorem 1.1](https://arxiv.org/pdf/2210.06457), including the zeta case by induction to modulus 4. At lower heights use the classical zero-free region with at most an exceptional real zero. The real primitive characters of power-of-two conductor have conductor at most 8, since every unit congruent to 1 modulo 8 is a square modulo $2^a$. This leaves only finitely many such functions, each zero-free in a fixed neighborhood of one.

Group the heights into $|\gamma|\le2$ and $T/2<|\gamma|\le T$ for dyadic $T$ up to $2Q^{2+\delta}$. Split $1/2<\beta\le1$ into strips of width at most $1/\log Q$ with upper endpoint $\sigma$, also cutting at $1-\epsilon_0$ for $\epsilon_0=10^{-6}$. Include $0<\beta\le1/2$ in a single group with $\sigma=1/2$. The number in each group is at most
\[
            Q^{2c(1-\sigma)}(1+T/Q^2)^{c(1-\sigma)}\log^C Q ,
\]
using the local zero count for the bottom group. By (4) and the decay of $V$ (take $B=10$ here), the absolute contribution of such a group with weights $b_q$, divided by $S$, is
\[
 \ll Q^{-\kappa(1-\sigma)}\log^C Q
       \frac{Q^{1/2}(\sum|b_q|^2)^{1/2}}{S},
 \qquad
          \kappa=4-\delta-\tfrac32c>0.38.                     \tag{5}
\]
This absorbs the excess height factors including that from partial summation.

When $\sigma\le 1-\epsilon_0$, take $b_q=w_q$. Since $\sum w_q^2\ll S\log Q$ and $S\gg Q^{1-\delta}/\log^2 Q$, the last ratio is at most $Q^{\delta/2}\log^C Q$. Thus (5) saves a fixed power.

When $\beta>1-\epsilon_0$, first use (2). The number of all these zeros is $O(Q^{(2+\delta)c\epsilon_0}\log^C Q)$, so the total replacement error divided by $S$ is
\[
      \ll Q^{-\eta+\delta+(2+\delta)c\epsilon_0}\log^C Q=o(1).
\]
Now take $b_q=c_0 A_q$ in (5). The last ratio is only logarithmic. For every nonempty strip the zero-free region gives $(1-\sigma)\log Q\gg(\log Q/\log\log Q)^{1/3}$. This beats all powers of the logarithm, including the number of groups. This change of weights avoids losing a fixed power of $Q$ near the line one.

We have proved $\mathcal P\sim (\int W)S/\varphi(D)>0$. In each contributing interval integers that are prime powers of exponent at least two contribute only $O(\log^2 X)$ before normalization. Indeed its length $O(X/Q^2)$ is $o(\sqrt X)$ and for each exponent the consecutive powers have spacing $\gg\sqrt X$ there. Their total normalized contribution is negligible. Some positively weighted pair of primes therefore satisfies all the conditions.

