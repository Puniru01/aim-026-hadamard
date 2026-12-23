# Mean discrepancy for reciprocals with a second variable


We prove a short-interval estimate for the fractional parts that occur in the all-width array. The small variable can be restricted to primes. We combine a two-variable differencing method suggested by [Robert and Sargos](https://www.impan.pl/shop/en/publication/transaction/download/product/81992) with a spacing argument across different small variables. At fixed **integer difference** of the large variables, closeness of the second derivatives places the first-derivative difference near a stationary value. For different small variables that value varies as a reciprocal square, to which the circle and divisor problem estimates apply. This is the source of the extra cancellation.

Throughout, powers written as terminating decimals are exact. Write $e(z)=\exp(2\pi i z)$, $\|\cdot\|$ for distance to an integer and $M^{o(1)}$ in upper estimates for a loss $O_\epsilon(M^\epsilon)$ for every sufficiently small fixed $\epsilon>0$.

## 1. The claim

Uniformly for
\[
 \begin{gathered}
 .304\le\delta\le .30770,\quad N=Q^{6-\delta},\quad
 b=2-\delta/2-.00001,\quad c=2-b,\\
 M=Q^b,\quad A=Q^c,\quad \sigma=.00002/b,\qquad
 1\le K\le\log Q\quad\text{a power of two},
 \end{gathered}
\]
take any subset $\mathcal A$ of the integers in $[A,2A]$. Put $p=256Km-1$ with $m$ ranging over the integer interval $\mathcal I$ defined by $M\le p\le2M$. Define
\[
 f_a(m)=\frac{N}{8K(4ap+2)}
       =\frac{C_a}{m-\theta_a},\qquad
 C_a=\frac{N}{8192 K^2 a},\qquad
 \theta_a=\frac{1-1/(2a)}{256K}.
\]
Then for some absolute $\xi>0$
\[
  \sum_{1\le j\le M^{.16668}}
      \left|\sum_{a\in\mathcal A}\sum_{m\in\mathcal I} e(j f_a(m))\right|
                       \ll A M^{1-\xi}.                        \tag{1}
\]
Here $A=M^\gamma$ with $.082<\gamma<.084$, $0<\sigma<.000011$ and $C_a=M^{3+\sigma+o(1)}$. In both-sided comparisons we allow powers of $\log M$ in place of the $M^{o(1)}$ factors in these scale expressions. The derivatives of each fixed order $k\ge0$ have absolute value $M^{2+\sigma-k+o(1)}$ throughout the interval, also in fixed small relative extensions.

## 2. The reciprocal-square count

We need the following bound. For $D\ge M^{.91}$, $D\ll M$, $|z|\le1$, $L>0$ with
\[
                    L/D^3=M^{\sigma+o(1)}
\]
(up to log powers), there are at most $D^{1-.368+o(1)}$ integers $d\asymp D$ for which
\[
                      \|L/(d+z)^2\|\le M^{-.38}.               \tag{2}
\]
The constants in $\asymp$ are fixed.

Here are details of the input from [Li and Yang, Lemma 4.1, Case (A), equations (4.6)–(4.8)](https://arxiv.org/pdf/2308.14859). On a dyadic range of scale $D'$ comparable to $D$ use their parameters
\[
  M_{\rm LY}=D',\qquad T=L/D',\qquad
  F(x)=(x+z/D')^{-2},\qquad q_{\rm LY}=4 .
\]
The first three derivatives are bounded above and away from zero on $[1,2]$, and $F'F'''-3(F'')^2=-60(x+z/D')^{-8}$. Write $T=(D')^{2+\tau}$ where $|\tau|\le .00003$ for large $M$. Their (4.4) holds for every dyadic $H=(D')^w$ with $0\le w\le .369$, since $(D')$ lies strictly between $T^{7/16}$ and $T^{9/16}$ with power margins, and $H\le D'T^{-49/164}$. Their condition (4.6) becomes $N_{\rm LY}\gg H$ at $q_{\rm LY}=4$. Indeed (4.8) gives
\[
     N_{\rm LY}=(D')^{.66-.64w-.49\tau+o(1)} .
\]
Use (4.7) directly. At $q_{\rm LY}=4$ its right side divided by $H$ is, up to $T^\epsilon$ and a constant,
\[
 (D')^{35/68} H^{-3/17} T^{11/68}N_{\rm LY}^{-23/68}
   \left(1+(D')^{3/2} H^{-1} T^{-1/2} N_{\rm LY}^{-1/2}\right)^{1/4}.
\]
This avoids using the separate displayed condition (4.9). With both weights of bounded variation and bounded size the substitution gives for a frequency sum on $[H,2H]$ and the integer sum on $[D',2D']$ a bound of $H(D')^{E(w)+o(1)}$, where
\[
 E(w)=.04(w-1)+.3275(2+\tau)
           +\tfrac14\max\{0,.68(1-w)-.255(2+\tau)\}.
\]
In particular $w+E(w)<.9999$ for $0\le w\le.369$.

Use the Fejér kernel of order $\lfloor D^{.368}\rfloor$, divided by its order, to majorize the indicator in (2) up to an absolute factor. Its constant term is $O(D^{-.368})$. Its nonconstant coefficients after removal of this factor are bounded with bounded variation on every dyadic block. The estimate just given on positive frequencies, and conjugacy on negative ones, show that the nonconstant terms cost $\ll D^{1-.368+o(1)}$. One can cover the whole positive $d$ range by a bounded number of dyadic intervals since the majorant is positive. This proves (2).

## 3. Spacing across the family

Take a dyadic frequency size $H=M^s$ with $.160\le s\le .16668$, and parameters (rounded to integers)
\[
             U=M^{.2335},\qquad R=M^{s-.0668},\qquad
             W=M^{.2997}.
\]
In particular $RW\le HU$, $U\le W$, $R<H/2$ and $HUW^2 M^{-1+\sigma}\le M^{-.0004}$ for sufficiently large $M$ (the sum of positive exponents is at most $.999591$).

Let $\mathcal B$ count pairs $(a,m),(a',m')$ from the summation in (1) satisfying
\[
 \begin{split}
 |f_a''(m)-f_{a'}''(m')|&\ll (HUW)^{-1},\\
 \|f_a'(m)-f_{a'}'(m')\|&\ll(HU)^{-1}.                        \tag{3}
 \end{split}
\]
Any fixed implied constants may be used. We claim
\[
           \mathcal B\ll A^2 M^{1.0988-s-\sigma+o(1)}.          \tag{4}
\]

Put $w_*=1-\sigma-s-.2335-.2997=.4668-s-\sigma$.
For the same $a$ we have $|m'-m|\le M^{w_*+o(1)}$ by the third derivative. At fixed nonzero difference $d=m'-m$, the first-derivative difference has monotone variation with derivative of size $|d|M^{-1+\sigma+o(1)}$. Hence per $a$ and $d$ there are at most
\[
     O\left(M^{o(1)} (1+|d|M^\sigma)
                  (1+M^{1-\sigma}/(|d|HU))\right)
\]
choices of $m$. Summing gives $\ll M^{1+o(1)}$ per $a$, including the diagonal, since $2w_*+\sigma<1$ and $w_*<s+.2335$. This contribution fits (4) by $\gamma>.082$.

Now suppose $a\ne a'$, interchanging the two if necessary so that
\[
           \eta=(C_{a'}/C_a)^{1/3}=(a/a')^{1/3}>1,\qquad
           \mu=\eta-1\asymp |a-a'|/A.
\]
Put $x=m-\theta_a$, $d=m'-m$, $z=\theta_a-\theta_{a'}$, so $m'-\theta_{a'}=x+d+z$. The first condition of (3) gives
\[
                |d+z-\mu x|\le M^{w_*+o(1)}.                  \tag{5}
\]
Indeed at equal second derivatives the second argument is $\eta x$, and the derivative governing the displacement has size $M^{-1+\sigma+o(1)}$. Thus $d\asymp\mu M/K$, positive, with $\mu\gg M^{-.084}$.

At fixed $d$, consider the first-derivative difference
\[
          G(x)=-C_a/x^2+C_{a'}/(x+d+z)^2.
\]
It is stationary at $x_0=(d+z)/\mu$ and has value $C_a\mu^3/(d+z)^2$ there. Between $x$ and $x_0$,
\[
          |G''|\ll \mu M^{-1+\sigma+o(1)}
\]
by subtracting the fourth inverse powers, since the arguments are comparable to $M/K$, their relative displacement is $O(\mu)$ and $C_{a'}/C_a=1+O(\mu)$. It follows from (5) that
\[
  |G(x)-G(x_0)|\ll M^{2w_*-1+\sigma+o(1)}/\mu .
\]
To include the small values of $\mu$ we widen the reciprocal-square interval. The same Fejér proof gives, for width $\Delta$,
\[
       \#\{d\asymp D:\ \|L/(d+z)^2\|\le\Delta\}
             \ll D^{o(1)}(D^{1-.368}+D\Delta)                 \tag{6}
\]
by using order comparable to $\min(D^{.368},1/(4\Delta))$, or trivially at large widths. This applies with
\[
   D=\mu M/K,\qquad
   \Delta=M^{o(1)}(M^{-s-.2335}+M^{2w_*-1+\sigma}/\mu).
\]
Indeed $D\ge M^{.91}$ and $L/D^3=M^{\sigma+o(1)}$. Each such $d$ costs at most $M^{w_*+o(1)}/\mu$ choices for $m$ by (5). Group the pairs $a,a'$ dyadically in $\mu$. Each group has $O(A^2\mu)$ pairs. Since
\[
          D\Delta\le M^{o(1)}(M^{1-s-.2335}+M^{2w_*+\sigma})
                     \ll M^{.62}
\]
for large $M$, the total is $\ll A^2 M^{w_*+1-.368+o(1)}$, exactly (4).

## 4. Differencing

For $j\le M^{.160}$ apply the exponent pair $(13/84,55/84)$ with arbitrarily small losses, as in [Exponent 194/299](Exponent_194_299.md) (EX), to the $m$ sum for each $a$. This range contributes to (1) at most
\[
      A M^{.160+1/2+(2+.160+\sigma)13/84+o(1)}
                       \ll A M^{.996}.
\]
In particular this step uses [Bourgain, Theorem 6](https://arxiv.org/pdf/1408.5794). In the remaining range use dyadic blocks $H\le j<2H$ with $H=M^s$ as in §3, with an endpoint block cut off as needed. Choose coefficients $|\alpha_j|\le1$ to remove the absolute values. Set
\[
       S=\sum_{a,m,j} \alpha_j e(j f_a(m)),\qquad
       S_0=|S|/(AMH).
\]
The coefficients are independent of $a,m$. We use the two shifts of Robert–Sargos, retaining the signed sum over $a$ in the mixed term. For completeness pad both the $m$ and the $j$ sums by zero. Average their translates over $1\le u_0\le U$, $1\le r_0\le R$ and apply Cauchy–Schwarz in $(a,m,j)$ including the enlarged ranges of $m,j$. After expansion, for each difference $(u,r)$ the multiplicity is at most $UR$. Translate each resulting sum back to start at the original first variable. This gives
\[
     S_0^2\ll \frac1{UR}+\frac{M^{-.14}}U+
       \frac{M^{-.29}}R + \frac{|S_*|}{AMHRU}
                       +O(U/M),                               \tag{7}
\]
where
\[
 S_*=\sum_{a,m}\sum_{\substack{0<|r|\le R,\ 0<|u|\le U\\H\le j<2H}}
              b_{r,u,j} e\big(j f_a(m+u)-(j+r)f_a(m)\big).
\]
The coefficients of modulus at most one include shift multiplicity divided by $UR$, factors $\alpha_j\overline{\alpha_{j+r}}$ and both $j$ interval conditions. They vanish unless $j+r\in[H,2H)$. The $m$ interval may be restored to all of $\mathcal I$ at the boundary cost shown. To check the other terms of (7), $u=0,\ r\ne0$ uses the third derivative bound for $r f_a$ of derivative size $|r|M^{-1+\sigma+o(1)}$. Relative to $M$ this costs at most
\[
 M^{o(1)}\left((R M^{-1+\sigma})^{1/6}
                    + M^{-1/2}(M^{-1+\sigma})^{-1/6}\right)
                         \ll M^{-.14}.
\]
For $r=0,\ u\ne0$ use the second derivative bound with derivative of size $H|u|M^{-1+\sigma+o(1)}$. The corresponding relative cost is at most
\[
     M^{o(1)}\left((H U M^{-1+\sigma})^{1/2}
              +M^{-1}(H M^{-1+\sigma})^{-1/2}\right)
                          \ll M^{-.29}.
\]
The term with both shifts zero gives $1/(UR)$.

Average the $m$ sum in $S_*$ over further translations by $1\le n\le W$, at relative cost $O(W/M)$ after division by $AMHRU$. For each $a,m$ use the expansion
\[
 \begin{split}
 j f_a(m+n+u)-(j+r)f_a(m+n)
   ={}&-r f_a(m)+(ju-rn)f_a'(m)\\
     &+(ju^2+2jun-rn^2)f_a''(m)/2+\mathcal R .
 \end{split}                                                   \tag{8}
\]
The remainder has bounded derivatives in the scaled variables $j/H,u/U,r/R,n/W$, for all fixed mixed derivatives needed in partial summation. Indeed if $E(x)$ is the Taylor remainder of $f_a(m+x)$ after degree two, then
\[
           \mathcal R=-r E(n)+ju\int_0^1 E'(n+tu)\,dt .
\]
Its indicated derivatives are $O((RW^3+HUW^2)M^{-1+\sigma+o(1)})=o(1)$ by §3. This uses cancellation between the remainders at the two translates. In particular we can take $W$ larger than the length allowed by bounding the two remainders separately.

By partial summation in the four scaled variables it suffices to bound
\[
 \sum_{a,m}\left|\sum_{r,u,j,n} b'_{r,u,j,n}
              e(\mathbf x_{a,m}\cdot\mathbf y_{r,u,j,n})\right|,
 \qquad
 \begin{cases}
 \mathbf x=(f_a,f_a', f_a''/2)(m),\\
 \mathbf y=(-r,ju-rn,ju^2+2jun-rn^2).
 \end{cases}                                                   \tag{9}
\]
Here the $b'$ are bounded in modulus by one and independent of $a,m$. Indeed expand the multiplier $e(\mathcal R)$ by the fundamental theorem of calculus in each variable, taking absolute values of the derivatives and then maximizing over a common choice of the four integration cutoffs after summing over $a,m$. The bound for (9) is to be divided by $W$.

## 5. A large sieve and completion

The $\mathbf y$ are integer vectors in a box of side lengths $\ll R,HU,HUW$, and each occurs with multiplicity at most $M^{o(1)}$. In fact the first entry specifies $r$ and the next two entries $y_2,y_3$ satisfy
\[
                       r y_3+y_2^2=j(j+r)u^2 .
\]
The right side is a positive integer bounded by a fixed power of $M$. There are $M^{o(1)}$ choices of $u$ by the divisor bound, then at most two choices of $j$ and a unique $n$. Thus the squared sum of the grouped coefficients in (9) is $\ll M^{o(1)}RUHW$.

For clarity we give a direct large sieve estimate for (9). After linearizing the outer absolute values and applying Cauchy–Schwarz over the grouped $\mathbf y$ it suffices to bound the sum over the frequency box of
\[
               \left|\sum_{a,m} c_{a,m}
                            e(\mathbf x_{a,m}\cdot\mathbf y)\right|^2,
                      \qquad |c_{a,m}|\le1.
\]
Majorize the box by a constant times the product of three triangular frequency weights $(1-|y_i|/D_i)_+$ for integers $D_i\asymp R,HU,HUW$ respectively, chosen twice as large as necessary. Expansion gives the product of three Fejér kernels at the coordinate differences. For boxes in the torus of side lengths $\asymp 1/D_i$ in a regular grid, let $b_\nu$ denote the point counts. The kernel bound in each coordinate is $O(D_i/(1+d_i)^2)$ where $d_i$ is the circular grid distance. Using $2b_\nu b_{\nu'}\le b_\nu^2+b_{\nu'}^2$ and summing this product bound, the total is
\[
                      \ll (R H^2 U^2 W)\sum_\nu b_\nu^2 .
\]
In the third coordinate split the counts in each box according to the integer part of $f_a''/2$, into $\le M^{\sigma+o(1)}$ classes. Cauchy–Schwarz on these classes shows $\sum_\nu b_\nu^2\ll M^{\sigma+o(1)}\mathcal B$. Pairs in a common subclass satisfy (3) even with the actual real second derivative. We did not need the additional spacing in $f_a$ itself.

It follows on dividing (9) by $W$ that
\[
  \frac{|S_*|}{AMHRU}
   \ll \frac W M+
      M^{o(1)}\left(
          \frac{M^\sigma HU\,\mathcal B}{A^2 M^2}
                  \right)^{1/2}
   \ll \frac W M+M^{-.6677/2+o(1)}
\]
by (4). In (7), $UR=M^{s+.1667+o(1)}$ and $s\le .16668$, so after taking square roots even the diagonal gives $H S_0\le M^{-.00001+o(1)}$ up to an absolute factor. The exponents $.14+.2335$ and $.29+s-.0668$ both exceed $2s$ with larger margins, as does $.6677/2$. Thus (1) holds, for instance with $\xi=.000004$. $\square$

## 6. The quotient restriction

Return to EX (2) with the new $b,c$. Restrict $\mathcal A$ to the primes $q$ in that statement. Siegel–Walfisz gives $\#\mathcal A\ge A M^{-o(1)}$. For each $p,q$ periodize the nonnegative smooth bump in EX, supported where for some $h\equiv h_*\bmod 8K$
\[
              10^{-5}\le Q^\delta(N/(4pq+2)-h)\le2\cdot10^{-5}.
\]
The constant coefficient is a fixed positive multiple of $Q^{-\delta}/K$, and all coefficients are bounded in modulus by it. The positive frequencies have phase $j f_q(m)$ up to a constant, and the negative frequencies are conjugate. The tail $|j|>M^{.16668}$ costs $O(M^{-10})$ per pair by rapid decay since $\delta/b<.166673$. By (1), the remaining nonzero frequencies give $o(1)$ relative error after summing over the pairs. Thus there are at least $Q^{2-\delta-o(1)}$ successful products, counting each product once by the divisor bound. This is EX (4) over the extended range.

The prime-step argument of EX applies unchanged. To check its margins at the new upper endpoint, we have
\[
 \begin{split}
 (4-.30770-2.41)\cdot.14&>.30770/2,\\
 (4-.30770-1.95)\cdot.10&>.30770/2,\qquad 4-.30770>3.54 .
 \end{split}
\]
All the density estimates are independent of the representation of the denominators. Finally $p^3q\ll Q^{2+2b}=NQ^{-.00002}$ and $q\gg Q^{.152}$, so the hypotheses of [Long Coordinate](Long_coordinate.md) and of the size lemma of [Cubic Interval](../General/Cubic_Interval.tex) are fulfilled.

**Corollary.** At every sufficiently large width $n$ divisible by four, every integer
\[
            C\frac{\log\log n}{\log\log\log n}
                         \le m\le n-n^{24/37}
\]
is the size of a maximal partial Hadamard matrix. Thus $n-R(n)\ll n^{24/37}$.

Indeed use Cubic Interval through its stated endpoint with a fixed sufficiently small exponent loss. In the remaining range its large-two-part case still applies or $n=aN$ with $a=o(\log n)$ a power of two, $N\equiv4\bmod8$. Put $Q=4/\sqrt{1-m/n}$. Then $N=Q^{6-\delta}$ with $.304\le\delta\le .30770$ for large $n$, since $32/105>.304$ and $4/13<.30770$. Apply §6 and the same width choices as in Cubic Interval. We have $q^2=o(p)$ and $64\le 4pq(1-m/n)\le256$, so the same size lemma covers the required $m$. $\square$

The analytic gain here is small. The new point is the spacing estimate (4) and its use in a mixed difference with the whole family retained. This does not decide any particular unresolved order.

