# Two square roots and the fourth moment


**Theorem.** At every sufficiently large width $n$ divisible by four the maximum-size deficit satisfies
\[
                        n-R(n)\ll_\epsilon n^{18/31+\epsilon}
                                  \qquad(\epsilon>0).
\]
The family giving the bound is maximal. Here are the changes to [Square factor](Square_factor.md), abbreviated SF. There are two steps. First separate the long root of the square into a product to reduce the number of cyclic positions spent on the residual scalar counts. Then use a fourth moment at the zeros by applying the same spacing argument to products of the square roots. This latter step needs no independence assumption on the selected pairs of parameters.

Throughout use $N=U^{2+\beta}$ for fixed $5/13<\beta<1/2$. The number of words, packet sizes and bit choices may depend on $\beta$ as in [Outer binary](Outer_binary.md), abbreviated OB.

## 1. A divided square factor

Write $L=L_1 L_2$, where $L_i$ are both divisible by $g$, both comparable with $U^{1/4}\log U$, and
\[
         U^{1/2}(\log U)^2/B \le L\le 2U^{1/2}(\log U)^2/B,
                 \qquad B=8.
\]
Use two fixed intervals of positive relative length for the $L_i$ ensuring these inequalities for all their products. There are $U^{1/2-o(1)}$ different products by the divisor bound. If a product occurs more than once choose one factorization. No primality of either factor is needed.

Use the group $G=G_1\times G_2$, where $G_i=\mathbb Z/L_i$, and the normalized Hadamard product $H=H^{(1)}\otimes H^{(2)}$ with axes of sizes $L_i$ in SF §1. That proof holds for this group. To obtain the required cardinality $a<L$, write $a=a_1 L_2+a_2$ with $0\le a_i<L_i$. Choose an inversion-stable set $A_1$ of size $a_1$ in $G_1\setminus\{0\}$ and $A_2$ of size $a_2$ in $G_2$, using boundedly many intervals for each. Indeed take $\pm1,\ldots,\pm\lfloor a_i/2\rfloor$ and, if needed, $L_i/2$. Put
\[
                   A=(A_1\times G_2)\cup(\{0\}\times A_2).
\]
This and its complement are unions of boundedly many disjoint products of inversion-stable supports, each factor a union of boundedly many cyclic intervals. The case $a=L$ is immediate. This gives all the masks of SF.

The scalar count chain in SF §2 now uses the following factors.

* In sector 0 take the five axes $CB^2,L_1,L_1,L_2,L_2$ in that order, with the two copies of each $L_i$ denoting corresponding coordinates of the first and second long indices. On each axis take the amicable pair of SF. For the $j$th skew component take the symmetric factors on axes before it, the skew factor on axis $j$ and identities after it. Exactly as in SF these skew components anticommute and partition the unequal supports. Together with identity their successive initial segments give scalar weights all the prefix products of the five sizes, including the empty product.
* In sector 1 take the same prefix products by tensoring the corresponding initial symmetric Hadamards and identity on the remaining axes, including the full symmetric product for the central shift.
* In sector 2 define the matrices $D_{0,i}$ by the formula for $D_0$ in SF on the pair of axes of size $L_i$, with the chosen $H^{(i)}$. On this pair there are scalar weights $1,L_i,L_i^2$ from identity, an identity on the first and a cyclic packet on the second, and $D_{0,i}$ respectively. Tensor these choices, using the full Walsh convolution on the auxiliary binary axes for the largest weight. This gives a chain with successive ratios at most $\max(CB^2,L_1,L_2)$. All the factors and their transposes commute with each other and the masks. Indeed on the first long index every relevant matrix is diagonal in the product Hadamard basis. On the second it is a convolution on $G$. On the binary indices the actions are convolutions in the Walsh basis. Use the symmetric/skew split of SF.
* The openings for sector 3 are still bounded unions of product supports as in SF, now using the four separate cyclic axes of sizes $L_1,L_1,L_2,L_2$. For its own prescribed scalar supports use the prefix products of the same sizes as in sector 0. Use equality on unused axes, and the cyclic packets of SF on the long coordinates and $C$, handling the $B^2$ translations individually.

For clarity, a packet on any disjoint union of $m$ intervals may be made by taking the $w$ words for each interval on their translated supports and combining corresponding words with every independent choice of the relative signs. This gives $2^{m-1}w$ words with scalar average Gram, by cancellation of all crossed terms. With inversion-stable support the symmetric/skew split is applicable. Thus some $W=2^{O(1)} w^{z+5}$ suffices, fixing the extra power of two to cover the bounded number of intervals in the products. As in OB this can be fixed before choosing $K$.

The greedy division at every smaller size now costs at most $U^{1/4+o(1)}=o(v)$ slots, where $v=U^{\beta+o(1)}$ is the odd cyclic parameter. This proves the required cost (5) of OB. The special matching still has weights $R_0$ and $R$. Nothing else changes in the matrix proof, in particular in SF's proof of maximality using the whole selected sector 2 space.

## 2. Selecting pairs

Put $X=U^{1+\beta}$. Use the full procedure of SF §3, taking the distinct square roots just specified. In its lower sieve for $v$ replace the second derivative bound by the third derivative bound. More precisely the length in the progression parameter is comparable to $V/(4W)$ with $V=U^{\beta+o(1)}$ and the phase scale $T$ satisfies
\[
                         U^{1-\xi-o(1)}\le T\le U^{1+\xi}.
\]
The third derivative has absolute size comparable to $T/(V/(4W))^3$. The van der Corput third derivative estimate gives
\[
                 \ll (V/(4W))^{1/2} T^{1/6}
                                 +(V/(4W)) T^{-1/6}.
\]
This is $O(U^{\beta-2\xi})$ for sufficiently small fixed $\xi>0$, since $\beta>1/3$. Hence the same lower sieve works. The set $\mathcal B$ of successful pairs $(L,v)$ has size $A_*\ge U^{1/2+\beta-o(1)}$. As in SF, the prime progression and modulus are common to all the pairs, and the centers satisfy
\[
     Z_{L,v}=2KCB^2 L^2 v\exp(O(Q/U)),\qquad Z_{L,v}\asymp X .
\]

## 3. Moments and zero terms

For $|a_{L,v}|\le1$ write
\[
     D(t)=\frac{1}{A_*}\sum_{\mathcal B}a_{L,v}(Z_{L,v}/X)^{it},
                     \qquad T=U^{1+\eta}
\]
for a small real $\eta>0$. On any one-separated subset of $[-T,T]$ we have
\[
             \sum_t |D(t)|^2\le U^{1/2-\beta+O(\eta)+o(1)},\qquad
             \sum_t |D(t)|^4\le U^{O(\eta)+o(1)} .                 \tag{1}
\]
The first bound is precisely SF (3), retaining the $UYV$ term with $Y=U^{1/2+o(1)}$ the $L$ scale. For the second apply the spacing proof of SF (2) to the product pairs $(L L',vv')$. Their scales are $Y^2,V^2$, and the multiplicities cost at most $U^{o(1)}$ by the divisor bound. Indeed the logarithms for $D(t)^2$ are within $O(Q/U)$ of the logarithms of one fixed positive dilation of $(L L')^2 (vv')$. Therefore the spacing count at tolerance $\Delta$ is
\[
            \le U^{o(1)}\left[Y^2V^2+(\Delta+Q/U)Y^4 V^4\right].
\]
Expanding the mean square of $D^2$ on $[-2T,2T]$ exactly as in SF gives the normalized bound $U^{O(\eta)+o(1)}(U/(Y^2V^2)+1)$. The same bound holds for the derivative of $D^2$, because the logarithms are bounded after the normalization by $X$. This proves the second part of (1) by the same sampling argument.

For the smooth prime formula and treatment of real parts in narrow strips use [Outer widths](Outer_widths.md), abbreviated OW, and SF §3. We need the following density exponents for zeros of Dirichlet $L$-functions to polylogarithmic moduli:
\[
 c(\sigma)=
 \begin{cases}
      30/13 & 1/2\le\sigma\le 3/4,\\
      15/(3+5\sigma) & 3/4\le\sigma\le4/5,\\
      3/(3\sigma-1) & 4/5\le\sigma\le 0.99 .
 \end{cases}                                                       \tag{2}
\]
At shared endpoints either choice is valid. The assertion is a bound $U^{c(\sigma)(1-\sigma)+O(\eta)+o(1)}$ up to height $T$. Here and in all moment bounds one may fix a sufficiently small exponent loss.

For the first two rows use [Chen, Gupta and Li, Theorem 1.2](https://arxiv.org/pdf/2507.08296#page=3). The first row follows from the last bound since the moduli are $T$-smooth. In the first displayed bound of the theorem, choose $q_1=q$ in its notation. At polylogarithmic $q$ the four exponents of $T$, divided by $1-\sigma$, are
\[
       \frac3{1+\sigma},\quad \frac3{2\sigma},\quad
       \frac{9-10\sigma}{3(1-\sigma)},\quad\frac{15}{3+5\sigma}
\]
up to arbitrarily small fixed losses in the count. The last dominates throughout $[3/4,4/5]$. The third row of (2) is the classical Huxley bound as recorded in (1.5) of [the same paper](https://arxiv.org/pdf/2507.08296#page=2). The zeros below the half line only need the ordinary total count. Real parts above $0.99$ are treated just as in OW by the $1.2$ estimate and the zero-free regions. This works since $1+\beta>\max(1.2(1+\eta),2.41/2)$.

Let $\sigma$ denote the upper real endpoint of a strip as in OW, splitting at the break points and at $7/8$. With $\tau=1-\sigma$ the powers of $U$ bounding the normalized zero term by Cauchy or Hölder in (1) are, respectively, up to $O(\eta)+o(1)$,
\[
       -(1+\beta-c(\sigma)/2)\tau+(1/2-\beta)/2,\qquad
       -(1+\beta-3c(\sigma)/4)\tau .                                \tag{3}
\]
The allowed polylogarithmic factors and separation of real powers are as in OW. At $\sigma<1/2$ one can replace $\sigma$ by $1/2$ in the first bound. For $\sigma\le7/8$ the first exponent is nonpositive even at $\beta=5/13$. In fact
\[
       (18/13-c(\sigma)/2)(1-\sigma)\ \ge\ 3/52.
\]
For the first row of (2) this is immediate. On the other two pieces up to $7/8$ the left side is concave, so it suffices to check $3/4,4/5,7/8$ with the corresponding values of $c$. For $\sigma\ge7/8$ we have $c(\sigma)\le24/13$, so the second exponent is also nonpositive at $\beta=5/13$. For fixed $\beta>5/13$ all the used bounds are strictly negative with a uniform margin, allowing the losses. This supplies (2) of OW with the selected pairs and proves prime existence.

Consequently the deficit is $O(Qh)=N^{(1+\beta)/(2+\beta)+o(1)}$. Taking $\beta$ arbitrarily close to $5/13$ from above gives the stated $18/31+\epsilon$ result, with the same handling of powers of two in $n$ as in SF.
