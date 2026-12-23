# A square factor of variable odd part


**Theorem.** For every fixed $\epsilon>0$, every sufficiently large $n$ divisible by four admits a maximal partial Hadamard matrix of width $n$ with
\[
                    n-O_\epsilon(n^{3/5+\epsilon}) 
\]
rows. In particular this gives the same bound for the deficit of the maximum size $R(n)$. The estimate is uniform in the width. The matrix construction uses [Outer binary](Outer_binary.md), abbreviated OB, except for the changes proved below. The analytic input here requires only classical density bounds, together with the previously cited small-conductor zero-free inputs.

The obstacle in OB is that one of the three tails needs a Hadamard order of exact two-part four at distance $U^{\beta+o(1)}$ from a multiple of a *fixed* number of size $U^{1+o(1)}$. We construct complementary masks of arbitrary intermediate rank to within a bounded step on groups of order $B^2 L^2$, for **any Hadamard order $L$**, with fixed $B=8$. This produces a second long variable in the prime estimate. The exact pair-spacing estimate needed for the square divisors is an elementary count of rational fractions.

## 1. Masks on a square

Let $H$ be a real Hadamard matrix of order $L$, normalized to first column $\mathbf1$. Denote its columns by $h_j$, indexed by an abelian group $G$ of order $L$. Use $G=\mathbb Z/L$ for the present theorem. On the second copy of $G$ write $P_j$ for translation by $j$. Define
\[
  D_0=\sum_{j\in G} h_jh_j^\top\otimes P_j,\qquad
  D_A=\sum_{j\in G}\epsilon_j h_jh_j^\top\otimes P_j,\qquad
  D_* =D_0-2I_L\otimes J_L
\]
where $\epsilon_j=-1$ on $A=-A\subseteq G$ and $+1$ elsewhere. These are sign matrices. At the equal first-coordinate pairs $D_0$ is identically $+1$, so the subtraction flips precisely those entries. In the order with the second coordinate first, $D_0$ is a block array with all-ones diagonal blocks if $h_0=\mathbf1$, a form of the Bush-type construction.

All three matrices and their transposes commute, since the $h_jh_j^\top$ are mutually annihilating and the translations commute. They have common Gram $L^2 I$. This is immediate for the first two, while $D_0(I\otimes J)=L I\otimes J$ proves it for the third. They also have common square since $\epsilon_j^2=1$ and $(I\otimes J)^2=L I\otimes J$. Take $D'$ to be $D_0$ or $D_*$ and define
\[
                         K_\pm=(D_A\pm D')/2.
\]
They have complementary ternary supports, both invariant under transpose because $A=-A$. Moreover
\[
       K_-K_+=K_-K_+^\top=0,\qquad K_-K_-^\top=L^2\Pi_A,\qquad
                         K_+K_+^\top=L^2(I-\Pi_A).
\]
In fact, in the normalized orthogonal basis $H/\sqrt L$ on each axis, the matrix $D_A(D')^\top/L^2$ is a diagonal involution. Its entries are the signs $\epsilon_j$ on the first index, multiplied in the case $D'=D_*$ by $-1$ on the constant of the second index and $+1$ on its complement. This follows from
\[
         D_A D_0^\top/L^2 = E\otimes I,\qquad
         D_A D_*^\top/L^2 = E\otimes (I-2J/L),\qquad
              E=L^{-1}\sum_j\epsilon_j h_jh_j^\top .
\]
The negative projection is $\Pi_A$. Its diagonal is constant and its rank, writing $a=|A|$, is
\[
              aL\quad\text{or}\quad L+a(L-2),                      \tag{1}
\]
respectively. Both the zero product and the Gram assertions still hold for the combined Gram calculation if a matrix is split into symmetric and skew parts. Indeed each part is a linear combination of the matrix and its transpose, and the sum of their Grams equals the original Gram by normality.

### Combining eight choices

Let $B=8$ and use two binary axes of size $B$ with coordinates $(u,j)$. Put $R_0=B^2 L^2$. For each of the $B$ values of $j$ choose one pair $K_{j,\pm}$ above, independently choosing both $A$ and which $D'$ to use. Form a block array $K_\pm'$ on the two binary axes with block at difference $(u,j)$ equal to
\[
                        (-1)^{u\cdot j} K_{j,\pm}.
\]
The Walsh transform in the two binary indices at frequency $(s,t)$ gives $B(-1)^{t\cdot s}K_{s,\pm}$, by summing first over $u$. Consequently the new pair still commutes with both transposes and has complementary ternary supports, including invariance under transpose. Products across the two signs, also with transpose, vanish. The row Grams are
\[
                    R_0\Pi,\qquad R_0(I-\Pi)
\]
respectively for $K_-',K_+'$, where the projection is diagonal in the orthogonal sign basis using Walsh on the two binary indices and $H$ on each long index. Its rank equals $B$ times the sum of the eight ranks in (1). The diagonal is the rank divided by $R_0$.

Use the second choice in (1) for just one slice and vary its $a$ through $0\le a<L/2$. These values attain all even residues modulo $L$ with cost at most $L+L^2/2$ in the sum. The seven other slices supply all multiples of $L$ from zero to $7L^2$. As in OB §1 this realizes every multiple of $16$ between $R_0/4$ and $3R_0/4$. For every $a<L$ one can take
\[
            A=\{\pm1,\ldots,\pm\lfloor a/2\rfloor\}
                    \cup\big(\{0\}\ \text{if $a$ is odd}\big)
\]
and take $A=G$ for $a=L$. Each such $A$ and its complement is a union of a bounded number of cyclic intervals.

## 2. Realizing the matrix

Use OB with $N=U^{2+\beta}$ and any fixed $1/2<\beta<3/4$. Keep $q_0,q_1,t,Q,l,P,K,g$ and all the residue choices there. Here $U(\log U)^4\le R_0\le 4U(\log U)^4$ but $R_0=B^2 L^2$ as above, with $g\mid L$ instead of a power-of-four condition. In particular by [Two Cores](../../StageXXXIV/Maximum/Two_cores.md) we have an amicable pair on $L$, written $I+T,H_L$ with $T$ skew and $H_L$ symmetric. Thus $T$ has diagonal zero and sign entries elsewhere,
\[
         TT^\top=(L-1)I,\qquad H_L^2=LI,\qquad TH_L=-H_L T .
\]
The last identity follows from amicability $(I+T)H_L=H_L(I-T)$. Use any normalized $H$ of order $L$ for §1 independently.

Increase $W$ of OB by a bounded power of the common packet length and a bounded power of two for the extra product supports below. For instance take $W=16 w^{z+3}$. The bounds on label counts remain unchanged. Take $C$ as in OB and $R=C R_0$. The width equation, low mask counts and (3) of OB are unchanged. The residue of $B_0$ modulo $8KW$ is independent of $L$, since $8W\mid R$. In particular the prime class is fixed throughout the family. Choose $d_\Pi$ exactly as in OB §1 using the new masks. This gives the same widths and normalized target (6) there.

The new choices of $R$ require the following detailed replacements to OB §§3–5. For the auxiliary coordinates the word “full” means sign support on all pairs, and a scalar weight is the scalar in the average or total row Gram as in the slot rule of OB §4. Order the axes as $C,B,B,L,L$ with the two copies of $L$ in the order used for $D_0$.

### The order-two shifts and scalar supports

In sector 0 choose an amicable pair on the combined binary axes of size $CB^2$, available by the two-power construction. On the three consecutive axes of sizes $CB^2,L,L$ write their pairs as $I+T_j,H_j$. Put
\[
    E_1=T_1\otimes I\otimes I,\quad
    E_2=H_1\otimes T_2\otimes I,\quad
    E_3=H_1\otimes H_2\otimes T_3 .
\]
These are skew, anticommute in pairs, and cover every unequal pair once according to the last differing axis. Their Grams sum to $(R-1)I$. Use them for the $S_j$ at cyclic difference zero in OB §3. Full scalar support in sector 0 uses these three components together with identity. For the intermediate weight $CB^2L$ use just $E_1,E_2$ and identity, i.e. require equality in the last axis. Weight one uses identity. All these components commute up to signs.

In sector 1 use $H_1\otimes H_2\otimes H_3$ for the central shift of OB, and for full scalar support. Use $H_1\otimes H_2\otimes I$ for weight $CB^2 L$ and identity for weight one. These choices commute.

In sector 2 use the masks $K_\pm'$ of §1 in the special matching, with identity or a symmetric Walsh convolution Hadamard on $C$ as in OB. Full scalar support uses that latter Hadamard, the usual symmetric Walsh convolution on $B^2$ and the sign matrix $D_0$ on $L^2$. For intermediate weight $L$ use equality in all but the last axis and a full circulant scalar packet on the last. For weight one use identity. Split normal convolutions and $D_0$ or $K_\pm'$ into symmetric and skew parts. All the outer factors in this sector commute, since the last-axis convolutions commute with the translations $P_j$ and the first $L$-axis actions use only identity and the mutually annihilating $h_jh_j^\top$. In products bearing the two different masks the inner factors on the $l$ axis may fail to commute exactly as in OB, but the outer product vanishes in both orders. This verifies all the required relations.

In sector 3 take scalar convolution packets on the product of the binary axes and the two cyclic groups of order $L$. Use individual binary translations on $B^2$. Use a cyclic group on the $C$ indices in **sector 3 only**, taking singleton, full or off-origin cyclic packets. That group structure need not be the one used in the other sectors, since the supports relevant there are just equality and its complement.

For any inversion-stable support that is a union of at most two disjoint intervals on a cyclic axis, take a packet on each interval, using translation and padding by zeros. Combine two corresponding words by both relative signs to cancel cross terms. The result is a packet of at most $2w$ words, duplicable to any larger power of two. The selected $A$ of §1 and their complements can be taken with at most two cyclic intervals each. At each fixed translation in the $B^2$ axes the support of $K_-'$ depends on the first $L$ coordinate only through equality, and on the last through membership of the difference in $A$. This follows from $D_A$ and from the diagonal change defining $D_*$. Thus it is a union of a bounded number of product supports with scalar packets in this sector. The same holds for the complement and for all subspace supports specified above. On the $B^2$ axes, when unequal or equal $CB^2$ indices are required, separate the individual translations to obtain the same description. Use symmetric/skew splitting on inversion-stable supports. All components here are convolutions and commute. Both weight $R$ and weight $L$ (equal except in the last axis), as well as weight one, are available in sector 3.

To fix sizes once and for all, $W=16w^{z+3}$ suffices with the cyclic choice on $C$, including the packets on the $z$ prime axes of $P$. The size $CB^2$ is a power of four. An amicable pair there also follows directly from the binary matrices of Young by taking their skew sum and the ordinary Walsh matrix.

### The budget

In each sector divide each count $n$ in multiples of $W$ first by the weight $R$, then by the stated intermediate weight, then use ones. Since both successive ratios are $U^{1/2+o(1)}=o(v/W)$, the cost in slots is at most $n/R+o(v)$, as in (5) of OB. In sector 2 this also accounts for the packet on the last axis by using the product packet as part of $W$. The special matching still has weights $R$ and $R_0$ and cost $A/R+o(v)$ in the notation of OB, with $A=h/(32K)$. The other counts, their signs, and the remaining-capacity check in OB §5 are unchanged. All the complements are filled with scalar Gram as above. Thus the proof of (6) in OB applies, including the diagonal argument.

The tail arrays are those of OB §6, using the new orthogonal sign basis on $R_0$ in place of its Walsh basis. In particular the $\lambda=Qh/R_0$ columns per selected frequency are realizable since $\lambda=2KvCQ$. This gives the claimed orthogonal family of size $4Ph$.

### Maximality without denominators from $L$

We need a modification of OB §6. The extra circulants in the last axis can mix the selected nonconstant columns of $H$. The full subspace selected by $\Pi$ is invariant under the sector 2 components and their transposes, since they commute with $\Pi$ as proved above. It is enough to use all these columns together.

Suppose a perpendicular sign vector has initial section $x$. With the notation of OB §6, project onto the three tail spaces. Since the square matrix is invertible on the remaining directions, its initial kernel equation gives
\[
                        x=V_0 b_0'+V_1 b_1'+x_2
\]
where $x_2$ belongs to the direct sum of the images of the selected $V_a$ in sector 2. At each point the four Walsh entries of $x$ have zero coefficient against $f_3$. The only sign quadruples of this form are $\pm f_0,\pm f_1,\pm f_2$. Thus $b_0',b_1'$ have entries among $0,\pm1$.

For $i=0,1$ the action $M_i$ and its parity are exactly as in OB §6. In particular $M_i/2$ is integral and orthogonal modulo two. Hence $b_i'$ has constant parity, and if nonzero it consists entirely of signs. The norm bound $s_i^2\ge (N-4Ps_i)h$ would then contradict OB (3). We must have $x=x_2$.

On this direct sum the squared action is $N-4Ph=s_0+s_1+S$, where $S=\lambda d_\Pi$. The images of the $V_a$ are mutually orthogonal with $V_a^\top V_a=4l R_0 I$. Therefore the whole initial equation gives
\[
      (N-4Ph)\,4Ph=\|S_*x\|^2
           =\sum_a\|V_a P_a t_a\|^2
           =4l R_0\lambda^2 d_\Pi=4Ph\, S
\]
for the sign tail vectors $t_a$. This is impossible since $s_0+s_1>0$. It proves maximality without requiring that $L$ be a power of two.

## 3. Finding the widths

We show how the free factor $L$ changes the prime estimate. Fix $1/2<\beta<3/4$, put $X=U^{1+\beta}$, and take the primes $q_0,q_1,t$ as in [Outer widths](Outer_widths.md), abbreviated OW. Let $L$ vary over all multiples of $g$ in
\[
                [U^{1/2}(\log U)^2/B,\ 2U^{1/2}(\log U)^2/B] .
\]
For each $L$, take $R=C B^2 L^2$ and use OW §1 with this $R$. The procedure and the lower sieve work uniformly with a smaller cutoff for divisors if necessary. In detail, on $v\asymp V=N/(8KRU)$ in its OW progression, take divisor tests $b\le U^\xi$ and smooth Fourier cutoff $D_b U^\xi$, for $\xi>0$ small in terms of $\beta-1/2$. The reciprocal phase scale $T$ is then in $[U^{1-\xi-o(1)},U^{1+\xi}]$. The second derivative bound
\[
                  O(\sqrt T+V/\sqrt T)
\]
is $O(U^{\beta-2\xi})$ if $\xi$ is small enough. This suffices for the lower sieve of [Packet widths](Packet_widths.md) §1. Thus each $L$ has $U^{\beta-o(1)}$ different successful $v$. Take $z$ using this smaller fixed sieve exponent in the initial parameters.

Let $\mathcal B$ denote the collection of all the successful pairs $(L,v)$, and $A_*=|\mathcal B|\ge U^{1/2+\beta-o(1)}$. Each supplies $h=2K C B^2 L^2v$, its corresponding $P$, and $Z_{L,v}=N/(4P+4q_0)$ satisfying (1) of OW,
\[
                     Z_{L,v}=h\exp(O(Q/U)).
\]
The class for the prime $\pi$ is independent of $L,v$, as noted above. We prove (2) of OW for this whole collection in place of its $\mathcal V$.

### A count for squares times a variable

Write $Y\asymp U^{1/2}(\log U)^2$ for the $L$ scale and $V=U^{\beta+o(1)}$ for the common $v$ scale. Both variables have bounded scale ratios in the full collection. For $0<\Delta\le1$, the number of ordered pairs of pairs for which
\[
                 |\log Z_{L,v}-\log Z_{L',v'}|\le\Delta
\]
is at most
\[
               U^{o(1)}\big[ YV +(\Delta+Q/U) Y^2 V^2\big].       \tag{2}
\]
Indeed the rational numbers $L/L'$ and $v'/v$ satisfy
\[
                    |(L/L')^2-v'/v|\ll \Delta+Q/U .
\]
Split their reduced denominators into dyadic ranges $D$ and $E$. There are $O(D^2)$ possibilities for the first fraction with spacing $\gg D^{-2}$, also after squaring since all ratios are bounded above and below. They have multiplicities $O(Y/D)$. The second fractions have the analogous bounds with $E,V$. Counting partners of each fraction from the other set by spacing, in both directions, gives at most
\[
          O\left(\frac{YV}{DE}
            [\min(D^2,E^2)+(\Delta+Q/U)D^2 E^2]\right).
\]
Sum over the ranges up to $D\ll Y,E\ll V$ to obtain (2). This bound is independent of all the previous restrictions.

### The zero terms

Use the smooth explicit formula (3) of OW with the inner polynomial now running over $\mathcal B$. For arbitrary coefficients $|a_{L,v}|\le1$ and $T=U^{1+\eta}$ for small fixed $\eta>0$, (2) gives
\[
 \int_{-2T}^{2T}\left|\sum_{\mathcal B}
             a_{L,v}(Z_{L,v}/X)^{it}\right|^2 dt
        \ll U^{O(\eta)+o(1)}(U YV+Y^2 V^2)
        \ll U^{O(\eta)+o(1)} A_*^2.                                \tag{3}
\]
To see the first bound expand the square and majorize the integral at log difference $d$ by $O(\min(T,1/|d|))$, summing first through $1/T$ and then in dyadic ranges. The last inequality uses $\beta>1/2$. The derivative of the polynomial has the same bound since the logarithms of $Z_{L,v}/X$ are bounded. Thus (3) holds for the sum of squares on any one-separated set of ordinates in $[-T,T]$ by the elementary one-dimensional Sobolev inequality on their disjoint unit intervals. The local zero counts cost only logarithmic powers. As in OW, split the real parts into strips of width at most $1/\log U$ and expand the real factors $(Z_{L,v}/X)^{\Re\rho-1}$ about a fixed point in a strip. This again costs at most logarithmic powers by boundedness of the logarithms.

For real parts at most $0.99$, with $\sigma$ the upper endpoint of the strip, use Cauchy with (3) and the classical zero-density exponent $2.41$ of [Packet widths](Packet_widths.md) §2. The contribution to the zero sum divided by $A_*$ is at most
\[
                U^{-(1+\beta-2.41/2)(1-\sigma)+O(\eta)+o(1)}.
\]
For real parts below one half one may replace $\sigma$ by one half and just use the ordinary total count. These are uniform power savings with sufficiently small $\eta$. For real parts above $0.99$ use the final paragraph of the zero estimate in OW, which only requires $1+\beta>\max(1.2(1+\eta),2.41/2)$. The other contour and prime-power bounds of OW apply unchanged. This proves the required prime estimate, including arbitrary fixed logarithmic error savings and the same extension to polylogarithmic moduli as there.

## 4. The exponent

The family has deficit $s_0+s_1+S=O(Qh)=N^{(1+\beta)/(2+\beta)+o(1)}$. Taking $\beta$ arbitrarily close to $1/2$ from above gives $3/5+\epsilon$. The general-width reduction is as in OB §6. This proves the theorem. The argument does not construct a full matrix at any particular open order.
