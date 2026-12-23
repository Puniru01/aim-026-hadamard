# Moving the rank mask into the outer shifts


**Result.** For every sufficiently large multiple of four $n$, there is a maximal partial Hadamard matrix of width $n$ with
\[
                      n-O_\epsilon(n^{42/67+\epsilon})
\]
rows for every fixed $\epsilon>0$. In particular this is a bound on $n-R(n)$ for the maximum size. The proof uses the analytic input in [Outer widths](Outer_widths.md), including the indicated zero-density estimate. The matrix portion below allows much smaller deficits if its width hypotheses can be supplied.

The obstacle in [Variable tail notes](Variable_tail_notes.md) was the growth of the exceptional low block when the number of frequencies is large. We put the binary frequency space **among the shifts** in the Young construction. This leaves the low block order unchanged. The order-two shifts can be covered by skew matrices in one Walsh sector, with the varying projection in a different sector. There is also a sign-packing issue. On positions where a mask needs no entry for the varying projection, we must supply entries whose Gram is scalar even though the support need not be a subspace. We use the binary matrices of Young on these supports, with commutation signs encoded in the choice of labels.

The sign construction uses [Young](https://arxiv.org/pdf/2612.12372), especially (7)–(9) in the arXiv version, the packet input in [Two Thirds](../../StageXXXIV/Maximum/Two_thirds.md), the large-two-part skew and symmetric core existence input of [Two Cores](../../StageXXXIV/Maximum/Two_cores.md) and the extension to skew inner components in [Unequal Cores](../../StageXXXIV/General/Unequal_Cores.tex). The inner plane and units follow [Packet filling](Packet_filling.md), abbreviated PF. All claims here are author proofs relative to those inputs.

## 1. Parameters and the variable rank

For the width $N\equiv4\bmod8$ write $N=U^{2+\beta}$ with $\beta=17/25$. We will use the following sizes, all for sufficiently large $U$. They also work with any other fixed $\beta>0$ if the arithmetic input holds.

* $q_0,t$ are primes of size comparable with $(\log U)^{1/10}$, $q_1$ is a prime of size comparable with $(\log U)^{6/5}$ not dividing $N-1$, $Q=q_0q_1t$ and $P=lQ$ with $U\le P\le1.01U$. The number of prime factors of $P$ with multiplicity is bounded by a constant $z$. Put $r_i=P/q_i$ for $i=0,1$.
* $W=w^z$ is the common power-of-two packet size from PF §1. Set $g=2^k,\ K=g^2$ with $k$ as in that section, enlarged so that $(Ww)^2=o(k)$. All fixed powers of $K,W$ are smaller than each fixed iterated logarithm of $N$. We take
\[
             l,q_0,q_1,t\equiv-1\pmod{256KW}.
\]
* $R_0$ is a power of four in $[U(\log U)^4,4U(\log U)^4]$. Choose a power of four $C\in[64W,256W]$ and set $R=C R_0$. The outer order is $h=2KvR$ with $v\equiv1\bmod4W$, $v=U^{\beta+o(1)}$. The square section has side $4Ph$.
* For $p_0=(N/h-4P-2)/Q$, we require $0.4\le p_0\le0.56$. There is a prime $\pi$ for which, writing $s_0=\pi+1$ and $Z_i=N/(4P+4q_i)$,
\[
          -0.04\le \frac U{q_0}\log(s_0/Z_0)\le-0.02,\qquad
                         s_0\equiv4q_0B_0\pmod{32Kq_0W},\qquad s_0\equiv N\pmod{q_1},
\]
where $B_0$ is fixed in §2 before the choice of $v,\pi,l$.

Here is a form of the complementary masks of [Walsh ranks](Walsh_ranks.md) suited to the remaining signs. Write $R_0=B^2 L^2$ with $B=8$, $L$ a power of two. On the binary vector space of size $R_0$ use coordinates $(x,y,u,j)$ in binary spaces of sizes $L,L,B,B$. For each $j$ choose two sign functions $\epsilon_j,\eta_j$ on the spaces of size $L$, and put
\[
    b_1=(-1)^{x\cdot y+u\cdot j}\epsilon_j(x),\qquad
    b_2=(-1)^{x\cdot y+u\cdot j}\eta_j(y).
\]
The convolution matrices $B_i'$ with these functions have square $R_0 I$, by summing first over $y,u$ or $x,u$ in their Walsh transforms. If $K_\pm=(B_1'\pm B_2')/2$, then their ternary supports are complementary, and
\[
       K_-^2=R_0\Pi,\qquad K_+^2=R_0(I-\Pi),\qquad K_-K_+=0
\]
for a coordinate projection $\Pi$ in the Walsh basis. Writing $a_j,b_j$ for the two negative counts, the rank is
\[
      d_\Pi=B\sum_j\big[(a_j+b_j)L-2a_jb_j\big].
\]
This follows also by taking the diagonal and trace of $K_-^2$. Every multiple of $2B$ between $R_0/4$ and $3R_0/4$ occurs. Indeed set $a_j=1$ on one slice and zero on all others. Taking $0\le b_j<L/2$ there gives every even residue modulo $L$ inside the sum, with cost at most $L+L^2/2$. The other seven $b_j$ supply every multiple of $L$ through $7L^2$. We choose the negative sets in a particular way in §4 that allows every such count.

Let $p=d_\Pi/R_0$. The third tail will have width $S=p Qh$ exactly. We choose $d_\Pi$ so that
\[
               s_1=N-4Ph-S-s_0,\qquad
            -0.04\le\frac U{q_1}\log(s_1/Z_1)\le-0.02 .                \tag{1}
\]
Indeed the real solution with $s_1=Z_1\exp(-0.03q_1/U)$ has $p=p_0+o(1)$, since $s_0,s_1\sim h$. Rounding $d_\Pi$ to a multiple of $2B$ costs at most $2B Qh/R_0=o(q_1h/U)$ in width, as required.

## 2. The low masks

As in PF write $N/4=g a+r_0$, with $0<r_0<g$ odd. Choose $c$ congruent to $a$ modulo $32W$, using only the corresponding low bits. The unused bits of a $k$-bit mask are split between $c_0,c_1$ with two long disjoint runs as in Young. In particular $c+c_0+c_1=g-1$ with disjoint bits and both $c_j$ have a run of ones of length $\gg k$. Take
\[
            r_0\ell\equiv(a-c)/4\pmod{8gW},\qquad
             2^{z+5}gW\le\ell\le (2^{z+5}+8)gW .
\]
Thus $8W\mid\ell$. Define
\[
 \begin{split}
 d&=(1+4\ell g)r_0+gc,\\
 B_0&=(1+4\ell g)(g-r_0)+g c_0+K(R-1),\\
 B_1&=g c_1+K R .
 \end{split}                                                       \tag{2}
\]
Then
\[
 d+B_0+B_1=(2R+4\ell)K,\qquad
 N\equiv4d\bmod128KW,\quad B_0\ \text{odd},\quad g\mid B_1 .
\]
Here $d\ge2^{z+5}KW$ and $d,\ell\le(\log N)^{o(1)}$. We have $32KW\mid S$ from $h/R_0=2KvC$. Since $q_i\equiv-1\bmod256KW$ and $8W\mid\ell$, we get
\[
                   s_i\equiv4q_iB_i\bmod32Kq_iW\quad(i=0,1)
\]
by (2) modulo $32KW$ and by $q_1\mid S,4Ph$ and $s_0\equiv N\bmod q_1$ for the extra modulus in the second sector. This is the reason to use two distinct primes.

Use the four Walsh columns $f_i$ and $F_i=f_i f_i^\top$ of PF. The low blocks are
\[
           D=F_3\otimes J_P-2I_{4P},\qquad
       A_i=F_i\otimes H_{r_i}\otimes J_{q_i}\quad (i=0,1),
\]
where $H_{r_i}$ is the symmetric core of PF. For the permutation on the inner coordinates use the low Walsh-bit flip, denoted here by $\mathcal R$. The other matrix used in the main blocks is the skew core $C_l$ of PF. The quantities
\[
    M=\frac{N-4d}{128K},\qquad A=\frac h{32K}=\frac{vR}{16},
       \quad \sigma=\frac{d(P-1)}{8K},\quad \tau_i=\frac{s_i}{32K}
\]
will be used in the same Gram units as PF. The first three are multiples of $W$. In particular
\[
 \begin{split}
   h&\sim N/(4P),\qquad s_i-h=(p_0/4+o(1))Qh/P,\\
   b&:=M-PA=(p_0/4+o(1))QA,\qquad
   b_i:=M-(P+q_i)\tau_i\in[0.01q_iA,0.09q_iA].
 \end{split}                                                       \tag{3}
\]
For the first line use $N=(4P+2+Qp_0)h$ and $q_i=o(Q)$. For the $b_i$ use $(P+q_i)(Z_i-s_i)/(32K)-d/(32K)$ and the narrow intervals in §1. All $b,b_i$ are multiples of $W$, since $r_i+1$ is divisible by $256KW$.

## 3. Extending the outer shifts

We specify carefully how the three counts (2) and the ordinary coefficients are implemented. The shift coordinates have sizes $2v,R$ and the two binary label coordinates have size $g$ each. Write $z$ for the signed cyclic shift with $z^{2v}=-I$. We use the integer $z$ of §1 only in bounds and word counts.

At cyclic difference zero and **equal** $R$ indices, take $Z$ of Young (9) with the block parameters $D,A_0,A_1$ as in [Power Saving](../../StageXXXIV/Maximum/Power_saving.md), replacing Young's rank-one $Q_i$ by $A_i$. At $\ell$ cyclic positions chosen as in Young use his family with $T$ in the last factor on the same equality support, that is, with factor $I_R$. For the central positions use $z^v$ with $A_1$ and with a full symmetric Walsh convolution Hadamard $H_R$ on the $R$ coordinate (use a nondegenerate hyperbolic quadratic sign). Finally at cyclic difference zero and **unequal** $R$ indices use skew matrices $S_j$ on that coordinate, with disjoint supports covering all unequal pairs and Grams summing to $(R-1)I$, as in §4. Use the inner matrix $A_0$ for all these, with the ordinary $W_k$ and label factors. These terms are skew in the combined shift and inner coordinates. Thus the two modifications of the low counts from Young (8) are the replacement of the central $K$ contribution on $A_0$ by $KR$ on $A_1$, and the new $K(R-1)$ contribution on $A_0$. This gives (2).

All other slots occupy cyclic positions among $1,\ldots,(v-1)/2$ together with their reflected and central copies. The $\ell$ positions already used can still receive ordinary components on the complementary $R$ support. A slot, in the units used below, consists of two positions before reflection. A component there looks like
\[
                  E\otimes F_i\otimes L ,
\]
with $E$ on the binary space of size $R$ and $L$ on the $P$-plane. Each of $E,L$ is symmetric or skew with entries $0,\pm1$. The product supports, before tensoring with $F_i$, partition the available positions in the $R$ and $P$ coordinates. Components of the same type at $n$ slots are put on a Young list of length $2n$. With fixed factor order suppressed, they add
\[
                 8Kn\, EE^\top\otimes F_i F_i^\top\otimes LL^\top
                                                                        \tag{4}
\]
to the row Gram. After subtracting $4dI$ and dividing by $128K$ this is $n\,EE^\top\otimes LL^\top$ on sector $i$.

### Verification of (4) with signed commutations

Within a sector the combined $E\otimes L$ factors we use commute up to individually specified signs, always commuting with the original low factors $D,A_0,A_1,\mathcal R$ on the inner coordinates. Across sectors the products in both orders are zero. All $E$ factors commute with the identity used for the low masks and the $\ell$ list. We give the details since arbitrary signed commutations were not needed in PF.

For each translated word $f$ in the list, take the two skew shifts $f-f^\top,z^v(f+f^\top)$ for a symmetric combined component, and the two symmetric shifts $f+f^\top,z^v(f-f^\top)$ for a skew combined component. Supports in the two cases are identical. The two products of shifts with the respective component are skew, and their Gram sum has factor $4ff^\top$. Over the list this gives $8nI$ on the cyclic coordinate by the packet identity. Between any two such products the commutation sign is that of their combined components, since the cyclic operators commute. This includes the central and the new skew terms, which are individually skew in the same coordinates.

Use Young's two binary label classes according to the action of $\mathcal R$. In each class take symmetric Hadamard labels commuting with $W_k$ and anticommuting with the required low masks $X,X_b$ of Young (9). For any two different terms choose their labels to have **opposite commutation sign** to the products just described, and choose anticommutation when no condition is imposed by a zero product. Such a graph of relations on $s$ terms costs at most $4\binom{s}{2}$ bits of the permitted run. Indeed Young's order-16 matrices $E=W_4,F,G$ are symmetric Hadamards with $E$ commuting with $F,G$ and $FG=-GF$. For each desired anticommutation tensor one separate four-bit factor with $F,G$ for the designated terms and $E$ elsewhere. Use $W$ of order two on remaining individual bits. This preserves the low relations for the same reason as in Young. We have $s=O_{\beta,z}(Ww)$ for each list of all terms taken together, by the bounded decompositions below. Thus the runs suffice. For the $\ell$-terms require all the original anticommutations with the other labels.

On one class each ordinary term now has the skew product described above times a symmetric binary label and $W_k$ on the other binary coordinate. The mixed Gram between two distinct terms is zero since their combined transpose products cancel by the opposite signs. Against the original zero-shift term and the $\ell$-list the calculation in Young (9) is unchanged, using commutation with $D,A_0,A_1,\mathcal R$, symmetry of $T W_k^\top$ and anticommutation with the relevant low masks. This gives the factor $K$ in (4). The central and the new skew terms give exactly the contributions in (2). All ordinary components use complete four-by-four Walsh subblocks at occupied positions. Thus the two classes give sign entries by the same rule as in Unequal Cores, even with independently chosen labels. The original zero-shift and $\ell$-terms use the original signed permutations. The final array consists of signs.

## 4. Binary supports and counting

We describe how to realize integer counts of inner components, including a varying rank, while satisfying the commutations in §3. The elementary signed matrices on $m$ bits needed here are Young's
\[
   T_j=I_{2^{m-j-1}}\otimes
            \begin{pmatrix}0&1\\-1&0\end{pmatrix}
                    \otimes W_1^{\otimes j}\qquad(0\le j<m)
\]
with $W_1$ the order-two symmetric Walsh matrix. They are skew with pairwise disjoint supports, Gram $2^j I$, and anticommute in pairs. Their supports are precisely the pairs of indices whose highest differing bit is $j$. The sum for any group of bits has scalar Gram given by the sum of the $2^j$, and sums for disjoint groups anticommute. Together with $I$ these matrices partition the whole square. Refining a fixed partition of the bits into a bounded number of classes therefore gives a bounded collection of signed components. Tensor products of such components on fixed separate axes commute up to signs.

A power-of-four subspace size $D'$ dividing $R$ will mean the support on pairs whose $R$ indices agree beyond the lowest $\log_2 D'$ bits, with no restriction on these low bits. Use a fixed bit order. The resulting row support size is $D'$. We use the following system in the four sectors.

* In sector 0, partition the $R$ bits according to the bounded number of cuts used for the subspace sizes. Use the skew sums on these groups as the $S_j$ of §3. Each required subspace support is filled by the appropriate groups and the identity. Their Grams sum to $D'I$. Their commutations with the $S_j$ are as required.
* In sectors 1 and 2 fill a subspace support by identity on the remaining bits and a symmetric Walsh convolution Hadamard on the low bits, as available from the hyperbolic quadratic sign. All such choices commute, including with the $H_R$ in sector 1 and the complementary masks of §1 in sector 2, since they are binary convolutions.
* For sector 3 use separate axes of sizes $C,L,L,B,B$. On the first three use the skew sums and identity just described, separately on each axis, refining the bit partitions as necessary. On the last two use individual binary translations, a bounded number of symmetric commuting permutations. Thus subspace supports and their complements can be filled in this sector with products of these components, with scalar Gram equal to the relevant support size. Indeed the equality conditions on any required final bits of each axis are unions of the disjoint component supports. One may use any union of such product supports, adding their Grams separately.

In particular, in §1 the negative sets can be chosen to consist of all nonzero differences whose highest bit belongs to the binary digits of $a_j$ or $b_j$, respectively, and their complements include zero. This implements any of the required counts. Refine the first three bit partitions in sector 3 by these boundedly many digit sets. The support of $K_-$ is now a union of the resulting product supports, since the $j$ coordinate is a specified translation, the $u$ coordinate is free, and the two tests on $x,y$ are the indicated digit conditions. It can be filled in sector 3 by components with scalar Gram $d_\Pi I$, although its sector 2 signing has Gram $R_0\Pi$. This difference is essential.

### Realizing counts

For an inner support with one signing or a packet of $W$ signings in one sector, a count $n$, a multiple of $W$, means $n/W$ copies of the packet as in PF. It can be implemented with binary Grams scalar, in at most
\[
                        n/R+o(v)                                   \tag{5}
\]
slots. Choose a bounded chain of powers of four from $1$ to $R$ with consecutive ratios at most $v^{1/2}$, possible since $v=U^{\beta+o(1)}$ and $R=U^{1+o(1)}$. Use these as the subspace sizes above. Divide $n/W$ greedily by the chain in decreasing order. For each unit at size $D'$ take $W$ slots with that binary support and the $W$ successive inner signings, splitting into the signed components when necessary. This gives the prescribed count. Every digit except the one at $R$ is at most $v^{1/2}$, proving (5). Repeated occurrences of identical types are joined into one list.

We also use a special matching in sector 2. On the $R_0$ coordinates place the complementary $K_-,K_+$ with different inner supports allowed. On the $C$ coordinate use a full symmetric Walsh convolution Hadamard or identity. This gives weights $R$ or $R_0$ multiplying the two respective complementary projections. The common count $A$ is a multiple of $WR_0$ by the choice of $C$. Divide first by $WR$, using $W$ slots per quotient unit and weight $R$, then use weight $R_0$ for the remainder. The slot cost is $A/R+O(WC)=A/R+o(v)$. The complementary openings in these slots will always be filled in sector 3 using the digit refinement above.

## 5. The inner allocation

In each Walsh sector the target for the normalized Gram as in (4) is the following, with cyclic and binary identity factors left implicit. Write $\widetilde\Pi=I_C\otimes\Pi$ on the $R$ coordinates.
\[
 \begin{array}{c|l}
   0,1 & M I-\tau_i J_P\\
   2 & M I-Q A\,\widetilde\Pi\otimes J_l\otimes I_Q\\
   3 & M I .
 \end{array}                                                        \tag{6}
\]
The $D$ term beyond $4dI$ contributes $\sigma J_P$ in sector 3. The two other low terms have the effect of $B_i/(8K)$ units of $H_{r_i}\otimes J_{q_i}$ in their sectors. Coordinates of the $P$-plane may be regrouped in each sector, since the different sectors have zero product.

Use the scalar packets $\mathcal P$ of PF §3 on the prime axes of $P$. They have $W$ terms, counting repetitions, and give Gram equal to the support size times identity on average. For any convolution on an inversion-stable product support use the disjoint symmetric and skew parts as in PF §3. Their Grams sum to the original Gram. A fixed symmetric or skew tensor factor outside the convolution does not affect the rule.

**Sectors 0, 1.** As in PF §4 take ordinary count $\tau_i/q_i-B_i/(8K)$ of $H_{r_i}\otimes J_{q_i}$. This is a positive multiple of $W$, since $B_i/(8K)=O(R+(\log U)^{o(1)})=o(A/q_i)$ and the width congruence holds. The outstanding target is
\[
          (r_i+1)\tau_i I_{r_i}\otimes(q_i I-J_{q_i})+b_i I .
\]
Take $\mathcal P_{r_i}\otimes C_{q_i}$ and $I_{r_i}\otimes C_{q_i}$ with counts $u_i,z_i$ and $I_{r_i}\otimes\mathcal P_{q_i}$ and $I_P$ with counts $e_i,l_i$, where
\[
      r_i u_i+z_i=(r_i+1)\tau_i,\qquad
      q_i e_i+l_i=b_i,\qquad
           0\le z_i<r_i W,\qquad 0\le l_i<q_i W .
\]
Here $C_{q_i}$ is the skew character core on the prime axis. The solutions in multiples of $W$ exist by (3) and divisibility of $r_i+1$. This is exactly the stated residual. All the inner factors commute since the potentially conflicting ones have factors $C_{q_i},J_{q_i}$ annihilating one another. The binary factors use §4 and (5).

**Sector 2.** In the special matching of §4, place $C_l\otimes\mathcal P_Q$ on $K_-$ and $\mathcal P_l\otimes\mathcal P_Q$ on $K_+$. Use the common count $A$. This supplies
\[
                       PA I-Q A\widetilde\Pi\otimes J_l\otimes I_Q .
\]
Although $C_l$ need not commute with the packet on $l$, the corresponding components have product zero in both orders by $K_-K_+=0$. For the remaining $bI$ use $I_l\otimes\mathcal P_Q$ and $I_P$ with counts $e,l'$ satisfying
\[
                     Qe+l'=b,\qquad 0\le l'<QW
\]
in multiples of $W$, using (5). These terms commute with the matching, since $I_l$ commutes with both factors on $l$ and all matrices on $Q$ are convolutions.

**Sector 3.** First take the ordinary terms of PF §5 supplying $\sigma(P I-J_P)$. Indeed $\sigma/W\ge2^{z+1}P$ by (2) and we have the same prime axes. For clarity, for each nonempty subset $B'$ of the axes take character cores on those axes, and on the complement either all $J$ or the full scalar packet. On a tensor contrast with nonconstant axis set $T$, in units of $WP$ for $W$ terms, the first choice gives the product of complementary axis sizes at $T=B'$ only. The second gives one at all $T\supseteq B'$. Process the subsets from smallest to largest, taking quotient and remainder of the outstanding $\sigma/W$ on each $T=B'$ by that complementary product. Only earlier remainders affect this target and their sum is less than $2^z P$. All counts are thus nonnegative, in multiples of $W$, with total $O_z(\sigma)=o(A)$. Realize them by (5). All inner components in this sector are convolutions on the prime axes.

For capacity, $u_i\sim A$, $e_i\le0.09 A$, $e\le(0.14+o(1))A$, while the remaining scalar counts outside the special matching are $o(A)$, using $P(\log U)^c=o(A)$ for every fixed $c$. Thus the total cost in slots is at most
\[
                 (3+0.18+0.14+o(1)) A/R
                  < ((v-1)/2-\ell)/2 .
\]
The right side is the number available, a multiple of $W$ since $v\equiv1\bmod4W$ and $8W\mid\ell$. Fill every remaining position in sector 3. As in PF the supports on the $P$-plane are unions of the atoms given by equality or inequality on each prime coordinate, before symmetric/skew splitting. In the $R$ coordinates they are unions of product supports of §4 in sector 3, even in the special matching. In each group of $W$ slots fill each complementary product of supports with its sector 3 binary signing and the scalar packet of the inner atom. This applies to all unused slots and also on the unequal $R$ positions at the $\ell$ shifts of the low list, which give $\ell/2$ slots. In the latter case the ordinary filling is on the same cyclic supports with its own word list. There is no overlap with the low list at equal $R$ indices.

The filling contributes only a scalar to sector 3. The number of types is bounded in terms of $\beta,z$ except for the $W$ slots per packet, so only $O_{\beta,z}(Ww)$ shift terms are needed, as claimed in §3. At this point (6) holds up to a possible scalar discrepancy on sector 3. The diagonal in the original units is $4Ph$, since every entry in the square section is a sign. The target diagonal is $N-s_0-s_1-pQh=4Ph$, using the constant diagonal $p$ of $\widetilde\Pi$. The discrepancy therefore vanishes.

## 6. Realizing the tails and proving maximality

For $i=0,1$ use $V_i=I_h\otimes f_i\otimes\mathbf1_P$ and append the sign rectangles $V_i P_i$, where $P_i$ consists of any $h$ rows of a Hadamard matrix of order $s_i$. These exist by Paley for $s_0=\pi+1$ and by $g\mid s_1$ for the large-two-part input. The row counts are possible by (3).

For each unnormalized Walsh column $a$ in the range of $\Pi$ on $R_0$ define
\[
 V_a=I_{h/R_0}\otimes a\otimes f_2\otimes\mathbf1_l\otimes I_Q ,
 \qquad \lambda=Qh/R_0 .
\]
The tensor order is adjusted to put $a$ on its indicated coordinate. Append $V_a P_a$ with $P_a$ a Hadamard matrix of order $\lambda$, available since $g\mid\lambda$. Each row of $V_a$ has just one nonzero entry, a sign. These $d_\Pi$ rectangles have total width $\lambda d_\Pi=S$. Their combined Gram in sector 2 is $4\lambda R_0\,\widetilde\Pi\otimes J_l\otimes I_Q$ with the implicit identity factors, by summing the outer products $aa^\top$. The two earlier Grams give $4s_i J_P$ in sectors 0 and 1. Thus the appended columns supply precisely the subtractions in (6), in the original units. This yields $4Ph$ orthogonal rows.

Write $S_*$ for the square section. The images of all the $V_j$, with indices $0,1$ or $a$, are mutually orthogonal and preserved by $S_*$ and its transpose. For sectors 0 and 1 this follows from the constant row and column sums of every inner factor. For sector 2 it follows because every relevant binary factor is a Walsh convolution and the $l$ factors preserve constants. The low $D$ terms preserve all the spaces. By (6) the restriction of $S_*$ to the orthogonal complement is invertible. On each image write $S_*V_j=V_j M_j$. Since the columns in any one $V_j$ have equal norm, we have
\[
 M_j M_j^\top=c_j I,\qquad
             c_i=N-4Ps_i\ (i=0,1),\qquad c_a=N-4Ph .
\]
Each $M_j$ is even integral. Apart from the even deviations of $D$, the four-position Walsh action gives a factor four and every remaining action on the indicated spaces is integral, using the integer Walsh eigenvalues for the $a$ terms. As $c_j/4$ is odd, $M_j/2$ is orthogonal modulo two.

Suppose there is a perpendicular sign vector with initial part $x$. We have $x=\sum V_j b_j'$ and
\[
                       M_j b_j'=-P_j t_j
\]
for tail sign vectors $t_j$. The coefficients are dyadic, since one may project on Walsh positions at a single $l$ coordinate, using only divisors $4,R_0$. The right sides are even, so invertibility modulo two of $M_j/2$ implies integrality of the $b_j'$. Also each $P_j t_j/2$ has constant parity because rows of $P_j$ differ in an even number of positions. Orthogonality modulo two of $M_j/2$ shows each $b_j'$ has constant parity. Some $b_j'$ must be odd throughout, because $x$ is a sign vector.

Let $h_j$ be the number of columns of $V_j$, and $s_a=\lambda$. The norm equation for that odd vector gives
\[
                  s_j^2\ \ge\ \|P_j t_j\|^2
                        = c_j\|b_j'\|^2\ \ge\ c_j h_j .
\]
But $c_i\gg q_i h$ for $i=0,1$ by (3), and $s_i\sim h$. Also $c_a=s_0+s_1+S>\lambda=h_a$. This is impossible. The array is maximal.

The deficit $s_0+s_1+S$ is $O(Qh)=N^{(1+\beta)/(2+\beta)+o(1)}$. At $\beta=17/25$ the exponent is $42/67$. For general widths divisible by four use the final reduction in PF §6, either taking a full matrix or tensoring this array with a Sylvester matrix of order $n^{o(1)}$. This proves the result. No claim of completion is made for any specific open order.
