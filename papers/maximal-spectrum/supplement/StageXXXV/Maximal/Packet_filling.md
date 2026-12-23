# Scalar packet filling in the auxiliary plane


**Theorem.** Let $R(n)$ denote the largest number of pairwise orthogonal sign rows of length $n$. For all positive multiples of four,
\[
                    n-R(n)\ll_\epsilon n^{38/59+\epsilon}
                                \qquad(\epsilon>0).                 \tag{1}
\]
The initial family constructed here is itself maximal. This does not prescribe every smaller maximal size or give a full matrix at a specified open order.

The arithmetic is in [Packet widths](Packet_widths.md). The matrix inputs are the Young construction, the Kolpakov packets, and the existence of large-two-part skew and symmetric Hadamard orders as used in [Two Thirds](../../StageXXXIV/Maximum/Two_thirds.md), [Power Saving](../../StageXXXIV/Maximum/Power_saving.md), [Two Cores](../../StageXXXIV/Maximum/Two_cores.md) and [the skew component rule](../../StageXXXIV/General/Unequal_Cores.tex). All other block identities are given below.

The key point is to use complementary words **inside** a block on overlapping coordinate sets. They cost only a scalar multiple of the identity in its Gram. This gives one Walsh sector that can fill arbitrary remaining product supports. A different sector carries a single enlarged tail, so that on the two one-dimensional tail lines even a symmetric core of squared contrast $r+1$ has sufficient room. The long coordinate can now be an almost prime in a linear progression, without the lower bound $N\gg p^3q$ from [Long Coordinate](../../StageXXXIV/Maximum/Long_coordinate.md).

## 1. Units and parameters

Fix $0<\theta<4/21$ sufficiently close to $4/21$, write $N=U^{3-\theta}$, and first take $N\equiv4\bmod8$. We work for sufficiently large $N$. All constants below can depend on $\theta$. Let $z$ be a fixed upper bound from Packet widths for the number of prime factors of $l$, increased by two to allow for $q,t$ as well.

For each length $1\le b\le N$, Kolpakov's packet as in Two Thirds gives $w$ sign words of length $b$ whose aperiodic autocorrelations sum to $w b$ at zero and zero elsewhere, where $w$ is a common power of two $\le 2^{C_0 3^{\log^* N}}$ after duplication. Set
\[
                  W=w^z,\qquad k=\lceil 2^{C_1 3^{\log^* N}}\rceil,
           \qquad g=2^k,\qquad K=g^2 .
\]
Choose $C_1$ large enough that $Ww=o(k)$ and that the large-two-part existence results of Two Cores and Two Thirds apply at exponent $k/2$. Any fixed powers of $K,W$ are smaller than each fixed iterated logarithm for large $N$.

Use the Young masks as in Power Saving, with the following increased precision. The small counts $d_*,B_0,B_1$ can be chosen with
\[
 \begin{split}
 &N\equiv4d_*\pmod{128KW},\qquad g\mid B_1,\qquad
 d_*+B_0+B_1=(2+4\ell)K,\\
 &d_*\ge2^{z+5}KW,\qquad
                  d_*,B_0,B_1\le (\log N)^{o(1)}.                 \tag{2}
 \end{split}
\]
Indeed in [Young, §6.1](https://hexagonmath.org/pdf/2612.00752v1) write $N/4=ga+r_0$, $r_0$ odd, and retain the same digit masks $c,c_0,c_1$. Solve $r_0\ell\equiv(a-c)/4\bmod 8gW$, using a representative between $2^{z+5}gW$ and $(2^{z+5}+8)gW$. This gives (2) by his (13). The longer $\ell$ list is still shorter than $N$ and uses $O(w)$ words. In particular $B_0$ is odd.

Use Packet widths with $h_*=d_*+B_0+B_1$ to get $q,t,Q=qt,l,P=Ql,h,\pi$. Set $r=tl$, so $P=rq$. In modulus $256KW$,
\[
                      q,l,r\equiv-1,\qquad P,t\equiv1.
\]
We use the four Walsh columns $f_i$ of length four, $0\le i\le3$, and $F_i=f_i f_i^\top$ with indexing as in Power Saving. A block has order $4P$. Use
\[
  D=F_3\otimes J_P-2I,\qquad
  A_i=F_i\otimes H_r\otimes J_q\quad(i=0,1),                        \tag{3}
\]
where $H_r$ is a symmetric sign core with $H_r^2=(r+1)I-J$, $H_r\mathbf1=\mathbf1$ by Two Cores. Use the low-bit Walsh flip as Young's permutation. The other core needed below is a skew core $C_l$ with diagonal zero, signs elsewhere, $C_l C_l^\top=lI-J$, $C_l\mathbf1=0$. Its existence also follows from Two Cores.

In the normalized Gram subtract $4d_* I$ and divide by $128K$, setting
\[
 M=\frac{N-4d_*}{128K},\qquad A=\frac M P,\qquad
 \sigma=\frac{d_*(P-1)}{8K},\qquad Z=\frac{h-d_*-B_0-B_1}{8K}.
\]
Here $M,\sigma,Z$ are multiples of $W$, $A\sim h/(32K)$, $Z\sim4A$, and $P(\log N)^C=o(A)$ for every fixed $C$. The residual $D$ term is $\sigma J_P$ in sector 3. The other two low terms count as $B_i/(8K)$ units of $H_r\otimes J_q$ in sector $i$.

We have $Z$ ordinary slots. A slot is a list of length two in Young's $4K$ scale. In each slot partition the $P$-square into supports with sign entries there, each bearing a Walsh label $i$ by tensoring with $F_i$. A component $L$ contributes $LL^\top$ in its sector in our units, provided the signed components are symmetric or skew and the tensor components commute with one another and the low masks. This is exactly the skew component rule in Unequal Cores. Identical slots are collected into one list of twice their count. The number of distinct slot types and components is $O_z(W)$ here. Each list takes $O(w)$ words, so the $o(k)$ label requirement is met, including auxiliary shifts. Supports use full Walsh subblocks as required by that rule. These conventions produce a square sign array of side $4Ph$ with row Gram equal to the specified inner Gram repeated $h$ times.

## 2. Tail widths and target Gram

Put $s_0=\pi+1$, and take $s_1$ satisfying
\[
  s_1\equiv4qB_1\pmod{32KqW},\qquad
    -0.04\le\frac Uq\log\left(\frac{s_1}{N/(4P+4q)}\right)\le-0.02 .
\]
The interval is wider than the modulus since $N/U^2=U^{1-\theta}$. Both widths satisfy $s_i\equiv4qB_i\bmod32KqW$. Write
\[
  S=N-4Ph-s_0-s_1,\qquad
  \tau_i=\frac{s_i}{32K}\quad(i=0,1),\qquad
  \tau_2=\frac{S}{32K}.
\]
Then $32KW\mid S$ by (2) and the residue of $h$. All three widths are Hadamard orders. Indeed $\pi\equiv3\bmod4$ gives the first by Paley, and $g$ divides the others.

Here are the size checks. We have $h\sim N/(4P)$, $Q/q=t\to\infty$, and (1) of Packet widths gives
\[
        0.60\le \frac{N-(4P+Q+2)h}{Qh/P}\le0.64
\]
because the quotient is between $16\cdot0.038(P/U)^3+o(1)$ and $16\cdot0.039(P/U)^3+o(1)$. The two narrow intervals imply
\[
 \begin{split}
   &s_i-h=(1/4+o(1))Qh/P,\qquad
            0.09\,Qh/P\le S-Qh\le0.15\,Qh/P,\\
   &b_i:=M-(P+q)\tau_i\in[0.01qA,0.09qA]\quad(i=0,1),\\
   &b_2:=M-l\tau_2\sim QA/4.                                      \tag{4}
 \end{split}
\]
For the middle line, $(P+q)(N/(4P+4q)-s_i)/(32K)$, divided by $qA$, lies between $0.02P/U+o(1)$ and $0.04P/U+o(1)$. The $+1$ in $s_0$ and subtraction of $d_* /(32K)$ do not affect these bounds. The last line follows from $N-4lS=(Q+2)h-4l(S-Qh)+o(h)$. All $b_i$ are multiples of $W$ since $256KW\mid r+1$ and $W\mid\tau_2$.

Our target normalized Gram values, including the residual low terms, are
\[
 \begin{array}{c|l}
    0,1&M I_P-\tau_i J_P\\
    2&M I_P-\tau_2 (J_l\otimes I_Q)\\
    3&M I_P .
 \end{array}                                                       \tag{5}
\]
The coordinates of the plane are in order $l,t,q$. In particular both ways of grouping it, $r\times q$ and $l\times Q$, refer to the same positions.

## 3. Scalar packets

On a cyclic factor of prime size $v$, use a circulant with generating sign word of length $v$ or a word of length $v-1$ on the nonzero positions and zero at the origin. A singleton at zero is also allowed. Taking all $w$ words in a packet, their row Grams sum to $w$ times the support size times $I$. Indeed periodic autocorrelation is the sum of the aperiodic correlations over all lifts of a displacement. This applies to the word supported off the origin by padding. Tensoring and repeating gives packets of exactly $W$ terms on any product of the three sorts of support, using the prime factors of $l,t,q$ as distinct axes, with multiplicities. Every matrix is a convolution on the product group. A full packet on a set of coordinates of size $v$ will be denoted by $\mathcal P_v$. Thus using $\mathcal P_v$ with count $n$, a multiple of $W$, means $n/W$ copies of that packet, contributing $nvI$.

All these supports are invariant under inversion. Split any convolution $B$ on such a support into $(B+B^\top)/2,(B-B^\top)/2$. These are complementary signed supports within it, commute with all the convolutions, and the sum of their Grams equals $BB^\top$ by normality. The same splitting applies with a separate fixed symmetric or skew tensor factor. Thus the notation also describes allowed symmetric and skew components.

## 4. The three tail sectors

For $i=0,1$ use $H_r\otimes J_q$ with total count $\tau_i/q$ including its low fraction. The ordinary count is a positive multiple of $W$ by the chosen congruences. On writing $C_q$ for the Paley skew character convolution of prime order $q$, the remaining target is exactly
\[
          (r+1)\tau_i I_r\otimes(qI-J_q)+b_i I_P .
\]
Take $\mathcal P_r\otimes C_q$ with count $u_i$ and $I_r\otimes C_q$ with count $z_i$, where
\[
          r u_i+z_i=(r+1)\tau_i,\qquad 0\le z_i<r W
\]
by choosing $u_i$ the largest possible multiple of $W$. Both counts are multiples of $W$. Finally use $I_r\otimes\mathcal P_q$ and $I_P$ with counts $e_i,l_i$ given by
\[
                       qe_i+l_i=b_i,\qquad 0\le l_i<q W
\]
in the same way. All matrices in this sector commute. On the $q$ coordinate the convolution $C_q$ annihilates $J_q$ on both sides, so $\mathcal P_r$ does not have to commute with $H_r$. All components have constant row and column sums equal to each other.

In sector 2 take $C_l\otimes\mathcal P_Q$ and $C_l\otimes I_Q$ with counts $u_2,z_2$ satisfying
\[
                  Q u_2+z_2=\tau_2,\qquad 0\le z_2<Q W .
\]
These supply $\tau_2(lI-J_l)\otimes I_Q$. Supply $b_2 I_P$ by $I_l\otimes\mathcal P_Q$ and $I_P$ with counts $e_2,l_2$ satisfying
\[
                         Qe_2+l_2=b_2,\qquad 0\le l_2<Q W .
\]
Again use multiples of $W$. Here no convolution condition on $C_l$ is needed. All components and their transposes preserve the subspace of vectors constant on each $l$ fibre.

The slot cost of these sectors, using separate slots even for disjoint supports, is at most
\[
                   (3+0.18+1/4+o(1))A .                           \tag{6}
\]
Indeed each $u_i\sim A$, the first two $e_i$ are at most $0.09A$ and $e_2\sim A/4$. All other ordinary counts are $o(A)$, including the $H_r\otimes J_q$ counts since $q\to\infty$.

## 5. The fourth sector

The residual $D$ term in this sector needs to lose $\sigma J_P$. We supply $\sigma(P I-J_P)$ at an ordinary cost $o(A)$ and then fill every remaining position with scalar packets. The following elementary construction works for arbitrary factorizations of bounded length.

Write $P=\prod_{j\in I}v_j$ in the prime axes above. On each axis let $C_{v_j}$ be the quadratic character convolution, symmetric or skew, with zero diagonal and
\[
                      C_{v_j}C_{v_j}^\top=v_j I-J_{v_j}.
\]
Classify tensor frequencies by the subset $T\subseteq I$ on which they are nonconstant. For each nonempty $B\subseteq I$ put $C$ factors on $B$. On the complement use either all $J$ factors or the full packet. In both cases the support is exactly the set of axes unequal on $B$, with no restriction elsewhere. Write $v(B)=\prod_{j\in B}v_j$.

In units of $W$ slots and $WP$ Gram value, the first choice supplies $P/v(B)$ on $T=B$ alone, and the second supplies one on every $T\supseteq B$. This follows directly by multiplying the squared eigenvalues, with the packet average as in §3. The desired common value on nonempty $T$ is $s=\sigma/W$. We have $s\ge2^{z+1}P$ by (2) for large $N$.

Process $B$ in order of increasing cardinality. At $T=B$ subtract the contributions already supplied from $s$, divide the remaining integer by $P/v(B)$ and take the quotient as the first count and remainder as the second, both in units of $W$ slots. Only earlier remainders can have reached this $T$, and their sum is less than $2^z P$. Thus both counts are nonnegative, and later choices do not change a completed value. The all-constant frequency is untouched. Total cost is $O_z(\sigma)=o(A)$ because $\sigma\le P(\log N)^{o(1)}$. All components here commute by convolution.

By (6) and $Z\sim4A$, the specified ordinary slots fit. Every count was a multiple of $W$. Group the slots in packets of $W$ having the same prescribed support. On its complement partition the positions into the atoms given by equality or inequality on each prime axis. Fill each atom with its scalar packet in sector 3, in parallel over the $W$ slots. This also works for completely unused slots. The prescribed supports are unions of atoms, including the supports selected by $C_l$ or by $I_r$. We use each support before the symmetric/skew split in §3. The filling adds only a scalar in sector 3. All signs are now specified, and components in different Walsh sectors have zero products. The low blocks commute with all components, since in sector 3 convolutions commute with $J_P$.

We have (5) except possibly a scalar in sector 3. This last scalar is forced by the diagonal. In the actual unnormalized Gram every diagonal entry is $4Ph$ by the square sign construction, and the target diagonal equals $N-s_0-s_1-S=4Ph$. A scalar discrepancy in sector 3 contributes one quarter of it on every diagonal, and must vanish.

## 6. Appending the columns and proving maximality

Write $V_i=f_i\otimes\mathbf1_P$ for $i=0,1$ and $V_2=f_2\otimes\mathbf1_l\otimes I_Q$, a matrix of $Q$ columns. Take $P_0,P_1$ to be any $h$ rows of the Hadamard matrices of orders $s_0,s_1$, and $P_2$ any $Qh$ rows at order $S$. These choices are possible by (4). Append to the square array the three sign matrices
\[
                         (I_h\otimes V_i)P_i,\quad i=0,1,2 .
\]
For $i=2$ each row of $V_2$ has just one nonzero entry. The added Grams give exactly the subtractions of (5) in actual units, so there are $4Ph$ orthogonal rows of width $N$.

For completeness we verify maximality, using the parity argument of [Power Interval](../../StageXXXIV/General/Power_Interval.tex) with the third tail space. Write $s_2=S$, $h_0=h_1=h$, $h_2=Qh$, and
\[
           c_0=N-4Ps_0,\qquad c_1=N-4Ps_1,\qquad c_2=N-4lS .
\]
Each $c_i/4$ is odd, and
\[
                             c_i h_i>s_i^2.                        \tag{7}
\]
For $i=0,1$ this follows from $c_i\gg qh$ and $s_i\sim h$. For $i=2$, (4) gives $c_2\ge(Q+1.4)h$ and $S^2/(Qh)=Qh+o(h)$ since $Q^2/P=o(1)$.

The three coefficient spaces $\operatorname{im}(I_h\otimes V_i)$ are mutually orthogonal, with equal column norms within each space. They are preserved by every block of the square array and its transpose, as seen in §§3–5, and the square array is invertible on their orthogonal complement. On each space let $M_i$ be the induced matrix in the indicated columns. Then $M_iM_i^\top=c_i I_{h_i}$. Moreover $M_i$ is even integral. The $-2I$ term of $D$ is even, and every other action in these spaces is either zero or four times a matrix with integer entries by the Walsh factors, including the action of any row flip used in Young's rule.

A sign vector in the kernel would have its first part equal to $\sum_i(I_h\otimes V_i)b_i'$ for real vectors $b_i'$ and would satisfy
\[
                         M_i b_i'=-P_i t_i
\]
with sign vectors $t_i$ of lengths $s_i$. At a fixed outer position and a fixed position in the plane, the four Walsh entries of this first part are signs with zero coefficient on $f_3$. They must equal one of $\pm f_0,\pm f_1,\pm f_2$, since multiplying by $f_3$ gives the six balanced sign quadruples. Thus the three coefficients there are $0,0,\pm1$ in some order. In particular every $b_i'$ is integral with entries in $\{0,\pm1\}$.

Over $\mathbb F_2$ the matrix $M_i/2$ is orthogonal, and its transpose fixes the all-ones vector. The entries of $P_i t_i/2$ have constant parity since different Hadamard rows differ in an even number of positions. Hence each $b_i'$ has constant parity. At least one is entirely signs. This contradicts (7), as $\|M_i b_i'\|^2=c_i h_i$ for that vector whereas $\|P_i t_i\|^2\le s_i^2$.

Finally the deficit is $s_0+s_1+S\ll QN/U=N^{1-1/(3-\theta)+o(1)}$. Letting $\theta$ approach $4/21$ gives $1-21/59=38/59$ in (1). For general $4\mid n$, if $\nu_2(n/4)$ is at least $k/2$ with $k$ taken at scale $n$ then $n$ is already a Hadamard order. Otherwise $n=bN$ with $b=n^{o(1)}$ a power of two and $N\equiv4\bmod8$. Tensor the array for $N$ with the Sylvester matrix of order $b$. Orthogonality and maximality are preserved since the kernel is a direct sum of $b$ copies of the old kernel. This changes the exponent only by $o(1)$ and proves (1).
