# A fixed power saving past two thirds for the row deficit


For $4\mid n$, let $R(n)$ be the maximum size of an orthogonal family in $\{\pm1\}^n$.

**Theorem.** For $\delta=10^{-8}$ one has
\[
             n-R(n)\ll n^{1-2/(6-\delta)}.
\]
The saving over $2/3$ is $\delta/(18-3\delta)$. The constants and order threshold here are asymptotic. This gives no particular full order such as 3452.

The inputs from [Young (Y)](https://hexagonmath.org/pdf/2612.00752v1) and [Kolpakov (Kp)](https://hexagonmath.org/pdf/2612.00445v2), and our choice of $k,g,K$, are described in the first section of [Two_thirds.md](Two_thirds.md). We continue to use $g=2^k$, $K=g^2$, $m=n/4$, with $g^A=o(\log n)$ for every fixed $A$. The new arithmetic choice is proved in [Coupled_primes.md](Coupled_primes.md). No priority claim is made.

## Input from the block construction

We may assume $\nu_2(m)<k/2$, since every $s\le n$ with $\nu_2(s)\ge k/2$ is already a Hadamard order by the word argument in the preceding note. Use the masks of Y §6.1, giving nonnegative $d,B_0,B_1=O(g^3)$ satisfying
\[
  d\equiv m\pmod{32K},\qquad g\mid B_1,\qquad d+B_0+B_1=(2+4\ell)K.
\]
For a bounded number of symmetric sign matrices $D,A_0,A_1,L_\nu$ of order $t$ and a symmetric permutation matrix $R$, assume all commute pairwise and $RA_j=(-1)^j A_j$ for $j=0,1$. Given nonnegative integers $l_\nu\le n$, there is a square sign matrix of order $th'$ and row Gram
\[
 I_{h'}\otimes\left(dD^2+B_0 A_0^2+B_1 A_1^2+4K\sum_\nu l_\nu L_\nu^2\right),\qquad
 h'=d+B_0+B_1+4K\sum_\nu l_\nu.                         \tag{1}
\]
We explain the extension of Y, Lemma 3. In the common eigenbasis of Y §6.2 take $\lambda_i$ to be the eigenvalue of $D$ and replace $t\delta_{ij}$ throughout §6.3 by the eigenvalue $\alpha_{ij}$ of $A_j$, so $t^2\delta_{ij}$ in squared quantities becomes $\alpha_{ij}^2$. In the notation of that proof the two linear combinations are now $T_i=\lambda_i A+\alpha_{i0}B$ and $Y_i=\lambda_i X+\alpha_{i0}X_0+\alpha_{i1}X_1$. A nonzero $\alpha_{ij}$ still forces $\chi(i)=j$, so $Y_i$ anticommutes with the required matrices on that side. The two scalar Gram values are $\lambda_i^2 r+\alpha_{i0}^2(g-r)$ and $\lambda_i^2 c+\alpha_{i0}^2c_0+\alpha_{i1}^2c_1$ by the disjoint mask identities. All cross terms vanish as in Y, by symmetry of $T_i W_k^\top$ and the same anticommutation. The central skew shift contributes $K\alpha_{i0}^2$. Placing $D,A_0,A_1$ on the original supports and using $R$ to set the signs on the two eigenspaces still gives sign entries. The word count in the preceding note suffices for all lists. This proves (1) without any rank-one requirement on $A_j$.

## The widths

Put $Q=n^{1/(6-\delta)}$, $X=n/Q^4$. Apply the coupled prime lemma with $h_*=d+B_0+B_1$ and $a=-4B_0-1$. It gives primes $Q\le q\le 2Q$, $q\equiv-1\bmod256K$ and $p\equiv a\bmod32K$, and an integer $h\equiv h_*\bmod 8K$. Write
\[
 P=q^2,\quad t=4P,\quad N=\frac{n}{t+2},\quad\Delta=\frac n{t^2}.
\]
Then $10^{-5} Q^{-\delta}\le N-h\le2\cdot10^{-5}Q^{-\delta}$ and
$10^{-6}Q^{-2}\le\log(p/N)\le10^{-5}Q^{-2}$. Thus
\[
  4\cdot10^{-5}X\le r=n-(t+2)h<3.3\cdot10^{-4}X,\quad
  0<p+1-N<3\cdot10^{-6}X,\quad r<\Delta/10,
\]
using $\Delta\ge X/256$ and sufficiently large $n$. Define
\[
           s_0=p+1,\qquad s_1=n-th-s_0.
\]
Both lie between $h$ and $N+\Delta/10$ and satisfy the bounds
\[
                  (1.9-o(1))n/t\le n-ts_j\le(2+o(1))n/t.
\]
Indeed $s_1=h+r-(s_0-h)$, and $N-h=o(\Delta)$. We have
$s_j\equiv-4B_j\bmod32K$, using $t\equiv4\bmod32K$, $h\equiv h_*\bmod8K$ and $n\equiv4d\bmod128K$. Hence $s_0$ is a Paley order since $p\equiv3\bmod4$, and $s_1$ is a Hadamard order since $g\mid s_1$.

## Two commuting Paley constructions

Use Walsh columns $f_i$ of order four, indexed by $i=0,1,2,3$ in binary, and put $F_i=f_i f_i^\top$, $v_i=f_i\otimes\mathbf1_P$, $Q_i=v_iv_i^\top$. Let $R$ flip the low bit of the Walsh coordinate and preserve the others. Write $J$ for the all-ones matrix of order $q$. With $\chi$ the quadratic character of $\mathbb F_q$ extended by zero at the origin, put
\[
 C_{xy}=\chi(x-y),\quad R_q:x\mapsto-x,\quad H=(I+C)R_q,\quad G=J-2I.
\]
The latter matrices $H,G$ are symmetric signs, $H\mathbf1=\mathbf1$, $H^2=(q+1)I-J$. Let $U$ be the symmetric Paley character matrix on $\mathbb F_{q^2}$, so $U^2=P I_P-J_P$, $U\mathbf1_P=0$. For a nonsquare $b$ use the coordinates $x+y\sqrt b$ on that field. Its quadratic character is $\chi(x^2-b y^2)$ by the norm identity, **even in each coordinate separately**. Consequently $U$ commutes with $R_q\otimes I$ and $I\otimes R_q$, as well as all convolution matrices on the plane. In particular all products used below from $H,G,J,I$ on the two axes commute with $U$ and each other.

Take
\[
          D=Q_3-2I_t,\qquad A_j=F_j\otimes H\otimes H,\quad j=0,1.
\]
Here $D$ has its large eigenvalue on direction 3, which receives no appended correction. The relations required for (1) hold. We target
\[
                  nI_t-s_0 Q_0-s_1 Q_1.                       \tag{2}
\]

## Counting in units of $128K$

Subtract $4d I_t$ and divide by $128K$. Write $M=(n-4d)/(128K)$, an integer. On Walsh sector $i$ the target is $M$ on the orthogonal complement of the plane constants (the contrasts) and $M-Ps_i/(32K)$ on the constants, with $s_2=s_3=0$. The remainder of $dD^2$ contributes $P\sigma_i$ on the constants, where $\sigma_i=0$ except for
\[
                 \sigma_3=d(P-1)/(8K)\in\mathbb Z .
\]
An ordinary unit of a full sign block $F_i\otimes L$ means multiplicity two in (1). It contributes $L^2$ on sector $i$ only. Thus the fixed term in sector $j=0,1$ counts as $b_j=B_j/(8K)$ units of $H\otimes H$.

**Sectors 0 and 1.** Add $l_j$ ordinary units of $H\otimes H$ and $z_j$ each of $H\otimes G,G\otimes H$. Choose integers $z_j>0,l_j\ge0$ with
\[
       L_j=b_j+l_j=\left(q-4-\frac4{q+1}\right)z_j .
\]
The congruence $4z_j\equiv-(q+1)b_j\bmod(q+1)$ is soluble since $256K\mid q+1$. We can take $q+1\le z_j\le2(q+1)$, giving $l_j=O(q^2)$. The difference in squared values between two nonconstant coordinates and just one nonconstant coordinate is
$L_j q(q+1)-z_j q(q^2-3q-8)=0$. The common contrast value $a_j$ and the constant value $c_j$ are
\[
 a_j=L_j(q+1)^2+8z_j(q+1),\qquad c_j=L_j+2z_j(q-2)^2 .
\]
Thus $a_j$ is an even integer $O(q^4)$, $c_j=O(q^3)$, and by the trace
\[
           \xi_j=(c_j-a_j)/P=P(L_j+2z_j)-a_j\equiv b_j\pmod1 .
\]

**Sectors 2 and 3.** Take $w_j$ ordinary units of $J_P$ and $u_j$ groups, each of $q$ ordinary units of $H\otimes H$ and one each of $H\otimes J,J\otimes H$. Both types of contrasts have the same value. Here
\[
 a_j=q(q+1)^2 u_j,\quad c_j=P^2w_j+(q+2q^2)u_j,\quad
 \xi_j=(c_j-a_j)/P=P w_j-q u_j.
\]

**The main pairs.** For every $i,k'$ take a pair of sign matrices
\[
                F_i\otimes U\ \pm\ F_{k'}\otimes I_P
\]
once each per table entry. The diagonal and off-diagonal plane supports partition all entries. The cross terms cancel and each pair gives $U^2$ on sector $i$ and $I_P$ on sector $k'$ in our units. With row and column sums $x_i,y_i$ in a nonnegative integer table of order four the resulting values are $P x_i+y_i$ on contrasts and $y_i$ on constants. Set
\[
          x_i=s_i/(32K)+\xi_i+\sigma_i,\qquad
          y_i=M-P x_i-a_i.                                    \tag{3}
\]
These are integers by the width congruences. They give (2) exactly if we realize the table.

## Solving the table

We have $M/P\asymp Q^{4-\delta}/K\gg q^3$ with ratio tending to infinity, and $P\sigma_3=o(M)$. In sectors 0 and 1, $x_j\sim M/P$ and
\[
 y_j=\frac{n-4d-ts_j}{128K}-c_j,\qquad
          (0.475-o(1))M/P\le y_j\le(0.5+o(1))M/P .
\]
The remaining equality $\sum x_i=\sum y_i$ is equivalent to
\[
  (P+1)w+2u=C_*=
       \frac{4M-(P+1)(x_0+x_1+\sigma_3)-a_0-a_1}{P},           \tag{4}
\]
where $w=w_2+w_3$ and $u=u_2+u_3$. Indeed $(P+1)(-q)+q(q+1)^2=2P$.
The numerator is divisible by $P$. Multiply it by $32K$ and use
$32K(x_j+a_j)\equiv s_j\bmod P$ for $j=0,1$, $32K\sigma_3=4d(P-1)$ and $n-s_0-s_1=th$. The numerator is even, as $a_0,a_1$ are even, so $C_*$ is an even integer. Since $a_j=o(M)$ for $j=0,1$, $C_*\sim2M/P$.

Take $w=\lfloor C_* /(P+1)\rfloor-4$, $u=(C_*-(P+1)w)/2$. Then $w\sim2M/P^2$ and $2(P+1)\le u<5(P+1)/2$. In sectors 2 and 3,
\[
 y_j=M-P\sigma_j-P^2 w_j-q(2q+1)u_j .
\]
Their total $Y$ is already fixed. By (4) it is $x_0+x_1+Pw-qu+\sigma_3-y_0-y_1$, between $(3-o(1))M/P$ and $(4+o(1))M/P$. Set
\[
 w_2=\left\lfloor\frac{M-Y/2}{P^2}\right\rfloor,\qquad
 u_2=\left\lfloor\frac{M-Y/2-P^2w_2}{q(2q+1)}\right\rfloor .
\]
Then $w_2\sim M/P^2$, $0\le u_2<P/2$. The remainders $w_3,u_3$ are positive with $w_3\sim M/P^2$. Both $y_2,y_3=Y/2+O(P)$ are positive, and $x_2,x_3\sim M/P$ since $qu=O(q^3)$. This completes the nonnegative integer margins. Pairing the two lists of labels with the prescribed counts yields the table. All multiplicities in (1) are $o(n)$, with only a bounded number of distinct blocks.

## Appending the missing terms

The diagonal of (2) gives $th'=n-s_0-s_1=th$. Append to the square sign array the two rectangles $T_j\otimes v_j$, where $T_j$ consists of the first $h$ rows of a Hadamard matrix of order $s_j$. The new row Gram is $nI_{th}$ and the width is $n$. The lost row count is $s_0+s_1=O(n/Q^2)$, as asserted.

