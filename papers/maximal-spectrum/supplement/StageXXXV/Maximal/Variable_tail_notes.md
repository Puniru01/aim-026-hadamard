# Variable rank in the Young block method

Exploratory notes. The lemmas below do not yet fit into a complete all-width construction. All powers of two used for the small modulus may be enlarged by fixed factors.

Use $N$ for the total width, $d$ for the large outer parameter called $h$ in Stage XXXIV, and $d_*,B_0,B_1$ for the small fixed counts. The block side is $4RP$, with four Walsh labels on the factor four and $P=pq$ a plane as in [Cubic masks](../../StageXXXIV/Maximum/Cubic_masks.md). Take $R$ a power of four at first. The low block $D=F_3\otimes J_R\otimes J_P-2I$ contributes beyond $4d_*I$ the term
\[
                 4d_*(PR-1)F_3\otimes J_R\otimes J_P.
\]
The two other low blocks $F_i\otimes B\otimes J_P$, $i=0,1$, can use any Walsh convolution Hadamard $B$ of order $R$. Their squared terms vanish modulo the small modulus if $R$ is sufficiently divisible, though their actual norm must be accounted for.

A desired square sign array of side $4RPd$ would have row Gram
\[
 I_d\otimes\Big(NI-\sum_{i,A} S_{i,A} F_i\otimes C_A\otimes J_P\Big).
\]
Here $C_A$ is a Walsh projection on $A$, normalized to diagonal one. With $|A|=r_A$, it has eigenvalue $R/r_A$. The $A$ in the same sector are disjoint. A single frequency is filled by a $d$ by $S$ partial Hadamard array times its sign vector. For a whole affine subspace $A$, the corresponding $C_A$ is signed-permutation equivalent to $I_{r_A}\otimes J_{R/r_A}$. Hence a single $dr_A$ by $S$ partial Hadamard array realizes the correction. The width equation and positivity constraints are
\[
 N=4RPd+\sum S_{i,A},\qquad d\le S_{i,A}/r_A\le N/(4RP).
\]
Writing $j=\sum r_A\asymp R$ gives $T=4RP+j$, $0\le N-Td\ll Rd/P$. Thus the rank $j$ can move the product by order $R$ while the required final deficit stays of order $Rd\asymp N/P$. The [complementary Walsh masks](Walsh_ranks.md) implement any prescribed even rank in the middle half on the main blocks at eigenvalue cost $R$. Individual full sign projectors instead cost $R^2$. This distinction matters for integrality of the nonnegative Gram counts.

## Congruences by affine subspaces

Put $m_0=32K$ a power of two. Choose $r=2^s\ge m_0$. The following identity permits many wide low-residue corrections while avoiding the exceptional zero frequency. Split the frequency space as $U\oplus Z$, where $U$ has dimension $2s$. Regard it as a plane over $\mathbb F_r$. There are $r+1$ lines $L_i$ partitioning its nonzero points. In $Z$ choose $r+1$ subspaces $T_i$ of size $m_0$ with pairwise zero intersection. For example when $\dim Z=s+\log_2m_0$ take graphs of multiplication by each element of $\mathbb F_r$ restricted to a fixed $\log_2m_0$ dimensional subspace, and add a vertical copy of the same subspace. Extra dimensions cause no change.

Use the pairwise disjoint frequency sets $A_{i,t}=L_i\times\{t\}$, for every $0\ne t\in T_i$. They have size $r$ and avoid zero. An entry of $C_{A_{i,t}}$ at difference $(x,y)$ equals $1_{L_i^\perp}(x)(-1)^{t\cdot y}$. Summing the signs over $0\ne t\in T_i$ gives $-1$ modulo $m_0$. The $L_i^\perp$ partition nonzero points and cover zero $r+1$ times, proving
\[
                       \sum_{i,t} C_{A_{i,t}}\equiv-J_R\pmod{m_0}.
\]
Consequently common widths $S\equiv-4d_*\bmod 32K$ in sector 3 cancel its low congruence when $m_0\mid R$. The number of selected frequencies is $r(r+1)(m_0-1)$. With these tags the ambient dimension requires $R\ge r^3m_0$, not just $r^2m_0$.

## An alternative low mask

Let $L=ab$ where $a,b\equiv-1\bmod 4m_0$ have skew cores. Their associated regular tournament matrices $C_n=(J-I+C_n^{\rm skew})/2$ satisfy $C_n C_n^\top\equiv-J$ and $C_n J\equiv-J$ modulo $m_0$. Take $C=C_a\otimes J_b+I_a\otimes C_b$ and $X=J_L-I_L$. Expansion gives $CC^\top\equiv C^\top C\equiv0$, $XC=CX\equiv-C$, $X^2\equiv-X$. For $R=2L$ use
\[
 W_0=\begin{pmatrix}-X&C\\C^\top&0\end{pmatrix},\quad
 W_2=\begin{pmatrix}0&C^\top\\C&-X\end{pmatrix},\quad
 W_1=\begin{pmatrix}I&0\\0&0\end{pmatrix},\quad
 W_3=\begin{pmatrix}0&I\\I&I\end{pmatrix}.
\]
These symmetric signed supports partition the square. They satisfy $W_i^2-W_i\equiv1_{i=3} I_R$. For $P\equiv1\bmod m_0$ this makes $D=\sum_i F_i\otimes W_i\otimes J_P-2I$ a sign matrix with
\[
 D^2\equiv4I+4F_3\otimes I_R\otimes J_P\pmod{4m_0}.
\]
The sector 3 correction can now have a single arbitrary Hadamard order near $Rd$ with specified low residue. However $R\equiv2\bmod4$ and the other low operators must commute with the $W_i$. This prevents simply inserting a full Walsh basis.

## Remaining obstacles

The previous all-width bound uses a plane as large as $N^{13/37}$. For a variable-rank gain one needs a larger plane. The strongest difficulties so far are the following.

* For $R$ large the cubic-mask table has effective budget $d/K$ per frequency even with the rank masks. In the unbalanced case $p\gg q$ the $p^2$ steps in the counts $l,e$ in its equation (4) are too large. Common corrections with the $I_R$ support can act in increments $1/R$ on every frequency, but differences between active and inactive frequencies still have to be solved.
* A single low-residue tail width requires a Hadamard order of exact two-part four in a window of length $d/P$. This is short on a thin set of admissible $d$. Aggregating over an affine subspace increases the window to order $dr_A/P$.
* The rank masks solve the cost of binary frequency selection. Matching all the nonnegative counts, keeping ordinary signs in all complementary supports, and satisfying the low congruences simultaneously remain open here.
