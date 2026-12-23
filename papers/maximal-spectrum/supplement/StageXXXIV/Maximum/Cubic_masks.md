# Dense products of core orders using three multiplicative cosets


Here the two cores can differ by $Q/\log Q$ instead of $O(\sqrt Q)$. The set of distinct products in a dyadic range then has size $Q^{2-o(1)}$. We retain maximality of the initial array for $N\equiv4\bmod8$. This note does not invoke the prescribed-size conclusion of [Split Cores (SC)](Split_cores.md).

**Algebraic theorem.** Use the hypotheses, notation and first table of SC, changing the conditions in its (1) to
\[
 \begin{gathered}
 Q\le p<q\le 2Q,\quad q-p\le Q/\log Q,\quad
      q\text{ prime},\quad q\equiv1\bmod3,\\
 p\equiv q\equiv-1\bmod256K,\qquad
               \gcd(p-1,q+1)=2,\qquad
 Q^{4+\eta}\le N\le Q^7,                                      \tag{1}
 \end{gathered}
\]
where $0<\eta<1$ is fixed. Under (2) of SC, a partial Hadamard matrix of width $N$ with $th$ rows exists. Use either the PI masks for $N\equiv4\bmod8$ or the original masks of [Power Saving](Power_saving.md) when $\nu_2(N/4)<k/2$. In the former case this array is maximal.

## Zero-sum components in the second coordinate

For the second core use $H=(I+C_q)R_q$ with $C_q$ the skew Paley character matrix and $R_q:x\mapsto -x$. With $q\equiv7\bmod12$, write $D_i$ for the symmetric circulant indicator matrices on the three multiplicative cosets of cubes in $\mathbb F_q^\times$ (indices modulo three). Indeed $-1$ is a cube. They commute with $H$ because they are even convolution operators. Put
\[
 b=(q-1)/3,\quad m=b+1,\quad T_i=D_{i+1}-D_{i+2}.
\]
The identities are
\[
 \begin{split}
 \sum_i D_i&=J-I,\qquad \sum_iD_i^2=(q-b)I+(b-1)J,\\
 \sum_i T_i^2&=2(qI-J),\qquad
             \sum_i(D_i+I)^2=2m I+m J .
 \end{split}                                                   \tag{2}
\]
For the second identity the sum is invariant under scaling differences by all nonzero field elements. Its diagonal is $q-1$ and common row sum is $3b^2$. The others follow by expansion.

For each cubic coset use the two disjoint supports of
\[
       J_p\otimes T_i,\qquad (I_p+C)\otimes (D_i+I_q),
\]
where $C$ is the skew core of the first coordinate. The second is split into symmetric and skew components with the same label. All components commute with the previous ones. The two supports cover the whole plane, and each is filled with signs there. Use both in triples, giving the first support one fixed Walsh label and the second another independently chosen label. The units are as in SC. Below the index $i=0,1,2,3$ denotes a Walsh sector again.

Let $a_i,c_i$ count the two kinds of triples in sector $i$, with
$\sum a_i=\sum c_i=T$. The respective four columns of the Gram table (constant and the three contrasts in order) are
\[
      (0,0,2p^2q,0),\qquad
      (3m^2,3(p+1)m^2,2m,2(p+1)m).
\]
These follow from (2). In particular the first triple has no cost on constants even though it provides a large contribution on the second contrast. It replaces the main part of the $y_i$ contribution in each tail.

## Modified equations

Keep the table of SC and its definitions of $A_i,Y_i,L_i,E_i$, writing $s_i'$ for the single-region count and $G$ for $g_i$ in local equations. We require only **total** matching
\[
               \sum_i(r_i-s_i'-z_i)=\sum_i L_i=\sum_i E_i=0 .    \tag{3}
\]
The matching algorithm there works with all sectors pooled, and the two triple counts can be matched separately.

Here is the full replacement for (5) of SC, suppressing the sector index. In this display $a,c$ are the new counts.
\[
 \begin{aligned}
 v&=qA-2r+2z+pY-Pj-\tau+2pa+mc,\\
 s'&=-Bv-r+pz+B(pY-2y)+2pqa-2mc,\\
 l&=p\tau-p^2Y+pPj+(q-2p)z+B y+(q-2)f+(q-4)G-2p^2a+mc,\\
 e&=M-pB(\tau+Pj)-[(p-q)^2+q-2p]z-B(q+2-2p)y\\
   &\hspace{23mm}-(q^2-q-1)f-(q^2-3q)G+2p^2a-(q+3)mc .         \tag{4}
 \end{aligned}
\]
These are obtained by the same four differences and values as in SC. In particular the special case $r=s'+z$ has
\[
       2q r=B(q A-\tau-Pj+2y)-(p-2q-1)z+2pa+(q+3)mc .           \tag{5}
\]
Writing $H_i=v_i+A_i+Y_i+j_i$ as before, the trace in this special case gives
\[
       M-\tau_i=P H_i-q L_i+E_i+p[2(q-1)a_i+(q+2)c_i].          \tag{6}
\]
Indeed the two triples have $2(q-1)$ and $q+2$ positions per row respectively before including the first coordinate. Even if the special case does not hold sector by sector, the sum of (6) holds when $\sum r_i=\sum(s_i'+z_i)$, by the very same count.

For totals, write $H_*=(4M-\tau)/P$ with $\tau=\sum_i\tau_i$. Total matching is equivalent, under (4), to
\[
 \begin{aligned}
 2r&=B A+2z+(p+1)Y-(P-1)j-\tau-H_*+(2p+m+3)T,\\
 2B y&=(p-1)z+q(p+1)(Y+j)+\tau-qH_*+2(p+1)(q-1)T,\\
 (q-1)f+(q-3)G
   &=H_*-p\tau+(p^2-1)Y-(pP+1)j-(B-2p)z-B y\\
   &\hspace{37mm}+(2p^2-m-3)T .                                \tag{7}
 \end{aligned}
\]
In fact the first equation is $\sum H_i=H_*-3T$, the second then enforces (5) on totals, and the third enforces $\sum L_i=0$. Use (6) for the remaining match.

## Positive real counts

Use $R_0=M/P$, $D_*=R_0/q$, $S_*=R_0/P$ as in SC.

In each tail $i=0,1$ set
\[
 \begin{gathered}
 j_i=c_i=0,\qquad r_i=D_*/2,\qquad z_i=y_i=f_i=g_i=S_*/50,\\
             s_i'=r_i-z_i,\quad e_i=R_0/10,\quad w_i=S_*/20.
 \end{gathered}
\]
The last line of (4) fixes $a_i\sim D_*/2$, since $M-pB\tau_i\sim-pR_0$ and the other prescribed terms cost $O(R_0)$. Equation (5) gives $A_i\sim D_*$ and $u_i\sim D_*/2$. Put $Y_i=y_i+w_i$, giving $v_i\sim R_0$. In the constant column of the table the costs of $y_i,z_i$ are $o(R_0)$ since $p/q\to1$. The remaining terms give $0.27R_0\le l_i\le0.32R_0$. Thus $0.67 R_0\le L_i\le0.74R_0$ and $E_i\sim R_0/10$.

For $i=2,3$ set
\[
 \begin{gathered}
 a_i=0,\quad c_i=(a_0+a_1)/2,\quad j_i=\lfloor S_*/2\rfloor,\quad
 r_i=D_*/4,\quad s_i'=z_i=D_*/8,\quad y_i=D_*/2,\quad g_i=0,\\
            L_i=-(L_0+L_1)/2,\qquad E_i=-(E_0+E_1)/2 .
 \end{gathered}
\]
Now (5) gives $A_i\sim D_*/3$. Indeed $Pj_i\sim R_0/2$ and the term $(q+3)mc_i/B\sim R_0/6$ is subtracted when solving for $qA_i$. Hence $u_i\sim D_*/12$. Equation (6) gives $H_i\sim R_0$, since the added term is $O(P D_*)=o(M)$. In
\[
 H_i=B A_i+2(z_i-r_i)+(p+1)Y_i-(P-1)j_i-\tau_i+mc_i
\]
the three terms $B A_i,-(P-1)j_i,mc_i$ sum to $o(R_0)$. Thus $Y_i\sim D_*$, $w_i\sim D_*/2$ and $v_i\sim R_0$. As in SC impose $e_i=f_i+z_i+E_i$ in the last line of (4). The $c_i$ term costs $O(q R_0)=o(M)$, so $f_i\sim R_0/2$ and $e_i\sim0.4R_0$. Equation (6) ensures the prescribed $L_i$, giving $l_i>R_0$.

## Rounding and assembly

Round $a_i,c_i$ to integers with the same total $T$, preserving zeros and with errors $O(1)$. Leave $j_i$ fixed. Round $A_i$ to integers and $Y_i$ to $b_i+\mathbb Z$ with errors at most one.

All new coefficients of $T$ in (7) are even, since $m$ is odd. Hence the same parity checks as in SC apply. Choose $z$ within $O(Q)$ of its real total to make $y$ integral by the second line of (7), using $\gcd(p-1,2B)=2$. Then $y$ also has error $O(Q)$. Round $z_i,y_i$ within one for $i=0,1,2$ and take the remainders for $i=3$. The smaller margins on the two tail sectors are respected. The first equation of (7) gives an integer $r$ with error $O(Q)$.

For $i=0,1,2$ choose $r_i$ integral so that $s_i'$ from (4) is closest to its prescribed real value. The step in $s_i'$ is $2q+1$, and at the old $r_i$ the accumulated error would have been $O(Q^2)$. Thus both counts have errors $O(Q)$. Take $r_3$ by subtraction. The first two equations of (7) enforce $\sum r_i=\sum(s_i'+z_i)$, so also $s_3'$ has error $O(Q)$. The $u_i,v_i,s_i'$ are integral by $p b_i-\tau_i\in\mathbb Z$ and the factors $B$ in (4). They have errors $O(Q)$.

As in SC choose the integer total $G$ between $2q$ and $4q$ above its real value to make $f$ integral in (7). The right hand side changes by $O(Q^2)$ so $f$ has error $O(Q)$. Round $f_i,g_i$ within one for $i=0,1,2$, preserving $g_2=0$, and use the remainders for sector 3. All $l_i,e_i$ are integral. For $l_i$ the errors are $O(Q^2)$. For $e_0,e_1,e_2$ all variables on the last line of (4), including the $z_i$, have changed by $O(1)$, so these errors are also $O(Q^2)$. Use $\sum E_i=0$ from (6) and (7) for $e_3$ to get the same bound. This is $o(R_0)$.

All counts are thus feasible. Assemble the signs by the matching following (3) and the commuting-component identity in [Unequal Cores](../General/Unequal_Cores.tex). All lists are of length $o(N)$ with a bounded number of types. The target Gram, row count and tails are as in SC. On the two tail lines each component acts by the same scalar as its transpose, giving the initial maximality proof in [PI](../General/Power_Interval.tex) when $N\equiv4\bmod8$.

In this version the Walsh label can change on a whole cubic coset. The deletion argument for prescribing every nearby maximal size cannot be transferred directly.

