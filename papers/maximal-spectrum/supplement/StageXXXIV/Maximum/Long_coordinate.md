# One long free coordinate and a shorter cubic coordinate


This is an unbalanced version of [Cubic Masks](Cubic_masks.md) (CM). We also remove the coprimality condition. The relevant lower limit on the size of the outer array now comes from the row sum $p$ of $J_p\otimes H$, the fixed low block. The other main counts accommodate this same limit.

**Theorem.** Use (2) of [Split Cores](Split_cores.md) (SC) and the masks of [Power Saving](Power_saving.md) for $\nu_2(N/4)<k/2$, or those of [Power Interval](../General/Power_Interval.tex) when $N\equiv4\bmod8$. Use integers $p,q$ with $q$ prime and
\[
       p\equiv q\equiv-1\bmod256K,\qquad q\equiv1\bmod3.
\]
Put $P=pq$, $t=4P$. Suppose, for some fixed $\epsilon_0>0$,
\[
           q\ge N^{\epsilon_0},\qquad p\ge q^2,\qquad
                          N\ge p^3 q N^{\epsilon_0}.             \tag{1}
\]
Then $th$ pairwise orthogonal sign rows of width $N$ exist, maximal in the second case.

Keep the components and equations (2)–(7) of CM unchanged. The letter $p$ now denotes the large free coordinate. With $M=(N-4d)/(128K)$ put
\[
          R_0=M/P,\qquad D_x=R_0/x,\quad S_x=R_0/x^2
                       \quad(x=p,q).
\]
In particular $S_p\ge N^{\epsilon_0/2}$ for large $N$, and $p/q\to\infty$. These inequalities will provide all needed slack. As before $\tau_3=d(P-1)/(8K)=o(R_0)$.

## Positive real counts

For $i=0,1$ set
\[
 j_i=c_i=0,\quad r_i=D_q/2,\quad y_i=z_i=w_i=S_p/50,\quad
 f_i=g_i=S_q/50,\quad s_i'=r_i-z_i,\quad e_i=R_0/10.
\]
Use the last line of CM (4) to fix $a_i$. The term $M-pB\tau_i$ is $C_i-p\tau_i\sim-pR_0$, where $C_i=M-P\tau_i$ lies between $(0.475-o(1))R_0$ and $(0.5+o(1))R_0$. The other prescribed terms cost $O(R_0)$, so $a_i\sim D_p/2$. Equation (5) there gives $A_i\sim D_q$. Thus $u_i\sim D_q/2$ and $v_i\sim R_0$. Use the constant column to evaluate $l_i$. The $y_i,z_i,w_i$ terms each cost $(1/50+o(1))R_0$ and the $f_i,g_i$ terms cost the same each. This yields
\[
        0.27R_0\le l_i\le0.31R_0,\quad
         0.68R_0\le L_i\le0.74R_0,\quad E_i\sim R_0/10.
\]

For $i=2,3$ use
\[
 \begin{gathered}
 a_i=0,\quad c_i=(a_0+a_1)/2,\quad j_i=\lfloor S_p p/(2q)\rfloor
                                    =\lfloor R_0/(2P)\rfloor,\quad
 r_i=D_q/4,\quad z_i=D_p/8,\quad s_i'=r_i-z_i,\quad
 y_i=D_p/2,\quad g_i=0,\\
 L_i=-(L_0+L_1)/2,\qquad E_i=-(E_0+E_1)/2.
 \end{gathered}
\]
In CM (5), $Pj_i\sim R_0/2$ and $(q+3)mc_i/B=O(qD_p)=o(R_0)$. The other errors in $q A_i$ are $o(R_0)$ as well, including $O(pz_i/q)$. Hence $A_i\sim D_q/2$, $u_i\sim D_q/4$. By (6) there $H_i\sim R_0$ and then $Y_i\sim D_p$ by the expression for $H_i$, since $B A_i-(P-1)j_i+mc_i=o(R_0)$. Thus $w_i\sim D_p/2$ and $v_i\sim R_0$. Put $e_i=f_i+z_i+E_i$ in the last line of (4) there. The $z_i$ contribution is $O(pR_0)=o(M)$, the $y_i$ and $c_i$ terms are $O(q R_0)$, and $pBPj_i\sim M/2$. Therefore $f_i\sim R_0/2$ and $e_i\sim0.4R_0$. As before the prescribed $L_i$ is automatic and $l_i>R_0$.

## Removing the coprimality condition

Keep the $j_i$ unchanged, round $a_i,c_i$ within $O(1)$ with equal total $T$ and the same zeros, and take each $A_i$ integral within one. Initially round $Y_i\in b_i+\mathbb Z$ within one.

Use the second total equation in CM (7), namely
\[
  2B y=(p-1)z+q(p+1)(Y+j)+\tau-qH_*+2(p+1)(q-1)T.             \tag{2}
\]
We need an integer $z$ making the right side divisible by $2B$. The right side is even integral as before. Write $\gcd(p-1,2B)=2D$ with $D$ odd. For every prime divisor of $D$, $p\equiv1$, $q\equiv-1$, so $q(p+1)/2$ is a unit modulo $D$. Change $Y_3$ by an integer of size $O(q)$ to make the right side divisible by $2D$. Equation (2) now specifies a class for $z$ modulo $B/D$.

Choose $z$ in this class nearest to the real value making the new equation give the **original** $y$. The change in $Y$ moved this center by $O(q^2)$, and rounding $T$ moved it by $O(q)$. Thus $z$ has error $O(q^2)$ and $y$ error $O(p)$. For sectors 0, 1 and 2 take both counts integral within one, then take the remainders in sector 3. Here $D_p/p=S_p\to\infty$ and $q^2\le p$, so the remainders and the corresponding $w_i$ stay positive with $w_i\ge b_i$.

The first of CM (7) gives integral $r$ within $O(pq)$ of its real target. In sectors 0, 1 and 2 take $r_i$ integral so that $s_i'$ in CM (4) is closest to its original target. At the old $r_i$ the change in $s_i'$ would be $O(p+q^2)=O(p)$, by substituting the formula for $v_i$ (the $Y_i$ terms cancel). The step is $2q+1$, so $r_i$ has error $O(1+p/q)$ and $s_i'$ has error $O(q)$. Take $r_3$ by subtraction. The total match then fixes the remaining $s_3'$ with error $O(pq)$. All errors in $r_i,s_i',u_i$ are $o(D_q)$ since $pq/D_q=p q^2/R_0\le p^2/R_0$. All $v_i$ have errors $O(pq)=o(R_0)$.

The last of CM (7) gives integral $f$ by taking the total $G$ as in CM, between $2q$ and $4q$ above its original value. The change of its right side is $O(p^2 q)$, including the $Y_3$ adjustment. Hence $f$ has error $O(p^2)$. Take $f_i,g_i$ integral within one for $i=0,1,2$ preserving $g_2=0$, and take both remainders for sector 3.

In sectors 0, 1 and 2 the resulting $l_i,e_i$ have errors $O(p^2)$. For sector 3 **both** remaining identities $\sum L_i=\sum E_i=0$ are now used. They give errors $O(p^2)$ for $l_3,e_3$ even though the individual terms of their formulas can have larger errors. This is $o(R_0)$. Integrality follows from the same residues as in CM, and all counts meet the lower bounds. Assembly by the total matching in CM proves the theorem.

