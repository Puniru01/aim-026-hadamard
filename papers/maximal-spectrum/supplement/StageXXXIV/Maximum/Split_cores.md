# Splitting the two cores on their rectangular supports


This note modifies [Unequal Cores (UC)](../General/Unequal_Cores.tex). It uses UC's extension of Young's block identity to commuting skew and symmetric components. The new feature is to make the coefficient adjustment separately on the four regions specified by equality of the first and second coordinates. The lower size requirement changes from $N\ge Q^{5+\eta}$ to $N\ge Q^{4+\eta}$, at the cost of an elementary sieve condition.

## Statement and hypotheses

Use the masks $k,g,K,B_0,B_1,d$ of [Power Interval (PI)](../General/Power_Interval.tex) at $N\equiv4\bmod8$, with $d=N^{o(1)}$ as there. In particular $N\equiv4d\bmod128K$. Write $B=q+1$, $P=pq$, $t=4P$. Let $0<\eta<1$ be fixed, and suppose
\[
 N^{1/7}\le Q,\quad N\ge Q^{4+\eta},\quad Q\le p<q\le 2Q,\quad
 q-p\le\sqrt p/20,\qquad
 p\equiv q\equiv-1\bmod256K,\quad \gcd(p-1,q(q+1))=2.                 \tag{1}
\]
Both $p,q$ are integers. Let $s_0,s_1$ be Hadamard orders such that
\[
 s_j\equiv-4B_j\bmod32K,\quad
 N-s_0-s_1=th,\quad h\in\mathbb Z,\quad h\le s_j,\quad
 (1.9-o(1))N/t\le N-ts_j\le(2+o(1))N/t .                         \tag{2}
\]
Then the conclusions of UC hold. There is a maximal partial Hadamard matrix of width $N$ with $th$ rows, and if $a=o(\log N)$ is a power of two, then every integer $m$ with $60ah\le a th-m\le256ah$ occurs as a maximal size at width $aN$. For the existence of the $th$ rows alone, one can also use the masks of [Power Saving](Power_saving.md), when $\nu_2(N/4)<k/2$.

We work throughout with sufficiently large $N$. Both cores below are available by [Two Cores](Two_cores.md). Let $C$ be skew of order $p$ with $C C^\top=pI-J$ and $C\mathbf1=0$, and $H$ symmetric of order $q$ with $H^2=BI-J$ and $H\mathbf1=\mathbf1$. Here $C$ is a sign off the zero diagonal and $H$ is a sign matrix.

## Block accounting

Use the four Walsh sectors and the fixed low block $D=Q_3-2I_t$ of PI. Write
\[
 M=\frac{N-4d}{128K},\qquad
 b_j=\frac{B_j}{8K},\quad \tau_j=\frac{s_j}{32K}\quad (j=0,1),\qquad
 b_2=b_3=\tau_2=0,\quad \tau_3=\frac{d(P-1)}{8K}.
\]
As in UC, after removing the $D$ contribution each sector $i$ needs the four values
\[
                 (M-P\tau_i,\ M,\ M,\ M)                       \tag{3}
\]
on constants and contrasts $X,Y,Z$ (first, second, both coordinates nonconstant). One unit represents a list of length two for a component with Walsh label $i$, that is, multiplied by $F_i$. At the low masks corresponding to $B_j$ we use $F_j\otimes W$ with $W=J\otimes H$. This provides the fractional $b_j$ units in the $W$ count. All $I,J$ have the natural sizes of their tensor positions.

In the table counts are in one sector with subscript $i$ suppressed. The last four columns are the contributions to (3). Region $a$ has both coordinates unequal, $b$ only the first unequal, $c$ only the second unequal and $d'$ neither unequal.

|component|regions|count|constant|$X$|$Y$|$Z$|
|---|---|---:|---:|---:|---:|---:|
|$C\otimes H$|$ab$|$v$|0|$p$|0|$pB$|
|$C\otimes J$|$ab$|$u$|0|$p q^2$|0|0|
|$C\otimes(J-I)$|$a$|$r$|0|$p(q-1)^2$|0|$p$|
|$C\otimes I$|$b$|$s$|0|$p$|0|$p$|
|$J\otimes I-I\otimes J$|$bc$|$z$|$(p-q)^2$|$q^2$|$p^2$|0|
|$I\otimes H$|$cd'$|$l$|1|1|$B$|$B$|
|$I\otimes I$|$d'$|$e$|1|1|1|1|
|$I\otimes(J-I)$|$c$|$f$|$(q-1)^2$|$(q-1)^2$|1|1|
|$I\otimes(J-2I)$|$cd'$|$g_i$|$(q-2)^2$|$(q-2)^2$|4|4|
|$(J-I)\otimes H-I\otimes J$|all|$y$|$(p-q-1)^2$|$B^2$|$(p-1)^2 B$|$B$|
|$W$|all|$w$|$p^2$|0|$p^2 B$|0|
|$J\otimes J$|all|$j$|$P^2$|0|0|0|

All components commute. The first four are skew and the others symmetric. The counts must be nonnegative integers except that $w_i\in b_i+\mathbb Z_{\ge0}$. To combine the units into full signs it suffices to have
\[
 \begin{split}
 r_i&=s_i'+z_i\quad\text{in every sector},\\
 L_i&=v_i+u_i+r_i-l_i-f_i-g_i-z_i,\qquad E_i=e_i-f_i-z_i,\qquad
              \sum_i L_i=\sum_i E_i=0.                          \tag{4}
 \end{split}
\]
Here and below $s_i'$ denotes the table's $s$ count, to distinguish it from a tail width. Indeed match each $a$ with a $b$ or $bc$ of the same label. For $bc$ use one $d'$ from the pooled $e$. Match the remaining $e$ to $f$, then match the resulting $cd'$ and the other $cd'$ to the still uncovered $ab$ contributions. There are a bounded number of distinct combinations. In each resulting block **the label is constant on $ab$**. This fact is useful for prescribing the row count.

## Parametrization

Put $A_i=r_i+u_i$, $Y_i=y_i+w_i$ and omit the sector index for now. Write $G$ for the table's $g_i$. Equating the differences $Y-Z$, $X-\text{constant}$, $Z-X$ and finally the $Y$ column to their targets gives the equivalent system
\[
\begin{aligned}
 v&=qA-2r+2z+pY-Pj-\tau,\\
 s'&=-Bv-r+pz+B(pY-2y),\\
 l&=p\tau-p^2Y+pPj+(q-2p)z+B y+(q-2)f+(q-4)G,\\
 e&=M-pB(\tau+Pj)-[(p-q)^2+q-2p]z-B(q+2-2p)y\\
   &\hspace{30mm}-(q^2-q-1)f-(q^2-3q)G .                        \tag{5}
\end{aligned}
\]
In particular $e=M-Bl-f-4G-p^2z-B(p^2Y+(1-2p)y)$. The per-sector matching $r=s'+z$ becomes
\[
    2q r=B(q A-\tau-Pj+2y)-(p-2q-1)z .                          \tag{6}
\]
With this imposed put
\[
 H_i=v_i+A_i+Y_i+j_i=B A_i+2(z_i-r_i)+(p+1)Y_i-(P-1)j_i-\tau_i.
\]
The regions $a,b,c,d'$ have counts $H_i,H_i,H_i-L_i,H_i-L_i+E_i$ per position, so averaging (3) gives
\[
                       M-\tau_i=P H_i-qL_i+E_i.                 \tag{7}
\]

In equations about **totals** undecorated letters stand for sums over the sectors, with $G=\sum_i g_i$. Put
\[
                 H_*=(4M-\tau)/P=(h-d)/(8K).
\]
The total conditions in (4), given (5) and (6), are equivalent to
\[
 \begin{aligned}
 2r &=B A+2z+(p+1)Y-(P-1)j-\tau-H_*,\\
 2B y &=(p-1)z+q(p+1)(Y+j)+\tau-qH_*,\\
 (q-1)f+(q-3)G
   &=H_*-p\tau+(p^2-1)Y-(pP+1)j-(B-2p)z-B y .                  \tag{8}
 \end{aligned}
\]
The first sets $\sum H_i=H_*$. Substituting for $2r$ in the sum of (6) gives the second. Substituting in $\sum L_i=0$ gives the third, and $\sum E_i=0$ follows from (7). Thus it suffices to arrange the last two equations of (8) and (6) in each sector. The first of (8) then follows by reversing the substitution.

## Positive real counts

Let $R_0=M/P$, $D_*=R_0/q$, $S_*=R_0/P$. In particular $R_0/Q^2$, $D_*/Q$ and $S_*$ are all $\gg Q^{\eta/2}$. We first solve over the reals, keeping the $j_i$ integral.

For $i=0,1$ fix
\[
 j_i=0,\quad r_i=D_*/2,\quad z_i=s_i'=D_*/4,\quad
 e_i=R_0/10,\quad w_i=S_*/20,\quad f_i=g_i=S_*/50 .
\]
The last equation of (5) determines $y_i\sim D_*$, since
\[
  C_i=M-P\tau_i\in[(0.475-o(1))R_0,(0.5+o(1))R_0],\quad
  M-pB\tau_i=C_i-p\tau_i\sim-pR_0,\quad -B(q+2-2p)\sim q^2.
\]
Here the coefficient of $z_i$ is only $O(q)$. Solve (6) for $A_i\sim D_*$, giving $u_i\sim D_*/2$. With $Y_i=y_i+w_i$ we have $v_i\sim R_0$ by (5). The constant column of the table gives
\[
 l_i=C_i-e_i-(q-1)^2 f_i-(q-2)^2g_i-(p-q)^2z_i
                    -(p-q-1)^2y_i-p^2 w_i .
\]
Thus $0.27R_0\le l_i\le0.32R_0$ for large $N$. In particular $0.67R_0\le L_i\le0.74R_0$ and $E_i\sim R_0/10$.

For $i=2,3$ fix
\[
 \begin{gathered}
 j_i=\lfloor S_*/2\rfloor,\quad r_i=D_*/4,\quad z_i=s_i'=D_*/8,
 \quad y_i=D_*/2,\qquad g_i=0,\\
 L_i=-(L_0+L_1)/2,\qquad E_i=-(E_0+E_1)/2 .
 \end{gathered}
\]
Equation (6) gives $A_i\sim D_*/2$ since $\tau_i=o(R_0)$. Set $H_i$ by (7), so $H_i\sim R_0$. The expression for $H_i$ now gives $Y_i\sim D_*$, since $B A_i$ and $(P-1)j_i$ are both asymptotic to $R_0/2$. Thus $w_i\sim D_*/2$, $u_i\sim D_*/4$ and $v_i\sim R_0$. Set $e_i=f_i+z_i+E_i$ in the last equation of (5). It gives $f_i\sim R_0/2$, since the largest terms on the right before subtracting the $f_i$ term are $M$ and $-pBPj_i\sim-M/2$. Hence $e_i\sim0.4R_0$. The actual $L_i$ equals the specified one by (7), so $l_i=v_i+A_i-f_i-g_i-z_i-L_i>R_0$ for large $N$. All matching conditions hold.

## Lifting to integer counts

Measure errors from the real solution. Leave $j_i$ unchanged. Take $A_i$ integral and $Y_i\in b_i+\mathbb Z$ within one of their targets.

The second equation in (8) determines $z$ in one residue class modulo $B$, because $\gcd(p-1,2B)=2$. Indeed $q(p+1)(Y+j)$ is even integral, as is $\tau-qH_*=4M-(P+q)H_*$, using (1) and $H_*\in(8K)^{-1}\mathbb Z$. Choose $z$ within $B$ of its real value. This gives integral $y$ with error $O(Q)$. Round $y_i$ to integers with errors at most one for $i=0,1,2$ and take the remainder for $y_3$. Thus $w_i=Y_i-y_i$ meets its lower bound even in the two tail sectors.

For $i=0,1,2$ choose $z_i$ to make (6) integral for $r_i$. The right side there is even integral, and $\gcd(p-2q-1,2q)=2$. Each choice can be made with error $O(Q)$ and let $z_3$ be the remainder. The sum of the four right sides equals $q$ times the first right side in (8), by the second equation there. This is a multiple of $2q$, since $\tau+H_*=4M-(P-1)H_*$ is even integral, and $B A,(p+1)Y,(P-1)j$ are even integral too. Consequently all $r_i$ are integral with error $O(Q)$, as are $s_i'=r_i-z_i$ and $u_i=A_i-r_i$. In (5) the values $v_i$ are integral with error $O(Q)$ since $p b_i-\tau_i$ is integral.

The right side of the third equation in (8) is even integral. In particular $H_*-p\tau=(H_*+\tau)-(p+1)\tau$ is even integral. Since $\gcd(q-1,q-3)=2$, take $G$ between $2q$ and $4q$ above its real value so that $f$ is integral. Then $f$ has error $O(Q)$ by (8). Round $g_0,g_1$ within one, set $g_2=0$ and take $g_3$ by subtraction. Round $f_i$ for $i=0,1,2$ within one and take $f_3$ by subtraction.

At this point $l_i$ are integers with errors $O(Q^2)$ by (5). The $e_i$ are integers as $B\tau_i$ is integral. For $i=0,1,2$ their errors are $O(Q^2)$ because the coefficient of $z_i$ is $O(Q)$ and $y_i,f_i,g_i$ have errors $O(1)$. Use $\sum E_i=0$ from (7) and (8). The remaining $e_3$ automatically has error $O(Q^2)$ even though three inputs to its formula can have changed by order $Q$. This is the essential saving. All the counts are nonnegative and have the required lower bounds.

For the switches we also need
\[
                    \gcd(8K(l_i+w_i),N/4)=1 .                   \tag{9}
\]
For odd primes dividing $N/4$ and $q-2$ change the $g_i$ with fixed sum to avoid divisibility, since their step in $l_i$ is $q-4$. Change $g_0,g_1$ independently, then $g_2$ for both $g_2,g_3$, always increasing these first three counts by at most $N^{o(1)}$ and debiting $g_3$. The sieve in PI applies with at most two forbidden residues per prime. For the remaining primes use the same procedure on the $f_i$ with step $q-2$. All changes to the large counts are $O(Q^2 N^{o(1)})=o(R_0)$ and the smaller counts have sufficient slack too. Equations (6) and (8) are unchanged.

## The rows

By (4) assemble signs and use the component construction of UC. Equation (3) gives the square Gram with block $NI_t-s_0Q_0-s_1Q_1$, and the diagonal gives exactly $th$ rows. Append $P_i\otimes v_i^{\rm tail}$ for the $h$ chosen rows $P_i$ of each tail Hadamard matrix, using the two Walsh constant vectors of PI. This proves the row bound. Every block and its transpose preserve those two lines and act by the same scalar there, since the skew terms vanish on constants. For $N\equiv4\bmod8$ the initial maximality proof of PI applies.

For clarity, the transfer of the deletion argument uses the following checks. Use points $(0,u)$ and choose the indices $u$ by the sign-pattern sampling for $H$ in UC. For a mixed switch and a row whose first coordinate differs from $0$, the Walsh label is unchanged between the two points by the per-sector matching on $ab$. With first coordinate $0$ the label can change only at equality of the second coordinate. Thus any new failures in the non-$D$ blocks affect either zero or all four Walsh rows at the selected points. The shifts for split components do not affect the support test, since symmetric and skew shifts have identical supports in the paired construction of UC. At first coordinate $0$ and a column point $(0,z)$ outside all selections the only variation in signs with $z$ is from $I\otimes H$ and $W$. Their coefficient matrix in sector $i$ has Gram $8K(l_i+w_i)I_h$ by the same coefficient argument as for $T,W$ in UC. Thus (9) gives the odd-denominator step there. The $D$ mask, mixed triples, parity argument and padding by whole planes are unchanged from PI. This proves the asserted interval.

The hypothesis $q-p=O(\sqrt p)$ is used twice. It keeps the cost of the $y_i$ and $z_i$ counts small on constants, and makes the $z_i$ coefficient in the last line of (5) only $O(Q)$.

