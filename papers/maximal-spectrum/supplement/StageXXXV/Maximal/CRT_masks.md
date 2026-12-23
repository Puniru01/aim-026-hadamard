# Many short Hadamard axes and a common translation axis


**Theorem.** Fix $\epsilon>0$. For every sufficiently large multiple $n$ of four, every integer
\[
          C_0\frac{\log\log n}{\log\log\log n}
                       \ \le m\le\ n-n^{1/2+\epsilon}
\]
is the size of a maximal partial Hadamard matrix of width $n$. In particular $n-R(n)\ll_\epsilon n^{1/2+\epsilon}$ for the maximum size $R(n)$. The lower endpoint, with an absolute constant $C_0$, is inherited from Stage XXXIV. The argument uses the cited inputs, including the companion [arithmetic argument](CRT_arithmetic.md).

We use the previous [Outer binary](Outer_binary.md) (OB), [Square factor](Square_factor.md) (SF), [Square moments](Square_moments.md) (SM), [Square interval](Square_interval.md) (SI) and their references. Our goal here is to remove a restriction on the possible numbers of block rows $h$. In SF, a square $L^2$ divides $h$, with $L^2$ comparable to the core order $P$ up to logarithmic factors. This gives complementary matrices with Gram weights $L^2$ on two projections, and the projected ranks divided by $L^2$ are fine enough to fit the width. The long square divisor leaves gaps in the possible values of $h$.

Here the long axes have **independent** orders $t_i$ and share one translation axis of order $L$ just larger than each $t_i$. A separate Walsh frequency uses each $t_i$ to give a rank fraction $a_i/t_i$. The Chinese remainder theorem on the odd parts gives the required precision. On that frequency the two complementary weights now come in units involving $t_i^2$, which need not divide $h$. We allow the weight on each frequency to increase by a small amount, and use rectangular tails. This is possible because we only need an upper bound for the action of those tails. The width freed by the other two tails supplies the strict inequality.

## 1. Interface with the width selection

For the lower counts use only the opening reduction and the moderate deficits of [Two Thirds Interval](../../StageXXXIV/General/Two_Thirds_Interval.tex), through $n-n^{49/50}$. Use its paragraph “Removing large two-parts” for the rest when applicable, since $y\to0$ and $ny\to\infty$ there. Thus it suffices to treat
\[
   n^{-1/2+\epsilon}\le y=1-m/n\le n^{-1/50},\qquad
   n=aN,\quad N\equiv4\bmod8
\]
where $a$ is a power of two and $a=(\log N)^{o(1)}$. We may assume $\epsilon$ small. Use $q_0,t$ of order $(\log N)^{1.2}$ and $q_1$ of order $(\log N)^{1.6}$ as in SI, changing the prime exclusions as in the arithmetic argument. In particular they are all coprime to $N$. Put
\[
   Q=q_0q_1 t,\quad U=32Q/y,\quad N=U^{2+\beta},\qquad
                         0<\beta_0\le\beta\le48
\]
where $0<\beta_0<0.9$ depends only on $\epsilon$. The upper bound follows from $U\ge n^{1/50}$ and $N\le n$.

Here is the small extension of [CRT arithmetic](CRT_arithmetic.md) from $\beta\le0.9$ to this compact interval. In its §2 the only use of $\nu=\beta-1/d_0<1$ is when removing large prime factors of $N/4$ from $l$. For each given $l$ the increasing or decreasing reciprocal test interval now contains at most $O(1+U^{\nu-1+o(1)})$ values of $v$ by the lower bound $|f'(v)|\gg U^{1-\nu-o(1)}$. Thus the cost for each $p>U^{1-\beta_0/4}$ is $O(U^{\beta_0/4}(1+U^{\nu-1+o(1)}))=o(U^{\nu-\xi-\beta_0/10})$. The derivative savings elsewhere are still uniform, taking the arbitrarily small power loss relative to lengths $\le U^{48+o(1)}$ sufficiently small. In §§3–4 the cutoff $T=U^{1+\eta}$ is unchanged, below $Y_\pi$ throughout, all moduli remain polylogarithmic, and $\log Y_\pi\asymp\log U$. These sections only require a lower bound on $\beta$. Thus the arithmetic conclusion holds throughout the indicated interval. This avoids invoking any intermediate prime-density estimates for the upper endpoint.

Choose an integer $d_0>6/\beta_0$ and a fixed power of two $B\ge8d_0$. Let $x=U^{1/d_0}(\log U)^{6/d_0}$. Choose distinct primes $p_i\in[x,1.01x]$ and set
\[
 \begin{split}
      t_i&=g p_i\quad(1\le i\le d_0),\qquad
             1.02gx\le L\le1.03gx,\quad g\mid L,\\
      E&=\prod_i p_i,\qquad
      R=B^2 L\prod_i t_i,\qquad h=2K vR .
 \end{split}                                                        \tag{1}
\]
As before $g=2^k$, $K=g^2$ and $k$ may increase very slowly. Take a common packet length $W=2^{O_{d_0}(1)}w^{z+d_0+1}$, where $z$ bounds the number of prime factors of $P$ with multiplicities and $w$ is the common number of packet words of [Packet filling](Packet_filling.md) (PF). The fixed power of two may be increased to accommodate the bounded interval counts below. This permits all the label and run choices of OB. As there one may take $K,W$ smaller than each fixed iterated logarithm of $N$. The width selection uses
\[
 \begin{gathered}
      l,q_0,q_1,t\equiv-1\bmod 256KW,\qquad v\equiv1\bmod4W,\\
      P=lQ,\qquad U\le P\le1.01U,\qquad
         p_0^*=(N/h-4P-2)/Q\in[0.4,0.56].
 \end{gathered}                                                     \tag{2}
\]
Use the additional prime factor $b\mid l$ of size comparable with $U^\xi$, $b\equiv3\bmod4$, with $\xi>0$ sufficiently small in terms of $\beta_0$. Require (2) of SI for $r_i=P/q_i$, $i=0,1$, with its auxiliary primes $u_0,u_1$. We need
\[
                         \gcd(vR l s_0 s_1,N/4)=1 .               \tag{3}
\]
The size estimates are
\[
   h\asymp U^{1+\beta},\qquad R=U^{1+1/d_0+o(1)},\qquad
   v=U^{\beta-1/d_0+o(1)},\qquad \max t_i^2=U^{2/d_0+o(1)}=o(v/W).
\]

Use the low masks and incidence choices of SI §1, with $R$ in (1) instead of the square factor. To distinguish the low residue of $N/4$ modulo $g$ from $r_0=P/q_0$ call the former $r_{\rm low}$. The counts $d,B_0,B_1$ in OB (2), with the addition of $4K L_0$ to $d$ as in SI, satisfy
\[
    d+B_0+B_1=(2R+4\ell+4L_0)K,\qquad N\equiv4d\bmod128KW.
\]
Here $B_0\bmod8KW$ is independent of (1) because $8W\mid R$. The companion arithmetic argument supplies a Hadamard order $s_0$ with
\[
 \begin{gathered}
    s_0\equiv4q_0 B_0\bmod32K q_0 W,\qquad s_0\equiv N\bmod q_1,\\
       -0.04\le \frac U{q_0}\log(s_0/Z_0)\le-0.02,\qquad
                         Z_i=N/(4P+4q_i).
 \end{gathered}                                                     \tag{4}
\]
The third width $S$ is to be chosen **before** $s_0$ for each tuple in (1)–(2). We must arrange $32KWQ\mid S$ and, if $3\mid N$, also $4Ph+S\equiv0\bmod3$. The remaining width is $s_1=N-4Ph-S-s_0$. The arithmetic selection handles (3) for the resulting pair. We next show how to get such an $S$ with the required $s_1$ window.

## 2. Width precision by Chinese remaindering

Write $A=h/(32K)=vR/16$ and $M=(N-4d)/(128K)$ as in OB §2. For each $i=1,\ldots,d_0$ choose $A_i'$ with
\[
 \begin{gathered}
      WB^2 t_i^2\mid A_i',\qquad (A_i',N/4)=1,\qquad
             A_i'\equiv A\bmod3\quad\text{if }3\mid N,\\
              0\le A_i'-A\le U^{2/d_0+o(1)}.                         \tag{5}
 \end{gathered}
\]
Indeed the step is coprime to $N/4$, as is $A$. In the progression of multiples with the indicated residue if necessary, inclusion-exclusion against the other odd prime divisors of $N$ suffices in $N^{o(1)}$ consecutive steps. One can take $2^{\omega(N)+1}$ times the reciprocal of the product of $1-1/p$ over these divisors, rounded up, since the total rounding error in the count is at most $2^{\omega(N)}$. Write $\Delta=\max_i(A_i'-A)$. We have
\[
                P\Delta=o(A),\qquad
                32KQ\Delta=o(q_1 h/U).
\]

Use $B$ frequency indices $j$ in a binary group of order $B$. Assign distinct indices to $1,\ldots,d_0$ and assign the remaining $B-d_0$ indices to $1$. Write $i(j)$ for this assignment. Choose a count $0\le a_j\le t_{i(j)}$ for each index. The ideal rank fraction and the actual width are
\[
       p_*=\frac1B\sum_j\frac{a_j}{t_{i(j)}},\qquad
       S=\sum_j a_j \lambda_{i(j)},\qquad
                    \lambda_i=\frac{32KQ A_i'}{B t_i}.               \tag{6}
\]
Every $\lambda_i$ is divisible by $32KWQ$. Also
\[
      0\le S-Qh p_*\le32KQ\Delta,\qquad
      S\equiv Qh p_*\bmod 3\quad\text{if }3\mid N,
\]
the latter because $B t_i$ is then a unit modulo three.

Take $\bar s_i=Z_i\exp(-0.03 q_i/U)$ and $p^\circ=(N-4Ph-\bar s_0-\bar s_1)/(Qh)$. By (2), $p^\circ=p_0^*+O(1/P)$. Let $k_*$ be an integer within three of $BE p^\circ$, with
\[
                 4Ph+Qh k_*/(BE)\equiv0\bmod3
                        \qquad\text{if }3\mid N .
\]
This is possible since $BE\mid h$ and $Qh/(BE)$ is a unit modulo three in this case. We can obtain exactly $p_*=k_*/(BE)$. For each $i$ use its own first assigned index and take $a_j=g z_i$, with $0\le z_i<p_i$ and
\[
                         z_i E/p_i\equiv k_*\bmod p_i.
\]
The difference $k_*/E-\sum_i z_i/p_i$ is an integer in $[0,B-d_0]$ because $B\ge8d_0$ and $0.39<k_*/(BE)<0.57$. Set this many of the remaining counts to the full $t_1$ and the rest to zero.

Since $E\ge U(\log U)^6$, we obtain
\[
   |S-Qh p^\circ|\le32KQ\Delta+3Qh/(BE)=o(q_1 h/U).
\]
For every $s_0$ satisfying (4) the additional cost $|s_0-\bar s_0|=O(q_0h/U)$ is also $o(q_1h/U)$. Consequently
\[
             -0.04\le \frac U{q_1}\log(s_1/Z_1)\le-0.02 .
\]
By OB §2 the same low-mask congruence $s_1\equiv4q_1 B_1\bmod32K q_1W$ holds. In particular $g\mid s_1$, and the estimates (3) of OB hold with $p_0^*$ in place of $p_0$ there. In particular $s_i>h$, $s_i\sim h$ for $i=0,1$.

## 3. The operators on the new axes

The outer coordinates of size $R$ have sizes $B,B,L,t_1,\ldots,t_{d_0}$. In the first two coordinates, at binary difference $(u,j')$, put
\[
                  \Theta_j(u,j')=(-1)^{u\cdot j}\mathbf1_{j'=j}
\]
for the indicated convolution matrix. Its support is disjoint from those of the other indices $j$. Its Gram is $B^2\Sigma_j$, with $\Sigma_j$ projection onto the Walsh column $w_j$ on the first $B$ coordinate and identity on the second. Any products for distinct frequencies vanish, including transpose products.

For the coordinate of size $t_i$ choose a real Hadamard matrix of that order, available by $g\mid t_i$. On the cyclic coordinate of size $L$ let $P_s$ denote translation by $s$. Choose
\[
              D_i=\{0,L/2\}\cup\{\pm1,\ldots,\pm(t_i/2-1)\}
                         \subseteq\mathbb Z/L.
\]
Index the $t_i$ Hadamard columns by this set, writing them as $h_{i,s}$. For each $j$ with $i=i(j)$ choose $D_{j,-}\subseteq D_i$ of size $a_j$ stable under negation, and put $D_{j,+}=D_i\setminus D_{j,-}$. For $a_j<t_i$, use the first $\lfloor a_j/2\rfloor$ opposite pairs and add zero if $a_j$ is odd. For $a_j=t_i$ take all of $D_i$. Define
\[
       K_{j,\pm}=\sum_{s\in D_{j,\pm}}
                           h_{i,s}h_{i,s}^\top\otimes P_s,
             \qquad K_i^*=K_{j,-}+K_{j,+}.
\]
We suppress permutations of factors throughout. Their supports are exactly the specified difference sets on $L$ with all positions on $t_i$. The two signs have disjoint supports, invariant under transposition. These matrices and their transposes commute for the same $i$. Products across the two signs of one choice vanish even with either transpose. Write $\Pi_j$ for projection on the selected $a_j$ orthogonal columns of the $t_i$ coordinate, extended by identity on all other axes. Then
\[
 \begin{split}
  (\Theta_j\otimes K_{j,-})(\Theta_j\otimes K_{j,-})^\top
                   &= B^2 t_i^2\,\Sigma_j\Pi_j,\\
  (\Theta_j\otimes K_{j,+})(\Theta_j\otimes K_{j,+})^\top
                   &= B^2 t_i^2\,\Sigma_j(I-\Pi_j).
 \end{split}                                                       \tag{7}
\]
The product notation here includes identities on unused coordinates. The calculation uses $(h h^\top)^2=t_i h h^\top$ and orthogonality for different columns. It works with $L\ne t_i$. Symmetric/skew splitting of these normal matrices is valid as in SF. The key cost in (7) is that the occupied fraction of the translation axis is $t_i/L$ rather than one. All ratios $L/t_i$ are between one and $1.03$.

## 4. Matching the Grams

Keep the Young shift construction, the normalizations and the sign rule of OB §3. In particular each slot contributes the unnormalized coefficient $8K$ in (4) there. We use the normalized Gram after subtracting $4dI$ and dividing by $128K$, so the contribution of one signed component on a Walsh sector is its ordinary row Gram on the other factors. The target changes only in sector 2 where it is now
\[
                 M I - Q\sum_j A_{i(j)}'\Sigma_j\Pi_j
                                          \otimes J_l\otimes I_Q.   \tag{8}
\]
Use the special cores, extra $L_0$ list and shifts on $b$ from SI. The choice of the shift difference $c$ there is made after all the components have been specified.

**Sectors 0 and 1.** Use the axes $B^2,L,t_1,\ldots,t_{d_0}$ in this order in the construction of SM §1. On each axis there is an amicable pair by the same input, since $L,t_i$ are multiples of $g$ and $B^2$ is a power of four. Sector 0 takes the skew matrices with preceding symmetric factors and subsequent identities. They cover all unequal pairs in the $R$ coordinate at cyclic difference zero, their Grams summing to $(R-1)I$. Sector 1 takes the symmetric product on all axes for the central shift. All scalar weights at successive prefix products in both sectors are available, starting at one. Their consecutive ratios are at most $U^{1/d_0+o(1)}$, so the cost bound (5) of OB applies.

Thus the allocations in OB §5 for these two sectors work with the shifted changes of SI §3, always using identity on $R$ in the extra shifted lists. The terms of size $B_i/(8K)=O(R+U^{o(1)})$ are still $o(A/q_i)$, and the residual small counts there are $o(A)$ since $U(\log U)^c=o(A)$ for every fixed $c$. The cost in slots for the two sectors together is at most
\[
                            (2.18+o(1))A/R                         \tag{9}
\]
by the same estimates. The extra lists cost $O(Wb)=o(v)$ here and in sector 3.

**Sector 2.** First take $\gamma_*$, the least nonnegative residue of $M$ modulo $WB^2$, copies of the identity support on all outer and plane coordinates in this sector. This is a multiple of $W$ and $o(v)$ slots. At a fixed frequency $j$, $i=i(j)$, use the operator pair in (7) with the two inner factors as in OB §5,
\[
                   C_l\otimes\mathcal P_Q,\qquad
                      \mathcal P_l\otimes\mathcal P_Q ,
\]
respectively. Here $\mathcal P$ denotes the scalar packets on the relevant prime axes. Only the first factor uses the selected projection. The other axes of sizes $t_k$, $k\ne i$, use either identity or full cyclic scalar packets. Write $R_i^\circ=\prod_{k\ne i} t_k$. If the occupied full axes have size product $D$, a group of $W$ slots gives in (8) the contribution
\[
                 W B^2 t_i^2 D\,
                   \big(P\Sigma_j\otimes I_P
                       -Q\Sigma_j\Pi_j\otimes J_l\otimes I_Q\big).
\]
Thus choosing the two inner factors on the complementary supports in the same slots does not incur a double cost. All packet words are taken in product with repetitions to make exactly $W$. Use successive prefix products of the axes $k\ne i$ as the possible $D$, including $1,R_i^\circ$. By (5) we can realize coefficient $A_i'$ by greedy division, in at most
\[
              \frac{A_i'}{B^2t_i^2 R_i^\circ}+o(v)
                    =\frac{A}{R}\frac{L}{t_i}+o(v)                 \tag{10}
\]
slots. Here the largest quotient is supplied by full axes, and all smaller digits together cost $O_{d_0}(W\max t_k)=o(v)$ slots.

To insert the shifts of SI §3 on $b$, use $(b-3)W$ of the full-axis slots in (10), which exist since (10) has $\gg v$ full slots. Keep the first, selected term unchanged. In the complementary term take $W$ copies with $B_c=J_b-2E_c$ on $b$, and $(b-4)W$ copies with $I+C_b$ there, always using the full packet on the other coordinates of $P$ and the full spectator axes. This gives the same Gram on the complementary projection since
\[
            B_c B_c^\top +(b-4)(I+C_b)(I+C_b)^\top
                       = b(b-3)I .
\]
Keep the symmetric/skew split of $B_c$ separate as in (3) of SI. The shift has no effect if the complementary projection is zero.

The remaining scalar required at this frequency is
\[
                  b_i^*=M-\gamma_*-P A_i'
                         =(p_0^*/4+o(1)) Q A .
\]
This follows from OB (3) and $P\Delta=o(A)$. It is positive and divisible by $WB^2$. Divide it as
\[
                  b_i^*=Qe_j+l_j',\qquad
            WB^2\mid e_j,l_j',\qquad 0\le l_j'<WB^2 Q .
\]
Use the respective inner factors $I_l\otimes\mathcal P_Q$ and $I_P$. On the outer axes use $\Theta_j$ and either identity elsewhere, or $K_i^*$ with the same scalar packet choices on the other axes as in (10). Thus after factoring out $B^2$ the weights are
\[
                      1,\quad t_i^2,\quad t_i^2 D
\]
for the preceding chain of $D$. The extra digit costs at most $W t_i^2=o(v)$ slots. This supplies exactly the required scalar in at most
\[
                        (0.14+o(1))\frac{A}{R}\frac{L}{t_i}
\]
slots. All these signs obey the component rule of OB §3. Indeed at the same $j$ the actions on the $t_i,L$ axes are made from the mutually annihilating column products and cyclic translations, or identity, and the spectator axes are cyclic convolutions. The only potential failure of commutation on the plane is $C_l$ with the packet on $l$ or its shifted replacement. These use $K_{j,-}$ against $K_{j,+}$, with products zero in either order, also for transposes. At different $j$ all products vanish by the $\Theta_j$ factors regardless of the other choices.

The supports for different frequencies are disjoint at the $B^2$ coordinates. Place their groups of $W$ slots on the same cyclic positions, padding the shorter allocations by empty supports. Thus we pay the **maximum** cost over the frequencies, plus the negligible $\gamma_*$ cost. The bound for sector 2 is
\[
                           (1.14\cdot 1.03+o(1)) A/R.             \tag{11}
\]
For precision about the cyclic lists, make one schedule for each frequency on a common sequence of groups of $W$ slots. At each frequency the schedule consists of a bounded number of runs, according to the weights, terms and the special shifted groups above. Refine all these runs by their common endpoints. Within each refined run reorder its slots by packet index first and repetition second, **with the same permutation for every frequency and its fillings**. The resulting constant tuples of components each occupy consecutive cyclic differences, two differences per slot before reflection. Use a separate word list on each such interval for each component there, even when a component recurs elsewhere. The number of intervals is $O_{d_0,z}(W)$. One can order the single-sector lists the same way. On the $\ell,L_0$ runs the low lists occupy the whole corresponding cyclic interval at equal $R$ indices, and the ordinary lists on the unequal support can partition that interval independently. Thus no list needs nonconsecutive translates of the coefficients of a single word.

**Sector 3 and capacity.** Keep the prescribed terms of OB §5 and SI §3 in this sector, with cost $o(v)$. For all scalar signs and fillings use binary translations on $B^2$, and cyclic packets on $L,t_1,\ldots,t_{d_0}$, together with the packets on the prime axes of $P$. Prefix products give the same chain as in sector 0. In the new slots with $\Theta_j$ we can fill the openings independently for each binary difference $(u,j)$. Indeed the only new supports on $L$ are the sets $D_{j,\pm}$, $D_i$ and their complements. These are unions of boundedly many intervals and are inversion stable. Other axes use equality, inequality or full supports. Thus all openings are disjoint unions of boundedly many product supports with scalar packets, using the translated interval and relative sign construction in SM §1. The common $W$ suffices, and the combined number of distinct lists stays $O_{d_0,z}(W)$, since only a bounded number of distinct support and packet types occur.

The sum of (9) and (11) is at most $(3.36+o(1))A/R$. The available slot count is $(4-o(1))A/R$ since $A/R=v/16$ and the extra low lists have length $o(v)$. The divisibility by $W$ of the number of available slots is unchanged by the extra $L_0$ list. Fill all remaining slots and open supports as in OB.

**Mixed terms in the row Gram.** We detail the use of OB §3 in this enlarged family. Within either of the two eigenspaces of the Walsh-bit flip, an ordinary term after the split has the form $U\otimes H_U\otimes W_k$, with $U$ including cyclic, $R$ and plane factors, $U^\top=-U$, and $H_U$ a symmetric Hadamard label. This includes the central term and the skew terms on unequal $R$ positions at cyclic difference zero. For $U U'=\delta U'U$ we use $H_U H_{U'}=-\delta H_{U'}H_U$. Thus the two transpose products cancel. Terms with products zero in both orders require no relation. The labels are constructed by the four-bit factors in OB §3 in the run of $c_{1-b'}$ on eigenspace $b'$, which has length $\gg k$ while the required number of bits is $O_{d_0,z}((Ww)^2)=o(k)$.

For the zero-shift low term of [Young (9)](https://arxiv.org/pdf/2612.12372#page=5), write $Z=I_g\otimes T+Y\otimes W_k$ in that notation. The inner coefficients of $T,Y$ commute with every $U$. Also $TW_k^\top$ is symmetric and $YH_U$ is symmetric by anticommutation on the appropriate eigenspace. Moving $U$ past those coefficients therefore gives cancellation against $Z$ by $U^\top=-U$. For the low $\ell$ list replace the last $W_k$ by $T$ in the ordinary term, with cyclic skew factor and identity on $R$. Its label anticommutes with all the other labels in the same eigenspace. The same check now uses $TT^\top$ and $W_kT^\top$ symmetric for its interaction with $Z$, and $TW_k^\top=W_kT^\top$ against the ordinary terms. At positions where the whole low operator is used, the two label classes act jointly by a signed identity or a signed Walsh-bit flip. On a single-sector support either action only changes a sign. This verifies both the sign property and the mixed cancellations, including where different lists use the same cyclic interval. The sum of the two cyclic Grams of each word is $4ff^\top$ as in OB, giving $8K$ per slot after the label factors.

The extra $L_0$ list uses an ordinary skew term with factor $U_{\rm cyc}\otimes I_R\otimes D$ and final label factor $W_k$, with $U_{\rm cyc}$ skew. The matrix $D$ commutes with all inner factors and with the flip, so the same mixed cancellations apply. Combining both classes applies a signed permutation to all of $D$ at its occupied positions. The contribution is $4KL_0 D^2$ with identity factors suppressed, accounting for the increase of $d$. In the ordinary lists the slot coefficient is a count after summing the entire packet. On a run of $n'$ slots the total word length is $2n'$, hence $K\sum_f 4ff^\top=8Kn'I$. No scalar autocorrelation is assumed of an individual word. The identity support used for $\gamma_*$ has component $I_R\otimes F_2\otimes I_P$ before adjoining the cyclic and label factors.

The remaining discrepancy in the Gram can only be scalar in sector 3. Its diagonal vanishes, since the actual square section has $4Ph$ signs per row and the target diagonal is $N-s_0-s_1-S=4Ph$. Here the diagonal of $\Sigma_j\Pi_j$ is $a_j/(Bt_i)$ and (6) gives exactly the subtraction $S$ in original units. This proves (8) and the other three targets.

## 5. Rectangular tails and strictness

Let $S_*$ be the square section constructed above. Use the first two rectangles $V_i P_i$ for $i=0,1$ as in OB §6 with the available Hadamard orders $s_i$. For each selected column $s\in D_{j,-}$, $i=i(j)$, write
\[
      V_{j,s}=I_{h/(B t_i)}\otimes w_j\otimes h_{i,s}
                                  \otimes f_2\otimes\mathbf1_l\otimes I_Q ,
            \qquad h_i^*=\frac{Qh}{B t_i}.
\]
The tensor order puts the two distinguished columns on their specified axes. The number of columns of $V_{j,s}$ is $h_i^*$, and each row has just one nonzero entry, a sign. Let $P_{j,s}$ consist of any $h_i^*$ rows of a Hadamard matrix of order $\lambda_i$. This is possible by (5)–(6) since
\[
                    \lambda_i/h_i^*=A_i'/A\ge1,\qquad
                                      g\mid\lambda_i .
\]
Append $V_{j,s}P_{j,s}$. The row Gram of the sum of all these rectangles, meaning the Gram after horizontal concatenation, is exactly the subtraction in (8) in original units. In fact $\sum_{s\in D_{j,-}} V_{j,s}V_{j,s}^\top$ has factors $B t_i\Sigma_j\Pi_j$ and $f_2f_2^\top\otimes J_l\otimes I_Q$, and $\lambda_i B t_i=32KQ A_i'$. Hence the entire matrix $A_*$ consists of $4Ph$ orthogonal sign rows of length $N$.

The three tail spaces (two individual sectors and the selected part of sector 2) are mutually orthogonal and preserved by $S_*$ and its transpose. For sectors 0 and 1 this is OB §6. In sector 2 the frequency factors preserve every $\Sigma_j$, and within a frequency the $t_i$ factors are column products or identity. A term on a different frequency vanishes there. The $l$-constant space is preserved in either direction, including by the shifted factors in §4, and the $D$ deviations preserve the indicated spaces. Thus on the orthogonal complement $S_*$ is invertible by its Gram. In particular every vector in $\ker A_*$ has square section of the form (4) in SI. This is also true with the restriction in sector 2 to the combined selected space.

Suppose a sign vector in $\ker A_*$ has square section $x_*$ and tail parts $d_i',d_{j,s}'$. The argument of SF §2 on the first two sectors applies without change. At each point the square section is a sign quadruple perpendicular to $f_3$, hence one of $\pm f_0,\pm f_1,\pm f_2$. The coefficients on sectors 0 and 1 are therefore $0,\pm1$. By OB §6 the matrices $M_i/2$ on these two sectors are integral and orthogonal modulo two. Since $P_i d_i'/2$ has constant parity, each coefficient vector has constant parity. If nonzero it has squared norm $h$, contradicting $s_i^2<(N-4Ps_i)h$ from OB (3). Thus $x_*$ belongs to the selected sector 2 space.

On this space the squared singular values of $S_*$ are $N-128K P A_i'$ by (8). Use $\|x_*\|^2=4Ph$, the orthogonality of the images of the $V_{j,s}$, and $V_{j,s}^\top V_{j,s}=4l B t_i I$. The kernel equation gives
\[
 \begin{split}
      (N-4Ph-128KP\Delta)\,4Ph
           &\le\|S_*x_*\|^2
             =\sum_{j,s}4lB t_{i(j)}\|P_{j,s}d_{j,s}'\|^2\\
           &\le \sum_j a_j\,4lB t_{i(j)}\lambda_{i(j)}^2\\
           &=4Ph\sum_j a_j\lambda_{i(j)} A_{i(j)}'/A
             \le 4Ph\, S(1+\Delta/A).
 \end{split}
\]
The second inequality only uses that the tail matrix consists of rows of a Hadamard matrix. Since $N-4Ph=s_0+s_1+S$, we deduce
\[
                    s_0+s_1\le128KP\Delta+S\Delta/A=o(h)
\]
by (5), $S\le Qh(1+\Delta/A)$ and $Q=o(P)$. This contradicts $s_i\sim h$. Thus $A_*$ is maximal. This step allows the mismatch between $A$ and the several independent units $WB^2 t_i^2$.

## 6. Prescribed maximal sizes

Apply the switches of SI §§3–4. We give the changes to the argument there to verify that it covers these masks, including the denominator test in each of the two projections. Let
\[
                \mathcal P=\sum_j\Sigma_j\Pi_j,\qquad
                 I-\mathcal P=\sum_j\Sigma_j(I-\Pi_j).
\]
These are orthogonal projections over the reals and complementary idempotents over every odd residue field needed below. Indeed their entries have denominators dividing the product of $B$ and the $t_i$, which are units at the odd prime divisors of $N$ by (3). The summands in both sums are pairwise orthogonal idempotents.

**Switches and interpolation.** Use the same $80a+12$ positions of the $b$ coordinate, with other $l$ indices fixed and arbitrary $\gamma$ in the $Q$ coordinates, as in SI §3. The support tests in the plane are unchanged in every sector. In particular the new masks are on outer coordinates, independent of the plane points. The $\mathcal D$ incidence is the same as there, tensored with identity on the new $R$ coordinate. Whole and mixed planes fix all square sections of the initial kernel by §5. The failure confinement and disjointness statements in SI §4 therefore hold, and $\ker A_*\subseteq\ker A'$ for the surviving rows $A'$ after switching.

Choose the common shift difference $c$ by the interpolation argument of SI §3. The only enlarged space to check is the one covering all remaining $l/b$ output positions after applying $I-\mathcal P$. The $C_l$ terms vanish because their outer factors are supported on $\mathcal P$ in both row and column space. All other inner components are of the stated product form along $b$, with only $O_{d_0,z}(W)$ distinct matrices, their transposes and the specified splitting, and their coefficients independent of the $b$ output coordinate. Thus the spaces still have polylogarithmic dimension. This choice is possible for all odd prime divisors simultaneously.

**Odd denominators.** Use the notation of SI §5 for $x,\lambda',w,\nu,\bar w$ and $\widehat\nu_{i,u}$. The rectangular widths do not affect equation (5) there. For an odd prime $p\mid N$ the fibre sums in sectors 0 and 1 vanish as in SI §5 by (3) and the tensor arrangement of the cores. The two shifted equations in those sectors and in sector 3 have the same factors as there, hence $\widehat\nu_{i,u}=0$ for $i=0,1,3$.

In sector 2 project by $\mathcal P$. At outside positions of $l$ only the $C_l$ terms contribute as before. The analogue of the coefficient identity in SI §5 is now
\[
           \mathcal V_2\mathcal V_2^\top
                     =8KQ\sum_j A_{i(j)}'\Sigma_j\Pi_j.             \tag{12}
\]
Indeed this is (7) and the signed-component Gram rule applied just to the selected terms in (10), stripping the common factors $C_l$ and $f_2 f_2^\top$. The $Q$ comes from the full inner packet on that coordinate. Comparison of the outside columns of $C_l$ as in SI gives $8\mathcal V_2^\top\widehat\nu_{2,u}=0$. On the image of $\mathcal P$ the operator in (12) is invertible modulo $p$ by (3) and (5). Thus $\mathcal P\widehat\nu_{2,u}=0$.

For $I-\mathcal P$ take all $l/b$ output indices in the interpolation equations. Adding the sparse terms at the two translates $u+c,u-c$ gives $-8\mathcal J_2^\top\iota\widehat\nu_{2,u}=0$ as in SI, with $\iota$ the embedding in the selected $l/b$ input index. Here the coefficient of the symmetric first part of $B_c$ satisfies
\[
     \mathcal J_2\mathcal J_2^\top
        = 8KW(l/b)Q\sum_j B^2t_{i(j)}^2 R_{i(j)}^\circ
                                       \Sigma_j(I-\Pi_j).          \tag{13}
\]
This follows from the $W$ shifted copies in the complementary term, using (7), all spectator axes and the full packet on the other plane coordinates. Products across distinct frequencies vanish. Each scalar on the complementary summands is nonzero modulo $p$ by (3). The embedding $\iota$ commutes with the projections on the outer coordinates. Hence $(I-\mathcal P)\widehat\nu_{2,u}=0$ as well. Walsh inversion contradicts $\nu\ne0$, proving $2\lambda'$ integral.

**Parity and counts.** The proof in SI §6 uses the action on the full $l$-constant fibre space, which is preserved by the new components with integral action. On that space the square section divided by two still acts modulo two as $\mathcal D\otimes I_Q$, since only the deviations of $D$ contribute there. The formula with $V_{j,s}=V T_{j,s}$ now uses
\[
    P_{j,s} w_{\mathrm{tail},j,s}
          =P_{j,s} x_{\mathrm{tail},j,s}
                           -\lambda_{i(j)} V_{j,s}^\top\lambda'.
\]
This identity holds also for rectangular $P_{j,s}$ by row orthogonality. It is even integral by $4\mid\lambda_{i(j)}$. Thus all three dyadic coefficient vectors in SI (4) are integral. The rest of SI §6 applies literally, using the same three mixed columns and the weight and shift properties of $\mathcal D$. It forces $\lambda'$ integral and rules out both possible norms by the failed-row test and the maximality in §5. Therefore $A'$ is maximal.

For clarity, the selected outer terms have both row and column supports in $\mathcal P$ as subspaces. Thus $\mathcal P\mathcal V_2=\mathcal V_2\mathcal P=\mathcal V_2$, with identity factors understood. The analogous identities hold for $\mathcal J_2$ and $I-\mathcal P$. They follow from (7) by the column products, also for each transpose component.

To see directly that $\mathcal D$ is orthogonal modulo two, use the four difference sets of [Power Interval](../../StageXXXIV/General/Power_Interval.tex) in the cyclic and two binary coordinates. Their incidences are commuting symmetric convolutions, so the square of the sum is the sum of their squares modulo two. The three terms with a factor $J_g$ square to zero. At cyclic difference zero the remaining binary translations square to identity, giving $r_{\rm low} I=I$ modulo two. The $R$ factor is identity.

Finally $S\le (0.57+o(1))Qh$. With (2) and $U=32Q/y$ the desired deletions in a single slot satisfy
\[
           100aQh\le a(Ny-s_0-s_1-S)\le150aQh .
\]
Indeed the central quantity divided by $aQh$ equals $128P/U-p_0^*+o(1)$ by $N/h=4P+2+Qp_0^*$. At most three mixed triples, each at a single cyclic and $R$ coordinate, cost at most $48Qh$ rows in total. In units of four the remaining prescribed count is therefore in $[13Qh,38aQh]$.

The odd mixed triple count, the forbidden neighborhoods and the two coprime templates use only the properties in SI §7 just verified. Thus we can attain every such required count. Tensoring with a Sylvester matrix of order $a$ as in that section gives exactly $m$ rows and maximality by kernel inclusion. This proves the theorem.
