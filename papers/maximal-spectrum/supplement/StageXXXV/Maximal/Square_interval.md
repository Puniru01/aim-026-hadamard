# Prescribed maximal sizes with the square factor


**Theorem.** For every fixed $\epsilon>0$, at every sufficiently large width $n$ divisible by four, every integer
\[
       C_0\frac{\log\log n}{\log\log\log n}
                    \le m\le n-n^{18/31+\epsilon}
\]
is the size of a maximal partial Hadamard matrix. Here $C_0$ is an absolute constant.

We use [Square moments](Square_moments.md) (SM), [Square factor](Square_factor.md) (SF), [Outer binary](Outer_binary.md) (OB) and [Outer widths](Outer_widths.md) (OW). The switches and binary counting arguments are from [Packet interval](Packet_interval.md) (PI), which uses [Power Interval](../../StageXXXIV/General/Power_Interval.tex). This note gives the additional arithmetic and the changes required for the varying projection. In particular the argument does not require an integral action on each individual sign column of the long Hadamard factors.

## 1. Setup and low masks

Use the [Stage XXXIV interval](../../StageXXXIV/Maximum/Reciprocal_spacing.md) through $n-n^{24/37}$. Write $y=1-m/n$, so the remaining range satisfies
\[
                  n^{-13/31+\epsilon}\le y\le n^{-13/37}.
\]
As in PI use the large-two-part result when applicable, leaving $n=aN$, $N\equiv4\bmod8$, where $a$ is a power of two with $a=(\log N)^{o(1)}$. Let $\mathcal L=\log N$. Choose $q_0,t$ of size comparable with $\mathcal L^{1.2}$ and $q_1$ of size comparable with $\mathcal L^{1.6}$, with the same congruences as in OB. Require all three primes distinct, coprime to $N$, and $q_1\nmid N-1$. This is possible by Siegel–Walfisz and the count of prime divisors. Put
\[
           Q=q_0q_1t,\qquad U=32Q/y,\qquad N=U^{2+\beta}.
\]
For some $\eta>0$ depending on $\epsilon$ we have $5/13+\eta\le\beta\le0.9$. We may take $\epsilon$ sufficiently small throughout. All bounds on prime factor counts, packet widths and label counts can thus be fixed uniformly before choosing the primes. Use the root product and packet length $W$ from SM §1. We will use $Q/q_1=O(\mathcal L^{2.4})=o(R_0/U)$ and $q_0=o(q_1)$. All of these sizes are fixed logarithmic powers up to fixed factors.

Modify the low bits of OB §2 as follows. Keep $c$ congruent to the stated residue modulo $32W$. Pick a bit $j_*$ immediately above these low bits, set bits $j_*+1,j_*+2$ of $c$ and clear bit $j_*$. Use the long runs of $c_0,c_1$ above those three bits. Choose $\ell$ as in OB, retaining $8W\mid\ell$. Add $4K L_0$ to $d$ there with $L_0$ a positive multiple of $8W$ chosen so that
\[
                             \gcd(d,1+4\ell g)=1
\]
for the new $d$. This has the same elementary solution as in PI §1 because the step in $d$ is a power of two. The extra $L_0$-list uses $D$ with identity on the $R$ coordinate, just as the $\ell$-list uses the low $T$ with identity there. Use sector 3 scalar packets on the complementary $R$ positions. This costs $o(v)$ slots. In (2) of OB the total now has an extra $4KL_0$ and all width congruences are unchanged.

We strengthen the arithmetic input to
\[
                \gcd(v L l s_0 s_1,N/4)=1                          \tag{1}
\]
and require a prime factor $b$ of $l$ of order $U^\xi$ for a sufficiently small fixed $\xi>0$. The cores $H_{r_i}$ will have a special tensor factor to allow many selected rows. Choose distinct primes $u_0,u_1$ of size comparable with $\mathcal L^6$, coprime to $N$. Require
\[
                     r_i+1\equiv0\bmod u_i,\qquad r_i=P/q_i
                           \quad (i=0,1).                          \tag{2}
\]
These specify reduced classes for $l$ modulo the two new primes. We give the selection proof next.

## 2. Additional sieves

Use the parameters of SM §1 with $L=L_1L_2$, each $L_i$ also coprime to $N/4$. There are still $U^{1/2-o(1)}$ different products. Indeed on each progression of multiples of $g$ inclusion-exclusion against the odd divisors of $N$ costs $N^{o(1)}$ error and saves a fraction at least $N^{-o(1)}$, and the divisor bound gives the assertion. Fix a prime $b\in[U^\xi,2U^\xi]$ congruent to 3 modulo four and not dividing $N$, possible by the prime number theorem in that class. Choose a smaller auxiliary exponent $0<\delta<\xi/4$. All these exponents may be sufficiently small in terms of the fixed margin $\eta$ in §1.

For each $L$ use the reciprocal sieve of OW §1 with (2), $b\mid l$ and $v$ coprime to $N/4$. We spell out the error control, writing $V=N/(8KRU)$ as in OW. In testing odd divisors $e\le U^\delta$ of $l$, for the lower sieve omit primes dividing $u_0 u_1 b$. The modulus of the $l$ progression is now
\[
                       D_e=256KW u_0 u_1 b e .
\]
For the extra condition on $v$ expand over divisors $d'$ of $N/4$ up to $U^{3\xi}$. The terms with larger divisors have total cost at most $U^{o(1)}(V U^{-3\xi}+1)$ per $e$, simply counting the multiples. For a smaller $d'$ use the progression with step $4W d'$, since all these divisors are odd. In its integer parameter the length is comparable with $V'=V/(4W d')$. The absolute coefficient sum of the Fourier expansion of OW is bounded, and we can cut it off at $D_e U^\delta$. Nonzero phases have scale
\[
                   U^{1-\xi-\delta-o(1)}\le T\le U^{1+\delta}.
\]
As in SM the third derivative bound is $O((V')^{1/2}T^{1/6}+V'T^{-1/6})$. It is $O(U^{\beta-3\xi})$ with the exponents sufficiently small, uniformly since $\beta>5/13$. The full main term of the expansion over $d'$ has the factor $\varphi(N/4)/(N/4)$. Thus the weighted count for $e$ is
\[
                        Y/e+O(U^{\beta-3\xi+o(1)}),\qquad
                         Y=U^{\beta-\xi-o(1)} .
\]
The lower sieve of [Packet widths](Packet_widths.md) §1, at a small prime cutoff $U^\alpha$ with $0<\alpha<\delta$, gives at least $U^{\beta-\xi-o(1)}$ different $v$. The omitted $u_i$ do not divide $l$ by (2), and $b>U^\alpha$. In particular the number of factors of $l$ is bounded. This choice of $\alpha$ determines the uniform bound used in §1.

We may also discard all $l$ with an odd prime divisor $p\mid N$ larger than $U^\alpha$. For $p\le U^{0.8}$ insert just $p\mid l$ along with $b\mid l$ and (2), ignoring coprimality of $v$ for this upper bound. The main term is $O(U^{\beta-\xi-\alpha+o(1)})$ and the nonzero phases have scale at least $U^{0.2-\xi-o(1)}$. The same third derivative bound is $O(U^{\beta-3\xi})$ after reducing $\xi$ if necessary. For $p>U^{0.8}$ there are $O(U^{0.2}+1)$ multiples in the range for $l$ and each occurs for at most one $v$, since the reciprocal function in OW §1 has derivative of absolute size $U^{1-\beta-o(1)}$. There are only $O(\mathcal L)$ prime divisors to consider. The discarded weight is negligible. We are left with a collection $\mathcal B$ of
\[
                  A_*=|\mathcal B|\ge U^{1/2+\beta-\xi-o(1)}
\]
pairs $(L,v)$. Each gives the same matrix parameters as SM, with (2) and the first three factors of (1).

### The two tail widths

Before the prime is chosen, fix the rank $d_\Pi$ in OB §1 using the provisional widths $Z_i\exp(-0.03q_i/U)$, with $Z_i=N/(4P+4q_i)$. Use a multiple of 16 in the stated central range. If $3\mid N$, also require $4Ph+S\equiv0\bmod3$, where $S=Q(h/R_0)d_\Pi$. This is possible since $Qh/R_0$ is coprime to 3 in that case. Rounding the rank costs at most $48Qh/R_0=o(q_1h/U)$ in width, and varying $s_0$ through its entire permitted interval costs only $O(q_0h/U)=o(q_1h/U)$. Thus the resulting $s_1=N-4Ph-S-s_0$ satisfies the interval of OB for every choice of $\pi$ obtained by OW. In particular $S$ is fixed for each pair before the next sieve.

The prime estimate OW (2) holds for the selected pairs, and even for any subset of them with error $O_J(A_*(\log U)^{-J})$ for every fixed $J$, writing that subset's cardinality instead of $A_*$ in the main term. Indeed apply the second and fourth moments of SM with the subset indicator in the coefficients, still normalizing by $A_*$. For $\beta\ge1/2$ retain the larger term from SF (3). In (3) of SM the first exponent has $(1/2-\beta)/2$ replaced by $\max(1/2-\beta,0)/2$, and the loss is at most $\xi$ in each exponent due to the cardinality bound. The original strict power margins are uniform on our range of $\beta$ and absorb $\xi$. The high-zero strips treated by the trivial inner bound need no such loss. This also works for any reduced progression modulo a fixed power of $\log U$. The prime-power bound of OW still applies since $\beta\le0.9<1$.

Use the base progression of OW modulo $M'=32Kq_0 q_1 W$. For each odd prime $p\mid N$ we wish to avoid
\[
                 \pi\equiv-1,\quad -4Ph-S-1 \pmod p .
\]
Only reduced residues matter, discarding primes dividing $N$ themselves since $\pi$ is of size $X=U^{1+\beta}$ and there are only $O(\log U)$ such primes. For the second residue the dependence on $(L,v)$ is allowed. There are at most two forbidden reduced classes, and at most one for $p=3$. For $p\le(\log U)^{10}$ use the lower sieve (4) of Packet widths with probability equal to the number of distinct forbidden reduced classes divided by $p-1$, **for each pair separately**. More explicitly, for each squarefree test modulus $d'$ from that expression, group the pairs for each forbidden class modulo $d'$ and apply OW (2) on that subset with the added class. The number of classes and moduli is bounded by a fixed power of $\log U$, so the aggregate errors are negligible. In the main terms the sieve is independent across primes for each pair. The sums of probabilities per block are bounded, the block no-divisor probabilities are uniformly positive, and the full product is $\gg(\log\log U)^{-2}$ by Mertens' estimates. This gives normalized prime weight $\gg A_*/(\varphi(M')(\log\log U)^2)$.

Larger prime divisors of $N$ remove at most
\[
            O\!\left(A_* (\log U)^2
                        ((\log U)^{-10}+U/(q_0 X))\right)
\]
by the integer count in the intervals. This is negligible since $M'\le(\log U)^3$ for large $U$. The discarded prime divisors themselves are harmless by the same bound without the first summand. This proves (1) and (2) together with the whole width input.

## 3. Special cores and shifted terms

For distinction from the binary shift coordinates call the coordinates of the inner plane $l,\gamma$, with $\gamma$ ranging over the $Q$ positions of the three small primes. Write $l=b l'$ and use a first coordinate of size $b$, the remaining ones of product $l'$. Fix $\mathcal U$ of $80a+12$ distinct elements in $\mathbb Z/b$ and put $U_0=\{(u,0):u\in\mathcal U\}$ in the $l$ coordinate. Failed rows will have $l$ coordinate in $U_0$, with arbitrary $\gamma$.

* The skew core $C_l$ may be simultaneously relabelled so every sign pattern on $U_0$ occurs in an outside column. This is the same sampling argument as in PI.
* For each $i=0,1$ let $F=g u_i$. The order $r_i+1$ has a symmetric Hadamard matrix factored as a product of symmetric ones on $F$ and $(r_i+1)/F$ by (2) and $256KW\mid r_i+1$. Indeed both factors are divisible by $g$. Normalize each to all-positive first row and column and take the negative of the full tensor product with its initial row and column deleted. This is a symmetric sign core $H_{r_i}$ with square $(r_i+1)I-J$ and row sums one, as required in OB. Relabel simultaneously so all the $|\mathcal U|Q/q_i$ selected row indices of $r_i$ have the same index in the other factor, and distinct noninitial row indices in $F$. There is room since $F\gg\mathcal L^6$ and $Q=\mathcal L^{4+o(1)}$. The outside columns at a different, noninitial index of the other factor give a full copy of these Hadamard rows up to signs. They have zero sum and Gram $F I$ with $F$ coprime to $N/4$.

These changes do not affect commutations, for the same reasons as in [Packet filling](Packet_filling.md) and SF. In sector 2 this uses $K_-'K_+'=K_-'(K_+')^\top=0$ for the binary and square coordinates where $C_l$ is used against a convolution.

Let $E_c$ be the cyclic shift on $b$ with nonzero difference $c$, and $B_c=J_b-2E_c$. In sectors 0 and 1 add the shifted terms of PI §2 on $b$, tensored with identity on the remaining $r_i$ coordinates and $C_{q_i}$ on the last, and with **identity on $R$**. This means $W$ copies of $B_c$ with $W(b-4)$ copies of the skew character core $C_b$ on the same remaining factors. The equation in OB §5 for $u_i,z_i$ then has right side $(r_i+1)\tau_i-W(b-2)^2$, as in PI. Here the counts $u_i$ are unrelated to the auxiliary primes of (2). This change is negligible in the estimates, and the extra slots cost $O(Wb)=o(v)$. In sector 3 insert the corresponding copies tensored with identity on all other coordinates before the filling of unused supports. As in PI this gives only a scalar in that sector. At the end the same diagonal calculation works.

There is one extra insertion in sector 2. In the special matching of OB §5 there are $\gg v$ full-$R$ slots on the complementary pair. In $(b-3)W$ such slots keep the terms on $K_-'$ unchanged. On $K_+'$ replace the packet on the full $P$-plane by $W$ copies using $B_c$ on the $b$ factor and $(b-4)W$ copies using $I+C_b$ on that factor. In each group of $W$ copies tensor with a full packet on the other $P/b$ coordinates, keeping the full symmetric Hadamard factor on $C$. This replacement has exactly the previous averaged Gram on this support because
\[
 B_c B_c^\top=4I+(b-4)J,\qquad
 (I+C_b)(I+C_b)^\top=(b+1)I-J,\qquad
                  4+(b-4)(b+1)=b(b-3).
\]
The second formula uses the choice $b\equiv3\bmod4$. All these signs use the same Walsh label as before. The multiplicities can be grouped into a bounded number of lists of packet types. Ordinary splitting is always done on the separate tensor factors, with
\[
                  B_c=(J_b-E_c-E_{-c})+(E_{-c}-E_c)               \tag{3}
\]
in the shifted terms.

Choose $c$ by the interpolation argument of PI §3, separately protecting every odd prime divisor $p$ of $N$. Specifically at fixed input $((u,0),\gamma)$ and output $((z,0),\gamma')$ include in a space of functions of $z$ over $\mathbb F_p$ the inner entries of all unshifted components and the constant function, as well as the deviations of $D$. In the terms involving $B_c$ retain just $J_b$. Take all possible $u,\gamma,\gamma'$. The dimension is at most $(\log N)^{O(1)}$ since the number of distinct inner matrices is $O(W)$ up to fixed factors and the other coefficients do not depend on $z$. Also include the functions for **every** output $((z,z'),\gamma')$ in sector 2 after applying $I-\widetilde\Pi$ on the outer factor. These still fit a space of polylogarithmic dimension. The $C_l$ terms are killed by that projection. Every other unshifted such component is a tensor product along $b$ and the other axes, or a sum of at most two products after taking its symmetric or skew part. In particular the factors on $b$ are identities, the character core or full packet words and their transposes, and the $J_b$ term retained in (3). Changing $z'$ only changes scalar coefficients of this fixed collection of functions. No choices here depend on $c$. Take a coordinate set giving injective restriction in each of the spaces and choose $c$ so that $\mathcal U+c,\mathcal U-c$ are disjoint from one another and from all those sets. As in PI this excludes only polylogarithmically many values, fewer than $b$. A function in any of the spaces supported on those translates must therefore vanish.

## 4. Switches and failed rows

Let $A_*$ now denote the initial partial matrix, maximal by SF. All the changes preserve its Gram and the kernel proof. In particular in sector 2 the square section and transpose still preserve the combined selected subspace. On the full space of $l$-constant fibres they commute with the projection $\widetilde\Pi$ of OB, since all the terms before the inner plane commute with this projection in sector 2. Use the switches of PI §4, with whole planes on all four Walsh positions at $((u,0),\gamma)$, reflected in $f_3$, and mixed planes on the Walsh pairs $\{0,\zeta\}$ at two such points with the same $\gamma$, using opposite signs on the pairs and $\zeta=e_1$ or $e_2$. The initial kernel has square section of the form
\[
  (I_h\otimes f_0\otimes\mathbf1_P)b_0'
  +(I_h\otimes f_1\otimes\mathbf1_P)b_1'
  +(I_h\otimes f_2\otimes\mathbf1_l\otimes I_Q)b_2'.              \tag{4}
\]
It is fixed by the orthogonal reflection product $\mathcal T$. For the surviving sign rows $A'$ of $A_*\mathcal T$ we have $\ker A_*\subseteq\ker A'$.

In each outer block the only exception to a single Walsh label and a sign at any fixed plane entry is the $D$ deviation. The only other Walsh changes across the two points of a mixed switch arise from crossing a prescribed support into the scalar filling. For fixed outer indices the tests involving $l$ are the same as in PI. There is either no restriction, equality on all $l$ indices, its complement, or for the extra $C_b$ terms in sectors 0 and 1 a change limited to the two chosen indices by the identity on $l'$. All the shifted full factors leave the label unchanged. Thus the affected rows have $l$ coordinates in $U_0$, and the transition failures come as complete Walsh quadruples independently of the actual core signs.

The binary $D$ incidence $\mathcal D$ is now $I_R$ tensored with the incidence of Power Interval, with the same zero-shift, $\ell$ and $L_0$ formula on the $2v,g,g$ indices. All other terms are disjoint in cyclic difference or in the $R$ positions from the corresponding low terms. Thus the conclusions of PI §4 on orthogonality, translated Walsh deviations and mixed triples hold, using bits $j_*+1,j_*+2$ for the middle differences and $j_*$ for the cleared witness bit. The three columns in a triple have the same index in $R$. For a fixed outer row all their incident Walsh shifts agree as in Power Interval, since the labels use tensor $W_1$ on the three designated bits. The sum modulo two of any nonempty subset of the three columns has weight greater than two. The odd subsets have the full $L_0$ neighborhoods, and the even ones differ on at least $g$ positions at cyclic difference zero by the mask bits just chosen.

As in PI use at most three mixed triples at the same three block columns, with disjoint sets of four $u$'s, a fixed common $\gamma$, one shared point per triple and directions $e_1,e_1,e_2$. Use only whole planes for the other $u$'s. For each point used for whole planes require every block row to have an incident column of $\mathcal D$ where that point is left unswitched.

## 5. Removing odd denominators

Suppose $A'$ has a perpendicular sign vector $y'$. As in PI set
\[
             x=\mathcal T y',\qquad \lambda'=A_*x/N,\qquad
                              w=x-A_*^\top\lambda' .
\]
Then $x$ is integral of squared norm $N$, $w\in\ker A_*$ and $\lambda'$ has squared norm at most one, is supported on the failed rows and has $N\lambda'$ even integral. If some odd prime $p\mid N$ occurs to positive maximal order $m'$ in its denominators, multiply the equation by $p^{m'}$ and reduce modulo $p$, giving
\[
                        0=A_*^\top\nu+\bar w                       \tag{5}
\]
with $\nu\ne0$ and $\bar w$ of the form (4) in its square section by Walsh projection. Use the unnormalized Walsh sums $\widehat\nu_{i,u}(\gamma)$ over the failed row positions at $((u,0),\gamma)$ as in PI §5. They are vectors on the $h$ outer indices. All projections in the $R$ coordinates are defined over this field since $p\nmid R$ by (1).

**The $q_i$ sums in sectors $i=0,1$.** Outside the selected set in the $r_i$ coordinates sum the projected equation over the output $q_i$ positions. As in PI the $C_{q_i}$ terms vanish and $I_{r_i}$ and the $D$ deviations do not contribute. The coefficient array $\mathcal H_i$ of $H_{r_i}\otimes J_{q_i}$ satisfies
\[
       \mathcal H_i\mathcal H_i^\top=
         (B_i+8K(\tau_i/q_i-B_i/(8K)))I=\frac{s_i}{4q_i}I.
\]
This is the OB §3 Gram calculation keeping just the corresponding low and ordinary components. Use the outside tensor columns in §3 and sum their equations against the corresponding row of the $F$-order Hadamard matrix chosen there. The residual term $\bar w$ cancels since this row sums to zero. Every selected row except the chosen one is killed by orthogonality. The remaining factor is $\pm4q_i F\mathcal H_i^\top$ acting on the $q_i$ sum of the chosen Walsh vector. It is invertible since $p\nmid Fq_i s_i$. Thus all $q_i$ fibre sums vanish.

**The selected part of sector 2.** Project its equation by $\widetilde\Pi$ on the $R$ index, with all other factors understood as identity. At output $l$ indices outside $U_0$, the $I_l$ terms and deviations vanish. The $K_+'$ terms and transposes vanish under this projection, leaving only terms with $C_l$. Their coefficient array $\mathcal V_2$ on $hQ$ positions satisfies
\[
              \mathcal V_2\mathcal V_2^\top=8KQA\,\widetilde\Pi .
\]
This is (4) of OB with the fixed $C_l$ and Walsh factors taken out, using all $K_-'$ terms. Compare two outside columns of $C_l$ differing at just one of the selected rows, with all output $\gamma'$ allowed. The residual cancels by (4) here, so
\[
                      8\mathcal V_2^\top\widehat\nu_{2,u}=0 .
\]
Since $A=h/(32K)$ is coprime to $p$ by (1), this implies $\widetilde\Pi\widehat\nu_{2,u}=0$ for every $u$.

**Shifted terms.** Use (5) at output positions $((z,0),\gamma')$. As in PI §5 separate contributions in the interpolation space from the sparse terms in (3). They vanish separately. At $u+c,u-c$ only the designated input $u$ contributes to the sparse part. Add these two equations to cancel the skew first-factor part and keep $-2$ times the coefficient of the symmetric first-factor part, for every output block and $\gamma'$. In sectors 0 and 1 this gives
\[
                   -8(\mathcal J_i^\top\otimes D_i^\top)
                               \widehat\nu_{i,u}=0,\qquad
                D_i=I_{Q/q_i}\otimes C_{q_i},\qquad
                   \mathcal J_i\mathcal J_i^\top=8KW I_h .
\]
Here and below the coefficient identities follow by retaining just the specified factors in the signed-commutation rule of OB. The zero $q_i$ sums and $C_{q_i} C_{q_i}^\top=q_i I-J$ imply $\widehat\nu_{i,u}=0$. In sector 3 the same calculation with $D_3=I_Q$ gives zero immediately.

In sector 2 first apply $I-\widetilde\Pi$ on the outer factor and vary the output position over $((z,z'),\gamma')$ with **all** $z'$ as permitted by §3. Write $\iota$ for the embedding supported on $l'$-index zero. The counterpart of the last display is
\[
            -8\mathcal J_2^\top\iota\widehat\nu_{2,u}=0,\qquad
       \mathcal J_2\mathcal J_2^\top
                   =8KW R(l/b)Q(I-\widetilde\Pi) .
\]
Indeed $\mathcal J_2$ includes all plane factors except $b$ in the $W$ terms having the symmetric first part of (3). The common outer mask $K_+'$ and full $C$ factor give $R(I-\widetilde\Pi)$ by SF, and the full packet on the remaining plane gives $(l/b)Q$ on average. Projection has no further effect on these terms. All scalar factors are nonzero modulo $p$. Thus $(I-\widetilde\Pi)\widehat\nu_{2,u}=0$ as well.

By Walsh inversion $\nu=0$, a contradiction. Hence no odd denominator occurs in $\lambda'$, and $2\lambda'$ is integral since $N\equiv4\bmod8$ and $N\lambda'$ is even.

## 6. The full fibre action and parity

The coefficients in (4) for $w$ are dyadic, by Walsh projection at one point. They are in fact integral. For $i=0,1$ this follows from
\[
     -M_i b_i'=P_i w_{\mathrm{tail},i}
                 =P_i x_{\mathrm{tail},i}-s_i V_i^\top\lambda'
\]
since the right side is even integral and $M_i/2$ is invertible modulo two as in OB §6.

In sector 2 use the **entire** $l$-constant fibre space,
\[
              V=I_h\otimes f_2\otimes\mathbf1_l\otimes I_Q,
                           \qquad S_* V=V M_2
\]
where $S_*$ is the square section of $A_*$. This action is defined by §4. Every component except the deviations of $D$ carries a factor four on the Walsh positions, with integral action after this factor is removed because a constant input in the $l$ index has constant integral output there. The deviations are $-2$ times signed translations in the Walsh positions. Hence $M_2$ is even integral with
\[
                      M_2/2\equiv\mathcal D\otimes I_Q\bmod2 ,
\]
up to ordering of indices. For a selected orthogonal sign column $\alpha$ of SF write $V_\alpha=V T_\alpha$, with $T_\alpha$ the corresponding integral embedding. The tail has order $\lambda=Qh/R_0$, a multiple of four. Therefore
\[
  -M_2 b_2'=\sum_\alpha T_\alpha P_\alpha w_{\mathrm{tail},\alpha}
     =\sum_\alpha T_\alpha
       (P_\alpha x_{\mathrm{tail},\alpha}-\lambda V_\alpha^\top\lambda')
\]
is even integral, implying the assertion also for $b_2'$ by invertibility modulo two.

The remaining argument is that of PI §6. For clarity put $\mu=2\lambda'\bmod2$. At fixed $\rho=((u,0),\gamma)$ and output block $j$ the even-entry indicator of $x$ is
\[
     Z_{j,\rho}(t')=\alpha_{j,\rho}(t')
          +\sum_{i:\mathcal D_{ij}=1}\mu(i,t'+\delta_{ij} e_1,\rho)
          \quad (t'\in\mathbb F_2^2).
\]
The sum comes from the deviations of $D$, using the shifts $\delta_{ij}$ of §4. Here $\alpha_{j,\rho}$ is affine, since subtracting a constant value from the regular part (a sum of half-integral multiples of Walsh characters) makes the differences integral linear functions modulo two. Each $Z$ has even weight by the allowed planes, and $\alpha$ does too. Summing over $t'$ and inverting $\mathcal D^\top$ shows each input pattern of $\mu$ has even weight. Now $\alpha$ is constant by integrality in (4) and the common Walsh label in the regular part at each input. All even-weight patterns on four Walsh positions are affine, so each linear part of $Z$ is $\mathcal D^\top$ applied to the corresponding one of $\mu$. The latter has weight at most two over the input blocks since each nonzero linear part requires two odd entries and $\|2\lambda'\|^2\le4$. The former is supported on the three mixed columns. Its inverse image is a sum of these columns of $\mathcal D$, hence zero by §4.

Thus $\mu$ is constant on each Walsh quadruple. If it is nonzero, a unique quadruple has entries $\pm1$ in $2\lambda'$ and every other entry is zero. The regular part of the resulting half-sum has constant parity throughout the square section since the product of the four regular entries at any column is $+1$ before the combination. The residual (4) has constant parity on the Walsh and $l$ indices in each block column for each fixed $\gamma$. By comparison with unswitched positions outside $U_0$ the even-entry indicator is exactly the pattern of the deviations. At every neighbor in $\mathcal D$ of the unique input block row, all four positions at the point of the quadruple must be even. For mixed points this is impossible, and for whole points there is a required unswitched neighbor. Thus $\mu=0$.

If $\lambda'=0$, then $x=w$ has constant parity on each of the same fibres, and is odd there by comparison with an unswitched coordinate. Its norm implies it is a sign vector, contradicting SF. Otherwise $\lambda'$ is a signed unit vector. The norm identity forces $x$ to be a failed row up to sign, impossible because $\mathcal T x=y'$ is a sign vector. This proves maximality of $A'$.

## 7. Exact count

Each mixed triple deletes the same odd number $D_{\rm odd}\le16Qh$ of rows. The upper bound uses the restriction to four values of $u$. The non-$D$ transitions are independent of the distinct values by §4 and contribute a multiple of four. They cannot coincide with $D$-failures from these columns by the common cyclic and $R$ indices. In the $D$-part each single switch deletes $4d$ rows. Pairwise intersections are even by agreement of the shifts and binary orthogonality. In the triple intersection the three designated middle indices each contribute $r_0$ neighbors at cyclic difference zero, since both other middle differences are in the support for the set bits of $c$. All other contributions are even as in PI §7. Each common neighbor gives a single common Walsh position in the three pairs, proving oddness.

The number sought in one slot is
\[
                      D_*=a(4Ph)-m=a(Ny-s_0-s_1-S).
\]
Since $P/U\in[1,1.01]$, $h\sim N/(4P)$, $U=32Q/y$ and $S\le Qh$, it lies in $[100aQh,150aQh]$. Use zero to three mixed triples to attain the required residue modulo four, leaving a target in units of four in $[13Qh,38aQh]$. There are $80aQ$ points for whole switches. Forbid columns with both binary indices zero. In the $L_0$ list each block row has both forbidden and allowed neighbors at its own $R$ index, so each point can cover $h$ rows in units of four.

At one point use the two templates of PI §7, within single $R$ components. One allowed column covers $d$ block rows, and two differing at bit zero of their last index cover $d+1+4\ell g\le2d$. These counts are coprime. Reserve $4d$ copies of each, with disjoint covered neighborhoods. Indeed translating the cyclic and binary indices and choosing the $R$ index gives $h$ possible placements at each step, of which at most $2h/K+O(d^3)=o(h)$ are excluded by forbidden columns and previous neighborhoods. The subset sums cover $[2d^2,2d^2+d]$ by taking up to $d-1$ copies of the second count for the desired residue modulo $d$ and using the first count for the rest. At all other points add allowed switches one at a time, stopping immediately before exceeding the target minus $2d^2$. The full capacity exceeds this amount and the steps are at most $d$, so finish exactly with the reserved copies. All counts at different points and triples are disjoint.

Stack the tensor products of one Sylvester row of order $a$ with $A'$ and the other rows with $A_*$. This gives $m$ orthogonal rows of width $n$. Every perpendicular sign vector would have all its Sylvester transforms of blocks in $\ker A'$ by kernel inclusion in §4. Inversion would give a sign block in $\ker A'$, which is impossible. This proves the theorem.
