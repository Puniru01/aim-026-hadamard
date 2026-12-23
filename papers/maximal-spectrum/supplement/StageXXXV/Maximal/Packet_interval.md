# Prescribing all maximal sizes with the packet construction


**Theorem.** For each fixed $\epsilon>0$ and all sufficiently large $n$ divisible by four, every integer
\[
      C\frac{\log\log n}{\log\log\log n}\le m\le n-n^{38/59+\epsilon}
\]
occurs as the number of rows of a maximal partial Hadamard matrix of width $n$. The lower endpoint is inherited from [Stage XXXIV](../../StageXXXIV/Maximum/Reciprocal_spacing.md).

We use the notation and construction of [Packet filling](Packet_filling.md), abbreviated PF. The switches and the final parity argument come from [Power Interval](../../StageXXXIV/General/Power_Interval.tex), abbreviated PI. One difficulty is distinguishing rows in a large number of different circulant packet components. We insert two opposite shifts on a large prime coordinate. The shifts are chosen away from a set of interpolation columns, separately certified for every odd prime dividing the width. They isolate the needed coefficients without imposing a pattern condition on the packet words.

## 1. Parameters and coprimality

It suffices to work with
\[
             n^{-21/59+\epsilon}\le y=1-m/n\le n^{-13/37}.
\]
Use the large-two-part case of [Cubic Interval](../../StageXXXIV/General/Cubic_Interval.tex) when applicable, so in the remaining case $n=aN$ with $N\equiv4\bmod8$ and $a$ a power of two. By the reduction in the opening of PI we have $a=(\log N)^{o(1)}$ in this remaining case.

In [Packet widths](Packet_widths.md), abbreviated PW, we may take uniformly any
\[
                     0.14\le\theta\le4/21-\eta
\]
for a fixed $\eta>0$. All its bounds have fixed slack on this compact range, with the upper endpoint controlling the lower sieve. Use $q$ in $[(\log N)^{1.2},2(\log N)^{1.2}]$ and $t$ in $[(\log N)^{0.1},2(\log N)^{0.1}]$ with the same congruences as in PW. Require $q\nmid N$, possible by Siegel–Walfisz since the number of candidate primes is larger than $\log N$. Now take
\[
                        U=32Q/y,\qquad \theta=3-\log N/\log U.
\]
These scales lie in the asserted range for sufficiently small fixed $\eta$ depending on $\epsilon$ and $a=n^{o(1)}$. The fixed bound $z$ for the number of prime factors, and the packet and bit parameters of PF, can thus be fixed before the primes. The quantity $KW$ can be required smaller than every fixed iterated logarithm of $N$.

Use the following changes of the low masks to obtain the precise binary incidence properties in PI. In (2) of PF use the digit mask $c=48+(a_0\bmod8)$ of PI, where $N/4=g a_0+r_0$. Take the long runs for $c_0,c_1$ above bit 5 and solve for $\ell$ as in PF. Then increase $d_*$ by $4K L_0$ with $L_0$ a positive multiple of $8W$, choosing
\[
                         \gcd(d_*,1+4\ell g)=1 .
\]
This costs only a fixed power of $g,W$ by the elementary avoidance argument of PI. Use an extra ordinary list of length $L_0$ with block $D$. Thus (2) of PF now has $2+4\ell+4L_0$ in the sum, and all its congruences hold. The bit runs for anticommuting labels avoid bits 4 and 5.

### The prime sieve

We can additionally require
\[
                \gcd(s_0s_1 S,N/4)=1 .                              \tag{1}
\]
Here are the details for $s_0=\pi+1$. For odd squarefree $b$ composed of primes dividing $N$ and $b\le(\log U)^C$, add $\pi\equiv-1\bmod b$ to the progression in PW. This gives a reduced class modulo $Db$, $D=32KqW$. For the **same** set of denominators of cardinality $A$ in PW (5), the prime sum with log weights and the normalization in its §2 is
\[
        \frac{V(1)A}{\varphi(D)\varphi(b)}
                   +O_{B,C}(A(\log U)^{-B})                         \tag{2}
\]
for every fixed $B,C$. In fact the argument in PW for the prime sum applies with any fixed polylogarithmic conductor. Finite Fourier expansion of the character, the local zero count and the conductor terms in the tail of the series only cost fixed logarithmic powers, including in the detector of [Almost 5/9](../../StageXXXIV/Maximum/Almost_5_9.md). For a possible exceptional real zero use [Siegel's theorem](https://publications.ias.edu/sites/default/files/lecYW.pdf#page=64) with exponent sufficiently small in terms of $C$. The gap from one then exceeds $(\log U)^{-1/3}$ for all large $U$. All errors used there save every logarithmic power.

Sift out the prime divisors of $N/4$ up to $(\log U)^8$ in (2), using (4) of PW with probabilities $1/(p-1)$ in place of $1/p$. The reciprocal sums on its blocks are still bounded, each block has no-divisor probability bounded below since the primes are odd, and the full product is $\gg1/\log\log U$. The required divisors $b$ are bounded by a fixed power of $\log U$. This leaves normalized weight $\gg A/(\varphi(D)\log\log U)$. The larger prime divisors of $N$ remove at most
\[
       O\left(A(\log U)^2\big((\log U)^{-8}+U/(q X)\big)\right)
\]
by simply counting integers in the short intervals and using $O(\log U)$ prime divisors. This is negligible since $D\le(\log U)^{1.3}$ for large $U$. Hence $s_0$ can be chosen as claimed.

Finally vary $s_1$ in its interval in PF with step $32KqW$. Each odd prime dividing $N$ rules out at most two residues of the step index, to keep both $s_1$ and $S=N-4Ph-s_0-s_1$ nonzero modulo that prime. Inclusion-exclusion as in PI costs $N^{o(1)}$ steps and the available length grows by a fixed power. This proves (1).

## 2. Inserting two shifts

Use a prime coordinate $b$ of $l$ as supplied by the lower sieve of PW, so $b\gg U^\alpha$ for fixed $\alpha>0$. Write $l=b l'$, with the other coordinates of $l$ grouped as $l'$. The core plane of PF now has coordinates
\[
            (u,u',v,w)\quad\text{of sizes } b,l',t,q .
\]
To avoid confusion with Walsh positions, we will group the last two entries as $\gamma$ of size $Q$. Denote by $E_c$ the circulant shift on the first coordinate with support at difference $c\ne0$ modulo $b$. The matrix
\[
                     B_c=J_b-2E_c
\]
is a full sign matrix with $B_c B_c^\top=4I+(b-4)J_b$. Together with $b-4$ copies of the character core $C_b$ its total Gram is $(b-2)^2 I_b$.

In each of sectors 0 and 1 insert $W$ copies of this combination tensored with $I_{l'}\otimes I_t\otimes C_q$. Accordingly in PF §4 choose $u_i,z_i$ by dividing
\[
                   (r+1)\tau_i-W(b-2)^2
\]
instead of $(r+1)\tau_i$ by $r$ in multiples of $W$. This remains positive with the same asymptotic size since $Wb^2=o(rA)$. The cost is $O(Wb)=o(A)$ slots in each sector. In sector 3 insert $W$ copies with factor $I_{l'}\otimes I_Q$ before the filling step. This contributes only a scalar and likewise costs $o(A)$. The complements are filled just as in PF. Use the same $c$ throughout. All the commuting conditions still hold. We reserve separate lists for these shifted terms even if some unshifted component has the same support.

These changes have no effect on the estimates in PF and preserve (5) there. In particular the square array enlarged by tails, denoted by $A_*$, is maximal. We have two kinds of dependence on the choice of $c$ in each shifted list, since
\[
       B_c=(J_b-E_c-E_{-c})+(E_{-c}-E_c).                          \tag{3}
\]
The two summands have disjoint supports and **the same Walsh label**. All choices of supports for the other lists, and of signed components filling the complements, are independent of $c$. We choose $c$ below.

## 3. Selected positions and tests on the two cores

Choose a subset $\mathcal U$ of $80a+12$ points of the first coordinate. In the $l$ coordinate of PF let $U_0$ consist of $(u,0)$ for $u\in\mathcal U$. We will allow failed rows only at these $l$ coordinates, with $\gamma$ unrestricted. The skew core $C_l$ and symmetric core $H_r$ may be relabelled by arbitrary simultaneous row and column permutations. They have the following pattern properties after relabelling.

* For $C_l$ every sign pattern on $U_0$ is attained by some column outside $U_0$.
* For $H_r$ every sign pattern on $U_0\times[1,t]$ is attained by a column outside that set, using any indexing for the $t$ coordinate.

For the first assertion use the argument under “Selecting points” of PI on $80a+12$ random rows. For the second let $k_0=|\mathcal U|t=o(\log r)$. Take $k_0$ independent uniform rows. For any prescribed pattern the expected number of matching columns is $r2^{-k_0}(1+o(1))$. For two different columns the probability in one row of both having a prescribed sign $\delta$ is $(r-1+2\delta)/(4r)\le((r+\delta)/(2r))^2$, by their inner product $-1$ and column sums one. The variance is therefore at most the expectation. By Chebyshev and a union bound every pattern has more than $k_0$ matches with positive probability. This forces distinct rows and permits an outside match. Relabelling preserves all commutations in PF, since the full $r$ packet in sectors 0 and 1 has factor $C_q$ annihilating $J_q$ and the other components involving the coordinates of $r$ have factor $I_r$ or, after §2 above, again $C_q$.

### Choice of the shift

Fix an odd prime $p_0\mid N$. In the $b$-dimensional space of functions of the output coordinate $z$ over $\mathbb F_{p_0}$ form the following subspace $\mathcal B$. Include constants and the functions from every unshifted component of the square array, from each selected input point $((u,0),\gamma)$ to an output point $((z,0),\gamma')$. Use all $\gamma,\gamma'$. Include the $D$ deviations. In the shifted lists include only the $J_b$ part of (3). It suffices to use the inner matrices since the remaining factors on the block indices do not depend on $z$. Thus
\[
                      \dim\mathcal B\ll_{\epsilon} W|\mathcal U|Q^2+1
                                        \le(\log N)^{O(1)} .
\]
This subspace is independent of $c$. Choose a set of $\dim\mathcal B$ coordinates on which restriction is injective, by row reduction. Do this for each odd prime divisor of $N$. Choose $c$ so the translates $\mathcal U+c$ and $\mathcal U-c$ are disjoint from one another and from every chosen coordinate set. There are only $(\log N)^{O(1)}$ forbidden values, since there are $O(\log N)$ prime divisors and two is a unit modulo $b$. For this $c$, a function in any of these subspaces supported on the two translates is zero.

## 4. Switches and their failures

Retain the outer binary incidence $\mathcal D$ of the blocks $\pm D,\pm RD$, where $R$ translates the Walsh position by its low bit $e_1$. In the notation of the paragraphs “Switches” and “Binary incidence and mixed triples” in PI, our parameters are $d=d_*,r=r_0,L=L_0$. The masks there give the same incidence formula and the same agreement of shift indicators $\delta_{ij}$ for a fixed row $i$ when only bits 4 and 5 in the middle index of the block column $j$ change. This does not use the inner order of the blocks. In particular $\mathcal D$ is orthogonal over $\mathbb F_2$, of degree $d_*$, and any nonempty binary sum of the three indicated columns in PI has weight greater than two.

In block columns of the square section specify disjoint four-column planes. As in PI act by $I_4-ff^\top/2$ on each plane. The choices are as follows.

* A whole plane consists of the four Walsh positions at one point $((u,0),\gamma)$ with $u\in\mathcal U$. Take $f=f_3$.
* A mixed plane uses the Walsh pair $\{0,\xi\}$, with $\xi=e_1$ or $e_2$, at each of $((u,0),\gamma),((u',0),\gamma)$ with different $u,u'\in\mathcal U$ and **the same** $\gamma$. Take $f$ positive on the first pair and negative on the second.

Let $\mathcal T$ be the resulting orthogonal involution, fixing other columns and tails, and let $A'$ be the surviving sign rows of $A_*\mathcal T$. The restrictions of every element of $\ker A_*$ are perpendicular to $f$ in both cases. Indeed its square section is
\[
                  \sum_{j=0}^2 (I_h\otimes V_j)b_j
\]
by PF §6, with coefficient of $f_2$ constant throughout each $l$ fibre. Thus $\ker A_*\subseteq\ker A'$.

A row fails at a plane just when it has an odd number of negatives there. In a $D$ block this deletes the positions of the plane translated on the row side by $\delta_{ij}e_1$, as the single deviation flips one sign. All other blocks have a single Walsh label at each core entry. A whole switch preserves every such row. A mixed switch fails only if these two labels on the two pairs differ, in which case the test depends only on the labels and $\xi$, independently of the row Walsh position. Thus deletions there come in groups of four.

In such a transition the $l$ coordinate of the row equals $(u,0)$ or $(u',0)$. To see this, the non-$D$ low blocks have a uniform label, and so do the slots entirely filled in sector 3. In the other slots a change is possible only between a prescribed product support and its complement filled in sector 3. In PF §4 the supports involving a restriction on the first coordinate of $l$ use equality of the whole $l$ coordinate, its complement, or equality of $r$. In §2 above the full $B_c$ has no restriction on the first coordinate, while $C_b\otimes I_{l'}$ changes support only when the row has the common remaining coordinates and agrees in its first coordinate with one of the two points. Splitting symmetric and skew parts keeps the Walsh label. Transitions are therefore independent of the values of $u,u'$ once distinctness and the described equalities are fixed. We allow every $\gamma$ on the row side.

Reserve at most three disjoint sets of four $u$'s for mixed triples. In each use exactly the three block columns of PI with common first and last indices, and middle indices
\[
           \beta,\quad \beta+\varepsilon_5,\quad
                  \beta+\varepsilon_5+\varepsilon_4 .
\]
Use one common $\gamma$ for all mixed switches. Pair the first $u$ in the set with each of the three others, with directions $e_1,e_1,e_2$, respectively. Other $u$'s can use only whole switches. Require for each whole point, including each choice of $\gamma$, that each block row have some incident block column where the point is unswitched.

## 5. Eliminating odd denominators

Suppose there is a sign vector $y'$ perpendicular to $A'$. Put
\[
               x=\mathcal T y',\qquad \lambda=A_*x/N,\qquad
                              v=x-A_*^\top\lambda .
\]
Here $x$ is integral with squared norm $N$, $\|\lambda\|\le1$, and $v\in\ker A_*$. On each switched plane $x$ consists either of signs or of even entries. Therefore $N\lambda$ is even. Also $\lambda$ is supported on failed rows, in particular at $l$ coordinates in $U_0$.

Fix an odd prime $p_0\mid N$. If the largest power of $p_0$ in a reduced denominator of $\lambda$ is $p_0^m$ with $m>0$, multiply the expansion of $x$ by $p_0^m$ and reduce modulo $p_0$. Write $\nu=p_0^m\lambda\bmod p_0$, which is nonzero. We have
\[
                 0=A_*^\top\nu+\bar v,\qquad
                   \bar v=p_0^m v\bmod p_0 .                       \tag{4}
\]
The square section of $\bar v$ still has the shape in §4, as all the coefficients there can be extracted by Walsh projection at a single point, dividing only by four. For $u\in\mathcal U$ write $\widehat\nu_{i,u}(\gamma)$ for the $h$-vector of unnormalized Walsh sums over the four row positions against $f_i$ at $((u,0),\gamma)$. Use the analogous projection of the square section of (4) on its column side. A signed component with factor $F_i$ contributes four times the transpose action of its remaining factors on these vectors, the signs from $R$ being included in the block coefficients. A $D$ deviation contributes only at its own core point. In the following coefficient Gram calculations we use the component rule of [Unequal Cores](../../StageXXXIV/General/Unequal_Cores.tex), “Skew parts in a sign block”, with omitted terms set to zero.

**Sector 2.** Outside $U_0$ in the output $l$ coordinate only terms with factor $C_l$ contribute to the projected square-array action. Write the sum of those actions before transposition, apart from $F_2$, as $C_l$ tensored in the appropriate order with a matrix $\mathcal V_2$ on $hQ$ positions. Then
\[
              \mathcal V_2\mathcal V_2^\top
                  =8K(Qu_2+z_2)I=8K\tau_2 I .
\]
Indeed retaining just these components in the Young calculation gives the stated identity tensored with the nonzero factors $F_2 F_2^\top,C_l C_l^\top$, by the packet identity. Compare two columns of $C_l$ outside $U_0$ realizing patterns differing only at $(u,0)$. The $\bar v$ terms cancel for each output $\gamma'$, giving
\[
                        8\mathcal V_2^\top\widehat\nu_{2,u}=0
\]
with the vector grouped over all $\gamma$. Since $32K\tau_2=S$ is coprime to $p_0$, all $\widehat\nu_{2,u}$ vanish.

**The sums on the $q$ fibres in sectors 0 and 1.** Fix an output $r$ coordinate outside $U_0\times[1,t]$ and sum the projected equation over the output $q$ coordinate. The terms with $C_q$ have zero sum and those with $I_r$ vanish by the choice of output. Only the $H_r\otimes J_q$ terms remain besides $\bar v$. Their signed coefficient matrix $\mathcal H_i$ on the $h$ positions satisfies
\[
       \mathcal H_i\mathcal H_i^\top
            =\big[B_i+8K(\tau_i/q-B_i/(8K))\big]I
            =\frac{s_i}{4q}I .
\]
This includes the low mask coefficient, using the low and ordinary block identity with only the $H_r\otimes J_q$ terms retained. Compare two columns of $H_r$ realizing patterns differing only at $((u,0),v_0)$ with $v_0$ in the $t$ coordinate. We obtain
\[
         8q\mathcal H_i^\top\sum_{w=1}^q\widehat\nu_{i,u}(v_0,w)=0 .
\]
Since $p_0\nmid q s_i$, every displayed fibre sum is zero.

**The shifted terms in sectors 0, 1 and 3.** In one of these sectors fix the output $\gamma'$ and the output block column. Let its $l$ coordinate run through $(z,0)$. The right side of (4) after projection is the sum of a function in $\mathcal B$ of §3 and a function supported on $(\mathcal U+c)\cup(\mathcal U-c)$. In particular $\bar v$ supplies at most a constant. The choice of $c$ forces both functions to vanish separately. At $u+c$ and $u-c$ only the selected input $u$ contributes to the sparse part. Add those two equations. In (3) the contributions of $E_{-c}-E_c$ cancel, while the $-E_c-E_{-c}$ part has common coefficient, with sum $-2$. Thus, using all output block columns and $\gamma'$, we have
\[
                -8(\mathcal J_i^\top\otimes D_i^\top)
                           \widehat\nu_{i,u}=0,\qquad
     D_0=D_1=I_t\otimes C_q,\qquad D_3=I_Q .
\]
Here $\mathcal J_i$ is the signed coefficient of the component having **symmetric first factor** $J_b-E_c-E_{-c}$, including its list signs. That component can be skew as a whole. Retaining just this component over the $W$ copies gives $\mathcal J_i\mathcal J_i^\top=8KW I$ by the same Gram calculation. Its transpose is invertible in our field. This kills all of sector 3. In sectors 0 and 1 use $C_q C_q^\top=qI-J$, the zero fibre sums proved above, and $p_0\nmid q$. This kills both remaining sectors.

Walsh inversion now contradicts $\nu\ne0$. Hence there are no odd denominators. As $N\equiv4\bmod8$ and $N\lambda$ is even, $2\lambda$ is integral.

## 6. Parity and maximality

Write the square section of $v$ in the form of §4 with coefficients $b_j$, dyadic by projection. Use $s_2=S$ and the matrices $M_j$ of PF §6. We have
\[
     -M_j b_j=P_j v_{\mathrm{tail},j}
       =P_j x_{\mathrm{tail},j}-s_j(I_h\otimes V_j^\top)\lambda .
\]
The last expression is even integral since the tails of $x$ are signs, $4\mid s_j$ and $2\lambda$ is integral. Invertibility of $M_j/2$ modulo two therefore makes the $b_j$ integral.

We give the parity argument of PI, keeping track of the extra fibre coordinate. Put $\mu=2\lambda\bmod2$. Fix a point $\rho=((u,0),\gamma)$ with $u\in\mathcal U$, whether switched or not. The binary indicator of even entries of $x$ in block column $j$ at this point has the form
\[
 Z_{j,\rho}(w)=\alpha_{j,\rho}(w)+
             \sum_{i:\mathcal D_{ij}=1}
                   \mu(i,w+\delta_{ij}e_1,\rho) .                   \tag{5}
\]
Here $w$ denotes the Walsh position. The sum comes from the $D$ deviations. The term $\alpha$ is affine since the rest, before reduction modulo two, consists of half-integral multiples of Walsh characters summing to integers, together with the constant change from parity to the even-entry indicator. Subtracting the value at zero makes each half-character integral and linear modulo two.

Each $Z$ has even weight, as does $\alpha$. Summing (5) over $w$ and using invertibility of $\mathcal D$ modulo two shows each row pattern of $\mu$ has even weight. Now $\alpha$ is constant, since the four rows at each input point use one Walsh label after the deviations are removed, and their combined coefficient is integral by even weight. The coefficients of $v$ are integral too. All even-weight functions on four Walsh positions are affine, with translations preserving their linear parts. For each linear coefficient, (5) thus acts by $\mathcal D^\top$ on the input. That input has weight at most two since each nonzero pattern with linear part needs at least two odd entries and $\|2\lambda\|^2\le4$. The output is supported on the three possible mixed columns. Its inverse image under $\mathcal D^\top$ is the corresponding sum of columns of $\mathcal D$. By the weight bound in §4 the output must be zero.

Every row pattern of $\mu$ is therefore constant. If $\mu\ne0$, precisely one quadruple in a block row $i$ at a point $\rho$ has entries $\pm1$ in $2\lambda$ and all other entries vanish. The regular part of this half-sum has constant parity throughout the square section because the four row entries at each column have product $+1$ after removing deviations. The parity of $v$ is constant throughout the Walsh and $l$ positions in each block column **for each fixed $\gamma$**. Compare with an unswitched $l$ value outside $U_0$ at the same $\gamma$. This shows that the even-entry indicator in that fibre is exactly the pattern of the deviations. At each neighbor of row $i$ all four positions at $\rho$ would have to be even. This is impossible at mixed points, and at whole points a neighbor is left unswitched by requirement. Hence $\mu=0$.

Finally $\lambda$ is integral of squared norm at most one. If zero, $x=v$ has constant parity as above and is odd everywhere by comparison with unswitched positions. It is a sign vector in $\ker A_*$, impossible by PF. If nonzero, $x$ must equal a failed row up to sign by the norm identity, contradicting that $\mathcal T x=y'$ is a sign vector. Thus $A'$ is maximal.

## 7. Counts

Every mixed triple deletes the same odd number $D_{\rm odd}\le16Qh$ of rows. The bound follows from confinement to four selected $u$'s, with $Q$ possible last coordinates. The transition failures occur only in ordinary lists with cyclic difference support disjoint from $\mathcal D$ for these three columns, since they have identical cyclic index. Their joint contribution is a multiple of four, independent of the chosen distinct $u$'s by §4. The $D$-failures occur only at the fixed $\gamma$ of the switches. The count there is odd by the inclusion-exclusion calculation in PI, “Prescribing the number of rows”. Indeed singles give $4d_*$ each and pairwise intersections are even by agreement of the shifts and binary orthogonality. In the triple intersection of the neighborhoods the three designated middle indices each give $r_0$ neighbors at cyclic difference zero, while all other contributions are even. Each such common neighbor gives one common Walsh position at the shared point.

We seek
\[
                 D_*=a(4Ph)-m=a(Ny-s_0-s_1-S)
\]
deletions in one slot. Because $U=32Q/y$, $P/U\in[1,1.005]$ as in PW and $h\sim N/(4P)$, we have
\[
                     100aQh\le D_*\le150aQh .
\]
Use zero to three mixed triples to reach the required residue modulo four. The remaining target in units of four lies in $[13Qh,38aQh]$. There are $80aQ$ distinct points available for whole switches. At each point the count in units of four is the union size of the selected neighborhoods of $\mathcal D$. Forbid block columns whose two binary indices are zero. Then the full list of length $L_0$ gives both a forbidden and an allowed neighbor at every block row. Thus capacity per point is $h$.

At one point reserve the disjoint translates of templates from PI, with counts $d_*$ and $d_*+1+4\ell g\le2d_*$. There is room for $4d_*$ copies of each by $2h/K+O(d_*^3)=o(h)$, and their subset sums cover $[2d_*^2,2d_*^2+d_*]$ by coprimality. At the other $80aQ-1$ points add allowed whole switches one at a time up to the last total at most the target minus $2d_*^2$. Each step is at most $d_*$ and capacity exceeds the target. Finish with the reserved templates. Deletions at distinct whole points and at different mixed triples are disjoint. This gives the exact required count with all the conditions of §4.

Tensor one row of the Sylvester matrix of order $a$ with $A'$ and each other row with $A_*$, stacking the results. The width is $n$ and the number of rows is $m$. For any perpendicular sign vector, applying the Sylvester matrix on the $a$ blocks would give vectors all in $\ker A'$ by kernel inclusion. Inverting shows each sign block itself belongs to $\ker A'$, a contradiction. This proves the theorem, subject to the same construction and analytic inputs as PF, PW and the preceding interval results.
