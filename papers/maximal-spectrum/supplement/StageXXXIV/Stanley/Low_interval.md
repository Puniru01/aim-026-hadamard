# Prescribing all small row counts down to the optimal worst-case scale


**Theorem.** For absolute $C,D$, if $4\mid n$, $p$ is a sufficiently large prime not dividing $n$, and
\[
             m\ge C\frac{\log p}{\log\log p},\qquad
             n\ge C m^{20}p^D ,
\]
there exists a maximal partial Hadamard matrix of width $n$ with exactly $m$ rows. Over $\mathbb F_p$ the row span contains the indicator of the first $p-2$ coordinates.

For $m\ge C_0\log p$ this follows from the [prescribed-count theorem](../General/Prescribed_Row_Counts.tex). We prove the missing range, including odd counts, by adapting [the worst-case theorem](Worst_case.md). The idea of extending the chain of auxiliary groups is due to the general branch. A parity issue in the projection is resolved using a copy of the large input $A$.

**Consequence.** For all sufficiently large $n$ divisible by four, every integer $m$ from $C'\log\log n/\log\log\log n$ to $n^{1/21}$ occurs. Choose a prime $p\in[(\log n)/2,2\log n]$ not dividing $n$ by the prime number theorem. The lower order of magnitude cannot be reduced in a uniform guarantee for all such $n$, by the [lattice lower bound](Small_maximal_arrays.md). The conclusion joins any interval for the same widths beginning at a fixed multiple of $\log\log n$.

## Adding groups and choosing an origin

We use all definitions of [the main proof](Worst_case.md), the [integer presentation](Radix_presentation.md) and [the covariance lemma](Radix_covariance.md). In particular $g$ counts groups, $h=4V$, $t=h/2$, $r=p-2$ and $d=n/2$. Write $P_0 A+s=p$, where $P_0,A$ are odd, $s$ is even and $0<s<2P_0$. Distinguish $A$ here from the first component of (3) in the main proof.

Take $g=\lfloor m/h\rfloor$, $\delta=m-hg<h$, and assign sizes $h_i=h$ or $h+1$, with $\delta$ of the larger size. All new positions are copies of the auxiliary weights $x_0=1$ and $A$, attached in separate copying chains at the bottom. We have $g=O(\log p)=O(l^2)$. Increasing the lower-end constant $C$ guarantees room for the entire original presentation, at least $P_0+s+h+2$ new groups of each kind, and all groups of larger size among these copies. This uses $l=\Theta(\log p/\log\log p)$.

Write $D_h=\operatorname{diag}(h_i)$. Tune the token choices to achieve
\[
                    z^\top D_h z\equiv nr\pmod{p^2}.
\]
Only groups of size $h$ occur in the tuning operations, so the changes are the same as before. The baseline now includes the new copies with their actual sizes.

Use half group sums $a$ as shapes. They satisfy $2a_i\equiv h_i\bmod2$. Choose a half-integral origin $a_0$ supported on new copies, with $P a_0=0$, $\|a_0\|_\infty\le1$ and $z^\top(2a_0)\equiv0\bmod p$.

* For each pair of odd-sized groups take two new copies of 1 with entries $1/2,-1/2$ of $a_0$.
* If a final odd-sized group remains, take one new copy of $A$ with entry $1/2$, together with $(P_0-1)/2$ distinct even-sized copies of $A$ and $s/2$ even-sized copies of 1 each with entry one. Their total actual weight paired with $2a_0$ is $P_0 A+s=p$. Their total formal weight is zero by the definition $P(A)=-s e_0/(P_0 K)$ on the lower rows, with $P(1)=e_0/K$ there.

All other entries are zero. This is why the odd last group is assigned to $A$. The ordinary shapes with the desired congruence form exactly $a_0+\Lambda$.

Appending the copies changes the lower Gram of $P$ by $O(l^2/K^2)$ and leaves $PJ$ unchanged. Both row and column norm bounds still hold. The extended $B$ retains bounded norms and spans the new real kernel. Elimination of new copies only costs a polynomial in $l$, so the two coefficient estimates on $F$ still hold. The $O(l^4)$ residual range of the presentation suffices throughout.

## Exceptional columns

Replace $Y$ in the main proof by
\[
               Y=D_h z/(2r)-a_0-a_* .
\]
Then $rY$ is integral because $r,z_i$ are odd and $2a_0$ has the prescribed parity. It lies in $\Lambda$ by the tuned congruence and $z^\top a_*\equiv d\bmod p$. The first two components of $PY$ are unchanged. The last is $o(1)$ since all new formal values are $O(1/K)$, their number is $O(l^2)$, and $P a_0=0$. The splitting procedure therefore gives $r$ exceptional shapes in $a_0+a_*+\Lambda$ summing to $D_h z/2$. Indeed the rounding residual on applying $B,J$ stays $O(l)$ in max norm, and the rounding of $O(l^2)$ coefficients still costs $o(p)$ in total. The extra translation by $a_0$ changes the bound in each coordinate by at most one. The estimates there give absolute values below $t-2$ with room to spare.

Cyclic allocation in group $i$ uses $h_i/2+a_i$ positive signs in each column, with total $h_i(r+z_i)/2$ over the $r$ columns. This realizes row sum $z_i$ on those columns. Every exceptional full group sum pairs with $z$ to $n$ modulo $p$, every ordinary one to zero.

## Real and integral moments

The covariance lemma holds for the affine shapes $a_0+\Lambda$ with center $D_h/4$ in place of $VI$. To see this let $E_0=(D_h-hI)/4$, diagonal with entries 0 or $1/4$. It is supported on the new groups. Thus $P E_0 P^\top=O(l^2/K^2)$ and $E_0P^\top=o(1)$ in both matrix norms. With $H$ within $l^{-30}$ of $D_h/4$, the projected estimates (1)–(5) of that lemma still hold, including the error $O(l^{-25})$ in (2). In the lift $L_0$ has the same estimate and now
\[
            S_0=V P_\perp+E_0-BB^\top/4+o(1).
\]
The additional term of row norm at most $1/4$ leaves the square-root bound valid. To round at the last step choose a real preimage of $w-Jx-a_0$ under $B$. This is possible because $P a_0=0$. Output $Jx+a_0+B\widehat v$. Its mean and covariance are the targets and its size is again bounded by the norm of $w$ plus twice the row norm of $B$.

For integral counts prescribe row sums $\mu_i$ divisible by four and supported at the original size-$h$ group of weight 1, of magnitude at most $4p$, with $z^\top D_h(\mu-z)=0\bmod p$. Denote the exceptional half-sums by $a_j$. On the $L=n-r$ ordinary columns the required moment sums are
\[
              b'=D_h(\mu-z)/2,\qquad
              M'=nD_h/4-\sum_{j=1}^r a_j a_j^\top .
\]
Denominators that are powers of two are units in congruences modulo $p,p^2$. We have $z^\top b'\equiv0,\ M'z\equiv0\bmod p$ and $z^\top M'z\equiv0\bmod p^2$ by the same square expansion as in the main proof. Write $w=a-a_0$ for integral coordinates. Their moments
\[
           b_w=b'-La_0,\quad
           M_w=M'-b'a_0^\top-a_0 b'^\top+La_0a_0^\top
\]
inherit all three congruences. They are integral and their first moments equal the diagonal second moments modulo two. Indeed $w_i$ is the sum of bits in group $i$ minus the integer $h_i/2+(a_0)_i$. The prescribed bit and pair totals are integers, and $w_i^2-w_i$ has even integer coefficients after reducing each bit square to the bit. This also explains why just clearing denominators without accounting for the origin would be insufficient.

Reserve mass $l^{-40}$ at $a_0$ plus each of the labelled atoms $0,\pm F_i,F_i+F_j$ of the main proof. There are $O(l^4)$ atoms and dimension $O(l^2)$, so the normalized perturbation of the row norms is $O(l^{-34})$. The real moment argument applies to $a$, and the integral corrections apply to $w$ in the same odd-index basis. All corrections have polynomial size in $p$ and are absorbed by taking $D$ large. For individual bit counts the tracked vector is now $\sum X_k w$ over ordinary columns. It is formally integral, and belongs to $\Lambda$ because twice it equals $b_w$ plus the prescribed ordinary sum of the sign times $w$. On the full array the corresponding sum with $a$ is $(n/2)e_i$ in group $i$. Its exceptional part pairs with $z$ to $d z_i$ modulo $p$, and translation by $a_0$ does not affect the congruence. Swaps on $a_0$ and $a_0+F_i$ therefore suffice. Use rectangles at $a_0$, where every group has between two and $h_i-2$ positive bits there. Compression and the finite reserves work as in the main proof. This proves the theorem since the row combination repeating $z_i$ in each group is $n$ times the prescribed indicator modulo $p$.

