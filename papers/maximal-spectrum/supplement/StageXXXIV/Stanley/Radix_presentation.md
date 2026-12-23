# A bounded-entry presentation with a large radix

Part I of [the worst-case theorem](Worst_case.md). We prove all assertions of its integer presentation. Every implicit constant is absolute. The parameters $b=8$, $k$, $l$, $X_0$, $Q$, $T$, $V$, $h=4V$, $t=2V$, $r=p-2$, $d=n/2$ are as in the main proof. In this section put
\[
       X=X_0,\quad H=10^7,\quad
       P_0\sim H^2 l\ \text{odd},\quad
       A=\text{largest odd integer}\le p/P_0,\quad
       s=p-P_0 A,\quad K=3^{\lceil100\log_3 l\rceil}.
\]
Thus $s$ is positive, even and less than $2P_0$ for large $p$. Write $x_j=X^j$ for $0\le j<b$. In particular $x_0=1$. Any fixed polynomial in $l$ times $x_{b-1}$ is $o(p)$.

## The main path and its auxiliary inputs

We construct a list of odd signed integers $u_i$, $0\le i<G$. Its transitions have the form
\[
                         k u_i-u_{i+1}\equiv f_i\pmod p,
                         \tag{1}
\]
where $f_i$ is a bounded-length signed sum of auxiliary weights. We give the last position $u_{G-1}=1$ a final transition to zero, with input $k$.

The following input dictionary is sufficient. All its entries are odd and have absolute value at most $2p/H$ for large $p$.

* Use the first $C l$ positive odd multiples of each $x_j$, with a fixed constant $C$ large enough for the bounds below. Any coefficient of magnitude at most $C l$ is a sum of at most two signed odd coefficients (or zero). Use also $1+j s$ for $0\le j\le C k$.
* Use the positive odd multiples $a A$ for $a\le P_0/H$. Any multiple of $A$ by an integer of magnitude at most $P_0$ is a bounded-length signed sum from this list. For example subtract the largest available multiple repeatedly and express the remainder with at most two terms.
* Separately include the successive tripling chains from $x_j$ to $K x_j$. Their top entries will be anchors only. No transition needs a chain entry above the small multiples in the first item.

All but the tripling chains are built from $x_0,\ldots,x_{b-1},A$ by successive additions, subtractions or copying with bounded coefficients. For instance generate odd multiples by adding twice the seed each time and $1+j s$ by adding a bounded-length expression for $s$ in small multiples of 1. Impose also the relation
\[
                        P_0 A+s x_0=0\pmod p                  \tag{2}
\]
by the same dictionary. A large number of uses of one input is always supplied by a chain of separate copies. In particular, apart from the specified tripling chains one can keep the total absolute occurrences of any one position bounded by a constant for the relations and transitions together. Make as many copies as needed for a fixed list of operations, all counts still $O(l)$. This convention will include mate operations below. The bounds on the lengths and loads may depend on $H$, never on $V$ or the tuning choices.

More precisely, allocate one dedicated copy for **each signed unit term** of every transition input $f_i$, separating repeats and splitting bounded integer coefficients. This uses $O(l)$ extra coordinates. In the auxiliary rows of $J$ each copy is used just once and each anchor top just once, so the auxiliary row norm of $J$ is at most one. These copies are made from the small inputs, never from the tops of the tripling chains.

Here is a useful connection between any two odd integers $\rho,\sigma$ with $|\rho|,|\sigma|\le 3p/H$. It uses exactly $l$ transitions and all internal values have magnitude at most $A$. Choose $0\le D<A$ with $2D\equiv X\rho-\sigma\bmod 2A$. Expand
\[
                D=\sum_{j<b} d_j X^j,\qquad
                d_j=\sum_{i=0}^{l-1} d_{ij} k^{l-1-i}.
\]
Use ordinary nonnegative digits except that the top digit at each stage may be larger. Since $p<k^b X^b$ we may take all $d_{ij}\le 2k^{b+1}=o(l)$. Starting with $\rho$, take
\[
              u_{i+1}=k u_i-2\sum_j d_{ij}x_j-2c_i A
\]
with local indices, reducing to a centered residue modulo $2A$ at internal positions. At the final position take the exact value $\sigma$, allowed by construction. Every $c_i$ is $O(kP_0)$, since the sum using $x_j$ is $o(p)$. Write $c_i=q_iP_0+c'_i$ with $|c'_i|\le P_0$ and $q_i=O(k)$. In (1) replace $c_i A$ by $c'_i A-q_i s$. Both are available using bounded length by the dictionary. Thus large endpoints do not force a large unfolding of $k$ into unary steps.

The path is concatenated as follows, using the connection whenever a new start or return is requested. We call a specified equality of a path position to a bounded-length auxiliary expression a mark.

1. Start at $K$, multiplying exactly by $k$ up to $K X^{b-1}$ in $(b-1)l$ steps. Mark $K x_j$ at positions $jl$ for $0\le j<b$. These are the $b$ anchors.
2. Return to 1 and multiply by $k$ in the same way up to $X^{b-1}$, marking all $x_j$. Return to 1 and generate $A$ in $l$ steps using the displayed digit expansion for $D=(A-X)/2$, adding the digits twice and using no reductions. This is positive for large $p$. The final value is exactly $A$. Mark both ends and return to 1.
3. Represent $d\bmod p$ by an even integer of magnitude at most $p$. It is a sum of $2H$ odd integers each of magnitude at most $p/H$ for large $p$, by distributing the even increments. For each summand make a path from 1 to the summand and back to 1. Mark the ends at 1. The indicator of the individual peak positions on these paths, as original main coordinates, is $a_*$.
4. Put $L=\lfloor\log_k(p/(10H))\rfloor$, $y=\lfloor p/(10H k^L)\rfloor k^L$. We have $p/(20H)\le y\le p/(10H)$ and $k^L\le y<k^{L+1}$. Include the two paths $1+2k^i$ and $1-2k^i$, each for $0\le i<L$, **twice** each. Start each by connecting from 1, then return to 1 after the path. Their inputs are $k-1$. Mark positions $jl$ along each power path as $1\pm2x_j$, and the ends at 1 of the connecting paths. Also include $1000H^2$ pairs of peaks $1+2y,1-2y$ twice, each individual peak reached from 1 and returned to 1. Mark the ends at 1.
5. Pad with ones so the length is a multiple of $m_Q$. Mark the last one. The resulting $G$ is $O(l)$, since the number of long paths is fixed.

All successive marks are at distance at most $3l$ for large $p$. For the power paths use $b l-O(1)\le L\le b l+b$ and include the return to 1. The path satisfies
\[
                          \|u\|_{\rm bl}\le 5p/H.            \tag{3}
\]
Indeed $m_Q\le 2k=o(l)$. The centered internal values of the connections together cost at most $2k A=o(p)$ per block. Tripling anchors, raw powers of $X$ and small multiples of those are negligible, as is the path to $A$. Isolated large peaks are separated by at least $l$ positions. The contribution along a path of powers is bounded by the last power times a geometric sum plus its length. These estimates give (3) with room to spare. Define $v=Q^\top u$ as **integers**. These entries are odd since $k$ is odd and $|v_i|\le 5p/H$.

## Tuning the squared norm

Use the $2G$ original main weights $(u,v)$ and a mate for each, initially of the same weight. Only mates of the peaks and powers in step 4 may be shifted. A token of value $c$ consists of an auxiliary coordinate of weight $1+2c$ in the unspent state. Spending it on a mate of original weight $w$ replaces the token coordinate by 1 and the mate by $w+2c$. The gain in the total squared norm is
\[
                          4 c(w-1).
\]
All $c$ are positive odd multiples of 1 or of $A$. For each kind use separate supplies for the regular powers and the large peaks. Use only values from the dictionary. To make the baseline norm independent of choices include enough copies of every input for both token states and for the shift, keeping even unused copies. No coordinates are added or removed after tuning.

For $a=1$ or $A$ use one of the two copies of each pair $1+2z,1-2z$ with $z=k^i$ or $y$. Spending values $a j,a j'$ with $j,j'$ positive odd and $j-j'=2e$ gives gain $16 a e z$. Use neither if $e=0$. The supplies can be fixed as follows.

* For regular powers allow $0\le e\le k^2$. Use $\lceil100 l/k^2\rceil$ lists of odd $j$ up to $10 k^2+1$. For each nonzero difference the available pairs in the original lists number at least $400 l$. Each used token rules out at most two pairs for any fixed positive difference, and fewer than $2L$ tokens have been used in that kind. Thus greedy choice works. These supplies have $O(l)$ entries, and the shifts here are at most $O(k^2 A)$, crucial for the block sums.
* For peaks allow $0\le e\le J_0=\lfloor P_0/(10H)\rfloor$. One list of odd $j$ up to $P_0/H$ for each peak pair suffices. There are a fixed number of such lists.

These gains allow every $16D$ for $0\le D<p^2$. Write $D=D_0+A D_1$ with $0\le D_0<A$ and $D_1\le 2p P_0$. For each digit $D_i$, use the peaks for the quotient by $y$, possible since $1000H^2 J_0\ge 2pP_0/y$ for large $p$. For the remainder below $y<k^{L+1}$ use $L$ digits in radix $k$, allowing the last digit to go up to $k^2$. Hence $h\|z\|^2\equiv n r\bmod p^2$ is possible for the complete weight vector $z$ since $16h$ is a unit for large $p$.

All coordinates of $z$ are odd and of magnitude at most $p/1000$. The shift vector on the mates of $u$ has block norm at most $3p/H$: each regular shift is $O(k^2 A)$, giving $O(k^3 A)=o(p)$ in a block, and large shifts are isolated. The number of positions is $g=O(l)$.

## Matrices of relations

An integral column supported at variables and bearing the coefficients of a relation is identified with that relation. Let $B$ consist of the auxiliary generating relations including all copy operations and (2), together with the mate relations (mate minus original minus its shift expressed on the dictionary). The relation (2) uses the actual coefficient $s$ of $x_0$, expressed on the small inputs. Row and column norms are bounded as above. Define $P$ with first $2G$ rows summing corresponding original positions and mates. Its remaining $b$ rows assign formal values to the auxiliary positions, starting with
\[
                        x_j\mapsto e_j/K,\qquad
                        A\mapsto-s e_0/(P_0 K).
\]
Use the auxiliary definitions to assign values to all others. Give the original main positions zero and each mate the value of its shift. This annihilates $B$. Conversely elimination of the mates and auxiliary definitions leaves the $2G$ original variables and $b+1$ seeds with just (2) imposed. Hence the real kernel of $P$ is spanned by $B$.

Only the $b$ tripling chains have non-negligible values in the lower part of $P$. Their disjoint contributions to the diagonal are $\sum_{j=0}^{\log_3 K}3^{-2j}=9/8+O(K^{-2})$. Apart from these chains all lower entries are $O(l^3/K)$, including token and mate shifts and all copies. The copy operations from $x_j$ are made at the bottom of a chain. This proves the row and column bounds on $P$ and the asserted estimate on $PP^\top$.

The columns of $J$ are in three sets. The first two have original main parts $\binom{Q}{-I}$ and $\binom{-T}{Q^\top}$. The first set has no auxiliary contribution. Column $i$ of the second has auxiliary contribution $-f_i$, meaning the negative of the chosen dictionary expression in (1). Indeed $Q v=k u$ and $T^\top u$ is the next value with terminal zero. The last $b$ columns are the relations $K x_j-u_{jl}$ at the anchors, each using just the top of its tripling chain. All mate entries of $J$ vanish. This gives $PJ=M$ of the main proof, with $Z$ negligible because the transitions do not use the tops. Include all remaining marks as extra relations, each with a bounded number of terms. Let $F$ be the resulting list including $B,J$.

For $Y=t z/r-a_*$, the top main component of $PY$ is $2t u/r$ plus the scaled mate shifts and minus the indicated peaks. The second is exactly $2t v/r$. The last component is $o(1)$ since weights on the chains are at most $K X^{b-1}=o(p)$ and the other formal values are negligible. Together with (3) and the shift bounds this gives (3) of the main proof for sufficiently large fixed $t$. Here even the total number $2H$ of peaks in $a_*$ is negligible compared to this chosen constant $t$.

## Integral generation and the small-coefficient estimate

We detail this point because the convenient square projection $PJ$ need not give an integral lattice basis. Throughout, a factor described as polynomial in $l$ has an absolute exponent. In particular $X^3\operatorname{poly}(l)=o(p)$. First let the integer element of $\Lambda$ to be expanded have max norm $O(l^4)$.

Eliminate the mates and then $v$ using their respective relations. Between marked positions, eliminate backwards using the relation
\[
                       k u_i-u_{i+1}-f_i.
\]
This costs one column of the second set of $J$ plus a linear combination of the first set with coefficients the corresponding column of $Q^\top$, since $Q Q^\top=kI$. At a marked position substitute its marked expression, independently of the preceding interval. Consequently the total coefficient cost so far and all remaining coefficients are bounded by $X^3\operatorname{poly}(l)$. In this step and below a cost means the sum of the absolute values of all coefficients of original relations used. Expanding any auxiliary definition to the seeds costs only $\operatorname{poly}(l)$: copying and constant increments follow chains of polynomial length, and the only growing powers needed for the auxiliary definitions are bounded by $K$. This leaves
\[
                          c A+\sum_{j<b} a_j x_j .
\]
By (2) reduce $c$ to a remainder of magnitude at most $P_0$.

There are short derivations, each costing $X\operatorname{poly}(l)$, of the relations
\[
       x_{j+1}=X x_j,\qquad A=\sum_{j<b} d'_j x_j,\qquad
       d'_j=O(X\operatorname{poly}(l)).
\]
For the first use two successive marks on the unscaled path of powers. For the second use the path to $A$ in step 2. These paths use exact integer inputs, with $A=X+2\sum d_j X^j$ in that construction. Thus we can eliminate the reduced coefficient of $A$ at cost $X\operatorname{poly}(l)$. The remaining combination of $x_j$ has actual integer value $m p$, with
\[
                         |m|\le X^2\operatorname{poly}(l),
\]
by $p\ge X^b$ and $x_j\le X^{b-1}$. Subtract $m$ times the expression for $p$ given by (2) with the same substitution for $A$, now interpreted on the $x_j$. Its derivation costs $X\operatorname{poly}(l)$ per copy. The resulting coefficients are bounded by $X^3\operatorname{poly}(l)$ and the value is zero over the integers.

Carry from the lowest position upwards in radix $X$. At each step the current coefficient is divisible by $X$, by the exact zero identity. Each carry is at most $X^2\operatorname{poly}(l)$, so the relations $x_{j+1}=X x_j$ again cost only $X^3\operatorname{poly}(l)$ in all. This completes the expansion with total cost $o(p)$. The same elimination with arbitrary polynomial initial size in $p$ gives polynomial cost in $p$, and with arbitrary integral coefficients it still gives an expansion. All columns of $F$ belong to $\Lambda$ by construction. This proves integral generation and all the asserted bounds.

