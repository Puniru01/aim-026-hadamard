# A doubly logarithmic bound for Stanley's maximal-row problem


Let $s(n)$ be the minimum size of an inclusion-maximal orthogonal family in $\{-1,1\}^n$, as in [Stanley's question](https://mathoverflow.net/questions/160530/nonextendable-partial-hadamard-matrices). The [two-group argument](Small_maximal_arrays.md) gives an $O(\log n)$ bound. Here we allow a number of groups logarithmic in a missing prime.

**Theorem.** There are absolute constants $C,K$ such that if $4\mid n$, $p\ge11$ is any prime not dividing $n$ and $n\ge Cp^K$, then
\[
                             s(n)\le C\log p.
\]
Consequently $s(n)=O(\log\log n)$ as $n\to\infty$ through multiples of four. Together with the converse in the two-group note this gives
$\max_{4\mid n,\ n\le X}s(n)=(\log\log X)^{1+o(1)}$.
For the lower direction choose the largest index $m$ whose example fits under $X$ and use the growth estimate for the next index. No asymptotic equivalent is asserted.

All polynomial bounds in $p$ have absolute constants and exponents. The prime number theorem gives a prime $11\le p\le(1+o(1))\log n$ not dividing $n$.

## A short presentation of a congruence

Take
\[
 h=512,\quad t=h/2,\quad r=p-2,\quad N=n/4,\quad d=n/2.
\]
We need $g=O(\log p)$ positive odd integers $z_i\le p/2$, one of them 1, with
\[
 h\|z\|^2\equiv nr\pmod {p^2}.
 \tag{1}
\]
Moreover the lattice $\Lambda=\{a\in\mathbb Z^g:z^\top a=0\bmod p\}$ must have a basis matrix $B$ of bounded maximum absolute row sum and column sum. The following construction gives bounds 12 and 6 respectively.

Begin with 1. Generate the powers $3^j$ for $0\le j\le s=\lfloor\log_3(p/2)\rfloor$ by tripling. Also build a chain from 1 to $p$ with steps $w'=3w+2\epsilon$, $\epsilon\in\{-1,0,1\}$. Going backwards from $p$, use the unique $\epsilon$ making the previous entry integral. It is positive, odd and strictly smaller until 1 is reached. Keep each intermediate entry as a separate coordinate, omitting the terminal $p$. They are at most $(p+2)/3$. Supply the additive inputs by a separate chain of copies of 1, one per step, each copied from the previous one, starting at the initial coordinate.

For each $0\le j<s$ add 400 coordinates, each a copy of either $3^j$ or $3^{j+1}$. For any given power, attach all its copies as one copying chain. Starting with the smaller choices, each switch increases the squared norm by $8\cdot9^j$. The sums $\sum_{j<s} k_j9^j$, $0\le k_j\le400$, cover every integer from 0 to $50(9^s-1)$ by overlapping digit intervals. This endpoint exceeds $p^2-1$ for $p\ge13$ since $3^s>p/6$. For $p=11$, $s=1$ gives $400>120$. As $8h$ is prime to $p$, (1) follows.

Every new coordinate contributes the relation “new minus its expression in earlier coordinates” as a column of $B$. Include one final relation for the expression equal to $p$. In the quotient the initial generator remains with just the relation $p=0$, so the columns give a basis of $\Lambda$ of determinant $\pm p$. Each column has absolute sum at most $1+3+2$. Each coordinate appears as output at most once. The initial 1 can feed two triplings, a copy for the additive inputs and a copy for the extra powers. Later coordinates have no larger load, giving the row bound. Entries of the inverse have polynomial size by the cofactor bound $6^{g-1}$.

## Exceptional columns

Take $g$ groups of $h$ rows. Repeat $z_i$ on the rows of group $i$ to give $c$. For a sign column $u$ let its shape $a$ be the vector of group sums divided by two. Thus $c^\top u=2z^\top a$. Construct $r$ exceptional columns with
\[
 z^\top a_j\equiv d\pmod p,\qquad \sum_{j=1}^r a_j=t z,\qquad
 \text{each row of group }i\text{ sums to }z_i\text{ on these columns}.
 \tag{2}
\]
All ordinary columns will have shapes in $\Lambda$. This implies maximality because all exceptions give $c^\top u\equiv n\bmod p$, and a sum of $r$ signs is odd of absolute value below $p$.

Choose an integral representative $a_0$ of $z^\top a_0\equiv d$ without size restrictions. By (1), $tz-r a_0=Bv$ for an integral $v$. Distribute each coordinate of $v$ among $r$ integral vectors $v_j$ as evenly as possible, so each entry differs from its mean by less than one. Then $a_j=a_0+Bv_j$ differs in max norm from $tz/r$ by at most 12. Its entries are smaller than $t$ in magnitude since $p/(2(p-2))\le11/18$. In group $i$ column $j$ needs $t+(a_j)_i$ ones in binary notation. Their total is $h(r+z_i)/2$. Allocate each column's ones cyclically to consecutive positions, continuing from the previous column. This gives (2).

## Ordinary moments and integrality

Prescribe full sign row sums $\mu_i$ in group $i$, multiples of four. Choose $\mu$ supported at the initial 1 with $|\mu_i|\le4p$ and $z^\top(\mu-z)=0\bmod p$. The $L=n-r$ ordinary shapes must have sum $b$ and sum of outer products $M$ given by
\[
                  b=t(\mu-z),\qquad M=NhI-\sum_{j=1}^r a_j a_j^\top.
                  \tag{3}
\]
These are the group totals necessary for orthogonality.

We have $b\in\Lambda$, $Mz=0\bmod p$ by (2) and $dt=Nh$. Also
\[
 z^\top Mz\equiv Nh\|z\|^2-2dt\|z\|^2+rd^2\equiv0\bmod p^2
\]
by (1), since $(z^\top a_j-d)^2$ is a multiple of $p^2$. Thus $M'=B^{-1}MB^{-\top}$ is integral. Indeed replacing the first row of the identity by $z^\top$ is a unimodular transformation taking $\Lambda$ to the lattice with first coordinate divisible by $p$. Division by $p$ in the first row and first column of the transformed moment is allowed by the two divisibilities. The resulting basis differs from $B$ by a unimodular change. Finally $\operatorname{diag}M\equiv b\bmod2$ by (2), (3) and $2\mid t$. As $B$ is invertible modulo two and symmetric diagonals transform linearly over this field,
\[
                         \operatorname{diag} M'\equiv B^{-1}b\bmod 2 .
                         \tag{4}
\]

## Exact realization of the shape moments

All shapes used below will have max norm at most $t-2$. Write $\|M\|_\infty$ for the maximum absolute row sum on matrices. We first realize any mean $m$ and raw second moment $H=H^\top$ with
\[
                   \|m\|_\infty\le 1/g,\qquad
                   \|H-128I\|_\infty\le 1
\]
by a probability distribution on such shapes of $\Lambda$. Set $V=H-mm^\top-BB^\top/4$. Its distance from $128I$ in this norm is at most $1+1+12\cdot6/4=20$. Hence its symmetric positive square root has norm at most $2\sqrt{128}$ by the binomial series. For a uniform sign vector $\eta$ in dimension $g$, put $w=m+V^{1/2}\eta$. Independently round the entries of $B^{-1}w$, conditional on $w$, to integers preserving each mean with variance exactly $1/4$ and error at most 2. Indeed for an input $k+u$ with $k$ integral and $0\le u<1$, mix the mean-preserving two-point rules on $\{k,k+1\}$ and $\{k-1,k+2\}$, whose variances straddle $1/4$. Multiplying the rounded vector by $B$ gives mean $m$, second moment $H$ and max norm at most $1+2\sqrt{128}+24<t-2$.

The target $(b/L,M/L)$ is within $O(\operatorname{poly}(p)/n)$ of $(0,128I)$ in these norms. Reserve mass $1/(10^6 g^4)$ at each shape
\[
         0,\qquad \pm B_i,\qquad B_i+B_j\quad(i<j)
\]
where $B_i$ denotes a column of $B$. There are at most $4g^2$ such atoms of max norm at most 12. Subtracting these masses and renormalizing still meets the preceding bounds for large polynomial widths. Realize the remainder by that rule and compress it to $O(g^2)$ atoms by convex Carathéodory. Multiply by $L$ and round counts to adjacent integers preserving their total. The errors in the first and second moments are polynomially bounded even after passage to basis coordinates, by the cofactor estimate.

Repair these errors in basis coordinates using the reserved shapes. A signed change adding $e_i+e_j$ and 0 and removing $e_i,e_j$ changes just the $ij,ji$ pair of entries in the second moment by one. Here $e_i$ is a unit coordinate vector and the additions refer to atoms. Correct each off-diagonal first. For remaining first and diagonal errors $u_i,v_i$ (target minus actual), add $(v_i+u_i)/2$ copies of $e_i$ and $(v_i-u_i)/2$ copies of $-e_i$, deducting $v_i$ copies of 0. These are integers by (4) and the same parity for any integral sample. Negative corrections are allowed since their absolute counts are polynomial in $p$ whereas each initial reserve has size at least $L/(10^6g^4)-1$. This realizes (3) with large reserves still available at 0 and all $B_i$.

## From shape counts to an actual partial Hadamard matrix

Let $X_k=(1+u_k)/2$ be the bit of a column at row $k$ of group $i$. On the full array the target single and distinct-pair counts for rows in groups $i,j$ are $n/2+\mu_i/2$ and $N+(\mu_i+\mu_j)/4$ respectively. They are integers. Subtract the actual exceptional columns from every target. The remaining group totals are correct by (3). There is one subtlety. The exceptional columns need not have permutation-invariant pair counts, so uniform sampling on each ordinary shape agrees with the targets **only in group totals**. For any particular single or pair the difference from the target is bounded by $r$ since it equals the difference of the exceptional contribution from its group average.

We give the integral realization in detail. Track on each row $k$ the ordinary sums $\sum X_k$ and $\sum X_k a$. The latter vector is determined by the prescribed single and pair counts since $a_j$ is the binary size of group $j$ minus $t$. Its target belongs to $\Lambda$. Indeed twice this vector is $b+\sum u_k a$ on the ordinary columns. On the full array the target for $\sum u_k a$ is $d e_i$ by orthogonality. The exceptions contribute a vector with dot product against $z$ congruent to $d z_i$ by (2), so the difference belongs to $\Lambda$. Also $b\in\Lambda$ and $p$ is odd, which proves the claim.

In each group fix a reference row. Swapping a 1 from the reference to another row within one column of shape $a$ adds $(1,a)$ to the tracked sums there and subtracts the same at the reference. Predetermine one such swap for each nonreference row and each shape $0,B_1,\ldots,B_g$. These generate $\mathbb Z\oplus\Lambda$. Thus polynomial errors in the single and pair counts can be corrected at the level of the tracked sums by polynomially many signed swaps, by the inverse bound. The reference rows then follow from the group totals. The remaining pair errors have zero degree within every group and zero row and column sums between groups. Correct them by the rectangles (3) of [the two-group proof](Small_maximal_arrays.md) within every group and between every pair of groups. All use shape 0. The proof there applies unchanged because coordinates outside the two swapped pairs are fixed in the four terms of each second difference. The number of representatives and the total absolute coefficients are polynomial in $p$.

For clarity, all swaps and rectangles are formal signed count changes. To ensure availability, reserve their constituent columns on the indicated shapes *before* attempting corrections. On each such uniform shape space the moment space spanned by 1, bits and pair products has dimension $D\le 1+hg+\binom{hg}2$. For a prescribed point $w$ the orthogonal evaluation kernel $K_w$ on this space satisfies $K_w(w)=D$ by transitivity under within-group permutations and $|K_w|\le D$ by Cauchy. Thus replacing uniform law $\nu$ by $(1-K_w/D)\nu+\delta_w/D$ preserves moments and reserves mass at least $1/D$ there. Average over the polynomial list on that shape. Retain the indicated atoms and compress the remainder to $D+1$ atoms by Carathéodory. Compress all other shapes directly. Round within each shape as before. The per-entry errors are bounded by $r$ plus the polynomial total number of atoms. Every requested column has at least $n/\operatorname{poly}(p)-1$ copies. This dominates all signed corrections once $n\ge Cp^K$ with absolute $C,K$. The final nonnegative counts give the required sign rows. Equations (2) and (3) and the congruence obstruction finish the proof.

## Scope

The argument uses no existence theorem for square Hadamard matrices and does not require $p$ to lie in a specified progression. The constants were chosen to simplify the proof. The actual row count $hg$ may be impractical. In particular this is not a useful numeric bound at order 3452.
