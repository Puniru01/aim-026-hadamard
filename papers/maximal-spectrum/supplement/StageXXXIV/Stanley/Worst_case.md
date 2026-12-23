# The worst possible minimum size of a maximal orthogonal sign family


Let $s(n)$ be the minimum number of rows in a maximal partial real Hadamard matrix of width $n$. Maximal means that no further sign row of length $n$ is perpendicular to all its rows. Write $S(X)=\max_{4\mid n,\ 4\le n\le X}s(n)$. This is the extremal version of [Richard Stanley's question](https://mathoverflow.net/questions/160530/nonextendable-partial-hadamard-matrices).

**Theorem.** As $X\to\infty$,
\[
                     S(X)=\Theta\left(\frac{\log\log X}{\log\log\log X}\right).
\]
In fact for all sufficiently large primes $p$, all $4\mid n$ with $p\nmid n$ and $n\ge p^D$, we have
\[
                         s(n)\le D\log p/\log\log p
                         \tag{1}
\]
for an absolute constant $D$. No leading constant is claimed.

The [lattice lower bound](Small_maximal_arrays.md) gives the lower estimate with constant $2-o(1)$ by using $n_m=2\,\mathrm{lcm}(1,\ldots,\lfloor m^{m/2}\rfloor)$ and the largest $m$ with $n_m\le X$. Indeed $\log\log n_{m+1}\sim m\log m/2$. For the upper bound the prime number theorem supplies a missing prime between $(\log n)/2$ and $2\log n$ for all sufficiently large $n$. Thus it suffices to prove (1).

## Structure of the argument

We use the ordinary and exceptional columns of [Double_log](Double_log.md), changing the lattice construction and both realizations of group sums. A radix $k$ which is a small power of $\log p$ saves a factor of order $\log\log p$. Multiplication by $k$ can be factored into two bounded-entry operations using a weighing matrix $Q$, with $Q Q^\top=kI$. A bounded-entry matrix alone does not suffice. One must realize an isotropic second moment in its lattice by **uniformly bounded** integer vectors, and split a prescribed integral sum into bounded vectors of one specified coset. A tensor factor in $Q$ is used for the first problem. Several auxiliary powers spaced a fixed fraction of the way across the digit expansion are used for the second.

Here and below asymptotics are as $p\to\infty$. Constants introduced as fixed, even very large ones, are absolute and all estimates are uniform in $n$. We specify the choices in order. The two companion sections are [the integer presentation](Radix_presentation.md) and [the bounded covariance lemma](Radix_covariance.md).

Take $b=8$, and let $R$ be a sufficiently large fixed power of three. Take $k$ a power of three with $k\asymp(\log p)^{1/40}$. Write
\[
              l=\lfloor\log_k p/b\rfloor,\qquad X_0=k^l.
\]
Thus $k^{20}=o(l)$, $l=\Theta(\log p/\log\log p)$ and $X_0^b\le p<k^b X_0^b$. Our main coordinate length $G$ is a multiple of $m_Q=(k/R+1)(R+1)$ and is $O(l)$. Let $Q$ be block diagonal with identical blocks $Q_{k/R}\otimes Q_R$, where $Q_s$ is the projective Paley conference matrix over a field of order $s$. For either parity of $(s-1)/2$ one may take finite rows and columns with entries $\chi(x-y)$, the extra row and column with ones off their common diagonal and zero there. The elementary quadratic character autocorrelation gives $Q_s Q_s^\top=sI$. Each row and column of $Q$ has exactly $k$ nonzeros, all signs. Let $T$ shift $e_i$ to $e_{i+1}$ for $0\le i<G-1$ and the last basis vector to zero.

Fix a sufficiently large integer $V$ as in the covariance lemma, $h=4V$, $t=h/2$, $r=p-2$ and $d=n/2$. Our integer presentation gives $g=O(l)$ nonzero odd weights $z_i$ (one is 1), $|z_i|\le p/1000$, with
\[
                  h z^\top z\equiv nr\pmod {p^2}.
                  \tag{2}
\]
It supplies the following matrices for $\Lambda=\{a\in\mathbb Z^g:z^\top a=0\bmod p\}$. Row and column norms below for rectangular matrices mean maximum absolute row and column sums, respectively.

* The coordinates are $2G$ main positions, a second copy called the mates, and auxiliary positions. The first $2G$ weights are $(u,Q^\top u)$. Write $F$ for a list of integral generators of $\Lambda$, consisting of $J$, $B$ and some extra columns. All entries are bounded by an absolute constant independent of $V$. The row and column norms of $B$ are bounded by such a constant. Each vector of $\Lambda$ of polynomially bounded size in $p$ has an expansion in $F$ of polynomially bounded size. More precisely, if its entries are $O(l^4)$ then the total absolute coefficient sum can be taken to be $o(p)$.
* A real projection in coordinates, denoted by $P$ of size $(2G+b)\times g$, has kernel the real span of $B$. Its first $2G$ rows sum each main entry and its mate. The remaining rows are supported on auxiliary coordinates and mates. We have $\|P\|_\infty,\|P^\top\|_\infty\le 4$ and
\[
 PP^\top=\operatorname{diag}(2I_{2G},(9/8)I_b)+O(l^{-50}),\qquad
 PJ=\begin{pmatrix}Q&-T&-E\\-I&Q^\top&0\\0&Z&I_b\end{pmatrix}=:M .
\]
Here $E$ comprises $b$ distinct unit columns, and $Z=O(l^{-50})$. These bounds hold in both row and column norms. On the original main positions $J$ is exactly the first two block rows displayed, on the mates it vanishes, and on auxiliary coordinates its row norm is at most one by using a dedicated copy for each unit input.
* There is a zero-one vector $a_*$ supported on the first $G$ positions with $z^\top a_*\equiv d\bmod p$. Put $Y=t z/r-a_*$. In the partition of the $G$ positions into the blocks of $Q$, let $\|\cdot\|_{\rm bl}$ denote the maximum of the sum of absolute values in one block. We have
\[
      P Y=(A,Q^\top U,\xi),\quad U=2tu/r,\quad
      \|A\|_{\rm bl},\|U\|_{\rm bl}\le t/1000,\quad \xi=o(1).
      \tag{3}
\]
The constants in these requirements on $V$ are compatible. The bounds on entries and row norms outside the main block in the presentation do not depend on the particular values of the digits tuning (2).

## Splitting the exceptional sum

The group of $h$ rows at coordinate $i$ has common weight $z_i$. The shape of any sign column is the vector of its group sums divided by two. We seek $r$ shapes in $a_*+\Lambda$ of max norm at most $t-2$ with sum $t z$. The sum condition is arithmetically allowed since $z^\top(t z-r a_*)\equiv0\bmod p$ by (2).

Write $(\alpha,\beta,\gamma)=x=M^{-1}PY$. Inverting the first two block rows gives
\[
 \gamma=\xi-Z\beta,\qquad
 \beta=U+(kI-T)^{-1}(A+E\gamma+TU),\qquad
 \alpha=Q^\top(\beta-U).
\]
All powers of $T$ have block norm at most two as operators, by the equal block lengths. The inverse of $kI-T$ therefore has block norm at most $2/k$ for large $k$. Substitution gives an invertible system (the feedback through $Z$ has norm $o(1)$), $\gamma=o(1)$, and by (3) and the column norm of $Q$,
\[
                       \|\alpha\|_{\rm bl},\|\beta\|_{\rm bl}\le t/80 .
\]
Since $P(Y-Jx)=0$, choose real $c$ with $Bc=Y-Jx$. Round $rx$ and $rc$ to nearest integers. The residual in $rY$ is an integer element of $\Lambda$ of max norm $O(l)$, by the row norms. Expand it in $F$ with total coefficient sum $o(p)$, incorporating the coefficients of $J,B$ into the rounded vectors. Thus
\[
                    rY=Jx'+Bc'+w
\]
with integral coefficients, $\|x'-rx\|_1=o(p)$ and $w$ a sum of $o(p)$ signed extra columns.

Distribute $x'$ into $r$ integer vectors $x_j$. Within each block of $\alpha$ or $\beta$ distribute the signed unit contributions cyclically over $j$, in sequence across all coordinates of that block. Each resulting block has absolute sum at most $t/80+2$. Distribute the $\gamma$ entries evenly, so each has magnitude at most one. Distribute the signed columns of $w$ to distinct $j$ as $w_j$. Then $\|Jx_j+w_j\|_\infty\le t/10$ for large fixed $V$. This uses the bounded auxiliary row norm, as well as the block supports of $Q$. Hence $\|Bc'/r\|_\infty\le t/10+\|Y\|_\infty$. Distribute each entry of $c'$ as evenly as possible using floors and ceilings into $c_j$. The row norm bound on $B$ gives
\[
      a_j=a_*+Jx_j+w_j+Bc_j,\quad
      \|a_j\|_\infty<t-2,\quad z^\top a_j\equiv d\bmod p,\quad
      \sum_{j=1}^r a_j=t z.
\]
Use cyclic allocation within each group to put $t+(a_j)_i$ ones in column $j$ of group $i$ in binary notation, as in Double_log. The total in that group is $h(r+z_i)/2$, so each row of signs there sums to $z_i$ over the exceptional columns. A signed sum of these $r$ columns and any number of ordinary columns of shapes in $\Lambda$ cannot vanish. The linear functional repeating $z_i$ on the group has values $n\bmod p$ on the exceptions and zero on all ordinary columns, and an odd sum of $r<p$ signs is nonzero modulo $p$.

## Realizing ordinary shapes exactly

The [covariance lemma](Radix_covariance.md) below gives distributions on integer shapes in $\Lambda$ of max norm at most $t-2$, for all means $m$ and raw second moments $H$ with
\[
                \|m\|_\infty,\quad\|H-VI\|_\infty\le l^{-30}.
                \tag{4}
\]
We spell out the application to avoid a basis issue. Put $L=n-r$. Choose group sign row sums $\mu_i$ divisible by four supported at the auxiliary 1, with $|\mu_i|\le4p$ and $z^\top(\mu-z)\equiv0\bmod p$. The ordinary shapes must have sum and second moment sum
\[
             b_0=t(\mu-z),\qquad H_0=nV I-\sum_{j=1}^r a_j a_j^\top.
\]
By the same calculation as in Double_log, $b_0\in\Lambda$, $H_0 z\equiv0\bmod p$, $z^\top H_0 z\equiv0\bmod p^2$ and $\operatorname{diag}H_0\equiv b_0\bmod2$. For instance $z^\top H_0 z\equiv nV\|z\|^2-2dt\|z\|^2+rd^2\bmod p^2$. In a basis $D_0$ of $\Lambda$ consisting of $p e_o$ at the 1 and $e_i-z_i e_o$ elsewhere, the target sums $D_0^{-1}b_0,D_0^{-1}H_0D_0^{-\top}$ are therefore integral and still agree on the diagonal modulo two.

Reserve probability $l^{-40}$ at each labelled shape
\[
                      0,\quad\pm F_i,\quad F_i+F_j\quad(i\le j).
\]
All have max norm below $t-2$. The target averages $(b_0/L,H_0/L)$ after these reservations and renormalization satisfy (4) for large $p$ and $n\ge p^D$ for a sufficiently large absolute $D$. Indeed there are $O(l^2)$ reservations and the unadjusted errors are $O(\operatorname{poly}(p)/n)$. Compress the distribution for the remainder to $O(l^2)$ shapes by convex Carathéodory, then round counts preserving their total. In basis coordinates both sum errors are polynomially bounded in $p$. First correct the shape sum using $F_i,0$ by the polynomial representation bound. The remaining symmetric error has even diagonal in basis coordinates. It is an integral sum of symmetrized outer products $v w^\top+w v^\top$ of basis columns, with polynomially bounded coefficients, using $v=w$ on the diagonal. Expand these basis columns in $F$. Each elementary symmetrized product of two $F$ columns is realized with zero change to the sum or count by adding $F_i+F_j,0$ and removing $F_i,F_j$. All changes are signed, and for large enough $D$ they leave polynomially large reserves at 0 and every $F_i$.

## Realizing sign rows

Apply the last section on realizing sign rows in [Double_log](Double_log.md), using all $F_i$ for the swaps there. To recall the essential points, for each individual row of bits $X_s$ the prescribed ordinary vector $\sum X_s a$ lies in $\Lambda$ since twice it is $b_0$ plus the prescribed ordinary sum of the sign times the shape. The full latter sum should be $d e_i$ in group $i$, and its exceptional contribution pairs with $z$ to $d z_i\bmod p$ by the exceptional row sums. The group aggregates are exactly correct. Uniform sampling within each shape therefore misses each individual target by at most $r$ before rounding. Preserve a list of columns needed for the signed corrections by the evaluation-kernel reservation of Double_log and compress the rest. Rounding within shapes gives only polynomial errors. Swaps on $0,F_i$ generate $\mathbb Z\oplus\Lambda$ with polynomial coefficients for the single counts and the tracked vectors. Finally the rectangles at shape zero correct all residual pair errors with zero margins. The dimensions and the number of required signed changes are polynomial in $p$, with exponents independent of $n$. Increasing $D$ once more suffices. This gives an orthogonal sign family with $hg=O(\log p/\log\log p)$ rows and the obstruction already proved.

The proof is asymptotic. Even the fixed group size in this method is extremely large. The theorem gives no useful small numerical bound for specific Hadamard orders.

