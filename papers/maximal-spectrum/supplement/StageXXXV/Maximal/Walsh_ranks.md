# The last missing ranks of a family of complementary Walsh masks


This is a result about inner blocks. It does not by itself improve the deficit for arbitrary widths. The packing problem was to interpolate the rank of a correction on a group of order $R$ without spending a factor $R^2$ per frequency in the Gram matrix.

## 1. Signs, supports and ranks

Write $L=2^k$, $R=L^2$ and $V=\mathbb F_2^{2k}$. For a sign function $b$ on $V$ use the symmetric matrix $B=(b(u+v))_{u,v\in V}$. Its eigenvectors are the Walsh columns, and its eigenvalues are the unnormalized Walsh sums. Let $\mathcal M$ consist of functions of the form
\[
                 b(x,y)=(-1)^{x\cdot\pi(y)+g(y)}
                 \qquad(x,y\in\mathbb F_2^k)
\]
in **any** invertible linear coordinates on $V$, with $\pi$ an arbitrary permutation. Translation of the argument and multiplication by an affine sign preserve this set. This is the completed Maiorana–McFarland class. The two functions in a pair may use different coordinates. Compare [Kolomeec, *On the Hamming distance between two bent functions*](https://doi.org/10.17223/2226308X/9/10) for the distance question. With a fixed common first-coordinate subspace, all distances are visibly multiples of $L/2$ by counting on its cosets. The following argument allows the two subspaces to meet in any dimension. No priority assertion is intended.

Summing first in $x$ gives one nonzero term of absolute size $L$ in each Walsh sum. Thus $B^2=R I$. Given $b_1,b_2\in\mathcal M$, let
\[
                   K_-=(B_1-B_2)/2,\qquad K_+=(B_1+B_2)/2 .
\]
These are commuting symmetric ternary matrices with complementary supports. Their product vanishes and
\[
           K_-^2=R\Pi,\qquad K_+^2=R(I-\Pi)
\]
for a projection $\Pi$ onto a subset of Walsh columns. The rank of $\Pi$ is the number $d$ of disagreements between $b_1$ and $b_2$, by taking traces. Each row of $K_-$ has exactly $d$ entries of modulus one. For sign matrices $U,W$ of the same order, $K_-\otimes U+K_+\otimes W$ is a sign matrix with row Gram
\[
            R\Pi\otimes UU^\top+R(I-\Pi)\otimes WW^\top .
\]
Consequently the cost on a selected frequency equals $R$ for every rank obtained here.

## 2. The last missing rank

Distances are even for $k\ge2$, since each sign function has $(R\pm L)/2$ negative values. The spectrum is invariant under $d\mapsto R-d$.

**Theorem.** Let $a\ge1$ be integral, $e=2^{a+1}$ and $M=L/e$. For $M$ sufficiently large, put
\[
 H=\lceil\sqrt M\rceil+2,\qquad
 D_h=\frac{(h-3)^2-(h\bmod 2)}4 .
\]
The largest missing rank in $[0,R/2]$ among multiples of $e/2$ is exactly
\[
                         d_*=\frac{HL}{2}-2eD_H-e .                 \tag{1}
\]
It lies in the class $e/2\bmod e$. In particular the largest missing even rank is obtained by setting $e=4$ and equals
\[
                         R^{3/4}/4+O(\sqrt R).
\]
The threshold on $M$ is absolute. The obstruction concerns the specified family of masks. The positive result is constructive.

There is more information near the lower end. In the class $e/2\bmod e$, for all sufficiently large integers $h\le 2\sqrt M$ the ranks in the half-open interval $((h-1)L/2,hL/2]$ are precisely those satisfying
\[
                         d\ge hL/2-2eD_h .                          \tag{2}
\]
Here and below integer progressions are always restricted to the indicated residue class.

## 3. A stability bound from two subspaces


Choose first-coordinate subspaces $U_1,U_2$ of two signs. These are $k$-spaces on whose cosets the exponents are affine. Put $c=\dim(U_1\cap U_2)$ and $b=2^c$. Write $V$ in coordinates $(x,y,w,t)$ so that the first subspace consists of the $(x,w)$ directions and the second of the $(y,w)$ directions. Here $w,t$ have $c$ bits each, and $x,y$ range over spaces of size $m=L/b$. Use $F,G$ for the two exponents. On each fixed $(x,y,t)$ the difference is affine in $w$, so $d$ is a multiple of $b/2$ if $c>0$. For a rank of exact valuation $a$ this forces $b\le e$.

Suppose $d\le L\sqrt M$ and $b\le e$. In the slice at $t$ let $p_t$ be the disagreement proportion. Since the slice has $b m^2=Lm$ points, $p_t\le1/\sqrt M$. We claim that for a nonnegative half-integer $z$,
\[
               zL-2b z^2\le d\le zL,\qquad z\le32d/L .              \tag{3}
\]

Fix $t$. A value of $y$ is good if at most $1/16$ of its $(x,w)$ disagree. The bad proportion is at most $16p_t$. On the good set the coefficient vector of the affine function $F(\cdot,y,\cdot,t)$, including the constant, sums to zero on every quadruple of $y$'s summing to zero. Indeed the corresponding sum for $G$ vanishes by affinity in $y$, and the sum for $F$ is affine in $(x,w)$ with support at most one quarter. Such a function vanishes.

This coefficient map extends affinely to all $y$. For a difference $v$, choose any pair $y,y+v$ of good points. The sum of their vectors depends only on $v$ by the quadruple relation. These sums are additive in $v$ by choosing a triple $y,y+u,y+u+v$ all good. The choices exist since the density tends to one. Adding a constant recovers the original map on the good set.

Let $F_0$ denote the extension, and construct $G_0$ with the roles of $x,y$ reversed. Their difference is a polynomial of degree at most two with support proportion at most $33p_t<1/4$ for large $M$. A nonzero such polynomial has support proportion at least $1/4$, as is seen by taking a nonzero first difference if it is nonconstant. Thus $F_0=G_0$.

Across all slices, let $z_1L,z_2L$ be the weights of $F+F_0,G+G_0$. Each active $(y,t)$ of the first error contributes $L/2$ or $L$, and likewise for $(x,t)$ of the second. Therefore $z=z_1+z_2$ is a half-integer and $z\le32\sum_t m p_t=32d/L$. The intersection of the error supports has size at most $b(2z_1)(2z_2)$. Subtracting twice its size from $zL$ proves (3).

## 4. The sharp bound on overlap

In this section $d\equiv e/2\bmod e$, $d\le L\sqrt M$, and $h'=2z$ is the integer supplied by the preceding construction. We prove, for $h'$ sufficiently large,
\[
                      d\ge h'L/2-2eD_{h'}.                         \tag{4}
\]
When $b<e$, (3) suffices since $b\le e/2$ and $h'^2/8\le D_{h'}$ for large $h'$.

Take $b=e$. The common extension $F_0=G_0$ in slice $t$ has a coefficient of $w$ independent of both $x$ and $y$. Indeed the first extension gives independence of $x$, the second of $y$. Denote this coefficient by $A_t$. The linear parts of $F$ on the $(x,w)$ cosets are a permutation of all $L$ linear forms by the definition of $\mathcal M$. Choosing bases and representatives of the cosets preserves this fact. In particular each coefficient of $w$ occurs $M$ times. More than half of slice $t$'s $M$ columns have coefficient $A_t$, so $t\mapsto A_t$ is a permutation. The analogous assertions hold for $G$.

Let $p_t',q_t'$ count the active columns of $F+F_0$ and active rows of $G+G_0$ in each slice. Write $p,q$ for their totals, so $p+q\le h'$. Call an active column or row *changed* if its error has nonzero coefficient of $w$. On either side, a change from $A_t$ to $A_{t'}$ gives a directed edge from $t$ to $t'$. The counts of incoming and outgoing edges agree at every vertex by the preceding permutation property.

Let $I$ be the size of the intersection of the errors divided by $e$, so $d=h'L/2-2eI$. Each active column-row pair in the same slice contributes at most one. If at least one member is changed, it contributes at most $1/2$. The only way to contribute a nonintegral multiple of $1/2$ is to have two distinct nonzero coefficients of $w$, giving $1/4$ by independence. Since $4I$ is odd, there is at least one change on each side. Thus each side has at least two changes in distinct slices.

Suppose $I>D_{h'}$. We give the concentration argument explicitly. From
\[
      D_{h'}< I\le\sum_t p_t' q_t'\le pq\le h'^2/4
\]
we have $p,q=h'/2+O(\sqrt{h'})$ and $pq-I=O(h')$. As $I\le p\max q_t'$ and $I\le q\max p_t'$, each total has all but $O(1)$ entries in one slice. Those two slices must coincide, or the sum of products would be $O(h')$. Denote the common slice by $0$ after relabelling. Let $p',q'$ be the numbers of active columns and rows outside it, and $r,s$ the numbers of changed columns and rows in it. Each changed column costs at least $q_0'/2$ in the comparison with $pq$, so $r=O(1)$, and similarly $s=O(1)$. All constants here are absolute.

Counting pairs in the common slice with at least one change gives
\[
      I\le (p_0'-r/2)(q_0'-s/2)+O(1),
\]
where it suffices to allow $rs/4+p'q'$ for the last error. We have $p'+r/2\ge3/2$. If $r=0$ there are at least two changes outside, and otherwise there is at least one outside. Likewise $q'+s/2\ge3/2$. If
\[
                h'-p-q+p'+q'+(r+s)/2\ge7/2 ,
\]
then $I\le(h'-7/2)^2/4+O(1)<D_{h'}$ for large $h'$. Consequently we must have $p+q=h'$ and $p'=q'=r=s=1$.

Each side now has exactly a two-cycle of changes between the common slice and one other slice. The two other slices must be different. Otherwise the nonzero coefficients on both sides would coincide, contradicting that $4I$ is odd. Thus outside the common slice there is no overlap, and the two changed entries inside it contribute precisely $1/4$. We obtain
\[
             I\le(p-3/2)(q-3/2)\le D_{h'} .
\]
The last bound maximizes over integers $p+q=h'$. This contradiction proves (4).

In the interval of (2), $h'\ge h$ and $h'\le64\sqrt M$ by (3). The right side of (4) is increasing in this range for large $M$, proving necessity in (2).

## 5. Tuning the overlap

We construct the band in (2) together with the intervening multiples of $e$. Use $b=e$, so $x,y$ are in a space of size $M$. Begin with the same exponent
\[
                          x\cdot y+w\cdot t
\]
on both sides. For $F$ we may permute the labels $(y,t)$ in this expression and add any bit depending only on $(y,t)$. For $G$ we have the same freedom on $(x,t)$. All operations below preserve membership in $\mathcal M$.

Take a sufficiently large integer $h\le 2\sqrt M$. Choose balanced integers $p+q=h$, with $|p-q|\le1$. Let $m=p-2$, $n=q-2$, so
\[
                    D_h=(m+1/2)(n+1/2).
\]
Select a main slice $t=0$ and nonzero slice labels $t_1,t_2$. We allow them to coincide. For $F$, move $m$ ordinary $y$'s in the main slice and one distinguished $y_*$ there, together with one extra point in slice $t_1$. Only the last two positions have a changed coefficient of $w$. For $G$, make the corresponding choices of $n$ ordinary $x$'s, a distinguished $x_*$ and an extra point in slice $t_2$. Each active column and row will have weight $L/2$ in the error from the initial exponent, so again $d=hL/2-2eI$.

Use six distinct coordinate vectors $\rho,\nu,\nu',u,v,v'$ in the $\log_2 M$ dimensional space. All ordinary $x$'s are zero on the first three coordinates. Take $x_*=\rho$. The ordinary $x$ permutation consists of one pair of difference $u$ and a permutation on the remaining $n-2$ points with displacements in the span of $v,v'$. Use transpositions and, if necessary, one triangle with differences $v,v',v+v'$. Transpose $(x_*,0)$ with $(x_*,t_2)$.

The ordinary $y$'s and $y_*$ are zero on coordinates $v,v'$, and $y_*$ is zero on $u$. We claim we can arrange independently
\[
 \begin{gathered}
   0\le\delta\le m,\qquad 0\le B\le m-4,\quad B\text{ even},\\
   \#\{y\text{ ordinary}:u\cdot y=1\}=B,\qquad
   \#\{y\text{ ordinary}:\rho\cdot(\pi(y)+y)=0\}=\delta .          \tag{5}
 \end{gathered}
\]
Here $\pi$ permutes the $m$ ordinary points and $y_*$, with all displacements in the span of $\rho,\nu,\nu'$ and no fixed ordinary point. If $m-\delta$ is odd, transpose $y_*$ with one ordinary point by difference $\rho$. Otherwise keep $y_*$ fixed for now. This leaves an even number of ordinary points requiring a displacement with $\rho$ bit one, and $\delta$ requiring bit zero. Use pairs of differences $\rho$ and $\nu$ respectively. For odd $\delta\ge3$, use one triangle with differences $\nu,\nu',\nu+\nu'$ in the second group. For $\delta=1$, use one triangle with differences $\rho,\nu,\rho+\nu$, consuming two points of the first group and one of the second. There remain at least $m-4$ points in ordinary pairs. Give $B/2$ of these pairs bit one on $u$, all other points bit zero. All patterns can be placed disjointly by translations on the unused coordinates, since $M/64\gg\sqrt M$ with ratio tending to infinity. This proves (5).

After the permutation $\pi$ in slice zero, interchange the target label of $y_*$ with that of $(\pi(y_*),t_1)$. This gives precisely the two desired changes of $w$ coefficient. Add one to the exponent of $F$ at each ordinary $y$. Its error there equals one at all the ordinary $x$'s and at exactly $\delta$ of the pairs with $x_*$. For $G$ choose the added bit to be one on $j$ of the $n-2$ ordinary points outside the $u$ pair, zero on the rest. First take both added bits on the $u$ pair zero.

Remove from $I$ the contributions of intersections between two changed positions, and write $J$ for what remains. In the main slice each of the $j$ selected ordinary rows contributes $m+1/2$, with the half from the changed column. The $u$ pair contributes $2B$ and nothing at $y_*$. The changed row contributes $\delta/2$ on the ordinary columns. We have proved
\[
                 J=j(m+1/2)+2B+\delta/2,\qquad 0\le j\le n-2.        \tag{6}
\]
For fixed $j$ the last two terms fill all half-integers from zero to at least $2(m-5)+m/2$. Consequently (6) covers every nonnegative half-integer through $D_h-1/4-11$. For the other end set $j=n-2$, $B=0$ and take both bits on the $u$ pair to be one. Now all ordinary rows contribute $m+1/2$, giving $J=n(m+1/2)+\delta/2$. The two ranges overlap for large $m$, proving that
\[
                       J=0,\tfrac12,1,\ldots,D_h-\tfrac14          \tag{7}
\]
are all attainable.

For $t_1\ne t_2$ the omitted contribution is exactly $1/4$, at the common changed pair in the main slice. This proves sufficiency in (2). For $t_1=t_2$ the two intersections at changed pairs each give either zero or $1/2$ by the free added bits at those positions. These bits do not affect (6) as one nonzero $w$ coefficient always gives a half when the other error is one. In this case $I$ runs over all half-integers from zero to $D_h+3/4$. In particular **all** multiples of $e/2$ in
\[
               [hL/2-2eD_h-e/2,\ hL/2]                              \tag{8}
\]
occur. At the left endpoint the overlap is $D_h+1/4$.

## 6. Joining the bands

The first large integer $h$ for which $4D_h\ge M-1$ is $H+1=\lceil\sqrt M\rceil+3$. Indeed the inequality holds there, and at $H$ the integer $(H-3)^2$ is less than $M$ and cannot equal $M-1$ modulo four. Thus $4D_H\le M-3$. It follows that $d_*$ in (1) is strictly above $(H-1)L/2$ and is the last number of its residue below $HL/2-2eD_H$. By (2) it is missing. At $h=H$ construction (8) picks up the next multiple of $e/2$.

For $h=H+1,H+2$ the intervals (8) have lengths at least $L/2$, so together they contain all multiples of $e/2$ from $HL/2$ through $(H+2)L/2$. To continue, add ones to the $G$ exponent at extra positions $(x,t)$ outside slice zero, excluding $x_*$ in both designated slices. The change in distance is $L$ per position except in slice $t_1$, where it is $L-e$ because $F$ has a single changed column with half its $w$ entries in error for each $x$. A common list valid for both choices of $t_2$ is obtained by fixing $t_1$, a distinct $t_3$, and avoiding $x_*$ in both while taking $t_2=t_1$ or $t_3$. There are $(e-1)M-2\ge L/2$ positions in this list.

After the first $i$ changes the same two bands are translated by $iL-e c_i$, with $c_i$ the count used from $t_1$. These translations are multiples of $e$, advance by at most $L$, and for $i=L/2$ reach at least $R/2-L$ since $c_i\le M$. The translated bands overlap and suffice through $R/2$. This finishes (1).

## 7. A short construction for the middle half

For direct use with block arrays one may avoid the preceding estimates when only the middle half of the ranks is needed. Take $k\ge2$ and a permutation $\pi$ of $\mathbb F_2^k$ fixing precisely $L/2$ points. Use the two exponents
\[
                  x\cdot\pi(y)+g(y),\qquad x\cdot y+1_{\{0\}}(x).
\]
The inner product of the two sign functions is $(L-2)A+2B$, where $A,B$ independently run from $-L/2$ to $L/2$ in steps of two by the choices of $g$ on the fixed and moved points. At each $A$ the values have step four and the intervals for consecutive $A$ overlap. They fill all multiples of four in $[-R/2,R/2]$. Thus every even rank in $[R/4,3R/4]$ occurs.
