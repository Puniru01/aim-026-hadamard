# How few rows can a maximal real partial Hadamard matrix have?


Let $s(n)$ be the smallest number of pairwise orthogonal sign rows of length $n$ admitting no further perpendicular sign row. This is [Richard Stanley's question](https://mathoverflow.net/questions/160530/nonextendable-partial-hadamard-matrices). A square Hadamard matrix qualifies. Finiteness follows by greedy extension regardless of the square existence problem.

**Theorem 1.** For $4\mid n$ one has $s(n)=O(\log n)$. More precisely, for any prime $p\equiv1\bmod4$ not dividing $n$, put $N=n/4$ and take $p<t<2p$ congruent to $N$ modulo $p$. Whenever $n$ exceeds a fixed polynomial in $p$, there is a maximal array with $4t$ rows. In particular $s(n)$ is bounded on the powers of two and on any set of widths avoiding a fixed prime $1\bmod4$. The resulting uniform upper bound is $(16+o(1))\log n$.

**Theorem 2.** The function $s(n)$ is unbounded. Infinitely often it is at least $(2-o(1))\log\log n/\log\log\log n$. For every fixed $k$ the set of widths admitting a maximal array of $k$ rows is eventually periodic.

All logarithms are natural. The gap between the two rates remains open here.

## An elementary eight-row example

At every width $8+20j$ take the eight-row Sylvester matrix, ordered so that two columns are constant by halves, of types $(+,+),(+,-)$. All others sum to zero on each half. Append $j$ copies of the following 20-column array. In the first four columns put a single negative in the top half, in each position once, and all positives below. In the next four put all negatives above and a single negative below, in each position once. For the last twelve use the three balanced columns $v$ of a normalized order-four Hadamard matrix. For each $v$ use $(v,v),(v,-v)$ twice, the comma denoting stacking.

The two cross-half Gram contributions from the first eight appended columns cancel. Each four-row diagonal Gram is $4I+4J+4(4I-J)=20I$. The functional with weights 1 above and 2 below kills every appended column modulo 5 but has values $12,-4$ on the two exceptional columns. No signed sum of those two is zero modulo 5. A perpendicular sign row would require such a sum.

## A column construction for arbitrary residues

Fix $p,t$ as in Theorem 1, let $h=2t$, and take groups $A,B$ of $h$ rows apiece. For a sign column $u$ write its group sums as $2a,2b$. By Fermat's two-square theorem write $p=x^2+y^2$ with $x,y>0$. Set
\[
 e=(x,y),\qquad f=(-y,x),\qquad \mathcal L=\mathbb Z e+\mathbb Z f .
\]
This is exactly the kernel modulo $p$ of $(a,b)\mapsto xa+yb$, by the determinant. Require all but two columns to have $(a,b)\in\mathcal L$. The exceptions are the columns constant by groups $(+,+),(+,-)$ of shapes $(t,t),(t,-t)$. The functional with weights $x,y$ by groups takes values $2t(x+y),2t(x-y)$ on them. Every signed sum is nonzero modulo $p$ since $p\nmid4txy$. It remains to construct the orthogonal rows.

Prescribe row sums $2\delta_A=2(p+1)$ and $2\delta_B=0$ respectively. In binary notation $X_i=(1+u_i)/2$ target the following first and pair counts over the full width
\[
 \sum X_i=n/2+\delta_i,\qquad
 \sum X_iX_j=N+(\delta_i+\delta_j)/2\qquad(i\ne j).
 \tag{1}
\]
These are integral and imply zero sign dot products. The aggregate shape requirements on the ordinary $n-2$ columns after subtracting the exceptions are
\[
 \sum(a,b)=(2pt,0),\qquad
 \sum a^2=\sum b^2=2t(N-t),\qquad \sum ab=0.                 \tag{2}
\]
Indeed the two group sums must have squared norms $hn$ and dot product zero. Conversely (2) gives exactly the group totals of (1) including the two within-group pair totals and the between-group total since the binary sizes are $t+a,t+b$.

Set $T=2t(N-t)/p$, an even integer, $l_2=2\lfloor3T/32\rfloor$, $l_1=T-4l_2$. Use $l_1$ columns on the two shapes $\pm e$ with difference of counts $2tx$, and $l_1$ on $\pm f$ with difference $-2ty$. Use $l_2$ on each pair $\pm 2e,\pm 2f$, equally split. Use shape zero for the remaining $n-2-2(l_1+l_2)$ columns. These choices give (2) since $ee^\top+ff^\top=pI$ and $xe-yf=(p,0)$. Every shape occurs with multiplicity $\gg n$ with absolute constants once $n$ exceeds a fixed polynomial in $p$. Indeed $n/3<T<n$ there, $l_1\ge T/4$, $2(l_1+l_2)\le7T/8+12$ and the imbalances are $O(p^{3/2})$. All group sizes lie in $[2,h-2]$ since $t\ge p+1$ and $p+1-2\sqrt{p-1}\ge2$ for $p\ge5$.

## From aggregate shapes to exact integer pair counts

On each shape take the uniform distribution of its binary columns. By invariance under permutations within the two groups, the aggregate totals give (1) in expectation. We describe a finite list of signed changes of counts independent of $n$ at fixed $p,t$. All changes preserve each shape count. Then we ensure the supply of columns needed for the changes.

For each row $i$ track the triple of ordinary sums
\[
                 \left(\sum X_i,\ \sum a X_i,\ \sum b X_i\right).
\]
They are determined by first and pair counts since $a=\sum_{i\in A}X_i-t$ and likewise for $b$. The last two entries of the target triple belong to $\mathcal L$. For $i\in A$ they are $(t(p+1)+N-2t,0)$, and for $i\in B$ they are $(tp,N-t)$. This follows by expanding (1) and subtracting the two exceptional columns. Both vectors even belong to $p\mathbb Z^2$.

For each group fix a reference row. A swap on a column of shape $(a,b)$ increasing $X_i$ from 0 to 1 and decreasing the reference row from 1 to 0 adds $(1,a,b)$ to the triple at $i$ and subtracts it at the reference. Fix one such swap per nonreference row for each shape $0,e,f$. Their signed integer combinations realize precisely $\mathbb Z\oplus\mathcal L$. Thus any error in the triples can be corrected at every nonreference row. The two reference rows follow by the shape totals. If the initial errors in (1) are polynomially bounded in $p$, the triple errors are too, and so are all swap coefficients by the explicit inverse of the matrix with columns $e,f$.

After these swaps the pair error on each within-group complete graph has zero incident sum at every vertex. The between-group error is an integer matrix with zero row and column sums. All such errors are generated integrally by rectangles
\[
                   ij-ik-\ell j+\ell k                     \tag{3}
\]
with the two pairs $\{i,\ell\},\{j,k\}$ disjoint, each pair lying in a single group. Each rectangle uses a second difference of four columns of shape zero. Choose one binary one from each pair and fill the remaining slots identically. Taking the alternating sum over the four choices changes only the displayed pair entries. This is possible because both binary group sizes at shape zero are $t$.

For the between-group matrix eliminate all entries outside a reference row and column using (3). Within one group reserve vertices $u,v$. For every edge $ij$ outside them eliminate it by $ij-iv-uj+uv$. The remaining coefficients at $iu,iv$ are opposite. The zero degrees at $u,v$ force the $uv$ coefficient to vanish and the coefficients at $iu$ to sum to zero. Transfer these to a common nonreserved vertex with rectangles. These procedures use polynomial total absolute coefficients if the input errors are polynomial.

Finally predetermine the swap and rectangle representatives above. Their constituent columns form a list of polynomial size in $p$. On a uniform shape space let $V$ be spanned by 1, the single coordinates and the pair products, of dimension $d\le1+2h+\binom{2h}2$. For any prescribed column $z$, the evaluation kernel $K_z(w)=\sum_{\alpha=1}^d v_\alpha(z)v_\alpha(w)$ of an orthonormal basis for the uniform probability measure has $K_z(z)=d$ by transitivity and the mean diagonal. Hence $|K_z|\le d$ by Cauchy. Replacing uniform measure $\mu$ by
\[
                    (1-K_z/d)\mu+\delta_z/d
\]
preserves all these moments and gives mass at least $1/d$ at $z$. Average the distributions over all listed columns of that shape. This supplies mass at least inverse polynomial at every requested column. Retain those point masses and compress the remaining measure, if nonzero, to at most $d+1$ atoms by convex Carathéodory in the moment coordinates. For shapes needing no reserves just compress the uniform law.

Multiply by the prescribed count for the shape, round counts down, then round up the required number of fractional counts to maintain the total. Errors in each moment are bounded by the total number of atoms, polynomial independently of $n$. Consequently the signed corrections consume at most polynomially many copies, while every reserved atom has at least $n/\operatorname{poly}(p)-1$ copies available. This proves nonnegative integral realization for all sufficiently large polynomial widths. All polynomial bounds here have absolute exponents and constants.

The prime number theorem in the progression $1\bmod4$ gives $\sum_{p\le X,\ p\equiv1(4)}\log p\sim X/2$. Thus some prime of that class up to $(2+o(1))\log n$ does not divide $n$. This proves Theorem 1.

## A converse by the column lattice

For an $m$-row array normalize its first row to all ones by column negations. Put $D=\lfloor m^{m/2}\rfloor$, $B=10\,2^m (m+1)^2 D^2$. Suppose
\[
                  2\,\mathrm{lcm}(1,\dots,D)\mid n,\qquad n>m2^m B .
\]
Column types occurring at least $B$ times span $\mathbb R^m$. Otherwise a unit normal would see total squared projection at most $m2^m B<n$, contrary to the row Gram. Choose $m$ independent such types as columns of $H$ and put $d=|\det H|\le D$. Each entry of $H^{-1}$ is bounded by $D$ by the cofactor formula, including $m=1$.

The total column sum is $n e_1$. Select initially the floor of half the copies of each type. The discrepancy from $n e_1/2$ is at most $2^m$ per coordinate. In $\mathbb Z^m/H\mathbb Z^m$ the target is zero since $2d\mid n$. From the selected columns one may discard at most $d-1$ to make the selected sum zero in this quotient. Indeed choose a shortest sublist giving the original residue. Its partial sums, including zero, must be distinct. The remaining discrepancy lies in $H\mathbb Z^m$ and its coordinates have size at most $2^m+D$. Adjust the selected counts of the $m$ basis types using $H^{-1}$ times that discrepancy. At most $mD(2^m+D)$ adjustments per type are needed, less than the available margins $\lfloor B/2\rfloor-D$. Giving the selected columns one sign and the others the opposite gives a perpendicular sign row.

Take $m\to\infty$, $n=2\,\mathrm{lcm}(1,\dots,D)$, so the same argument works for every row count up through $m$. The prime number theorem gives $\log n\sim D$ and hence the stated lower estimate. For periodicity at fixed row count, type multiplicities are nonnegative integers satisfying linear Gram equations. Existence of a perpendicular sign row is an existential system of linear equations and inequalities for the selected counts between zero and the multiplicities. Quantifying the multiplicities and negating this last predicate gives a Presburger definition of the admissible widths, hence eventual periodicity. This argument supplies no small period by itself.

## Status

Author's proof. The prime number theorem for fixed progressions, Fermat's two-square theorem, convex Carathéodory and the classical semilinearity theorem for Presburger sets are the only outside inputs beyond elementary linear algebra. No priority claim is made.
