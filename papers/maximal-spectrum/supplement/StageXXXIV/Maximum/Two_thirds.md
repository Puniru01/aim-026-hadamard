# A two-thirds exponent for the deficit of partial Hadamard matrices


Write $R(n)$ for the **largest** number of orthogonal sign rows of length $n$. This differs from the least size of a maximal family and from the spectrum problem. All orders in the bound below are arbitrary multiples of four.

**Theorem.** For an absolute constant $C$,
\[
                 n-R(n)\le n^{2/3}\,2^{\,2^{C\,3^{\log^* n}}}.
                 \tag{1}
\]
In particular the exponent is $2/3+o(1)$, and the extra factor is $o(\log^{(j)} n)$ for each fixed positive number $j$ of iterated logarithms. Use base two and stop at two for $\log^*$.

The proof uses two December 2026 preprints. The square-array construction, the table of multiplicities and the two-column-section correction come from [C. Young, *An asymptotic form of the Hadamard conjecture*](https://hexagonmath.org/pdf/2612.00752v1), abbreviated Y. Its Theorem 1 gives a deficit $O(n^{3/4})$. We use the exact-length construction in [A. Kolpakov, *Hadamard orders in short intervals*](https://hexagonmath.org/pdf/2612.00445v2), abbreviated Kp, to shorten the word lists in Y. The second change is a simultaneous choice of the two primes using [D. Koukoulopoulos, *Primes in short arithmetic progressions*](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf), Theorem 1.1. This lets the first prime grow almost to $n^{1/3}$. The result uses the cited theorems and proofs as mathematical inputs. We make no priority claim.

## Slower growth of the array parameters

From Kp, §4, equations (1)–(2), Lemma 5 and the word observation in §5, for each positive integer $a\le n$ there is a list of $w$ sign words of length $a$ such that the sum of their nonperiodic autocorrelation polynomials is the constant $wa$, with $w$ a power of two and $w\le 2^{C_0 3^{\log^* n}}$. Indeed take a polynomial row of the exact packet after the conversion in Lemma 5. The construction applies to even lengths as well. Duplicating a list doubles $w$, so one common value $w$ of this order suffices simultaneously for all lengths.

For any total length $0\le l\le n$, take such a list for $\lfloor l/w\rfloor$ if positive, and fill the remainder by fewer than $w$ singleton words. At most $2w$ words suffice. Take
\[
 k=\left\lceil 2^{C_1 3^{\log^* n}}\right\rceil,\qquad
 g=2^k,\quad K=g^2,\quad m=n/4,\qquad C_1>C_0+1 .
\]
The number of words per list is $o(k)$. In particular $K$ and every fixed power of $g$ are smaller than any fixed iterated logarithm for all large $n$. This follows, for example, by applying $\log^*$ to such powers, which gives $O(1)+\log^*(\log^* n)$ instead of $\log^* n-O(1)$.

With these parameters **both assertions of Y, Lemma 3, still hold**. This uses its proof, as the original statement fixes $k$ differently. The first assertion follows immediately from Kp, Theorem 1, by doubling. For the second, the binary masks in Y, §6.1 need only that $\nu_2(m)<k/2$, so their free bit runs have length at least $k/4-2$ and the congruence giving $d\equiv m\bmod32K$ is unchanged. The resulting $d,B_0,B_1$ are $O(g^3)$, with $g\mid B_1$. The list of length less than $8g$ and all the boundedly many lists of lengths at most $n$ in §6.3 now use the word bound just proved. The skew shifts of §5.1 consequently require $o(k)$ labels, including the separate central shift, and Lemma 6 supplies $\gg k$ labels on each free run. The remaining simultaneous eigenbasis and sign-array calculation is finite algebra and does not use a size lower bound on $k$ in terms of $m$. This verifies the parameter change throughout Y, Lemma 3.

## Choosing two primes

Put
\[
      U=n^{1/3}/g^2,\qquad X=n/U,\qquad H=n/(10^4 U^2).
\]
There is for all large $n$ a prime $P\in[U,2U]$, $P\equiv1\bmod4$, with the following property. For $t=4P$, $N=n/(t+2)$ and $\Delta=n/t^2$, **every** odd residue class modulo $16K$ contains a prime in $(N,N+\Delta/8]$.

To see this, write $Q=16K$. Cover $[X/10,X/3]$ by boundedly many dyadic intervals of size comparable to $X$. Koukoulopoulos, Theorem 1.1, gives on their union
\[
           \int E(y,H;Q)\,dy\ll_A HX/(\log X)^A
\]
for any fixed $A$. Here $E$ is the maximum absolute error in the log-prime sum over reduced classes for $(y,y+H]$, centered at $H/\varphi(Q)$. We kept a single nonnegative term in the theorem's sum over moduli. Its density input holds with $c=3$ by the unconditional bound recalled at (1.2) there. Take $\varepsilon=1/12$ in the theorem. Its condition $Q^2\le H/x^{1-2/c+\varepsilon}$ at $x\asymp X$ follows from $H=X^{1/2+o(1)}$ and $Q=X^{o(1)}$.

If a candidate $P$ fails, all $y\in[N,N+H]$ give $E(y,H;Q)\ge H/\varphi(Q)$ since $2H<\Delta/8$. The intervals in $y$ lie in the specified range and are disjoint, even for distinct integers $P$ in that range. Consecutive $N$ values differ by $4n/((4P+2)(4P+6))>H$. Thus the number of failures is
\[
         O\bigl(\varphi(Q)X/(H(\log X)^A)\bigr)
                      =o(U/\log U)
\]
by taking $A=4$ and using $X/H=10^4 U$, $Q=o(\log X)$. The prime number theorem in the class $1\bmod4$ supplies more candidates than this.

## Applying the table and completing the rows

If $\nu_2(m)\ge k/2$, the full order exists by the first assertion above. Otherwise take the data from the second assertion, and put $M=(m-d)/(32K)$. For the prime just chosen,
\[
       M\asymp n/g^2,\qquad P^3/M=O(g^{-4}),\qquad
       tg^3/\Delta=O(g^{-3}).
\]
These give the hypotheses (5) of Y and $4tK=o(\Delta)$. We spell out the application of Y, Lemma 4 and §4. Their two outstanding widths have the form
\[
          s_j=32K x_j+\rho_j-4tK b_j,\quad
          \rho_0=-(t-4)d-tB_0,\quad \rho_1=-tB_1.
\]
Here $x_j=M/P+O(P)$, $x_0$ is freely specifiable modulo $P$ and $b_j$ are additional nonnegative multiplicities. This is the algebraic table in Y, §3.2 with its four Walsh directions and the symmetric Paley matrix on $\mathbb F_P$.

Choose a prime $p\in(N,N+\Delta/8]$ in class $\rho_0-1\bmod16K$. Take $s_0=p+1$. To make $b_0$ integral set
\[
                 2 x_0\equiv(s_0-\rho_0)/(16K)\pmod P .
\]
Take $s_1$ in $[N,N+4tK)$ in class $32Kx_1+\rho_1\bmod4tK$. Then $b_1$ is integral too, and $g\mid s_1$. Both unadjusted widths equal $n/t+O(d/t+KP+tg^3)=n/t+o(\Delta)$, whereas $n/t-N\sim2\Delta$. Thus the two additional multiplicities are positive and smaller than $n$. The first width is Paley since $p\equiv3\bmod4$. The second width is a Hadamard order by the first assertion of the modified lemma.

The square sign matrix of order $th$ now has row Gram $I_h\otimes(nI_t-s_0 v_0v_0^\top-s_1 v_1v_1^\top)$ for orthogonal sign columns $v_0,v_1$ of length $t$. The diagonal gives $h=(n-s_0-s_1)/t\le N$. Append $A_j\otimes v_j$ for the first $h$ rows $A_j$ of a Hadamard matrix of order $s_j$. This cancels both missing terms and gives $n-s_0-s_1$ orthogonal rows of width $n$. The deficit is $O(n/U)=O(n^{2/3}g^2)$. Increasing the absolute constant in (1) covers all finite exceptions.

No completion of the remaining rows follows from this estimate.

