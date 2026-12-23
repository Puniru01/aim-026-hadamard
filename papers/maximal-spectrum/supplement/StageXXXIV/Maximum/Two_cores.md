# Replacing the square field by two Hadamard cores


This note removes the primality condition on $q$ in [Power_saving.md](Power_saving.md). In particular no field of order $q^2$ is required. We retain $n,m,k,g,K,d,B_0,B_1$, the block assertion (1) and the target (2) of that note.

## Availability of cores

For every $v$ odd with $v\le n$, there is an **amicable pair** (skew and symmetric Hadamard matrices) of order $2^e v$ for all $e\ge k/2$. Here $k=\lceil 2^{C_1 3^{\log^* n}}\rceil$ with $C_1$ sufficiently large as in [Two_thirds.md](Two_thirds.md).

Indeed take the complementary list there of total length $(v-1)/2$, with $r=o(k)$ words. Place these words on disjoint consecutive intervals, padding with zeros. Their aperiodic autocorrelations sum to $((v-1)/2)\delta_0$. Thus they are the ternary sequences in [H. Verma, *Skew and symmetric Hadamard matrices with a prescribed odd part*](https://arxiv.org/pdf/2612.27940), Lemma 3.4(a). Theorem 3.5 there applies for every $e\ge4r$. The empty case $v=1$ works as well. This quantitative consequence uses the exact-length packets of Kolpakov. It suffices below to have separate skew and symmetric matrices.

Take $0<\delta<1$ fixed, $Q=n^{1/(6-\delta)}$, $Q\le q\le2Q$ **any integer** with $q\equiv-1\bmod256K$, $P=q^2$, $t=4P$. Then $q+1$ has both kinds of Hadamard matrices. Normalize a skew matrix $I+S$ by conjugating with a diagonal sign matrix so that $S$ starts with row $(0,\mathbf1^\top)$. Its lower principal submatrix $C$ has diagonal zero and off-diagonal signs, with
\[
             C^\top=-C,\quad C^2=J-qI,\quad CJ=JC=0.
\]
Independently normalize a symmetric Hadamard matrix to first row $(-1,\mathbf1^\top)$ by a global sign and diagonal conjugation. Its lower principal submatrix $H$ satisfies
\[
             H^\top=H,\quad H^2=(q+1)I-J,\quad HJ=JH=J .
\]
Here $I,J$ have order $q$. No relation between $C$ and $H$ is assumed.

## Commuting blocks

Write $E=I\otimes I$, $A=I\otimes J$, $B=J\otimes I$, $V=C\otimes C$, $T=H\otimes J$. These matrices and $J_P$ are symmetric and commute pairwise, since $VT=TV=0$ by the **second** factor. Put $U=V+B-A$. It has zero diagonal and all off-diagonal entries are signs, since $V$ covers the points differing on both axes and $B-A$ those differing on just one. Also $U^2=P E-J_P$. The three contrast spaces are labelled $X,Y,Z$, according as the nonconstant coordinates are the first only, the second only, or both. On $(X,Y,Z,\mathbf1)$ the eigenvalues of $A$ are $(q,0,0,q)$ and of $B$ are $(0,q,0,q)$. The operator $V$ vanishes except on $Z$, where $V^2=P I_Z$.

In the Walsh notation of [Power_saving.md](Power_saving.md), retain $D=Q_3-2I_t$ and put $A_j=F_j\otimes T$ for $j=0,1$. Every later block commutes with these and with $R$. Subtract $4dI_t$ and use units $128K$ as there. Again put $M=(n-4d)/(128K)$, $\sigma_3=d(P-1)/(8K)$, and $\sigma_i=0$ for $i\ne3$. The $D$ term now contributes $P\sigma_i$ on constants only. Use the same main pairs $F_i\otimes U\pm F_j\otimes E$ with margins $x_i,y_i$. Their contributions are $P x_i+y_i$ on contrasts and $y_i$ on constants.

An ordinary unit of a full $F_i\otimes L$ represents multiplicity two in the block assertion. A pair of opposite sign choices on disjoint supports represents one of each, with Gram the average of the two squares in our units. Every use of $A,B,E,V,T$ below is inside such full signs or complementary supports.

## Coping with the fractional units

Take tail widths $s_0,s_1$ with the same inequalities, Hadamard property, residues and integer $h$ as in the widths section of [Power_saving.md](Power_saving.md). In particular
\[
 s_j\equiv -4B_j\bmod32K,\quad n-s_0-s_1=th,\quad s_j\ge h,\quad
 (1.9-o(1))n/t\le n-ts_j\le(2+o(1))n/t .
\]
Put $s_2=s_3=0$. Besides $D$ and the main pairs we will use blocks whose net contributions in sector $i$ are $a_i$ on every contrast and $c_i$ on the constant. The required margins are then
\[
  \xi_i=(c_i-a_i)/P,\qquad x_i=s_i/(32K)+\xi_i+\sigma_i,
                 \qquad y_i=M-Px_i-a_i.                         \tag{1}
\]

For $j=0,1$ we start with $b_j=B_j/(8K)$ units of $T$, and put $L_j=(q+1)b_j$, an even integer. Use $L_j$ copies of the pair
\[
             F_j\otimes(V+B)\ \pm\ F_3\otimes (A-E).
\]
The supports partition the square. In sector $j$ the square values of $T$ are $(P(q+1),0,0,P)$ in order $X,Y,Z,\mathbf1$, and those of $V+B$ are $(0,P,P,P)$. Thus
\[
              a_j=P L_j,\quad c_j=P(L_j+b_j),\quad \xi_j=b_j .
\]
In particular $x_j$ is integral, $x_j\sim M/P$, and
\[
     (0.475-o(1))M/P\le y_j\le(0.5+o(1))M/P ,
\]
because $P(L_j+b_j)=O(q^3 g)=o(M/P)$ for $\delta<1$.

## Two ways to remove a difference

Set $L_2=0$, $L_3=L_0+L_1$. Sector $i=2,3$ has received $L_i$ copies of $(A-E)^2$ from the other sectors. Within each such sector use the following three choices with $F_i$ understood.

* One ordinary unit $T$.
* One pair $V+B\pm(A-E)$, called $Z_*$ below.
* One group $W_*$ of four ordinary units, one $V+A+B-3E$ and three $V+B-A+E$.

All are signs. In $W_*$ the terms linear in $V$ vanish on summing squares, since $-3+3=0$. Direct substitution gives the table, with $a$ the common $Y,Z$ value.

| contribution | $a$ | $X$ value minus $a$ | constant $c$ |
|---|---:|---:|---:|
| $(A-E)^2$ | $1$ | $q(q-2)$ | $(q-1)^2$ |
| $T$ unit | $0$ | $P(q+1)$ | $P$ |
| $Z_*$ | $P+1$ | $-2q$ | $2P-2q+1$ |
| $W_*$ | $4P+12$ | $-12q$ | $4P-12q+12$ |

In particular six $Z_*$ may be replaced by one $W_*$ without changing the difference. Use $w_i$ units $T$ and start with
\[
        Z_i=z_i+\frac{P+q}{2}w_i,\qquad z_i=(q-2)L_i/2
\]
pairs $Z_*$. This equalizes the three contrast spaces. Make $v_i$ replacements, with $6v_i\le Z_i$. We get
\[
  a_i=L_i+(P+1)Z_i+(-2P+6)v_i,\qquad
  \xi_i=z_i+\frac{P-q}{2}w_i-6v_i.
\]

## Integer margins

Put $w=w_2+w_3$, $v=v_2+v_3$. From (1) the required equality $\sum x_i=\sum y_i$ is
\[
 (P+1)w-8v=C_*=
 \frac{4M-(P+1)(x_0+x_1+\sigma_3+z_3)-a_0-a_1-L_3-(P+1)z_3}{P}. \tag{2}
\]
The numerator is even since $P$ is odd and $L_3$ is even. To check divisibility by $P$, multiply by $32K$. The terms $s_0+s_1$ cancel $n$ modulo $P$. The contribution $32K\sigma_3=4d(P-1)$ handles the $-4d$. The residual in the bracket being subtracted, before scaling, is
\[
     b_0+b_1+2z_3+L_3=b_0+b_1+(q-1)L_3=P(b_0+b_1),
\]
whose multiple by $32K$ is divisible by $P$. Thus $C_*$ is an even integer. It satisfies $C_*\sim2M/P$ since $z_3,\sigma_3=O(Pg)=o(M/P)$ and $a_0,a_1=o(M)$.

Choose $w$ least with $(P+1)w\ge C_*+32P$ and $(P+1)w\equiv C_*\bmod8$. This is possible since $P\equiv1\bmod8$. Then $w\sim2M/P^2$, and (2) gives an integer $4P\le v<5P$. From (1)
\[
 y_i=M-D_i-D_w w_i+(8P-6)v_i,\quad
 D_i=P\sigma_i+L_i+(2P+1)z_i,\quad D_w=P^2+(P+q)/2,\quad i=2,3 .
\]
Here $D_i=o(M)$. The total $Y=y_2+y_3$ is independent of the split. Since $x_2+x_3\sim M/P$, (2) gives $(2-o(1))M/P\le Y\le(3+o(1))M/P$.

Take
\[
 w_2=\left\lceil (M-D_2-Y/2)/D_w\right\rceil+1,\qquad
 v_2=\left\lfloor (D_w w_2-(M-D_2-Y/2))/(8P-6)\right\rfloor .
\]
Then $w_2,w_3\sim M/P^2$, $0\le v_2<P/2$ and $v_3>0$ on taking remainders. Since $Z_i\asymp M/P\gg P$ with divergent ratio, both replacement counts are feasible. The margins satisfy $y_2,y_3=Y/2+O(P)>0$ and $x_2,x_3\sim M/(2P)$. This proves that the table exists, with all list multiplicities $o(n)$ and a bounded number of distinct lists.

The final square and the two appended rectangles in [Power_saving.md](Power_saving.md) therefore work for this $q$. There is no primality or other restriction on $q$ beyond the stated congruence and range. It remains to attain the widths. 

