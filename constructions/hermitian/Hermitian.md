# Splitting a sign core using a Hermitian conference matrix

This note separates a numerical conference input from a small matrix problem. The worked example gives a real $H(1132)$, an already known order. No priority is claimed for the conference array or the small example. The two-sector decomposition is related to [Jedwab and Pender, Propositions 9–10 and Result 11](https://arxiv.org/html/2408.08472v1) and the support construction in [A three-entry approach to real Hadamard matrices, §5](https://arxiv.org/html/2612.25699v1).

## A sufficient condition

Let $L$ be a quaternary conference matrix of order $h+1$ with $LL^*=hI$, zero diagonal and fourth roots of unity elsewhere. Suppose it is Hermitian or complex symmetric. Normalize the first row and column to have all ones off the diagonal by a diagonal unitary similarity in the Hermitian case and a diagonal unitary congruence in the symmetric case. Write the remaining core as $B+iC$. For $\epsilon=-1$ in the Hermitian case and $+1$ in the symmetric case,
\[
 B^\top=B,\quad C^\top=\epsilon C,\quad B\mathbf 1=C\mathbf 1=0,\quad
 BB^\top+CC^\top=hI-J,\quad BC^\top=CB^\top .
\]
The supports of $B,C$ partition the off-diagonal positions.

Let $D,E$ be commuting symmetric matrices of order $h$ with $D$ zero on the diagonal and signs elsewhere, $E$ a sign matrix, and $D^2+E^2=(2h-1)I$. Result 11 cited above supplies such circulants whenever $2h-1$ is a prime power congruent to one modulo four.

**Proposition.** The following additional input suffices for a real Hadamard matrix of order $4t(2h+1)$. All seven matrices below are ternary of order $4t$, with row Gram matrix equal to their stated weight times the identity.

* $\Delta,U,V$ have weight $t$. The weights of $P,Q,Z$ are $2t$, that of $X$ is $3t$.
* $|P|=|Q|$, $|P|+|U|+|V|=J$, $|\Delta|+|V|+|Z|=J$, $|\Delta|+|X|=J$ entrywise.
* $U,V,Z$ are pairwise anti-amicable, meaning $UV^\top+VU^\top=0$ and likewise for the other pairs. Also $\Delta,X$ are anti-amicable.
* $PQ^\top+QP^\top=0,\ P\Delta^\top+\Delta P^\top=0,\ Q\Delta^\top+\epsilon\Delta Q^\top=0$.

**Proof.** Put $p=2h+1$ and form
\[
 A=\Delta\otimes I+P\otimes B+Q\otimes C,\qquad
 F=U\otimes D+V\otimes E+Z\otimes I.
\]
The two support identities give complementary supports both on and off the diagonal in the $h$ coordinate. All mixed terms in $AA^\top$ vanish by the last three equations and the core identities. Those in $FF^\top$ vanish by anti-amicability and commutation. Hence
\[
 AA^\top=tpI-2tI_{4t}\otimes J_h,\qquad FF^\top=tpI .
\]
With $M=\left(\begin{smallmatrix}A+F&A-F\\A-F&A+F\end{smallmatrix}\right)$ and $\Pi=\mathbf1_2\otimes I_{4t}\otimes\mathbf1_h$ we get
\[
 MM^\top=4tpI-4t\Pi\Pi^\top,\qquad M\Pi=2\Pi\Delta.
\]
The same border calculation as in [Product.md](Product.md) gives the real Hadamard matrix
\[
 \begin{pmatrix}M&\Pi(\Delta+X)\\
 (\Delta+X)\Pi^\top&\Delta-X\end{pmatrix}.
\]
Indeed $(\Delta+X)\Delta^\top(\Delta+X)=2t(X-\Delta)$ and $\Pi^\top\Pi=2hI$. $\square$

For a complex symmetric conference, **every** $T$-system of order $t$ supplies the small input. Take Baumert–Hall units $U_0,\dots,U_3$ from the linear operator in [Product.md](Product.md). Set $\Delta=U=U_0,\ V=U_1,\ P=Z=U_2+U_3,\ Q=U_3-U_2,\ X=U_1+U_2+U_3$. The last sign $\epsilon=+1$ is essential here.

For a Hermitian conference and $t=1$, let $T$ have successive entries $1,1,1,-1$ on the cyclic superdiagonal of order four. Use
\[
 \Delta=U=I,\quad V=T^2,\quad P=T-T^\top,\quad Q=T+T^\top,\quad
 R=\operatorname{diag}(1,1,-1,-1)T,\quad Z=R-R^\top.
\]
Take $X$ to be any skew conference of order four. Here $T^4=R^4=-I$, $T^2$ anticommutes with $R$, and the displayed matrices satisfy the conditions directly.

## A concrete input of order 142

The program [hermitian.py](hermitian.py) stores three integers for three signs per position in $C_{71}$, with the bit at position $j$ recording a minus sign. Replace the first entry of the first sequence by zero. Form the corresponding circulants $A,U$ and reverse circulant $W$. These were obtained by searching orbits of the multiplier 5. Direct integer evaluation gives $A=A^\top$ and
\[
 2A^2+UU^\top+W^2=282I .
\]
Put $Y=(U+iW)/(1+i)$. The identities $UW=WU^\top$, $U^\top W=WU$, and $AW=WA$ imply that $Y$ commutes with $A$ and $YY^*=Y^*Y=141I-A^2$. Thus
\[
             L=\begin{pmatrix}A&Y\\Y^*&-A\end{pmatrix}
\]
is Hermitian quaternary conference of order $142$. Real and imaginary parts of $Y$ are $(U+W)/2$ and $(W-U)/2$.

For clarity the script also constructs $D,E$ directly. Over $\mathbf F_q$ for $q=281$ take the quadratic extension with basis $1,\omega$, $\omega^2=d$ nonsquare. On projective points the norm-one subgroup acts with kernel $\{\pm1\}$ and two orbits of length $h=141$. The points represented by $1,\omega$ lie in opposite orbits since $-d$ is nonsquare. If $\gamma$ generates the projective action, the first rows used for $D,E$ are $\chi(y_j),\chi(x_j)$ for $\gamma^j=x_j+\omega y_j$, with $\chi$ the quadratic character extended by zero. The two lists are symmetric since $\gamma^{-j}=x_j-\omega y_j$ and $\chi(-1)=1$. For the Paley matrix indexed by representatives $\gamma^j,\omega\gamma^j$ and entries $\chi(\det(u,v))$, multiplication by $\gamma$ preserves determinants. Thus its first block row is $[D,E]$. Distinct rows are orthogonal because the two determinant forms are independent, and on nonzero vectors their character product sums to zero. This product is constant on projective points, each represented $q-1$ times. The row norm squared is $q$.

Running the script using Python with NumPy checks the actual $1132$ by $1132$ integer Gram matrix, including both border blocks. There is no dependence on numerical tolerances.
