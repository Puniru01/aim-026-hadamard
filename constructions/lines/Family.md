# Real Hadamard matrices of order $16q^2+12$ for prime powers $q\equiv3\pmod8$


**Theorem.** For every prime power $q\equiv3\pmod8$ there is a real Hadamard matrix of order $16q^2+12$. A fixed array on four projective directions works for every such $q$.

The relevant precedents are the mixed Goethals–Seidel border of [Egan et al., Theorem 6](https://arxiv.org/html/2610.27175v3) and their examples at $q=19,23$ near Table 5. The alternating line extension and the corresponding Fourier calculation also appear in [Kline, Lemma 5](https://hexagonmath.org/pdf/2612.01808v2#page=4), in the setting of regular orders $4(pr)^2$. Here the extra terms at the origin, the four Walsh frequencies, and the width-twelve border give a different order formula. We prove the full assembly below. The present theorem includes $19$ and does not include $23$. No claim of priority or of a survey of all previously attainable orders is made here.

## 1. The direction seed

Write $Q=\mathbb F_2^2=\{0,1,2,3\}$ using binary labels. Put $W_{\xi h}=(-1)^{\xi\cdot h}$. The normalized Walsh matrix $W/2$ is orthogonal and symmetric. Indices $i$ of generators, $k$ of seed directions and $\xi$ of Walsh frequencies all run from $0$ to $3$.

The following eight matrices have rows indexed by $k$ and columns indexed by $i$.
\[
\begin{array}{ll}
 A_0=\begin{pmatrix}1&0&0&0\\1&0&0&0\\1&0&0&0\\-1&0&0&0\end{pmatrix}
 &B_0=\begin{pmatrix}0&-1&-1&-1\\-1&0&-1&-1\\-1&1&0&-1\\-1&1&1&0\end{pmatrix}\\[4pt]
 A_1=\begin{pmatrix}1&0&0&0\\-1&0&0&0\\-1&0&0&0\\1&0&0&0\end{pmatrix}
 &B_1=\begin{pmatrix}0&-1&-1&-1\\-1&0&-1&1\\-1&1&0&-1\\-1&-1&1&0\end{pmatrix}\\[4pt]
 A_2=\begin{pmatrix}0&0&1&-1\\0&1&-1&0\\0&-1&1&0\\0&0&-1&1\end{pmatrix}
 &B_2=\begin{pmatrix}-1&-1&0&0\\0&-1&0&-1\\0&0&-1&-1\\0&1&0&-1\end{pmatrix}\\[4pt]
 A_3=-A_2
 &B_3=\begin{pmatrix}1&1&0&0\\0&-1&0&-1\\0&0&-1&1\\0&1&0&-1\end{pmatrix}.
\end{array}
\]
Denote rows by $\alpha_{\xi,k},\beta_{\xi,k}$ and extend them to all integers $k$ by
$\alpha_{\xi,k+4}=-\alpha_{\xi,k}$ and $\beta_{\xi,k+4}=-\beta_{\xi,k}$.
The physical rows $a_k(h),b_k(h)$ are the inverse Walsh transforms in $\xi$, for instance
\[
                 a_k(h)=\tfrac12\sum_{\xi}W_{\xi h}\alpha_{\xi,k}.
\]

Here are the finite properties used in the proof.
1. Every $a_k(h),b_k(h)$ is ternary, with exactly one nonzero of modulus one at each corresponding pair of positions. Also $\sum_{k=0}^3 a_k(h)=(1,0,0,0)$.
2. For $v=(0,1,1,1)$ we have $v\cdot\alpha_{\xi,k}=0$ and $\|\alpha_{\xi,k}\|^2+\|\beta_{\xi,k}\|^2=4$.
3. The row Gram of the extended $\beta$ sequence is invariant under simultaneous shift of both indices. In fact $B_\xi B_\xi^\top$ has the form
\[
 \begin{pmatrix}
 c&t&0&-t\\t&c&t&0\\0&t&c&t\\-t&0&t&c
 \end{pmatrix}.
\]
This implies the claim for all indices by the extension rule.

These statements are direct substitutions. For (1) an alternative check is that each column in $\xi$ of $\alpha\pm\beta$ at fixed $k,i$ is either a signed double unit vector or a vector of four signs of product $-1$. The inverse transform of either type is a sign vector. Function `seed()` in [check.py](check.py) verifies all three properties by exact integer arithmetic.

## 2. Propagation along the projective line

Take $V=\mathbb F_{q^2}$ as a plane over $\mathbb F_q$ with any ordered basis. Write $\chi$ for the quadratic character of $\mathbb F_q$ extended by zero. Put $n=q+1=4r$ with $r$ odd. Choose $\theta$ primitive in $\mathbb F_{q^2}^\times$ and $v_j=\theta^j$ for all integers $j$. The $v_j$ for $0\le j<n$ give one representative per line. More generally this holds for any $\theta$ of projective order $n$, whose norm is then a nonsquare, since writing it as a power of a primitive element requires an exponent coprime to $n$ and hence odd.

Define
\[
 C_{jk}=\chi(\det(v_j,v_k)),\qquad 0\le j,k<n.
\]
This matrix satisfies $C^\top C=CC^\top=qI$. The diagonal of the row Gram is $q$. For two independent $v_j,v_l$, the linear map $z\mapsto(\det(v_j,z),\det(v_l,z))$ is invertible. Summing the product of the two quadratic characters over all nonzero $z$ therefore gives zero. Each line contributes $q-1$ times the product for its representative.

Multiplication by $\theta$ has determinant the norm of $\theta$. Thus with $c_d=\chi(\det(1,\theta^d))$ we have
\[
                     C_{jk}=(-1)^j c_{k-j},
           \qquad c_{d+n}=-c_d .
\]
Likewise $\beta_{\xi,k+n}=-\beta_{\xi,k}$ since $r$ is odd. Consequently
\[
 Z_{\xi,j}=\sum_{k=0}^{n-1} C_{jk}\beta_{\xi,k}
       =(-1)^j\sum_{d=0}^{n-1} c_d\beta_{\xi,j+d}.
\]
Property (3) shows that the squared norm of the last expression is independent of $j$. Summing the squared norms and using $C^\top C=qI$ gives
\[
                    \|Z_{\xi,j}\|^2=q\,\|\beta_{\xi,j}\|^2 .       \tag{1}
\]
This way of using a negacyclic Gram requires neither individual entries of $Z$ nor their sign distribution to be controlled.

## 3. Four sign functions and their exact correlations

On $G=Q\times V$ define the four functions by a vector $f$. For $u(h)=1-2[h=0]$ set
\[
 f(h,0)=(1,u(h),u(h),u(h)),\qquad
 f(h,t v_j)=a_j(h)+\chi(t)b_j(h)
      \quad (0\le j<n,\ t\in\mathbb F_q^\times).
\]
These are signs by property (1). Use the displayed range of representatives in this definition. In particular the extension of $\alpha$ in §1 does not change the chosen representatives. The $r$ successive groups of four $a$ rows have alternating signs, so summing over all directions gives $(1,0,0,0)$ for every $h$. Thus the coset sums on $S=\{0\}\times V$ are
\[
          s(h)=\sum_{z\in V} f(h,z)=(q,u(h),u(h),u(h)).           \tag{2}
\]

Put $m=4q^2+3$. We claim the unnormalized periodic correlation identity
\[
   P_f(w)=\sum_{g\in G} f(g)\cdot f(g+w)
        =4m[w=0]-16[w\in S]+4.                                  \tag{3}
\]
Use the unnormalized Fourier transform on $V$ and the normalized $W/2$ on $Q$. The product transform of $f$ has squared norm one fourth of the unnormalized Fourier transform of $P_f$. When the $V$ character is trivial, (2) gives vector $(2q,1,1,1)$ at $\xi=0$ and $(0,-1,-1,-1)$ at each $\xi\ne0$. Their squared norms are $m$ and $3$, as required by (3).

Fix a nontrivial additive character $\psi$ of $\mathbb F_q$. Each nontrivial character on $V$ has the form $z\mapsto\psi(t\det(v_j,z))$ for some $j$ and $t\in\mathbb F_q^\times$, by nondegeneracy and counting. Its sum over the nonzero vectors of line $k$ is $q[j=k]-1$. With the additional factor $\chi$ on the line parameter the sum is $\tau\chi(t)C_{jk}$, where $\tau=\sum_x\chi(x)\psi(x)$ is purely imaginary with squared modulus $q$. Indeed conjugation gives a factor $\chi(-1)=-1$, and in $|\tau|^2$ putting $x=ay$ for $y\ne0$ gives $\sum_a\chi(a)(q[a=1]-1)=q$.

After subtracting the sum of $a$ rows from $f(h,0)$ the normalized Walsh transform is $T_\xi=v$ for $\xi=0$ and $T_\xi=-v$ otherwise. Thus at the chosen character and any $\xi$ the transformed vector is
\[
                 T_\xi + q\alpha_{\xi,j}+\tau\chi(t)Z_{\xi,j}.
\]
Its squared norm is
\[
  3+q^2\|\alpha_{\xi,j}\|^2+q\|Z_{\xi,j}\|^2
           =3+4q^2=m
\]
by (1) and property (2). This completes the proof of (3) by Fourier inversion.

## 4. A fixed border of width twelve

Use
\[
 \Lambda=\begin{pmatrix}1&2&3&4\\-2&1&4&-3\\-3&-4&1&2\\-4&3&-2&1\end{pmatrix}.
\]
In a $4\times4$ block matrix $M$ indexed starting at zero, the entry in block $(i,j)$ at $(x,y)\in G^2$ is
$\operatorname{sgn}(\Lambda_{ij}) f_{|\Lambda_{ij}|-1}(d)$, with $d=y-x$ on the diagonal, $d=x+y$ off the diagonal in block row or column zero, and $d=-x-y$ otherwise. Then
\[
                    MM^\top=I_4\otimes [P_f(y-x)]_{x,y\in G}.
\]
For instance, writing $A_i=[f_i(y-x)]$ and $R$ for inversion, the block rows are
\[
 \begin{pmatrix}
 A_0&A_1^\top R&A_2^\top R&A_3^\top R\\
 -A_1^\top R&A_0&A_3R&-A_2R\\
 -A_2^\top R&-A_3R&A_0&A_1R\\
 -A_3^\top R&A_2R&-A_1R&A_0
 \end{pmatrix}.
\]
The $A_i$ and their transposes commute by abelian convolution, and $RA_i=A_i^\top R$. In the block Gram each off-diagonal sum therefore cancels in pairs, and the diagonal sums are the stated correlations.

Let $\Pi$ be the block diagonal incidence matrix projecting the four copies of $G$ to four copies of $Q$, so its entries are $[i=j][h=g]$ for row $(i,h,z)$ and column $(j,g)$. Let $D$ be the same array as $M$ over $Q$ with generators $s$ from (2). Then $M\Pi=\Pi D$ and $\Pi^\top\Pi=q^2 I_{16}$. Define $12\times16$ sign matrices indexed by $l\in\mathbb Z/3$, $t,i,h\in Q$ via
\[
 E_{(l,t),(i,h)}
      =W_{ti}W_{1+((l+\lfloor i/2\rfloor)\bmod 3),h},\qquad
 F_{(l,t),(i,h)}=(-1)^{[i=0]}E_{(l,t),(i,h)} .
\]
Both have pairwise orthogonal rows and are balanced on every four-column block, hence
$E^\top E=F^\top F=16P$, where $P=I_4\otimes(I_4-J_4/4)$. Here $J_4$ is the all-ones matrix. The identity (3), summed over cosets, gives $DD^\top P=D^\top DP=12P$. The matrix $D$ preserves the image and kernel of $P$.

Put $K=-F D^\top E^\top/16$. Then $KK^\top=12 I$. We check its entries. Multiplication of $E D F^\top/16$ at labels $(l,t),(l',t')$ gives $-1/2$ times the sum of the signs
\[
 \operatorname{sgn}(\Lambda_{ij})(-1)^{[j=0]}W_{ti}W_{t'j}
\]
over $i\ne j$ with $l+\lfloor i/2\rfloor=l'+\lfloor j/2\rfloor$ modulo three. For $l=l'$ these are the four directed pairs inside $\{0,1\},\{2,3\}$. The four $\Lambda$ signs multiply to $+1$ and the column correction contributes $-1$. For $l\ne l'$ these are the four pairs in one of the two crossing rectangles. The $\Lambda$ signs multiply to $-1$ and the column correction contributes $+1$. The $W$ factors have product $+1$ in either case. The sum of four signs of product $-1$ is $\pm2$, proving that $K$ has sign entries.

Finally
\[
                 H=\begin{pmatrix}M&\Pi E^\top\\ F\Pi^\top&K\end{pmatrix}
\]
is a sign matrix of order $4m$. The top Gram block is $MM^\top+16\Pi P\Pi^\top=4m I$ by (3). The bottom block is $(16q^2+12)I$. The cross block is $\Pi(D F^\top+E^\top K^\top)=0$. This proves the theorem.

## 5. Concrete instances

For $q=347$, take $\mathbb F_{347^2}=\mathbb F_{347}[i]$ with $i^2=-1$ and $\theta=4+i$. The certificate checks projective order $348$ and nonsquare norm by integer arithmetic. This gives a fully specified $H(1\,926\,556)$ with $m=481\,639$ prime. The arithmetic facts
\[
 m-2=13\cdot37049,\qquad
 2m-1=7\cdot241\cdot571,\qquad
 4m-1=3\cdot5\cdot128437
\]
exclude the most direct prime-power instances of Kiyasu–Yamada at $m-2$ and Paley at $2m-1$ or $4m-1$. They do not exclude all earlier constructions. For $q=67$ one obtains $H(71\,836)$ with $\theta=2+i$.

In this directory run `py -B check.py` to check the finite seed, border and several examples. For prime inputs, `full_rows(q,functions(q)[1])` in [check.py](check.py) generates the entries of $H$ by rows. The program uses direct bit-packed Hamming distances, with no floating point. The full row Gram was tested at $q=3,11,19$ (the default reruns this only through $11$). All group shifts were also tested directly at $q=43,59,67$. At $q=347$ the program tested all $1396$ shifts with one representative per scalar orbit in the plane, including zero and all four $Q$ shifts. To justify this reduction, the part of $f$ from the $a$ rows and the origin is even under negation and the $b$ part is odd. Their cross correlations cancel since $-h=h$ on $Q$. In each part separately, scaling the plane by a nonzero scalar multiplies all entries by the same sign. Hence each correlation is constant on those orbits. None of these finite checks substitutes for the proof for arbitrary prime powers.

