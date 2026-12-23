# A border of width $4t$ and a product with quaternary Legendre pairs

All groups below are finite abelian. For a vector of functions $f$ let $P_f(s)=\sum_{x,i} f_i(x)\overline{f_i(x+s)}$. A $T$-system on a group $Q$ of order $t$ consists of four ternary functions $T_i$ with exactly one nonzero entry at each point and $P_T=t\delta_0$.

## 1. The border

**Theorem.** Let $S\le G$, $|S|=v$, $Q=G/S$, $|Q|=t$. Suppose four sign functions satisfy
\[
                  P_f=4t(v+1)\delta_0-4t\mathbf 1_S.             \tag{1}
\]
Write $c_i(y)=\sum_{x+S=y}f_i(x)$. Each $c_i$ may independently be translated, inverted or negated. In each of the following cases there is a real Hadamard matrix of order $4t(v+1)$.

* $v$ is odd.
* $v$ is even and the four $c_i/2$ have disjoint ternary supports covering $Q$ after the allowed changes. In particular this holds automatically at $t=3$.

**Proof.** Summing (1) over cosets gives $P_c=4t\delta_0$. Each change of $c_i$ lifts to the corresponding change of $f_i$, leaving (1) invariant. When $v$ is odd the $4t$ entries of $c$ are odd integers with sum of squares $4t$, hence all signs. When $v$ is even the entries are even. If $t=3$, the sum of squares of $c_i/2$ is three, so exactly three entries are signs and all others vanish. Two entries in one function and a singleton in another would give nonzero correlation at a nonzero shift. Three in one function would give an odd correlation there. Thus the three entries lie in distinct functions, and translations suffice to separate them.

Use the Goethals–Seidel operator $\mathcal G$ with the conventions and Gram identity in [Family.md, §4](../lines/Family.md). Set $M=\mathcal G(f)$, $D=\mathcal G(c)$ and let $\Pi$ be the incidence matrix of the map from four copies of $G$ to four copies of $Q$. Then
\[
       MM^\top=4t(v+1)I-4t\Pi\Pi^\top,\quad M\Pi=\Pi D,\quad
       \Pi^\top\Pi=vI,\quad DD^\top=4tI .
\]
It suffices to find Hadamard matrices $E,F$ of order $4t$ making $K=-F D^\top E^\top/(4t)$ a sign matrix. Indeed $KK^\top=4tI$, and the cross term in the Gram of
\[
                 \begin{pmatrix}
                   M & \Pi E^\top\\ F\Pi^\top&K
                 \end{pmatrix}
\]
vanishes by $DF^\top+E^\top K^\top=0$. Both diagonal Gram blocks are $4t(v+1)I$.

If $v$ is odd take $E=F=D$. If $v$ is even put $T=c/2$, now a $T$-system. We give the needed Baumert–Hall units explicitly. For a real vector $b=(b_0,b_1,b_2,b_3)^\top$ let $L(b)$ be
\[
 \begin{pmatrix}
 b_0& b_1& b_2& b_3\\
 -b_1& b_0& b_3&-b_2\\
 -b_2&-b_3& b_0& b_1\\
 -b_3& b_2&-b_1& b_0
 \end{pmatrix}.
\]
Since $L(b)^\top L(b)=\|b\|^2 I$, the operator $\mathcal G(L(b)T)$ has Gram $t\|b\|^2 I$. Each entry is a single signed variable. With $U=\mathcal G(T)$ and $X=\mathcal G(L(0,1,1,1)T)$ this gives
\[
            UU^\top=tI,\qquad XX^\top=3tI,\qquad
            UX^\top=-XU^\top.
\]
The matrices $U\pm X$ are Hadamard and $D=2U$. Choose $F=E^\top=U+X$. Then
\[
      (U+X)U^\top(U+X)=2t(X-U),\qquad K=U-X ,
\]
as required. $\square$

## 2. A product

**Corollary.** Suppose $(a,b)$ is a quaternary Legendre pair on a group $S$ of even order $v$. If a $T$-system exists on $Q$ of order $t$, there is a real Hadamard matrix of order $4t(v+1)$.

Here $a,b$ take values among the fourth roots of unity and $P_{(a,b)}=2(v+1)\delta_0-2\mathbf 1_S$. The key complex product is the formula of [Kline, Proposition 4](https://hexagonmath.org/pdf/2612.01808v2#page=3). We use its nonconstant spectrum and then assemble the preceding border. For quaternary Legendre pairs see [Jedwab and Pender](https://arxiv.org/abs/2408.08472). No assertion of priority is intended.

**Proof.** The squared moduli of the two sums add to two. Each sum is divisible by $1+i$ since $v$ is even. After interchanging and rotating the inputs by fourth roots, put $f=(1+i)a$, $g=(1-i)b$ with sums $2$ and $0$ respectively. On $Q$ set $z=T_0+iT_1$, $w=T_2+iT_3$. On $Q\times S$ define four real sign functions $B_i$ by
\[
 \binom{B_0+iB_2}{B_1-iB_3}(y,x)
  =
  \begin{pmatrix}
     z(y)&w(y)\\
     -\overline{w(-y)}&\overline{z(-y)}
  \end{pmatrix}
  \binom{f(x)}{g(x)}.
\]
Each output is a fourth root times one of $f(x),g(x)$, so both real coordinates are signs. At a character $(\chi,\psi)$ the two complex outputs have total squared Fourier norm
\[
    C(\chi) A(\psi),\qquad
    C(\chi)=|\widehat z(\chi)|^2+|\widehat w(\chi)|^2,\qquad
    A(\psi)=4(v+1)-4v[\psi=1].
\]
This follows from orthogonality of the two columns of the transformed matrix. Averaging with the value at $(\chi^{-1},\psi^{-1})$ gives the squared Fourier norm of the four real outputs. Since $(C(\chi)+C(\chi^{-1}))/2=t$ by the $T$-identity, the real norm is $t A(\psi)$. This gives (1) for $S$ embedded as the second factor. The four coset sums, divided by two, are
\[
                 T_0(y),\quad -T_2(-y),\quad T_1(y),\quad -T_3(-y).
\]
After inversion of the second and fourth functions their supports partition $Q$. The theorem applies. $\square$
