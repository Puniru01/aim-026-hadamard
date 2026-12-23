# Bounded integer shapes with a prescribed near-isotropic moment

Part II of [the worst-case theorem](Worst_case.md). We use the matrices $P,J,M,B,E,Z,Q,T$ of the [integer presentation](Radix_presentation.md) and the main proof. All norms on single entries below are absolute values. On vectors the max norm is used unless specified. On matrices the norm denoted by $\infty$ is maximum absolute row sum.

**Lemma.** Fix the power of three $R$ sufficiently large, and then fix the integer $V$ sufficiently large. For all large $p$, given a real mean $m$ and a symmetric real raw second moment $H$ satisfying
\[
                        \|m\|_\infty,\ \|H-VI\|_\infty\le l^{-30},
\]
there is a probability distribution on shapes $a\in\Lambda$ with those moments and with $\|a\|_\infty\le 2V-2$.

We first sample integer coefficients of $J$ to determine the projection exactly. The key bound is on the sum of absolute coefficients **in each block** of $Q$. A further random vector in $\ker P$ and a rounding step will give the specified moments in all coordinates.

## 1. Projected moments and matrix estimates

Reserve the rounding covariance and put
\[
 S=H-mm^\top-BB^\top/4,\qquad D=P S P^\top .
\]
These are positive definite for large enough $V$ since $B$ has bounded row and column norms independent of $V$, and $P$ has full row rank. We seek an integer vector $x=(\alpha,\beta,\gamma)$ with mean and raw second moment
\[
 m_x=M^{-1}P m,\qquad H_x=M^{-1}P(H-BB^\top/4)P^\top M^{-\top}.
 \tag{1}
\]
In the notation of the main proof let
\[
 W=\begin{pmatrix}Q&-T\\-I&Q^\top\end{pmatrix},\qquad
 L=W^{-1}\binom E0,\qquad
 D_*=W^{-1}W^{-\top},\qquad \tau=9V/8.
\]
The inverse on inputs $(a,d)$ is given by
\[
        \beta=N(a+Qd),\qquad\alpha=Q^\top\beta-d,\qquad N=(kI-T)^{-1}.
\]
In particular $N$ has row and column norms at most $1/(k-1)$, $W^{-1}$ has those norms $O(k)$, and each entry of $L$ is bounded by $2/k$. Setting $Z=0$ in $M$ gives an inverse with these same $O(k)$ norm bounds, in view of its block form with $L$ in the final column block. The perturbation $Z=O(l^{-50})$ keeps these bounds by the Neumann series. Since $PB=0$, (1) and the estimate on $PP^\top$ give, entrywise,
\[
 m_x=O(l^{-25}),\qquad
 H_x=\begin{pmatrix}
      2V D_*+\tau LL^\top&\tau L\\
      \tau L^\top&\tau I_b
       \end{pmatrix}+O(l^{-25}).
 \tag{2}
\]
The constants in this error can depend on the fixed choices of $V,R$.

We record more precise block estimates on $D_*$. For matrices on the first two sets of variables use the norm
\[
           \|Y\|_*=\max_I \sum_J\|Y_{I,J}\|_{\rm op}
\]
where $I,J$ range over full blocks of size $m_Q$ in the corresponding sets, and the operator norm is Euclidean. This norm is submultiplicative. Both $T$ and $T^\top$ have norm at most 2, while $Q,Q^\top$ have norm $\sqrt k$. Direct multiplication gives
\[
 D_{*,\beta\beta}=(k+1)NN^\top,\qquad
 D_{*,\alpha\beta}=Q^\top(I+T)NN^\top,\qquad
 D_{*,\alpha\alpha}=Q^\top N(I+TT^\top/k)N^\top Q .
\]
For the last identity expand the inverse expression for $\alpha$ and insert $I=Q^\top Q/k$. Since $kN=I+O(1/k)$ in the block norm and likewise for its transpose,
\[
 k^2 D_*= k I+
   \begin{pmatrix}0&Q^\top(I+T)\\(I+T^\top)Q&0\end{pmatrix}+Y,
 \qquad \|Y\|_*=O(1).                                      \tag{3}
\]
Here the implied constant is independent of $R$. In particular all off-diagonal entries of $k^2 D_*$ are absolutely bounded and the diagonal entries are $k+O(1)$.

A cluster consists of $R+1$ consecutive positions within one block in the tensor partition $Q_{k/R}\otimes Q_R$. Each block contains $k/R+1$ clusters. Between any two clusters in a single block a submatrix of $Q^\top$ has operator norm at most $\sqrt R$. A shifted cluster meets at most two clusters. Thus $Q^\top(I+T)$ costs at most $3\sqrt R$ per cluster pair and touches at most two full column blocks in a full block row. The transpose has the same bounds.

We use a sampling fact twice. From a set of size $m_0$ one can sample a random subset with common inclusion probability $a$, pairwise independent indicators and size at most $\lceil m_0 a\rceil+1$. Indeed prescribe a random size of mean $m_0 a$ and second factorial moment $m_0(m_0-1)a^2$, then take a uniform subset of that size. The distribution on adjacent integers minimizes the second moment at the given mean, so gives no more than the binomial target. The mixture of 0 and $\min(m_0,\lceil m_0a\rceil+1)$ at the same mean gives at least the target. Interpolation works. Thinning the retained entries independently allows any individual probabilities up to $a$.

## 2. Realizing the last coordinates

First use a very small amount of probability to enter the mean and the errors in cross entries involving the last $b$ variables in (2). For a desired mean at coordinate $i$ use its absolute value as mass at the appropriately signed $e_i$. For an off-diagonal error $\delta$ involving $\gamma$ use total mass $|\delta|$ split evenly between the two signs of $e_i+\operatorname{sgn}(\delta)e_j$. These account for the desired mean, the off-diagonal $\gamma,\gamma$ entries and the deviations from $\tau L$ in the other cross entries involving $\gamma$. The mass and all diagonal costs are $O(l^{-23})$.

For each $\gamma_j$ the remaining raw diagonal is $t_j=\tau+O(l^{-23})$. Take $c=\lceil10\sqrt{b\tau}\rceil$. With probability $t_j/c^2$ take $\gamma=c e_j$ up to a uniform sign. Use disjoint events over $j$. On this event take the first $2G$ positions up to the same sign to have entries in $0,\pm1$, with conditional means
\[
                         c(\tau/t_j)L_{ij}
\]
before the common sign. This is done using the sampling fact with $a=3c/k$ independently in each block and thinning to the absolute values of these means, then applying the required individual signs. The number used per block is at most $6c+2$. Distinct entries are pairwise independent before the common sign.

These events supply precisely the remaining cross moments and last diagonals. On distinct main coefficient entries $i,h$ they contribute $\sum_j(\tau^2/t_j)L_{ij}L_{hj}$, differing from $(\tau LL^\top)_{ih}$ by $O(l^{-23})$. On a main diagonal their cost is at most $2b\tau/(c k)$. The total probability used so far is below $1/4$. Use probability $1/2$ for the next step and put the unused mass at zero. On that step set $\gamma=0$. The required **conditional** raw moment matrix $D'$ on the first $2G$ coordinates satisfies
\[
 \frac{3.9V}k\le D'_{ii}\le\frac{4.1V}k,\qquad
              D'_{ij}=4V(D_*)_{ij}+O(l^{-23})\quad(i\ne j).
 \tag{4}
\]
Here we used (3), the factor two from the probability $1/2$, and took $V$ sufficiently large before taking $p$ large. It remains to realize (4) with zero mean.

## 3. Realizing the main coordinates

Fix an integer amplitude $a_0=10^6$ and set $F_0=4V/a_0^2$. We take $V$ large enough that $F_0\ge 10R$. Within each block choose clusters by the sampling fact with probability $\pi=2 F_0/k$, independently between blocks. At most $5 F_0/R$ clusters per block are chosen for large $p$. In each selected cluster retain the positions independently with probabilities
\[
                 d_i=D'_{ii}/(\pi a_0^2)\in[0.4,0.6].
\]
For two distinct positions the joint retention probability $p_{ij}$ is $\pi d_i d_j$ in the same cluster, $\pi^2d_i d_j$ otherwise. On retained positions we want centered signs of conditional pair correlations
\[
                     \rho_{ij}=D'_{ij}/(a_0^2 p_{ij}).
\]
Multiplying these signs by $a_0$ and placing zeros elsewhere would yield all of (4).

We prove such signs exist for **every** retention set of the stipulated size per block. For that set write $\rho$ for the symmetric matrix with these off-diagonal entries and zero diagonal. The following uniform bounds hold, with absolute constants in all leading estimates:
\[
  \max_{i,j}|\rho_{ij}|\le C/F_0+o(1),\quad
  \|\rho\|_\infty\le C+o(1),\quad
  \|\rho\|_{\rm op}\le C/\sqrt R+o(1).                       \tag{5}
\]
Here the $o(1)$ terms first take $p\to\infty$ with $R,V$ fixed. To see this, within a single cluster (3) and (4) give $O(1/k)$ off the diagonal. Their row norm contribution is $O(R/k)$. Errors $O(l^{-23})$ in (4) cost $o(1)$ even in full row norm after scaling, since $G=O(l)$.

Between distinct clusters the leading matrix is the restriction of $k^2 D_*/(4F_0)$ scaled on each side by the diagonal $1/d_i$, ignoring the within-cluster blocks. The $kI$ in (3) drops out. The other terms have bounded entries. For the row sum, each full target block retains at most $10 F_0$ positions, the displayed cross term in (3) meets at most two target blocks, and for $Y$ we sum its full block norms. This proves the first two estimates. For the operator norm, use the matrix of operator norms of the retained cluster submatrices. From any cluster the cross term costs at most $2(5F_0/R)\cdot 3\sqrt R$ before dividing by $4F_0$ and the bounded diagonal factors. The remainder $Y$ costs at most $(5F_0/R)\|Y\|_*$. Deleting entries by restricting the row and column sets of any submatrix cannot increase its operator norm. The resulting symmetric matrix of cluster norms bounds the operator norm by its largest row sum, by testing the vectors of Euclidean lengths on clusters. This proves (5).

Use a centered Gaussian vector with diagonal 1 and off-diagonal $\sin(\pi_{\rm circ}\rho_{ij}/2)$, where $\pi_{\rm circ}$ denotes the circle constant. This covariance is positive definite. Indeed the off-diagonal part differs from $(\pi_{\rm circ}/2)\rho$ by a matrix of row norm at most $C'(\max|\rho_{ij}|)^2\|\rho\|_\infty$ by Taylor's formula. Choose $R$ large enough for the operator norm of the linear part in (5) to be below $1/3$, then $V$ large enough for the remainder to be below $1/3$ and all $|\rho_{ij}|<1$. For large $p$ this works. The signs of the Gaussian coordinates are centered with the prescribed correlations. This follows by restricting a standard isotropic Gaussian to the plane of two unit directions: the probability of opposite signs is their angle divided by $\pi_{\rm circ}$. Thus the conditional second moment (4) is achieved.

The sum of absolute values in any block on this event is at most $10a_0 F_0=40 V/a_0$. On the other events it is $O(\sqrt V)$ and the last $b$ coefficients are also $O(\sqrt V)$. The row bounds on the auxiliary part of $J$, the blocks in the main part of $J$ and $M$, and the small norm of $Z$ now give
\[
                    \|Mx\|_\infty,\ \|Jx\|_\infty\le V/100 .
                    \tag{6}
\]
For this estimate the coefficients on auxiliary rows on the main event are individually at most $a_0$, so any fixed bound on the auxiliary row sum is absorbed by taking $V$ larger. The constants in (5) controlling the choice of $R$ were independent of $V$.

## 4. Lifting the projection and rounding

Set $L_0=S P^\top D^{-1}$ and $P_\perp=I-P^\top(PP^\top)^{-1}P$. We have $P L_0=I$ and
\[
                L_0=P^\top(PP^\top)^{-1}+o(1),\qquad
                \|L_0\|_\infty\le 5 .
\]
The error holds in both row and column norm since $PB=0$, $S P^\top=(V I+o(1))P^\top$, and $PP^\top$ is uniformly close to the stated diagonal matrix. The residual covariance
\[
               S_0=S-L_0 D L_0^\top
                  = V P_\perp-BB^\top/4+o(1)
\]
is supported in $\ker P$, meaning $P_\perp S_0 P_\perp=S_0$. Let $U$ be the symmetric positive square root of $VI+(S_0-VP_\perp)$. Its row norm is at most $2\sqrt V$ by the binomial series for large fixed $V$, since $\|BB^\top\|_\infty$ is absolutely bounded. In particular $P_\perp U$ is a covariance factor for $S_0$ and has row norm $O(\sqrt V)$, by the row bounds on $P,P^\top$.

With a vector $\eta$ of independent uniform signs independent of $x$, form
\[
            w=m+L_0(Mx-Pm)+P_\perp U\eta .
\]
Then $P w=Mx$, its mean is $m$ and its covariance is $S$ by (1). Also $\|w\|_\infty\le V/4$ by (6) and the row bounds. Choose linearly a real preimage $v$ of $w-Jx$ under $B$, possible since $P(w-Jx)=0$. Round each entry of $v$ independently conditional on $x,\eta$, preserving its mean, with variance exactly $1/4$ and error at most two. The two-point mixture in [Double_log](Double_log.md) does this. With $\widehat v$ the rounded vector take $a=Jx+B\widehat v$. It is in $\Lambda$, its max norm is at most $V/4+2\|B\|_\infty\le2V-2$, and the rounding restores precisely the reserved covariance $BB^\top/4$. This proves the lemma.

