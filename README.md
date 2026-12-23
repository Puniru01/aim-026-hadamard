# Hadamard orders, maximal partial matrices and Paley support

本仓收录 [AIM #026](https://github.com/MColbrook/AIM/blob/b2ec0fac559f532fc0ed04fce81deea0ce07c68b/problems/026-hadamard-all-orders.md) 的四篇相关工作稿和可复算的矩阵构造。A 讨论给定奇部时要乘多少次二。B1 和 B2 都要求不能再添加正交符号行，分别考察最少行数和可实现的整段行数。C 研究有限域上的支撑。**全体四倍数阶的实 Hadamard 阵存在性仍未在这里解决。没有得到 3452 阶满阵或不存在证明。**

[三仓八稿总索引](INDEX.md) · [构造与验算](constructions/README.md) · [行数谱证明路线](papers/maximal-spectrum/supplement/README.md)

## A · 指定奇部的 Hadamard 阶与相容矩阵对

**[Real Hadamard orders with a prescribed odd part](papers/prescribed-odd-part/paper.pdf)**

给定正奇数 q，研究阶 2ᵉq 中指数 e 的迭代对数界。没有推出统一的 e = 2。

Given a positive odd integer $q$, we give a construction of order $2^e q$ with $e=O(1+\log^* q)$. Composite factors and a final additive step control the recursion. A transfer from sign polynomials gives amicable skew and symmetric matrices with the same asymptotic exponent bound.

[PDF](papers/prescribed-odd-part/paper.pdf) · [LaTeX](papers/prescribed-odd-part/paper.tex) · [文献对照](papers/prescribed-odd-part/PRIOR_ART.md) · [复核与复现](papers/prescribed-odd-part/verification/README.md) · [引用](papers/prescribed-odd-part/CITATION.cff)

## B1 · 不可扩充正交符号行族的最小规模

**[How small can a maximal partial Hadamard matrix be?](papers/minimum-maximal-size/paper.pdf)**

在不超过 X 的四倍数宽度中取最少极大行数的最大值，研究其渐近量级。逐宽度精确值和首项常数仍未确定。

Let $s(n)$ be the least size of a maximal family of orthogonal sign vectors of length $n$. Its upper envelope over multiples of four up to $X$ has order $\log\log X/\log\log\log X$. We use a bounded-entry integer presentation and a covariance construction for the upper bound, and a divisibility argument for the lower bound.

[PDF](papers/minimum-maximal-size/paper.pdf) · [LaTeX](papers/minimum-maximal-size/paper.tex) · [文献对照](papers/minimum-maximal-size/PRIOR_ART.md) · [复核与复现](papers/minimum-maximal-size/verification/README.md) · [引用](papers/minimum-maximal-size/CITATION.cff)

## B2 · 每个充分大宽度的极大部分阵行数谱

**[A range of maximal partial Hadamard matrices at every large width](papers/maximal-spectrum/paper.pdf)**

固定 ε > 0，上端达 n − n^(1/2+ε)。不同目标可用不同的阵。算术选宽及整条证明链待复核。

For fixed $\epsilon>0$ and sufficiently large multiples $n$ of four, the proposed construction realizes every integer from $C\log\log n/\log\log\log n$ to $n-n^{1/2+\epsilon}$ as the size of a maximal orthogonal sign family. Several short axes share one translation axis.

[PDF](papers/maximal-spectrum/paper.pdf) · [LaTeX](papers/maximal-spectrum/paper.tex) · [文献对照](papers/maximal-spectrum/PRIOR_ART.md) · [复核与复现](papers/maximal-spectrum/verification/README.md) · [引用](papers/maximal-spectrum/CITATION.cff)

## C · 三次、五次扩域上的 Paley 联合支撑

**[Joint support of Paley conference matrices over cubic and quintic extensions](papers/paley-support/paper.pdf)**

研究非零复向量及其射影会议阵变换的支撑并集。收录线性下界和特征函数推论。

For the projective quadratic-character conference matrix $C$ over $\mathbb F_q$, we study the smallest union of the supports of $w$ and $Cw$ over nonzero complex vectors $w$. For $q=p^3$ and $p^5$ with $p$ an odd prime, we obtain a lower bound of order $q$ by extracting a divided Hasse coefficient before reduction modulo $p$.

[PDF](papers/paley-support/paper.pdf) · [LaTeX](papers/paley-support/paper.tex) · [文献对照](papers/paley-support/PRIOR_ART.md) · [复核与复现](papers/paley-support/verification/README.md) · [引用](papers/paley-support/CITATION.cff)

## Status

**版本与复核**　Puniru · v1.0 · 2026-12-23。推导、写作、程序和内部复核均有 OpenAI ChatGPT / Codex 实质参与。各篇陈述为供检查的研究主张，未经外部同行评审或形式化验证。文献对照以所列版本为准，不主张全球优先权。欢迎提交带篇号、页码、公式或文献出处的勘误。

These AI-assisted working papers are open for scrutiny. Mathematical claims remain subject to independent review. The source comparisons and verification notes are in Chinese. Each paper has its own citation metadata and a self-contained TeX build. B2 also uses the accompanying proof supplement.

[版本记录](CHANGELOG.md) · [引用](CITATION.cff) · [文件校验值](SHA256SUMS)
