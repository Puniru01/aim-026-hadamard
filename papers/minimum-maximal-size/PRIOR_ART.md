# B1 · 不可扩充正交符号行族的最小规模

[英文稿](paper.pdf) · [复核记录](verification/README.md) · 文献核对截至 2026-12-23。以下按所引版本比较研究主张，查新未穷尽所有来源。

### Part I · 极值次序

[Richard Stanley 的问题 160530 及讨论](https://mathoverflow.net/questions/160530/nonextendable-partial-hadamard-matrices)问固定宽度 $n$ 的最少极大行数 $s(n)$。本稿先最小化，再取 $S(X)=\max_{4\mid n,\ 4\le n\le X}s(n)$。上界需覆盖全部相应宽度，下界只需一族宽度。Part I 式 (1) 给出缺失素数条件下的估计，Part V 的整除障碍给出相反方向。合并主张为 $\Theta(\log\log X/\log\log\log X)$。仍然缺逐宽度精确值和匹配的首项常数。

### 早期实例与等价表述

[Beder (1998)，页 7–14](https://www.sciencedirect.com/science/article/abs/pii/S0378375898000202) 已研究不能再添一行的 row-Hadamard 阵。[Bulutoglu 与 Kaziska (2009)，页 3381–3383](https://doi.org/10.1016/j.jspi.2009.02.003) 的 $13\times32$ 反例同时否定行数必须是 4 的倍数和二幂宽度总能补全两种猜想。此处据出版方摘要引用该例，未重建文中整数规划表。

例如 $13\times32$ 的存在只推出 $s(32)\le13$。本文 Parts II–IV 的关键问题是如何以有界系数表示整数关系，并用指定协方差和精确列数实现符号行。

检索同时使用 nonextendable partial Hadamard matrices、maximal row-Hadamard、maximal clique in a Hadamard graph 和 binary orthogonal arrays of strength two。把第一行归一化、去掉再转置，$m$ 行对应 $m-1$ 个二水平因子，允许试验行重复。可参照 [Sloane 的正交表目录](https://neilsloane.com/oadir/index.html)。一般的饱和设计或最大团与最小极大团有不同的极值量词。相关设计文献的引用链仍可能有遗漏。
