# B2 · 每个充分大宽度的极大部分阵行数谱

[英文稿](paper.pdf) · [复核记录](verification/README.md) · 文献核对截至 2026-12-23。以下按所引版本比较研究主张，查新未穷尽所有来源。

### Part I · 宽度固定时能取哪些行数

[Beder (1998)，页 7–14](https://www.sciencedirect.com/science/article/abs/pii/S0378375898000202) 已研究不能再添一行的 row-Hadamard 阵。[Bulutoglu 与 Kaziska (2009)，页 3381–3383](https://doi.org/10.1016/j.jspi.2009.02.003) 的 $13\times32$ 反例同时否定行数必须是 4 的倍数和二幂宽度总能补全两种猜想。此处据出版方摘要引用该例，未重建文中整数规划表。

| 比较对象 | 结果或输入 | 与本文的关系 |
|---|---|---|
| [Young，式 (7)–(9)](https://arxiv.org/pdf/2612.12372#page=4) | 对四倍数宽度给出缺口 $O(n^{3/4})$ 的正交行族 | 本文沿用矩阵恒等式。编号按 arXiv 版，较长的 [Hexagon 版](https://hexagonmath.org/pdf/2612.00752v1) 有不同编号。 |
| [Ŋeul ∿ Siora III，定理 A](https://doi.org/10.5281/zenodo.25424272) | 给出 $n^{2/3}(\log n)^{o(1)}$ 量级的缺口上界，且充分大的 $n\equiv4\bmod8$ 所构造阵不能添行 | 该工作已涉及不可扩充性。本文目标是每个充分大四倍数、每个指定行数、各自存在极大阵。 |
| [Ŋeul ∿ Siora IV，合订稿第 52 页](https://maciejnowicki-hyperintelligence-eve.com/paper/25424272-neul-siora-i-vi-advances-toward-the-hadamard-conjecture-improved-symmetric-exponen/document/1/) | 有限符号阵数据 | 补充材料按原始掩码复算七组种子，来源及检验方式见 [程序](supplement/StageXXXIV/General/verify_seeds.py)。 |

固定 $\epsilon>0$，从 $C_0\log\log n/\log\log\log n$ 到 $n-n^{1/2+\epsilon}$ 逐个取整。对每个目标可换阵。最大行数的下界是推论。Part III 讨论特定尾部结构的限制，不能由此排除更好的构造。

### 输入对照

- [Kolpakov v3](https://hexagonmath.org/pdf/2612.00445v3) 供给符号矩阵包。[Verma 定理 3.5](https://arxiv.org/pdf/2612.27940#page=8) 给相容对背景。所需具体参数按补充材料 Two cores 逐项读取。
- [Xia、Xia、Seberry、Zuo 定理 7](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf#page=16) 用于 Tail products 的 T-矩阵输入。[Heath-Brown 定理 1](https://arxiv.org/pdf/1601.04493#page=3) 用于 Part II 的高阶导数估计。经典的 Siegel–Walfisz 等估计依正文所列范围使用。
- 检索覆盖 partial Hadamard、exact width、row deficit、maximal row-Hadamard 和上述工作。较早稿使用的零点密度估计有各自的适用范围。[证明路线](supplement/README.md) 区分各个阶段。特别需要进一步核查从算术参数到全宽度覆盖的一致性。
