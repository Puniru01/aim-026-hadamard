# A · 指定奇部的 Hadamard 阶与相容矩阵对

[英文稿](paper.pdf) · [复核记录](verification/README.md) · 文献核对截至 2026-12-23。以下按所引版本比较研究主张，查新未穷尽所有来源。

### Part I · 哪个参数变小

对正奇数 $q$ 比较可构造阶 $2^e q$ 的指数 $e$。$\log^*$ 是把二进制对数迭代到不超过 2 的次数。

| 先例 | 可对照的陈述 | 本文使用或改变之处 |
|---|---|---|
| [Kolpakov v3，定理 1](https://hexagonmath.org/pdf/2612.00445v3#page=1) | $O(3^{\log^*q})$ | 沿用矩阵包、乘法与拼接代价、第一轮余数校正。Part V §1 说明约定。 |
| [Kline v1，定理 1](https://hexagonmath.org/pdf/2612.00583v1#page=1) | 在 Dirichlet GRH 下给出 $O(2^{\log^*q})$ | 本稿 Part I §§1–4 用可递归构造的合数、根层三项和及第二轮校正，目标为无条件 $O(1+\log^*q)$。|
| [Ŋeul ∿ Siora II，定理 C 及相关构造](https://doi.org/10.5281/zenodo.25424272) | 已有无条件底数二的路线和 Dirichlet 级数计数论证 | Part V 是中间估计。Part I §5 的限制只适用于所列运算规则。 |

Part III 的特征和估计使用 Gallagher 混合大筛，具体归一化见 [Conrey、Iwaniec、Soundararajan 式 (1.6)](https://aimath.org/~kaur/publications/u14.pdf#page=3)。从指数界换到相邻阶间距须再取二的幂，得到 $2^{O(\log^*x)}$。本文没有给出常数指数。

### Part IV · 相容对

[Verma §§3.1–3.3、表 3.1、定理 3.5](https://arxiv.org/pdf/2612.27940#page=8) 已给出指定奇部的斜 Hadamard 阵与相容对构造。[Ŋeul ∿ Siora VI，定理 A](https://doi.org/10.5281/zenodo.25424272) 也从双色矩阵包构造对称阵。本稿需比较的是同时保持反交换关系与定量代价。对宽 $k=2^w$、长 $a$ 的满符号多项式，提出阶 $16k^{11}(2a+1)$ 的转移。单独存在性已有先例。

**检索范围**包括 prescribed odd part、amicable pairs、iterated logarithm 和 sign polynomial。对同期公开存档按给定版本比较，未独立验证其全篇或穷尽更新。
