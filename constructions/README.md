# Reproducible constructions

The examples here illustrate formulas and finite checks. No claim of a previously unknown order is made.

## A family on four directions

[Construction and proof](lines/Family.md) · [Generator](lines/check.py) · [Default output](verification/check.txt) · [Extra full check](verification/full19.txt)

The proposed formula is $16q^2+12$ for prime powers $q\equiv3\pmod8$. The program covers the prime examples below. [Egan et al., Theorem 6 and p. 9](https://arxiv.org/pdf/2610.27175v3#page=9) already give order 5788 at $q=19$. Their $q=23$ example lies outside this congruence class. Compare [Kline, Lemma 5](https://hexagonmath.org/pdf/2612.01808v2#page=4) for the line extension. The interest here is the common choice of directions and border.

| Prime input | What was checked |
|---|---|
| 3, 11 | Full row Gram by exact Hamming distances, and all group shifts |
| 19 | All shifts by default, plus the full row Gram in a separate run |
| 43, 59, 67 | All group shifts |
| 347 | 1396 shifts representing all scalar orbits, including zero and the four shifts on the other factor. The symmetry reduction is in §5. |

## A known order

[Hermitian construction](hermitian/Hermitian.md) · [Border identity](hermitian/Product.md) · [Program](hermitian/hermitian.py) · [Output](verification/hermitian.txt)

The program constructs a Hermitian conference matrix of order 142 and checks the complete real Gram identity at order 1132. For the relevant prior constructions compare [Jedwab and Pender](https://arxiv.org/abs/2408.08472) and [Burdette and Nicoara, §5](https://arxiv.org/abs/2612.25699). This example illustrates the sign convention in the small auxiliary matrices.

## Reproduction

From this directory use Python 3.10 or later with assertions enabled. Only the last command needs NumPy. The recorded runs used Python 3.12.16 and NumPy 2.3.5.

~~~sh
python -B lines/check.py
cd lines
python -B -c "import check; check.verify(19, full=True)"
cd ..
python -B hermitian/hermitian.py
~~~

中文说明：3、11、19 三例和已知的 1132 阶矩阵做了全行检查。43、59、67 检查全部群位移。347 用对称性约化后的代表，未生成整张矩阵。验算覆盖上表中的有限输入。
