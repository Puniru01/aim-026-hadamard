# B1 · 复核和复现

[论文](../paper.pdf) · [源码](../paper.tex) · [文献](../PRIOR_ART.md)

核对了上包络与逐宽度之分及证明引用。Part II 按转移输入的每个单位项单独分配副本。Part IV 保留取整、交换和逐行实现。内部复读覆盖上界构造，仍建议独立复核格指标和有界协方差到精确列数的过渡。

## 编译

在本篇目录中执行两次。v1.0 使用 TeX Live 2019 的 pdfLaTeX。分页可能随安装版本略有变化。

~~~sh
pdflatex -no-shell-escape -halt-on-error paper.tex
pdflatex -no-shell-escape -halt-on-error paper.tex
~~~

本篇依赖理论论证，没有配套数值证书。

以上均为内部检查。编译和有限计算不能验证一般定理。
