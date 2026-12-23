# C · 复核和复现

[论文](../paper.pdf) · [源码](../paper.tex) · [文献](../PRIOR_ART.md)

对照了射影矩阵的归一化、支撑并的定义及扩域次数。复核重点为复系数转整、除去 p 的幂后再约化、§3 混合赋值和 §4 的秩一情形。本版本没有将结论用于具体修复问题。

## 编译

在本篇目录中执行两次。v1.0 使用 TeX Live 2019 的 pdfLaTeX。分页可能随安装版本略有变化。

~~~sh
pdflatex -no-shell-escape -halt-on-error paper.tex
pdflatex -no-shell-escape -halt-on-error paper.tex
~~~

本篇依赖理论论证，没有配套数值证书。

以上均为内部检查。编译和有限计算不能验证一般定理。
