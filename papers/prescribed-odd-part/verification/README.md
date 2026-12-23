# A · 复核和复现

[论文](../paper.pdf) · [源码](../paper.tex) · [文献](../PRIOR_ART.md)

分开核对精确长度、二幂指数和相邻阶间隔。Part IV 从宽度 k 得到因子 16k¹¹。有限检查覆盖 16 阶和 8 阶恒等式。尚需独立核查 Parts II–III 的一致估计、两轮校正和一般提升。

## 编译

在本篇目录中执行两次。v1.0 使用 TeX Live 2019 的 pdfLaTeX。分页可能随安装版本略有变化。

~~~sh
pdflatex -no-shell-escape -halt-on-error paper.tex
pdflatex -no-shell-escape -halt-on-error paper.tex
~~~

## 程序验算

在本篇目录下运行，使用 Python 3.10 或更新版本，保留断言，关闭优化。记录首行列出实际版本。

- `python -B checks/amicable_seed.py` · [程序](../checks/amicable_seed.py) · [实跑输出](amicable_seed.txt)

以上均为内部检查。编译和有限计算不能验证一般定理。
