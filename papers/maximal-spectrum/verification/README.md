# B2 · 复核和复现

[论文](../paper.pdf) · [源码](../paper.tex) · [文献](../PRIOR_ART.md)

初阵、极大性和切换计数经过内部复读。请优先核查 Part I §1 对 Part II 的延伸、第三尾的选择次序、素数检测、式 (12)–(13) 及补充材料拼接。七个有限掩码检验均无解，只服务于相应的种子步骤。未对整条证明链作独立认证。

## 编译

在本篇目录中执行两次。v1.0 使用 TeX Live 2019 的 pdfLaTeX。分页可能随安装版本略有变化。

~~~sh
pdflatex -no-shell-escape -halt-on-error paper.tex
pdflatex -no-shell-escape -halt-on-error paper.tex
~~~

请配合[补充证明导读](../supplement/README.md)阅读。12 份独立 TeX 补充稿也分别试编通过。

## 程序验算

在本篇目录下运行，使用 Python 3.10 或更新版本，保留断言，关闭优化。记录首行列出实际版本。

- `python -B supplement/StageXXXIV/General/verify_seeds.py` · [程序](../supplement/StageXXXIV/General/verify_seeds.py) · [实跑输出](verify_seeds.txt)

以上均为内部检查。编译和有限计算不能验证一般定理。
