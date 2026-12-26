# 205 问题续研 · 源码、依赖与复算

2026 年 12 月 25 日归档，研究已暂停。原命题仍未获证，也未找到反例。正文中所称的合法数均避开二进制子串 111。

[成果导读](../output/205-续研成果导读.md) · [140 页合订本](../output/pdf/205-二进制禁串续研合订本.pdf) · [篇目数据](collection/catalog.tsv) · [补记原文](opposite.md)

## 材料间的关系

| 篇号 | 主要关联与适用边界 |
|---|---|
| 01、14 | 两篇附录共用前期的傅里叶整数证书。归档附有 [核查程序](../205/fourier.py) 和 [说明](../205/fourier.md)。 |
| 02 → 03、04 | 第 03 篇使用第 02 篇的投影界，第 04 篇使用其独立坐标定理。 |
| 02、04、05、06 → 07 | 第 07 篇综合二进端和实数端的截集估计及稀疏性判别。第 06 篇与前期 [尾部论证](../205/tail.md) 相关，正文重证所需部分。 |
| 08、09、10 | 分别考察长段、连续指数的字型总数、另加随机乘数下的单项窗口。第 09 篇使用 Evertse 与 Ferretti 的区间定理，有限覆盖程序只查其中一环。 |
| 10、11、12、13、14 | 第 10 篇还给出增长率结论。第 11 和 12 篇有各自的充要判别。第 13 篇在指定计数和乘九条件下成立。第 14 篇只保证有界次出现。 |
| 15、16 | 两种压缩模型的条件不同。第 15 篇要每个相关推导产生的候选表都能成功。第 16 篇有共同范数、正则集合及同余筛选条件。 |
| 17、18 | 第 17 篇讨论固定项数。第 18 篇进一步处理项数增长，得到三进位号与二进制改动量之间的限制。 |
| 19、补记 | 第 19 篇的覆盖长度随因子数变化。补记只用抽象分支树，实际乘法自带的约束仍须另行处理。 |

正文各篇的定义、定理和公式独立编号。外部定理的准确版本和引用见各篇，尤其是第 05、09、13、16 篇。稿件未经同行评审及形式化验证。

## 有限核查

在整个归档的根目录执行以下命令。使用普通 Python 3，保留断言，勿加 -O。本节只需标准库。

```sh
python3 205/fourier.py
python3 research205-next/check_cover.py
python3 research205-next/mask_cover.py
```

| 程序 | 归档输出 | 已核对的范围 |
|---|---|---|
| [fourier.py](../205/fourier.py) | [fourier.txt](checks/fourier.txt) | 前期的整数多项式证书，含第 01 和 14 篇附录引用的检查 |
| [check_cover.py](check_cover.py) | [check_cover.txt](checks/check_cover.txt) | 第 09 篇的 835 个区间，得到距离上界 111895/1549681956 |
| [mask_cover.py](mask_cover.py) | [mask_cover.txt](checks/mask_cover.txt) | 第 19 篇中六组小模数的全部余数和三组较大实例的抽查 |

这些核查不涉及扩展原题的指数枚举。第 19 篇的任意参数结论由文中构造和证明承担。探索脚本未用于出具证书，未收入本公开版。

## 重建文稿与核对合订本

本次使用 Python 3.14.7、pypdf 6.16.2、TeX Live 2026 的 XeLaTeX 和 Poppler 的 pdftotext 26.12.0。编译需要 ctex、Fandol 中文字体及各篇列出的常用宏包。使用归档中的 PDF 阅读无需安装这些工具。

以下命令在归档根目录运行。生成文件只写入 research205-next/build，不覆盖原稿和已归档的 PDF。

```sh
python3 research205-next/collection/compile_papers.py
python3 research205-next/collection/assemble.py research205-next/build/volume research205-next/build
python3 research205-next/collection/verify.py research205-next/build/volume/205-二进制禁串续研合订本.pdf research205-next/build
```

若只核对已有合订本，执行以下命令即可。

```sh
python3 research205-next/collection/verify.py
```

[汇编核查记录](checks/汇编核查.txt) 包含全卷页数、书签、跳转和分篇正文提取文本的对照结果。合订本前四页及第 140 页来自 [guide.tex](collection/guide.tex)，其余 135 页来自 19 个分篇。不同版本的排版软件可能产生字体、换行和页数差异。核查脚本按本次归档的页数及目录核对，未核对外部网站的可用性。

本次重编译时第 05 篇有一处行内空白偏宽的排版提示。文档通过编译，文字提取结果与分篇一致。
