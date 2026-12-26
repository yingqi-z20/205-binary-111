# 源码、证书与复核说明

2026 年 12 月 20 日的研究归档。原命题仍未解决。正文属于研究稿，未经同行评议或形式化验证。请先看[成果导读](../output/205-成果导读.md)。[章节及源码索引](INDEX.md)按总稿页码和定理号定位到原始 TeX 文件。

## 文件结构

| 路径 | 说明 |
|---|---|
| [src/main.tex](src/main.tex) | 总稿入口。12 个主题，共 94 个编号节，含卷首概述、分组目录、结论边界及文献 |
| [src/core.tex](src/core.tex) | 三进分离的精确代价 |
| [src/bin.tex](src/bin.tex) | 二项式系数与进位 |
| [src/matrix.tex](src/matrix.tex) | 三的幂与合法平方的有理函数矩阵比较 |
| [src/box.tex](src/box.tex) | 两种算术误差下的分拆秩与几何秩 |
| [src/bibliography.tex](src/bibliography.tex) | 总稿文献与原始预印本链接，另引用 [boxbib.tex](src/boxbib.tex) |
| [checks](checks) | 复核程序、整数或有理数表、两种稀疏树的完整逐层结果 |
| [verification](verification) | 归档时的核查日志，临时路径已简写为 `<TMP>` |

正式证明需要的文件均已收录。文中提及的同一工作区既有笔记用于说明思路来源，未另行打包，编译和复核不依赖它们。外部论文通过各稿文献链接访问。

## 重新编译

从本目录运行以下命令。使用 Python 3.10 或更高版本、XeLaTeX、ctex、Fandol 字体和 [preamble.tex](src/preamble.tex) 中列出的常用宏包。归档时使用 Python 3.14.7 和 TeX Live 2026。

    python3 build.py

五个文件输出到 build 目录。也可按入口名指定部分文件，例如只编译总稿和三进分离短稿。

    python3 build.py main core

[编译脚本](build.py)在临时目录中独立运行多遍 XeLaTeX，直到交叉引用稳定。无需联网。矩阵短稿的归档版本已生成。若改动了总稿中的共享段落，可以运行以下命令重新生成矩阵短稿。此操作会覆盖 src/matrix.tex，脚本根据源文中的文字定位，修改文字后可能要同步更新脚本。

    python3 src/make_matrix.py

## 运行验证

[复核入口](verify.py)使用 Python 标准库。C++ 代码需要支持无符号 128 位整数的 Clang 或 GCC，默认调用 c++，也可通过环境变量 CXX 指定。归档时使用 Apple Clang 21。请勿启用 Python 优化模式，部分核查使用 assert。下列命令相互独立。

    python3 verify.py
    python3 verify.py --only --moments
    python3 verify.py --only --seven
    python3 verify.py --only --trees

| 命令选项 | 范围和成本 |
|---|---|
| 默认 | 运行矩阵不等式与加权覆盖证书、各专题有限测试。编译稀疏树程序，用独立大整数算法复查两种树到第 3 层的全部计数和最深各层的见证路径 |
| --only --moments | 核对五份矩估计表的正定性、区间四角不等式及指数余量。使用整数与有理数 |
| --only --seven | 构建七项联合进位图并验证谱半径。涉及约 1730 万个可达状态，需要较多内存 |
| --only --trees | 从头复算两种完整的稀疏指数树，与存档逐项比对。这是最慢的一项，两棵有限树的末层合计约 901 亿个节点 |

只核对部分数学证书时，也可直接运行 python3 checks/verify_certificate.py 或 python3 checks/weighted_certificate.py 等单个脚本。寻找权重的 make_certificate.py 和 moment_certificate.py 的 --make 选项需要 NumPy，可能覆盖已有表格，常规验证不调用它们。

## 哪些运算支撑哪些结论

| 位置 | 输入和验证程序 | 核查对象 |
|---|---|---|
| 第 2 节 | [signed_tree.cpp](checks/signed_tree.cpp)、[signed_reference.py](checks/signed_reference.py)、[signed7.txt](checks/signed7.txt)、[ordinary8.txt](checks/ordinary8.txt) | 非零位形成的树，记录每层节点数、最大位置、位置总和及示例。二进极限和剪枝证明负责无限位号 |
| 第 3–8 节 | binomial_checks.py、binomial_deep.py、window_checks.py | 八个系数、奇数部分、尾和进位、窗口构造等有限核对 |
| 第 22、28–29 节 | verify_certificate.py、hermitian.txt、mixing_checks.py、weighted_certificate.py、chain7.tsv、tents.tsv | 加性矩阵不等式、傅里叶峰值和覆盖常数的上下界 |
| 第 51、55–58、67–71 节 | degree_checks.py、shell_checks.py、matrix_checks.py | 分离次数、旁支与重数、端点系数和矩阵恒等式的有限核对 |
| 第 86 节 | seven_graph.cpp、arithmetic_checks.py | 进位图、整数向量的严格谱界、显式见证和数值余量 |
| 第 88–94 节 | moment_certificate.py、五个 moment 开头的表、dual_checks.py、alias_checks.py、tree_checks.py、uniform_checks.py、profile_checks.py | 相位不等式、矩估计、指数余量及恒等式检查 |
| 其他 | structural_checks.py、arithmetic_checks.py | 若干有限代数、进位与分块实例 |

**本次归档核对的范围。** 完整树的输出来自研究阶段。归档时重新执行默认、--moments 和 --seven 三组核查，并核对完整输出与原始运行记录一致，没有再次运行两棵深树。浅层独立复核及深层见证不等同于逐个重新检查深树节点。一般性证明仍需人工审读。题述的指数枚举结果未复算，也没有用它外推。

[普通核查](verification/standard.log) · [五份矩表](verification/moments.log) · [七项进位图](verification/seven.log) · [重新编译](verification/compile.log) · [PDF 内部链接与文本](verification/pdf.log)

公开版的 SHA256SUMS 在仓库顶层，列出除该清单外的所有文件。在清单所在目录可用 shasum -a 256 -c SHA256SUMS 校验文件。时间戳等元数据可能导致重新编译的 PDF 与归档 PDF 的字节不同。
