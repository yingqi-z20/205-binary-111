# 续研、补记和四篇短稿的核查

[优先权声明](../PRIORITY.md) · [方法和状态说明](METHOD.md) · [文献对照](SOURCES.md) · [专题](NOTES.md) · [总稿](MAIN.md) · [续研](NEXT.md)

续研沿用[合订本导读](../output/205-续研成果导读.md)的编号。各篇的主定理与推论按文稿归并。补记单列，四篇短稿另与[总稿](MAIN.md)对照。

本表保留 v0.2.0 的首轮判断。原标“待查”的 13 项已有[逐项复查](followup/B.md)，每行末尾链接指向本轮判断。声明以[最新限定原文](../PRIORITY.md)为准。

## 多重检查和反例结构

| 编号 | 续研与源码 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 01 | [两次二进制禁串检查的计数](../research205-next/pair.tex) | **[P9](../PRIORITY.md)** | [C1](SOURCES.md#ref-c1)、[C4](SOURCES.md#ref-c4)、[C8](SOURCES.md#ref-c8) | 仅定理 1 第 2 项逐个 $m$ 选 $j$ 的界。固定斜率、指数本身也合法、二进和集与截集维数另待查。二进解集不保证有普通正整数。 |
| 02 | [二进整数中的投影独立方向与截集](../research205-next/project.tex) | 待查 | [C4](SOURCES.md#ref-c4) | 原稿明确对照 Corso 与 Shmerkin 命题 3.8。独立、相关坐标和共同平移分三种情形，九方向推论还需二进进位处理。 [复查 B02 · 部分](followup/B.md#b02) |
| 03 | [反例指数的加法与乘法配对及第十六矩](../research205-next/grid.tex) | 应用 | [C4](SOURCES.md#ref-c4)、[C5](SOURCES.md#ref-c5)、[C10](SOURCES.md#ref-c10) | 投影估计导出加法与乘法配对、第十六矩和任意加数估计。未排除一般能量定理已经包含这些特例。 |
| 04 | [同一奇数部分的反例与移动的二进窗口](../research205-next/scale.tex) | 待查 | [C1](SOURCES.md#ref-c1)、[C4](SOURCES.md#ref-c4) | 每个奇数部分可用不同的倍增位号，多次命中后按任意给定的正幂次控制数量。任意公差和仿射对另带条件。 [复查 B04 · 保留](followup/B.md#b04) |
| 05 | [多组指数的前导位与代数方向的截集](../research205-next/directions.tex) | 应用 | [C4](SOURCES.md#ref-c4) | 实数端的前导位、代数方向与局部覆盖需区分代数和超越的假设。沿用已有截集理论。 |
| 06 | [有理乘数的二进稀疏性与相对熵](../research205-next/roots.tex) | 待查 | [C4](SOURCES.md#ref-c4)、[C5](SOURCES.md#ref-c5) | 奇分母、可变平移且允许相关辅助变量，条件傅里叶系数反推需要与已有相对熵及逆定理细比。 [复查 B06 · 保留](followup/B.md#b06) |
| 07 | [任意无穷多个仿射指数的首尾计数](../research205-next/allaff.tex) | 待查 | [C1](SOURCES.md#ref-c1)、[C4](SOURCES.md#ref-c4)、[C8](SOURCES.md#ref-c8) | 无限仿射族允许重复斜率，先给 $\epsilon$ 再取有限 $J$。局部和加权检查另有限制。尚未查清一般交集定理的蕴含范围。 [复查 B07 · 保留](followup/B.md#b07) |

## 连续指数与字型总数

| 编号 | 续研与源码 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 08 | [连续指数中长常值段的容量判据](../research205-next/packing.tex) | 待查 | [D6](SOURCES.md#ref-d6) | 研究新生长段的总长和起点容量。相邻变化数不能确定长段何时首次出现，需继续比对轨道覆盖先例。 [复查 B08 · 保留](followup/B.md#b08) |
| 09 | [连续指数中指定字型总次数的显式渐近下界](../research205-next/rate.tex) | 待查 | [D6](SOURCES.md#ref-d6)、[D7](SOURCES.md#ref-d7)、[C7](SOURCES.md#ref-c7) | 对所有奇乘数一致，固定任意奇底和字，统计最低 $N$ 位的重叠出现，给出趋近二次的显式速率。D6 只统计相邻变化，尚需核对更一般字频文献。 [复查 B09 · 保留](followup/B.md#b09) |
| 10 | [固定幂次的窗口与语言增长率](../research205-next/entropy.tex) | 应用 | [C5](SOURCES.md#ref-c5)、[L2](SOURCES.md#ref-l2) | 固定幂次后另随机选择稀疏乘数，才有窗口和稀疏频率估计。文法增长推论不能用于单个指定乘数。 |

## 语言与归纳

| 编号 | 续研与源码 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 11 | [线性上下文无关归纳不变量](../research205-next/linear.tex) | 待查 | [L1](SOURCES.md#ref-l1)、[L2](SOURCES.md#ref-l2) | 线性上下文无关类的充要条件只看 $a,ag$ 的固定低段，代入两个初值即得本题推论。未排除一般分离性定理已涵盖。 [复查 B11 · 部分](followup/B.md#b11) |
| 12 | [二进制禁串与可见下推归纳不变量](../research205-next/visible.tex) | 待查 | [L1](SOURCES.md#ref-l1)、[L2](SOURCES.md#ref-l2)、[L3](SOURCES.md#ref-l3) | 可见下推类另需处理调用和返回。与 11 判别式相同，指定中间字和数量级另计。两类文法不互换。 [复查 B12 · 部分](followup/B.md#b12) |
| 13 | [合法数的商与双向自动机的精确计数](../research205-next/states.tex) | 合并 | [L1](SOURCES.md#ref-l1)、[L2](SOURCES.md#ref-l2) | 两端可按对数增长，精确位置计数不能反馈到状态。整数格、长除法和候选数界对应总稿 47–48 的加强。 |
| 14 | [一般上下文无关语言中的有界次三连一](../research205-next/defects.tex) | 待查 | [L1](SOURCES.md#ref-l1) | 一般上下文无关语言仅把违规集中到固定字及接缝，并给出前后缀结论。不能把有界次减为零，不能认领一般类的完整判别。 [复查 B14 · 部分](followup/B.md#b14) |

## 整除、赋值和余数

| 编号 | 续研与源码 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 15 | [用文法输出较小的整数并保留三的因子](../research205-next/compression.tex) | 待查 | [L1](SOURCES.md#ref-l1)、[S5](SOURCES.md#ref-s5) | 固定文法和有限张有理候选表下排除压缩。不能由对单一线性读出的限制直接推出，也不适用于任意算法。 [复查 B15 · 保留](followup/B.md#b15) |
| 16 | [保留三的因子的矩阵函数与指数级余量](../research205-next/rigidity.tex) | 条件 | [L1](SOURCES.md#ref-l1)、[S5](SOURCES.md#ref-s5) | 在共同范数不扩张及固定维约束下给出压缩与统一余量的等价关系。另一边的幂次余量仍未证实，局部定量估计另计。 |
| 17 | [稀疏二进制和的三进重数只有多对数种](../research205-next/fewvals.tex) | 待查 | [S5](SOURCES.md#ref-s5)、[R2](SOURCES.md#ref-r2) | 固定项数、任意给定三进系数下计有限赋值的种数。高精度消去与位号差表服务于多对数界。与最大赋值或多项式根数均有区别。 [复查 B17 · 部分](followup/B.md#b17) |
| 18 | [改变一个三进位需要改动多少个二进制位](../research205-next/trits.tex) | 应用 | [S5](SOURCES.md#ref-s5) | 由稀疏和的重数种类推近线性字长下几乎每个位号的改位代价。增长项数、读位次数和次数推论仍有限定模型。 |
| 19 | [梅森数乘积的余数覆盖与分区取样](../research205-next/mask.tex) | 待查 | [C5](SOURCES.md#ref-c5) | 固定因子个数的梅森数乘积允许重复，构造同一组非相邻位置覆盖余数。分区独立取样的集中是另一命题。没有一般 $3^k$ 的线性长度结论。 [复查 B19 · 部分](followup/B.md#b19) |
| 补记 | [两个方向的分支条件不能保证交集](../research205-next/opposite.md) | 待查 | [C4](SOURCES.md#ref-c4) | 反向和正向高分支树的叶集可不交。属有限组合反例，实际数字集还含额外结构。尚需查清反向树的既有构造。 [复查 B20 · 部分](followup/B.md#b20) |

## 同源短稿与总稿的对应

| 编号 | 短稿与源码 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 短稿 1 | [三进分离的精确代价](../research205/src/core.tex) | 合并 | [R1](SOURCES.md#ref-r1)、[R2](SOURCES.md#ref-r2)、[R3](SOURCES.md#ref-r3)、[T1](SOURCES.md#ref-t1) | 与总稿 29、51–52、55–58 对照。短稿的次数常数 2.8 在总稿用另两份证书加强到 3.15。折叠例详见 R3。 |
| 短稿 2 | [二项式系数与进位](../research205/src/bin.tex) | 合并 | [S4](SOURCES.md#ref-s4) | 与总稿 3–8 同源。逐行分布、实际进位和多窗口推论分层判断，未重复认领。 |
| 短稿 3 | [三的幂与合法平方的有理函数矩阵比较](../research205/src/matrix.tex) | 合并 | [T1](SOURCES.md#ref-t1)、[T3](SOURCES.md#ref-t3) | 与总稿 66–71 对照。误差坐标上可取完整模数，整数平方本身只保留较短精度。 |
| 短稿 4 | [两种算术误差下的分拆秩与几何秩](../research205/src/box.tex) | 合并 | [T1](SOURCES.md#ref-t1)、[T2](SOURCES.md#ref-t2) | 与总稿 75–78 对照。几何秩计数、任意切分四次矩和对角目标基本下界应与导线代价应用分开。 |
