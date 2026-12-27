# 205 乘三的幂与二进制禁串 111 的公开优先权声明

[项目首页](README.md) · [本轮补充 P10–P16](PRIORITY.md#supplement) · [70 项复查](priority/followup/README.md) · [检索范围和数据](priority/METHOD.md) · [前人工作对照](priority/SOURCES.md) · [专题](priority/NOTES.md) · [总稿](priority/MAIN.md) · [续研及短稿](priority/NEXT.md)

**本项目尚未解决原题。** 设 $X_m=205\cdot3^m$，$E$ 为使 $X_m$ 的标准二进制表示不含 `111` 的正整数 $m$ 的集合。即使下列结果全部成立，仍不能判定 $E$ 为空。

## 声明及时间依据

本项目就下列 **P1 至 P16 明确列出的结果**，在[首轮](priority/METHOD.md)及[第二轮检索](priority/followup/README.md)能核验的公开资料范围内，主张首次公开报告的优先权。可核验的公开时间取 **不晚于 2026 年 12 月 26 日 19:48:26 UTC**。P1–P6 涉及计算结果或有限证书，P7–P9 涉及研究稿中的计数估计。第二轮的 P10–P13 有本轮重算的有限证据，P14–P16 限于首版长枚举报告。各项在首版已有相应文字、程序或推导。本次比对未找到早于该时点、已报告同一结果或能直接推出全部相应结论的公开材料。每一项均可由更早文献单独修正。

- [GitHub 首版 v0.1.0](https://github.com/yingqi-z20/205-binary-111/releases/tag/v0.1.0) 的 [API 记录](https://api.github.com/repos/yingqi-z20/205-binary-111/releases/498794532) 给出 `published_at`。[首版提交](https://github.com/yingqi-z20/205-binary-111/commit/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6)及[文件校验表](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/SHA256SUMS)用于定位当时公开的内容。各项的首版原始证据链接固定到该提交。
- 稿面 12 月 20 日、25 日只记录整理进度。首版没有作优先权声明。P1–P9 在 [v0.2.0](https://github.com/yingqi-z20/205-binary-111/blob/81a954266d3d148f71c1923b730defcebb99e94d/PRIORITY.md) 提出，P10–P16 在 v0.3.0 提出。只有首版已有的内容按首版公开时间比较。新增的复核程序和导出表不作追溯。GitHub 时间是可复查的发布记录，不能证明最早发现时间。
- 声明以项目名义提出。材料使用 AI 辅助整理，不据账号或提交署名认定个人贡献、独立发现、全球首创或排他权利。研究稿未经独立同行评议。本声明不对正确性作额外担保。

## 六项有计算或有限证书的结果

写 $m=2^v q$，$q$ 为正奇数。$n$ 是 $X_m$ 的二进制位数，$s$ 是其中 1 的个数。以下均保留原文的量词和计算依赖。

| 编号 | 具体主张 | 首版证据与最接近的前例 |
|---|---|---|
| P1 | 对 $1\le m\le 2^{54}$ 的连续区间报告 $E$ 中元素数为零。起点为 1，含上端点。 | [算法](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/hilo.md)和 [16 批记录](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/checkpoints/hilo-audit.txt)。[D2、D3](priority/SOURCES.md#digits) 检验二的幂的三进制。这里限于本系数、禁串和区间的计算结果。 |
| P2 | 对所有 $m\in E$，$q$ 到 $2^{435}\mathbb Z$ 的距离大于 $2^{42}$，不限制 $v$。 | [同余转移证明](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/README.md#奇数部分的完整结果)、[正向](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/odd.log)与[负向](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/odd-below.log)各 119 组。[D3](priority/SOURCES.md#digits) 已研究例外指数靠近三的幂或其两倍的情形，所用进制、中心与半径均不同。 |
| P3 | 对 $m\in E$，用 $\pm2^j$（$j\ge0$）表示 $m$ 至少需 10 项。$q$ 的最低 584 位至少含 11 个 1，最低 535 位至少含 6 段 1。另排除了标准二进制形如 $1^a(0^b1^a)^{r-1}0^v$ 的全部指数，$a,b,r\ge1$、$v\ge0$。 | [各树及截断规则](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/families.md)与[重复块证书](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/blocks.py)。[D4](priority/SOURCES.md#digits) 已用平衡三进制限制指数，树搜索及有符号展开不在主张内。 |
| P4 | 对全部正指数，若 $s\le40$ 则最低 33 位已有 `111`。对 $m\in E$ 还得 $2n-3s\ge35$。 | [折叠求和](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/fold.md)与[三位窗口余量](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/deficit.md)分别证明两项。[S1、S2](priority/SOURCES.md#structure) 给出渐近稀疏性或纯幂枚举，均未给出这一对全范围界。 |
| P5 | 乘 205 时，完全未知输入进位，只在同一块内寻找 `111`，最短可强制命中的块长为 11。全部 88 个输入值是 $2047-10j$ 或 $1018-10j$，$0\le j\le43$。 | [间隙证明](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/local.md)及[穷举](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/check.py)。[D1、D5](priority/SOURCES.md#digits) 分别涉及纯幂猜想和长块反求进位，量词不同。本项仅指精确分类。 |
| P6 | 对 $1,81,\ldots,81^6$ 七个乘数同时避开 `111` 的第 86 节进位图，报告 17,296,569 个可达状态，其中 10,521,994 个可回零，保留图的谱半径严格介于 1.15401887 和 1.15401901 之间。 | [图定义与正向量不等式](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/seven.tex#L86)及[程序](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/checks/seven_graph.cpp)。[C1、C9](priority/SOURCES.md#count) 已有乘法平移交集的有限图方法。只主张该图及数值。 |

**复核限度。** P1 核对了批次、表、样本和缩小规模的逐项对照，P2 核对了分组、样本和边界，P3 的深树核对了记录及前三层并重算重复块。未从头重跑全部长枚举。P4 重新运行两份 C++ 枚举，分别复得 11 类和 94 类，随后执行整数检查。P5 的短块及 P6 的图已全部重算。详见[复核指南](VERIFY.md)和[本次检查](priority/METHOD.md#checks)。

## 三项研究稿中的计数估计

下三项只主张首次公开写出相应估计和所附推导。有限程序仅能核对推导中的部分步骤。三项分别涉及任意公差、特定长度的区间和逐项可变的倍增，不能只按小数大小比较。

| 编号 | 具体主张 | 首版出处与区别 |
|---|---|---|
| P7 | 任意 $N$ 项正整数等差数列，正公差任取，落入 $E$ 的项数为 $O(N^{0.829597})$，隐常数对首项、公差一致。 | [定理 92.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/uniform.tex#L3)。[C2、C3、C9](priority/SOURCES.md#count) 研究缺一个数字的问题。将每三位分组视为八进制只能检出对齐的 `111`，也没有给出这里的公差一致性与指数。 |
| P8 | 存在无穷多个二次幂 $N$，对每个这样的 $N$，任意连续 $N$ 个正整数中属于 $E$ 的个数为 $O(N^{0.799997})$。 | [首尾联合估计](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/joint800.md)与[端点检查](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/check800.py)。[C3](priority/SOURCES.md#count) 已有首尾联用。此处不包括借助外部定理得到的全尺度版本。 |
| P9 | 任意连续 $N$ 个正整数中，满足 $m\in E$ 且存在 $j\ge1$ 使 $2^jm\in E$ 的 $m$ 有 $O(N^{0.7572})$ 个，$j$ 可随 $m$ 改变。 | [续研 01 定理 1 第 2 项](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/pair.tex#L70)。[C1、C8](priority/SOURCES.md#count) 已有固定乘数交集及仿射配对估计。它们未给出本题对逐项变动的 $j$ 取并后的界。 |

<a id="supplement"></a>

## v0.3.0 补充的七项声明

下列四项在本轮重做了对应的有限计算或整数证书。前三项限定参数和精确结论，第四项限定不等式。下方另列三项依赖首版长枚举的计算报告。[文献对照](priority/followup/SOURCES.md)和[推导与复算](priority/followup/CHECKS.md)说明依据和限制。

<a id="p10"></a>

### P10　乘 3 与乘 9 的完整有理起点分类

取 $x\in[0,1)$，要求每个 $j\ge0$ 的 $\{M^jx\}$ 的二进制小数均避开 `111`，双重展开取以零结尾者。$M=3$ 恰有 **115** 个起点，最大既约分母 189。$M=9$ 恰有 **509** 个，最大既约分母 5256。只主张该分类。[Furstenberg 定理](priority/followup/SOURCES.md#y6)已足以推出集合有限且全为有理数。

[首版分类](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/neighbors.md) · [首版列举程序](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/neighbors.py) · [A22 比较](priority/followup/A.md#a22) · [本轮逐项复算](priority/followup/CHECKS.md#a22-proof)

<a id="p11"></a>

### P11　二进整数上八个二项式系数的分类

对 $z\in\mathbb Z_2$，八个 $205\binom zj$（$1\le j\le8$）的所有有限低端均不含 `111`，当且仅当 $z\in\{0,1,2,5\}$。只主张定理 3.1 的等价式。把系数拼回整数幂的推论还有额外限制。逐项模素数幂求值和跨行统计已有前例。

[首版定理 3.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/five.tex#L9) · [M03 比较及首轮说明更正](priority/followup/M.md#m03) · [本轮复算](priority/followup/CHECKS.md#m03-proof)

<a id="p12"></a>

### P12　三个仿射递推公比下的高位命中

严格递增的正整数序列满足 $m_{j+1}=B m_j+c$，$c$ 为任意固定整数。当 $(B,k)$ 为 $(2,23),(3,35),(4,42)$ 之一时，无穷多个 $j$ 使 $X_{m_j}$ 的最高 $k$ 位内含 `111`，不足时右补零。未主张这些长度最短，不包括其他公比或一般的带孔动力系统方法。

[首版推导和日志索引](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/affine.md) · [首版程序](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/affine.cpp) · [A30 比较](priority/followup/A.md#a30) · [本轮复算](priority/followup/CHECKS.md#a30-proof)

<a id="p13"></a>

### P13　无三连一字的任意子集的模加法能量

$S_j$ 为允许前导零且不含 `111` 的 $j$ 位二进制字代表的整数集合。对每个 $A\subseteq S_j$，
$$
\#\{(a,b,c,d)\in A^4:a+b\equiv c+d\pmod{2^j}\}
 \ll 1.327^{j/5}\,|A|^{17/6}.
$$
隐常数与 $A,j$ 无关。只主张这个带进位且适用于任意子集的界。未主张最优常数、一般能量方法或由此得到的其他区间估计。

[首版式 (1)](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/young.md) · [整数证书](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/young.txt) · [A78 比较](priority/followup/A.md#a78) · [本轮复算](priority/followup/CHECKS.md#a78-proof)

### 三项基于首版长枚举的计算报告

**下列 P14–P16 仅主张首次公开报告相应排除结果。** 三项均保留首版程序、有限化论证及长枚举记录这一依赖。本轮检查了各组的完整性、统计量、极端样本和小规模对照，未从头重跑全部长枚举。具体见[复核边界](priority/followup/CHECKS.md#logs)。设 $m\in E$，写 $m=2^v q$，$q$ 为正奇数。下文从最低位向最高位读 $q$ 的标准位串。

<a id="p14"></a>

#### P14　前段加周期长至多 30

该串不可能由长 $a\ge0$ 的任意前段和此后周期为 $d\ge1$ 的重复段构成且 $a+d\le30$。最后一个周期允许截短，$v$ 不设上界。

[首版论证和五组记录](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/periodic.md) · [程序](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/periodic.cpp) · [A08 比较](priority/followup/A.md#a08)

<a id="p15"></a>

#### P15　25 个起点的重复与互补排除

设 $q$ 有 $N$ 位，按 P2 有 $N\ge43$。从位号 $0,\ldots,24$ 各取长 $\min(N-24,299)$ 的窗口。任意两个既不相同也不逐位互补，允许重叠。只主张这一窗口排除。

[首版论证](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/repeats.md) · [250 行记录](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/repeats.log) · [程序](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/repeats.cpp) · [A09 比较](priority/followup/A.md#a09)

<a id="p16"></a>

#### P16　组宽 9 到 12 时的两字排除

任取 $B\in\{9,10,11,12\}$，在 $q$ 的低端补 $s$ 个零，$0\le s<B$，即读 $2^sq$。按 $B$ 位分组后，不可能让每组都从同一对固定的 $B$ 位字中任取一个，即使最高组允许在高位端截短。涵盖全部 42 种宽度和对齐组合。

[首版论证和分组统计](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/alphabet.md) · [程序](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/alphabet.cpp) · [A11 比较](priority/followup/A.md#a11)

## 哪些内容没有主张

原题来源、选定 205、题附 $2^{40}$ 范围、小输入见证、模 8 观察、先前的数学工具以及各稿中未明确列入的内容均不在本声明中。四个未完成目标没有计入。特别是数位和发散可由已有文献推出，关于热带电路已有十分接近的折叠构造，详见[逐项比较](priority/SOURCES.md#roots)。本声明未收录的项目也不能一律据此认定为重复工作。

若有更早或同日的来源，欢迎在 [Issues](https://github.com/yingqi-z20/205-binary-111/issues) 提供编号、可核对的公开时间、版本、页码或定理号，以及同一性或蕴含关系。若发现更早结果，将缩小或撤回对应条目并留存更正记录。同日且无法排序时保留并列或未定。若推导失效，将明确标记或撤回对相应结果的主张。
