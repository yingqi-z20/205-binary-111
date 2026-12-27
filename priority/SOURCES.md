# 前人工作与本项目的对应关系

[声明](../PRIORITY.md) · [检索方法](METHOD.md) · [83 篇专题](NOTES.md) · [总稿](MAIN.md) · [续研](NEXT.md)

> 首轮 S3 的定性覆盖已补充核实，见[专题 16 的推导](followup/CHECKS.md#a16-proof)。原有 70 条待查项的最新状态见[第二轮复查](followup/README.md)。

下列编号供各表引用。同组文献按所回答的问题归类。标出定理、例号或原文段落的条目比对了相应陈述。只读到摘要的条目标明“摘要”，其作用是界定相邻工作的范围，不能用来排除正文中一切更强结果。首版[参考文献](../research205/src/bibliography.tex)另列技术依赖。

<a id="digits"></a>
## 从三的幂的二进制到二的幂的三进制

<a id="ref-d1"></a>

**D1　问题史。** [G. Melfi，MathOverflow，2023-10-27，猜想 1、3、4](https://mathoverflow.net/questions/262193/vice-versa-erd%C5%91s-conjecture/461453#461453) 已提出纯 $3^n$ 的二进制三连一、任意长连一和任意给定字最终出现的猜想。猜想 1 列表漏了 $3^{25}=847288609443$。直接检查其二进制没有 `111`，而 $205\cdot3^{25}\equiv7\pmod8$。这只纠正了例外表，不反驳“最终出现”。即使猜想 3 对长度 11 成立，结合 [P5](../205/local.md) 也只给出本题的充分大指数结论。[另一则长段问题](https://mathoverflow.net/questions/479499/sequences-of-1s-in-binary-expression-of-powers-of-3)询问的是连一长度。论坛上的提问、猜想、证明需分开。

<a id="ref-d2"></a>

**D2　穷举先例。** [R. I. Saye，2022，摘要](https://arxiv.org/abs/2202.13256) 对 $2^n$ 的三进制缺 2、缺 0 两个问题验证至 $2\cdot3^{45}$。[P. Ullberg，aiXiv 2612.01663，摘要](https://aixiv.online/abs/2612.01663) 报告用低位分组复用表，缺 2 范围扩至 $4\cdot3^{45}$。不能将十进制大小不同的界相互排名。

<a id="ref-d3"></a>

**D3　首尾和稀疏中心。** [Ullberg，aiXiv 2612.01791 v4，摘要](https://aixiv.online/abs/2612.01791) 报告的三进制缺 2 检验延至 $3^{47}+2\cdot3^{37}$，也处理到 $c3^j$ 的距离小于 $3^{27}$ 的指数（$c=1,2$，$j\ge46$）。P1 的指数取遍连续区间。P2 先去掉指数末尾二进制零，再同时限制它靠近正、负剩余类的可能性。仅交换 2 和 3 不会把禁用一个三进制数字变成禁用可以重叠的二进制三位字。

<a id="ref-d4"></a>

**D4　有符号稀疏。** [M. Audric，aiXiv 2612.05536 v3，摘要](https://aixiv.online/abs/2612.05536) 对 $n>8$ 且 $2^n$ 三进制无 2 的情形报告平衡三进制重量至少 16，有限化时允许任意大的位号。P3 的对象是带符号二进制表示的最少项数、两个不同截断下的重量和段数，另有不限重复次数的等长块排除。不能把有限树原则本身列为新发现。

<a id="ref-d5"></a>

**D5　进位。** [Ullberg，aiXiv 2612.07003，摘要](https://aixiv.online/abs/2612.07003) 对三进制合法输入乘 $2^s$，在相应长度门槛下，同一个长输出块至多对应三种进位。[专题 18](../205/carry46.md) 对二进制输入块乘 $3^d$ 得到至多 46 种。P5 固定乘数 205，给出让所有 205 种进位都命中禁串的短输入块全表。三个问题的输入限制和量词不同。

<a id="ref-d6"></a>

**D6　合计变化次数。** [J. Liu，aiXiv 2612.03224 v3，摘要](https://aixiv.online/abs/2612.03224) 报告从 $3^0$ 开始的前 $m$ 项，两端补零后的相邻异位数之和至少为 $m^{3/2}/35$。与[续研 09](../research205-next/rate.tex)比较要同时改变起点、系数、观测位段及统计量。交替串有大量变化却完全不含 `111`。反向也不成立，长全一串内有很多 `111` 而没有变化。

<a id="ref-d7"></a>

**D7　字频计算。** [Roettger 与 Ren，摘要](https://arxiv.org/abs/2511.03861) 报告了三进制中二的幂的字频实验。单个幂的频率极限、连续一段幂的合计次数、对例外指数的计数是三个问题。数字串看似均匀不能证明某个指数不存在。

这里的 **aiXiv** 条目是独立站点的公开投稿，与 arXiv 编号体系分开。其存在可作公开先例，未用它们来为本项目证明背书。

<a id="structure"></a>
## 非零位、块复杂度和二项式

<a id="ref-s1"></a>

**S1　光滑数的非零位。** [Y. Bugeaud 与 H. Kaneko，推论 1.5](https://arxiv.org/abs/1704.00432) 的适用性也见 [Bugeaud 的说明](https://arxiv.org/pdf/2608.23017#page=2)。取底 2 和素数集 $\{3,5,41\}$。每个 $X_m$ 为奇数且素因数都在此集合内，故非零位数随 $m$ 趋于无穷。特别地“充分大时至少 41 个 1”已有依据，P4 的实质在于对所有正指数给出低 33 位中的具体见证条件。固定字母表的极端密度约束也要与 $2n-3s\ge35$ 区分。

<a id="ref-s2"></a>

**S2　稀疏幂枚举。** [V. S. Dimitrov 与 E. W. Howe，v4，摘要](https://arxiv.org/abs/2105.06440v4) 列举可写成至多 22 个不同二次幂之和的 $3^n$，以及反向的 25 项问题。乘以 205 可能引起连续进位，无法把重量 40 的假设直接除以 205 转化到该表。[Darsana、Nair、Rout，摘要](https://arxiv.org/abs/2610.08310) 研究带单位系数的丢番图方程与稀疏完全幂。一般有限性结论不提供 P4 的见证位段。

<a id="ref-s3"></a>

**S3　复杂度。** [R. Stephan，定理 A、B 及文前版本说明](https://arxiv.org/pdf/2607.14774) 已讨论 $3^m$ 的周期和子字复杂度。[Bugeaud，定理 1.2](https://arxiv.org/pdf/2608.23017#page=2) 排除固定线性复杂度上界的无限字前缀、尾零受限且素因子只取有限集的无界序列。上述素数集同样适用。它不能直接给出[专题 16](../205/determinant.md) 从 $n\ge10^6$ 起对全部 $\ell\le n/50$ 的有限字估计或两端截断后的周期常数。文献里的“复杂度大”不保证给定的三个比特出现。

<a id="ref-s4"></a>

**S4　二项式。** [G. Barat 与 P. J. Grabner，定理 7、推论 8](https://www.math.tugraz.at/~grabner/Publications/Binomial.pdf) 在多行组成的区域统计去除素因子后的单位部分。总稿定理 4.1 逐行固定 $m$，给定部分下标低位和赋值，再按组概率平均偏差，模数随 $m$ 增大。另见[同作者关于空间等分布的摘要](https://doi.org/10.1515/udt-2016-0017)，它对三角形中满足剩余条件的点作统计。对所有行平均无法控制任意指定的一行。这里仍需排查固定行的其他分布定理，暂不声明。

<a id="ref-s5"></a>

**S5　丢番图工具。** [Evertse 讲义，定理 1.1](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf)、[Evertse、Schlickewei 与 Schmidt 的单位方程界](https://arxiv.org/abs/math/0409604)、[Kleinbock 与 Tomanov 的定量非发散框架](https://arxiv.org/abs/math/0506510)是分块、退化子和与逼近的先例。另见[线性形式估计](https://arxiv.org/abs/1907.10253)及[模双曲线综述](https://arxiv.org/abs/1103.2879)。本组用作方法定位，未逐条复证这些工具的适用常数。

<a id="ref-s6"></a>

**S6　两个须排除的近题。** [完全幂的少数位问题](https://www.numdam.org/item/ASNSP_2013_5_12_4_941_0/) 的摘要限制大素数次完全幂仅有三四个 1 的表示。因 $v_5(X_m)=1$，$X_m$ 根本不是指数大于一的完全幂。[光滑且稀疏的数的构造](https://doi.org/10.4153/S0008439523000504) 研究此类整数的丰度，未要求每一个都形如 $205\cdot3^m$。不能由丰度推知指定轨道命中。

<a id="count"></a>
## 区间计数、数字集和交集

<a id="ref-c1"></a>

**C1　动力系统与进位图。** [J. C. Lagarias，摘要](https://arxiv.org/abs/math/0512006) 已考察带初值的实数及三进整数乘二轨道。[W. Abram 与 Lagarias，摘要及交集问题](https://arxiv.org/abs/1308.3133) 研究三进 Cantor 集的多个乘法平移交集。P6 的原图由指定七个乘数和禁止跨位连续三个 1 的条件决定。P9 还要在给定指数区间里对无界的 $j$ 取并，固定乘法平移的维数不直接控制这种并。

<a id="ref-c2"></a>

**C2　缺数字计数。** [J. Zhao 与 R. Li，摘要](https://arxiv.org/abs/2405.06220) 对代数整数幂的缺数字计数给出上界。[H. Yu，定理 1.3](https://arxiv.org/abs/2611.35742) 改进 $2^n$ 三进制缺 2 的经典指数。不能直接把 P7 归结为八进制缺 7。即使不计首项和公差，允许其余七个数字给出的朴素增长指数 $\log_8 7$ 也约为 0.936。二进制 `1110` 写为八进制 `16` 即已漏检。

<a id="ref-c3"></a>

**C3　对起点一致的界。** [Ullberg，aiXiv 2612.01792，摘要](https://aixiv.online/abs/2612.01792) 对任意区间控制若干低位缺 2 的次数。[同作者 2612.01664，摘要](https://aixiv.online/abs/2612.01664) 在三进制缺位问题中结合低位傅里叶估计与首位间距。P7 需统一处理公差含任意高次因子 2 的退化情况，P8 则采用两种低位权并选择可用的旋转尺度。故不声明首尾联合或傅里叶方法的首创。

<a id="ref-c4"></a>

**C4　投影和相交。** [H. Yu 的实数相交问题](https://arxiv.org/abs/1811.11073)、[E. Corso 与 P. Shmerkin 的实数空间投影和截集](https://arxiv.org/abs/2409.04608) 是续研 02、05 的近源。二进整数中的截集要额外处理数位顺序及进位。[C. Badea 与 S. Grivaux，摘要](https://arxiv.org/abs/2303.01089) 讨论乘法不变测度的傅里叶系数，对具体幂轨道还需单独论证。

<a id="ref-c5"></a>

**C5　余数和指数和。** [Erdős、Mauduit、Sárközy 的余数分布研究](https://doi.org/10.1006/jnth.1998.2229) 限制可用数字，[Shparlinski 与 Thuswaldner，摘要](https://arxiv.org/abs/2105.04835) 限制二进制数字和或其剩余类。此处还要处理相邻位约束、增长模数、单个陪集上的覆盖，以及事先选定哪些位置可用。平均分布与每个剩余类都有见证的区别尤其重要。

<a id="ref-c6"></a>

**C6　等差数列的方向。** [A. Walker 与 A. Walker，摘要](https://arxiv.org/abs/1809.02430) 问受限数字组成的数集本身能容纳怎样的等差数列。总稿 86.1、92.1 的等差数列在指数上，数值 $X_m$ 构成等比数列。P7 不据题名相似判断重复或原创。

<a id="ref-c7"></a>

**C7　区间定理和外部依赖。** [Evertse 与 Ferretti 的定量子空间定理](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf) 为续研 09 使用的区间估计提供基础。P8 的全尺度推广另引[曲线周期子空间定理](https://github.com/openai/math/blob/0a7d702ba75d/lean/docs/382.md)，参见 [Sutherland 的核查页](https://math.mit.edu/~drew/leopoldt/)与[本项目的推导](../205/logangles.md)。外部命题的核查范围不涵盖本项目推导。

<a id="ref-c8"></a>

**C8　两个仿射指数的联合计数。** [Yi Yu，2026-12-01，Zenodo](https://doi.org/10.5281/zenodo.24703843) 的[公开摘要](https://aixiv.online/abs/2612.00297) 对给定 $q\ge2,b\ge0$，同时要求 $2^n,2^{qn+b}$ 三进制缺 2，给出含因子 $2^{v_3(q-1)}$ 的计数界。P9 中选取的是二进制禁串，目标为逐项存在某个 $j$ 使 $m,2^jm\in E$。即便有每个固定 $j$ 一致的上界，对无穷多个 $j$ 直接求和仍无效。不能认领仿射配对这一问题设置。

<a id="ref-c9"></a>

**C9　乘数、进位图的谱。** [M. H. Thaler，摘要](https://doi.org/10.5281/zenodo.24130044) 包括任意非零三进初值的乘二轨道。[T. Iuzhakov，摘要](https://doi.org/10.5281/zenodo.25431263) 比较三进乘数 $1+2\cdot3^k$ 的进位图分量熵。初值推广和谱分析已有近例，均不直接给出 P6 的七乘数二进制矩阵。

<a id="ref-c10"></a>

**C10　能量与自动序列。** [de Dios Pont 等](https://arxiv.org/abs/2112.09352)与[Shao、Sun](https://arxiv.org/abs/2610.07490)的摘要研究离散立方体的高阶加法能量。坐标相加与解释成整数后相加有进位差异，例如 $1+1=2+0$ 在逐坐标求和时不成立。[Byszewski、Konieczny、Müllner 的自动序列分解](https://arxiv.org/abs/2002.09509) 提供另一对照。稀疏语言在环境集合中的绝对误差界未必给出相对其自身大小的衰减。

<a id="language"></a>
## 形式语言和归纳

<a id="ref-l1"></a>

**L1　归纳不变量。** [Fijalkow 等，Monniaux 问题，摘要](https://arxiv.org/abs/1907.08257) 和 [Lefaucheux 等，Porous Invariants，摘要](https://arxiv.org/abs/2106.00662) 已把证明安全性的归纳不变量是否存在作为研究对象。要比对本稿，须同时固定初值、正向乘法封闭、排除的目标集、标准二进制编码及不变量的语言类。对半线性集合的限制不能自动外推到线性上下文无关语言或可见下推语言。

<a id="ref-l2"></a>

**L2　可识别性。** [Albayrak 与 Bell，摘要](https://arxiv.org/abs/2304.09223) 控制不同进制的稀疏自动集相交。[Hieronymi、Manthe、Schulz，摘要](https://arxiv.org/abs/2407.15118) 比较实数结构中的两种标量乘法可定义性。这里允许指数增长的合法语言，且不变量只需包含指定轨道并向前闭合，未要求两种进制同时可识别。两者是相邻问题，不能作为本文判别式的首创证据。

<a id="ref-l3"></a>

**L3　模型出处。** [Alur 与 Madhusudan 的可见下推语言](https://www.cis.upenn.edu/~alur/Stoc04.pdf) 由输入字母决定栈操作类别，续研 12 使用此限制。[Ablayev 与 Karpinski 的乘法分支程序](https://doi.org/10.1016/S0890-5401%2803%2900118-4) 研究有序随机只读一次的整数乘法计算。总稿 43 的对象是指数的合法低位判定，并允许各矩形分别选平衡切分。两种下界的输入函数和切分自由度都不同。

<a id="roots"></a>
## 三进赋值、根数和电路

<a id="ref-r1"></a>

**R1　插值。** [Bhargava 的 P-orderings](https://doi.org/10.1515/crll.1997.490.101) 是按赋值选择插值点的先例，见[总稿文献说明](../research205/src/bibliography.tex)。另见 [K. Johnson 关于有限子集的 P-ordering](https://doi.org/10.1007/s10801-008-0157-9)。需另查总稿 51 的特定候选集与树路径公式是否已含在一般插值定理中。总稿 54 的行列式方法可对照 [Koiran、Portier、Tavenas 的实数 Wronskian 工作](https://arxiv.org/abs/1205.1015)。

<a id="ref-r2"></a>

**R2　根数和赋值数。** [Koiran、Portier、Rojas，例 1.16](https://arxiv.org/pdf/1309.0486#page=5) 的递推已有指数多个 $p$ 进根，文中指出该例只有线性个不同赋值。另一边，[Rojas 2003 年预印本 v2，定义 2、定理 2](https://arxiv.org/pdf/math/0304100v2#page=2) 使用整数常数和加法复杂度 $s$，给出的不同非零根模长数上界为 $s(s+1)/2$。本次只核对这个版本中的这一表述。

<a id="ref-r3"></a>

**R3　已知的折叠先例。** [Grigoriev 与 Podolskii，定理 33、35 及其证明](https://arxiv.org/pdf/1706.00080#page=31) 迭代分段线性折叠，在一元热带电路中用线性规模产生指数多个根，并说明怎样将根变成整数。将本稿的更新 $v\mapsto\min(v,L-v)$ 除以 $L/2$，设 $x=v/L$，便得到 $1-\lvert 2x-1\rvert$。经坐标反射可与文献中的折叠比较。热带折点、代数闭域中的根模长、在 $\mathbb Z_3$ 中指定旁支的简单根是三个层次，提升时还要控制抵消及剩余域中的根。**对折叠思想、指数现象以及总稿 58 的首创性均保留判断，不声明优先。**

### 可复核的版本差异

取[总稿 58.1](../research205/src/folding.tex) 的 $s=4$。令 $A_0=3z$、$B_0=1$，并对 $1\le i\le4$ 取
$$
A_i=A_{i-1}^2-3^{2^{5-i}} B_{i-1}^2,\qquad B_i=A_{i-1}B_{i-1}.
$$
每个 $B_i$ 只用乘法。把 $3z$ 中的 3 并入系数后，$\prod_{i=1}^4 A_i$ 符合上引定义 2 的四次加减表示。对每个 $k=0,\ldots,14$，直接展开 $A_i(3^k T)$，除去整除所有系数的最大 3 的幂，再模 3。下表给出使 $T=\pm1$ 都是简单根的因子。

| $k$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $i$ | 4 | 3 | 4 | 2 | 4 | 3 | 4 | 1 | 4 | 3 | 4 | 2 | 4 | 3 | 4 |

[复算脚本](check_examples.py)检查函数值为零且导数非零。由简单根提升，每一列在两个不同单位剩余类各给出一个根，赋值为 $k$。合计 30 个根，恰等于总次数。故有 15 个模长，超过该版本所写的 10。这个比较不涉及普通整数根数的猜想，也没有断言这是首次指出差异。

<a id="tensor"></a>
## 张量、几何和误差模型

<a id="ref-t1"></a>

**T1　共享指标和算术比较。** [Vrana 与 Christandl，摘要](https://arxiv.org/abs/1603.03964) 已研究共享指标蒸馏与割的关系。OpenAI 的 [Arithmetic tensor geometry](https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026) 和 [Simultaneous adelic comparison](https://github.com/openai/math/tree/main/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026) 是直接理论来源。另见 [Feng](https://arxiv.org/abs/2612.21913) 和 [Eto](https://arxiv.org/abs/2612.39031) 的摘要。平面布局、导线代价、两误差比较和共同容量均有先行框架。对本稿特定窗口、参数曲线和极值构造，需要逐一定义换算后才能判断等价性。

<a id="ref-t2"></a>

**T2　几何秩。** [Kazhdan、Lampert、Polishchuk，定理 A1](https://arxiv.org/abs/2104.10198) 联系 Schmidt 秩与奇点。[Chen 与 Ye](https://arxiv.org/abs/2605.04859) 讨论多线性簇和域扩张。[Kopparty、Moshkovitz、Zuiddam](https://arxiv.org/abs/2002.09472) 引入几何秩，[Bik 等](https://arxiv.org/abs/2502.10007) 比较取极限和扩域下的强度与分拆秩。总稿 75–77 需分别核对域、任意二分、整除误差、实误差及分母。即使零误差退化到已知秩问题，也不能据此判断整条三参数曲线。

<a id="ref-t3"></a>

**T3　额外前提。** [截断 Vojta 相关预印本](https://github.com/openai/math/tree/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026) 和[张量渐近谱的欧氏几何](https://github.com/openai/math/tree/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026) 按[原稿依赖说明](../output/205-成果导读.md)列出。没有借此宣称外部猜想已解决，也没有把带这些前提的推论纳入声明。
