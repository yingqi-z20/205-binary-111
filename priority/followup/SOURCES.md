# 第二轮所用文献及适用范围

[复查总表](README.md) · [首轮来源](../SOURCES.md) · [逐项检索式](queries.tsv) · [推导与计算](CHECKS.md)

Y 编号是比较问题的分组，同组可能有多份资料。文中的“摘要”或“作者说明”只用来核对所声称的范围。没有把它们当成排除整部文献其他结果的依据。部分链接为预印本或滚动更新的源文件，版本以 2026 年 12 月 27 日检索时所见为准。

## 数位、指数与乘法轨道

<a id="y1"></a>

**Y1**　[Coons，关于 Stoneham 数的论文，引理 2.6](https://arxiv.org/pdf/1212.3449#page=4)给出奇素数幂的原根提升。模 9 可直接验算。该文引理 2.7 的陈述要求底大于 2，A05 的二进制三位论证另用长除法。

<a id="y2"></a>

**Y2**　[Bugeaud，定理 1.2 的证明，§2.2–2.3，尤其第 6–7 页](https://arxiv.org/pdf/2608.23017#page=6)在推出复杂度前已排除正比例长的重复块。另见 [Stephan v3，第 4 页的比较](https://arxiv.org/pdf/2607.14774v3#page=4)。据此修订首轮 S3 对定性覆盖的判断，见[推导](CHECKS.md#a16-proof)。

<a id="y3"></a>

**Y3**　[Zsigmondy 定理及例外，MathWorld](https://mathworld.wolfram.com/ZsigmondyTheorem.html)为二手陈述。对 $2^d-1$，$d>1$ 时须留出 $d=6$。阶的计算还可直接验 $2^{10}\equiv-1\bmod41$ 及 $2^4\not\equiv1\bmod41$。

<a id="y4"></a>

**Y4**　[A. I. Bonciocat、N. C. Bonciocat 与 Zaharescu，素数幂取值的不可约性判据](https://ssmr.ro/bulletin/pdf/54-1/Bonciocat.pdf)考虑整系数多项式的特殊取值。A17、M16 需要分别核对取值本身、根的位置和额外素因子，不能只检查数码系数。

<a id="y5"></a>

**Y5**　[Ullberg，乘法碰撞与进位，§4](https://aixiv.online/pdf/2612.07003#page=5)采用三进制合法输入乘二的幂。另读[区间及指数限制 v4，定理 3](https://aixiv.online/pdf/2612.01791v4#page=2)与 [Audric 的有符号重量结果 v3，摘要](https://aixiv.online/abs/2612.05536)。这是 aiXiv 站点，首轮 D3–D5 列有数字。涉及命中对象时应同时核对进制、幂底和被限制的是指数还是幂值。

<a id="y6"></a>

**Y6**　[Han Yu 的 Furstenberg 定理证明，定理 1.4](https://math-hanyu.github.io/fu_1.pdf#page=4)说圆周上对乘 2、乘 3 都正向不变的无限闭集是整个圆周。只需用此版本，乘 9 情形的归约另见[复算](CHECKS.md#a22-proof)。

<a id="y7"></a>

**Y7**　[Glendinning 与 Sidorov，The doubling map with asymmetrical holes，摘要](https://arxiv.org/abs/1302.2486)研究加倍映射避开一段开区间的存留集合。A22 同时约束第二个乘法。A30 改为对数坐标上的多个区间与未知固定平移，且递推的公比可不同。

<a id="y8"></a>

**Y8**　[J. Liu，定理 8](https://aixiv.online/pdf/2612.03224v3#page=4)给 $3^j$ 序列补零后总变化数的下界。首轮 D6 已列常数。行内变化、跨行新常值段和指定可重叠字的总次数分别对照 B08、B09。

<a id="y9"></a>

**Y9**　[Sobolewski，定理 1、2](https://arxiv.org/pdf/1809.06947#page=2)研究阶乘在给定进制下最后固定个数的非零尾段及其频率。即使在底 2 下除去 2 的幂，模数随区间长度增长的误差仍需另证。

<a id="y10"></a>

**Y10**　[Iuzhakov，v4.0.0 发布页](https://github.com/ppadfoot/lagarias-zero-dimension/releases/tag/v4.0.0)及[作者的 v4 说明](https://github.com/ppadfoot/lagarias-zero-dimension)列出三进制乘二的多次访问、定理 13.1 的典型底与 §§15–17 的乘法交集、典型乘数及圆周结果。此处按作者列出的命题范围对照，未复证该预印本。固定乘数交集、一致有限访问和典型参数的量词各异。另见 [Abram、Bolshakov 与 Lagarias 的两个无限族](https://arxiv.org/pdf/1508.05967)。

## 偏差、能量、插值和分布

<a id="y11"></a>

**Y11**　[Bhrushundi 等，多线性形式偏差，摘要](https://arxiv.org/abs/1804.09124)讨论二元域。[有限域上解析秩与分拆秩，摘要](https://arxiv.org/abs/2211.05780)也在域上工作。[Rao 对 Bourgain 双源提取的讲解](https://homes.cs.washington.edu/~anuprao/pubs/bourgain.pdf)涉及特定提取函数。输入为独立集合并不能推出任意指定的算术函数也是提取器。

<a id="y12"></a>

**Y12**　[Cladek 与 Tao，定理 1.3–1.4](https://arxiv.org/pdf/2012.02747#page=3)要求一段尺度的正则性，改进量含绝对常数。另见[固定数字集的和差集及维数研究，摘要](https://www.preprints.org/manuscript/202512.0126)。限制任意子集在循环群上的四元组数还需计入进位，见首轮 C10 与[五位检验](CHECKS.md#a78-proof)。

<a id="y13"></a>

**Y13**　[Granville，定理 1](https://www.cecm.sfu.ca/organics/papers/granville/paper/binomial/html/node2-an.shtml)及[证明](https://www.cecm.sfu.ca/organics/papers/granville/paper/binomial/html/node3.html)用进位和去素因子后的阶乘给出素数幂模二项式余数。用来判别一个位置是可行的，判断所有二进整数是否通过八个条件还需封闭全部剩余类。

<a id="y14"></a>

**Y14**　[Poonen，Squarefree values of multivariable polynomials，定理 3.2](https://math.mit.edu/~poonen/papers/sqfree.pdf#page=3)的整数密度结论带有 abc 输入。无平方因子、根基对数渐近和可变进位产生的反例是不同命题，条件另见首轮 T3。

<a id="y15"></a>

**Y15**　[Eberhard 与 Varjú，定理 1.1](https://arxiv.org/pdf/2003.08117#page=3)给仿射随机游走的熵阈值，第二项对占比趋于一的模数给上界。另读 [Shparlinski 与 Thuswaldner，摘要](https://arxiv.org/abs/2105.04835)，其限制为数位和或数位和同余。

<a id="y16"></a>

**Y16**　[Shitov，矩阵代数长度，摘要](https://arxiv.org/abs/1807.09310)与 [Jia、Capel，一般位置量子 Wielandt 不等式，摘要](https://arxiv.org/abs/2301.08241)分别用于核对累计长度和等长乘积两个模型。需要另行验证带禁字状态的可逆矩阵模型。

<a id="y17"></a>

**Y17**　[Prasad、Rajkumar 与 Reddy，§2 的 P-ordering](https://arxiv.org/pdf/1709.08026#page=4)和 [Amini，树阶乘，定理 1.1](https://www.math.ens.psl.eu/~amini/Publications/TreeFactorials.pdf#page=2)处理极小赋值选择与树上序列。首轮 R1 列有 Bhargava 原始论文。标量和分支差别见[推导](CHECKS.md#m51-proof)。

<a id="y18"></a>

**Y18**　[Swaenepoel，Squares with a positive proportion of preassigned digits，定理 1](https://webusers.imj-prg.fr/~cathy.swaenepoel/article_squares_AM.pdf#page=4)能对给定位置计数，允许比例受参数限制。预设少量位不能在未指定的全部窗口上保证合法性。

## 张量、窗口和组合构造

<a id="y19"></a>

**Y19**　[Arithmetic tensor geometry，定理 1.1 及 8.1](https://mathcommunity.github.io/oai-math-revised/papers/Arithmetic-tensor-geometry-December-11-2026/paper.pdf#page=27)给出两误差和共享指标的模近似框架。参照 [Feng，第 8–9 页](https://arxiv.org/pdf/2612.21913#page=8)对两误差和多处比较的陈述。这里的定理号按链接版本。

<a id="y20"></a>

**Y20**　[Kazhdan、Lampert 与 Polishchuk，附录 A，定理 A.1(i)](https://arxiv.org/pdf/2104.10198#page=19)给出 Schmidt 秩与余维上界。[Chen 与 Ye，定理 1.5](https://arxiv.org/pdf/2605.04859#page=3)涉及扩域下的稳定性。必须区分复数域上的代数零集和有限剩余类取值。

<a id="y21"></a>

**Y21**　[Willy Nilsson，Rank with unrestricted divisible errors，v2 摘要](https://certxiv.org/abs/certxiv%3A2612.00081v2)有首次公开及修订时间，分别为 2026 年 12 月 13 日和 21 日。整数矩阵、模数至少 2、目标由行列互不相交的矩形组成时给出精确最佳平方误差。另述带公分母的结果，不能把整数精确公式无条件用于有理情形。

<a id="y22"></a>

**Y22**　[Shuhong Gao，Arithmetic Matrix Approximation and Rank-Constrained Lifts，定理 1、2](https://arxiv.org/pdf/2612.36054#page=5)就固定矩阵的分母和修正步长区分极限情形，并给出收敛率。定理 1 引述 Nilsson。两点与多点、固定维度与维度增长要分别处理。

<a id="y23"></a>

**Y23**　[Simultaneous adelic comparison and arithmetic tensor geometry，源文件](https://raw.githubusercontent.com/openai/math/main/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex)中搜索 `prop:J5`。联合线性读数命题把行列式估值计入窗口上界，并对特定独立新变量给等号。原稿另列[依赖说明](../../research205/src/bibliography.tex)。

<a id="y24"></a>

**Y24**　[Nathanson，On the ubiquity of Sidon sets，摘要](https://arxiv.org/abs/math/0304496)以无序和表示的个数界定 Sidon 性质。只作为 M80 的位置重合参照，未用来排除其他组合设计可能覆盖该项。

## 截集、赋值、语言及其他邻题

<a id="y25"></a>

**Y25**　[Corso 与 Shmerkin，命题 3.8](https://arxiv.org/pdf/2409.04608#page=31)在欧氏空间的投影和截集框架中工作。[Hare 与 Vávra，摘要](https://arxiv.org/abs/2307.07375)讨论 $p$ 进自相似集与路径集。二进制低位顺序下的仿射进位及相关坐标仍须单独比对。

<a id="y26"></a>

**Y26**　[Evertse、Schlickewei 与 Schmidt，定理 1.1](https://arxiv.org/pdf/math/0409604#page=2)约束有限秩乘法群中的非退化等式，计数界仅依赖变量数和秩。B17 的精确零子情形可代入，模高次幂近似为零需要额外步骤。

<a id="y27"></a>

**Y27**　[Heuberger 与 Prodinger，§1](https://www.math.tugraz.at/fosp/pdfs/tugraz_0022.pdf#page=2)回顾非相邻带符号表示，讨论其重量。固定位置、只取 0 和 1、覆盖包含重复因子的整个模数是额外条件。

<a id="y28"></a>

**Y28**　[Ceccherini-Silberstein 与 Woess，摘要及引言](https://www.its.caltech.edu/~matilde/GrowthErgodicityLanguages.pdf)研究特定上下文无关语言禁用子字后的增长。[Monniaux 问题，定理 1](https://elefauch.github.io/papers_pdf/monniaux_jour.pdf#page=3)和 [Porous Invariants，摘要](https://arxiv.org/abs/2106.00662)针对不同不变量类。它们是语言和模型的背景来源，无法单独证明最早性。

<a id="y29"></a>

**Y29**　[Kanazawa，良嵌套多重上下文无关语言的泵引理，摘要](https://makotokanazawa.ws.hosei.ac.jp/publications/well-nested.pdf)区分语言中存在可泵字与充分长的每个字都可泵。B15 另要求数值缩小、有限候选和赋值约束。[Loftus、Shallit 与 Wang，模式避让问题](https://cs.uwaterloo.ca/~shallit/Papers/avoidd.pdf)是 B20 的远邻，图样避让没有直接指定两棵反向树的分支。

<a id="y30"></a>

**Y30**　[Ioffe，驯服集值映射的 Sard 定理，摘要](https://arxiv.org/abs/math/0607697)讨论实空间的临界值。M30 的底域、精度参数和需要的余类数界都不同。此条只说明所查同名定理不能直接使用，对一般非阿基米德定量版本保留判断。
