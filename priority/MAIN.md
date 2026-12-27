# 总稿的逐节核查与定理定位

[优先权声明](../PRIORITY.md) · [方法和状态说明](METHOD.md) · [文献对照](SOURCES.md) · [专题](NOTES.md) · [总稿](MAIN.md) · [续研](NEXT.md)

以[总稿索引](../research205/INDEX.md)为底本，覆盖 94 节及其中列出的 190 条定理和推论。点击节名进入主源码，点击编号直达相应结果的源码行。另有[逐条表](theorems.tsv)列出名称、页码和判断。多项共享同一证据时合并评定，未将每个引理、重编号推论或方法应用另算作独立发现。

本表保留 v0.2.0 的首轮判断。原标“待查”的 37 项已有[逐项复查](followup/M.md)，每行末尾链接指向本轮判断。声明以[最新限定原文](../PRIORITY.md)为准。 总稿 3.1 本身无分块前提，首轮说明把应用条件带到了系数分类，详见[更正](followup/M.md#m03)。

## 导言

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 1 | [记号与基本障碍](../research205/src/intro.tex) | 前例 | [D1](SOURCES.md#ref-d1) | 初值与题附区间按原题记录。奇偶和固定窗口的讨论只用于定位障碍。 |

## 一　稀疏指数、二项展开与真实进位

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 2 | [用一个有限证书排除任意大的稀疏指数](../research205/src/signed.tex)<br>[2.1](../research205/src/signed.tex#L18) · [2.3](../research205/src/signed.tex#L152) | 合并 | [D4](SOURCES.md#ref-d4) | 两棵浅树及无限族必要条件早于同仓更深数据。定理 2.1 的 8、7 不能引用成 P3 的 11、10。 |
| 3 | [不发生重叠时，一次、平方、五次方的分类](../research205/src/five.tex)<br>[3.1](../research205/src/five.tex#L9) · [3.2](../research205/src/five.tex#L73) · [3.3](../research205/src/five.tex#L101) | 待查 | [S4](SOURCES.md#ref-s4) | 无重叠假设下八系数检验、实幂子族与任意块限制均需该展开条件。不能推定有进位时同样成立。 [复查 M03 · P11](followup/M.md#m03) |
| 4 | [每一行二项式系数的奇数部分](../research205/src/binomial.tex)<br>[4.1](../research205/src/binomial.tex#L21) | 待查 | [S4](SOURCES.md#ref-s4) | 先例固定模数跨多行合计。这里固定一行，模数随行号增长，还按一半低位和赋值分组取加权平均。 [复查 M04 · 保留](followup/M.md#m04) |
| 5 | [真实二项展开中，进位必须传递多少信息](../research205/src/bincarry.tex)<br>[5.1](../research205/src/bincarry.tex#L21) · [5.4](../research205/src/bincarry.tex#L161) | 应用 | [S4](SOURCES.md#ref-s4) | 从单系数到后半和再到实际进位，条件偏差并不等于无条件独立。 |
| 6 | [同一行内选出许多不同的奇数乘数](../research205/src/binblock.tex)<br>[6.1](../research205/src/binblock.tex#L19) | 待查 | [S4](SOURCES.md#ref-s4) | 同一行的多个窗口共用一个奇数且乘数互异，比逐点边缘分布多一层耦合。缺联合版本的先例核对。 [复查 M06 · 保留](followup/M.md#m06) |
| 7 | [少量互不重叠的窗口几乎确定一个共同的奇数](../research205/src/bininfo.tex)<br>[7.3](../research205/src/bininfo.tex#L78) | 应用 | [S4](SOURCES.md#ref-s4)、[T1](SOURCES.md#ref-t1) | 以多窗口限制共同未知数，再转化为信息量和秩。未排除实际进位能承担这种信息。 |
| 8 | [固定个数的窗口能把候选压到多小](../research205/src/binmultiscale.tex)<br>[8.1](../research205/src/binmultiscale.tex#L14) · [8.3](../research205/src/binmultiscale.tex#L167) | 合并 | [S4](SOURCES.md#ref-s4)、[T1](SOURCES.md#ref-t1) | 固定窗口数下候选数与信息推论合并评估。窗口数可依赖目标精度。 |

## 二　独立增量、差分与张量比较

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 9 | [反例不能容纳很多独立的指数增量](../research205/src/cubes.tex)<br>[9.1](../research205/src/cubes.tex#L11) · [9.4](../research205/src/cubes.tex#L189) · [9.5](../research205/src/cubes.tex#L301) | 合并 | [C6](SOURCES.md#ref-c6)、[S3](SOURCES.md#ref-s3) | 加法立方体的维数、固定位号和及文法推论在专题 38–39 有重叠。指数集合的包含方向很关键。 |
| 10 | [同向排列时的指数衰减与三阶交叉项](../research205/src/monotone.tex)<br>[10.2](../research205/src/monotone.tex#L55) · [10.3](../research205/src/monotone.tex#L133) | 待查 | [C5](SOURCES.md#ref-c5) | 同向排列使相位可控，三元组另去排序条件。尚需与数字和的高阶相关界逐式比较。 [复查 M10 · 保留](followup/M.md#m10) |
| 11 | [二值差分上的多线性相位逆定理](../research205/src/bias.tex)<br>[11.1](../research205/src/bias.tex#L25) | 待查 | [C5](SOURCES.md#ref-c5)、[C10](SOURCES.md#ref-c10) | 二值差分的大偏差反推共同分母和总误差，超出固定数字和 Weyl 和的直接陈述。逆定理先例未查尽。 [复查 M11 · 部分](followup/M.md#m11) |
| 12 | [非单位首项的计数与任意阶的显式界](../research205/src/footprint.tex)<br>[12.2](../research205/src/footprint.tex#L66) · [12.3](../research205/src/footprint.tex#L127) | 应用 | [C5](SOURCES.md#ref-c5) | 非单位首项的赋值损失与位号和的显式增长率使用 11 的框架。常数不单独声明。 |
| 13 | [把两误差定理用于检验证明方法](../research205/src/atg.tex)<br>[13.3](../research205/src/atg.tex#L77) · [13.4](../research205/src/growing.tex#L6) | 应用 | [T1](SOURCES.md#ref-t1) | 两误差比较来源明确。固定与增长次数的整数插值属于此处的具体使用。 |
| 14 | [直接在数位上证明不等式所需的代价](../research205/src/inverse.tex)<br>[14.1](../research205/src/inverse.tex#L32) | 应用 | [T1](SOURCES.md#ref-t1) | 逆元张量的坐标布局与共享指标下界需在既有代价定义下解释。未证明一般方法新颖。 |

## 三　三进整除、长块与高度

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 15 | [利用完整的三进整除条件](../research205/src/cuts.tex)<br>[15.1](../research205/src/cuts.tex#L25) · [15.2](../research205/src/cuts.tex#L72) | 应用 | [S3](SOURCES.md#ref-s3)、[S5](SOURCES.md#ref-s5) | 最长重复块和切口非消去依靠多处子空间定理。重复长度 $o(n)$ 与低复杂度禁阻不能混同。 |
| 16 | [把一个乘积按列读出](../research205/src/columns.tex)<br>[16.1](../research205/src/columns.tex#L15) · [16.2](../research205/src/columns.tex#L148) | 待查 | [S5](SOURCES.md#ref-s5) | 列互素和分块不可约性涉及位置对齐、块长比例。还需排查数字多项式的更一般因式分解定理。 [复查 M16 · 保留](followup/M.md#m16) |
| 17 | [从截断高度不等式到连续块的素因子](../research205/src/radical.tex)<br>[17.1](../research205/src/radical.tex#L11) · [17.3](../research205/src/radical.tex#L78) | 条件 | [T3](SOURCES.md#ref-t3) | 真子块及多项式值的根基界明用截断高度假设。未认领该假设或无条件结论。 |
| 18 | [由判别式的根基读出伽罗瓦群](../research205/src/galois.tex)<br>[18.2](../research205/src/galois.tex#L110) · [18.3](../research205/src/galois.tex#L156) | 条件 | [T3](SOURCES.md#ref-t3) | 从判别式根基推联合分裂域，固定平移与系数变换均须保留高度输入。 |
| 19 | [同样的高度结论在合法串中有多常见](../research205/src/typical.tex)<br>[19.1](../research205/src/typical.tex#L5) | 待查 | [T3](SOURCES.md#ref-t3) | 研究在合法串中满足相似高度结论的比例。典型输入与指定指数的真乘积有不同量词。 [复查 M19 · 保留](followup/M.md#m19) |
| 20 | [在什么块长上根基下界足以起作用](../research205/src/resolution.tex)<br>[20.1](../research205/src/resolution.tex#L28) | 应用 | [T3](SOURCES.md#ref-t3) | 两种近等长分块比较的是给定根基下界的作用尺度，未得到三位尺度的结论。 |
| 21 | [保持原整数时，进位自由度的影响](../research205/src/carry.tex)<br>[21.1](../research205/src/carry.tex#L19) | 待查 | [T3](SOURCES.md#ref-t3) | 两种放宽允许小根基。反例针对放宽后的模型，未评定其他表示系统的优先次序。 [复查 M21 · 保留](followup/M.md#m21) |

## 四　首尾窗口、同余与覆盖

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 22 | [真实轨道的计数定理](../research205/src/fourier.tex)<br>[22.1](../research205/src/fourier.tex#L24) | 应用 | [C3](SOURCES.md#ref-c3)、[C7](SOURCES.md#ref-c7) | 真轨道首尾同时通过只查局部窗口。不得与 P8 的计数范围和依赖混用。 |
| 23 | [加入奇模数和局部赋值以后](../research205/src/local.tex)<br>[23.2](../research205/src/local.tex#L55) · [23.3](../research205/src/local.tex#L90) | 应用 | [C5](SOURCES.md#ref-c5) | 在同位数、同两端之外匹配奇模数或局部赋值，仍保留模数预算。 |
| 24 | [用完整模数的少数几个频率检验](../research205/src/bohr.tex)<br>[24.1](../research205/src/bohr.tex#L22) | 待查 | [C5](SOURCES.md#ref-c5) | 用完整模数中少量算术受限的频率，与所有频率同时受控距离较大。缺少同模型下界的完整比较。 [复查 M24 · 保留](followup/M.md#m24) |
| 25 | [任意三进位号、部分任意因子与多尺度选择](../research205/src/scaletree.tex)<br>[25.1](../research205/src/scaletree.tex#L7) | 待查 | [C5](SOURCES.md#ref-c5) | 任意三进位号、部分因子与多尺度选择仍有限制。满计数维数不等于每一个指数都能替代。 [复查 M25 · 保留](followup/M.md#m25) |
| 26 | [合法串上的多项式相位反演](../research205/src/weyl.tex)<br>[26.1](../research205/src/weyl.tex#L7) · [26.2](../research205/src/weyl.tex#L140) | 待查 | [C5](SOURCES.md#ref-c5)、[C10](SOURCES.md#ref-c10) | 合法串支持上的多项式相位反演与任意整数模数衰减，要对照一般自动序列指数和的定量版本。 [复查 M26 · 保留](followup/M.md#m26) |
| 27 | [高精度的非线性模检验](../research205/src/polytest.tex)<br>[27.1](../research205/src/polytest.tex#L9) · [27.2](../research205/src/polytest.tex#L100) · [27.3](../research205/src/polytest.tex#L126) · [27.4](../research205/src/polytest.tex#L186) | 应用 | [C5](SOURCES.md#ref-c5) | 从非线性系数到无小分母组合、增长模数及混合邻域分别加条件。归入 26 的应用链。 |
| 28 | [余数趋于均匀所需的精确长度](../research205/src/mixing.tex)<br>[28.1](../research205/src/mixing.tex#L24) · [28.4](../research205/src/critical.tex#L6) · [28.6](../research205/src/critical.tex#L114) | 待查 | [C5](SOURCES.md#ref-c5) | 两种距离的临界长度、固定素因子和临界分布需要区分。已有等分布结论未必给出临界窗。 [复查 M28 · 保留](followup/M.md#m28) |
| 29 | [只求覆盖时的最优重复分段法](../research205/src/optimal.tex)<br>[29.1](../research205/src/optimal.tex#L26) · [29.2](../research205/src/optimal.tex#L49) | 待查 | [C5](SOURCES.md#ref-c5)、[R1](SOURCES.md#ref-r1) | 最优性限于重复分段覆盖判据。推论的 3.15 加强短稿 2.8，未认领一般覆盖最优性。 [复查 M29 · 保留](followup/M.md#m29) |

## 五　平方结构与乘法窗口

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 30 | [三进赋值与分块多项式表示的秩](../research205/src/sard.tex)<br>[30.1](../research205/src/sard.tex#L24) · [30.3](../research205/src/sard.tex#L135) · [30.4](../research205/src/sard.tex#L175) · [30.5](../research205/src/sard.tex#L216) | 待查 | [T2](SOURCES.md#ref-t2) | 微分、交叉取值和各向异性分块涉及不同秩模型。须先换算秩定义再判断是否已知。 [复查 M30 · 部分](followup/M.md#m30) |
| 31 | [平方条件与随位数增长的分块](../research205/src/square.tex)<br>[31.1](../research205/src/square.tex#L10) · [31.3](../research205/src/square.tex#L186) | 待查 | [C5](SOURCES.md#ref-c5)、[T1](SOURCES.md#ref-t1) | 构造平方型替代数并允许所有块非零。没有保留完整三进整除，也未比对完受限数位平方文献。 [复查 M31 · 保留](followup/M.md#m31) |
| 32 | [用平移和熵扩大平方替代数的同余范围](../research205/src/entropy.tex)<br>[32.1](../research205/src/entropy.tex#L8) | 合并 | [C5](SOURCES.md#ref-c5) | 同余放大加强 31，指定剩余类只在给定模数范围内，未另计平方构造。 |
| 33 | [乘法中任意多窗口的容量](../research205/src/multiplier.tex)<br>[33.1](../research205/src/multiplier.tex#L22) · [33.3](../research205/src/multiplier.tex#L181) · [33.4](../research205/src/multiplier.tex#L254) | 待查 | [S5](SOURCES.md#ref-s5)、[T1](SOURCES.md#ref-t1) | 多窗口的逐模式计数、最大原子和展平秩分属不同结论。与经典乘法分布结果的重合程度未定。 [复查 M33 · 部分](followup/M.md#m33) |
| 34 | [几乎所有合法串都有最大的低位乘法容量](../research205/src/metric.tex)<br>[34.1](../research205/src/metric.tex#L9) · [34.3](../research205/src/metric.tex#L220) · [34.4](../research205/src/metric.tex#L262) | 应用 | [T1](SOURCES.md#ref-t1)、[T3](SOURCES.md#ref-t3) | 用合法串的典型性把低位容量和插值、高度相交。第 34.4 项应另看所需高度条件。 |
| 35 | [短整数解的比较与截断幂级数](../research205/src/jetlemma.tex)<br>[35.1](../research205/src/jetlemma.tex#L32) | 应用 | [S5](SOURCES.md#ref-s5) | 短解比较应用于截断幂级数，得到典型输入的最短解。未与全部格点转移原理比完常数。 |
| 36 | [用高度控制同时出现的整数切向量](../research205/src/jetheight.tex) | 应用 | [S5](SOURCES.md#ref-s5) | 用高度控制多根整数切向量，是后续典型性推导的中间段，本节无索引定理。 |
| 37 | [完整乘积的典型性与一个证明方法的障碍](../research205/src/jetuse.tex)<br>[37.1](../research205/src/jetuse.tex#L27) · [37.2](../research205/src/jetuse.tex#L65) · [37.3](../research205/src/jetuse.tex#L106) | 应用 | [T1](SOURCES.md#ref-t1)、[T3](SOURCES.md#ref-t3) | 由切向量推完整窗口，再与插值和代价相交。保留典型输入量词和各项高度前提。 |
| 38 | [连乘法的窗口分布也能由合法平方数达到](../research205/src/multfake.tex)<br>[38.1](../research205/src/multfake.tex#L8) | 合并 | [T1](SOURCES.md#ref-t1) | 合法平方达到连乘窗口结论，作为 31–37 到 66–71 的过渡，不视作独立优先项目。 |
| 39 | [三点上的乘法张量可以双向分解](../research205/src/triangle.tex)<br>[39.1](../research205/src/triangle.tex#L19) · [39.2](../research205/src/triangle.tex#L52) | 应用 | [T1](SOURCES.md#ref-t1) | 三点布局的几何量与整数双向分解沿用共享指标框架，单独的分解是否已有同构描述未定。 |
| 40 | [任意固定平面布局上的乘法代价](../research205/src/flat.tex)<br>[40.2](../research205/src/flat.tex#L54) · [40.5](../research205/src/group.tex#L86) · [40.6](../research205/src/flat.tex#L292) · [40.7](../research205/src/flat.tex#L348) | 应用 | [T1](SOURCES.md#ref-t1) | 固定平面投影、子群支撑和积分公式以前人几何谱为基础。乘法应用只比较主项。 |

## 六　低位判定与有限状态归纳

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 41 | [用正定型和三进赋值排除合法串的代价](../research205/src/norm.tex)<br>[41.1](../research205/src/norm.tex#L25) · [41.2](../research205/src/norm.tex#L124) · [41.3](../research205/src/norm.tex#L157) · [41.5](../research205/src/norm.tex#L207) | 待查 | [T1](SOURCES.md#ref-t1) | 正定型、四元范数及可选公式的秩障碍有模型限制。等价证书把原题改写，并未证明分离。 [复查 M41 · 保留](followup/M.md#m41) |
| 42 | [从最低位逐步检查时的障碍](../research205/src/online.tex)<br>[42.1](../research205/src/online.tex#L27) · [42.2](../research205/src/online.tex#L66) · [42.3](../research205/src/online.tex#L166) · [42.4](../research205/src/online.tex#L202) | 应用 | [L1](SOURCES.md#ref-l1)、[L2](SOURCES.md#ref-l2) | 精确低位状态数、数位频率与停筛前缀对应不同识别能力。不能推给任意计算模型。 |
| 43 | [合法低位判定张量的所有平衡切分](../research205/src/entangle.tex)<br>[43.1](../research205/src/entangle.tex#L24) · [43.2](../research205/src/fourth.tex#L3) · [43.3](../research205/src/entangle.tex#L79) · [43.4](../research205/src/entangle.tex#L107) · [43.5](../research205/src/entangle.tex#L121) | 待查 | [T2](SOURCES.md#ref-t2)、[L3](SOURCES.md#ref-l3) | 已有有序乘法程序下界。这里判定低段的合法性，各矩形可分别选平衡切分。未查清容错和非负版本的同类下界。 [复查 M43 · 保留](followup/M.md#m43) |
| 44 | [完整读入整数的正则归纳法恰好何时可行](../research205/src/invariant.tex)<br>[44.1](../research205/src/invariant.tex#L15) · [44.2](../research205/src/invariant.tex#L49) | 待查 | [L1](SOURCES.md#ref-l1)、[L2](SOURCES.md#ref-l2) | 全串正则归纳充要条件与依指数改变末段的判据不同。需核对闭合方向及初末条件。 [复查 M44 · 同源](followup/M.md#m44) |
| 45 | [精确位数、两端数位和大奇模数下的归纳障碍](../research205/src/fixedlength.tex)<br>[45.1](../research205/src/fixedlength.tex#L15) | 应用 | [L1](SOURCES.md#ref-l1) | 位数、首尾和大奇模数可同时使用，但仍要满足定长归纳规则。与一般抽象解释分开。 |
| 46 | [归纳判据所需的规模](../research205/src/quantitative.tex)<br>[46.2](../research205/src/quantitative.tex#L54) · [46.3](../research205/src/quantitative.tex#L69) · [46.4](../research205/src/quantitative.tex#L116) · [46.6](../research205/src/quantitative.tex#L212) | 待查 | [L1](SOURCES.md#ref-l1)、[T1](SOURCES.md#ref-t1) | 从张成、一步归纳到可逆矩阵的规模阈值，模型各异。未查清相同寄存能力的下界。 [复查 M46 · 保留](followup/M.md#m46) |
| 47 | [允许保存全部固定长度子串的精确计数](../research205/src/types.tex)<br>[47.1](../research205/src/types.tex#L15) | 应用 | [L1](SOURCES.md#ref-l1) | 允许精确短字出现总数，保留固定长度和封闭条件。归入 48 的联合模型。 |
| 48 | [把有限状态和精确计数放在同一个判据里](../research205/src/jointstate.tex)<br>[48.1](../research205/src/jointstate.tex#L7) · [48.3](../research205/src/jointstate.tex#L196) | 合并 | [L1](SOURCES.md#ref-l1) | 自动机状态与精确频数合用的限制在续研 13 进一步量化。同时计数不代表允许依据计数转移。 |

## 七　张量插值与三进分离

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 49 | [把局部条件、分块条件和两误差比较放在一起](../research205/src/synthesis.tex)<br>[49.1](../research205/src/synthesis.tex#L5) · [49.2](../research205/src/synthesis.tex#L146) | 应用 | [T1](SOURCES.md#ref-t1) | 附加局部、分块条件后转移到比较模型，依赖已有两误差定理。 |
| 50 | [把次数上限提高到次线性](../research205/src/short.tex)<br>[50.1](../research205/src/short.tex#L6) · [50.4](../research205/src/real.tex#L170) · [50.8](../research205/src/short.tex#L169) · [50.10](../research205/src/short.tex#L271) · [50.11](../research205/src/short.tex#L287) | 待查 | [T1](SOURCES.md#ref-t1)、[R1](SOURCES.md#ref-r1) | 次线性次数、实系数大小、短关系和模数预算之间的匹配只在规定测试类内。未排除插值一般界。 [复查 M50 · 保留](followup/M.md#m50) |
| 51 | [仅有整除误差时的精确次数](../research205/src/order.tex)<br>[51.1](../research205/src/order.tex#L23) · [51.3](../research205/src/order.tex#L88) · [51.5](../research205/src/order.tex#L199) · [51.6](../research205/src/order.tex#L323) | 待查 | [R1](SOURCES.md#ref-r1) | 精确次数、首次分歧、路径修正及波动分别依赖本题树结构。需核对一般 P-ordering 是否直接给出各式。 [复查 M51 · 部分](followup/M.md#m51) |
| 52 | [把两误差比较用于三进整除](../research205/src/radix.tex)<br>[52.1](../research205/src/radix.tex#L11) · [52.2](../research205/src/radix.tex#L48) · [52.3](../research205/src/radix.tex#L147) · [52.4](../research205/src/radix.tex#L196) · [52.6](../research205/src/radix.tex#L271) | 应用 | [T1](SOURCES.md#ref-t1)、[R1](SOURCES.md#ref-r1) | 两误差转为多项式分离，分母自由度和多变量局部条件各有限定。次数障碍与 29、51 连读。 |
| 53 | [单项式个数与次数的迭代对数](../research205/src/few.tex)<br>[53.1](../research205/src/few.tex#L18) · [53.3](../research205/src/few.tex#L123) · [53.4](../research205/src/few.tex#L177) · [53.5](../research205/src/few.tex#L225) | 待查 | [R1](SOURCES.md#ref-r1)、[R2](SOURCES.md#ref-r2) | 项数随赋值层与幂塔高度的交换和稀疏读出限制，不能据总次数界判断新颖性。 [复查 M53 · 保留](followup/M.md#m53) |
| 54 | [不同中心的任意次幂，三进斜率与根数](../research205/src/wronskian.tex)<br>[54.1](../research205/src/wronskian.tex#L37) · [54.2](../research205/src/wronskian.tex#L52) · [54.3](../research205/src/wronskian.tex#L192) | 应用 | [R1](SOURCES.md#ref-r1)、[R2](SOURCES.md#ref-r2) | 以 Wronskian 比较三进斜率和圆盘根数。实数行列式先例与非阿基米德推广的差额尚未定。 |
| 55 | [模判别在每个旁支上强制多少根](../research205/src/branches.tex)<br>[55.1](../research205/src/branches.tex#L13) · [55.2](../research205/src/branches.tex#L79) · [55.3](../research205/src/branches.tex#L191) | 待查 | [R2](SOURCES.md#ref-r2) | 分支根数下界也处理变中心、变幂次和依赖真实幂的因子。与只计根模长的文献目标不同。 [复查 M55 · 部分](followup/M.md#m55) |
| 56 | [每层取平均，精确计算不同根重数的代价](../research205/src/shells.tex)<br>[56.1](../research205/src/shell-body.tex#L9) · [56.2](../research205/src/shell-body.tex#L40) | 待查 | [R2](SOURCES.md#ref-r2) | 多项式协作及单式不同根数的最优性以层覆盖和重数种类为参数。未扩展到指定轨道样本的取等性。 [复查 M56 · 部分](followup/M.md#m56) |
| 57 | [各因子也允许稀疏而高次](../research205/src/sparsefactor.tex)<br>[57.2](../research205/src/sparsefactor.tex#L94) | 应用 | [R1](SOURCES.md#ref-r1)、[R2](SOURCES.md#ref-r2) | 将稀疏高次因子带入三进分离，作为 54–56 的组合推论核查。 |
| 58 | [用少量加减法得到整段连续的赋值](../research205/src/folding.tex)<br>[58.1](../research205/src/folding.tex#L7) | 前例 | [R2](SOURCES.md#ref-r2)、[R3](SOURCES.md#ref-r3) | 已有指数多个根和热带折叠先例。四次加减、15 种模长的复算见文献对照，版本差异不列作首创。 |
| 59 | [任意复用中间结果时，能出现多少种整数赋值](../research205/src/adders.tex)<br>[59.1](../research205/src/adders.tex#L14) | 待查 | [R2](SOURCES.md#ref-r2)、[R3](SOURCES.md#ref-r3) | 允许任意复用后的上界要处理整段抵消，不等同于无抵消时逐次加倍的折点界。 [复查 M59 · 保留](followup/M.md#m59) |

## 八　实误差、精度和模比较

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 60 | [对角目标的两误差构造等价于随机标量判别](../research205/src/scalar.tex)<br>[60.1](../research205/src/scalar.tex#L48) · [60.3](../research205/src/scalar-end.tex#L106) · [60.4](../research205/src/scalar-end.tex#L148) | 应用 | [T1](SOURCES.md#ref-t1) | 将对角分离化为随机标量测试，再讨论误差阈值和对偶。需比对随机判别的一般等价结果。 |
| 61 | [高精度下从近似判别回到精确判别](../research205/src/precision.tex)<br>[61.1](../research205/src/precision.tex#L8) · [61.2](../research205/src/precision.tex#L38) · [61.6](../research205/src/precision.tex#L294) | 应用 | [T1](SOURCES.md#ref-t1)、[R1](SOURCES.md#ref-r1) | 高精度分界、对角特例和插值恢复均在误差预算下成立，未声称任意近似都能精确恢复。 |
| 62 | [以多尺度差分消去精度损失](../research205/src/filter.tex)<br>[62.1](../research205/src/filter.tex#L6) · [62.7](../research205/src/filter.tex#L558) | 待查 | [R1](SOURCES.md#ref-r1)、[T1](SOURCES.md#ref-t1) | 多尺度差分控制线性精度关系与超线性上下界。需同等分母和支撑条件才能比较。 [复查 M62 · 保留](followup/M.md#m62) |
| 63 | [共享指标乘积的稀疏错误与方向投影](../research205/src/partial.tex)<br>[63.1](../research205/src/partial.tex#L40) · [63.3](../research205/src/partial.tex#L181) · [63.4](../research205/src/partial.tex#L227) · [63.5](../research205/src/partial.tex#L255) | 应用 | [T1](SOURCES.md#ref-t1) | 由方向投影约束稀疏模支撑，覆盖多种共享指标。与先行算术比较的计价单位相同。 |
| 64 | [小倍增支撑的两误差下界](../research205/src/multmod.tex)<br>[64.1](../research205/src/multmod.tex#L9) · [64.2](../research205/src/multmod.tex#L91) · [64.3](../research205/src/multmod.tex#L116) | 应用 | [T1](SOURCES.md#ref-t1) | 小倍增、任意模数和给定布局的乘法代价沿 63 递进。保留阈值及倍增条件。 |
| 65 | [模整除误差下的有限损失界](../research205/src/modenergy.tex)<br>[65.1](../research205/src/modenergy.tex#L28) · [65.2](../research205/src/modenergy.tex#L122) · [65.3](../research205/src/modenergy.tex#L171) | 待查 | [T1](SOURCES.md#ref-t1) | 支撑、赋值、能量和任意分段的有限损失与渐近主项不同。待比对先行定量余项。 [复查 M65 · 保留](followup/M.md#m65) |

## 九　有理函数矩阵与合法平方

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 66 | [同时读取一个乘数的多个正幂和逆幂](../research205/src/power.tex)<br>[66.1](../research205/src/power.tex#L35) · [66.4](../research205/src/power.tex#L232) | 应用 | [T1](SOURCES.md#ref-t1) | 正逆幂的联合读数及定价在固定输出族内。共同容量框架已有出处。 |
| 67 | [合法的五次方和同时满足全部固定幂次的乘法检验](../research205/src/powerfake.tex)<br>[67.1](../research205/src/powerfake.tex#L13) | 合并 | [T1](SOURCES.md#ref-t1) | 合法平方或五次方同时满足各固定幂检验，后续 68–71 扩展读出函数。不能交换固定族与增长族。 |
| 68 | [任意固定有理函数矩阵的联合读数](../research205/src/rational.tex)<br>[68.1](../research205/src/rational.tex#L61) | 待查 | [T1](SOURCES.md#ref-t1) | 有理函数矩阵联合读数主项需与既有多处比较定理核对分母和极点限制。 [复查 M68 · 保留](followup/M.md#m68) |
| 69 | [实处、二进处、三进处和多项式的三个点](../research205/src/rationalST.tex)<br>[69.2](../research205/src/rationalST.tex#L65) | 应用 | [T1](SOURCES.md#ref-t1)、[S5](SOURCES.md#ref-s5) | 将实、二进、三进信息转成核条件，属 68 和 70 之间的必要性步骤。 |
| 70 | [合法整数同时通过有理函数矩阵的检验](../research205/src/rationalsim.tex)<br>[70.2](../research205/src/rationalsim.tex#L93) | 合并 | [T1](SOURCES.md#ref-t1) | 合法数通过固定矩阵读出，71 再把比较安排到每个充分大偶指数，非两次独立发现。 |
| 71 | [对每一个充分大的偶数指数同时作比较](../research205/src/allpowers.tex)<br>[71.1](../research205/src/allpowers.tex#L6) | 待查 | [T1](SOURCES.md#ref-t1)、[C5](SOURCES.md#ref-c5) | 逐指数构造同位数合法平方并匹配主项，受同余规模和分母约束。没有匹配完整 $3^m$ 整除性。 [复查 M71 · 保留](followup/M.md#m71) |

## 十　分母、几何秩与分拆秩

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 72 | [在方箱中反复展开数位，减小分母的代价](../research205/src/recycle.tex)<br>[72.1](../research205/src/recycle.tex#L9) · [72.2](../research205/src/recycle.tex#L307) | 应用 | [T1](SOURCES.md#ref-t1) | 方箱反复展开改善分母，以既有高精度比较模型为前提。精细参数还须同源比对。 |
| 73 | [分母位数与导线代价的精确渐近关系](../research205/src/price.tex)<br>[73.1](../research205/src/price.tex#L16) | 待查 | [T1](SOURCES.md#ref-t1) | 分母位数和代价的对角曲线尚需与多处算术比较的允许误差逐项换算。 [复查 M73 · 部分](followup/M.md#m73) |
| 74 | [用嵌套的切分处理任意大的模数](../research205/src/laminar.tex)<br>[74.1](../research205/src/laminar.tex#L7) | 合并 | [T1](SOURCES.md#ref-t1) | 嵌套切分把模数范围扩大，沿 73 的同一代价曲线记录。 |
| 75 | [多线性收缩的几何秩与整除误差](../research205/src/boxrank.tex)<br>[75.1](../research205/src/boxrank.tex#L32) | 待查 | [T2](SOURCES.md#ref-t2) | 多线性收缩后取整涉及几何秩与域选择，需要排查有限误差版本。不能只引用无误差的秩比较。 [复查 M75 · 部分](followup/M.md#m75) |
| 76 | [用所有展平的四次矩控制带符号的分拆](../research205/src/robust.tex)<br>[76.1](../research205/src/robust.tex#L19) · [76.2](../research205/src/robust.tex#L91) · [76.3](../research205/src/robust.tex#L123) | 待查 | [T2](SOURCES.md#ref-t2) | 任意切分、带符号项和所有展平四次矩共同控制，另有模误差与三点推论。尚无充分同模型核对。 [复查 M76 · 部分](followup/M.md#m76) |
| 77 | [模数、分母与实精度的统一界](../research205/src/fullprice.tex)<br>[77.1](../research205/src/fullprice.tex#L8) · [77.3](../research205/src/wireprice.tex#L23) | 待查 | [T1](SOURCES.md#ref-t1)、[T2](SOURCES.md#ref-t2) | 基本下界同时约束模数、分母和实精度。代价推论另用几何框架。两项依赖应分别记录。 [复查 M77 · 部分](followup/M.md#m77) |
| 78 | [在禁串问题上怎样使用这个下界](../research205/src/rankuse.tex)<br>[78.1](../research205/src/rankuse.tex#L21) | 应用 | [T1](SOURCES.md#ref-t1)、[T2](SOURCES.md#ref-t2) | 将 77 用于禁串读出，产生特定证明方法的限制，未排除其他证明。 |

## 十一　数位张量及树形切分

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 79 | [下标的张量与所有直线布局的最优代价](../research205/src/digitprice.tex)<br>[79.2](../research205/src/digitprice.tex#L40) | 应用 | [T1](SOURCES.md#ref-t1) | 直线布局利用相邻割下界。应与已知共享指标最小割比较，未单独主张。 |
| 80 | [将位置表的两两和分成任意行列](../research205/src/digitmatrix.tex)<br>[80.1](../research205/src/digitmatrix.tex#L37) | 待查 | [T1](SOURCES.md#ref-t1) | 同一批平移适应任意行列切分，要另查位置和表的组合设计先例。 [复查 M80 · 保留](followup/M.md#m80) |
| 81 | [合法平方也能达到数位张量的最大代价](../research205/src/digitsquare.tex)<br>[81.1](../research205/src/digitsquare.tex#L3) | 合并 | [T1](SOURCES.md#ref-t1) | 合法平方同时满足数位和乘法条件，接续 71、80，仍在固定代价检验范围内。 |
| 82 | [从合法前缀抽取对角张量，再作两误差比较](../research205/src/matching.tex)<br>[82.1](../research205/src/matching.tex#L7) · [82.2](../research205/src/matching.tex#L78) | 应用 | [T1](SOURCES.md#ref-t1) | 随机抽取对角限制再应用算术比较，先前已有对角蒸馏，合法前缀抽取细节尚待比对。 |
| 83 | [同一棵树上可变切口的两误差下界](../research205/src/treesim.tex)<br>[83.1](../research205/src/treesim.tex#L19) · [83.3](../research205/src/treesim.tex#L119) · [83.4](../research205/src/treesim.tex#L172) | 待查 | [T1](SOURCES.md#ref-t1)、[T2](SOURCES.md#ref-t2) | 模近似、移动树切口和带符号项要保持树固定。尚未判定更一般树网络下界是否蕴含。 [复查 M83 · 部分](followup/M.md#m83) |
| 84 | [用两数之差或非负三角多项式寻找合法倍数](../research205/src/colour.tex)<br>[84.1](../research205/src/colour.tex#L13) · [84.2](../research205/src/colour.tex#L56) · [84.3](../research205/src/colour.tex#L80) | 应用 | [C5](SOURCES.md#ref-c5) | 对差集、抽屉法和非负三角多项式分别给出能力边界。仅约束指定寻找倍数的方式。 |

## 十二　正则语言与反例集合的计数

| 编号 | 节名与结果编号 | 处理 | 文献 | 比较依据与边界 |
|---|---|---|---|---|
| 85 | [正则语言与弯曲的二进解析函数](../research205/src/regular.tex)<br>[85.1](../research205/src/regular.tex#L18) | 应用 | [C2](SOURCES.md#ref-c2)、[L2](SOURCES.md#ref-l2) | 正则语言与二进曲线组合给出公差上的节省。已有缺数字轨道估计，尚需逐类比较曲率假设。 |
| 86 | [七个相邻公差位置的联合判别](../research205/src/seven.tex)<br>[86.1](../research205/src/seven.tex#L9) · [86.2](../research205/src/seven.tex#L110) | **[P6](../PRIORITY.md)** | [C1](SOURCES.md#ref-c1)、[C6](SOURCES.md#ref-c6)、[C9](SOURCES.md#ref-c9) | 只认领 86.1 证明所用七乘数图及谱区间。八项排除、七项起点上界与 86.2 的替代数均不单独声明。 |
| 87 | [任意公差的指数等差数列](../research205/src/progression.tex)<br>[87.1](../research205/src/progression.tex#L7) | 合并 | [C2](SOURCES.md#ref-c2) | 两个移动窗口处理任意公差计数，归入到 92 的同一估计链。 |
| 88 | [用二次项把低位窗口推进到五分之七](../research205/src/quadratic.tex)<br>[88.1](../research205/src/quadratic.tex#L9) · [88.4](../research205/src/q-joint.tex#L3) | 合并 | [C2](SOURCES.md#ref-c2)、[C3](SOURCES.md#ref-c3) | 单个低段与更长首尾是两种窗口预算。第 88.1 项同专题 53，88.4 另有首端条件。 |
| 89 | [用高斯和变换同时控制碰撞的两端](../research205/src/dualphase.tex)<br>[89.1](../research205/src/dualphase.tex#L7) | 合并 | [C5](SOURCES.md#ref-c5) | 用高斯和同时处理碰撞两端。越过 0.83 的阶段界不单列优先权。 |
| 90 | [利用进位排除大部分非对角碰撞](../research205/src/alias.tex)<br>[90.1](../research205/src/alias.tex#L9) · [90.3](../research205/src/alias.tex#L263) | 合并 | [D5](SOURCES.md#ref-d5)、[C5](SOURCES.md#ref-c5) | 固定偏移和移动偏移的非对角碰撞是 92 的技术输入。进位筛选已有相邻问题先例。 |
| 91 | [当公差含有较大的二次幂时](../research205/src/highstep.tex)<br>[91.1](../research205/src/highstep.tex#L3) · [91.3](../research205/src/highstep.tex#L135) | 合并 | [C2](SOURCES.md#ref-c2)、[C5](SOURCES.md#ref-c5) | 大赋值三窗口与中等赋值分组损失互补，服务于同一公差一致上界。 |
| 92 | [重叠投影与任意公差的统一上界](../research205/src/uniform.tex)<br>[92.1](../research205/src/uniform.tex#L3) | **[P7](../PRIORITY.md)** | [C2](SOURCES.md#ref-c2)、[C3](SOURCES.md#ref-c3)、[C9](SOURCES.md#ref-c9) | 只认领定理 92.1 对 205 的等差数列推论。一般二进单位、指定状态和窗口渐近式暂不主张。 |
| 93 | [较长的固定低段与两次保距](../research205/src/profile.tex)<br>[93.1](../research205/src/profile.tex#L6) | 待查 | [C2](SOURCES.md#ref-c2)、[C4](SOURCES.md#ref-c4) | 长固定段与两次保距处理局部参数，不能由整段指数计数直接得到，仍需核对相似局部结论。 [复查 M93 · 保留](followup/M.md#m93) |
| 94 | [两个指数满足非平移的仿射关系时](../research205/src/curves.tex)<br>[94.1](../research205/src/curves.tex#L14) · [94.3](../research205/src/curves.tex#L384) | 合并 | [C1](SOURCES.md#ref-c1)、[C4](SOURCES.md#ref-c4)、[C8](SOURCES.md#ref-c8) | 固定非平移关系和可选左移在续研 01 有加强。P9 限定于续研估计，不重复列旧指数。 |
