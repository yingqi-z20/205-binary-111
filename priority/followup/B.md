# 续研及补记的第二轮复查（13 项）

[本轮总表](README.md) · [专题](A.md) · [总稿](M.md) · [续研及补记](B.md) · [比较文献](SOURCES.md) · [优先权声明](../../PRIORITY.md)

每项标题下的源码固定到 v0.1.0。编号同时是[检索记录](queries.tsv)中的检索组。只对 P 编号指明的子结论提出声明。其余行均未声明。“部分”仅指文中明确指出的特例、方向或步骤可推出。

<a id="b02"></a>

## B02　二进整数中的投影独立方向与截集

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/project.tex) · [Y25](SOURCES.md#y25)、[Y10](SOURCES.md#y10)、[C4](../SOURCES.md#ref-c4)

单坐标时写 $v=2^h u$ 且 $u$ 为单位，固定最低 $h$ 位后每个可达输出有 $2^h$ 个原像，直接给 $2^{\alpha n+O_v(1)}$ 的上界。多坐标的一致截集、取等平移与相关坐标不同。实投影不能保留二进进位，三进制典型乘数也不能指定九个方向。

<a id="b04"></a>

## B04　同一奇数部分的反例与移动的二进窗口

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/scale.tex) · [Y10](SOURCES.md#y10)、[C8](../SOURCES.md#ref-c8)

同一奇数部分在 $2^vq\le N$ 内有许多次命中。若位号模式有一致幂界，可先把指数目标减半，再对至多对数幂种模式取并。B07 的 $J$ 和常数可依赖固定仿射族，无法如此统一。三进制前例的访问是固定初值空间中的乘二，不能直接给这里的整数点估计。

<a id="b06"></a>

## B06　有理乘数的二进稀疏性与相对熵

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/roots.tex) · [Y10](SOURCES.md#y10)、[Y25](SOURCES.md#y25)

$p_i$ 的稀疏性要求固定奇公分母及有界带符号二幂项数，$q_i$ 不满足此条件。辅助量 $x$ 可随 $y$ 改变，对每个固定 $x$ 的截集估计再取并可能损失全部节省。典型乘数的维数定理也未给任意平移、少量违规下的条件傅里叶反推。

<a id="b07"></a>

## B07　任意无穷多个仿射指数的首尾计数

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/allaff.tex) · [C8](../SOURCES.md#ref-c8)、[Y10](SOURCES.md#y10)

先给一整列互异整数对，再按 $\epsilon$ 选有限前缀，斜率可以相同。固定斜率时可化为同一变量的平移，故 A35 对足够多固定平移有用。不同斜率时乘数依赖 $t$，不能套固定乘法交集。两项配对的固定幂节省也不随前缀长度自动降至任意正幂。

<a id="b08"></a>

## B08　连续指数中长常值段的容量判据

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/packing.tex) · [Y8](SOURCES.md#y8)、[S5](../SOURCES.md#ref-s5)

以最近整数 $K$ 满足 $\gcd(K,6)=1$ 排除高位延伸和前行传入。随后要对精度至少 $\lambda B$ 的新段合计，给出 $B+o(B)$。统计变化数不会辨认段的来源，单个逼近上界也不能约束多行总预算。段数上界才是从总长直接相除所得。

<a id="b09"></a>

## B09　连续指数中指定字型总次数的显式渐近下界

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/rate.tex) · [Y8](SOURCES.md#y8)、[C7](../SOURCES.md#ref-c7)、[D7](../SOURCES.md#ref-d7)

这里的分母尺度是观察低 $N$ 位，计数在标准表示内可重叠，对所有奇 $M$ 一致。Liu 的变化数、单幂的实验字频均不提供任意字的次数。定量子空间区间定理是证明工具，尚需组织尺度并估计坏斜线，未核定有无相同的三重对数速率或特例常数。

<a id="b11"></a>

## B11　线性上下文无关归纳不变量

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/linear.tex) · [L1](../SOURCES.md#ref-l1)、[Y28](SOURCES.md#y28)

充分性直接用两个低段类的正则并集。必要性针对全部线性上下文无关语言，比 M44 所需的类大。一般半线性不变量的不可判定性不能决定这条特定轨道，Parikh 计数又丢失相邻顺序。未见否定时正密度多个 $t$ 上 $\lambda^n/(n+1)$ 下界的先例。

<a id="b12"></a>

## B12　二进制禁串与可见下推归纳不变量

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/visible.tex) · [L3](../SOURCES.md#ref-l3)、[Y28](SOURCES.md#y28)

正则并集依旧给充分性。必要性要求用一字母入栈、另一字母出栈的模型，空栈有特定转移。即使 B11 的语言假设能用，其下界也少一个随 $n$ 变化的因子。未把该类与线性文法相互代入，保留必要性和精确数量级。

<a id="b14"></a>

## B14　一般上下文无关语言中的有界次三连一

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/defects.tex) · [Y28](SOURCES.md#y28)、[L3](../SOURCES.md#ref-l3)

若 $D$ 同时为 B11 或 B12 的类且判别失败，可得许多 $g^t x$ 合法，再由封闭性得到指数主项。一般上下文无关语言没有这项前提，且固定字与接缝可能含 111。语言增长定理不直接保证在指定的两个合法段之间复用同一非终结符。

<a id="b15"></a>

## B15　用文法输出较小的整数并保留三的因子

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/compression.tex) · [Y29](SOURCES.md#y29)、[Y28](SOURCES.md#y28)、[L3](../SOURCES.md#ref-l3)

输入集合要求乘九封闭且可由指定自动机接受，输出由固定文法元组和有限张有理运算表提供。不能用针对单个线性读出的禁阻排除候选间的选择，也不能从语言可泵直接得到保留三进赋值且缩小绝对值的矛盾。未延伸到任意压缩算法。

<a id="b17"></a>

## B17　稀疏二进制和的三进重数只有多对数种

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/fewvals.tex) · [Y26](SOURCES.md#y26)、[S5](../SOURCES.md#ref-s5) · [推导或复核](CHECKS.md#b17-proof)

精确零且无真子和消去时，除以末项，变量 $2^{x_i-x_r}$ 落在秩至多 $r-1$ 的群中，单位方程定理直接限制相对位号数。两项的有限赋值也由相减和提升指数公式处理。一般高精度非零近消去、系数随 $N$ 变化的统一多对数界不随之得到。

<a id="b19"></a>

## B19　梅森数乘积的余数覆盖与分区取样

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/mask.tex) · [Y27](SOURCES.md#y27)、[C5](../SOURCES.md#ref-c5)

单因子取 $0\le j<p$，偶位保留，奇位平移 $2p$，仍代表原来的二次幂且互不相邻，故全覆盖。重复因子时不能用互素余数定理独立拼接，通常的非相邻表示还允许负号且位置随目标改变。统一位置界 $4^{d+1}\sum_i p_i$ 与分区取样集中分开保留。

<a id="b20"></a>

## B20　两个方向的分支条件不能保证交集

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205-next/opposite.md) · [Y29](SOURCES.md#y29)、[Y28](SOURCES.md#y28)、[C1](../SOURCES.md#ref-c1)

在二元情形选不同的两个单字即得。一般 $b$ 下每棵树有 $(b-1)^n$ 个叶子，不交只要求 $2(b-1)^n\le b^n$，这个容量条件并不构造逐节点正反分支。未在所查语言增长、树及预测问题中定位一般递推高度的先例，邻题距离较远，证据弱。
