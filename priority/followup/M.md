# 总稿的第二轮复查（37 项）

[本轮总表](README.md) · [专题](A.md) · [总稿](M.md) · [续研及补记](B.md) · [比较文献](SOURCES.md) · [优先权声明](../../PRIORITY.md)

每项标题下的源码固定到 v0.1.0。编号同时是[检索记录](queries.tsv)中的检索组。只对 P 编号指明的子结论提出声明。其余行均未声明。“部分”仅指文中明确指出的特例、方向或步骤可推出。

<a id="m03"></a>

## M03　不发生重叠时，一次、平方、五次方的分类

**[P11](../../PRIORITY.md#p11)**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/five.tex) · [3.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/five.tex#L9) · [3.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/five.tex#L73) · [3.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/five.tex#L101) · [Y13](SOURCES.md#y13)、[S4](../SOURCES.md#ref-s4) · [推导或复核](CHECKS.md#m03-proof)

3.1 是二进整数上八个系数的同时分类，允许 $z=0$，不需要分块假设。首轮把本节的无重叠前提一并套到 3.1，范围过窄，现更正。Granville 给定点余数算法，S4 做区域统计，均未给此交集的四个点。3.2 等把系数放回真实乘积时仍要检验块间进位。

<a id="m04"></a>

## M04　每一行二项式系数的奇数部分

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/binomial.tex) · [4.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/binomial.tex#L21) · [Y13](SOURCES.md#y13)、[S4](../SOURCES.md#ref-s4)

固定一行，每个下标按低 $q$ 位与二进赋值分组，比较单位部分和独立均匀奇数的联合全变差，误差含 $2^{3r-2^{-23}(\log_2 m-q)}$。逐点余数公式没有给分组后抵消，跨行平均也允许特殊行偏差很大。未见可直接代入的同精度估计。

<a id="m06"></a>

## M06　同一行内选出许多不同的奇数乘数

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/binblock.tex) · [6.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/binblock.tex#L19) · [Y13](SOURCES.md#y13)、[S4](../SOURCES.md#ref-s4)

同一行固定低位组后要同时选出常数倍 $2^r$ 列，各列的单位乘数互异，并共用同一奇数因子。若只知 M04 一样的边缘均匀，所有列仍可完全相同。逐项计算可以检查某行，却未直接保证列数的统一下界。

<a id="m10"></a>

## M10　同向排列时的指数衰减与三阶交叉项

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/monotone.tex) · [10.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/monotone.tex#L55) · [10.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/monotone.tex#L133) · [Y11](SOURCES.md#y11)、[C10](../SOURCES.md#ref-c10)

系数的赋值按列同和，前 $r-1$ 行有序，乘积展开后低阶项也影响模 $2^{s_0+3}$ 的相位。特征二的多线性形式只保留奇偶信息。三元组去排序需从有限重数中另作选择，不能据有限域偏差定理读出该指数衰减。

<a id="m11"></a>

## M11　二值差分上的多线性相位逆定理

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/bias.tex) · [11.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/bias.tex#L25) · [Y11](SOURCES.md#y11)

单行时偏差等于 $\prod_i\cos^2(\pi t_i)$，用 $\cos^2(\pi t)\le\exp(-4\Vert t\Vert_{\mathbb T}^2)$ 即得平方和界，公分母取 1。多行时固定其他行得到的近似关系未必共用分母，有限域分拆秩定理也不能给圆周系数删少量坐标后的平方和控制。

<a id="m16"></a>

## M16　把一个乘积按列读出

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/columns.tex) · [16.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/columns.tex#L15) · [16.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/columns.tex#L148) · [Y4](SOURCES.md#y4)、[Y3](SOURCES.md#y3)

块多项式在 $2^\ell$ 的值为 $2^j\cdot205\cdot3^m$，一般含多种素因子，不能照套单个素数或素数幂取值判据。A17 只看原位字多项式的因子。列互素、连续多个对齐及 $\ell\ge\epsilon n$ 时所有对齐不可约仍各需额外论证。

<a id="m19"></a>

## M19　同样的高度结论在合法串中有多常见

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/typical.tex) · [19.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/typical.tex#L5) · [Y14](SOURCES.md#y14)、[T3](../SOURCES.md#ref-t3)

在完整盒上密度趋零的坏集合可能包含全部避串输入，且选块可随抽到的串改变。普通高度和固定素数赋值是依概率的一致结论，根基估计另需无重因子与原稿的截断 Vojta 输入。不能把条件部分并入无条件声明，也没有从方幂自由值密度直接推出基础部分。

<a id="m21"></a>

## M21　保持原整数时，进位自由度的影响

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/carry.tex) · [21.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/carry.tex#L19) · [Y14](SOURCES.md#y14)、[T3](../SOURCES.md#ref-t3)

这里固定整数总值，重选分块进位以压小根基。非负整进位预算为 $n^{c-1+\eta}$，另一模型允许奇公分母并约束到块范围。固定多项式取一般整数值的密度没有保总值及共享分母要求。未核清针对这两种放宽的更早构造。

<a id="m24"></a>

## M24　用完整模数的少数几个频率检验

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/bohr.tex) · [24.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/bohr.tex#L22) · [C5](../SOURCES.md#ref-c5)、[S5](../SOURCES.md#ref-s5)

模数是整个 $X_m$，先选正下密度的偶指数集，再对每组允许频率找大量同时匹配首尾和同余的合法串。小模数的等分布不适用。有理相位分母可与 $X_m$ 同阶，逐频界也不能替代带这些附加条件的交集下界。

<a id="m25"></a>

## M25　任意三进位号、部分任意因子与多尺度选择

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/scaletree.tex) · [25.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/scaletree.tex#L7) · [C5](../SOURCES.md#ref-c5)、[S5](../SOURCES.md#ref-s5)

允许素数集含 3，且可乘一段任意因子。M24 不允许 3，不能通过增加项数消除这一限制。反向也不能用 $N^{1-o(1)}$ 代替正下密度，如 $N/\log N$ 同样有该指数。未见同时覆盖新频率范围与同一指数集的推论。

<a id="m26"></a>

## M26　合法串上的多项式相位反演

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/weyl.tex) · [26.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/weyl.tex#L7) · [26.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/weyl.tex#L140) · [Y15](SOURCES.md#y15)、[C5](../SOURCES.md#ref-c5)、[C10](../SOURCES.md#ref-c10)

逆命题从合法支撑上的大平均推出所有非线性系数共用小分母，直接衰减还允许一次项为任意实数。全区间上的自动序列估计归一化后会损失 $2^n/\#S_n$，固定数位和的集合也不等于无 111 集。没核到所需的相对误差和共同分母。

<a id="m28"></a>

## M28　余数趋于均匀所需的精确长度

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/mixing.tex) · [28.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/mixing.tex#L24) · [28.4](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/critical.tex#L6) · [28.6](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/critical.tex#L114) · [Y15](SOURCES.md#y15)、[C5](../SOURCES.md#ref-c5)

经典仿射随机游走用独立增量，且关键上界允许丢弃一组模数。相邻位受限会改变转移，$2^b-1$ 这类稀疏模数可以全部落在例外中。固定素因子的临界长度和梅森模数的全变差曲线分别保留，不能由典型模数的混合时间代替。

<a id="m29"></a>

## M29　只求覆盖时的最优重复分段法

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/optimal.tex) · [29.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/optimal.tex#L26) · [29.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/optimal.tex#L49) · [Y15](SOURCES.md#y15)、[C5](../SOURCES.md#ref-c5)

只在各段同分布且总能合法拼接的傅里叶判据中优化。给出某一分布趋于均匀只证明可行方向，还需遍历分布证明反向障碍。$3.15<C_*<3.169$ 及由其导出的次数界不等于所有余数覆盖方法的最优常数。

<a id="m30"></a>

## M30　三进赋值与分块多项式表示的秩

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/sard.tex) · [30.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/sard.tex#L24) · [30.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/sard.tex#L135) · [30.4](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/sard.tex#L175) · [30.5](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/sard.tex#L216) · [Y30](SOURCES.md#y30)、[R1](../SOURCES.md#ref-r1)、[T1](../SOURCES.md#ref-t1)

微分恒等式给模 $p^h$ 至多 $pD^{2r}$ 个值。若 $h\le1+\lfloor r\log_pD\rfloor$，直接数剩余类已有 $p^h\le pD^r$。高精度时，整数取值点处的有理函数可有非单位分母，不能只看多项式系数的整除性。交叉取值到各向异性秩的部分仍待比较，所引插值和张量资料仅作邻题。

<a id="m31"></a>

## M31　平方条件与随位数增长的分块

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/square.tex) · [31.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/square.tex#L10) · [31.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/square.tex#L186) · [Y18](SOURCES.md#y18)、[C5](../SOURCES.md#ref-c5)

指定平方的少量位仍允许未指定处出现禁串。要靠固定零位击中每个三位窗至少需 $\lfloor n/3\rfloor$ 个位置，且目标另乘 205。还需任意小奇模数的全剩余类、同位数和分块限制，第二个定理另要求非零块。未能由预置数位的渐近式逐项推出。

<a id="m33"></a>

## M33　乘法中任意多窗口的容量

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/multiplier.tex) · [33.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/multiplier.tex#L22) · [33.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/multiplier.tex#L181) · [33.4](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/multiplier.tex#L254) · [S5](../SOURCES.md#ref-s5)、[L3](../SOURCES.md#ref-l3)

自由输入与输出窗口构成有向位移关系，过一个切口的进位还须另计。只对支撑数有上界时，单个输出仍可带走大部分质量。最大原子上界、余量条件下逐模式均匀和展平秩都不能只靠匹配数。已有乘法程序下界的两个因子可变，这里固定 $205\cdot3^m$。熵主项在两端界已知后由夹逼直接得到。

<a id="m41"></a>

## M41　用正定型和三进赋值排除合法串的代价

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/norm.tex) · [41.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/norm.tex#L25) · [41.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/norm.tex#L124) · [41.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/norm.tex#L157) · [41.5](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/norm.tex#L207) · [T1](../SOURCES.md#ref-t1)、[Y19](SOURCES.md#y19)

模型要求实齐次型仅在原点为零，右边多项式有单实根，结论限制跨越阈值的块数。共享指标代价定理不能将任意四个表示坐标直接变为该模型的块秩下界。特例矩阵乘积宽度来自两端状态对至多 $w^2$ 个，不能据此反推正定型结论。

<a id="m43"></a>

## M43　合法低位判定张量的所有平衡切分

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/entangle.tex) · [43.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/entangle.tex#L24) · [43.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/fourth.tex#L3) · [43.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/entangle.tex#L79) · [43.4](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/entangle.tex#L107) · [43.5](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/entangle.tex#L121) · [L3](../SOURCES.md#ref-l3)、[Y11](SOURCES.md#y11)

对 $205\cdot9^t$ 的最低 $n+3$ 位判定，要求所有平衡切分的算子范数有指数节省。固定读序或一张通信矩阵的秩下界允许另一切分较易，也不控制容错覆盖。尚未找到指定判定函数在逐矩形变切分时的相同估计。

<a id="m44"></a>

## M44　完整读入整数的正则归纳法恰好何时可行

**同源**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/invariant.tex) · [44.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/invariant.tex#L15) · [44.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/invariant.tex#L49) · [L1](../SOURCES.md#ref-l1)、[L3](../SOURCES.md#ref-l3)

正则自动机可由 B12 的模型模拟，每次压同一占位符，返回时忽略所弹符号，空栈也按原转移。故必要性及稠密多个 $t$ 的数量级直接继承。若两初值低段均含 111，取这两个剩余类的并，由 $g^2a\equiv a\bmod 2^{v+h}$ 得正向封闭。无需单独声明正则情形。

<a id="m46"></a>

## M46　归纳判据所需的规模

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/quantitative.tex) · [46.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/quantitative.tex#L54) · [46.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/quantitative.tex#L69) · [46.4](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/quantitative.tex#L116) · [46.6](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/quantitative.tex#L212) · [Y16](SOURCES.md#y16)、[L2](../SOURCES.md#ref-l2)

矩阵代数长度控制的是任意不超过给定长度的字。即使能用可逆字补足长度，补字会改变乘积和禁字自动机状态。一般位置的等长张成也不覆盖任意域上每对可逆矩阵。未见同时指定首末状态及 $9d^2$ 阈值的直接推论。

<a id="m50"></a>

## M50　把次数上限提高到次线性

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/short.tex) · [50.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/short.tex#L6) · [50.4](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/real.tex#L170) · [50.8](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/short.tex#L169) · [50.10](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/short.tex#L271) · [50.11](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/short.tex#L287) · [Y17](SOURCES.md#y17)、[R1](../SOURCES.md#ref-r1)

插值基可保证精确再现次数，清分母却可能引入很大的奇因子，且实系数绝对值和不受控。本节要求二幂分母、该和为 $1+o(1)$、多项式个节点并允许奇模数增长。特定测试下的上下界匹配不由抽象基定理给出。

<a id="m51"></a>

## M51　仅有整除误差时的精确次数

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/order.tex) · [51.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/order.tex#L23) · [51.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/order.tex#L88) · [51.5](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/order.tex#L199) · [51.6](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/order.tex#L323) · [Y17](SOURCES.md#y17)、[R1](../SOURCES.md#ref-r1) · [推导或复核](CHECKS.md#m51-proof)

标量式是 P-ordering 正规化基的直接应用。以 $P_i=\prod_{j<i}(z-a_j)$、$e_i=v_2(P_i(a_i))$，则 $2^{-e_i}P_i$ 的取值矩阵下三角且对角为单位，逐次消元即得最大优势 $\max_i(e_i-v_2(P_i(x)))$。这一步不含张量转移、指定候选树路径修正和波动。

<a id="m53"></a>

## M53　单项式个数与次数的迭代对数

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/few.tex) · [53.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/few.tex#L18) · [53.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/few.tex#L123) · [53.4](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/few.tex#L177) · [53.5](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/few.tex#L225) · [R2](../SOURCES.md#ref-r2)、[R1](../SOURCES.md#ref-r1)

普通插值可限制次数，但稀疏式的次数能任意大而项数不变。根的数目或模长也未控制满剩余类样本上相对某点的赋值。未核到仅以项数、覆盖深度和 $\log_3^*(D/t)$ 约束分离的同一不等式。

<a id="m55"></a>

## M55　模判别在每个旁支上强制多少根

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/branches.tex) · [55.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/branches.tex#L13) · [55.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/branches.tex#L79) · [55.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/branches.tex#L191) · [R1](../SOURCES.md#ref-r1)、[Y17](SOURCES.md#y17) · [推导或复核](CHECKS.md#m55-proof)

每个模 $p^L$ 的类取一个样本。Lagrange 基在 $x$ 的值都是 $p$ 进整数，因此低于 $p^L$ 次不能严格分离，甚至强于单独写出的总次数下界。逐层计算见推导页。插值没有定位每一个旁球内至少 $p^{L-k-1}$ 个代数根，更不能给变中心的全部推论。

<a id="m56"></a>

## M56　每层取平均，精确计算不同根重数的代价

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/shells.tex) · [56.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/shell-body.tex#L9) · [56.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/shell-body.tex#L40) · [R1](../SOURCES.md#ref-r1)、[R2](../SOURCES.md#ref-r2)

一个多项式时总次数至少 $p^L$ 已由 M55 的插值论证得到。多个多项式的量词是每个样本至少有一个成功，其余项的负贡献可能抵消，不能直接相乘。协作时的平衡分配式、不同根与重数种数间的等号条件仍未判定。

<a id="m59"></a>

## M59　任意复用中间结果时，能出现多少种整数赋值

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/adders.tex) · [59.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/adders.tex#L14) · [R2](../SOURCES.md#ref-r2)、[R3](../SOURCES.md#ref-r3)

热带折点递推在两个输入于整段同范数时会漏掉抵消，R2 所引旧版模长数界又有本仓的具体反例。这里量的是用长度 $1/2$ 的区间覆盖折点的个数，对任意复用和中间次数 $D$ 单列上界。不能从折叠下界取得上界。

<a id="m62"></a>

## M62　以多尺度差分消去精度损失

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/filter.tex) · [62.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/filter.tex#L6) · [62.7](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/filter.tex#L558) · [Y17](SOURCES.md#y17)、[R1](../SOURCES.md#ref-r1)

标量插值只控制某一种赋值。本节要使精度损失降到 $d+\log_2 n$，还同时限制系数实大小和二进分母位数。把 M50 中次数换成超线性会超出其小量假设，未核到能保留短关系的直接先例。

<a id="m65"></a>

## M65　模整除误差下的有限损失界

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/modenergy.tex) · [65.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/modenergy.tex#L28) · [65.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/modenergy.tex#L122) · [65.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/modenergy.tex#L171) · [Y19](SOURCES.md#y19)、[Y23](SOURCES.md#y23)

支撑来自有限阿贝尔群上的一条可分和式。把全部非零位置用同一剩余类填满可消去一部分损失，但任意支撑权还要控制小赋值位置的数目及其余位置的能量。已有渐近比较的小量不指定逐张量误差，不能直接换成 $b_0+\log_2(N/g)+\Gamma$。

<a id="m68"></a>

## M68　任意固定有理函数矩阵的联合读数

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/rational.tex) · [68.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/rational.tex#L61) · [Y23](SOURCES.md#y23)、[T1](../SOURCES.md#ref-t1)

已有联合容量命题在给定窗口系统中用行列式最大值，对特定独立新变量取等。这里在模 $2^B$ 上读 $R(3^\tau)u+C$ 的多个内部块，丢弃低位后进位仍有影响。容量相同不保证最大原子或逐模式相对误差，尚缺含公共分母、极点与严格余量条件的逐式转写。

<a id="m71"></a>

## M71　对每一个充分大的偶数指数同时作比较

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/allpowers.tex) · [71.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/allpowers.tex#L6) · [Y18](SOURCES.md#y18)、[Y23](SOURCES.md#y23)

M31 只保证许多下标，不能推到每个充分大偶指数。同位数的 $205W^2$ 需同时符合指定奇模剩余类与多项读数的主项。可重复使用同一个 $W$ 的结论强于逐个检验存在见证。模误差可取 $3^m$ 仍不要求两个数模 $3^m$ 相同。

<a id="m73"></a>

## M73　分母位数与导线代价的精确渐近关系

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/price.tex) · [73.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/price.tex#L16) · [Y19](SOURCES.md#y19)、[Y21](SOURCES.md#y21)、[Y22](SOURCES.md#y22)

取两点和公分母 $H=1$，单位矩阵是互不相交的单位方块，Nilsson 给误差平方至少 $N-R$，故秩 $R\ge(1-\epsilon^2)N$。已有两误差和矩阵精度先例。固定维数的极限不能直接给多点布局、求和项数 $J$ 与分母位长同时增长时的 $(1-\alpha-\beta)_+$ 代价曲线。

<a id="m75"></a>

## M75　多线性收缩的几何秩与整除误差

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/boxrank.tex) · [75.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/boxrank.tex#L32) · [Y20](SOURCES.md#y20)、[T2](../SOURCES.md#ref-t2)

若 $T=Z$，几何秩不超过复分拆秩，再不超过有理分拆秩。一般的 $T-Z\in M\mathbb Z^{D}$ 不保持复零集，尤其 $M=1$ 时同余本身很弱。已有域扩张比较并不把收缩后的取整误差换成 $dR\log(HM)$ 与范数的联合估计。

<a id="m76"></a>

## M76　用所有展平的四次矩控制带符号的分拆

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/robust.tex) · [76.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/robust.tex#L19) · [76.2](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/robust.tex#L91) · [76.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/robust.tex#L123) · [Y20](SOURCES.md#y20)、[T2](../SOURCES.md#ref-t2)

将 KLP 附录定理 A.1(i) 的域取复数、阶取 $k=d+1$，选最后一组作输出，直接得到左半边 $\operatorname{pr}_{\mathbb C}T\le(2^d-1)c(T)$。右半边需同时看所有二分的四次矩及近似误差，单一展平的小秩项在另一展平可以满秩。未核到右式与模误差推论的覆盖。

<a id="m77"></a>

## M77　模数、分母与实精度的统一界

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/fullprice.tex) · [77.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/fullprice.tex#L8) · [77.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/wireprice.tex#L23) · [Y20](SOURCES.md#y20)、[Y21](SOURCES.md#y21)、[Y22](SOURCES.md#y22) · [推导或复核](CHECKS.md#m77-proof)

零实误差时先除 $\gcd(a,M)$，再模剩余模数的任一素因子，得到非零对角张量。齐次理想逐次约化给复余维至少 $N$，故分拆秩至少 $N$。矩阵情形另有精确先例。一般多点带误差式需统一控制 $\log H/\log(M/\epsilon)$，与导线推论分开保留。

<a id="m80"></a>

## M80　将位置表的两两和分成任意行列

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/digitmatrix.tex) · [80.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/digitmatrix.tex#L37) · [Y24](SOURCES.md#y24)、[C10](../SOURCES.md#ref-c10)

Sidon 型条件限制同一位置的无序对数，不能保证把位号分成行列后，同一行上各列之间的相关性小。还需在选好同一批 $J$ 个平移后，对每个切分仅舍弃 $o(J^2)$ 对。先给切分再选平移会交换量词，未见等价的统一选取结论。

<a id="m83"></a>

## M83　同一棵树上可变切口的两误差下界

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/treesim.tex) · [83.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/treesim.tex#L19) · [83.3](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/treesim.tex#L119) · [83.4](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/treesim.tex#L172) · [Y19](SOURCES.md#y19)、[Y21](SOURCES.md#y21)

若只允许一个切口且无模误差，按该切口展平，以算子范数界和奇异值截断即得实近似秩的指数下界。多个相容切口上的秩一项不共用展平。把大模数表示换成实近似时还要控制共同分母和固定树，矩阵逐切口估计不足。

<a id="m93"></a>

## M93　较长的固定低段与两次保距

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/profile.tex) · [93.1](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/research205/src/profile.tex#L6) · [C2](../SOURCES.md#ref-c2)、[C3](../SOURCES.md#ref-c3)

令 $a_0=w/\log_2 N$。92.1 的局部计数只给 $a_0\le0.23$ 的指定长度，在 $0.609\le a_0\le0.6105$ 无法直接取 $1.61\log_2 N$。全串上界不决定这个窗口的通过率。未见覆盖 $\Psi(u,a_0)$ 所给整个区域的现成定理。
