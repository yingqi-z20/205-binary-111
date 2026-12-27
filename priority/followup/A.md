# 专题的第二轮复查（20 项）

[本轮总表](README.md) · [专题](A.md) · [总稿](M.md) · [续研及补记](B.md) · [比较文献](SOURCES.md) · [优先权声明](../../PRIORITY.md)

每项标题下的源码固定到 v0.1.0。编号同时是[检索记录](queries.tsv)中的检索组。只对 P 编号指明的子结论提出声明。其余行均未声明。“部分”仅指文中明确指出的特例、方向或步骤可推出。

<a id="a05"></a>

## A05　改变输入时，首次成功的指数可以任意大

**直推**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/delay.md) · [Y1](SOURCES.md#y1)、[D1](../SOURCES.md#ref-d1)

首次成功可指定为 $r$ 的构造是满周期除法的直接应用。对 $j<r$ 取 $D=3^{r+1-j}$，2 模 9 为原根，故模 $D$ 的阶为 $2D/3$。半周期后余数为 $D-1$，距节末至少三位，$(D-1)/D>7/8$，下一块必为 111。到 $j=r$ 得交替字。首尾同定再用 9 生成模 $2^s$ 的 1 模 8 子群及无理旋转。具体短例不单列。

<a id="a08"></a>

## A08　奇数部分的二进制字由短的开头和周期生成时

**[P14](../../PRIORITY.md#p14)**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/periodic.md) · [Y5](SOURCES.md#y5)、[D3](../SOURCES.md#ref-d3)、[D4](../SOURCES.md#ref-d4)、[S3](../SOURCES.md#ref-s3) · [推导或复核](CHECKS.md#logs)

逐项比较的是指数奇数部分从低位读的有限字。S3 研究幂值的子字，D4 限制有符号重量。短周期并不限制重量，例如重复 01 可有任意多个孤立的 1。D3 的近中心条件也不覆盖任意循环节。未见给出前段加周期至多 30、末段可截短的同一排除。只列归档计算。

<a id="a09"></a>

## A09　指数中不能有两处相同或互补的长子串

**[P15](../../PRIORITY.md#p15)**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/repeats.md) · [Y2](SOURCES.md#y2)、[Y5](SOURCES.md#y5)、[D4](../SOURCES.md#ref-d4) · [推导或复核](CHECKS.md#logs)

两窗相距 $d$ 时，相同给局部周期 $d$，互补给局部反周期 $d$。互补改为普通周期要加倍间距，且两窗以外的高位仍可任取。比如 $d=24$ 时 $2d>30$。A08 不能直接套用，S3 也未限制指数的这 25 个起点。只列短窗检验的归档结果，不另列由它推出的复杂度界。

<a id="a10"></a>

## A10　把指数分成几组独立的等差数列

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/sums.md) · [Y5](SOURCES.md#y5)、[D3](../SOURCES.md#ref-d3)、[D4](../SOURCES.md#ref-d4)

两组带符号重复块可有不同步长及借位，三列正项也可在高处重合。P3 只含一组和有限重量条件，令各列长度增长不能保持该重量上限。没找到相同排除。两组、三组全规模树的逐层统计见正文，本轮小例只覆盖缩小模型，未取得与 A08 相当的全组复核记录。

<a id="a11"></a>

## A11　每组二进制位可以在两个字中任意选择

**[P16](../../PRIORITY.md#p16)**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/alphabet.md) · [Y5](SOURCES.md#y5)、[C5](../SOURCES.md#ref-c5)、[D4](../SOURCES.md#ref-d4) · [推导或复核](CHECKS.md#logs)

以 $2^B$ 分组时每字可独立在一对固定字中选取。任取非周期选择的长前缀即可越过 A08 的周期限制，也可含任意多段 1。C5 的余数分布允许例外，无法逐个排除。只列 $9\le B\le12$ 的全部对齐方式和末段截短，不外推组宽。

<a id="a16"></a>

## A16　乘积的短周期与不同子串数

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/determinant.md) · [Y2](SOURCES.md#y2)、[S3](../SOURCES.md#ref-s3) · [推导或复核](CHECKS.md#a16-proof)

关键证据在 Bugeaud 定理 1.2 的证明末段。取底 2 和素数集 $\{3,5,41\}$，奇数 $X_m$ 自动满足尾零条件。充分大时，正比例长度的子串已两两不同，可推出本项的周期及复杂度结论。未从该证明得到 $n\ge10^6$ 的有效起点。详见推导页。

<a id="a17"></a>

## A17　一个候选乘积的二进制数字多项式

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/polynomial.md) · [Y3](SOURCES.md#y3)、[Y4](SOURCES.md#y4)

单位根阶可直推。若 $\Phi_d$ 整除数字多项式则 $\Phi_d(2)$ 整除 $205\cdot3^m$。除 $d=6$ 外，$d>1$ 取本原素因子，2 模 3、5、41 的阶依次为 2、4、20。又 $\Phi_4(2)=5$、$\Phi_{20}(2)=205$，合计重数至多一。$F(1)>0$ 排除 1。因子次数界及最小解分组不随之得出。

<a id="a18"></a>

## A18　同一输出字块的进位至多有 46 种

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/carry46.md) · [Y5](SOURCES.md#y5)、[D5](../SOURCES.md#ref-d5)

逆推同一输出时，两种进位的差转为模 $2^L$ 的输入差，再要两串同时避开重叠禁字。前例控制三进制逐位缺 2、乘 $2^s$ 的碰撞。更换底数会改变允许差集，不能沿用三种进位的结论。46 是上界，尚未核清更一般的刚性引理可否给更小常数。

<a id="a22"></a>

## A22　相邻指数的三位窗口

**[P10](../../PRIORITY.md#p10)**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/neighbors.md) · [Y6](SOURCES.md#y6)、[Y7](SOURCES.md#y7) · [推导或复核](CHECKS.md#a22-proof)

取两种乘法下的轨道闭包即可推出有限性及有理性，详见复算说明。该定理不给有限集合的分母表。单孔加倍映射也缺少第二个作用。另用二进等分与双映射删点，逐个比对了两张有理数表。只列具体分类，后面的相邻指数估计不计入。

<a id="a25"></a>

## A25　斜线上的同时逼近与总次数下界 $N^{2-o(1)}$（待独立复核）

**同源**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/diagonal.md) · [Y8](SOURCES.md#y8)、[D6](../SOURCES.md#ref-d6)

将 B09 的 $C\log\log\log N/\log\log N$ 取到小于任意给定的正数，直接得到本项的一致下界。D6 只数相邻变化，交替字变化很多仍无 111。两个版本都在同次首发中，按 B09 评估。

<a id="a27"></a>

## A27　以阶乘、中心二项式系数或 Catalan 数为指数

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/factorial.md) · [Y9](SOURCES.md#y9)、[S4](../SOURCES.md#ref-s4)

最后若干非零位的自动性在固定位数下可用。此处需同时控制增长模数下的奇数部分、任意区间和按 $j$ 变化的 $v$。即便分别知道 $j!$ 和 $(2j)!$ 的边缘分布，也不能相除得到中心二项式的分布。未从固定精度结果推出 $N^{0.94302}$。

<a id="a30"></a>

## A30　指数满足一阶仿射递推时，固定长度的高位足以无穷多次命中

**[P12](../../PRIORITY.md#p12)**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/affine.md) · [Y6](SOURCES.md#y6)、[Y7](SOURCES.md#y7) · [推导或复核](CHECKS.md#a30-proof)

对 $u_j=\{B^j\alpha\}$ 检查平移后的对数区间并。单一 $B$ 的乘法不满足两生成元稠密定理的假设，无理轨道可避开某些开区间。单孔定理不能替代对所有平移的多区间计算。只列已整图重跑的 $B=2,3,4$，不声称窗口最短。

<a id="a32"></a>

## A32　用多个移动窗口处理任意阶线性递推

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/moving-many.md) · [S5](../SOURCES.md#ref-s5)、[Y8](SOURCES.md#y8)

一般递推在取等差子列后可能成为 $2^n$ 的有理多项式，须先剔除这些子列。单位方程限制精确相等，不能把少于 $c\log N$ 个不交命中改写成固定项数的等式。B09 对连续指数求和也不能抽取任意递推下标。未定的是对任意起点的对数幂节省。

<a id="a35"></a>

## A35　任意选取许多平移时的统一上界

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/offsets.md) · [Y10](SOURCES.md#y10)、[C1](../SOURCES.md#ref-c1)

固定的一列不同平移可在 B07 取斜率全为 1。这里要求任取足够多的平移，只限制直径，且可随 $N$ 变化。若有直径一致的界，用分箱和至多对数幂种选择可处理移动近邻。Iuzhakov 的一致访问先例使用三进制 0、1 目标及乘二，不能直接替换为本题目标。

<a id="a40"></a>

## A40　独立选择下的成功概率

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/random-cubes.md) · [Y11](SOURCES.md#y11)、[C10](../SOURCES.md#ref-c10)

取同一位号和的两开关可产生二阶相位。用有限域偏差界前仍须处理模 8 的进位和不同窗口共用开关。一般独立试验的大偏差估计也要求窗口事件独立或另有相关控制。未直接得到按不同和数 $B$ 预选 $\lfloor b(b-1)/(400B)\rfloor$ 个窗口的尾界。

<a id="a41"></a>

## A41　由两部分独立选出的指数

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/two-sources.md) · [Y11](SOURCES.md#y11)、[C10](../SOURCES.md#ref-c10)

两集合可以各自集中在一个长前缀内，逐位独立的 A40 失效。对给定和最多有两集合基数较小者那么多种表示，除以总对数后仅得最大原子界。当两集仅有 $\exp(\delta n)$ 个元素且 $\delta$ 很小时，与 P7 相乘不再节省。尚缺低 $2n+4$ 位不交命中数的相关估计。

<a id="a51"></a>

## A51　随指数增长的低位检查仍会留下很多数

**同源**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/suffix.md) · [C2](../SOURCES.md#ref-c2)、[C3](../SOURCES.md#ref-c3) · [推导或复核](CHECKS.md#a51-proof)

取偶数指数，按长度 $H\asymp N^{1.318/1.41}$ 分段。在定理 92.1 第一项取 $g=9$、$w=3$，低三位固定为 101，带状态计数。令 $K=\lfloor1.318\log_2(2N)\rfloor-3$ 即合条件。各段相加得到至少常数倍 $N^{1-1.318(1-\alpha)}$，指数大于 0.84。P7 单独的全串上界无法给此下界。

<a id="a58"></a>

## A58　把所有二的幂次一起计入的奇数部分上界

**保留**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/odd-union.md) · [C3](../SOURCES.md#ref-c3)、[C8](../SOURCES.md#ref-c8)、[Y10](SOURCES.md#y10)

若限制 $v\le C\log N$，按 $v$ 分组套 P7 只损失对数因子。所问是区间内的奇数 $q$，不限制 $2^v q$ 的大小，故不能据 $q$ 的区间长度截断 $v$。大 $v$ 要用同一极限乘数并控制其短有理逼近，固定仿射配对和多次访问均未直接给出该并集界。

<a id="a62"></a>

## A62　把检查位置分散开也会留下候选

**部分**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/sampling.md) · [C3](../SOURCES.md#ref-c3)、[C5](../SOURCES.md#ref-c5)

对最低 $k$ 个连续自由位，偶数指数写成 $2t$，9 模 $2^{k+3}$ 的阶为 $2^k$，完整周期直接均匀。任取分散位置则所需周期可能超过区间长度。再指定最高前缀需要联合误差，不能将两个边缘比例相乘。未核定远至 $\lfloor10^{-6}(\log_2 N)^{3/2}\rfloor-1$ 的版本。

<a id="a78"></a>

## A78　无 111 的集合的加法能量与首尾计数

**[P13](../../PRIORITY.md#p13)**　[首版原文](https://github.com/yingqi-z20/205-binary-111/blob/b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/205/young.md) · [Y12](SOURCES.md#y12)、[C10](../SOURCES.md#ref-c10) · [推导或复核](CHECKS.md#a78-proof)

正则测度能量界要求正则性且节省指数含未指定常数。这里任意子集可有很长的空段，直接套母集上界会丢失子集大小的幂。整数同余保留跨位进位，逐坐标方程会漏算。复核五位不等式后只列式 (1)，不列首尾计数或一般能量方法。
