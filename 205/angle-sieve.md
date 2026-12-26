# 限制在一次旋转的小区间内的傅里叶系数

记 $e(x)=\exp(2\pi\mathrm i x)$，$\|x\|$ 是到最近整数的距离，$\alpha=\log_2\lambda$，其中 $\lambda^3=\lambda^2+\lambda+1$，$\lambda>1$，$\delta=1-\alpha$。令 $H=2^h$，$B\ge H$ 为整数，定义首段条件
$$
 G(x)=\mathbf1_{\lfloor H2^{\{x\}}/2\rfloor\in S_h},
 \qquad S_h=\{\text{所有无 }111\text{ 的 }h\text{ 位串的数值}\}.
$$
$\nu=\int_0^1 G\asymp H^{-\delta}$。设 $0\le g\le1$ 支持于 $G=1$ 的集合的 $C/H$ 邻域，$C$ 是任意固定常数。包括[首尾联合检查](joint573.md)用到的光滑上下界。写 $a_z=\nu^{-1}\int_0^1 g(x)e(-zx)\,dx$。

**引理。** 任取实数 $\theta$ 和 $\rho>0$，令
$$
 Z=\{z\in\mathbb Z: |z|\le B,\ \|z\theta\|\le\rho\}.
$$
则有一致的估计
$$
 \boxed{\displaystyle \sum_{z\in Z}|a_z|^2\ll (B/H)|Z|^\delta.} \tag{1}
$$
不要求 $\theta$ 的有理逼近有任何下界。证明同时用到支集在各尺度上的覆盖数和 $Z$ 中频率的间距。

## 一、旋转筛出的频率如何分组

$Z$ 含零，且 $|Z|\gg B\min(\rho,1)$。这是因为将 $0,\theta,\ldots,B\theta$ 的小数部分分入等长区间，使区间长度不超过 $\rho$。从元素最多的一个区间中取出对应下标，分别减去其中最小的下标。

若 $Z=\{0\}$，直接用 $G$ 的支集由 $O(H^\alpha)$ 个长 $O(1/H)$ 的区间组成便得 (1)。下设 $Z$ 包含非零频率。我们将找到正整数 $M,K,q$，满足
$$
 qK\le M\le 2B,\qquad K/M\ll |Z|/B. \tag{2}
$$
还将 $Z$ 分组，每组包含于
$$
 \{z_i+ql: |l|\le K,\ l\in\mathbb Z\},
 \qquad |z_i-z_{i'}|\ge M/2\quad(i\ne i'). \tag{3}
$$
$z_i$ 为该组中一个频率。

取 $q\le B$ 为使 $\|q\theta\|\le2\rho$ 的最小正整数。若 $q\rho\ge 1/10$，任意两个频率至少相差 $q$。每个频率自成一组，取 $M=q,\ K=1$，即得 (2)、(3)。

否则令 $q\theta=a+\tau$，其中 $a$ 是整数，$|\tau|\le2\rho$。最小性保证 $\gcd(a,q)=1$。对 $z\in Z$ 有整数 $j$ 使
$$
 |\tau z-j|\le q\rho,\qquad az+j\equiv0\bmod q .
$$
每个 $z$ 的 $j$ 唯一，按 $j$ 分组，同组下标同余。

若 $\tau=0$ 或 $\Lambda=1/|\tau|>2B$，只有 $j=0$。此时 $Z$ 恰为所有满足 $|l|\le\min(B/q,\rho/|\tau|)$ 的 $ql$，除以零的上限视为无穷。以 $0$ 为这一组的中心，取 $M=2B$，$K=(|Z|-1)/2$ 即可。

其余情形 $\Lambda\le 2B$。同组内下标之差至多 $2q\rho\Lambda$，不同组间的间距至少 $(1-2q\rho)\Lambda$。取 $M=\lfloor\Lambda\rfloor$，$K=\lceil2\rho\Lambda\rceil$。因 $2\rho\Lambda\ge1$，有 $qK\le4q\rho\Lambda<0.4\Lambda$，且 $\Lambda>5$。所以 (2)、(3) 都成立。

## 二、两个有限和估计

把圆周等分成 $M$ 个半开小区间，保留与 $g$ 的支集相交的那些，记为 $U$，左端点为 $x_U$。置 $T=B/H$。

在任一长 $L$ 的区间内，与之相交的保留小区间数至多
$$
 O\big(T(1+ML)^\alpha\big). \tag{4}
$$
事实上，首位固定后，规定一个长度 $l\le h$ 的合法前缀，会给出长度 $\asymp 2^{-l}$ 的区间，前缀再添 $a$ 位至多有 $O(2^{\alpha a})$ 种选择。若 $1/M\le L\le1$ 且 $M\le H$，先在与 $L$ 可比的尺度取前缀，此时只须考虑有界个。再延长至尺度 $1/M$，每个子区间连同支集的扩张仅遇到有界个网格区间，得到 (4)。若 $M>H$，先在尺度 $1/H$ 使用这个结论，再把每个网格区间细分为 $O(T)$ 段。小于 $1/M$ 的区间直接计数即可。另需使用同样的证明，在 $q$ 等分网格下与支集相交的区间数为 $O(q^\alpha)$（$q\le H$ 时）或 $O((q/H)^{1-\alpha}q^\alpha)$（$q>H$ 时）。

因此在 $q\le H$ 时，任一长 $1/K$ 的圆弧内，点 $\{qx_U\}$ 按重数计至多有
$$
 O\big(q^\alpha T (M/(qK))^\alpha\big)
   =O\big(T(M/K)^\alpha\big). \tag{5}
$$
将圆弧拉回 $q$ 个长 $1/(qK)$ 的区间，至多 $O(q^\alpha)$ 个能遇到 $x_U$，因为 $q\le M$，左端点距离支集至多 $1/M$。然后用 (4)。若 $q>H$，每个 $1/q$ 网格至多含 $O(M/(qK))$ 个落在拉回区间内的左端点。计入相邻网格，(5) 的上界可由
$$
 O\left((q/H)^{1-\alpha}q^\alpha\cdot M/(qK)\right)
 =O\left((M/(HK))^{1-\alpha}(M/K)^\alpha\right)
$$
得到。

于是任取复数 $d_U$，都有
$$
 \sum_{|l|\le K}\left|\sum_U d_U e(-qlx_U)\right|^2
 \ll T K^\delta M^\alpha\sum_U |d_U|^2. \tag{6}
$$
由矩阵与其共轭转置的二范数相等，只须估计次数至多 $K$ 的三角多项式 $P$ 在各 $qx_U$ 上的平方和。在任一长 $1/K$ 的小区间 $I$ 内，
$$
 \sup_I |P|^2\le2K\int_I |P|^2 + (2/K)\int_I |P'|^2 .
$$
这从函数值之差的积分表达式和柯西不等式直接得到。按 $K$ 等分区间求和，用 (5) 和 $\int_0^1|P'|^2\le (2\pi K)^2\int_0^1 |P|^2$ 即得 (6)。

第二个估计是对每个支集在 $U$ 内的平方可积函数 $f$，
$$
 \sum_i|\widehat f(z_i)|^2\ll M^{-1}\int_U |f|^2. \tag{7}
$$
记 $A(z)=e(z x_U)\widehat f(z)$。由 Parseval 等式，
$\sum_{z\in\mathbb Z}|A(z+1)-A(z)|^2\ll M^{-2}\int_U|f|^2$，因为差对应函数乘上 $e(x_U-x)-1$。取 $r=\max(1,\lfloor M/2\rfloor)$。各 $z_i$ 起首的 $r$ 个连续整数互不重叠。把 $A(z_i)$ 与这 $r$ 个函数值逐个比较，平方后对这 $r$ 个位置取平均，再对 $i$ 求和，就得
$$
 \sum_i|A(z_i)|^2
 \le (2/r)\sum_z|A(z)|^2+2r\sum_z|A(z+1)-A(z)|^2,
$$
即 (7)。

## 三、合并两种尺度

令 $F=g/\nu$，则 $\int |F|^2\ll H^\delta$。对 (3) 的每个频率，把 $e(-ql(x-x_U))$ 展开为幂级数，有
$$
 a_{z_i+ql}=\sum_{j=0}^\infty
 \frac{(-2\pi\mathrm i\,ql/M)^j}{j!}
 \sum_U e(-ql x_U)d_{U,i,j},
 \qquad
 d_{U,i,j}=\int_U F(x)(M(x-x_U))^j e(-z_i x)\,dx .
$$
对每个 $j$，因子 $M(x-x_U)$ 在 $[0,1]$ 中。先用 (6)，再用 (7)，便得
$$
 \sum_{i,|l|\le K}\left|\sum_U e(-ql x_U)d_{U,i,j}\right|^2
 \ll T K^\delta M^\alpha M^{-1}\int |F|^2
 \ll T(HK/M)^\delta .
$$
对所有 $i,l$ 取二范数，用三角不等式处理 $j$ 的求和。因 $|ql|\le M$，只多一个绝对常数。平方后由 (2) 即得 (1)。

证明只用了前缀数的覆盖性质。同样的估计适用于固定比例拉伸和有限分段的双向 Lipschitz 换元。
