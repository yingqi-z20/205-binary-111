# 只检查首尾两段，候选数的指数降到 $0.80350$ 以下

记 $X_m=205\cdot3^m$，$E=\{m\ge1:(X_m)_2\text{ 不含 }111\}$，$\lambda>1$ 满足 $\lambda^3=\lambda^2+\lambda+1$，$\alpha=\log_2\lambda$，$\delta=1-\alpha$。称允许前导零的无 $111$ 二进制字合格，长 $j$ 的这类字的数值组成 $S_j$。

**定理。** 有无穷多个二次幂 $N$，使得在任意 $N$ 个连续正指数中，$X_m$ 的最低 $\log_2 N+3$ 位与最高 $\lfloor0.626\log_2 N\rfloor$ 位各自合格的项数均为
$$
 \asymp N^{1-1.626\delta},\qquad
 1-1.626\delta=0.80349208\ldots .
$$
高位的字长不足时在右边补零，低位不足时在左边补零。若引用[曲线周期子空间定理的推论 (A)](logangles.md)，这个结论对每个充分大的二次幂 $N$ 都成立，从而在**任意** $N$ 个连续正整数构成的区间 $I$ 中
$$
 |E\cap I|\ll N^{1-1.626\delta}\ll N^{0.80350}.
$$
缩放到不小于区间长度的最小二次幂就可去掉上界中对 $N$ 的限制。下界只针对局部检查，仍然可能没有任何一个完整的合格乘积。

这改进了[前一种估计](joint603.md)。三处变化分别是最高位条件的傅里叶系数只在一次旋转筛出的频率上求和，对低位的加法关系用两份共用平移的计数，以及对少数特殊的有理数用其两两乘积的重数。

## 一、频率的选择

沿用[联合检查的光滑化与频率选择](joint573.md)第一、二节，改取
$$
 \gamma=0.626,\quad\varepsilon=10^{-6},\quad
 p=1-\gamma-5\varepsilon=0.373995,\qquad
 N=2^n,\quad H=2^{\lfloor\gamma n\rfloor},\quad B=\lfloor N^{\gamma+2\varepsilon}\rfloor,\quad
 r=\lfloor p n\rfloor,\quad R=2^r.
$$
以下 $\prec$ 略去 $2^{o(n)}$ 因子，$\|x\|$ 表示到最近整数的距离。令 $\beta=\log_2 9$。只使用满足
$$
 \min_{1\le l\le2B}\|Rl\beta\|\ge B^{-1}N^{-o(1)} \tag{1}
$$
的尺度。所引证明给出了无理数 $\beta$ 的无穷多个这样的尺度，若使用 (A)，可取全部充分大的尺度。

写 $m=2t$，奇数 $m$ 已由最低三位排除。令 $f(t)$ 表示 $X_{2t}$ 模 $8N$ 合格的指示函数，以 $N$ 为周期，$\mu$ 是它的均值。令 $G$ 为[旋转筛引理](angle-sieve.md)中的首位指示函数，$\nu$ 是它的积分。要估计的是长 $N/3$ 至 $2N$ 的整数区间 $J$ 中 $f(t)G(x_0+\beta t)$ 的和，$x_0=\log_2 205$。

设 $D\mid N$，$D>R$，$y=\log_N D$。令 $\mathcal R_D$ 为模 $N$ 的整数 $a$，其中 $a/N$ 约分后分母恰为 $D$，且有
$$
 |z|\le B,\qquad \|a/N+z\beta\|\le N^{-1+2\varepsilon}.
$$
按所引证明，该 $z$ 唯一，每个 $z$ 对应至多 $O(N^{2\varepsilon})$ 个 $a$。其他分母只留下主项。由柯西不等式，分母 $D$ 的相对误差的平方有上界
$$
 \ll N^{2\varepsilon}
 \sum_{z\in Z_D}|b_z/\nu|^2
 \sum_{a\in\mathcal R_D}|\widehat f(a)/\mu|^2 ,\qquad
 Z_D=\{z: |z|\le B,\ \|D\beta z\|\le D N^{-1+2\varepsilon}\}. \tag{2}
$$
此处 $b_z$ 是光滑化后首段指示函数的傅里叶系数，离散傅里叶系数 $\widehat f$ 取平均归一化。

对 $z\in Z_D$，存在整数 $h$ 使 $\|h/D+z\beta\|\le N^{-1+2\varepsilon}$。若两个这样的 $h$ 模 $D/R$ 相同，相减后乘 $R$，由 (1) 得两个 $z$ 必相同。因此 $|Z_D|\le D/R$。同样，$\mathcal R_D$ 对应的奇数 $h=aD/N$ 模 $D/R$ 两两不同，因为同一个 $z$ 对应的这些 $h$ 在模 $D$ 下的间距至少为 $D/R$ 才可能同余。

当 $y\le0.75$，在 (2) 中用[旋转筛引理](angle-sieve.md)，第一项求和至多为 $O((B/H)(D/R)^\delta)$。再对第二项使用[低位平方平均式 (1)](cosets.md)，取 $\omega=0.09$。令
$$
 a_*=(1-\omega)/2,\quad
 q_*=(\alpha-0.32875)a_*+\alpha\omega/2,\qquad
 s_*=\max(a_*,a_*+\omega-2\cdot0.1202(a_*-\omega)).
$$
所得上界 $\prec N^J$，其中
$$
 J=4\varepsilon+(y-p)\delta+\max(y-p,s_* y)-2 q_* y<-0.013
$$
在 $p\le y\le0.75$ 成立，检查两端即可。取整导致的 $O(1/n)$ 偏差由 $\prec$ 吸收。

## 二、两个共用平移的四元组

对 $y>0.75$ 置 $d=3+\log_2 D=r+b=2r+s$，则 $1\le s\le r$。这里先给出新的低位计数。沿用[加法能量估计](cube-energy.md)的记号。在模 $2^j$ 下令
$$
 E_j(A)=\#\{(x_1,x_2,x_3,x_4)\in A^4:x_1+x_2=x_3+x_4\},\quad
 A_j(c,h)=\{x\in S_j:cx+h\in S_j\}.
$$
$A_j^*(c)$ 表示 $A_j(c,0)$ 中的奇数，$c$ 也取奇数。则
$$
 \sum_h E_j(A_j(c,h))^2\le
 \sum_h E_j(A_j(1,h))^2\ll 2^{5.2643j}. \tag{3}
$$
第一个不等式可将两份四元组分别写成以 $x,x+w$ 为起点，以 $(u,v),(u',v')$ 为两对边的平行四边形。具体来说，第一份为 $x,x+u+v,x+u,x+v$，第二份同理。记 $z=(w,u,v,u',v')$，记 $P(z)$ 为使这八项均在 $S_j$ 的 $x$ 数。因为对给定 $x$，$cx+h$ 随 $h$ 遍历全部剩余类，左端为 $\sum_z P(z)P(cz)$。乘以奇数是置换，用柯西不等式即可。

第二个不等式有[整数证书](cube_second.py)。在一份四元组中写第四个字为 $x_1+x_2-x_3$，给定平移的一位 $\eta$ 后，每步自由选前三个字的当前位。记录加减的进位、四个字各自加 $h$ 的进位以及八个字在已读部分末端的连续 $1$ 个数。遇到 $111$ 就去掉。允许交换等式同一边的两个字，也可以将两边对换并将加减进位取反。这些对称不改变计数，因为给定四个当前位和原进位后，合法的位组合恰满足一个奇偶条件，新的加减进位为带进位的差除以二。这样得到 $334$ 个状态。令 $T_\eta$ 为对应转移矩阵，记
$$
 \mathcal T(V)=T_0VT_0^{\mathsf T}+T_1VT_1^{\mathsf T}.
$$
两份四元组共用同一平移，故 (3) 中间一项就是 $\mathcal T^j(\mathbf1)$ 的双初态项，$\mathbf1$ 为全一矩阵。程序逐项验证
$$
 1000\mathcal T^{17}(\mathbf1)\le38432\mathcal T^{16}(\mathbf1),\qquad
 38.432<2^{5.2643}.
$$
非负性给出 (3)。程序还将前五步与从整数集合直接枚举的结果逐项比较。

取 $c$ 模 $2^r$ 均匀遍历奇数，则
$$
 \mathbb E_c E_r(A_r^*(c))^2\prec 2^{(5.2643-1)r}. \tag{4}
$$
为此，按[逐段提升的证明](cube-energy.md)从 $k$ 位升到 $k+j$ 位，$1\le j\le k$。固定低 $k$ 位的 $c_0$ 与两份合法四元组。写 $c=c_0+2^k t$。每个低段 $x_i$ 的高段都要属于 $A_j(c_0,h_i)$，其中
$$
 h_i=\lfloor c_0 x_i/2^k\rfloor+t x_i\bmod 2^j .
$$
忽略跨段禁字，带进位的四元加法约束的解数不超过四个集合各自能量的几何平均，这是用加法特征展开并用四次 Hölder 不等式。两份相乘得到八个因子各取 $1/4$ 次幂。由于各 $x_i$ 为奇数，每个 $h_i$ 单独均匀。再对 $t$ 用八次 Hölder 不等式，提升数的平均上界为
$$
 2^{-j}\sum_h E_j(A_j(c_0,h))^2.
$$
用 (3) 并从 $k=1$ 开始取 $j=\min(k,r-k)$，只需 $O(\log r)$ 次，得 (4)。

若 $c$ 仅满足模 $2^r$ 的每个值的概率 $\prec2^{-r}$，非负性仍给出 (4)。对概率 $\prec 2^{-f_0}$ 的任一事件 $\mathcal D$，$f_0\ge0$，由柯西不等式及[原能量估计](cube-energy.md)的高段部分，得
$$
 \mathbb E_c\mathbf1_\mathcal D
 \frac{E_b(A_b^*(c))}{W_s(c)^3}
 \prec
 2^{(8\alpha-5)b+2\delta s+
 \min(0.0486r,\ 0.0991r-f_0/2)} . \tag{5}
$$
确实，$(5.2643-1)/2<8\alpha-5+0.0991$ 给出第二个选项，第一个来自原估计。这里的 $W_s(c)$ 是原估计中控制高段允许选择数的傅里叶权之和。

## 三、先处理大部分乘数

对 $y>0.75$，在 (2) 中直接使用 $\sum_z|b_z|^2\ll\nu$，令 $e_0=2\varepsilon+\gamma\delta$。由[移位平均与奇数频率投影](joint573.md)第四节和[进位分组](joint603.md)第一节，只须证明
$$
 2^{e_0 n}\mathbb E_c A(c)\prec2^{-0.0002 n},\qquad
 A(c)=\left|\sum_{x\ \mathrm{odd}\bmod 2^d}
                \Phi(x)\overline{\Phi(cx)}\right|. \tag{6}
$$
这里 $\Phi(x)=2^{-\alpha d}\sum_{z\in S_d}w(z)e(zx/2^d)$，其中 $w$ 只在 $z\equiv5\bmod8$ 时可能非零，在这些点只依赖最高端连续 $1$ 的个数，且 $|w|\le1$。由 Parseval 等式，记 $B_0=\sum_{x\ \mathrm{odd}}|\Phi(x)|^2\ll2^{\delta d}$，则 $A(c)\le B_0$。

乘数 $c$ 是 $9^{t-t'}\bmod2^d$，$t,t'$ 独立均匀地取自 $[0,RB/100)$ 中的一个整数集，取值个数 $\gg R$，其 $\{\beta t\}$ 都落在一个长至多 $1/(100B)$ 的弧内。记 $\mathcal C$ 为 $c$ 的支集，$\mathcal C_l=\mathcal C^l$ 为 $l$ 个乘数的乘积集，模 $2^d$ 计算。$\mathcal C$ 对取逆封闭。所引证明不仅给出 $c$ 的每个模 $R$ 的值的概率 $\prec R^{-1}$，而且
$$
 \max_a \#\{c\in\mathcal C_l:c\equiv a\bmod R\}\prec 1,\qquad
 |\mathcal C_l|\prec R\quad (l=1,2,4).
 \tag{7}
$$
因为对应的指数直径小于 $RB$，旋转后落在长度 $O(1/B)$ 的弧内。给定指数模 $R$，对不同指数使用 (1) 就有间距下界 $B^{-1}N^{-o(1)}$，给定乘数模 $R$ 则对应至多八个这样的指数类。

先对任何满足模 $R$ 概率上界且支集的两两乘积数 $\prec R$ 的分布进行估计。这也适用于 $\mathcal C_2$ 上的均匀分布，因为 $R\prec|\mathcal C|\le|\mathcal C_2|$，且有 (7)。

沿用[有理斜率](ratios-energy.md)与[奇偶约束](joint603.md)的分组，说明如下。把奇数 $u<R$ 与 $v=cu\bmod R$ 按进位 $(cu-v)/R\bmod2^b$ 分组。若各组都只有一个点，令 $\kappa=f_0=0$。否则各组内的差均平行于同一个互素整数向量 $(a_0,b_0)$，其中两项均为奇数，$a_0>0$。令
$$
 \begin{split}
 t_0&=\min\{i\ge0:2^{d-i}\mid ca_0-b_0\},\\
 h&=\lfloor\log_2\max(|a_0|,|b_0|)\rfloor,\qquad
 \kappa=r-t_0-h,\qquad
 f_0=\max(0,(r-\max(0,4h-d+t_0))/2).
 \end{split}
$$
固定 $t_0,h$ 的乘数事件记为 $\mathcal D$，其概率 $\prec2^{-f_0}$。

本节处理单点情形以及 $4h-d+t_0>0$ 的组，即普通组。它们都有 $\kappa\le(3r-d+2f_0)/4$。对[前一种证明](joint603.md)中的 $Z_c,L_c$，保持该证明第三节的式 (5) 不变，仅在第二节式 (3) 的左端插入 $\mathbf1_\mathcal D$，并在右端用 (5) 给出的改进。具体地，
$$
 \begin{aligned}
 A(c)&\ll \sum_l Z_c(l)L_c(l),\\
 \mathbb E_c\mathbf1_\mathcal D\sum_l L_c(l)^4/W_s(c)^3
 &\prec 2^{2\delta s+\min(0.0486r,\,0.0991r-f_0/2)},\\
 \mathbb E_c\mathbf1_\mathcal D\sum_l Z_c(l)^{4/3}W_s(c)
 &\prec 2^{(2\xi-1)r+((10/3)\xi'-3\xi)\kappa},
 \qquad \xi=0.31035,\quad \xi'=0.36606 .
 \end{aligned} \tag{8}
$$
首式若有若干个边界状态，要对右侧再作固定有限和，不改变后面的估计。后两式的推导只要求 $r+1\le b\le2r$ 及本节的分布假设。

置 $F=f_0/n$。用 $4$ 和 $4/3$ 阶 Hölder 不等式以及 $(3/4)((10/3)\xi'-3\xi)<0.217$，(6) 中这一组的贡献 $\prec2^{nJ}$，其中
$$
 J=e_0+\tfrac34(2\xi-1)p+
 \tfrac14\min(0.0486p,0.0991p-F/2)
 +\tfrac{\delta}2(y-2p)
 +0.217(3p-y+2F)/4 .
$$
在 $F=0.101p$ 以前递增，此后递减。$J$ 随 $y$ 递增。代入最坏的 $F=0.101p,\ y=1$ 得 $J<-0.00023$。所有整数取整的偏差由 $\prec$ 吸收。

## 四、少数有理数的两两乘积

余下各组有 $4h-d+t_0\le0$，此时 $f_0=r/2$。先只用 $A(c)\le B_0$ 得到一个中间结论。由于 $\delta d-r/2<0$ 且普通组已由 (8) 控制，对上述两类分布均有 $\mathbb E_c A(c)\prec1$。特别地
$$
 \sum_{c\in\mathcal C_2} A(c)\prec R . \tag{9}
$$
下面只对原来的分布工作。令 $\mathcal D\subset\mathcal C$ 为一个固定 $t_0,h$ 的剩余组。由 (7) 和[有理斜率估计第二节](ratios-energy.md)，$|\mathcal D|\prec R^{1/2}$。同一有理数 $b_0/a_0$ 决定乘数模 $2^{d-t_0}$，也决定其模 $R$ 的值，故由 (7) 只有 $2^{o(n)}$ 种乘数。

存在子集 $\mathcal D'\subset\mathcal D$ 使
$$
 \sum_{\mathcal D}A(c)\prec\sum_{\mathcal D'} A(c)
$$
且其每个乘积模 $2^d$ 的有序表示数 $\prec1$。事实上，将涉及的素数独立且等概率染成红蓝两色，只保留分子素因子全红、分母素因子全蓝的分数。每个分数被保留的概率至少为 $2^{-o(n)}$，因为大小 $2^{O(n)}$ 的整数有 $o(n)$ 个不同素因子。按 $A(c)$ 加权取期望即可选定染色。对保留的数，做乘法时分子与分母之间没有约分。由约数个数的初等上界，每个有理乘积有 $2^{o(n)}$ 种表示。若几个有理乘积对应同一个模 $2^d$ 的乘积，则它们在模 $2^{d-t_0}$ 下相同。分子分母的绝对值均小于 $2^{2h+2}$，对应二维向量中任意两个不平行者的行列式绝对值至少为 $2^{d-t_0}$。由于 $4h\le d-t_0$，两向量的方向夹角正弦有一个绝对的正常数下界。这样一个剩余类中只有有界个有理乘积。结合 (7) 就得所需的重数界。

记 $m(z)$ 为 $\mathcal D'$ 的两个元素之比等于 $z\bmod2^d$ 的有序表示数。交换等式两边的因子后，商的表示数平方和等于积的表示数平方和，所以
$$
 \sum_z m(z)^2\prec|\mathcal D'|^2\prec R . \tag{10}
$$
在模 $2^d$ 的奇数上令 $U_c\Phi(x)=\Phi(cx)$，这是等距置换。给每个内积 $\langle\Phi,U_c\Phi\rangle$ 选单位相位使其转为非负数。先在向量空间中用柯西不等式，展开第二个向量和的范数平方并取绝对值，再对 $z$ 求和用柯西不等式，有
$$
 \begin{aligned}
 \left(\sum_{\mathcal D'} A(c)\right)^2
 &\le B_0\sum_{z\in\mathcal C_2} m(z) A(z)\\
 &\le B_0\left(\sum_z m(z)^2\right)^{1/2}
           \left(B_0\sum_{\mathcal C_2}A(z)\right)^{1/2}
 \prec B_0^{3/2}R .
 \end{aligned}
$$
原分布的每个点概率 $\prec R^{-1}$。故该组对 (6) 的贡献
$$
 \prec 2^{e_0 n} B_0^{3/4}R^{-1/2}
 \prec 2^{n(e_0+3\delta y/4-p/2)}\prec 2^{-0.020 n}.
$$

只有 $O(r^2)$ 个组，普通组与剩余组由此一起证明了 (6)。各个分母的相对误差平方界开方后求和，仍比 $O(N^{-\varepsilon})$ 的光滑化误差小。这就证明了定理。除[两份四元组的整数证书](cube_second.py)外，另有[有理数端点检查与小规模对照](check626.py)。
