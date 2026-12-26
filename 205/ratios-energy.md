# 保留傅里叶相位，按相同进位对应的有理数分组

本页证明[首尾同时计数](joint573.md)所用的主要估计。沿用[短区间上的进位估计](carry-energy.md)的 $S_i,V_i,\alpha,\delta$。还要用[矩阵矩估计](grid.md)的 $3/2$ 阶矩，即
$$
 \sum_{x\bmod 2^i} V_i(x)^{3/2}
 \le 2^{\xi i+o(i)},\qquad
 \xi=1-\tfrac32(\alpha-0.3815),\qquad
 4\xi-3\delta<0.652.
$$

令 $r,b$ 为整数，$d=r+b$，$R=2^r$，$Q=2^b$，满足
$$
 r+1\le b\le1.35r.
$$
以下以 $r\to\infty$ 为极限，写 $U\prec W$ 表示 $U\le2^{o(r)} W$，小阶量在所述范围内一致。设随机奇数 $c$ 的支集为模 $2^d$ 的集合 $\mathcal C$，并满足
$$
 \max_z\Pr(c\equiv z\bmod R)\prec R^{-1},
 \qquad
 |\mathcal C\mathcal C|\prec R ,
 \tag{1}
$$
第二式计算所有两两乘积模 $2^d$ 后的不同值。

给 $d$ 位整数 $z$ 取权 $w(z)$，要求它只在 $z\in S_d,\ z\equiv 5\bmod 8$ 时可能非零，此时取值只依赖于最高端连续 $1$ 的个数，且绝对值至多为 $1$。定义
$$
 \Phi(x)=2^{-\alpha d}\sum_{0\le z<2^d} w(z)e(zx/2^d),
 \qquad e(u)=\exp(2\pi\mathrm i u).
$$

**定理。** 在上述条件下，
$$
 \boxed{\displaystyle
 \mathbb E_c\left|
 \sum_{x\ \mathrm{odd}\bmod 2^d}\Phi(x)\overline{\Phi(cx)}
 \right|\prec
 2^{\delta d-r/2+0.652(3r-d)/8}.} \tag{2}
$$
这里绝对值在对 $x$ 的求和**之外**。证明的第一步必须保留相位。

## 一、分离两个位段

写 $x=u+R y$，$0\le u<R$ 为奇数，$0\le y<Q$。令 $v=cu\bmod R$，$p_c(u)=(cu-v)/R$。则 $cx=v+R(cy+p_c(u))$。将 $\Phi$ 中的 $z$ 分为低 $b$ 位和高 $r$ 位，固定二进制字自动机经过的有限多个交界状态。若低段数值为 $i$，高段数值为 $j$，则
$$
 e(zx/2^d)=e(ju/R)e\left(i(y+u/R)/Q\right).
$$
对 $cx$ 一侧也作同样处理。固定状态后，高段的归一化和的模由 $V_r(u),V_r(v)$ 控制。对低段，先对所有 $y$ 求和，利用正交性只留下 $i\equiv c i'\bmod Q$ 的项。

因此，定理左边至多是有限个下面这样的量的常数倍：
$$
 \mathbb E_c\sum_{p\bmod Q} Z_c(p)\,L_c(p),\qquad
 Z_c(p)=\sum_{\substack{u\ \mathrm{odd}\bmod R\\p_c(u)\equiv p\bmod Q}}
 V_r(u)V_r(v),
 \tag{3}
$$
其中 $u,v$ 取标准非负代表，$\mathcal A,\mathcal B\subset S_b$ 为两个固定的合法低段集，
$$
 L_c(p)=\sup_{0\le s,t\le1}
 \left| Q^{1-2\alpha}
 \sum_{\substack{i\in\mathcal A,\, i'\in\mathcal B\\i\equiv c i'\bmod Q}}
 e\left(\frac{is-i't-i'p}{Q}\right)\right|.
$$
把上确界换成在 $0,0$ 处的值、两条边上的一阶导数积分、以及矩形内的混合导数积分之和，来自微积分基本定理。求模、平方后用柯西不等式。每次求导只给系数乘以模长至多 $2\pi$ 的因子，而每个 $i'$ 至多对应一个 $i$，所以对 $p$ 用 Parseval 得
$$
 \sum_{p\bmod Q} L_c(p)^2\ll Q^{3-4\alpha} M_b(c),
 \qquad M_b(c)=\#\{i'\in S_b:ci'\bmod Q\in S_b\}.
$$
这里完整保留了求和而非平均中的因子 $Q$。对任一概率至多为 $2^{-f+o(r)}$ 的事件 $\mathcal D$，由[进位估计的式 (10)](carry-energy.md) 得到
$$
 \mathbb E_c\mathbf1_{\mathcal D}\sum_p L_c(p)^2
 \prec 2^{2\delta b-f/3}. \tag{4}
$$

## 二、相同进位确定一个有理斜率

对 (3) 的每个 $c,p$，考虑 $Z_c(p)$ 中的所有点 $(u,v)$，有
$$
 cu-v\equiv R p\pmod{RQ},\qquad 0\le u,v<R .
$$
如果对某个固定 $c$，每个 $p$ 都至多有一个点，则称其为单点情形。否则，取任意一对同属一个 $p$ 的不同点之差 $(a',b')$，有
$$
 ca'\equiv b'\pmod{RQ},\qquad 0<|a'|,|b'|<R.
$$
任意两个这样的差向量（可以来自不同 $p$）的行列式被 $RQ$ 整除，绝对值却严格小于 $2R^2\le RQ$。故所有差向量共线。令 $(a_0,b_0)$ 为该方向的互素整数向量，$a_0>0$。因 $c$ 为奇数，$\nu_2(a')=\nu_2(b')$，所以 $a_0,b_0$ 均为奇数。定义
$$
 t=\min\{i\ge0:2^{d-i}\mid ca_0-b_0\},\qquad
 2^h\le\max(|a_0|,|b_0|)<2^{h+1},\qquad
 \kappa=r-t-h .
$$
所有差向量都是 $2^t(a_0,b_0)$ 的整数倍，故 $\kappa\ge1$。按相同的 $t,h$ 将这些 $c$ 分组，只有 $O(r^2)$ 组。每组满足
$$
 \Pr(c\text{ 在此组})\prec2^{-f},\qquad
 f=\max\left(0,\ \frac{r-\max(0,4h-d+t)}2\right). \tag{5}
$$

下面证明 (5)。由于 $d-t\ge r$，每个既约有理数 $b_0/a_0$ 决定 $c\bmod R$，所以只需计数不同的这些有理数。设有 $M$ 个。它们两两乘积至少有 $M^2 2^{-o(r)}$ 个不同值。为看出这一点，给出现的各素数独立等概率涂成红蓝两色，保留分子仅含红素数、分母仅含蓝素数的分数。每个大小 $2^{O(r)}$ 的非零整数有 $o(r)$ 个不同素因子，因为含 $k$ 个不同素因子时绝对值至少为 $k!$。由期望，某个染色保留至少 $M2^{-o(r)}$ 个分数。保留分数的乘积不再有交叉约分，所以对给定乘积，可能的有序对数至多是其分子和分母的约数个数之积的两倍。该数为 $2^{o(r)}$。例如对每个固定 $\varepsilon>0$，素数 $p\ge2^{1/\varepsilon}$ 时有 $j+1\le p^{\varepsilon j}$，有限多个小素数各补一个常数即可。

另一方面，每个乘积模 $2^{d-t}$ 都来自 $\mathcal C\mathcal C$，只有 $\prec R$ 个剩余类。在一个剩余类中，将每个既约乘积写为坐标为分母、分子的整数向量，坐标绝对值均小于 $2^{2h+2}$。两个不同向量的行列式非零且被 $2^{d-t}$ 整除。因此它们的方向夹角至少为常数倍的 $2^{d-t-4h}$，这是由行列式等于两向量长度乘积乘以夹角正弦得到的。分母取正，方向落在一个半圆内，故每类至多有 $O(1+2^{4h-d+t})$ 个乘积。两界合并得 $M^2\prec R(1+2^{4h-d+t})$，再用 (1) 第一式即得 (5)。

## 三、用三段互不重叠的比特估计同一进位的权

单点情形下，对 (3) 中第一因子的平方求和并平均，至多为
$$
 \prec R^{-1}\left(\sum_u V_r(u)^2\right)^2\prec R^{2\delta-1}. \tag{6}
$$
这是因为每个奇数 $u$ 及对应的 $v$ 决定唯一的 $c\bmod R$。

对第二节的一个分组 $\mathcal D$，暂设 $1\le\kappa\le h$。将证明
$$
 \mathbb E_c\mathbf1_{\mathcal D}\sum_p Z_c(p)^2
 \prec 2^{(2\delta-1)r+0.652\kappa}. \tag{7}
$$
在同一个 $c,p$ 中，各点沿步长 $2^t(a_0,b_0)$ 的整数倍移动，标号之差严格小于 $2^\kappa$。选出下面三个各有 $\kappa$ 位的字块。

* 在 $u$ 和 $v$ 中各取 $[t,t+\kappa)$ 的位。
* 在 $|a_0|,|b_0|$ 中较大者对应的那个坐标上，取最高的 $[r-\kappa,r)$ 位，相等时任选一个。

这里位号从 $0$ 开始。因为 $\kappa\le h$，同一个坐标上的两块互不相交。在这个点集内，每一块的值都不重复。对于第一种块，这是由于除去 $2^t$ 后步长为奇数。对于第二种块，这是因为相邻可取坐标之差至少为 $2^{t+h}=2^{r-\kappa}$。

按这些块分段。[分段性质](carry-energy.md)给出 $V_r(u)V_r(v)\le X(u,v)Y(u,v)$，其中 $X$ 是上述三段 $V_\kappa$ 的乘积，$Y$ 是其余各段相应权的乘积。于是
$$
 Z_c(p)^2\le
 \left(\sum X^{1/2}\right)\left(\sum X^{3/2}Y^2\right).
$$
第一因子对三段用 Hölder 不等式及每块值不重复的性质，至多为 $2^{\xi\kappa+o(r)}$。对第二因子向所有 $p$ 求和并取 $c$ 的期望。给定奇数 $u,v$ 已经确定了 $c\bmod R$，分出第三块在 $u$ 或 $v$ 中这两种情况后，可以放宽到所有 $u,v$ 独立取值。用 (1) 第一式及各段矩估计，得到上界
$$
 \prec R^{-1}2^{3\xi\kappa+\delta(2r-3\kappa)}.
$$
因 $4\xi-3\delta<0.652$，两因子相乘证明了 (7)。

## 四、合并

对 (3) 中的单点情形，由 (4)、(6) 和柯西不等式得到上界 $\prec2^{\delta d-r/2}$。对有相同进位的分组，若 $4h-d+t\le0$，则 (5) 给出 $f=r/2$。此时对每个 $c$ 直接在原式中使用柯西不等式和 $\sum_x|\Phi(x)|^2\ll2^{\delta d}$，也得到相同的上界。这一情形包括全部 $\kappa>h$ 的分组，因为 $4h+t<r+2h<2r<d$。

余下各组用 (4)、(7) 及柯西不等式，至多贡献
$$
 \prec 2^{\delta d-r/2+(0.652\kappa-f/3)/2}.
$$
由 $h=r-t-\kappa$ 及 (5)，有 $4\kappa\le3r-d+2f-3t$。因 $0.652/2<1/3$，得到
$$
 0.652\kappa-f/3\le0.652(3r-d)/4 .
$$
这里 $3r-d>0$。共 $O(r^2)$ 组，求和即得 (2)。
