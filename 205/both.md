# 补充估计　同时限制最高位和最低位

这部分使用一项较新的外部定理。[所用命题和外部核查范围](logangles.md)单独列出。即使使用它，所得也仅是解的个数上界。

记 $E=\{m\ge1:(205\cdot3^m)_2\text{ 不含 }111\}$。沿用[平方根分支估计](tree.md)中的常数 $\alpha,\delta,R,r,g,\kappa$，令
$$
 c=2\alpha-1-g+\kappa=0.4621420698\ldots,\qquad
 \beta=\log_2 9.
$$
写 $\|x\|$ 表示 $x$ 到最近整数的距离。使用的前提为
$$
 \|2^j q\beta\|\gg_\varepsilon |q|^{-1}(2^j |q|)^{-\varepsilon}
 \qquad(j\ge0,\quad q\in\mathbb Z\setminus\{0\},\quad \varepsilon>0).
 \tag{A}
$$

**推论。** 在 (A) 下，任意 $N$ 个连续正整数组成的区间 $I$ 都满足
$$
 |E\cap I|\ll_\varepsilon N^{\alpha-\delta c/(2-\alpha)+\varepsilon},
 \qquad \alpha-\delta c/(2-\alpha)=0.8293169666\ldots .
$$

## 外部前提的来源

(A) 可由 2026 年 12 月公布的曲线周期系数子空间定理的整数向量版本推出，见[作者列出的定理范围](https://github.com/openai/math/blob/main/lean/docs/382.md#scope)和[比较器所用的形式化命题](https://github.com/openai/math/blob/main/lean/ComparatorChallenges/CurvePeriodSubspace.lean)。比较器命题文件用于陈述目标，不能用该文件本身替代证明。独立的[检查记录](https://math.mit.edu/~drew/leopoldt/)现已列出。这里将用到该结果的推论单列，以便区分不同的外部依赖。

具体地，$\log 2,\log 9$ 是曲线 $\mathbb G_m$ 上 $dt/t$ 沿代数端点之间路径的积分，其比值 $\beta$ 属于相应的域。它是无理数，否则有正整数 $a,b$ 满足 $9^a=2^b$。在无穷处取两个线性形式 $X$ 和 $\beta X-Y$，在素数 $2$ 处取 $X,Y$。令 $X=2^j q>0$，$Y$ 为 $\beta X$ 的最近整数。各处绝对值之积至多为 $q\|2^j q\beta\|$，向量的大小与 $X$ 同阶。若 (A) 失效，则对某个 $\varepsilon>0$ 存在无穷多个大小趋于无穷的反例，它们满足上述定理中以 $\varepsilon/2$ 为参数的小乘积条件，从而落在有限条有理直线上。这与 $Y/X\to\beta$ 无理矛盾。负数 $q$ 按对称性处理。

在另一道关于二的幂缺少某个三进制数字的问题中，Ullberg 的[研究稿](https://aixiv.online/html/2612.01664v1)也结合了首尾数位和三角核。下面给出本题所需的求和证明。

## 最高位的限制

令 $H=2^h$。设 $X_m=205\cdot3^m$，则最高 $h$ 个有效数字（必要时在右侧补零）由 $x=\{\log_2 X_m\}$ 决定。其数值为 $\lfloor 2^{h-1}2^x\rfloor$。每个允许值在 $[0,1)$ 上对应长度至多 $3/H$ 的区间，共 $O(H^\alpha)$ 个区间。以长为 $1/H$ 的网格区间覆盖它们，保留所有遇到的格子。将格子编号组成集合 $J$，则 $|J|\ll H^\alpha$。

取 $e(x)=\exp(2\pi\mathrm ix)$，$F_D(x)=D^{-1}|\sum_{j=0}^{D-1}e(jx)|^2$。最高位符合要求时，非负多项式
$$
 G(x)=H^{-1}\sum_{j\in J} F_H((x-(j+1/2)/H))
 =\sum_{|z|<H} b_z e(zx)
$$
至少为 $4/\pi^2$，因为至少有一个自变量模 $1$ 到零的距离至多为 $1/(2H)$。逐项估计及离散正交性分别给出
$$
 \sup_z |b_z|\ll H^{-\delta},\qquad
 \sum_z |b_z|^2\ll H^{-\delta}. \tag{2}
$$

## 最低位的限制

奇数指数排除后，按顺序记剩余的偶数为 $m_0+2i$。取 $M=2^k$ 为满足 $M^2\ge8N$ 的最小二次幂，$P=M/8$。只须对足够大的 $N$ 证明。写 $i=a_0+Pj$，$0\le a_0<P$，则 $0\le j<M$。由[低位窗口的表示](suffix.md)，低 $2k$ 位满足要求的必要条件为
$$
 a=X_{m_0+2a_0}\bmod M\in S_k,\qquad
 d_a+C_0aj\bmod M\in V_a .
$$
$a$ 两两不同，均为奇数，$C_0$ 是固定的奇数，$V_a$ 为三个允许的高半段集合之一。此时 $\log_2 X_m$ 关于 $j$ 的斜率为 $P\beta$。

将 $j$ 的区间用 $2\max(1-|j-M/2|/M,0)$ 控制。对 $V_a$ 用离散傅里叶展开，对最高位用 $G$，然后求和 $j$。对固定的 $V$，取绝对值后得到的上界为常数乘
$$
 \frac1M\sum_{|z|<H}|b_z|
 \sum_{l=0}^{M-1}|\widehat V(l)|
 \sum_{a\in S_k,\ a\text{ 奇}} F_M(l C_0a/M+zP\beta).
 \tag{3}
$$
将 $l/M$ 约成 $l'/Q$，$Q=2^{k-s}$。对 $l=0$ 取 $Q=1$。若 $Q>1$，则 $l'$ 为奇数。固定一个奇数剩余类 $u\bmod Q$，考虑 $l'C_0a\equiv u\pmod Q$。给定 $a\bmod Q$，高 $s$ 位至多有 $O(\lambda^s)$ 种取法。对 $a\bmod Q$ 的低位逐个提升时，$l'\equiv u(C_0 a)^{-1}$ 保持从低位起的共同位数。因而与[带限制的平方根选择](tree.md)相同，先取 $s$ 个零位，再沿受限的 $\log_2 Q$ 层求和，得到
$$
 \sum_{\substack{l,\ a\text{ 如上}\\l'C_0a\equiv u\bmod Q}} |\widehat V(l)|
 \ll \lambda^{2s} Q^{1+g-\kappa}=M^{2\alpha}Q^{-c}.
$$
限制第一位必须是奇数只会缩小求和范围。$Q=1$ 时用平凡估计也成立。

令 $\Phi(t)=(1+|t|)^{-2}$。几何级数的估计给出
$$
 \sum_{u\bmod Q}F_M(u/Q+zP\beta)
 \ll M\Phi\left((M/Q)\|QzP\beta\|\right).
$$
事实上，取到最近格点的一项由右端控制，其他各项总和为 $O(M(Q/M)^2)$。于是 (3) 至多为常数乘
$$
 M^{2\alpha}\sum_{Q\mid M}Q^{-c}\sum_{|z|<H}
 |b_z|\Phi\left((M/Q)\|QzP\beta\|\right). \tag{4}
$$

## 分离最高位的频率

取 $H\le N$。由 (A)，$|z|<H$ 时 $QzP\beta$ 模 $1$ 的各点两两相距至少 $\gg_\varepsilon H^{-1}N^{-\varepsilon}$，因为 $QP$ 为二次幂，且可在 (A) 中把参数取小。$z=0$ 用 (2) 中的逐项估计。其余点按离零的距离分组，$\Phi^2$ 的总和至多为 $O_\varepsilon(N^\varepsilon H Q/M)$，这是将递减函数 $(1+t)^{-4}$ 的和与积分比较所得。用柯西不等式及 (2) 的平方和估计，(4) 内层至多为
$$
 O_\varepsilon\left(H^{-\delta}+N^\varepsilon H^{\alpha/2}(Q/M)^{1/2}\right).
$$
因 $0<c<1/2$，两个关于二次幂 $Q$ 的几何级数分别由两端控制。故
$$
 |E\cap I|\ll_\varepsilon N^\varepsilon M^{2\alpha}
 \left(H^{-\delta}+H^{\alpha/2}M^{-c}\right).
$$
取 $H\asymp M^{c/(1-\alpha/2)}$ 为二次幂，代入 $M\asymp\sqrt N$ 即得推论。
