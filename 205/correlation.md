# 中间段差值的相关性估计

本页给出[单个指数计数的加强](long.md)所需的一个引理。它保留中间段两份副本的差值，以及这个差值与两个频率的同余关系。使用的数值常数由 [correlation.py](correlation.py) 的整数运算核对。文中的 $P(w)$ 表示每次可不同的固定多项式因子。

沿用[矩估计](grid.md)和[七段估计](seven.md)中的 $S_w,H_w,B_w$。特别地 $S_w$ 为无 $111$ 的 $w$ 位数集，可以补前导零。记 $\lambda>1$ 满足 $\lambda^3=\lambda^2+\lambda+1$，$\alpha=\log_2\lambda$，$\delta=1-\alpha$。记 $e(y)=\exp(2\pi\mathrm i y)$。本页常数为
$$
 g=0.32875,\qquad \zeta=0.2962,\qquad \eta=0.0074,\qquad \sigma=0.1013 .
$$
用 $g$ 表示 $B$ 的一阶矩指数，用 $\zeta$ 表示按一个保持最低共同位数的置换加上 $S$ 的限制后的一阶矩指数，见[七段估计第一节](seven.md)。

## 一、引理的陈述

设 $w\ge1$，$W=2^w$。令 $\mathcal B$ 是读入 $w$ 位时有指定初末状态的无 $111$ 字集。定义
$$
 K_\Delta(v)=\sum_{b',b'+\Delta\in\mathcal B}e(vb'/W).
$$
这里 $\Delta$ 是通常的整数差。令 $u$ 在模 $W$ 的奇数中均匀取值，固定 $0\le\beta<w$，令 $n=w-\beta$，$t$ 在模 $2^n$ 的奇数中独立均匀取值，$v=2^\beta t$。写
$$
 \mathcal R(u,v)=
 \sum_{\substack{a_0\in S_{w+1}\ \mathrm{odd},\ |\Delta|<W\\
                  \Delta\equiv -v a_0/u\bmod W}}
 |K_\Delta(v)|^2,\qquad p=\max(0,\lfloor w/2\rfloor-\beta).
$$
**引理。** 有
$$
 \mathbb E_{u,t} B_w(u) H_w(v)\sqrt{\mathcal R(u,v)}
 \ll P(w) W^{(g+\zeta)/2+3\alpha/2}
 2^{(\alpha+(g-\zeta)/2)\beta-\eta n-\sigma p/2}. \tag{1}
$$
这里 $H_w(v)$ 使用整数频率，不需要对它在长度一的区间取上确界。与[七段估计第六节](seven.md)相比，额外的因子是 $2^{-\eta n-\sigma p/2}$。两项改进分别来自正权函数和对奇数比值的分布估计。

## 二、正权函数和两个有限转移

令
$$
 \omega(z)=1+(z+z^{-1})/20,\qquad
 \Omega_j(t)=\prod_{i=1}^j\omega(e(t/2^i)).
$$
在单位圆上 $\omega$ 介于 $0.9$ 和 $1.1$ 之间。用 [correlation.py](correlation.py) 的三行矩阵系数，按[矩估计](grid.md)的式 (3) 验证加权二次型不等式，常数为 $R_0=1.72981$。程序通过顺序主子式在整个圆上的正性验证此式。和该页相同，逐次取条件期望得到
$$
 \mathbb E_{t\bmod 2^j} H_j(t)^2/\Omega_j(t)\ll R_0^j. \tag{2}
$$
此外，展开乘积得
$$
 \Omega_j(t)=\sum_{\epsilon\in\{-1,0,1\}^j} 20^{-\#\{i:\epsilon_i\ne0\}}
 e\left(t\sum_{i=0}^{j-1}\epsilon_i2^i/2^j\right).
$$
记相应的权为 $w(\epsilon)$、带符号的和为 $E(\epsilon)$。

下面对 $j$ 位的四个字 $a,b,c,d$ 和一个给定的 $j$ 位字 $h$ 计数。要求
$$
 d+h\equiv a,\quad c+h\equiv b,\qquad
 c-d+E(\epsilon)+\xi\equiv0\pmod{2^j},\qquad \xi\in\{-1,0,1\}. \tag{3}
$$
四个字分别属于 $S_j$，按 $w(\epsilon)$ 计权，所得为 $R_j(h;\xi)$。

从最低位到最高位，记录四个字末尾的连续 $1$ 数及三个同余的进位。前两个进位为 $0,1$，第三个为 $-1,0,1$。初始四个状态与前两个进位为零，第三个进位为 $\xi$。固定 $h$ 当前位为 $i=0,1$ 时，逐一选择 $c,d$ 当前位和 $\epsilon$ 当前位，前两个加法就确定了 $a,b$ 当前位，第三个和必须是偶数，再除以 $2$ 给出新进位。用 $T_i$ 表示这一非负加权转移矩阵，遇到三个 $1$ 的转移删去。

三个初态共能到达 $196$ 个状态。对 $T=T_0+T_1$、$D=T_0\otimes T_0+T_1\otimes T_1$，程序通过逐项比较验证
$$
 T^{19}\mathbf1\le Q T^{18}\mathbf1,\qquad
 D^{17}\mathbf1\le Q_2 D^{16}\mathbf1,\qquad Q=3.56024,\quad Q_2=6.363.
$$
第二个转移要求两个副本使用相同的 $h$，其余选择独立。乘以更高次的非负矩阵保持不等式，因此
$$
 \sum_{h\bmod 2^j}R_j(h;\xi)\ll Q^j,\qquad
 \sum_{h\bmod 2^j}R_j(h;\xi)^2\ll Q_2^j. \tag{4}
$$
还有一个不带 $\epsilon$ 的计数。仅要求 $a-b+c-d$ 加上一个给定进位后为 $0\bmod 2^j$，其计数为 $O(5.736^j)$，允许初始进位为 $0,\pm1$。见 [energy.py](energy.py)，适当交换四个字的次序即可。

## 三、奇数比值的分布

定义一个非负测度 $\mu$，其作用在模 $2^n$ 的奇数 $h$ 上。
$$
 \mu(h)=\mathbb E_t\Omega_n(t)
     \sum_{\substack{|\Delta|<W\\\Delta\equiv 2^\beta th\bmod W}}
              |K_\Delta(2^\beta t)|^2 .
$$
记 $\mu_p$ 是按 $h\bmod 2^p$ 合并后的测度。我们要用的两个界是
$$
 \sum_h\mu(h)\ll Q^n\lambda^{2\beta},\qquad
 \left(\sum_{h\bmod 2^p}\mu_p(h)^2\right)^{1/2}
 \ll Q^n\lambda^{2\beta}(Q_2^{1/2}/Q)^p. \tag{5}
$$
这里 $p=0$ 时模 $1$ 只有一个值。下面分开证明。

**总质量。** 放宽成所有 $2^\beta\mid\Delta$，将 $t$ 的平均扩到模 $2^n$ 全部值，代价至多为因子 $2$。展开平方和正权，用正交性后，要求
$$
 a-d=b-c=\Delta,\quad a\equiv d,\ b\equiv c\pmod{2^\beta},
 \qquad c-d+E(\epsilon)\equiv0\pmod{2^n}. \tag{6}
$$
这里 $a,b,c,d\in\mathcal B$，展开平方时 $c,d$ 是两份求和中的下标 $b'$。设 $s=\min(n,\beta)$。最低 $s$ 位，给定 $c$ 和 $\epsilon$ 后 $d$ 被确定，且 $a=d,b=c$（均指这 $s$ 位），所以费用至多 $O((1.1\lambda)^s)$。

若 $\beta\le n$，随后 $n-\beta$ 位用 (4) 第一项。两个差低位都为零，故在这段上要求两差模 $2^{n-\beta}$ 相等，第三个进位从低位传来。若 $\beta>n$，随后 $\beta-n$ 位仅有 $a=d,b=c$ 的限制，费用 $O(\lambda^{2(\beta-n)})$。最后仍剩 $s$ 位，要求 $a-b+c-d$ 带进位后为零，费用 $O(5.736^s)$。在各段允许任意终态、重新从零开始计连续 $1$ 的数目只会放宽限制。由
$$
 1.1\cdot5.736 < \lambda Q
$$
即得总质量的估计。

**平方和。** 只需考虑 $p>0$。令 $H=\beta+p$，$L=w-H=n-p$，则 $L=H$ 或 $H+1$。固定奇数 $t_0\bmod 2^p$，写 $t=t_0+2^p t_1$，$t_1$ 遍历模 $2^L$ 的全部值。约束变为
$$
 a-d=b-c=\Delta,\qquad \Delta\equiv 2^\beta t_0 h\bmod2^H. \tag{7}
$$
展开
$\Omega_n(t)=\Omega_p(t_0)\Omega_L(t_1+t_0/2^p)$
中的后半部分，对 $t_1$ 取平均，得到
$$
 c-d+E(\epsilon)\equiv0\bmod 2^L,\qquad
 e\left(\frac{t_0}{2^p}\frac{c-d+E(\epsilon)}{2^L}\right) \tag{8}
$$
作为限制和剩余的相位，其中 $\epsilon$ 长为 $L$。

先看低 $L$ 位。与总质量证明相同，最低 $\beta$ 位的总权至多 $O((1.1\lambda)^\beta)$。此后 $p$ 位恰有 (3) 型的限制，指定的差为 $t_0h\bmod2^p$，最后可能多一位，只产生常数。为了消除第三个进位 $\xi$ 对较低位选择的依赖，可将三种计数相加。因乘以 $t_0$ 是置换，用 (4) 第二项可知，低 $L$ 位所有选择的权重之和作为 $h$ 的函数，其未归一化二范数至多为
$$
 O\big((1.1\lambda)^\beta Q_2^{p/2}\big). \tag{9}
$$

对每一种低位选择，记剩余高 $H$ 位为 $a',b',c',d'$。由 (7) 两个高位差 $a'-d',b'-c'$ 只相差一个已定的进位，(8) 中的相位除去一个常数后为 $e(t_0(c'-d')/2^p)$。把两个高位差当作下标，分别对 $(a',d')$ 和 $(b',c')$ 求和，再对下标用柯西不等式，所得绝对值至多为下列有限多种量的和。
$$
 J(t_0)=\sum_j
 \left|\sum_{\substack{d'\in B_1\\d'+j\in B_2}}e(t_0 d'/2^p)\right|^2 .
$$
集合 $B_1,B_2$ 是高 $H$ 位上指定初末状态的合法字集，可能的状态数与参数无关。这里两个下标之间的平移不改变平方和。故此上界已与低位选择和 $h$ 无关。

现在 $\mathbb E_{t_0}\Omega_p(t_0)J(t_0)\ll Q^p 5.736^\beta$。这是因为可把非负平均扩到全部 $t_0$，再展开并用正交性。高 $H$ 位中的前 $p$ 位用 (4) 第一项，最后 $\beta$ 位用带进位的四字计数即可。对 (9) 使用二范数的三角不等式，将各 $t_0$ 按这个权重合并，得到
$$
 \|\mu_p\|_2\ll (1.1\lambda\cdot5.736)^\beta Q^p Q_2^{p/2}
 \le \lambda^{2\beta}Q^n(Q_2^{1/2}/Q)^p.
$$
最后一步用 $n\ge 2p$ 和 $n=2p+\beta$ 或 $2p+\beta+1$。这就证明了 (5)。

## 四、控制两个带乘数的限制

本节设 $p\ge1$，$M=2^p$。对模 $M$ 的奇数乘法群中的 $h$ 定义
$$
 F(h)=\mathbb E_{u\ \mathrm{odd}} B_p(u)\mathbf{1}_{hu\bmod M\in S_p},
 \qquad
 G(h)=\max_c\mathbb E_{u\bmod M} B_p(u)\mathbf{1}_{hu+c\bmod M\in S_p}.
$$
由带限制的一阶矩，$F,G\ll P(p)M^\zeta$。以下范数用群上的归一化均匀平均。令
$u_*=g-\delta,\ v_*=g-\delta/2$。我们证明
$$
 \|FG\|_2\ll P(p) M^{u_*+v_*+0.0119}. \tag{10}
$$

**用加法特征估计 $G$。** 将合法字指示函数作离散傅里叶展开，平移 $c$ 只带来模为一的因子。记
$$
 A(a)=\sum_{x\in S_p} e(ax/M),\qquad L(a)=M^{-1}\sum_{0\le y<M} B_p(y)e(ay/M).
$$
于是 $G(h)\le M^{-1}\sum_a |A(a)||L(-ha)|$。
按 $a/M$ 约分后分母 $D=2^j$ 分组。$j\ge1$ 时 $a=(M/D)b$，$b$ 为模 $D$ 的奇数。把矩阵乘积分段，一阶矩给出
$$
 \sum_b |A((M/D)b)|\ll P(p)(M/D)^\alpha D^{1+g}.
$$
对固定的 $a$，$L(-ha)$ 在 $h$ 上的二范数至多为
$$
 P(p)(M/D)^g D^{\alpha/2-1/2}.
$$
事实上，先对 $y$ 的高 $p-j$ 位取平均，所得在低 $j$ 位 $y_0$ 的函数由 $P(p)(M/D)^g B_j(y_0)$ 控制。再将 $-hb$ 从奇数放大到所有模 $D$ 的频率，用 Parseval 恒等式即得。两界相乘再除以 $M$，得到 $P(p)M^{u_*}D^{\delta/2}$。零频率由 $O(P(p)M^{u_*})$ 控制，故
$$
 \|G\|_2\ll P(p)M^{v_*}. \tag{11}
$$

**用乘法特征估计 $F$。** 令 $F_j$ 为固定 $h\bmod 2^j$ 后 $F$ 的条件平均，$F_0$ 为常数平均。由按位分段和带限制的一阶矩，
$$
 \|F_j\|_\infty\ll P(p) M^{u_*}2^{(\zeta-u_*)j}. \tag{12}
$$
因为低 $j$ 位必须通过带乘数限制，高 $p-j$ 位的 $B$ 用一阶矩，且固定奇数 $u$ 时，$hu$ 的高位在取平均时均匀分布，合法比例为 $O(2^{-\delta(p-j)})$。$j=0$ 时 $hu$ 在奇数中均匀分布，结论相同。

还有
$$
 \|F_j-F_{j-1}\|_2\ll P(p) M^{u_*}2^{-0.1202j}
 \qquad(1\le j\le p). \tag{13}
$$
有限交换群的特征为一组正交基，$F_j-F_{j-1}$ 只保留最小模数为 $D=2^j$ 的乘法特征。$F$ 是群上的相关，故每个归一化傅里叶系数的模等于 $B_p$ 与 $\mathbf1_{S_p}$ 在该特征的系数模之积。在所有模数整除 $D$ 的特征上，$B_p$ 的系数平方和开根号至多为
$P(p)(M/D)^g D^{\alpha/2}$，理由是先平均掉高位再用 Parseval 恒等式。

对最小模数为 $D$ 的乘法特征 $\chi$，合法字指示函数的单个系数模至多为
$$
 P(p) M^{-\delta}D^{-\alpha+(1+\zeta)/2}. \tag{14}
$$
为验证它，可设 $j\ge3$。先对最高 $p-j$ 位求和，其补法数至多 $O((M/D)^\alpha)$，只依赖读完 $j$ 位后的状态。设 $s=\lfloor j/2\rfloor$，将低 $j$ 位写为 $a+2^{j-s}b$。两个段交界处的状态也可固定。因 $2(j-s)\ge j$，存在奇数 $c$ 使
$$
 \chi(a+2^{j-s}b)=\chi(a)e(ca^{-1}b/2^s).
$$
这是因为 $1+2^{j-s}t$ 在乘法下对应于 $t$ 的加法，且 $\chi$ 在 $1+2^{j-1}$ 处非平凡。对 $b$ 求和的模至多为 $H_s(ca^{-1})$。在 $a$ 为合法奇数的限制下，对 $a$ 求和只需 $P(p)2^{(1+\zeta)s}$，因为奇数上的 $a\mapsto ca^{-1}$ 保持最低共同位数，可在偶数上取恒等映射扩为置换。$a$ 至多多一位，最后按群大小归一化即可得 (14)。

将这些估计相乘，由 $\alpha-(1+\zeta)/2-(\alpha/2-g)>0.1202$ 得到 (13)。取 $j_0=\lfloor0.134p\rfloor$。对 $F_{j_0}G$ 用 (12)、(11)，对 $(F-F_{j_0})G$ 用 (13) 求和与 $G$ 的上确界，所得相对于 $M^{u_*+v_*}$ 的两个指数分别为
$$
 0.134(\zeta-u_*),\qquad \zeta-v_*-0.134\cdot0.1202 .
$$
均小于 $0.0119$，从而有 (10)。

## 五、结合估计

对于 $p>0$，由 (5)、(10) 及柯西不等式，
$$
 \begin{aligned}
 \sum_{h\bmod 2^p}\mu_p(h)F(-h)G(-h)
 &\ll P(w) Q^n\lambda^{2\beta}
    (2Q_2/Q^2)^{p/2} M^{u_*+v_*+0.0119}\\
 &\ll P(w) Q^n\lambda^{2\beta} M^{2\zeta-\sigma}.
 \end{aligned}\tag{15}
$$
求和只取奇数。这里用了 $\log_2(2Q_2/Q^2)<0.0058$ 且 $2\zeta-u_*-v_*-0.0119-0.0029>\sigma$。$p=0$ 时约定 $F=G=1$，直接用总质量估计。

在 $\mathcal R$ 中固定 $t,\Delta$，存在合适的 $a_0$ 就必有 $\nu_2(\Delta)=\beta$。取奇数
$h=(\Delta/2^\beta)/t\bmod 2^n$，则 $a_0\equiv-hu\bmod2^n$。最高 $\beta+1$ 位至多有 $O(\lambda^\beta)$ 个补法。对 $u$ 加上权 $B_w(u)$ 取平均，把 $u$ 从低到高切成长度 $p,p,n-2p,\beta$ 的四段。第一段的限制恰给 $F(-h)$，第二段有依赖第一段的平移，故用 $G(-h)$。第三段用带限制的一阶矩，第四段不受限制。结合 (15) 得
$$
 \mathbb E_{u,t} B_w(u)\Omega_n(t)\mathcal R(u,v)
 \ll P(w) W^\zeta 2^{(\alpha+g-\zeta)\beta-\sigma p} Q^n\lambda^{2\beta}. \tag{16}
$$

另一方面，因为 $v=2^\beta t$，最低 $\beta$ 位全为零，有 $H_w(v)\ll\lambda^\beta H_n(t)$，故由 (2)
$$
 \mathbb E_{u,t} B_w(u)H_w(v)^2/\Omega_n(t)
 \ll P(w) W^g\lambda^{2\beta}R_0^n .
$$
将上式与 (16) 相乘后取平方根，用 $\tfrac12\log_2(QR_0)<\tfrac32\alpha-\eta$，即由柯西不等式得到 (1)。

## 复核

在本目录运行 `python3 energy.py` 和 `python3 correlation.py` 可复核三种进位转移、加权二次型及最后的数值比较。$g,\zeta$ 所需的程序列在[七段估计](seven.md)末尾。
