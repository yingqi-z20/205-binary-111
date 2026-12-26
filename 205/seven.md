# 长为 $(7/5)\log_2 N$ 的低位检查

用 $S_j$ 表示补齐为 $j$ 位时不含 $111$ 的二进制整数集。令 $\lambda>1$ 满足 $\lambda^3=\lambda^2+\lambda+1$，$\alpha=\log_2\lambda$，$\delta=1-\alpha$，$X_m=205\cdot3^m$。记 $E$ 为完整的 $X_m$ 不含 $111$ 的正指数集。

**定理。** 设 $I$ 是任意 $N$ 个连续正整数，$n$ 为其中偶数的个数，$K=\lfloor(7/5)\log_2 N\rfloor$。当 $N$ 足够大时，有
$$
 \#\{m\in I:X_m\bmod 2^K\in S_K\}
 = n\,\frac{|\{x\in S_K:x\equiv5\bmod 8\}|}{2^{K-3}}
   \left(1+O(N^{-1/30000})\right). \tag{1}
$$
误差对区间的首项一致。左边的数量级为 $N^{1-(7/5)\delta}$，从而
$$
 |E\cap I|\ll N^{1-(7/5)\delta},\qquad 1-(7/5)\delta=0.83080499\ldots .
$$
特别地，即使检查这么长的一段低位，每个长区间仍有大量候选。它们还须通过更高位的检查。定理不能判断单个正指数能否成功。

证明把 $X_m$ 的低位分成三段，长度大致为 $3:1:3$。将最高一段化为加法特征和后，中间段还带有二次相位。下面对这段取平方平均，并保留最低一段的一部分数字限制。

## 一、需要的矩估计

下文 $e(x)=\exp(2\pi\mathrm i x)$，$P(k)$ 表示可逐行改变的固定多项式因子 $O((1+k)^C)$。沿用[矩阵定义和整数证书](grid.md)中的 $H_k(t)$ 和 $B_k(t)$。固定读入一个 $k$ 位字时的初态和末态，令 $V$ 为这类允许的字，则
$$
 \left|\sum_{a\in V} e(at/2^k)\right|\le H_k(t)\le B_k(t).
$$
遍历全部 $S_k$ 时右侧乘一个绝对常数即可。将整数 $t\bmod 2^k$ 按比特分成有界多段时，$H_k(t),B_k(t)$ 都不超过各段的 $B$ 值之积，每个下标取相应段长。对 $t\bmod 2^k$ 的均匀平均有
$$
 \|B_k\|_1\ll P(k)2^{gk},\quad
 \|B_k\|_{4/3}\ll P(k)2^{\kappa k},\quad
 \|B_k\|_2\ll P(k)2^{\alpha k/2},\quad
 \|B_k\|_\infty\ll 2^{\alpha k},
 \qquad g=0.32875,\quad \kappa=0.3619 .
$$
还用到以下两个结论。

**带限制的一阶矩。** 对奇数 $c$ 和任意整数 $b$，
$$
 \mathbb E_t B_k(t)\,\mathbf{1}_{ct+b\bmod 2^k\in S_k}
 \ll P(k)2^{\zeta k},\qquad \zeta=0.2962. \tag{2}
$$
先考虑 $H_k$。将平方根树从根到叶的分支按 $ct+b$ 的各比特从低到高标记。因为 $c$ 为奇数，每个结点的两个子结点对应两个不同的标记。对三个标准基向量分别用[带限制的平方根选择](tree.md)中的式 (2)，再除以 $2^k$，得到上界 $O((1.587\cdot0.95)^{k/2})$。将 $H_k$ 换成 $B_k$ 时，按[插值公式](grid.md)用 $H_k$ 各个整数平移的非负线性组合控制，系数和为 $O(1+k)$。平移只改变 $b$。

**两个频率的乘积。** 若 $R=2^r,W=2^w$，$2w\le r$，$A$ 为奇数，则
$$
 \frac1{RW}\sum_{\substack{0\le z<R\\z\ \mathrm{odd}}}
    \ \sum_{0<|j|<W} H_r(z) H_r(Ajz)
 \ll P(r)R^\alpha W^{-d_0},\qquad
 d_0=2\alpha-0.329-3\cdot0.3815. \tag{3}
$$
见[乘积估计的加强](bilinear.md)。其中第一个 $H_r(z)$ 可以换成 $z$ 按有界多段拆开后的 $B$ 值之积。为此，在原证明按 $j$ 的 $2$ 进赋值、三个主段及其受限部分分段时，只需把原有切点一并加上。每个原有区段中各个新小段的相应矩界相乘，仍给出同一指数，损失至多为 $P(r)$。用到可逆仿射变换的地方，仍在原区段上整体应用 Hölder 不等式。

## 二、化为短区间上的特征和

奇数 $m$ 满足 $X_m\equiv7\pmod8$。对 $m=2t$，令 $R_0=2^{K-3}$，
$$
 f(t)=\mathbf{1}_{X_{2t}\bmod2^K\in S_K},\qquad
 \widehat f(a)=R_0^{-1}\sum_{t\bmod R_0} f(t)e(-at/R_0),\qquad
 \mu=\widehat f(0).
$$
由 $\nu_2(9^u-1)=3+\nu_2(u)$，$t\bmod R_0$ 与 $x\bmod 2^K$ 中 $x\equiv5\bmod8$ 的数一一对应。因此 $\mu$ 就是 (1) 中的分数，且 $\mu\asymp 2^{-\delta K}$。后一个估计由 $|S_i|\asymp\lambda^i$ 得到，下界可选低四位为 $0101$。

对每个非零频率写 $a/R_0=h/D$，$D=2^{k-3}$，$4\le k\le K$，$h$ 为奇数。定义模 $2^k$ 的子群 $1+8\mathbb Z$ 上的乘法特征 $\chi$，使 $\chi(9)=e(-1/D)$。它在该子群上单射。按 $x=X_{2t}\bmod 2^k$ 分组，每个 $x\in S_k$ 有 $O(\lambda^{K-k})$ 种补法，数目只取决于读完 $x$ 后的状态。故
$$
 \frac{|\widehat f(hR_0/D)|}{\mu}
 \ll 2^{-\alpha k}\sum_{\text{末态}}
    \left|\sum_{\substack{x\in S_k,\ x\equiv5\bmod8\\\text{给定末态}}}
              \chi(x/205)^h\right|. \tag{4}
$$
这里除法按模数取逆。由[首尾计数第二节](ends.md)的纸笔估计，每个系数都满足
$$
 |\widehat f(hR_0/D)|\ll\mu D^{-(\alpha/2-1/4)}. \tag{5}
$$
事实上把 $x$ 分成接近等长的两半，固定低半段后高半段变为加法特征和，低半段到频率至多二对一，再用柯西不等式和正交性即可。

下文写 $k=7w+2c$，取唯一的 $1\le c\le7$ 使 $w$ 为整数。只需考虑 $w$ 足够大。令
$$
 W=2^w,\quad r=3w+c,\quad R=2^r=2^c W^3,\quad
 U=R/(2W)=2^{c-1}W^2,\qquad 2^k=R^2W .
$$
我们将证明对任意长 $W^2$ 的整数区间 $J$，
$$
 \sum_{h\in J,\ h\ \mathrm{odd}}|\widehat f(hR_0/D)|
    \ll \mu P(w) W^{-1/4000}. \tag{6}
$$

先说明如何收尾。在长 $n$ 的 $t$ 区间求平均时，取 $0<|h|\le D/2$ 的代表元，各非零频率再乘的几何和归一化后模至多为 $O(\min(1,D/(N|h|)))$。对 $D\le N$，用 (5) 对 $h,D$ 求和得到 $O(\mu N^{-(\alpha/2-1/4)}\log(2N))$。对 $D>N$，因 $D\le N^{7/5}$ 有 $D/N\ll W^2$，将正负两侧各自切成长度 $W^2$ 的区间。按离原点由近及远编号，第 $i$ 个区间上的乘数为 $O(1/i)$。由 (6) 和 $W\gg N^{1/7}$，全部误差为 $O(\mu P(\log N) N^{-1/28000})$，足以得到 (1)。

## 三、保留中间一段的二次相位

在 (4) 的内和中写
$$
 x=a+Rb+RWd,\qquad 0\le a,d<R,\quad 0\le b<W.
$$
固定各段交界处的状态，$a,b,d$ 就分别在独立的集合 $\mathcal A,\mathcal B,\mathcal D$ 中取值。其中 $\mathcal A\subseteq S_r$ 且 $a\equiv5\bmod8$。状态种数有绝对上界。

对任意整数 $y$，有某个奇数 $C$ 使
$$
 \chi(1+Ry)= e\big(C(y-Ry^2/2)/(RW)\big).
$$
因为 $y\mapsto y-Ry^2/2\bmod RW$ 为双射，两点之差等于原差乘一个奇数。它又将乘法对应的 $y_1+y_2+R y_1y_2$ 变成加法，展开后高次误差都被 $RW$ 整除。利用 $\chi$ 单射即得此式。

令 $A=C^{-1}\bmod RW$。固定 $a$ 和奇数 $h$，唯一确定奇数 $z\bmod R$ 和 $s\bmod W$ 使
$$
 h\equiv Aza+Rs\pmod{RW}.
$$
取 $0\le z<R$，写 $a_0=a\bmod 2W$。将 $y=(b+Wd)/a$ 代入上式，略去依赖 $a,h$ 的模为 $1$ 的因子后，$\chi(x/205)^h$ 为
$$
 e(zd/R)\,e\left(\frac{zb}{RW}+\frac{Cs a_0^{-1}b}{W}
                      -\frac{z a_0^{-1} b^2}{2W}\right).
$$
记第二个因子在 $b\in\mathcal B$ 上的和为 $Q(z,a_0,s)$。逆元 $a_0^{-1}$ 取模 $2W$。再写
$$
 z=u+W x_1+W^2 y,\qquad 0\le u,x_1<W,\quad 0\le y<2^c W,\qquad
 L(t)=B_w(t),\quad Z(t)=B_{w+c}(t).
$$
对 $d$ 求和后的模至多为 $H_r(z)\le L(u)L(x_1)Z(y)$。求 $h\in J$ 上的绝对值和时，先对 $a$ 用三角不等式，再对 $(h,a)$ 用柯西不等式，得到上界 $(T_1T_2)^{1/2}$，其中
$$
 \begin{aligned}
 T_1&=\sum_{h,a} L(u)L(x_1)Z(y)^{4/3},\\
 T_2&=\sum_{h,a} L(u)L(x_1)Z(y)^{2/3}|Q(z,a_0,s)|^2 .
 \end{aligned} \tag{7}
$$
这里 $h$ 只取奇数。

## 四、两个非负核

令 $\Phi_M(\xi)=\sum_{|j|<M}(1-|j|/M)e(j\xi)$。由几何和模的平方表示可知，它非负，在 $\|\xi\|_{\mathbb R/\mathbb Z}\le 1/(2M)$ 时 $\gg M$。记 $b_J$ 为 $J$ 的中点。

**估计 $T_1$。** 每对 $(a,z)$ 对应至多一个 $h\in J$，且 $h\equiv Aza\bmod R$。用
$$
 O\left(W^{-1}\Phi_W((Aza-b_J)/R)\right)
$$
控制这个条件的指示函数，再把 $a$ 放大到全部 $S_r$。展开核，$j=0$ 的贡献由矩估计至多为
$$
 P(w) W^{2+3\alpha+2g+4\kappa/3}.
$$
对其余的 $j$，先对 $a$ 求和，得到模至多为 $O(H_r(Ajz))$ 的量。对 $Z(y)^{1/3}$ 用上确界 $O(W^{\alpha/3})$，其余部分用 (3)，总计为
$$
 O\left(P(w) W^{3+\alpha/3+3\alpha-d_0}\right).
$$
该指数小于零频率的指数，故
$$
 T_1\ll P(w) W^{2+3\alpha+2g+4\kappa/3}. \tag{8}
$$

**展开 $T_2$。** 此时保留 $s$。给定 $(a,z,s)$，有至多一个 $h\in J$，使用非负上界
$$
 O\left(U^{-1}\Phi_U((Aza+Rs-b_J)/(RW))\right).
$$
这是因为 $RW/U=2W^2$。写 $a=a_0+2W a'$，把 $a_0$ 放大到全部 $S_{w+1}$ 中的奇数，$a'$ 独立取遍 $S_{2w+c-1}$。对核的零频率，由 $\sum_{s\bmod W}|Q|^2=W|\mathcal B|$ 得总贡献
$$
 \ll P(w) W^{2+4\alpha+2g+2g/3}. \tag{9}
$$
其中 $Z^{2/3}$ 的平均用一阶矩和凹性估计。

对 $0<|j|<U$，先对 $a'$ 求和后的模至多为 $O(H_{2w+c-1}(Ajz))$。在 $|Q|^2$ 中记两个下标之差为 $\Delta=b-b'$。对 $s$ 求和迫使
$$
 \Delta\equiv -A j a_0\bmod W,
$$
并给出因子 $W$。写
$$
 v+W l=Ajz\bmod W^2,\qquad 0\le v,l<W.
$$
则 $H_{2w+c-1}(Ajz)\ll L(v)L(l)$，多出的 $c-1$ 位只产生有界因子。定义
$$
 \begin{aligned}
 K_\Delta(v)&=\sum_{b',\,b'+\Delta\in\mathcal B} e(vb'/W),\\
 F_j(a_0,\Delta)&=\frac{A j a_0+\Delta}{W}-\frac{R}{2W}a_0^{-1}\Delta^2,\\
 G_j(z)&=\sum_{\substack{a_0\in S_{w+1}\ \mathrm{odd},\ |\Delta|<W\\
                            \Delta\equiv -A j a_0\bmod W}}
          K_\Delta(v)e(zF_j(a_0,\Delta)/R).
 \end{aligned}
$$
这正是剩余的求和，因为 $b^2-b'^2=2\Delta b'+\Delta^2$，而 $-z a_0^{-1}\Delta\equiv v\bmod W$。定义 $K_\Delta$ 时 $b',b'+\Delta$ 都要求在 $\mathcal B$ 中。

于是非零频率部分至多为
$$
 \ll W R\,\mathbb E_{z,j}
       L(u)L(x_1)Z(y)^{2/3}L(v)L(l)|G_j(z)| . \tag{10}
$$
这里 $z$ 在模 $R$ 的奇数上均匀，$j$ 可在 $[-U,U)$ 上均匀，右侧用非负和把零点及端点也计入。固定 $z$ 时 $(v,l)$ 在 $[0,W)^2$ 上均匀，因为 $W^2\mid U$ 且 $Az$ 为奇数。

## 五、用正交性控制中间段

令 $t=Aj\bmod W^2=t_0+W t_1$，$0\le t_0,t_1<W$。用 $m(t)$ 表示在 $0\le a_0<2W$ 中有多少个 $ta_0\bmod W^2$ 落在同一长度为 $2W$ 的圆弧内，取所有圆弧上的最大值。在 (10) 中固定 $u,x_1,j$，则 $v,l$ 已确定。由正交性，
$$
 \mathbb E_y |G_j(z)|^2
 \ll m(t)\sum_{a_0,\Delta}|K_\Delta(v)|^2 . \tag{11}
$$
右侧的下标限制与 $G_j$ 相同。事实上，$y$ 遍历模 $R/W^2$ 的所有整数，只有 $F_j$ 模 $R/W^2$ 相同的项才交叉出现。这要求 $t a_0+\Delta$ 模 $W^2$ 相同，因为 $W\mid R/(2W)$。同一类中至多有 $m(t)$ 个 $a_0$，每个 $a_0$ 至多给出两个 $\Delta$。每类用柯西不等式即得 (11)。再用柯西不等式和 $4/3$ 阶矩，得到
$$
 \mathbb E_y Z(y)^{2/3}|G_j(z)|
 \ll P(w) W^{2\kappa/3}\sqrt{m(t)}
     \left(\sum_{a_0,\Delta}|K_\Delta(v)|^2\right)^{1/2}. \tag{12}
$$
右侧只通过 $t$ 依赖 $j$。对每个 $u,x_1$，可改为取独立均匀的 $v,l$，并由
$$
 t_0\equiv v/u\bmod W,\qquad
 t_1\equiv u^{-1}\left(l-t_0 x_1+\frac{v-t_0 u}{W}\right)\bmod W \tag{13}
$$
确定 $t$。特别地，(12) 中的平方和只依赖 $u,v$。

### 重复次数引理

写 $\beta=\min(\nu_2(v),w)$，约定 $v=0$ 时 $\beta=w$。固定奇数 $u$ 和任意 $v$，则
$$
 \mathbb E_{x_1,l} L(x_1)L(l)\sqrt{m(t)}
 \ll P(w) W^{2g}2^{0.08\beta}. \tag{14}
$$

先设 $\beta<w$。按 $2^e\le m(t)<2^{e+1}$ 分组。小于固定常数的 $m(t)$ 直接用一阶矩。其余组都可在 $[0,2W)$ 和所取圆弧构成的矩形中选取一个长宽至多 $W$ 的半开子矩形，含有 $\gg 2^e$ 个整数点 $(a_0,b_0)$，满足 $b_0\equiv t a_0\bmod W^2$。这里可将圆弧展开到实轴，按常数个矩形分割。三个点构成的三角形的两倍面积是 $W^2$ 的倍数，又严格小于 $W^2$，故共线。两个坐标各自互异，第二坐标互异是因为 $\nu_2(t)=\beta<w$。

这些点沿直线排序后两个坐标都单调，所以有相邻两点之差 $(a,b)$ 满足
$$
 0<a\ll W2^{-e},\qquad 0<|b|\ll W2^{-e},\qquad ta\equiv b\bmod W^2.
$$
再按 $s=\nu_2(a)\le w-e+O(1)$ 分组。于是 $t$ 模 $2^{2w-s}$ 可写成分式 $(b/2^s)/(a/2^s)$，分子分母的模都 $\ll 2^{w-e-s}$，分母为奇数。对每个固定的 $e,s$，若已知最低
$$
 d=\min\{2w-s,\max(0,2w-2e-2s+C)\}
$$
位，则直到第 $2w-s-1$ 位都已确定。这里 $C$ 为充分大的绝对常数。事实上当 $d<2w-s$ 时，两个这样的分式模 $2^d$ 相等，则交叉相乘的差是 $2^d$ 的倍数，模又严格小于 $2^d$，故分式相等。

因为 $t_0$ 已固定，所以 $t_1$ 中有一个长度
$$
 D=2w-s-\max(w,d)\ge e-O(1)
$$
的连续区段，给定较低位后，该段至多有一种选择。按 (13)，固定 $x_1,l$ 比此段更低的部分后，$l$ 的这一段是 $x_1$ 相应段的仿射函数，模 $2^D$，乘数为 $t_0$。各自由段用一阶矩。相对 $P(w)W^{2g}$，受限段有两种上界，
$$
 2^{-(1+g-\alpha)D},\qquad
 2^{-(1+2g-\alpha)D+\min(\beta,D)/2}.
$$
第一种来自对 $l$ 的受限段取上确界。第二种来自两段上用柯西不等式和二阶矩，因仿射函数的原像至多有 $2^{\min(\beta,D)}$ 个。两种上界都已计入 $l$ 这一段只能取一个值所带来的 $2^{-D}$。

乘回 $O(2^{e/2})$ 后，若 $D\le1.55\beta$ 使用第一种，否则使用第二种。由
$$
 1.55(\alpha-g-1/2)<0.08,\qquad
 1/2-1.55(1/2+2g-\alpha)<0.08
$$
可得所需上界。$e,s$ 分组只增加多项式因子。

当 $v=0$ 时，$t=W(l/u\bmod W)$，有 $m(t)\ll\gcd(l,W)$。按 $2^b=\gcd(l,W)$ 分组，$l$ 最低 $b$ 位都为零，故其贡献相对一阶矩至多为 $O(P(w)2^{-(1+g-\alpha)b})$。乘回 $2^{b/2}$，再由 $\alpha-g-1/2<0.08$ 即得 (14)。

## 六、利用 $a_0$ 的字形，完成求和

对固定的 $v$，令
$$
 J(v)=\sum_{\substack{|\Delta|<W\\2^\beta\mid\Delta}} |K_\Delta(v)|^2.
$$
对奇数 $u$ 取平均时有
$$
 \mathbb E_u L(u)\sum_{a_0,\Delta}|K_\Delta(v)|^2
 \ll P(w) W^\zeta 2^{(\alpha+g-\zeta)\beta} J(v). \tag{15}
$$
事实上，当 $\beta<w$ 时，内和中的 $\Delta$ 恰有 $\nu_2(\Delta)=\beta$，因为 $\Delta\equiv -t_0 a_0\bmod W$。所以
$$
 a_0\equiv -u\frac{\Delta/2^\beta}{v/2^\beta}\pmod{W/2^\beta}.
$$
给定 $u,v,\Delta$，最低 $w-\beta$ 位由上式确定，必须属于 $S_{w-\beta}$，其余 $\beta+1$ 位至多有 $O(2^{\alpha\beta})$ 种选法。上式中 $u$ 的乘数为奇数，所以对 $u$ 的最低 $w-\beta$ 位用 (2)，其余位用一阶矩，即得 (15)。若 $v=0$，有 $\Delta=0$，直接用 $|S_{w+1}|\ll W^\alpha$ 和一阶矩得到同一估计。由柯西不等式，(15) 给出
$$
 \mathbb E_u L(u)
    \left(\sum_{a_0,\Delta}|K_\Delta(v)|^2\right)^{1/2}
 \ll P(w) W^{(g+\zeta)/2} 2^{(\alpha+g-\zeta)\beta/2}\sqrt{J(v)}. \tag{16}
$$

最后按 $\beta$ 对 $v$ 分组。组的密度至多 $2^{-\beta}$，组内的非负平均可放大到 $v=2^\beta v'$、$v'$ 遍历模 $W/2^\beta$ 的所有数，代价至多为因子 $2$。此处将 $J$ 中的整除条件固定为当前的 $2^\beta\mid\Delta$。有
$$
 \mathbb E_{v'} J(2^\beta v')\ll W^{2\alpha},\qquad
 \mathbb E_{v'} L(2^\beta v')^2\ll P(w) W^\alpha 2^{\alpha\beta}.
$$
第一项由正交性可得。先选 $\mathcal B$ 中最低 $\beta$ 位相同的一对 $b,b'$，选择数至多为
$O(2^{\alpha\beta}(W/2^\beta)^{2\alpha})$。固定 $\Delta=b-b'$ 后，另一对中的下标必须与 $b'$ 模 $W/2^\beta$ 相等，最多还有 $O(2^{\alpha\beta})$ 种选择。第二项只需对最低 $\beta$ 个零用上确界，对其余位用二阶矩。

将 (12)、(14)、(16) 依次代入 (10)，对 $v'$ 用最后两项估计及柯西不等式。对 $\beta$ 求和时所得几何级数的指数为
$$
 -1+0.08+\alpha+(g-\zeta)/2<0.
$$
于是连同 (9)，有
$$
 T_2\ll P(w) W^{4+2g+2\kappa/3+(g+\zeta)/2+3\alpha/2}. \tag{17}
$$
合并 (8)、(17)，$T_1T_2$ 的上界中 $W$ 的指数至多为
$$
 6+9g/2+2\kappa+\zeta/2+9\alpha/2 < 14\alpha-0.00055 .
$$
最后这个比较用 $0.87914<\alpha<0.87915$ 已足够。[sharp.py](sharp.py) 也核对了这一比较。由 (7) 取平方根，再用 (4) 中的 $2^{-\alpha k}\asymp W^{-7\alpha}$，就得到 (6)。至此 (1) 已证。

### 复核所需的小程序

在本目录下用 Python 3.9 或更高版本运行下列命令，保留默认的断言检查。代码均只使用标准库。第一项检查 (2) 的树估计，第二项给出 (3) 中使用的 $3/2$ 阶矩，第三项核对 $\alpha$ 的范围，最后一项给出本页的一阶和 $4/3$ 阶矩。

~~~sh
python3 fourier.py
python3 moment.py
python3 energy.py
python3 sharp.py
~~~
