# 公差含有因子 2 时的加权频率估计

写 $\alpha=\log_2\lambda,\ \delta=1-\alpha$，其中 $\lambda>1$ 满足 $\lambda^3=\lambda^2+\lambda+1$。$E$ 是使 $205\cdot3^m$ 的二进制表示不含 $111$ 的正整数 $m$ 的集合。本页改进[三段检查](stride.md)，并为[任意公差的统一估计](all-steps.md)处理公差中因子 $2$ 较多的情形。

**定理。** 取正偶数 $d$ 及 $s=\nu_2(d)+2$。令 $I$ 为 $N=2^n$ 项正整数等差数列，公差为 $d$。若 $0\le l\le\min(s,0.0595n)$ 为整数，取
$$
 k=\lfloor0.68978n-0.3105l\rfloor,\qquad t=n-k .
$$
则
$$
 |E\cap I|\ll 2^{n-\delta(2k+l)},\qquad
 2k+l\ge1.37956 n+0.379l-2. \tag{1}
$$
特别地，$s\ge0.036n$ 时可以取 $l=\lfloor0.036n\rfloor$，得到 $O(N^{1-1.393\delta})$。当 $s\ge0.0595n$ 时，取 $l=\lfloor0.0595n\rfloor$ 得到 $O(N^{1-1.402\delta})$。$s$ 更大时还可与[原估计](stride.md)取较小者。

## 一、带权的乘积平均

采用[矩估计](grid.md)的 $H_k,B_k$，用 $P(k)$ 表示多项式因子。令
$$
 g=0.32875,\quad \zeta=0.2962,\quad \tau=0.3815,\quad
 D=2\alpha-g-3\tau,\qquad
 c=\frac23\left(\frac{5\alpha}4-g-\frac32\tau-\frac{3\delta}4\right).
$$
有 $D>0.285,\ c<0.07154$。令 $R=2^r,\ T=2^u,\ Q=2^v$，其中 $0\le v\le u\le r/2$。设 $Z$ 是模 $Q$ 的非负函数，在奇数上的均方根至多为 $P(r)Q^{-\delta/2}$。当 $Q=1$ 时指唯一的函数值。则任一长 $T$ 的整数区间 $J$ 和任一奇数 $C$ 满足
$$
 \frac1{RT}\sum_{\substack{0\le h<R,\ j\in J\\h,j\ \mathrm{odd}}}
 H_r(h)H_r(Chj)Z(j)
 \ll P(r)R^\alpha T^{-D} Q^c .\tag{2}
$$

**证明。** 沿用[三次平均证明](bilinear.md)中的分段、符号和分组，该文的 $k,t$ 在这里分别是 $r,u$。取 $p_0=3/2$。其中 $U,V$ 分别是 $h,Chj\bmod T$ 的 $B_u$ 权，$X,Y$ 是相应的最高 $u$ 位的权，中段权记为 $A,B$。三个 Hölder 因子现在是
$$
 \begin{aligned}
 &\mathbb E I U V^{p_0} X^{p_0} A^{1/2} B^{3/2} Z(j)^{3/2},\\
 &\mathbb E I_0 U V^{p_0} Y^{p_0} A^{1/2} B^{3/2} Z(j)^{3/2},\\
 &\mathbb E I U X^{p_0} Y^{p_0} A^2 .
 \end{aligned}
$$
此处的 $I,I_0$ 是该文中限制重数的指示函数。前两个因子的中段、高段求和方式不变，因为给定两个低段后，$j$ 已由它们确定。只需改变最低 $u$ 位的平均。

前两个因子在这段都先放弃 $h\bmod T$ 的受限位所给的收益。将 $U,V$ 各自切出最低 $v$ 位。其他 $u-v$ 位仍独立均匀，按原来的一阶和 $p_0$ 阶矩求和。记 $a=h\bmod Q,\ b=Chj\bmod Q$。它们在奇数中独立均匀。要估计
$$
 \mathbb E_{a,b} B_v(a) B_v(b)^{3/2}
                   Z(C^{-1} b/a)^{3/2}.
$$
对奇数乘法群使用 Young 不等式，三个因子的范数指数依次为 $2,4/3,4/3$。即对 $F(a)G(b)H(b/a)$ 用 Hölder 不等式，写成 $(F^2G^{4/3})^{1/4}(F^2H^{4/3})^{1/4}(G^{4/3}H^{4/3})^{1/2}$，利用任意两坐标独立。结果至多为
$$
 P(r)Q^{\alpha/2+3\alpha/4-3\delta/4}.
$$
相对先前的 $Q^{g+3\tau/2}$，两个因子各增加指数 $3c/2$。

还要说明前两项放弃受限位的收益是允许的。第三项中最低段权 $U$ 的每个受限位按上确界估计，相比通常一阶矩可保留指数节省 $1+g-\alpha$。它大于 $3\delta$，故仅这一项的节省就够代替原文三个因子对最低段的总节省。中段和高段仍保留原证明中全部节省。因而[原文第三节](bilinear.md)的比较仍成立，$g$ 略减只使所用最低段一阶矩更好。开立方后相对原来只增加一个 $Q^c$ 因子，得到 (2)。

## 二、保留中段的傅里叶和

取 $M=2^k,\ T=2^t,\ Q=2^l$。首项为奇数时显然。首项为偶数时，从[三段检查](stride.md)式 (3) 出发，使用任意 $l\le s$，并把其中的奇数 $D$ 改名为 $D_0$。设 $e(x)=\exp(2\pi\mathrm ix)$，有
$$
 |E\cap I|\ll\frac1{MQ}\sum_{|h|<M,\ 0\le z<Q}H_k(h)H_l(z)
 \sum_{a\in S_k}\Phi_T\left(\frac{(Ca+\theta)h}{M}+\frac{D_0z}{Q}\right),
 \qquad
 \Phi_T(x)=\sum_{|j|<T}(1-|j|/T)e(jx).
 \tag{3}
$$
这里 $C$ 为奇数，$\theta$ 是实数。窗口间允许留空，三段检验使用的仅是 $l\le s,\ Q\mid T$，故在这里仍成立。若 $l=0$，采用空窗口及 $H_0(0)=1$。记
$$
 B_*=T M^{2\alpha-1}Q^{-\delta}=2^{n-\delta(2k+l)}.
$$
$h=0$ 的项为 $O(B_*)$。将非零的 $h$ 写成 $h=(M/V)h_0$，$h_0$ 为奇数，$V=2^p$，$1\le p\le k$。分段后，$\sum_{a\in S_k}$ 可在非负核外提取因子 $O((M/V)^\alpha)$ 后改为 $\sum_{a\in S_p}$，而 $H_k(h)\ll(M/V)^\alpha H_p(h_0)$。

### 较小的 $V$

若 $p<l$，完全按三段检查第三节情形一估计，成本相对 $B_*$ 至多为 $P(p)V^{2+g+\zeta-3\alpha}$。若 $p\ge l$，固定 $h_0$，按
$$
 b=C h_0 a+(V/Q)D_0 z\bmod V
$$
求和。每个 $b$ 固定了 $a$ 的低 $p-l$ 位，最高 $l$ 位是 $z$ 的可逆仿射函数。由[带限制的一阶矩](seven.md)，对 $z$ 求和至多为 $P(l)Q^{1+\zeta}$。再对 $b$ 求和时，核之和至多为 $O(T+V)$，与平移 $\theta h_0/V$ 无关。对 $h_0$ 用一阶矩。因此这一组相对 $B_*$ 至多为
$$
 P(p)V^{1+g-2\alpha}Q^{\zeta+\delta}(1+V/T).
 \tag{4}
$$
其中不带 $V/T$ 的项也至多为 $P(p)V^{2+g+\zeta-3\alpha}$，可求和。带 $V/T$ 的项由 (4) 可得上界
$$
 P(p)\,2^{(2+g-2\alpha)p+(\zeta+\delta)l-t}.
$$
它在 $p\le1.615t$ 时是指数小量，因 $l/t<0.1811$，$1.615(2+g-2\alpha)+0.1811(\zeta+\delta)<1$。

### 较大的 $V$

下设 $p>1.615t$。展开核后，$j=0$ 对全部这些组的贡献至多为 $P(k)M^{\alpha+g}Q^g$，其中使用两个一阶矩。$j\ne0$ 时先合并 $z$ 的求和，保留因子
$$
 Z_0(j)=Q^{-1}\left|\sum_{z\bmod Q} H_l(z)e(jD_0 z/Q)\right|.
$$
若 $\nu_2(j)=b$，令 $b_0=\min(b,l)$，$Q'=2^{l-b_0}$。则作为奇数 $j_0$ 的函数，
$$
 Z_0(2^b j_0)\ll P(l)2^{g b_0}Z(j_0),
$$
其中 $Z$ 满足 (2) 对模数 $Q'$ 的假设。这是因为给定 $z\bmod Q'$ 后，将其高 $b_0$ 位取平均，所得至多为 $P(l)2^{g b_0} B_{l-b_0}(z\bmod Q')$。对这个平均后的实际函数作归一化的离散傅里叶变换，由 Parseval 等式，其系数的均方根至多为 $P(l)2^{g b_0}(Q')^{-\delta/2}$。取奇数部分至多损失常数，$b\ge l$ 时直接用一阶矩。

对 $a$ 求和可得上界 $O(H_p(Ch_0j))$。两个乘积的分段和 (2) 于是给出
$$
 \frac1{VT}\sum_{|h_0|<V,\ h_0\ \mathrm{odd}}\ \sum_{0<|j|<T}
 H_p(h_0)H_p(Ch_0j) Z_0(j)
 \ll P(k)V^\alpha Q^c 2^{-D\min(t,p/2)} . \tag{5}
$$
具体地，固定 $b<t$，其密度为 $O(2^{-b})$。$H_p(Ch_0j)$ 的低 $b$ 位全零，代价 $O(2^{\alpha b})$。$H_p(h_0)$ 的高 $b$ 位可作均匀平均，代价 $P(k)2^{gb}$。将 $j_0$ 的区间切成长度 $2^{t'}$ 的小段，
$$
 t'=\min(t-b,\lfloor(p-b)/2\rfloor)\ge l-b_0,
$$
最后一段可向外补齐。用 (2)，其余部分贡献至多为 $P(k)2^{\alpha(p-b)-D t'} 2^{gb_0}(Q')^c$。因 $t'\ge\min(t,p/2)-b-1$，相对 (5) 右端至多多出一个 $O(2^{(2g-1-c+D)b})$，其指数系数小于 $-0.12$，故可求和。

将 (5) 乘回 (3) 的各个因子后，每组非零项的上界相对 $B_*$ 至多为
$$
 P(k)2^{\delta p+(c+\delta)l-D\min(t,p/2)}.
$$
当 $1.615t<p<2t$，利用 $1.615(D/2-\delta)>0.1811(c+\delta)$。当 $p\ge2t$，利用 $Dt-\delta k-(c+\delta)l\gg n$。$j=0$ 的项也被吸收，因为 $t-(g+\delta)(k+l)\gg n$。这些严格比较使用数值常数，见[复核程序](steps.py)。至此得到 (1)。
