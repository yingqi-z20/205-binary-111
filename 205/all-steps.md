# 任意正公差下的统一上界

令 $E$ 为使 $X_m=205\cdot3^m$ 的二进制表示不含 $111$ 的正指数集，$\lambda>1$ 满足 $\lambda^3=\lambda^2+\lambda+1$，写 $\alpha=\log_2\lambda$，$\delta=1-\alpha$。则对任意 $N$ 项正整数等差数列 $I$，公差为正，就有
$$
 |E\cap I|\ll N^{1-1.393\delta}\ll N^{0.83166}. \tag{1}
$$
常数与首项和公差都无关。较短的证明见[两个傅里叶和的乘积估计](product.md)，相应的指数为 $1-(40/29)\delta$。对于连续区间，[更长的低位检查](long.md)给出更小的指数。

## 一、只须处理公差含因子 2 较少的情形

奇数指数一定失败。取出 $I$ 的偶数部分，必要时将其向后延长到 $2^n$ 项，$N\le 2^n<2N$。大于一项时公差为正偶数 $d$，只剩至多一项的情形显然。写 $m=m_0+di$，$0\le i<2^n$，$s=\nu_2(d)+2$。由
$$
 \nu_2(3^{dj}-1)=s+\nu_2(j)\quad(j\ge1)
$$
可知所有 $X_m$ 的最低 $s$ 位相同。若 $s\ge0.036n$，直接用[加权频率估计](weighted-stride.md)的 (1)。以下设 $s<0.036n$，共同的最低 $s$ 位没有 $111$。

取 $K=\lfloor1.393n\rfloor$。我们要证明仅检查 $X_m$ 的最低 $K+s$ 位，当 $n$ 充分大时通过检查的数量恰为
$$
 2^n\mu(1+o(1)),\qquad
 \mu=2^{-K}\#\{x\in S_{K+s}:x\equiv X_{m_0}\bmod2^s\}
 \asymp2^{-\delta K}. \tag{2}
$$
$S_j$ 是允许前导零的无 $111$ 的 $j$ 位数集。取固定低位之后的一位为零即可看出下界。上式的渐近误差一致。

令 $f(i)=\mathbf1_{\{X_m\bmod2^{K+s}\in S_{K+s}\}}$，视为周期 $2^K$ 的函数，使用归一化的加法傅里叶系数。周期内 $X_m$ 恰好一次取遍给定剩余类，故均值为 $\mu$。非零频率约分为 $h/2^k$，$h$ 为奇数，$1\le k\le K$。当 $k\le n$ 时，由完整周期求和，频率贡献为零。设 $k>n$。只须证明对每个长 $2^{k-n}$ 的连续整数区间 $J$，都有
$$
 \sum_{h\in J,\ h\ \mathrm{odd}}
 \left|\widehat f(h2^{K-k})\right|/\mu
 \ll P(n)2^{-\epsilon n} \tag{3}
$$
其中 $\epsilon>0$ 为绝对常数，$P(n)$ 是可变的多项式因子。因为按离零的距离分组后，第 $i$ 组相应的归一化几何和上界为 $O(1/(1+i))$，至多再损失一个 $O(n)$ 因子。

用乘法特征表示这一和。写 $d/2=2^{s-3}d_0$，$d_0$ 奇。模 $2^{k+s}$ 下的 $1+8\mathbb Z$ 由 $9$ 生成，取
$$
 \chi(9)= e(-d_0^{-1}/2^{k+s-3}),\qquad e(y)=\exp(2\pi\mathrm i y).
$$
其中逆元模 $2^{k+s-3}$ 取值，故 $\chi(3^d)=e(-1/2^k)$，而 $\chi$ 的最小模数是 $2^{k+s}$。完全按[七段估计](seven.md)的式 (4)，对每个 $h$，相对系数的上界为
$$
 O\left(2^{-\alpha k}\sum_{\text{末态}}
 \left|\sum_{\substack{x\in S_{k+s},\ x\equiv X_{m_0}\bmod2^s\\\text{给定末态}}}
 \chi(x/X_{m_0})^h\right|\right).
$$
当 $n<k\le1.23n$ 时，[低位固定估计](fixed-low.md)的 (3) 给出的逐项上界为 $P(n)2^{-\theta(k-s)}$，其中 $\theta=\alpha-(1+0.2962)/2$。该估计对固定 $1+8\mathbb Z$ 的陪集也成立，对奇数次幂的特征仍是本原的。因 $k-n-\theta(k-s)<-0.04n$，得到 (3)。

## 二、分段

以下 $1.23n<k\le K$。若 $s\le 10$，可以直接用[长低位检查](long.md)式 (3)，把特征的固定奇数乘数并入该文的 $A$。固定至多十位的条件保留在最低一段 $a$ 上，取绝对值以后可放宽到原文所用范围，归一化只损失常数。所需区间长度 $2^{k-n}\ll 2^{(35/121)(k+s)}$，故足够。

设 $s>10$。定义
$$
 c_*=\min\left(s,\frac{7n-5k+2s}{3}\right).
$$
选不超过 $(k+s+2c_*)/7$ 且与 $k+s$ 同奇偶的最大整数 $w$，令
$$
 k+s=2r+w,\qquad c=3w-r,\qquad
 W=2^w,\quad Y=2^{w-c},\quad R=2^r=W^2 Y .
$$
则 $c_*-7<c\le c_*\le s$。还有 $c_*\ge(35/36)s$，因为 $7n-5k\ge0.035n$ 且 $s<0.036n$。故 $c\ge0$。对充分大的 $n$ 有
$$
 s\le0.19w,\qquad k-n\le r-w+O(1).
$$
第一式用 $k>1.23n$ 代入，第二式由 $c\le(7n-5k+2s)/3$ 直接得到。故把区间 $J$ 扩至长 $R/W$ 即可。

将 $x$ 拆为 $a+RB+RWd'$。其中 $a$ 为 $r$ 位且固定最低 $s$ 位，$B$ 为 $w$ 位，$d'$ 为 $r$ 位。分离各段的初末状态，记中段允许集合为 $\mathcal B$。对每个 $a,h$，按[七段估计第三节](seven.md)，取唯一的 $0\le z<R,\ 0\le q<W$ 满足
$$
 h\equiv Aza+Rq\bmod RW,\qquad A\ \text{为固定奇数},\qquad C=A^{-1}\bmod RW .
$$
令 $a_0=a\bmod2W$。与前述证明一样，对 $B,d'$ 求和后，模至多为 $H_r(z)|Q|$，
$$
 Q=\sum_{B\in\mathcal B} e\left(\frac{zB}{RW}
     +\frac{Cq a_0^{-1}B}{W}-\frac{z a_0^{-1}B^2}{2W}\right).
$$
这里 $r>w+1$，故所需乘法特征在 $1+R\mathbb Z$ 上只涉及二次项。将 $z=u+Wx_1+W^2 y$，其中 $0\le u,x_1<W,\ 0\le y<Y$。写
$$
 P_i(z)= B_w(u)B_w(x_1)B_{w-c}(y)^{p_i},\qquad
 p_1=4/3,\quad p_2=2/3.
$$
$B_j$ 为[矩估计](grid.md)中的区间上确界。由分段有 $H_r(z)\le\sqrt{P_1(z)P_2(z)}$。对 $(h,a)$ 用柯西不等式，只需估计
$$
 T_1=\sum_{h,a}P_1(z),\qquad T_2=\sum_{h,a}P_2(z)|Q|^2 .\tag{4}
$$
(3) 左边至多为 $O(2^{-\alpha k}\sqrt{T_1T_2})$，对有限种端点状态取最大的上界即可。

## 三、两个平均的估计

以下各个上界均允许乘以 $P(n)$。写
$$
 g=0.32875,\quad \kappa=0.3619,\quad D=2\alpha-0.329-3\cdot0.3815,\quad
 L_1=2+3\alpha+2g+4\kappa/3,\qquad
 L_2=4+2g+2\kappa/3+\Gamma ,
$$
其中 $\Gamma$ 见[低位固定估计](fixed-low.md)。

对 $T_1$，用非负核 $O(W^{-1}\Phi_W((Aza-b_J)/R))$ 控制区间条件，$b_J$ 为中点。核 $\Phi_W$ 的定义见[加权频率估计](weighted-stride.md)式 (3)。放大 $a$ 的范围至具有相同低 $s$ 位的合法奇数，允许用放宽后的全部 $S_{r-s}$ 作其余部分。零频率的上界为
$$
 (R/W)(R/2^s)^\alpha W^{2g}Y^{4\kappa/3}
 =2^{L_1w-(1+\alpha+4\kappa/3)c-\alpha s}. \tag{5}
$$
非零频率 $j$ 对 $a$ 求和后得到 $O(H_{r-s}(Ajz))$。将 $P_1$ 超过一次幂的部分用 $O(Y^{\alpha/3})$ 控制。对 $z$ 的最高 $s$ 位使用一阶矩，再对其余位和 $j$ 使用[乘积平均](bilinear.md)式 (1)，上界为
$$
 R(R/2^s)^\alpha W^{-D}Y^{\alpha/3}2^{gs}.
$$
这里只需 $2w\le r-s$，由 $c\le s\le0.19w$ 成立。该文的乘积平均允许第一个 $H$ 换成有界多段的 $B$ 的乘积，理由见[七段估计第一节](seven.md)。相对 (5)，最后一式的指数差为
$$
 (1-D-2g)w+(\alpha/3-4\kappa/3)(w-c)+g s<-0.03w.
$$
因此 (5) 给出 $T_1$ 的上界。

对 $T_2$，用 $O(W^{-2}\Phi_{W^2}((Aza+Rq-b_J)/(RW)))$ 控制区间条件。写 $a=a_0+2W a'$。$a_0$ 的低 $s$ 位仍固定，余下的两部分分别放宽到具有相应长度的合法字。零频率先对 $q$ 正交求和，$\sum_q |Q|^2=W|\mathcal B|$，得到上界
$$
 (R/W)(R/2^s)^\alpha W^\alpha W^{2g}Y^{2g/3}. \tag{6}
$$

非零频率部分依次对 $a'$、$q$ 求和。记对应的频率为 $j$，并令 $Ajz\equiv v+Wl\bmod W^2$，$0\le v,l<W$。对 $a'$ 求和后模至多为
$$
 O(H_{r-w-1}(Ajz))\le O(H_w(v)L(l)),
 \qquad L(l)=B_{w-c-1}(l\bmod 2^{w-c-1}).
$$
按[长低位检查第二节](long.md)式 (6)，再把 $|Q|^2$ 展开，得到上界
$$
 WR\,\mathbb E_{z,j} P_2(z)H_w(v)L(l)\,|G_j(z)|,\qquad
 G_j(z)=\sum_{a_0,\Delta} K_\Delta(v)e\left(\frac{zF_j(a_0,\Delta)}{R}\right),
$$
其中
$$
 F_j(a_0,\Delta)=(Aj a_0+\Delta)/W-(R/(2W))a_0^{-1}\Delta^2.
$$
这里 $z$ 在模 $R$ 的奇数中均匀，$j$ 在 $[-W^2,W^2)$ 内均匀，已把非负量的求和范围放宽。$a_0\in S_{w+1}$ 的最低 $s$ 位固定，$|\Delta|<W$ 且 $\Delta\equiv-Aj a_0\bmod W$。$K_\Delta(v)$ 是[相关性估计](correlation.md)中的差值和。具体地，对 $q$ 的正交求和强制这个同余，留下的交叉相位为 $e(vB'/W)$，其中 $B',B'+\Delta$ 是两份中段。其余指数即为上式的 $F_j$。

固定 $j,u,x_1$，对 $y$ 用柯西不等式。因 $z=u+Wx_1+W^2 y$，$R=W^2Y$，正交性要求两份 $F_j$ 模 $Y$ 相同。又 $Y\mid R/(2W)$，故这正是 $Aj a_0+\Delta$ 在模 $WY$ 意义下相同。用[低位固定估计第二节](fixed-low.md)的记号，得到
$$
 \mathbb E_y B_{w-c}(y)^{2/3}|G_j(z)|
 \ll P(n)Y^{2\kappa/3}
       \sqrt{m_s(Aj\bmod W^2)}\sqrt{\mathcal R_s(u,v)}.
$$
这是在每个同余类内用柯西不等式，并对 $B_{w-c}$ 用 $4/3$ 阶矩。给定 $u,x_1$ 时，$(v,l)$ 在 $[0,W)^2$ 均匀，且 $Aj=(v+Wl)/(u+Wx_1)\bmod W^2$。故引理 2 适用，非零频率总上界为
$$
 WR\,Y^{2\kappa/3} 2^{\Gamma w-gs+(2w-c)g}
 = 2^{L_2w-(1+g+2\kappa/3)c-gs} .\tag{7}
$$
(6) 的指数小于 (7) 的指数，故 (7) 控制整个 $T_2$。

## 四、最后的指数

把 (5)、(7) 相乘，与 $2^{2\alpha k}$ 比较。后者的指数减去前者的指数为
$$
 (14\alpha-L_1-L_2)w+(2+g+2\kappa-3\alpha)c-(\alpha-g)s .
$$
第一项的系数大于 $0.0293$，第二项的系数大于 $0.415$。由 $c\ge(35/36)s-7$，$s\le0.19w$，上式大于 $0.001w-O(1)$，所以 (3) 成立。进而得到 (2)，再结合第一节对其余公差的处理得到 (1)。各个数值余量可用 [steps.py](steps.py) 复算。
