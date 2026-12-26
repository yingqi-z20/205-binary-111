# 固定若干低位后的中段估计

本页为[任意公差的证明](all-steps.md)准备两个引理。所有位号从低端的 $0$ 开始，$P(w)$ 表示可变的多项式因子。使用[相关性估计](correlation.md)中的 $K_\Delta(v),B_w,H_w,\Omega_n,\mu_p$ 及其式 (2)、(5)。常数为
$$
 \begin{gathered}
 \alpha=\log_2\lambda,\quad\lambda^3=\lambda^2+\lambda+1,\quad\lambda>1,\quad
 \delta=1-\alpha,\quad g=0.32875,\quad\zeta=0.2962,\quad
 \eta=0.0074,\\
 \theta=\alpha-(1+\zeta)/2,\quad
 \rho=1+\zeta-\alpha,\quad
 \sigma=\zeta-g+\delta-0.0029,\qquad
 \Gamma=(g+\zeta)/2+3\alpha/2-\eta-\sigma/4 .
 \end{gathered}
$$
这里 $\sigma$ 与原相关性估计的常数不同。取 $1\le s\le0.19w$，给定模 $2^s$ 的奇数剩余类 $a_*$。记 $W=2^w$。

## 一、限制最低 $s$ 位后的相关性

令 $u$ 在模 $W$ 的奇数上均匀分布，$v$ 在模 $W$ 的所有数上独立均匀分布。写
$$
 \mathcal R_s(u,v)=
 \sum_{\substack{a_0\in S_{w+1},\ a_0\equiv a_*\bmod 2^s\\
            |\Delta|<W,\ \Delta\equiv -v a_0/u\bmod W}}
          |K_\Delta(v)|^2.
$$

**引理 1。** 有
$$
 \mathbb E_{u,v} B_w(u)H_w(v)\sqrt{\mathcal R_s(u,v)}
 \ll P(w) 2^{\Gamma w-gs}.\tag{1}
$$

### 一个乘法特征估计

对 $P_0=2^p$，$0\le b\le p$，在模 $P_0$ 的奇数乘法群上令
$$
 F_b(h)=\mathbb E_{u\ \mathrm{odd}}
    B_p(u)\mathbf1_{\{hu\bmod P_0\in S_p,\ hu\equiv a_*\bmod 2^b\}}.
$$
用归一化的均匀平均定义范数。我们证明
$$
 \|F_b\|_2\ll P(p) P_0^{g-\delta}2^{-2gb}. \tag{2}
$$
$p=0$ 时采用单点约定。记 $u_*=g-\delta$。与[相关性估计第四节](correlation.md)的式 (13)、(14) 相同，将 $F_b$ 按乘法特征的最小模数 $2^j$ 分解，其中 $0\le j\le p$。$B_p$ 在最小模数整除 $2^j$ 的各个特征上的系数平方和开根号至多为 $P(p)2^{g(p-j)+\alpha j/2}$。这是先在每个低 $j$ 位上平均掉高位再用 Parseval 等式的结果。

对另一个因子，即 $S_p$ 加固定低位的指示函数，最小模数为 $2^j$ 的单个系数模至多为
$$
 P(p)P_0^{-\delta}\min\big(2^{-\alpha b},\,2^{-\theta j-\rho b}\big). \tag{3}
$$
第一项是集合大小的界。若 $j\ge2b$，按原文式 (14) 的证明，将低 $j$ 位分成长度 $j-l,l$ 的两段，$l=\lfloor j/2\rfloor$。给定第一段的奇数 $a$ 后，高段的特征和的模至多为 $H_l(Ca^{-1})$，其中 $C$ 是奇数。在对 $a$ 求和时，它的最低 $b$ 位已知，故 $Ca^{-1}$ 的相应位也已知，这一段用上界 $O(2^{\alpha b})$。其余 $l-b$ 位仍为保持最低共同位数的置换，用带限制的一阶矩，得到 $P(p)2^{(1+\zeta)(l-b)}$。奇数 $j$ 时至多多一个常数因子。与不加限制相比节省了 $2^{\rho b}$，得第二项。小模数并入常数。因 $2\theta+\rho=\alpha$，$j<2b$ 时第一项更好。故 (3) 成立。

两个界相乘，由乘法群上的卷积公式，所得是第 $j$ 组对二范数的上界
$$
 P(p)P_0^{u_*}2^{(\alpha/2-g)j}
     \min(2^{-\alpha b},2^{-\theta j-\rho b}).
$$
最后的指数在 $j=2b$ 处达到最大值 $-2gb$，即使 $2b>p$ 也可用这个上界。求和即得 (2)。

### 代入正权函数

固定 $v\ne0$ 的 $\beta=\nu_2(v)$，写 $n=w-\beta,\ v=2^\beta t$，$p=\max(0,\lfloor w/2\rfloor-\beta)$。此时 $t$ 在模 $2^n$ 的奇数中均匀。将 $u$ 分成长度为 $p,p,n-2p,\beta$ 的四段，记 $b=\min(s,p)$。沿用[相关性估计第五节](correlation.md)的求和，给定 $t,\Delta$ 后，$a_0$ 的低 $n$ 位是 $-hu$，其中 $h=(\Delta/2^\beta)/t\bmod2^n$。

第一段现在使用 (2) 的二范数。对第二、三段通常使用 $2^\zeta$ 的每位一阶矩界。若其中有必须固定的最低位，则一位只有一个可能值，归一化后费用为 $2^{\alpha-1}$，每个这样的位相比平常节省 $2^\rho$。这里可以一次处理一段固定位，故只有固定个数的分段。若 $s>n$，在最后 $\beta+1$ 位的 $a_0$ 补法中，另有 $s-n$ 位固定，每位至少节省同样的因子，因为 $\alpha>\rho$。$u$ 的最后 $\beta$ 位不加限制。

由原文式 (5)，$\mu_p$ 与归一化二范数相配的费用至多为
$P(w)Q^n\lambda^{2\beta}2^{0.0029p}$，其中 $Q=3.56024$。把各段相乘，相当于将原文 (16) 改为
$$
 \mathbb E_{u,t} B_w(u)\Omega_n(t)\mathcal R_s(u,v)
 \ll P(w) W^\zeta 2^{(\alpha+g-\zeta)\beta} Q^n\lambda^{2\beta}
         2^{-\sigma p-2gb-\rho(s-b)}. \tag{4}
$$
将其与 $\mathbb E_{u,t}B_w(u)H_w(v)^2/\Omega_n(t)$ 的界相乘后开平方，再计入 $\beta$ 的出现比例 $O(2^{-\beta})$。用原文的 $\tfrac12\log_2(1.72981 Q)<\tfrac32\alpha-\eta$，得相对 (1) 右端至多多出
$$
 O\left(2^{\phi\beta+(g-\rho/2)(s-b)}\right),\qquad
 \phi=-1+\alpha+(g-\zeta)/2+\eta+\sigma/2<-0.054.
$$
当 $\beta\le w/2-s$，有 $s-b=O(1)$。在 $w/2-s\le\beta\le w/2$ 上由两端点的值足够，因为忽略取整后指数是仿射的。$\beta\ge w/2$ 时用 $\phi w/2+0.19(g-\rho/2)w<0$。$v=0$ 时，直接由 $|K_0(0)|\ll W^\alpha$ 和 $a_0$ 数量界，所得含出现比例的指数为 $(g+5\alpha/2-1)w-\alpha s/2$，比所需上界小。故 (1) 成立。

## 二、正交性留下的重数

令 $0\le c\le s$，$Y=2^{w-c}$。另取 $x,l$ 在模 $W$ 的全部数中独立均匀，且与 $u,v$ 独立。定义
$$
 t=(v+W l)/(u+W x)\bmod W^2 .
$$
给定 $t$，将 $(a_0,\Delta)$ 按 $t a_0+\Delta\bmod WY$ 分组，范围为
$$
 a_0\in S_{w+1},\quad a_0\equiv a_*\bmod2^s,\qquad
 |\Delta|<W,\quad \Delta\equiv -t a_0\bmod W.
$$
记每个 $t$ 的最大组大小为 $m_s(t)$。用 $L(l)=B_{w-c-1}(l\bmod 2^{w-c-1})$。

**引理 2。** 在 (1) 的被平均量中再乘以 $B_w(x)L(l)\sqrt{m_s(t)}$，对 $u,v,x,l$ 平均后，有
$$
 \mathbb E B_w(u)H_w(v)\sqrt{\mathcal R_s(u,v)} B_w(x)L(l)\sqrt{m_s(t)}
 \ll P(w) 2^{\Gamma w-gs+(2w-c)g}.\tag{5}
$$

### 缩小矩形

记 $w'=w-s,\ W'=2^{w'}$。对固定 $t$，$a_0,\Delta$ 各有固定的最低 $s$ 位。去掉这些位后写为 $a',\Delta'$，范围为 $a'\in S_{w'+1}$，$\Delta'$ 在长 $O(W')$ 的区间内。同一组必满足
$$
 t a'+\Delta'\equiv b_*\pmod {W'^2}
$$
其中 $b_*$ 固定，因为 $WY/2^s\ge W'^2$。下文只使用这个放宽的条件。

先处理 $\nu_2(t)\ge w'$，包括 $t=0$。这等价于 $v$ 是 $W'$ 的倍数。此时 $\Delta'$ 在模 $W'$ 意义下已定，至多有常数个选择。若 $v\ne0$，置 $\beta=\nu_2(v)\in[w',w)$。$a'$ 的低 $2w'-\beta$ 位已定，故 $m_s(t)\ll 2^{\alpha(\beta-w')}$。又
$$
 \sqrt{\mathcal R_s(u,v)}\ll W^{3\alpha/2}2^{-\alpha s/2}.
$$
给 $v$ 加上出现比例时，$H_w(v)$ 的平均上界为 $P(w)2^{g(w-\beta)+(\alpha-1)\beta}$。对 $u,x,l$ 均使用一阶矩。扣除 $(2w-c)g$ 后，总指数至多为
$$
 (2g+\alpha)w+(3\alpha/2-1-g)\beta\le(2g+\alpha)w<\Gamma w-gs.
$$
若 $v=0$，$t/W=l/u\bmod W$。写 $i=\nu_2(l)$，$l=0$ 时取 $i=w$。相同论证给出 $m_s(t)\ll 2^{\alpha(s+i)}$。对 $L(l)$ 求平均时，$i$ 个末位零相对通常的一阶矩至少节省指数 $(1+g-\alpha)i$，因为超出 $L$ 所用位数的部分仍有出现比例带来的节省。这足以抵消 $\alpha i/2$。余下的指数为 $(g+5\alpha/2-1)w<\Gamma w-gs$。

### 剩余的组

下设 $\beta=\nu_2(v)<w'$。把上述矩形分成常数个边长不超过 $W'/4$ 的小矩形。在每个小矩形内，同一个组的所有点共线。事实上任意三点所成的两个差向量的行列式是 $W'^2$ 的倍数，绝对值严格小于 $W'^2$。只有一个点的情形无需额外估计。

对含有至少两个点的小矩形，把差向量所在的直线与格子
$\{(a,b):ta\equiv b\bmod W'^2\}$ 相交，这里差向量的第二坐标取 $\Delta'$ 差的负值。取交集的一维格子的生成元 $(a,b)$，使 $a>0$。没有竖直方向的非零小差向量，且 $b\ne0$，因为 $\beta<w'$ 且 $a<W'$。令这些点沿生成元的整数参数的跨度落在 $[2^e,2^{e+1})$，$h=\nu_2(a)$，则
$$
 ta\equiv b\bmod W'^2,\quad
 0<a,\ |b|\ll 2^{w'-e},\quad
 \nu_2(b)=h+\beta,\quad h+\beta\le w'-e+O(1).\tag{6}
$$
同时组内点数至多为 $O(2^{\alpha e})$。这是因为第一坐标固定最低 $h$ 位后，随后 $e$ 位随参数按奇数公差遍历，至多重复常数次，且这段必须合法。若段尾超出可用长度，也只差常数位。以下对所有 $e,h,\beta$ 的可能值求和，最大组的重数只需用其中相应小矩形的上界乘一个常数。

给定 $u,v$，$t$ 的低 $w$ 位已定。由 (6)，还可控制高于此的某一段。在具有同一个 $e,h$ 的各个例子间，若两个 $t$ 在模
$$
 2^d,\qquad d=\min(2w'-h,\max(0,2w'-2e-2h+C_1))
$$
下相同，则它们在模 $2^{2w'-h}$ 下也相同。这里 $C_1$ 为充分大的绝对常数。确实，先将 (6) 中的 $a,b$ 同时除以 $2^h$，所得分母为奇数。若 $d<2w'-h$，两个分数交叉相乘的差是 $2^d$ 的倍数，绝对值小于 $2^d$，故为零。若 $d=2w'-h$ 则无需证明。

于是令 $D_1=\max(0,w-2s-h)$。在 $t$ 的高 $w$ 位中有一段长度至少为
$$
 D_2=\min(2e,D_1)-O(1)
$$
的比特由低位确定，取非负长度。这段的最高位不会超过高段的前 $w-2s$ 位，故在 $L(l)$ 所用的位以内。由
$$
 t_1=u^{-1}\left(l-t_0 x+(v-t_0u)/W\right)\bmod W,\qquad
 t=t_0+Wt_1,\quad 0\le t_0<W,
$$
给定更低位后，$l$ 的这段成为 $x$ 对应段的仿射函数，乘数为 $t_0$。对 $B_w(x)L(l)$ 按此分段。用 $L$ 的上确界，或对两段用柯西不等式和至多 $2^{\min(\beta,D_2)}$ 的原像数，与通常的一阶矩比较，分别可节省指数
$$
 A D_2,\qquad B D_2-\min(\beta,D_2)/2,\qquad
 A=1+g-\alpha,\quad B=1+2g-\alpha .\tag{7}
$$
例如第二种，给定 $x$ 后 $l$ 只有一个选法，故有出现比例 $2^{-D_2}$，两段二阶矩的开根号乘积至多为 $P(w)2^{\alpha D_2+\min(\beta,D_2)/2}$。其他段从高位向低位依次按一阶矩平均。

若 $D_1\ge2e$，因 $2A>\alpha/2$，节省足以抵消重数开根号。若 $D_1<2e$ 但 $AD_1\ge\alpha e/2$ 或 $BD_1-\beta/2\ge\alpha e/2$，也是如此。此时剩下的 $u,v$ 平均正是引理 1 可处理的量。

### 受限段过短时

只剩
$$
 D_1<\frac{\alpha e}{2A},\qquad
 \beta>2BD_1-\alpha e.\tag{8}
$$
此时不再对 $x,l$ 利用 (7)。由 (6)，除以 $2^h$ 后的分母长至多 $s+D_1-e+O(1)$ 位，分子还含有 $2^\beta$ 的因子。因此 $t_0\bmod W$ 最多有
$$
 O\left(2^{2(s+D_1-e)-\beta}\right)
$$
种可能，因 $2w'-h\ge w$ 时每个分数确定一个 $t_0$。如果 $2w'-h<w$，还需要处理模数不足的情形，下面给出这一修正。

对任何固定的 $t_0$，在 $v=t_0u\bmod W$ 的限制下，有
$$
 \mathbb E_{u,v} B_w(u)H_w(v)\mathbf1_{\{v=t_0 u\bmod W\}}
 \ll P(w)2^{(\alpha-1)w+g\beta}.
$$
这是因为给定 $u$，$v$ 只有一个值。$u$ 的高 $\beta$ 位用一阶矩，$v$ 的低 $\beta$ 位全零，其余对应的两段用二阶矩和乘数为奇数的置换。再用 $\sqrt{\mathcal R_s}\ll W^{3\alpha/2}2^{-\alpha s/2}$ 和重数开根号的 $O(2^{\alpha e/2})$，若 $2w'-h\ge w$，则总指数扣除 $(2w-c)g$ 后至多为
$$
 (5\alpha/2-1)w+(2-\alpha/2)s
   +2D_1-(2-\alpha/2)e-(1-g)\beta.
$$
最后三项之和不为正。用 (8) 代入，得到上界
$$
 \left((2-2(1-g)B)\frac{\alpha}{2A}
            -2+\alpha/2+(1-g)\alpha\right)e<0 .
$$

若 $2w'-h<w$，则 $D_1=0$，记 $i=w-(2w'-h)>0$。每个分数确实可能给出 $2^i$ 个 $t_0$，但除以 $2^h$ 后的分子、分母长度上界均应改为 $s-i-e+O(1)$，故上述总数的上界仍成立，且还节省 $2^i$。最后用
$$
 (5\alpha/2-1)w+(2-\alpha/2)s<\Gamma w-gs
 \qquad (s\le0.19w)
$$
即得 (5)。所有数值比较可用 [steps.py](steps.py) 的有理数计算核查。
