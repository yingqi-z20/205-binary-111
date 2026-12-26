# 可能成功的指数在长区间中有多少

令 $S_j$ 为允许前导零的长 $j$ 的无 $111$ 二进制字所表示的整数集。设
$$
 X_m=205\cdot3^m,\qquad E=\{m\ge1:(X_m)_2\text{ 中没有 }111\}.
$$
以下给出一个稀疏性结论。它并不推出 $E$ 为空。

**结论。** 无需外部逼近定理，存在无穷多个二次幂 $N$，使任意连续 $N$ 个正整数构成的区间 $I$ 都满足
$$
 \boxed{|E\cap I|\ll N^{0.799997}.} \tag{1}
$$
若引用[曲线周期子空间定理的推论 (A)](logangles.md)，(1) 对所有 $N$ 成立。此时先证充分大的二次幂，再把区间延长到最近的更大二次幂即可。

这个证明沿用[首尾两段的基本方法](joint573.md)和[两份共平移四元组的估计](joint626.md)，在最低约 $\log_2 N$ 位中，给上方约 $31.3\%$ 的比特改用较宽松的权。这样会增加平均候选数，但改善某些傅里叶矩，使我们可同时检查更多最高位。另一个问题是需要控制的相交集比乘数均匀分布的位数更长，下面用两条共用一对变量的奇偶关系处理。

## 一、首段与低位权

用[局部不等式](filters.md)的规则 0 和 1，记增长指数为 $\alpha,A$，$\delta=1-\alpha$。设
$$
 N=2^n,\quad p=0.313075,\quad \epsilon=10^{-8},\quad
 \gamma=1-p-5\epsilon,\quad r=\lfloor pn\rfloor,\quad R=2^r,\quad
 H=2^{\lfloor\gamma n\rfloor},\quad B=\lfloor N^{\gamma+2\epsilon}\rfloor.
$$
记 $T=1/p-3=0.19412\ldots$。写 $\prec$ 略去 $2^{o(n)}$ 因子。奇数 $m$ 已由最低三位排除，故写 $m=2t$。将 $X_{2t}$ 模 $8N$ 看作 $n+3$ 位字，最低 $n+3-r$ 位用规则 0，剩余 $r$ 位用规则 1，令 $f(t)$ 为两权之积。它以 $N$ 为周期，且 $0\le f\le1$，若 $2t\in E$ 则 $f(t)=1$。由 $9$ 的阶为 $N$，这些字恰为所有模八余五的字，故
$$
 \mu=\mathbb E_{t\bmod N}f(t)\asymp 2^{-\delta n+(A-\alpha)r}.
$$
固定最低三位 $101$ 不改变指数，给其后接零即可得到同阶下界。

取 $\beta=\log_2 9,\ x_0=\log_2 205$，用[旋转筛引理](angle-sieve.md)的 $G(x_0+\beta t)$ 检查最高 $\log_2 H$ 位，均值 $\nu=\int G\asymp H^{-\delta}$。不足的位在右侧补零。只要在所考察的尺度上证明长 $N/3$ 至 $2N$ 的任意整数区间中 $\sum_t f(t)G(x_0+\beta t)\ll N\mu\nu$ 即可，因为
$$
 1-\delta(2-p-5\epsilon)+p(A-\alpha)<0.799997 .
$$
以下用的每个小数端点均由[有理数核对](check800.py)验证。

照[首尾两段第一、二节](joint573.md)，选满足
$$
 \min_{1\le j\le 2B}\|Rj\beta\|\ge B^{-1}N^{-o(1)} \tag{2}
$$
的尺度。这里 $\|x\|$ 为到最近整数的距离。该页证明了无理数 $\beta$ 有无穷多个这样的尺度，[推论 (A)](logangles.md)给全部充分大的尺度。光滑化的证明只需 $|f|\le1$ 和上述均值，主项为 $O(N\mu\nu)$。

取 $D\mid N,\ D>R$，写 $y=\log_N D,\ d=3+\log_2 D$。令 $\mathcal R_D$ 为频率 $a\bmod N$ 中 $a/N$ 的既约分母为 $D$，且存在 $|z|\le B$ 使 $\|a/N+z\beta\|\le N^{-1+2\epsilon}$ 的那些频率。采用平均归一化的离散傅里叶系数。由[共平移估计第一节](joint626.md)的式 (2) 及[旋转筛引理](angle-sieve.md)，这一分母引起的相对误差的平方至多为常数倍的
$$
 N^{4\epsilon+(y-p)\delta}
 \sum_{a\in\mathcal R_D}|\widehat f(a)/\mu|^2. \tag{3}
$$
这里不同的 $a$ 对应的奇数 $aD/N$ 模 $D/R$ 两两不同。

若 $d\le2r$，则 $d<n+3-r$。对其余高位平均，规则 1 的总质量作为常数约掉，故低位分析与[平方平均](cosets.md)中总字长改为 $n+3-r$ 的情形完全相同。该页式 (1) 取 $\omega=0.09$，置
$$
 a_*=(1-\omega)/2,\quad
 q_*=(\alpha-0.32875)a_*+\alpha\omega/2,\quad
 s_*=\max(a_*,a_*+\omega-2\cdot0.1202(a_*-\omega)).
$$
则 (3) 至多 $\prec N^J$，其中 $J=4\epsilon+(y-p)\delta+\max(y-p,s_*y)-2q_*y$。在 $[p,2p]$ 的两端都小于 $-0.011$，故凸性给出这一整段的界。各处的取整误差都由 $\prec$ 吸收。

## 二、将大分母的误差化为相关和

以下 $d>2r$，写
$$
 d=r+b=2r+s,\quad \lambda=s/r,\quad
 0<\lambda\le1+T+O(1/r),\quad
 e_\lambda=4\epsilon/p+(1+\lambda)\delta .
$$
把 $f$ 在 $t\bmod D$ 的各类上分别平均，记所得函数为 $F_D$，在模 $2^d$ 的加法群上置 $g(205\cdot9^t)=F_D(t)$，其余位置为零。令 $\Phi(x)=\widehat g(-x)/\mu$，
$$
 L_0=\sum_{x\ {\mathrm{odd}}}|\Phi(x)|^2,\qquad
 \mathcal A(c)=\left|\sum_{x\ {\mathrm{odd}}}\Phi(x)\overline{\Phi(cx)}\right|.
$$
在低 $d$ 位中有 $w=\max(0,d-(n+3-r))$ 位用规则 1。给定这 $d$ 位，所有高位等频出现。若截断发生在块内部，按跨越截点的块分类，用[字权界及总权估计](filters.md)可得
$$
 \|g\|_\infty\ll 2^{-\delta(n+3-d)+(A-\alpha)(r-w)},\qquad
 \mathbb E g=\mu/8.
$$
于是由 Parseval，
$$
 \mathcal A(c)\le L_0\ll 2^{\delta d-(A-\alpha)w}\le2^{\delta d}. \tag{4}
$$

由[首尾两段第四节的式 (7)](joint573.md)，取 $\mathcal T\subset[0,RB/100)$，$|\mathcal T|\gg R$，其旋转 $\{\beta t\}$ 同处一条长 $1/(100B)$ 的弧内。若 $t,t'$ 独立均匀取自 $\mathcal T$，$c=9^{t-t'}\bmod2^d$，则
$$
 \sum_{a\in\mathcal R_D}|\widehat f(a)/\mu|^2
 \ll\mathbb E_c\mathcal A(c).
$$
该投影恒等式只用到 $g$ 的定义及 $9^{D/2}\equiv1+2^{d-1}\bmod2^d$。令 $\mathcal C$ 为 $c$ 的支集，$\mathcal C_i$ 为 $i$ 个支集元素的乘积集。它们均对求逆封闭且含一。由 (2)，原来分布的每个点概率 $\prec R^{-1}$，并且
$$
 R\prec|\mathcal C_i|\prec R,\qquad
 \max_z\#\{c\in\mathcal C_i:c\equiv z\bmod R\}\prec1
 \quad(1\le i\le16). \tag{5}
$$
证明同[共平移估计第三节](joint626.md)，即使取 $16$ 个因子，对应指数的直径仍小于 $RB$。所以对任何 $\mathcal C_i$ 上的均匀分布，模 $R$ 的单点概率也 $\prec R^{-1}$。由 (3)，我们只需估计
$$
 2^{r e_\lambda} R^{-1}\sum_{c\in\mathcal C}\mathcal A(c). \tag{6}
$$

## 三、分段与加法能量

置 $Q=2^b$。由于 $b\le n+3-r$，低 $b$ 位全部用规则 0。分解 $\Phi$ 时按低 $b$ 位末端连续 $1$ 的状态分类，在规则 1 的高端如有截断则再按跨越该处的块分类。对上方 $r$ 位的傅里叶和，用[矩阵范数](filters.md)控制。更明确地，对频率 $x=u+Rz$，字 $i+Qj$ 贡献的相位为
$$
 \exp(2\pi\mathrm i(ju/R+i(z+u/R)/Q)).
$$
对上段 $j$ 求和并除以 $2^{\alpha(r-w)+Aw}$，其模至多为常数倍的 $V(u)$。这个 $V$ 在 $u$ 的低 $w$ 位用 $V_{1,w}$，高 $r-w$ 位用 $V_{0,r-w}$，另允许有界个切点和长度有界的固定字段。固定字段对应的频率段可直接按常数计数。未用的更高位由前述总权估计消去。因此低段的归一化因子为 $2^{-\alpha b}$，低段集合只含奇数。

对奇数 $0\le u<R$ 记 $v=cu\bmod R$，$l_c(u)=(cu-v)/R\bmod Q$。在相关和中先对 $z\bmod Q$ 求和，即得[进位分组](ratios-energy.md)的式 (3)，具体为 $\mathcal A(c)\ll\sum_l Z_c(l)L_c(l)$ 的常数个这样的和，其中
$$
\begin{aligned}
 Z_c(l)&=\sum_{u:\ l_c(u)=l} V(u)V(v),\\
 L_c(l)&=\sup_{0\le a,a'\le1}\left|
 Q^{1-2\alpha}\sum_{\substack{i\in\mathcal B,\ i'\in\mathcal B'\\i\equiv ci'\bmod Q}}
 \exp(2\pi\mathrm i(ia-i'a'-i'l)/Q)\right|.
\end{aligned}
$$
$\mathcal B,\mathcal B'$ 为 $S_b$ 中只含奇数的子集。这里和下文若两份 $V$ 在有界个边界位置不同，给它们同时加入这些切点即可。

写 $E_j$ 为[六位加法不等式](filters.md)中的模 $2^j$ 加法能量，另记
$$
 A_j(c,h)=\{x\in S_j:cx+h\bmod2^j\in S_j\},\quad
 A_j^*(c)=\{x\in A_j(c,0):x\text{ 为奇数}\},\quad
 M_j(c)=\max_h |A_j(c,h)|/2^{(2\alpha-1)j}.
$$
照[四次矩的推导](joint603.md)第二节，先将上确界换成原点取值、边界导数和混合导数的积分，再用四次 Hölder 与正交性，
$$
 \sum_l L_c(l)^4\ll 2^{(5-8\alpha)b} E_b(A_b^*(c)).
$$
固定低 $r$ 位的四元组后，高 $s$ 位各落在某个 $A_s(c,h)$，且满足带固定进位的加法关系。由[六位加法不等式 (6)](filters.md)和各能量的几何平均界，得
$$
 \sum_l L_c(l)^4
 \ll 2^{(2\delta-0.0542)s}M_s(c)^{2.84}\,
 \mathcal E_r(c),\qquad
 \mathcal E_j(c)=2^{(5-8\alpha)j}E_j(A_j^*(c)). \tag{7}
$$
此处并不限制 $s\le r$。

## 四、相交集的两个尺度

令 $V_j=V_{0,j}$，允许按固定位置再切成常数段。定义
$$
 U_j(c)=\sum_{x\ {\mathrm{odd}}\bmod 2^j}V_j(x)V_j(cx),\qquad
 W_j=1+\sum_{l=1}^j U_l,\quad U_0=1 .
$$
对 $1\le j\le r$，在 $\mathcal C_i$ 上均匀取 $c$，或者只在模 $2^r$ 的所有奇数上均匀取 $c$，有
$$
 \sup_c U_j(c)\prec 2^{\delta j},\qquad
 \mathbb E_c U_j(c)^2\prec2^{-0.1597j}. \tag{8}
$$
第一式由柯西及[局部估计 (1)](filters.md)，第二式展开平方，四个奇数 $u,v,z,w$ 要满足 $uw=vz\bmod2^j$，且给定它们就确定了 $c\bmod2^j$。用 (5) 和四个权指数为一时的 $0.84030$ 即可。

当 $s\le r$ 时 $M_s(c)\ll W_s(c)$，见[加法能量第三节](cube-energy.md)。直接证明是把两个字集按加法特征展开，按频率的既约分母 $2^j$ 分组。频率为零给常数项，其他每组的归一化贡献至多为常数倍的 $U_j$，因为此时傅里叶和只看最低 $j$ 位，并按末端状态加上高位延伸数。

当 $s>r$，写 $t=\lambda-1,\ k=s-r=tr$。有
$$
 M_s(c)\ll W_r^{(k)}(c)+W_k(c)\sum_{j>r-k}^r U_j(c). \tag{9}
$$
其中 $W_r^{(k)}$ 允许对每个长度 $j$ 再按一个固定位置分段。证明时可先忽略低 $k$ 位与高 $r$ 位交界处的禁字条件。固定低 $k$ 位，两个高段的关系为 $y=cx+h'\bmod 2^r$，$h'$ 含从低段来的进位。按上段傅里叶频率的既约分母 $2^j$ 分组。$j>r-k$ 的组逐组估计，得到 (9) 的第二项，其中低 $k$ 位用 $M_k\ll W_k$。

对 $j\le r-k$ 的所有项要先合并再取绝对值。合并正好相当于将高段两个示性函数各自在模 $2^{r-k}$ 的类中取平均，然后算原来的相关和。每个平均至多 $O(2^{-\delta k})$，且只可能在 $S_{r-k}$ 上非零。合回低 $k$ 位，两个字的最低 $r$ 位分别属于 $S_k+2^k S_{r-k}$，满足原来的仿射关系模 $2^r$。多出的最高 $k$ 位给出 $2^k$ 倍，乘两个平均的上界正是 $O(2^{(2\alpha-1)k})$。剩下的归一化相交数再用前面的傅里叶证明，只要在字长 $k$ 处切开即可。这给出第一项。所有 $U_j$ 均可取两份相同的 $V_j$。

对每个 $c$，由这些上界选一个最大项，至多损失 $O(r^2)$。以下分两种情形。

- 单项为 $U_j$，$0\le j\le r$。由于包含常数项，可取 $U_j\ge1$。
- 双项为 $U_jU_l$，$j>r-k,\ 0\le l\le k$。其中 $U_l\ge1,\ U_jU_l\ge1$，因为第二因子可取一。

把选定的项按二次幂分组，写 $U_j\asymp 2^{xr},\ U_l\asymp2^{yr}$，单项令 $y=0$。此后 $y$ 只表示第二个权的指数。允许双项的 $x<0$。由 (8)，涉及的指数都在有界区间内，只需多项式个组。

## 五、相关事件中的能量

以下在 $\mathcal C_i$ 上取均匀分布，$i=1,2,4,8$。对任一非空的分组事件 $\mathcal D$ 写 $|\mathcal D|=R^{1-f}$，零阶小量均由 $\prec$ 吸收。按[加法能量逐段提升](cube-energy.md)及[两份四元组的式 (4)](joint626.md)，在模 $2^r$ 的均匀奇数上有
$$
 \mathbb E \mathcal E_r\prec2^{0.0486r},\qquad
 \mathbb E \mathcal E_r^2\prec2^{2\cdot0.0991 r}.
$$
第一式还有条件形式。给定模 $2^j$ 的奇数 $c_0$，$1\le j\le r$，在其模 $2^r$ 的均匀提升下，
$$
 \mathbb E[\mathcal E_r(c)\mid c_0]\prec
 \mathcal E_j(c_0) 2^{0.0486(r-j)} .
$$
确实，从 $j$ 位开始每次至多新增已有的位数，使用原逐段提升的式 (4)，总共只有 $O(\log r)$ 轮。

令 $c_*=0.0292$。在 $\mathcal C_i$ 上由 (5) 及柯西不等式可得
$$
 \mathbb E\mathbf1_{\mathcal D}\mathcal E_r(c)\prec
 2^{(0.0486-m)r},\qquad
 m=\max\{0,\ f/2-0.0505,\ x+c_*j/r,\ y+c_*l/r\}. \tag{10}
$$
单项省去最后一项。前两个选项直接来自两阶矩。对第三个，只保留 $U_j\gg2^{xr}$ 这个必要条件，换到模 $2^r$ 的均匀奇数，使用条件形式，再在 $j$ 位上用二阶矩及 (8)。指数上界为
$$
 0.0486(r-j)+0.0991j-0.1597j/2-xr
 \le 0.0486r-c_*j-xr .
$$
第四个同理。零长时权恒为一，相关选项可略去。

## 六、按斜率分组并利用乘法重数

若对给定 $c$ 每个进位 $l_c(u)$ 最多出现一次，称为单点情形，置 $K=F=0$。否则[有理斜率的行列式论证](ratios-energy.md)给出一对互素奇数 $a_0,b_0$，$a_0>0$，使每个相同进位组内的差都是 $2^{t_0}(a_0,b_0)$ 的整数倍，其中
$$
\begin{aligned}
 t_0&=\min\{v\ge0:2^{d-v}\mid ca_0-b_0\},\\
 h&=\lfloor\log_2\max(|a_0|,|b_0|)\rfloor,\qquad
 \kappa=r-t_0-h,\qquad K=\kappa/r,\\
 F&=\max(0,(r-\max(0,4h-d+t_0))/(2r)).
\end{aligned}
$$
把 $t_0,h$ 和方向分量绝对值较大的是哪一个也作为分组条件。平局任选固定一侧。

记 $\mathcal D$ 为加上这些条件后的组。可取子集 $\mathcal D'\subset\mathcal D$，保留任意给定非负权的总和至 $2^{-o(n)}$ 倍，且模 $2^d$ 的各乘积在 $\mathcal D'$ 中的有序表示数 $\prec R^{1-2F}$。说明如下。

对 $F=0$ 直接用 (5)。$F>0$ 时使用[共平移估计第四节](joint626.md)的素因子染色，保留分子分母之间没有交叉约分的有理斜率。给定有理乘积只有 $2^{o(n)}$ 个分解，并且每个斜率确定 $c\bmod R$。映到相同模 $2^d$ 乘积的那些有理乘积，模 $2^{d-t_0}$ 相同，分子分母绝对值都小于 $2^{2h+2}$。不同方向间夹角正弦 $\gg 2^{d-t_0-4h}$，故其个数 $O(1+2^{4h-d+t_0})$。这给出所说的重数界。取常权并利用 (5) 中 $|\mathcal C_{2i}|\prec R$，得
$$
 |\mathcal D|^2\prec |\mathcal D'|^2\prec R^{2-2F},\qquad f\ge F-o(1).
$$

对双项还有一个需要两两乘积的界，
$$
 f\ \ge\ F+2y-2\rho t-o(1),\qquad \rho=0.0206. \tag{11}
$$
事实上，取保留基数的 $\mathcal D'$，记 $m(z)$ 为其中两元素之商等于 $z$ 的有序表示数。商的表示数平方和等于积的表示数平方和，故
$$
 \sum_z m(z)^2\prec |\mathcal D'|^2 R^{1-2F}.
$$
在模 $2^l$ 的奇数上把 $U_l(c)$ 写成向量 $V_l$ 和其经 $c$ 置换后的内积。对这些内积之和用一次柯西，展开向量和的范数平方，再对 $z$ 用一次柯西。由 (8) 及 $z\in\mathcal C_{2i}$ 得
$$
 |\mathcal D'|^2 2^{2yr}
 \prec 2^{\delta l}\sum_z m(z)U_l(z)
 \prec 2^{\delta l}|\mathcal D'| R^{(1-2F)/2}
 R^{1/2}2^{-0.1597l/2}.
$$
由 $l\le tr$ 及 $\delta-0.1597/2<2\rho$ 得 (11)。$l=0$ 时直接用 $f\ge F-o(1)$。

先处理单点及 $4h-d+t_0>0$ 的组，称为普通组。非单点时
$$
 4K\le 1-\lambda+2F,\qquad
 3t_0+4\kappa<(2-\lambda)r .
$$
这由 $h=r-t_0-\kappa$ 代入即得。置 $K_0=0.0505+(1-\lambda)/4>0$。结合 (10)、(11)，有
$$
 \begin{array}{ll}
 K\le K_0+m+o(1)&\text{单项},\\
 K\le K_0+m-y+\rho t+o(1)&\text{双项}.
 \end{array} \tag{12}
$$
单点情形也成立，因为 $K=0$ 且 $m\ge y$。

## 七、进位的 $4/3$ 次矩

记
$$
 \omega=\max(0,\lambda-T),\qquad
 \xi=(1-\omega)0.31035+\omega\,0.27443 .
$$
此处把 $O(1/r)$ 的取整误差略去，$w/r=\omega+O(1/r)$。记
$$
 \mathcal Z=\mathbb E_c\mathbf1_{\mathcal D}\sum_l Z_c(l)^{4/3}.
$$
普通组有以下估计，$a=0.00038,\ b_*=0.05935,\ u_*=0.02545$。
$$
 \frac34\log_R\mathcal Z
 \le \frac34(2\xi-1)+0.217K+\frac34 D_*+o(1), \tag{13}
$$
单项用 $D_*=-x$。双项可取
$$
 D_*=\min\left\{
 -a(1-t)-u_*K-x,\quad -y,\quad
 -a(1-2t)-u_*K+b_*t-x-y\right\}. \tag{14}
$$
这里最后两个字母 $x,y$ 是第四节中的权的指数。

证明 (13) 时，对非单点情形沿用[进位加权矩第三节](joint603.md)的三个投影。在 $u,v$ 上各取位号 $[t_0,t_0+\kappa)$，在方向分量绝对值较大的坐标上另取最高 $\kappa$ 位。这三块互不重叠。事实上 $3t_0+4\kappa<(2-\lambda)r\le2r$ 蕴含 $t_0+2\kappa\le r$。每一块都在同一进位组内区分所有点，因为两低块的差来自奇数乘上绝对值小于 $2^\kappa$ 的非零整数，高块对应的坐标差至少 $2^{t_0+h}=2^{r-\kappa}$。

切出这三块后，将它们的矩阵权之积记作 $X$，其余记作 $Y$，故 $V(u)V(v)\le XY$。单点时取 $X=1$。对固定进位组的点用 Hölder，
$$
 Z_c(l)^{4/3}\le
 \left(\sum X^{2/5}\right)^{1/3}\sum X^{6/5}Y^{4/3}.
$$
前因子再用三次 Hölder 及投影的单射性，对三个块各有一个 $6/5$ 阶矩的 $1/9$ 次幂。各块若经过规则 0 与 1 的分界，再按分界切开，矩的和按各段相乘即可。

后面的和对进位及 $c$ 求和。每对 $u,v$ 确定 $c\bmod R$，所以用 (5) 给出因子 $\prec R^{-1}$ 后，可以放开为任意两个奇数。每个坐标每位原有代价为 $\xi_i(4/3)$，若属于三个投影块之一，连同前因子改为 $(10/9)\xi_i(6/5)$。由[局部界](filters.md)的两行数值，
$$
 \tfrac34\big((10/3)\xi_i(6/5)-3\xi_i(4/3)\big)<0.217.
$$
先不插入其他权，即得 (13) 中 $D_*=0$ 的版本。

若在原来的期望中插入 $U_j$，因 $j\le r$，放开 $u,v$ 的过程中 $U_j$ 仍由这两个字唯一确定。展开该权，多出两个奇数 $z,w$ 和同余 $uw=vz\bmod 2^j$，用[局部界 (2)](filters.md)。每个共同位的指数减少至少 $a$，每遇一个投影坐标再减少 $u_*/2$。另一方面插入的权在 $\mathcal D$ 上 $\asymp2^{xr}$。这证明单项的 $D_*=-x$，同理只插入 $U_l$ 可得 $-y$。对双项，所有低段投影都落在前 $j$ 位中，因为
$$
 t_0+\kappa\le(1-t)r/3,\qquad j>(1-t)r .
$$
两个低块各长 $\kappa$，故只插入 $U_j$ 给出 (14) 第一项。

同时插入 $U_jU_l$ 时，最低 $l$ 位有两条奇偶条件，用[局部界 (3)](filters.md)，其余至 $j$ 位有一条条件。总指数变动至多
$$
 -a(j-l)+b_*l-u_*\kappa
 \le r[-a(1-2t)+b_*t-u_*K] .
$$
再除去插入的权，得到 (14) 最后一项。双项的 $U_l$ 与进位下标 $l$ 无关。以上分段均先把切点合并，已知低位后从高段起求和，故条件的进位不影响上界。

## 八、普通组的端点

由 (7)、(10)、(13)，四次与 $4/3$ 次 Hölder 给出 (6) 中普通组对数以 $R$ 为底的上界，略去 $o(1)$ 后为
$$
\begin{aligned}
 J&=J_0+0.217 K-m/4+0.71(x+y)+0.75D_* ,\\
 J_0&=e_\lambda+0.75(2\xi-1)+
 \tfrac14[0.0486+(2\delta-0.0542)\lambda].
\end{aligned} \tag{15}
$$
单项时 $x\ge0,\ y=0$，由 (12) 得 $J\le J_0+0.217K_0$。这是以 $\lambda=T$ 为分界的分段线性函数，在 $0,T,1,1+T$ 的值均小于 $-0.0046$。

双项时置
$$
 h_*=\frac{0.217-0.46u_*}{1+u_*},\quad
 P=0.04+h_*,\quad Q_*=0.29-h_*,\quad L=0.42 .
$$
三个正权的和为 $0.75$，用它们依次乘 (14) 中的三个量再相加，作为 $0.75D_*$ 的上界。此时 $K$ 的系数为 $h_*$，$x,y$ 的系数分别为 $0.25-h_*,h_*$。代入 (12) 消去 $y$，用 $m\ge x+c_*(1-t)$ 消去 $x$，得
$$
 J\le J_0+h_*(K_0+\rho t)
 -(0.25-h_*)c_*(1-t)
 -(P+L)a(1-t)+L(a+b_*)t .
$$
这是 $0\le t\le T$ 上的线性函数。用 $\delta\le0.1208536$，在 $0,T$ 的值分别小于 $-0.01875,-0.000369$。因此对所有普通组有 $J<-0.00036$，并留有严格余量。

## 九、剩余组

令
$$
 Y_i=2^{r e_\lambda}R^{-1}\sum_{c\in\mathcal C_i}\mathcal A(c).
$$
由 (4)、(5)，$Y_i\prec R^{0.652}$，因为
$e_\lambda+\delta(2+\lambda)<0.652$。对 $i=1,2,4$，按第六节对 $4h-d+t_0\le0$ 的每组取保留 $\mathcal A$ 总和的子集 $\mathcal D'$，此时 $F=1/2$，其乘积重数 $\prec1$，商的表示数满足 $\sum m(z)^2\prec |\mathcal D'|^2\prec R$。将各相关内积乘单位相位后，再用两次柯西，见[共平移估计第四节](joint626.md)，得到
$$
 \left(\sum_{\mathcal D'}\mathcal A(c)\right)^2
 \prec L_0 R^{1/2}
 \left(L_0\sum_{\mathcal C_{2i}}\mathcal A(c)\right)^{1/2}.
$$
因此连同普通组得到
$$
 Y_i\prec R^{-0.00036}
       +R^{-1/2+0.75\cdot0.652}Y_{2i}^{1/4}.
$$
从 $Y_8$ 开始连续三次，所用指数依次为 $0.652,0.152,0.027,-0.00036$。故 (6) 至多 $\prec R^{-0.00036}$，这使得各大分母的相对误差平方都 $\prec N^{-0.0001}$。对所有分母开方再求和仍趋零，证明 (1)。

[有理端点核对](check800.py)覆盖了这里的数值合并。[局部证书与复算命令](filters.md)给出新用到的矩阵、标量与能量不等式。这个界只限制任意长区间中可能的解数，允许解很少、只有一个或完全不存在。
