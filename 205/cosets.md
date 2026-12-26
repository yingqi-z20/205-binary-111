# 低位计数函数的平方平均

本页证明一个可以用于[同时看首尾两段](joint548.md)的估计。它允许在每一个低位剩余类中，任意选择最不利的一个频率。思路是把中间字的平方按连续增加的位数取条件平均，对各平均值开平方后再作差。这样在每一层，只需要控制固定同样多低位后的乘法特征和。

设 $S_j$ 为允许前导零的 $j$ 位无 $111$ 字集，$2^\alpha=\lambda$ 为 $x^3=x^2+x+1$ 的正根，$\delta=1-\alpha$。令 $N$ 为二次幂，$K=3+\log_2 N$，定义
$$
 f(t)=\mathbf1_{205\cdot9^t\bmod2^K\in S_K},\quad
 \widehat f(a)=\frac1N\sum_{t\bmod N} f(t)e(-at/N),\quad
 \mu=\widehat f(0)\asymp N^{-\delta},\qquad e(x)=\exp(2\pi\mathrm ix).
$$
因 $9$ 在模 $2^K$ 下的阶为 $N$，每个模 $2^K$ 余 $5\bmod8$ 的数恰好出现一次。所有平均和范数默认使用相应有限集上的均匀概率测度。

**定理。** 取 $D\mid N$，$D\ge2$，以及固定的 $0<\omega<1/3$。记
$$
 \begin{aligned}
 g&=0.32875,\qquad \zeta=0.2962,\qquad
 \theta=\alpha-(1+\zeta)/2,\qquad c=0.1202,\\
 a_*&=(1-\omega)/2,\qquad q=(\alpha-g)a_*+\alpha\omega/2,\\
 s_*&=\max\{a_*,a_*+\omega-2c(a_*-\omega)\}.
 \end{aligned}
$$
对于 $2\le U\le D$ 的任意二次幂，成立
$$
 \boxed{\displaystyle
 \sum_{\substack{h_0\bmod U\\h_0\ \mathrm{odd}}}
  \max_{\substack{h\bmod D\\h\equiv h_0\bmod U}}
  |\widehat f(hN/D)|^2
 \ll \mu^2 P(k) D^{-2q}\max(U,D^{s_*}).} \tag{1}
$$
这里 $k=3+\log_2 D$，$P(k)$ 表示可逐行变化的多项式因子 $(1+k)^{O(1)}$，隐常数可依赖于 $\omega$。另外逐个奇数 $h$ 有
$$
 |\widehat f(hN/D)|\ll\mu P(k)D^{-\theta}. \tag{2}
$$

## 一、两种乘法特征估计

使用[矩阵定义和整数证书](grid.md)的 $H_i,B_i$。令 $F_i$ 是固定初末状态时合法字的未归一化加法傅里叶和。下文只需要
$$
 |F_i(t)|\le H_i(t)\le B_i(t),\qquad
 \|B_i\|_1\ll P(i)2^{gi},\quad
 \|B_i\|_2\ll P(i)2^{\alpha i/2},\quad
 \|B_i\|_\infty\ll 2^{\alpha i}.
$$
把整数参数的比特切成固定数目的连续段时，$B$ 不超过各段 $B$ 的乘积。由[七段估计](seven.md)的式 (2)，对任意保持最低共同位数的置换 $\pi$，还有
$$
 \mathbb E_{t\bmod2^i} B_i(t)\mathbf1_{\pi(t)\in S_i}
 \ll P(i)2^{\zeta i}. \tag{3}
$$
该文用可逆仿射函数表述，证明只用到每个二叉节点的两个子标记不同。也可直接用[平方根树估计](tree.md)及 [B 的插值上界](grid.md)。

**完整单位群上的卷积。** 记 $G_i=(\mathbb Z/2^i\mathbb Z)^\times$，$S_i$ 限于奇数时仍以 $\mathbf1_{S_i}$ 表示其示性函数。对 $h\in G_i$，有
$$
 \left\|\mathbb E_{u\in G_i}\mathbf1_{S_i}(u)B_i(hu^{-1})\right\|_{2,h}
 \ll P(i)2^{(g-\delta)i}. \tag{4}
$$

先设一个乘法特征的最小模数为 $2^j$，$j\le i$，即通过约化到 $G_j$ 得到，且不能再降。它在 $\mathbf1_{S_i}$ 上的归一化系数的模至多为
$$
 P(i)2^{-\delta i-\theta j}. \tag{5}
$$
这是[相关性估计](correlation.md)的式 (14)。简述如下。常特征用 $j=0$，$j\le2$ 都是直接计数。否则先按状态处理最高 $i-j$ 位，有 $O(2^{\alpha(i-j)})$ 种补法。设 $b=\lfloor j/2\rfloor$，把低 $j$ 位写成 $x+2^{j-b}y$。特征在此数的值是其在 $x$ 上的值乘以 $e(Cx^{-1}y/2^b)$，$C$ 为奇数。因为 $1+2^{j-b}z$ 上的乘法对应 $z$ 的加法，最小模数保证系数为奇。故对 $y$ 的和用 $H_b(Cx^{-1})$ 控制。对合法奇数 $x$ 用 (3)，把逆元置换在偶数上以恒等映射补齐，至多为 $P(i)2^{(1+\zeta)b}$。这就给出 (5)。固定最低三位和末状态不影响证明，因而按[七段估计](seven.md)第二节归约，(2) 也成立。

对 $B_i$，最小模数整除 $2^j$ 的全部系数的平方和开根号至多为 $P(i)2^{g(i-j)+\alpha j/2}$。事实上它等于先平均掉高 $i-j$ 位后的二范数，用分段及一阶、二阶矩即可。卷积系数是两个系数之积，故按 $j$ 分组后用 (5) 和 Parseval 等式，每组对 (4) 的贡献为
$$
 \ll P(i)2^{(g-\delta)i}2^{-(\theta-\alpha/2+g)j}.
$$
因为 $\theta-\alpha/2+g>c$，对 $j$ 求和得 (4)。

**固定一段低位后的估计。** 设 $1\le l<r$，令 $d=l+1$，$t=r-d$，$V=2^d$，$R=2^r$。此处只用到 $r-l$ 足够大的情形。固定奇数 $u\bmod V$。对任意最小模数恰为 $2^{r+l}$ 的乘法特征 $\psi$，
$$
 \left|\mathbb E_{\substack{0\le a<R\\a\equiv u\bmod V}}
           \mathbf1_{S_r}(a)\psi(a)\right|
 \ll P(r) 2^{-(\delta+\theta)t}. \tag{6}
$$
注意 $a$ 取指定区间中的整数，特征的模数大于 $R$。

取 $b=\lceil(r+l)/2\rceil$，$p=r-b$。写 $a=x+2^b y$，$x=u+V x'$，$0\le x'<2^{b-d}$，$0\le y<2^p$。因 $2b\ge r+l$，
$$
 \psi(a)=\psi(x)e(C'x^{-1}y/2^{p+l})
$$
且 $C'$ 为奇。对 $y$ 求和后，由于 $H_p$ 的参数可取实数，其模至多为
$$
 B_p\big(\lfloor(C'x^{-1}\bmod 2^{p+l})/2^l\rfloor\big).
$$
这个整数参数的最低一位固定，因为 $x\bmod2^{l+1}$ 固定。其余 $p-1$ 位与 $x'$ 的最低 $p-1$ 位通过保持最低共同位数的置换对应。确实，两逆元之差的 $2$ 进赋值等于两变量之差的赋值。又 $b-d$ 为 $p-1$ 或 $p$，所以分出最低一位后，用 (3) 对合法 $x'$ 求和，得到 $O(P(r)2^{(1+\zeta)p})$。各段交界处只需分有限种状态。以 $2^t$ 归一化，并用 $2p=t+O(1)$，即得 (6)。

## 二、在中间段按层开平方

令 $k=2r+w$，选取与 $k$ 同奇偶性的 $w=\omega k+O(1)$，记 $R=2^r,W=2^w$。于是 $r>w$，可假定 $r-w$ 足够大，有界情形可并入常数。

按[七段估计](seven.md)的式 (4) 及第三节，将低 $k$ 位写成 $x=a+Rb+RW y$，固定三段交界处状态。给定奇数 $h$ 和奇数 $a\bmod R$，唯一确定 $0\le z<R$ 及 $s\bmod W$ 满足
$$
 h\equiv Aza+Rs\pmod{RW}, \tag{7}
$$
其中 $A$ 为固定奇数，$C=A^{-1}\bmod RW$。该文给出的中间段和为
$$
 Q(\xi,s)=\sum_{b\in\mathcal B}
  e\left(\frac{\xi b}{W}+\frac{Cs a^{-1}b}{W}
     -\frac{z a^{-1}b^2}{2W}\right),\qquad \xi=z/R .
$$
这里 $\mathcal B$ 是指定初末状态的合法 $w$ 位字集，逆元取模 $2W$。下文把 $a,z$ 当作 $Q$ 的隐含参数，允许 $0\le\xi\le1$。由最高段的加法和上界及对 $a$ 的三角不等式，$|\widehat f(hN/D)|/\mu$ 至多为有限个以下量之和的常数倍，
$$
 2^{-\alpha k}R\,
 \mathbb E_{a\in G_r}\mathbf1_{S_r}(a) B_r(z)|Q(z/R,s)| . \tag{8}
$$
求和中 $a,z$ 均取标准非负代表。这里已在非负表达式中把 $a$ 放宽到所有合法奇数。

为去掉 $\xi$ 对高位的依赖，取
$$
 L(s)=2|Q(0,s)|^2+2\int_0^1|\partial_\xi Q(\xi,s)|^2\,d\xi.
$$
由微积分基本定理和柯西不等式，$|Q(z/R,s)|^2\le L(s)$。又因 $Ca^{-1}$ 为奇数，正交性给出 $\mathbb E_s L(s)\ll |\mathcal B|\ll W^\alpha$，且这个平均与 $a,z$ 无关。

对 $0\le l\le w$，定义
$$
 P_l(s)=\sqrt{\mathbb E[L(s')\mid s'\equiv s\bmod2^l]} .
$$
展开 $L$ 后，$b,b'\in\mathcal B$ 对应的项能保留下来，必须满足 $2^{w-l}\mid b-b'$。因此 $P_l$ 仅依赖于 $s\bmod2^l$ 和 $a,z\bmod 2^{l+1}$。这里二次项用到 $2^{w-l}\mid b^2-b'^2$，关于 $\xi$ 的积分因子则只依赖于 $b,b'$。

对于 $l\ge1$ 令
$$
 D_l(s)=P_l(s)-\mathbb E[P_l(s')\mid s'\equiv s\bmod2^{l-1}].
$$
由柯西不等式，所减去的条件平均不超过 $P_{l-1}(s)$，所以
$$
 |Q(z/R,s)|\le P_w(s)\le P_0+\sum_{l=1}^w D_l(s). \tag{9}
$$
这是有符号的上界。$D_l$ 的傅里叶展开只含模 $2^l$ 的奇数频率。记 $u=a\bmod 2^{l+1},v=z\bmod 2^{l+1}$，则
$$
 D_l(s)=\sum_{\substack{j\bmod2^l\\j\ \mathrm{odd}}}
   b_j(u,v)e(js/2^l),\qquad
 \sum_j|b_j(u,v)|^2\le\mathbb E_s P_l(s)^2\ll W^\alpha. \tag{10}
$$
最后一步用的是条件期望为正交投影。不对 $D_l$ 中的每一项单独换成绝对值，而将 (9) 整体乘以 (8) 中的非负权。

## 三、同一模数内的平方平均

先取 $U$ 为不小于 $R$ 的二次幂，且
$$
 U\ge RW\,2^{-2c(r-w)}. \tag{11}
$$
取 $h\bmod U$ 在奇数上均匀分布，允许把每个 $h$ 任意提升到模 $D$。我们对 (8) 取这个概率空间上的二范数。因 $RW\mid D$，式 (7) 在提升后定义良好。若 $U>RW$，可直接按 $h\bmod RW$ 平均。

$P_0$ 项由 (4) 至多贡献
$$
 \ll P(k)2^{-\alpha k}R\, W^{\alpha/2} 2^{(g-\delta)r}. \tag{12}
$$
原因是 $h\bmod R$ 均匀且 $z\equiv A^{-1}h a^{-1}\bmod R$。

固定 $l\ge1$，沿用 (6) 的 $d,t,V$。先固定 $h\bmod V$，再固定 $a\bmod V=u$，于是 $v\equiv h/(Au)\bmod V$ 已知。固定 (10) 的一个奇数 $j$。有最小模数为 $R2^l$ 的乘法特征 $\chi_j$ 使得
$$
 \chi_j(1+Ry)=e(jhy/2^l).
$$
右侧只需已固定的 $h\bmod V$。因 $r\ge l$，这是子群上的特征，可延拓到有限交换群全体。也可直接取模 $R2^l$ 的奇数群中在 $1+2^{r+l-1}$ 上非平凡的特征，其在这个子群上给出一个奇系数，再取合适奇次幂。由 (7)，
$$
 e(js/2^l)=\chi_j(h)\,\overline{\chi_j(Aaz)} . \tag{13}
$$
事实上 $h/(Aaz)\equiv1+Rs h^{-1}\pmod{R2^l}$。

对 $h'\equiv h\bmod V$、$0\le h'<R$，写
$$
 T_j(h')=\mathbb E_{a\equiv u\bmod V}
   \mathbf1_{S_r}(a)\overline{\chi_j(a)}
   B_r(z)\overline{\chi_j(z)},\qquad
 z\equiv h'/(Aa)\pmod R,
$$
这里 $a,z$ 始终取在 $[0,R)$。有
$$
 \|T_j\|_{2,h'}\ll P(k)\,\mathbf1_{S_d}(u) B_d(v)
           2^{(g-\delta)t-ct}. \tag{14}
$$

为证明 (14)，把两个陪集 $a\equiv u$、$z\equiv v$ 分别乘以固定单位，化成 $G_r$ 中的子群 $1+V\mathbb Z\bmod R$。上式是两个函数在该子群上的卷积，输出变量也只多一个固定单位乘数。对第一个函数，任何归一化傅里叶系数的模由 (6) 控制。因为所乘的子群特征可延拓为模 $R$ 的特征，与 $\overline{\chi_j}$ 相乘仍有最小模数 $R2^l$。若 $u\notin S_d$，这个函数为零。对第二个函数用二范数，按比特分段后至多为 $P(k) B_d(v)2^{\alpha t/2}$。两者相乘，由 Parseval 及 $\theta-\alpha/2+g>c$ 得 (14)。这里对 $B_r$ 的分段只用于范数估计，未在带符号的和中把它换成另一个权。

还需对 $j$ 求和。固定 $h'=h\bmod R$ 后，写提升后的 $h=h'+R y$。在 (13) 中，
$$
 \chi_j(h)=\chi_j(h')e(jy/2^l).
$$
其余依赖 $h'$ 的系数均与 $y$ 无关。$y\bmod(U/R)$ 在所有剩余类中均匀分布。如果 $U/R<2^l$，即使每项按最不利的方式选择提升值，其平方平均也至多是对全部 $y\bmod 2^l$ 作平方平均的 $R2^l/U$ 倍。若 $U/R\ge2^l$，两者相等。由 (10)、(13)、(14)，条件于 $h\bmod V$ 及 $u$ 时，(8) 的期望部分用 $D_l$ 替代 $|Q|$ 后的二范数，至多为
$$
 P(k)\,\mathbf1_{S_d}(u) B_d(v)\,2^{(g-\delta)t} W^{\alpha/2}
        2^{-ct}\max(1,R2^l/U)^{1/2}. \tag{15}
$$
这里先对 $y$ 用正交性，然后才对 $h'$ 用 (14)。因 $l\le w$，$t=r-l-1$，由 (11) 知最后两个因子的乘积为 $O(1)$。

对奇数 $u\bmod V$ 取平均时用二范数的三角不等式，最后在 $h\bmod V$ 上取二范数。因 $v=h/(Au)\bmod V$，对 $\mathbf1_{S_d}(u)B_d(v)$ 用 (4)，得到因子 $P(k)2^{(g-\delta)d}$。又 $d+t=r$，所以 (15) 乘上 (8) 的外部因子后，至多与 (12) 同阶。对 $l$ 求和只额外损失一个多项式因子。

因为 (12) 等于
$$
 P(k)2^{-(\alpha-g)r-\alpha w/2}\ll P(k)D^{-q},
$$
取各个剩余类内使系数模最大的提升值，再把平均改回求和，就证明了 (11) 下的 (1)。一般的 $U$ 若不满足要求，取满足 (11) 且至少为 $R$ 的最小二次幂 $U_0$。有 $U_0\asymp D^{s_*}$，且对大 $D$ 有 $U_0\le D$。每个模 $U$ 的剩余类中取一个代表，仍落在互不相同的模 $U_0$ 的剩余类。增补其他剩余类后上界只会增加。这就得到 (1)。

[复核程序](cosets.py)用有理数核对指数和常数，并在小参数下用整数和分数检查中间层的同余、条件平均的依赖范围及乘法特征的相位恒等式。
