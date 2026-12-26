# 无条件地同时检验增长的首尾两段

设 $X_m=205\cdot3^m$，$E=\{m\ge1:(X_m)_2\text{ 不含 }111\}$。本文中首段和尾段各自检查，不要求两段之间的任何数位通过。下述结论无需关于对数的外部丢番图逼近结果。

**一个具体结论。** 有无穷多个二次幂 $N$，使得在 $N\le m<2N$ 内，若检查 $X_m$ 的最低 $\log_2 N+3$ 位和最高 $\lfloor(2/5)\log_2 N\rfloor$ 位，则通过两项检查的指数个数为
$$
 \asymp N^{1-(7/5)(1-\alpha)}=N^{0.8308049902\ldots}\cdot\Theta(1),
 \qquad \alpha=\log_2\lambda,\quad \lambda^3=\lambda^2+\lambda+1,\quad \lambda>1.
$$
若只用纸笔论证，可将 $2/5$ 改为 $1/3$，相应地将 $7/5$ 改为 $4/3$。这里的下界仅针对首尾两段。上界则也适用于 $E$ 在同一区间中的元素个数。

## 一、精确的陈述

下文 $t$ 是正整数，$m=2t$，$\beta=\log_2 9$，$\delta=1-\alpha$，$e(x)=\exp(2\pi\mathrm i x)$。令 $N=2^k$，$K=k+3$，$h=\lfloor\gamma k\rfloor$，$H=2^h$，$S_j$ 表示长度 $j$ 的无 $111$ 二进制串的数值集合。定义
$$
 f(t)=1_{205\cdot 9^t\bmod 2^K\in S_K},\qquad
 G(x)=1_{\lfloor 2^{h-1+\{x\}}\rfloor\in S_h}.
$$
当 $X_m$ 字长小于 $h$ 时，最高位检查约定在右侧补零。这对是否含 $111$ 无影响。$f$ 以 $N$ 为周期，由 $\nu_2(9^u-1)=3+\nu_2(u)$ 知
$$
 \mu=\frac1N\sum_{t=1}^N f(t)
 =\frac{|\{x\in S_K:x\equiv5\pmod8\}|}N\asymp N^{-\delta}.
$$
$G$ 是圆周上 $O(H^\alpha)$ 个区间的示性函数。允许的首位为 $1$ 的字至少有 $|S_{h-2}|$ 个，可选开头为 $10$。每个字对应长度 $\asymp H^{-1}$ 的区间，故
$$
 \nu=\int_0^1G(x)\,dx\asymp H^{-\delta}.
$$

**定理。** 令
$$
 \theta=\tfrac12(2\alpha-1-g+\kappa)=0.2310710349\ldots,
 \qquad 0<\gamma<\frac{2\theta}{2-\alpha}=0.4123126149\ldots ,
$$
其中 $g=\tfrac12\log_2(1587/1000)$，$\kappa=\tfrac12\log_2(20/19)$。存在无穷多个二次幂 $N$，对每个这样的 $N$、任意 $N/3\le n\le2N$、任意连续 $n$ 个正整数所成区间 $I$、任意实数 $x_0$，有
$$
 \sum_{t\in I} f(t)G(x_0+\beta t)
 =n\mu\nu\big(1+O_\gamma(N^{-\eta})\big)
 \tag{1}
$$
其中 $\eta>0$ 只依赖于 $\gamma$。事实上对任意固定无理数 $\beta$ 也成立，所用的无穷子列可以依赖于它。若不使用[矩阵整数证书](fourier.md)，仅用正交性和柯西不等式，定理中的 $\theta$ 可取 $\alpha/2-1/4$，此时 $2\theta/(2-\alpha)>1/3$。取 $x_0=\log_2 205$ 和 $I=[N/2,N)\cap\mathbb Z$，再注意奇数指数末三位必为 $111$，就得到文首的结论。

## 二、低位函数的傅里叶系数

记
$$
 \widehat f(a)=\frac1N\sum_{t=1}^N f(t)e(-at/N).
$$
若 $a/N$ 的既约分母为 $D$，则
$$
 |\widehat f(a)|\ll\mu D^{-\theta}. \tag{2}
$$

当 $D=1$ 时显然。其余情形写 $D=2^{j-3}$，$4\le j\le K$，$a/N=b/D$，$b$ 为奇数。按 $x=X_{2t}\bmod2^j$ 分组。$x\equiv5\pmod8$，且 $x$ 唯一确定 $t\bmod D$，记它为 $t_j(x)$。给定 $x\in S_j$，满足 $f(t)=1$ 的高 $K-j$ 位的补法有 $O(\lambda^{K-j})$ 种，其准确个数只取决于 $x$ 左端连续的 $1$ 的个数 $0,1,2$，每种补法对应恰一个 $t\bmod N$。

设 $l=\lfloor j/2\rfloor$，$M=2^l$。可设 $l\ge3$，小的 $j$ 通过常数处理。写 $x=u+2^{j-l}v$，按 $u$ 左端和 $v$ 左端连续的 $1$ 的个数分类。各类中，允许的 $v$ 组成固定的集合 $V$，其条件是 $l$ 位内部没有 $111$，满足与 $u$ 的交界条件，且开头连续的 $1$ 的个数已指定。因为 $2(j-l)\ge j$，映射
$$
 z\longmapsto 1+2^{j-l}z\pmod{2^j}
$$
把模 $M$ 的加法群单射到 $9$ 生成的乘法群。比值 $x/u$ 正是这个映射在 $z=vu^{-1}\bmod M$ 的值。特征 $9^t\mapsto e(-bt/D)$ 在整个群上单射，所以在上述子群上表现为 $e(-cz/M)$，其中 $c$ 为某个固定的奇数。因此
$$
 e(-bt_j(x)/D)= e(-bt_j(u)/D) e(-cu^{-1}v/M).
$$
该类求和的模至多为
$$
 \sum_{u\in S_{j-l},\ u\equiv5\bmod8}
 \left|\sum_{v\in V} e(-cu^{-1}v/M)\right|. \tag{3}
$$

**纸笔估计。** $u\mapsto cu^{-1}\bmod M$ 至多二对一。用柯西不等式及离散正交性，(3) 至多为
$O((\lambda^{j-l} M\lambda^l)^{1/2})=O(2^{(\alpha/2+1/4)j})$。再乘上 $O(\lambda^{K-j}/N)$，就有 (2) 的纸笔版本。

**加强估计。** $u\mapsto cu^{-1}\bmod M$ 保持低位的共同位数，因为 $u,u'$ 都是奇数时 $\nu_2(cu^{-1}-c(u')^{-1})=\nu_2(u-u')$，等式按模数截断。若 $j$ 为奇数，$u$ 额外的最高位至多产生两种选择。故可用[平方根路径引理](tree.md)式 (2)，把 $u$ 的低 $l$ 位当作分支标记，第一位只取奇数，未访问的分支任意补全。固定 $v$ 左端的连续 $1$ 数只需把[三状态递推](fourier.md)起始向量 $(1,1,1)^{\mathsf T}$ 替换成 $P_3(z)$ 按这项条件限制后的向量，再从高三位往低位递推。这个向量范数一致有界，最先取的三个平方根只需逐条考虑。用引理时可忽略各段之间的限制来放大上界，得到 (3) 为 $O(M^{1+g-\kappa})$。乘上 $O(\lambda^{K-j}/N)$ 即得 (2)。

## 三、选择尺度

固定充分小的 $\varepsilon>0$，使
$$
 (1+\delta)\gamma/2+\varepsilon<\theta,\qquad \gamma+2\varepsilon<1 .
$$
令 $B=\lfloor N^{\gamma+\varepsilon}\rfloor$。存在无穷多个 $N=2^k$ 以及对应的二次幂 $P\mid N$ 满足
$$
 P\asymp N^{1-\gamma-2\varepsilon},\qquad
 \|Pz\beta\|\gg 1/B \quad(1\le |z|\le 2B).
 \tag{4}
$$
$\|y\|$ 表示到最近整数的距离。

令 $P_i=2^i$，$k_i=\lfloor i/(1-\gamma-2\varepsilon)\rfloor$，$N_i=2^{k_i}$，$B_i=\lfloor N_i^{\gamma+\varepsilon}\rfloor$。$B_{i+1}/B_i$ 有固定上界 $L$。如果某个 $C>4L+2$ 下对所有充分大的 $i$ 都有
$$
 1\le q_i\le2B_i,\qquad |P_i q_i\beta-a_i|<1/(C B_i),\qquad a_i\in\mathbb Z,
$$
则
$$
 |2q_{i+1}a_i-q_i a_{i+1}|\le(4L+2)/C<1 .
$$
左边是整数，故 $a_i/(P_i q_i)$ 最终是同一个有理数，且极限是 $\beta$，矛盾。这就证明了 (4)。这个论证仅用到了 $\beta$ 无理。对 $\beta=\log_2 9$，无理性来自 $9^b\ne2^a$ 对正整数 $a,b$ 恒成立。

## 四、首段的多项式逼近

存在次数至多 $B$ 的三角多项式 $G^-\le G\le G^+$。两者的系数 $b_z$ 均满足
$$
 b_0=\nu(1+O(N^{-\varepsilon/2})),\qquad
 \max_z|b_z|\ll\nu,\qquad \sum_z|b_z|^2\ll\nu. \tag{5}
$$
这里给出构造。取 $w=N^{-\gamma-\varepsilon/2}$，把 $G$ 对应集合的各段在两端各扩大或缩小 $w$，所得示性函数记作 $G_+,G_-$。也可以将原集合按圆周距离取外、内邻域。测度变化至多为 $O(H^\alpha w)\ll\nu N^{-\varepsilon/2}$。

取大于 $10/\varepsilon$ 的固定整数 $p$，$b=\lfloor B/p\rfloor$。将 $|\sum_{j=0}^{b-1}e(jx)|^{2p}$ 除以自身积分，得到非负积分为一的核 $J$。在 $\|x\|\le1/(2b)$ 上原和的模至少为 $2b/\pi$，在其他地方至多为 $1/(2\|x\|)$，故核在 $\|x\|\ge w$ 上的积分至多为 $O_p((bw)^{1-2p})\le N^{-3}$。于是 $G^\pm=G_\pm*J\pm N^{-3}$ 满足所需的逐点不等式，端点处也成立。积分、三角不等式和 Parseval 等式给出 (5)。

## 五、同时求和

将 $f$ 与 $G^\pm$ 作傅里叶展开。对 $z=0$，在 $I$ 中每个模 $N$ 的频率的几何级数都可直接求和，得到
$$
 \frac1n\sum_{t\in I}f(t)=\mu(1+O(N^{-\theta}\log(2N))).
$$
具体地，既约分母 $D>1$ 的项各自用 (2)，而该组的归一化几何级数绝对值之和至多为 $O((D/N)\log(2N))$，再按二次幂 $D$ 求和即可。

对于 $z\ne0$，固定分母 $D$，除去系数后，归一化几何级数的绝对值之和至多为常数乘
$$
 \frac DN\log(2N)+W_D(z),\qquad
 W_D(z)=\min\left(1,\frac{D}{N\|Dz\beta\|}\right).
$$
这是因为在 $a/D+z\beta$ 中离整数最近的一项由 $W_D$ 控制，其余项按距离排序对应一个调和和。此处把分子扩大到全部模 $D$ 的剩余类。

若 $D\le P$，则 $D\mid P$，故 $W_D(z)\le W_P(z)$。由 (4)，$Pz\beta\bmod1$ 在 $|z|\le B$ 内两两相距至少为常数乘 $1/B$，其中包括 $0$。于是
$$
 \sum_{1\le|z|\le B}|b_z|\left(\frac DN\log(2N)+W_D(z)\right)
 \ll \nu\frac{PB}N\log(2N).
$$

若 $D>P$，写 $U=D/P$，则
$$
 W_D(z)=\min\left(1,\frac P{N\min_{0\le j<U}\|Pz\beta-j/U\|}\right).
$$
对每个 $j/U$，由同样的间距估计，最近一项以 $1$ 控制，其余项平方之和为 $O((PB/N)^2\sum_{a\ge1}a^{-2})$。因此 $\sum_{1\le|z|\le B}W_D(z)^2\ll U$。由 (5) 和柯西不等式，上一组带 $|b_z|$ 的和现在至多为
$$
 O\left(\nu^{1/2}(U^{1/2}+B^{1/2}(D/N)\log(2N))\right)
 \ll \nu^{1/2}U^{1/2}\log(2N).
$$
最后用到 $BP\le N$ 和 $D\le N$。

对两部分乘上 (2) 的 $\mu D^{-\theta}$，再对二次幂 $D\mid N$ 求和。因 $0<\theta<1/2$，相对于 $\mu\nu$ 的总误差为
$$
 O\left(\left(\frac{PB}N+\nu^{-1/2}N^{-\theta}(N/P)^{1/2}\right)\log(2N)\right)
 =O\left(\left(N^{-\varepsilon}+N^{(1+\delta)\gamma/2+\varepsilon-\theta}\right)\log(2N)\right).
$$
这给出幂次节省。用 $G^\pm$ 从两侧夹住原式，再用 (5) 处理常数项，便得到 (1)。

这里没有使用任何一项完整乘积无 $111$ 的假设。上述结果允许所有通过两端检查的指数在中间部分失败。
