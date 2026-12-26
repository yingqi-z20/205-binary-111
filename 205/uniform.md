# 任意长区间内同时检验增长的首尾两段

记 $X_m=205\cdot3^m$，$E=\{m\ge1:(X_m)_2\text{ 不含 }111\}$，$\lambda^3=\lambda^2+\lambda+1$，$\lambda>1$，$\alpha=\log_2\lambda$，$\delta=1-\alpha$。

**结论。** 对每个充分大的 $N$，在任意 $N$ 个连续正整数中，检查乘积的最低 $\lfloor1.27\log_2 N\rfloor$ 位及最高 $\lfloor0.08\log_2 N\rfloor$ 位，能使两段各自无 $111$ 的指数个数为
$$
 \asymp N^{1-1.35\delta},\qquad 1-1.35\delta=0.8368476691\ldots .
$$
稍微调整两段的长度，得到对任意 $N$ 项正整数区间 $I$ 的上界
$$
 |E\cap I|\ll N^{0.836612}.
 \tag{1}
$$

本页证明用 [Wu 和 Wang 2014 年论文的定理 1](https://www.sciencedirect.com/science/article/pii/S0022314X14001218) 和[整数证书](fourier.md)。对高低位同时计数的思路可对照 [Ullberg 等关于三进制缺位的研究稿](https://aixiv.online/html/2612.01664v1)。下面的证明直接给出本问题需要的两侧估计，未假设该研究稿的结果，也不依赖[较强的外部前提](both.md)。

## 一、参数

使用[首尾检查](ends.md)的记号，现将尾段长度 $K$ 和区间长度分开。奇数指数的最后三位为 $111$，只处理 $m=2t$。取
$$
 K=\lfloor\rho\log_2N\rfloor,\quad R=2^{K-3},\quad
 h=\lfloor\gamma\log_2N\rfloor,\quad H=2^h,\quad \beta=\log_2 9 .
$$
令 $S_j$ 是 $j$ 位无 $111$ 二进制字的数值集合，允许左侧补零。令
$$
 f(t)=1_{205\cdot9^t\bmod2^K\in S_K},\qquad
 G(x)=1_{\lfloor2^{h-1+\{x\}}\rfloor\in S_h}.
$$
$f$ 的模 $R$ 均值和 $G$ 在单位圆周上的均值分别为 $\mu\asymp R^{-\delta}$ 和 $\nu\asymp H^{-\delta}$。写
$$
 g=\tfrac12\log_2(1587/1000),\quad \kappa=\tfrac12\log_2(20/19),\quad
 \theta=\tfrac12(2\alpha-1-g+\kappa),\quad s=\alpha+\kappa,\quad u=1-\alpha/2.
$$
有 $0<\theta<1/2$，$s<1$。

取 $\tau=4.1164$，由所引论文对整数线性形式 $p+q_1\log2+q_2\log3$ 的下界可得
$$
 \|j\beta\|\gg |j|^{-\tau}\qquad(0\ne j\in\mathbb Z).
 \tag{2}
$$
其中 $\|x\|$ 表示到最近整数的距离。具体取 $p=0$，$q_2=2j$，$q_1$ 为 $-j\beta$ 的最近整数，线性形式的绝对值为 $(\log2)\|j\beta\|$。论文的指数为 $4.1163051+\epsilon$，可取 $\epsilon=0.00009$。有界的非零 $j$ 由 $\beta$ 无理处理。

下证若
$$
 1\le\rho<2,\quad 0<\gamma,\qquad
 u\gamma<\min\left(\frac{\theta}{1+\tau},\ s-(s-\theta)\rho\right),
 \tag{3}
$$
则对任意由 $n\asymp N$ 个连续正整数组成的区间 $J$ 和任意实数 $x_0$ 均有
$$
 \sum_{t\in J} f(t)G(x_0+\beta t)=n\mu\nu(1+O(N^{-c})), \qquad c>0.
 \tag{4}
$$
常数可以依赖 $\rho,\gamma$ 和 $n/N$ 的正上下界。取 $x_0=\log_2 205$ 便是所需的两段。短于所查位数的字左补零检查末尾、右补零检查开头，均不影响 $111$ 的有无。首尾重叠时仍是精确的两项检查。

## 二、低位傅里叶系数在短区间上的总量

写 $e(x)=\exp(2\pi\mathrm i x)$，$\widehat f(a)=R^{-1}\sum_{t=1}^R f(t)e(-at/R)$。对 $D\mid R$，把 $a/R$ 写为既约分数 $b/D$。对模 $D$ 的任意连续 $L$ 个剩余类组成的区间 $U$，有
$$
 \sum_{\substack{b\in U\\(b,D)=1}}|\widehat f(bR/D)|
 \ll\mu D^{-\theta}
 \begin{cases}
 L^s,& 1\le L\le\sqrt D,\\
 L D^{(s-1)/2},&\sqrt D<L\le D.
 \end{cases} \tag{5}
$$
第二行由第一行分段相加即得。第一行只需考虑 $L=2^l$，其他长度由向上取整并调整常数处理。

沿用[首尾检查第二节](ends.md)中式 (3) 的分解。写 $D=2^{j-3}$，$M=2^{\lfloor j/2\rfloor}$，把 $X_{2t}\bmod2^j$ 分成低段 $v$ 和高段 $w$，高段长度 $\log_2 M$。对 $D$ 有界的情形用平凡界。其余情形分成常数个首尾状态后，每个 $b$ 的绝对值用以下量的常数倍控制。
$$
 \frac{\lambda^{K-j}}{R}
 \sum_{\substack{v\in S_{\lceil j/2\rceil}\\v\equiv5\bmod8}}
 \left|\sum_{w\in V}e(-C b v^{-1}w/M)\right|.
$$
这里 $C$ 为与 $b$ 无关的奇数，因为把群特征取 $b$ 次幂会使加法频率乘上 $b$。$V$ 为高段的允许集合，带规定的首尾状态。

先固定 $v\bmod L$，至多有 $O(L^\alpha)$ 种。$b$ 取遍 $U$ 中的奇数时，频率 $C b v^{-1}\bmod L$ 互异。对其低 $l$ 位，用[平方根路径引理](tree.md)的无限制版本求和，因子为 $L^{1+g}$。每条访问到的路径已经确定 $b$。以后频率的各位由 $v$ 余下的位决定，保持共同低位数，所以可按 $v$ 的位标记，应用受限版本，因子为 $(M/L)^{1+g-\kappa}$。若 $j$ 为奇数，额外一位最多增加常数因子。与前文一样，固定高段首端状态仅影响最初常数个平方根步骤。从而总量至多为
$$
 O\left(\frac{\lambda^{K-j}}R L^\alpha L^{1+g}(M/L)^{1+g-\kappa}\right)
 =O(\mu D^{-\theta} L^s).
$$
这就证明了 (5)。

## 三、大分母的贡献

取 $B=\lfloor N^{\gamma+\varepsilon}\rfloor$，$\varepsilon>0$ 足够小，使 (3) 对 $\gamma+\varepsilon$ 仍成立。按[首尾检查第四节](ends.md)取次数至多为 $B$ 的上下逼近多项式，系数满足
$$
 b_0=\nu(1+O(N^{-\varepsilon/2})),\quad
 \sum_{|z|\le B}|b_z|^2\ll\nu,\quad
 \sum_{|z|\le B}|b_z|\ll (B\nu)^{1/2}.
$$
分别展开 $f$ 和逼近多项式。每个频率对的几何级数除以 $n$ 后，绝对值至多为常数乘
$$
 \min(1,1/(N\|b/D+z\beta\|)).
$$
距离为零时取 $1$。

固定 $z$ 及 $D>N$，令 $L_0=D/N\le\sqrt D$，最后的不等式由 $D\le R\le N^2$ 得到。在模 $D$ 意义下，按 $b$ 离 $-Dz\beta$ 的距离小于 $L_0$ 或落入 $[2^iL_0,2^{i+1}L_0)$ 分组。对应的几何级数分别为 $O(1)$ 和 $O(2^{-i})$。用 (5)，因为 $s<1$，每组贡献都不超过 $O(\mu D^{-\theta}L_0^s)$。这里 (5) 的第二行用到 $L_0D^{(s-1)/2}\le L_0^s$。加上 $O(\log N)$ 组，再对二次幂 $D$ 和 $z$ 求和，由 $s>\theta$，总量为
$$
 O\big(\mu(B\nu)^{1/2}N^{-s}R^{s-\theta}\log(2N)\big).
 \tag{6}
$$

## 四、小分母的贡献

若 $D\le N$，用 (5) 在 $L=1$ 处的估计。对每个 $D$ 和 $z$，最近格点以外的几何级数总和是 $O((D/N)\log(2N))$。对所有 $D\le N$、$z$，这部分带上系数后的贡献为
$$
 O\big(\mu(B\nu)^{1/2}N^{-\theta}\log(2N)\big).
$$
当 $z=0$ 且 $D>1$ 时，因为要求 $b$ 既约，最近的零格点不在求和中。$D=1,z=0$ 给出主项 $\mu b_0$。

对 $z\ne0$，最近格点的几何级数绝对值除以 $n$ 后为
$$
 O(W_D(z)),\qquad W_D(z)=\min(1,D/(N\|Dz\beta\|)).
$$
令 $D_0=N^{1/(1+\tau)}$。则
$$
 \sum_{1\le|z|\le B}W_D(z)^2\ll B\min(1,(D/D_0)^{1+1/\tau}).
 \tag{7}
$$
事实上，对 $0<x\le1$，若 $W_D(z)\ge x$，则 $\|Dz\beta\|\le D/(Nx)$。由 (2) 可知这些 $z$ 与 $0$ 的距离，以及任意两个不同的此类 $z$ 之间的距离，均至少为常数乘 $(Nx/D^{1+\tau})^{1/\tau}$。因此这样的 $z$ 至多有 $O(B(D/D_0)^{1+1/\tau}x^{-1/\tau})$ 个。对 $x$ 用权重 $2x$ 积分，并与平凡界比较，即得 (7)。

由柯西不等式和 (7)，这些最近格点加上系数后的总贡献至多为常数乘
$$
 \mu(B\nu)^{1/2}
 \sum_{\substack{D\mid R\\D\le N}}
 D^{-\theta}\min(1,(D/D_0)^{(1+1/\tau)/2})
 \ll \mu(B\nu)^{1/2}N^{-\theta/(1+\tau)} .
$$
最后一步只需把二次幂按 $D_0$ 分开，再用 $0<\theta<1/2$。

## 五、合并和代入数值

把以上界和 (6) 除以 $\mu\nu$，并用 $(B/\nu)^{1/2}\ll N^{u\gamma+\varepsilon/2}$，得到相对误差
$$
 O\left(N^{-\varepsilon/2}
 +N^{u\gamma+\varepsilon/2}
 \left(N^{-s+\rho(s-\theta)}+N^{-\theta/(1+\tau)}\right)\log(2N)\right).
$$
由 (3) 即得 (4)。代入 $\rho=1.27$ 和 $\gamma=0.08$，两个不等式分别有超过 $0.00029$ 和 $0.00126$ 的余量。

若只要上界，取 $\rho=1.27137$，$\gamma=0.080582$。此时 (3) 的两处余量分别大于 $0.0000025$ 和 $0.0000017$，且
$$
 1-\delta(\rho+\gamma)=0.8366117629\ldots<0.836612 .
$$
由 $|E\cap I|$ 不大于通过两段检查的个数，(1) 得证。所有候选仍可能在中间失败，(4) 的下界不能用于 $E$。
