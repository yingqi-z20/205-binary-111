# 无穷多个尺度上同时检查首尾共 $1.548\log_2 N+O(1)$ 位

设 $X_m=205\cdot3^m$，$E$ 为使整个乘积不含 $111$ 的正指数。设 $\lambda>1$ 满足 $\lambda^3=\lambda^2+\lambda+1$，$\alpha=\log_2\lambda,\ \delta=1-\alpha$。

**结论。** 存在无穷多个二次幂 $N$，对于每个这样的 $N$ 和任意连续 $N$ 个正整数的区间 $I$，检查 $X_m$ 的最低 $3+\log_2 N$ 位和最高 $\lfloor0.548\log_2 N\rfloor$ 位，两段各自没有 $111$ 的指数个数为
$$
 \asymp N^{1-1.548\delta},\qquad 1-1.548\delta=0.812918\ldots .
$$
因而在这些尺度上有 $|E\cap I|\ll N^{0.81292}$。若字长不足，低位一侧向左补零，高位一侧向右补零。下界只涉及首尾两段，不能推出 $E$ 中有元素。

下面的主结论只用到 $\log_2 9$ 无理。文末另说明如假定一个更强的丢番图不等式，结论能在哪些尺度上成立。

## 一、频率的分离

记 $\gamma=0.548,\ \varepsilon=10^{-5}$，$H=2^{\lfloor\gamma\log_2 N\rfloor}$，$B=\lfloor N^{\gamma+\varepsilon}\rfloor$。沿用[首尾计数](ends.md)第一节的 $G,\nu$，以及[低位平方平均](cosets.md)的 $f,\mu,\widehat f$。具体地，
$$
 f(t)=\mathbf1_{205\cdot 9^t\bmod 8N\in S_{3+\log_2 N}},\qquad
 G(x)=\mathbf1_{\lfloor H2^{\{x\}}/2\rfloor\in S_{\log_2 H}},\qquad
 \mu\asymp N^{-\delta},\quad \nu\asymp H^{-\delta}.
$$
任取固定无理数 $\beta$。由[无理数的分离论证](ends.md)第三节，有无穷多对二次幂 $N,P$，满足
$$
 P\asymp N^{1-\gamma-2\varepsilon},\qquad
 \|Pq\beta\|\gg B^{-1}\quad(1\le q\le2B). \tag{1}
$$
这里 $\|\cdot\|$ 是到整数的距离。简要说明如下。依次取 $P_i=2^i$ 及 $N_i=2^{\lfloor i/(1-\gamma-2\varepsilon)\rfloor}$。若每个充分大的 $i$ 都有 $|P_iq_i\beta-a_i|<1/(C B_i)$，其中 $B_i$ 是 $N_i$ 对应的 $B$，那么
$$
 |2q_{i+1}a_i-q_i a_{i+1}|<(4B_{i+1}/B_i+2)/C .
$$
相邻 $B_i$ 的比值有界，故可以预先固定 $C$ 使右端小于 $1$。这就迫使 $a_i/(P_i q_i)$ 最终不变，与极限 $\beta$ 无理矛盾。

对满足 (1) 的 $N$，将证明对任意 $N/3\le n\le2N$，任意 $n$ 个连续整数的区间 $J$ 及任意实数 $x_0$，有
$$
 \sum_{t\in J} f(t)G(x_0+\beta t)=n\mu\nu(1+O(N^{-10^{-6}})). \tag{2}
$$
这里 $f$ 按周期 $N$ 延拓。取 $x_0=\log_2 205,\ \beta=\log_2 9$，将 $I$ 中的偶数写成 $2t$，即可得到开头的结论。奇数指数因末三位为 $111$ 都不行。

## 二、在每个低位剩余类内取最大值

如[首尾计数](ends.md)第四节，取次数至多为 $B$ 的三角多项式从两侧逼近 $G$。两者的系数都满足
$$
 b_0=\nu(1+O(N^{-\varepsilon/2})),\qquad
 \max_z|b_z|\ll\nu,\qquad\sum_z|b_z|^2\ll\nu.
$$
展开两函数，低位频率写成既约分数 $b/D$，其中 $D\mid N$，$D=1$ 时取 $b=0$。每对频率的归一化几何和的模至多为
$$
 O(\min(1,1/(N\|b/D+z\beta\|))).
$$
零频率对给出主项。$z=0,D>1$ 的部分除以主项，由[低位平方平均](cosets.md)的 (2) 及调和级数界至多为 $(\log(2N))^{O(1)}N^{-\theta}$，其中 $\theta=\alpha-(1+0.2962)/2$。下文用 $L$ 表示可变的 $(\log(2N))^{O(1)}$ 因子。

对 $1\le|z|\le B$，再按 $D$ 分组。若 $D\le P$，使用 $|\widehat f|\le\mu$。每个 $z$ 对全部 $b$ 的几何和上界之和为
$$
 O\left(\frac DN\log(2N)+\min(1,D/(N\|Dz\beta\|))\right).
$$
因 $D\mid P$，后一项不超过 $\min(1,P/(N\|Pz\beta\|))$。按 (1) 在圆周上的间距对 $z$ 求和，并用 $\max|b_z|\ll\nu$，除以主项所得至多为 $L PB/N\ll L N^{-\varepsilon}$。


若 $D>P$，记 $U=D/P$，令
$$
 A(b)=|\widehat f(bN/D)|/\mu,\qquad
 W(b,z)=\min(1,1/(N\|b/D+z\beta\|)).
$$
以下 $b$ 只在模 $D$ 的奇数中求和。对每个 $z$，先由柯西不等式及 $\sum_b W(b,z)\ll\log(2N)$ 得
$$
 \left(\sum_b A(b) W(b,z)\right)^2
 \ll\log(2N)\sum_b A(b)^2 W(b,z). \tag{3}
$$
固定 $b_0\bmod U$。写 $b=b_0+Uj$，$0\le j<P$，则
$$
 W(b,z)=\min\left(1,\frac{P/N}{\operatorname{dist}(j+b_0/U+Pz\beta,\,P\mathbb Z)}\right).
$$
当 $j,z$ 变化时，这些点在周长 $P$ 的圆周上两两相距 $\gg1/B$。$z$ 不同用 (1)，$z$ 相同则距离至少为 $1$。故
$$
 \sum_{z}\sum_{b\equiv b_0\bmod U} W(b,z)
 \ll 1+\frac{PB}N\log(2N)\ll1. \tag{4}
$$
这一步允许同一类中有多个不同的 $z$。对 (3) 求和，使用 (4)，再将 $b_z$ 的二范数代入，就得到当前分母组的贡献，除以主项至多为
$$
 L\nu^{-1/2}
 \left(\sum_{\substack{b_0\bmod U\\ b_0\ \mathrm{odd}}}
     \max_{b\equiv b_0\bmod U} A(b)^2\right)^{1/2}. \tag{5}
$$

## 三、数值比较

令 $y=\log_N D\in(1-\gamma-2\varepsilon+O(1/\log N),1]$。在 $y\le0.60$ 时，用[低位平方平均](cosets.md)的逐点估计 (2)。因 $\nu^{-1}\ll N^{\gamma\delta}$，式 (5) 的平方至多为
$$
 L N^{\gamma\delta+y-1+\gamma+2\varepsilon-2\theta y}\ll L N^{-0.06}.
$$
其余情形，用该页的式 (1)。取下表参数，记
$$
 a_*=(1-\omega)/2,\quad
 q=(\alpha-0.32875)a_*+\alpha\omega/2,\quad
 s_*=\max(a_*,a_*+\omega-2\cdot0.1202(a_*-\omega)).
$$
式 (5) 的平方至多为 $L N^{-J}$，其中
$$
 J=2qy-\gamma\delta-\max(y-1+\gamma+2\varepsilon,s_*y).
$$

| $y$ 范围 | $\omega$ | $s_*$ | $J$ 的下界 |
|---:|---:|---:|---:|
| $[0.60,0.89]$ | 0.09 | 0.457254 | 0.0074 |
| $[0.89,0.97]$ | 0.17 | 0.526102 | 0.0038 |
| $[0.97,0.994]$ | 0.191 | 0.5441746 | 0.00070 |
| $[0.994,1]$ | 0.195 | 0.547617 | 0.00024 |

这是两个仿射函数的最小值，代入两端及 $\alpha\ge0.87914$ 即可。精确比较见 [cosets.py](cosets.py)。因此所有分母的误差都能吸收到 (2) 的余项中。最后一个指数 $1-1.548\delta<0.81292$ 用到更精细的上界 $\alpha<0.879147$，可用整数比较验证。

## 四、使用曲线周期子空间定理的推论

由[曲线周期子空间定理的推论 (A)](logangles.md)，令 $\beta=\log_2 9$。对每个充分大的二次幂 $N$，取 $P$ 为不超过 $N^{1-\gamma-2\varepsilon}$ 的最大二次幂。对 $1\le q\le2B$ 有
$$
 \|Pq\beta\|\gg B^{-1}N^{-\xi},\qquad \xi=\varepsilon/4 .
$$
在 $D\le P$ 的估计及 (4) 中给 $PB/N$ 多乘 $N^\xi$，仍满足 (2) 需要的误差。因此在该前提下，(2) 对每个充分大的二次幂 $N$ 成立，结果不需要对有效起点作估计。将一般区间的长度向上补到二次幂，即得到对任意 $N$ 项连续正整数区间的上界 $O(N^{0.81292})$。

这里把 (A) 与不依赖它的主结论分开。这里所得仍是计数上界，不能决定是否有单个指数满足原题。
