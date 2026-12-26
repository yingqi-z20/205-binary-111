# 同时检查最高位和最低位的一个改进

设 $X_m=205\cdot3^m$，$E$ 为全数无 $111$ 的正指数集，$\alpha=\log_2\lambda$，其中 $\lambda^3=\lambda^2+\lambda+1$ 且 $\lambda>1$。写 $\delta=1-\alpha$。

**结论。** 在任意长为 $N$ 的正整数区间内，同时检查 $X_m$ 的最低 $\lfloor1.37\log_2N\rfloor$ 位及最高 $\lfloor0.012\log_2N\rfloor$ 位，两段各自没有三连 $1$ 的指数个数为

$$
 \asymp N^{1-1.382\delta}.
$$

这里和[前一个首尾计数结果](uniform.md)一样，若位数不足，最低位检查向左补零，最高位检查向右补零。首尾可重叠。因 $1-1.382\delta=0.832980\ldots<0.833$，有 $|E\cap I|\ll N^{0.833}$。这条改进只针对连续区间，任意公差的结果见[等差数列](product.md)。

## 一、低位系数在任意一段上的总和

用[前一个首尾计数结果](uniform.md)的记号，$K=\lfloor1.37\log_2N\rfloor$，$R=2^{K-3}$，$f(t)=1_{X_{2t}\bmod 2^K\in S_K}$，$\mu$ 是 $f$ 在一周期的均值。对 $D\mid R$，记

$$
 A_D(L)=\frac1\mu\max_{|J|=L}\sum_{b\in J,\ (b,D)=1}|\widehat f(bR/D)|,
$$

其中 $J$ 为模 $D$ 的连续 $L$ 个剩余类，$1\le L\le D$。记 $P$ 为允许逐行改变的 $\log(2N)$ 的多项式。下文写 $g=0.329$，$d=d_0=2\alpha-g-3\cdot0.3815$。下证当 $D>1$ 时，令 $j=3+\log_2 D$，$M=2^{\lfloor j/2\rfloor}\asymp\sqrt D$，则

$$
 A_D(L)\ll P\begin{cases}
    M^{g-\alpha} L + M^\delta (M/L)^{-d},&\sqrt M\le L\le M,\\
    M^{g-\alpha} L,&M<L\le D.
 \end{cases}\tag{1}
$$

从[第二节的特征分解](ends.md)式 (3) 出发。按首尾状态分类后，高段傅里叶和由 $O(H_{\log_2 M})$ 控制。有指定的开头或结尾时，将相应有限个比特分开处理即可。更具体地，若在高位端指定恰有 $i=0,1,2$ 个连续的 $1$，等价于要求低到高的读入自动机的最终状态为 $i$，交界条件对应起始状态。因此整段正是某个矩阵元。$j$ 为奇数时，低段额外一位至多产生两次重复。记 $k=\log_2 M$，则存在固定奇数 $C$，使

$$
 A_D(L)\ll M^{-2\alpha}\max_J
  \sum_{b\in J,\ b\text{ 奇}} \sum_{a\in S_k,\ a\text{ 奇}}
   H_k(Cba^{-1}).
$$

令 $h=Cba^{-1}\bmod M$，于是 $b\equiv C^{-1}ah\pmod M$。若 $L\le M$，一个满足这一同余的 $b$ 在区间中至多有一个。对 $\sqrt M\le L\le M$，取 $T$ 为不超过 $M/L$ 的最大二次幂，$T^2\le M$。设 $u$ 为 $J$ 的中心，则这个条件由下列非负函数的常数倍控制

$$
 T^{-1}\Phi_T((C^{-1}ah-u)/M),\qquad
 \Phi_T(x)=\sum_{|z|<T}(1-|z|/T)e(zx).
$$

因核非负，可将 $a$ 的范围放大为 $S_k$。展开 $\Phi_T$，零项用一阶矩。非零项对 $a$ 求和后，和的模由 $O(H_k(C^{-1}hz))$ 控制。套用[中段二次矩估计](bilinear.md)中 $h$ 取奇数、$z$ 不限奇偶的版本，得到

$$
 A_D(L)\ll P M^{-2\alpha}
 \big(M^{1+g+\alpha}/T+M^{1+\alpha}T^{-d}\big).
$$

这就是 (1) 的第一行。$L>M$ 时，固定 $a$ 后把 $b$ 划为长度 $M$ 的段，直接用一阶矩，得到第二行。

## 二、代入首尾计数

沿用[前一个首尾计数结果](uniform.md)第三至五节的上下近似多项式和推导，$\gamma=0.012$，$u_0=1-\alpha/2$。低分母 $D\le N$ 处的相对误差仍为

$$
 O\big(N^{u_0\gamma+\varepsilon/2-\theta/(1+4.1164)}\log(2N)\big),
$$

其中按该文定义 $\theta>0.23$，$\varepsilon>0$ 充分小。这里仍用到 [Wu 和 Wang 关于整数线性形式的估计](https://www.sciencedirect.com/science/article/pii/S0022314X14001218)。

对 $D>N$，令 $L_0=D/N$。每个高位频率在将几何级数按距离分组后，所需上界是 $\mu$ 乘以各组

$$
 (L_0/L) A_D(L),\qquad L_0\le L\le D
$$

之和，端点取整至多改变常数。若 $L_0<\sqrt M$，先用单调性将小于 $\sqrt M$ 的带宽放大到 $\lceil\sqrt M\rceil$。由 (1)，因 $d<1$，后续各组的上界也不会更大，故每组均至多为

$$
 O\big(P(M^{g-\alpha+1/2}+M^{\delta-d/2})\big)\ll P N^{-0.0107}.
$$

若 $\sqrt M\le L_0$，则仍有 $L_0\le M$，在 (1) 中取 $L=L_0$ 即可控制各组。因 $N<D\le N^{1.37}$，得到

$$
 \begin{aligned}
 P M^{g-\alpha}L_0 &\ll P N^{1.37(1+(g-\alpha)/2)-1},\\
 P M^\delta(M/L_0)^{-d}&\ll P N^{1.37(\delta+d)/2-d}.
 \end{aligned}
$$

两个指数均小于 $-0.00684$，而 $u_0\gamma<0.00673$。加上多项式近似的高位系数后，相对误差为 $O(P N^{u_0\gamma+\varepsilon/2-0.00684})$，取充分小的 $\varepsilon$ 即为 $o(1)$。主项是偶数指数个数乘 $\mu$ 和高位允许区间的总长度，阶为 $N^{1-1.382\delta}$。奇数指数由最低三位排除。证毕。
