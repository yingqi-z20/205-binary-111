# 随指数增长的低位检查仍会留下很多数

记 $X_m=205\cdot3^m$，令 $S_k\subseteq[0,2^k)$ 为二进制不含 $111$ 的整数集。$\lambda$ 是 $x^3=x^2+x+1$ 的正根，$\alpha=\log_2\lambda$，$\delta=1-\alpha$。

**定理。** 对充分大的 $N$，区间 $[N,2N)$ 中有至少 $cN^{0.84}$ 个正整数 $m$ 满足
$$
 X_m\bmod 2^{\lfloor1.318\log_2 m\rfloor}\in S_{\lfloor1.318\log_2 m\rfloor},
$$
其中 $c>0$ 是一个绝对常数。常数 $1.318$ 还可以换成任意固定的 $0<\rho<3\alpha/2=1.3187196324\ldots$，此时 $c$ 可以依赖 $\rho$。

这个结论排除了仅靠查看至多这些最低位、并试图在里面直接找到 $111$ 的证明办法。它并不表示整个乘积都能避开 $111$。下文还会给出一个不需要计算机证书的版本。

## 更精确的公式

奇数 $m$ 一律失败。设 $m$ 依次取 $n$ 个连续偶数，从任意正偶数开始。设 $k\ge3$，$M=2^k$，$P=M/8$，并假设 $n\ge P$。定义
$$
 B_k=|\{x\in S_{2k}: x\equiv5\pmod8\}|.
$$
记这些 $m$ 中满足 $X_m\bmod M^2\in S_{2k}$ 的个数为 $A(n,k)$，则
$$
 A(n,k)=\frac{8n B_k}{M^2}
 +O\left(\frac{n\lambda^{2k}}{M^2}\frac{2^{4k/3}}{n^\alpha}\right).
 \tag{1}
$$
误差常数和起点无关。$B_k\asymp\lambda^{2k}$ 是因为上限可用 $|S_{2k}|$，下限可取末四位为 $0101$，其余任意不含 $111$ 的串。$|S_j|\asymp\lambda^j$ 由三项递推和归纳立即得到。

取 $n$ 为 $[N,2N)$ 内的偶数个数，$k=\lceil\rho\log_2(2N)/2\rceil$，则 $2^{4k/3}/n^\alpha\to0$。这证明通过最低 $2k$ 位检查的指数个数为 $\asymp_\rho N^{1-\rho\delta}$。由于 $1-3\alpha\delta/2=0.8406280\ldots$，定理随之成立。

## 证明 (1)

令 $m=m_0+2i$，$0\le i<n$。写 $i=r+Pj$，其中 $0\le r<P$。由
$$
 \nu_2(9^u-1)=3+\nu_2(u)\qquad(u>0)
$$
知 $9^P=1+MC$，$C$ 为奇数。记
$$
 X_{m_0+2r}\equiv a+Mb_a\pmod {M^2},\qquad 0\le a,b_a<M .
$$
$r$ 变化时 $a$ 恰好取遍模 $8$ 余 $5$ 的 $P$ 个剩余类。二项式展开得到
$$
 X_m\equiv a+M(b_a+Caj)\pmod{M^2}.
$$
因此在低位 $a\in S_k$ 的前提下，高半段 $b_a+Caj\bmod M$ 须属于
$$
 V_a=\{b:0\le b<M,\ a+Mb\in S_{2k}\}.
$$
$V_a$ 只依赖于 $a$ 顶端连续 $1$ 的个数 $0,1,2$，包括了跨边界的限制。对每种集合 $V$，记 $\widehat V(h)=\sum_{b\in V}e(-hb/M)$，$e(t)=\exp(2\pi\mathrm it)$。有
$$
 M^{-1}\sum_{h=0}^{M-1}|\widehat V(h)|\ll 2^{k/3} .
 \tag{2}
$$
这是[傅里叶估计](fourier.md)的三个分量，该页用向量的范数同时控制了三个分量。

每个 $a$ 对应的 $j$ 数量与 $n/P$ 相差小于 $1$。对 $1_{V_a}$ 作离散傅里叶展开，零频率贡献
$$
 \sum_{a\equiv5\pmod8,\ a\in S_k}
 \big(n/P+O(1)\big)\frac{|V_a|}{M}
 =\frac{8n B_k}{M^2}+O(\lambda^{2k}/M).
$$

对非零频率 $h$，把各个 $j$ 区间按其长度的二进制展开拆成长度 $T=2^\ell$ 的整段。每个 $a$ 对每种 $T$ 至多产生一段，且 $T\le\lceil n/P\rceil$。几何级数求和的模和这段的起点无关。下面证明
$$
 \sum_{a\in S_k,\ a\equiv5\pmod8}
 \left|\sum_{j=0}^{T-1} e(hCaj/M)\right|
 \ll T^{1-\alpha}\lambda^k.
 \tag{3}
$$

写 $s=\nu_2(h)$，$Q=M/2^s$，$D=hC/2^s$ 为奇数。若 $Q\le T$，因为 $a$ 为奇数，几何级数由整周期组成，和为零。若 $Q>T$，令 $U=Q/T$。用 $z$ 表示 $Da$ 到最近的 $Q$ 的倍数的距离。几何级数之模至多为 $O(T/(1+z/U))$。对 $R=2^u\le Q$，每个长为 $R$ 的半开区间中，$Da\bmod Q$ 所对应的不同 $a\bmod Q$ 必有不同的 $a\bmod R$，因为 $D$ 可逆。低 $u$ 位至多有 $|S_u|$ 种，给定 $a\bmod Q$ 后又至多有 $|S_s|$ 种高位补法。因此 $z<2^j U$ 的 $a$ 有
$$
 O\big(\lambda^s(2^j U)^\alpha\big)
$$
个。对 $z<U$ 和 $2^{j-1}U\le z<2^j U$ 分组求和，利用 $\sum_{j\ge0}2^{-(1-\alpha)j}<\infty$，得到 $O(T\lambda^s U^\alpha)=O(T^{1-\alpha}\lambda^k)$，即 (3)。

将 (2)、(3) 相乘，按至多三种 $V_a$ 分组，再对二次幂 $T\le\lceil n/P\rceil$ 求几何级数。全部非零频率的贡献为
$$
 O\left(2^{k/3}\lambda^k(n/M)^{1-\alpha}\right)
 =O\left(\frac{n\lambda^{2k}}{M^2}\frac{2^{4k/3}}{n^\alpha}\right).
$$
这也控制了零频率的取整误差，证明了 (1)。

## 不需要程序的版本

若只用正交性和柯西不等式，则 (2) 的右端可以换为 $|V|^{1/2}\ll2^{\alpha k/2}$。同一证明得到
$$
 A(n,k)=\frac{8n B_k}{M^2}
 +O\left(\frac{n\lambda^{2k}}{M^2}\frac{2^{(1+\alpha/2)k}}{n^\alpha}\right).
$$
因此定理在 $0<\rho<2\alpha/(1+\alpha/2)=1.2213986965\ldots$ 内完全由纸笔证明。
