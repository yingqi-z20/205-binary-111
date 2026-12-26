# 公差含有较多因子 2 时的三段检查

令 $\lambda>1$ 是 $x^3=x^2+x+1$ 的根，$\alpha=\log_2\lambda$，$\delta=1-\alpha$。令 $E$ 为使 $X_m=205\cdot3^m$ 的二进制中不含 $111$ 的正整数 $m$ 的集合。

**定理。** 设 $I$ 是首项为正、公差为正偶数 $d$ 的 $N$ 项等差数列。令 $s=\nu_2(d)+2$。则
$$
 |E\cap I|\ll N^{1-1.3\delta}
   2^{-0.4\delta\min(s,(\log_2 N)/2)}. \tag{1}
$$
特别地，当 $s\ge\tfrac14\log_2 N$ 时，上界为 $O(N^{1-1.4\delta})$。当 $s\ge\tfrac12\log_2 N$ 时，得到
$$
 |E\cap I|\ll N^{1-1.5\delta},\qquad 1-1.5\delta=0.8187196\ldots .
$$
这包括固定一个很大的 $v$，让 $m=2^v q$ 的奇数部分 $q$ 在长区间内变化的情形。小的 $s$ 可另用[与公差无关的上界](product.md)。对连续区间可用[七段估计](seven.md)。

## 一、取三个互不相交的窗口

首项为奇数时所有项都不行，以下设首项 $m_0$ 为偶数。可将 $N$ 向上补至 $2^n$，其中 $n$ 为偶数，$2^n<4N$。令
$$
 l=\min(s,n/2),\quad
 k=\lfloor 0.65n-0.30l\rfloor,\qquad M=2^k,\quad Q=2^l,\quad T=2^{n-k}.
$$
则 $k\ge n/2\ge l$ 且 $Q\le T\le M$。可设 $n$ 充分大。将下标写为 $i=r+Mj$，$0\le r<M,0\le j<T$，记 $Y_i=X_{m_0+di}$。因
$\nu_2(3^{dj}-1)=s+\nu_2(j)$，最低 $s$ 位为固定的奇数 $L$。而
$$
 a=\lfloor Y_r/2^s\rfloor\bmod M
$$
与 $r$ 一一对应。设 $3^{dM}=1+2^s M C$，则 $C$ 为奇数，
$$
 Y_{r+Mj}\equiv Y_r+2^s M C Y_r j\pmod{2^{2s}M^2}.
$$
故若该项成功，则必须同时满足三段的条件。仍以 $S_k$ 表示允许前导零的 $k$ 位无 $111$ 数集。下表起点从最低位 $0$ 起计。
$$
\begin{array}{c|c|l}
 \text{起点}&\text{长度}&\text{数值条件}\\\hline
 s&k&a\in S_k\\
 k+s&l& (\gamma_a+D j)\bmod Q\in S_l\\
 k+2s&k&\lfloor\beta_a+(Ca+\theta)j\rfloor\bmod M\in S_k
\end{array}
$$
其中 $\gamma_a=\lfloor Y_r/(2^s M)\rfloor$，$\beta_a=Y_r/(2^{2s}M)$，$D=CL$ 为奇数，$\theta=D/2^s$。第二段用到了 $Q\mid2^s$。

## 二、核与矩

沿用[傅里叶矩的定义](grid.md)中的 $H_k,B_k$，$P(k)$ 是可逐行不同的固定多项式因子。这里所需的两个一阶矩是
$$
 \sum_{x<2^k}B_k(x)\ll P(k)2^{(1+g)k},\qquad
 \sum_{\substack{x<2^k\\ f(x)\in S_k}}B_k(x)\ll P(k)2^{(1+\zeta)k},\quad
 g=0.334,\quad \zeta=0.2962. \tag{2}
$$
求和变量均非负，$f$ 可以是任何保持最低共同位数的模 $2^k$ 置换。由[平方根树引理](tree.md)，分别用 $r=1$ 和 $r=0.95$，两指数中的增量只需大于 $\frac12\log_2(1.587r)$。具体地，把树的分支标为 $f(x)$ 从低到高的比特，每个结点处两个标记都不同。用整数频率插值将 $H_k$ 换成 $B_k$ 时，$x$ 平移后的 $f$ 仍满足相同性质。

令 $\Phi_T(x)=T^{-1}|\sum_{j=0}^{T-1}e^{2\pi\mathrm i jx}|^2$。仿照[非负核估计](count.md)，对第三段用中心移到半整数的 $\Phi_M$ 作上界，对第二段用精确离散傅里叶展开，对 $j$ 区间用中心在某整数的三角形权重作上界，得到满足三段要求的总数至多为
$$
 \ll\frac1{MQ}\sum_{|h|<M}\sum_{z=0}^{Q-1}
 H_k(h)H_l(z)\sum_{a\in S_k}
 \Phi_T\left(\frac{(Ca+\theta)h+(M/Q)Dz}{M}\right). \tag{3}
$$
这里第三段的上界来自 $\Phi_M(x)\gg M$ 对 $\|x\|_{\mathbb R/\mathbb Z}\le1/(2M)$ 成立。将 $0\le j<T$ 的指示函数用 $2\max(1-|j-\lfloor T/2\rfloor|/T,0)$ 控制，即得到 (3) 中的 $\Phi_T$。所有平移相位均可取绝对值去掉。

当 $h=0$ 时，因 $D$ 为奇数、$Q\mid T$，仅 $z=0$ 有贡献，得到
$$
 O\big(T M^{2\alpha-1}Q^{-\delta}\big). \tag{4}
$$

## 三、非零频率

下文记 $h=2^{k-p}h_0$，$h_0$ 为奇数，$1\le p\le k$，$V=2^p$。对固定 $p$，$h_0$ 在 $(-V,V)$ 内，每个模 $V$ 的值最多取两次。将 $a$ 限制放宽为 $a\bmod V\in S_p$，其余位至多有 $O((M/V)^\alpha)$ 种补法。又
$H_k(h)\ll(M/V)^\alpha H_p(h_0)$，故在 (3) 前已有因子 $O((M/V)^{2\alpha}/(M Q))$。以下分别估计余下的求和。

### 情形一，$p<l$

核的自变量可写成
$$
 \frac{(Q/V)C h_0 a + D z}{Q}+\frac{\theta h_0}{V}.
$$
固定 $h_0$ 和分子中整数部分 $b=(Q/V)C h_0 a+D z\bmod Q$。每个 $a\bmod V$ 唯一确定 $z$。$z$ 的最低 $l-p$ 位已固定，最高 $p$ 位是 $a$ 的可逆仿射变换。故对 $a\in S_p$，由 (2) 对 $z$ 的高段求和，低段取上确界，得到上界 $P(p)(Q/V)^\alpha V^{1+\zeta}$。又因 $Q\mid T$，对 $b$ 求和时核的总和为 $O(T)$。对 $h_0$ 用一阶矩，最后乘回前因子，得
$$
 \ll T M^{2\alpha-1}Q^{-\delta} P(p) V^{2+g+\zeta-3\alpha}.
$$
因 $2+g+\zeta-3\alpha<0$，对所有这样的 $p$ 求和仍为 (4) 的大小。

### 情形二，$p\ge l$

在 (3) 中同时将 $h,z$ 换成 $-h,-z\bmod Q$ 不改变求和项，因此只需考虑 $h_0>0$ 再乘以 $2$。先设 $l=s$。写 $h_0=u+Qx$，其中 $0<u<Q$ 为奇数，$0\le x<V/Q$。核的自变量模 $1$ 等于
$$
 (b+Du/Q)/V,\qquad
 b\equiv C h_0 a+(V/Q)D z+D x\pmod V .
$$
固定 $b,u,x$，每个 $z$ 唯一确定 $a\bmod V$。$a$ 的最低 $p-l$ 位与 $z$ 无关，最高 $l$ 位是 $z$ 的可逆仿射变换。故对这 $l$ 位要求合法时，用 (2) 对 $H_l(z)$ 求和，费用为 $P(l)Q^{1+\zeta}$。对于最低 $p-l$ 位，要有
$$
 a\equiv\frac{b-Dx}{C(u+Qx)}\pmod{V/Q}.
$$
右边是 $x$ 的保持最低共同位数的置换，因为交叉相乘后两个值之差的分子为 $(Du+Q b)(x'-x)$，忽略奇因子 $C$，分母为奇数。于是将 $H_p(h_0)$ 按 $u$ 和 $x$ 两段拆开后，可对 $x$ 的这一段使用带限制的 (2)，得到 $P(p)(V/Q)^{1+\zeta}$。

固定 $u$，对所有 $b\bmod V$ 求核之和至多为 $O(T+V)$，这是将非负核按频率展开后只保留 $V$ 的倍数得到的。最后对 $u$ 用 (2) 的第一项，得 $P(l)Q^{1+g}$。若 $l<s$，则 $l=k=p$，没有 $x$ 段。固定 $h_0$ 后直接对 $b=C h_0a+D z\bmod V$ 求和，核只多了一个平移，同样成立。

合并并乘回前因子，本组上界为
$$
 \ll P(p)(M/V)^{2\alpha-1} V^{\zeta} Q^g(T+V).
$$
其中的 $T$ 项相对 (4) 至多多出 $P(p)V^{2+g+\zeta-3\alpha}$，仍可求和。$V$ 项对所有 $p$ 求和至多 $P(k) M^{1+\zeta}Q^g$。

## 四、比较指数

由于 $MT=2^n$，有
$$
 |E\cap I|\ll 2^n(M^2Q)^{-\delta}+ P(k)M^{1+\zeta}Q^g.
$$
第二项严格小于第一项的量级，因为
$$
 (1+\zeta+2\delta)k+(g+\delta)l
 \le 0.65(1+\zeta+2\delta)n+
 \big(g+\delta-0.30(1+\zeta+2\delta)\big)l
 \le0.9997 n ,
$$
其中 $0.87914<\alpha<0.87915$ 已足够。最后 $2k+l=1.30n+0.40l+O(1)$，即得 (1)。
