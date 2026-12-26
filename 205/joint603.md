# 联合检查首尾 $1.603\log_2 N+O(1)$ 位

设 $X_m=205\cdot3^m$，$E$ 表示那些使 $X_m$ 的二进制无 $111$ 的正整数，$\lambda>1$ 满足 $\lambda^3=\lambda^2+\lambda+1$，$\alpha=\log_2\lambda,\ \delta=1-\alpha$。

**定理。** 存在无穷多个二次幂 $N$，使得在任意连续 $N$ 个正整数 $m$ 中，$X_m$ 的最低 $3+\log_2 N$ 位及最高 $\lfloor0.603\log_2 N\rfloor$ 位各自不含 $111$ 的项数为
$$
 \asymp N^{1-1.603\delta},\qquad 1-1.603\delta=0.80627171\ldots .
$$
字长不足时，最低位段在左端补零，最高位段在右端补零。因而在这些尺度上有 $|E\cap I|\ll N^{0.80628}$。若再引用[曲线周期子空间定理的推论 (A)](logangles.md)，则首尾计数对任意充分大的二次幂 $N$ 成立，故对任意连续 $N$ 个正整数都有 $O(N^{0.80628})$ 上界。这个上界依然容许孤立解。

证明改进了[此前的首尾计数](joint573.md)。下面沿用该页的频率选择，并结合[进位分组](ratios-energy.md)、[奇偶约束下的矩阵证书](parity.md)和[加法能量估计](cube-energy.md)。写 $\prec$ 表示忽略 $2^{o(n)}$ 因子，所有这样的因子在所述范围内一致。

## 一、将所需估计化为进位与低段的乘积

取
$$
 N=2^n,\quad \gamma=0.603,\quad \varepsilon=10^{-6},\quad
 p=1-\gamma-5\varepsilon=0.396995,\quad r=\lfloor p n\rfloor,\quad R=2^r.
$$
沿用[频率选择和光滑化第一、二节](joint573.md)，其中 $P=R$，$H=2^{\lfloor\gamma n\rfloor}, B=\lfloor N^{\gamma+2\varepsilon}\rfloor$。要证该页的式 (2)，无需改变 (1) 的分离条件，选择尺度的论证也不变。按频率分母 $D\mid N$ 分组，令 $y=\log_N D$ 和 $e_0=2\varepsilon+\gamma\delta$。对 $D>R$，要把该页的式 (4) 控制在 $\prec N^{-0.0001}$ 以内。

对于 $y\le0.60$，用[低位平方平均](cosets.md)中的逐点估计，所得指数至多为 $e_0+y-p-2\cdot0.231y$。在 $[0.60,0.765]$ 及 $[0.765,0.80]$ 内分别取 $\omega=0.09,0.14$，用该页的平方平均。所得指数至多为
$$
 e_0+\max(y-p,s_* y)-2q_*y,\quad
 q_*=(\alpha-0.32875)a_*+\alpha\omega/2,\qquad
 s_*=\max(a_*,a_*+\omega-2\cdot0.1202(a_*-\omega)),
$$
其中 $a_*=(1-\omega)/2$。各范围两端代入即可核对，指数均小于 $-0.0006$。

余下 $y>0.80$。置
$$
 d=3+\log_2 D=r+b=2r+s,\qquad Q=2^b .
$$
此时 $r+1\le b\le 2r,\ 1\le s\le r$ 对充分大的 $n$ 成立。按[移位平均与奇数频率投影](joint573.md)第四节，存在模 $2^d$ 的随机奇数 $c$，使
$$
 \max_z\Pr(c\equiv z\bmod R)\prec R^{-1},\qquad
 |\mathcal C\mathcal C|\prec R,\qquad \mathcal C=\operatorname{supp}(c),
$$
且只须对[有理斜率估计](ratios-energy.md)中同样的 $\Phi$ 证明
$$
 2^{e_0 n}\ \mathbb E_c
 \left|\sum_{x\ \mathrm{odd}\bmod 2^d}\Phi(x)\overline{\Phi(cx)}\right|
 \prec 2^{-0.0001n}. \tag{1}
$$
这里 $b$ 可以超过原来该页定理要求的 $1.35r$，所以只引用其不受该上界限制的部分，下面重新处理低段。

对 $0\le u<R$ 的奇数，记 $v=cu\bmod R$，$l_c(u)=(cu-v)/R$，$V_j$ 为[进位估计](carry-energy.md)中的矩阵权。按[有理斜率估计第一节](ratios-energy.md)，保留相位先求和，(1) 的左端至多是有限个如下量的常数倍，
$$
 2^{e_0 n}\mathbb E_c\sum_{l\bmod Q} Z_c(l)L_c(l),\quad
 Z_c(l)=\sum_{u:\,l_c(u)\equiv l\bmod Q}V_r(u)V_r(v),
$$
$$
 L_c(l)=\sup_{0\le a,a'\le1}
 \left|Q^{1-2\alpha}
 \sum_{i\in\mathcal A,\,i'\in\mathcal B,\ i\equiv ci'\bmod Q}
 e\big((ia-i'a'-i'l)/Q\big)\right| .
$$
$\mathcal A,\mathcal B\subset S_b$ 都只含奇数，因为字权要求低三位为 $101$。以下按斜率分组，在需要直接用原式时，保留对原相关和取模的次序。

## 二、对 $L_c$ 的二次矩和四次矩分别估计

令
$$
 U_j(c)=\sum_{x\ \mathrm{odd}\bmod2^j}V_j(x)V_j(cx),\qquad
 W_s(c)=1+\sum_{j=1}^s U_j(c).
$$
对任意概率 $\prec2^{-f}$ 的事件 $\mathcal D$，$f\ge0$，有
$$
 \mathbb E_c\mathbf1_{\mathcal D}\sum_l L_c(l)^2
 \prec 2^{2\delta b}\left(2^{-0.68 f}
    +2^{-f/2-0.069r+\delta s}\right). \tag{2}
$$
先由 Parseval 与[进位估计第四节](carry-energy.md)中对 $M_b(c)$ 的傅里叶展开，得逐个 $c$ 的上界 $O(2^{2\delta b}W_b(c))$。若 $j\le r$，展开 $U_j^2$。四个奇数 $u,v,u',v'$ 必须满足 $uv'\equiv u'v\bmod 2^j$，且此时 $c$ 的低 $j$ 位已确定，故
$$
 \mathbb E_c U_j(c)^2\prec 2^{-j}2^{0.862j}=2^{-0.138j}.
$$
这里用[奇偶约束的式 (2)](parity.md)，四个权指数均为一。同时 $U_j\prec2^{\delta j}$，所以
$$
 \mathbb E_c\mathbf1_{\mathcal D}U_j
 \prec\min(2^{\delta j-f},2^{-0.069j-f/2})\le 2^{-0.68f}.
$$
最后一步用 $1-\delta/(2(\delta+0.069))>0.68$。若 $r<j\le b$，分成低 $r$ 位和高 $j-r$ 位。固定低位后，高位乘法变为可逆仿射映射，故柯西不等式给 $U_j(c)\prec 2^{\delta(j-r)} U_r(c)$。这样得到 (2)。

对四次矩，使用[加法能量式 (1)](cube-energy.md)可得
$$
 \mathbb E_c\sum_l \frac{L_c(l)^4}{W_s(c)^3}
 \prec 2^{0.0486 r+2\delta s}. \tag{3}
$$
具体地，将上确界换成原点的函数值、两边上的导数积分和混合导数积分之和，然后用 Hölder 不等式。各被积函数的系数相对于未求导时至多增加常数倍。对 $l$ 作四次幂求和后，只有 $i'_1+i'_2\equiv i'_3+i'_4\bmod Q$ 的项留下。每个 $i'$ 对应唯一的 $i$，且 $i'$ 属于所引引理中的 $A_b^*(c)$，所以
$$
 \sum_l L_c(l)^4\ll 2^{(5-8\alpha)b}E_b(A_b^*(c)).
$$
这就给出 (3)。二次矩中上确界的处理相同。

## 三、进位的加权矩

沿用[有理斜率估计第二、三节](ratios-energy.md)中的分组。其几何论证只用到 $d\ge2r+1$，所以在这里仍然适用。对每个 $c$，若每个 $l$ 至多出现一次，称为单点情形，置 $\kappa=f=0$。否则所有相同进位剩余类内的点 $(u,v)$ 之差都是同一对奇数 $a_0,b_0$ 乘上 $2^t$ 的整数倍。取最大绝对值的位号 $h$，即 $2^h\le\max(|a_0|,|b_0|)<2^{h+1}$，置 $\kappa=r-t-h$。每个固定 $t,h$ 的分组 $\mathcal D$ 的概率 $\prec2^{-f}$，其中
$$
 f=\max(0,(r-\max(0,4h-d+t))/2).
$$
若 $4h-d+t\le0$，则 $f=r/2$，直接在 (1) 中用柯西不等式，贡献 $\prec 2^{e_0 n+\delta d-r/2}$，其指数小于 $-0.004n$。这包括 $\kappa>h$ 的全部情形。

余下各组（含单点情形）都有
$$
 \kappa\le (3r-d+2f)/4,\qquad
 \mathbb E_c\mathbf1_{\mathcal D}\sum_l Z_c(l)^2
 \prec 2^{(2\delta-1)r+0.652\kappa}. \tag{4}
$$
第二式就是所引页面的式 (6)、(7)。下面另证
$$
 \mathbb E_c\mathbf1_{\mathcal D}\sum_l Z_c(l)^{4/3} W_s(c)
 \prec
 2^{(2\xi-1)r+((10/3)\xi'-3\xi)\kappa},\qquad
 \xi=0.31035,\quad\xi'=0.36606. \tag{5}
$$

同一组、同一 $c,l$ 的点取以下三个 $\kappa$ 位字块。在 $u,v$ 上各取位号 $[t,t+\kappa)$，在方向分量绝对值较大的坐标上另取最高 $\kappa$ 位。已知它们互不重叠，且在每一块上这些点的投影互异。按这三块及剩余间隔分段，由矩阵范数的分段性质有 $V_r(u)V_r(v)\le XY$，其中 $X$ 是三个选定字块各自的 $V_\kappa$ 的乘积，$Y$ 为其余各段的相应乘积。单点情形用空乘积 $X=1$，$Y=V_r(u)V_r(v)$。

由[矩阵矩估计](grid.md)及插值，
$$
 \sum_{x\bmod2^j} V_j(x)^q\prec 2^{\xi_q j},
 \qquad \xi_{4/3}=\xi,\quad \xi_{6/5}=\xi'.
$$
这里 $1-(4/3)(\alpha-0.3619)<\xi$，而 $(2/5)(1-\alpha+0.32875)+(3/5)\xi<\xi'$。于是
$$
 Z_c(l)^{4/3}\le
 \left(\sum X^{2/5}\right)^{1/3}
 \sum X^{6/5}Y^{4/3}
 \prec 2^{\xi'\kappa/3}\sum X^{6/5}Y^{4/3}. \tag{6}
$$
第一步是 Hölder 不等式，第二步对三个投影用三次 Hölder 不等式。

将最后的和乘上 $W_s(c)$ 再求和及取期望。分清第三块在 $u$ 或 $v$ 上的情形后，剩下的权只依赖于 $u,v$。每对奇数 $u,v$ 确定 $c\bmod R$，从而也确定 $W_s(c)$，并且只属于该 $c$ 的一个进位类。用概率上界 $\prec R^{-1}$，再让 $u,v$ 独立取所有奇数。若 $W_s$ 取常数项，则这一部分的界为
$$
 \prec R^{-1} 2^{3\xi'\kappa+(2r-3\kappa)\xi}.
 \tag{7}
$$
若 $W_s$ 取 $U_j$ 项，则多出两个模 $2^j$ 的奇数 $z,w$，权为 $V_j(z)V_j(w)$，且 $uw\equiv vz\bmod 2^j$。这里正好可用[奇偶约束](parity.md)。

更具体地，把 $u,v$ 的分段点、$0,j,r$ 合并，必要时把各矩阵权再按新分段拆开。不同的分段总数有绝对上界。在低 $j$ 位的每一段上，$u,v$ 的权指数 $q_1,q_2$ 各为 $6/5$ 或 $4/3$，$z,w$ 的权指数都为一。给定较低位之后，段内每提升一位，四个新位仍满足一个奇偶条件，故可用[奇偶约束的式 (2)](parity.md)。若从最低位起算，第一位只按常数计数。该式每位给出的指数至多为
$$
 \frac{D(q_1)+D(q_2)+2D(1)}4
 \le \xi_{q_1}+\xi_{q_2} ,
$$
因为 $(D(q)+D(1))/4\le \xi_q$ 对这两种 $q$ 都成立。故从最高段向下逐段求和，(7) 对每个 $U_j$ 贡献仍然成立。连同 (6) 的前因子，得到 (5)。

## 四、参数比较

把 (3) 与 (5) 按 $4$ 及 $4/3$ 阶 Hölder 不等式合并，权 $W_s$ 正好消去。同时可以把 (2)、(4) 用柯西不等式合并。置 $F=f/n$，上界 $\kappa/n\le K+O(1/n)$，其中
$$
 K=(3p-y+2F)/4.
$$
用 $0.75((10/3)\xi'-3\xi)<0.217$，第一种方法给 (1) 各组的贡献上界 $\prec 2^{nJ_4}$，其中
$$
 J_4=e_0+\tfrac34(2\xi-1)p+\tfrac{0.0486}4p
        +\tfrac{\delta}2(y-2p)+0.217 K.
$$
第二种给 $\prec 2^{nJ_2}$，其中
$$
 J_2=e_0+\delta y-p/2+0.326 K+
 \tfrac12\max\{-0.68F,\ -F/2-0.069p+\delta(y-2p)\}.
$$
当 $F\le0.112$ 时用 $J_4$，当 $F\ge0.112$ 时用 $J_2$。二者对 $y$ 均递增，$J_4$ 随 $F$ 增大而增大，$J_2$ 随 $F$ 增大而减小。故只须在 $y=1,\ F=0.112$ 处取 $\delta\le0.12086$，得到 $J_4<-0.00026$ 及 $J_2<-0.00018$。

组数至多 $O(r^2)$，故 (1) 成立。对各个分母的相对误差平方上界开方再求和，仍比光滑化误差 $O(N^{-10^{-6}})$ 更小。按[首尾计数第一节](joint573.md)取 $\beta=\log_2 9,\ x_0=\log_2 205$ 即得结论。所有端点运算见[有理数核查](check603.py)。
