# 同时检查首尾后，可能的指数为 $O(N^{0.80990})$ 个

令 $X_m=205\cdot 3^m$，$E=\{m\ge1:(X_m)_2\text{ 中无 }111\}$。设 $\lambda>1$ 满足 $\lambda^3=\lambda^2+\lambda+1$，$\alpha=\log_2\lambda,\ \delta=1-\alpha$。

**定理。** 存在无穷多个二次幂 $N$，使得在任意连续 $N$ 个正整数 $m$ 中，$X_m$ 的最低 $3+\log_2 N$ 位和最高 $\lfloor0.573\log_2 N\rfloor$ 位各自不含 $111$ 的项数为
$$
 \asymp N^{1-1.573\delta},\qquad
 1-1.573\delta=0.80989732\ldots .
$$
字长不足时低位段左侧补零，高位段右侧补零。特别地，在这些尺度上，任何相应区间 $I$ 均有 $|E\cap I|\ll N^{0.80990}$。引用[曲线周期子空间定理的推论 (A)](logangles.md)，首尾计数对每个充分大的二次幂 $N$ 成立，因而对任意长为 $N$ 的区间都有该上界，只需向上补到二次幂。

下面首先用无理性证明无穷多个尺度的情形，并标明在哪一步使用 (A) 可推广到所有尺度。论证还给出比 $\asymp$ 更精确的相对误差。但下界仅说明通过这**两段局部检查**的项仍有许多，不能由此得出 $E$ 非空。

## 一、选择尺度

置
$$
 \gamma=0.573,\quad \varepsilon=10^{-6},\quad p=1-\gamma-5\varepsilon,\quad
 N=2^n,\quad H=2^{\lfloor\gamma n\rfloor},\quad B=\lfloor N^{\gamma+2\varepsilon}\rfloor,\qquad
 r=\lfloor p n\rfloor,\quad P=2^r .
$$
用 $\|x\|$ 记到最近整数的距离。先取任意固定无理数 $\beta$，只需尺度满足
$$
 \min_{1\le q\le2B}\|Pq\beta\|\ge B^{-1}N^{-o(1)}. \tag{1}
$$
存在无穷多个这样的尺度。事实上按 $i=1,2,\ldots$ 取 $n_i=\lceil i/p\rceil$，则 $P_i=2^i$。若对每个充分大的 $i$ 都有整数 $a_i$ 和 $1\le q_i\le2B_i$ 使 $|P_i q_i\beta-a_i|<1/(C B_i)$，其中下标表示相应尺度，则
$$
 |2q_{i+1}a_i-q_i a_{i+1}|< (4B_{i+1}/B_i+2)/C .
$$
相邻 $B_i$ 之比有界，故可预先选定 $C$ 使右端小于 $1$。从而有理数 $a_i/(P_iq_i)$ 最终相同，与其极限为无理数矛盾。若 $\beta=\log_2 9$ 并使用 (A)，则对每个固定 $\xi>0$ 都有左端 $\gg_\xi B^{-1}N^{-\xi}$，故 (1) 在所有充分大尺度上成立。

沿用[低位平方平均](cosets.md)和[高位区间](ends.md)的记号。令 $S_i$ 为 $i$ 位无 $111$ 的整数集，允许前导零，写 $e(x)=\exp(2\pi\mathrm i x)$。取
$$
 f(t)=\mathbf1_{205\cdot9^t\bmod 8N\in S_{n+3}},\qquad
 G(x)=\mathbf1_{\lfloor H2^{\{x\}}/2\rfloor\in S_{\log_2 H}} .
$$
在整数上将 $f$ 按周期 $N$ 延拓，在实数上 $G$ 的周期为 $1$。令
$$
 \widehat f(a)=N^{-1}\sum_{t\bmod N} f(t)e(-at/N),\qquad
 \mu=\widehat f(0)\asymp N^{-\delta},\qquad
 \nu=\int_0^1G(x)\,dx\asymp H^{-\delta}.
$$
前者由 $9$ 的阶为 $N$ 且 $205\equiv5\bmod 8$，后者由每个可取的首段字所对应的区间长 $\asymp H^{-1}$ 得到。两处带固定边界的合法字计数都是 $\asymp\lambda^{\text{位数}}$，在固定端点后添一个 $0$ 即可隔开边界。

对任意 $N/3\le |J|\le 2N$ 的连续整数区间 $J$ 和实数 $x_0$，将证明
$$
 \sum_{t\in J} f(t)G(x_0+\beta t)
 =|J|\mu\nu\big(1+O(N^{-\varepsilon})\big). \tag{2}
$$
取 $\beta=\log_2 9,\ x_0=\log_2 205$，偶数 $m=2t$ 对应左端，奇数 $m$ 则 $X_m\equiv7\bmod 8$，直接得到定理。

## 二、只需估计少数频率上的平方和

在实圆周上，给 $G$ 定义的每个首段区间两端向外移 $2H^{-1}N^{-\varepsilon}$，取并集的示性函数，与支集半径 $H^{-1}N^{-\varepsilon}$ 的光滑非负核卷积，核为固定积分为一的光滑紧支函数的缩放。这样得到逐点上界，向内移同距离得到下界，均介于 $0,1$ 之间。两者的傅里叶系数均记作 $b_z$，分别满足
$$
 b_0=\nu(1+O(N^{-\varepsilon})),\qquad
 \sum_z|b_z|^2\ll\nu,\qquad
 |b_z|\ll_A\nu(1+|z|H^{-1}N^{-\varepsilon})^{-A}.
$$
同样将整数区间的两端各延伸至相邻半整数，在实轴上按半径 $N^{1-\varepsilon}$ 作相同的扩张或收缩及卷积，然后取整数点的值 $W(t)$。对应地，
$$
 \sum_t W(t)=|J|+O(N^{1-\varepsilon}),\qquad
 \left|\sum_t W(t)e(t\lambda')\right|\ll_A
 N(1+N^{1-\varepsilon}\|\lambda'\|)^{-A}.
$$
第二个估计例如对任意阶 $A$ 作分部求和得到，平移区间不影响它。用这两种界分别夹住 (2) 的左端并展开傅里叶级数。常数对 $a=z=0$ 给出目标主项。在其余项中，只需保留
$$
 a\bmod N,\quad |z|\le B,\qquad
 \|a/N+z\beta\|\le N^{-1+2\varepsilon}. \tag{3}
$$
外面的和由上面的快速衰减可小于 $N^{-10}$，只需取充分大的固定 $A$，并用 $|\widehat f(a)|\le1$。

每个 $a$ 至多对应一个 $z$。否则相减再乘 $P$ 违反 (1)，因为 $PB N^{-1+2\varepsilon}\le N^{-\varepsilon}$。同理，若 $a/N$ 的既约分母 $D\le P$，则 $D\mid P$，必有 $z=0$，进一步必有 $a=0$。允许 $D>P$ 的频率对应 $z=0$。每个 $z$ 至多对应 $O(N^{2\varepsilon})$ 个 $a$。记 $\mathcal R_D$ 为分母恰为 $D>P$ 且满足 (3) 的那些 $a$。对同分母各项用柯西不等式，其和的绝对值除以 $|J|\mu\nu$，再平方，至多为常数倍的
$$
 N^{2\varepsilon}\nu^{-1}\sum_{a\in\mathcal R_D}
 |\widehat f(a)/\mu|^2. \tag{4}
$$
这里只用了 $\sum_z|b_z|^2\ll\nu$ 和上述重数界。

## 三、分母不超过 $N^{0.87}$

令 $U=D/P$，写 $a=hN/D$。在 $\mathcal R_D$ 中，每个模 $U$ 的奇剩余类至多出现一个 $h$。因为相减后乘 $P$，频率 $a/N$ 的差会变为整数，由 (1) 两个 $z$ 必须相同，而原来两个不同的 $a/N$ 的间距至少为 $1/P>2N^{-1+2\varepsilon}$。

记 $y=\log_N D$，$E_0=2\varepsilon+\gamma\delta$，以下用 $\prec$ 忽略 $N^{o(1)}$ 因子。若 $y\le0.60$，用[低位平方平均的式 (2)](cosets.md)及 $\theta=\alpha-(1+0.2962)/2>0.231$，得 (4)
$$
 \prec N^{E_0+y-p-2\theta y}\le N^{-0.034}.
$$
若 $0.60\le y\le0.87$，用同页的式 (1)。置
$$
 a_*=(1-\omega)/2,\qquad
 q=(\alpha-0.32875)a_*+\alpha\omega/2,\quad
 s_*=\max(a_*,a_*+\omega-2\cdot0.1202(a_*-\omega)).
$$
则 (4) 至多为
$$
 \prec N^{E_0+\max(y-p,s_*y)-2qy}.
$$
在 $[0.60,0.80]$ 上取 $\omega=0.09$，在 $[0.80,0.87]$ 上取 $\omega=0.14$。分别代入端点及 $\alpha>0.87914$ 就得指数均小于 $-0.004$。

## 四、其余分母的移位平均

若 $y>0.87$，置 $d=3+\log_2 D$，$b=d-r$，则 $r+1\le b\le1.35r$ 对充分大的 $n$ 成立。按长度 $1/(100B)$ 把圆周等分，由抽屉原理可选出一组整数
$$
 \mathcal T\subset[0,PB/100),\qquad |\mathcal T|\gg P,
$$
所有 $\{\beta t\}$，$t\in\mathcal T$，都在同一个小区间内。于是，对每个 $a\in\mathcal R_D$，由 (3) 有
$$
 |\,\mathbb E_{t\in\mathcal T} e(at/N)\,|\ge1/2 ,
$$
因为在 $\mathcal T$ 上相位以周为单位的差至多为 $1/100+(PB/100)N^{-1+2\varepsilon}$。

独立均匀取 $t,t'\in\mathcal T$，令 $c=9^{t-t'}\bmod2^d$，负幂以模逆定义。它满足[有理斜率估计](ratios-energy.md)式 (1) 的两个条件，
$$
 \max_z\Pr(c\equiv z\bmod P)\prec 1/P,\qquad
 |\mathcal C\mathcal C|\prec P,\quad\mathcal C=\operatorname{supp}(c). \tag{5}
$$
事实上，若一组整数的直径小于 $PB$，且旋转后都在同一个长 $O(B^{-1})$ 的圆弧内，则在给定模 $P$ 的剩余类中至多有 $N^{o(1)}$ 个。这由 (1) 直接应用于两数之差得到。固定 $t'$，$c\bmod P$ 决定 $t$ 模 $P/8$ 的值，因为 $9$ 的阶为 $P/8$，故可用上述结论八次。另一方面，支集乘积所用指数 $t_1+t_2-t_3-t_4$ 的直径小于 $PB$，旋转后都在长度至多 $4/(100B)$ 的弧上。枚举全部 $P$ 个剩余类即得第二式。

现在证明
$$
 \sum_{a\in\mathcal R_D}|\widehat f(a)/\mu|^2
 \prec 2^{\delta d-r/2+0.652(3r-d)/8}. \tag{6}
$$
将 $f$ 在模 $D$ 的各个类内分别取平均，得函数 $F_D(s)$。其第 $h$ 个傅里叶系数恰为 $\widehat f(hN/D)$。写
$$
 C_D(u)=D^{-1}\sum_{s\bmod D} F_D(s+u)F_D(s).
$$
那么
$$
 \begin{aligned}
 \tfrac14\sum_{a\in\mathcal R_D}|\widehat f(a)|^2
 &\le
 \sum_{h\ \mathrm{odd}\bmod D}|\widehat f(hN/D)|^2
 \left|\mathbb E_{t\in\mathcal T}e(ht/D)\right|^2\\
 &=\tfrac12\mathbb E_{t,t'}\left(C_D(t-t')-C_D(t-t'+D/2)\right).
 \end{aligned} \tag{7}
$$
第二行是在相关函数的傅里叶展开中只保留奇数频率。

在模 $2^d=8D$ 的加法群上，对 $z=205\cdot9^s\bmod2^d$ 置 $g(z)=F_D(s)$，其余 $z$ 置零。给定 $z$ 时，模 $8N$ 的所有提升恰好在取平均时等频出现。因而 $g(z)$ 只有在 $z\in S_d,\ z\equiv5\bmod8$ 时可能非零，且此时它是从该字的最后状态继续读 $n+3-d$ 位仍合法的比例。故可写作
$$
 g(z)=K\,2^{-\delta(n+3-d)} w(z),\qquad |w(z)|\le1,
$$
其中 $K$ 是绝对常数，$w$ 符合[有理斜率估计](ratios-energy.md)中对字权的要求。由定义，模 $2^d$ 的加法傅里叶系数满足
$$
 \widehat g(x)=K\,2^{-\delta(n+3)}\Phi(-x),
 \qquad K\,2^{-\delta(n+3)}\ll\mu .
$$
置 $u=t-t'$，则 $C_D(u)=8\mathbb E_{z\bmod 2^d} g(cz)g(z)$。又 $9^{D/2}\equiv1+2^{d-1}\bmod 2^d$，故乘上这个因子将每个奇数平移 $2^{d-1}$。两相关函数相减再除二，得
$$
 \tfrac12\left(C_D(u)-C_D(u+D/2)\right)
 =8\sum_{x\ \mathrm{odd}\bmod 2^d}\widehat g(x)\overline{\widehat g(cx)} .
$$
最后在 (7) 的期望内对这个和整体取绝对值，使用 (5) 和[有理斜率估计的式 (2)](ratios-energy.md)，即得 (6)。

## 五、合并误差

将 (6) 代入 (4)，由 $d=ny+3$ 及 $r=pn+O(1)$ 得上界
$$
 \prec N^{E_0+\delta y-p/2+0.652(3p-y)/8}
 \le N^{-0.00048}.
$$
最后的不等式指右边显式指数的比较，只须在 $y=1$ 代入 $\delta<0.12086$。对各分母的界开平方，再对至多 $n$ 个分母求和，可见误差小于 (2) 所需。结合常数项的平滑误差，即完成证明。

[核查脚本](check_joint.py)以整数或有理数检验指数余量，并在小例子上逐项核对奇数频率投影、进位和有理方向的计算。证明同时用到[矩阵矩](grid.md)、[进位的平方和](carry-energy.md)、[有理方向](ratios-energy.md)和[低位平方平均](cosets.md)各自的推导。
