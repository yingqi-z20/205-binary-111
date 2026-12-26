# 用乘法中的进位估计傅里叶系数的平方和

本页证明[同时检查首尾的计数](joint573.md)需要的低位估计。关键在于，乘法经过一段二进制位后，如果两个不同的输入产生相同的进位剩余类，乘数就受到额外的同余限制。将这项限制和低位原有的同余一起计数，可以处理只占很少一部分的乘数。

## 一、记号与结论

沿用[矩阵矩估计](grid.md)，其中 $S_j$ 是允许前导零的 $j$ 位无 $111$ 串，$B_j$ 是三状态矩阵乘积的算子范数在一个单位区间上的上确界。令
$$
 \alpha=\log_2\lambda,\quad\lambda^3=\lambda^2+\lambda+1,\quad\lambda>1,\qquad
 \delta=1-\alpha,\quad a=\alpha-0.329,\quad
 \eta=2a-1,\quad \rho=\eta+\delta .
$$
于是 $0.87914<\alpha<0.87915$，$\eta>0.10028$，$\rho<0.222$。写
$$
 V_j(x)=2^{-\alpha j} B_j(x),\qquad 0\le x<2^j.
$$
自变量先约化为最小非负剩余。符号 $\lesssim$ 表示可忽略下面总位数 $k$ 的固定次幂因子，$\mathbb E$ 表示归一化平均，除非另行指定，均匀取值。所需的性质为
$$
 V_{i+j}(u+2^i v)\le V_i(u)V_j(v),\qquad
 \mathbb E_x V_j(x)\lesssim 2^{-a j},\qquad
 \mathbb E_x V_j(x)^2\lesssim 2^{-\alpha j}. \tag{1}
$$
其中 $0\le u<2^i,0\le v<2^j$。第三个式子只用正交性和插值，第二个使用上述链接中的一阶矩证书。注意 $V_j$ 非负。

令 $P=2^\ell\le 2^k$，随机奇数 $c$ 满足
$$
 \max_z\Pr(c\equiv z\bmod P)\le A/P.
$$
除这一点外不假设其高位如何分布。允许 $A\ge1$ 随参数变化。

**定理。** 若 $\ell\le k\le 1.2\ell$，则有
$$
 \boxed{\displaystyle
 \mathbb E_c\sum_{\substack{x\bmod 2^k\\x\ \mathrm{odd}}}V_k(x)V_k(cx)
 \ \lesssim\ A 2^{-\eta k}.} \tag{2}
$$
$P$ 有界时直接对 $x$ 用柯西不等式。下设 $\ell$ 充分大。

## 二、进位的平方和

取
$$
 r=\lfloor0.54\ell\rfloor,\quad R=2^r,\quad b=k-r,\quad L=2^b.
$$
对于每个 $0\le u<R$ 的奇数，令
$$
 v=cu\bmod R,\qquad d_c(u)=(cu-v)/R,\qquad W_c(u)=V_r(u)V_r(v).
$$
此处 $v$ 总取最小非负代表。若 $x=u+Rz$，在乘积 $cx$ 中，低 $r$ 位是 $v$，后面的 $b$ 位是 $(cz+d_c(u))\bmod L$。

对 $Q=2^s$，$1\le s\le b$，置
$$
 Z_{c,j}=\sum_{\substack{0\le u<R,\ u\ \mathrm{odd}\\d_c(u)\equiv j\bmod Q}}W_c(u).
$$
将证明
$$
 \mathbb E_c\sum_{j\bmod Q} Z_{c,j}^2\lesssim
 A R^{2\delta}\left(\frac1R+\frac1Q\right). \tag{3}
$$

展开左端。对角线 $u=u'$ 至多贡献
$$
 \frac{A}{R}\left(\sum_{u\ \mathrm{odd}}V_r(u)^2\right)^2\lesssim A R^{2\delta-1}.
$$
这里及下文对 $u,v$ 的和都限于 $[0,R)$。上式用到每个奇数 $u$ 在模 $R$ 下可逆，且每个 $c\bmod R$ 的质量至多为 $A/R$。

若 $u\ne u'$，记 $e=\nu_2(u-u')<r$。给定奇数 $u,u',v,v'$，能产生这项贡献必须有
$$
 vu^{-1}\equiv v'(u')^{-1}\pmod R,\qquad
 c(u-u')\equiv v-v'\pmod{RQ}. \tag{4}
$$
第二式来自进位相同。若可解，它将 $c$ 限制在模 $RQ/2^e$ 的单个剩余类，故概率至多为
$$
 \frac{A}{P}+\frac{A\,2^e}{RQ}. \tag{5}
$$

处理第一项时保留 (4) 的第一式。设 $z$ 遍历模 $R$ 的奇数，$T_z=\sum_{u\ \mathrm{odd}} V_r(u)V_r(zu)$。所有四元组的权重总和至多为
$$
 \sum_z T_z^2
 \le \max_z T_z\sum_z T_z
 \le \left(\sum_u V_r(u)^2\right)\left(\sum_u V_r(u)\right)^2
 \lesssim R^{1+\delta-\eta}.
$$
因 $0.54(2-\delta-\eta)<1$，有 $R^{2-\delta-\eta}\le P$，故乘 $A/P$ 后至多为 $A R^{2\delta-1}$ 的多项式倍。

处理第二项时固定 $z$ 和 $e$。对每个 $u$，使 $u'\equiv u\bmod2^e$ 的 $u'$ 至多有 $R/2^e$ 个。对两个权重用 $2ww'\le w^2+(w')^2$，得
$$
 \sum_z\sum_{\substack{u,u'\ \mathrm{odd}\\\nu_2(u-u')=e}}
 W_z(u)W_z(u')
 \le\frac{R}{2^e}\sum_z\sum_{u\ \mathrm{odd}} W_z(u)^2
 \lesssim\frac{R}{2^e} R^{2\delta}.
$$
乘 $A2^e/(RQ)$ 并对 $e$ 求和即得 (3)。

## 三、把较高位的相关和分解

由 (1)，(2) 左端至多为
$$
 \mathbb E_c\sum_{u\ \mathrm{odd}}W_c(u)\,T(c,d_c(u)),\qquad
 T(c,d)=\sum_{0\le z<L}V_b(z)V_b(cz+d). \tag{6}
$$
对 $d$ 做模 $L$ 的傅里叶展开，约定 $\widehat V_b(h)=L^{-1}\sum_z V_b(z)e(-hz/L)$，其中 $e(t)=\exp(2\pi\mathrm i t)$。按频率的既约分母 $Q=2^s$ 分组，有
$$
 T_s(c,d)=L\sum_{j\ \mathrm{odd}\bmod Q}
 \widehat V_b(Lj/Q)\widehat V_b(-Lcj/Q)e(jd/Q)\qquad(s\ge1).
$$
常数项 $T_0=L\widehat V_b(0)^2$。$T_s$ 只依赖于 $d,c\bmod Q$。

先**合并** $0\le s\le s_0=\ell-r$，记为 $T_{\le s_0}$。因 $b\ge s_0$，这是 $T(c,d)$ 在固定 $d\bmod 2^{s_0}$ 后的平均，所以非负。它与 $W_c(u)$ 的乘积在 $d=d_c(u)$ 时只依赖于 $c\bmod P$，可以先用概率上界 $A/P$，再对所有奇数剩余类均匀求和。固定 $c\bmod R$ 后，$c$ 的提升为 $c+Rj$，其中 $j$ 遍历模 $2^{s_0}$ 的数。因 $s_0\le r$，这不改变 $c\bmod 2^{s_0}$，进位则增加 $ju$，恰好走遍所有剩余类。故只留下常数项。由 (1)，这部分对 (6) 的贡献至多为
$$
 \frac{A}{R}\left(\sum_{u\ \mathrm{odd}}V_r(u)\right)^2 L\widehat V_b(0)^2
 \lesssim A 2^{-\eta k}. \tag{7}
$$

其余各个 $s>s_0$ 单独处理。置
$$
 J_s=\sum_{j\bmod Q}|\widehat V_b(Lj/Q)|^2
 =\mathbb E_{v\bmod Q}\left|\mathbb E_{z\equiv v\bmod Q}V_b(z)\right|^2
 \lesssim 2^{-2a(b-s)-\alpha s}.
$$
这里用 Parseval 等式和 (1) 分成低 $s$ 位及高 $b-s$ 位。再次用 Parseval 等式，并注意 $c\bmod Q$ 各剩余类的概率至多是 $A/\min(Q,P)$，奇数 $j$ 可逆，有
$$
 \mathbb E_c\sum_{d\bmod Q}|T_s(c,d)|^2
 \le \frac{A Q L^2}{\min(Q,P)} J_s^2. \tag{8}
$$
按进位合并 (6) 中的项，对 $c$ 和 $d\bmod Q$ 一起用柯西不等式。由 (3) 及 (8)，第 $s$ 项的贡献绝对值至多为
$$
 \begin{aligned}
 \left(\mathbb E_c\sum_{d\bmod Q}Z_{c,d}^2\right)^{1/2}
 \left(\mathbb E_c\sum_{d\bmod Q}|T_s(c,d)|^2\right)^{1/2}
 &\lesssim \frac{A R^\delta L J_s}{\sqrt{\min(R,Q)}}\\
 &\lesssim \frac{A\,2^{\delta(r+s)-\eta(b-s)}}{\sqrt{\min(R,Q)}}. \tag{9}
 \end{aligned}
$$

此处 $s\le b\le 0.66\ell+1<\ell$，所以 (8) 的 $Q$ 与 $\min(Q,P)$ 相消。不能将此步直接外推到 $s>\ell$。若 $\ell-r<s\le r$，则 $s/(r+s)\ge(\ell-r)/\ell\ge0.46>2\rho$，从而 $\rho(r+s)<s/2$。若 $s\ge r$，则 $\rho(r+s)\le0.222\cdot1.2\ell<r/2$。所以 (9) 均至多为 $A2^{-\eta k}$ 的多项式倍。合并 (7) 即得 (2)。

## 四、只选部分乘数时的交集大小

下面是另一页实际使用 (2) 的形式。令 $P=2^\ell$，$c$ 的分布仍满足第一节的条件。取任意事件 $\mathcal B$，其概率至多为 $A2^{-f}$，$f\ge0$。对 $1\le b\le1.35\ell$ 定义
$$
 M_b(c)=\#\{x\in S_b:cx\bmod2^b\in S_b\}.
$$
则
$$
 \boxed{\displaystyle \mathbb E_c\mathbf1_{\mathcal B}M_b(c)
 \lesssim A 2^{(2\alpha-1)b-f/3}.} \tag{10}
$$
在此处多项式因子按 $1+\ell$ 计算。若 $f\ge0.27\ell$，只需用 $M_b(c)\ll2^{\alpha b}$，因为 $\delta b\le1.35\cdot0.12086\ell<2f/3$。

若 $f<0.27\ell$，展开两个示性函数的模 $2^b$ 加法傅里叶级数，按频率的既约分母 $2^j$ 分类。低 $j$ 位固定后最高 $b-j$ 位至多有 $O(2^{\alpha(b-j)})$ 个选择，具体数目只取决于交界状态。于是用矩阵范数界得
$$
 2^{-(2\alpha-1)b} M_b(c)
 \ll 1+\sum_{j=1}^b U_j(c),\qquad
 U_j(c)=\sum_{x\ \mathrm{odd}\bmod2^j} V_j(x)V_j(cx).
$$
这是因为加法频率在乘以奇数后既约分母不变，且 $B_j(-x)$ 和 $B_j(x)$ 在整数点附近不必相等，可以直接对整数 $x$ 用 $H_j(-x)=H_j(x)\le B_j(x)$。常数项由事件概率处理。

当 $j\le\ell$ 时，一方面有 $U_j(c)\lesssim 2^{\delta j}$，另一方面用 $c\bmod2^j$ 的概率上界，逐个奇数 $x$ 先平均第二个因子，有
$$
 \mathbb E_c\mathbf1_{\mathcal B} U_j(c)
 \lesssim A\min(2^{\delta j-f},2^{-\eta j})
 \le A\,2^{-\eta f/(\eta+\delta)}
 \le A\,2^{-f/3}.
$$
当 $\ell<j\le\lfloor1.2\ell\rfloor$ 时直接用 (2)。当 $j>j_0=\lfloor1.2\ell\rfloor$ 时，先用 (1) 把每个因子分成下面 $j_0$ 位和上面 $j-j_0$ 位。低位固定后，乘以 $c$ 在高位上是一个可逆仿射映射，对两段高位权用柯西不等式得
$$
 U_j(c)\lesssim 2^{\delta(j-j_0)}U_{j_0}(c).
$$
故在全部 $j>\ell$ 的情形，期望至多为 $A2^{-0.10\ell}$ 的多项式倍，因为 $1.2\eta-0.15\delta>0.10$。这比 $A2^{-f/3}$ 所需的节省更多，(10) 得证。
