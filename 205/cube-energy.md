# 平均平移后的加法能量与八点计数

这一页估计[首尾联合计数](joint603.md)中一个四次矩。给定 $S_j=\{0\le x<2^j:(x)_2\text{ 无 }111\}$，记 $2^\alpha=\lambda>1,\ \lambda^3=\lambda^2+\lambda+1,\ \delta=1-\alpha$。所有关于 $j$ 位字的加法都按模 $2^j$ 进行。令
$$
 E_j(A)=\#\{(x_1,x_2,x_3,x_4)\in A^4:x_1+x_2=x_3+x_4\bmod 2^j\}.
$$
对于奇数 $c$ 和任意 $h$，写
$$
 A_j(c,h)=\{x\in S_j:cx+h\in S_j\},\quad
 A_j^*(c)=\{x\in A_j(c,0):x\text{ 为奇数}\},\quad
 W_s(c)=1+\sum_{j=1}^s\sum_{x\ \mathrm{odd}\bmod 2^j} V_j(x)V_j(cx),
$$
其中 $V_j$ 见[进位估计](carry-energy.md)。特别地 $W_0=1$。

**引理。** 若 $b=r+s$，其中 $0\le s\le r$，随机奇数 $c$ 满足 $\max_z\Pr(c\equiv z\bmod2^r)\prec2^{-r}$，则
$$
 \boxed{\displaystyle
 \mathbb E_c\,\frac{E_b(A_b^*(c))}{W_s(c)^3}
 \prec 2^{(8\alpha-5)b+0.0486r+2\delta s}.} \tag{1}
$$
这里 $r\to\infty$，$\prec$ 表示可忽略 $2^{o(r)}$ 因子。只对低 $r$ 位的分布有要求。

## 一、一个平移平均

令 $C_j$ 为模 $2^j$ 的四元组 $(x,u,v,w)$ 的个数，使得
$$
 x+\epsilon_1u+\epsilon_2v+\epsilon_3w\in S_j
 \quad\text{对所有}\quad(\epsilon_1,\epsilon_2,\epsilon_3)\in\{0,1\}^3 .
$$
对固定奇数 $c$，
$$
 \sum_{h\bmod2^j} E_j(A_j(c,h))\le C_j . \tag{2}
$$
事实上，把加法关系中的四点写成 $x,x+u+v,x+u,x+v$，令 $D_j(u,v)$ 为这四点都在 $S_j$ 中时 $x$ 的选择数。于是
$$
 \sum_h E_j(A_j(c,h))=\sum_{u,v}D_j(u,v)D_j(cu,cv)
 \le\sum_{u,v}D_j(u,v)^2=C_j .
$$
第一式用 $cx+h$ 随 $h$ 走遍所有值，第二步用置换和柯西不等式，最后两份四点的基点之差即为 $w$。

下述矩阵计数给出
$$
 C_j\ll8.465^j,\qquad \log_2(8.465)-1<8\alpha-5+0.0486 . \tag{3}
$$
改用 $x,a=x+u,b'=x+v,c'=x+w$ 作为四个自由变量。其余四个数为
$$
 a+b'-x,\quad a+c'-x,\quad b'+c'-x,\quad a+b'+c'-2x.
$$
从低位向高位读，保留八个连续 $1$ 的末尾长度以及上面四个表达式的进位。每一步有 $16$ 种自由位组合，对四个表达式按位代入，加入各自进位，取非负模二余数作当前位，以向下取整的商作新进位，允许负进位。一旦有连续三个 $1$ 就丢弃，最后不限制进位。这给出非负整数矩阵 $T$，从全零状态可达的状态有 $1693$ 个，$C_j$ 等于向量 $T^j\mathbf1$ 在初态的分量。运行 [cube_energy.py](cube_energy.py) 可逐分量验证
$$
 1000\,T^{13}\mathbf1\le8465\,T^{12}\mathbf1 .
$$
用非负性即得第一式。第二式可由 $\alpha>0.87914$ 后取整数幂验证。

## 二、对奇数斜率逐段提升

固定 $k\ge j\ge1$，给定奇数 $c_0\bmod 2^k$，在其所有模 $2^{k+j}$ 的提升 $c=c_0+2^k t$ 上均匀平均。有
$$
 \mathbb E_t E_{k+j}(A_{k+j}^*(c))\ \le\
 E_k(A_k^*(c_0))\,C_j/2^j. \tag{4}
$$
为此，先固定下方的四个奇数 $x_i$，它们属于 $A_k^*(c_0)$ 且满足低位加法关系。提升各坐标为 $x_i+2^k y_i$。上方四个 $y_i$ 必须满足一个带常数进位的加法关系。忽略跨越边界的禁字后，还必须有
$$
 y_i\in A_j(c_0,h_i),\qquad
 h_i=\lfloor c_0 x_i/2^k\rfloor+t x_i\bmod2^j .
$$
这是因为 $k\ge j$，可丢掉 $2^{2k}t y_i$。对四个可能不同的集合 $B_i$，带常数的加法关系的解数至多为 $\prod_i E_j(B_i)^{1/4}$。将同余的示性函数用加法傅里叶级数展开，常数产生的相位模长为一，对四个和用 Hölder 不等式即得此界。

于是再对 $t$ 用一次 Hölder 不等式。每个 $x_i$ 都是奇数，故每个 $h_i$ 单独均匀，四个 $h_i$ 无需独立。逐项用 (2)，每组低位解的平均提升数至多为 $C_j/2^j$，即得 (4)。

从 $k=1$ 起重复取 $j=\min(k,r-k)$，到达 $k=r$ 之前只有 $O(\log r)$ 次。由 (3)、(4)，在所有模 $2^r$ 的奇数上均匀平均时
$$
 \mathbb E_c E_r(A_r^*(c))\prec 2^{(8\alpha-5+0.0486)r}.
$$
由于计数非负，在引理所要求的低位概率上界下，此式仍成立。

## 三、剩下的 $s$ 位

对于所有 $c,h$，有
$$
 |A_s(c,h)|\ll2^{(2\alpha-1)s} W_s(c). \tag{5}
$$
将两个 $S_s$ 示性函数展开，再按频率的既约分母 $2^j$ 分组即可，见[进位估计第四节](carry-energy.md)。额外的平移 $h$ 只产生模长为一的相位。

低 $r$ 位的四元组给定后，上方的四个 $s$ 位仍须满足一个带进位的加法关系。用 (5) 估计前三个字各自的选择数，最后一个字至多有一种取值。于是
$$
 E_b(A_b^*(c))\ll E_r(A_r^*(c)) 2^{3(2\alpha-1)s}W_s(c)^3.
$$
因 $3(2\alpha-1)=8\alpha-5+2\delta$，除去 $W_s(c)^3$ 并平均即得 (1)。
