# 首位的逼近与一项外部定理

以下列出所用的一个较新的外部数学结果、核查范围和它在本题中的推论。所有有限枚举均不依赖此页。以 $\|x\|$ 记实数 $x$ 到最近整数的距离。

## 所用定理的范围

用 OpenAI 项目中关于曲线周期的子空间定理的整数向量版本。可对照[固定版本的定义与陈述](https://github.com/openai/math/blob/0a7d702ba75d/lean/ComparatorChallenges/CurvePeriodSubspace.lean)、[作者列出的范围](https://github.com/openai/math/blob/0a7d702ba75d/lean/docs/382.md)及 [Andrew Sutherland 公布的核查结果，见 CurvePeriodSubspace](https://math.mit.edu/~drew/leopoldt/)。其中挑战文件给的是待证命题，文件中的 sorry 不能用作证明。Sutherland 核对的是另一个解答模块与该挑战命题的对应关系、依赖项和证明项。页面列出了版本、比较器和内核的复查记录。以下使用其中的 $\texttt{integer\_subspace}$，没有在本机重跑 Lean。这里引用的仅是该明确命题，未将核查结果外推到项目的其他主张。

具体说，在维数 $d\ge2$ 的每一处选取 $d$ 个线性无关的线性形式。无穷处系数属于曲线周期域，有限多素数处系数为代数数。对每个 $\varepsilon>0$，使这些线性形式的相应绝对值的乘积不超过 $\|\mathbf x\|_\infty^{-\varepsilon}$ 的非零整数向量 $\mathbf x$，都包含于有限个真有理线性子空间的并集。以下在素数处只用坐标形式。

为核对无穷处的系数，令 $u$ 是任意正实代数数。取仿射曲线 $\mathbb G_m$，坐标环 $\overline{\mathbb Q}[T,T^{-1}]$ 光滑、微分模秩为一。实参数 $s$ 取路径 $T=u^s$，在 $0,1$ 处端点均代数。对路径积分 $T^{-1}dT$，值为 $\log u$。这是定义中只有一项的迭代积分，因此 $\log_2 u=\log u/\log 2$ 也在该域中。这里 $\log$ 为自然对数。

## 旋转角的不等式

记 $\beta=\log_2 9$。对任意 $\varepsilon>0$，
$$
 \boxed{\displaystyle\|2^j q\beta\|\gg_\varepsilon
 |q|^{-1}(2^j|q|)^{-\varepsilon}}
 \quad(j\ge0,\quad q\in\mathbb Z\setminus\{0\}). \tag{A}
$$
取 $X=2^j|q|$，$Y$ 为 $\beta X$ 的最近整数。无穷处取 $X,\beta X-Y$，在 $2$ 处取 $X,Y$。乘积至多为 $|q|\|\beta X\|$。若有无穷多个 $X$ 使 $|q|\|\beta X\|\le X^{-\varepsilon}$，则相应向量高度为 $O(X)$，以 $\varepsilon/2$ 使用定理将迫使某条有理直线包含无穷多个这样的向量。但 $Y/X\to\beta$，而 $\beta$ 无理。有限个例外取最小正比值即可得到 (A)。据此，[同时检查首尾的计数](joint548.md)在引用该定理时适用于所有充分大的尺度。

## 单个乘积也受限制

令 $X_m=205\cdot3^m$，$n$ 为其字长，$y_m=X_m/2^n\in[1/2,1)$。固定任意正实代数数 $r\in[1/2,1]$、有限素数集 $S$。对正整数 $a$ 写 $a_S=\prod_{p\in S}p^{\nu_p(a)}$。则对每个 $\varepsilon>0$ 及充分大的 $m$，
$$
 |y_m-r|\gg_{r,S,\varepsilon} \frac{m_S n_S}{m^{1+\varepsilon}}. \tag{1}
$$
事实上，无穷处用三个形式 $1,m,\Lambda$ 在向量 $(1,m,n)$ 上的值，其中
$$
 \Lambda=\log_2(205/r)+m\log_2 3-n=\log_2(y_m/r).
$$
在各个 $p\in S$ 处取全部坐标，乘积为 $m|\Lambda|/(m_S n_S)$。因 $n/m\to\log_2 3$ 无理，不可能有一个固定非零有理关系 $a+b m+c n=0$ 对无穷多个 $m$ 成立。应用上述定理及对数函数在 $[1/2,1]$ 上的导数界即得 (1)。

若 $X_m$ 的前 $h$ 位和某个固定的最终周期二进制小数 $r$ 的前 $h$ 位相同，则
$$
 h\le \log_2 m-\log_2(m_S n_S)+o(\log m).
$$
因此，例如 $m$ 只有固定的奇数部分时，其最高位起连续重复 $110$ 的总长度是 $o(\log m)$。这里可以取 $r=0.\overline{110}_2=6/7$ 和 $S=\{2\}$。对所有 $m$ 都有 $h\le (1+o(1))\log_2 m$。若目标是开头若干个 $1$，直接用 $r=1$ 的非终止表示。以上限制同时适用于任一预先给定的有限组周期或最终周期字，但没有迫使指定的三位串出现。
