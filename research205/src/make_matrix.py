"""Assemble the standalone paper, sharing mathematical proofs with main.tex."""
from pathlib import Path
root=Path(__file__).resolve().parent

def read(name):
    return (root/(name+'.tex')).read_text().strip()

def section(s, start, end=None):
    i=s.index(start)
    return s[i:s.index(end,i+len(start)) if end else len(s)]

def sub(s,a,b):
    assert a in s,a
    return s.replace(a,b)

def between(s,start,end,new):
    return sub(s,section(s,start,end),new)

def assemble():
    parts=[read('matopen')]
    rat=read('rational')
    rat=sub(rat,'前两节中，各乘数都是同一底数的单项式。现在允许','我们允许')
    rat=sub(rat,r'和单项式情形一样，$W=3^\tau$ 与上一节中适当选择的合法平方、五次方的底数',r'$W=3^\tau$ 与后文适当选择的合法平方的底数')
    rat=sub(rat,'thm:powerfake','thm:allpowers')
    parts.append(rat)
    st=read('rationalST')
    st=sub(st,r'\subsection{选取三个不同的基}',section(read('cuts'),'所用的经典输入是',r'\begin{theorem}')+r'\subsection{选取三个不同的基}')
    parts.append(st)
    gen=section(read('rationalsim'),r'\begin{proof}',r'\subsection{条件信息')
    gen=sub(gen,'这不改变所需构造的数量级。','')
    gen=sub(gen,'2^u','A_D')
    gen=between(gen,r'用第 \ref{sec:powerfake}', '这一选择不预先',r"""先令 $V=1$。各内部系数在各自的候选值中独立均匀取值。
非零多项式消失的概率至多为次数除以最少的候选数，
由对最后一个变量取最高项系数并归纳可知。
因 $H=k^{1-o(1)}$，可同时使所选子式均非零。
再把 $V$ 作为变量，所选子式仍全是非零多项式，合计只须排除 $k^{o(1)}$ 个 $V$。
""")
    gen=sub(gen,r'如在引理 \ref{lem:power-carry}，','')
    gen=sub(gen,'仍以 $D$ 表示 $U$ 的次数，','置 ')
    gen=sub(gen,'$a,s\\le l$','矩阵行列数 $a,s\\le l$')
    gen=sub(gen,'现在反设有无穷多短解','现在反设对某个固定整系数多项式矩阵有无穷多短解')
    parts.append(r'\begingroup\linespread{1.09}\selectfont'+'\n'+read('matpower')+'\n\n'+gen+r'\par\endgroup')
    ent=section(read('entropy'),r'\subsection{用任意给定形状',r'\subsection{两层位置表}')
    allp=read('allpowers')
    allp=sub(allp,r'最长重复块长'+'\n'+r'$O(k/\log k)$，','')
    allp=sub(allp,r'推论 \ref{cor:rat-all}',r'定理 \ref{thm:matrix-end}')
    allp=sub(allp,r'引理 \ref{lem:rat-sim} 所有额外列子式和引理 \ref{lem:power-carry} 的'+'\n'+'原列子式都可如前保留。',r'应用引理 \ref{lem:rat-sim}。')
    allp=sub(allp,r'第 \ref{sec:entropy} 节的两层位置表','两层位置表')
    allp=sub(allp,r'这里不需要处理表本身的重复块，细节如下。',r'位置表采用 Erdős 与 Turán \cite{ETsidon} 的构造。')
    allp=between(allp,r'引理 \ref{lem:power-carry} 和',r'\end{proof}',r"""由引理 \ref{lem:rat-sim} 及定理 \ref{thm:rat} 的证明，
以上选择也保证了第 3 项的联合分布结论。对 $W_*$ 直接使用 $3^\tau$ 的情形。
几何谱结论统一在最后一节论证。
""")
    allp=sub(allp,r'\begin{proof}'+'\n'+r'\proofstep{六组',ent+r'\subsection{具体构造}'+'\n'+r'\begin{proof}[定理 \ref{thm:allpowers} 的构造]'+'\n'+r'\proofstep{六组')
    parts.append(allp)
    flat=read('flat')
    geom=read('matgeom')+'\n\n'+section(flat,'固定平面上',r'\begin{definition}')
    geom+=section(flat,r'\subsection{投影的条件',r'\subsection{拉开一条线段')
    geom=sub(geom,r'由式 \eqref{eq:flat-growth} 得 $|E+E|\le C_K|E|$。','假设 $|E+E|'+r'\le C_K|E|$。')
    geom+=section(flat,r'\subsection{用多边形',r'将式 \eqref{eq:flat-line} 依次')
    geom+=section(flat,r'\proofstep{两个几何估计',r'\begin{proof}[定理 \ref{thm:flat}')
    geom+=r'\subsection{利用有限群的减法}'+'\n'
    group=section(read('group'),'用一个有限阿贝尔群',r'\begin{corollary}')
    group=sub(group,r'如引理 \ref{lem:flat-line}，取','取')
    group=sub(group,r'式 \eqref{eq:flat-box} 加强为','可得')
    group=sub(group,'这次所有 $g_j$ 都独立地在 $G$ 内变化，不再放大取值范围。','所有 $g_j$ 都独立地在 $G$ 内变化。')
    group=group[:group.index('上、下两个方向的条件编号')]
    geom+=group+r"""线段长度总和等于 $L\Delta(P)$，由支撑函数的可加性得到。
非顶点的端点和可以从顶点免费复制或删去，价格不变。
"""
    code=section(flat,r'对每个 $v$，按照 $\Omega_v$',r'这一步没有用到式')
    code=sub(code,r'式 \eqref{eq:flat-conditional}，所需',r'引理假设中的条件上界，所需')
    code=sub(code,'+C ,','+b_0 ,')
    code=sub(code,'其中 $C$ 只依赖倍增常数。','')
    code=sub(code,'O(1+h/L)','O_x(b_0+h/L)')
    code=between(code,r'与式 \eqref{eq:flat-box} 合并',r'\proofstep{从平移后的',r"""与上面的线段和式合并，令 $L\to\infty$ 即得引理的上界。

""")
    code=sub(code,r'\Psi(E;x)-O(1)',r'\Psi(E;x)-O_x(b_0)')
    geom+='\n'+code+r'\end{proof}'
    parts.append(geom)
    p=read('partial')
    inv=read('inverse')
    part=section(p,r'\section{',r'这节把第')
    part+=r"""在模意义下，某些非零坐标会妨碍从每个方向解码。我们保留所有非零坐标，
到最后一步再剔除错误。证明用 \cite{ATG} 中的两种线性操作，
并引入能在每个素数处同时使用的泛函。

\subsection{比较泛函}
"""
    use=section(inv,r'这里沿用以二为底的代价',r'\proofstep{找到一个')
    use=use.replace('在每个素数',r'（下文记为 $\mathsf H$），在每个素数')
    use=sub(use,r'若这样的 $B$',r'对至少两个点组成的集合 $S$，若这样的 $B$')
    use=sub(use,r'阶的 $k$ 点',r'阶的全')
    part+=use
    part+=r"""同理，如果模 $p$ 得到多个共享指标的张量积，
则 $\mathsf H(B)$ 至少是各因子价格的和。
$\mathsf H$ 是普通几何谱泛函，且对位置正比例缩放齐次。
这些性质适用于下面在返还辅助指标后计算净代价的步骤。

\subsection{有一部分坐标能被各方向唯一读出时}
"""
    part+=section(p,'设整数张量 $A$ 的各个指标',r'\subsection{代价有严格缺口')
    parts.append(part)
    mod=section(read('multmod'),r'\section{',r'\begin{corollary}[任意布局')
    mod=between(mod,r'式 \eqref{eq:flat-value}',r'整数乘法中','')
    parts.append(mod)
    parts.append(read('matend'))
    b=read('bibliography')
    bib=section(b,r'\markboth',r'\bibitem{Vojta}')
    for key in ('ST','ETsidon'):
        bib+=section(b,r'\bibitem{'+key+'}',r'\bibitem')
    parts.append(bib+r'\end{thebibliography}'+'\n'+r'\end{document}')
    res=('\n\n'+r'\clearpage'+'\n').join(a.strip() for a in parts)+'\n'
    (root/'matrix.tex').write_text(res)

if __name__=='__main__':
    assemble()

