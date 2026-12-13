# 路线 D 第四轮算子附录　固定底点上的随机直线矩

本附录证明 [第四轮主稿](./route_D_r4.md) §§5–7 所用的理想化闭路和估计。底点和整数 \(N\) 均固定。这里的期望仅用于主稿式 (163) 已经导出的有限个独立均匀直线变量，不把任何实际算术系数假设为随机。

辅助素数列表、行列式格、分离条件和两种边的划分参考了 [Lichtman 预印本 §§9–11](https://arxiv.org/pdf/2611.28392#page=24) 及 [Li–Liu–Luo–Song 预印本附录 B](https://hexagonmath.org/pdf/2612.01196v1#page=18)。本附录给出所用的全部算子论证。尤其在每条直线上正交分解为常数和均值零两部分，直接处理同一素数离开列表后再次出现的相依性。下文不引用预印本的估计或形式化结论。

## G.1　命题与参数

设 \(L=\log N,\ e(u)=\exp(2\pi i u)\)。固定 \(0<\alpha<\beta<1/2,\ 0<\iota<1/2-\beta\)，令
\[
 J=\lfloor L^\iota\rfloor,\qquad R=\lceil L^{1/2}\rceil,\qquad H_0=\lceil L^2\rceil.
\]
取固定 \(t\) 个素数集合 \(\mathcal P'_i\) 如主稿 §3，各在
\(e^{\lambda'_i}<p\le e^{2\lambda'_i}\) 中，\(p\nmid N,\ \lambda'_1\ge L^\alpha,\ 2\lambda'_t\le L^\beta,\ \lambda'_{i+1}\ge8\lambda'_i\)。记
\[
 \Pi=\bigcup_i\mathcal P'_i,\quad V_i=\sum_{p\in\mathcal P'_i}\frac1p\asymp1,\quad
 V=\prod_i V_i,\qquad
 \mathscr A=\left\{\prod_i p_i:\ p_i\in\mathcal P'_i\right\}.
\]
\(a,b\) 均在 \(\mathscr A\)，带同一实权 \(\eta_Y\)，模长至多 1，支撑于 \([Y,4Y]\)。下文只考虑非空尺度，故 \(e^{L^\alpha}/4\le Y\le \exp(2t L^\beta)\)。辅助标签 \(c\) 是各带 \(J+1\) 个素数的平方自由乘积，整体权
\[
 \kappa=((J+1)!)^t V^{-(J+1)}.
\]
记 \(P(v)\) 为整数 \(v\) 的素因子集合，本附录只对以上平方自由乘积及其因子使用此记号。为简化公式写
\[
 \delta_p=(p+1)^{-1},\qquad \delta(U)=\prod_{p\in U}\delta_p,\qquad
 \delta(v)=\delta(P(v)).
\]
在 \(b\mid c\) 时记 \(d=c/b\)，只取 \(D\le d<2D\)，令 \(S=DY\)。主稿 (157) 的归一化为
\[
 (J+1)^{-t} V^{-1} \frac Dd\,\eta_Y(b)\eta_Y(a).
\tag{G1}
\]


给定任意主稿 (163) 中的底点 \(x,y,r_0\)，记 \(\tau(w)=w_1+r_0w_2\)，
\[
 Gw=(x\tau(w),\,y\tau(w)-Nw_2/x)^{\mathsf t},\qquad
 \det G=-N.
\]
允许的 \(w\) 是通常原始的整数向量，且 \(Gw\in[S X_1,16S X_1]\times[X_2,2X_2]\)，其中底点 \((x,y)\) 也在该盒内，\(X_1X_2\asymp N\)。因此
\[
 1/16\le\tau(w)\le16,\qquad
 |w_2|\ll S,\qquad
 \frac{\tau(w')}{\tau(w)}\in[1/16,16].
\tag{G2}
\]
最后一式因两个首坐标都在同一盒内。本文在用到它时，放宽为 \([1/256,256]\) 也足够。

给定原始 \(w\)，选 \(\widehat w\) 使 \(\det(w,\widehat w)=1\)，定义 \(\rho=\tau(\widehat w)/\tau(w)\)。改变 \(\widehat w\) 只改变 \(\rho\) 的整数部分。状态 \((w,c)\) 要求通过主稿 §7.1 的两条良好性测试。

* 对所有允许的 \(d=c/b\) 和整数 \(1\le j\le Y^{1/5}\) 有 \(\|jd\rho\|>Y^{-7/10}\)，\(\|\cdot\|\) 表示距最近整数。
* 给非空带集 \(I'\subseteq\{1,\dots,t\}\)，令 \(i_*=\max I'\)，\(\lambda_*=\lambda'_{i_*}\)。令 \(Z'\) 从 \(I'\setminus\{i_*\}\) 的每带各选一个素数相乘，\(T_f\) 从其余 \(i\notin I'\) 的每带各选一个素数相乘。空积为 1。赋 \(T_f\) 概率 \(\prod_{p_i\mid T_f}1/(p_i V_i)\)。除总概率至多 \(e^{-\lambda_*/4}\) 的选择外，不同 \(dZ'\) 对应的 \((dZ') T_f\rho\bmod1\) 两两距离至少 \(1000e^{-\lambda_*}\)。

位置及良好性都只依赖各自端点。令 \(P_0(w,c)\) 为这两项的指示。额外的端点删减也允许，只需与下述随机直线无关。

设
\[
 \mathfrak M=\bigcup_{q\le L^{A_0}}\bigcup_{j\bmod q}^{*}
 \{\theta\in\mathbb R/\mathbb Z:\|\theta-j/q\|\le2L^{A_0}/Y\},\qquad
 \mathfrak m=(\mathbb R/\mathbb Z)\setminus\mathfrak M.
\]
记
\[
 K(w,w',a,b,d)=
 \int_{\mathfrak m} e\left(\theta\left(\det(w,w')/d+b-a\right)\right)d\theta
\tag{G3}
\]
并在 \(d\nmid\det(w,w')\) 时设为零。主稿 (157) 经 \(G\) 换元后相位是此处的相反数。由 \(\mathfrak m=-\mathfrak m\) 两积分相等。若 \(d\mid\det(w,w')\)，可以用
\[
 K=K_{\rm eq}-K_{\rm maj},\qquad
 K_{\rm eq}=1_{\det(w,w')=d(a-b)},\qquad
 |K_{\rm maj}|\le|\mathfrak M|\ll L^{3A_0}/Y .
\tag{G4}
\]
两项均保留 \(d\mid\det(w,w')\)。由 (G2)，\(|\det(w,w')|\ll S\)，无需附加行列式光滑权。

对每个 \(p\in\Pi\)，独立均匀取 \(\ell_p\in\mathbb P^1(\mathbb F_p)\)。由于 \(w\) 原始，记 \([w]_p\) 为其模 \(p\) 所张的唯一一条直线。写
\[
 C_{w,c}=\{\ell_p=[w]_p\ \text{对所有 }p\mid c\},\qquad
 \mathbb P(C_{w,c})=\delta(c).
\]
保留满足 \(P_0\) 及 \(C_{w,c}\) 的状态。从 \((w,c)\) 到 \((w',c')\) 的边按 \(b\mid c,\ d=c/b\sim D,\ (a,c)=1,\ c'=ad\) 求和，权为 (G1) 乘 (G3)。共享素数 \(p\mid d\) 的两端线一致正好等价于 \(d\mid\det(w,w')\)。闭路要求首尾向量均为 \(e_1=(1,0)^{\mathsf t}\)，首尾标签分别求和，不要求相等。令 \(\mathfrak M_R(x,y,r_0)\) 为所有长 \(2R\) 闭路权之和乘一次 \(\kappa\)，再取直线期望，正是主稿式 (163) 的量。

**命题。** 对任意固定 \(E_0>0\)，若
\[
 A_0>E_0+3,\qquad \iota t/2>E_0+3,
\]
则对充分大的 \(N\)，逐底点有
\[
 \boxed{\quad 0\le\mathfrak M_R(x,y,r_0)\le L^{-2R E_0}.\quad}
\tag{G5}
\]
阈值可依赖上述固定参数与盒子的固定比较常数。整项的对数损失另在主稿中支付。

## G.2　每个素数上的精确正交分解

### G.2.1　条件空间

令 \(\Omega_U\) 为 \(p\in U\) 的独立线空间之积，配均匀概率，所有向量空间均为有限维。条件 \(\ell_p=[w]_p\) 对 \(p\mid c\) 已固定这些坐标，故取
\[
 \mathscr H=\bigoplus_{w,c} L^2(\Omega_{\Pi\setminus P(c)}),
 \qquad
 \|f\|_{\mathscr H}^2=
 \kappa\sum_{w,c}\delta(c)\,\mathbb E |f_{w,c}|^2 .
\]
可在整个位置盒上定义直和，以 \(P_0\) 归零坏点。记 \(K_0\) 为 (G1) 与 (G3) 及两端 \(P_0\) 的乘积。定义算子
\[
 (\mathsf T f)_{w,c}
 =
 \sum_{\substack{b\mid c,\ a,b\in\mathscr A,\ (a,c)=1\\
 d=c/b\sim D,\ c'=ad,\ w'}}
 K_0
 \prod_{p\mid a}1_{\ell_p=[w']_p}\,
 f_{w',c'}\big(\ell_{\Pi\setminus P(ca)},\,([w]_p)_{p\mid b}\big).
\tag{G6}
\]
在 \(d\nmid\det(w,w')\) 时 \(K_0=0\)。这里未对其余的线做新的独立抽样。确实，将第 \((w,c)\) 个分量延拓到所有线，在 \(C_{w,c}\) 外延拓为零，便等距嵌入权为 \(\kappa\) 的全线直和空间。每个实际线配置的转移保留这一子空间，其限制即 (G6)。交换两端并交换 \(a,b\) 给出自伴性。

令 \(u_{w,c}=1_{w=e_1}\) 为常数线函数，标签遍历全部选择。于是
\[
 \mathfrak M_R=\langle u,\mathsf T^{2R}u\rangle,\qquad
 \|u\|^2\le\kappa\prod_i
 \frac{(\sum_{p\in\mathcal P'_i}\delta_p)^{J+1}}{(J+1)!}\le1.
\tag{G7}
\]
首尾同一向量上所有标签的配对都在内积中，未额外施加标签相等。

### G.2.2　保留线依赖的指标集合

对每个 \(p\nmid c\)，将线函数分成常数与均值零两个正交子空间。张量展开后，\(f_{w,c}\) 分为 \(f_{w,c,U}\)，其中 \(U\subseteq\Pi\setminus P(c)\)。该分量只依赖 \(\ell_U\)，对 \(U\) 内每个坐标单独取平均都为零。用计数测度写，平方范数为
\[
 \kappa\sum_{w,c,U}\delta(c)\delta(U)
       \sum_{\ell_U}|f_{w,c,U}(\ell_U)|^2 .
\tag{G8}
\]
若暂时允许每个分量为 \(\ell_U\) 的任意函数，得到较大的加权计数空间。记从它到上述逐坐标均值零子空间的正交投影为 \(P_{\rm z}\)。在 \(U=\varnothing\) 处是恒等算子。

下面给出这个大空间上的矩阵 \(\mathsf E\)。行是 \((w,c,U,\ell_U)\)，列是 \((w',c',U',\ell'_{U'})\)。保持 (G6) 的算术条件，置
\[
 I_a=U\cap P(a),\quad I_b=U'\cap P(b),\qquad
 U\setminus I_a=U'\setminus I_b=:U_* .
\]
最后一个等号是硬性要求。并要求三组线满足
\[
 \ell_{U_*}=\ell'_{U_*},\quad
 \ell_p=[w']_p\ (p\in I_a),\quad
 \ell'_p=[w]_p\ (p\in I_b).
\tag{G9}
\]
在这些条件下计入矩阵元
\[
 K_0\,\delta\big(P(a)\setminus I_a\big).
\tag{G10}
\]
各行直接按列求和，不另乘 (G8) 中的权。该权只用于内积。

在正交分解下，有精确恒等式
\[
 \boxed{\quad
 \mathsf T=(P_{\rm z}\mathsf E P_{\rm z})\big|_{\operatorname{im}P_{\rm z}} .
 \quad}
\tag{G11}
\]
事实上，(G6) 对 \(p\mid b\) 代入 \([w]_p\)。若输入分量不依赖此线，代入无作用。若依赖，正是 (G9) 的第三组条件。对 \(p\mid a\)，输入分量没有该坐标，将输出指示展开为
\[
 1_{\ell_p=[w']_p}
 =\delta_p+\big(1_{\ell_p=[w']_p}-\delta_p\big).
\]
常数贡献给出 (G10) 的 \(\delta_p\)。均值零贡献为 (G9) 第二组指示经输出投影所得。其余线依赖坐标既未被取值也未乘入指示，恰为两端相同的 \(U_*\)。逐坐标相乘即得 (G11)。特别地，若某素数先后多次出现在标签中，本式仍是同一线变量上的精确展开。中间的投影不能在计算矩时擅自删去，但取算子范数时可用它是压缩。

每一边满足
\[
 \delta(c)\delta(U)\delta(P(a)\setminus I_a)
 =\delta(d)\delta(a)\delta(b)\delta(U_*)
 =\delta(c')\delta(U')\delta(P(b)\setminus I_b).
\tag{G12}
\]
故在 (G8) 中 \(\mathsf E\) 自伴，分别按两个素数集合所占的带划分后，伴随恰好交换两组带。这里采用互异素数的集合，每个集合只计一次。

每沿一条边，\(\big||U'|-|U|\big|\le t\)。起始 \(u\) 只有 \(U=\varnothing\) 的分量。令 \(\mathsf E_0\) 为在两端限制 \(|U|\le H_0\) 的压缩。因 \(2Rt\le H_0\)，(G7) 的整个 \(2R\) 次幂中可将 \(\mathsf E\) 换为 \(\mathsf E_0\)，\(P_{\rm z}\) 与这个截断对易。因此
\[
 0\le \mathfrak M_R\le\|\mathsf E_0\|^{2R}.
\tag{G13}
\]
后面只需估一个有限矩阵的范数，不需要对有符号路径逐项取绝对值。

## G.3　共享的行列式格与长度平衡

对 \(w\) 固定，若 \(d\mid\det(w,w')\)，则
\[
 w'=j_0 w+jd\,\widehat w,\qquad
 j_0+jd\rho=\tau(w')/\tau(w),\qquad j_0,j\in\mathbb Z .
\tag{G14}
\]
这是因为 \(w,\widehat w\) 构成整数基。对给定 \(j\)，由 (G2) 只有常数个 \(j_0\)。等式核指定 \(j=a-b\)。主弧核允许 \(O(Y)\) 个 \(j\)，每个权 \(\ll L^{3A_0}/Y\)。

固定一个 \(d\) 和共享标签的模 \(p\mid d\) 直线。两端同时落在
\[
 \Gamma=\{v\in\mathbb Z^2:v\bmod p\in[w]_p\ \text{对各 }p\mid d\}
 =\mathbb Z w+\mathbb Z d\widehat w .
\]
这是一张指标 \(d\) 的格。取线性映射
\[
 B:v\longmapsto\big(\tau(v),\,v_2/S\big).
\]
由 (G2)，原盒内的向量在 \(B\) 下落于固定大小矩形。\(B\Gamma\) 的余体积 \(d/S\asymp 1/Y\)。

**格基引理。** 若此块中有通过第一项测试的源点 \(w,c\) 且 \(c/b=d\)，则存在 \(\Gamma\) 的正向整数基 \(\mathcal B\)，使两端可写为
\[
 w=\mathcal B k,\qquad w'=\mathcal B l,\qquad
 \det(w,w')/d=\det(k,l),
\]
所有可能的 \(k,l\) 均落在同一坐标盒 \([-P_1,P_1]\times[-P_2,P_2]\)，且
\[
 P_1P_2\asymp Y,\qquad Y^{1/10}\le P_i\le Y^{9/10}.
\tag{G15}
\]

证明。若非零 \(v\in\Gamma\) 有 \(|Bv|_\infty<Y^{-17/20}\)，写 \(v=j_0w+jd\widehat w\)。由
\(
 \det(w,v)=\tau(w)v_2-w_2\tau(v)
\)
得到
\[
 |j|\ll Y^{3/20},\quad
 |j_0+jd\rho|\ll Y^{-17/20}.
\]
若 \(j=0\)，则 \(j_0=0\)，矛盾。否则第一项良好性测试被违反，因 \(Y\) 充分大。故 \(B\Gamma\) 中最短非零向量的欧氏长度 \(r_1\ge Y^{-17/20}\)。

选最短向量为基的第一项。它在格中原始，可用 Bézout 恒等式补成正向基。对第二项减去第一项的整数倍，使平行投影长度至多 \(r_1/2\)，垂直投影长度为 \(h=(d/S)/r_1\)。由于第二项长度 \(r_2\ge r_1\)，有 \(h\ge\sqrt3 r_1/2\)，从而两基向量夹角的正弦有正常数下界，且
\[
 r_1r_2\asymp d/S,\qquad
 Y^{-17/20}\le r_1\le r_2\ll Y^{-3/20}.
\]
将基拉回 \(\Gamma\)。任意 \(|Bv|\ll1\) 的格点，其两个基坐标模长各 \(\ll1/r_i\)。取适当常数倍后上取整得到 (G15)。引理证毕。

对 \(p\nmid d\)，加任意一条条件 \([w']_p=\ell\) 后，由 \(\det\mathcal B=d\) 得到 \(l\) 上一个非平凡的线性同余。固定余下坐标，对系数非零的坐标按进程计数，所以目标数
\[
 \ll Y\big(1/p+Y^{-1/10}\big).
\tag{G16}
\]
在无良好源点的块中所有矩阵项已由 \(P_0\) 归零。

## G.4　两个带集均空时保留次弧的傅里叶抵消

将 \(I_a,I_b\) 所占的带下标集分别记为 \(I',B'\)。每个素数乘积在各带恰有一个因子，故给定 \(a,b,I',B'\) 时 \(I_a,I_b\) 唯一。先估 \(I'=B'=\varnothing\) 的部分，记该矩阵为 \(\mathsf E_{\varnothing,\varnothing}\)。这时 \(U'=U\)，\(\ell'_U=\ell_U\)，并要求 \(a,b\) 均与 \(U\) 无交。这里的“与 \(U\) 无交”对整数表示其素因子集合与 \(U\) 无交。

暂允许 \(a,b\) 有共同素因子，保留 \((a,d)=(b,d)=1\) 以及全部单端点条件。新增边只是人为定义的矩阵元，仍按 (G10) 的 \(\delta(a)\) 计算，仍只要求共享的 \(d\) 线上对应。按 \(U,\ell_U,d,([w]_p)_{p\mid d}\) 分块。固定这些数据后，源由 \((w,b)\) 确定，目标由 \((w',a)\) 确定。

把 (G8) 换为普通计数二范数，行乘以源权平方根，列除以目标权平方根。对固定块，(G10) 中的 \(\delta(a)\) 因此变成 \(\sqrt{\delta(a)\delta(b)}\)。两边 \(Y^{1/2}\sqrt{\delta(a)},Y^{1/2}\sqrt{\delta(b)}\) 各自有界。位置、原始性、素数限制与良好性全是端点乘子。将 (G15) 的坐标盒扩大到全部整数坐标，\(a,b\) 扩大到 \([Y,4Y]\) 的全部整数，原来的限制通过零延拓与端点乘子实施。去掉 \(O_t((J+1)^{-t})\) 的归一化后只需估计核
\[
 \frac1Y\int_{\mathfrak m}
       e\big(\theta(\det(k,l)+b-a)\big)\,d\theta .
\tag{G17}
\]

对 \(a,b\) 用 Parseval，(G17) 的范数至多
\[
 Y^{-1}\sup_{\theta\in\mathfrak m}
 \left\|\left(e(\theta\det(k,l))\right)_{k,l}\right\|_{2\to 2}.
\]
具体地，测试双线性形式时分别对系数作 \(\sum_a f_{l,a}e(-a\theta)\)、\(\sum_b g_{k,b}e(-b\theta)\)，在 \(\theta\) 上用 Cauchy，再把两平方积分扩大到整圆即可。矩阵 \(e(\theta\det(k,l))=e(\theta k_1 l_2)e(-\theta k_2 l_1)\) 是两个长方矩阵的张量积，交换两个列坐标后两矩阵范数相同。只需界定
\(\left\|(e(\theta u v))_{|u|\le P_1, |v|\le P_2}\right\|^2\)。

由抽屉原理，对 \(\theta\in\mathfrak m\) 有既约 \(j/q\) 满足
\[
 L^{A_0}<q\le Y/L^{A_0},\qquad
 |\theta-j/q|\le\frac1{q\lfloor Y/L^{A_0}\rfloor}\le q^{-2}
\]
（取适当实代表）。若 \(q\le L^{A_0}\) 就在主弧内，故下界成立。把 \(u\) 分成长度至多 \(q/2\) 的区间。在同一区间内，相异的 \(\theta u\bmod1\) 间距至少 \(1/(2q)\)。该区间矩阵与自身伴随的乘积，逐行绝对和由几何级数至多
\(O(P_2+q\log(2q))\)，因为第 \(j\) 个邻点距离至少常数乘 \(j/q\)。按区间对输出平方范数求和，所需长方矩阵的范数平方
\[
 \ll (1+P_1/q)(P_2+q\log(2q))
 \ll Y\big(L^{-A_0}+Y^{-1/10}\big)\log(2Y).
\tag{G18}
\]

固定源点标签 \(c\) 后，至多有 \((J+1)^t\) 个 \(d\)，目标同样。故按上述块的双线性界相加，在块指标上用 Cauchy，重复数正好能由 (G1) 的 \((J+1)^{-t}\) 支付。其余各块下标在确定 \(d\) 和一个端点后都唯一。

最后扣除临时放入的 \((a,b)>1\) 的边。固定 \(b\)，有
\(\sum_{a:(a,b)>1}\delta(a)\ll_t e^{-L^\alpha}\)，因为至少一个带内的素数已被指定。固定 \(a,b,d,w\) 后，按 (G14)、(G4)，目标的核绝对和 \(\ll 1+L^{3A_0}\)。故临时放入矩阵的绝对行和 \(\ll_t(1+L^{3A_0})e^{-L^\alpha}\)，伴随也成立。这里其伴随仍由 (G12) 中 \(\delta(c)\delta(a)=\delta(c')\delta(b)\) 给出，该等式在临时允许的共同素数下也成立。加权 Schur 估计得到
\[
 \|\mathsf E_{\varnothing,\varnothing}\|
 \ll_t (L^{-A_0}+Y^{-1/10})\log(2Y)
           +(1+L^{3A_0})e^{-L^\alpha}.
\tag{G19}
\]

## G.5　至少一个带集非空时的计数

固定 \(I',B'\) 且至少一个非空。以 (G4) 分开等式核与主弧核。对给定的行，选 \(b\mid c\) 后 \(d\) 唯一。选完 \(a,w'\) 后，\(U'\) 及其线也唯一，因为
\(U'=(U\setminus I_a)\cup I_b\) 并有 (G9)。\(a\) 中由 \(I'\) 指定的每个素数必须从 \(U\) 取，其余带的选择在行和中带权 \(\delta_p\)。这些带的权和至多 \(\prod_{i\notin I'}V_i\ll_t 1\)。故绝对行和的粗界为
\[
 O_t(H_0^{|I'|})\quad\text{和}\quad
 O_t(H_0^{|I'|}L^{3A_0})
\tag{G20}
\]
分别对应等式核与主弧核。这里已经用 \(b\) 的选择数抵消了 \((J+1)^{-t}\)。由 (G12)，伴随的同类界交换 \(I',B'\)。

### G.5.1　等式核

当 \(I'\ne\varnothing\)，记 \(i_*=\max I'\)，先固定从 \(U\) 中选的 \(p\in\mathcal P'_{i_*}\) 及其已有的线 \(\ell_p\)。\(p\) 至多 \(H_0\) 种，且 \(p\nmid c\)。固定其余新选带的乘积 \(T_f\)，用第二个良好性条件的记号写 \(a=pZ'T_f,\ U_1=d Z'T_f\)。等式核强制
\[
 \det(w,w')=d(a-b)=p U_1-c,\qquad
 w'=j_0w+(p U_1-c)\widehat w.
\]
模 \(p\) 后，\(-c\,\widehat w+j_0w\) 构成一条不过原点的仿射直线，因此 \([w']_p=\ell_p\) 至多允许一个 \(j_0\equiv j_*\bmod p\)。这个余类不依赖于 \(U_1\)。把它代入 (G2) 得
\[
 U_1\rho\bmod1\ \in\
 \frac{c\rho-j_*+[1/16,16]}p\bmod1.
\tag{G21}
\]
右边是长至多 \(16/p\) 的圆周区间。除测试二允许的坏 \(T_f\) 外，最多一个 \(U_1\) 可行。由于 \((a,c)=1\)，有
\[
 d=(c,U_1),\qquad b=c/d,\qquad Z'=U_1/(dT_f).
\]
其余由 \(U\) 选出的素数因子随即全部确定。再由 (G14)，\(j_0\) 至多常数种。这一步节省了 \(b\) 的全部选择数，须在决定 \(b\) 之前使用 (G21)。

坏 \(T_f\) 的总权至多 \(\prod_{i\notin I'}V_i\,e^{-\lambda_*/4}\)，因 \(\delta_p\le1/p\)。在坏部分用 (G20) 的同一计数。故 \(I'\ne\varnothing\) 时绝对行和
\[
 \ll_t H_0(J+1)^{-t}+H_0^t e^{-L^\alpha/4}.
\tag{G22}
\]
若仅 \(B'\) 非空则对伴随使用 (G22)。因为 \(H_0=O(L^2)\) 且 \(\iota t/2>E_0+3\)，(G22) 对充分大 \(N\) 有界。任一侧的空集情形已由 (G20) 给常数界。按加权 Schur 估计，等式核部分的范数至多
\[
 O_t(L^{1-\iota t/2})+O_{B,t}(L^{-B})
\tag{G23}
\]
对任意固定 \(B>0\) 成立。

### G.5.2　主弧核

若 \(I'\ne\varnothing\)，固定 \(a,b,d\) 及一个 \(p\in I_a\)。必有 \(p\nmid d\)，而目标满足 \([w']_p=\ell_p\)。由 (G16) 和 (G4)，在 (G20) 第二项外再得一个因子 \(O(e^{-L^\alpha}+Y^{-1/10})\)。若只有 \(B'\) 非空，改在伴随端得到同样的节省。在另一端用 (G20) 的粗界。因此主弧核部分的范数
\[
 \ll_t H_0^t L^{3A_0}\big(e^{-L^\alpha}+Y^{-1/10}\big)^{1/2}
 \ll_{B,t,A_0} L^{-B}.
\tag{G24}
\]
上述加权 Schur 估计均仅需绝对行和与按 (G8) 所取伴随的绝对行和。这可由逐行 Cauchy 后按权求和直接得到，无需假定不同线条件在一次路径内重新独立。

## G.6　合并

至多有 \(4^t\) 个固定的带集对。由 (G19)、(G23)、(G24) 及 \(\log(2Y)\ll_t L^\beta\)，任意固定 \(B\) 下有
\[
 \|\mathsf E_0\|\ll_t L^{\beta-A_0}+L^{1-\iota t/2}
                   +O_{B,t,A_0}(L^{-B}).
\]
取 \(B>E_0+3\)，按命题选择 \(A_0,t\)，充分大 \(N\) 时右边至多 \(L^{-E_0}\)，代回 (G13) 即得 (G5)。

本附录的节省作用于主稿 §3 所标出的素因子乘积。若没有足够多的互相分离区段可供选取，就不能用增大 \(t\) 来取得规定的对数精度。式 (G5) 不直接估计这些缺乏所标因子的原始有符号项。

