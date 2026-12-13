# 第二轮补证　逐模绝对值下的有标记项消去

## 结论与证明范围

使用题设的 Dirichlet GRH（含 RH）。记 \(L=\log N\)，偶数 \(N\) 逐个趋于无穷，固定 \(0<\beta<1\)。写
\[
 \mathcal Q=\{q\le N^\beta:(q,N)=1,\ \mu^2(q)=1\},\qquad
 v=(N-n)/q \quad(q\mid N-n,\ 1\le n<N).
\]
允许 \(q=1\)。对所有 \(0<c<1/2\)、\(A>0\) 及所有 \(\mathcal D\subseteq\mathcal Q\)，证明
\[
 \sum_{q\in\mathcal D}
 \left|\sum_{\substack{n<N\\q\mid N-n}}
      \Lambda(n)\mu(N-n)\right|
 \ll_{\beta,c,A} N L^{-c}\sum_{q\in\mathcal D}\frac1{\varphi(q)}
                       + N L^{-A}.                                      \tag{1}
\]
相同上界适用于把内和换成
\(\sum_{n\in\mathcal C,\ q\mid N-n} H_D(n)\log n\,\mu(N-n)\)
（第一轮报告第 3 节）并取 \(A\le12\)。

更重要的是，存在条件 \(\mathcal M(v)\)，仅看 \(v\) 在若干不相交小素数带中是否有因子。加上 \(\mathcal M(v)\) 的那部分在 (1) 中只需右端第二项。余项来自不满足 \(\mathcal M\) 的 \(v\)。由此原目标的上界为 \(O_{\beta,\varepsilon}(N L^{3/2+\varepsilon})\)，尚不足以推出 \(o(N)\)。

**方法来源。** 参阅 [Hughes，arXiv:2612.15815v1，第 4–8 节](https://arxiv.org/pdf/2612.15815#page=23) 中的张量矩、对称化、好状态检验，以及 [Aquila，Hexagon 2612.00985v1，第 2–4 节](https://hexagonmath.org/pdf/2612.00985v1#page=4) 中的模 \(N\) 直线格与标记。两份都是预印本。本证明不以它们的定理或所列的行列式假设作输入。以下重建所需论证，尤其将较短的长变量放在格点第一坐标，给出大位移下的直接计数，在模 \(Nk\) 上处理比较项。与第一轮共用其第 1、2、5.1 节已给出的 GRH 推导、字符正交、除数矩等。本文的“任意精度”指任意预先固定的对数幂。

## 1. 参数与标记

选 \(0<\sigma<\theta<1/2\) 使 \(\theta-\sigma>c\)。选固定 \(b\ge2\) 充分大使
\[
 c_0=(\theta-\sigma)\frac{\log b}{\log(8b)}>c .
\]
从 \(w_1=L^\sigma\) 开始，令 \(w_{i+1}=8b\,w_i\)，保留 \(b w_i\le L^\theta\) 的全部指标。第 \(i\) 带为
\[
 \mathcal P_i=\{p\text{ 素数}:e^{w_i}<p\le e^{bw_i},\ p\nmid N\}.
\]
记 \(V_i=\sum_{p\in\mathcal P_i}1/p\)。由 GRH 素数定理分部求和，\(V_i=\log b+O(e^{-w_i/4})\)（去掉 \(p\mid N\) 的损失 \(O(L e^{-w_i})\)）。带数为 \(O(\log L)\)，总倒数质量为 \(c_0\log L+O(1)\)。令 \(f=e^{L^\sigma}\)。固定整数 \(K\) 稍后按所需精度选择。称 \(v\) 有标记，记为 \(\mathcal M(v)\)，如果它在至少 \(K\) 个不同带中各有一个素因子。

证明核心是以下估计。取任意 \(K\) 个带，按大小重编号 \(1,\ldots,K\)，令
\(\mathcal A=\{\prod_{i=1}^{K}p_i:p_i\in\mathcal P_i\}\)。用 \(R_Z(m)=1_{P^-(m)>Z}\)，其中 \(Z=\exp(L^{3/4})\)。下文 \(e(t)=e^{2\pi i t}\)。

**双线性估计。** 固定 \(B,C,E>0\)，取 \(K\) 充分大。设
\[
 M,P\ge N^{1/6},\quad N L^{-B}\le X=MP\le N,\qquad
 m\in[M,2M),\quad n\in[P,2P).
\]
设 \(\alpha_m,\gamma_n\) 支持在与 \(N\) 互素且 \(Z\)-粗糙的整数上，模至多 \(L^C\)。有一侧的系数还满足以下条件，若是 \(m\) 侧则为
\[
 \frac1M\left|\sum_m\alpha_m\chi(m)m^{it}\right|
 \ll_F\begin{cases}
 L^{-F}&\chi\ \text{主特征},\\
 N^{-\lambda}&\chi\ \text{非主特征}
 \end{cases}
 \quad (r\le N^2,\ \chi\bmod r,\ |t|\le N^3)                          \tag{2}
\]
对任意固定 \(F>0\) 和某固定 \(\lambda>0\) 成立。另一侧亦可承担此条件。则对任意 \(|W(h)|\le\tau(h),|\xi(a)|\le1\)，
\[
 \left|\sum_{h\ge1}W(h)\sum_{\substack{a\in\mathcal A\\ mn+ah=N}}
 \xi(a)\alpha_m\gamma_n\right|\ll N L^{-E}.                            \tag{3}
\]
只需 (2) 在预先有限多个 \(F\) 上的上界。常数与具体带、各段截断点无关。这里没有要求 \(\xi\) 是乘法函数。第 2–7 节证明 (3)，第 8–10 节再说明如何从它得到 (1)。

## 2. 平方、行列式与比较项

两侧互换后可设 \(M\le P\)，(2) 可以在任一侧。将 \(a\) 分到二进区间 \([Y,2Y)\)，共 \(O_K(L)\) 个。只考虑非空区间，故 \(f/2\le Y\le\exp(K L^\theta)\)。用 Cauchy 不等式，\(\sum_{h\le N/Y}|W(h)|^2\ll (N/Y)L^3\)。第二个平方和可把 \(h\) 扩大到全体整数。记扩大后为 \(Q_Y\)，展开得到四个长变量 \(m,n,r,s\)（\(m,r\) 在第一段，\(n,s\) 在第二段），两个标记 \(a,b'\in\mathcal A\cap[Y,2Y)\)。为简洁，下文在等式中将第二个标记写作 \(b\)，与固定带宽常数按上下文区分。令 \(u=bmn,\ u'=ars\)。平方和的约束为
\[
 u-u'=N(b-a),\qquad a\mid N-mn,\quad b\mid N-rs.
\]
在 \((a,b)=1\) 时后两式自动满足。被加权重是
\(\xi(a)\overline{\xi(b)}\alpha_m\gamma_n\overline{\alpha_r\gamma_s}\)。

对每个 \(a,b\)，原平方和中该对的绝对贡献 \(\ll L^{4C+3} X/Y\)。事实上对公用 \(h\) 用 Cauchy，需估计
\(\sum_{v\le4X,\ v\equiv N\bmod a}\tau(v)^2\ll (X/a)L^3\)。
用 \(\tau^2\le\tau_4\)，取出四因子中最大者，其余三个的积 \(d\le(4X)^{3/4}\) 与 \(a\) 互素。对最大者计数得 \(O(X/(ad)+1)=O(X/(ad))\)，再取三重调和和即可。共享素因子的 \(a,b\) 对数 \(\ll Y^2/f\)，由 \(\sum_{p\ge f}p^{-2}\ll1/f\)。故可删去这些对，误差任意精度。

固定大常数 \(A_0\)。在圆周上取
\[
 \mathfrak M=\bigcup_{\substack{k\le L^{A_0}\\(c',k)=1}}
 \{\omega:\|\omega-c'/k\|\le 2L^{A_0}/Y\}.
\]
区间不交，测度 \(\ll L^{3A_0}/Y\)。给定 \(N\mid u-u'\)，令 \(t=(u-u')/N\)。原核为 \(1_{t=b-a}\)，比较核为
\[
 H(t,b,a)=\int_{\mathfrak M}e(\omega(t-b+a))\,d\omega .
\]
若 \(N\nmid u-u'\) 则两核皆为零。每对 \(a,b\) 的比较项绝对贡献 \(\ll L^{4C+3+3A_0} X/Y\)，因为对 \(v=mn,\ v'=rs\) 的约束 \(bv\equiv av'\bmod N\) 两边各至多 5 种配对，\(\sum_{v\le4X}\tau(v)^2\ll XL^3\)。故计算比较项时可恢复全部对。

### 2.1 比较项任意精度

写 \(\omega=c'/k+\lambda'/Y\)。\(u,u'\) 为模 \(Nk\) 的单位。对于群 \(G=(\mathbb Z/Nk)^\times\)，核
\[
 1_{u\equiv u'\bmod N}\ e(c'(u-u')/(Nk))
\]
在每个模 \(N\) 纤维上是两个相位的乘积。为直接保持正规化，令 \(J_0\) 是 \(G\to(\mathbb Z/N)^\times\) 的核（由 CRT 满射，\(|J_0|\le k\)）。对支撑在模 \(Nk\) 单位上的任意有限序列 \(d_u\)，有
\[
 \sum_{v\bmod N}^*
 \left|\sum_{u\equiv v\bmod N}d_u e(c'u/(Nk))\right|^2
 \le \frac{|J_0|}{\varphi(Nk)}\sum_{\chi\bmod Nk}
                 \left|\sum_u d_u\chi(u)\right|^2 .                       \tag{4}
\]
这是在每个纤维分成模 \(Nk\) 的单位类后用 Cauchy 和正交。额外相位 \(e(-c'b/k)\) 在模 \(k\) 单位群上展开为代数和，系数绝对和 \(\le k\)。\(a\) 端同理。

另外的相位 \(e(\lambda'(u/(NY)-b/Y))\) 在缩放变量 \((b/Y,m/M,n/P)\in[1,2]^3\) 上是
\(e(\lambda'(Xx_1x_2x_3/N-x_1))\)。在 \(\log x_i\) 上乘固定光滑紧支撑截断（在该立方体取一）后用 Fourier 展开，将其分为三个幂 \(b^{it_1},m^{it_2},n^{it_3}\) 和模一常数。变换的 \(L^1\) 范数为 \(L^{O(A_0+1)}\)，截到 \(|t_i|\le N\) 误差 \(O(N^{-10})\)，由反复分部求和可得，因为 \(X/N\le1,\ |\lambda'|\le2L^{A_0}\)。\(a,r,s\) 侧同理。

因此按 \(YX\) 归一化一个端点，需控制
\[
 \frac1{\varphi(Nk)}\sum_{\chi\bmod Nk}
   |B_{\chi\psi}(t_1)M_\chi(t_2)P_\chi(t_3)|^2
 \ll_F X^{-1}L^{-F}.                                                      \tag{5}
\]
其中
\(B_\nu(t)=Y^{-1}\sum_{Y\le b<2Y,\ b\in\mathcal A}\overline{\xi(b)}\nu(b)b^{it}\)，
\(M_\chi,P_\chi\) 分别为以 \(M,P\) 归一化的两长多项式，\(\psi\) 是任一模 \(k\) 特征的提升。对另一端点可用共轭。由正交，
\[
 \varphi(Nk)^{-1}\sum_\chi |M_\chi P_\chi|^2\ll X^{-1}L^{4C+3},
\]
因为乘积系数绝对值 \(\le L^{2C}\tau(v)/X\)，每类至多 5 项。因此 \(|B|\le L^{-F'}\) 时成立，\(F'\) 充分大。

对其余特征，令 \(j=\lfloor L/\log(4Y)\rfloor\)。将 \(B^j\) 视为长度 \(<N\) 的多项式。每个积的有序表示数至多 \((j!)^K\)，因为每带有 \(j\) 个带素数可排列。于是
\[
 \sum_\chi |B_{\chi\psi}|^{2j}
 \le Nk (j!)^K Y^{-2j}(2Y)^j=N^{o(1)}.
\]
末式的上界用 \(j\log(j+1)=o(L)\) 以及 \(\log Y=o(L)\)。所以例外特征数 \(\le L^{2F'j} N^{o(1)}=N^{o(1)}\)。其中非主特征用 (2) 的幂次节省，唯一主特征用 (2) 的任意对数精度。这里用 \(N/\varphi(N)\ll L\)，由 \(\prod_{p\le N}(1-1/p)^{-1}\ll L\) 即得。这证明 (5)。最后用 (4) 和两端 Cauchy，恢复 \(Y^2X^2\)，弧长和各个变换共损失 \(L^{O(A_0+1)}/Y\)。故比较项为 \(O_F(XY L^{-F})\)，任意 \(F\) 均可。

下面需要证明差核也有同阶上界。关键在于绝对值不能放到每一条差核边上。

## 3. 算术矩阵与直线格

取 \(\kappa>0\) 使 \(2\theta+3\kappa<1\)，置
\[
 J=\lfloor L^\kappa\rfloor,\quad J_1=J+1,\qquad R=\lceil L^{\theta+2\kappa}\rceil.
\]
每带按权 \(1/(V_i p)\) 独立有放回抽取 \(J\) 个素数。每带内部无重复、且避开 \(a,b\) 的概率为 \(1-O_K(J_1^2/f)\)，故在原核与比较核上作此补充并仅保留成功抽样，误差任意精度。所抽全部素数的积为 \(D\)，将其分到 \([d_0,2d_0)\)，共有 \(O_K(L)\) 个二进段。以下固定此段。置
\[
 H_0=d_0Y,\qquad U=H_0M,\qquad V=P,\qquad
 \mathcal W=[U,8U]\times[V,2V].
\]
有 \(\log H_0\ll_K L^{\theta+\kappa}\)，\(U/V\le H_0=N^{o(1)}\)。

设 \(C\) 跑遍模 \(N\) 的所有由幺模向量生成的循环直线（两个坐标与 \(N\) 的共同最大公因子为一，生成元按单位倍等同）。下标 \(C\) 在此指直线，指数 \(L^C\) 中的 \(C\) 沿用第 1 节的固定常数。令 \(\Lambda_C\) 为它在 \(\mathbb Z^2\) 的原像，格行列式为 \(N\)。位置 \(P_0\) 是 \(\mathcal W\cap\Lambda_C\) 内在该格中原始的向量，附有直线标号 \(C\)。同一整数向量在若干格中原始时，须分别保留。状态为
\[
 (P_0,G),\qquad G=(G_i)_{i=1}^K,\quad G_i\subset\mathcal P_i,\quad
 |G_i|=J_1,\quad \prod G\mid(P_0)_1 ,
\]
各 \(G_i\) 无序。若两状态 \((P_0,G),(Q_0,G')\) 在同一格中且每带恰共享 \(J\) 个素数，则称相邻。令共享积为 \(D\)，去掉的素数积为 \(b=\prod G/D\)，新增积为 \(a=\prod G'/D\)。需 \(D\sim d_0,\ a,b\sim Y\)（\(\sim\) 指半开二进段）。令
\[
 t=\det(P_0,Q_0)/(ND).
\]
这是整数，因为 \(D\) 与 \(N\) 互素。定义差核
\[
 \Psi=\frac{d_0}{D}1_{D\sim d_0}1_{a,b\sim Y}
       \xi(a)\overline{\xi(b)}\,\big(1_{t=b-a}-H(t,b,a)\big).
\]
算术矩阵 \(\mathcal K\) 的相邻项为
\(\Psi\prod_i(V_i J_1)^{-1}\)，其余项为零。分为原核和比较核之差。定义
\[
 C_*^2=\prod_i J_1! V_i^{-J_1},
 \qquad F(P_0,G)=\alpha_{(P_0)_1/\prod G}\overline{\gamma_{(P_0)_2}} .
\]
采用 \(\sum F(P_0,G)\mathcal K((P_0,G),(Q_0,G'))\overline{F(Q_0,G')}\) 的配对约定。

### 3.1 与平方和的精确对应

配对中每条有贡献的边之两端点为 \(P_0=(Dbm,s),Q_0=(Dar,n)\)，此时 \(t=(bmn-ars)/N\) 且 \(|t|\le8Y\)。由于 \(a,b\) 互素，两长变量均为 \(Z\)-粗糙数且 \(Z>8Y\)，\(b>1\) 不可能整除 \(ars\)，故 \(t\ne0\)。若某素数同时整除 \(Dbm,s\)，它大于 \(Z\)，于是整除 \(m,s\)，又与 \(N\) 互素，须整除 \(t\)，矛盾。\(Q_0\) 同理。因此两端点都是环境格 \(\mathbb Z^2\) 的原始向量，各自模 \(N\) 生成唯一的直线。它们在同一格中的条件正是 \(N\mid bmn-ars\)，因为 \((D,N)=1\)。反之每组数据都给出这样的相邻状态。故现在把 \(F\) 在所有非环境格原始位置上置零；这不会改变任何含两端权的配对，矩阵本身及中间状态保持原样。

每段的配对乘以 \(C_*^2/d_0\)，就得到第 2 节差核在成功抽样上的总和乘以 \(\prod_i V_i^{-2}\)。这是由于
\[
 C_*^2\prod_i(V_iJ_1)^{-1}=\prod_i J! V_i^{-J-2},
\]
其中 \(J!\) 将无序共享集还原为有序抽取，\(1/D\) 正给调和权。上式按段理解，抽样只保留本段。并且
\[
 C_*^2\sum |F|^2\ll L^{4C}H_0X,\qquad
 C_*^2\sum_{(P_0,G):F\ne0}1\ll H_0X.                                   \tag{6}
\]
因为可按 \(\prod G\mid(P_0)_1\) 计数，每个端点只有一个标号，\(\sum_{G_i}J_1!/\prod G_i\le V_i^{J_1}\)。

### 3.2 相对坐标

只需考虑含有环境格原始根 \(P_0=(u,v)\in\mathcal W\) 的格。取 \(W=(d,d')\in\mathbb Z^2\) 使 \(ud'-vd=1,\ 0\le d<u\)，令
\[
 j=\lceil Nd/u\rceil,\qquad \zeta=j-Nd/u,\qquad
 B_C=(P_0,\ NW-jP_0).
\]
这是标号格的正向整数基。以 \(z\) 为此基下的坐标，令 \(\tau(z)=z_1-\zeta z_2\)。于是
\[
 (B_Cz)_1=u\tau(z),\quad (B_Cz)_2=v\tau(z)+Nz_2/u,\quad
 \det(B_Cz,B_Cz')=N\det(z,z').                                          \tag{7}
\]
相对位置集合 \(\mathcal Z\) 由原始整数向量 \(z\) 构成，含 \(e_1=(1,0)\)，满足
\[
 1\le s_0\tau(z)\le8,\qquad
 1\le t_0\tau(z)+Nz_2/(s_0 H_0X)\le2,\qquad
 (s_0,t_0)=(u/U,v/V).
\]
从而 \(1/8\le\tau(z)\le8,\ \tau(z')/\tau(z)\in[1/8,8]\)，\(|z|_\infty\ll H_0\)。给任意原始 \(z\) 取整数向量 \(w_z\) 使 \(\det(z,w_z)=1\)，并置
\(r_z=\tau(w_z)/\tau(z)\bmod1\)。它内在地等于该位置的行列式为 \(N\) 的格补向量与位置的第一坐标之比模一，不依赖根和补向量选择。固定 \(z\)，每个行列式值 \(\det(z,z')=j'\) 对应至多 16 个位置，因为
\[
 z'=j'w_z+h z,\qquad h+j'\tau(w_z)/\tau(z)\in[1/8,8].                  \tag{8}
\]
对带素数 \(p\)，标记整除条件变为
\[
 p\mid(B_Cz)_1\quad\Longleftrightarrow\quad
 [z]_p=\ell_p,\qquad
 \ell_p=\ker(u,Nd-ju)\pmod p,                                         \tag{9}
\]
这里 \([z]_p\) 是 \(\mathbb F_p^2\) 中 \(z\) 张成的直线。\(B_C\) 在模 \(p\) 下可逆，故式 (9) 总有意义。这一步必须在 \(\Lambda_C\) 中只取格原始向量；若中间状态在环境格不原始，仍保留其格标号。

## 4. 大位移的根分布及好状态

### 4.1 环境格原始根的计数

设 \(S\) 是带素数的平方自由积，\(S=N^{o(1)}\)，可为空积。给每个 \(p\mid S\) 指定一条直线。对任意轴平行盒
\(\mathcal B\subset[1,8]\times[1,2]\times[0,1)\)，满足 \((s_0,t_0,\zeta)\in\mathcal B\) 及 (9) 各指定直线条件的环境格原始根数为
\[
 \frac{UV}{\zeta_{\rm R}(2)}\,|\mathcal B|
 \prod_{p\mid S}(p+1)^{-1}
 +O(UV N^{-c_1}),                                                       \tag{10}
\]
其中 \(\zeta_{\rm R}\) 为 Riemann zeta 函数，\(c_1>0\) 是绝对常数。误差中可吸收固定次 \(S\) 因子。该式对所用的连续参数全体一致。

先证一个初等完全指数和界。对
\(K(a,b;m)=\sum_{x\bmod m}^* e((ax+b\bar x)/m)\)，有
\[
 |K(a,b;m)|\ll_\epsilon m^{3/4+\epsilon}(a,b,m)^{1/4}.
\]
在共同最大公因子为一时，对 \(a,b\bmod m\) 的四次矩由正交等于 \(m^2\) 乘单位对 \((x,y),(x',y')\) 具有相同和与相同逆元和的数目。对 \(m=p^l\)，和 \(t=0\) 时至多 \(m^2\) 个；当 \(p^h\parallel t,\ h<l\) 时必须
\(p^{l-h}\mid(x-x')(t-x-x')\)。
对 \(i=0,\ldots,l-h\) 分配两个因子的幂，令 \(a'=\min(i,l-h-i)\)。必须 \(2x\equiv t\bmod p^{a'}\)，故至多 \(2m/p^{a'}\) 个 \(x\)，每个至多 \(p^{h+a'}\) 个 \(x'\)。和 \(t\) 的个数至多 \(m/p^h\)，所以总数 \(O((l+1)^2m^2)\)。CRT 给出一般情形 \(m^{2+o(1)}\)。缩放 \((a,b)\mapsto(ua,\bar u b)\) 的轨道含 \(\varphi(m)\) 个等值项，得到所述估计。共同因子 \(g\) 不为一时，先约到 \(m/g\)，提升重数至多 \(g\)。

证明 (10)。固定 \(u\bmod S\)、\(d\bmod S\)、\(j\bmod S\) 三个余数，分别记 \(r,d_1,j_1\)，要求 \((r,d_1,S)=1\)。对固定的 \(u\) 计 \(v\) 在给定长度 \(V'\le V\) 区间内的逆元图 \(d=-\bar v\bmod u\)，代表元取在 \([0,u)\)。需要
\[
 d\equiv d_1\bmod S,\qquad
 -Nd/(Su)\bmod1\in(-j_1+I)/S,
\]
\(I\) 是盒的第三个区间。第一条件作有限 Fourier 展开。第二条件取上下光滑包络，区间端点误差 \(O(U^{-1/100})\)，并截断至 \(0\le |k|\le U^{1/50}\)。具体可把区间扩大或缩小 \(2U^{-1/100}\)，卷积支撑宽 \(U^{-1/100}\) 的单位光滑核，再由反复分部求和把 Fourier 尾压到 \(O(U^{-10})\)；各系数绝对和 \(O(\log U)\)。

要估计的相位为
\[
 e((a/S-kN/(Su))d),\qquad 0\le a<S .
\]
将 \(v\) 的区间计数权按模 \(u\) 展开，零频权为 \(V'/u+O(1/u)\)，非零频 \(h\) 的系数 \(\ll1/\min(h,u-h)\)。将上述 \(d\) 的相位在 \(0,\ldots,u-1\) 上离散展开，系数绝对和 \(O(\log u)\)，由有限几何级数公式即得。故全部非零 \(v\) 频率对每个 \(u\) 的贡献为 \(O(U^{3/4+o(1)})\)，因为
\(\sum_{h\le u/2}(h,u)^{1/4}/h\le \tau(u)\log(2u)\)。
对 \(u\) 求和此界在总量 \(UV\) 中有幂次节省，这里正使用了 \(U/V\le N^{o(1)}\)。

对 \(v\) 零频且 \(k\ne0\)，要在 \(u\asymp U\) 平均下界定单位 \(d\) 的相位和。展开 \((u,d)=1\) 的容斥，用 \(l\mid u,\ m=u/l\)，所得几何级数绝对值至多
\[
 \min(m,\|a l/S-kN/(Sm)\|^{-1}).
\]
在所有 \(u\asymp U\) 上，\(l>U^{1/8}\) 的总和 \(\ll U^{2-1/8}\)，由 \(\sum_{l>U^{1/8}}\sum_{m\ll U/l}m\) 得到。对 \(l\le U^{1/8}\)，若距离至少 \(U^{-1/4}\)，总和 \(\ll U^{5/4+o(1)}\)。否则存在整数 \(h'\) 使
\[
 |kN-m(a l-h'S)|\ll S U^{3/4}.
\]
因 \(k\ne0,\ U\le N^{1/2+o(1)}\)，左边近似的乘积 \(m(a l-h'S)\) 非零，绝对值至多 \(N^{O(1)}\)。对每个 \(l\)，可能的 \(m\) 至多 \(S U^{3/4}N^{o(1)}\)，由逐个整数的除数界可得。因此近整数部分总和 \(\ll U^{2-1/8+o(1)}\)。乘回 \(O(V/U+1/U)\) 后仍有幂次节省。此论证不要求 \(kN\) 与带素数或 \(u\) 互素。

最后 \(v,k\) 双零频，固定 \(u\) 的单位 \(d\equiv d_1\bmod S\) 个数为
\[
 \frac uS\prod_{p\mid u,p\nmid S}(1-1/p)+O(\tau(u)).
\]
对 \(u\equiv r\bmod S\) 在长度 \(U'\) 的区间上，乘积的和为
\[
 \frac{U'}{S\zeta_{\rm R}(2)}\prod_{p\mid S}(1-p^{-2})^{-1}
 +O(\log(2U))
\]
（按与 \(S\) 互素的约数展开）。乘以 \(V'/S\) 和 \(|I|/S\) 就给出每组三余数的主项。对每个 \(p\mid S\)，固定 \(j_1\bmod p\) 时
\((r,d_1)\mapsto(r,Nd_1-j_1r)\)
可逆。指定核线有 \(p-1\) 个非零行可选，\(j_1\) 有 \(p\) 种选择，故每个局部主项比为 \(1/(p+1)\)。总误差可乘 \(S^{O(1)}=N^{o(1)}\)，由 \(U\ge N^{1/6}\) 及上述幂次界，可取例如 \(c_1=1/2000\)。

### 4.2 两项好状态检验

对状态 \((z,G)\) 称 \(D\) 是删去积，如果从每带删去一个素数后所余积为 \(D\)。要求：

1. 对每个删去积 \(D\sim d_0\) 和 \(1\le l\le Y^{1/5}\)，有 \(\|lD r_z\|>Y^{-7/10}\)。
2. 对每个非空指标集 \(I\subseteq[1,K]\)，记 \(i_*=\max I\)。在 \(i\notin I\) 的每带独立按 \(1/(V_i p)\) 抽取一个素数，积记为 \(T\)。除总概率 \(\le e^{-w_{i_*}/4}\) 的例外外，对所有不同整数 \(DB,D'B'\)，有
\[
 \|(DB-D'B')T r_z\|\ge 100 e^{-w_{i_*}}.                                \tag{11}
\]
其中 \(D,D'\) 是删去积，\(B,B'\) 是从 \(i\in I\setminus\{i_*\}\) 的每带各取一个素数的积。

当 \(r_z\) 在圆周上均匀分布且 \(G\) 固定，检验失败概率 \(\ll_K f^{-1/3}\)。第一检验用并集界 \(O(J_1^K Y^{-1/2})\)。第二检验，对固定 \(T\)，可能的 \(DB\) 数目对数至多
\[
 K\log J_1+\sum_{i<i_*} b w_i\le w_{i_*}/6
\]
（此处 \(b\) 为带宽常数）。每对不同整数失败概率至多 \(200e^{-w_{i_*}}\)，再用 Markov 及至多 \(2^K\) 个指标集即可。特别在根 \(z=e_1\) 处 \(r_{e_1}=-\zeta\bmod1\)，可与 (10) 配合。

记 \(\mathcal K_g\) 为两端都通过检验的差核矩阵。

## 5. 独立直线模型的矩界

固定实参数 \(s_0,t_0,\zeta\) 在第 3 节的范围，取 (7) 所定义的有限位置集 \(\mathcal Z\)。在每个带素数 \(p\) 处，独立均匀地选 \(\ell_p\in\mathbb P^1(\mathbb F_p)\)。状态先不要求 (9)，保留所有 \(G\)。记 \(A_g\) 为相对坐标下的好状态差核矩阵，令 \(t=\det(z,z')/D\) 并要求 \(D\mid\det(z,z')\)。这等价于共享素数的线相同。用 \(\Pi_\ell\) 投影到满足 (9) 的状态，记 \(A_\ell=\Pi_\ell A_g\Pi_\ell\)。

对任意 \(G\)，记 \(e_G\) 为根位置 \(e_1\) 上该列表的单位向量。下证对任意固定 \(F>0\)，只要先取 \(A_0\) 再取 \(K\) 充分大，
\[
 C_*^2\sum_G\mathbb E_\ell\langle e_G,(A_\ell A_\ell^*)^R e_G\rangle
 \le L^{-2RF}.                                                         \tag{12}
\]
这是**各个对角矩的和**，不能仅由一个向量和的矩来代替。

### 5.1 张量分解

在每个素数的均匀概率空间上取 \(\mathcal H_p=L^2(\mathbb P^1(\mathbb F_p))\)。设 \(u_p=1\)，\(v_{p,\lambda}=\sqrt{p+1}\,1_{\{\lambda\}}\)，后者是标准正交基，
\(\langle u_p,v_{p,\lambda}\rangle=(p+1)^{-1/2}\)。
令 \(P_p,Q_p\) 分别为常数与其正交补的投影。全体直线空间 \(L^2\) 是这些空间的张量积。

在状态 \(s=(z,G)\) 的 \(\Pi_\ell\) 值域中，每个 \(p\in G\) 的张量因子固定为 \(v_{p,[z]_p}\)，其余因子自由。故在这些值域的直和上，随机矩阵族 \(A_\ell\) 对应到一个固定算子 \(\mathbb A\)。从 \(t'=(z',G')\) 到 \(s\) 的块先乘 \(A_g(s,t')\)，再做如下变换。记 \(G_i\setminus G'_i=\{b_i\},\ G'_i\setminus G_i=\{a_i\}\)。
- 对 \(b_i\) 的自由因子取与 \(v_{b_i,[z]_{b_i}}\) 的内积。
- 对 \(a_i\) 生成自由因子 \(v_{a_i,[z']_{a_i}}\)。
- 其余自由因子上为恒等，因共享素数的线一致。

这直接由投影到指定直线的秩一形式得到。在 (12) 的单项中，投影后的初始向量 \(C_*e_G\) 在自由因子上为常数张量，模长为 \(C_*\prod_{p\in G}(p+1)^{-1/2}\)。这些模长平方之和 \(\le1\)，由无序列表计数和 \(\sum_{p\in\mathcal P_i}1/(V_i(p+1))\le1\) 即得。

将每个自由因子按 \(P_p+Q_p\) 正交分解，称处于 \(Q_p\) 的指标集合为 \(E'\)。每用一次 \(\mathbb A\) 或其伴随，集合大小至多增加 \(K\)。计算 (12) 只需对每个初始向量施加 \(R\) 次交替算子取范数平方，故每一步都可压缩到 \(|E'|\le B_0=KR\)。算子分成 \(4^K\) 项，按 \(I\) 表示从 \(Q_{b_i}\) 中取内积的指标，按 \(S'\) 表示生成后投到 \(Q_{a_i}\) 的指标。若 \(I=S'=\varnothing\) 则称为第零项。下面界定各项的压缩范数。

### 5.2 第零项

固定不变的自由非常数指标集，去掉不得与列表相交的限制只会扩大可用矩阵。记
\[
 \nu_i(p)=\frac1{V_i(p+1)},\qquad m(a)=\prod_i\nu_i(a_i).
\]
所需矩阵的项是
\[
 J_1^{-K}\sqrt{m(a)m(b)}\,1_{\rm good}1'_{\rm good}\Psi .
\]
每个列表改用有序排列，用因子 \((J_1!)^{-K/2}\) 将无序空间等距嵌入。在有序空间中固定每带前 \(J\) 个，只允许最后一个替换，矩阵项去掉 \(J_1^{-K}\)。压回去正是原矩阵，因为每对相邻无序列表有 \((J!)^K\) 个这样的有序配对。固定共享积后，先容许某些 \(a_i=b_i\)。多出的项在加权 Schur 判据下范数 \(\ll_K(1+L^{3A_0})/f\)，权用 \(\sqrt{m(b)}\) 与 \(\sqrt{m(a)}\)。固定一端及另一端的标记乘积时，原核由 (8) 至多 16 个位置，比较核有 \(O(Y)\) 个位置而系数 \(\ll L^{3A_0}/Y\)，相等的标记在自由求和中质量 \(\ll1/f\)。同一估计也适用于反向。

将剩余矩阵按共享素数处的投影线分块。在任何非零块取一个通过检验的位置 \(z_*\)。该块的所有位置均能写成
\[
 z=h z_*+lD w_{z_*},\qquad |l|\ll Y,\qquad
 h+l\alpha=\tau(z)/\tau(z_*)\in[1/8,8],
 \quad \alpha=D\tau(w_{z_*})/\tau(z_*).
\]
用的是 \(|\det(z_*,z)|\ll H_0\) 和 \(D\asymp d_0\)。格 \(\{(l/Y,h+l\alpha): l,h\in\mathbb Z\}\) 的行列式为 \(1/Y\)。由第一检验最短非零向量长 \(\lambda\ge Y^{-4/5}\)，否则 \(0<|l|<Y^{1/5}\) 违反检验。也有 \(\lambda\ll Y^{-1/2}\)，例如对前 \(\lceil\sqrt Y\rceil+1\) 个 \(l\alpha\) 模一抽屉。最短向量必原始，取格补向量并减去整数倍最短向量，其平行分量绝对值 \(\le\lambda/2\)，垂直分量为 \(1/(Y\lambda)\)。所以该有界区域在此格基下落入整数盒 \(\mathcal R=[-A',A']\times[-B',B']\)，其中
\[
 A'\asymp\lambda^{-1},\quad B'\asymp Y\lambda,\quad
 A'B'\asymp Y,\quad \min(A',B')\gg Y^{1/5}.
\]
定向使从整数盒到 \(z\) 的矩阵 \(B_D\) 行列式为 \(D\)，则 \(t=\det(k,l')\)，\(z=B_D k,z'=B_D l'\)。

取无限整数标记坐标 \(a,b\in\mathbb Z\) 与盒坐标 \(k,l'\)，先考虑矩阵
\[
 Y^{-1}\int_{\mathbb T\setminus\mathfrak M}
       e\big(\omega(\det(k,l')-b+a)\big)\,d\omega .
\]
原块为它的压缩并乘两侧有界因子，包括 \(\xi(a)\)、\(\overline{\xi(b)}\)、好状态检验、\(\sqrt{Y m(a)},\sqrt{Y m(b)}\) 及 \(d_0/D\)。标记乘积由各带素数唯一确定。对标记坐标作整数 Fourier 变换，所列矩阵的范数至多
\[
 \sup_{\omega\notin\mathfrak M}
 \frac1Y\|\big(e(\omega\det(k,l'))\big)_{k,l'\in\mathcal R}\|.
\]
行列式指数矩阵按坐标交换后为 \(V_\omega=(e(\omega xy))_{|x|\le A', |y|\le B'}\) 与其伴随的张量积。用抽屉取既约 \(c'/d\)，\(d\le\lceil Y/L^{A_0}\rceil,\ |\omega-c'/d|\le 1/(d\lceil Y/L^{A_0}\rceil)\)，则 \(d>L^{A_0}\)。对 \(V_\omega V_\omega^*\) 用行和界，
\[
 \|V_\omega\|^2
 \ll\sum_{|h|\le2A'}\min(B',\|h\omega\|^{-1})
 \ll(A'/d+1)(B'+d\log(2d)).
\]
末步将 \(h\) 分段至多 \(\lfloor d/2\rfloor\) 个，段内模一间距 \(\ge 1/(2d)\)。除以 \(Y\) 后得第零项的范数
\[
 \ll_K L^{\theta-A_0}+Y^{-1/5}\log(2Y)+(1+L^{3A_0})/f.               \tag{13}
\]

### 5.3 其余各项

给每个非常数指标 \(p\in E'\) 再加一个直线标签 \(\lambda_p\)。从标签空间的单位向量到非常数空间的映射取 \(Q_p v_{p,\lambda_p}\)，其伴随等距，因为
\(\sum_\lambda Q_p v_{p,\lambda}(Q_p v_{p,\lambda})^*=Q_p\)。
因此可以先在有标签的空间估计下列矩阵，左右再乘范数一的映射。矩阵由 \(t'=(z',G',E',\lambda')\) 到 \(s=(z,G,E,\lambda)\)，要求
\[
 \begin{split}
 & b_i\in E'\ \Longleftrightarrow\ i\in I,\quad
   \lambda'_{b_i}=[z]_{b_i}\ (i\in I),\\
 & E=(E'\setminus\{b_i:i\in I\})\cup\{a_i:i\in S'\},\quad
   \lambda_{a_i}=[z']_{a_i}\ (i\in S'),\qquad
   \lambda=\lambda'\ \text{于 } E\cap E'.
 \end{split}
\]
两端非常数集合大小皆不超过 \(B_0\)。非零项为
\[
 A_g((z,G),(z',G'))\prod_{i\notin I}(b_i+1)^{-1/2}
                     \prod_{i\notin S'}(a_i+1)^{-1/2}.
\]
直接按第 5.1 节取内积、投影的规则检验即可。

使用正权 \(g(s)=\prod_{p\in G\cup E}(p+1)^{-1/2}\)。Schur 不等式把范数平方控制为最大加权列和与最大加权行和的乘积，可由 Cauchy 得到。固定输入 \(t'\)，列和每项乘 \(g(s)/g(t')\) 后，除好状态指示与 \(|\Psi|\) 外的权为
\[
 J_1^{-K} \prod_{i\in I} V_i^{-1}\prod_{i\notin I}\nu_i(b_i).
\]
即对旧列表中删去的 \(a_i\) 平均，对 \(i\notin I\) 的 \(b_i\) 按 \(\nu_i\) 求和，对 \(i\in I\) 的 \(b_i\) 从 \(E'\) 内取。反向交换 \(I,S'\)，取相应共轭。固定遗漏和 \(b_i\) 后，剩余标签唯一。

对原核，若 \(I=\varnothing\)，由 (8) 该列和 \(O_K(1)\)。若 \(I\ne\varnothing\)，先固定 \(i\notin I\) 的 \(b_i\)，积记 \(T\)。令 \(i_*=\max I,\ p_*=b_{i_*}\in E'\)，积 \(B=\prod_{i\in I\setminus\{i_*\}}b_i\)，并令 \(P'=\prod G'=Da\)。原核要求
\[
 j'=\det(z',z)=P'-D p_*BT,\qquad j'\equiv P'\not\equiv0\pmod {p_*}.
\]
写 \(z=j'w_{z'}+h z'\)。条件 \([z]_{p_*}=\lambda'_{p_*}\) 要么不可能，要么固定 \(h\equiv h_*\bmod p_*\)，其中 \(h_*\) 仅依赖 \(z',P',p_*,\lambda'_{p_*}\)。由 (8)
\[
 \left\|DBT r_{z'}-\frac{P'\,\tau(w_{z'})/\tau(z')+h_*}{p_*}\right\|
 \le 8/p_*\le 8e^{-w_{i_*}} .
\]
若 \(T\) 不在第二检验的例外中，则 (11) 至多允许一个 \(DB\)。因 \(D\) 的素因子在 \(G'\) 中，\(B\) 的素因子在与之不交的 \(E'\) 中，唯一分解确定 \(D,B\)、删去项和所有其余 \(b_i\)。故由 (8) 列和的这一部分 \(\ll_K B_0 J_1^{-K}\)。例外 \(T\) 的质量至多 \(f^{-1/4}\)，直接计数得 \(\ll_K B_0^K f^{-1/4}\)。

对比较核总可用 \(O_K(B_0^K L^{3A_0})\) 的列和界。若 \(I\ne\varnothing\)，固定所有 \(a_i,b_i\) 后，可在第 5.2 节的格盒论证中取 \(z_*=z'\)。共享积 \(D\) 与 \(p_*\) 互素，故 \([z]_{p_*}=\lambda'_{p_*}\) 对整数盒坐标给出一个非零线性同余。解数
\[
 \ll A'B'/p_*+\max(A',B')\ll Y(f^{-1}+Y^{-1/5}).
\]
乘以比较核的模上界，得改进列和 \(O_K(B_0^K L^{3A_0}(f^{-1}+Y^{-1/5}))\)。

现在 \(I,S'\) 至少一个非空，行和与列和至少一者获改进。原核和比较核分别使用 Schur 不等式，因 \(B_0=KR\) 只有固定对数幂，而 \(f,Y\) 超过一切对数幂，所得压缩范数
\[
 \ll_K (B_0 J_1^{-K})^{1/2}+O_{K,F}(L^{-F-2})
\]
在 \(B_0J_1^{-K}\le1\) 时成立。结合 (13)，先令 \(A_0>F+4\)，再令 \(\kappa K>2F+\theta+2\kappa+6\)。固定的 \(4^K\) 项总和仍小于 \(L^{-F}\)（\(N\) 充分大）。这证明 (12)。

## 6. 从模型返回整数

### 6.1 路径求和

记“原始端点”专指在环境格 \(\mathbb Z^2\) 原始的状态，不限制中间状态的环境格原始性。由 (10) 有
\[
 \begin{split}
 C_*^2\!\sum_{s\ {\rm 原始端点}}
 [(\mathcal K_g\mathcal K_g^*)^R]_{s,s}
 &=\frac{UV}{\zeta_{\rm R}(2)}
 \int_{[1,8]\times[1,2]\times[0,1)}
 C_*^2\sum_G\mathbb E_\ell
       [(A_\ell A_\ell^*)^R]_{(e_1,G),(e_1,G)}\,ds_0\,dt_0\,d\zeta\\
 &\quad+O(UV N^{-c_2})
 \end{split}                                                           \tag{14}
\]
对某绝对常数 \(c_2>0\)。说明误差与离散化细节如下。

以第一个端点为根，每条 \(2R\) 边闭路用相对坐标 \(z_0=e_1,z_1,\ldots,z_{2R}=e_1\) 和列表描述。由 (7) 全部 \(|z_j|\ll H_0\)。若同一带素数在某些列表中出现时，其处的相对位置张成的线彼此不同，路径无贡献。否则每个出现过的素数只规定一条线，所有线条件在 (10) 中的密度乘积正是独立直线模型的期望。\(S\) 为路径中所有出现素数的乘积。路径、列表、\(S\)、绝对权与各种固定常数幂合计均为 \(N^{o(1)}\) 量级，因其对数至多
\[
 O_K\big(R\log(2H_0)+R J_1 L^\theta + RJ_1\log(J_1+1)\big)
 \ll_K L^{2\theta+3\kappa}=o(L).
\]
这也允许对重复素数和所有试验选择逐项计数。路径上的边权除检验和位置指示外只依赖离散参数。

将参数区域分为边长至多 \(N^{-c_1/8}\) 的小立方体，对 (10) 使用至多 \(O(N^{3c_1/8})\) 次。位置边界
\(s_0\tau(z)=1,8\) 与 \(t_0\tau(z)+Nz_2/(s_0 H_0 X)=1,2\)
在有效区域分别对 \(s_0,t_0\) 的偏导有正下界，其他偏导 \(\ll N^{o(1)}\)。因此与边界相交的小立方体总体积 \(\ll N^{-c_1/8+o(1)}\)。好状态只看 \(r_z\)；在相关范围内 \(\tau(w_z)/\tau(z)\) 对 \(\zeta\) 导数为 \(-1/\tau(z)^2\)。可选 \(|w_z|\ll1+|z|\)。检验所有整数乘积的大小、个数及产生的断点数均 \(\le N^{o(1)}\)，包括 (11) 中按 \(T\) 求和后判定例外质量是否超过阈值的断点。于是其边界体积也满足上述界。对边界盒用上下包络计数，对复数权误差取模，得到 (14)，例如可取 \(c_2=c_1/20\)。

同一计算对单边绝对和成立。对至少有一个端点失败的边，先指定失败端点为根，只需在两端都为环境格原始的边上作上界，因此可在另一端允许全部格原始状态。模型中固定根和列表，平均后新增的 \(a_i\) 各带获得因子 \(1/(a_i+1)\)，共享线条件已满足。由 (8) 与列和的直接计算，原核每行的期望绝对和在给定根列表条件下 \(\ll_K1\)，比较核 \(\ll_K L^{3A_0}\)。初始列表总质量 \(\le1\)，根检验失败的 \(\zeta\) 测度 \(\ll_K f^{-1/3}\)。故
\[
 C_*^2\sum_{\substack{s,t'\ {\rm 原始端点}\\
                         s\ {\rm 或}\ t'\ {\rm 失败}}}
 |\mathcal K(s,t')|
 \ll_K UV(L^{3A_0}f^{-1/3}+N^{-c_2}).                                \tag{15}
\]

### 6.2 用直线类限制局部维数

不能在 (14) 中直接取全空间的 \(2R\) 次根，因为 \(N^{1/(2R)}\) 太大。固定含有非零端点的直线类 \(C\)。由 (7)，该类在 \(\mathcal W\) 中至多 \(O(H_0)\) 个位置：\(z_2\) 有 \(O(H_0)\) 种，每个 \(z_2\) 对应 \(O(1)\) 个 \(z_1\)。每个第一坐标至多 \(O(L)\) 个不同素因子，故状态数至多
\[
 D_{\rm loc}=O(H_0)(O(L))^{KJ_1},\qquad
 \log D_{\rm loc}=o(R).
\]
所有边都限制在直线类内。设 \(T_C\) 为本类中环境格原始端点的 \((\mathcal K_g\mathcal K_g^*)^R\) 对角和，\(F_C\) 为端点向量的限制。因 \(F_C\) 支持在这些端点，对正半定矩阵用谱分解和幂平均，得
\[
 |\langle F_C,\mathcal K_g F_C\rangle|
 \le\|F_C\|^2 \left(
 \frac{\langle F_C,(\mathcal K_g\mathcal K_g^*)^R F_C\rangle}
      {\|F_C\|^2}\right)^{1/(2R)}
 \le\|F_C\|^2 T_C^{1/(2R)}.
\]
这里按第 3 节的配对约定可等价替换为共轭向量；端点支持、模长都不变。由 Hölder、(6)、(12)、(14) 得
\[
 \begin{split}
 C_*^2\left|\sum_C\langle F_C,\mathcal K_g F_C\rangle\right|
 &\le\left(C_*^2\sum_C\|F_C\|^2\right)^{1-1/(2R)}
       \left(C_*^2\sum_C T_C\|F_C\|^2\right)^{1/(2R)}\\
 &\ll L^{4C}H_0X D_{\rm loc}^{1/(2R)} L^{-F}.
 \end{split}
\]
因 \(R\log L=o(L)\)，(14) 的误差被主界吸收。用 (15) 去除好状态限制只花任意对数精度。除以 \(d_0\) 后，\(H_0/d_0=Y\)，对 \(d_0\) 段求和并恢复抽样碰撞，得
\[
 Q_Y \ll_{F} XY L^{4C+1-F}.
\]
这里已加入第 2 节比较项及共同素因子误差。Cauchy 后对 \(O_K(L)\) 个 \(Y\) 段求和，选 \(F>2E+4C+10\) 即得 (3)。

## 7. GRH 提供所需的粗糙 Möbius 多项式消去

对于任意 \(M\in[N^{1/6},N]\)，区间 \(\mathcal I\subset[M,2M)\)，
\[
 \alpha_m=\mu(m)1_{m\in\mathcal I}R_Z(m)1_{(m,N)=1}
\]
满足 (2)。下面特别说明非主特征时固定的幂次节省，这使 (3) 中允许任意 \(\xi(a)\)。

把 \(1_{(m,N)=1}\) 并入 \(\chi\)，得到模数至多 \(N^3\) 的诱导特征 \(\chi'\)，非主性保留。若 \(\chi'\) 非主，在 \(\Re s\ge7/8,\ |\Im s|\le N^{12}\) 上有
\[
 \left|\frac1{L(s,\chi')}
 \prod_{p\le Z}(1-\chi'(p)p^{-s})^{-1}\right|\le N^{o(1)}.              \tag{16}
\]
第一轮第 1.1 节给出倒 \(L\) 界。并且由同一节和第 5.1 节，对 \(\Re s\ge 9/16,\ |\Im s|\le 2N^{20}\) 上的非主特征有 \(|L'/L|\ll L\)。因此对 \(2\le y\le N,\ |t|\le N^{12}\)，
\[
 \sum_{p\le y}(\log p)\chi'(p)p^{-it}\ll y^{9/16}L^2 .
\]
具体用 \(-L'/L(w+it,\chi')\) 的半整数 Perron 截断，高度 \(N^{20}\)，移到 \(\Re w=9/16\)，无极点。竖边核积分 \(O(L)\)，截断与水平边误差 \(O(N^{-10})\)。真素数幂之和 \(O(\sqrt y\log^2(2y))\)。对有限欧拉积取对数，高次项绝对有界，一次项中 \(p\le L^5\) 直接得 \(O(L^{5/8})\)，余项按上式分部求和得 \(O(L^2(L^5)^{-5/16})\)，二者均为 \(o(L)\)。这证明 (16)。

(16) 中的函数正是 \(\mu R_Z\chi'\) 的 Dirichlet 级数的延拓。再次用 Perron，在 \(w-it\) 处取该函数，截断高度 \(N^{10}\)，移到 \(\Re w=7/8\)，得区间和 \(\ll M^{7/8}N^{o(1)}\)，故可取 \(\lambda=1/60\)。若 \(\chi'\) 主，改用
\[
 \mu R_Z\chi'=(\mu\chi')*(1_{P^+\le Z}\chi').
\]
令右侧第二个因子变量为 \(l\)。对 \(l\le\sqrt M\)，对 \(\mu\chi'\) 用第一轮第 1.1 节的 Perron 估计（在 \(w-it\) 处移线，允许 \(|t|\le N^3\)），得总和 \(\ll M^{3/4}N^{o(1)}\)。大 \(l\) 部分用
\[
 \sum_{\substack{l>H\\ P^+(l)\le Z}}\frac1l
 \le H^{-1/\log Z}\prod_{p\le Z}(1-p^{-1+1/\log Z})^{-1}
 \ll H^{-1/\log Z} L^{O(1)}.                                           \tag{17}
\]
末步由 \(\sum_{p\le Z}1/p\le\log\log Z+O(1)\) 及 \(p^{1/\log Z}\le e\) 得到。取 \(H=\sqrt M\)，大 \(l\) 部分 \(\ll M L^{O(1)}e^{-L^{1/4}/12}\)。至此 (2) 已核实。

## 8. 有标记项的处理

对任意复数 \(|c_q|\le1\)（允许限制到任意 \(\mathcal D\)）定义
\[
 \mathcal S_{\mathcal M}(F)=
 \sum_{q\in\mathcal D} c_q
 \sum_{\substack{n<N\\q\mid N-n}}
 F(n)\,\mu(N-n)\,1_{\mathcal M((N-n)/q)} .
\]
将证明
\[
 |\mathcal S_{\mathcal M}(\Lambda)|\ll_{\beta,c,A} N L^{-A}.              \tag{18}
\]
\(K\) 依赖所需精度，所有符号可以任意选择。

### 8.1 短除数权

取 \(0<\eta<\min(1/20,(1-\beta)/2)\)。对 \(v\ge1\) 写
\[
 1_{\mathcal M(v)}=\sum_{\rho\mid v} e_\rho,\qquad
 e=\mu*1_{\mathcal M}.
\]
因条件只看所用带内不同素因子，\(e_\rho\) 支持在完全由带素数组成的平方自由数上，\((\rho,N)=1,\ |e_\rho|\le \tau(\rho)\)。若 \(v\) 有大于 \(N^\eta\) 的此类约数，\(k=N-n\) 也有该约数。由 (17) 这种 \(k\) 共有
\(\ll N L^{O(1)} e^{-\eta L^{1/4}}\) 个。故可截到 \(\rho\le N^\eta\)，遇到模数重数及固定阶除数权时，用 Cauchy 与第一轮第 3.1 节的固定阶除数矩仍有任意对数精度。同理，\(R_Z(n)\) 可用仅保留 \(l\le N^\eta\) 的 \(\sum_{l\mid n,\,P^+(l)\le Z}\mu(l)\) 代替。

将 \(\rho\) 与 \(q\) 合并为 \(k'=q\rho\) 后，系数模至多 \(\tau(k')^2=N^{o(1)}\)，\((k',N)=1,\ k'\le N^{\beta+\eta}\)。首轮式 (I) 允许 \(q=1\)，故其推论 (II) 对这里不带 \(\log q\) 的符号和同样适用，只须把 \(\beta\) 换成 \(\beta+\eta<1\)。因而对短除数权 \(F(n)=\sum_{r\mid n,\,r\le N^{2/5}} b_r\)，\(|b_r|\le\tau(r)^{O(1)}L^{O(1)}\)，
\[
 \mathcal S_{\mathcal M}(R_Z F),\qquad
 \mathcal S_{\mathcal M}(R_Z F\log)
 \ll_A NL^{-A}.
\]
这里按最小公倍数收集后支持不超过 \(N^{2/5+\eta}\)，系数仍为固定阶除数权乘固定对数幂。要求 \(K\) 固定且不随 \(N\) 变，误差中的对数幂无须依赖其大小。

### 8.2 仅保留两长因子的项

令 \(U_0=N^{1/5}\)。素数幂中底数不超过 \(Z\) 的总贡献 \(N^{o(1)}\)，所以可把 \(\Lambda\) 乘以 \(R_Z\)。由 \(\mu*1=\boldsymbol\delta_1,\ 1*\Lambda=\log\)，有
\[
 \Lambda=\mu_{\le U_0}*\log+\Lambda_{\le U_0}
 -\mu_{\le U_0}*1*\Lambda_{\le U_0}
 +\mu_{>U_0}*(1*\Lambda_{>U_0}).
\]
下标表示按变量大小截断。前三项乘 \(R_Z\) 后由 8.1 或小支持直接处理，首项用 \(\log(n/d)=\log n-\log d\)。最后一项写为
\[
 \sum_{mn=x}\alpha_m\gamma_n,\quad
 \alpha_m=\mu(m)1_{m>U_0}R_Z(m),\quad
 \gamma_n=R_Z(n)\sum_{l\mid n,\ l>U_0}\Lambda(l).
\]
两侧可同时再加与 \(N\) 互素条件。否则 \(x\) 被 \(N\) 的一个超过 \(Z\) 的素因子整除，至多 \(O(NL/Z)\) 个这样的 \(x\)，依旧用固定阶除数矩即可。两系数绝对值至多 \(L\)，第 7 节已验证 \(\alpha\) 的 (2)。

分为二进矩形 \(m\sim M,n\sim P\)，边界按区间裁切。若 \(MP<NL^{-B}\)，则 \(x<4NL^{-B}\)，用集合大小与固定阶除数矩处理，取 \(B\) 充分大即可达所需精度。因 \(x<N\) 故可限 \(MP<N\)，非空矩形中 \(M,P>N^{1/6}\)。此处各矩形上保留精确正条件 \(N-mn>0\)。

### 8.3 标记的抽取与符号

按 \(v=(N-x)/q\) 的带占用向量划分。向量数至多 \(2^{O(\log L)}=L^{O(1)}\)，其幂指数只由带参数决定。对任一至少有 \(K\) 个非空带的向量，选最先的 \(K\) 个作标记。每带从 \(v\) 的不同素因子中均匀抽取一个，积为 \(a\)。令 \(h=(N-x)/a\)，则 \(q\mid h\)。记 \(\Psi_0\) 为其余未选带的指定占用条件，\(\omega_i\) 计第 \(i\) 带不同素因子的个数。对该模式的权变为式 (3) 中 \(\xi=1\)，
\[
 W(h)=(-1)^K\mu(h)
 \sum_{\substack{q\mid h\\q\in\mathcal D}} c_q\,1_{\Psi_0(h/q)}
               \prod_{i=1}^K(1+\omega_i(h/q))^{-1}.                     \tag{19}
\]
这是由于 \(N-x=ah\)，当 \((a,h)=1\) 时 \(\mu(ah)=(-1)^K\mu(h)\)，且原带素因子数正是 \(1+\omega_i(h/q)\)。删掉互素条件只影响 \(k=N-x\) 有 \(p^2\mid k,\ p\ge f\) 的项，个数 \(O(N/f)\)。所有重数至多固定阶除数权，包括标记积 \(a\mid k\) 的选择，故总误差任意精度。这里 \(|W(h)|\le\tau(h)\)，不要求 \(q\) 与 \(h/q\) 的互素性另行分离。对 \(h\le0\) 定义权为零，故无需移动源截断。

按 (3) 求和，矩形和模式的数量仅花费固定对数幂，先选 \(E\) 再选 \(K\) 即得 (18)。对偶化 \(c_q\) 后，结论中仍是逐模取绝对值。

## 9. 无标记项的上界

若不满足 \(\mathcal M(v)\)，可删去至多 \(K-1\) 个有因子的带，选取其余全部带，其并集记 \(\mathcal U\)，使得 \(v\) 不含 \(\mathcal U\) 中的素因子。这样的 \(\mathcal U\) 只有 \(O_K((1+\log L)^K)\) 种，且各自有倒数质量 \(c_0\log L+O_K(1)\)。对固定 \(q\le N^\beta,\ (q,N)=1\)，令 \(Y_0=N/q,\ z_0=Y_0^{1/64}\)，充分大时全部标记素数小于 \(z_0\)。对 \(n=N-qv\) 是超过 \(z_0\) 的素数且 \(v\) 满足上述回避条件的计数，可按下述规则筛 \(1\le v<Y_0\)：
- 每个 \(p\le z_0,\ p\nmid q\)，排除 \(v\equiv N/q\bmod p\)。
- 每个 \(p\in\mathcal U\)，再排除 \(v\equiv0\bmod p\)，即使 \(p\mid q\) 也如此。

因 \(p\in\mathcal U\Rightarrow p\nmid N\)，两个禁类出现时不重合。令 \(\nu(p)\) 为禁类数，\(0\le\nu(p)\le2,\ \nu(p)<p\)。

这里给出上界筛的细节。只看 \(\nu(p)>0\) 的素数，设 \(g(p)=\nu(p)/p,\ h(p)=g(p)/(1-g(p))\)，在平方自由积上乘性延拓。令 \(D_0=Y_0^{1/4},\ G=\sum_{d\le D_0} h(d)\)，和中只取这些平方自由积。用平方权 \((\sum_{d\le D_0}\lambda_d 1_{\{v\text{ 在 }d\text{ 所有素因子处皆落在禁类}\}})^2\)，其中 \(\lambda_1=1\)。主二次型为
\[
 \sum_{d,e}\lambda_d\lambda_e g([d,e])
 =\sum_l h(l)^{-1}\left(\sum_{l\mid d}\lambda_d g(d)\right)^2 .
\]
取括号为 \(\mu(l)h(l)/G\)，则主二次型为 \(1/G\)，反演得
\[
 \lambda_d=\frac{\mu(d)}{G}\prod_{p\mid d}(1-g(p))^{-1}
     \sum_{\substack{t\le D_0/d\\(t,d)=1}}h(t),\qquad |\lambda_d|\le1,
\]
末步在 \(G\) 中计入 \(t\) 乘 \(d\) 的全部约数即可。CRT 计数余项 \(\ll D_0^2(1+\log D_0)^2\)，因每对至多 \(2^{\omega(d)}2^{\omega(e)}\) 个禁类组合。将 \(h(d)\) 除以完整积 \(G_\infty=\prod_{p}(1+h(p))\) 得独立取素数的概率模型，\(\mathbb E\log d\le2\sum_{p\le z_0}(\log p)/p\le 2\log z_0+O(1)\)。由 Markov，\(G\gg G_\infty\)。于是筛余数
\[
 \ll Y_0\prod_{p\le z_0}(1-\nu(p)/p)+Y_0^{1/2}(1+\log Y_0)^2.
\]
由两条禁类规则，乘积至多
\[
 \prod_{\substack{p\le z_0\\p\nmid q}}(1-1/p)
 \prod_{p\in\mathcal U}(1-1/p)
 \ll_{\beta,K}\frac q{\varphi(q)L}\,L^{-c_0}.
\]
因此加入 \(\log n\le L\)，补 \(n\le z_0\)，并对所有 \(\mathcal U\) 求和后，此 \(q\) 的无标记素数部分 \(\ll_{\beta,c,K}N L^{-c}/\varphi(q)\)。这里使用 \(Y_0\ge N^{1-\beta}\) 及 \(c_0>c\)。真素数幂在全部 \(q\) 上的贡献 \(\ll N^{1/2+o(1)}\)，因每个 \(N-n\) 至多 \(\tau(N-n)\) 个约数。与 (18) 合并即得 (1)。

## 10. 回到第一轮的断点 (B)

令 \(F_B(n)=1_{\mathcal C}(n)H_D(n)\log n\)，其中 \(D,z,\mathcal C\) 取第一轮第 3 节的参数。对任意 \(q\) 的任意对偶符号，首轮第 3.2 节在取绝对值前的恒等式给出
\[
 \mathcal S_{\mathcal M}(\Lambda)+\mathcal S_{\mathcal M}(F_B)
 =\mathcal S_{\mathcal M}(R_z H_D\log)+O(NL^{-12}).
\]
因为该节删去各类例外时用的是逐项绝对值上界，额外的 \(0,1\) 条件不增加误差。具体地，首轮第 3.1 节给出的 \(L^{70}\sqrt{N|E|}\) 对 \(|E|\le N/L^{400}\) 只有 \(NL^{-130}\)，其余集合与筛截错项也均为 \(O(NL^{-12})\)。先按首轮第 3.1 节截 \(R_z\)，仍保留 \(\mathcal M\) 的指示，截错集合的上界不变。所得除数权支持至 \(N^{1/2-\delta/2}\)，由第 8.1 节仅对 \(\mathcal M\) 展开，将其除数并入 \(q\)，用首轮式 (I) 得
\[
 \sum_{q\in\mathcal D}\left|\sum_{\substack{n<N,\ q\mid N-n\\\mathcal M(v)}}
   F_B(n)\mu(N-n)\right|\ll NL^{-12}                                   \tag{20}
\]
（为此在各步预取 \(A\ge 12\)）。无标记约束也可用 \(1-1_{\mathcal M}\) 作同样处理，故第 9 节的素数上界同样转移给 \(F_B\) 的无标记相关和。没有对 \(F_B\) 本身先逐项取绝对值。

取任意模数子集、加入 \(\log q\) 后，(20) 为 \(O(NL^{-11})\)，特别为 \(O(NL^{-10})\)。余项逐模取绝对值后，总和上界是
\[
 O_{\beta,c}\left(NL^{1-c}\sum_{q\le N^\beta}1/\varphi(q)\right)
 =O_{\beta,c}(NL^{2-c}).
\]
所以对任意固定 \(\varepsilon>0\)，原量及第一轮 (B) 的左侧均为
\(O_{\beta,\varepsilon}(NL^{3/2+\varepsilon})\)。这里绝对值下的消去已经把有标记项完全移除，未标记项仍缺少充分消去。**新的断点**可以精确写为第一轮 (B) 内和额外加入
\[
 \#\{i:\exists p\in\mathcal P_i,\ p\mid (N-p_{\min}ab)/q\}<K ,
\]
其中 \(p_{\min}=P^-(p_{\min}ab)\) 表示第一轮 (B) 所用的最小素因子。这个新断点与原 (B) 等价，尚未证明它的左侧为 \(o(N)\)。

## 11. 未标记部分的正负质量（独立检验）

以下仍固定每个偶数 \(N\)。取任意固定 \(1/2<\alpha<\beta<1\)，令 \(\mathcal Q_+=\mathcal Q\cap(N^\alpha,N^\beta]\)，带数 \(m_0\)，全部所用带的并集 \(\mathcal U_0\)。定义
\[
 P_q^\pm=\sum_{\substack{1\le v<N/q,\ \neg\mathcal M(v)\\\mu(v)=\pm1}}
       \mu^2(qv)\Lambda(N-qv).
\]
\(P_q^\pm\ge0\)，且原素数侧未标记内和为 \(\mu(q)(P_q^+-P_q^-)\)。以下证明
\[
 \sum_{q\in\mathcal Q_+}\!\log q\,(P_q^+-P_q^-)
     \ll_A NL^{-A}\quad(A>0),                                            \tag{21}
\]
\[
 \sum_{q\in\mathcal Q_+}\!\log q\,(P_q^++P_q^-)
   \sim \frac{\beta^2-\alpha^2}{2} NL^2\,
   \frac{\varphi(N)}N\prod_{p\nmid N}(1-2/p^2)
   \prod_{p\in\mathcal U_0}\big(1+1/(p c_p)\big)^{-1}
   \frac{((b-1)m_0)^{K-1}}{(K-1)!},\qquad
 c_p=1-\frac1{p(p-1)} .                                                   \tag{22}
\]
其中 \(b\) 为第 1 节的带宽常数。中间乘积 \(\prod_{p\in\mathcal U_0}\) 的量级为 \(L^{-c_0}\)。所以未标记部分即使限定在这个大模数范围，其逐项绝对质量也不能直接丢掉。在这个范围内两种符号的总质量各渐近占一半。

**证明。** 若 \((qv,N)>1\) 且 \(\Lambda(N-qv)>0\)，则 \(N-qv\) 只能是 \(N\) 的某个素因子幂，全部此类项合计 \(N^{o(1)}\)。可加上 \((v,N)=1\) 并在配有 \(\mu^2(qv)\) 时撤去 \(q\) 的附加条件。固定平方自由 \(v\le D_1=N^{1-\alpha}\)、\((v,N)=1\)，先求 \(q\) 和。令 \(C_N=\prod_{p\nmid N}c_p\)。有
\[
 \sum_{\substack{N^\alpha<q\le N^\beta\\qv<N}}
       \log q\,\mu^2(qv)\Lambda(N-qv)
 = C_N\prod_{p\mid v}c_p^{-1}
   \int_{N^\alpha}^{N^\beta}1_{t v<N}\log t\,dt+\mathcal E_v,\qquad
 \sum_v|\mathcal E_v|\ll N^{1-\rho}                                     \tag{23}
\]
对某 \(\rho>0\) 成立。事实上，展开 \(\mu^2(qv)\) 截到 \(d\le A_1=N^{(\alpha-1/2)/2}\)，平方因子尾在全部 \(v\) 上用每个 \(qv\) 至多 \(\tau(qv)\) 种表示得 \(O(N^{1+o(1)}/A_1)\)。按模 \([d^2,v]\le\sqrt N\) 用首轮 5.1 与分部求和，误差 \(\ll D_1 A_1 N^{1/2+o(1)}\)。非互素项同上。主项的平方因子延拓误差由首轮 5.3 的 \([d^2,v]\) 估计得 \(O(N^{1+o(1)}/A_1)\)，局部因子为 \(c_p\)（\(p\nmid vN\)）或 \(1/p\)（\(p\mid v\)）。换元 \(n=N-vt\) 带来 \(v\)，得到 (23)。

要处理 (23) 的 \(v\) 和，先令 \(\mathcal U\) 为任意带的并集，\(g_\pm(v)=1_{(v,N)=1}1_{\forall p\in\mathcal U,\ p\nmid v}\mu^2(v)(\pm1)^{\omega(v)}\prod_{p\mid v}c_p^{-1}\)。分别有
\[
 g_+=1*h_+,\qquad g_-=\mu*h_-,
 \quad\sum_{l=1}^\infty\frac{|h_\pm(l)|}{l^{1-\delta_1}}\ll L^{O(1)},
 \quad\delta_1=L^{-\theta}.
\]
这是逐素数形式幂级数乘法。被排除的素数 \(p\mid N\) 或 \(p\in\mathcal U\) 在 \(h_+\) 处局部因子是 \(1-x\)，在 \(h_-\) 处是 \((1-x)^{-1}\)，其中 \(x=p^{-s}\)。其余局部因子为 \((1+c_p^{-1}x)(1-x)\) 或 \((1-c_p^{-1}x)/(1-x)\)，因 \(c_p^{-1}=1+O(p^{-2})\)，绝对系数和的积一致有界。被排除素数至 \(e^{L^\theta}\) 时 \(p^{\delta_1}\le e\)，使用素数调和和即可，超过该界时只能是 \(p\mid N\)，共 \(O(L)\) 个且尾可略。

对 \(N^{1-\beta}\le V\le N^{1-\alpha}\)，上式卷积拆在 \(l=\sqrt V\)，较大 \(l\) 部分贡献 \(\ll V L^{O(1)}V^{-\delta_1/2}\)，较小部分对 \(g_+\) 用取整、对 \(g_-\) 用 RH 下 \(\sum_{d\le t}\mu(d)\ll t^{3/4}\)。得到
\[
 \sum_{v<V}g_-(v)\ll_A V L^{-A},
 \qquad
 C_N\sum_{v<V}g_+(v)
 = V\frac{\varphi(N)}N \prod_{p\nmid N}(1-2/p^2)
   \prod_{p\in\mathcal U}(1+1/(p c_p))^{-1}
    +O_A(V L^{-A}).
\]
局部主项用 \(c_p(1-1/p)(1+1/(pc_p))=1-2/p^2\)。

未标记条件可分成恰好 \(j\le K-1\) 个指定带被占用、其余空缺。再容斥这 \(j\) 个带，共 \(O_K((1+\log L)^K)\) 项。故带符号和仍有任意对数精度。正质量的主项为完全回避 \(\mathcal U_0\) 的主项乘以
\[
 \sum_{0\le j<K}\ \sum_{\substack{I\subseteq[1,m_0]\\ |I|=j}}
 \prod_{i\in I}\left(\prod_{p\in\mathcal P_i}(1+1/(pc_p))-1\right)
 \sim\frac{((b-1)m_0)^{K-1}}{(K-1)!}.
\]
由 \(V_i=\log b+o(1)\) 一致成立可知每个括号为 \(b-1+o(1)\)。代 \(V=N/t\) 积分，\(\int_{N^\alpha}^{N^\beta}(N/t)\log t\,dt=(\beta^2-\alpha^2) NL^2/2\)，得到 (21)、(22)。因为 \(\varphi(N)/N\gg1/L\)，任意对数精度误差可吸收。

式 (21) 在 \(q\) 之间保留了符号，不能改写成 \(\sum_q\log q\,|P_q^+-P_q^-|\) 的消去。式 (22) 对未标记余项给出的是逐项绝对质量，也不蕴含 \(T\) 的对应下界。
