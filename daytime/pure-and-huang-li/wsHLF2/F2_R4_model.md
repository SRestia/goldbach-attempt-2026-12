# F2 新一轮补证　平衡区内固定反射余因子的素因子数

以下只使用题给 Dirichlet GRH 与本路前轮各稿已推导的引理。参数按任务方指定的 HLD_r3.md 第 1、16–20 节，未读其工作目录中的其他文件。此处单独研究原始算术式。没有把 HLD (125)、(141) 或任何新预印本的断言当成黑箱。本文的关键输入是 [F2_balance.md](F2_balance.md) 第 2 节及 [F2_R2.md](F2_R2.md) 第 3–7 节的差核估计、[F2_same.md](F2_same.md) 的 (D1)。沿用前稿的证明状态，尚待独立复核。

## 1　量词和结果

取 $M=\sqrt N,\ L=\log N,\ I=[.75M,.80M]$，$N$ 为任意充分大偶数，
\[
 \mathcal Q=\{q\in I:\ \mu^2(q)=1,\ (q,N)=1\}.
\]
下文求和底集 $\mathcal E_q$ 恒为
\[
 d,\ell\in I,\quad d\ell+qk=N,\quad
 (d\ell,N)=1,\quad (k,qN)=1,\quad d,\ell,k\ge1 .
\]
于是 $.45M\le k\le (7/12)M$。记 $P^-(1)=\infty$，$\Omega$ 计重数。采用主稿 (R1) 的标记。给定 $0<\kappa<\theta<1/2,\ 2\theta+3\kappa<1$ 和固定 $C\ge2$，取 $w_1=L^\kappa,\ w_{i+1}=8C w_i$。用 $\nu(d)$ 记满足 $Cw_i\le L^\theta$ 且 $(e^{w_i},e^{Cw_i}]$ 内至少有一个不整除 $N$ 的素数整除 $d$ 的区间数。设
\[
 Z=\exp(L^{1-\kappa}),\qquad
 s(k)=\prod_{p\le Z}p^{v_p(k)},\qquad b(k)=k/s(k),\qquad
 \gamma=(\theta-\kappa)\log C/\log(8C).
\]

**命中部分的有符号估计。** 对任意 $A>0$，存在固定整数 $K$，使
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\ \sum_{s\ge1}\ \sum_{j\ge0}
 \max_{0\le z<N}\left|
 \sum_{\substack{\mathcal E_q,\ d\ell\le z,\ \nu(d)\ge K\\
     s(k)=s,\ \Omega(b(k))=j}}
 \mu(d)\Lambda(\ell)\mu(k)\right|
 \ll_A NL^{-A}.}
 \tag{P1}
\]
不但可单独处理 $k$ 是素数或两个不同素数之积，也可按 $s$ 和 $j$ 同时取模。$K$ 可依赖 $A,\kappa,\theta,C$，不依赖 $N$。原来的 $\mu(q)$ 对绝对值没有影响。原 (C2) 的证明直接使用了 $k$ 侧粗糙 Möbius 和的主特征消去，拆开素因子数时这个消去会丢失。本稿保留由缺少这一消去所引起的主项并另估。

**固定少量素因子时的整个块。** 对任意固定 $h\ge1$，
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\max_{z<N}\left|
 \sum_{\substack{\mathcal E_q,\ d\ell\le z\\ \Omega(k)=h}}
 \mu(d)\Lambda(\ell)\mu(k)\right|
 \ll_{h,\epsilon} NL^{-3/2+\epsilon}.}
 \tag{P2}
\]
若再单独限制 $\Omega(d)=h'$，$h'$ 亦固定，直接计数给上界 $NL^{-2+o(1)}$。在 $h'=1$、$h=1$ 或 $2$ 时，后一个指数在无穷多个 $N$ 上已达绝对计数尺度。第 7 节提供下界。该下界没有否定 (P2) 在保留全部 $d$ 时可能达到任意对数幂。

## 2　参数准备和变量分组

固定 $\lambda=10^{-10}$。舍去 $s>N^\lambda$ 的项，先按 $m=qk$ 计数。由 [F2_R2.md 第 2.2 节](F2_R2.md) 同样的 Rankin 界，
\[
 \#\{m\le N: \exists s\mid m,\ s>N^\lambda,\ P^+(s)\le Z\}
 \ll N L^{O(1)} e^{-\lambda L^\kappa}.
\]
即使乘以 $L$ 和 $\tau(m),\tau(N-m)$ 的固定次幂，仍有任意对数节省。对真素数幂 $\ell$（指数 $\ge2$），至多 $O(M^{1/2}\log M)$ 个候选，每个配 $O(M)$ 个 $d$ 后 $(q,k)$ 的选择只有 $N^{o(1)}$，故可只取 $\ell$ 素数。以下原始等式上 $\sum_{\ell\mid N-qk}\Lambda(\ell)\le L$，这也控制固定 $q,k$ 的全部 $d,\ell$ 权。

只保留 $s$ 平方自由且 $(s,N)=1$。写 $k=s y$，$P^-(y)>Z$，$\mu(k)=\mu(s)(-1)^j\mu^2(y)$。用任意对偶相位和独立截点 $z_{q,s,j}$ 表示 (P1)。其中 $\mu(s)(-1)^j$ 可纳入相位，$(q,s)=1$ 由相位的支撑实施。若 $(y,q)>1$，则 $m=qk$ 含有 $p^2$，$p>Z$。补入这些项的代价在全部对偶和上至多 $O_*(N)$，因为这样的 $m$ 至多 $O(N/Z)$ 个，且重数同上。这里 $O_*(N)$ 表示可取任意固定对数负幂。

令 $B_0>A+30$，$\Delta=L^{-B_0}$。先在 $[.44M,.59M]$ 按长至多 $\Delta M$ 分 $O(\Delta^{-1})$ 个 $k$ 区间。将每个 $(N-z_{q,s,j})/q$ 截点舍入到相邻边界。再在 $[1,N^\lambda]$ 把 $s$ 分成 $O(L/\Delta)$ 个相邻端点比至多 $1+\Delta$ 的组。固定一组 $s\in[S,(1+\Delta)S]$，同一 $k$ 格 $J_k$ 将 $sy\in J_k$ 换成 $y\in J_k/S$。对每个 $q,s,j$，舍入截点后的 $k$ 区间是相邻格的并，整体替换相当于按比例 $s/S$ 缩放这一区间，只有两端 $O(\Delta M)$ 范围可能改变。即使逐一数 $y$，代价也至多
\[
 \ll L M \sum_{j\ll L}\sum_{s\le N^\lambda}
          (1+\Delta M/s)
 \ll L^2 M N^\lambda + NL^3\Delta .
\]
这里采用不交的半开区间，故不会在公共边界处重复计数。区间约束及各对偶相位均可在粗格上按 $q,s,j$ 保留。

只须对每个固定的 $j$、$s$ 组及 $k$ 格证明任意预定对数节省，再按粗格数相加。记 $J_y=J_k/S$，置
\[
 \alpha(x)=\sum_{qs=x,\ s\ {\rm 在该组}}\alpha_s(q),\qquad
 \beta(y)=1_{y\in J_y}1_{(y,N)=1,\ P^-(y)>Z}\mu^2(y)1_{\Omega(y)=j}.
\]
这里 $\alpha_s$ 满足 $|\alpha_s|\le1$，支撑在 $\mathcal Q$，已包括全部上述限制，$s$ 始终只取本节的平方自由且与 $N$ 互素者。于是要估计
\[
 \sum_{\substack{d,\ell\in I,\ \ell\ {\rm 素}\\
    (d\ell,N)=1,\ d\ell+xy=N,\ \nu(d)\ge K}}
 \mu(d)\log\ell\,\alpha(x)\beta(y).
 \tag{P3}
\]
$x,y$ 分别在 $(X_1,2X_1],(X_2,2X_2]$ 内，$X_1=.6MS,\ X_2=.35M/S$。因而 $X_1X_2=.21N$ 且二者均 $\gg N^{.499}$。这个统一分组包括 $k$ 是二素数且一个因子很小时的情形。若 $k$ 为素数则 $s=1,j=1$，若 $k$ 为两不同素数之积则为 $s=1,j=2$ 或 $s$ 为素数、$j=1$，其余极小光滑尾已经舍去。

## 3　用短除数构造模型

以下用两条模型 $\alpha_0,\beta_0$ 与原来的 $\alpha,\beta$ **成对比较**。为每个粗格选定要求的最终节省 $L^{-A_0}$。在主稿第 3–7 节的记号中，先选择足够大的 $E$，再选 $B_1>E+10$、$K>(2E+3)/\kappa$，需要时可增大。取
\[
 R=L^{B_1},\qquad T=L^{2B_1+10},\qquad D=1000(E+B_1+100).
\]
$D$ 可在最后增大。本节的细格数依赖 $D$，在差核估计中不会乘上细格数。

### 3.1　$x$ 侧的主特征矩

将 $I$ 分成长度 $\asymp ML^{-D}$ 的细格 $J$，在每格上置
\[
 c_a(n)=\sum_{v\mid (a,n)}v\mu(a/v),\qquad
 \pi_N=\varphi(N)/N,
\]
\[
 b_{a,s,J}=
 \frac{\sum_{q\in J}\alpha_s(q)c_a(q)}
 {|J|\pi_N\varphi(a)},\qquad
 \alpha_{0,s}(q)=
 1_{(q,N)=1}\sum_{\substack{a\le R\\(a,N)=1}}b_{a,s,J}c_a(q)
 \quad(q\in J).
\]
在 $I$ 外取零，定义
$\alpha_0(x)=\sum_{qs=x}\alpha_{0,s}(q)$，保留原 $s$ 组。此处 $|J|$ 是实长度，取整误差含在以下计数中。

当 $(ab,N)=1$ 时
\[
 \sum_{\substack{q\in J\\(q,N)=1}}c_a(q)c_b(q)
 =|J|\pi_N\,1_{a=b}\varphi(a)+O(\tau(N)R^4),\qquad a,b\le R .
\]
由除数展开，两个除数 $v,w$ 的计数为 $|J|\pi_N/[v,w]+O(\tau(N))$，主常数由 $\sum_{v\mid a,w\mid b}\mu(a/v)\mu(b/w)(v,w)$ 给出。将 $(v,w)$ 展开为 $\sum_{e\mid v,w}\varphi(e)$ 就得正交。这一步使用实际无权 CRT 计数。

有 $\sum_{q\in J}|c_a(q)|\ll |J|\tau(a)$，故
\[
 |b_{a,s,J}|\ll \frac{\tau(a)}{\pi_N\varphi(a)},\qquad
 \sum_{q\in J}(\alpha_s(q)-\alpha_{0,s}(q))1_{u\mid q}=O(N^{o(1)})
 \quad(u\le R).
\]
第二式在 $(u,N)>1$ 时两边向量同为零，否则由 $1_{u\mid q}=u^{-1}\sum_{a\mid u}c_a(q)$ 及正交得到。由 $|c_a(q)|\le(a,q)$（按素数幂直接计算）、
$\pi_N^{-1}\ll\log L$ 及
\[
 \sum_{a\le R}\frac{\tau(a)(a,q)}{\varphi(a)}
 \ll\sum_{\substack{h\mid q\\h\le R}}
 \frac{h\tau(h)}{\varphi(h)}
 \sum_{u\le R/h}\frac{\tau(u)}{\varphi(u)}
 \ll L^{o(1)}\tau(q)^2 ,
\]
得 $|\alpha_{0,s}(q)|\ll L^{o(1)}\tau(q)^2$。因此 $|\alpha_0(x)|+|\alpha(x)|\ll L\tau(x)^3$，取固定指数，与 $D,B_1$ 的大小无关。

若 $m\mid r,\ r\le R$，$1_{(qs,r)=m}$ 是 $1_{u\mid q}$ 的线性组合，确实
\[
 1_{(qs,r)=m}=\sum_{b\mid r/m}\mu(b)1_{mb/(mb,s)\mid q}.
\]
在每个细格内冻结复幂，再用以上矩估计，得对所有 $|t|\le T$
\[
 \left|\sum_{(x,r)=m}(\alpha(x)-\alpha_0(x))(x/m)^{it}\right|
 \ll X_1 L^{-D+2B_1+40}.
 \tag{P4}
\]
每个 $s$ 的纯计数误差至多 $N^{o(1)}$，合计 $S N^{o(1)}$。冻结的误差按 $T L^{-D}$ 乘总一范数估计，使用 $\sum_{q\asymp M}\tau(q)^2\ll ML^3$。这样即使 $s$ 有小的固定幂次长度，也无需在差核引理中逐个固定 $s$。

### 3.2　$y$ 侧的主特征矩与非主特征和

令 $R_Z(y)=1_{(y,N)=1,\ P^-(y)>Z}$。将 $J_y$ 划为长度至多 $X_2 L^{-D}$ 的 $O(L^D)$ 个细格 $V$。置
\[
 \beta_0(y)=\rho_V R_Z(y)\quad(y\in V),\qquad
 \rho_V=\frac{\sum_{y\in V}\beta(y)}{\sum_{y\in V}R_Z(y)}.
\]
空格取 $\rho_V=0$，格外取零。这里 $0\le\rho_V\le1$。不需要预先证明粗糙数在细格中的渐近式。主特征上由匹配及冻结复幂，有
\[
 \left|\sum_y(\beta(y)-\beta_0(y)) y^{it}\right|
 \ll X_2 L^{-D+2B_1+10},\qquad |t|\le T .
 \tag{P5}
\]
$y$ 与 $Nr$ 互素，故 (P5) 自动适用于任意 $Nr/m$ 上的主特征。

当 $\chi\bmod Nr/m$ 非主时，对 $b=\beta,\beta_0$ 均有
\[
 \left|\sum_y b(y)\chi(y)y^{it}\right|
 \ll X_2 L^{D+5}/\sqrt Z,\qquad |t|\le T .
 \tag{P6}
\]
证明为对每个 $y$ 唯一写成 $y=wp$，$p=P^+(y)>Z$，$w\le 2X_2/Z$。固定 $w$，$p\ge P^+(w)$，对 $\beta$ 还须严格大于，并要求 $w$ 平方自由、$\Omega(w)=j-1$。$y$ 的细格给 $p$ 一个子区间。$N\mid Nr/m$，所以 $(p,N)=1$ 由特征自动实施。用 [F2_R2.md (R3)](F2_R2.md) 的素数特征和估计，每个 $w$ 和每格的费用至多 $O((X_2/w)^{1/2}L^4)$，对 $w$ 与格求和即得。对 $\beta_0$ 允许 $p=P^+(w)$，仍只算一次。

## 4　先配对，再在标记余变量上作 Cauchy

记 $\mathscr B(F,G)$ 为 (P3) 中把 $\alpha,\beta$ 换成 $F,G$ 的值。下证
\[
 \mathscr B(\alpha,\beta)-\mathscr B(\alpha_0,\beta_0)
       \ll_{A_0} N L^{-A_0}. \tag{P7}
\]
两乘积单独在主特征上没有所需节省，故在下述比较核中必须保留差。

照 [F2_R2.md 第 3 节](F2_R2.md) 取 $d$ 命中的前 $K$ 个素数区间，每区间抽一个素数，积为 $a$，写 $d=a b$，$H=b\ell$。用该节 $\rho_T(b)$ 校正选择次数后，$\mu(d)$ 给 $(-1)^K\mu(b)$。补入 $(a,b)>1$ 的项只增 $p^2\mid d\ell,\ p>\exp(L^\kappa)$ 的尾，按真等式与固定除数矩估为 $O_*(N)$。$d\in I$ 可按半整数端点 Perron 分离，取高度 $N^{12}$，实部 $1/L$，绝对积分损失 $O(L)$。这只使 $a,b$ 带复幂，不使 $x,y$ 带高频。$H$ 限在 $1\le H\le N$，原和中自动如此。分 $a\sim Y$ 后，须估
\[
 \sum_H c_H\sum_{a\sim Y,\ a\in\mathcal A}\xi(a)
 \sum_{xy+aH=N} \big[\alpha(x)\beta(y)-\alpha_0(x)\beta_0(y)\big],
 \qquad |c_H|\ll L\tau(H).
\]
这里 $\mathcal A$ 是各指定区间各取一个素数的乘积集。$a$ 权是复幂，虚部至多 $N^{12}$，实部绝对值至多 $1/L$。$\exp(L^\kappa)/2\le Y\le\exp(KL^\theta)$。按 $H$ 作 Cauchy，首因子平方 $\ll (N/Y)L^5$。平方和中的两份标记记作 $a,a'$。按前稿处理两者不互素部分，互素时得到
\[
 a'xy-a x'y'=N(a'-a).
\]
在 $l=(a'xy-a x'y')/N$ 为整数时，用 [F2_R2.md (R6) 后](F2_R2.md) 的比较核和差核。这里取 $B_1=E+12$。

**差核。** 展开两个方括号，四个配对均可直接用 [F2_balance.md 第 2 节](F2_balance.md) 对 (R13) 的扩展。为明确混合配对，若两边为 $(F_1,G_1),(F_2,G_2)$，则格上左端向量含 $F_1(x)\overline{G_2(y')}$，右端向量含 $F_2(x')\overline{G_1(y)}$，共有标记相位照旧。两向量可不同，(R13) 在取矩前用左右二范数之积，或对该复二次型用极化恒等式即可。核、标记相位、本原条件均与端点标签无关。此处逐一核实扩展条件：

* 两个 $x$ 权均 $\ll L\tau(x)^3$，两个 $y$ 权至多为 1，$y$ 均 $Z$-粗糙；$(xy,N)=1$ 始终成立。两长度都 $\gg N^{.499}$，$X=X_1X_2\asymp N$。
* 取格上端点乘积截断 $L^{E/3}$，超出部分按 [F2_balance.md 第 2.2 节](F2_balance.md) 用额外十六次矩，费用 $\ll NY L^{C_3+3B_1-16E/3}$，$C_3$ 只依赖固定除数次数。差核迹矩的 $E$ 可先取得足够大，$B_1=E+12$ 仍保留任意所需负指数。没有把细格数放在外面。
* 因 $x$ 可以比 $y$ 长，采用同文第 2.3 节的倒置计数。$l=0$ 的比较核及标记积有共同因子时的处理照同文第 2.2 节，均有任意对数节省。

故差核合计可达 $NY$ 乘所需任意负对数幂。

**比较核。** 以下详列和前稿不同的部分。固定弧中心 $c/r$、$r\le R$，写 $\omega=c/r+\lambda_1/Y$，$|\lambda_1|\le 2R$。弧总宽 $O(R^3/Y)$。对实变光滑因子照 [F2_R2.md 第 4 节](F2_R2.md) 作二元 Mellin 反演，两端模 $Nr$ 的离散核每行每列绝对和至多 $r$。其一端的向量按 $m=(x,r)$ 分组，$m\mid r$，$m$ 与 $N$ 互素，除去 $m$ 后在模 $Nr/m$ 的单位群取乘法 Fourier 变换。该向量的二次范数平方为
\[
 \frac{1}{\varphi(Nr/m)}\sum_{\chi\bmod Nr/m}
 |B_\chi|^2\,|A_\chi C_\chi-A^0_\chi C^0_\chi|^2.
 \tag{P8}
\]
$B_\chi$ 是前稿的标记积特征和，包含 $e(-ca'/r-\lambda_1 a'/Y)$、标记权及 Mellin 复幂。$A_\chi,C_\chi$ 是 $\alpha(x)1_{(x,r)=m}$、$\beta(y)$ 乘相应的 $(x/m)^{it}\chi(x/m)$、$y^{it}\chi(y)$ 的和。上标 0 表示模型。无关的单位常数已略去。

对每一对原或模型序列，乘法正交给
\[
 \varphi(Nr/m)^{-1}\sum_\chi |A_\chi C_\chi|^2\ll X L^{C_4},
\]
其中 $C_4$ 固定。因为每个 $(x/m)y\le4X/m$ 在相应模类内至多有有界个乘积值，且一个乘积的权以固定除数矩控制。配上 $|B_\chi|\ll Y$，这先给 (P8) 一个 $O(XY^2 L^{C_4})$ 界，**对任意频率成立**。Mellin 变换两对数坐标各求导 $J$ 次的代价 $O_J((1+R)^{2J})$，可对单坐标大频率单独用 $J$ 次，另一坐标只需两次。因此落在任一 $|t|>T$ 的积分质量 $\ll_J R^{J+2}T^{-J+1}$，取 $J$ 充分大后可略去。

在 $|t|\le T$ 内，如果 $\chi$ 不是由模 $r/m$ 的特征提升，则对标记积用主稿 (R3)。具体地，标记积与 $r$ 互素，故可在模 $r$ 单位群展开 $e(-ca'/r)$，系数绝对和至多 $r$。将 $\chi$ 提升到模 $Nr$，乘任何模 $r$ 的角色仍非主，因为若相乘为主，则 $\chi$ 的导子整除 $r$ 和 $Nr/m$，由 $(m,N)=1$ 知二者的最大公因子为 $r/m$。固定标记中其余 $K-1$ 个素数，最后一个素数大于 $\exp(L^\kappa)$，(R3) 给出
\[
 |B_\chi|\ll Y L^{O(B_1+1)}e^{-L^\kappa/2}.
\]
连续相位用分部求和只费 $O(1+R)$，复幂保留在 (R3) 内。上述均方于是足够。

剩余角色至多 $R$ 个。非主者用 (P6)，主者用 (P4)、(P5)，得到
\[
 |A_\chi C_\chi-A^0_\chi C^0_\chi|
 \ll X\left(L^{-D+2B_1+60}+L^{D+20}/\sqrt Z\right).
\]
由于 $\varphi(Nr/m)\gg N/(\log L)$，这些项给 (P8) 的贡献 $\ll XY^2 L^{-D}$。对 $m\mid r$ 合并，配上另一向量、核算子范数、总弧宽与 Mellin 变换的一范数 $O(R^4)$，比较核总计 $\ll XY L^{-D+12B_1}$。所以在全部 $a$ 倍区间、素数区间选择及 Perron 积分之后，仍可由先选足够大的 $E$ 得到 (P7)。

## 5　估计模型乘积，反向使用同侧短除数引理

现在只须估计 $\mathscr B(\alpha_0,\beta_0)$。本节有固定幂余量，允许逐一固定 $s\le N^\lambda$ 和两个细格 $J,V$。回到原变量 $x=qs,\ k=sy$，则 $q\in J,\ k\in sV$。模型在 $(q,k)$ 一侧的权恰是
\[
 1_{(q,N)=1}\sum_{\substack{a\le R\\(a,N)=1}} b_{a,s,J}c_a(q)
 \ \cdot\ 
 \rho_V 1_{s\mid k}1_{(k,N)=1}1_{P^-(k/s)>Z}.
\]
这里 $(s,N)=1$，所以 $1_{(y,N)=1}=1_{(k,N)=1}$。原始的平方自由、与 $s$ 互素及区间选择，已经参与构造 $\alpha_{0,s}$ 的系数，不再额外加回。此时 $(qk,N)=1$ 自动给 $(d\ell,N)=1$，可先移除 $(d,N)=1$。保留 $(\ell,N)=1$。

按以下次序作精确的短除数化：

1. $1_{(q,N)=1},1_{(k,N)=1}$ 对 $N$ 的除数分别反演到 $N^\lambda$。$1_{P^-(k/s)>Z}$ 反演到 $e\le N^\lambda$，相应整除条件为 **$se\mid k$**。由 $c_a$ 的除数式和最小公倍数合并，得到
\[
 U(q)=\sum_{u\mid q,\ u\le R N^\lambda}u'_u,\quad
 V_1(k)=\sum_{v\mid k,\ v\le N^{3\lambda}}v'_v,
 \qquad |u'_u|+|v'_v|\ll_\epsilon N^\epsilon
\]
（分别对各自下标）。模长来自固定次除数界和固定对数幂。
2. 将 $1_{\nu(d)\ge K}$ 写成 $1-1_{\nu(d)<K}$，对后者列举实际命中的区间集合，再对集合内所有必须命中的区间容斥。于是得到 $O_K((1+\log L)^K)$ 个无命中指示的线性组合。再按除数反演到 $t\le N^\lambda$，得到 $\sum_{t\mid d}a_t$，其中 $|a_t|\ll_K(1+\log L)^K$，$t$ 平方自由且 $(t,N)=1$。这是选标记时禁止 $p\mid N$ 的用途之一。
3. 上述各反演的长尾均在**固定 $s,t$ 之前**合计。$N$ 的除数尾可按真方程的 $m'=qk$ 计，代价至多 $N^{1-\lambda+o(1)}$。其余尾均要求 $qk$ 或 $d\ell$ 有 $>N^\lambda$ 的 $Z$-光滑除数，由第 2 节的 Rankin 界及固定次矩，合计 $O_*(N)$。求和中 $s$ 始终整除 $k$，$t$ 始终整除 $d$，所以只计入固定次除数权。粗细格及标签至多再损固定对数幂，不能在长尾上另付 $N^\lambda$。

在 $d=\ell$ 的情形，$O(M)$ 种 $\ell$ 各自只给 $\tau(N-\ell^2)$ 个 $(q,k)$，故总计 $O(N^{1/2+o(1)})$。在其余情形 $\mu(d)=-\mu(\ell d)$，因为 $\ell$ 是素数且 $d<2\ell$。对固定的 $s,t$，令
\[
 (d',\ell',q',k')=(q,k,\ell t,d/t).
\]
于是 $d'\ell'+q'k'=N$，且 $q'$ 与 $N$ 互素。$q'$ 的模数子集由 $\ell=q'/t\in I$ 是素数且 $(\ell,N)=1$ 给出；$k'$ 在 $I/t$，$d',\ell'$ 在 $J,sV$。原权 $\mu(d)\log\ell$ 等于 $-\mu(q'k')\log(q'/t)$。现在可以把 $d=\ell$ 扩回，因为该点的 $\mu(q'k')=0$。此处没有对 $k'$ 再附加与 $N$ 互素的条件。

对 [F2_same.md (D1)](F2_same.md) 的参数逐项核对：

* $d',\ell'\asymp M$，$q'\asymp tM,\ k'\asymp M/t$，$t\le N^{10^{-10}}$，$q'k'\asymp N$。可分有界个倍区间满足该文要求。
* 两短除数截点 $RN^\lambda,N^{3\lambda}$ 均小于 $N^{10^{-8}}$，可取该引理的 $i=0$。各权对固定 $s,t,J,V$ 独立于新模数 $q'$。
* 逐新模数取绝对值，$\log(q'/t)$ 损失至多 $L$，用无截点版本（$y_{q'}=N-1$）即可。

故短项全部合计至多
\[
 N^{1-1/2000000+2\lambda+o(1)}.
\]
这包含逐个固定 $s,t$ 的损失，仍有固定幂省。与 (P7) 及第 2 节相合即得 (P1)。

**系数的变体。** 在 (P1) 中可另乘 $F_j(b(k))$，$|F_j|\le1$。充分条件是对每个整数 $w$，$p\mapsto F_j(wp)$ 在 $p>\max(Z,P^+(w))$ 的素数上总变差至多 $L^{C_5}$，其中 $C_5$ 固定。这只改变 (P6) 的分部求和损失和 $\rho_V$ 的定义，$|\rho_V|\le1$ 仍成立。特别可任意依赖去掉最大素因子后的余积。这里 $F_j$ 不能任意依赖 $q$ 或 $s$，因为在 (P3) 中须保留两边的乘积结构。

## 6　固定 $\Omega(k)$ 时的余项计数

固定 $h\ge1$，先用 (P1) 处理 $\nu(d)\ge K,\ \Omega(k)=h$ 的部分。诚然，$\Omega(k)=\Omega(s)+j$，所以这部分只是选择若干外部标签。对 $\nu(d)<K$，下证连内部各项取绝对值也有
\[
 \ll_{h,K} N L^{-1-\gamma+o(1)}. \tag{P9}
\]
选择 $\gamma>1/2-\epsilon/2$ 即得 (P2)。

以下同时证明 $\Omega(k)=h,\ \Omega(d)=h'$（固定 $h,h'\ge1$）的整个块的绝对计数为 $NL^{-2+o(1)}$，该版本无须标记或 (P1)。取 $\rho=10^{-5}/(1+h+h')$，在 (P9) 中设 $h'=0$。写 $k=w b$，$w$ 为全部 $\le N^\rho$ 的素因子之积，按重数计，故 $w\le N^{h\rho}$，$P^-(b)>N^\rho$。固定 $h'$ 的版本再写 $d=u v$，同样 $u\le N^{h'\rho}$，$P^-(v)>N^\rho$；在 (P9) 中 $u=1,\ v=d$。只保留 $\ell$ 素数。如第 2 节，真素数幂项有固定幂余量。固定 $\ell,w,u$，置 $a=\ell u$，则 $(a,N)=1,\ (a,w)=1$，因为 $a\mid d\ell,\ w\mid k$，两边的公共素因子必须整除 $N$。所需计数满足
\[
 q b\equiv N\bar w\bmod a,\qquad
 q\asymp M,\quad b\asymp M/w,\qquad v=(N-wqb)/a.
\]
放宽 $q,b$ 为上述两个区间，舍去 $v$ 的实区间。对 $b$ 筛掉所有 $p\le N^\rho,\ p\nmid Naw$。对 $v$，固定 $h'$ 版本禁同样的素数，(P9) 列举至多 $K-1$ 个允许命中的区间，将其余标记素数（仍要求 $p\nmid Naw$）全部禁掉。选择数 $L^{o(1)}$。

指定 $e\mid b,\ t\mid v$ 两个筛除数。若 $(e,t)>1$ 则无解，否则将 $b=e b'$，得到 $qb'\equiv N\overline{we}\pmod{at}$。按 [F2_balance.md (C6)](F2_balance.md) 的双区间完成，设 $Q_0,B_0'$ 为两个原区间长度，主项和误差依次为
\[
 Q_0 B_0'\frac{\varphi(a)}{a^2}\frac{\varphi(t)}{e t^2},
 \qquad
 O\!\left(N^{o(1)}\left(\sqrt{at}+\frac{Q_0}{at}
                                   +\frac{B_0'}{eat}\right)\right).
\]
实质上只用了完整 Kloosterman 和的 Weil 界及零频 Ramanujan 和。按 [F2_proof.md (7)](F2_proof.md) 的逐组 Bonferroni 上界筛，两个禁类事件在同一个 $p$ 上互斥，密度分别 $1/p,(p-1)/p^2$。展开至 $et\le N^{8\rho}$，对每个 $\ell,u,w$，误差相对于 $Q_0B_0'/a$ 至多
\[
 N^{12\rho+o(1)}
 \left(\frac{a^{3/2}}{Q_0B_0'}+\frac1{Q_0}+\frac1{B_0'}\right)
 \ll N^{-0.2}.
\]
这里 $a\ll N^{.5+h'\rho},\ B_0'\asymp M/w$，所以有充分幂余量。主项上，删去整除 $Naw$ 的素数至多损 $L^{o(1)}$，因为 $\prod_{p\mid Naw}(1-1/p)^{-1}\ll\log L$。筛 $b$ 省 $L^{-1+o(1)}$。筛 $v$ 在固定 $h'$ 版本再省 $L^{-1+o(1)}$，在 (P9) 中再省 $L^{-\gamma+o(1)}$，见主稿 (R2) 的调和质量计算。最后
\[
 \sum_{\ell\in I,\ \ell\ {\rm 素}}\frac{\log\ell}{\ell}\ll1,\qquad
 \sum_w\frac1w\ll_h(1+\log L)^h,\qquad
 \sum_u\frac1u\ll_{h'}(1+\log L)^{h'} .
\]
这证明两项绝对计数结论。特别地，即使只取 $k$ 为素数或两个不同素数之积，(P2) 仍未达到题目要求的任意对数精度。

## 7　固定 HLD 区间中的同号下界

证明对 $h=1,2$ 分别有无穷多个偶数 $N$ 满足
\[
 \sum_{q\in\mathcal Q}\max_{z<N}
 \left|\sum_{\substack{\mathcal E_q,\ d\ell\le z\\
                   d\ {\rm 素},\ \Omega(k)=h}}
      \mu(d)\Lambda(\ell)\mu(k)\right|
 \gg \frac{N}{L^2}(\log L)^{h-1}.
 \tag{P10}
\]
设 $Y$ 充分大。取 $q,d,\ell$ 在 $[.769Y,.771Y]$，$d,\ell$ 为素数，$k\in[.527Y,.529Y]$。$h=1$ 取 $k$ 素数。$h=2$ 取 $k=pp'$，$10^3<p\le Y^{.4}$ 为素数，$p'$ 为上述区间除以 $p$ 内的素数。$p<p'$，表示唯一。由素数定理及 Mertens，
\[
 \#\{k\}\gg \frac{Y}{\log Y}(\log\log Y)^{h-1}.
\]
两种情况下 $(k,d\ell)=1$。取 $q$ 为奇平方自由数，$(q,d\ell k)=1$。由 $\mu^2(q)=\sum_{a^2\mid q}\mu(a)$，长度 $.002Y$ 的该区间内奇平方自由数密度趋于 $4/\pi^2$。去掉 $d,\ell,k$ 的素因子倍数至多再损区间长度的 $1/1000+o(1)$ 和有界端点误差，仍有 $\gg Y$ 个 $q$。

令 $N=d\ell+qk$，则 $N$ 偶，$.996Y^2<N<1.003Y^2$，所以 $q,d,\ell$ 均落在该 $N$ 的真实 $I$，且全部互素条件成立。对所有四元组求 $\Lambda(\ell)$ 质量，至少为 $\gg Y^4(\log\log Y)^{h-1}/\log^2 Y$。按 $O(Y^2)$ 个 $N$ 分组，至少一个 $N$ 有 (P10) 的质量。固定 $h$ 且 $d$ 为素时，$\mu(d)\mu(k)$ 非零值恒为 $(-1)^{h+1}$，取 $z=N-1$ 就得到下界。

(P10) 只排除将 $d$ 素数且 $k$ 的素因子数固定的子集先独立取绝对值。$k$ 为素数或二素数但 $d$ 仍保留原始 $\mu(d)$ 时，(P10) **没有**给出有符号下界。对这些整块目前仍需 $\nu(d)<K$ 内不同素因子数之间的抵消。(P1) 的证明也没有把这部分误作可任意筛掉的误差。





