# F1 第四轮分稿　真正素数上的联合小素因子分布与剩余奇偶

本稿只处理平衡的 $j=1$。不使用外部预印本结论。§§1–3 的局部分布直接证明，不依赖标记命题 A 或 D。把局部分布用于原目标的第一次删减，仍以 F1_moments、F1_mirror、F1_bulk 中相应结论为前提。

## 1　固定模数、真实素数、任意截点的联合分布　【本轮证明】

取 $M=\sqrt N,\ L=\log N,\ T=\log L,\ U=\log T$。固定 $0<a<b<\infty$，$q\in[aM,bM],(q,N)=1$，$I,J\subset[aM,bM]$ 任意区间。令
\[
 \mathscr X_{q,y}=\{(d,\ell,k):d\in I,\ \ell\in J\text{ 为素数},\
   \ell\nmid N,\ d\ell+qk=N,\ k\ge1,\ d\ell\le y\},\quad 0\le y<N.
\]
记 $\langle F\rangle_{q,y}=\sum_{\mathscr X_{q,y}}(\log\ell)F(d,k)$，
\[
 B_{q,y}=\frac1q\sum_{\substack{\ell\in J\text{ 为素数}\\(\ell,qN)=1}}
       (\log\ell)\,\operatorname{length}(I\cap(0,y/\ell]).
\]
这是实量，不带素数定理误差，且 $B_{q,y}\ll M$。固定 $A>0$，取
\[
 \delta=10^{-4},\quad c_A=\delta/(4A+1000),\quad z=M^{c_A U/T},
 \qquad P_z(n)=\prod_{p\le z}p^{\min(2,v_p(n))}.
\]
随机变量 $D_z,K_z$ 由以下独立逐素数模型给出。每个 $p\le z$ 独立取 $\xi_p$ 在 $\mathbb Z/p^2$ 上均匀。
* $p\nmid q$ 时，取 $(\xi_p,N-\xi_p)$ 对应的两个 $p$ 进赋值，截在 $2$。
* $p\mid q$ 时，取 $(0,\min(2,v_p(\xi_p)))$ 为两个赋值。这里第一个 $0$ 表示 $d$ 为单位。

按赋值得到 $D_z,K_z$。则任意 $|F|\le1$ 都有
\[
 \boxed{\quad
 \langle F(P_z(d),P_z(k))\rangle_{q,y}
   =B_{q,y}\,\mathbb E_q F(D_z,K_z)+O_{A,a,b}(ML^{-A}).
 \quad}                                                        \tag{P1}
\]
可以逐 $q,y$ 改变 $F$，误差一致。平方自由、与 $N$ 互素及 $(k,q)=1$ 等全局限制可在左边额外施加、右边只检查 $p\le z$，误差不变。无需 $(dk,N)=1$。同样适用于 HLD 第 16 节所用单位块。这里控制的是未给粗糙余因子加符号的测度。

### 1.1　完全和及双线性和的初等估计

以下 $e_R(x)=\exp(2\pi i x/R)$，横线表示单位逆元。只用 $\tau_j(n)=n^{o(1)}$（固定 $j$，由欧拉因子逐素数比较 $p^{\epsilon v}$ 立即得到）。

对任意整数 $R\ge2$ 和 $(h,R)=1$，
\[
 \max_r\left|\sum_{x\bmod R}^{*}e_R(h\bar x+rx)\right|
 \le R^{3/4+o(1)} .                                           \tag{P2}
\]
证明为对两系数求四次和，得 $R^2$ 乘图 $(x,\bar x)$ 的加性能量。写两对之和均为 $s$，第一分量分别为 $x,u$。第二分量等和要求
$R\mid s(x-u)(s-x-u)$。从 $(s,x,u)$ 到这三个因子的线性映射每纤维至多 $2$（先定和、差，再解 $2x$）。分配 $R=r_1r_2r_3$ 到三因子，每种至多 $2R^2$ 组。总能量 $\le R^{2+o(1)}$。变元乘任意单位保持和的绝对值，并给出 $\varphi(R)\ge R^{1-o(1)}$ 对不同系数，故 (P2) 成立。

若 $H\to\infty,\ H\le C\sqrt M,\ R=M^{1+O(0.01)}$ 且 $M^{0.99}\le R\le M^{1.01}$，则区间 $[1,H]$ 单位逆元加性能量满足
\[
 E_R(H)\ll M^{o(1)}\left(H^2+H^{7/2}/\sqrt R\right).            \tag{P3}
\]
固定逆元和 $t$，设其表示数为 $r(t)$。抽屉原理给出
$1\le v\le\lfloor\sqrt{RH}\rfloor,\ u\equiv tv\bmod R,\ |u|\le 2\sqrt{R/H}$。
若 $u\ne0$，则每个表示满足
\[
 uxy-v(x+y)=mR,\quad |m|\ll H^{3/2}/\sqrt R,\quad
 (ux-v)(uy-v)=v^2+muR.
\]
右边不为零，否则 $R\mid v^2$ 导致 $(v,R)\ge\sqrt R$ 而 $(v,R)\mid u$。约数界给 $r(t)\ll (1+H^{3/2}/\sqrt R)M^{o(1)}$。若 $u=0$，则 $g=(t,R)\ge\sqrt{R/H}$ 且 $g\mid x+y$。对所有这样的 $t$，表示总数至多 $\sum_{g\mid R,\ g\ge\sqrt{R/H}}2H^2/g$。再用 $r(t)\le H$。两类相加即 (P3)。

取 $M^{.997}\le R\le M^{1.001}$，$A_1\le B_1,\ A_1 B_1\asymp M,\ A_1\gg M^{.08}$，系数模不超过 $1$。对 $m\sim A_1,n\sim B_1$ 的单位，
\[
 \frac{|\sum_{m,n}^*\alpha_m\beta_n e_R(h\bar m\bar n)|}{A_1B_1}
 \ll \left(\frac{R E_R(2A_1)E_R(2B_1)}{(A_1B_1)^4}\right)^{1/8}
 \ll M^{o(1)}\left(\frac{R}{M A_1}+\frac{\sqrt{R A_1}}M\right)^{1/8}.
                                                                    \tag{P4}
\]
第一步先在 $m$ 上 Cauchy，得 $O(A_1\sum_t r_-(t)|\widehat X(ht)|)$ 为原和平方上界，$X$ 是 $m$ 逆元指示，$r_-$ 为 $n$ 逆元差表示数。对 $r_-^{1/2},r_-^{1/2},|\widehat X|$ 用 $(2,4,4)$ 的 Hölder，再用四次正交。第二步大边用 $E_R(2B_1)\le (2B_1)^3$，因 $2B_1<R$，小边用 (P3)。附加 $mn\in J'$ 任意区间仅损失 $O(\log M)$，对每个 $m$ 所给 $n$ 区间作有限傅里叶展开，频率代表元 $t$ 的归一化系数对所有 $m$ 一致为 $O(1/(1+|t|))$，吸收到 $\alpha_m$ 即可。

### 1.2　带 $\Lambda$ 的逆元及约数测试

对 $J'\subset[aM,bM]$，$M^{.997}\le R\le M^{1.001},\ (h,R)=1$，有
\[
 \left|\sum_{\ell\in J',(\ell,R)=1}\Lambda(\ell)e_R(h\bar\ell)\right|
 \ll M^{.992}.                                                    \tag{P5}
\]
设 $Y=M^{.08}$。用恒等式
$\Lambda=\Lambda_{\le Y}+\mu_{\le Y}*\log-\mu_{\le Y}*\Lambda_{\le Y}*1+
 \mu_{>Y}*(\Lambda_{>Y}*1)$。
首项消失。中间两项逐一固定长度 $\le Y^2$ 的短因子，长因子以 (P2) 完成区间，必要时分部求和，合计
$\ll M^{.16+o(1)}(1+M/R)R^{3/4}$。末项两边长度均 $\gg M^{.08}$，系数至多 $M^{o(1)}$。分段用 (P4)，得 $\ll M^{1-.079/8+o(1)}$，足够。删掉真素数幂及 $\ell\mid qN$ 不影响 (P5)。

给定 $u,v\le M^\delta$，令 $g=(u,v)$。若 $(u,q)>1$ 或 $g\nmid N$，无解。否则置 $Q=qv/g,\ u'=u/g$，条件为
\[
 d=ux,\qquad x\equiv (N/g)\overline{u'}\bar\ell\bmod Q.
\]
$\ell\in J$ 素数且 $(\ell,qN)=1$，故自动为模 $Q$ 的单位。先在矩形内计数。$x$ 区间傅里叶展开的零频给出长度除以 $uQ$（长度以 $d$ 计）乘素数权和，取整误差 $O(M/Q)$。非零频 $h$ 代表元的归一化系数 $\ll1/|h|$。若 $(h,Q)\le M^{.002}$，则相位约分后的模数在 $[M^{.997},M^{1.001}]$，因为 $((N/g),Q)\le v$。用 (P5)。其余频率用
$\sum_{r\mid Q,\ r>M^{.002}}r^{-1}\log Q\ll M^{-.002+o(1)}$。
矩形总误差 $\ll M^{.998+o(1)}$。将 $\ell$ 区间切为 $\lceil M^{.001}\rceil$ 段，以每段内 $y/\ell$ 两端夹住 $d$ 上限，主量差 $\ll M^{.999}$。从而
\[
 \left\langle 1_{u\mid d,\ v\mid k}\right\rangle_{q,y}
 = B_{q,y}\frac{g\,1_{g\mid N}1_{(u,q)=1}}{uv}
       +O(M^{.9992}).                                            \tag{P6}
\]
特别保留了 $p\mid N$ 可能同时整除 $d,k$ 的情况，主项恰是模型相应概率。证明所用非形式性输入是未加权的 $x$ 区间傅里叶系数和真实素数的 $\Lambda$ 恒等式。

### 1.3　任意有界测试函数及大平方

将 $F(D,K)$ 在二元约数格反演为 $\sum_{u\mid D,v\mid K}c(u,v)$，则
$|c(u,v)|\le2^{\omega(u)+\omega(v)}$。截在 $u,v\le M^\delta$ 时，(P6) 的误差总计 $\ll M^{.9994+o(1)}$。任一点全系数绝对和 $\le 5^{\omega(D)+\omega(K)}$，被截尾影响必须有 $D$ 或 $K$ 超过 $M^\delta$。

以下给出尾部的定量控制。用 $\sigma=U/\log z$，对 $n\le C M$，
\[
 \frac1M\sum 25^{\omega(P_z(n))}1_{P_z(n)>M^\delta}
 \ll M^{-\delta\sigma}\prod_{p\le z}(1+25p^{-1+\sigma}+25p^{-2+2\sigma})
 \ll L^{100-\delta/c_A}.
\]
第一步由 Rankin 和非负约数展开。第二步用
$\sum_{p\le z}(p^\sigma-1)/p\le(e^U-1)(1+O(1/\log z))$，由
$\sum_{p\le z}(\log p)/p=\log z+O(1)$ 及 $p^\sigma-1\le(\log p)(e^U-1)/\log z$ 得出。所需初等估计可从 $\sum_{n\le x}\Lambda(n)\ll x$（中央二项式系数递推）与 $\log(\lfloor x\rfloor!)=\sum_{n\le x}\Lambda(n)\lfloor x/n\rfloor$ 得到，去掉真素数幂后分部求和还给 $\sum_{p\le x}1/p=\log\log x+C+O(1/\log x)$。无尾部约束时取 $\sigma=0$ 得 $O(L^{100})$。模型中两边边际同样成立，$p\mid q$ 时 $d$ 的边际更小。

固定 $q$，每个 $d$ 至多对应 $O_{a,b}(1)$ 个 $\ell$，因为 $(d,q)=1$。每个 $k$ 也至多对应 $O(1)$ 个真正素数 $\ell$，因为 $N-qk>0$ 至多有两个 $\gg M$ 的不同素因子。于是真实测度下也可用以上两条一维界。Cauchy 及权 $\log\ell\le L$ 使两种尾部均 $\ll ML^{-A}$。若 $p>z$ 的平方整除 $d$ 或 $k$，或 $p>z$ 同时整除 $qN$ 和 $dk$，按这两条重数界直接求和至多 $O(ML^2/z)$。得到 (P1)。


## 2　中段奇偶的真统计及其局限　【本轮证明】

沿用 F1_moments 的标记带，$K$ 固定，带内素数倒数和合计 $\gamma T+O(1)$，$\gamma<1/2$ 可任意接近 $1/2$。取
\[
 \mathcal W=\{W(d),W(k)<K\},\qquad
 \mathcal P=\{e^{\sqrt L}<p\le z : p\nmid qN\}.
\]
固定 $q$，令 $\mathcal A$ 表示 $d,k$ 平方自由、$(k,q)=1$，可再要求 $(dk,N)=1$。模型的 $\mathcal A$ 只检查 $p\le z$。令
$V_{\mathcal P}(d,k)=(-1)^{\sum_{p\in\mathcal P}(1_{p\mid d}+1_{p\mid k})}$。
允许任意 $|F|\le1$ 依赖 $p\le z,\ p\notin\mathcal P$ 的两侧截断赋值。由 (P1)，
\[
 \begin{aligned}
 \langle1_\mathcal W 1_\mathcal A F V_{\mathcal P}\rangle_{q,y}
 &=\langle1_\mathcal W 1_\mathcal A F\rangle_{q,y}
 \prod_{p\in\mathcal P}\frac{1-4/p+2/p^2}{1-2/p^2}+O_A(ML^{-A}),\\
 \prod_{p\in\mathcal P}\frac{1-4/p+2/p^2}{1-2/p^2}
 &=(1+o(1))(\sqrt L/\log z)^4=L^{-2+o(1)} .                      \tag{P7}
 \end{aligned}
\]
确因两坐标不能同时被这里的 $p$ 整除，每个单边恰一次的概率 $1/p-1/p^2$，无整除的概率 $1-2/p$。删去 $qN$ 的素因子对本段倒数和仅损 $O(L e^{-\sqrt L})$。任取 $\mathcal P$ 的子集也有第一行。又
\[
 \mathbb P_q(\mathcal W\cap\mathcal A)=L^{-2\gamma+o(1)}.         \tag{P8}
\]
上界枚举两侧至多 $K-1$ 个占据带，各带倒数和 $O(1)$，共有 $T^{O(K)}$ 种枚举。其余点禁止整除。下界让两侧所有带皆空。$qN$ 在带内素因子代价 $O(L\exp(-L^\kappa))$，带外的平方自由条件欧拉因子积有常数下界，互素的额外代价至多 $L^{o(1)}$，由 $\sum_{p\mid qN}1/p\le \log\log L+O(1)$ 即知（在 $L^2$ 切开）。所以对 $F=1$，$\mathcal W$ 的绝对质量达 $B_{q,y}L^{-2\gamma+o(1)}+O_A(ML^{-A})$。本段真实小素因子的符号乘积比其小 $L^{-2+o(1)}$ 倍。

对 $\mathcal A$ 上的真 $\mu(d)\mu(k)$，将 $p\le z$ 的符号全给 (P7) 测试，仍有
\[
 \mu(d)\mu(k)=\mu(P_z(d))\mu(P_z(k))\,
   \mu(d/P_z(d))\mu(k/P_z(k)).
\]
最后两因子各自至多涉及 $O_A(T/U)$ 个素因子，但它们与 $\mathcal P$ 上的奇偶交互未由 (P1) 控制。误把这两个因子当作独立就会得到错误的闭合。特别地，单独限制 $\mathcal C_\tau$ 不能直接搬用 (P7)，因为该限制也会读到 $\mathcal P$ 内部。

## 3　给定任意小素因子模式后，真正的 $\mu(d)$ 仍抵消　【本轮归约至本地 K1】

本节起使用 Dirichlet GRH。所用旧估计是 F1_signed_k.md §§1–5 的 (K1)，本轮核读了该推导，下文单列所需扩展。沿用 $M,L,T$。取固定
\[
 0<\lambda<\rho<1,\qquad w=\exp(L^\lambda),\quad R_0=\exp(L^\rho).
\]
将 $\mathcal Q_\rho$ 取为所有平衡的 $(q,N)=1$ 且有某个 $r\mid q$ 位于 $[R_0,N^{.001}]$ 的 $q$，可任意再删。此处将 $\ell$ 允许为 $J$ 中任意整数，记 $\widetilde{\mathscr X}_{q,y}$ 为相应解集，仅要求 $d,\ell$ 范围、等式、正性和截点。$\beta_\ell$ 可为任意固定系数 $|\beta_\ell|\le L^C$。则
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q_\rho}\max_{y<N}
 \sup_{|F|\le1}\left|
 \sum_{\widetilde{\mathscr X}_{q,y}}\mu(d)\,\beta_\ell\,
          F(P_w(d),P_w(k))\right|\ll_{A,\lambda,\rho,C} N L^{-A}.}
                                                               \tag{P9}
\]
可加 $(\ell,N)=1$，以下先证这个版本。上式里的 $F$ 允许逐模逐截点任意改变。可附加 $\mathcal A$ 与 $(dk,N)=1$，以及任意只读 $w$ 以内素因子模式的限制。

### 3.1　截断与参数

约数展开同 §1.3，令 $\lambda<\lambda_1<\lambda_2<\rho'<\rho$，
$B_1=e^{L^{\lambda_1}}, B=e^{L^{\lambda_2}}, R'=e^{L^{\rho'}}$。只留 $u\mid d,\ v\mid k,\ u,v\le B_1$。取 $\sigma=1/\log w$，单变量尾界有 $\exp(-L^{\lambda_1-\lambda})$ 乘对数幂的节省。此时 $\ell$ 可为合数，需换成整体 Cauchy。对 $x=d,k,\ell$ 任一固定坐标，解的重数平方和 $\ll M^3 L^{O(1)}$。例如 $x=k$ 时重数至多 $\sum_{q\asymp M,\ qk<N}\tau(N-qk)$，先对 $q$ 作 Cauchy，再用
\[
 \sum_{m<N}\tau(m)\tau(N-m)^2\ll N L^{O(1)}.
\]
另两坐标同理。这里固定次约数矩由 $\tau^b\le\tau_{2^b}$ 和调和求和给出。因而按坐标的任意固定次 $5^{\omega}$ 矩总计 $\ll NL^{O(1)}$，长尾经 Cauchy 或 Hölder 仍省任意对数。平方自由与互素条件在 $p>w$ 上的遗漏同样可删。对 $p\mid q,\ p\mid k$ 用 $p^2\mid qk$，再以 $\tau(qk)\tau(N-qk)$ 计重。其余按单变量计数。

### 3.2　交换模数

固定 $u,v$。先设 $(\ell,N)=1$，则 $g=(N,v)\mid d$。令
\[
 h=[u,g],\quad m=d/h,\quad s=(h/g)\ell,\quad
 Q'=qv/g,\quad t=k/v,\quad N'=N/g.
\]
于是 $ms+Q't=N'$，$(Q',N')=1$，原 $r\mid Q'$。$h$ 非平方自由则无贡献，其余用 $\mu(d)=\mu(h)\mu(m)1_{(m,h)=1}$。$\beta_\ell$ 和 $s$ 的支撑及倍数条件成为固定 $s$ 权。$m,s,Q'$ 的三个尺度均在 $\sqrt{N'}\exp(\pm O((\log N')^{\lambda_2}))$ 内，且
\[
 \exp((\log N')^{\rho'})\le r\le (N')^{.002}.
\]
可用有限个二进段覆盖，最边缘部分用区间限制。原 $q\mapsto Q'$ 为单射，$d\ell\le y$ 化作随 $Q'$ 的 $t$ 区间。恰合 (K1)，故每个 $u,v$ 的绝对和 $\ll NL^C (R')^{-1/4+o(1)}$，共 $B_1^2$ 项及约数反演系数的损失为 $(R')^{o(1)}$。只需保留 (K1) 的符号 $\mu(m)$，第二系数任意。

若不限制 $(\ell,N)=1$，按 $g_0=(d\ell,g)$ 分组其实恒有 $g_0=g$。具体令 $g_1=(d,g)$，$g_2=g/g_1\mid\ell$。把上式中 $h$ 换成 $[u,g_1]$，仍取 $m=d/h,\ s=h\ell/g$，将 $g_2\mid\ell$ 和 $s$ 支撑交给第二系数。条件 $(d/g_1,g_2)=1$ 在 $(h/g_1,g_2)>1$ 时无解，否则并入 $(m,hg_2)=1$。额外分组至多 $B_1$。因此 (P9) 对合数 $\ell$ 无互素限制也成立。

结论也可写成真 $\mu(d)$ 在所有 $w$ 内模式上的有符号质量绝对值之和仍 $\ll_A NL^{-A}$（与 $q$ 的绝对值及逐模最大同时成立）。这一步给出超出 (P7) 的单边完整符号信息。


## 4　交换 $\ell$ 与 $k$ 的自由变量，同时清除两个素数端点　【本轮归约至 K1】

### 4.1　以 $d$ 为模数的单边符号

设 $\mathcal D_\rho$ 为任意 $d\in I$ 的子集，其中每个 $d$ 有 $r\mid d,\ (r,N)=1,\ R_0\le r\le N^{.001}$。对任意固定 $|\alpha_d|\le L^C$，任意 $w=e^{L^\lambda},\ 0<\lambda<\rho$，有
\[
 \sum_{q\asymp M}^{(q,N)=1}\max_{y<N}\sup_{|F|\le1}
 \left|
 \sum_{\substack{\widetilde{\mathscr X}_{q,y}\\d\in\mathcal D_\rho}}
 \alpha_d\,\mu(k)\,(\log\ell)^b\, F(P_w(k),P_w(\ell))
 \right|\ll_A NL^{-A},\qquad b=0,1 .                            \tag{P10}
\]
下文只用 **附带 $(\ell,N)=1$** 的版本。亦可附加 $(k,q)=1$ 和 $(dk,N)=1$。任意 $q$ 限制可由外层绝对值处理。这里 $F$ 可随 $q,y$，不能再随 $d$ 任意变化。

仍按 §3.1 取 $B_1,B,R'$。对 $\ell$ 加 $(\ell,N)=1$ 时，在 $P_w(\ell)$ 上测试与 $N$ 互素，遗漏的大素因子按 §3.1 删去。展开 $u\mid k,\ v\mid\ell,\ u,v\le B_1$，反演系数吸入任意逐 $q$ 对偶权。若需 $(k,q)=1$，展开 $\sum_{a\mid(k,q)}\mu(a)$，截 $a\le B_1$，可先截 $a$ 再截反演。$a>B_1$ 要求 $a^2\mid qk$，按 $\sum_{a>B_1}N/a^2$ 和固定次约数矩，代价省任意对数。截反演的误差也容许额外 $\tau(qk)$ 因子，由同样的矩和 Hölder 直接吸收。

固定 $u,v,a$，对偶权包含 $a\mid q$，令 $g=(dv,N)$，必有 $g\mid k$，设 $h=[g,u,a]$。只须 $g\le B_1^2$，因为 $g>B_1^2$ 蕴含 $(d,N)>B_1$，而
\[
 \sum_{g'\mid N,\ g'>B_1}\frac1{g'}\le
 B_1^{-\sigma_0}\prod_{p\mid N}(1-p^{-1+\sigma_0})^{-1}
 \ll B_1^{-\sigma_0}\exp(O_{\sigma_0}(L^{\sigma_0})),
 \quad 0<\sigma_0<\lambda_1 .
\]
末式用至多 $O(L)$ 个不同素因子并以最小整数序列上界。此项可在反演和互素展开之前按 $(d,N)>B_1$ 一并删去。保留 $(d,N)\le B_1$ 时 $g\le B_1^2$ 自动。置
\[
 m=k/h,\quad s=(h/g)q,\quad Q'=dv/g,\quad t=\ell/v,\quad N'=N/g .
\]
有 $ms+Q't=N'$，$(Q',N')=1$，$r\mid Q'$。当 $h$ 平方自由，$\mu(k)=\mu(h)\mu(m)1_{(m,h)=1}$，否则无贡献。若需 $(dk,N)=1$，可分别在 $d,h$ 及 $m$ 上处理。$d\mapsto Q'$ 对固定 $g,v$ 是单射，$\alpha_d$、$d$ 的筛选都是模数权。

需注意截点原来随 $q$ 改变。对偶后先写成 $k\ge (N-y_q)/q$。若为非整数则上取整，再把整数阈值下移 $1/2$。用 F1_signed_k §2 同一截断 Perron，取高度 $N^{10}$、实部 $1/\log(2N)$，损失 $O(L)$，每对的误差 $O(N^{-8})$。这样得到 $m^{it+1/\log(2N)}$ 及独立 $q$ 权。$k$ 可在 $[1,C M]$，应用 (K1) 前先删去 $k<M/B_1$，按 §3.1 的单变量重数平方和代价 $\ll NL^{O(1)}B_1^{-1/2}$，余下分二进段。$(\log\ell)^b$ 在 $t$ 区间上分部求和。此处 Perron 分离可以在各 $g$ 确定前统一做。所有 $k$、$s$、$Q'$ 尺度都符合 (K1)，其中尺度常数可加大。$m$ 权多出实部及虚幂，在 (K1) 的证明里只影响 (K5)。实部由分部求和，虚幂与原来 Perron 的虚幂相加，仍为 $N'^{O(1)}$，故同一个 GRH 界适用。其余步骤仅用模长和支持。$u,v,a,g$ 次数有限，总代价 $(R')^{o(1)}$。这同时证明了 (P10) 的无互素版与所需互素版。

### 4.2　两次相减

为明确参数，取 $0<\tau<1/20$，用与 F1_bulk 相同口径的 $W$，$\theta<1/2$，两边 $W<K$。另取
\[
 \begin{aligned}
 &q\in\mathcal Q_*:\quad
     \exists r\mid q,\ e^{L^{1-3\tau}}\le r\le N^{.001},\\
 &d\in\mathcal D_*:\quad
     \exists p\mid d,\ p\text{ 素},\ p\nmid N,\
       e^{L^{1-7\tau}}<p\le e^{L^{1-4\tau}},\\
 &w_k=e^{L^{1-4\tau}},\qquad w_\ell=e^{L^{1-8\tau}} .
 \end{aligned}
\]
$q$ 仍限 $(q,N)=1,\ \mu^2(q)=1$。记 $\mathcal E$ 为 $\mathcal W\cap\mathcal A,\ d\in\mathcal D_*,\ (\ell,N)=1$，可带或不带 $(dk,N)=1$。$d$ 的新条件只读 $P_{w_k}(d)$，$W(k)$ 只读 $P_{w_\ell}(k)$。令
\[
 S_q^*(y)=\sum_{\substack{\widetilde{\mathscr X}_{q,y}\\\mathcal E}}
 \mu(d)\mu(k)\Lambda(\ell),\quad
 G(\ell)=(\log\ell)1_{P^-(\ell)>w_\ell},\quad
 C_w(k)=\mu^2(k)\mu(P_{w_k}(k)).
\]
对平方自由 $k$ 写 $k^+=k/P_{w_k}(k)$。结论为
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q_*}\max_{y<N}
 \left| S_q^*(y)+
 2\!\!\sum_{\substack{\widetilde{\mathscr X}_{q,y},\,\mathcal E\\
       \ell\ {\rm 合数},\ P^-(\ell)>w_\ell\\
       k^+>1,\ \omega(k^+)\ {\rm 偶}}}
       \mu(d)\mu(P_{w_k}(k))\log\ell
 \right|\ll_A NL^{-A}.}                                         \tag{P11}
\]
也可保留 $k^+$ 奇而将上式内的加号改为减号。

证明先用 (P10)，取 $\rho=1-7\tau,\lambda=1-8\tau$，在 $S_q^*$ 内把 $\Lambda$ 换成 $\Lambda-G$。再用 (P9)，取 $\rho=1-3\tau,\lambda=1-4\tau$，保留 $\beta_\ell=\Lambda-G$，把 $\mu(k)$ 换成 $\mu(k)+C_w(k)$。在平方自由 $k$ 上后者等于
$2\mu(P_{w_k}(k))1_{\omega(k^+)\ {\rm 偶}}$。换成 $\mu(k)-C_w(k)$ 则为 $-2\mu(P_{w_k}(k))1_{\omega(k^+)\ {\rm 奇}}$。$\ell$ 为素数时 $\Lambda-G=0$，真素数幂 $\ell=p^b,b\ge2$ 的数目 $O(M^{1/2}\log M)$，按 §3.1 可删。余下是 $-G$ 限制在合数上。$k^+=1$ 在 $k\ge M/B_1$ 时要求 $P_{w_k}(k)>B_1$，同一 Rankin 尾界可删，较小 $k$ 同样删去。由此得到 (P11)。

(P11) 使 $k,\ell$ 各自都至少有两个相应阈值以上的素因子（真素数幂可删）。它控制的是更换整组求和后的误差。它不声称单独的 $k$ 素数和抵消，也没有从正密度推出该和的下界。选择偶版本时，$k$ 素数与仅一个大素因子的整族均消失。选择奇版本时，粗尾两素数的整族均消失。两种投影不能各自对幸存项再套另一个投影，否则会把已删去的族重新引入。若只要消去 $k$ 的素数端点，可直接对 $\mathcal Q_\rho$ 用 (P9)，不需 $\mathcal D_*$，也不需改动 $\Lambda(\ell)$。


## 5　与原平衡块的衔接及投影后的正质量　【本轮证明】

### 5.1　删去没有所需因子的模数和 $d$

令 $\gamma>1/2-\tau/4$，并可照 F1_bulk 再接近 $1/2$。由 (P1)、(P8)，真 $\ell$ 素数下，已限 $\mathcal W$ 后删去不在 $\mathcal Q_*$ 的模数或者不在 $\mathcal D_*$ 的 $d$，在总绝对量上的代价
\[
 \ll N L^{-2\gamma-3\tau+o(1)}.                               \tag{P12}
\]
对 $d$，在 (P1) 模型中避开 $(e^{L^{1-7\tau}},e^{L^{1-4\tau}}]$ 中所有 $p\nmid qN$，额外概率 $\prod_p(1-1/p)=L^{-3\tau+o(1)}$，这段与标记带不交。对 $q$，只需数没有 $(e^{L^{1-3\tau}},e^{L/T^2}]$ 内素因子的整数，数目 $\ll M L^{-3\tau+o(1)}$。用偶数阶 $2r\asymp C T$ 的 Bonferroni 截断，项数 $\le \exp(O(L/T))$，截断后的概率级数尾 $\le (3\tau T+O(1))^{2r+1}/(2r+1)!$，取 $C$ 充分大即得。这里使用了 $B_{q,y}\ll M$。$\ell$ 真素数幂及 $\ell\mid N$ 如 §4.2 可删。

在 $\mathcal C_\tau$ 上，$q$ 的端点统计还直接保证至少 $\tau T$ 个 $>e^{L^{1-3\tau}}$ 的不同素因子，其中至多 $O(1)$ 个超过 $N^{.001}$。$d$ 的中段同理给至少 $\tau T$ 个素因子，若全部整除 $N$ 则按大公因子例外删去。但 **不能直接将 $\mathcal C_\tau$ 的全体终端限制带入 (P9) 或 (P10)**。应用顺序是先按 F1_moments、F1_mirror 的标记结论删去有足够标记的部分，再在 $\mathcal W$ 上用 (P12)，然后做 (P11)。因此与 F1_bulk (U1) 通过原和和三角不等式衔接，误差在付一个 $\log q$ 时足够。参数固定时，(P9)–(P11) 变换本身有任意对数精度，(P12) 没有。

### 5.2　三个整数的模型

(P11) 也允许把式中 $k^+$ 和 $\mu(P_{w_k}(k))$ 所用的阈值均改为 $w=w_\ell$，因为 (P9) 仍可看至 $w_k$，无需改变 $\mathcal D_*$。下文采用此版本。在 HLD 的 $I=J=[.75M,.8M],\ q\in I,\ y=N-1$ 取
\[
 \mathfrak B=\sum_{q\in\mathcal Q_*}
 \sum_{\substack{\widetilde{\mathscr X}_{q,N-1},\,\mathcal E\\P^-(\ell)>w}}
       \log\ell .
\]
这里允许 $\ell$ 为粗糙素数和合数。则
\[
 \mathfrak B=N L^{-2\gamma+8\tau+o(1)}.                         \tag{P13}
\]
带或不带 $(dk,N)=1$ 都适用。类似的上界适用于任意固定平衡区间与截点。

为证 (P13)，先将 $d,\ell$ 放宽为任意整数区间内的点，不加 $d\ell\le y$，以 $q\mid N-d\ell$ 定义可正可负的 $k$，权用 $1$。$k=0$ 的点至多 $O(M\tau(N))$，可删。HLD 区间自动有 $k>0$。对上界或下界用 $\log\ell\asymp L$。记 $Z=w_k$。对 $p\le Z$ 独立取模型，$p\nmid q$ 时用独立均匀 $x,y\bmod p^2$ 作为 $d,\ell$，第三坐标取 $(N-xy)\bar q\bmod p^2$。$p\mid q$ 时 $d,\ell$ 都为单位，$k$ 的赋值取均匀整数的赋值。归一化原质量
$|I||J|\varphi(q)/q^2$。对任意逐模有界的 $P_Z(d),P_Z(\ell),P_Z(|k|)$ 测试，模型与真实和的误差在 $q$ 上绝对求和 $\ll_A NL^{-A}$。

验证如下。测试 $u\mid d,\ b\mid\ell,\ v\mid k$，三者各 $\le M^\delta$。在 $(ub,q)=1,\ g=(ub,v)\mid N$ 外为零。其余写 $d=ux,\ell=by$，需
\[
 xy\equiv c\bmod Q,\qquad Q=qv/g,\qquad
 c=(N/g)\overline{ub/g}.
\]
$(c,Q)\le v$。按 $h=(x,Q)\mid(c,Q)$ 分组，置 $R=Q/h,\ x=h x_0$，则 $(x_0,R)=1$ 且 $y\equiv(c/h)\bar x_0\bmod R$。对 $y$ 区间作傅里叶展开。零频用单位计数
$\#\{x_0\in I/(uh):(x_0,R)=1\}=|I|\varphi(R)/(uhR)+O(\tau(R))$。所得主项正好是相应同余密度，故由 CRT 为上述模型概率乘归一化原质量。具体地，模 $qv$ 均匀选择 $x,y$，每个模 $Q$ 的解有 $g^2$ 个提升，原区间面积再除 $ub$ 处理倍数条件。等价于先在 $q$ 上条件化 $d\ell\equiv N$，对每个 $p\mid q$ 的更高次提升，固定单位 $d$ 时每次只有一个 $\ell$ 的提升使 $k$ 再被 $p$ 整除，概率为 $1/p$。

非零频 $f$ 若 $(f,R)\le M^{.01}$，约分后的模数 $R_1=R/(R,f c/h)\ge M^{.989}$。要求 $(x_0,R)=1$ 比模 $R_1$ 为单位多出的互素条件，由除数容斥至多 $M^{o(1)}$ 项，每项对 (P2) 作区间完成，至多
$M^{o(1)}(1+M/R_1)R_1^{3/4}$。其余频率同 §1.2 的坏频率处理，代价 $M^{.99+o(1)}$。故每个测试每个 $q$ 误差 $\ll M^{.991}$，合并 $M^{3\delta}$ 个测试后仍有幂省。$k=0$ 若在约数展开前就删去，每测试每模另误差 $\le\tau(N)$。

截断与 §3.1 相同，取 $\sigma=1/\log Z$，尾部省 $\exp(-c L^{4\tau})$ 乘对数幂，三坐标用 Hölder。对负 $k$ 只需在重数估计中将 $N-m$ 换成 $N+m$，两者均取 $m\ll N$。模型中 $\Pr(p^j\mid k)\le(j+1)/p^j$，$j=1,2$，由先固定 $x$ 的 $p$ 进赋值立即得到，故同一尾界适用。$p>Z$ 的平方和互素条件按 §3.1 删去。这证明三变量模型。

### 5.3　计量及奇偶

在 $p\le w,\ p\nmid qN$ 上，先禁 $p\mid\ell$。付出的概率为 $1-1/p$，其余两坐标条件化后正是 §1 模型。再用 (P8)。$p\mid qN$ 的总改变量为 $L^{o(1)}$ 因子，下界可强制所有三个坐标都为单位。$p\mid N$ 时概率 $(1-1/p)^2$，$p\mid q$ 时概率 $1-1/p$。$w<p\le Z$ 上的平方自由损失 $1+o(1)$，$\mathcal D_*$ 的失败概率至多 $L^{-3\tau+o(1)}$，由该段 $d$ 边际均匀即得。$q\in I$ 平方自由并与 $N$ 互素的数量为
\[
 |I|\frac{\varphi(N)}N\prod_{p\nmid N}(1-p^{-2})+
 O(M^{1/2}\tau(N))
\]
（先展开平方自由，再对余变量要求与 $N$ 互素），故再要求 $\mathcal Q_*$ 后仍为 $ML^{o(1)}$。归一化原质量为 $ML^{o(1)}$，而 $\prod_{p\le w}(1-1/p)=L^{-1+8\tau+o(1)}$。乘回 $\log\ell$ 便得 (P13)。

记 $\mathfrak B_\pm$ 为 $\mathfrak B$ 中 **只取合数 $\ell$ 且 $k^+>1,\ \mu(k^+)=\pm1$** 的部分，$k^+=k/P_w(k)$。则
\[
 \boxed{\qquad \mathfrak B_+=\bigl(\tfrac12+o(1)\bigr)\mathfrak B,
 \qquad \mathfrak B_-=\bigl(\tfrac12+o(1)\bigr)\mathfrak B .\qquad} \tag{P14}
\]
先保留全部粗糙 $\ell$，两种奇偶差的额外权为 $\mu(k)\mu(P_w(k))$。对 (P10) 取 $w=w_\ell$、$\alpha_d$ 为所需的非负筛选、$F$ 带 $1_{P^-(\ell)>w}\mu(P_w(k))$ 及 $W(k)$ 限制，得差 $\ll_A NL^{-A}$。删去 $k^+=1$ 花费省任意对数。删去素数 $\ell$ 的代价由 (P1)、(P8) 为 $O(N L^{-2\gamma+o(1)})=o(\mathfrak B)$。因此 (P14) 成立。

由 (P13)–(P14)，(P11) 两种投影中的任一种在 HLD 方块上逐项取绝对值，都会留下 $N L^{-2\gamma+8\tau+o(1)}$。原式限 $\mathcal W$ 的上界则是 $N L^{-2\gamma+o(1)}$。这也说明消掉真正的素数项有明确代价，不能把粗糙合数集的稀疏性当成新的节省。


## 6　真正 $\mathcal C_\tau$ 中的条件奇偶　【本轮证明，使用 K1】

### 6.1　(P9) 可以先按模式及细区间取绝对值

仍取 $w=e^{L^\lambda}$ 和 $\mathcal Q_\rho$。另取 $0<\eta<\rho$，把 $d,\ell,k$ 的取值区间各分成至多 $\exp(L^\eta)$ 个固定子区间。以 $C$ 表示所得三维小格，$\sigma=(C,P_w(d),P_w(k))$ 表示状态。则 (P9) 还给出
\[
 \sum_{q\in\mathcal Q_\rho}\sum_\sigma\max_{y<N}
 \left|\sum_{\substack{\widetilde{\mathscr X}_{q,y}\\{\rm 状态}\ \sigma}}
       \mu(d)\beta_\ell\right|\ll_A NL^{-A}.                    \tag{P9'}
\]
全局平方自由及互素条件仍可加。证明时逐状态选相位和截点。对每个点，只在所属小格把
$F_{q,C}(D,K)=\xi_{q,C,D,K}1_{d\ell\le y_{q,C,D,K}}$ 作约数反演。尾界只使用 $|F|\le1$，原点仅属一格，故无需把尾误差乘小格数。保留的每个 $u,v$ 的系数是至多 $\tau(u)\tau(v)$ 个相位乘各自截断指示的组合，每个截断在 (K1) 中均为随模数的自由变量区间。小格自身的 $d,\ell$ 限制作用于两个固定系数，$k$ 限制再与该自由变量区间求交。将 §3 的 $\rho'$ 选在 $\max(\eta,\lambda_2)$ 以上，全部小格及约数损失仍为 $(R')^{o(1)}$。

### 6.2　典型形状的正例外

取 $0<\tau<1/20$，令 $\gamma>1/2-\tau^2/10^5$。真 $\ell$ 素数、$\mathcal W\cap\mathcal A$ 下，与 F1_bulk 同定义的 $\mathcal C_\tau$ 之外的 **正** 质量为
\[
 \ll_\tau NL^{-1-c_\tau},\qquad c_\tau=\tau^2/3000 .           \tag{P15a}
\]
下面给出不依赖先前形状估计的核算。用 (P1) 取 $A=10$。大于 $z$ 的不同素因子对 $x=d,k,q$ 的总计数各至多 $\log(CM)/\log z=O_A(T/U)=o(T)$，故可只检验 $z$ 以内。逐侧枚举少于 $K$ 个占据带，仅要求未枚举到的带禁止整除，不要求所枚举的带真正被占据。总代价 $T^{O(K)}=L^{o(1)}$，每一组的禁止事件概率 $\le L^{-2\gamma+o(1)}$。条件化后每个坐标的各素数事件仍独立。在另一侧单独禁止而本侧未禁止的点上，$p\nmid qN$ 的边际改变量 $O(1/p^2)$，$p\mid qN$ 的总影响至多 $O(\sum_{p\mid qN}1/p)=o(T)$。额外的平方自由和互素要求可以全部放宽。$e^{\sqrt L}$ 以下本侧禁用的倒数质量为 $\gamma T+O_K(1)$，全部标记带在这之下。任意 $0\le t\le1$ 上，本侧 $\nu_x(t)$ 在 $z$ 内的条件期望因此与 $(t-1/2)_+T$ 相差至多 $(1/2-\gamma)T+o(T)$。

$q$ 的异常单独按均匀整数处理。其 $z$ 内赋值服从独立均匀整数边际模型，任意有界测试误差 $O(ML^{-10})$，这是 §1.3 的一维版本，约数测试误差只需 $O(1)$。期望与 $tT$ 的差为 $o(T)$。所有这些独立和的期望都至多 $2T$，对偏离期望 $\tau T/2$，用指数矩参数 $\pm\tau/16$ 及 $e^s\le1+s+s^2$，两尾合计 $\le 2 L^{-\tau^2/100}$。在 $[0,1]$ 上取网距 $\le\tau/8$ 的固定网格，由单调性和目标形状的 Lipschitz 性得到全区间控制。异常 $q$ 的个数界乘 (P1)、(P8) 的逐模正上界即可。总计 $NL^{-2\gamma-\tau^2/100+o(1)}$，足够推出 (P15a)。

### 6.3　条件均衡与精确剩余项

现在取 (P9') 的 $\lambda=1-4\tau,\ \rho=1-3\tau$，例如小格边长取 $O(M/e^{L^{1-4\tau}})$。只计 $\mathcal C_\tau\cap\mathcal A$ 上的真素数解。每个 $q,y,\sigma$ 的质量 $m_{q,y,\sigma}$ 用正权 $\log\ell$ 定义，正质量状态上的 $\mathbb E_{q,y,\sigma}$ 为归一化加权均值。零质量状态的均值约为零。记
\[
 X=\mu\bigl(d/P_{w_k}(d)\bigr),\qquad
 Y=\mu\bigl(k/P_{w_k}(k)\bigr).
\]
这两个符号各自涉及至多 $6\tau T$ 个不同素因子，直接相减 $\nu_x(1)$ 和 $\nu_x(1-4\tau)$ 即得。由 (P9')、(P15a) 和 $\mathcal C_\tau$ 保证 $q\in\mathcal Q_*$，
\[
 \boxed{\displaystyle
 \sum_q\sum_\sigma\max_{y<N}
 m_{q,y,\sigma}\,|\mathbb E_{q,y,\sigma}X|
 \ll_\tau NL^{-1-c_\tau}.}                                    \tag{P15}
\]
因为 $\mu(P_{w_k}(d))$ 在每状态固定，(P9') 对 $\mu(d)$ 的估计正好给出同一绝对值。$\mathcal W$ 由状态决定，其他典型形状限制的代价在逐状态最大后仍不超过 (P15a) 的总正质量。$q$ 全程限 $(q,N)=1,\ \mu^2(q)=1$。

所以，记 $\varepsilon_\sigma=\mu(P_{w_k}(d))\mu(P_{w_k}(k))$，弱靶在该块上等价于
\[
 \boxed{\displaystyle
 \sum_q\max_{y<N}
 \left|\sum_\sigma m_{q,y,\sigma}\varepsilon_\sigma
 \operatorname{Cov}_{q,y,\sigma}(X,Y)\right|=o(N/L).}
                                                                 \tag{P16}
\]
这里 $\operatorname{Cov}(X,Y)=\mathbb E(XY)-\mathbb E(X)\mathbb E(Y)$。差项按 (P15) 支付，外部 $\mu(q)$ 模长为 $1$。式 (P16) 尚未证明。对任意状态若 $Y$ 恒定，其协方差严格为零。一般令 $m^+,m^-$ 分别为 $Y=\pm1$ 的质量，由减去占多数的那个符号得
\[
 m|\mathbb E(XY)|\le 2\min(m^+,m^-)+m|\mathbb EX|.
\]
故还可在逐 $q,y$ 下删去 $\min(m^+,m^-)\le m L^{-\tau}$ 的状态，误差由 (P15) 和 $O(NL^{-2\gamma-\tau+o(1)})$ 控制。不能把每个混合状态再拆成两个恒定状态后继续用 (P15)，因为该式未允许读到 $Y$。这正是剩余的联合奇偶信息。

