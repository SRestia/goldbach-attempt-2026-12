# F1 第四轮　指定少素因子片的独立抵消

本稿依赖 F1_moments.md、F1_mirror.md 的第三轮有限矩推导和 F1_BC.md 的 (B4)，须与其一起送核。GRH 均为题准 Dirichlet GRH。下面处理**单独**指定 $k$ 素数、半素数等支撑，和把若干片重新加权后形成一个组合的目标有所区别。

## 1　结果

记 $M=\sqrt N,\ L=\log N$，$d,\ell,q\asymp M$ 在各自的任意固定区间，$(q,N)=1,\ j=1,\ k\ge1$。对任意预定 $A$，沿用第三轮的带参数 $0<\kappa<\theta<1/2,\ 2\theta+3\kappa<1$，$W$ 排除 $p\mid N$，$K_0$ 充分大但固定。设 $|f(b)|\le1$ 为任意系数，可依赖 $N$。用 $P^+(x)$ 表示最大素因子，$P^+(1)=1$。

**命题。** 有
\[
 \sum_{q\asymp M}^{(q,N)=1}\max_{y<N}
 \left|
 \sum_{\substack{d\ell+qk=N,\ d\ell\le y\\W(d)\ge K_0}}
 \mu(d)\Lambda(\ell)\mu(qk)\, f(k/P^+(k))
 \right|\ll_A NL^{-A}.                                    \tag{C1}
\]
允许先把 $k$ 限于任意固定区间，允许另加 $(d\ell,N)=1$。交换后也有
\[
 \sum_{q\asymp M}^{(q,N)=1}\max_{y<N}
 \left|
 \sum_{\substack{d\ell+qk=N,\ d\ell\le y\\W(k)\ge K_0}}
 \mu(d)\Lambda(\ell)\mu(qk)\, f(d/P^+(d))
 \right|\ll_A NL^{-A}.                                    \tag{C2}
\]
因子 $k/P^+(k)$ 不含最大的那个素因子，故取 $f=1_{\{1\}}$ 就是素数片（$k=1$ 另删），取 $f=1_{\mathbb P}$ 是两个不同素数的乘积片。也可任取固定或随 $N$ 变化的 $\omega$ 值集合。对 $k\le1$ 或 $P^+(k)$ 极小的例外见下文。$f$ 不允许依赖 $q$ 或依赖于被剥去的最大素因子。

**推论。** 对任一固定 $r\ge1$，在原块中独立指定 $\omega(k)=r$ 或独立指定 $\omega(d)=r$，即使**不再要求另一侧有标记**，均有
\[
 \sum_q\max_y |\text{该片的真权和}|\ll_{r,\epsilon}NL^{-3/2+\epsilon}.       \tag{C3}
\]
因此这类片已单独支付 $\log q$。这仍不是全部块的任意对数精度。

## 2　把任意余因子权分解成局部模型和均匀差

统一用 $m$ 表示 (C1) 中的 $k$ 或 (C2) 中的 $d$，$x$ 表示另一有标记的变量，$s$ 是与 $m$ 同列相乘的变量（分别是 $q,\ell$），$t$ 是与 $x$ 相乘的另一个变量（分别是 $\ell,q$）。即 $ms+xt=N$。先限 $\ell$ 为不整除 $N$ 的素数，代价 $O(N^{3/4+o(1)})$。在原和用
\[
 \mu(qk)=\mu(q)\mu(k)\sum_{v\mid(q,k)}\mu(v)
\]
并截到 $v\le L^{B_1}$，超出部分使 $N-n$ 含大平方因子，用固定次约数矩和 Cauchy，$B_1$ 按精度取定。选定各 $q$ 的相位和截点。设 $D_0$ 为充分大的固定数，去掉 $qk<4N/L^{D_0}$，由相同约数矩吸收。所有区间转为二进块和必要的 Perron 积分，保留非空二进尺度 $m,s,x,t=M L^{O(1)}$，两列乘积均 $\gg NL^{-O(1)}$。需要时用 $qk\ge N-y_q$，虚幂高度限于 $N^{O(1)}$，核质量 $L^{O(1)}$，见 F1_moments.md §2。$v\mid k$ 按情况是 $m$ 或 $x$ 上的小模条件。

取
\[
 R=\exp(L^{1-\kappa/2}),\qquad Z=L^{B_2},\qquad
 \Pi=\prod_{p\le Z\text{ 或 }p\mid N}p,\qquad C_\Pi=\Pi/\varphi(\Pi).
\]
$B_2$ 依有限矩证明中最后所需的全部小模限制选定，顺序见 §3。可把 $P^+(m)\le R$ 的整数全部去掉，代价小于任意对数幂。事实上在 $m\asymp U=M L^{O(1)}$ 用 Rankin 参数 $1/\log R$，计数 $\ll U\exp(-cL^{\kappa/2})L^{O(1)}$，每 $m$ 对另一列变量先平凡计数，再用固定次约数矩。最大素数 $p\mid N,\ p>R$ 的情形也同样可删。对 $m=bp$，$p>P^+(b),\ p>R,\ p\nmid N$，原 $m$ 权为 $a_b=-\mu(b)f(b)$。写 $b=b_0c,\ b_0\mid\Pi,\ (c,\Pi)=1$。限 $b_0\le N^{.001}$，所删 $m$ 只是有巨大 $\Pi$-光滑因子的例外。取 $\lambda=1/(4B_2)$（$B_2\ge 4$），有
\[
  \prod_{p\mid\Pi}(1-p^{-1+\lambda})^{-1}
     \le \exp(O_{B_2}(L^{1/4}+\log L))=N^{o(1)}.
\]
对 $p\le Z$ 直接求整数和，对 $p\mid N,p>Z$ 用个数 $\ll L$。由 Rankin 得幂省。

记上述截短的真权为 $\alpha(m)$。定义局部模型
\[
 F(m)=\sum_{\substack{b_0\mid\Pi,\ b_0\le N^{.001}\\b_0\mid m,\ (m/b_0,\Pi)=1}}
       H_{b_0}(m),
\quad
 H_{b_0}(u)=C_\Pi
  \sum_{(c,\Pi)=1}
    \frac{a_{b_0 c}\,1_{u/(b_0 c)>\max(R,P^+(b_0 c))}}
         {c\log(u/(b_0c))}.                                    \tag{C4}
\]
涉及的区间 $u\asymp U$。不满足指示的项定义为零。对每 $m$ 至多一个 $b_0$。$H_{b_0}$ 上确界及总变差均 $\ll C_\Pi(1+L)\ll L^3$，因每一项只有一次起跳及单调衰减。这里的 $L$ 幂不依赖 $B_2$，所用 $C_\Pi\ll_{B_2}1+\log L$ 来自 Mertens 及 $\sum_{p\mid N,p>Z}1/p\ll L/Z$。

## 3　差权怎样通过有限矩中的比较项

用 (M1) 时只需实际出现的特征，即模 $(N/g_0)v_1$ 的特征（$v_1$ 为只含 $N/g_0$ 素因子的固定对数幂小整数，容许提升导子），外乘固定对数幂小模特征，另有小模剩余类限制。只需对每个 $g_0\mid N$ 达到
\[
 \left|\sum_{(m,N)=g_0}(\alpha-F)(m)\chi(m/g_0)m^{it}\right|
 \ll (U/g_0)\exp(-cL^{1-\kappa/2}),                              \tag{C5}
\]
其中小模限制隐含于求和，区间任取，$t$ 可到预定多项式高度。先按 F1_mirror.md §§2–4 固定全部精度、标记数、矩和小模幂次，包括 §3 容斥截断 $B'$ 和本稿的 $B_1$，再取 $B_2$ 大于所有这些小模相乘后的幂次。$(\alpha-F)/O(L^3)$ 有界，矩和约数损失不因 $B_2$ 增加。

证明 (C5)。两个权均有 $(b_0,N)=g_0$，令 $m=b_0 z$。小模条件在 $z$ 上，因 $(z,\Pi)=1$ 可用乘法正交展开，损失 $L^{O(1)}$。抽出常数后，考察 $z^{it}\psi(z)$，其中 $\psi$ 的模数 $D$ 的所有素因子均在 $\Pi$ 中，$D\le NL^{O(1)}$。真权固定 $c$ 后是素数区间。对 $P\asymp U/(b_0c)\gg R$ 用 F1_BC.md (B5) 的同一 Perron 证明，有
\[
 \sum_{p\in J,\ p\nmid\Pi}p^{it}\psi(p)
 =1_{\psi\ {\rm 主}}\int_J x^{it}\,\frac{dx}{\log x}
   +O(\sqrt P L^{O(1)}).
\]
$J$ 包括大小及最大素数限制。此处 $D$ 是多项式量级，圆盘证明不变。主特征对 $-\zeta'/\zeta$ 分离 $1/(s-1)$，余项在同一圆盘内用 $(s-1)\zeta(s)$，极点给出积分，去掉 $p\mid N$ 只损 $O(L)$。总误差 $\ll (U/b_0)R^{-1/2} L^{O(1)}$。主项用 $z=cx$ 换元就是
\[
 1_{\psi\ {\rm 主}}C_\Pi^{-1}\int z^{it}H_{b_0}(b_0z)\,dz .       \tag{C6}
\]

模型权中将 $1_{(z,\Pi)=1}$ 展开成 $\sum_{j'\mid(z,\Pi)}\mu(j')$，截到 $j'\le N^{.001}$，按 §2 Rankin 界，实和与密度尾均 $\ll (U/b_0)N^{-c(B_2)}$。在 $z=j'h$ 的和中，$(j',D)>1$ 时为零，其他用
\[
 \sum_{h\in J'}\psi(h)h^{it} =
 1_{\psi\ {\rm 主}}\frac{\varphi(D)}D\int_{J'} x^{it}dx+
 O\big((U/(b_0j'))^{1/2}N^{o(1)}\big).
\]
非主特征用 F1_proof.md §2 同一 GRH 三圆估计及 Perron，主特征分离极点并去掉 $D$ 的欧拉因子。在 $\Re s=1/2+\epsilon$ 积分即可，$\epsilon$ 可任意固定小，余项只需幂省。用 $H$ 的变差分部求和。主密度为
$\frac{\varphi(D)}D\prod_{p\mid\Pi,p\nmid D}(1-1/p)=C_\Pi^{-1}$，恰得 (C6)。最后 $\sum_{g_0\mid b_0,\ b_0\mid\Pi}1/b_0\ll L^{O(1)}/g_0$，故得 (C5)。

核查 (M3) 所需精度。F1_moments.md (6) 中大值特征数按每个 $g_0$ 为
$\le\exp(O(L^{1-\kappa}\log L+L^\theta))$。因 $s$ 权平凡界 $O((N/U)L)$，正交分母 $\varphi((N/g_0)v_1)\ge\varphi(N/g_0)$，由 (C5) 平方的贡献至多
\[
 NL^{O(1)}\sum_{g_0\mid N}\frac1{g_0}
 \exp(O(L^{1-\kappa}\log L+L^\theta)-2cL^{1-\kappa/2}).
\]
该式有任意对数节省。小值特征用原正交二次矩。其余与 F1_mirror.md 相同，在 $x$ 上按该稿 §6 抽取标记，$s$ 是与 $N$ 互素的端点，$t$ 连同标记余因子并入 $g_{\rm ext}$。所有对 $m$ 的原始权在抽取另一列标记前已备好。(C5) 也允许 $g_0=1$ 的单独限制。于是差权部分满足 (C1)、(C2)。


## 4　模型项的处置

不能把真权直接当满足 (M1) 的序列。对 (C4) 本身走另一路。

**4.1　化成短素因子色散。** 仍将 $(m/b_0,\Pi)=1$ 展开并截至 $j'\le N^{.001}$。误差满足任意对数精度，由 §2 Rankin 及固定次约数矩。若 $v\mid m$，限 $v\mid b_0$，这在展开前已严格等价。令 $e=b_0j'$。模型的每个加数有 $e\mid m$ 及一个变差受控的权，$e\le N^{.002}$。固定 $s,e$，写
\[
 g=(es,N)=(e,N),\qquad r=es/g,\qquad X_0=N/g.
\]
$t$ 与 $N$ 互素，所以 $g\mid x$。非零项上 $g$ 平方自由，写 $x=gX$，则 $(X,g)=1,\ \mu(x)=\mu(g)\mu(X),\ W(x)=W(X)$。条件等价为
\[
 Xt\equiv X_0\bmod r,\quad (r,X_0)=1,\quad
 m=(N-gXt)/s\ \text{在指定区间内}.                            \tag{C7}
\]
这里第二个条件自动成立。若加单位条件，只需另限 $(x,N)=1$，从而 $g=1$。若 $v\mid x$，则 $v\mid X$，因 $v\mid q$。模数实际上 $\ll N^{.502}$。

取 $0<\rho<\kappa/30$，$Y_a=\exp(L^a)$。去掉 $g>Y_\rho$ 的项，原方程强制 $g\mid N,n,N-n$，这些 $n$ 至多 $N\sum_{g\mid N,g>Y_\rho}1/g\ll N\exp(-L^\rho/\log L)L^{O(1)}$，用 F1_R4_link.md §2 的 Rankin 参数。展开后的总重数至多 $L^{O(1)}\tau(n)^{O(1)}\tau(N-n)^{O(1)}$。同理可先去掉 $\tau(r)>Y_{2\rho}$ 的项，因为 $r\mid sm$ 且 $sm=n$ 或 $N-n$。这两处都在分离区间之前，故没有 $Xt=X_0$ 的零差。

**注意高频虚幂不能直接作变差估计。** 模型部分 $q=s$ 时用 $d\ell=xt\le y_s$ 直接分离，$q=t$ 时用 $qk=tx\ge N-y_t$，把 $y_t$ 的因子留在 $t$ 权。原始 $m$ 的二进区间亦直接作 $Xt$ 阈值，$H_{b_0}((N-gXt)/s)$ 用 Stieltjes 分解成区间，总变差 $O(L^3)$。固定 $g,s,e$ 后取整数端点再用半整数 Perron 分离，$Xt$ 的虚幂拆成 $X,t$ 两项。与 §3 的虚积分平行处理，未把 §3 的额外虚幂带入本节。

于是按 $r$ 合并 $b_0,j',s$，它们是 $rg$ 的分解，对每组积分频率所得系数 $|c_r|\ll L^{O(1)}\tau(rg)^{O(1)}\le Y_{2\rho}^{O(1)}$。分离后剩余两权分别在 $X,t$ 上。积分总损失 $L^{O(1)}$。只需处理实际可能的二进块，$Xt\asymp (N/g)L^{O(1)}$ 及 $X,t\ge N^{.4}$。


**4.2　中心。** 在 (C7) 中加减 $1_{(Xt,r)=1}/\varphi(r)$。中心项逐 $r,t$ 对 $X$ 求和，按 F1_BC.md (B11) 的证明，将 $W(X)<K_0$ 表成禁止若干带的线性组合，项数 $L^{o(1)}$。任一禁素数 $\le Y_\theta$，Rankin 参数 $L^{-\theta}$，(T3) 处理短约数，得相对节省 $\exp(-cL^{1-\theta})$。若 $v\mid X$ 先除出平方自由的 $v$，附加互素限制，$v$ 小于全部标记素数。所有互素条件合为一个多项式量级的模数。$\sum1/\varphi(r)\ll L^{O(1)}$，$c_r$ 和 $g$ 求和均可吸收。

**4.3　中心差。** 选择 $X$ 中首个被占带及其最小素因子 $p$，设 $X=pu$。要求 $u$ 无更低带因子，其在严格更高的带中占据至少 $K_0-1$ 个，且本带的最小因子严格大于 $p$（无时取 $2N$）。用 (B10) 的同一理由权为 $-\mu(u)$，即使遇到平方也成立。把大小比较及 $pu$ 区间再用 Perron 分离，选定带后 $p$ 权为其子区间上的 $p^{it'}$，实幂分部求和，$|t'|\le N^{100}$。排除 $p\mid N$ 可执行 (B4) 证明的首步，因为 $g\le Y_\rho$ 使这类带内素数也整除 $X_0$。固定 $v$ 和 $g$ 的限制作用在 $u$ 上。将 $ut$ 合并，长变量权 $\ll L^{O(1)}\tau(ut)^{O(1)}$，归一化 $c_r$ 后套 (B4)。

为明确参数，把 (B4) 及其证明内的 $.03,.06,.07,.09,.1$ 同乘 $10\kappa$，分别作长度偏差、最终节省、二次矩节省、零频公因子界和 $P$ 下界的指数。涉及 $Y_a$ 的大小次序全部保持，$(B9)$ 用的是 $P\le N^{.00002}$ 与 $r\le N^{.51510}$，两条件都有余量。于是节省 $Y_{.6\kappa}$ 可吸收 $Y_{2\rho}^{O(1)}$、$g\le Y_\rho$ 的求和及所有对数损失。这证明模型部分，从而得到 (C1)、(C2)。

## 5　少素因子片的独立界

取 $f(b)=1_{\omega(b)=r-1}$，因真权中 $m$ 平方自由，除 $m=1$ 外恰为指定片。由 (C1)、(C2)，只余 $W(x)<K_0$。以下可取绝对值。固定 $q$，放宽到 $d,\ell$ 的矩形，要求 $d\ell\equiv N\bmod q$。按 F1_sieve.md §3.2 的两变量 (B12) 筛。取 $0<\eta\ll\epsilon$。$\ell$ 禁所有 $p\le Y_{1-\eta}$，$x$ 禁除 $K_0-1$ 个例外带外全部标记带，$m$ 在 $[Y_\eta,Y_{1-\eta}]$ 按对数长度逐倍增分带，禁除至多 $r$ 带外的全部素数。三种筛都先删 $p\mid qN$，所损素数倒数和 $o(\log L)$。例外带枚举代价 $(1+\log L)^{O_{r,K_0}(1)}$，每带至多损常数调和质量。基础量 $O(N/q)$，三种整除概率均 $1/p+O(1/p^2)$，两两交至多 $1/p^2$。偶阶 Bonferroni 上界截至充分大常数倍 $\log L$，每个筛乘积和组合数 $N^{o(1)}$，(B12) 误差对 $q$ 求和 $O(N^{3/4+o(1)})$。计入 $\Lambda(\ell)\le L$，上界为
\[
 N L^{1-(1-\eta)-\gamma-(1-2\eta)+o(1)}
   =N L^{-1-\gamma+3\eta+o(1)}.
\]
取 $\gamma>1/2-\epsilon/3$ 得 (C3)。端点 $k=1$ 即使加入也只有 $O(M L)$ 的绝对权。对任意切片组合，必须保留 $f$ 对 $q$ 的独立性。

**增长的 $r$。** 更一般地，$0<\lambda<1$ 固定，$\omega(m)\le\lambda\log L$ 上的任意余因子权满足
\[
 \ll_{\epsilon,\lambda} N L^{-3/2+\lambda(1-\log\lambda)+\epsilon}. \tag{C8}
\]
在上述对 $x,\ell$ 的基础筛上，令 $Z_m$ 数 $m$ 在 $[Y_\eta,Y_{1-\eta}]$ 内不整除 $qN$ 的不同素因子。用 $1_{Z_m\le\lambda\log L}\le\lambda^{Z_m-\lambda\log L}$，按 F1_bulk.md §1.3 随机禁用即得额外乘子 $L^{-(1-\lambda)(1-2\eta)-\lambda\log\lambda+o(1)}$。故 $\lambda(1-\log\lambda)<1/2$ 时仍可独立支付 $\log q$。若另指定 $W(m)<K_0$，取 $f$ 时可直接加入这一限制（$P^+(m)>R$ 在标记带以上），再用 F1_bulk.md 的筛后偏差界，可以处理 $\omega(m)\le(1/2-\tau)\log L$，节省为 $L^{-1-c_\tau}$。上述任何一个估计均未给无标记少因子片任意对数节省。


