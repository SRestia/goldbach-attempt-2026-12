# F2 研究记录　反射 Möbius 和的逐点局部界与例外集

**未闭合。** 下文在题给 Dirichlet GRH 下推导部分结果。没有假设 EH、零点单性或任何行列式猜想。所有渐近常数与偶数 $N$ 无关。没有主张下列结果为文献首创。

## 1　目标与结果

写 $L=\log N$，$m=N-n$，$e(t)=e^{2\pi i t}$，$P^-(1)=+\infty$。设
\[
 T_q(y)=\sum_{\substack{1\le n\le y\\q\mid N-n}}\Lambda(n)\mu(N-n),
 \quad T_q=T_q(N-1),\quad
 D_Q(N)=\sum_{\substack{q\le Q\\(q,N)=1}}\max_{0\le y<N}
 \left|T_q(y)-T_1(y)/\varphi(q)\right|.
\]
[Huang–Li v2](https://arxiv.org/pdf/2005.03811) 第 4 页的原猜想还对所有 $(a,q)=1$ 取最大，第一项取 $n\equiv a\bmod q$，第二项是未限制互素的总和除以 $\varphi(q)$。第 5 页说明哥德巴赫应用仅需上述对角类。Corollary 1 取普通分布到 $N^\theta L^{12+\epsilon}$ 和扭曲分布到 $N^{1-\theta}$。[Moya](https://zenodo.org/records/21939906) 引理 4.1 和定义 5.1 保留 $n<N-\alpha k$ 的严格截断，同时用 $\mu$ 和 $\mu\log$ 两个偏差。原始最大截断版本通过分部求和给出所需两个界。第 5 节改用另一种分割。

目标是存在固定 $1/2<\vartheta<1$，对每个固定 $A>0$ 及所有充分大偶数 $N$，
\[
 D_{N^\vartheta}(N)\ll_{A,\vartheta} NL^{-A}.\tag{1}
\]
存在素数 $\ell\ll L$ 不整除 $N$，否则由素数定理 $\sum_{p\le 2L}\log p>L$ 导致矛盾。当 $Q\ge\ell^2$ 时取 $q=\ell^2$ 得 $T_q(y)=0$，故 $\max_y|T_1(y)|\ll L^2 D_Q(N)$。再由 $\sum_{q\le Q}1/\varphi(q)\ll\log(2Q)$，(1) 与把偏差换成原始 $T_q(y)$ 的全对数幂族等价。后一调和估计由 $q/\varphi(q)=\sum_{h\mid q}\mu^2(h)/\varphi(h)$ 直接求和。原始和中仅平方自由的 $q$ 有贡献。

设
\[
 S=\mathfrak S(N)=\prod_{p\mid N}\frac p{p-1}
 \prod_{p\nmid N}\left(1-\frac1{(p-1)^2}\right)\asymp N/\varphi(N),\qquad
 R(N)=\sum_{n<N}\Lambda(n)\Lambda(N-n).
\]

本记录先列三个部分结果。第 5–6 节还给出超平方根带符号分组的幂省，第 8 节在完整对角量词下剥离短除数部分，最后的断点是 (27)。记 $j\sim J$ 为 $J<j\le2J$，sf 表示平方自由。

* **逐点，有规定符号的模数和。** 任意固定 $0<b<1/2$，$N^b\le Q\le N^{1-b}$，
\[
 \sum_{m<N}\Lambda(N-m)|\mu(m)|
 \sup_{I\subset[Q,2Q]}\left|\sum_{d\mid m,\ d\in I}\mu(d)\right|
 \ll_b NS L^{-1/25}.\tag{2}
\]
$I$ 为区间，可随 $m$ 变化。因此每个倍区间上，系数为 $\mu(q)$ 的原始 $T_q$ 之和满足同一界，也允许公共截断或 $n<N-\alpha q$。绝对值在除数求和外。
* **逐点，中心带可去。** 任意充分小的固定 $\delta>0$，令 $c=L/2,\ H=\delta L$，选固定光滑函数 $0\le u_0\le1$，在 $(-\infty,-2]$ 等于 1，在 $[-1,\infty)$ 等于 0。写 $u(t)=u_0((t-c)/H)$。证明
\[
 R(N)=SN+U_\delta(N)+O(SN\delta^{1/200})+o_\delta(SN),\qquad
 U_\delta=\sum_{q\le N^{1/2-\delta}}\mu(q)(\log q-c)u(\log q)T_q.\tag{3}
\]
大 $O$ 常数不依赖于 $\delta$，先固定 $\delta$ 再让 $N$ 增大。还可只保留 $P^-(m)>N^{\delta^{1.01}}$ 的项。此式仍有未估计的端点项。它不证明 (1)。
* **保留逐模绝对值与各自截断的均方。** $1\le Q\le X$，
\[
 \sum_{X<N\le2X}D_Q(N)^2\ll_\epsilon X^{2+\epsilon}(\sqrt X+Q).\tag{4}
\]
所以对固定 $0<\vartheta<1$ 和 $A>0$，(1) 左端超过 $NL^{-A}$ 的偶数至多 $O_{A,\vartheta,\epsilon}(X^\epsilon(\sqrt X+X^\vartheta))$ 个。这个结论允许例外。

## 2　解析输入和上界筛

用 [He–Huang, Acta Arith. 175 (2016), Lemma 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740) 的 $\delta_{\rm zero}=0$ 情形。所有模 $r$ 的 Dirichlet 特征在 $\sigma\ge1/2+\epsilon$ 上均有 $1/L(\sigma+it,\chi)\ll_\epsilon(r(1+|t|))^\epsilon$。从而对任意固定 $C$，$r,1+|t|\le X^C,\ 1\le M\le 3X$ 有
\[
 \sum_{j\le M}\mu(j)\chi(j)j^{it}\ll_{\epsilon,C} X^\epsilon\sqrt M.\tag{5}
\]
对 $1/L(s-it,\chi)$ 在半整数截点用截断 Perron 公式，初线 $1+1/\log(3X)$，高度 $X^{C+5}$，移到 $1/2+\epsilon'$。截断误差由 $\sum_n (M'/n)^\sigma\min(1,1/(X^{C+5}|\log(M'/n)|))$ 控制，$M'=\lfloor M\rfloor+1/2$。水平边可忽略，竖线仅损一个对数，取 $\epsilon'$ 充分小即得。也可合并任何额外的多项式大小互素限制到提升后的特征中。

同样用 GRH 给出的普通素数进程估计，对 $(a,r)=1$、$r\le X^C$、$0\le y\le 3X$，
\[
 \sum_{n\le y,\ n\equiv a\bmod r}\Lambda(n)=y/\varphi(r)+O_{\epsilon,C}(X^{1/2+\epsilon}).\tag{6}
\]
这里说明推导以固定一致性。非主特征的 $L$ 函数或主特征的 $(s-1)L(s,\chi)/(s+1)$ 在 $\Re s>1/2$ 无零点，任意固定右移半平面内至多多项式增长，后者由周期求和减均值后分部求和得到。在 $2+it$ 为心、半径 $3/2-\epsilon'/4$ 的圆盘选解析对数，中心值由 Euler 乘积有界。用 Borel–Carathéodory 和 Cauchy 导数估计，缩到 $3/2-\epsilon'$，得去掉极点后的对数导数为 $O_{\epsilon'}(\log(2r(2+|t|)))$。对 $-L'/L$ 作上述 Perron 移线，主特征极点给 $y+O(1)$，再用特征正交。下文另用初等估计 $\sum_{p\le x}1/p=\log\log x+O(1)$ 与 $\prod_{p\le x}(1-1/p)\asymp1/\log x$，也可由 (6) 取模 1 后分部求和得到。

**分组上界筛。** 取 $Y=N^\kappa$，$\kappa$ 为充分小常数。每个 $p\le Y$ 对整数变量禁至多两类，禁类数 $\rho_p<p$。把素数按
$Y^{2^{-j-1}}<p\le Y^{2^{-j}}$ 分组，$j\ge0$。设 $B_j$ 为这一组命中的禁类数。各组用
\[
 W_j=\sum_{i=0}^{2j+2}(-1)^i{B_j\choose i}\ \ge\ 1_{B_j=0},\qquad W=\prod_j W_j .
\]
逐组均非负。展开后模数 $h\le Y^{\sum_j(2j+2)2^{-j}}=Y^8$，每个 $h$ 至多 $2^{\omega(h)}$ 类，系数绝对值至多 1。独立均匀的模 $p$ 模型下，每组命中概率之和为 $O(1)$，各概率至多 $2/3$。故该组全未命中的概率下界为绝对正常数。由相邻奇阶的 Bonferroni 下界，期望与真概率之差至多 $C^{2j+3}/(2j+3)!$。逐组相乘得
\[
 \#\{\text{长度 }x\text{ 的区间内幸存整数}\}
 \ll x\prod_{p\le Y}(1-\rho_p/p)+O(Y^8\log(2Y)).\tag{7}
\]
余项由无权 CRT 计数逐类误差至多 1 和 $\sum_{h\le t}2^{\omega(h)}\le\sum_{h\le t}\tau(h)\ll t\log(2t)$ 得到。允许独立随机选取禁类后取期望。这里使用真实整数的均匀计数。

## 3　带素数权的二次矩

设 $0<b\le1/2$ 固定，$\kappa=b/1000$，$B=1$ 或素数 $B\le N^\kappa$ 且 $(B,N)=1$，$x=N/B$。对 $N^b\le Q\le N^{1-b}$，令 $f(d)=F(\log d)$，支撑于 $[QN^{-\kappa},QN^\kappa]$，上界及总变差至多 $O(L^2)$。写 $D_f(r)=\sum_{d\mid r}\mu(d)f(d)$。下列界的隐常数允许依赖于 $b$。

**先转成二次型。** 对 $Y=N^\kappa$ 只在 $p\le Y,\ p\nmid NB$ 禁 $N-Br\equiv0\bmod p$，用 (7) 的非负 $W$。去掉素数幂和不超过 $Y$ 的素数的代价为 $O(N^{1/2+o(1)})$，因 $|D_f(r)|\ll L^2\tau(r)$，$\tau(r)\ll_\epsilon r^\epsilon$（逐质因子比较 $j+1$ 与 $p^{\epsilon j}$ 即得）。其余用 $LW$ 在上方控制。我们先证
\[
 \sum_{r<x} W(r)|D_f(r)|^2
 =x\,{\bf E}_{\rm CRT} W|D_f|^2 + O_b(N^{1-b/20}).\tag{8}
\]
期望取各素数的独立均匀剩余类，只需有限个素数。展开 $W$ 的每一项对应 $h\le N^{8\kappa}$ 以及一个既约类 $r\equiv t_h\bmod h$。对两个平方自由除数 $d,e$ 置 $g=(d,e),\ d=ga,\ e=gv$，则 $g,a,v$ 两两互素，$\mu(d)\mu(e)=\mu^2(g)\mu(a)\mu(v)$。写 $r=gavw$。令
\[
 G=\max(1,Q^2/N)N^{b/10}.
\]
当 $g>G$，按 CRT 每对的计数等于 $x1_{(gav,h)=1}/(gavh)+O(1)$。对每个 $h$ 总误差 $\ll L^4 Q^2N^{2\kappa}/G$。

当 $g\le G$，非空段有 $a\asymp Q/g$ 至多相差 $N^{\pm\kappa}$，且 $Q/g\ge N^{0.9b}$。固定 $g,v,w$，须 $(gvw,h)=1$，对 $a$ 要求一个既约类及 $(a,gv)=1$。由 (5)、特征正交、分部求和及 $gavw<x$ 的单端截断，$a$ 和含 $f(ga)$ 的界为 $O_\epsilon(L^2 N^\epsilon (QN^\kappa/g)^{1/2})$。与 $QN^\kappa/g$ 相比节省至少 $N^{.45b-\epsilon}$。而
\[
 \sum_{g\le G}\sum_{v\le QN^\kappa/g}
 \sum_{w\le xgN^{2\kappa}/Q^2}\frac{QN^\kappa}{g}
 \ll x N^{4\kappa}\log N.
\]
小 $g$ 的模型项也这样省。直接在 $\sum_{a} \mu(a)f(ga)1_{(a,gvh)=1}/a$ 用 (5)，得 $\ll L^2 N^\epsilon (QN^{-\kappa}/g)^{-1/2}$，再乘 $x/(gvh)$ 与其余权求和。加总 $h$ 即得 (8)。这里小 $g$ 时的消去来自真正的 $\mu(a)$，大 $g$ 时用无权等差数列计数。

在模型中给定全部 $X_p=1_{p\mid r}$，禁类的条件概率为 $(1-X_p)/(p-1)$，仍逐素数独立。因 $N$ 偶，所筛素数均至少为 3，条件概率至多 $1/2$，组内总和仍为 $O(1)$。应用 (7) 证明中的分组乘积比较，可将条件期望上界替换为绝对常数乘真幸存概率。$|D_f|^2$ 只依赖 $X_p$ 且非负。真幸存概率的平均为 $\prod_{p\le Y,p\nmid NB}(1-1/p)\ll_b S/L$。条件于幸存，$X_p$ 仍独立，均值在所筛素数处是 $P(p)=1/(p-1)$，其他处是 $1/p$。用 $P$ 在平方自由数上乘法延拓，得
\[
 \sum_{r<x}\Lambda(N-Br)|D_f(r)|^2
 \ll_b Sx\,\mathcal Q(f)+O_b(N^{1-b/25}),
 \quad
 \mathcal Q(f)=\sum_{d,e}\mu(d)\mu(e) f(d)\overline{f(e)}P([d,e]).\tag{9}
\]
若仅要求全部 $d\le Q_0\le\sqrt N$ 且 $Y^8 Q_0^2 L^5=o(x)$，逐对直接 CRT 也可，不必分大小 $g$。此时 (9) 的误差可改成 $O(L^5 Y^8 Q_0^2+N^{1/2+o(1)})$，主项常数至多损失 $O(1/\kappa)$。下文处理粗糙端点时另用不损常数的分段办法。

**正定展开。** 对平方自由 $j$ 置
\[
 B_j^*=\prod_{p\mid j}(1-p^{-3/4})^{-1},\qquad
 V_j(f)=\sum_{(a,j)=1}\mu(a)P(a)f(ja).
\]
由 $P([d,e])=P(d)P(e)/P((d,e))$，
\[
 \mathcal Q(f)=\sum_{j\ {\rm sf}} P(j)^2
 \prod_{p\mid j}(1/P(p)-1)|V_j(f)|^2
 \le\sum_{j\ {\rm sf}}P(j)|V_j(f)|^2.\tag{10}
\]
有
\[
 \sum_{a\ge t,(a,j)=1}\mu(a)P(a)\ll (B_j^*)t^{-1/4},\qquad
 \sum_{(a,j)=1}\mu(a)P(a)=0,\qquad
 \sum_{j\sim J,\ {\rm sf}}P(j)(B_j^*)^2\ll1.\tag{11}
\]
第一式 $t\ge1$。将左侧系数写成 $(\mu(n)/n)*c_j$，则 $p\mid j$ 时 $c_j(p^k)=p^{-k}$，否则 $c_j(p^k)=(1/p-P(p))p^{1-k}$，$k\ge1$。由 $|1/p-P(p)|\ll p^{-2}$ 得 $\sum |c_j(n)|n^{1/4}\ll B_j^*$。再用 (5) 模 1 推出的 $\mu(n)/n$ 的尾和 $O(t^{-1/4})$ 及全和 $1/\zeta(1)=0$。末式将 $jP(j)(B_j^*)^2\le\prod_{p\mid j}(1+C p^{-3/4})$ 展开取均值即可。

若 $F$ 连续分段光滑，导数至多 $M$，导数支撑在长 $O(H)$ 的区间 $[\log D,\log D']$，$H\ge1$，右端以外函数为零，则利用全和为零可先减 $F(\log j)$，再积分导数。得
\[
 |V_j(f)|\ll M B_j^* 1_{j\le D'}\min(1,(j/D)^{1/4}),\qquad
 \mathcal Q(f)\ll M^2H.\tag{12}
\]
即使 $F$ 在左端以外为非零常数，估计仍成立。此处 (10)–(12) 只涉及二次型，与 (8) 的支撑条件无关。

**最大区间版本。** 令 $\mathcal I$ 是 $[Q,2Q]$ 的任意不交区间族。对 $f=1_I,\ I\in\mathcal I$，按 (11) 有
$\max_I|V_j(1_I)|\ll B_j^*\min(1,(j/Q)^{1/4})$。
同时 $\sum_I |V_j(1_I)|\le\sum_{Q/j\le a\le 2Q/j} \mu^2(a)P(a)\ll1$。故 $\sum_I\mathcal Q(1_I)\ll1$。将 $[Q,2Q]$ 等分为 $2^k\asymp L^4$ 个半开小格，$k=O(\log L)$。每个整格区间由每层至多两个二进区间并成。用 Cauchy 后对各层用 (9)，得到最大整格区间和的加权平方和 $\ll_b NS(1+\log L)^2$，此处 $B=1$。

两头残格用同格内无符号除数个数的平方对格求和。高次素数幂及 $n\le Y$ 的素数统一用 $\tau(m)^2$ 计费，贡献 $O(N^{1/2+o(1)}+YN^{o(1)})$。对角项 $\sum_{d\sim Q}\sum_{d\mid m}\Lambda(N-m)\ll_b NS$，由 (7) 对 $m=dv$ 筛 $N-dv$ 得 $O_b(N/\varphi(d))$，$(d,N)>1$ 时仅有底数整除 $N$ 的素数幂，对每个 $m$ 按 $\tau(m)$ 计费即可。非对角项写 $d=ga,\ e=gv,\ a<v\le (1+CL^{-4})a$，对固定 $a$ 有 $\sum_{g:\,ga\in[Q,2Q]}1/g\ll1$。故非对角项至多
\[
 \ll NL\sum_{a\le2Q}\frac1a\sum_{a<v\le (1+CL^{-4})a}\frac1v\ll N/L^2 .
\]
端点重合可用最后一格右闭的约定。最终得到
\[
 \sum_{m<N}\Lambda(N-m)\sup_{I\subset[Q,2Q]}|D_{1_I}(m)|^2
 \ll_b NS(1+\log L)^2.\tag{13}
\]

## 4　中间除数的支撑与小因子

仍用第 3 节的 $b,\kappa$。令 $1\le J\le L$，$z=N^\eta$，$1/L\le\eta\le\kappa$。考察平方自由 $m<N$，$P^-(m)>z$，且 $m$ 有除数落在 $[N^{b/2},N^{1-b/2}]$ 内某个对数长度至多 $4J$ 的区间。其 $\Lambda(N-m)$ 质量记为 $M$。写 $\omega$ 为不同质因子个数，
\[
 k_0=1/\log2,\quad s=k_0-1,\quad t=k_0/2,\quad
 \Delta=1-k_0+k_0\log k_0=0.08607\ldots .
\]
则
\[
 M\ll_b \frac{NS}{\eta L}\,\eta^\Delta\left(1+\frac{J}{\eta L}\right).\tag{14}
\]

先剔除 $n=N-m$ 为高次素数幂、素数不超过 $Y=N^\kappa$ 或素数整除 $N$ 的情形，其质量 $O(N^{1/2+o(1)}+YL)$ 可吸收。以下 $(m,N)=1$。给定 $(d,N)=1$，$d\le N^{1-b/2}$，对 $v\le N/d$ 且 $P^-(v)>z$，要求 $N-dv$ 为大于 $Y$ 的素数，并附权 $u^{\omega(v)}$，$u\in\{t,1\}$。由 (7)，计数至多
\[
 \ll_b \frac{N}{d}\frac{d}{\varphi(d)}\frac{S}{L^2\eta^u}.\tag{15}
\]
实质为 $p\le z$ 排除 $v=0$，$p\le Y,\ p\nmid d$ 排除 $v=N/d\bmod p$。对 $z<p\le Y$ 以独立概率 $1-u$ 再排除 0，期望幸存权支配 $u^{\omega(v)}$。基准乘积为
$\prod_{p\le Y}(1-1/p)\prod_{p\le z}(1-1/p)\prod_{z<p\le Y}(1-(1-u)/p)$。
两类不重合时实际因子不超过基准，$p\mid d$ 或 $p\mid N$ 至多各补一个 $(1-1/p)^{-1}$ 因子。这给出 (15)。同样仅筛 $v=0$ 给出对 $X'\ge N^{b/4}$ 的界
$\sum_{v\sim X',P^-(v)>z}u^{\omega(v)}\ll_b X'/(L\eta^u)$。

在 $\omega(m)\ge k_0\log(1/\eta)$ 时，对每个素因子独立以 $s/(1+s)$ 的概率选入除数 $d$。因 $\mathbf E\log d<0.31 L$，至少固定正比例的质量在 $d\le\sqrt N$，即
$(1+s)^{\omega(m)}\ll\sum_{d\mid m,d\le\sqrt N}s^{\omega(d)}$。
以 (15) 的 $u=1$ 情形求和并用
$\sum_{d\le N,P^-(d)>z}\mu^2(d)s^{\omega(d)}/\varphi(d)\le\prod_{z<p\le N}(1+s/(p-1))\ll\eta^{-s}$
即得 (14) 第一项。

在 $\omega(m)<k_0\log(1/\eta)$ 时，因 $m=dv$ 平方自由，权 $t^{\omega(d)}t^{\omega(v)}t^{-k_0\log(1/\eta)}$ 至少为 1。对 $v$ 应用 (15)，对每个 $d$ 倍区间应用
\[
 \sum_{d\sim D,P^-(d)>z}\frac{t^{\omega(d)}}{\varphi(d)}
 \ll_b\frac1{L\eta^t}.
\]
确实，展开 $d/\varphi(d)$，写 $d=h\ell$，用 $t^{\omega(d)}\le t^{\omega(\ell)}$。当 $h\le N^{b/5}$ 用无素数要求的单类筛估计 $\ell$，再求和 $\sum_h 1/(h\varphi(h))\ll1$。余下 $h$ 用平凡估计，尾和幂省。共有 $O(J)$ 个倍区间。因 $2-2t+k_0\log t=\Delta$，这给 (14) 第二项。

取 $J=1,\eta=1/L$，则 $z=e$，偶数 $m$ 的贡献仅来自 $n$ 为 2 的幂。(13) 与 (14) 经 Cauchy 给出 (2)，实际节省 $L^{-\Delta/2}(1+\log L)$。若需 $(q,N)=1$，缺少的项只来自底数整除 $N$ 的素数幂，按 $\tau(m)$ 估计。若改成共同 $y$ 的中心化偏差，可对 $\sum_{q\in I,(q,N)=1}\mu(q)/\varphi(q)$ 用 (11) 的卷积论证，取 $P(p)=1/(p-1)$ 且排除 $p\mid N$，得 $O_\epsilon(N^\epsilon Q^{-1/4})$。此处 $p=2$ 已排除。

**平滑中心带。** 固定 $b=2/5,\ \kappa=b/1000$。取充分小的 $\delta>0$，$3\delta<\kappa/2$，再让 $N$ 充分大。记 $c=L/2,\ H=\delta L,\ \eta=\delta^{1.01},\ z=N^\eta$。设 $F$ 支撑于 $[c-2H,c+2H]$，满足
\[
 |F|\ll H,\qquad |F'|\ll1,\qquad |F''|\ll H^{-1}.
\]
则对 $f(d)=F(\log d)$，
\[
 \sum_{m<N}\Lambda(N-m)|\mu(m)D_f(m)|
 \ll NS\delta^{1/200}+o_\delta(NS).\tag{16}
\]
常数仅依赖上述函数界的常数。对于 $P^-(m)>z$，(9)、(12)、(14) 及 Cauchy 给出归一化到 $NS$ 后的上界
\[
 \ll\left[\frac{\delta}{\eta}\eta^\Delta
 \left(1+\frac{\delta}{\eta}\right)\right]^{1/2}+o_\delta(1)
 \ll \delta^{.03}+o_\delta(1).
\]

对于 $p=P^-(m)\le z$，剔除 $(m,N)>1$ 的素数幂误差后，写 $m=pr$。因只考虑平方自由 $m$，有
$D_f(m)=D_{f_p}(r)$，其中 $f_p(d)=f(d)-f(pd)$。对数导数上界是 $O(\log p/H)$，支撑对数长度 $O(H)$。由 (9)、(12)，
\[
 \sum_{r<N/p}\Lambda(N-pr)|D_{f_p}(r)|^2
 \ll S\frac Np\frac{(\log p)^2}{H}+O(N^{1-b/25}).
\]
另由 (7)，筛去 $\ell<p$ 的 $r=0$ 类与 $\ell\le Y,\ \ell\ne p$ 的 $N-pr=0$ 类，得
$\sum_{r<N/p,P^-(r)\ge p}\Lambda(N-pr)\ll SN/(p\log p)$。
素数幂及小素数仍可平凡吸收。逐 $p$ 用 Cauchy 后，经分部求和
\[
 \sum_{p\le z}\frac1p\sqrt{\frac{\log p}{H}}\ll
 \sqrt{\frac{\log z}{H}}=\delta^{1/200}.
\]
由于 $\eta<\kappa$，二次矩的幂省误差经开方求和仍可吸收，故 (16) 成立。

同一小因子论证适用于 $F(t)=(t-c)u(t)$。此时 $F(t)-F(t+\log p)$ 在左边为常数 $-\log p$，导数仍支撑在宽 $O(H)$ 的中心带，(12) 不变。在 (8) 中任一除数小于 $\sqrt N N^{-\kappa}$ 时，改用逐对 CRT。为此只在二次型证明中把筛上限改为 $Y=N^{\kappa/20}$。含一个小除数的对数目至多 $N^{1-\kappa}$，直接按 CRT 总误差 $O(N^{1-\kappa+8\kappa/20}L^5)$。其余照旧。取 $\delta$ 更小使 $\eta<\kappa/100$，则误差开方后仍满足需要。因此 (3) 中 $U_\delta$ 可删 $P^-(m)\le z$，另付 (16) 同阶误差。

## 5　互补除数反向分割

设 $m>1$，$c'$ 为任意实数。恒等式
\[
 \mu^2(m)\Lambda(m)
 =\mu(m)\sum_{q\mid m}\mu(q)(\log q-c')
 =\mu^2(m)\sum_{d\mid m}\mu(d)(\log(m/d)-c')\tag{17}
\]
来自 $\sum_{d\mid m}\mu(d)=0$ 和 $\mu(m)\mu(q)=\mu^2(m)\mu(m/q)$。$m=1$ 时必须在右边补 $c'$。去掉左边 $\mu^2(m)$ 对 $R$ 仅产生 $O(N^{1/2+o(1)})$ 的高次素数幂误差。

先给一个对所有公共 $0\le y<N$ 一致的计算。固定 $0<\xi<1/4$，设 $w(t)$ 为两类函数之一。

* $w(t)=t1_{t>\log K}$，其中 $N^{1/2+\xi}\le K\le N^{1-\xi}$。
* $w(t)=(t-c)v(t)$，其中 $v(t)=u(L-t)$，$\delta=\xi$，取 $\xi$ 充分小。

下式中的 $c_\xi>0$ 只需存在，
\[
 \sum_{N-y\le m<N}\Lambda(N-m)\mu^2(m)
 \sum_{d\mid m}\mu(d)w(\log(m/d))=Sy+O_\xi(N^{1-c_\xi}).\tag{18}
\]

**证明。** 所有 $d\le D=N^{1/2-\xi}$。展开 $\mu^2(m)=\sum_{j^2\mid m}\mu(j)$，截于 $J=N^{\xi/4}$。尾部按 $\tau(m)$ 计重，总计 $O_\epsilon(N^{1+\epsilon}/J)$。保留部分对 $n=N-m$ 用模 $[d,j^2]$ 的 $N$ 类。非既约类仅有素数幂，逐模 $\Lambda$ 质量 $O(L^2)$。既约类用 (6) 分部求和，权的上界和总变差都是 $O(L)$。总误差 $\ll_\epsilon DJN^{1/2+\epsilon}$。对主项可将 $j$ 延至无穷，因为 $d$ 平方自由，
\[
 \sum_{d\le D,\ d\ {\rm sf}}\frac1{\varphi([d,j^2])}
 \ll_\epsilon (Nj)^\epsilon j^{-2}\sum_{d\le D}\frac{(d,j)}{d}
 \ll_\epsilon (Nj)^{2\epsilon}/j^2 .
\]
因此所需积分为
\[
 \int_{N-y}^N\sum_{d\ge1}\mu(d)W_N(d)\,w(\log(x/d))\,dx,\quad
 W_N(d)=\frac{1_{(d,N)=1}}{\varphi(d)}
 \prod_{p\nmid N}\left(1-\frac1{p(p-1)}\right)
 \prod_{p\mid d}\frac{(p-1)^2}{p^2-p-1}.
\]
这里对平方自由 $d$ 用了 $W_N(d)=1_{(d,N)=1}\sum_{(j,N)=1}\mu(j)/\varphi([d,j^2])$，按素因子相乘可核实。

令 $A_N=\prod_{p\nmid N}(1-1/(p(p-1)))$。系数 $\mu(d)W_N(d)/A_N$ 在 $p\nmid N$ 的局部一次项为 $-(p-1)/(p^2-p-1)=-1/p+O(p^{-2})$，其余正次数项为 0。按 (11) 证明中的卷积，其从 $d\ge T$ 起的尾和为 $O_\epsilon(N^\epsilon T^{-1/4})$，带 $\log d$ 时另乘 $O(1+\log(2T))$。其中 $\prod_{p\mid N}(1-p^{-3/4})^{-1}\ll_\epsilon N^\epsilon$ 由逐素数比较得出。故可在 $s=0$ 取值和求导，
\[
 \sum_d\mu(d)W_N(d)d^{-s}=\zeta(1+s)^{-1}G_N(s),\quad
 G_N(0)=S .
\]
对 $p\nmid N$，$G_N(0)$ 的局部因子为
$(1-1/(p(p-1)))(1-(p-1)/(p^2-p-1))/(1-1/p)=1-1/(p-1)^2$。
因此系数全和为 0，乘 $-\log d$ 后全和为 $S$。

在 $x\ge N^{1-\xi/2}$，两种 $w$ 对全部 $d\le N^{\xi/4}$ 都恰为各自的仿射表达式。用上述尾和及分部求和，可将 $w$ 延为完整仿射式，损失 $O_\xi(N^{-c_\xi})$，延拓式积分核恰为 $S$。其余短段用 $O(L^2)$ 的平凡界。取足够小的 $\epsilon$ 并缩小 $c_\xi$ 得 (18)。

**两个用途。**

1. 用 (17) 的 $c'=0$，把 $q\le K$ 留在扭曲侧，其余用 $d=m/q$，得
\[
 \sum_{n\le y}\Lambda(n)\Lambda(N-n)
 =Sy+\sum_{q\le K}\mu(q)\log q\,T_q(y)+O_\xi(N^{1-c_\xi}).\tag{19}
\]
严格不等式 $q>K$ 等价于 $n<N-Kd$，全程保留在普通素数进程侧。特别在 $y=N-1$，证明哥德巴赫只需控制端点的一个带符号组合，且 $q=1$ 系数为零。将两个 $K$ 对应的式子相减，即得整个超平方根区间内的带符号幂省。
2. 用 (17) 的 $c'=c$，切成 $u(t),v(t),1-u(t)-v(t)$。第一片是 $U_\delta$，第二片用 (18)，第三片取 $F(t)=(t-c)(1-u(t)-v(t))$ 用 (16)。$m=1$ 只补 $c\Lambda(N-1)$。这证明 (3)。若对一个充分小的固定 $\delta$ 有 $U_\delta=o(SN)$，即能推出 $R(N)\gg SN$，去掉高次素数幂即给两个素数。**此处没有证明该输入。**

## 6　超平方根区间可分组的幂省

还可使每组的符号及端点独立。固定 $0<\rho<\xi<1/4$，
$\beta=\min(\xi/4,(\xi-\rho)/2)$。任意 $r\le N^\rho$ 有
\[
 \sum_{a\bmod r}
 \max_{\substack{N^{1/2+\xi}\le U<V\le N^{1-\xi}\\0\le y<N}}
 \left|\sum_{\substack{U<q\le V\\ q\equiv a\bmod r\\(q,N)=1}}
 \mu(q)\left(T_q(y)-T_1(y)/\varphi(q)\right)\right|
 \ll_{\epsilon,\xi,\rho}N^{1-\beta+\epsilon}.\tag{20}
\]
这里每组内部仍须使用 $\mu(q)$ 系数。

**证明。** 先只看原始项。去掉 $(q,N)=1$ 的限制仅多出底数整除 $N$ 的素数幂，按 $\tau(m)$ 计。对每个 $a$ 先选好端点，换 $d=m/q$ 后得 $\mu^2(m)\mu(d)$。丢 $m<N^{1-2\beta}$，并将 $\mu^2(m)$ 截于 $j\le N^\beta$，总误差 $O_\epsilon(N^{1-\beta+\epsilon})$，因为每个 $(m,d)$ 只属于一个 $a$。现有
\[
 N^{\xi-2\beta}\le d\le N^{1/2-\xi},\quad
 m\equiv ad\bmod dr,\qquad j^2\mid m .
\]
对每个 $a,d,j$ 用 (6) 或非既约类的素数幂界，总误差
$\ll_\epsilon N^{1-\xi+\rho+\beta+\epsilon}$。若兼容且既约，主项是相应 $m$ 区间长度除以 $\varphi([dr,j^2])$。该长度为 $[N-y,N)\cap[N^{1-2\beta},N)\cap(Ud,Vd]$ 的长度，作为 $d$ 的函数总变差 $O(N)$。

分解平方自由 $d=bk$，$b\mid\operatorname{rad}(rj)$，$(k,rj)=1$。写 $H_b=[br,j^2]$，则 $[dr,j^2]=kH_b$。兼容条件为 $(br,j^2)\mid ab$，既约条件为 $(N,bkj)=1,\ (N-abk,r)=1$。将最后条件写为 $\sum_{s\mid r}\mu(s)1_{abk\equiv N\bmod s}$。因 $(k,r)=1$，每项对 $k$ 为空或只要求模 $s/(ab,s)$ 的一个既约类。对 $d\sim D$，由特征正交、(5) 以及 (11) 的卷积论证，任意子区间内的
$\sum\mu(k)/\varphi(k)$ 在这些限制下均为
$O_\epsilon(N^\epsilon (D/b)^{-1/2})$。具体地，用 $\mu(k)\chi(k)/k$ 作卷积基底，剔除 $Nrj$ 因子可用主特征提升，其余修正系数在 $1/2-\epsilon$ 次绝对矩可和，(5) 后分部求和。若 $D/b<1$，这个上界平凡成立。用区间长度的变差后每个 $a$ 的主项至多
\[
 \ll_\epsilon N^{1+\epsilon-(\xi-2\beta)/2}
 \sum_{j\le N^\beta}\sum_{b\mid\operatorname{rad}(rj)}
 \frac{\sqrt b}{\varphi(H_b)}.
\]
把 $j=j_1j_2$ 按素因子是否整除 $r$ 分开，相应 $b=b_1b_2$。有 $H_b\ge b_1 r j_2^2$，$\sum_{b_1\mid\operatorname{rad}(r)}b_1^{-1/2}\ll_\epsilon N^\epsilon$，$\sum_{b_2\mid\operatorname{rad}(j_2)}\sqrt{b_2}\ll_\epsilon j_2^{1/2+\epsilon}$。符合条件的 $j_1$ 个数为 $O_\epsilon(N^\epsilon)$，由 $\sum_{j_1}j_1^{-\epsilon}=\prod_{p\mid r}(1-p^{-\epsilon})^{-1}\ll_\epsilon r^\epsilon$ 并重选 $\epsilon$ 得到。因此双和 $\ll_\epsilon N^\epsilon/r$。求和 $a$ 即够。

中心项按 $g=(a,r)$ 分解 $q=gk$。仅平方自由且 $(g,N)=1$ 的 $g$ 可能有贡献，要求 $(k,gN)=1$ 及一个模 $r/g$ 的既约类。上述卷积估计给每类 $O_\epsilon(N^\epsilon U^{-1/2}\sqrt g/\varphi(g))$。乘 $|T_1(y)|\ll N$ 并相加，总计 $O_\epsilon(N^{3/4+\rho-\xi/2+\epsilon})$。因 $\rho<\xi<1/4$，此项亦在 (20) 内。所有 $N^\epsilon$ 损失可通过初始取更小指数合并。

**更大分组范围。** 上面的 $\xi$ 可拆为两端的独立参数。若
\[
 1/2<A_0<B_0<1,\qquad 0<\rho<2A_0-1,\qquad
 \beta=\tfrac14\min(1-B_0,\,2A_0-1-\rho),
\]
则 (20) 对 $N^{A_0}\le U<V\le N^{B_0}$ 也成立。这里补出所需的最大值均方。对 $h\le N^3$，
\[
 \sum_{a\bmod h}\max_{y\le N}
 \left|\sum_{n\le y,n\equiv a(h)}\Lambda(n)-
 \frac{1_{(a,h)=1}y}{\varphi(h)}\right|^2\ll_\epsilon N^{1+\epsilon}.\tag{21}
\]
非既约类总质量 $O(L^2)$。对既约类，以 (6) 证明中的 Perron 积分先移线，再把各特征积分组合。去掉残数以后，竖线 $\sigma=1/2+\epsilon'$ 上的向量为
\[
 \frac1{\varphi(h)}\sum_{\chi\bmod h}\overline{\chi(a)}
   (-L'/L)(\sigma+it,\chi).
\]
其 $\ell^2(a)$ 范数由正交及去极点估计至多 $O_{\epsilon'}(\log(2h(2+|t|)))$。先将每个分量的 $y^\sigma$ 用 $O(N^\sigma)$ 代替，再用积分三角不等式和 $1/|\sigma+it|$，故各类可取不同截点。截断高度取 $N^{10}$，水平边及截断误差逐类 $O(N^{-5})$，半整数和真实端点的主项差每类 $O(1/\varphi(h))$。这给 (21)。同理对任意 $1\le M\le N$ 及 $l,H'\le N^3$，
\[
 \sum_{a\bmod l}^{*}\max_{I\subset[M,2M]}
 \left|\sum_{\substack{k\in I,\ k\equiv a(l)\\(k,H')=1}}
 \frac{\mu(k)}{\varphi(k)}\right|^2
 \ll_\epsilon N^\epsilon/M .
\]
此处把 $\mu(k)k/\varphi(k)$ 的特征级数写为 $1/L(s,\chi\chi_{0,H'})$ 乘绝对收敛因子，局部修正为 $1+O(p^{-1-\sigma}/(1-p^{-\sigma}))$，用同一积分证明后再分部求和。

固定 $d,j$ 时，各相容的 $a$ 给出不同的 $n\bmod [dr,j^2]$，因为映射 $a\mapsto ad\bmod dr$ 单射。因此 (21) 与 Cauchy 将每个 $d,j$ 的总进程误差降到 $O_\epsilon(\sqrt{rN}N^\epsilon)$。全部误差至多 $N^{3/2-A_0+\rho/2+\beta+\epsilon}$。主项仅把 $D$ 下限换成常数倍 $N^{1-B_0-2\beta}$。中心项按 $g=(a,r)$ 分组，以第二个均方取 $l=r/g,\ H'=gN$，分倍区间求和得
$\ll_\epsilon N^{1+\epsilon}\sum_{g\mid r}\sqrt{(r/g)(g/N^{A_0})}/\varphi(g)\ll_\epsilon N^{1+\epsilon}\sqrt{r/N^{A_0}}$。
这里 $r<N^{A_0}$，所用的 $M$ 均可取至少 1。上述各界都满足所取 $\beta$。若想逐个 $q$ 单独取符号，单靠此法还需 $r$ 达到倍区间长度，即 $N^{A_0}$ 量级，超过目前允许的幂次。

## 7　完整对角最大值的均方

以下证明 (4)，允许每个 $N,q$ 各选独立的 $y$，不对剩余类取最大。

**局部积分。** 对 $J\le 3X$，$1\le T\le 10X$，模数 $\le X^3$ 的任意特征，写
$F(t)=\sum_{j\le J}\mu(j)\chi(j)e(tj/J)$。有
\[
 \int_{-T}^T(|F(t)|^2+|F'(t)|^2)\,dt
 \ll_\epsilon X^\epsilon JT.\tag{22}
\]
为说明该步没有逐点平方根加性和的假设，按 $j\sim M$ 分段，$M\le J$，最后一段允许截短。取光滑紧支撑 $\psi(x)$，在 $[1,2]$ 等于 1，支撑于 $(1/2,3)$。对 $a=0,1$，把 $\psi(x)(2\pi i Mx/J)^a e(tMx/J)$ 按 $\log x$ 做 Fourier 反演。频率 $v$ 处的离散和
$P_M(v)=\sum_{j\sim M,j\le J}\mu(j)\chi(j)(j/M)^{iv}$，
在 $|v|\le X^3$ 上由 (5) 为 $O_\epsilon(X^\epsilon\sqrt M)$。取 $V=X^{\epsilon'}(1+TM/J)$，$\epsilon'$ 很小。对 $|v|>V$，相位关于 $\log x$ 的导数绝对值 $\gg |v|$，高阶导数为 $O(TM/J)$，反复分部积分给 $O_k(|v|^{-k})$，故用 $|P_M|\le2M$ 即可舍去。对低频，若 $TM/J\ge1$，先将 $1_{|v|\le V}P_M(v)$ 逆变换到 $\log x$，再对 $tM/J$ 用实线 Plancherel。因 $x$ 支撑固定且远离 0，得到
\[
 \ll (J/M)\int_{-V}^V|P_M(v)|^2\,dv\ll X^{O(\epsilon')}MT
\]
（(5) 也取 $\epsilon'$）。若 $TM/J<1$，直接对短频带用 Cauchy 或对原和用 (5) 后分部求和，得同一结论。合并各段并重取 $\epsilon'$ 得 (22)。

**有理逼近和采样。** 对 $1/2\le R\le X,\ 1\le J\le\min(3X,2X/R)$，任意 $\alpha$，
\[
 \sum_{q\sim R}\left|\sum_{j\le J}\mu(j)e(q\alpha j)\right|^2
 \ll_\epsilon X^\epsilon J(R+\sqrt X).\tag{23}
\]
用抽屉原理取 $\alpha=a/r+\lambda$，$(a,r)=1,\ r\le\sqrt X,\ |\lambda|\le 2/(r\sqrt X)$。令
$G_b(t)=\sum_{j\le J}\mu(j)e(abj/r+tj/J)$。
按 $q\equiv b\bmod r$，取样点为 $t=q\lambda J$。每个单位长区间至多有
$O(1+\min(R/r,1/(r|\lambda|J)))$ 个点，$\lambda=0$ 时第二个数取无穷。取 $T=1+2R|\lambda|J$。用 $|G_b(t)|^2\ll\int_{t-1}^{t+1}(|G_b|^2+|G_b'|^2)$，只需对所有 $b$ 的积分求和。

由加法正交，按 $h=(j,r)$ 分组，再用乘法特征正交，
\[
 \sum_{b\bmod r}|G_b(t)|^2
 =r\sum_{h\mid r}\frac{\mu^2(h)}{\varphi(r/h)}
 \sum_{\chi\bmod r/h}
 \left|\sum_{\ell\le J/h}
 \mu(\ell)\chi(\ell)1_{(\ell,h)=1}e(t\ell/(J/h))\right|^2 .
\]
导数有同式，内层是提升到模 $r$ 的特征。由 (22) 积分总计 $\ll_\epsilon rJTX^\epsilon$。因
$rT(1+\min(R/r,1/(r|\lambda|J)))\ll r+R+rR|\lambda|J\ll R+\sqrt X$
即得 (23)。

对 $q\sim R$ 设 $K=\lfloor 2X/R\rfloor$，
$B_q(\alpha)=\sum_{k\le K}\mu(qk)e(qk\alpha)$。恒等式
$\mu(qk)=\mu(q)\sum_{d\ell=k,\ d\mid q^\infty}\mu(\ell)$
中的 $d\mid q^\infty$ 表示素因子均整除 $q$。这来自 Euler 因子，非平方自由 $q$ 时两边均为 0。每个 $q$ 的 $d$ 数为 $O_\epsilon(X^\epsilon)$，理由同第 6 节的 $j_1$。对 $d$ 用 Cauchy，在平方后丢掉限制 $d\mid q^\infty$，再对每个 $d$ 用 (23) 的 $J=K/d,\alpha'=d\alpha$。故
\[
 \sup_\alpha\sum_{q\sim R}|B_q(\alpha)|^2
 \ll_\epsilon X^\epsilon (X/R)(R+\sqrt X).\tag{24}
\]

**恢复独立截断。** 对 $n\le2X$ 二进分区，记 $A_I(\alpha)=\sum_{n\in I}\Lambda(n)e(n\alpha)$，区间外可补零。每个前缀每层至多一个区间。$A_IB_q$ 的第 $N$ 个 Fourier 系数恰为相应的反射和，因为 $N\le2X$ 已自动限制 $qk=N-n$。故 Cauchy、Parseval、(24) 和同层区间不交给出
\[
 \sum_{X<N\le2X}\sum_{q\sim R}\max_{y<N}|T_q(y)|^2
 \ll_\epsilon X^{2+\epsilon}(R+\sqrt X)/R.
\]
这里取 $\sum_{n\le2X}\Lambda(n)^2\ll X\log^2(2X)$ 即够。单独的 $q=1$ 取 $R=1/2,\ K=J=\lfloor2X\rfloor$ 直接用 (23)。再用 Cauchy 对 $q$ 求绝对和，合并倍区间，并用 $\sum1/\varphi(q)\ll\log(2Q)$ 处理中心项，得到 (4)。取 $Q=\lceil(2X)^\vartheta\rceil$ 用平方和计数得第 1 节的例外集。证明对一般系数也只用了 $\Lambda$ 的二次范数，此处没有用到素数的刚性。

## 8　逐点保留绝对值的短除数部分

这是另一条直接攻 (1) 的分解，不用 (3) 或 (4)。任取 $D,H_0\le N$，$|b_d|\le1$，$F(n)=\sum_{d\le D,d\mid n}b_d$，有
\[
 \sum_{q\le H_0,(q,N)=1}\max_{y<N}
 \left|\sum_{\substack{n\le y\\q\mid N-n}}\mu(N-n)F(n)\right|
 \ll_\epsilon N^{1/2+\epsilon}(D+\sqrt{H_0}).\tag{25}
\]
系数可依赖 $N$，不依赖 $q$。对 $\log n$ 的额外权用分部求和即可。

取 $q\sim Q$，包含 $q=1$ 时用 $Q=1/2$。按模数选好端点和绝对值为 1 的对偶系数 $a_q$。写 $m=qk$，$K=N/Q$。对 $d$ 置 $g=(d,N)$，$d=ge$，则 $(N/g,e)=1$。若 $d\mid n$，必有 $k=gu$，且 $qu\equiv N/g\bmod e$。用
\[
 \mu(qgu)=\mu(q)\mu(g)\mu(u)1_{(u,g)=1}
 \sum_{c\mid q,\ c\mid u}\mu(c)
\]
（因 $(q,g)=1$）。写 $q=cv,\ u=cw$，则
\[
 c^2vw\equiv N/g\bmod e,\quad
 v\sim Q/c,\quad w\le K/(gc),\quad (w,cg)=1,\quad (cv,N)=1.
\]
剩余的 $w$ 权为 $\mu(w)$，还有由 $1\le N-c^2gvw\le y_{cv}$ 给出的一个区间。用半整数截点的 Perron 公式去掉这个随 $v$ 变化的区间。具体对每个前缀 $w\le W_v$，取 $z_v=\lfloor W_v\rfloor+1/2$，先截到公共范围，零长度的前缀直接取零。插入
$\int_{\sigma-iT}^{\sigma+iT}(z_v/w)^s ds/(2\pi i s)$，$\sigma=1/\log N,\ T=N^{10}$。核误差逐项 $O(N/T)$，总误差可忽略。$z_v^\sigma\ll1$，积分绝对权 $O(L)$。故固定积分参数后 $v$ 权有界，$w$ 权另乘 $w^{-\sigma-it}$。

模 $e$ 作乘法特征正交，因 $(c,e)=1$，按原始导子 $r\sim R$ 写 $e=hr$。固定 $c,g,h$ 时，提升造成 $v$ 侧附加 $(v,h)=1$，$w$ 侧附加 $(w,h)=1$，其余 $v$ 系数 $z_v'$ 与 $r$ 无关。$w$ 和由 (5) 与分部求和给
$\ll_\epsilon N^\epsilon\sqrt{K/(gc)}$，所用模数为多项式大小。$v$ 和用
\[
 \sum_{r\sim R}\ \sum_{\chi\bmod r}^{*}
 \left|\sum_{v\le V}z'_v\chi(v)\right|^2
 \ll (R^2+V)\sum_{v\le V}|z'_v|^2,
\]
其中星号指原始特征。简证如下。原始 Gauss 和的 Fourier 展开把左边按每个 $r$ 控制为 $\sum_{(a,r)=1}|P(a/r)|^2$，$P(t)=\sum z'_v e(vt)$。这里原始特征的加性变换在非单位处为零，因为存在模 $r$ 单位 $u\equiv1\bmod r/(v,r)$ 且 $\chi(u)\ne1$，否则会降导子。单位处的模长由 Parseval 为 $\sqrt r$。再用特征正交即得前述控制。所有既约数间距至少 $1/(4R^2)$，在不交短弧上以 $|P|^2$ 平均值加 $\int 2|PP'|$ 控制点值，最后用 Parseval。模 1 可单独用 Cauchy。

用 $1/\varphi(e)\ll_\epsilon N^\epsilon/(hR)$，对 $O(R^2)$ 个特征用 Cauchy，再用此大筛，代价至多
\[
 \ll_\epsilon \frac{N^\epsilon}{hR}\sqrt{\frac{K}{gc}}\,
 R\sqrt{(R^2+Q/c)Q/c}
 \ll_\epsilon\frac{N^{1/2+\epsilon}}{hc\sqrt g}(R+\sqrt{Q/c}).
\]
对 $R\le D$ 各倍区间、$c,h$ 的调和和、$g\mid N$ 和 $Q$ 求和，即得 (25)。

**第一条余项。** 取 $U=V=N^{1/5}$，星号表示 Dirichlet 卷积。把 $\mu*1$ 和 $\Lambda*1=\log$ 展开即有
\[
 \Lambda=\Lambda_{\le V}+\mu_{\le U}*\log
 -\mu_{\le U}*\Lambda_{\le V}*1+\mu_{>U}*\Lambda_{>V}*1.\tag{26}
\]
第一项在全部 $q$ 上按 $\tau(N-n)$ 计重。中间两项用 (25)，因为 $UV=N^{2/5}$，卷积系数至多 $O_\epsilon(N^\epsilon)$。对每个固定 $\vartheta<1$，前三项合计
$O_\epsilon(N^{9/10+\epsilon}+N^{(1+\vartheta)/2+\epsilon})$。于是 (1) 对固定 $1/2<\vartheta<1$ 与下式的全对数幂族等价，
\[
 \sum_{q\le N^\vartheta,(q,N)=1}\max_{y<N}
 \left|\sum_{\substack{d>U,\ \ell>V,\ j\ge1\\
 d\ell j\le y,\ q\mid N-d\ell j}}
 \mu(d)\Lambda(\ell)\mu(N-d\ell j)\right|
 \ll_{A,\vartheta} N L^{-A}.\tag{27}
\]
**断点为 (27)。** 在 (25) 中，$d\mid n$ 之后余变量无权，完全变成一个同余条件。此性质不随任意完全积性扭曲保留。(26) 还使用了通常的无权 $\log n$。在 (27) 中未经控制的 $\Lambda(\ell)$ 无法按同一同余条件消去。用 (26) 倒代，(25) 加原始 $\Lambda$ 的平凡计数给 (27) 左侧 $O(NL^2)$，用 (7) 对每个 $(q,N)=1$ 的进程筛去小素数还可得 $O_\vartheta(NL)$。具体取筛上限 $N^{(1-\vartheta)/100}$，模 $q$ 的变量长 $O(N/q)$，每个不整除 $q$ 的筛素数排除一类，得 $\Lambda$ 质量 $\ll_\vartheta N/\varphi(q)$。高次素数幂和小素数先在所有 $q$ 上按 $\tau(N-n)$ 计重，仍幂省。故这里距离要求为每个 $A$ 差 $L^{A+1}$ 的因子，连 $q=1$ 分量的任意对数幂节省也未推出。

## 9　有限核验与边界说明

在工作目录用 D:/anaconda/python.exe -B F2_checks.py 做了有限检查。包括 $m\le2048$ 的除数恒等式及 (26)，500 组确定种子下的端点分割和光滑分割，15000 次 CRT 抽样中保留的平方自由 $d$，以及 Moya 命题 4.2 的 $N=10,\alpha=2$。全部通过。小规模光滑测试取 $H=0.08\log N$ 只为覆盖非空过渡区，未用于估计渐近常数。

* (2)、(19)、(20) 都保留了指定的外部符号。对 (2) 不能用系数任意的区间内绝对和代替有符号和。若所有 $a_q$ 可独立选择，(8) 中基于 $\mu(a)$ 的步骤就可能失去消去。
* (3) 证明平方根附近对该特定投影的贡献可任意缩小。控制 (3) 中的剩余端点和仍会触及二元哥德巴赫的核心，不能把该归约当作解答。$P^-(m)>N^{\delta^{1.01}}$ 的剩余限制包含素数 $m$。
* (4) 给出的例外集上界在 $Q=X^{1/2+\epsilon_0}$ 为 $X^{1/2+\epsilon_0+o(1)}$ 量级，无法排除单个例外。
* 作为对照，已查看 [Cantarini v2](https://arxiv.org/pdf/2607.09110) 引言和 [Aquila, Hexagon 2612.00985v1](https://hexagonmath.org/pdf/2612.00985v1) Theorem A。前者的主要显式公式需要额外零点条件并涉及加法参数的带符号平均。后者明列额外行列式条件。也查看了 [Aquila, Hexagon 2611.01251v1](https://hexagonmath.org/pdf/2611.01251v1) 第 25 页关于低于平方根的条件方案，未打开该文引用的配套研究笔记。上述预印本结论均未当作输入。Huang–Li 使用 arXiv v2，Moya 使用 Zenodo 记录及与记录 MD5 相符的 17 页 PDF，并未核读 Springer 排版版。
