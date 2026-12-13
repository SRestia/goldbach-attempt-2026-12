# 平衡块与反射二点问题

## 1　精确的加权反射式

沿用 [F2_R4.md (P1)](F2_R4.md)，记 $n=d\ell,\ m=N-n=qk$。定义
\[
 A_I(n)=\sum_{\substack{\ell\mid n\\\ell,n/\ell\in I}}\Lambda(\ell),\qquad
 D_\varepsilon(m)=\sum_{\substack{q\mid m\\q\in{\cal Q}}}\varepsilon_q .
\]
对 $q\in{\cal Q}$，有 $\mu(q)\mu(m)=1_{(q,k)=1}\mu(k)$。若 $\ell$ 为素数，$\ell\nmid d$，则 $\mu(d)=-\mu(n)$，包含 $d$ 非平方自由时。例外的 $\ell=d$ 以及真素数幂 $\ell$，原权及新权的总费用均 $\ll N^{3/4+o(1)}$，因为 $d$ 有 $O(H)$ 种，真素数幂 $O(H^{1/2+o(1)})$ 种，模数选择数至多 $\tau(N-d\ell)$。故局部目标等价于
\[
 \boxed{\displaystyle
 \sup_{\substack{0\le y<N\\|\varepsilon_q|\le1}}
 \left|\sum_{\substack{n\le y\\(n,N)=1}}\mu(n)\mu(N-n) A_I(n)D_\varepsilon(N-n)\right|
 \ll_A NL^{-A}.}
 \tag{R}
\]
这里是公共端点。为回到逐模端点，可将 $y$ 取间距 $N/L^{A+10}$ 的网格，每 $q$ 边界含 $O(1+H/L^{A+10})$ 个 $k$，权不超过 $L$。对全部网格点使用更高精度，代价足够。相位里吸收 $-\mu(q)$。若直接使用各自 $y_q$，则 $D_\varepsilon$ 中每项再乘 $1_{m\ge N-\lfloor y_q\rfloor}$ 即可。

所以能给的双向归约是**带两侧除数权、任意逐模对偶符号和全对数幂的反射二点 Möbius 相关**。取无权的反射二点和会同时丢掉 $A_I$ 的素数因子选择以及 $D_\varepsilon$ 的逐模任意性。

[Li、Liu、Luo、Song，2026-12-11 公开稿](https://hexagonmath.org/pdf/2612.01196v1) 第 1–2 页报告了题给 GRH 下普通 Corrádi–Kátai 反射式的形式化工作，偶数目标的 Möbius 与 Liouville 无权版本给 $O_\epsilon(NL^{-1+\epsilon})$。这里只核读其报告内容，未运行 Lean 仓库，也未作为已发表定理使用。[Tao 的对数平均 Chowla 论文](https://arxiv.org/abs/1509.05422) 摘要与 [Hughes 公开稿](https://arxiv.org/pdf/2612.15815) 第 1 页中的固定仿射形式也有不同的量词。本文未得到 (R) 与普通无权猜想的双向等价。下面给出一项具体的信息差异检验。

## 2　固定区间内的同号子集下界

令 $R_0$ 是充分大的尺度。让 $q,d,\ell$ 位于 $[.774R_0,.776R_0]$，$k$ 位于 $[.514R_0,.516R_0]$。取 $q,d$ 互素、奇、平方自由，$\ell,k$ 为素数，$\ell\notin\{d,q\}$。于是 $N=d\ell+qk$ 为偶数，$N/R_0^2$ 介于 $.774(.774+.514)$ 与 $.776(.776+.516)$，因此 $q,d,\ell\in I(N)$，$k\in J(N)$。又 $2k>\max I(N)$ 且 $k<\min I(N)$。故 $(d\ell,qk)=1$，两乘积均平方自由。特别是给定 $m=qk$ 后，**$I(N)$ 内的除数只有 $q$**，因为 $k$ 不能整除其中任何整数，所以这些除数均整除 $q$，而区间比小于 2。

上述 $q,d$ 对有 $\gg R_0^2$ 个。在有限个奇素数上排除 $p^2\mid q$、$p^2\mid d$、$p\mid(q,d)$，局部密度 $\ge1-3/p^2$，再用 CRT。对 $p>U$，每个平方条件总费用 $O(R_0\sum_{U<p\le\sqrt{R_0}}(R_0/p^2+1))$，公因子条件的费用 $O(\sum_{U<p\le R_0}(R_0/p+1)^2)$，取 $U$ 大后均可吸收。由素数定理，$\Lambda(\ell)$ 加权四元组总量 $\gg R_0^4/\log R_0$。故存在无穷多个偶数 $N$，上述互不相交的反射对 $(n,m)$ 上
\[
 \sum A_I(n)\gg N/L .
 \tag{R1'}
\]
同一个 $n$ 的不同 $\ell$ 已包含在 $A_I(n)$。这个下界未指定 $\mu(d)$。若另令 $d$ 为素数，排除等号即可，由同法有无穷多 $N$ 的子集权 $\gg N/L^2$，且每个 $q$ 下 $\mu(d)\mu(k)=1$。若把 $k$ 改为 $k=p p'$，固定所举区间，取 $R_0^{.10}<p\le R_0^{.20}$，$p'$ 由 $k$ 区间决定。素数定理及 Mertens 和给 $\gg R_0/\log R_0$ 个这样的 $k$，排除 $p,p'\mid q$ 中任一种仍保留正比例的 $q$，并令 $d,\ell$ 为不同大素数且不等于 $q$。这时 $\mu(d)\mu(k)=-1$。同样有无穷多 $N$ 的逐模同号子集权 $\gg N/L^2$。后一情形不需要 $q$ 在 $m$ 的除数中唯一。这两条都不否定固定 $k$ 类型、允许全部 $d$ 时的带符号消去。

## 3　无权信息不足的一个严格模型

存在**同一条**实序列 $f$，$|f(n)|=\mu^2(n)$，对任何固定 $C>0$、所有充分大 $X$，所有 $I'\subset [1,X]$ 的整数区间、模数 $\le X^C$ 的 Dirichlet 特征及 $|t|\le X^C$，有
\[
 \left|\sum_{n\in I'}f(n)\chi(n)n^{it}\right|
 \ll_C \sqrt{\# I'}\log X .
\]
同时对每个充分大整数 $N$，任意区间及任意单个剩余类（也允许模 1）有
\[
 \left|\sum_{\substack{n\in I',\,0<n<N\\ n\equiv a\bmod r}} f(n)f(N-n)\right|
 \ll N^{3/4}\log N .
\]
但 (R) 中只将 $\mu(n)\mu(N-n)$ 换成 $f(n)f(N-n)$ 后，在无穷多个偶数 $N$ 上左端 $\gg N/L$。这仅反驳从上述单变量特征界、平方自由支撑、普通反射界直接推出 (R) 的一般序列推理。$f$ 没有被要求满足 Möbius 的乘法性，不能用来反驳真实的 (R)。

**构造。** 从 (R1') 取子列 $N_j$，使 $N_{j+1}>100N_j$。各 $j$ 的入选互补对在整数轴上两两不交，称为指定对；同一 $j$ 内 $n>N_j/2>m$ 也确保无重复。每个 $j,q$ 取独立公平符号 $\sigma_{j,q}$。对每个指定对用一个独立公平符号 $\xi_{\{n,m\}}$ 赋值
\[
 f(n)=\xi_{\{n,m\}},\qquad f(m)=\sigma_{j,q}\xi_{\{n,m\}} .
\]
对其余整数用独立 $\xi_n$ 令 $f(n)=\mu^2(n)\xi_n$。所有 $\xi$ 及 $\sigma$ 彼此独立。

**集中界的简证。** 对独立符号的实函数，若改变第 $i$ 个符号只改变函数值至多 $c_i$，依次揭示符号的条件期望增量是条件对称的 $\pm a_i$，$|a_i|\le c_i/2$。由 $\cosh x\le\exp(x^2/2)$ 与 Markov 得偏离期望 $u$ 的概率至多 $2\exp(-2u^2/\sum c_i^2)$。复数分实虚部。

固定全部 $\sigma$ 后，单变量和期望为 0，每个 $\xi$ 至多影响两个点，故 $\sum c_i^2\ll\#I'$。按二进 $X$，$t$ 网格距 $X^{-3}$，取全部区间、特征和网格点仍只有多项式个事件，失败概率可求和。网格间误差至多 $X^{-2}\log X$。对全体整数 $C$ 取可数交即可。反射和中，除指定对且 $N=N_j$ 的项、以及 $2n=N$ 的一个对角项之外，条件期望均为零。每个 $\xi$ 至多影响 4 项，故相应总偏差一致 $\ll\sqrt N\log N$。对 $N=N_j$ 的指定项，恢复 $\sigma$ 的随机性，每个 $q$ 的重复次数至多 $O(H)$，总项数 $O(N)$，平方影响和 $\ll N^{3/2}$，得 $O(N^{3/4}\log N)$。对所有区间与剩余类用同样的并集界（$r>N$ 至多一个点）。

最后取 $N=N_j,\ y=N-1,\varepsilon_q=\sigma_{j,q}$。由 $q$ 唯一，指定对在 (R) 中的总贡献至少为 (R1')；对调 $n,m$ 后小者在 $A_I$ 的支撑外。其它项仍条件中心化，因 $A_I(n)\le L$，$|D_\varepsilon(m)|\le\tau(m)$，平方影响和 $\ll L^2\sum_{m\le N}\tau(m)^2\ll NL^5$。因此这些项几乎必然在所有足够大 $j$ 上为 $O(\sqrt N L^4)$，不能抵消 (R1')。所有结论同时成立的概率为 1，证毕。

## 4　素数 $k$ 的真实远距离绝对值下界，对每个 $N$ 成立

本节将 §2 的一种下界换成逐个 $N$ 的版本。保留 $d$ 为一般平方自由数，先合并同一个 $q,k$ 上的所有 $\ell$。用能量稿的 $C=C_{N-1}$，令 $\pi_N=\varphi(N)/N$。有
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{p\in J,\ p\ {\rm prime}} |C(qp)|
 \gg \frac{N\pi_N}{L},\qquad
 \sum_{q\in\mathcal Q}\sum_{\substack{p_1,p_2\in J\ {\rm prime}\\
                 |p_1-p_2|> H/L^8}}
 |C(qp_1) C(qp_2)|\gg \frac{H^3\pi_N^2}{L^2}.}
 \tag{R2'}
\]
这与已证的有符号真平方上界 $H^3L^{-3+\epsilon}$ 有明确的对数差。下文使用实际素数指示、整数 CRT 和经典 Weil 界。它不假设有符号的相关消去。

### 4.1　素数逆元和的一个初等幂省

令 $\ell\asymp H$ 为素数，$K_0=[.514H,.516H]$，$\ell\in[.774H,.776H]$。对 $A=H^{o(1)}$，任意模 $A$ 单位类 $a$、$\ell\nmid b$，一致有
\[
 \sum_{\substack{p\in K_0\ {\rm prime}\\p\equiv a\bmod A}}
 e(b\bar p/\ell)\ll H^{1-.01}.
 \tag{R3'}
\]
给出推导。短变量 $m\asymp M$，$H^{.2}/2\le M\ll\sqrt H$。其逆元加法能量
\[
 \#\{\bar m_1+\bar m_2\equiv\bar m_3+\bar m_4\bmod\ell\}
 \ll M^{5/2} H^{o(1)} .
\]
固定一对逆元和 $z$，$z=0$ 不可能，因 $m_i+m_j<\ell$。将 $xy\equiv z^{-1}(x+y)\bmod\ell$ 乘上 $1\le v\le B=\lfloor\sqrt{\ell/M}\rfloor$ 令 $u\equiv v z^{-1}\bmod\ell,\ |u|\ll\ell/B$，由抽屉原理可取。于是 $vxy-u(x+y)=j\ell$，$j$ 至多 $O(1+BM^2/\ell+M/B)\ll\sqrt M$ 种。每个
$(vx-u)(vy-u)=u^2+jv\ell$ 右侧模 $\ell$ 非零，故只有 $H^{o(1)}$ 对。乘上第一对的 $O(M^2)$ 即得。

用 Vaughan 恒等式，截点均为 $H^{.2}$，从
$\Lambda=\mu_{\le U}*\log-\mu_{\le U}*1*\Lambda_{\le U}+\Lambda_{\le U}+\mu_{>U}*1*\Lambda_{>U}$
直接展开。前两项固定长度至多 $H^{.4}$ 的乘子，余下连续变量在一个模 $A$ 的类内。沿该等差数列作模 $\ell$ 的 Fourier 完成，步长可逆，任一频率为完整 Kloosterman 和乘单位相位，绝对值 $\ll\sqrt\ell$（[Maynard III Lemma 10.4](https://arxiv.org/pdf/2006.08250) 中 Weil 界），区间完成及 $\log$ 权仅付对数。总费 $\ll H^{.9+o(1)}$。第三项无支撑。最后将 $\mu_{>U}$ 独立，合并 $1*\Lambda_{>U}$，得到 $m\asymp M,n\asymp D,MD\asymp H$，令 $M\le D$。模 $A$ 条件可先按两个单位类分开。乘积端点用半整数 Perron 分离，只在两变量引入复幂，绝对积分代价 $O(L)$。取截高 $H^{20}$，总误差可忽略。对固定分离参数，权 $\ll H^{o(1)}$，由 Hölder 和 $\bar n$ 模 $\ell$ 各异，
\[
 \left|\sum_{m,n}\alpha_m\beta_n e(b\bar m\bar n/\ell)\right|^4
 \ll H^{o(1)} D^3\sum_{w\bmod\ell}
       \left|\sum_m\alpha_m e(w\bar m/\ell)\right|^4
 \ll H^{o(1)} D^3\ell M^{5/2}.
\]
与 $(MD)^4$ 比至多 $H^{o(1)}M^{-1/2}$。这里 $m,n<\ell$ 可预先实施。所有 $A$ 类、倍段、Perron 费用均 $H^{o(1)}$，去真素数幂并部分求和即可得 (R3')，对子区间同样成立。

### 4.2　实际计数

取 $q,\ell\in I_0=[.774H,.776H]$，$\ell\nmid N$ 为素数，$p\in K_0$ 为素数且 $p\nmid N$。此时 $d=(N-qp)/\ell$ 若为整数必在 $I$。固定 $\ell$，对任意 $A=H^{o(1)}$，$p\equiv a\bmod A$、$q\equiv c\bmod A$ 的对数加上
$q\equiv N\bar p\bmod\ell$ 后为
\[
 \frac{\#\{q\in I_0:q\equiv c\bmod A\}}{\ell}
 \#\{p\in K_0\text{ 合格}:p\equiv a\bmod A\}
 +O(H^{1-.009}).
\]
这是按模 $\ell$ 作加法正交，在非零频上用 (R3')，$q$ 端的归一化 Fourier 一范数 $O(L)$，删去整除 $N$ 的少数 $p$ 也已吸收。$a$ 非单位时无素数。任意 $H^{o(1)}$ 次此类求和可吸收误差。

令 $U=(\log L)^3,\ W=\prod_{r\le U,\,r\nmid N}r^2$，此处 $r$ 为素数。对固定 $p\bmod W$，在每个 $r^2$ 上禁 $q=0$ 和 $q=N\bar p$ 两类，分别防止 $r^2\mid q,d$。再用 $u\mid N$ 的容斥实施 $(q,N)=1$，先限 $u\le G=\exp((\log L)^3)$。用上式取 $A=Wu$，按 $p$ 的每个单位类先数允许的 $q$ 类。该比例与 $p$ 无关，故无需素数在模 $A$ 的各类等分布。由 CRT、取整及 (M2) 的 Rankin 尾，主项求和后为
\[
 \sum_{\ell\in I_0\ {\rm 合格}}\frac{|I_0|_{\mathbb R}}{\ell}
 \#\{p\in K_0\ {\rm 合格}\}\,
 \left(\pi_N\prod_{r\le U,r\nmid N}(1-2/r^2)+O_*(1)\right)
 \gg N\pi_N/L^2.
\]
真实 $u>G$ 的反演尾，按 $q,p$ 计，$\ell\mid N-qp$ 只有至多两个选择，故代价 $\ll N\sum_{u\mid N,u>G}1/u=O_*(N)$。$O_*$ 在本节表示任意对数负幂。

对 $U<r\le L^4,\ r\nmid N$，去掉 $r^2\mid d$ 或 $r^2\mid q$ 的点可用上式取 $A=r^2$，放弃所有其它筛条件。每个 $p$ 只有两个禁类，故合计至多 $O(N/(UL^2)+H^{2-.008})=o(N\pi_N/L^2)$。对 $r>L^4$，若 $r^2\mid q$，按 $q,p$ 计，若 $r^2\mid d$，按 $d,\ell$ 计。两种情况下余下的大素数都是给定整数的除数，至多两个选择，费用 $O(N/L^5)$。整除 $N$ 的素数已自动避开。再删去 $d=\ell$ 的 $O(H)$ 项。此时 $n=d\ell$ 平方自由，合并后所有 $\mu(d)$ 同号，$\Lambda(\ell)\gg L$，从而 (R2') 第一式成立。第二式用第一式在 $q$ 上 Cauchy，删去近对的费用 $\ll H^2(1+H/L^8)L^2$，足够。相同方法还可在合并前删 $d$ 或 $\ell$ 的近对，见主稿 §2。

在真实平方上设 $n_i=N-qp_i$，$p_i$ 为不同素数。可另删 $(n_1,n_2)>L^B$，误差 $O(H^3 L^{5-B})$。这是因为 $r\mid(n_1,n_2)$ 时 $r\mid p_1-p_2$，固定 $q,p_1$ 后每个这样的 $r$ 只有 $O(H/r)$ 个 $p_2$；而 $\sum_{q,p_1}\tau(N-qp_1)\le\sum_{m<N}\tau(m)\tau(N-m)\ll NL^3$。这是同一对两份 $N-qp$ 的联合限制。

### 4.3　两个素数的乘积，以及逐模奇偶平衡的推论

上一节 $p<q<2p$ 保证 $(q,p)=1$。又 $\pi_N\gg1/\log L$，故 $1/U=o(\pi_N)$，近对误差也是 $o(H^3\pi_N^2/L^2)$。

(R2') 的两式对 $p$ 换成 $k\in J,\ \Omega(k)=2,\ \mu^2(k)=1,\ (k,qN)=1$ 仍成立。为证下界，可只用 $k\in K_0$ 且 $k=ab$，$H^{.1}<a\le H^{.2}$，$a,b$ 为不同素数，$(k,N)=1$。此类 $k$ 的个数 $\gg H/L$，由素数定理与素数的 $\sum_{H^{.1}<a\le H^{.2}}1/a\sim\log 2$，去掉整除 $N$ 的素数也不改变此结论。

在 (R3') 左边换成对这些 $k$ 求和，仍得 $O(H^{1-.009})$。直接对 $a,b$ 用同一个逆元能量及 Hölder 估计，$M\ge H^{.1}/2$，四次方相对费用 $\ll H^{-.05+o(1)}$。模 $A$ 的类限制和乘积区间仍可分开，$(k,N)=1$ 可分别实施。§4.2 取得的全部幂余量可把 $.009,.008$ 分别改为 $.008,.007$。对固定 $d,\ell$，候选 $k$ 的数目仍为 $O(1)$，因为 $N-d\ell$ 中 $>H^{.1}$ 的素因子不超过 20 个。$q$ 与 $k$ 有公共素因子的额外费用按 $q,k$ 计，至多 $O(H^2/H^{.1})$，因每个 $k$ 只有两个素因子且均 $>H^{.1}$。以上补足所有改动，近对按 $|k_1-k_2|$ 删除即可。

对 $j=1,2$，在整块上按 $q$ 定义
\[
 A_q^\pm=\sum_{\substack{k\in J,\ (k,qN)=1,\ \Omega(k)=j\\
                \pm\mu(k) C(qk)>0}}|\mu(k) C(qk)|,\qquad
 T_q=A_q^++A_q^- .
\]
$\sum T_q\gg N\pi_N/L$，而主稿 (P6) 说明
\[
 \frac{\sum_q|A_q^+-A_q^-|}{\sum_q T_q}
 \ll_\epsilon L^{-1/2+\epsilon},\qquad
 \frac{\sum_q(A_q^+-A_q^-)^2}{\sum_q T_q^2}
 \ll_\epsilon L^{-1+\epsilon}.
 \tag{R4'}
\]
这里把 $\pi_N^{-1}\ll\log L$ 并入 $\epsilon$。例如以 $T_q$ 为质量，$|A_q^+-A_q^-|>L^{-1/2+\delta}T_q$ 的行占比 $\ll_\delta L^{-\delta/2}$，取 $\epsilon=\delta/2$。结论逐个充分大的 $N$，没有要求每个 $q$ 都有足量的解，也没有假定 $N$ 的因式结构。真素数幂 $\ell$ 及 $d=\ell$ 的例外由 §1 可忽略，故这是对奇偶断点的一项实际的相对节省。只得到固定对数幂，尚缺任意对数幂。
