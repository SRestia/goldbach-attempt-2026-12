# F2 新一轮附记　HLD 真平方的联合乘法能量与近满分母

本稿只研究 [HLD 第三轮摘要](../HLD_r3.md) 第 16–20 节的平衡块。固定充分大偶数 $N$，$M=\sqrt N$，$L=\log N$，$e(x)=\exp(2\pi i x)$，$I=[3M/4,4M/5]$，$K=[.45M,.584M]$。取 $P^-(1)=\infty$，$P^+(1)=1$。$O_*$ 表示任意固定负对数幂。只用 Dirichlet GRH 和前稿说明的已发表输入。本稿主估计是 (E8)，最终断点是 (E9)。

## 1　与 HLD 的衔接

记 $n=d\ell,\ m=N-n$，定义
\[
 C_y(m)=1_{1\le N-m\le y,\ (m,N)=1}
 \sum_{\substack{d,\ell\in I\\ d\ell=N-m}}\mu(d)\Lambda(\ell),\qquad
 S_q(y)=\sum_{\substack{k\in K\\(k,qN)=1}}\mu(k) C_y(qk).
\]
$C_y$ 只在 $.36N\le m\le .4375N$ 非零，$|C_y(m)|\le L$。若 $q\in I$，则 $m/q$ 落在 $K$。在 HLD 中 $q\in\mathcal Q=\{q\in I:\mu^2(q)=1,\ (q,N)=1\}$，外部的 $\mu(q)$ 不影响逐模绝对值。对每 $q$ 先完成全部逆元频率即可恢复 $d\ell\equiv N\bmod q$。HLD 的 $U_q(k)$ 与 $\mu(k)1_{(k,qN)=1}$ 的差只是 $w=1$ 上的被删低频。沿用 HLD 摘要中的低频结论时，(125) 的右端与真平方全对数幂估计等价。也可独立验证此处的低频结论。对 $|a|\le M^{.96}$，由固定尺度光滑 $w$ 的 Mellin 反演与 [F2_proof.md 式 (5)](F2_proof.md)，有
\[
 |A_q(a)|\ll M^{1/2+\epsilon}(1+|a|)^{1/2}.
\]
这个逐频界本身不够。用 [F2_balance.md 第 7.3 节](F2_balance.md) 在**无小素因子筛**、仅附加 $(k,qN)=1$ 情形下的低频二次取样即可。简证是写 $G(t)=\sum_k\mu(k)1_{(k,qN)=1}w(k/M)e(-tk/P)$。在 $|t|\le 2M^{.96}$，把 $e(-tk/P)$ 乘固定光滑尺度窗，先在 $\log(k/M)$ 展开，变成对 $\sum_{k\asymp M}\mu(k)1_{(k,qN)=1}(k/M)^{iv}$ 的积分。$|v|> M^{.97}$ 非驻相，余下的积分算子从 $L^2(dv)$ 到 $L^2(dt)$ 有界，见下文 (E5) 的证明。由 (5)，$G,G'$ 的平方积分各 $\ll M^{1.97+\epsilon}$，故整数点的平方和同界。被删低频向量的平方范数 $\ll M^{.97+\epsilon}$。每个 $q$ 与长度 $O(M)$、模长 $\le L$ 的 $C_y(qk)$ 配对，误差有固定幂省。因此本文可直接以真平方为对象。

对每个 $A>0$，下列三项的全对数幂估计相互推出，允许改变 $A$。
\[
 \sum_{q\in\mathcal Q}\max_y|S_q(y)|=O_*(M^2),\qquad
 \sum_{q\in\mathcal Q}\max_y|S_q(y)|^2=O_*(M^3),\qquad
 \sup_y\sum_{q\in\mathcal Q}|S_q(y)|^2=O_*(M^3).                \tag{E1}
\]
第一、二项之间用 $|S_q|\ll ML$ 和 Cauchy。第三项到第二项，取网格间隔 $N/L^{A+10}$，每个 $q$ 的误差至多 $O((1+M/L^{A+10})L)$，因为截断只是 $qk\ge N-y$。对 $O(L^{A+10})$ 个网格点用更高精度的第三项。

## 2　逐模筛与已有矩上界的加强

沿用 [F2_R2.md (R1)](F2_R2.md) 的标记区间、$\nu$、固定 $K_*$ 个命中门槛和 $\gamma=(\theta-\kappa)\log C/\log(8C)$。在固定 $q\in\mathcal Q$ 时，有
\[
 \sum_{\substack{d,\ell\in I,\ k\in K\\d\ell+qk=N\\ \mathcal U(d),\mathcal U(k)}}
 \Lambda(\ell)
 \ll M L^{-2\beta+o(1)},\quad
 (\mathcal U(v),\beta)=
 \begin{cases}
 (\nu(v)<K_*,\gamma),\\
 (P^-(v)>z_0,1),\quad z_0=\exp(L/\log L).
 \end{cases}                                                     \tag{E2}
\]
确实，真素数幂 $\ell$ 的贡献至多 $M^{1/2+o(1)}$，因 $(\ell,q)=1$ 时每个 $\ell$ 至多一个 $d$，非互素时无解。固定 $d,k$ 各自允许命中的至多 $K_*-1$ 个区间，仅有 $L^{o(1)}$ 种。只用不整除 $2qN$ 的筛素数，对 $\ell$ 禁去 $p\le N^{10^{-5}}$，对 $d,k$ 各禁相应未允许的素数。略去 $p\mid 2qN$ 只损 $L^{o(1)}$。同时指定 $a\mid d,b\mid\ell,c\mid k$，三者素因子均不整除 $2qN$；若 $(ab,c)>1$ 则无解，否则正好转为 $d'\ell'\equiv N\overline{ab}\bmod qc$。计数可放宽到 $d,\ell\in I$，$k$ 由方程自动给出。按 [F2_balance.md (C6)](F2_balance.md) 的两区间完成法得到
\[
 |I|_{\mathbb R}^2\frac{\varphi(q)}{q^2}\frac{\varphi(c)}{ab c^2}
 +O_\epsilon\!\left(M^{1/2+\epsilon}\sqrt c\right).
\]
这里 $a,b$ 可有公共素因子。局部禁止事件 $p\mid d,\ell,k$ 的概率依次为 $1/p,1/p,(p-1)/p^2$；前两者交集 $1/p^2$，第三者与前两者均互斥。故局部幸存密度为 $1-\#\{\text{所禁变量}\}/p+O(1/p^2)$。按第一轮分组偶阶 Bonferroni 上界筛，所用平方自由筛模 $u\le N^{8\cdot10^{-5}}$，对每个 $u$ 至多 $7^{\omega(u)}$ 种容斥，累积误差有幂省。主项省 $L^{-1-2\beta+o(1)}$，$\Lambda(\ell)\le L$ 抵消第一项，得 (E2)。

[F2_balance.md (C2) 及第 3.1 节](F2_balance.md) 可在指定 $(d\ell,N)=1$ 时使用，那里固定 $j=g=1$，且 HLD 原式本就有 $(q,k)=1$。已命中部分的逐模一范数为 $O_*(M^2)$，平方和因上界 $O(ML)$ 也为 $O_*(M^3)$。由 (E2) 并取 $\gamma$ 任意接近 $1/2$，得到
\[
 \sum_{q\in\mathcal Q}\max_y |S_q(y)|^2
 \ll_\epsilon M^3 L^{-2+\epsilon}.                              \tag{E3}
\]
同一上界适用于 HLD (125) 的远距离和（取 (125) 中误差精度足够大）。若改成粗糙 $d,k$ 的真和，则不需命中估计，单靠 (E2) 给 $M^3 L^{-4+o(1)}$。仍达不到任意对数幂。

## 3　保留两份反射的精确乘法相关

以后固定公共 $y$。下述参数按给定的目标精度 $A$ 选取。先说明未截断的恒等式。平方展开，两份分别记为 $(k_1,m_1),(k_2,m_2)$。消去共同 $q$ 得
\[
 k_2m_1=k_1m_2,\qquad g\mid m_1,m_2,\qquad g=(k_1,k_2).
\]
这是整数 $q$ 存在的充要条件。若另要求 $W\mid q$，则恰好改成 $Wg\mid m_1,m_2$。事实上写 $k_i=g b_i$，则 $(b_1,b_2)=1$，等式强制 $m_i=b_i z$ 且 $z$ 为同一正整数；又 $(m_1,m_2)=z$，故该条件等价于 $Wg\mid z$。因为 $(m_i,N)=1$，$(q,N)=1$ 自动成立。

把 $\mu^2(q)$ 展开为 $\sum_{s_0^2\mid q}\mu(s_0)$，把 $(q,k_1)=(q,k_2)=1$ 用 $t_1\mid(q,k_1),t_2\mid(q,k_2)$ 的两次反演处理，令 $W=[s_0^2,t_1,t_2]$。可先在**真实整数方程上**只保留 $s_0,t_1,t_2,g\le T=L^{B_0}$，$B_0=B_0(A)$ 足够大。坏解总数 $O(M^3/T)$，因为 $s_0^2\mid q$、$t_i\mid q,k_i$、$g\mid k_1,k_2$ 各自的并集均有此界。展开重数至多 $\tau(q)^3$，由 Cauchy、固定次矩与两份 $|C_y|\le L$，代价 $\ll M^3L^{O(1)}T^{-1/2}$。

以实函数 $\Psi(q/M)$ 代 $q\in I$。可先用宽度 $L^{-B_1}$ 的光滑过渡，整数 $q$ 的边界总贡献 $\ll (M L^{-B_1}+1)M^2 L^{O(B_0+1)}$，再在对数坐标截 Fourier 积分到 $|\xi|\le L^{B_2}$。取 $B_1$ 后取 $B_2$ 足够大，快速衰减使截断的均匀误差 $O(L^{-A-10B_0-20})$。只需在 $m_1/(Mk_1)\asymp1$ 上近似。所得 $\Psi$ 有表示
\[
 \Psi(z)=\int_{|\xi|\le L^{B_2}} b(\xi) z^{i\xi}\,d\xi,\qquad
 \int |b(\xi)|d\xi\ll L^{O_{A}(1)} .
\]
边界与 Fourier 误差总计可压至 $O_A(M^3 L^{-A-2})$。

现在定义实频率 $\omega\in\mathbb T$ 上的函数
\[
 \begin{split}
 \mathcal E_y(\omega)=
 \sum_{\substack{s_0,t_1,t_2\le T}}\mu(s_0)\mu(t_1)\mu(t_2)
 \sum_{\substack{k_i\in K,\ (k_i,N)=1,\ t_i\mid k_i\\
       g=(k_1,k_2)\le T,\ Wg\mid m_1,m_2\\
       k_2m_1\equiv k_1m_2\bmod N}}
 &\mu(k_1)\mu(k_2) C_y(m_1)\overline{C_y(m_2)}\\[-1mm]
 &\cdot\Psi\!\left(\frac{m_1}{M k_1}\right)
 e\!\left(\omega\frac{k_2m_1-k_1m_2}{N}\right).
 \end{split}                                                       \tag{E4}
\]
$m_i$ 遍历 $C_y$ 的支撑。注意一个因子是 $k_2m_1$，另一个是 $k_1m_2$。积分恢复精确等式，故 $\sum_{q\in\mathcal Q}|S_q(y)|^2=\int_{\mathbb T}\mathcal E_y+O_A(M^3L^{-A-2})$。此结构与 HLD 的 $b_1-b_2$ 频率不同。HLD 已删的区域不可直接与这里的新频率集合相交。

为分析 (E4)，令 $k_2=g h a,k_1=g h b$，其中 $h$ 为对 $(k_1/g,k_2/g)=1$ 反演的除数，系数 $\mu(h)\mu^2(gh)$；只保留 $(gh,N)=1$，再限 $(ab,ghN)=1$。没有截断 $h$。令 $Y=M/(gh)$。因为 $gh$ 与 $N$ 互素，模 $N$ 条件恰为 $a m_1\equiv b m_2\bmod N$。两份分别为 $(a,m_1)$ 及 $(b,m_2)$，各自系数均可分离。第一份有 $t_2/(t_2,gh)\mid a$，第二份有 $t_1/(t_1,gh)\mid b$。$\Psi$ 用上述积分分离，故每侧的形式为
\[
 f(a)=\mu(a)1_{a\in K/(gh),\ (a,ghN)=1,\ \lambda\mid a}\,a^{i\xi_1},
 \qquad B(m)=C_y(m)1_{Wg\mid m}\,m^{i\xi_2},
 \quad |\xi_i|\le L^{B_2},\quad \lambda\le T .
\]
在每个模 $N$ 的乘积类上作内积，保留两份反射。对某个频率区域上的绝对积分，用 Cauchy 归到每侧各一个正量
\[
 \mathcal G(\eta)=
 \sum_{z\bmod N}\left|
    \sum_{a m\equiv z\bmod N} f(a) B(m)e(\eta a m/N)
 \right|^2,\qquad \eta=gh\omega .
\]
这个 Cauchy 只用于**删去**频率区域。对最后未证的部分保留 (E4) 中两侧交叉权和所有反演符号。单独对 $\mathcal G$ 的整个圆积分时恰好得到 $\sum_u|\sum_{am=u}f(a)B(m)|^2$，其中包含大对角项，不能视为已证消去。

## 4　主弧上的联合均方

### 4.1　两个基本工具

**连续频率。** 若 $z_n\asymp1$，$|c_n|$ 的总和 $\le N^C$，$J\ge1$，则按 [F2_arcs.md 第 3 节](F2_arcs.md) 的 Mellin–Fourier 等距论证，
\[
 \int_{-J}^J\left|\sum_n c_n e(v z_n)\right|^2dv
 \ll \sum_{U=2^jJ,\ 0\le j,\ U\le 2N^4}
     (J/U)^8\int_{|u|\le C_0 U}\left|\sum_n c_n z_n^{iu}\right|^2du
       +O(N^{-50}) .                                              \tag{E5}
\]
$C_0$ 充分大。确实，补固定光滑紧支撑窗 $\rho(z)$，在 $\log z$ 上 Fourier 展开。$|u|\le C_0 J$ 时先作 $\log z$ 上的 Fourier 等距，再乘 $\rho(z)/z$ 后作 $z$ 上的等距。其余 $|u|\sim C_0 U$ 时，变换核 $\int \rho(z)e(vz)z^{-iu}dz/z$ 按任意固定次数分部积分为 $O_B(U^{-B})$，用 Cauchy 和几何级数估尾即可，截高用更大的 $B$。该式始终用衰减权而不丢 $N^\epsilon$。

**固定因子 $N$ 的混合大筛。** 设 $\chi$ 为模 $Ns$ 的特征，把
$\operatorname{cond}(\chi)/(\operatorname{cond}(\chi),N)$ 称为额外导子，下标 $\chi^\dagger\bmod Ns$ 限于额外导子恰为 $s$ 的特征。则 $S,U\ge1$ 时
\[
 \sum_{s\asymp S}\frac1{\varphi(Ns)}
 \sum_{\chi^\dagger\bmod Ns}\int_{|u|\le U}
 \left|\sum_{n\le Z} c_n \chi(n)n^{iu}\right|^2du
 \ll \left(SU+\frac Z{NS}\right)\sum_n |c_n|^2.                    \tag{E6}
\]
没有要求 $(N,s)=1$。说明证明。固定 $s$，在每个 $a\bmod N$ 的纤维 $n=a+Nj$ 上，$j\bmod s$ 的 Fourier 展开只含 $(b,s)=1$ 的频率 $b/s$。对 $p\mid s,p\nmid N$，这是局部原始特征的性质。具体地，若 $p$ 在 $s$ 中幂次为 1，则沿 $j\mapsto j+s/p$ 的轨道跑遍该素域，局部和为零。其余情况，即 $p$ 在 $Ns$ 中幂次 $e\ge2$，沿此轨道的单位 $n$ 相差 $Ns/p$ 的倍数，商遍历 $1+p^{e-1}\mathbb Z\bmod p^e$，原始局部特征在该子群非平凡，轨道和仍为零。非单位轨道在 $e\ge2$ 时恒为零。这证明了支撑。所有 $\overline{\chi^\dagger}/\sqrt{\varphi(Ns)}$ 在模 $Ns$ 的未归一化二次空间中正交归一。故对任意 $w_n$，Bessel 给出
\[
 \frac1{\varphi(Ns)}\sum_{\chi^\dagger}
    \left|\sum_n w_n\chi(n)\right|^2
 \le\frac1s\sum_{a\bmod N}\sum_{b\bmod s}^{*}
    \left|\sum_j w_{a+Nj}e(bj/s)\right|^2.
\]
这里先把 $w_n$ 按模 $Ns$ 求和后作投影。右侧对 $s\asymp S$ 求和，约分分数间距 $\gg S^{-2}$。若 $w_n$ 支撑在长 $Z'$ 的区间，每个 $a$ 的 $j$ 长度 $O(1+Z'/N)$，用普通加性大筛给 $(S+Z'/(NS))\sum|w_n|^2$。该大筛可直接把三角多项式 $F$ 的整数频率平移到 $[0,O(1+Z'/N)]$，每个采样点以长 $\asymp S^{-2}$ 的不交小弧积分均值及 $\int 2|F F'|$ 控制，Parseval 即得。最后以 $1_{\{|\log n-x|\le1/(2U)\}}$ 作窗，其 Fourier 变换在 $|u|\le U$ 上模长 $\gg1/U$。Plancherel 将 (E6) 左侧放大至 $O(U^2)$ 乘上带窗的无频均方对 $x$ 的积分。窗内整数跨度 $\ll Z/U$，每个 $n$ 被覆盖长 $1/U$，得证。

### 4.2　对小分母的费用公式

定义圆周弧
\[
 \mathfrak M_R=\bigcup_{\substack{R\le r<2R\\(c,r)=1}}
 \left\{\omega:\|\omega-c/r\|\le \frac{2}{r\sqrt M}\right\},
 \qquad 1\le R\le\sqrt M,\quad J=2\sqrt M/R .
\]
以下 $R$ 为 2 的非负整数幂。目标是对 (E4) 在这些弧上的绝对积分取界。先固定 $s_0,t_1,t_2,g,\xi$，费用以每个 $h$ 的 $\mathcal G$ 控制。

对 $r$ 置
\[
 d_0=(r,gh),\qquad r'=r/d_0 .
\]
令 $\omega=c/r+\beta$，变量 $gh\omega$ 的中心约成分母 $r'$，若把所有 $c\bmod r$ 加入，则每个新分子出现 $d_0$ 次。$\mathcal G$ 非负，故可如此放宽。分子正交后
\[
 \sum_{c\bmod r}\mathcal G(gh(c/r+\beta))
 = r\sum_{w\bmod Nr'}
     \left|\sum_{am\equiv w\bmod Nr'} f(a) B(m)e(gh\beta am/N)\right|^2 .
\]
令 $v=M\beta$，则 $|v|\le J$，积分外因子为 $r/M$，指数为 $e(v am/(NY))$。分
\[
 a_0=(a,r'),\qquad m_0=(m,r'/a_0),\qquad j_0=a_0m_0.
\]
此处 $a,m$ 均与 $N$ 互素，$j_0=(am,r')$ 由 $w$ 确定。不同 $j_0$ 正交，固定 $j_0$ 的不同分解至多 $\tau(j_0)$ 种，用 Cauchy 只付 $\tau(j_0)$。写 $a=a_0 a',m=m_0 m'$，则 $a'm'$ 是模 $Nr'/j_0$ 的单位。反向还要保留 $(a',r'/a_0)=1$，即在角色自带互素之外另加 $(a',m_0)=1$。按角色的额外导子 $s$ 写 $r'=j_0 s t$。原角色从模 $Ns$ 的 $\chi^\dagger$ 提升而来，另加 $(a'm',t)=1$，分母比值 $\varphi(Ns)/\varphi(Nst)\le1/\varphi(t)$。角色正交及 (E5) 后，对每个 $U$ 的费用（另乘 $(J/U)^8$）至多常数乘
\[
 \frac{R}{M}
 \sum_{d_0\mid gh}
 \sum_{a_0,m_0,t}
 \frac{\tau(j_0)}{\varphi(t)}
 \sum_{s\asymp S}\frac1{\varphi(Ns)}
 \sum_{\chi^\dagger\bmod Ns}\int_{|u|\le C_0 U}
 |A_\chi(u) B_\chi(u)|^2\,du ,
 \qquad S=\frac{R}{d_0 j_0 t}.                                      \tag{E7}
\]
各项只有 $S\ge1/2$，$S\asymp1$ 时按常数处理。固定外部整数后，$s$ 实际还由 $(r,gh)=d_0$ 限制，可在正量上放宽。此处 $A_\chi,B_\chi$ 分别为系数
\[
 f(a_0 a')1_{(a',m_0 t)=1},\qquad B(m_0 m')1_{(m',t)=1}
\]
配 $\chi(a')(a')^{iu},\ \chi(m')(m')^{iu}$ 的和。无关的单位复幂已略去。故 $s$ 只出现在角色内。支撑上有 $a'\asymp Y/a_0,\ m'\le N/m_0$，两尺度非空时均有固定正下界。模 $Ns$ 的全部角色正交立即给
\[
 \frac1{\varphi(Ns)}\sum_{\chi^\dagger}|B_\chi(u)|^2
      \ll (N/m_0)L^2 .                                               \tag{E7a}
\]

对未改动的 $f$，由第一轮 (5) 有 $|A_\chi|^2\ll_\epsilon (Y/a_0) N^\epsilon$。这是在 $\lambda\mid a$ 中先提出 $\lambda/(\lambda,a_0)$ 后把其它互素条件并入提升角色。将 (E7a) 代入 (E7)，单个 $h$ 得到
\[
 \ll_\epsilon N^{1+\epsilon}\frac{R^2 J}{gh}
 \sum_{d_0\mid gh}\frac1{d_0}
 \sum_{j_0,t\ge1}\frac{\tau(j_0)^2}{j_0^2 t\varphi(t)} .
\]
对 $h$ 至多再损固定次对数，因为 $\sum_{h\le M}\tau(gh)/h\ll\tau(g)L^2$。因此 $R<M^{.49}$ 已有固定幂省。若只需要删去 $R\le\sqrt M N^{-\delta}$，上述已足够。以下把范围推进到只差固定对数幂。

## 5　近满分母之前的任意对数幂节省

本节固定 $M^{.49}\le R\le\sqrt M$，因而 $J\le 2M^{.01}$。所有 $L^{O(1)}$ 可依赖于目标精度 $A$、第 3 节已固定的截断参数，但不依赖最后分母界的对数指数。

### 5.1　截去异常的 $a$ 并控制非主特征上的上界

当 $Y\ge M^{.9}$ 时，置
\[
 P_0=\exp(L/\log L),\qquad z=\exp(L/(\log L)^4),\qquad
 D_1=P_0^{1/1000}.
\]
只保留 $P^+(a)>P_0$ 且 $a$ 的全部 $\le z$ 的素因子（含重数）的积 $\le D_1$。这个截断在 $\mathcal G$ 上、放宽分子之前做。坏项的整个 $\omega$ 积分恰为
\[
 \sum_{w\ge1}\left|\sum_{am=w,\ a\ {\rm 坏}} f(a)B(m)\right|^2
 \ll L^2\sum_{a\ {\rm 坏}}\tau(a)\sum_{m\le N}\tau(m).
\]
确实，$\eta=gh\omega$ 是整数倍换元，且 $\omega$ 积分恢复整数相等。坏 $a$ 的个数为 $O_*(Y)$。对 $P_0$-光滑尾，取 $\delta=(\log\log L)/(2\log P_0)$，Rankin 给 $\ll Y L^{O(1)} e^{-\delta\log Y}$，这里 $\delta\log Y\gg\log L\log\log L$。所用 Euler 乘积由 $\sum_{p\le P_0}(p^\delta-1)/p\ll \delta \sqrt{\log L}\log P_0$ 即得。对大于 $D_1$ 的 $z$-光滑除数采用同法，取 $\delta=1/\log z$，指数为 $-(\log L)^3/1000$。固定次除数矩按 Cauchy 吸收。因此可对保留部分使用 (E7)，误差对 $h$ 合计仍为 $O_*(NM)$。注意不对这些坏项先放宽到未约分的分子盒。

对截断之后的 $A_\chi$，当 $\chi^\dagger$ 非主时一致有
\[
 |A_\chi(u)|^2 \ll (Y/a_0) P_0^{1/200}.                             \tag{E7b}
\]
给出具体证明。若 $a_0$ 有平方因子则本来为零。设其平方自由，提出 $a'$ 中强制的因子 $\lambda/(\lambda,a_0)\le T<z$，再把 $a'$ 的全部小素因子部分记为 $v\le D_1$（含强制因子），$a'=v b$。固定 $v$ 后，对 $b$ 限 $P^-(b)>z$，并限与给定至多多项式大小的整数互素。$P^+(a)>P_0$ 的限制若未由 $a_0$ 给出，可对所有粗糙 $b$ 减去 $P^+(b)\le P_0$ 的部分。任一个这样的 $b$ 和在 $b\asymp B'=Y/(a_0 v)$ 上都为
\[
 \ll \sqrt{B'}\,\exp\big(O((\log L)^5)\big).
\]
为说明这一点，考虑 $\prod_{z<p\le Z'}(1-\rho\chi(p)p^{i(u+\xi_1)-w})$，$Z'\le 2N$ 按需要截在 $P_0$ 或支撑上端，并略去互素禁素数。在 $\Re w\ge 1/2,\ |\Im w|\le N^{50}$，一次素数和由 [F2_arcs.md 第 2.1 节 (C5)](F2_arcs.md) 对非主角色的 GRH 对数精度及分部求和，至多 $L^{O(1)}$。略去的素数至多 $O(L)$ 个，二次以上由 $\sum_{p\le 2N}1/p\ll\log L$。所以在 $|\rho|=L^{-C_1}$、$C_1$ 足够大时乘积有界。只取次数 $\le 2(\log L)^4$ 的系数并令 $\rho=1$，由 Cauchy 系数公式得到上述指数型因子；整数 $\le 2N$ 的所有 $z$-粗糙平方自由数都已包含。对这个有限 Dirichlet 多项式用半整数端点的截断 Perron，初线 $1+1/L$，截高 $N^{50}$，移到 $1/2$ 即得所述估计。截断误差可按系数模长 $\le1$ 和绝对收敛级数估计。所用非主素数和对任何固定多项式高度均按 (C5) 同证，只需调高该式中的 Perron 截高。再用 $\sum_{v\le D_1}v^{-1/2}\ll\sqrt{D_1}$，即得 (E7b)。

当 $Y<M^{.9}$ 时**不作截断**，对所有角色仍用第一轮 (5) 的 $|A_\chi|^2\ll_\epsilon (Y/a_0) N^\epsilon$。

### 5.2　长 $Y$ 的主特征

仅在 $Y\ge M^{.9}$ 时另估主特征，此时 $s=1$。不用截断后 $A_\chi$ 的任何消去，只取 $|A_\chi|\ll Y/a_0$。对 $B_\chi$ 有
\[
 |B_\chi(u)|\ll_\epsilon
 M^\epsilon L^{O(1)}(1+|u|)\left(M+M^{3/2}/m_0\right).           \tag{E7c}
\]
事实上 $(m,N)=1$ 已在 $C_y$ 内，主特征仅须额外处理 $(m',t)=1$。对 $v\mid t$ 反演后，条件为 $[m_0 v,Wg]\mid m$，设该模数为 $D$。若 $(D,N)>1$ 则无解。否则写 $d\ell=N-m\equiv N\bmod D$，按模 $D$ 角色展开。在去掉 $m^{i(u+\xi_2)}$ 后，$d\ell$ 的上截点按半整数 Perron 分离。$d$ 的 Möbius 和由第一轮 (5) 为 $O_\epsilon(M^{1/2+\epsilon})$；$\ell$ 的 $\Lambda$ 和除主特征外为 $O_\epsilon(M^{1/2+\epsilon})$，主特征平凡 $O(ML)$。$(d\ell,N)=1$ 用提升角色加入。故不加复幂的任意初段由
$O_\epsilon(M^\epsilon(M+M^{3/2}/\varphi(D)))$ 控制。$D\ge m_0$，且 $m/N$ 落在远离零的固定区间，复幂分部求和只损 $O(1+|u|+|\xi_2|)$，对 $v$ 的和用 $\tau(t)$ 吸收进 $M^\epsilon$ 即得。

代入 (E7) 并使用 $\varphi(N)^{-1}\ll L/N$，因为 $s=1$，$t\asymp R/(d_0 j_0)$，每组 $t$ 的 $\sum1/\varphi(t)\ll1$，合计主特征费用对固定 $h$ 为
\[
 \ll_\epsilon M^\epsilon L^{O(1)}
 \frac{R Y^2 J^3}{M}
 \sum_{d_0\mid gh}\sum_{a_0m_0\le 2R/d_0}
 \frac{\tau(a_0m_0)}{a_0^2}\left(1+\frac{M}{m_0^2}\right).
\]
内和 $\ll L^{O(1)}(R+M)$，故 $R\le\sqrt M,\ J\le2M^{.01}$ 给出 $O(M^{2.6})$ 的全 $h$ 上界，足够。

### 5.3　其余角色与小因子

本小节只剩长 $Y$ 的非主特征，以及短 $Y$ 的全部特征。令
\[
 \Phi=\begin{cases}
 P_0^{1/20},&Y\ge M^{.9},\\
 M^{.01},&Y<M^{.9}.
 \end{cases}
\]
若 $d_0,j_0,t$ 中任一个大于 $\Phi$，则取 (E7a) 及 5.1 节对应的逐角色上界，重做 4.2 节末的求和，得到每个 $h$ 至多
\[
 \ll \frac{N R^2 J}{gh}
 \,L^{O(1)}\,\tau(gh)\Phi^{-1/2}
 \begin{cases}
 P_0^{1/200}, &Y\ge M^{.9},\\
 M^{.001},&Y<M^{.9}.
 \end{cases}
\]
这里 $d_0>\Phi$ 时用 $\sum_{d_0\mid gh,\ d_0>\Phi}1/d_0\le\tau(gh)/\Phi$，其它两种用收敛级数的尾。$R^2 J\le2M$，这些项合计为 $O_*(NM)$。

现只看 $d_0,j_0,t\le\Phi$。当 $Y\ge M^{.9}$ 时，$P^+(a)>P_0$，且 $a_0\le\Phi$。从 $a'$ 分出最大素因子 $p\sim P,\ p>P_0$，于是 $a'=p v$，$P^+(v)<p$。$a_0$、$m_0$、$t$、$\lambda$ 及小素因子部分均小于 $p$。因而除了 $p>P^+(v)$ 和 $p v\in K/(gh a_0)$ 两类端点外，权已经完全分离。$p$ 与 $ghN$ 的互素条件落在素数权上；$\mu(a)=-\mu(a_0 v)$。用半整数端点 Perron 分离，代价 $L^{O(1)}$。例如 $p>P^+(v)$ 用 $p/(P^+(v)+1/2)>1$，积的区间同理，截高 $N^{50}$ 足够。每个素数和带 $\chi$ 和多项式高度的复幂，在非主特征上有 $\ll\sqrt P L^{O(1)}$ 的 GRH 界，去掉至多 $O(L)$ 个素数也足够。若 $Y<M^{.9}$，直接取 $P=1$，不分解 $a'$，不要求消去任何素数和。

固定分离参数后，余下的 $v$（短 $Y$ 时为 $a'$）与 $m'$ 两和乘积是长度
\[
 Z\ll NY/(j_0 P)
\]
的 Dirichlet 多项式，系数与 $s,\chi,u$ 无关，模长至多 $L^{O(1)}\tau(n)$，二次质量至多 $O(L^{O(1)} NY/(j_0P))$。$v$ 的上界由保留与 $p\sim P$ 相交的范围给出。$s$ 只在角色中出现，特别是所有提升产生的额外互素权均只依赖固定的 $m_0,t$ 等参数。用 (E6)，在其外乘回素数和平方的 $P L^{O(1)}$，得到 (E7) 中固定 $d_0,a_0,m_0,t$ 的 $s,\chi,u$ 求和上界
\[
 \ll L^{O(1)}\frac{NY}{j_0}
       \left(SU+\frac{Y}{j_0 P S}\right).
\]
对 Perron 积分用 Cauchy 或 Minkowski，外部的 $P$ 倍区间个数及积分费用只损固定次对数。利用 $S=R/(d_0 j_0 t)$，代回 (E7) 并对 $U$ 求和，每个 $h$ 至多
\[
 \ll L^{O(1)}\frac N{gh}
 \sum_{\substack{d_0\mid gh,\ d_0\le\Phi\\j_0,t\le\Phi}}
 \frac{\tau(j_0)^2}{j_0\varphi(t)}
       \left(\frac{R^2J}{d_0 j_0 t}+\frac{d_0tY}{P}\right).
\]
第一项对 $h$ 合计为 $O(NR^2J L^{O(1)})$。第二项，长 $Y$ 时用 $d_0Y\le M$、$t\le\Phi$、$P\gg P_0$，故括号中第二项 $\ll M P_0^{-19/20}$；短 $Y$ 时用 $d_0 t Y\le M^{.92}$。其余权求和只损对数，因为 $\sum_{h\le M}\tau(gh)/h\ll\tau(g)L^2$、$g\le T$。第二项合计为 $O_*(NM)$。

## 6　所得范围与首个断点

将第 3 节的 $\xi$ 积分和 $s_0,t_1,t_2,g\le T$ 合计，所有损失只是固定次对数。第 4–5 节由此得到
\[
 \boxed{
 \int_{\mathfrak M_R}|\mathcal E_y(\omega)|\,d\omega
 \ll_A N R\sqrt M\, L^{C(A)} + O_*(N M),
 \qquad 1\le R\le \sqrt M .
 }                                                               \tag{E8}
\]
小 $R$ 的固定幂省项已归到 $O_*$。这里 $C(A)$ 只依赖事先在 (E4) 中固定的精度及相应截断。取 $B>C(A)+A+20$，删除所有 $r\le \sqrt M/L^B$，宽度 $2/(r\sqrt M)$ 的有理弧，总误差 $\ll_A NM L^{-A-2}$。令其并集的补集为 $\mathfrak m_B$。由 Dirichlet 逼近，对其中的每点均存在既约分数 $c/r$ 满足
\[
 \sqrt M/L^B<r\le\sqrt M,\qquad
 \|\omega-c/r\|\le 2/(r\sqrt M).
\]
因此与 (E1) 等价的未证估计为
\[
 \boxed{
 \sup_{0\le y<N}
 \left|\int_{\mathfrak m_B}\mathcal E_y(\omega)\,d\omega\right|
 \ll_A M^3 L^{-A}.
 }                                                               \tag{E9}
\]
每次给定 $A$ 后按前述次序选 $B_0,B_1,B_2,B$。这里**绝对值在积分之外**。$y$ 是公共端点，依靠 (E1) 才能回到逐模移动端点。由 (E3) 对这个剩余积分可得 $O_\epsilon(M^3L^{-2+\epsilon})$（要求 (E4) 中的预留精度足够大）。若只问 (E9) 对低精度的情形，该式已由这一上界覆盖。全对数幂仍缺中央分母上的联合抵消。

这个频率是两份 $N-d\ell$ 与相反一份 $k$ 的乘积之差除以 $N$ 的对偶变量。第 4.2 节完成分子和得到**共同乘积剩余类**上的 Gram 型矩，直到此处都保留了两份反射的同余。第 5.3 节的混合大筛第一项在 $R\asymp \sqrt M$ 时给临界尺度乘对数，单靠扩大非负算子的覆盖范围不会产生所缺的节省。特别是第 3 节反演 $h$ 的符号及交叉选择仍值得保留。

### 范围及文献

* 本文使用用户指定的 HLD 摘要式 (125) 作对象对照，未读取 HLD 的工作目录。由 (E1) 至 (E9) 的真平方归约不依赖 HLD 其它未展示的步骤。
* 使用的 GRH 输入分别见 [F2_proof.md 式 (5)](F2_proof.md) 与 [F2_arcs.md 式 (C5)](F2_arcs.md)，其依据为前稿已核的 [He–Huang 引理 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740) 及显式给出的素数和推导；两区间完成法用前稿已核的 [Maynard III 引理 10.4](https://arxiv.org/pdf/2006.08250) 中经典 Weil 界。本附记撰写时查的是本目录已有推导，没有另开这些外部论文。
* 本文没有证明 (E9)，没有将中央分母的局部困难与普通二点 Chowla 命题等同，也没有把 HLD 单盒结果推广为 F2 的全局 (C28)。


