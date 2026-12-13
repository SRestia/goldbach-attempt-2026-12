# F1 第二轮　逐点扭曲和、完整 Λ 与还缺的精度

本稿合并了第二轮成果。关键新输入是 [F1_moments.md](./F1_moments.md) 的命题 A，其有限矩与大位移转移证明属于本轮研究稿，需进一步非作者核查。下文从该命题到完整 $\Lambda$ 的推导不需要 F1_mirror.md、F1_spectral.md、F1_BC.md 的加强。所有结论只对对角类 $n\equiv N\bmod q$。不宣称完成原题。

## 1　对每个 N 的结论

设 $L=\log N$，$N$ 为充分大的偶数，$0<\sigma<1$ 固定。给定任意 $\epsilon>0$，在题准 GRH 下，本轮推导给出
\[
 \boxed{\sum_{\substack{Q\le q<2Q,\ q\le N^\sigma\\(q,N)=1}}
 \max_{y<N}\left|\sum_{\substack{n\le y\\q\mid N-n}}\Lambda(n)\mu(N-n)\right|
 \ll_{\sigma,\epsilon} N L^{-1/2+\epsilon}}
 \quad (1\le Q\le N^\sigma).
 \tag{R1}
\]
$Q=1$ 给逐点的反射相关，$Q\asymp\sqrt N$ 给整个单尺度的结果，$Q=N^{.51}$ 也可取（例如 $\sigma=.52$）。不需要把 $d,\ell$ 限在短区间，保留每个 $q$ 自己的移动截断。若左边加上原对角中心化 $-T_1(y)/\varphi(q)$，由 $Q=1$ 及 $\sum_{q\sim Q}1/\varphi(q)\ll1$ 得相同上界。后一式由 $q/\varphi(q)=\sum_{e\mid q}\mu^2(e)/\varphi(e)$ 和收敛的 $\sum_e 1/(e\varphi(e))$ 得到。

对总目标，(R1) 的直接推论只是 $O_{\sigma,\epsilon}(N L^{1/2+\epsilon})$。比逐段不作抵消的 $O_\sigma(NL)$ 有节省，却没有得到任意 $A$ 所需的 $O_A(NL^{-A})$。

更精确地，按 F1_moments.md 第 1 节取 $0<\kappa<\theta<1/2,\ 2\theta+3\kappa<1$、$c\ge2$，使
\[
 \gamma=(\theta-\kappa)\log c/\log(8c)>1/2-\epsilon/4 .
\]
从 $w_1=L^\kappa$ 起，$w_{i+1}=8cw_i$，保留 $cw_i\le L^\theta$ 的带 $\mathcal P_i=\{e^{w_i}<p\le e^{cw_i},\ p\nmid N\}$，$p$ 为素数。$W(k)$ 数有多少带含 $k$ 的素因子。对每个 $A>0$ 可选充分大的固定 $K$，使
\[
 \boxed{\sum_{\substack{q\le N^\sigma\\(q,N)=1}}
 \max_{y<N}\left|\sum_{\substack{n\le y,\ q\mid N-n\\W((N-n)/q)\ge K}}
 \Lambda(n)\mu(N-n)\right|\ll_{A,\sigma,\epsilon} NL^{-A}.}
 \tag{R2}
\]
这是总和，且标记只考察 $k=(N-n)/q$。$K$ 不随 $N$ 增长，但随目标精度选取。这一步不对无标记部分作正负抵消假设。

## 2　截断整除和在带数限制下的处理

令 $D\le N^{1/2-\rho}$，$0<\rho<1/2$ 固定，$|b_d|\le L^{C}$，$F(n)=\sum_{d\mid n,\ d\le D} b_d$。我们证明 (R2) 左边将 $\Lambda$ 换为 $F$ 后，对任意固定 $K$ 有任意对数节省，且 $W\ge K$、$W<K$ 两者皆可。完整无条件筛选的 $F$ 由 F1_TypeII.md (T1) 处理，这里“无条件筛选”指不施加 $W$ 条件，仍用 GRH。只需处理 $W(k)<K$。

把占据的素数带集合固定为 $\mathcal E$，$|\mathcal E|<K$。对其中每个带用 $1_{p\mid k\text{ 对某个带内素数}}=1-1_{\text{整带皆不整除}}$，其余带直接禁用。得到 $O_K((1+\log L)^K)$ 项，各为
\[
 \mu(q)1_{(q,k)=1}\mu(k)1_{(k,\Pi)=1},\qquad
 \mu(k)1_{(k,\Pi)=1}
 =\sum_{\substack{a\mid k\\p\mid a\Rightarrow p\mid\Pi}}\mu(k/a).
 \tag{R3}
\]
$\Pi$ 是若干完整带的素数之积，故 $(a,N)=1$，$a$ 可含平方因子。等式逐素数幂成立，未将 $\Pi$ 当小导子使用。

取 $0<\lambda<\min(\rho, (1-\sigma)/2)$。对 $a>N^\lambda$，Rankin 估计给
\[
 \sum_{\substack{a>N^\lambda\\p\mid a\Rightarrow p\mid\Pi}}\frac1a
 \le \exp(-\lambda L^{1-\theta})
     \prod_{p\mid\Pi}(1-p^{-1+L^{-\theta}})^{-1}
 \ll L^{O(1)}\exp(-\lambda L^{1-\theta}).
\]
所以含有这种因子的 $N-n$ 至多 $N L^{O(1)}\exp(-\lambda L^{1-\theta})$ 个。每个 $n$ 的选择重数与权总和至多 $L^C\tau(n)\tau(N-n)^2$，由 Cauchy 和固定次约数矩可无害删去尾部。

固定 $a\le N^\lambda$，写 $k=aw$，只考虑 $(q,a)=1$。对 $q\sim Q$ 独立选截点和相位。若 $d\mid n$，令 $g=(d,N),e=d/g$，由 $n=N-aqw$、$(aq,N)=1$ 得 $w=gu$，$(e,N/g)=1$。若 $g$ 非平方自由则 $\mu(w)=0$。否则
\[
 \mu(w)1_{(w,q)=1}
 =\mu(g)\mu(u)1_{(u,g)=1}\sum_{b\mid(q,u)}\mu(b).
\]
取 $q=bv,\ u=bz$，$\mu(b)\mu(bz)=\mu^2(b)\mu(z)1_{(z,b)=1}$，并有
\[
 ab^2vz\equiv N/g\bmod e,\quad
 v\asymp Q/b,\quad z\le Z=N/(agbQ).
\]
若 $(ab,e)>1$ 则无项。$z$ 的截点区间只依赖固定量及 $v$。完全按 F1_TypeII.md 第 1.2 节在半整数端点用 Perron，模 $e$ 展开乘法特征。$z$ 和由 (T3) 为 $O(N^{o(1)}\sqrt Z)$，$v$ 权可任意且有界，含 $1_{(q,a)=1}$。若 $e=fr$ 且 $r\sim R$ 是导子，固定 $f$ 后 $1_{(v,f)=1}$ 与导子无关。由 (T2) 及 Cauchy，固定 $a,g,b,f,R$ 的代价至多
\[
 N^{o(1)}\frac{\sqrt Z}{f}
 \sqrt{(R^2+2Q/b)2Q/b}
 \ll \frac{N^{1/2+o(1)}}{bf\sqrt{ag}}(R+\sqrt Q).
\]
对 $R\le D/(fg)$、$f,b$ 及 $g\mid N$ 求和，再对 $a\le N^\lambda$ 求和，有
\[
 \ll N^{1/2+\lambda/2+o(1)}(D+\sqrt Q).
\]
这是固定幂省。对 $Q$ 二进合并及对 (R3) 的展开求和仍足够。证明没有在 $q$ 上先取内层绝对值，也未把 $\mu(aw)$ 误当成 $\mu(a)\mu(w)$。允许 $F(n)$ 再乘 $\log n$，按原逐模最大值分部求和。

## 3　Vaughan 合并

用 $U=V=N^{1/5}$ 的恒等式
\[
 \Lambda=\Lambda_{\le V}+\mu_{\le U}*\log
 -\mu_{\le U}*\Lambda_{\le V}*1+\mu_{>U}*\Lambda_{>V}*1.
\]
第一项总贡献 $\le VN^{o(1)}$。第二项用 $\log(n/d)=\log n-\log d$，第三项合并 $h=d\ell\le UV=N^{2/5}$，系数模长至多 $\log h$，两项均由第 2 节给任意对数节省。第四项在 $W(k)\ge K$ 时正由 F1_moments.md 命题 A 的 (1) 给出同样精度。那里允许任意 $q$ 子集、$d>U,\ell>V$ 和全体 $j$，且已保留逐模数独立截断。于是得到 (R2)。若只问第四项本身，对每个模数子集，整个第四项与完整 $\Lambda$ 在相应最大绝对和下由 (T4) 相差固定幂省，故它也有 (R1) 的估计。

## 4　其余 k 的筛上界

对每个 $q\le N^\sigma,\ (q,N)=1$，记 $Z=N/q$。我们证明正项上界
\[
 \sum_{\substack{1\le k<Z\\ W(k)<K}}\Lambda(N-qk)
 \ll_{\epsilon,\sigma,K} Z L^{-1/2+\epsilon}.
 \tag{R4}
\]
为使 (R4) 连逐 $q$ 也成立，先处理高次素数幂。取固定 $0<\nu<(1-\sigma)/4$。底数 $p\le N^\nu$ 的幂（含一次幂）总数 $O(N^\nu L)$；若 $p>N^\nu$，指数 $2\le j\le 1/\nu$。对固定 $j$，单位群上 $x^j=N\bmod q$ 至多有 $O_j(j^{2\omega(q)})=N^{o(1)}$ 个解类。对奇素数幂用单位群循环性，对 2 的幂用至多两个循环群的直积，$q=1$ 直接计数。因此这部分至多 $N^{o(1)}(1+\sqrt N/q)$ 个，乘 $L$ 仍有相对幂省。若只需 (R1)，也可对全部 $q$ 直接用 $O(N^{1/2+o(1)})$。

留下 $n=N-qk>N^\nu$ 为素数。$W(k)<K$ 意味着可选至多 $K-1$ 个例外带，其余带内的全部素数都不整除 $k$。选择数 $O_K((1+\log L)^K)$。对每次选择，禁用的素数集合记为 $\mathcal P$，素数倒数和为 $(\gamma+o(1))\log L$。取固定 $0<\zeta<\epsilon/4$，$1-\zeta>\theta$，再筛除 $N-qk$ 的所有小于等于 $Y=\exp(L^{1-\zeta})$ 的素因子。对每个 $p\le Y$，剔除的模 $p$ 类数恰为
\[
 \nu_p=1_{p\nmid q}+1_{p\in\mathcal P}.
\]
因 $q$ 与 $N$ 互素，$p\mid q$ 时无根；而带素数不整除 $N$，所以两种根出现时必然不同。$p=2$ 不在带内。若 $k=0\bmod p$ 是禁类，指的是 $p\in\mathcal P$ 或第一条的根为零，不作重复计数。

按不同素数事件用偶数阶 $2r\asymp C_1\log L$ 的 Bonferroni 上界。由 CRT，每个筛因子 $d$ 的计数为 $Z\prod_{p\mid d}(\nu_p/p)+O(2^{\omega(d)})$。$d\le Y^{2r}=N^{o(1)}$，总误差 $N^{o(1)}$，对 $Z\ge N^{1-\sigma}$ 充分。主乘子至多
\[
 \prod_{p\le Y}(1-\nu_p/p)+
 \frac{(\sum_{p\le Y}\nu_p/p)^{2r+1}}{(2r+1)!}
 \ll L^{-1+\zeta-\gamma+o(1)}.
\]
这里 $C_1$ 取足够大；$\sum_{p\mid q}1/p=O(\log\log L+1)$ 由在 $L^2$ 处分开得到，且 $\sum_{p\le Y}1/p=(1-\zeta)\log L+O(1)$。最后乘素数权上界 $L$ 和例外带选择数，得到 (R4)。对 $q\sim Q$ 求和，$\sum 1/q=O(1)$，由 (R2) 证 (R1)。

特别地，对每个固定 $B$，利用 (R2) 时多取 $B+2$ 个对数精度，可得
\[
 \max_{y<N}|T_q(y)|\ll_{B,\epsilon} (N/q)L^{-1/2+\epsilon}
 \qquad(q\le L^B,\ (q,N)=1).
\]
这里对数节省的指数仍达不到任意 $A$。本推论利用真实 $\Lambda$ 的素数幂支撑；把 $d,\ell$ 限为单块后不能直接用 (R4) 替换该块的权。

## 5　未闭合的估计

原题对角版依 F1_proof.md (1)–(2) 与未中心化总和的任意对数节省等价。结合 (R2)，只需且仍需对每个 $A$、为该精度选定的 $K$ 估计
\[
 \sum_{\substack{q\le N^\sigma\\(q,N)=1}}\max_{y<N}
 \left|\sum_{\substack{n\le y,\ q\mid N-n\\W((N-n)/q)<K}}
 \Lambda(n)\mu(N-n)\right|\ll_A NL^{-A}
 \tag{R5}
\]
其中某个固定 $1/2<\sigma<1$。上述必要性与充分性针对整个精度族，$K$ 与 (R2) 同步选取。已证的正项计数 (R4) 只控制 (R5) 的单尺度到 $N L^{-1/2+\epsilon}$，不看到剩余符号。例如 $k$ 自身为大素数或两个远大于 $\exp(L^\theta)$ 的素数之积，就没有可供有限矩取出的标记。需要继续在这一部分建立抵消。

本文的 $o(N)$ 结论均未给有效起点。主引理所用外部来源、实际打开的版本和未查阅的转引原文见 F1_moments.md 第 1 节。这里的卷积、截断及筛估计均已给出推导。

## 6　模数权可乘时，另一侧也能筛掉

设 $|\lambda(q)|\le1$ 是任意乘性函数，可随 $N$ 变化。允许 $q\le N^\sigma$ 限于一个区间 $\mathcal J$，所有 $q$ 共用截点 $y$。对 $K$ 充分大，有
\[
 \max_{y<N}\left|
 \sum_{\substack{q\in\mathcal J\\(q,N)=1}}\lambda(q)
 \sum_{\substack{n\le y,\ q\mid N-n\\
           \max(W(q),W((N-n)/q))\ge K}}
 \Lambda(n)\mu(N-n)\right|\ll_A NL^{-A}.
 \tag{R6}
\]
也允许在 $\lambda(q)$ 上乘 $\log q$，更一般允许总变差和上确界之和为固定对数幂的标量权，增加预选精度即可。$W(q)\ge K$ 时仍要求共用截点，不能把独立的 $y_q$ 并入 $\lambda$。

先按 (R2) 去掉 $W(k)\ge K$。再以 $W(q)\ge K,W(k)<K$ 为限制展开 Vaughan。前三项由第 2–3 节直接给出，因为 $W(q)$ 只限制外层模数。对第四项，在 $q$ 的前 $K$ 个占据带中各取一个素数，令积为 $a$，写 $q=av$。沿用 F1_moments.md 第 2 节的权 $\rho_{\mathcal T}(v)$，在没有带素数 $p$ 满足 $p^2\mid N-n$ 的情况下，所有选法总权恰为 1，且
\[
 \lambda(q)\mu(qk)=\left(\prod_{p\mid a}-\lambda(p)\right)\lambda(v)\mu(vk).
\]
带内平方例外至多 $O(N\exp(-L^\kappa))$ 个 $N-n$，删除和加回时用固定次约数矩吸收全部权。令 $h=vk$，$W(k)<K$、$(v,N)=1$ 及 $v$ 和 $k$ 的权都进入 $g(h)$，其模长至多 $\tau(h)$。$av\in\mathcal J$ 用半整数 Perron 条件分离，共用 $n\le y$ 用 $ah\ge N-y$ 同样处理。落在 $a$ 上的是各素数独立虚幂、缓变实幂和 $-\lambda(p)$，每个模长至多 1 的因子都能写为两个模长 1 复数的均值。故 F1_moments.md (2) 适用，证明 (R6)。

若 $\mathcal J\subset[Q,2Q)$，未抽取的部分由 (R4) 乘以
\[
 \sum_{\substack{q\in[Q,2Q)\\W(q)<K}}\frac1q\ll L^{-1/2+\epsilon}
 \quad\text{当 }Q\ge N^\xi,\quad \xi>0\text{ 固定}
\]
控制。此式对各例外带组合用第 4 节的一维筛（只禁止 $q$ 的素因子）立得。于是乘性权和在该单段上达到 $O_{\xi,\epsilon}(NL^{-1+\epsilon})$（调整原 $\epsilon$），不带额外对数权。若取 $\lambda=\mu$ 并再乘 $\log q$，这一界单独不足以得到 $o(N)$。

(R6) 精确地将 F1_proof.md (8) 的带符号误差限制到 $W(q)<K,W(k)<K$，其中必有 $W(N-n)<2K$。这里只断言被保留的对属于该集合，不把一个属于该集合的 $n$ 的全部约数都擅自加回。
