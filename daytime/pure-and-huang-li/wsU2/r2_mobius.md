# 单个乘数上的莫比乌斯相关与 $X^{5/2+o(1)}$ 总均方界

## 1. 结论

本文按任务书采用 GRH。未查阅外部文献。主要估计是未经分组的 $X^{5/2+o(1)}$ 总均方界。它还不能排除单个偶数的例外。文末的附加条件给出排除例外所需的一个明确尺度。

取二次幂 $X$，$I_X=(X/2,X]\cap2\mathbb Z$，$L=\log X$，

$$
D=\lfloor\sqrt X\exp(-\sqrt L/2)\rfloor,\qquad U=\lfloor X/D\rfloor .
$$

只考虑 $D\ge1$。把 $\Lambda$ 在 $[1,X]$ 外置零。对 $2\le m\le U$ 记

$$
S_m(N)=\sum_{D<k,\ mk<N}\mu(k)\Lambda(N-mk),\qquad
V_N=\sum_{m=2}^U m|S_m(N)|^2,\qquad
V_N^-=\sum_{m=2}^U m\max(-S_m(N),0)^2.
$$

每一行用确切的 $m$，平方前没有在不同 $m$ 之间求和。只需测量补数 $mk$ 为合数的素数幂。记

$$
\mathfrak S(N)=\prod_{p\mid N}(1-1/p)^{-1}
\prod_{p\nmid N}\big(1-(p-1)^{-2}\big),\qquad
G(N)=\sum_{\substack{p+p'=N\\p,p'\ {\rm prime}}}\log p\log p',
$$

乘积取遍素数，有序配对允许相同素数。以下在给定 GRH 下证明

$$
\boxed{\begin{aligned}
\sum_{N\in I_X}V_N&\ll X^{5/2+o(1)},\\
G(N)&=N\mathfrak S(N)+\sum_{m=2}^U(\log m)S_m(N)+o(X).
\end{aligned}}\tag{1}
$$

第二式的误差对所有 $N\in I_X$ 一致。由于 $\mathfrak S(N)\ge c_0>0$，

$$
G(N)\ge N\mathfrak S(N)-o(X)-\sqrt{J_X V_N^-},
\qquad
J_X=\sum_{m=2}^U\frac{(\log m)^2}{m}\sim L^3/24 .\tag{2}
$$

例如，$V_N^->X^2/L^4$ 的例外中心至多有 $X^{1/2+o(1)}$ 个。若 $p>2$ 是任意固定实数，并且对某个固定 $0\le\kappa<p/2-1$ 有

$$
\boxed{\displaystyle
\frac1{|I_X|}\sum_{N\in I_X}(V_N^-)^p
\ll X^\kappa\left(\frac1{|I_X|}\sum_{N\in I_X}V_N^-\right)^p,}\tag{C}
$$

则由 (1) 得

$$
\max_{N\in I_X}V_N^-\ll X^{3/2+(1+\kappa)/p+o(1)}=o(X^2/L^4).
$$

代入 (2) 即得每个充分大偶数的有序配对数至少为 $(1-o(1))N\mathfrak S(N)/\log^2 N$。在 (C) 中用 $V_N$ 同时替换两边的 $V_N^-$ 也足够。取 $p=3$ 时允许任意固定 $\kappa<1/2$。未证明 (C)。它要求一个非负数列的归一化矩增长受限，不能从已有一阶矩直接推出。

## 2. 频率上一致的莫比乌斯估计

以下 $e(u)=\exp(2\pi i u)$。记号 $X^{o(1)}$ 表示可对每个固定 $\epsilon>0$ 用 $O_\epsilon(X^\epsilon)$ 代替。需要证明对任意 $M,K\ge1$，$MK\le X$ 和区间 $\mathcal J\subset(K,2K]$，

$$
\boxed{\displaystyle
\sup_{\alpha\in\mathbb R}
\sum_{M<m\le2M}\left|\sum_{k\in\mathcal J}\mu(k)e(mk\alpha)\right|^2
\ll K(M+\sqrt X)X^{o(1)}.}\tag{3}
$$

在本稿的应用中 $M\le X^{1/2+o(1)}$。证明保留每个 $m$ 的完整内和，不对内项逐一取绝对值。

### 2.1 GRH 给出的倒数界

对模 $q$ 的任意 Dirichlet 特征 $\chi$，包括非本原特征，在固定 $\sigma_0>1/2$、$\sigma\ge\sigma_0$ 上有

$$
\left|1/L(\sigma+it,\chi)\right|
\ll_{\sigma_0,\epsilon}(q(2+|t|))^\epsilon
\quad\text{对每个 }\epsilon>0 .\tag{4}
$$

这里 $L(s,\chi)$ 表示 Dirichlet 函数。简述从 GRH 到 (4) 的推导。取

$$
F(s)=L(s,\chi)\left((s-1)/s\right)^{1_{\chi=\chi_0}} .
$$

由 GRH 及实部为一处的无零性，$F$ 在 $\Re s>1/2$ 解析且无零。实部为一处也可用本目录 r2_window.md 第 4.1 节的非负系数论证。只需考虑 $\tfrac12<\sigma_0<1$。在以 $2+it$ 为中心、任一固定半径小于 $3/2$ 的圆盘内，$\log|F(s)|\le C\log(q(2+|t|))$。对非主特征这由周期部分和 $\ll q$ 分部求和即得。对主特征，将 $\zeta$ 的极点去掉后用积分表达式，再乘有限个 Euler 因子即可。

取 $\log F$ 在圆心与绝对收敛的 Euler 积一致的分支。在半径 $1/4$ 内其模有绝对常数上界。任选 $2-\sigma_0<R_1<R_2<3/2$，由实部上界在半径 $R_1$ 内有 $|\log F|\ll_{\sigma_0}\log(q(2+|t|))$。这一步可令 $g$ 为减去圆心值的对数，对 $g/(2A-g)$ 用 Schwarz 引理，其中 $A$ 是半径 $R_2$ 上 $\Re g$ 的正上界。对解析函数 $\log F$ 在半径 $1/4,2-\sigma_0,R_1$ 使用三圆定理，可得其在中间圆盘内的模为 $O_{\sigma_0}((\log(q(2+|t|)))^\theta)$，其中 $\theta<1$。取指数即得 (4)，圆盘右侧的剩余范围用 Euler 积直接处理。

令 $M_\chi(x)=\sum_{n\le x}\mu(n)\chi(n)$。由 (4)，

$$
M_\chi(x)\ll_\epsilon \sqrt x\,(qx)^\epsilon,\qquad x\ge1.\tag{5}
$$

具体地，在 $x_0=\lfloor x\rfloor+1/2$ 对 $1/L(s,\chi)$ 用截断 Perron 积分，取实部 $1+1/\log(2x_0)$、高度 $(2qx_0)^4$。由于系数模至多为一，截断核误差为 $O(x_0\log(2x_0)/(2qx_0)^4)$，可按 $n$ 是否在 $[x_0/2,2x_0]$ 内分别用调和级数和绝对收敛级数估计。将积分线移到 $1/2+\epsilon/4$，在 (4) 中取指数 $\epsilon/100$。水平边有高度倒数，竖边对 $1/|s|$ 积分只损失一个对数，得到 (5)。主特征的极点在倒数中变成零点，无留数。

### 2.2 扭曲莫比乌斯和的局部平方积分

对 $1\le K\le X,\ q\le X$ 及 $0<h\le K/4$，有

$$
\int_{K/2}^{2K}|M_\chi(x+h)-M_\chi(x)|^2\,dx
\ll K h X^{o(1)}.\tag{6}
$$

当 $h<1$，每个区间至多有一项，对起点积分即可。其余情形取 $\sigma=1/2+\epsilon$，$0<\epsilon<1/8$ 固定。由 (5) 取更小指数，$x^{-\sigma}M_\chi(x)$ 关于 $dx/x$ 绝对可积且平方可积，其 Mellin 变换为

$$
\int_0^\infty M_\chi(x)x^{-\sigma-it}\frac{dx}{x}
=\frac1{(\sigma+it)L(\sigma+it,\chi)} .
$$

等式先由绝对收敛级数在 $\Re s>1$ 得到，再由积分的解析延拓得到。可在平方积分意义下反演。取 $T_0=K/h$，对 $|t|\le T_0$ 的部分在做差时使用

$$
\frac{(x+h)^s-x^s}{s}=\int_0^h(x+u)^{s-1}\,du.
$$

对 $u$ 用柯西不等式，再对 $x+u$ 用 Mellin Plancherel，低频部分的平方积分至多为

$$
\ll h^2 K^{2\sigma-1}\int_{|t|\le T_0}|1/L(\sigma+it,\chi)|^2\,dt
\ll_\epsilon h^2 T_0 X^{O(\epsilon)}.
$$

高频部分对 $x$ 和 $x+h$ 分别用 Plancherel，所得平方积分至多为

$$
\ll K^{2\sigma+1}\int_{|t|>T_0}
\frac{|1/L(\sigma+it,\chi)|^2}{|\sigma+it|^2}\,dt
\ll_\epsilon K^2T_0^{-1} X^{O(\epsilon)}.
$$

最后一步用 (4) 并积分 $t^{-2+2\epsilon}$。两个主尺度都为 $Kh$，$\epsilon$ 可任意小，证明 (6)。

对区间 $\mathcal J\subset(K,2K]$ 和任意 $T\ge1$，有

$$
\int_{|v|\le T}
\left|\sum_{k\in\mathcal J}\mu(k)\chi(k)e(vk/K)\right|^2dv
\ll KT X^{o(1)}.\tag{7}
$$

为此取 $h=K/(4T)$，把 (6) 中的求和限制到 $\mathcal J$。跨端点的起点集合长度 $\le2h$，每个部分和由 (5) 至多 $O(\sqrt K X^{o(1)})$，故全实线上的平方积分仍 $\ll KhX^{o(1)}$。对实起点使用普通 Fourier Plancherel，这个积分等于

$$
\int_{\mathbb R}
\left|\sum_{k\in\mathcal J}\mu(k)\chi(k)e(k\xi)\right|^2
\left|\int_0^h e(x\xi)\,dx\right|^2d\xi .
$$

在 $|\xi|\le T/K$ 上，第二因子 $\gg h^2$。换元 $v=K\xi$ 即得 (7)。在内和中另乘 $k/K$ 仍有同一界，只需对区间初段分部求和，再用积分三角不等式。若尺度 $1/2\le K<1$，区间只可能有一个整数，(7) 直接成立。

### 2.3 剩余类平均和频率取样

由有理逼近，取 $(a,q)=1,\ q\le\lceil\sqrt X\rceil$，

$$
\alpha=a/q+\beta,\qquad |\beta|\le1/(q\lceil\sqrt X\rceil).
$$

对全部 $r\bmod q$，包括非既约的类，定义

$$
B_r(v)=\sum_{k\in\mathcal J}\mu(k)e(ark/q+vk/K).
$$

利用 (7) 得到

$$
\sum_{r\bmod q}\int_{|v|\le T}(|B_r(v)|^2+|B_r'(v)|^2)\,dv
\ll qKT X^{o(1)}.\tag{8}
$$

为核查非既约项，先按 $(k,q)=d$ 分开，取 $k=d\ell$，$Q_d=q/d$。只有 $\mu(d)\ne0$ 才有贡献，这时 $\mu(k)=\mu(d)\mu(\ell)\mathbf1_{(\ell,d)=1}$，还须 $(\ell,Q_d)=1$。两个限制合起来是 $(\ell,q)=1$。对固定 $d$ 令 $b_\ell=\mu(\ell)\mathbf1_{(\ell,q)=1}e(v\ell/(K/d))\mathbf1_{d\ell\in\mathcal J}$。由加法和乘法正交性，

$$
\begin{aligned}
\sum_{r\bmod q}\left|\sum_\ell b_\ell e(ar\ell/Q_d)\right|^2
&=q\sum_{u\bmod Q_d}^*\left|\sum_{\ell\equiv u\bmod Q_d}b_\ell\right|^2\\
&=\frac{q}{\varphi(Q_d)}
\sum_{\chi\bmod Q_d}\left|\sum_\ell b_\ell\chi(\ell)\right|^2 .
\end{aligned}
$$

$\chi(\ell)\mathbf1_{(\ell,q)=1}$ 就是诱导到模 $q$ 的特征。每个内和取平方积分后，由 (7) 至多为 $(K/d)T X^{o(1)}$。若 $d>2K$ 则没有项。对 $d\mid q$ 用柯西不等式至多损失 $\tau(q)=X^{o(1)}$，故得 (8) 的第一部分。导数只引入 $2\pi i k/K$，由 (7) 的加权版本得到第二部分。

取 $T=1+MK|\beta|$。对 $m\equiv r\bmod q$ 且 $M<m\le2M$，考察样点 $v_m=mK\beta$。任意长度一的区间内，这些样点带重数至多有

$$
O\left(1+\frac M{qT}\right)
$$

个。当 $MK|\beta|\le1$ 时直接数该类整数，当 $MK|\beta|>1$ 时使用样点间距 $qK|\beta|$。在每个单位区间 $J$ 上有 $\sup_J|B_r|^2\ll\int_J(|B_r|^2+|B_r'|^2)$，可由微积分基本定理和柯西不等式得到。全部样点的单位区间包含在 $[-3T,3T]$ 内。由 (8)，

$$
\sum_{M<m\le2M}|B_{m\bmod q}(mK\beta)|^2
\ll (1+M/(qT)) qKT X^{o(1)}
\ll K(M+\sqrt X)X^{o(1)}.
$$

最后一步用了 $qT\le\lceil\sqrt X\rceil+MK/\lceil\sqrt X\rceil$。左侧正是 (3) 的内和平方和。

## 3. 对中心求和

按 $M<m\le\min(2M,U)$ 分块，$M=1,2,4,\ldots$。对这一整块，把 $k$ 的范围统一为 $D<k\le X/M$。这一步对 $N\in I_X$ 的 $S_m(N)$ 不产生任何误差，因为 $mk\ge N$ 时 $\Lambda(N-mk)=0$。先统一范围，再将中心求和扩大到全体整数。把 $k$ 区间再按 $K<k\le2K$ 分成 $O(L)$ 块，末块允许截短。对这些块用柯西不等式损失 $O(L)$。每一块由 Parseval 得

$$
\begin{aligned}
&\sum_{N\in\mathbb Z}\sum_{M<m\le\min(2M,U)}
m\left|\sum_{k\in\mathcal J}\mu(k)\Lambda(N-mk)\right|^2\\
&\qquad\le 2M\int_0^1|\widehat\Lambda(\alpha)|^2
\sum_{M<m\le2M}\left|\sum_{k\in\mathcal J}\mu(k)e(mk\alpha)\right|^2d\alpha\\
&\qquad\ll MK(M+\sqrt X)X^{1+o(1)}\ll X^{5/2+o(1)} .
\end{aligned}
$$

此处 $\widehat\Lambda(\alpha)=\sum_{1\le n\le X}\Lambda(n)e(n\alpha)$，$\int|\widehat\Lambda|^2\le XL^2$，且 $MK\le X$、$M\le U=X^{1/2+o(1)}$。块数只损失对数幂。(1) 的第一式得证。这个结论对任意平方和至多 $X^{1+o(1)}$ 的输入序列代替 $\Lambda$ 仍成立。

## 4. 逐个中心的主项

恒等式 $\Lambda=\mu*\log$ 用普通未改权的自然对数。对 $N\in I_X$，有

$$
\sum_{1\le n<N}\Lambda(n)\Lambda(N-n)
=\sum_{d\le D}\mu(d)\sum_{m\ge1}\log m\,\Lambda(N-dm)
+\sum_{m=2}^U(\log m)S_m(N).\tag{9}
$$

$m=1$ 的权为零，第二项中的补数 $mk$ 全是合数。若从一个真配对中删除素数 $p$，第一端 $\Lambda(p)$ 会改变，右侧在 $n=p$ 处仍由真实 $\mu$ 与 $\log$ 给出 $\log p$。若只更改第一端的合数权，$\mu*\log$ 仍在相应点给出真实素数幂权或零，等式也失效。第二端的进程估计和附加矩条件同样是针对真实的 $\Lambda$。

令 $\rho_N(d)=1_{(d,N)=1}d/\varphi(d)$。对进程 $N-dm$ 先在 $m$ 的任意初段使用 GRH 素数进程估计，再对 $\log m$ 分部求和，得到

$$
\sum_{m\ge1}\log m\,\Lambda(N-dm)
=\rho_N(d)\sum_{m<N/d}\log m+O(\sqrt X L^3).
$$

这里使用的 GRH 特征和推论是 $\sum_{n\le x}\chi(n)\Lambda(n)=1_{\chi=\chi_0}x+O(\sqrt X L^2)$，适用于 $q\le X,\ x\le X$。若只采用 r2_variance.md 第 (8) 式在零频的证明，把固定对数幂改为 $L^{O(1)}$ 也足够。非既约类只有模数素因子对应的素数幂，可直接估计。因 $D\sqrt X L^{O(1)}=o(X)$，小 $d$ 总项为

$$
N\sum_{d\le D}\frac{\mu(d)\rho_N(d)}d
   \big(\log N-1-\log d\big)+o(X),
$$

这里使用 $\sum_{m<y}\log m=y(\log y-1)+O(\log(2y))$ 处理取整误差。

为计算主项，写

$$
F_N(s)=\sum_{d\ge1}\frac{\mu(d)\rho_N(d)}{d^s}
=\frac{H_N(s)}{\zeta(s)}\quad(\Re s>1).
$$

若 $H_N$ 的积性系数为 $h_N$，则 $h_N(p^j)=1$ 当 $p\mid N$，其余素数处 $h_N(p^j)=-1/(p-1)$，$j\ge1$。因此

$$
\sum_b |h_N(b)|b^{-3/4}\ll\prod_{p\mid N}(1-p^{-3/4})^{-1}\le X^{o(1)}.
$$

这个乘积上界由 $\omega(N)=o(\log N)$ 以及各因子一致有界即得。由 (5) 取模数一并作卷积，

$$
\left|\sum_{d\le y}\mu(d)\rho_N(d)\right|
\ll y^{3/4}X^{o(1)} .
$$

分部求和允许在 $s=1$ 处逐项取值与求一阶导数，截到 $D$ 的尾项均为 $O(D^{-1/4} L X^{o(1)})$。由 $\zeta$ 在一的留数为一，

$$
F_N(1)=0,\qquad F_N'(1)=H_N(1)=\mathfrak S(N).
$$

于是 (9) 的小 $d$ 项为 $N\mathfrak S(N)+o(X)$。去掉至少有一端为真素数幂的项至多损失 $O(\sqrt X L^3)$，完成 (1)。

## 5. 条件的尺度和局限

对每个中心，所有被测行都避开了该中心的真配对。若只改变第二端中满足 $N-p$ 为素数的素数 $p$ 的权，这个中心的 $S_m(N)$ 逐行不变。其他中心可以改变。条件 (C) 允许个别行和个别中心出现偏差，只限制一个可直接计算的集中程度。它与把尾和本身假定为 $o(X)$ 是不同的测试。没有证明它在形式逻辑上弱于哥德巴赫猜想。

另外还有一个不经分组的二阶条件。写

$$
D_N^*=\sum_{m=2}^U m\sum_{D<k,\ mk<N}\mu(k)^2\Lambda(N-mk)^2,
\qquad W_N=V_N-D_N^* .
$$

显然 $D_N^*\le X U L^2=X^{3/2+o(1)}$。由 (1) 得 $|\overline W|\le X^{3/2+o(1)}$，这里横线表示在 $I_X$ 上取均值。因此只需对某个固定 $\eta>0$ 有

$$
\sum_{N\in I_X}(W_N-\overline W)^2\ll X^{4-\eta}.\tag{C2}
$$

此式推出 $\max_N V_N\ll X^{2-\eta/2}+X^{3/2+o(1)}$。对照尺度可用独立符号精确计算。令 $u<t$，将相同合数补数对的系数合并为

$$
B(t,u)=2\sum_{\substack{2\le m\le U,\ m\mid(t,u)\\u/m>D}}
 m\mu(t/m)\mu(u/m).
$$

则 $W_N=\sum_{u<t<N}B(t,u)\Lambda(N-t)\Lambda(N-u)$。每行给不同的整数补数 $t$ 独立随机符号，其二次矩之和为

$$
\mathcal B_X=\sum_{N\in I_X}\sum_{u<t<N}B(t,u)^2\Lambda(N-t)^2\Lambda(N-u)^2
\ll X^{7/2+o(1)}.
$$

最后一步由 $B(t,u)^2\le 4\tau(t)\sum_{m\mid(t,u),\ m\le U}m^2$ 以及 $\sum_{m\le U}m^2(X/m)^2\le X^2U$ 得出。因而允许实测的中心化二次矩至多为 $O(X^\gamma\mathcal B_X)$，其中任意固定 $\gamma<1/2$ 即足够。符号模型只是比较尺度，未证明真实序列具有所需性质。

### 5.1 可以排除所有固定的小乘数

令 $Y=\lfloor\exp(\sqrt L/4)\rfloor$，暂时保持第 1 节的 $D,U$ 不变。定义

$$
a_Y(m)=\log m-\sum_{\substack{e\mid m\\e\le Y}}\Lambda(e)
      =\sum_{\substack{e\mid m\\e>Y}}\Lambda(e).
$$

$a_Y$ 在 $m\le Y$ 时恒为零，且 $0\le a_Y(m)\le\log m$。由真值恒等式 $1*\Lambda=\log$ 得

$$
\mu*a_Y=\Lambda\mathbf1_{n>Y}.
$$

所以在 (9) 中将 $\log m$ 改为 $a_Y(m)$，只需从左端删去 $n\le Y$ 的项，其总量至多 $Y L^2$。小 $d$ 部分需要从原主项扣除

$$
\sum_{d\le D}\mu(d)\sum_{e\le Y}\Lambda(e)
\sum_{b\ge1}\Lambda(N-deb)
=N\sum_{e\le Y}\frac{\Lambda(e)}e
\sum_{d\le D}\frac{\mu(d)\rho_N(de)}{d}
+O(DY\sqrt X L^{O(1)}).
$$

这里 $DY\sqrt X L^{O(1)}=o(X)$。当 $(e,N)>1$ 时内层主项为零。当 $(e,N)=1$ 时，把 $\rho_N(e)$ 提出，第 4 节 $H_N$ 的积性系数只需在 $p\mid e$ 处将 $h_N(p^j)$ 改为零，$j\ge1$。因为 $p$ 已在 $e$ 中，$d$ 再含 $p$ 不增加 $de/\varphi(de)$ 的局部因子。改动后的绝对级数上界没有增加，在 $s=1$ 处仍有 $1/\zeta(s)$ 的零点。故一致有

$$
\left|\sum_{d\le D}\frac{\mu(d)\rho_N(de)}d\right|
\ll D^{-1/4}X^{o(1)}.
$$

配合 $\sum_{e\le Y}\Lambda(e)/e\ll L$，扣除的总量为 $o(X)$。得到

$$
G(N)=N\mathfrak S(N)+\sum_{Y<m\le U}a_Y(m)S_m(N)+o(X).\tag{10}
$$

因此可只对

$$
V_{N,Y}^-=\sum_{Y<m\le U}m\max(-S_m(N),0)^2
$$

提出 (C)，条件里的每个固定 $m$ 最终都会被排除。总均方界仍为 $X^{5/2+o(1)}$，(2) 里的 $J_X$ 可以照用。这个版本没有要求任意一个固定乘数上的莫比乌斯与平移素数相关具有逐点消去。两种归一化矩的分母不同，未论证其逻辑强弱。

还可以固定 $0<\rho<1/6$，另取

$$
Y=\lfloor X^\rho\rfloor,\quad
D=\left\lfloor\sqrt X\exp(-\sqrt L/2)/Y\right\rfloor,\quad
U=\lfloor X/D\rfloor
$$

并用新 $D$ 定义 $S_m$。式 (10) 的证明不变。第 3 节用 $M\le X^{1/2+\rho+o(1)}$ 得总均方 $O(X^{5/2+\rho+o(1)})$。三阶条件 (C) 对 $V_{N,Y}^-$ 采用任意固定 $\kappa<1/2-3\rho$ 仍能推出相同的正比例下界。例如 $\rho=1/10$ 时，只需检验 $m>X^{1/10}$ 的单行，均方指数为 $2.60$，三阶集中指数可取任意固定 $0\le\kappa<1/5$。

## 6. 直接求和核算

复现下表可用 `D:/anaconda/python.exe -B -I r2_ungrouped_check.py`。表格取第 1 节未排除固定小乘数的版本。用 Python 标准库双精度计算全部 $I_X$，未使用 FFT。先筛出 $\mu,\Lambda$。对 $m=2,\ldots,U$ 和 $k=D+1,\ldots,\lfloor X/m\rfloor$，枚举使 $N=mk+p^a\in I_X$ 的素数幂，将 $\mu(k)\log p$ 累加至该行。按每个 $m$ 分别取平方并累加。在每个中心只取负部的情形也同样计算。独立先对 $d\le D$ 的各倍数累加 $\mu(d)\log(n/d)$，再按素数幂平移，验证 (9)。所有样本中该恒等式两端的最大绝对差小于 $2.4\cdot10^{-10}$。这是浮点交叉核算。

表中 $K_3(V)=\operatorname{mean}(V^3)/\operatorname{mean}(V)^3$。为避免把相对矩与绝对门槛混淆，另列 $T_X=\sum_{N\in I_X}(J_X V_N^-/N^2)^3$。若所有充分大 $X$ 满足 $T_X=o(1)$，也足以给出正下界。小样本上的 $T_X$ 远大于一。

| $X$ | $D$ | $U$ | $\operatorname{mean}(V)/X^{3/2}$ | $K_3(V)$ | $K_3(V^-)$ | $K_3(V^-)/X^{1/4}$ | $T_X$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 4 | 64 | 2.97330 | 2.20453 | 2.21606 | 0.55402 | 38617 |
| 512 | 6 | 85 | 2.87354 | 2.89982 | 2.96867 | 0.62409 | 57132 |
| 1024 | 8 | 128 | 2.98555 | 3.92467 | 4.40029 | 0.77787 | 138765 |
| 2048 | 11 | 186 | 3.55261 | 4.23824 | 5.72349 | 0.85080 | 358541 |
| 4096 | 15 | 273 | 4.26832 | 4.60805 | 5.81796 | 0.72724 | 927212 |
| 8192 | 20 | 409 | 4.27380 | 5.52154 | 10.64614 | 1.11904 | 1392568 |
| 16384 | 26 | 630 | 5.26975 | 6.07903 | 10.64095 | 0.94054 | 3989796 |
| 32768 | 36 | 910 | 6.19648 | 5.81310 | 9.86465 | 0.73319 | 7214796 |

实际核算的是有限样本内的归一化矩。它们不证明 (C)，也没有给出足够小的逐点绝对误差。估计 (1) 对所有足够大的 $X$ 没有在本文中算出可供小样本使用的显式常数。
