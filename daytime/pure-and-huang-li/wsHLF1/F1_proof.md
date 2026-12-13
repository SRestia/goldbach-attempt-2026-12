# F1　反射扭曲和的端点、中央约数与例外集

**未闭合。** 以下推导允许 Dirichlet GRH，包括黎曼 ζ 函数的情形。第 5 节是逐个偶数的部分结论，第 6 节是平均结论。二者都留下第 7 节的断点。本文不主张结果的优先权。

## 1　原题与量词

取充分大的偶数 $N$，记 $L=\log N$，$\Lambda$ 为冯·曼戈尔特函数，$\mu$ 为莫比乌斯函数。记
\[
T_{q,a}(y)=\sum_{\substack{1\le n\le y\\ n\equiv a\bmod q}}\Lambda(n)\mu(N-n),\qquad
T_q(y)=T_{q,N}(y),\qquad T(y)=T_1(y).
\]
各最大值只需在整数 $0\le y<N$ 上取。用 $\varphi$ 表示欧拉函数。

[Huang–Li，arXiv:2005.03811v2，第 4–5 页](https://arxiv.org/pdf/2005.03811) 给出的完整假设是对每个 $A>0$，
\[
\sum_{q\le N^\sigma}\max_{y<N}\max_{(a,q)=1}
\left|T_{q,a}(y)-\frac{T(y)}{\varphi(q)}\right|\ll_{A,\sigma}NL^{-A}.
\]
普通 EH 的定义用 $y\le N$、$\Lambda(n)$ 与 $y/\varphi(q)$。推论 1 配对的两个上界是 $N^\theta L^{12+\varepsilon}$ 和 $N^{1-\theta}$，$0<\theta<1$。作者在第 5 页明确说明两处都只需 $a=N$ 的可逆类。以下研究任务书指定的对角版本，固定 $1/2<\sigma<1$，$Q=N^\sigma$，
\[
D_N(Q)=\sum_{\substack{q\le Q\\(q,N)=1}}\max_{y<N}
\left|T_q(y)-T(y)/\varphi(q)\right|,\quad
U_N(Q)=\sum_{\substack{q\le Q\\(q,N)=1}}\max_{y<N}|T_q(y)|.
\tag{1}
\]

[Moya，Zenodo 21939906](https://zenodo.org/records/21939906) 引理 4.1 和定义 5.1 的截点是严格的 $n<N-\alpha k$，$k<(N-1)/\alpha$。同文定义的两个误差为在此截点对 $\Lambda(n)\mu(N-n)$ 和 $\Lambda(n)\mu(N-n)\log(N-n)$ 分别作同样的中心化，前者在模数求和时再乘 $\log(2k)$。分部求和至多损失 $O(L)$，故原假设蕴含该条件。对原文 (18) 的切分，不能直接抹掉移动截点。下文另选切法，移动依赖由普通素数分布处理。

### 平方模数的精确作用

存在 $\ell\ll L$ 为素数且 $\ell\nmid N$。事实上 $\sum_{p\le x}\log p\gg x$，可由 $\binom{2m}m\ge4^m/(2m+1)$ 及各素数的指数不超过 $\lfloor\log_p(2m)\rfloor$ 得到，高次幂贡献 $O(\sqrt x\log x)$。若所有小于 $CL$ 的素数都整除 $N$，取足够大的绝对常数 $C$ 即矛盾。故对任意固定正幂上界 $Q$，有
\[
\max_y|T(y)|\le\varphi(\ell^2)D_N(Q)\ll L^2D_N(Q).
\]
这是因为 $T_{\ell^2}=0$。由 $q/\varphi(q)=\sum_{d\mid q}\mu^2(d)/\varphi(d)$ 和 $\sum_d\mu^2(d)/(d\varphi(d))<\infty$ 有 $\sum_{q\le Q}1/\varphi(q)\ll 1+\log Q$。于是
\[
 U_N(Q)\ll L^3D_N(Q),\qquad D_N(Q)\ll L U_N(Q).
\tag{2}
\]
任意对数精度下两者等价。这里 $U_N$ 包括 $q=1$，$D_N$ 的 $q=1$ 项恒为零。若两边均只取 $y=N-1$，同理成立。

## 2　统一解析输入

只用以下 GRH 推论。对任意固定 $\epsilon>0$，$h\le N$，$(a,h)=1$，$0\le z\le N$，
\[
\sum_{n\le z,\ n\equiv a\bmod h}\Lambda(n)
=\frac{z}{\varphi(h)}+O_\epsilon(N^{1/2+\epsilon}).
\tag{3}
\]
对任意 $\eta,\epsilon>0$，任意 Dirichlet 特征 $\chi\bmod h$，在 $\Re s\ge1/2+\eta$，
\[
 |L(s,\chi)^{-1}|\ll_{\eta,\epsilon}(2h(2+|\Im s|))^\epsilon.
\tag{4}
\]
主特征的极点处把倒数延拓为零。[He–Huang，Acta Arith. 175 (2016)，引理 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740) 的 $\delta=0$ 情形可作参照。这里给出统一证明，避免对本原性有附加要求。

对非主特征令 $F=L(s,\chi)$，对主特征令 $F=(s-1)L(s,\chi)/(s+1)$。在 $\Re s>1/2$ 内 $F$ 全纯无零。非主特征部分和不超过 $h$，分部求和给多项式增长。主特征用
$\zeta(s)=s/(s-1)-s\int_1^\infty\{x\}x^{-1-s}\,dx$
及有限个欧拉因子，同样成立。以 $2+it$ 为中心取半径 $3/2-\eta/4$ 的圆，此处只需 $0<\eta<1/4$。$\Re\log F\ll_\eta\log(2h(2+|t|))$，半径 $1/2$ 内取欧拉积的对数分支有 $\log F=O(1)$。Borel–Carathéodory 将前一界转为半径 $3/2-\eta/2$ 内的模长界，Hadamard 三圆定理再给半径 $3/2-\eta$ 内
$|\log F|\ll_\eta\log(2h(2+|t|))^{c_\eta}$，其中 $c_\eta<1$。指数化得 (4)。Cauchy 导数估计也给 $F'/F\ll_\eta\log(2h(2+|t|))$。

将 Perron 公式用于 $-L'/L$ 或 $1/L$，截点换成 $\lfloor z\rfloor+1/2$，右线 $1+1/\log(2N)$，高度 $N^4$。误差由逐项积分的界
$(x/n)^{1+1/\log(2N)}\min(1,1/(N^4|\log(x/n)|))$
乘以 $1+\log n$ 后求和，为 $O(N^{-3}\log^2(2N))$，其中 $x$ 为半整数截点。该界由无穷竖线的阶跃反演及对两尾分部积分得到。移线至 $1/2+\eta$，两水平边为 $O_\epsilon(N^{-3+\epsilon})$，主特征的对数导数项给留数 $x$。取足够小的 $\eta$ 与 (4) 中的指数，特征正交平均即得 (3)。同理有 $\sum_{n\le x}\mu(n)\ll_\epsilon x^{1/2+\epsilon}$，以及对 $h\le N^{O(1)},x\le N$ 的 $\sum_{n\le x}\mu(n)\chi(n)\ll_\epsilon N^\epsilon\sqrt x$。

## 3　换用互补因子切分

写
\[
 \mathcal R(N)=\sum_{1\le n<N}\Lambda(n)\Lambda(N-n),\quad
 \mathfrak S(N)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
 \prod_{\substack{p\mid N\\p>2}}\frac{p-1}{p-2}.
\]
对偶数 $N$ 有 $\mathfrak S(N)\gg1$ 且 $N/\varphi(N)\ll\mathfrak S(N)$。令 $m=N-n$。插入 $\mu^2(m)$ 只影响高次素数幂，代价 $O(N^{1/2+o(1)})$，因为 $\Lambda$ 恰好支撑于素数幂。计算用
\[
 \mu^2(m)\sum_{d\mid m}\mu(d)\log\frac{m/d}{C}
 =\mu^2(m)\Lambda(m)-1_{m=1}\log C,\qquad
 \mu^2(m)\mu(m/q)=\mu(m)\mu(q)\quad(q\mid m).
\tag{5}
\]
其中 $C>0$ 是常数或随 $N$ 变。第一式用未加权的 $\sum_{d\mid m}\mu(d)=1_{m=1}$ 和普通对数。下文只取 $C=1,\sqrt N$。

### 3.1　普通素数一侧的通用计算

令 $V_m(d)$ 在 $d\le D=N^{1/2-\beta}$ 外为零，$0<\beta<1/2$ 固定。假定其大小及对连续 $m\in[0,N]$ 的总变差均为 $O(L)$，允许跳跃。记
\[
 \mathcal A_N(V)=\sum_{n<N}\Lambda(n)\mu^2(m)\sum_{d\mid m}\mu(d)V_m(d).
\]
则
\[
 \mathcal A_N(V)=
 C_N\int_0^N\sum_{(d,N)=1}a_N(d)V_m(d)\,dm
 +O_\epsilon(N^{1-\beta/2+\epsilon}),
\quad
 C_N=\prod_{p\nmid N}\left(1-\frac1{p(p-1)}\right),\quad
 a_N(d)=\mu(d)\prod_{p\mid d}\frac{p-1}{p^2-p-1}.
\tag{6}
\]
这里 $a_N$ 在 $(d,N)>1$ 处约定为零。证明如下。展开 $\mu^2(m)=\sum_{b^2\mid m}\mu(b)$，截在 $B=N^{\beta/2}$，尾部由 $\tau(m)\ll_\epsilon N^\epsilon$ 和 $\sum_{b>B}N/b^2$ 控制。模数 $[b^2,d]\le N^{1/2}$，每对用 (3) 和分部求和。非互素模数下的 $\Lambda(n)$ 只能来自底数整除 $N$ 的素数幂，每对 $O(L^3)$。误差合计 $\ll_\epsilon BD N^{1/2+\epsilon}$。主项将 $b$ 延至无穷时，利用
\[
 \sum_{d\le D}\frac{(d,b^2)}d\le \tau(b^2)(1+\log D)
\]
和 $k/\varphi(k)\ll_\epsilon k^\epsilon$，误差 $\ll_\epsilon N^{1+\epsilon}/B$。对平方自由 $d$，每个 $p\nmid N$ 的局部因子在 $p\nmid d$ 时为 $1-1/(p(p-1))$，在 $p\mid d$ 时为 $1/(p-1)-1/(p(p-1))=1/p$。相除得 (6)。

写 $\sum a_N(d)d^{-s}=H_N(s)/\zeta(1+s)$。若 $b_p=1_{p\nmid N}(p-1)/(p^2-p-1)$，则 $H_N$ 的局部因子为 $(1-b_pp^{-s})/(1-p^{-1-s})$。$p\nmid N$ 时 $b_p-1/p=O(p^{-3})$，$p\mid N$ 时产生的乘积至多 $\prod_{p\mid N}(1-p^{-1/2})^{-1}\ll_\epsilon N^\epsilon$。因此 $H_N$ 的系数 $h_N$ 满足 $\sum |h_N(k)|\sqrt k\ll_\epsilon N^\epsilon$。用第 2 节的 $\mu$ 和界、分部求和及卷积，得到对 $1\le x\le N$ 一致的
\[
 \sum_{d\le x}a_N(d)\ll_\epsilon N^\epsilon x^{-1/2},\qquad
 \sum_{d\le x}a_N(d)(-\log d)=H_N(0)+O_\epsilon(N^\epsilon x^{-1/2}).
\tag{7}
\]
总和的常数取自 $1/\zeta(1+s)$ 在零点的一阶展开。直接比较各素数因子可验 $C_N H_N(0)=\mathfrak S(N)$。

### 3.2　只有一个端点的恒等式

令 $Q=N^\sigma$，$1/2<\sigma<1$，$C=1$。在 (5) 中直接按 $q=m/d$ 切。$q\le Q$ 的部分完整保留扭曲和在 $N-1$ 的取值。$q>Q$ 的部分取 $V_m(d)=1_{m>dQ}\log(m/d)$，严格的 $n<N-dQ$ 在这一侧。取 $\beta=\sigma-1/2$。对 $m>Q$ 用 (7) 得内和乘 $C_N$ 等于 $\mathfrak S(N)+O_\epsilon(N^\epsilon\sqrt{Q/m})$，严格边界按左极限取值。$m\le Q$ 处积分为零。由此
\[
\boxed{\displaystyle
 \mathcal R(N)=\mathfrak S(N)N+
 \sum_{\substack{q\le Q\\(q,N)=1}}\mu(q)\log q\,T_q(N-1)
 +O_\epsilon\left(N^{1-\kappa+\epsilon}\right),\quad
 \kappa=\tfrac12\min(\sigma-1/2,1-\sigma).
}
\tag{8}
\]
所有非互素 $q$ 在扭曲侧合计只有 $N^{o(1)}$，因为每个合格 $n$ 仅带 $\tau(N-n)$ 个约数。比如 $\sigma=3/4$ 给 $\kappa=1/8$。这一步既没有假定扭曲估计，也没有将 Moya 的移动端点换成常数。

### 3.3　把小模数完全去掉

令 $R=N^\rho$，$0<\rho<\sigma-1/2$。有更精确的选择
\[
 \mathcal R(N)=\mathfrak S(N)N+
 \sum_{\substack{R<q\le Q\\(q,N)=1}}\mu(q)
 \left(\sum_{\substack{p\mid q\\p>R}}\log p\right)T_q(N-1)
 +O_\epsilon(N^{1-\kappa'+\epsilon}),\quad
 \kappa'=\tfrac12\min(\sigma-1/2-\rho,1-\sigma).
\tag{9}
\]
事实上，在 (8) 中对每个 $p\le R$ 展开 $\log q$ 的素因子和。若 $m$ 平方自由且 $p\mid m$，则
\[
 -\mu(m)\sum_{k\mid m/p,\ k\le Q/p}\mu(k)
 =1_{m=p}-\sum_{d\mid m/p,\ d<m/Q}\mu(d).
\]
其中 $1_{m=p}$ 的总贡献 $\ll RL^2$。第二项的模数在平方自由展开前是 $pd$，$(p,d)=1$。在 (6) 的证明中将 $d$ 替换为 $pd$，系数带 $\log p$，每个 $pd$ 至多有 $\tau(pd)$ 种标记，取 $\beta=\sigma-1/2-\rho$ 即可。主项为对 $p\le R,\ p\nmid N$ 求和的
\[
 C_N b_p\log p \int_Q^N\sum_{d<m/Q}a_{Np}(d)\,dm
\]
的负值。由 (7) 及 $\sum_{p\le R} b_p\log p\ll L$ 得 $O_\epsilon(\sqrt{NQ}N^\epsilon)$，从而 (9) 成立。

## 4　逐点的中央约数估计

本节利用真实素数的支撑，估计平方根附近一段特殊的带符号约数和。结论不允许在每个约数上任意选取相位。

固定 $F\in C^\infty_c([-2,2])$，$L^{1/2}\le W\le L/100$。设
\[
 J(m)=\sum_{q\mid m}\mu(q)\,W F\!\left(\frac{\log(q/\sqrt N)}W\right).
\]
则对充分大的偶数 $N$ 有
\[
 \boxed{\displaystyle
 \sum_{m<N}\Lambda(N-m)\mu^2(m)|J(m)|
 \ll_F \mathfrak S(N)N (W/L)^{1/40}.}
\tag{10}
\]
特别地 $W=o(L)$ 时右端为 $o(\mathfrak S(N)N)$。本节给出证明，未引用类似条件归约的数值系数。

### 4.1　剥去最大素因子，计数两个素数

$m<N^{9/10}$ 和 $N-m$ 为真素数幂（指数至少 2）或底数整除 $N$ 的项共 $O(N^{9/10+o(1)})$，由约数界即得。其余只看 $N-m$ 为素数，且 $(m,N)=1$，$m$ 平方自由。取 $m=bp$，$p=P^+(m)$。分两组二进区间
\[
 X\le m<2X,\quad N^{1/(2v)}<p\le N^{1/v},\qquad v=1,2,4,\ldots
\]
第一组可取 $X=N/2,N/4,\ldots$。只须取 $v\le L/\log 2$。于是 $P^+(b)\le Y=N^{1/v}$。令 $P=X/b$。在有贡献的区间 $2P>N^{1/(2v)}$。对每个 $b$，
\[
 \sum_{\substack{P\le p<2P\\p,\ N-bp\ {\rm prime}}}\log(N-bp)
 \ll \mathfrak S(N)\frac{b}{\varphi(b)}\frac{Xv^2}{bL}.
\tag{11}
\]
若 $P$ 有界用平凡计数，否则证明如下。

对 $t(N-bt)$，素数 $r$ 处禁掉 $\nu(r)=2-1_{r\mid Nb}$ 个类，因为 $(b,N)=1$ 且 $2\mid N$。记 $\alpha(r)=\nu(r)/r$，$h(r)=\alpha(r)/(1-\alpha(r))$，均乘法延拓到平方自由数。令 $z=P^{1/12}$，$G=\sum_{s\le z}\mu^2(s)h(s)$，定义平方自由 $d\le z$ 上的权
\[
 \lambda_d\alpha(d)=G^{-1}\sum_{\substack{s\le z\\ d\mid s}}\mu(s/d)\mu(s)h(s).
\]
有 $\lambda_1=1$，$|\lambda_d|\le\prod_{r\mid d}(1-\alpha(r))^{-1}\le\tau(d)^2$。用筛平方 $(\sum_{d\mid t(N-bt)}\lambda_d)^2$ 上界两者都大于 $z$ 的素数对。无权整数 CRT 计数给主项
\[
 P\sum_{d,e}\lambda_d\lambda_e\alpha([d,e])
 =P\sum_s h(s)^{-1}\left(\sum_{s\mid d}\lambda_d\alpha(d)\right)^2=P/G ,
\]
中间对平方自由 $s$ 求和。误差 $\ll_\epsilon z^{2+\epsilon}$，因为每对的余项至多 $\nu([d,e])$ 乘权的绝对值。任一素数不超过 $z$ 的例外至多 $O(z)$ 个。

在 $r\le z^c$ 的素数中，以独立概率 $\alpha(r)$ 选取各 $r$，积的对数期望 $\sum \alpha(r)\log r\ll c\log z$。取小绝对常数 $c$，Markov 给 $G\ge\frac12\prod_{r\le z^c}(1-\alpha(r))^{-1}\gg(\log z)^2\varphi(Nb)/(Nb)$。最后一步比较 $(1-1/r)^{-2}$，并用欧拉积大于相应调和和。乘上 $L$，利用 $\log(2P)\gg L/v$ 即得 (11)。

下文用的初等素数上界 $\sum_{r\le x}\log r\ll x$ 由每个 $(u,2u]$ 中素数的积整除 $\binom{2u}u$ 和二进求和得到。又
$\sum_{r\le x}1/r=\log\log x+O(1)$ 对 $x\ge3$ 成立。下界用调和和，反向比较 $\log\zeta(1+1/\log x)$，差由 $\sum_{r\le x}\log r/(r\log x)\ll1$ 控制。本节 $r$ 在素数求和和乘积中均指素数。

### 4.2　支撑与加权稀疏性

对平方自由 $m=bp$，将 $p\mid q$ 的约数换成 $m/q$，得到
\[
 J(m)=\sum_{d\mid b}\mu(d)W\left[
 F\!\left(\frac{\log d-L/2}{W}\right)
 +\mu(m)F\!\left(\frac{\log m-L/2-\log d}{W}\right)\right].
\tag{12}
\]
两个和分别只用 $\log d$ 在一个长 $\le4W+\log 2$ 的区间 $I$ 内，$I$ 下端至少 $0.3L$，因为 $X\ge N^{9/10}/2$。后一个和允许中心在长 $\log 2$ 的区间内变化。记 $\mathcal B_I$ 为有这样的约数的平方自由 $b\le N$，再要求 $P^+(b)\le Y$。先在完整函数上加这一支撑限制，然后才作傅里叶分块。

设 $1/W\le T\le c_0$，$c_0>0$ 是小绝对常数。设 $B=LT$，对素数取 $g_T(r)=\min(1,T\log r)$ 并完全乘性延拓。令 $\lambda=1/\log 2$ 和 $\gamma=1-\lambda+\lambda\log\lambda>0.086$。断言
\[
 \sum_{b\in\mathcal B_I}\frac{(b/\varphi(b))^2g_T(b)}b
 \ll e^{-0.3v} (WT) B^{1-\gamma}.
\tag{13}
\]
因 $b\ge N^{0.3}$，可用 $e^{-0.3v} b^{v/L}$。记
$w(r)=(1-1/r)^{-2}g_T(r)r^{v/L}/r$，只用 $r\le Y$。有
\[
 \sum_{r\le Y}w(r)\le\log B+O(1),\qquad
 \prod_{r\le Y}(1+a w(r))\ll_a B^a\quad(a>0\text{ 固定}).
\]
确实，$r\le e^{1/T}$ 的部分用 $T\sum\log r/r\ll1$，较大的素数用倒数和。$r^{v/L}-1\ll(v/L)\log r$ 的影响有界，$\varphi$ 因子的额外影响也是有界的。

对 $\omega(b)\ge\lambda\log B$ 的部分乘以 $\lambda^{\omega(b)-\lambda\log B}$，得 $O(B^{\lambda-\lambda\log\lambda})$。余下取 $a=\lambda/2<1$，乘以 $a^{\omega(b)-\lambda\log B}$，按 $b=de$ 且 $\log d\in I$ 计数。$e$ 的和 $\ll B^a$。$d$ 的和用 $\log d=\sum_{r\mid d}\log r\ge0.3L$，写 $d=rk$。固定 $k$ 后，$\log r$ 限于长 $O(W)$ 的区间，故 $\sum w(r)\log r\ll W$。对 $k$ 再求和即得 $O((W/L) B^a)$。所以低尾 $\ll(W/L)B^{2a-\lambda\log a}=(WT)B^{1-\gamma}$，高尾也满足这个界。这里两因子的 $\omega$ 可相加，使用了平方自由性。

### 4.3　傅里叶二阶矩

写
\[
 Z_b(t)=\sum_{d\mid b}\mu(d)d^{it}=\prod_{r\mid b}(1-r^{it}),
 \quad c=1+1/L.
\]
对 $|t|,|s|\le T$，用绝对收敛欧拉积，有
\[
 \left|\sum_{b\ge1}\frac{\mu^2(b) Z_b(t)\overline{Z_b(s)}}{b^c g_T(b)}\right|
 \ll \left|\frac{\zeta(c)\zeta(c-i(t-s))}{\zeta(c-it)\zeta(c+is)}\right|
 \ll \frac{L T^2}{L^{-1}+|t-s|}.
\tag{14}
\]
第一步在 $r>e^{1/T}$ 时乘以右边 ζ 比的逆局部因子，得到 $1+O(r^{-2})$。小素数时 $|1-r^{it}|\le T\log r$，乘以同一逆局部因子后为 $1+O(T\log r/r+r^{-2})$，乘积有界。第二步只用 ζ 在 1 处的洛朗展开，取 $c_0$ 足够小。这个计算不需要把一个可能为零的 $Z_b$ 除掉。

先处理 (12) 中任一和，形式为 $\sum_{d\mid b}\mu(d) W F_*((\log d-u)/W)$，其中 $F_*=F$ 或 $F(-\,\cdot\,)$。在反演积分中分 $|t|\le1/W$ 和 $2^{j-1}/W<|t|\le 2^j/W$。令 $T=2^j/W$，$j=0$ 代表第一块。对应的积分 $S_{b,j}(u)$ 的核为
$W^2\widehat F_*(Wt)e^{-itu}Z_b(t)/(2\pi)$，
其中 $\widehat F_*(\xi)=\int F_*(x)e^{-i\xi x}dx$。$T\le c_0$ 时，任意固定 $A$ 下核中 $\widehat F_*$ 的部分 $\ll_A(1+WT)^{-A}$。对长至多 $\log 2$ 的 $u$ 区间取上确界，用扩大到长度 2 的一维不等式 $\sup|S|^2\ll\int(|S|^2+|S'|^2)$。微分只多出 $t$。用 (14) 和 $\iint_{[-T,T]^2}(L^{-1}+|t-s|)^{-1}dt\,ds\ll T\log(2LT)$ 得
\[
 \sum_{b\le N}\frac{\mu^2(b)}{b g_T(b)}\sup_u|S_{b,j}(u)|^2
 \ll_{A,F} W^4(1+WT)^{-2A} L T^3\log(2LT).
\tag{15}
\]
这里先用 $1/b\le e/b^c$ 放大非负平方，再延长至无穷求欧拉积。对所有 $T>c_0$ 的频率合并处理，$|Z_b|\le\tau(b)$，故每个 $b$ 的贡献 $\ll_{A,F}\tau(b)W^{1-A}$。用 $\sum_{b\le N}\tau(b)(b/\varphi(b))/b\ll(1+L)^4$ 和 $W\ge\sqrt L$，可使这部分小于任意给定的对数负幂。

将 (11)、(13)、(15) 用 Cauchy 合并。在固定 $X,v,j$ 处，除以 $\mathfrak S(N)X$ 后的界为
\[
 \ll_{A,F}v^2 e^{-0.15v}(WT)^{5/2}(1+WT)^{-A}
 (LT)^{-\gamma/2}\sqrt{\log(2LT)}.
\]
指数可直接由 $L^{-1}\sqrt{WT\,(LT)^{1-\gamma}\, W^4L T^3}$ 验算。因 $\gamma/2>1/40$，$LT\ge L/W$，取 $A=6$ 对低频块求和，另取足够大的 $A$ 对高频尾估计。再求和 $v$ 与 $X$，得到 (10)。

## 5　低于平方根的单端点充分条件

取一个固定光滑函数 $\chi$，在 $x\le1$ 时为零，在 $x\ge2$ 时为一，且 $0\le\chi\le1$。记
\[
 F(x)=x(1-\chi(x)-\chi(-x)),\quad
 w_W(q)=\log(\sqrt N/q)\,\chi(\log(\sqrt N/q)/W).
\]
于是 $0\le w_W(q)\le L/2$，且 $q\ge\sqrt N e^{-W}$ 时为零。取 $W=hL$，$0<h\le1/100$ 固定。结论为
\[
 \boxed{\displaystyle
 \mathcal R(N)=\mathfrak S(N)N-
 \sum_{\substack{q\le N^{1/2-h}\\(q,N)=1}}\mu(q)w_W(q)T_q(N-1)
 +O_\chi\big(\mathfrak S(N)N h^{1/40}\big)
 +o_h(N).}
\tag{16}
\]

在 (5) 取 $C=\sqrt N$，令 $x=\log(q/\sqrt N)$，拆成 $x\chi(x/W)+x\chi(-x/W)+WF(x/W)$。第一项令 $q=m/d$，有 $d\le N^{1/2-h}$，以 $V_m(d)=x\chi(x/W)$ 用 (6)。对 $m\ge N^{9/10}$，$d\le N^{1/4}$ 时 $V_m(d)=\log(m/\sqrt N)-\log d$。其余部分用 (7) 和分部求和，总误差为 $O_\epsilon(N^{-1/8+\epsilon})$ 每单位积分。$m<N^{9/10}$ 时积分用 $\sum_{d\le N}|a_N(d)|\ll_\epsilon N^\epsilon$。所以第一项为 $\mathfrak S(N)N+o_h(N)$。第二项由 (5) 严格给出 (16) 的负号扭曲项，第三项由 (10) 控制。$m=1$ 的修正是 $O(L^2)$。

特别地，先固定充分小的绝对常数 $h>0$，使 (16) 中有界常数乘 $h^{1/40}$ 小于 $1/4$。如果对每个充分大偶数能给出
\[
 \sum_{\substack{q\le N^{1/2-h}\\(q,N)=1}}\mu(q)w_W(q)T_q(N-1)
 \le\tfrac12\mathfrak S(N)N,
\tag{17}
\]
那么 $\mathcal R(N)\gg N$，去掉真素数幂后即得哥德巴赫。这里没有计算可行的 $h$ 数值，也没有证明 (17)。$U_N(N^{1/2-h})=o(N/L)$ 就足够，甚至只用端点。

## 6　保留每个模数的全部截点，允许 $N$ 有例外

这一节回到 (1) 中的原始 $\mu$ 扭曲，不改变 $\Lambda$。取 $X\ge3$，$1\le Q\le X$。在 Dirichlet GRH 下，对每个固定 $0<\epsilon<1$ 有
\[
 \boxed{\displaystyle
 \sum_{2\le N\le X}\left(D_N(Q)^2+U_N(Q)^2\right)
 \ll_\epsilon X^3\log(2X)
 \left(\frac{\max(Q,\sqrt X)}{X}\right)^{1-\epsilon}.}
\tag{18}
\]
这里可包括奇数。对 $X/2<N\le X$，固定 $0<\sigma<1$，取 $Q=X^\sigma$，则违反 $D_N(N^\sigma)\le N/(\log N)^A$ 的整数至多
\[
 \ll_{A,\sigma,\epsilon} X^{\max(\sigma,1/2)+\epsilon}.
\tag{19}
\]
还可取 $Q=X/(\log X)^C$，若 $C>2A+B+1$，则例外 $\ll_{A,B,C} X/(\log X)^B$。这些结论均为对角版本。

### 6.1　一条采样不等式

取 $w\in C^\infty([0,\infty))$，在 $[0,1]$ 为一，在 $[2,\infty)$ 为零。$e(t)=\exp(2\pi i t)$，$K\ge1/2$，$j=0,1$，记
\[
 S_j(v)=\sum_{k\ge1}\mu(k)(k/K)^j w(k/K)e(kv).
\]
对任意实数 $\alpha$ 及 $D\ge1$，
\[
 \sum_{d\le D}|S_0(d\alpha)|^2
 \ll_{\epsilon,w}(2K)^\epsilon K(D+\sqrt{KD}).
\tag{20}
\]
先证对整数 $r\le2K$ 和 $T\ge1/K$，
\[
 \sum_{a\bmod r}\int_{-T}^T|S_j(a/r+v)|^2dv
 \ll_{\epsilon,w}(2K)^\epsilon rKT.
\tag{21}
\]
$K$ 有界时 (20) 平凡。$T\ge1$ 的 (21) 由周期性和 Parseval 直接得到。设 $1/K\le T<1$。加法正交将左边化为 $r$ 倍各剩余类和的平方积分之和。按 $d=(k,r)$ 分组，$k=dn$，有 $\mu(dn)=\mu(d)\mu(n)1_{(n,d)=1}$。对模 $r/d$ 的可逆类用乘法特征正交，各组成为 $r\mu^2(d)$ 倍以下积分在特征上的平均
\[
 \int_{-T}^{T}\left|\sum_{n\ge1}\mu(n)\chi'(n) w_j(n/Y)e(dnv)\right|^2dv ,
 \quad Y=K/d,\quad w_j(x)=x^jw(x).
\]
$\chi'$ 是模 $r/d$ 的特征乘模 $d$ 的主特征，可视为模 $r$ 的特征。令 $s=\lambda+it$，$\lambda=1/2+\eta$，$0<\eta<1/4$。Mellin 反演由绝对收敛区移至此线，用 (4)，内和为
\[
 \frac{Y^\lambda}{2\pi}\int_\mathbb R
 \frac{Y^{it}}{L(\lambda+it,\chi')}
 \int_0^2 w_j(x)e(Kvx)x^{\lambda+it-1}dx\,dt.
\]
取 $Z=100(2K)^\eta(1+KT)$。在 $|t|>Z,\ |v|\le T$，相位在 $\log x$ 变量上的导数绝对值 $\gg |t|$，反复分部积分使内积分 $\ll_{A,w}|t|^{-A}$。$x=0$ 边界由 $\lambda>0$ 消去，故尾部可任取幂次节省。对截断积分先就 $Kv$ 作加法 Plancherel，再就 $\log x$ 作 Plancherel，因为 $|w_j(x)|^2x^{2\lambda-1}$ 有界，得到
\[
 \ll \frac{Y^{2\lambda}}K
 \int_{-Z}^Z |L(\lambda+it,\chi')^{-1}|^2dt+O(K^{-20})
 \ll_\epsilon (2K)^\epsilon KT/d.
\]
取 $\eta$ 和 (4) 的损失充分小，求和 $d\mid r$ 即得 (21)，对数损失吸收入 $\epsilon$。

对 $K\ge2$，用 Dirichlet 逼近取 $R=\lceil\min(K,\sqrt{KD})\rceil$，
$\alpha=a/r+\beta$，$(a,r)=1$，$1\le r\le R$，$|\beta|\le1/(rR)$。对每个 $d$ 在 $d\beta$ 左右取半径 $1/K$，由一维平方积分控制点值和 $S'_0=2\pi i K S_1$，每个采样值平方至多是相应区间内 $|S_0|^2+|S_1|^2$ 的积分乘 $O(K)$。同一 $da\bmod r$ 的覆盖重数
\[
 M\le\min\{1+D/r,\ 1+2/(Kr|\beta|)\},
\]
$\beta=0$ 时只取前者。用 (21) 取 $T=D|\beta|+1/K$，总界为 $\ll_\epsilon (2K)^\epsilon K M rKT$。若 $KD|\beta|\le1$，则 $M rKT\ll r+D$，否则 $\ll rKD|\beta|+D$。两者都不超过常数倍 $D+\sqrt{KD}$，证得 (20)。

### 6.2　恢复互素约束和最大截点

令 $D\le q<2D$，$D$ 为二的幂，$K=X/D$。定义只在正倍数上非零的序列 $b_q(qk)=\mu(qk)w(k/K)$。对 $N\le X$，$w$ 在所需范围恒为一。平方自由 $q$ 下有
\[
 \mu(qk)=\mu(q)\sum_{\substack{c\mid k\\c\mid q^\infty}}\mu(k/c).
\]
条件 $c\mid q^\infty$ 表示每个素因子都整除 $q$。非平方自由的 $q$ 对应零序列。写 $r_c=\operatorname{rad}(c)$，则 $r_c\mid q$。记 $\widehat b_q(\alpha)=\sum_m b_q(m)e(m\alpha)$。对 $c\le2K$ 用 Minkowski，令 $q=r_c d$，将 (20) 用于长度 $K/c$、上界 $2D/r_c$ 和频率 $cr_c\alpha$，空集直接跳过，得
\[
 \left(\sum_{D\le q<2D}|\widehat b_q(\alpha)|^2\right)^{1/2}
 \ll_\epsilon(2K)^\epsilon
 \sum_{c\le2K}\left(\frac{\sqrt{KD}}{\sqrt{c r_c}}
 +\frac{K^{3/4}D^{1/4}}{c^{3/4}r_c^{1/4}}\right).
\]
两个权各乘 $c^{-\epsilon}$ 后的欧拉积收敛，因为各素数的一次幂项都为 $p^{-1-\epsilon}$。重命名 $\epsilon$ 后即
\[
 \sup_\alpha\sum_{D\le q<2D}|\widehat b_q(\alpha)|^2
 \ll_\epsilon(2K)^\epsilon(X+X^{3/2}/D).
\tag{22}
\]

将 $1\le n\le X$ 切成连续的 $D$ 整数块，最后一块允许补零。在每块中 $n\equiv N\bmod q$ 至多有一项，因为 $q\ge D$。故每个前缀取值都是某个块端点的值。把块列补到二的幂，每个前缀可分成 $O(\log(2K))$ 个二进区间。对每个 $N,q$ 用 Cauchy，将最大值平方控制为 $O(\log(2K))$ 倍全体二进区间的卷积平方之和。对区间 $I$ 用 Parseval 和 (22)，
\[
 \sum_q\sum_{N\le X}|((\Lambda 1_I)*b_q)(N)|^2
 \ll_\epsilon (2K)^\epsilon(X+X^{3/2}/D)\|\Lambda1_I\|_2^2 .
\]
此处 $*$ 是加法卷积，$q$ 仅在该块。每层 $I$ 互不相交。$\sum_{n\le X}\Lambda(n)^2\ll X\log(2X)$ 由初等素数上界得。对 $q$ 用 Cauchy 并将 $\log^2(2K)$ 吸收入 $\epsilon$，
\[
 \sum_{N\le X}\left(\sum_{D\le q<2D}\max_{y<N}|T_q(y)|\right)^2
 \ll_\epsilon (2K)^\epsilon X^2\log(2X)(D+\sqrt X).
\tag{23}
\]
对 $D$ 用三角不等式，$D>\sqrt X$ 的部分按 $D^{(1-\epsilon)/2}$ 几何求和。$D\le\sqrt X$ 的部分在 (23) 中先用 $\epsilon/4$，对数损失由 $X^{\epsilon/4}$ 余量吸收。中心项不超过 $O(\log(2X))\max_y|T_1(y)|$，用 $D=1$ 同理。由此证得 (18)，再由平方和界得到 (19)。这一证明对源序列只用支撑和二范数，不能仅凭该证明排除一个指定的异常值。

## 7　第一处未证估计与差距

### 7.1　原任务

令 $H$ 为二的幂，$1\le H\le N^\sigma$。对平方自由且 $(q,N)=1$ 的 $q$，
\[
 T_q(y)=\mu(q)\sum_{\substack{(N-y)/q\le r<N/q\\(r,q)=1}}\mu(r)\Lambda(N-qr).
\]
所以由 (2) 以及至多 $O(L)$ 个二进块，原任务等价于对每个 $A>0$ 一致地有
\[
 \boxed{\displaystyle
 \sum_{\substack{H\le q<2H,\ q\le N^\sigma\\(q,N)=1,\ \mu^2(q)=1}}
 \max_{y<N}\left|\sum_{\substack{(N-y)/q\le r<N/q\\(r,q)=1}}
 \mu(r)\Lambda(N-qr)\right|\ll_{A,\sigma}NL^{-A}.}
\tag{24}
\]
**断点**为从已知的单边估计或 (18) 推出 (24) 对每个充分大偶数成立。$H=1$ 包含全局反射符号相关。不能把 (18) 当成逐点估计。

可自证的逐点基线为每块 $O_\sigma(N)$。事实上对素数项在第 4.1 节的筛中只保留一条线性式 $N-qr$，筛长 $P=N/q$，此时 $\nu(\ell)=1_{\ell\nmid q}$，只在 $\ell\nmid q$ 上设筛权，故 $G\gg\log P\cdot\varphi(q)/q$。$\log P\gg_\sigma L$，得到 $O_\sigma(N/\varphi(q))$。真素数幂按全部模数累计只有 $O(N^{1/2+o(1)})$。又 $\sum_{H\le q<2H}1/\varphi(q)\ll1$，即得基线。所需改进为每块任意固定次对数节省。(19) 虽有幂次节省，仍容许 $O(X^{\sigma+\epsilon})$ 个例外。

### 7.2　只求哥德巴赫

(17) 是一条更弱的充分路线，权与端点都已固定。由 (16) 和 $\mathcal R(N)\ge0$ 只能把左边上界压至 $(1+O_\chi(h^{1/40})+o_h(1))\mathfrak S(N)N$。尚需对某个固定 $h$ 将上界严格压到主项以下，节省要超过中央误差。另一条充分路线来自 (9)，只需其中涉及的大模数端点的绝对和为 $o(N/L)$。例如 $\sigma=3/4,\rho=1/8$ 时，只用含 $p>N^{1/8}$ 的 $q\le N^{3/4}$。逐块 $o(N/L^2)$ 是充分的。对应的平方和充分目标为
\[
 \sum_{q\asymp H}^{*}|T_q(N-1)|^2=o(N^2/(H L^4)).
\]
星号限制为 (9) 的模数，另要求 $\mu^2(q)=1$ 且 $q$ 至少含一个 $p>R$ 的素因子。素数项逐点筛界与 $\sum_{q\asymp H}\varphi(q)^{-2}\ll1/H$ 给 $O(N^2/H)$，后一个和可将 $(q/\varphi(q))^2$ 按素因子正展开后求和。真素数幂以最大值 $O(NL/H)$ 乘总量 $N^{1/2+o(1)}$ 可忽略。展开后 $r=s$ 项至多 $O(NL^2)$，不足在 $r\ne s$ 时的
\[
 \sum_{q\asymp H}^{*}\ \sum_{\substack{r\ne s\\\max(r,s)<N/q\\(rs,q)=1}}
 \mu(r)\mu(s)\Lambda(N-qr)\Lambda(N-qs).
\]
这里的平方和条件仅为充分条件。

### 7.3　为何均方不能自动升为逐点

对固定偶数 $X$，由 $\sum_{m<X}\mu^2(m)\gg X$（仅用 $\sum_{d\ge2}d^{-2}<1$）和第 2 节的 $\mu$ 和界，至少有 $\gg X$ 个 $m<X$ 满足 $\mu(m)=-1$。从中任选 $\lfloor X/\log X\rfloor$ 个，在 $n=X-m$ 上令源权为 $\log X$，其余为零。它的二范数平方为 $O(X\log X)$，仍满足第 6 节的均方论证，但在 $N=X$ 的未中心化总和为 $-(1+o(1))X$。平方模给出中心化误差 $\gg X/\log^2X$。这个例子只排除由支撑和二范数直接升级的做法，没有反驳真的 $\Lambda$ 的分布估计。

### 7.4　所用额外结构及来源边界

- 第 3 节用了真实 $\Lambda$ 在素数幂上的支撑、无权对数恒等式及普通素数进展的主项。第 4 节用了无权整数的 CRT 计数、两条线性式确为素数和正筛平方。第 6 节的加法卷积没有用这种刚性。
- 上文独立推导，只以题准 GRH 和基础分析、整数算术为输入。Huang–Li 的假设和 Moya 的移动截点用于核对问题。He–Huang 只作解析界参照。未将其它预印本的条件估计当成已证定理。
- [W. Aquila，The least cap for removing primes below the square-root twisted level，第 25 页](https://hexagonmath.org/pdf/2611.01251v1) 提到相近的低于平方根的条件归约。未打开该文参考文献 [13] 的另附研究笔记，未采用其常数或假设。本文不据此声称首次越过某一阈值。

