# F1 第四轮　少素因子片必须和哪些项一起保留

这里针对本轮指定的问题，给出两个**真实算术下界**。它们不使用随机影子，也不否定原目标。第一个针对完整 (R5)，第二个针对真正的平衡 Type II 单块。证明可在只用题准 GRH 的范围内进行。下文不将二者混用。

## 1　两个不能独立获得指定精度的片

令 $X$ 任意充分大，$M=\sqrt X,L=\log X$。$x$ 取 $[.98X,1.02X]$ 内的偶数，$I_x=[.75\sqrt x,.8\sqrt x]$，$\mathcal Q_x$ 是其中与 $x$ 互素的平方自由模数。定义
\[
 A(x)=\sum_{q\in\mathcal Q_x}\left|
 \sum_{\substack{1\le n<x,\ qk=x-n\\k\ {\rm 素数}}}
                \Lambda(n)\mu(qk)\right|.
\]
$k$ 为大素数时 $W(k)=0$。若要严格限在 (R5) 内，定义 $A_0(x)$ 还要求 $W_x(k)=0$。同理可把 $A_0$ 中的筛换为 $V_x(k)=0$。定义
\[
 B(x)=\sum_{q\in\mathcal Q_x}\left|
 \sum_{\substack{d,\ell\in I_x,\ d\ell+qk=x\\
 (d\ell,x)=1,\quad d,k\ {\rm 均为素数}}}
       \mu(d)\Lambda(\ell)\mu(qk)\right|.
\]
$B$ 中 $\ell$ 允许是素数幂，强制它为素数也可。则有绝对 $c,c'>0$，使上述窗口内
\[
 \#\{x:A(x)\ge A_0(x)\ge c X/L\}\ge c'X,\qquad
 \#\{x:B(x)\ge c X/L^2\}\ge c'X .                            \tag{L1}
\]
两个集合分别计数，并不主张其交集。全部取 $y=x-1$，故对移动截点的最大值仍是下界。第一式即使乘 $\log q$ 也无法得到 $o(X)$。第二式与 (C3) 相容，但不能要求 $d,k$ 都为素数的片单独达到任意负对数幂。

## 2　下界构造

$q\in[.772M,.773M]$ 取奇平方自由数，$k\in[.521M,.522M]$ 取素数。对 $A$ 取 $n\in[.595X,.597X]$ 为素数；对 $B$ 取 $d,\ell\in[.772M,.773M]$ 都为素数，排除 $d=q$ 或 $\ell=q$。分别令 $x=n+qk,\ x=d\ell+qk$。这些 $x$ 都是所述窗口内的偶数，$q,d,\ell$（在相应表达式内）都属于 $I_x$。$k$ 小于 $q$ 而 $2k>q$，故 $(q,k)=1$；其余互素条件也自动满足，因 $d,\ell$ 与 $q$ 不相等且各大于 $k$。$k$ 以及 $B$ 内的 $d$ 都超过全部待用小标记素数。

按固定 $x,q$，$A$ 的非零项符号全为 $-\mu(q)$，$B$ 为 $\mu(q)$。没有相消。奇平方自由 $q$ 有 $\gg M$ 个（用 $\sum_{v^2\mid q}\mu(v)$ 与奇性计数）；固定比例区间内的素数数目有通常主项，直接用 (F4.6) 主特征或其带 $\Lambda$ 的证明。于是
\[
 \sum_x A_0(x)\gg M\,(M/L)\,(X/L)\,L=X^2/L,\qquad
 \sum_x B(x)\gg M\,(M/L)^3 L=X^2/L^2.                       \tag{L2}
\]
即使不用下面的逐点上界，也已得到沿无穷序列的两个失败结论。这里固定 $x$ 的困难是通过对构造出的 $x$ 计数而绕开的，没有把这个方向反过来使用。

## 3　正密度的逐点上界

补足一个简短的 Selberg 上筛推导。设非负有限测度的坏事件 $E_p$，对平方自由 $d\le z^2$ 的交集满足
\[
 \mathfrak m(\cap_{p\mid d} E_p)=Yg(d)+r_d,
 \quad g(d)=\prod_{p\mid d}g_p,\quad
 g_p=\begin{cases}2/p &p\nmid qx,\\1/p &p\mid qx.\end{cases}
\]
$x$ 偶，故 $0<g_p<1$。设 $h(d)=\prod_{p\mid d} g_p/(1-g_p)$，$G=\sum_{d\le z}^{\flat} h(d)$，上标只取平方自由数。取 $y_j=\mu(j)h(j)/G$（$j\le z$ 平方自由，否则零），$g(d)\lambda_d=\sum_{d\mid j}\mu(j/d)y_j$，则 $\lambda_1=1$，$|\lambda_d|\le h(d)/g(d)\le3^{\omega(d)}$。用 $\left(\sum_{d\le z}^{\flat}\lambda_d1_{\cap_{p\mid d}E_p}\right)^2$ 上界无坏因子的指示。主项二次型除以 $Y$ 得
\[
 \sum_{d,e}\lambda_d\lambda_e g([d,e])
 =\sum_j\frac1{h(j)}\left(\sum_{j\mid d}g(d)\lambda_d\right)^2
 =1/G.
\]
第一步用 $1/g((d,e))=\sum_{j\mid(d,e)}1/h(j)$，各指标均平方自由。余项 $\ll z^{2+o(1)}\max |r_d|$。只在 $p\le z^{1/10}$ 展开 Euler 积，按权 $h$ 归一化，所取数的 $\log$ 期望为 $\sum g_p\log p\le .2\log z+O(1)$，所以至少一半权在 $d\le z$。由素数倒数和，
\[
 G\gg \prod_{p\le z^{1/10}}(1-g_p)^{-1}
      \gg (\log z)^2\,\frac{\varphi(qx)}{qx}.
\]

取 $z=M^{.00002}$。在 $A$，先去掉 $n$ 为真素数幂的部分。按所有 $q\in\mathcal Q_x$ 合计至多 $O(X^{1/2+o(1)})$，因为每个 $n$ 的重数至多 $\tau(x-n)$。$k\le z$ 或 $n\le z$ 的代价为 $O(MzL)$。其余对每个 $q$ 在 $1\le k<x/q$ 上筛掉 $p\mid k(x-qk)$，CRT 给上式 $g_p$，且 $r_d=O(2^{\omega(d)})$，外乘 $O(L)$ 的 $\Lambda$ 上界。在 $B$，去掉 $\ell$ 为真素数幂的代价总计 $O(X^{3/4+o(1)})$，以 (P6) 的 $\log\ell$ 正测度筛 $p\mid dk$。$p\mid q$ 时 $d$ 单位，$p\mid x$ 时 $p\mid d$ 与 $p\mid k$ 同时发生。其余两事件互斥。故又是同一 $g_p$，而 $r_d\ll 3^{\omega(d)}M^{.9992}$。因 $z^2<M^{.0001}$，可用 (P6)，总误差有固定幂省。$\ell\mid x$ 的情形已由单位限制排除。两次的 $Y\ll M$。

因此
\[
 A(x)\ll (X/L)\frac{x}{\varphi(x)},\qquad
 B(x)\ll (X/L^2)\frac{x}{\varphi(x)} .
\]
用到 $\sum_{q\asymp M}q/\varphi(q)\ll M$，且 $\sum_{x\le2X}(x/\varphi(x))^2\ll X$。两式都只需将 $(n/\varphi(n))^j$ 按非负无平方约数展开，单素数系数 $(1-1/p)^{-j}-1=O_j(1/p)$，因除以 $p$ 后可求和。与 (L2) 合用 Cauchy 即得 (L1)。


## 4　同一批模数上必须发生抵消

若只要完整 $\Lambda$ 的未删减和，(F4.13) 与 (L1) 立即给出更强结论。把 $[.98X,1.02X]$ 用各自起点的多对数区间铺满，最后一段多取无害。所有 $q\in\mathcal Q_x$ 都在 (F4.13) 的范围内。于是除 $o(X)$ 个 $x$ 外
\[
 \sum_{q\in\mathcal Q_x}|T_q(x-1;x)|\ll X/L^4.
\]
若接受第三轮 (R2)，还可限于 $W(k)<K_0$，其中 $K_0\ge 2$ 按精度固定。这时每个素数 $k$ 都保留。设 $a_{xq}$ 为 $k$ 素数的 $\Lambda(n)$ 正质量（要求 $(k,q)=1$），$e_{xq}$ 为剩余项除掉 $\mu(q)$ 后的带符号和。那么在 (L1) 给出的正比例 $x$ 中去掉 $o(X)$ 个例外，仍有
\[
 \sum_{q\in\mathcal Q_x}a_{xq}\gg X/L,\qquad
 \sum_{q\in\mathcal Q_x}|e_{xq}-a_{xq}|\ll X/L^4.               \tag{L3}
\]
$k=1$ 的合计只有 $O(ML)$，也可删去。换言之，在完整扭曲目标及其 (R5) 版本中，**不能要求少素因子片各自都达到任意对数精度**，素数质量需要由同一批模数内的其余项匹配。没有假定 $e_{xq}$ 具有某个符号。

同样，(F4.15) 对 HLD 共同单位块的原和给出除 $o(X)$ 个 $x$ 外的一阶 $O(X/L^5)$。由 (Q1) 可以先削到 $\Omega$；$d,k$ 均素数的片保留，$\ell$ 的高次幂可忽略。因而在 (L1) 的第二批 $x$ 中，除 $o(X)$ 个例外外，双素数片的正质量 $\gg X/L^2$ 也必须逐模被余下带符号项匹配到一阶总误差 $O(X/L^5)$。这没有给出单独指定 $k$ 素数而保留所有 $d$ 时的下界，不能用来反驳 (C3)。这些结论使用真实 $\Lambda$ 和真实 $\mu$，并不提供逐点上界。


## 5　更强的逐点结论，模数仅需稍离开平方根

以下是另一个机制。在完整 (R5) 内，对**每一个**充分大偶数 $N$，取任意固定 $\delta>0$，设
\[
 \sqrt N L^{B_*}\le Q\le N^{1-\delta},\quad
 K=N/Q,\quad L=\log N,\quad r=\log L.
\]
$B_*$ 是充分大的绝对常数。可再要求 $2Q\le N^\beta$，$\beta>1/2$ 固定。定义
\[
 A_j(N,Q)=
 \sum_{\substack{Q<q\le2Q\\(q,N)=1}}\left|
 \sum_{\substack{k\ge1,\ qk<N\\W(k)=0,\ \omega(k)=j}}
       \Lambda(N-qk)\mu(qk)\right|.
\]
则对每个固定 $j\ge1$，
\[
       A_j(N,Q)\gg_{\delta,j}\frac NL r^{j-1}.                 \tag{L4}
\]
其中 $j=1$ 在非零项上就是素数 $k$。换成 $V(k)=0$ 或同时要求这两类标记均为零也成立。甚至可以取两个相邻整数 $j=1+\lfloor r/2\rfloor,\ 2+\lfloor r/2\rfloor$，这时分别有
\[
         A_j(N,Q)\gg_\delta \frac{N}{\sqrt L\,r^{5/2}}.         \tag{L5}
\]
故 (R4) 的 $L^{-1/2}$ 正量指数在这个范围内确实不能改进，而且两种奇偶分别如此。

**先固定 $k$。** 只取 $K/5<k\le K/4$，$(k,N)=1$，平方自由，所有素因子均大于 $Y=\exp(\sqrt L)$。这保证 $W(k)=V(k)=0$（这里 $V$ 为连续标记计分函数）。对这些 $k$ 一致有
\[
 \sum_{\substack{Q<q\le2Q,\ q\ {\rm 平方自由}\\
        (q,kN)=1,\ N-qk\ {\rm 素数}}}\log(N-qk)\gg Q .           \tag{L6}
\]
取 $T=L^4$，展开 $\mu^2(q)$ 截至 $b\le T,\ b^2\mid q$。尾部 $\ll L\sum_{b>T}2Q/b^2\ll QL^{-3}$。$N-qk$ 为素数时它在 $[N/2,4N/5]$，若与 $N$ 有公因子则至多有 $O(L)$ 个这样的素数，预先删去即可。特别地 $(q,N)>1$ 的真素数项可忽略。$p\mid(q,k)$ 的总代价 $\ll QL\sum_{p\mid k}1/p\ll Q L^2/Y$。对 $(b,N)>1$ 的模数无普通主项。对 $(b,N)=1$ 在长度 $Qk$ 的区间用模 $kb^2$、类 $N$ 的 GRH 素数定理，误差 $O(\sqrt N L^{C_*})$，直接把 (F4.6) 的带 $\Lambda$ 证明对特征正交平均，再去掉真幂。这里 $C_*$ 是绝对常数。$\gcd(k,b)=1$，故主项合计
\[
 \frac{Qk}{\varphi(k)}
 \left(\prod_{p\nmid N}\left(1-\frac1{p(p-1)}\right)+O(T^{-1/2})\right).
\]
尾部用 $\varphi(b^2)\gg b^{3/2}$ 足够。因为 $N$ 偶，欧拉积有绝对正下界。取 $B_*>C_*+6$ 则总误差为 $o(Q)$，得 (L6)。

**再造 $k$。** 写 $j=m+1$，在
\[
     Y<p\le \exp(L/r^2),\quad p\nmid N
\]
中选 $m$ 个不同素数相乘得 $a$。$m=0$ 时 $a=1$。令 $k=aP$，$P$ 为使 $K/5<k\le K/4$ 的大素数，排除 $P\mid N$。在这里的 $m=O(r)$ 范围内 $a\le\exp(O(L/r))=N^{o(1)}$，最大素数 $P$ 唯一，按素数定理至少有 $\gg K/(aL)$ 种选法。池内素数倒数和 $S=r/2-2\log r+O(1)$，独立按 $1/(pS)$ 抽 $m$ 次的碰撞概率 $\ll m^2/(YS)=o(1)$，所以
\[
         \#\{k\}\gg (K/L) S^m/m!.
\]
每模固定 $j$ 的符号均为 $(-1)^j\mu(q)$。用 (L6) 后得 (L4)。对 $m=\lfloor r/2\rfloor,\lfloor r/2\rfloor+1$，Stirling 或阶乘初等渐近给 $S^m/m!\gg e^{r/2}r^{-5/2}$，故得 (L5)。

取 $1/2<\beta_1<\beta_2<\beta$，在 $[N^{\beta_1},N^{\beta_2}]$ 有 $\asymp L$ 个不交二进块。于是仅 $k$ 素数一片就在完整 (R5) 的模数绝对和里逐 $N$ 达到 $\gg N$，乘 $\log q$ 更达到 $\gg NL$。取 $j=2$ 单片下界再多 $r$ 倍。故全精度目标若成立，必定发生跨片抵消。这里所有下界都在**孤立该片之后**，完全不能把它们当作原有符号和的下界。(L6) 在 $Q\asymp M$ 时已有 GRH 误差不能直接吸收，故保留 §1 的正密度结论。


### 5.1　收回额外的 $(\log L)^2$，并对每个奇偶分别计量

(L5) 还可加强为
\[
 A_{m+1}(N,Q)\gg_\delta \frac{N}{\sqrt{Lr}}
 \qquad (|m-r/2|\le\sqrt r).                                   \tag{L7}
\]
不必使每个可能的 $a$ 都很小。将素数池增至 $Y<p\le N^{\delta/100}$，仍删 $p\mid N$。此时 $S=r/2+O_\delta(1)$。在原独立抽样中，
\[
 \mathbb E\log a
  =\frac{m}{S}\sum_{\text{池内 }p}\frac{\log p}{p}
  \le (1+o(1))\delta L/100 .
\]
Markov 给 $a\le N^{\delta/3}$ 的概率至少 $9/10$，同时无碰撞仍有常数比例。对这些 $a$，$P\asymp K/a\gg N^{2\delta/3}$ 自动比池内素数大。计数依旧 $\gg (K/L) S^m/m!$。在指定的整个窗口 $|m-S|\ll_\delta\sqrt S$，阶乘估计一致给 $S^m/m!\gg_\delta e^S/\sqrt S$，得到 (L7)。

把 $m$ 按奇、偶分开加，每一组都因为同号而可在逐模绝对值内合并，**每一种奇偶**的正质量在每个 $Q$ 块上均 $\gg_\delta N/\sqrt L$。可同时要求 $\min_{p\mid k}p>\exp(\sqrt L)$。这对任意固定 $\tau>0$ 已落在 $\omega(k)=(1/2+O(\tau))r$ 的中央区间。此处还没有施加 Type II 的 $d,\ell$ 两个坐标，不能用作该块有符号质量的下界。


### 5.2　可保留全部 $k,q$ 典型轨迹

固定 $0<\tau<1/20$，(L7) 及其按奇偶合并的下界均可另外要求
\[
 |\nu_k(s)-(s-1/2)_+r|\le \tau r,\qquad
 |\nu_q(s)-sr|\le\tau r\qquad(0\le s\le 1).                    \tag{L8}
\]
对 $k$，抽样同上，落在 $p\le\exp(L^s)$ 的抽样个数是二项分布，均值 $(s-1/2)_+r+O_\delta(\sqrt r)$，因为调和质量为 $(s-1/2)_+r+O_\delta(1)$，封顶 $N^{\delta/100}$ 的损失为常数。对网距 $\le\tau/8$ 的固定网格用方差 $O(r)$ 和 Chebyshev，除去 $o(1)$ 抽样概率后各网格点符合误差 $\tau r/2$，再用单调性。补上一个大素数 $P$ 也不超界。

对 $q$，按 F1_bulk.md §1.3 同一指数矩及端部估计，在 $Q<q\le2Q,\ Q\ge\sqrt N$ 上不满足轨迹者至多 $O_\tau(Q L^{-c_\tau'})$，某 $c_\tau'>0$。为免依赖签名估计，这里直接给逐模正上界。在 $k\le K,\ k$ 无 $\le Y$ 素因子的范围，$N-qk$ 为素数，权不超过 $L$。删去 $N-qk\le Z_0=\exp(L^{1-\epsilon})$ 的 $O(1+Z_0/q)$ 项。筛掉 $p\le Z_0,\ p\nmid qN$ 上 $p\mid N-qk$ 的一类，以及 $p\le Y,\ p\nmid qN$ 上 $p\mid k$ 的一类。两类不同。偶阶 Bonferroni 至足够大常数倍 $r$，所有模数、项数和取整误差为 $N^{o(1)}$。用 $\sum_{p\mid qN}1/p=O(\log r)$，上界为 $K L^{-1/2+\epsilon+o(1)}$。取 $0<\epsilon<c_\tau'/2$，异常模数总计 $o(N/\sqrt{Lr})$，故 (L8) 成立。这里针对的是 (L6) 已经给出的真素数子集。由此，即使联合保留 $q,k$ 的典型形状，完整目标也必须有真正的跨奇偶抵消。

