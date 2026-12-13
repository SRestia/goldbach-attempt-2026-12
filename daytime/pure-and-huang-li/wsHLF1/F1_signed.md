# F1 第二轮　带符号平衡块的合并估计

这里得到一个对每个充分大的偶数 $N$ 的 $o(N)$ 结论。**没有证明完整哥德巴赫，也没有保留外变量 $q$ 的任意符号。** 我们改为在 $k$ 上保留绝对值，$q$ 无权或带对数、区间及平方自由限制。这样做有两种合法入口。

- 在直接计数中写 $\Lambda(m)=\sum_{kq=m}\mu(k)\log q$。可在尚未分解 $\Lambda(n)$ 时加 $(k,N)=1$，因为 $n+m=N$ 且 $(m,N)>1$ 的非零项要求 $n$ 是整除 $N$ 的素数的幂，这些 $n$ 总数 $O(L^2)$。对 $m>1$ 还可将 $\log q$ 换成 $\log(q/\sqrt N)$，$m=1$ 误差 $O(L^2)$。
- 在 F1_proof.md (8) 的带符号端点写 $\mu(q)\mu(qk)=\mu(k)\mu^2(q)1_{(q,k)=1}$。同样可在分解之前加 $(k,N)=1$，并保留 $(q,N)=1$。带回此式时 $q$ 的上界照旧。

## 1　结论

令 $L=\log N$，$Y_t=\exp(L^t)$，$0<w<1$、$C>0$、$\delta>0$ 均固定。记
\[
 \mathcal D=\left[\sqrt N Y_w^{-C},\sqrt N Y_w^C\right].
\]
$d$ 限于 $\mathcal D$ 的任意固定子区间 $I$，$k$ 遍历 $\mathcal D$ 中与 $N$ 互素的整数。$V\ge N^\delta$。令
\[
 \beta_s=\sum_{\substack{\ell j=s\\ \ell>V,\ \ell\in I_\ell,\ j\in I_j}}\Lambda(\ell)c_\ell,
 \qquad |c_\ell|\le1,
 \qquad | \beta_s|\le\log s.
\]
$I_\ell,I_j$ 各为任意固定区间，包括不限制和 $j=1$ 的情形。取 $\zeta(k,q)=1$ 或 $\mu^2(q)1_{(q,kN)=1}$。定义
\[
 \mathcal B(b)=
 \sum_{\substack{k\in\mathcal D\\(k,N)=1}}
 \max_{J\text{ 区间}}\left|
 \sum_{\substack{ds+kq=N\\ d\in I,\ q\in J\\d,s,q\ge1}}
 \mu(d)\beta_s\,\zeta(k,q)b(q)\right|.
\]
对每个固定 $\epsilon>0$ 有
\[
 \boxed{\begin{aligned}
 \mathcal B(1)&\ll_\epsilon N L^{-2+3w+\epsilon},\\
 \mathcal B(\log q)&\ll_\epsilon N L^{-1+3w+\epsilon},\\
 \mathcal B(\log(q/\sqrt N))&\ll_\epsilon N L^{-2+4w+\epsilon}.
 \end{aligned}}\tag{Z1}
\]
隐常数也可依赖以上固定参数。取 $w<1/3$，带 $\log q$ 的整个窗口均为 $o(N)$。对中心化对数可取 $w<1/2$。特别地，单个固定比例平衡块有带 $\log q$ 的 $O_\epsilon(N L^{-1+\epsilon})$。此处 $s=j\ell$，不对 $j$ 的大小另作要求。所以对 $\ell\asymp\sqrt N$ 与 $d\asymp\sqrt N$ 的实际乘积 $d\ell\asymp N$ 可直接使用，并非只对 $d\ell\le N^{.51510}$ 有效。对 $d$ 和 $k$ 的窗口宽度要求仍然严格。

## 2　先用含因子的 k

任选充分小的 $\eta>0$ 使 $w+2\eta<1$、$10\eta<\epsilon$，置
\[
 a=w+\eta,\quad W=Y_a,\quad
 \mathcal I=\{p\text{ 素数}:Y_\eta\le p\le Y_{1-\eta}\}.
\]
$J_0(v)$ 表示 $v$ 含 $\mathcal I$ 中的素因子。用 F1_signed_k.md (K1)、(K8)，可去掉有任意因子 $r\in[W,N^{.002}]$ 的 $k$，代价 $O_A(NL^{-A})$。具体地先对 $n=ds<N/L^{B_0}$ 用
$\tau(n)\tau(N-n)L^2$ 和 Cauchy 及固定次约数矩，以充分大的固定 $B_0=B_0(A)$ 删去。余下 $d,s,k$ 均在 $\sqrt N Y_w^{\pm(C+2)}$ 内，按二进切开，(K1)、(K8) 可直接用，$\beta_s$ 仅需上述 $L$ 界。$n$ 截断对应每个 $k$ 的 $q$ 区间，$b$ 权由分部求和付 $O(L)$。注意这里一次性对 $s$ 赋权，不把估计按 $j$ 的个数相加。

下文保留的 $k$ 记为集合 $\mathcal K_0$，它们尤其没有 $[Y_a,N^{.002}]$ 中的素因子。下面两节另对 $d,s$ 使用更宽的标记带。

## 3　去掉 d 或 s 有标记的全部项

断言下列两个不交部分在 $\mathcal B(1)$ 中各为 $O_A(NL^{-A})$。
\[
 \text{(i) }J_0(d)=1,\qquad
 \text{(ii) }J_0(d)=0,\quad J_0(s)=1 .
 \tag{Z2}
\]
其余两种 $b$ 的结论由分部求和得到。先允许 $\zeta$ 有平方自由和互素限制。在 $(k,N)=1$ 下 $(q,N)=1$ 可替换成 $(d,N)=(s,N)=1$。展开
\[
 \mu^2(q)1_{(q,k)=1}
  =\sum_{t^2\mid q}\mu(t)\sum_{z\mid(q,k)}\mu(z).
\]
仅取 $z,t\le L^{B_1}$，尾项使 $N-n$ 含大于 $L^{2B_1}$ 的平方约数，总计 $O_A(NL^{-A})$，证明同 (K8)，先取 $B_1$ 足够大。令 $b_0=[t^2,z]$，$r=b_0 k$；$(r,N)=1$ 否则无项。若 $\zeta=1$ 则直接取 $r=k$ 且无需加 $(ds,N)=1$。固定 $z,t$ 时 $k\mapsto r$ 单射，条件 $z\mid k$ 和 $k$ 的任何权均只属 $r$。余下
\[
 ds\equiv N\bmod r,\qquad ds\in I_r ,
\]
$I_r$ 可因外层独立最大值而异。仿照 F1_BC.md 第 3–4 节，先选定截点和对偶系数，按半整数端点 Perron 分离 $I_r$（损失 $O(L)$），同时保留区间原尺度 $N/L^{B_0}\le ds\le N$ 对可能二进块的限制。这里只将不等式用于排除不可能有项的块，非矩形截断本身由积分实现。

先减去 $1_{(ds,r)=1}/\varphi(r)$。该中心项在两种情形均由 F1_BC.md (B11) 及其证明给任意对数节省。对 $d$ 使用 $\mu(d)J_0(d)$ 或 $\mu(d)(1-J_0(d))$ 的单和，模约束只增加固定互素条件，$s$ 平凡。此处将 (B11) 的指数 $.05$ 换成 $\eta$。$r$ 的倒欧拉函数求和只损对数幂。

对差值的 (i) 用 (B10) 取 $d=pv$，合并 $m=vs$；对 (ii) 在 $s$ 取最小标记素因子，写 $s=pu$，合并 $m=du$。后一情形之所以允许，是因 $p\le Y_{1-\eta}<V$。若 $p\mid\ell$ 且 $\Lambda(\ell)\ne0$，则 $\ell$ 必为高次素数幂。可在原和开始时将 $\ell>N^\delta$ 的高次素数幂**整段删去**，代价 $O(N^{1-\delta/2+o(1)})$，由 $\sum_{\ell>N^\delta,\ \ell=p^\nu,\ \nu\ge2}1/\ell\ll N^{-\delta/2+o(1)}$ 及约数界。此后 $p\mid j$，写 $j=pv$，所以 $u=v\ell$。选最小标记的条件为 $p\le p_{\mathcal I}(v)$，允许等号，因为 $j$ 不要求平方自由。$pv\in I_j$ 和此比较用 (B10) 下述的 Perron 分离；若有 $(s,N)=1$，在 $p$ 上删去 $p\mid N$ 即可。两种情形下 $p$ 的权都只是虚幂及可分部求和的实幂，$m$ 系数绝对值 $\ll\tau(m)^{O(1)} L^{O(1)}$。

由 F1_BC.md (B4) 直接得到任意对数节省。这里 $MP\asymp ds$ 指二进尺度，最低 $N/O(L^{B_0})$，$X_0=N$，$r\le N^{.5+o(1)}$，$P$ 的上下界按该稿第 6 节调整（非零频有固定幂次余量）。任何来自 $p\mid N$ 的删项均按 (B4) 证明首段控制。若 $v$ 或其他变量仅为 1，用单点区间即可。有限次截断、二进分组及 $L^{2B_1}$ 的求和代价均可吸收。这证明 (Z2)。


## 4　最后三个变量同时没有标记

现有 $k\in\mathcal K_0,\ J_0(d)=J_0(s)=0$。先去掉 $b$、$\zeta$、$q$ 区间并取绝对值，付 $|\beta_s|\le L$。固定 $d\sim D,\ s\sim P,\ k\sim K$，其中 $DP\le N$。对每个 $k$ 分别对 $d,s$ 作偶数阶 Bonferroni 上界，如 F1_BC.md 第 5 节。两上界各非负，所以可相乘。涉及 $t\mid d,\ u\mid s$，$t,u\le N^{o(1)}$，项数同样为 $N^{o(1)}$。若 $(tu,k)>1$ 无解，否则对 $(d/t)(s/u)\equiv N\overline{tu}\bmod k$ 用 (B12)。所有 $k$ 合计误差
\[
 \ll N^{o(1)}(K^{3/2}+D+P)\le N^{3/4+o(1)}.
\]
每个 $k$ 的主项上界为
\[
 \ll \frac{DP}{k}
 \left\{\prod_{\substack{p\in\mathcal I\\p\nmid k}}(1-1/p)+O(L^{-100})\right\}^2
 \ll \frac{DP}{k} L^{-2+4\eta}.
\]
去掉整除 $k$ 的标记素数至多损 $O(L/Y_\eta)$ 的素数倒数和。对 $\mathcal K_0$ 的 $k$ 再用同一简单筛，仅需禁止 $[Y_a,Y_{1-\eta}]$ 中的素数，得
\[
 \sum_{k\sim K,\ k\in\mathcal K_0}\frac1k\ll L^{-1+a+\eta}.
\]
此处所有端点均为充分大的 $N$ 下才满足所列相对大小。对每个 $D$ 的全部 $P\le N/D$，$\sum_P DP\ll N$，无需再花一整次对数；$D,K$ 的段数各 $O_C(L^w)$。合计
\[
 \mathcal B(1)\ll N L^{1-2+4\eta-1+a+\eta+2w}
      +N^{3/4+o(1)}+O_A(NL^{-A})
 \ll N L^{-2+3w+6\eta}.
\]
乘 $\log q$ 最多付 $L$。若乘 $\log(q/\sqrt N)$，先排除 $kq<N/L^{B_2}$，如第 2 节有任意对数节省。余下 $|\log(q/\sqrt N)|\le CL^w+B_2\log L$，总变差同阶。得到 (Z1)。

## 5　含义及再延伸的限制

(Z1) 中每个 $k$ 可有独立 $q$ 区间，故可额外限定 $q\asymp\sqrt N$ 或取满允许范围。以 $w<1/3$ 代回带符号端点，可以消去窗口内 $d,k$ 同时接近平衡的完整贡献，包括高频差值与无标记余项。估计依赖 $q$ 在固定 $k$ 后可由一个同余和区间唯一恢复。原题逐 $q$ 取绝对值后会产生任意相位 $\gamma_q$，这在 (Z2) 消除 $q$ 后会成为 $\gamma_{(N-ds)/k}$，一般不能拆入 $r,p,m$ 三列。因此 (Z1) 不能作为原题的绝对和界。

即使只求哥德巴赫，(Z1) 也没有控制 $d,k$ 远离这些窗口的全部区域。一个例子是 $d,k\asymp N^{.60}$，其余因子 $s,q\asymp N^{.40}$。$k$ 若没有合适分解，(K1) 不适用，且以 $k$ 为模数时 (B9) 第一指数变为正。论文中的单一端点和本稿的带符号结论都没有自动提供该处抵消。


## 6　利用有限矩再筛 q

这一节附加使用 F1_mirror.md (M3) 的证明稿。第 1–5 节不依赖有限矩。考虑 $\zeta(k,q)=\mu^2(q)1_{(q,kN)=1}$，或仅 $\zeta(k,q)=1_{(q,N)=1}$。后一种也适用于直接展开 $\Lambda(m)$ 的情形，只要在分解 $\Lambda(n)$ 之前先加 $(m,N)=1$。第 1–5 节对后一种沿用同一证明，直接将 $(s,N)=(d,N)=1$ 加在两列上即可。则 (Z1) 的三条指数都可再减去 $1/2$，即
\[
 \boxed{\begin{aligned}
 \mathcal B(1)&\ll_\epsilon N L^{-5/2+3w+\epsilon},\\
 \mathcal B(\log q)&\ll_\epsilon N L^{-3/2+3w+\epsilon},\\
 \mathcal B(\log(q/\sqrt N))&\ll_\epsilon N L^{-5/2+4w+\epsilon}.
 \end{aligned}}\tag{Z3}
\]
所以带 $\log q$ 可用 $w<1/2$，中心化后可用 $w<5/8$。仍非任意固定正指数宽度。

### 6.1　将 q 也标记

由第 2–3 节，只剩 $k\in\mathcal K_0,\ J_0(d)=J_0(s)=0$。下文以 $W_0(q)$ 表示 F1_moments.md 的带数 $W(q)$，区别于本稿的尺度 $W$。带参数取 $\gamma>1/2-\eta$。任选独立区间与有界的外层 $k$ 相位，先证 $W_0(q)\ge K_0$ 的部分有任意对数节省，$K_0$ 为依赖精度的充分大常数。

先删去 $ds<N/L^{B_0}$ 的小尾，并按 $d,s$ 分二进尺度，具体如第 2 节。对 $q$ 的前 $K_0$ 个占据带应用 F1_moments.md 第 2 节的标记抽取及 $\rho$ 权，写 $q=a v$。可先删去任何带素数 $p$ 使 $p^2\mid kq$ 的情形，按 F1_frontier.md (R6) 的计数再无害加回。因带素数与 $N$ 互素，在非例外处
\[
 \zeta(k,av)=\zeta(k,v).
\]
同时 $(av,N)=1$ 等价于 $(d,N)=(s,N)=1$，在 $d,s$ 上另加这两列限制。$av\in J_k$ 的 Perron 分离把端点放入 $k$ 权，把 $v$ 权、外层 $k$ 相位、$k\in\mathcal K_0$、$\zeta(k,v)$ 和选带权都并入 $g_{\rm ext}(h)$，其中 $h=vk$；权的绝对值至多固定对数幂乘 $\tau(h)$。若另需 $ds\ge N/L^{B_0}$，用 $ah\le N-N/L^{B_0}$ 分离。$a$ 的权只含各素数独立的虚幂和缓变因子。至此 (M3) 中的两列为
\[
 m=d,\quad \alpha_d=\mu(d)1_{J_0(d)=0}1_{(d,N)=1}1_{d\in I},
 \qquad \ell_{\rm M3}=s,\quad
 \widetilde\beta_s=\beta_s1_{J_0(s)=0}1_{(s,N)=1}.
\]
区间已按二进截断，$\widetilde\beta_s$ 可为合数权。这里 $J_0$ 的素数范围比 $W_0$ 的范围大，所以须另核 (M1)、(M2)。展开
\[
 \mu(d)1_{J_0(d)=0}
 =\sum_{\substack{t\mid d\\p\mid t\Rightarrow p\in\mathcal I}}\mu(d/t).
\]
取 $t\le N^{.01}$ 为主部分；对每个 $t$ 用 F1_mirror.md 第 1.1 节的固定公因子抽取与 (T3)，合计 $O(N^{.005+o(1)}\sqrt D)$，故有 (M1)。此处 $(d,N)=1$ 已强迫 $(d,N)$ 的指定值为 1。其余 $t$ 的项支撑在含有大于 $N^{.01}$ 的 $\mathcal I$ 光滑因子的整数上。Rankin 参数 $L^{-1+\eta}$ 给这样的 $n\le4N$ 至多 $O(NL^{O(1)}\exp(-.01L^\eta))$ 个，Cauchy 和固定次约数矩足以推出 (M2)。由 (M3) 得到所需任意对数节省。该处不能以只允许素数端点的 F1_moments.md (2) 代替 (M3)。

### 6.2　四个变量的未标记上界

在第 4 节的基础上额外筛 $q=(N-ds)/k$，固定其至多 $K_0-1$ 个例外带。固定 $k$ 时在所有筛集中丢掉 $p\mid kN$ 的素数，对素数倒数和总损失 $O(L/\exp(L^{\min(\kappa,\eta)}))$。先将基础集放宽到整个 $d\sim D,s\sim P,\ ds\equiv N\bmod k$，$q$ 可取任意整数，包含 0。以 $d,s,q$ 的整除作为坏事件，使用一个统一的偶阶 Bonferroni 上界，不对带负号的项单独放宽。若 $t\mid d,\ u\mid s,\ v\mid q$ 是对应的筛因子（各自平方自由），$(tu,v)>1$ 时无解。其余恰为
\[
 (d/t)(s/u)\equiv N\,\overline{tu}\pmod {kv}.
\]
$t,u$ 之间可以有公因子。(B12) 仍给总误差 $N^{3/4+o(1)}$，因为所有筛因子及组合数都是 $N^{o(1)}$。相对 $DP\varphi(k)/k^2$，各素数的主项中 $p\mid d$、$p\mid s$ 的概率各 $1/p$，同时发生时为 $1/p^2$；$p\mid q$ 的概率为 $(p-1)/p^2$，与前两事件互斥。因此各素数上的主项确为可相乘的概率模型。同一素数的事件先并成一个坏事件，再按不同素数作 Bonferroni，尾项如 F1_BC.md 第 5 节。相对第 4 节额外省 $L^{-\gamma+o(1)}$，允许 $O_K((1+\log L)^{K_0})$ 个例外带组合。将 $\eta$ 取到 $10\eta<\epsilon$，即得 (Z3)。

