# F1 第四轮　HLD (125) 与断点 B 的精确比较

已读委托人许可的 HLD_r3.md，未打开 HLD 工作区。(125)、(141) 的核验状态依委托人通报。标记推论依赖 F1 第三轮命题 A、D，仍待项目非作者核验。高低频比较和实解恒等式不依赖这两条。

## 1　共同区间与低频误差

设 $N$ 为充分大的偶数，$M=\sqrt N,\ L=\log N,\ I=[3M/4,4M/5]$，$\mathcal Q=\{q\in I:(q,N)=1,\ \mu^2(q)=1\}$。定义 F1 单位块，逐模除去固定符号 $\mu(q)$ 后为
\[
 B_q(y)=\sum_{\substack{d,\ell\in I\\d\ell+qk=N,\ d\ell\le y\\
                   (d\ell,N)=(k,qN)=1}}\mu(d)\Lambda(\ell)\mu(k).
 \tag{B4.1}
\]
$d\ell=N-qk$ 与 $(q,N)=1$ 保证 $(d\ell,N)=1\iff(k,N)=1$，且 $(d,q)=1$ 自动。几何上 $.45M\le k\le (7/12)M$，故 HLD 的 $w(k/M)$ 恒为 1。HLD 的 $S_q$ 是把本式的 $\mu(k)1_{(k,qN)=1}$ 换成 $U_q(k)$，同时撤销 $(k,q)=1$，只保留 $(d\ell,N)=1$。这是完整求出 $b$ 以后的精确正交，不能在非解处把 $U_q$ 当成 Möbius。

**已证。** 对 $H=M^{.96}$，一致有
\[
 \max_{q\in\mathcal Q}\max_{y<N}|B_q(y)-S_q(y)|\ll M^{.98+o(1)}.
 \tag{B4.2}
\]
沿用 HLD 的 $P=\lceil M\rceil,\ A_q(a)$，先证 $\sum_{|a|\le H}|A_q(a)|^2\ll M^{1+o(1)}H$。令 $\sum |c_a|^2=1$，设 $F(x)=w(x)\sum c_a e(-aMx/P)$，支撑于 $(.4,.7)$。在 $\log x$ 坐标作 Fourier 变换，由 $M/P$ 离零及普通 Fourier 正交有 $\|\widehat F_{\log}\|_2\ll1$。对 $|t|>100H$ 逐项非驻相积分，任意固定 $j$ 下 $\widehat F_{\log}(t)\ll_j H^{1/2}|t|^{-j}$，故尾部可用平凡界吸收。其余 $t$ 的 $L^1$ 质量为 $O(\sqrt H)$。反演后用 F1_TypeII.md (T3)，即 GRH 下 $\sum_{k\le P,(k,qN)=1}\mu(k)k^{it}\ll M^{1/2+o(1)}$，高度与模数均多项式。这给出所需对偶界。有限 Fourier Parseval 给低频插值在 $1\le k\le P$ 上的平方和 $\ll H M^{o(1)}$。每个 $k$ 的真实 $(d,\ell)$ 权的绝对总量至多 $\sum_{\ell\mid N-qk}\Lambda(\ell)\le L$，再用 Cauchy 得 (B4.2)。

统一选任意 $y_q<N$，用 $|S_q|+|B_q|\ll ML$，则
\[
  \sum_{q\in\mathcal Q}|B_q(y_q)|^2
  =\mathcal D_{\rm HLD}(A,\mathbf y,\mathcal J)+O_A(M^3 L^{-A}),
 \tag{B4.3}
\]
其中 $\mathcal D_{\rm HLD}$ 就是 (125) 的四项远距限制后的和。已吸收 $O(M^{2.98+o(1)})$。因此 HLD (125) 右端的任意对数节省和 F1 在这个区间及单位条件下的**未加标记过滤的整块**任意对数节省等价。双向分别用 $\sum |B_q|^2\ll ML\sum |B_q|$ 和 $\sum |B_q|\ll M^{1/2}(\sum |B_q|^2)^{1/2}$，可预先增加对数精度。取极值时可对各 $q$ 选自身端点。

## 2　与完整 F1 块相差的条件

F1_bulk.md 原和允许 $(d,N)>1$。若 $\ell$ 是不整除 $N$ 的素数，令 $g=(d,N)=(k,N)$，后者由方程与 $(q,N)=1$ 保证。高次幂及 $\ell\mid N$ 的原和贡献 $\ll N^{3/4+o(1)}$，由倒数和及约数界得到。非零项上 $g$ 平方自由，写 $d=gD,\ k=gK$，则
\[
     D\ell+qK=N/g,\qquad (DK,N)=1,\quad(K,q)=1,\quad
     \mu(d)\mu(k)=\mu(D)\mu(K).
\]
此时 $D\in I/g,\ell,q\in I,\ D\ell\le y_q/g$。若 $g>\exp((\log L)^3)$，原和可删至任意对数精度。因其对应的 $n$ 计数至多 $N\sum_{g\mid N,\ g>\exp((\log L)^3)}1/g$，取 Rankin 参数 $1/\log L$，乘积 $\prod_{p\mid N}(1+p^{-1+1/\log L})\ll L^{O(1)}$（在 $p=L^2$ 处分段），再用固定次约数矩。小 $g$ 按 $1/g$ 调和质量计，不能把所有 $g>1$ 当作零。例如 $N$ 为 2 的幂时 $g=2$ 在方程上仍然可能。HLD 给出的单一 $I$ 与单位条件不会自动覆盖这些长宽比，且平衡块不能代表全部 (R5)。

## 3　已证的均方改进，使用第三轮标记命题

固定 $A$，取阈值 $K_0$ 使 A、D 的误差小于 $NL^{-A-5}$。可在 (B4.1) 只留
\[
                  W(d),W(k)<K_0 .                              \tag{B4.4}
\]
命题 D 对本单位块适用。确实在 $W(k)\ge K_0$ 时将 $(d,N)=1$ 作为 $d$ 上的互素条件加入 (7)，GRH 的模数仍为多项式。对 $W(k)<K_0$ 而 $W(d)\ge K_0$，用 $(k,N)=1$ 代替，抽出的标记素数均与 $N$ 互素，(M1) 的主特征即可带入。其他地方保持原绝对界。$q$ 的集合和 $y_q$ 均允许任取。

记留下的和为 $B_q^0(y)$，删高次幂。由 $\sum_q\max_y|B_q-B_q^0|\ll NL^{-A-5}$ 乘 $O(ML)$ 就可替换 (B4.3) 的二次矩。由 F1_sieve.md §3.2 的逐模正计数，$|B_q^0|\ll_\epsilon M L^{-1+\epsilon}$。这里 $D,T,Q\asymp M$，只用两变量 Weil 界。故
\[
  |\mathcal D_{\rm HLD}|\ll_\epsilon M^3 L^{-2+\epsilon},           \tag{B4.5}
\]
这里 (125) 中截断近对角的精度参数至少取 3。这个结论依赖 F1 的有限矩证明。

取 F1_bulk.md (U1) 的典型条件 $\mathcal C_\tau$，其和记 $B_q^\tau$。该稿的推导对单位块也成立，理由同上。由于典型条件是 (B4.4) 的子集，剩余两和上确界均为 $O_\epsilon(M L^{-1+\epsilon})$。结合 (U1) 及标记误差得到
\[
  \mathcal D_{\rm HLD}
      =\sum_q |B_q^\tau(y_q)|^2+O_\tau(M^3 L^{-2-c_\tau/2}),
      \qquad c_\tau=\tau^2/3000,                                \tag{B4.6}
\]
其中 (U1) 的带参数选得更近 $1/2$，使 $1-2\gamma+\eta<c_\tau/4$。这里没有在 $P_q$ 的 $b$ 频率项内部先要求 $k$ 为整数。先恢复实解，再剥离标记，最后使用 (125) 在总和层面的相等。

因此 $\mathcal D_{\rm HLD}=o(M^3/L^2)$ 足以给 (B) 的 $o(N/L)$。反向仅知一矩 $o(N/L)$ 时，用现有上确界会损 $L^\epsilon$，不能据此称临界两者等价。(U1) 的固定对数节省也不能把任意对数精度的 (125) 归结为只看 $\mathcal C_\tau$。

## 4　一个无损的临界等价式

令 $b_q=|B_q^\tau(y_q)|$，$V=M/L$。则
\[
 \sum_q b_q=o(M^2/L)
 \quad\Longleftrightarrow\quad
 \sum_q\frac{b_q^2}{1+b_q/V}=o(M^3/L^2).                         \tag{B4.7}
\]
正向逐项用 $b_q^2/(1+b_q/V)\le V b_q$，反向在 $b_q\le V$ 上用 Cauchy，在其余处用该项 $\ge V b_q/2$。两边对所有截点同样一致。该式没有给出额外抵消。

## 5　无须未知权的临界等价及与 (J8) 的衔接

采用 F1_R4_far.md (F4.12) 的加强删带，令 $\mathcal D_q$ 为其中固定 $q$ 后远距和的值，允许 $\mathcal J_q$ 是空集。事实上本轮证明给
\[
  \sum_{q\in\mathcal Q}\left|\mathcal D_q-|B_q(y_q)|^2\right|
       \ll_A M^3 L^{-A}.                                       \tag{B4.8}
\]
理由是 (F4.11) 已在模数求和**之前**取模，三个算术近对角的删除逐模计数，同样满足此强形式，(B4.2) 也是逐模的。因
$|\sqrt{|z|}-b|^2\le ||z|-b^2|\le |z-b^2|$ 对 $b\ge0$ 成立，以两倍精度应用 (B4.8)，Cauchy 给
\[
 \sum_{q\in\mathcal Q}\left|\,\sqrt{|\mathcal D_q|}-|B_q(y_q)|\,\right|
    \ll_A NL^{-A}.                                              \tag{B4.9}
\]
从而在共同单位块，**临界的必要且充分式**可直接写为
\[
 \sup_{\mathbf y}\sum_{q\in\mathcal Q}\sqrt{|\mathcal D_q|}
                     =o(N/L).                                  \tag{B4.10}
\]
无需以未知 $B_q$ 自身加权。取 $A>2$ 的相应删带精度即可。在临界点，普通有符号总二矩的充分性和 (B4.10) 的等价性不应混淆。

若用本轮 (Q1) 及 F1_R4_cov.md (J8)，记 (J8) 绝对值内为 $C_q$，由 (J7) 及正量删减，(B4.9) 中 $B_q$ 可换成 $C_q$，误差为 $O_D((N/L)e^{-D\sqrt{\log L}})$。还有
\[
 \sum_q\left|\mathcal D_q-|C_q|^2\right|
 \ll_D (M^3/L^2)e^{-D\sqrt{\log L}}.
\]
先以 (Q1) 在平方前替换到 $\Omega$，损 $O(ML)$ 的因子可预留对数幂。余下两和由 (J5)、(P1) 逐模界均至多 $(M/L)e^{C_0\sqrt{\log L}}$，故 (J7) 及正量删减预取 $D+C_0+2$ 即可。这样将远距估计需要的抵消定位到真素数条件下的联合奇偶，仍允许原始的各模数独立端点。

