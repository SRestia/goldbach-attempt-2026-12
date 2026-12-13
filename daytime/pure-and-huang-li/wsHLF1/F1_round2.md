# Ji-Lab · F1 第二轮交付索引

**结论为未闭合。** 仅假定 Dirichlet GRH（含 ζ）。以下“已证”限于本组已给出推导，仍需项目非作者核验。HLD 的已核验区间由委托人通报，未读其稿，不计为本路线结果。记 $L=\log N,\ k=(N-n)/q,\ h=d\ell,\ n=d\ell j$，$Q,D,T,J$ 为 $q,d,\ell,j$ 的二进尺度。所有正的指数余量固定，不能取临界等号。

## 1　主线

1. **引用并核对。** Huang–Li v2 第 4–5 页的假设对全部可逆类取最大，推论仅需 $a=N,\ (q,N)=1$。Moya 保留严格截点 $n<N-\alpha k$，普通分布侧保留模数与 $N$ 互素。原式 (18) 的移动截点不能省略。见 [F1_proof](./F1_proof.md) §1。已读 HL0 和 HLF2 第一轮稿。
2. **已证。** 记 $T_q(y)=\sum_{n\le y,\ q\mid N-n}\Lambda(n)\mu(N-n)$。平方模数 $p^2$，$p\nmid N$ 时 $T_{p^2}=0$。故在任意对数精度下，对角中心化目标等价于 $\sum_{q\le N^\sigma,(q,N)=1}\max_{y<N}|T_q(y)|\ll_A NL^{-A}$，要有固定 $1/2<\sigma<1$。另切互补因子，把移动截点放到普通素数一侧，[F1_proof](./F1_proof.md) (8) 给出
\[
 G(N)=\mathfrak S(N)N+
 \sum_{q\le N^\sigma,(q,N)=1}\mu(q)\log q\,T_q(N-1)
 +O_\epsilon(N^{1-\min(\sigma-1/2,1-\sigma)/2+\epsilon}).
\]
因此加权绝对端点 $o(N)$ 也充分，与 HL0 §10 的方向一致。另见 (16) 的光滑带符号条件、(18) 的平均结论。
3. **已证。** [F1_TypeII](./F1_TypeII.md) (T1) 给短除数上限 $R$ 的范数 $\ll N^{1/2+o(1)}(R+\sqrt{N^\sigma})$。Vaughan 取 $U=V=N^{1/5}$ 时前三项有幂省。余项的真权为 $\mu(d)\Lambda(\ell)\mu(qk)$，方程 $d\ell j+qk=N$。
4. **已证，待外核。** [F1_moments](./F1_moments.md) 命题 A 和 [F1_mirror](./F1_mirror.md) 命题 C、D。按前稿 §1 定义 $W(x)$ 为中小素因子占据的带数。对每个 $A$ 取充分大固定 $K$，$W(k)\ge K$ 的 Type II 有总界 $O_A(NL^{-A})$。当 $N^\delta\le q\le N^{1-\delta}$ 且 $d,\ell\ge N^\delta$ 时可扩大到 $\max(W(k),W(d),W(j))\ge K$。保留逐模绝对值和移动端点。
5. **已证。** [F1_frontier](./F1_frontier.md) (R1)–(R4) 将 $W(k)\ge K$ 的结果推广到完整 $\Lambda$。每段 $Q\le N^\sigma$，$0<\sigma<1$，完整未中心化和、中心化和及不加子区间限制的 Vaughan 余项均 $\ll_\epsilon NL^{-1/2+\epsilon}$。
6. **首个断点。** [F1_frontier](./F1_frontier.md) (R5) 要对 $W(k)<K(A)$ 仍有逐模移动绝对总界 $O_A(NL^{-A})$。直接相加只给 $O(NL^{1/2+\epsilon})$。

## 2　原权覆盖表

|参数或限制|已得的上界或范围|核查入口|
|---|---|---|
|$Q$ 指数 $.456$ 至 $.510$，$h\le N^{.515}$|委托人通报 HLD 已核验|未重复|
|$N^\xi\le Q\le N^{11/21-\xi}$，任一 $D,T,J$ 块|$NL^{-1+\epsilon}$，若 $J\ge N^{\delta'}$ 则 $NL^{-3/2+\epsilon}$|[F1_boxes](./F1_boxes.md) (X1)–(X2)，[F1_sieve](./F1_sieve.md) (Y1)|
|$D,T,Q\asymp\sqrt N,\ j=1$|$NL^{-1+\epsilon}$，任取 $O(QL^{-\nu})$ 个模数时能支付 $\log q$|同上，短 $j$ 只需二元计数|
|$N^{.515}<h\le N^r,\ r<377/704$，固定 $D,T$，合并全部 $j$|$NL^{-2+\epsilon}$，只固定 $D,T,h$ 中一个尺度时为 $NL^{-1+\epsilon}$|[F1_boxes](./F1_boxes.md) (X11)，[F1_sieve](./F1_sieve.md) (Y2)|
|上行区间，$k$ 有 $[\exp(L^\eta),\exp(L^{1-\eta})]$ 中素因子|任意对数节省，允许对数幂有界的合并除数权和自由 $j$|[F1_BC](./F1_BC.md) (B1) 配 [F1_trilinear](./F1_trilinear.md) (H11)、[F1_trispectral](./F1_trispectral.md) §8、[F1_adaptive](./F1_adaptive.md) (AD8)，三级上限 $14/27,192/359,377/704$|
|真实 Type II，$704r+839p_0<377,\ 0<a<p_0\le.04$，$k$ 有 $[N^a,N^{p_0}]$ 中素因子|幂省。下限为 $\exp(L^{.1})$ 时任意对数节省|[F1_level](./F1_level.md) §§1–3。§4 候选把 839 改为 743，已组内核对|
|$Q$ 指数 $.456$ 至 $.510$，$.515<\log_N h\le .535$，$d$ 有 $[N^{.08},N^{.1085}]$ 内素因子或全部素因子不超过 $N^{.0285}$|全 $k$ 幂省，沿用 $d,\ell>N^{1/5}$|[F1_spectral](./F1_spectral.md) §6.2|

除另注明外固定 $d,\ell\ge N^\delta$。(Y1)–(Y2) 对任意模数集的正尾另乘 $\sum_{q\in\mathcal Q}1/q$，另有 $NL^{-A}$。分离权 (S1)–(S2) 还允许重选 Vaughan 参数令新余项 $h>N^{.5635}$，$Q$ 指数 $.49$ 至 $.51$ 时可用 $.589$。这不代表原区间逐块获证。


## 3　平衡块与其他权

* **已证。** [F1_bulk](./F1_bulk.md) (U1) 对任意固定 $0<\tau<.1$，组合删减误差 $\ll NL^{-1-\tau^2/3000}$。余下 $W(d),W(k)<K_0$ 且 $\ell$ 为素数。若 $\nu_x(t)$ 计 $x$ 的不超过 $\exp(L^t)$ 的不同素因子，则 $0\le t\le1$ 上 $\nu_d(t),\nu_k(t)$ 都离 $(t-1/2)_+\log L$ 至多 $\tau\log L$，$\nu_q(t)$ 离 $t\log L$ 至多 $\tau\log L$。须先用标记估计再作正筛。(U3) 可用 $L^\nu$ 个端点作网格，误差 $NL^{-1-\nu+\epsilon}$。
* **断点。** 在该集合上仍缺 $\sum_{q\sim Q}\max_y|\sum\mu(d)\Lambda(\ell)\mu(qk)|=o(N/L)$，这仅是加权单块目标。此处 $h\asymp N$，上表小指数方法不能移用。有限矩的路径长度和根剩余类计数共同限制 $\theta<1/2$。正筛没有判断 $\mu(d)\mu(k)$ 的联合奇偶。
* **已证。** (U4) 对 [F1_signed_k](./F1_signed_k.md) (V1) 的权（含乘性相位与共同或合适的移动截点），平方根单块 $NL^{-3/2+\epsilon}$，(Y2) 对应 $NL^{-5/2+\epsilon}$，均可再乘 $\log q$。后者还能合并全部允许的 $Q$，固定 $D,T$。
* **已证。** [F1_signed](./F1_signed.md) (Z3) 在 $d,k=\sqrt N\exp(O(L^w))$，改在 $k$ 取绝对值与独立 $q$ 区间，$\zeta=1_{(q,N)=1}$ 或 $\mu^2(q)1_{(q,kN)=1}$。带 $\log q$ 的界 $NL^{-3/2+3w+\epsilon}$，$w<1/2$ 时 $o(N)$，中心化对数可取 $w<5/8$。
* **已证。** [F1_long](./F1_long.md) (L11) 对 (K13) 两自由变量组合令 $x,y$ 为 $d\ell,k$ 尺度指数的较大、较小者。$448x+256y<377$ 有固定余量且 $D\ge N^\xi$ 时有幂省。应用于长 $\ell$ 要合并所有 $\ell>V$ 及自由 $j$，不能固定 $j=1$。当 $q\ge N^\alpha,\ \alpha>199/448$，$q\le N^\sigma,\sigma<1$，(L13) 对 $\mu(q)$ 符号、行列低变差矩阵权给下述替换误差幂省。
* **已证。** [F1_even](./F1_even.md) 与 [F1_transfer](./F1_transfer.md) 设 $E(n)=\tfrac12\mu^2(n)\sum_{d\mid n}\mu(d)|\log(d/\sqrt n)|$，$\widetilde E=1_{(n,N)=1}E$。原范数作用于 $\Lambda+2\widetilde E$ 每段 $\ll NL^{-2+\epsilon}$，中心窗口 $Q=\sqrt N\exp(O(L^w))$ 为 $NL^{-5/2+w+\epsilon}$。(A11) 给
\[
 G(N)=4\sum_{n+m=N,\ (n,N)=1}E(n)E(m)+O_\epsilon(NL^{-1+\epsilon}).
\]
* **断点。** $E$ 支撑在平方自由、正偶数个素因子的合数上，半素数给正值，四素数可给负值。未证相关和 $\gg N/L^{1-\delta}$（任意一个固定 $\delta>0$ 即足够）。未给有效起点。

## 4　核验

两轮脚本均以指定 Python 的 -I -B 运行。只验证有限恒等式和局部代数。各稿列实际打开的文章和未查的版本。方法上的预印本不作定理输入。建议优先核验矩引理 (6)、(10)、(12)、(15)，交换两列的 (M1)–(M3)，谱估计 (J2)、(J18)、(AD8)、(L10) 以及 (LV3) 和 (LV5)。
