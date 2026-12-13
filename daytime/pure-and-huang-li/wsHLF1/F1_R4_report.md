# Ji-Lab　F1 第四轮总报告

**未闭合。** 本轮只假设 Dirichlet GRH。新增结果为作者证明稿，尚需非作者核验。下文标注“已证”表示稿内附推导，依赖前轮证明的明确列出。没有给出有效 $N_0$。

## 1　目标和核验入口

记 $M=\sqrt N,\ L=\log N,\ r=\log L$。$N$ 逐个取充分大偶数。原文 [Huang–Li v2，第 4–5 页](https://arxiv.org/pdf/2005.03811#page=4) 的完整假设对全部可逆类取最大，作者指出可只要求 $a=N$。使用 [Moya 移动截断修补](https://zenodo.org/records/21939906) 及获准读取的 HL0_r1.md 的核验意见。普通分布误差和也要限制 $(z,N)=1$。对角版本有
\[
 T_q(y;N)=\sum_{n\le y,\ q\mid N-n}\Lambda(n)\mu(N-n),\quad
 \sum_{\substack{q\le N^\beta\\(q,N)=1}}\max_{y<N}|T_q(y;N)|
       \ll_A NL^{-A}\qquad(\exists\beta>1/2,\ \forall A>0).
\]
这与对角中心化版本在任意精度族上等价，见 F1_proof.md §1；取小素数平方模数可反控中心。第三轮的剩余式 (R5) 在 F1_frontier.md §5。平衡单块的弱目标 $\sum_q\max_y|S_q(y)|=o(N/L)$ 只支付单块的 $\log q$。

本轮 $j=1,\ d,\ell,q\asymp M,\ d\ell+qk=N$，$n=d\ell\le y<N$。$S_q$ 对真实系数 $\mu(d)\Lambda(\ell)\mu(qk)$ 求和。除特别指明，不按 $N$ 平均。范围换成 HLD 共同单位块时取 $I=[.75M,.8M]$，$d,\ell,q\in I$，$(q,N)=1,\mu^2(q)=1,(d\ell,N)=1$。

## 2　逐个 $N$ 的证明链

1. **已证，边际与局部分布。** F1_R4_parity.md (P1)–(P8) 在真素数 $\ell$ 上以任意 $O_A(ML^{-A})$ 逐模误差恢复 $P_z(d),P_z(k)$ 的联合模型，$z=M^{c_A\log r/r}$，$P_z(x)=\prod_{p\le z}p^{\min(2,v_p(x))}$。对 $p\nmid q$ 是均匀 $\xi\bmod p^2$ 与 $N-\xi$ 的赋值，对 $p\mid q$ 是 $d$ 单位、$k$ 均匀。不同素数独立。这里用了真 $\Lambda$ 的 Vaughan 恒等式、无权的区间、CRT 和逆元和。不能把模型的独立性延到 $z$ 以上。该稿后半沿用 F1_signed_k.md (K1) 证明单边签名与两次投影，(P11) 可同时去掉素数 $\ell$ 和 $k$ 的单大素数尾，但投影后两种选择的绝对量都增大，见 (P13)、(P14)。
2. **已证，直接针对 $\mathcal C_\tau$。** F1_R4_cov.md (J3)、(J9)–(J11) 不靠第三轮命题 A。在 $0<\tau<1/20$，第三轮带参数充分靠近 $1/2$，$w=\exp(L^{1-4\tau})$ 时，逐 $q$、逐 $P_w(d),P_w(k)$、逐三坐标固定细区间编号分别取最大截点和绝对值，真 $\mathcal C_\tau$ 内两个余因子符号 $\eta_x=\mu(x/P_w(x))$ 的失衡各自总计 $\ll_\tau NL^{-1-\tau^2/3000}$。关键是用 $q$ 或 $\ell$ 作模数，交换后都可用 F1_BC.md (B4)。测试小素因子只把模数放大 $N^{o(1)}$ 倍。(J10) 的截短多项式避免直接把中心项误差乘巨大格子数。
3. **已证，依赖第三轮矩。** F1_R4_prime.md (C1)–(C8) 给任意系数 $f(k/P^+(k))$ 或交换式，对侧有足够标记时任意 $NL^{-A}$。关键是 (C4) 局部模型，主特征主项显式扣除后才可用矩估计，模型本身用 (B4)。单独指定一端恰有固定 $j_0$ 个不同素因子，即使对侧无标记，也得 $O_{j_0,\epsilon}(NL^{-3/2+\epsilon})$。若个数至多 $\lambda r$，上界指数变成 $-3/2+\lambda(1-\log\lambda)+\epsilon$。没有证明在每个素数片上都有任意对数节省。
4. **已证，依赖第三轮矩的增量证明。** F1_R4_moment.md (Q1)–(Q5) 将列表长度按带号调整。对 $\log p\in(2^{-i}\sqrt L/r^4,2^{1-i}\sqrt L/r^4]$、下端至少 $r^4$ 的带，去 $p\mid N$，以 $V(x)$ 表示所有占据带的 $i+1$ 之和。当 $\max(V(d),V(k))\ge C_A r$ 有任意精度。余部正量 $\le (N/L)\exp((2\pi\sqrt{C_A/3}+o(1))\sqrt r)$，指数常数在 HLD 单位块也达到，见 (J12)。全块上界因此可写为 $(N/L)\exp(O(\sqrt r))$。
5. **已证，临界归约。** F1_R4_cov.md (J1)–(J9) 改取 $w=\exp(L e^{-4b\sqrt r})$，$b$ 充分大。只在新矩余部正量删减。对任意预选 $D$ 可用 $O_D((N/L)e^{-D\sqrt r})$ 误差将未知素因子数压至每边 $O_D(\sqrt r)$，典型轨迹窗口压至 $O_D(r^{3/4})$，两个边际均衡到同一精度。移回第三轮用整个和分别比较 (U1)、(Q1)，不可对两次符号删减随意取交。
6. **断点。** 在每个状态 $s=(a,c,\mathbf i)$ 中，$a=P_w(d),c=P_w(k)$，细区间编号 $\mathbf i$ 可选，$T_{q,y,s}$ 是保留解的 $\log\ell$ 正质量，$\Gamma_{q,y,s}$ 是两尾符号的条件协方差，空格取零。仍需
\[
 \sum_q\max_{y<N}\left|\sum_s\mu(a)\mu(c)T_{q,y,s}\Gamma_{q,y,s}\right|
 =o(N/L).
\]
这与弱目标等价，另有直接在原 $\mathcal C_\tau$ 上取 $w=\exp(L^{1-4\tau})$ 的版本。无任意精度推广。任意精度保留 $\max V<C_A r$ 整个余部的真实联合符号，不能删掉所有小概率事件，更不能只保留典型集。两种边际各自公平允许两个符号完全相同或相反。此处尚未给出满足原算术条件的反例，也没有证明与通常固定移位 Chowla、二元 Goldbach 或普通 EH 中任何一个等价。


## 3　HLD 与 F1

7. **已证。** 已读 HLD_r3.md，包括 §§18–20。F1_R4_link.md (B4.2) 逐模把高频插值在真解上换回 $\mu(k)$，误差 $M^{.98+o(1)}$。HLD (125) 和无标记限制的 F1 共同单位块在任意精度族上等价。(F4.12) 把可删频差带从 $M^{.92}$ 扩至 $M/L^{B(A)}$。以 $\mathcal D_q$ 记剩余远距和，(B4.8)–(B4.10) 证明对任意 $y_q$，
\[
 \sum_{q\in\mathcal Q}\left|\sqrt{|\mathcal D_q|}-|S_q(y_q)|\right|
       \ll_A NL^{-A}.
\]
因此临界的无损等价是 $\sup_{\mathbf y}\sum_q\sqrt{|\mathcal D_q|}=o(N/L)$。普通总二矩 $o(M^3/L^2)$ 是充分条件。由 (J13) 即使删三个近对角，只取两个边际都几乎均衡的好格，真实远距对绝对量仍至少 $(M^3/L^2)\exp((4\pi\sqrt{C/3}+o(1))\sqrt r)$。HLD (141) 的原结论在此进一步局部化。一般 F1 的非单位部分另有 $g=(d,N)=(k,N)$ 分层，见 F1_R4_link.md §2。

## 4　每个短窗口，不能指定窗口中哪一个点

8. **已证，不依赖第三轮标记矩。** F1_R4_far.md (F4.13) 在任意 $A$ 下取足够大常数 $B,C$，$H=\lceil L^B\rceil,\ R=\exp(C r^2/\log r)$，有
\[
 \sum_{N\le x<N+H}\sum_{q\le N/R}\max_{y<x}|T_q(y;x)|
 \ll_A HNL^{-A}.
\]
可含 $q=1$ 和非互素模数。依靠局部弧积分的 Mellin 等距变换，最大素因子分解，GRH 下的素数和及主极点分离。$F(n)$ 固定且二次矩 $\ll NL^{O(1)}$ 时可替换 $\Lambda(n)$。对任意 $F$ 的门槛量级有下界见 (F4.17)，不反驳 $\Lambda$。固定移位若完全放开 $f_{d,\ell}$ 甚至能用真 $\mu(N-d\ell)$ 构造饱和，见 §10。
9. **推论。** 用前稿 F1_proof.md (8)，取 $\sigma=3/4$。记
$\mathfrak S(x)=2\prod_{p>2}(1-(p-1)^{-2})\prod_{p\mid x,\ p>2}(p-1)/(p-2)$，
$\mathcal R_2(x)=\sum_{p+p'=x}\log p\log p'$（有序）。对每个 $A>0$ 可选上述 $B$ 使
\[
  \sum_{\substack{N\le x<N+H\\2\mid x}}
         |\mathcal R_2(x)-x\mathfrak S(x)|\ll_A HNL^{-A}.
\]
因为 (8) 的扭曲误差至多 $O(L)$ 倍 (F4.13) 的内和，预取精度 $A+2$。由 $\mu^2(x-n)$ 截去的素数幂和 $\Lambda(n)$ 中真幂的处理只损 $O(N^{1/2} L^3)$，(8) 的普通端误差 $\ll_\epsilon N^{7/8+\epsilon}$。该式是窗口推论，不主张优先权。窗口长度也随精度变，不能固定 $H$ 再任意增大 $A$ 以排除指定的例外。

## 5　来源与检查

本轮重开 [Huang–Li v2](https://arxiv.org/pdf/2005.03811#page=4)、[Moya 记录页](https://zenodo.org/records/21939906)、[Bettin–Chandee 定理 1](https://arxiv.org/pdf/1502.00769#page=2) 和 [Hughes 预印本第 43 页](https://arxiv.org/pdf/2612.15815#page=43)。Moya 的在线 PDF 直链重开失败，本轮另用已有本地副本核读第 6、12 页的引理 4.1、推论 7.1，未逐页重核。Bettin–Chandee 精确范数和条件见 F1_BC.md (B3)，是 (B4) 的外部输入。Hughes 仅作想法及相近障碍的比较。没有把任何未发表结果作已证输入。完整 Kloosterman 和输入在本轮重核 [Pascadi 第 12 页引理 3.8](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/D8E4EE07BDAA6D41CCD8C5455D81CD7A/S0010437X2500747Xa.pdf/smooth_numbers_in_arithmetic_progressions_to_large_moduli.pdf#page=12)，任意整数 $m,n$ 和正整数 $c$ 有 $|S(m,n;c)|\ll\tau(c)\sqrt{c(m,n,c)}$。未查该文所引 IK 原书。K1 的牛津库链接此次重开失败，不另以该链接作依据。没有打开 HLD 工作目录或另存的 HLF1_r3.md。

本轮前八个文件为本报告与 F1_R4_link.md、F1_R4_prime.md、F1_R4_cov.md、F1_R4_moment.md、F1_R4_parity.md、F1_R4_far.md、F1_R4_check.py。使用指定 Python 加 -I -B 实测，(J10) 98,272 次、(J4) 615,472 次、(J8) 格子 350 个均通过，只检查有限恒等式。建议先核 (P1)、(J3)、(J9)–(J11) 和 (F4.13)，这些与待核的标记矩可拆开。


## 6　最后补充的真实下界

本轮还创建了第九个文件 F1_R4_lower.md。该稿 (L1)–(L3) 证明，在每个大尺度的正比例偶数上，完整 $\Lambda$ 靶中孤立 $k$ 素数的模数绝对和至少 $\gg X/\log X$，在平衡 Type II 中孤立 $d,k$ 同时为素数的片至少 $\gg X/\log^2 X$，分别计数。前者不能独立支付 $\log q$，后者不能单独达到任意对数节省。联合 (F4.13) 还证明对正比例偶数，这些质量确实在相同模数内由其余片抵消。留意 (C3) 是 Type II 只指定一端，不能与完整 $\Lambda$ 的下界混同。


更强的 (L4)–(L6) 是逐个偶数的结论。在 $\sqrt N L^{B_*}\le Q\le N^{1-\delta}$ 上，完整 (R5) 孤立 $\omega(k)=j,\ W(k)=0$ 后的二进模数绝对和对每个充分大偶数至少 $\gg_{\delta,j}(N/L)(\log L)^{j-1}$（$j\ge1$ 固定）。取 $j-1=\lfloor(\log L)/2\rfloor$ 或再加一，两片分别至少 $\gg_\delta N/(\sqrt L(\log L)^{5/2})$。因此 (R4) 正量的对数指数已达到。把 $j=1$ 在任意固定的 $(1/2,\beta)$ 内指数段求和，逐点至少 $\gg N$。这是对单独处理素数片策略的实际否定，原和仍有跨片联合抵消的可能。



最终加强见 (L7)–(L8)，$|j-1-r/2|\le\sqrt r$ 的每个固定计数片下界为 $\gg N/\sqrt{Lr}$。把中央计数按奇偶分别合并，每一种达到 $\gg N/\sqrt L$，且允许再保留 $q,k$ 的全部典型轨迹。该结论仅针对完整 (R5) 上的真素数 $n$ 正质量，没有把 Type II 的 $d,\ell$ 条件强加到这一步。

