# Ji-Lab｜路线 D（色散法）完整研究报告

## 一、结论

**未闭合。** 在只允许使用 Dirichlet GRH 和已发表定理的条件下，我没有证明 Huang–Li 所需的完整扭曲分布估计，也没有证明二元哥德巴赫猜想。

本轮取得了三项主要进展。

1. **真正的 Vaughan Type II 余项可以部分越过平方根。** 保留原始 Möbius 扭曲、逐模绝对值和独立移动截点，在一段连续的 \(q\) 范围内，把可处理的卷积除数 \(h=d\ell\) 推进到 \(N^{0.515}\)。
2. **小模数也有可处理的 Type II 区间。** 通过 Heath-Brown 型分解以及 Maynard 的双线性、三除数估计，在附加模数分解条件下，覆盖了包括 \(q=1\) 在内的区间。
3. **完整余项可以进一步缩减到一个明确的高频 Kloosterman 分数和。** 低频部分已经获得幂次节省。剩下的高频相关抵消是本路线尚未解决的断点。

另已独立复算 HL0 提出的单端点归约，在 GRH 下得到带幂次误差的公式。

以下“已证”均指本轮给出的推导，允许使用题面指定的 GRH，尚未经过外部同行评审。不主张文献优先权。

---

## 二、原始目标及归约核验

令

\[
L=\log N,\qquad f_N(n)=\Lambda(n)\mu(N-n),
\]

\[
F(y)=\sum_{n\le y}f_N(n),\qquad
T_q(y)=\sum_{\substack{n\le y\\n\equiv N\pmod q}}f_N(n).
\]

### 1. 【引用】Huang–Li 原始假设

已打开并核读 [Huang–Li 原文，第 4–5 页](https://arxiv.org/pdf/2005.03811#page=4)。

原文正式假设对所有既约剩余类取最大值。其第 5 页说明，归约只需要 \(a=N\bmod q\) 这一类。

因此本路线的目标是存在固定 \(\sigma>1/2\)，使每个固定 \(A>0\) 和所有充分大的偶数 \(N\) 满足

\[
\boxed{
D_\sigma(N)=
\sum_{\substack{q\le N^\sigma\\(q,N)=1}}
\max_{y<N}
\left|T_q(y)-\frac{F(y)}{\varphi(q)}\right|
\ll_A NL^{-A}.
}
\]

本轮具体选择 \(\sigma=0.51\)。

### 2. 【已证】同意 HL0 的归约修补

已读用户指定的 `HL0_r1.md`，并核读了 [Moya 修补原文](https://zenodo.org/records/21939906)。

独立核算确认：

- 原式 (18) 在交换求和后必须保留移动截断。
- 写 \(m=N-n=dk\)，则 \(d>\alpha\) 精确等价于

\[
n<N-\alpha k.
\]

- 普通素数分布误差中，将模数合并为 \(z=[b^2,d]\) 时必须保留 \((z,N)=1\)。
- 原归约没有给出有效的 \(N_0\)。

本轮主线始终保留 \(\max_{y<N}\)。

### 3. 【已证】平方模的强度提醒成立

取最小的满足 \(\ell\nmid N\) 的素数 \(\ell\)。初等最小公倍数估计给出 \(\ell\ll L\)。

当 \(q=\ell^2\) 时，

\[
n\equiv N\pmod{\ell^2}
\Longrightarrow \mu(N-n)=0.
\]

因此

\[
\|F\|_\infty\ll L^2D_\sigma(N).
\]

定义

\[
E_\sigma(N)=
\sum_{\substack{q\le N^\sigma\\(q,N)=1\\\mu^2(q)=1}}
\max_{y<N}|T_q(y)|.
\]

则有

\[
E_\sigma\ll L^3D_\sigma,\qquad
D_\sigma\ll LE_\sigma.
\]

故在要求任意对数幂节省的量词下，两个目标等价。特别是 \(E_\sigma\) 中的 \(q=1\) 必须控制。

---

## 三、证明链

### 4. 【已证】F2 的短除数估计成立

已读用户指定的 `HLF2_r1.md`，并独立核算其短项论证。

对任意 \(|b_d|\le N^{o(1)}\)，有

\[
\begin{aligned}
&\sum_{\substack{q\le H\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{n\le y\\n\equiv N\pmod q}}
\mu(N-n)\sum_{\substack{d\mid n\\d\le D}}b_d
\right|\\
&\qquad\ll N^{1/2+o(1)}(D+\sqrt H).
\end{aligned}
\]

证明结合 GRH 下的 Möbius 特征和界、导子分组、截断 Perron 和乘法大筛。

倒 \(L\) 函数的输入见 [He–Huang，引理 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740?download.pdf=#page=4)。

因此同意 F2 对主要断点的判断。

### 5. 【已证】Vaughan 分解及参数重新选择

使用精确恒等式

\[
\Lambda=
\Lambda_{\le V}
+\mu_{\le U}*\log
-\mu_{\le U}*\Lambda_{\le V}*1
+\mu_{>U}*\Lambda_{>V}*1.
\]

本轮主线选择

\[
H=N^{0.51},\qquad
U=N^{0.062},\qquad
V=N^{0.4375}.
\]

由于 \(UV=N^{0.4995}\)，前三项合计为

\[
O(N^{0.9995+o(1)}).
\]

真正的 Type II 项写成

\[
n=d\ell j=N-qk,\qquad h=d\ell,
\]

\[
b_h=
\sum_{\substack{d\ell=h\\d>U,\ \ell>V}}
\mu(d)\Lambda(\ell).
\]

此时

\[
|b_h|\le\log h,\qquad h>N^{0.4995}.
\]

在展开之前先从真实的 \(\Lambda(n)\) 中剔除 \((n,N)>1\)，总成本只有 \(N^{o(1)}\)。

### 6. 【已证】将 Möbius 扭曲分解成适合色散法的形式

题面要求的答案是：**可以分解，但分解后只有部分区间具有足够长的自由变量。**

例如对任意 \(W\ge1\)，

\[
\mu=
2\mu_{\le W}
-1*\mu_{\le W}*\mu_{\le W}
+1*\mu_{>W}*\mu_{>W}.
\]

更一般地，对 \(k\le N\)，取固定整数 \(J\)，有

\[
\mu(k)=
\sum_{j=1}^{J}
(-1)^{j-1}\binom Jj
\left(1^{*(j-1)}*\mu_{\le N^{1/J}}^{*j}\right)(k).
\]

本轮分别使用了两种分解。

关键操作是先写出

\[
N-n=qk,
\]

再利用

\[
\mu(qk)=\mu(q)\mu(k)1_{(q,k)=1}.
\]

这样能够在合适的区间内改用 \(h=d\ell\) 充当色散模数，将原模数 \(q\) 及其任意对偶符号放进双线性系数。

---

## 四、真正 Type II 余项的逐点成果

### 7. 【引用】Maynard 的均匀剩余类估计

主要输入为已经发表的 Maynard 第三篇论文。

- [牛津大学收录的接收稿及出版信息](https://ora.ox.ac.uk/objects/uuid%3Ada3b7279-d413-4ab1-962e-afa5d67507c2)
- [原文第 5 节，命题 5.2、5.3、5.4](https://arxiv.org/html/2006.08250v1#S5)

其中命题 5.3 的关键条件为

\[
Q_1Q_2=x^{1/2+\delta},\qquad ZM\asymp x,
\]

\[
Q_1^7Q_2^{12}<x^{4-10\varepsilon},
\]

\[
x^{2\delta+\varepsilon}Q_1<Z<
x^{1-\varepsilon}/Q_1.
\]

其系数允许除数函数幂上界，其中一侧必须满足 Siegel–Walfisz 条件。剩余类允许按照两个模数因子的嵌套次序选择。

完整定理陈述、权重核验、主项处理见续稿第 2–3 节。

### 8. 【已证】连续模数区间中的完整扭曲 Type II 估计

定义因子条件

\[
\mathcal C(k):
\quad
\exists a\mid k,\quad
N^{0.485}\le a\le N^{0.545}.
\]

得到

\[
\boxed{
\begin{aligned}
&\sum_{\substack{q\le N^{0.51}\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{1\le n=N-qk\le y\\(n,N)=1}}
\mu(qk)1_{\mathcal C(k)}
\sum_{\substack{h\mid n\\h\le N^{0.515}}}b_h
\right|\\
&\qquad\ll_A NL^{-A}.
\end{aligned}
}
\]

对连续区间

\[
\boxed{N^{0.456}\le q\le N^{0.51}}
\]

可以完全去掉 \(1_{\mathcal C(k)}\)。

原因是除去 \(qk<N/L^B\) 的可忽略尾部以后，

\[
N^{0.485}<k<N^{0.545}
\]

对充分大的 \(N\) 自动成立，可直接取 \(a=k\)。

参数核验为

\[
\ell\le N^{0.453},\qquad d\le N^{0.0775},
\]

\[
7(0.515)+5(0.0775)=3.9925<3.999.
\]

在 Maynard 命题中取 \(\varepsilon=10^{-4}\)，所需双线性变量的指数下限至多为 \(0.4831+o(1)\)，上限至少为 \(0.5469+o(1)\)。

这里保留了：

- 真实的 \(\mu(N-n)\)；
- 真实的 \(\mu(d)\Lambda(\ell)\)；
- 每个模数独立选择的截点；
- 对每个模数取绝对值；
- \(q,h\) 同时超过平方根的区间。

这是本轮最直接回应 F2 断点的成果。

### 9. 【已证】小模数上的额外覆盖

将 Heath-Brown 型分解取 \(J=100\)，结合 Maynard 命题 5.2–5.4，以及完整 Kloosterman 和的 Weil 界，可以得到下列结果。

表中指数均以 \(N\) 为底。各行独立选择 Vaughan 参数。

| \(q\) 的指数范围 | \((\log_N U,\log_N V)\) | 已控制的 Type II 部分 |
|---|---|---|
| \([0.456,0.510]\) | \((0.062,0.4375)\) | 全部 \(h\le N^{0.515}\) |
| \([0.105,0.193]\) | \((0.098,0.4015)\) | 全部 \(h\le N^{0.5001}\) |
| \([0.213,0.220]\) | 同上 | 全部 \(h\le N^{0.5001}\) |
| \([0.405,0.456)\) | 同上 | 全部 \(h\le N^{0.5001}\) |
| \([0,0.243]\) | \((0.120,0.3795)\) | \(h\le N^{0.5001}\)，且 \(d\) 有指数在 \([0.055,0.057]\) 的因子 |

最后一行包含 \(q=1\)，不要求 \(k\) 有特殊因子。

此外，另取 \(U=N^{0.051},V=N^{0.4485}\)，在

\[
N^{0.471}\le q\le N^{0.489}
\]

可推进至 \(h\le N^{0.52}\)。

**重要限制：** 不同 Vaughan 参数会改变 \(b_h\)。不能直接把所有区间当成同一个卷积权下的结果取并集。续稿第 6.6 节给出了按 \(q\) 先分区、再分别分解的合法拼接方式。

---

## 五、第一个断点及其精确差距

### 10. 【断点】完整 Type II 剩余和

固定第 5 步的主线参数，定义

\[
\begin{aligned}
\mathcal B(q,k,h)=
&\{h>N^{0.515}\}\\
&\cup\{h\le N^{0.515},\
q<N^{0.456},\
\neg\mathcal C(k)\}.
\end{aligned}
\]

目前尚须证明

\[
\boxed{
\begin{aligned}
&\sum_{\substack{q\le N^{0.51}\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{1\le n=N-qk\le y\\(n,N)=1}}
\mu(qk)
\sum_{\substack{h\mid n\\h>N^{0.4995}\\
\mathcal B(q,k,h)}}b_h
\right|\\
&\qquad\ll_A NL^{-A}.
\end{aligned}
}
\tag{D}
\]

在任意对数幂节省的量词下，经过已经处理的项目，式 (D) 与工作水平 \(0.51\) 的原目标等价。

当前可以保证的逐点上界为

\[
O(NL).
\]

目标上界为

\[
O_A(NL^{-A}).
\]

**上界差距为 \(L^{A+1}\) 的因子。**

这个差距来自本轮实际能够推出的估计，不能理解为不可能性下界。

### 11. 【已证】完整余项的低频消去

对 \(k\sim K\) 作二进分块，取 \(P=4K\)，定义

\[
A_{q,K}(a)=
\sum_u\mu(u)1_{(u,qN)=1}
w(u/K)e(-au/P),
\]

其中 \(w\) 为固定光滑权，在 \([1,2]\) 上等于 1。

令

\[
\begin{aligned}
B_{q,K,y}(a)
={}&\sum_{\substack{N^{0.4995}<h<N\\(h,qN)=1}}
\frac{b_h}{h}
\sum_{\lambda\bmod h}
e(\lambda N\bar q/h)\\
&\times
\sum_{\substack{k\sim K\\1\le N-qk\le y\\
\mathcal B(q,k,h)}}
e\left(\left(\frac aP-\frac\lambda h\right)k\right).
\end{aligned}
\]

通过有限 Fourier 正交，式 (D) 的内和精确变成

\[
\mu(q)\sum_K\frac1P\sum_{a\bmod P}
A_{q,K}(a)B_{q,K,y}(a).
\]

由 GRH、Mellin 反演、Plancherel 和局部采样可以证明

\[
\sum_{|a|\le T}|A_{q,K}(a)|^2
\ll N^{o(1)}K(1+T).
\]

另一侧由 Parseval 得

\[
\sum_a|B_{q,K,y}(a)|^2
\ll N^{o(1)}PK.
\]

取 \(\eta=0.02\)，则所有

\[
|a|\le KN^{-0.02}
\]

的频率合计贡献至多

\[
\boxed{N^{0.99+o(1)}}.
\]

此结论对完整 Type II 余项成立，保留原来的移动截点。

### 12. 【断点】剩余的高频 Kloosterman 分数和

因此本路线最终缩减到

\[
\boxed{
\begin{aligned}
&\sum_{\substack{q\le N^{0.51}\\(q,N)=1\\\mu^2(q)=1}}
\max_{y<N}
\left|
\sum_{\substack{K\le N/q\\K\ge N^{0.02}}}
\frac1{4K}
\sum_{\substack{a\bmod 4K\\|a|>KN^{-0.02}}}
A_{q,K}(a)B_{q,K,y}(a)
\right|\\
&\qquad\ll_A NL^{-A}.
\end{aligned}
}
\]

**这一式没有证明。**

其困难可明确定位到 \(B\) 中的移动频率核

\[
\sum_{k\in I}
e\left(\left(\frac aP-\frac\lambda h\right)k\right).
\]

它的峰值位于

\[
\frac{\lambda}{h}\approx\frac aP\pmod1.
\]

当 \(a\) 是高频时，\(\lambda\) 也可能是完整模数尺度的高频。系数同时依赖 \(q,a,h,\lambda\) 和逐模截点。

---

## 六、为什么现有谱方法在这里失效

### 1. BFI 和 Maynard 的良分解权估计

已核读 [Maynard II 的定义和相关定理](https://arxiv.org/pdf/2006.07088#page=2)。

BFI 的 \(4/7\) 范围及 Maynard 的 \(3/5\) 范围具有特定的权重分解条件。逐模绝对值对偶化之后产生的任意符号不保证具有这些条件。

此外，本题剩余类 \(N\) 随研究尺度增长。

### 2. Deshouillers–Iwaniec 型谱估计

依据 [Maynard II，第 6 节引理 6.3、6.12](https://arxiv.org/html/2006.07088v1#S6) 中的具体版本进行核验。

直接对 \(\Lambda(uv)\) 的双线性变量使用 Cauchy 后，会留下

\[
\mu(N-uv_1)\mu(N-uv_2).
\]

在需要应用 Poisson 或谱估计的变量 \(u\) 上，这个权不满足光滑导数条件。

第一稿第 6.3 节还给出了一个能量检验，证明裸反射权在高频处确实保留正比例的平方能量。因此，直接照搬光滑权的低频截断没有依据。

### 3. Bettin–Chandee 三线性估计

已打开 [Bettin–Chandee，定理 1](https://arxiv.org/pdf/1502.00769#page=2)。

该估计允许三个独立的任意系数序列，足以处理本轮多个非对角部分。

但是其乘子代价包含

\[
\left(1+\frac{|\theta|T}{DE}\right)^{1/2}.
\]

在本题的高频困难块中，单独固定 \(\lambda\) 应用时，若

\[
q\asymp \sqrt N,\qquad |\lambda|\asymp h,
\]

这一因子已达 \(N^{1/4}\)。

同时，上述移动频率核无法无损写成三个独立系数。

因此，**已核验的这些具体估计能够解决部分区间，尚不足以推出完整高频目标。** 本轮没有证明任何更广泛的谱方法不可能性定理。

### 4. 一个具体的平衡困难块

令

\[
M=\sqrt N,\qquad
q,d,\ell\in[0.75M,0.8M],\qquad j=1.
\]

则 \(h=d\ell\asymp N\)，落在未处理区间。

对应的 Fourier 系数包含

\[
\begin{aligned}
&\frac1q\sum_{r\bmod q}
\sum_d\mu(d)e(rN\bar d/q)\\
&\qquad\times
\sum_\ell\Lambda(\ell)
e\left(-r\ell/q-\frac{ad\ell}{qP_0}\right),
\end{aligned}
\]

其中 \(P_0=\lceil\sqrt N\rceil\)，其余互素限制见续稿式 (37)。

这个具体子块当前可以保证 \(O(N)\)，若逐块完成证明则需要 \(O_A(NL^{-A})\)。

差距为任意对数幂节省。不同子块之间可能发生抵消，本轮没有排除这种可能性。

---

## 七、HL0 单端点候选的独立核验

### 13. 【已证】在 GRH 下得到端点公式

令

\[
K=N^{0.51},
\]

\[
G(N)=\sum_{n<N}
\Lambda(n)\mu^2(N-n)\Lambda(N-n),
\]

\[
Y(N)=
\sum_{\substack{q\le K\\(q,N)=1}}
\mu(q)\log q\,T_q(N-1).
\]

独立计算得到

\[
\boxed{
G(N)=\mathfrak S(N)N+Y(N)
+O(N^{0.996+o(1)}).
}
\]

其中

\[
\mathfrak S(N)=
2\prod_{p>2}
\left(1-\frac1{(p-1)^2}\right)
\prod_{\substack{p\mid N\\p>2}}
\frac{p-1}{p-2}.
\]

证明从

\[
\Lambda(m)=\sum_{qk=m}\mu(k)\log q
\]

出发，按 \(q\le K\) 和 \(q>K\) 切分。

大 \(q\) 一侧保留严格移动截断 \(n<N-Kk\)，展开平方自由指示，取 \(b\le N^{0.004}\)，分别得到以下误差。

| 来源 | 上界 |
|---|---:|
| 大平方因子尾 | \(N^{0.996+o(1)}\) |
| GRH 普通素数分布误差 | \(N^{0.994+o(1)}\) |
| Euler 乘积主项截断 | \(N^{0.755+o(1)}\) |

因此，HL0 提出的候选充分条件在本轮 GRH 推导下获得独立支持。

\[
\boxed{
\sum_{\substack{2\le q\le N^{0.51}\\(q,N)=1}}
\log q\,|T_q(N-1)|=o(N)
}
\]

确实足以推出充分大偶数的 Goldbach 表示。

**该充分条件本身仍未证明。** 更弱的 \(Y(N)=o(N)\) 也没有证明。

---

## 八、其他部分成果

### 14. 【已证】完整扭曲和的例外集估计

对任意固定 \(0<\sigma<1\)，

\[
\boxed{
\sum_{X\le N\le2X}
\left(D_\sigma(N)^2+E_\sigma(N)^2\right)
\ll_{\sigma,\varepsilon}
X^{2+\varepsilon}(\sqrt X+X^\sigma).
}
\]

故对固定 \(A,\varepsilon>0\)，区间内不满足目标估计的偶数至多

\[
O_{A,\sigma,\varepsilon}
\left(X^{\max(1/2,\sigma)+\varepsilon}\right).
\]

在 \(\sigma=0.51\) 时，例外集大小至多

\[
O(X^{0.51+\varepsilon}).
\]

这一结果保留完整扭曲和全部逐模截点，与 F2 第一轮的成果 A 重合。它不能排除最后一个例外偶数。

### 15. 【已证】带符号端点的 \(j=1\) 子范围

在 \(Y(N)\) 的特殊符号权下，利用

\[
\mu(q)\mu(qk)
=\mu^2(q)\mu(k)1_{(q,k)=1},
\]

可对

\[
N^{0.495}\le q\le N^{0.51},
\qquad
N^{0.507}\le d\le N^{0.51}
\]

得到幂次节省，允许 \(n=dt\) 中的 \(t\) 带任意 \(O(\log N)\) 系数。

这包括真正的 \(j=1\) 部分。

此项依赖外部的 \(\mu(q)\) 符号，不能直接推广到逐模绝对值目标。

### 16. 【已证】对称 Goldbach 切分

另取

\[
A_0=N^{0.4998},
\]

直接对 Goldbach 卷积两侧作相同除数切分，得到

\[
\begin{aligned}
\sum_{\substack{n<N\\(n,N)=1}}\Lambda(n)\Lambda(N-n)
={}&\mathfrak S(N)N\\
&+\sum_{\substack{qk+tv=N\\
k,v>A_0\\(qk,N)=1}}
\mu(k)\mu(v)\log q\log t\\
&+O(N^{0.9998+o(1)}).
\end{aligned}
\]

完整的 Bettin–Chandee 三线性估计可以消去其中

\[
\boxed{kv\le N^{1.026}}
\]

的部分。

最坏非零频误差指数为 \(0.99995\)，仍有固定幂的余量。

剩下的 \(kv>N^{1.026}\) 部分尚未得到 \(o(N)\)。

---

## 九、与奇偶影子障碍的关系

本轮没有把内部影子结果当作否决原命题的依据。

证明中实际使用了以下真实算术性质：

1. 权为 \(1\) 的自由变量可以在完整等差数列上作无权计数与 Poisson 求和。
2. 真实 Möbius 函数满足 \(1*\mu=\mathbf1_{\{1\}}\)。
3. \(\log n=\sum_{d\mid n}\Lambda(d)\) 中的 \(\log\) 是普通算术对数。
4. 素数幂权及最大素因子分解允许使用真实 Dirichlet \(L\) 函数的 GRH 估计。
5. 平方自由指示满足精确的平方因子容斥恒等式。

其中无权 CRT 计数、长自由变量和普通对数权，是任意完全积性染色后不能直接照搬的步骤。

这些性质已经产生部分跨越平方根的结果。完整反射符号之间的高频联合抵消仍然没有解决。

---

## 十、计算核验

所有计算均在指定工作目录使用 CPU 完成。

| 核验项目 | 通过数量 |
|---|---:|
| 偶数 \(N\) | 56 |
| \((N,q)\) | 329 |
| \((N,q,k)\) | 6,279 |
| 正整数移动截点 | 24,635 |
| 逆元互反相位恒等式 | 41,330 |
| Vaughan 恒等式 | 1,500 |
| 单端点反向切分 | 31,375 |
| 因子窗口选择 | 4,860 |
| Fourier 反演 | 219 |

其中 2,178 个非空因子窗口均验证了选取唯一性。

Fourier 反演最大数值误差约为

\[
2.20\times10^{-14}.
\]

另验证了 \(N=10,\alpha=2\) 的移动截断问题，直接删除截断会导致差值

\[
2(\log 2)^2.
\]

有限枚举仅验证恒等式、符号、互素条件和截点实现，不构成渐近估计的证明。

---

## 十一、文献核验范围

直接打开并核读了以下主要来源的相关章节。

- [Huang–Li，原始归约](https://arxiv.org/pdf/2005.03811)
- [Moya，移动截断修补](https://zenodo.org/records/21939906)
- [He–Huang，GRH 下倒 \(L\) 函数估计](https://www.impan.pl/shop/en/publication/transaction/download/product/91740?download.pdf=#page=4)
- [Maynard II，良分解权及谱估计](https://arxiv.org/html/2006.07088v1)
- [Maynard III，均匀剩余类估计](https://arxiv.org/html/2006.08250v1)
- [Bettin–Chandee，三线性 Kloosterman 分数](https://arxiv.org/pdf/1502.00769)
- [Fouvry–Radziwiłł，色散与互反方法](https://arxiv.org/pdf/1812.00562)
- [Ernvall-Hytönen–Palojärvi，GRH 下算术级数素数估计](https://arxiv.org/pdf/2003.01925)

BFI 和 Deshouillers–Iwaniec 的早期原刊没有另行打开，相关具体条件按 Maynard 的转述核对。

没有把额外条件尚未验证的近期预印本作为证明输入。

已读用户追加授权的 `HL0_r1.md`、`HLF2_r1.md`。没有打开其链接的其他内部工作区文件。

---

## 十二、全部创建文件

全部位于：

`G:\Projects\Ai For Math - Claude\work\goldbach-pure\wsHLD`

| 文件 | 内容 | 大小 |
|---|---|---:|
| [route_D_proofs.md](./route_D_proofs.md) | 原始假设、平方模归约、大筛、色散展开、逆元互反、谱估计条件、例外集证明，式 (1)–(17) | 38,073 字节 |
| [route_D_typeII.md](./route_D_typeII.md) | **主要交付稿**。F2 核验、真正 Type II 分段、Maynard 参数、HL0 独立核算、端点扩展、高频断点，式 (18)–(37) | 52,557 字节 |
| [route_D_checks.py](./route_D_checks.py) | 可直接运行的恒等式、因子选择及 Fourier 反演核验脚本 | 11,832 字节 |

共创建 **3 个文件**。

---

## 最终判定

| 项目 | 状态 |
|---|---|
| Huang–Li 与 Moya 归约核验 | 已完成 |
| F2 短项核验 | 已完成 |
| 真正 Type II 部分越过 \(1/2\) | 已证子范围 |
| 包含 \(q=1\) 的部分 Type II | 已证附加条件版本 |
| 完整 Type II 低频 | 已证幂次节省 |
| 单端点候选充分性 | GRH 下独立推导成立 |
| 完整高频相关抵消 | **断点** |
| 充分大偶数逐点 Goldbach | **未证明** |

**路线 D 的最终断点是续稿式 (36)。** 它保留真实 Möbius 符号、任意逐模截点和全部剩余模数，明确要求高频 Möbius 系数与移动 Kloosterman 分数和之间取得任意对数幂的联合抵消。

目前已核验的色散法和谱估计尚未给出这一界。按任务书的终局计分规则，本轮不计作闭合。