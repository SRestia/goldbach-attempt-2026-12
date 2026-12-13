# Ji-Lab · Goldbach Pure 路线 F1 第二轮完整报告

## 一、结论

**未闭合。** 尚未证明 Huang–Li 所需的扭曲 Elliott–Halberstam 估计，也未证明二元哥德巴赫猜想。

本轮集中攻击了 \(h>N^{0.515}\) 和 \(q,d,\ell\asymp\sqrt N\) 的平衡块，取得了以下部分进展。

| 攻击对象 | 本轮推导达到的界 |
|---|---|
| 完整 \(\Lambda(n)\mu(N-n)\)，保留逐模移动截断 | 每个模数二进段 \(O_\epsilon(NL^{-1/2+\epsilon})\) |
| 真正平衡块 \(q,d,\ell\asymp\sqrt N,\ j=1\) | \(O_\epsilon(NL^{-1+\epsilon})\) |
| 任意 Type II 单块，且 \(j\ge N^{\delta'}\) | \(O_\epsilon(NL^{-3/2+\epsilon})\) |
| \(N^{0.515}<h\le N^r,\ r<377/704\)，固定 \(d,\ell\) 两个尺度，合并全部 \(j\) | \(O_\epsilon(NL^{-2+\epsilon})\) |
| 上述区间，\(k\) 含指定短素因子 | 任意次对数节省 |
| 真实 Type II，\(k\) 含指定正幂大小的素因子，满足下文参数条件 | 固定幂次节省 |
| 平衡块，模数权为乘性权并满足相应截点条件 | \(O_\epsilon(NL^{-3/2+\epsilon})\) |
| 直接哥德巴赫计数的偶数因子替换 | 误差 \(O_\epsilon(NL^{-1+\epsilon})\) |

这里 \(L=\log N\)。全部结论均以逐个充分大的偶数 \(N\) 为目标，仅允许 Dirichlet GRH，包括 ζ 的情形。

**核验状态说明。** 以下“已证”表示本轮已经写出证明推导。多项关键推导经过组内交叉复核，仍须 Ji-Lab 项目安排非作者核验。特别是有限矩的大位移转移、谱大筛及其放大论证，不应直接视为已经发表或通过项目正式核验的定理。

完整索引已保存为 `F1_round2.md`。

---

## 二、原始目标与归约核验

### 1. 【引用，已核对】原始假设

定义

\[
T_{q,a}(y)=
\sum_{\substack{n\le y\\n\equiv a\pmod q}}
\Lambda(n)\mu(N-n),
\qquad
T_q(y)=T_{q,N}(y),\qquad T(y)=T_1(y).
\]

[Huang–Li 原文 v2，第 4–5 页](https://arxiv.org/pdf/2005.03811#page=4) 的完整扭曲假设为，对每个 \(A>0\)，

\[
\sum_{q\le N^\sigma}
\max_{y<N}\max_{(a,q)=1}
\left|T_{q,a}(y)-\frac{T(y)}{\varphi(q)}\right|
\ll_{A,\sigma}NL^{-A}.
\]

原文说明推论实际只需要 \(a=N\) 的可逆剩余类。故本路研究的目标是

\[
\boxed{
D_N(N^\sigma)=
\sum_{\substack{q\le N^\sigma\\(q,N)=1}}
\max_{y<N}
\left|T_q(y)-\frac{T(y)}{\varphi(q)}\right|
\ll_A NL^{-A}
}
\]

其中某个固定 \(\sigma>1/2\)。

普通素数分布侧的上限为

\[
N^{1-\sigma}L^{12+\varepsilon}.
\]

在允许的 GRH 下，这一侧能够处理。

我认同 HL0 指出的原文第 (18) 式缺口。[Moya 修补稿](https://zenodo.org/records/21939906) 引理 4.1 和定义 5.1 保留严格移动截点 \(n<N-\alpha k\)。普通 EH 误差求和也必须保留模数与 \(N\) 互素的条件。

本轮处理绝对值范数时始终保留移动截断。

### 2. 【已证】平方模数迫使逐点反射抵消

取素数 \(p\nmid N\)。由于

\[
n\equiv N\pmod{p^2}
\quad\Longrightarrow\quad
\mu(N-n)=0,
\]

有 \(T_{p^2}(y)=0\)。

可以选择 \(p\ll L\)，因此

\[
\max_{y<N}|T(y)|\ll L^2D_N(N^\sigma).
\]

定义未中心化范数

\[
U_N(Q)=
\sum_{\substack{q\le Q\\(q,N)=1}}
\max_{y<N}|T_q(y)|.
\]

由 \(\sum_{q\le Q}1/\varphi(q)\ll L\) 得

\[
U_N(Q)\ll L^3D_N(Q),\qquad
D_N(Q)\ll LU_N(Q).
\]

所以在要求任意次对数节省时，两个目标等价。

证明见 `F1_proof.md` 第 1 节。

### 3. 【已证】另一条单端点充分归约

本路独立采用互补因子切分，将移动截点留在普通素数分布的一侧，得到

\[
\boxed{
G(N)=\mathfrak S(N)N+
\sum_{\substack{q\le N^\sigma\\(q,N)=1}}
\mu(q)\log q\,T_q(N-1)
+O_\epsilon(N^{1-\kappa+\epsilon})
}
\]

其中

\[
G(N)=\sum_{n+m=N}\Lambda(n)\Lambda(m),
\]

\[
\kappa=\frac12\min(\sigma-1/2,1-\sigma),
\]

\[
\mathfrak S(N)=
2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
\prod_{\substack{p\mid N\\p>2}}\frac{p-1}{p-2}.
\]

因此

\[
\sum_{\substack{2\le q\le N^\sigma\\(q,N)=1}}
\log q\,|T_q(N-1)|=o(N)
\]

是一个充分条件。

这与 HL0 第十节的方向一致。本路给出了自己的推导，见 `F1_proof.md` 式 (8)。它仍待项目非作者核验，也没有给出有效的 \(N_0\)。

第一轮还得到更短的光滑带符号充分条件，以及允许 \(O_\epsilon(X^{\max(\sigma,1/2)+\epsilon})\) 个例外整数的平均结果，分别见同稿式 (16)、(18)。例外集尚未消除。

---

## 三、Vaughan 分解后的准确断点

### 4. 【已证】前三项

对于

\[
F(n)=\sum_{\substack{d\mid n\\d\le R}}b_d,
\qquad |b_d|\le N^{o(1)},
\]

本路得到

\[
\sum_{\substack{q\le H\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{n\le y\\q\mid N-n}}
\mu(N-n)F(n)
\right|
\ll N^{1/2+o(1)}(R+\sqrt H).
\tag{T1}
\]

证明利用 GRH 下的单特征 Möbius 和、乘法大筛及半整数端点 Perron 分离，见 `F1_TypeII.md`。

我认同 HLF2 第一轮关于 Type I 的判断。

取 \(U=V=N^{1/5}\)，使用

\[
\Lambda=
\Lambda_{\le V}
+\mu_{\le U}*\log
-\mu_{\le U}*\Lambda_{\le V}*1
+\mu_{>U}*\Lambda_{>V}*1.
\]

前三项对任意固定 \(\sigma<1\) 均有幂省。

### 5. 【已证】确定真实 Type II 对象

以下统一使用

\[
n=d\ell j,\qquad N-n=qk,\qquad h=d\ell.
\]

困难部分为

\[
\mathcal V(\mathcal C)=
\sum_{\substack{q\sim Q\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{d\ell j+qk=N\\
d\ell j\le y\\
d>U,\ \ell>V\\
\mathcal C}}
\mu(d)\Lambda(\ell)\mu(qk)
\right|.
\]

\(\mathcal C\) 表示相应的固定区间或因子限制。

根据委托人通报，HLD 已通过非作者核验的部分为

\[
N^{0.456}\le q\le N^{0.51},
\qquad h\le N^{0.515}.
\]

本轮没有重复攻这一已覆盖区域。我没有打开 HLD 的报告文件，该核验状态依据用户提供的信息。

---

## 四、核心进展一：平衡块的有限矩估计

### 6. 【已证，重点待核】足够多素因子标记时任意对数节省

选参数

\[
0<\kappa_0<\theta<1/2,\qquad
2\theta+3\kappa_0<1,
\]

以及固定 \(c\ge2\)。令

\[
w_1=L^{\kappa_0},\qquad
w_{i+1}=8cw_i,
\]

定义素数带

\[
\mathcal P_i=
\{p:e^{w_i}<p\le e^{cw_i},\ p\nmid N\},
\qquad cw_i\le L^\theta.
\]

令 \(W(x)\) 为含有 \(x\) 的素因子的带数。

这些带的素数倒数质量指数为

\[
\gamma=(\theta-\kappa_0)
\frac{\log c}{\log(8c)},
\]

可以任意接近 \(1/2\)。

本轮得到以下两个命题。

**命题 A。** 对任意 \(A>0\)，存在充分大的固定整数 \(K=K(A)\)，使

\[
\boxed{
\sum_{\substack{q\le N\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{d\ell j+qk=N\\d\ell j\le y\\
d,\ell>N^\delta\\ W(k)\ge K}}
\mu(d)\Lambda(\ell)\mu(qk)
\right|
\ll_A NL^{-A}.
}
\]

允许额外限制 \(d,\ell,j,d\ell\) 的区间，包括 \(j=1\)。

**命题 D。** 当

\[
N^\delta\le q\le N^{1-\delta},
\qquad d,\ell\ge N^\delta
\]

时，上述标记条件可进一步扩大到

\[
\boxed{\max\{W(k),W(d),W(j)\}\ge K.}
\]

仍保留任意逐模相位与独立截点。

#### 证明的关键步骤

1. 从 \(K\) 个占据的素数带各抽一个素数，将其乘积记为 \(a\)。
2. 把模数相位、剩余因子与选取重数合并，形成 \(m\ell+ah'=N\) 的双线性和。
3. Cauchy 后出现精确相关方程

   \[
   bm\ell-ars=N(b-a).
   \]

4. 比较核保留 \(N\mid bm\ell-ars\) 的限制。用 GRH 与乘法特征高矩处理比较部分。
5. 对余差建立有限矩估计，将格点放进指数为 \(N\) 的子格，保留行列式除以 \(N\) 后的整数结构。
6. 通过根剩余类的均匀计数、完整 Kloosterman 和及张量矩转移完成标记部分。
7. 再处理交换两侧时出现的公共因子、合数端点与小模条件。

详细证明分别在：

- `F1_moments.md`，命题 A、式 (6)、(10)、(12)、(15)。
- `F1_mirror.md`，命题 C、D，式 (M1)–(M3)。

方法受到 [Scott Hughes 预印本](https://arxiv.org/pdf/2612.15815) 第 4–8 节启发。其固定移位结果不能直接代入这里的 \(N\)。本轮另行推导了大位移转移部分，没有把该预印本作为已发表定理输入。

**关键限制。** 当前选用的矩参数为

\[
J_0\asymp L^{\kappa_0},\qquad
R_0\asymp L^{\theta+2\kappa_0}.
\]

路径及根剩余类的总复杂度需要

\[
R_0(J_0+1)L^\theta=o(L).
\]

这产生 \(2\theta+3\kappa_0<1\) 的约束。当前证明不能将标记带直接扩到 \(\exp(L^{0.95})\)。

### 7. 【已证】完整 \(\Lambda\) 的逐点、单尺度估计

将命题 A 与 Vaughan 前三项合并。短除数项带禁用素数条件时使用精确恒等式

\[
\mu(k)1_{(k,\Pi)=1}
=
\sum_{\substack{a\mid k\\p\mid a\Rightarrow p\mid\Pi}}
\mu(k/a).
\]

利用 Rankin 截断处理较大的光滑因子，得到

\[
\boxed{
\sum_{\substack{q\le N^\sigma\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{n\le y\\q\mid N-n\\
W((N-n)/q)\ge K}}
\Lambda(n)\mu(N-n)
\right|
\ll_A NL^{-A}.
}
\tag{R2}
\]

对其余 \(k\)，利用真实 \(\Lambda\) 的素数幂支撑、CRT 和 Bonferroni 上界筛，逐个 \(q\) 得

\[
\sum_{\substack{1\le k<N/q\\W(k)<K}}
\Lambda(N-qk)
\ll_{\epsilon,\sigma,K}
\frac Nq L^{-1/2+\epsilon}.
\tag{R4}
\]

因此，对每个固定 \(0<\sigma<1\)，

\[
\boxed{
\sum_{\substack{q\sim Q,\ q\le N^\sigma\\(q,N)=1}}
\max_{y<N}|T_q(y)|
\ll_{\sigma,\epsilon}NL^{-1/2+\epsilon}.
}
\tag{R1}
\]

特别地，取 \(Q=1\) 给出

\[
\max_{y<N}
\left|\sum_{n\le y}\Lambda(n)\mu(N-n)\right|
\ll_\epsilon NL^{-1/2+\epsilon}.
\]

中心化版本和不加额外区间的完整 Vaughan 余项也满足相同的单尺度界。

证明见 `F1_frontier.md`。

---

## 五、核心进展二：真正平方根平衡块

### 8. 【已证】所有 Type II 单块的正尾上界

对于

\[
d\sim D,\quad \ell\sim T,\quad j\sim J,
\qquad d,\ell\ge N^\delta,
\]

本轮得到

\[
\boxed{\mathcal V(D,T,J)\ll_\epsilon NL^{-1+\epsilon}.}
\tag{X1}
\]

如果另有 \(J\ge N^{\delta'}\)，则

\[
\boxed{\mathcal V(D,T,J)\ll_\epsilon NL^{-3/2+\epsilon}.}
\tag{X2}
\]

两条均允许原始的逐模绝对值和独立移动截断。

第一条直接覆盖

\[
\boxed{D,T,Q\asymp\sqrt N,\qquad j=1.}
\]

第二条已经足以在单块上额外支付 \(\log q\)。

证明使用命题 D 去掉标记部分。在剩余部分同时筛 \(d,k,j\) 的禁用素因子，以及 \(\ell\) 的小素因子。

对 \(D,T\le N^{0.37}\) 的情形，逐个模数套用 Weil 界会损失余量。本轮保留了模数平均，使用 CRT 恒等式

\[
S(Xm\bar v,n;H)
=
\frac{S(Xm,nv;Hv)}{c_v(Xm)}
\]

将依赖模数的逆元移到完整 Kloosterman 和中。

其中 \(v\) 平方自由，\((v,H)=1\)，Ramanujan 和 \(c_v(Xm)\ne0\)。

固定层谱大筛处理双非零频，得到总误差

\[
O(N^{0.981375+o(1)}).
\]

详见 `F1_boxes.md` 第 2–4 节及 `F1_spectral.md`。

### 9. 【已证】稀疏模数集合和逐模正计数

本轮另行核对了 [Heath-Brown，1986，The divisor function \(d_3(n)\) in arithmetic progressions](https://matwbn.icm.edu.pl/ksiazki/aa/aa47/aa4713.pdf)，使用其引理 5–8 及第 7 节的矩形估计。

这一方法将单块结果扩展到

\[
N^\xi\le Q\le N^{11/21-\xi}.
\]

令 \(\mathcal Q\subset[Q,2Q)\)，并定义

\[
\rho(\mathcal Q)=\sum_{q\in\mathcal Q}\frac1q.
\]

则

\[
\boxed{
\mathcal V(\mathcal Q)
\ll_A NL^{-A}
+N\rho(\mathcal Q)L^{-1+\epsilon}.
}
\tag{Y1}
\]

若 \(J\ge N^{\delta'}\)，第二项再省 \(L^{1/2}\)。

对于

\[
Q\le N^{21/41-\xi},
\]

未标记的正尾可逐个 \(q\) 证明。原始 \(q\le N^{0.51}\) 区间落在该范围内。

因此，平方根平衡块上，对任意固定 \(\nu>0\)，只取

\[
|\mathcal Q|\le QL^{-\nu}
\]

个模数，就能得到

\[
\sum_{q\in\mathcal Q}
\log q\max_{y<N}|S_q(y)|=o(N).
\]

允许在看到和的大小以后再选择该模数集合。

证明见 `F1_sieve.md`。

### 10. 【已证】将平衡块进一步压缩到典型素因子分布

这是恢复进程后继续得到的结果。

令

\[
\nu_x(t)=
\#\{p\mid x:p\le\exp(L^t)\},
\qquad 0\le t\le1.
\]

任取固定 \(0<\tau<0.1\)。在真正平衡块上，可以删去下述条件之外的部分，全部删减误差满足

\[
\boxed{
O_\tau\!\left(NL^{-1-\tau^2/3000}\right).
}
\tag{U1}
\]

留下的条件为：

- \(W(d),W(k)<K_0\)。
- \(\ell\) 为素数，且 \(\ell\nmid N\)。
- 对所有 \(0\le t\le1\)，同时满足

\[
\left|\nu_d(t)-(t-\tfrac12)_+\log L\right|
\le\tau\log L,
\]

\[
\left|\nu_k(t)-(t-\tfrac12)_+\log L\right|
\le\tau\log L,
\]

\[
\left|\nu_q(t)-t\log L\right|
\le\tau\log L.
\]

证明在未标记的正筛模型中加入指数权和截断二项式矩，以控制不同素因子数的上下偏离。两个端部通过高阶素因子计数和固定次约数矩吸收。

特别地，真正还可能妨碍加权单块 \(o(N)\) 的部分可以限制到

\[
\omega(d),\omega(k)
=
\left(\frac12+O(\tau)\right)\log\log N,
\]

\[
\omega(q)=(1+O(\tau))\log\log N.
\]

这些是组合删减后的剩余条件。不能直接把最初的和限制成素数、半素数等特殊支撑，再声称命题 A 或 D 自动适用。

另外，任取固定 \(\nu>0\)，移动截点可以用 \(O(L^\nu)\) 个公共网格点逼近，付出

\[
O_\epsilon(NL^{-1-\nu+\epsilon})
\]

的误差。证明利用逐模矩形计数，在长 \(O(N/L^\nu)\) 的区间内控制未标记正尾。

详见 `F1_bulk.md` 式 (U1)、(U3)。

---

## 六、核心进展三：超过 \(h=N^{0.515}\) 的部分

### 11. 【已证，谱论部分待外核】短素因子色散

考虑

\[
F(n)=\sum_{\substack{h\mid n\\h\le N^r}}a_h,
\qquad |a_h|\le L^C.
\]

设 \(J_*(k)\) 表示 \(k\) 有素因子位于

\[
[\exp(L^\eta),\exp(L^{1-\eta})],
\qquad 0<\eta<1/2.
\]

本轮得到

\[
\boxed{
\sum_{\substack{q\sim Q\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{n\le y\\q\mid N-n}}
\mu(N-n)J_*((N-n)/q)F(n)
\right|
\ll_A NL^{-A}
}
\]

其中 \(r\) 可取任意固定

\[
\boxed{r<\frac{377}{704}=0.53551136\ldots}
\]

原始 \(q\) 区间全部包含在内。

证明的进展分为以下几级。

| 手段 | \(h\) 的上限指数 | 文件 |
|---|---:|---|
| Bettin–Chandee 三线性估计与大位移 CRT | \(0.51510\) | `F1_BC.md` |
| 重证的初等放大三线性估计 | \(14/27\approx0.518519\) | `F1_trilinear.md` |
| Kuznetsov 与谱大筛放大 | \(9/17\approx0.529412\) | `F1_trispectral.md` |
| 公因子及重复放大素数的进一步计数 | \(192/359\approx0.534819\) | `F1_trispectral.md` 第 8 节 |
| 随短边和频率调整放大长度 | \(377/704\approx0.535511\) | `F1_adaptive.md` |

这里的最后四个临界指数均需固定正余量。

使用了 [Bettin–Chandee Theorem 1](https://arxiv.org/pdf/1502.00769#page=2)。另核对了 [Fouvry–Radziwiłł Corollary 1.1](https://arxiv.org/pdf/1811.08672#page=3) 的位移限制，未将其直接用于本题的大位移 \(N\)。

放大方法另参考 [Pascadi 预印本](https://arxiv.org/pdf/2611.34917)，本组重证实际使用的估计。

### 12. 【已证】实际 Type II 的正幂素因子标记

针对真实系数

\[
a_h=\sum_{d\ell=h}\mu(d)\Lambda(\ell)
\]

及相应区间限制，可以进一步将标记素因子上限提高到 \(N^{p_0}\)。

设

\[
N^{0.515}<d\ell\le N^{r_0},
\]

\[
0<a<p_0\le0.04,
\qquad
704r_0+839p_0<377.
\]

若

\[
\exists p\mid k,\qquad N^a\le p\le N^{p_0},
\]

则本轮推导得到

\[
\boxed{\mathcal V\ll N^{1-c}}
\]

其中 \(c>0\) 固定。

把标记下限改为 \(\exp(L^{0.1})\)，可得任意次对数节省。

例如，保守地使用系数 \(839\) 时，可以取：

| \(r_0\) | \(p_0\) | 可处理的 \(k\) 素因子例子 |
|---:|---:|---|
| 0.520 | 0.010 | \([N^{.005},N^{.010}]\) |
| 0.530 | 0.004 | \([N^{.002},N^{.004}]\) |
| 0.535 | 0.0004 | \([N^{.0002},N^{.0004}]\) |

关键改进是把中心项转到 \(d\) 的 Möbius 系数上处理。去掉高次素数幂与 \(\ell\mid N\) 的例外后，写

\[
g=(d,N),\qquad d=gD,\qquad r=D\ell.
\]

真实 Möbius 权保证 \((D,N)=1\)。所需中心项归结为

\[
\sum_{\substack{D\in I\\(D,Nqbw)=1}}
\frac{\mu(D)}{\varphi(D\ell)}.
\]

用 GRH 及 \(D/\varphi(D)\) 的约数展开获得幂省，并另行处理 \(\ell\mid D\) 的修正。

这避免了将原先只适用于次幂因子的 Rankin 估计错误地延伸到正幂范围。

`F1_level.md` 第 4 节还有进一步的候选加强

\[
704r_0+743p_0<377.
\]

该加强已通过本组另一次交叉检查，但建议优先核验谱层变换中公因子消去的细节。主结论采用前面的 \(839\) 范围。

### 13. 【已证】合并未标记尾，得到更强的完整两因子块界

对

\[
N^{0.515}<d\ell\le N^r,\qquad
r<377/704,
\]

固定 \(d\sim D,\ell\sim T\)，合并所有 \(j\)，有

\[
\boxed{\mathcal V(D,T)\ll_\epsilon NL^{-2+\epsilon}.}
\tag{X11}
\]

证明步骤为：

1. 用短素因子色散去掉 \(J_*(k)=1\)。
2. 对 \(J_*(k)=0\) 的权使用交换两侧的有限矩引理。
3. 再去掉 \(W(d)\ge K\) 或 \(W(j)\ge K\)。
4. 对剩余部分同时筛 \(d,j,k,\ell\)。

相应的对数节省分别来自 \(k\) 的接近一次对数、\(d,j\) 的各接近半次对数，以及素数筛与 \(\Lambda(\ell)\) 权之间的抵消。

只固定 \(D,T,h\) 三个尺度中的一个时，仍有

\[
\mathcal V\ll_\epsilon NL^{-1+\epsilon}.
\]

若再指定任意模数集合 \(\mathcal Q\)，则

\[
\mathcal V(\mathcal Q)
\ll_A NL^{-A}
+N\rho(\mathcal Q)L^{-2+\epsilon}.
\tag{Y2}
\]

详见 `F1_boxes.md` 第 5 节及 `F1_sieve.md`。

### 14. 【已证】不要求 \(k\) 有标记的分离权区域

令

\[
F(n)=\sum_{ur\mid n}a_u b_r,
\]

其中两列系数可分离，支撑于 \(u\le U_*,r\le R_*\)。

若

\[
N^{0.4}\le Q\le N^{0.6},
\]

\[
U_*\le N^{-s}\min(Q,N/Q),
\qquad
U_*R_*^4\le N^{57/64-s},
\]

\(0<s\le0.01\) 固定，则得到

\[
\boxed{\mathcal T_Q(F)\ll_s N^{1-s/200}.}
\tag{S2}
\]

这里不需要 \(k\) 含有标记，保留任意逐模绝对值与移动截断。

对原 Vaughan 参数 \(d,\ell>N^{1/5}\)，直接推得以下真实 Type II 子段已有幂省：

\[
N^{.456}\le Q\le N^{.510},
\]

\[
N^{.515}<d\ell\le N^{.535},
\]

并满足下列两个条件之一：

- \(d\) 有素因子位于 \([N^{.080},N^{.1085}]\)。
- \(P^+(d)\le N^{.0285}\)。

再利用同一估计重选 Vaughan 参数，可将新余项起点提升到下表范围。

| \(Q\) 指数 | \(U_*\) 指数 | \(R_*\) 指数 | 新余项的 \(h\) 下限指数 |
|---|---:|---:|---:|
| \([.456,.510]\) | .455 | .1085 | .5635 |
| \([.490,.510]\) | .489 | .100 | .589 |

当 \(Q\) 的指数趋近 \(1/2\) 时，该参数方案的上确界为 \(153/256\)。

必须区别重选分解参数与原始余项逐块估计。上述重选没有证明原 Vaughan 余项中所有 \(h\le N^{.589}\) 的子块。

证明见 `F1_spectral.md`。

---

## 七、改变模数权后，平衡块能达到什么程度

### 15. 【已证】带符号平衡块

利用恒等式

\[
\mu(q)\mu(qk)
=\mu(k)\mu^2(q)1_{(q,k)=1},
\]

可以将带符号端点改为对 \(k\) 保留绝对值、对 \(q\) 保留自由区间的形式。

设

\[
d,k\in
[\sqrt N\exp(-CL^w),\sqrt N\exp(CL^w)].
\]

允许固定 \(j=1\)，也允许合并 \(\ell j\) 并保留真实 \(\Lambda(\ell)\) 权。

在 `F1_signed.md` 式 (Z3) 的条件下，得到

\[
\mathcal B(1)\ll_\epsilon NL^{-5/2+3w+\epsilon},
\]

\[
\mathcal B(\log q)\ll_\epsilon NL^{-3/2+3w+\epsilon},
\]

\[
\mathcal B(\log(q/\sqrt N))
\ll_\epsilon NL^{-5/2+4w+\epsilon}.
\]

因此：

- 带 \(\log q\) 的整个窗口在 \(w<1/2\) 时为 \(o(N)\)。
- 使用中心化对数后可取 \(w<5/8\)。

该结果允许每个 \(k\) 独立选取 \(q\) 区间。它没有保留原问题任意逐 \(q\) 对偶符号。

### 16. 【已证】结构化模数权

进一步考虑

\[
C_{a,(v,k)}
=\lambda(av)1_{av\in\mathcal J}
1_{k\ge(N-y_{av})/(av)}.
\]

如果在抽取标记积 \(a\) 后，该矩阵有

\[
\gamma_2(C)\ll L^B
\]

的延拓，其中 \(B\) 固定，则可以将其分解成受控的有界行列权乘积。

乘性 \(\lambda\) 与公共截点满足这一条件。部分单调移动截点也满足。

结合模数自身的标记抽取和稀疏模数估计，得到：

| 对象 | 带结构模数权的界 |
|---|---|
| 任意单块 | \(NL^{-3/2+\epsilon}\) |
| \(J\ge N^{\delta'}\) 的单块 | \(NL^{-2+\epsilon}\) |
| \(N^{.515}<h\le N^r,\ r<377/704\)，固定 \(D,T\)，合并所有 \(j\) | \(NL^{-5/2+\epsilon}\) |

最后一行可以同时支付 \(\log q\) 与所有允许的模数二进段求和，仍需固定 \(D,T\)。

证明见 `F1_signed_k.md` 附录 A 和 `F1_bulk.md` 式 (U4)。

### 17. 【已证】两条自由变量的更宽幂省区

对于 `F1_signed_k.md` 式 (K13) 的组合，要求 \(j,q\) 为相应的自由变量，令

\[
M=d\ell\text{ 的尺度},\qquad K=k\text{ 的尺度},
\]

\[
x=\max(\log_N M,\log_N K),\qquad
y=\min(\log_N M,\log_N K).
\]

当 \(D\ge N^\xi\)，且

\[
\boxed{448x+256y<377}
\]

有固定余量时，可得到固定幂省。

其推论包括：

- 两尺度相同时，上确界为 \(377/704\)。
- 较短列不超过 \(\sqrt N\) 时，较长列上确界为 \(249/448\approx0.555804\)。

证明见 `F1_long.md` 式 (L10)–(L12)。

当用于长 \(\ell\) 的 Vaughan 部分时，必须先使用

\[
\sum_{\substack{\ell\mid s\\\ell>V}}\Lambda(\ell)
=
\log s-\sum_{\substack{\ell\mid s\\\ell\le V}}\Lambda(\ell).
\]

这一步依赖自由 \(j\) 和完整长约数和。不能从这里单独提取 \(j=1,\ell\asymp\sqrt N\) 再保留同样的幂省。

---

## 八、另一条直接计数路线：偶数因子投影

### 18. 【已证】精确奇偶恒等式

定义

\[
P(n)=\mu^2(n)\Lambda(n),
\]

\[
A(n)=\mu^2(n)
\sum_{d\mid n}\mu(d)
\left(\log\frac{\sqrt n}{d}\right)_+,
\]

\[
E(n)=\frac12\mu^2(n)
\sum_{d\mid n}\mu(d)
\left|\log\frac d{\sqrt n}\right|.
\]

则有精确恒等式

\[
\boxed{A=P/2+E,\qquad -\mu A=P/2-E.}
\]

\(E\) 只支撑在平方自由且有正偶数个素因子的合数上。

实际取值包括

\[
E(p_1p_2)=\log\min(p_1,p_2).
\]

若 \(n\) 有四个不同素因子，对数依次为 \(a\le b\le c\le d\)，则

\[
E(n)=-\min(2a,(a+b+c-d)_+).
\]

因此这一权有正值也有负值。

证明见 `F1_even.md`。

### 19. 【已证】保留原范数的替换误差

令

\[
\widetilde E(n)=1_{(n,N)=1}E(n).
\]

对于 `F1_spectral.md` 定义的逐模最大截断范数，本轮得到

\[
\boxed{
\mathcal T_Q(\Lambda+2\widetilde E)
\ll_{\sigma,\epsilon}NL^{-2+\epsilon}
}
\]

对所有 \(1\le Q\le N^\sigma,\ \sigma<1\) 成立。

若

\[
Q=\sqrt N\exp(O(L^w)),
\]

则进一步得到

\[
\boxed{
\mathcal T_Q(\Lambda+2\widetilde E)
\ll NL^{-5/2+w+\epsilon}.
}
\]

在 \(w<3/4\) 时，整个窗口内乘 \(\log q\) 并求和仍为 \(o(N)\)。

这些结论估计的是将 \(\Lambda\) 换成 \(-2\widetilde E\) 的误差。换入的 \(\widetilde E\) 自身仍需估计。

对于 \(\mu(q)\) 符号，当

\[
q\ge N^\alpha,\qquad
\alpha>199/448\approx0.444196,
\]

并保留共同截点或相应的行列低总变差权时，上述替换误差还有固定幂省。这覆盖用户指定的 \(q\in[N^{.456},N^{.51}]\)。

见 `F1_transfer.md` 式 (A6a)、`F1_long.md` 式 (L13)。

### 20. 【已证】直接哥德巴赫相关式

利用 \(\mu(q)\) 的特殊符号、\(q\le k\) 的附加截点及交叉项的精确抵消，得到

\[
\boxed{
G(N)=
4\sum_{\substack{n+m=N\\(n,N)=1}}
E(n)E(m)
+O_\epsilon(NL^{-1+\epsilon}).
}
\tag{A11}
\]

这给出另一个足够的最终目标。若能证明某个固定 \(\delta>0\) 下

\[
\sum_{\substack{n+m=N\\(n,N)=1}}
E(n)E(m)
\gg \frac{N}{L^{1-\delta}},
\]

则就足以推出充分大偶数的哥德巴赫结论。

### 21. 【断点】偶数因子相关的正下界

目前没有证明上述正下界。

半素数贡献为正，四素数贡献可以为负，更高偶数个素因子的交叉项也需要控制。已取得的替换精度没有决定其净符号。

---

## 九、第一个断点的精确陈述与定量差距

### A. 原始扭曲 EH 路线

在当前证明链中，命题 A 和完整 \(\Lambda\) 合并后，首个仍缺的估计为：

存在固定 \(1/2<\sigma<1\)，对每个固定 \(A>0\)，为该精度选取的固定 \(K=K(A)\)，有

\[
\boxed{
\sum_{\substack{q\le N^\sigma\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{n\le y\\q\mid N-n\\
W((N-n)/q)<K}}
\Lambda(n)\mu(N-n)
\right|
\ll_A NL^{-A}.
}
\tag{R5}
\]

当前达到的精度为：

| 范围 | 当前界 | 所需界 |
|---|---|---|
| 单个 \(Q\) 段，完整 \(\Lambda\) | \(NL^{-1/2+\epsilon}\) | 任意次对数节省 |
| 所有 \(q\le N^\sigma\) 直接相加 | \(NL^{1/2+\epsilon}\) | \(NL^{-A}\) |
| 真平衡固定单块 | \(NL^{-1+\epsilon}\) | 加权单块至少 \(o(N/L)\) |
| 长 \(j\) 单块 | \(NL^{-3/2+\epsilon}\) | 已能支付单块的 \(\log q\) |
| \(h<N^{377/704-\xi}\) 的指定两因子块 | \(NL^{-2+\epsilon}\) | 已能支付单块的 \(\log q\) |

原始目标还要求同时控制所有模数尺度和全部相关因子范围，单块结果不能无损累加。

### B. 真正平衡块的剩余高频相关

取 \(D,T,Q\asymp\sqrt N,\ j=1\)，令 \(\mathcal C_\tau\) 为第 10 步的典型素因子分布条件。

现在仍缺

\[
\boxed{
\sum_{\substack{q\sim Q\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{
d\sim D,\ \ell\sim T\\
d\ell+qk=N,\ d\ell\le y\\
\mathcal C_\tau}}
\mu(d)\Lambda(\ell)\mu(qk)
\right|
=o(N/L).
}
\]

即使只追求较小的加权单端点目标，也还没有达到这一精度。

本轮证明已将偏离典型素因子分布的部分压到 \(NL^{-1-c_\tau}\)，但在典型集合上尚未取得额外符号抵消。

现有剩余部分具有三个同时出现的困难：

1. \(d,k\) 都缺少有限矩方法所需的足够多小素因子标记。
2. \(\ell\) 为真实大素数，\(j=1\)，不能调用需要自由余因子的估计。
3. 逐模绝对值产生的对偶相位可能具有很高的矩阵复杂度，不能直接使用结构化模数权的估计。

这就是本轮最终留下的平衡块断点。

---

## 十、与已知奇偶障碍的关系

本轮推导有明确使用以下真实算术性质的步骤：

- \(\Lambda\) 的素数幂支撑，用于 (R4)、(X6)、(Y1) 中的正筛。
- 未加权的 \(\sum_{\ell\mid n}\Lambda(\ell)=\log n\)，用于两条自由变量的合并。
- 未加权 CRT 解的个数和局部密度，用于 (B7)、(B12)、(Y7)。
- Möbius 的素数取值、平方自由支撑及 Euler 因子，用于标记分解和中心项。
- 实际整数格点及其行列式结构，用于大位移有限矩转移。

这些步骤具有超出抽象单边整除统计的信息。

但在最后的未标记典型集合上，现有正筛依旧没有得到

\[
\mu(d)\mu(k)
\]

的联合奇偶抵消。故本路尚未突破最终的奇偶障碍。

---

## 十一、文献核验与计算检查

### 实际查阅的主要文献

| 来源 | 用途 |
|---|---|
| [Huang–Li，arXiv:2005.03811](https://arxiv.org/pdf/2005.03811) | 原始假设、推论及模数范围 |
| [Moya，Zenodo 21939906](https://zenodo.org/records/21939906) | 移动截点修补 |
| [He Huang，Acta Arithmetica 2016](https://www.impan.pl/shop/en/publication/transaction/download/product/91740) | 第一轮解析估计核对 |
| [Maynard III](https://arxiv.org/pdf/2006.08250) | 命题 5.3、引理 10.4 |
| [Bettin–Chandee](https://arxiv.org/pdf/1502.00769) | Theorem 1 三线性估计 |
| [Fouvry–Radziwiłł](https://arxiv.org/pdf/1811.08672) | Corollary 1.1 的位移条件 |
| [Heath-Brown，1986](https://matwbn.icm.edu.pl/ksiazki/aa/aa4713.pdf) | 三重约数矩形计数，引理 5–8 |
| [Hughes 预印本](https://arxiv.org/pdf/2612.15815) | 有限矩和素数带方法 |
| [Pascadi 预印本](https://arxiv.org/pdf/2611.34917) | 三线性放大方法 |

组内谱论推导另实际查阅了：

- [Pascadi，Forum of Mathematics, Pi](https://doi.org/10.1017/fmp.2026.10025)，Kuznetsov、变换核与谱大筛。
- [Smooth numbers in arithmetic progressions to large moduli](https://doi.org/10.1112/S0010437X2500747X)，引理 3.8。
- [Assing–Blomer–Li 作者稿](https://arxiv.org/pdf/2005.13915)，旧形式及谱归一化。
- [Young 作者稿](https://arxiv.org/pdf/1710.03624)，Eisenstein 系列的选基。
- [Brumley–Thorner–Zaman 出版社全文](https://ems.press/content/serial-article-files/32671#page=38)，有限处参数界。

**未直接查阅** Kim–Sarnak、Deligne、Kuznetsov、Deshouillers–Iwaniec 的全部原始证明及 Iwaniec–Kowalski 原书。部分论文核对的是作者稿，未另核付费期刊全文。Hughes 和 Pascadi 的相关预印本仅作为思路来源。

### 已运行的检查

使用指定的 `D:/anaconda/python.exe -I -B`，无外部数据依赖。

| 检查内容 | 结果 |
|---|---:|
| 第一轮有限约数恒等式 | 74,680 项通过 |
| Vaughan 恒等式 | 1,600 项通过 |
| 互补约数恒等式 | 4,373 项通过 |
| 第一轮精确相位 | 15,162 项通过 |
| (B7) 局部中心项 | 4,478 项通过 |
| (B8) 大位移 CRT 相位 | 24,174 项通过 |
| 其中交叉整除情形 | 9,186 项通过 |
| 标记卷积恒等式 | 12,800 项通过 |
| 标记选择重数 | 2,931 项通过 |
| 偶数因子投影 | 1,300 个整数、649 个偶数通过 |
| 格根剩余类 | 482,330 项通过 |
| 其中共享素因子情形 | 199,704 项通过 |
| 局部筛概率 | 1,202 项通过 |

浮点恒等式最大绝对误差为 \(4.55\times10^{-13}\)。

这些测试只验证有限代数关系与实现，不能证明渐近抵消或有效起点。

---

## 十二、全部创建文件

所有文件均在用户授权的目录内：

`G:\Projects\Ai For Math - Claude\work\goldbach-pure\wsHLF1\`

共 **25 个文件**，包括第一轮保留文件、第二轮证明稿、检查脚本和下载的 Moya 原文。

| 序号 | 文件 | 内容 |
|---:|---|---|
| 1 | `F1_round2.md` | 本轮交付索引与结论 |
| 2 | `F1_proof.md` | 原假设、互补端点归约、平均结果 |
| 3 | `F1_TypeII.md` | Type I 核验、Vaughan 分解与余项 |
| 4 | `F1_dispersion.md` | 第一轮色散与相位推导 |
| 5 | `F1_composites.md` | 合数和奇偶相关归约 |
| 6 | `F1_moments.md` | 大位移有限矩证明，命题 A、B |
| 7 | `F1_mirror.md` | 交换两侧、合数端点，命题 C、D |
| 8 | `F1_frontier.md` | 完整 \(\Lambda\) 估计与 (R5) 断点 |
| 9 | `F1_boxes.md` | 所有 Type II 单块及 (X11) |
| 10 | `F1_sieve.md` | 三重矩形引理、逐模正尾及稀疏模数 |
| 11 | `F1_bulk.md` | 典型素因子分布、移动截点网格、结构权 |
| 12 | `F1_BC.md` | 大位移短素因子色散 |
| 13 | `F1_spectral.md` | 固定层谱大筛与分离权幂省 |
| 14 | `F1_trilinear.md` | 初等放大与 \(14/27\) 范围 |
| 15 | `F1_trispectral.md` | 谱放大、平方满分组、非对称估计 |
| 16 | `F1_adaptive.md` | 自适应放大及 \(377/704\) 范围 |
| 17 | `F1_long.md` | 长边放大、低变差矩阵权 |
| 18 | `F1_level.md` | 正幂素因子标记、真实中心项与谱层改进 |
| 19 | `F1_signed.md` | 带符号平衡块估计 |
| 20 | `F1_signed_k.md` | \(k\) 侧绝对值、两自由变量、矩阵权 |
| 21 | `F1_even.md` | 精确偶数因子投影 |
| 22 | `F1_transfer.md` | 替换误差及哥德巴赫相关式 (A11) |
| 23 | `F1_check.py` | 第一轮有限恒等式检查 |
| 24 | `F1_round2_check.py` | 第二轮 CRT、格根、筛密度检查 |
| 25 | `Moving_Cut_Correction_Huang_Li_2026.pdf` | 已下载并阅读的 Moya 修补稿 |

---

## 十三、建议优先非作者核验的部分

按对最终证明链的影响排序：

1. **`F1_moments.md` 式 (6)、(10)、(12)、(15)**  
   整条有限矩方法的大位移转移，尤其指数 \(N\) 子格与普通原始点之间的转换。

2. **`F1_mirror.md` 式 (M1)–(M3)**  
   交换两侧、合数端点和公共因子处理。这直接决定平方根平衡块的两重标记节省是否成立。

3. **`F1_trispectral.md` 式 (J2)、(J18)，`F1_adaptive.md` 式 (AD8)**  
   这些决定超过 \(0.515\) 的标记色散范围能否达到 \(377/704\)。

4. **`F1_level.md` 式 (LV3)、(LV5)**  
   正幂标记的实际 Möbius 中心项及谱层整除消去。

5. **`F1_transfer.md` 式 (A11)**  
   该式提供了直接的偶数因子相关归约，可独立于完整扭曲 EH 目标继续研究。

**本轮最终判断：F1 未达到终局计分条件。** 真正平方根平衡单块已经在本稿推导中压至 \(NL^{-1+\epsilon}\)，并将足以影响加权目标的剩余部分限制到典型素因子分布的联合奇偶相关。距离闭合仍缺这一部分的额外符号抵消，以及使所有相关尺度能够共同求和的估计。