# Ji-Lab · HL0 — Huang–Li 归约核验报告

## 一、最终判定

**三选一结论：有可修补的缺口，修补后归约成立。**

已经打开并核读 Huang–Li 预印本和 Moya 修补论文全文。核验结果如下。

| 核验项目 | 结论 |
|---|---|
| 第 5 页是否允许只取 \(n\equiv N\pmod q\) | **是**，普通 EH 和扭曲 EH 均可如此削弱 |
| 扭曲分布水平是否任意固定 \(\theta'>1/2\) 即可 | **是**，配合 Bombieri–Vinogradov 定理 |
| 第 (18) 式换序 | **确实错误**，遗漏移动截断 |
| Moya 修补 | **成立**，不需要加强原假设 |
| 原文其他问题 | 普通 EH 误差求和中还需补回互素限制，可以修复 |
| 平方模数论证 | **成立**，并能显著加强原论文结论 |
| 能否推出所有充分大偶数的 Goldbach | **能，条件性成立** |
| 能否接上 \(4\cdot10^{18}\) | **不能直接接上**，没有显式起点 |
| 是否已经证明扭曲分布估计 | **没有** |
| 是否可以进一步缩小待证估计 | **可以**，本次核验另推导出一个只需单端点的充分条件 |

最重要的发现是，**Huang–Li 原扭曲假设实际上已经蕴含逐点的 Möbius–von Mangoldt 混合相关消去，结合普通分布输入甚至能够推出二元 Hardy–Littlewood 渐近公式。**

完整推导已保存至 [HL0_归约核验.md](./HL0_归约核验.md)。

---

## 二、文献核验情况

| 文献 | 实际访问情况 |
|---|---|
| [Huang–Li，arXiv:2005.03811](https://arxiv.org/pdf/2005.03811) | 已打开全文，v2，2022-08-28，23 页 |
| [Moya，Zenodo 21939906](https://zenodo.org/records/21939906) | 已下载并打开全文，2026-08-14，17 页，MD5 与 Zenodo 一致 |
| [Huang–Li，Springer 2021](https://link.springer.com/chapter/10.1007/978-3-030-67996-5_17) | 已打开出版页和摘要，付费正文未能打开 |
| [Goldston–Yıldırım，2003](https://emis.de/ft/19680#page=16) | 已打开原论文，核对 Lemma 2.1 |
| [Murty–Vatwani，2017](https://mrammurty-ai.github.io/TwinPrimes-Parity.pdf) | 已打开原论文，核对固定平移的相关猜想 |
| [Cantarini v1](https://arxiv.org/pdf/2607.09110v1#page=5)、[v2](https://arxiv.org/pdf/2607.09110#page=3) | 均已打开，核对端点假设及平均结果 |
| [Oliveira e Silva–Herzog–Pardi，2014](https://denisevellachemla.eu/empirical-verification-of-the-even-CG.pdf) | 已打开原论文，核对 \(4\cdot10^{18}\) 计算验证范围 |

2021 年出版版实际为 Springer 会议论文集 *Combinatorial and Additive Number Theory IV* 中的章节，页码 323–346。

其公开摘要的水平要求与预印本一致。Moya §2.4 指出出版版也有相同的换序遗漏，但我没有读到该版付费正文，因此不能独立确认其全部公式差异。以下以 arXiv v2 为准。

另一个编号差异是 Moya §7 提到的 Corollary 2，在 Huang–Li v2 中对应 Corollary 1。

---

## 三、精确提取两项分布假设

统一记

\[
L=\log N,\qquad
f_N(n)=\Lambda(n)\mu(N-n),
\]

\[
T_N(y)=\sum_{n\le y}\Lambda(n)\mu(N-n).
\]

其中 \(\Lambda(p^j)=\log p\)，包含所有素数幂。

为避免原论文中的指数符号混淆，以下用 \(D\) 表示分布假设中任意指定的对数节省次数，用 \(A\) 表示最终渐近公式的目标精度。

### 3.1 普通 Elliott–Halberstam 假设

[Huang–Li 第 4 页](https://arxiv.org/pdf/2005.03811#page=4) 定义的

\[
EH(N^\theta L^C)
\]

要求对任意 \(D>0\)，

\[
\boxed{
\sum_{q\le N^\theta L^C}
\max_{y\le N}
\max_{(a,q)=1}
\left|
\sum_{\substack{n\le y\\n\equiv a\pmod q}}
\Lambda(n)
-\frac{y}{\varphi(q)}
\right|
\ll_D\frac{N}{L^D}.
}
\tag{EH}
\]

### 3.2 Möbius 扭曲 Elliott–Halberstam 假设

原文定义的 \(EH_\mu(N^\beta)\) 要求对任意 \(D>0\)，

\[
\boxed{
\begin{aligned}
&\sum_{q\le N^\beta}
\max_{y<N}
\max_{(a,q)=1}
\left|
\sum_{\substack{n\le y\\n\equiv a\pmod q}}
\Lambda(n)\mu(N-n)
-\frac{T_N(y)}{\varphi(q)}
\right|\\
&\hspace{35mm}\ll_D\frac{N}{L^D}.
\end{aligned}
}
\tag{TEH}
\]

这里有几个决定性的细节。

| 项目 | 精确要求 |
|---|---|
| 求和对象 | \(\Lambda(n)\mu(N-n)\) |
| 模数 | 所有正整数 \(q\le N^\beta\)，包含平方模数 |
| 模数外权 | 没有额外权重 |
| 模数聚合方式 | 对各模数的绝对误差求和 |
| 剩余类 | 定义中对全部互素类取最大值 |
| 截断点 | 每个 \(q\) 分别取 \(\max_{y<N}\) |
| 中心项 | 完整的 \(T_N(y)/\varphi(q)\) |
| 误差 | 任意固定次数的对数幂节省 |
| \(N\) 的量词 | 对每个充分大的 \(N\) 一致成立，Goldbach 应用只需所有充分大偶数 |

特别注意，中心项中的求和没有附加 \((n,q)=1\) 条件。

### 3.3 第 5 页确实允许固定剩余类

[原文第 5 页第二段](https://arxiv.org/pdf/2005.03811#page=5) 明确说明，两项假设都可以只要求

\[
n\equiv N\pmod q.
\]

因此，Goldbach 应用所需的扭曲假设可以写成

\[
\boxed{
\begin{aligned}
\mathcal D_N(Q)
:={}&
\sum_{\substack{q\le Q\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{n\le y\\n\equiv N\pmod q}}
f_N(n)
-\frac{T_N(y)}{\varphi(q)}
\right|\\
\ll_D{}&NL^{-D}.
\end{aligned}
}
\tag{D}
\]

这里删除了剩余类最大值，保留了截断点最大值。

非互素模数单独处理即可。固定一个 \(p\mid(q,N)\)，若 \(n\equiv N\pmod q\) 且 \(\Lambda(n)\ne0\)，那么 \(n\) 只能是这个 \(p\) 的幂，全部 \(\Lambda\) 权之和至多为 \(L\)。

### 3.4 水平究竟需要多高

Huang–Li 的精确条件如下。

| 结果 | 普通 EH 范围 | 扭曲 EH 范围 |
|---|---|---|
| Theorem 1 | \(N^\theta L^{2A+8}\) | \(N^{1-\theta}\) |
| Corollary 1 | \(N^\theta L^{12+\varepsilon}\) | \(N^{1-\theta}\) |

其中

\[
0<\theta<1,\qquad \varepsilon>0.
\]

推论取

\[
A=2+\frac{\varepsilon}{2}.
\]

如果用两个纯幂分布水平 \(\sigma,\beta\) 表示，那么

\[
\boxed{\sigma+\beta>1}
\]

足以吸收普通 EH 侧所需的固定对数损耗。

由 Bombieri–Vinogradov 定理，普通素数分布在任意固定小于 \(1/2\) 的幂水平成立。该形式亦见 [Cantarini v2 第 2 页](https://arxiv.org/pdf/2607.09110#page=2)。

所以只需证明

\[
\boxed{EH_\mu(N^\beta)
\quad\text{对某一个固定的 }1/2<\beta<1.}
\]

例如 \(\beta=0.5001\) 也足够，因为可以取 \(\theta=0.4999\)。

恰好 \(\beta=1/2\) 时，普通 BV 提供的范围还有对数损失，不能直接按原论文参数闭合。

---

## 四、逐步核验推出链

### 4.1 Möbius 反演和平方自由限制

定义加权 Goldbach 计数

\[
G(N)=\sum_{n<N}\Lambda(n)\Lambda(N-n).
\]

令 \(m=N-n\)，利用

\[
\Lambda(m)=\sum_{d\mid m}\mu(d)\log(1/d).
\]

取

\[
\alpha=N^\theta.
\]

插入平方自由指标 \(\mu^2(m)\)，再按照 \(d\le\alpha\) 与 \(d>\alpha\) 切分，得到原文式 (12)，

\[
G(N)=S_1(\alpha)+S_2(\alpha)
+O(\sqrt N L^3).
\]

其中

\[
S_1=
\sum_{n<N}\Lambda(n)\mu^2(N-n)
\sum_{\substack{d\mid N-n\\d\le\alpha}}
\mu(d)\log(1/d),
\]

\[
S_2=
\sum_{n<N}\Lambda(n)\mu^2(N-n)
\sum_{\substack{d\mid N-n\\d>\alpha}}
\mu(d)\log(1/d).
\]

这一步正确。插入平方自由指标所丢掉的有权项只能来自 \(m=p^j,\ j\ge2\)，总量满足上述误差界。

见 [HL 第 11–12 页](https://arxiv.org/pdf/2005.03811#page=11)。

### 4.2 小约数项 \(S_1\) 的核验

原论文的目标是式 (13)，

\[
\boxed{
S_1(\alpha)=\mathfrak S(N)N+O_A(NL^{-A}).
}
\]

偶数的奇异级数为

\[
\mathfrak S(N)=
2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
\prod_{\substack{p\mid N\\p>2}}\frac{p-1}{p-2}.
\]

满足

\[
1\ll\mathfrak S(N)\ll L.
\]

展开

\[
\mu^2(m)=\sum_{b^2\mid m}\mu(b),
\]

并取

\[
H=L^{A+4}.
\]

原文将这里的 \(H\) 记作 \(B\)，为避免与计算验证界混淆，本文换用 \(H\)。

需要处理的模数为

\[
z=[b^2,d]\le\alpha H^2
=N^\theta L^{2A+8}.
\]

因此普通 EH 的对数指数来源清楚。

#### 发现另一处可修补的遗漏

[HL 第 14–15 页](https://arxiv.org/pdf/2005.03811#page=14) 从式 (16) 估计误差时，按 \(z=[b^2,d]\) 合并求和后，必须保留

\[
(z,N)=1.
\]

原文随后写出的普通 EH 误差求和丢掉了这个限制。

例如 \(N\) 为偶数，取 \(z=2\)，则

\[
\sum_{\substack{n<N\\n\equiv N\pmod2}}
\Lambda(n)=O(L),
\]

而

\[
\frac{N}{\varphi(2)}=N.
\]

单这一项误差就达到 \(N-O(L)\)。

修补很直接。原式 (16) 已经具备 \((bd,N)=1\)，只需在后面的误差和中继续保留它。非互素部分用固定公共素因子的方法处理。

#### 独立复核主项

我另外使用了一个较短的推导，直接从实际打开的 [Goldston–Yıldırım Lemma 2.1](https://emis.de/ft/19680#page=16) 得到小约数主项。

该引理取 \(j=1\)，在 \(\log M\ll\log R\) 时给出

\[
\sum_{\substack{e\le R\\(e,M)=1}}
\frac{\mu(e)}{\varphi(e)}\log(R/e)
=\mathfrak S(M)+O(e^{-c\sqrt{\log R}}),
\]

\[
\sum_{\substack{e\le R\\(e,M)=1}}
\frac{\mu(e)}{\varphi(e)}
=O(e^{-c\sqrt{\log R}}).
\tag{GY}
\]

对于非零贡献，\(b,d\) 均平方自由。写成

\[
d=te,\qquad t=(b,d)\mid b,\qquad(e,b)=1.
\]

则

\[
[b^2,d]=b^2e.
\]

固定 \(b,t\) 后，对 \(e\) 使用 (GY)，取 \(M=bN,\ R=\alpha/t\)。得到的主项为 \(\mathfrak S(bN)\)，与 \(t\) 无关。

于是

\[
\sum_{t\mid b}\mu(t)=\mathbf1_{b=1}
\]

消去了全部 \(b>1\) 的主项，只留下 \(\mathfrak S(N)\)。

大 \(b\) 尾项的界为

\[
\ll NL^3\frac{\log(2H)}H
\ll_A NL^{-A}.
\]

因此，补回互素条件后，式 (13) 成立。

---

### 4.3 第 (18) 式的错误

这是任务书要求重点核验的部分。

令

\[
k=\frac{N-n}{d}.
\]

由 \(d>\alpha\)，必有

\[
k<\frac{N-n}{\alpha}.
\]

等价地，

\[
\boxed{n<N-\alpha k.}
\]

另一方面，对任意 \(k\mid m\)，

\[
\mu^2(m)\mu(m/k)=\mu(m)\mu(k).
\]

因此正确换序必须是

\[
\boxed{
S_2=
\sum_{k<(N-1)/\alpha}\mu(k)
\sum_{\substack{n<N-\alpha k\\n\equiv N\pmod k}}
\Lambda(n)\mu(N-n)
\log\frac{k}{N-n}.
}
\tag{18*}
\]

[HL 第 16 页式 (18)](https://arxiv.org/pdf/2005.03811#page=16) 最后一行只保留了 \(n<N\)，从而额外纳入了

\[
N-\alpha k\le n<N.
\]

**这个等号是错误的。**

### 4.4 Moya 的有限反例已独立复算

[Moya 第 6–7 页 Proposition 4.2](https://zenodo.org/records/21939906) 取

\[
N=10,\qquad\alpha=2.
\]

错误换序额外纳入的非零项为

| \(k\) | \(n\) | \(N-n\) | 额外贡献 |
|---:|---:|---:|---:|
| 1 | 8 | 2 | \((\log2)^2\) |
| 3 | 4 | 6 | \((\log2)^2\) |

所以

\[
\boxed{
\mathrm{RHS}_{\rm uncut}-S_2(2)
=2(\log2)^2\ne0.
}
\]

我用整数系数收集 \(\log p\log r\) 的方式进行了精确复算，没有使用浮点近似来判断恒等式。

此外，对所有偶数 \(4\le N\le200\) 和半整数截断参数进行枚举，共 **19,899 组**，修正后的 (18*) 全部通过。

有限检验验证了代数换序，不能代替后续渐近误差证明。

---

## 五、Moya 修补能否闭合

**能够闭合。**

### 5.1 移动截断所需的分布估计

记

\[
K_0=\frac{N-1}{\alpha},\qquad
y_k=N-\alpha k.
\]

定义两种固定类偏差

\[
\Delta_j(k,y)=
\sum_{n<y}
\left(
\mathbf1_{k\mid N-n}-\frac1{\varphi(k)}
\right)
f_N(n)\log^j(N-n),
\quad j=0,1.
\]

[Moya 第 7–8 页 Definition 5.1](https://zenodo.org/records/21939906) 所要求的两项估计可以合写为

\[
\boxed{
\sum_{\substack{k<K_0\\(k,N)=1}}
\left[
\log(2k)|\Delta_0(k,y_k)|
+|\Delta_1(k,y_k)|
\right]
\ll_D NL^{-D}.
}
\tag{M}
\]

对任意 \(D>0\) 成立。

原始扭曲假设保留了 \(\max_{y<N}\)，因此允许针对每个 \(k\) 选择 \(y_k\)。

严格不等号对应原假设中的整数截点

\[
n\le\lceil N-\alpha k\rceil-1.
\]

通过 Abel 分部求和，

\[
\max_{y<N}|\Delta_1(k,y)|
\ll L\max_{y<N}|\Delta_0(k,y)|.
\]

对数损失由假设中任意次数的节省吸收。

所以 (M) 已由原扭曲假设提供，无须额外猜想。

### 5.2 合并主项，再次换序

Moya 修补中的关键步骤是保留移动截点，先将两个对数主项合并。

令

\[
R=\frac{N-n}{\alpha}.
\]

得到

\[
S_2=
\sum_{n<N-\alpha}f_N(n)J_N(R)
+O_A(NL^{-A}),
\]

其中

\[
J_N(R)=-
\sum_{\substack{k<R\\(k,N)=1}}
\frac{\mu(k)}{\varphi(k)}
\left(\log(R/k)+\log\alpha\right).
\]

取

\[
\delta=\frac{1-\theta}{2},\qquad
W=\alpha N^\delta=N^{(1+\theta)/2}.
\]

分成两个区域。

**长区间 \(N-n\ge W\)**

此时 \(R\ge N^\delta\)，满足 (GY) 所需的一致性条件，得到

\[
J_N(R)=-\mathfrak S(N)
+O_{A,\theta}(L^{-A-1}).
\]

原引理使用 \(k\le R\)，这里使用 \(k<R\)。若 \(R\) 为整数，第一项的端点因 \(\log(R/R)=0\) 自动消失，第二项的差至多为 \(\log\alpha/\varphi(R)\)，同样可吸收。

**短区间 \(\alpha<N-n<W\)**

由

\[
\sum_{k<R}\frac1{\varphi(k)}
\ll\log(2R)
\]

得到

\[
J_N(R)\ll L^2.
\]

短区间总贡献为

\[
O(WL^3)=O_{A,\theta}(NL^{-A}).
\]

补回完整主项时再产生

\[
O(\mathfrak S(N)WL)\ll WL^2,
\]

同样可以吸收。

因此恢复了原论文式 (17)，

\[
\boxed{
S_2=-\mathfrak S(N)T_N(N-1)
+O_{A,\theta}(NL^{-A}).
}
\]

Moya 第 9–11 页的主要修补逻辑成立。

一个重要区别是，如果沿用原来的 \(d>\alpha\) 分拆，却只假设 \(n<N\) 这个端点的偏差估计，就还缺少移动尾区间的控制。Moya §8 确实指出了这个问题。

---

## 六、如何推出每个充分大偶数都是两素数之和

合并 \(S_1,S_2\) 后得到 [HL 第 19 页式 (22)](https://arxiv.org/pdf/2005.03811#page=19)，

\[
\boxed{
G(N)=\mathfrak S(N)
\left(N-T_N(N-1)\right)
+O_A(NL^{-A}).
}
\tag{22}
\]

原论文进一步使用

\[
|T_N(N-1)|
\le\sum_{n<N}\Lambda(n)\mu^2(N-n).
\]

展开平方自由指标，对小平方模数应用 Bombieri–Vinogradov，对大平方模数直接估计，得到

\[
|T_N(N-1)|
\le N\mathcal A(N)+O_A(NL^{-A-1}),
\]

其中

\[
\mathcal A(N)=
\prod_{\substack{p>2\\p\nmid N}}
\left(1-\frac1{p(p-1)}\right).
\]

取最小不整除 \(N\) 的素数 \(\ell\)。

因为所有比 \(\ell\) 小的素数都整除 \(N\)，有

\[
\sum_{p<\ell}\log p\le\log N.
\]

结合 Chebyshev 估计，

\[
\ell\ll L.
\]

从而

\[
1-\mathcal A(N)
\ge\frac1{\ell(\ell-1)}
\gg L^{-2}.
\]

代入 (22)，取 \(A=2+\varepsilon/2\)，可得

\[
G(N)\gg\frac{N}{L^2}>0.
\]

这里还应明确补上最后一步。

\(G(N)>0\) 本身允许高次素数幂表示。两侧涉及高次素数幂的总贡献至多为

\[
O(\sqrt N L^3)
=o\left(\frac{N}{L^2}\right).
\]

扣除之后仍为正，因此确实存在素数 \(p,q\) 满足

\[
\boxed{N=p+q.}
\]

这条推出链对每个充分大的偶数成立，不容许无界的例外集合。

---

## 七、强度检查一：平方模数论证

### 7.1 判定

**局外人提出的论证完全成立。**

取素数 \(\ell\nmid N\)，并令

\[
q=\ell^2.
\]

由于

\[
n\equiv N\pmod{\ell^2}
\quad\Longrightarrow\quad
\ell^2\mid N-n,
\]

所以

\[
\mu(N-n)=0.
\]

于是固定类内的整个扭曲和恒为零，

\[
\sum_{\substack{n\le y\\n\equiv N\pmod{\ell^2}}}
\Lambda(n)\mu(N-n)=0.
\]

该模数在 (D) 中的误差正好等于

\[
\frac{|T_N(y)|}{\varphi(\ell^2)}.
\]

由于外层是非负项之和，单项受总和控制。因此

\[
\max_{y<N}|T_N(y)|
\le\varphi(\ell^2)\mathcal D_N(N^\beta).
\]

取最小不整除 \(N\) 的素数，则

\[
\ell\ll L,\qquad
\varphi(\ell^2)\ll L^2.
\]

对任何固定 \(\beta>0\)，充分大时都有 \(\ell^2\le N^\beta\)。

将原假设精度取为 \(D+2\)，便得到

\[
\boxed{
\max_{y<N}
\left|
\sum_{n\le y}\Lambda(n)\mu(N-n)
\right|
\ll_D\frac{N}{(\log N)^D}
\qquad(\forall D>0).
}
\tag{C}
\]

这个结论甚至不要求扭曲水平超过 \(1/2\)。任意固定正水平都已经包含这个强消去性质。

### 7.2 更进一步，中心化与未中心化形式等价

定义

\[
U_N(Q)=
\sum_{\substack{q\le Q\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{n\le y\\n\equiv N\pmod q}}
\Lambda(n)\mu(N-n)
\right|.
\]

由三角不等式，

\[
|U_N(Q)-\mathcal D_N(Q)|
\le
\max_{y<N}|T_N(y)|
\sum_{q\le Q}\frac1{\varphi(q)}.
\]

而

\[
\sum_{q\le Q}\frac1{\varphi(q)}\ll L.
\]

反向，\(U_N\) 中的 \(q=1\) 项已经包含 \(\max|T_N(y)|\)。

故在要求任意对数幂节省的意义下，

\[
\boxed{
\mathcal D_N(N^\beta)\ll_D NL^{-D}
\quad\Longleftrightarrow\quad
U_N(N^\beta)\ll_D NL^{-D}.
}
\]

这是本次核验得到的一个实质性简化。

需要注意，未中心化形式中，非平方自由模数的内和自动为零。但如果预先在中心化形式中删除非平方自由模数，平方模数论证就不能再使用。

### 7.3 对原论文结论的加强

将 (C) 代入 (22)，得到

\[
\boxed{
G(N)=\mathfrak S(N)N
+O_{A,\beta}\left(\frac{N}{(\log N)^A}\right)
\qquad(\forall A>0).
}
\]

这里取固定 \(\beta>1/2\)，普通输入由 BV 提供。

还可以直接在保留移动截断的 (18*) 中分部求和，得到

\[
|S_2|
\ll L U_N(N^{1-\theta})
+N^{1-\theta}L^2.
\]

同样推出 \(S_2\) 具有任意对数幂节省。这给出了独立于 Moya 主项计算的第二种闭合方式。

**因此原假设所蕴含的结论已经达到二元 Hardy–Littlewood 渐近公式，并有任意对数幂误差。**

---

## 八、强度检查二：与已知开放猜想的关系

### 8.1 与 Chowla 型猜想

通常的固定平移混合相关形式是

\[
\sum_{n\le x}\Lambda(n)\mu(n+h)=o(x),
\]

其中 \(h\) 固定。

相关精确表述可见 [Murty–Vatwani 第 645–646 页](https://mrammurty-ai.github.io/TwinPrimes-Parity.pdf#page=3) 和 [Hardy–Littlewood–Chowla 猜想的混合表述](https://arxiv.org/pdf/2610.20242#page=2)。

Huang–Li 假设直接推出的是

\[
\max_{y<N}
\left|\sum_{n\le y}\Lambda(n)\mu(N-n)\right|
\ll_D NL^{-D}.
\]

这里同时涉及：

- 反射线性形式 \(N-n\)；
- 随求和尺度变化的参数 \(N\)；
- 每个充分大偶数的一致性；
- 所有截断点；
- 任意对数幂节省。

因此它蕴含了一个很强的**反射型 Hardy–Littlewood–Chowla 混合消去命题**。

不能直接将固定平移结论中的 \(h\) 换成 \(-N\)。本次核验没有证明它与通常固定平移 Chowla 猜想之间存在等价关系。

### 8.2 与普通 EH

普通 EH 估计的是

\[
\Lambda(n)
\]

在算术级数中的分布，而扭曲 EH 还需要控制随 \(N\) 变化的符号序列

\[
\Lambda(n)\mu(N-n).
\]

这里没有得到普通 EH 与扭曲 EH 相互推出的证明，也不能严谨地宣称二者在形式逻辑上严格可比。

不过，已经可以确定：

\[
\boxed{
\text{固定类扭曲 EH，水平超过 }1/2
\Longrightarrow
\text{二元 Hardy–Littlewood 渐近公式}.
}
\]

这给出了明确的已知开放问题层面的强度下界。

### 8.3 与已有平均结果

[Cantarini v1 第 5 页猜想 6](https://arxiv.org/pdf/2607.09110v1#page=5) 要求在固定端点控制 \(\mu\) 与 \(\mu\log\) 两种偏差。原始扭曲 EH 通过分部求和可以推出它们。

[Cantarini v2 第 3 页](https://arxiv.org/pdf/2607.09110#page=3) 研究的加法参数加权平均允许不同参数之间发生消去。这类平均结果不能直接替代本任务所需的逐点估计。

---

## 九、能否接上 \(B=4\cdot10^{18}\)

**当前不能。**

[Oliveira e Silva、Herzog、Pardi 的计算论文](https://denisevellachemla.eu/empirical-verification-of-the-even-CG.pdf) 确实报告了全部不超过 \(4\cdot10^{18}\) 的偶数验证结果。

但 Huang–Li 和 Moya 都没有给出可与其衔接的显式解析起点。

还有一个直接的数值障碍。

在 \(N=B+2\) 处，

\[
\log N\approx42.832826,
\]

\[
(\log N)^{12}\approx3.81347\cdot10^{19}
\approx9.53N.
\]

所以原推论中的普通模数上限

\[
N^\theta(\log N)^{12+\varepsilon}
\]

此时甚至超过 \(N\)。原有的渐近吸收对数因子步骤在这里无法直接使用。

要完成全范围闭合，仍需：

1. 证明所需的扭曲分布估计。
2. 给出该估计的显式常数与适用起点。
3. 显式量化普通分布、奇异级数截断、各尾项及素数幂误差。
4. 给出主项严格压过总误差的数值起点 \(N_0\)。
5. 证明 \(N_0\le B+2\)，或者补验中间空档。

目前不能据此声称已经得到全体偶数的无条件证明。

---

## 十、本次独立推导：可以进一步缩小最终靶子

除完成原论文核验外，我还独立检查了一种改变约数切分的方法。它可以把移动截断转移到普通 BV 能够处理的一侧。

这部分属于本次推导，不归于 Huang–Li 或 Moya。

改用精确恒等式

\[
\Lambda(m)=\sum_{dk=m}\mu(d)\log k.
\]

仍乘上 \(\mu^2(m)\)，但这次取

\[
K=N^\beta,\qquad 1/2<\beta<1,
\]

按 \(k\le K\) 与 \(k>K\) 切分。

于是

\[
G(N)=Y(N)+V(N)
+O(\sqrt N L^3+KL^2),
\]

其中

\[
Y(N)=
\sum_{\substack{k\le K\\(k,N)=1}}
\mu(k)\log k
\sum_{\substack{n<N\\n\equiv N\pmod k}}
\Lambda(n)\mu(N-n),
\]

而

\[
V(N)=
\sum_{d<N/K}\mu(d)
\sum_{\substack{n<N-Kd\\n\equiv N\pmod d}}
\Lambda(n)\mu^2(N-n)
\log\frac{N-n}{d}.
\]

这里的 \(Y(N)\) 只涉及单端点 \(n<N\)。

\(V(N)\) 的移动截断保留完整。展开平方自由指标后，普通模数范围至多为

\[
N^{1-\beta}L^{2A+8},
\]

位于 BV 可用范围内。

利用普通分布的截断最大值和分部求和，主项成为

\[
\sum_{\substack{b\le H\\(b,N)=1}}
\mu(b)
\sum_{\substack{d<N/K\\(d,N)=1}}
\frac{\mu(d)}{\varphi([b^2,d])}
\int_{Kd}^{N}\log(u/d)\,du.
\]

再采用前述 \(d=te\) 分解，对

\[
R=\frac{u}{Kt}
\]

应用 (GY)。当

\[
u\ge N^{(1+\beta)/2}
\]

时，内和主项为 \(\mathfrak S(bN)\)，对 \(t\) 求和后只剩 \(b=1\)。余下短区间贡献为

\[
O(N^{(1+\beta)/2}L^2).
\]

由此得到

\[
\boxed{
G(N)=\mathfrak S(N)N+Y(N)
+O_{A,\beta}(NL^{-A}).
}
\]

这一分拆的有限恒等式也独立通过了 **19,899 组**精确枚举检验。完整分析证明见本地报告第 6 节。

其意义是，虽然原式 (18) 不能直接删除移动截断，但改变整个分拆方式后，扭曲侧可以只保留单端点，且不再需要额外的 \(\mu\log(N-n)\) 偏差估计。

---

## 十一、最终靶子

### 按 Huang–Li 原归约，需要证明的估计

存在某个固定的 \(1/2<\beta<1\)，使对每个 \(D>0\) 和所有充分大的偶数 \(N\)，

\[
\boxed{
\begin{aligned}
&\sum_{\substack{q\le N^\beta\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{n\le y\\n\equiv N\pmod q}}
\Lambda(n)\mu(N-n)\right.\\
&\qquad\left.
-\frac1{\varphi(q)}
\sum_{n\le y}\Lambda(n)\mu(N-n)
\right|
\ll_{D,\beta}\frac{N}{(\log N)^D}.
\end{aligned}
}
\]

### 本次核验后建议优先研究的更小充分靶子

利用第十节的独立分拆，只需证明

\[
\boxed{
\sum_{\substack{2\le q\le N^\beta\\(q,N)=1}}
\log q
\left|
\sum_{\substack{n<N\\n\equiv N\pmod q}}
\Lambda(n)\mu(N-n)
\right|
=o(N)
}
\tag{Target}
\]

其中 \(\beta\) 是某个固定的 \(1/2<\beta<1\)，且 \(N\) 沿全体偶数趋于无穷。

该估计具有以下特点：

- 只取 \(n\equiv N\pmod q\)。
- 只取端点 \(n<N\)。
- 无须中心化。
- 非平方自由模数自动无贡献。
- 只需加权总量 \(o(N)\)。
- 普通分布部分由已知 BV 定理承担。

它是经过本次推导核验的充分条件。尚未证明这个估计，也没有声称它是最弱的必要条件。

---

## 十二、本次创建的全部文件

所有文件都在指定的 `wsHL0` 工作目录内。

| 文件 | 用途 |
|---|---|
| [HL0_归约核验.md](./HL0_归约核验.md) | 中文详细核验报告，含完整误差推导和独立端点变式 |
| [Huang_Li_2005.03811v2.pdf](./Huang_Li_2005.03811v2.pdf) | Huang–Li 原始预印本全文 |
| [Moving_Cut_Correction_Huang_Li_2026.pdf](./Moving_Cut_Correction_Huang_Li_2026.pdf) | Moya 原始修补论文全文 |
| [verify_HL0.py](./verify_HL0.py) | 精确有限恒等式核验程序 |

共创建 **4 个文件**。没有使用 GPU，没有接触交易代码、账户、密钥或 `.git`。

---

**最终一句话：Huang–Li 归约存在可修补的换序缺口，Moya 修补后成立，而 Ji-Lab 下一步可以直接瞄准式 (Target) 所给的逐偶数、单剩余类、单端点、模数水平超过 \(1/2\) 的 Möbius–素数混合消去估计。**