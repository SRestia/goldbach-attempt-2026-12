# 非作者核验：两份独立的 Huang–Li 归约核验稿对照（核第三到第六节）

你是非作者核验者（埋雷式：主动找错、找漏、找量词错误）。背景：Huang–Li（arXiv:2005.03811，正式版 Combinatorial and Additive Number Theory IV, 2021）声称 EH(θ_1)+Möbius 扭曲 EH_μ(θ_2)，θ_1+θ_2>1 ⇒ 每个充分大偶数是两素数之和；Moya（hal-05725912）指出第 (18) 式漏了移动截断 n<N−αk 并给出修补。若能打开原文请打开核对；不能则明确写"未能核实"。

下面是稿 A 的第三到第六节全文（稿 A 声称已打开原文）。另一份独立稿 B 的要点：
- B 的假设表述：Σ_{q≤N^θ} max_{y≤N} max_{(a,q)=1} |Σ_{n≤y,n≡a(q)} Λ(n)μ(N−n)| ≪_A N/L^A；推导实际只用 n≡N (mod k) 单类、k 无平方因子、(k,N)=1；B 未能核实主项写法与模的限制。
- B：第 (18) 式错误成立（(N,α)=(10,2) 差 2(log 2)²）；Moya 修补靠对 y 一致 + Lemma 4，假设不变；固定 y=N 的对角版（Cantarini arXiv:2607.09110）补回移动截断后多出尾差，不能直接闭合。
- B：N₀ 无效；q=1 项即 Goldbach 型 Chowla。

请逐节核稿 A：(1) 假设提取是否精确（剩余类是 max_a 还是固定类 N；"第 5 页允许固定剩余类"是否属实；水平要求）；(2) 4.1–4.4 推导链，含 A 新发现的"普通 EH 误差和要补 (z,N)=1"是否确实是遗漏、是否可修补；(3) 第五节 Moya 修补闭合是否严格（5.1 移动截断所需分布估计、5.2 合并主项再换序）；(4) 第六节到"每个充分大偶数"的推出；(5) A 与 B 不一致之处，逐条判谁对。可用 Python 做小 N 数值核验。结论：成立 / 有缺口（列出）/ 错。本任务书自足。

---- 稿 A 第三到第六节开始 ----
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


---- 稿 A 结束 ----
