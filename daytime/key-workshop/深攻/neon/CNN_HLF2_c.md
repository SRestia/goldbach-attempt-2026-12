# 非作者核验：另一家 AI 关于 Möbius 扭曲 EH 的 [已证] 步骤（GRH 下 Vaughan 分解的短除数部分）

你是非作者核验者（埋雷式）。背景：目标是 Huang–Li 的 Möbius 扭曲 EH：Σ_{q≤N^ϑ} (max_y) |Σ_{n≤y,n≡N(q)} Λ(n)μ(N−n)| ≪ N/L^A，ϑ>1/2。GRH 视为已证输入。原稿声称：在 GRH 下对 Λ(n)μ(N−n) 做 Vaughan 分解，前三项（Type I / 短除数部分）对任意固定 ϑ<1 都有幂次节省（式 (4)、(5)），断点只剩第 4 步真正的 Type II 余项。

请重点核：
1. 式 (2)：GRH 下 μ 的特征和界的精确形式（对 χ mod q、长度 x，是否 ≪ x^{1/2+ε} 且对 q 的依赖正确；μ 的 GRH 界需要的是 1/L(s,χ) 在 Re s>1/2 无极点 + 增长界，常数和 ε 是否被正确跟踪）。
2. 式 (4)：每个模数 q 独立选择截断 y_q 和符号（取 max 与绝对值）时，大筛 / 特征展开是否用对——是否把"对 q 的求和绝对值"偷换成"带固定系数的双线性和"、是否漏了非本原特征与 (q,N)>1 的处理。
3. 式 (5)：ϑ>1/2 时是否真的还有幂次节省（把指数逐一相加核对；给出节省指数的显式表达式并检查在 ϑ∈(1/2,1) 上为正）。
4. 第 2 步"完整量词下的短除数估计"与第 3 步"消去全部短除数部分"之间是否有遗漏项（Vaughan 恒等式的四项是否全部计入，参数 U,V 的选取是否与 ϑ 相容）。
可用 Python 做小规模数值检验。结论：成立 / 有缺口（列出）/ 错。本任务书自足，不需要读任何本地文件。

---- 原稿（第一到第三节）开始 ----
# Ji-Lab｜路线 F2 研究报告

## 一、结论

**未闭合。**

在题目允许的 Dirichlet GRH 下，我没有证明对每个充分大的偶数 \(N\) 成立的 Huang–Li 扭曲 Elliott–Halberstam 估计，也没有证明二元哥德巴赫猜想。

本路线取得了五项部分结果，其中最值得继续研究的是以下两项。

- **保持完整对角估计的绝对值和截断量词，得到超过平方根水平的例外集界。**
- **通过反向互补除数分割、带素数权二次矩和中间除数支撑估计，将哥德巴赫所需的扭曲输入压缩到平方根以下的一个带符号端点和。**

第二项仍然包含没有解决的奇偶信息，不计入终局。

完整推导已写入 [F2_proof.md](./F2_proof.md)，包含 27 个编号公式及各步的参数核查。

---

## 二、第 0 步：核实原始假设

### 0.1 【引用，已打开原文】

已阅读以下两份主要文献。

1. [Huang–Li，arXiv:2005.03811v2](https://arxiv.org/pdf/2005.03811)，重点核对第 4–5 页及相关引理。
2. [Ramón Moya，Moving-Cut Correction，Zenodo 21939906](https://zenodo.org/records/21939906)。已打开其 17 页 PDF，文件 MD5 与 Zenodo 记录一致。

记

\[
L=\log N,\qquad
T_q(y)=
\sum_{\substack{n\le y\\n\equiv N\pmod q}}
\Lambda(n)\mu(N-n).
\]

定义

\[
D_Q(N)=
\sum_{\substack{q\le Q\\(q,N)=1}}
\max_{y<N}
\left|T_q(y)-\frac{T_1(y)}{\varphi(q)}\right|.
\]

Huang–Li 正式提出的猜想还对所有既约剩余类取最大值。原文第 5 页明确说明，哥德巴赫应用只需 \(a=N\bmod q\)。

因此本路线实际攻击的目标是存在固定的

\[
\boxed{\frac12<\vartheta<1}
\]

使得对任意固定 \(A>0\) 和每个充分大的偶数 \(N\)，均有

\[
\boxed{
D_{N^\vartheta}(N)\ll_{A,\vartheta}
\frac{N}{L^A}.
}
\tag{HL}
\]

Huang–Li 的 Corollary 1 所使用的普通素数分布水平为 \(N^\theta L^{12+\epsilon}\)，扭曲水平为 \(N^{1-\theta}\)。取 \(\theta<1/2\) 时，普通分布部分在本题允许的 GRH 下已经足够。

### 0.2 【已证】平方模数确实强迫逐点相关消去

存在素数 \(\ell\ll\log N\) 满足 \(\ell\nmid N\)。

否则所有不超过 \(2\log N\) 的素数均整除 \(N\)，与素数定理矛盾。

取 \(q=\ell^2\)，则

\[
q\mid N-n\Longrightarrow\mu(N-n)=0.
\]

所以

\[
\max_{y<N}|T_1(y)|
\le \varphi(\ell^2)D_Q(N)
\ll L^2D_Q(N).
\]

这确认了任务书中的强度提醒。

配合

\[
\sum_{q\le Q}\frac1{\varphi(q)}
\ll\log(2Q),
\]

得到一个后续有用的等价关系。

对于任意固定 \(\vartheta>0\)，要求任意对数幂节省时，(HL) 等价于

\[
\boxed{
\sum_{\substack{q\le N^\vartheta\\(q,N)=1}}
\max_{y<N}|T_q(y)|
\ll_A NL^{-A}.
}
\tag{1}
\]

因此，消去中心项只是代数上的简化，不能降低本质难度。

### 0.3 【引用并独立核实】Moya 的移动截断

令 \(m=N-n\)。原来的大除数条件

\[
d\mid m,\qquad d>\alpha
\]

在令 \(k=m/d\) 后变为

\[
k\mid m,\qquad n<N-\alpha k.
\]

严格不等式必须保留。

我也用程序复核了 Moya 命题 4.2 的有限反例。在 \(N=10,\alpha=2\) 时，省略移动截断会多出

\[
2(\log 2)^2.
\]

---

## 三、直接证明链

### 第 1 步 【引用及推导】GRH 提供的单变量估计

使用 [He–Huang，Acta Arithmetica 175 (2016)，Lemma 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740) 的零点自由半平面参数为零的情形。

对任意 Dirichlet 特征 \(\chi\bmod r\)，在

\[
\sigma\ge\frac12+\epsilon
\]

上有

\[
\frac1{L(\sigma+it,\chi)}
\ll_\epsilon(r(1+|t|))^\epsilon.
\]

通过截断 Perron 公式和移线，推出对固定 \(C\)，一致于 \(r,1+|t|\le X^C\)，

\[
\sum_{j\le M}\mu(j)\chi(j)j^{it}
\ll_{\epsilon,C}X^\epsilon\sqrt M.
\tag{2}
\]

同时由 GRH 的通常对数导数论证，对 \((a,r)=1\) 有

\[
\sum_{\substack{n\le y\\n\equiv a(r)}}\Lambda(n)
=\frac y{\varphi(r)}
+O_{\epsilon,C}(X^{1/2+\epsilon}).
\tag{3}
\]

两者均允许多项式大小的模数。详细推导见研究记录第 2 节。

### 第 2 步 【已证】完整量词下的短除数估计

设

\[
F(n)=\sum_{\substack{d\mid n\\d\le D}}b_d,
\qquad |b_d|\le1.
\]

我得到如下逐点估计。

\[
\boxed{
\begin{aligned}
&\sum_{\substack{q\le H\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{n\le y\\q\mid N-n}}
\mu(N-n)F(n)
\right|\\
&\qquad\ll_\epsilon
N^{1/2+\epsilon}(D+\sqrt H).
\end{aligned}}
\tag{4}
\]

这里允许 \(D,H\le N\)，系数 \(b_d\) 可以依赖 \(N\)。

**证明要点**

1. 在 \(q\sim Q\) 上为每个模数独立选择截断和对偶符号。
2. 写 \(N-n=qk\)，再令 \(g=(d,N)\)、\(d=ge\)、\(k=gu\)。
3. 利用 Möbius 乘法性和互素条件展开，将问题转换成

   \[
   c^2vw\equiv N/g\pmod e.
   \]

4. 用 Perron 积分分离依赖 \(v\) 的截断。
5. 对模 \(e\) 展开乘法特征，按照原始导子 \(r\sim R\) 分组。
6. \(w\) 侧使用 (2)，\(v\) 侧使用乘法大筛。

固定 \(c,g,h\)，其中 \(e=hr\)，所得界为

\[
\ll_\epsilon
\frac{N^{1/2+\epsilon}}{hc\sqrt g}
\left(R+\sqrt{Q/c}\right).
\]

求和即得 (4)。

这一步完整保留了各模数独立的符号及截断。

**与任务书中的影子障碍有关的性质**：此处实际使用了 \(d\mid n\) 后剩余变量的无权计数。任意完全积性加权会改变这一步。

### 第 3 步 【已证】消去 Vaughan 恒等式的全部短除数部分

取

\[
U=V=N^{1/5}.
\]

使用精确恒等式

\[
\Lambda=
\Lambda_{\le V}
+\mu_{\le U}*\log
-\mu_{\le U}*\Lambda_{\le V}*1
+\mu_{>U}*\Lambda_{>V}*1.
\]

前三项分别通过短区间计数、(4) 及分部求和处理。

对任意固定 \(\vartheta<1\)，前三项对 (1) 的总贡献至多

\[
\boxed{
O_\epsilon\left(
N^{9/10+\epsilon}
+N^{(1+\vartheta)/2+\epsilon}
\right).
}
\tag{5}
\]

因此即使 \(\vartheta>1/2\)，前三项仍然获得幂次节省。

这里还明确使用了通常的无权 \(\log n\)。

### 第 4 步 【断点】真正的 Type II 余项

剩余的精确估计是

\[
\boxed{
\begin{aligned}
&\sum_{\substack{q\le N^\vartheta\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{
d>N^{1/5},\ \ell>N^{1/5},\ j\ge1\\
d\ell j\le y\\
q\mid N-d\ell j}}
\mu(d)\Lambda(\ell)
\mu(N-d\ell j)
\right|\\
&\hspace{35mm}\ll_{A,\vartheta} NL^{-A}.
\end{aligned}}
\tag{6}
\]

**这是直接攻击路线的第一个未证步骤。**

通过前面的严格分解，(6) 与目标估计的全对数幂族等价。

短除数论证在这里失效，因为固定 \(d\) 后，剩余变量中仍包含真正的素数权 \(\Lambda(\ell)\)。它无法直接转换成一个无权的同余计数问题。

---


---- 原稿结束 ----
