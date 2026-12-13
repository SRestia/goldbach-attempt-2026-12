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

## 四、第一个断点离现有界有多远

### 4.1 逐点差距

利用上界筛及第 3 步的分解，可以得到 (6) 左侧的逐点界

\[
\ll_\vartheta NL.
\]

而目标为

\[
NL^{-A}.
\]

因此本路线当前能够严格给出的界，与要求之间相差

\[
\boxed{L^{A+1}}.
\]

这也说明仅仅增加普通素数分布的模数水平不足以完成这条证明。

### 4.2 最小模数已经包含困难

即使只要求平方模数所强迫的

\[
\max_{y<N}
\left|
\sum_{n\le y}\Lambda(n)\mu(N-n)
\right|
\ll_A NL^{-A},
\]

本路线也尚未证明。

### 4.3 相关新文献的核查

- [Cantarini，arXiv:2607.09110v2](https://arxiv.org/pdf/2607.09110) 的主要显式公式涉及加法参数的带符号平均，并有额外零点假设，不能直接用于本任务。
- [Aquila，Möbius and Liouville on prime complements in arithmetic progressions](https://hexagonmath.org/pdf/2612.00985v1) 的 Theorem A 明列额外行列式估计条件。其较强版本给出固定 \(c<1/2\) 的对数节省，仍没有达到任意 \(A\) 的目标。我没有将其当作已证输入。

这里报告的是本路线实际核查和推导所得的差距，不声称已经穷尽全部最新文献。

---

## 五、其他部分成果

### 成果 A 【已证于 GRH 下】完整对角最大值的均方界

对任意 \(1\le Q\le X\)，我得到

\[
\boxed{
\sum_{X<N\le2X}D_Q(N)^2
\ll_\epsilon X^{2+\epsilon}(\sqrt X+Q).
}
\tag{7}
\]

这项结果同时保留了

- 对模数逐项取绝对值；
- 每个 \(N,q\) 独立选择 \(y\)；
- 原始 Möbius 扭曲；
- 原始中心项。

证明的核心是一条加性采样估计。设 \(R\le X\)、\(J\le 2X/R\)，则

\[
\sum_{q\sim R}
\left|
\sum_{j\le J}\mu(j)e(q\alpha j)
\right|^2
\ll_\epsilon
X^\epsilon J(R+\sqrt X).
\]

证明使用 Dirichlet 有理逼近、按剩余类采样、Mellin–Plancherel 和 GRH 特征估计。

由此得到

\[
\sup_\alpha
\sum_{q\sim R}
\left|
\sum_{k\le 2X/R}\mu(qk)e(qk\alpha)
\right|^2
\ll_\epsilon
X^\epsilon\frac XR(R+\sqrt X).
\]

再用二进区间分解恢复独立截断，最后使用 Parseval。

#### 例外集推论

对任意固定 \(0<\vartheta<1\) 和 \(A>0\)，有

\[
\boxed{
\#\left\{
X<N\le2X:
D_{N^\vartheta}(N)>NL^{-A}
\right\}
\ll_{A,\vartheta,\epsilon}
X^\epsilon(\sqrt X+X^\vartheta).
}
\]

例如 \(\vartheta=0.51\) 时，例外集至多为

\[
O_\epsilon(X^{0.51+\epsilon}).
\]

**局限**：仍然不能排除单个偶数例外。

---

### 成果 B 【已证于 GRH 下】超平方根模数的带符号分组估计

设

\[
\frac12<A_0<B_0<1,\qquad
0<\rho<2A_0-1,
\]

并令

\[
\beta=\frac14\min(1-B_0,2A_0-1-\rho).
\]

对任意 \(r\le N^\rho\)，证明

\[
\begin{aligned}
&\sum_{a\bmod r}
\max_{\substack{
N^{A_0}\le U<V\le N^{B_0}\\y<N}}
\left|
\sum_{\substack{U<q\le V\\
q\equiv a(r)\\(q,N)=1}}
\mu(q)
\left(T_q(y)-\frac{T_1(y)}{\varphi(q)}\right)
\right|\\
&\qquad\ll_\epsilon N^{1-\beta+\epsilon}.
\end{aligned}
\]

每个剩余类组可以独立选择区间、截断和外部符号。

核心是恒等式

\[
\mu(q)\mu(m)=\mu^2(m)\mu(m/q),
\qquad q\mid m,
\]

使超平方根的 \(q\) 转换成小于平方根的互补除数。

**局限**：组内的系数必须保留 \(\mu(q)\)。若要求每个模数独立选择符号，需要将分组模数推进到 \(r\asymp N^{A_0}\)，当前方法只允许 \(r<N^{2A_0-1}\)。

---

### 成果 C 【已证于 GRH 下】逐点中间除数区间消去

对固定 \(0<b<1/2\)，一致于

\[
N^b\le Q\le N^{1-b},
\]

得到

\[
\boxed{
\begin{aligned}
&\sum_{m<N}\Lambda(N-m)|\mu(m)|
\sup_{I\subset[Q,2Q]}
\left|\sum_{\substack{d\mid m\\d\in I}}\mu(d)\right|\\
&\qquad\ll_b
\mathfrak S(N)N L^{-1/25}.
\end{aligned}}
\tag{8}
\]

这里 \(I\) 可以随 \(m\) 变化。

证明由两个部分组成。

1. 带真实素数权的 Möbius 除数和二次矩，采用分组 Bonferroni 上界筛、CRT 精确计数和 GRH。
2. 对存在中间除数的整数，按不同质因子个数分档，得到支撑集稀少性指数

   \[
   \Delta
   =1-\frac1{\log2}
   +\frac1{\log2}\log\frac1{\log2}
   =0.08607\ldots.
   \]

二者通过 Cauchy 合并，得到 (8)。

该估计可以处理规定系数为 \(\mu(q)\) 的移动截断和。它没有控制任意外部符号。

---

### 成果 D 【已证于 GRH 下】纯端点互补除数分割

这是本路线对原归约所作的一项简化。

设

\[
N^{1/2+\xi}\le K\le N^{1-\xi},
\qquad 0<\xi<1/4.
\]

利用精确恒等式

\[
\mu^2(m)\Lambda(m)
=
\mu(m)\sum_{q\mid m}\mu(q)\log q,
\]

直接按照 \(q\le K\) 与 \(q>K\) 切分。

对后一部分令 \(d=m/q\)，则

\[
d<N/K,\qquad n<N-Kd.
\]

移动端点全部留在普通素数进程侧，可用 GRH 处理。

由此证明存在 \(c_\xi>0\)，使得一致于公共截断 \(y<N\)，

\[
\boxed{
\begin{aligned}
\sum_{n\le y}\Lambda(n)\Lambda(N-n)
={}&\mathfrak S(N)y\\
&+\sum_{q\le K}\mu(q)\log q\,T_q(y)
+O_\xi(N^{1-c_\xi}).
\end{aligned}}
\tag{9}
\]

特别在 \(y=N-1\)，只剩一个带符号的端点组合，其中 \(q=1\) 的系数自动为零。

这也给出一种绕开 Moya 移动尾项的重新分割方式。原有换序中的严格条件仍被完整保留。

---

### 成果 E 【已证归约，剩余条件未证】将扭曲输入压到平方根以下

令

\[
S=\mathfrak S(N),\quad c=\frac L2,\quad H=\delta L,
\]

其中 \(\delta>0\) 为充分小的固定常数。

选择固定光滑函数 \(u_0\)，在 \((-\infty,-2]\) 等于 1，在 \([-1,\infty)\) 等于 0，令

\[
u(t)=u_0\left(\frac{t-c}{H}\right).
\]

定义

\[
U_\delta(N)=
\sum_{q\le N^{1/2-\delta}}
\mu(q)(\log q-c)u(\log q)T_q(N-1).
\]

我得到

\[
\boxed{
\begin{aligned}
R(N)
={}&SN+U_\delta(N)\\
&+O(SN\delta^{1/200})
+o_\delta(SN).
\end{aligned}}
\tag{10}
\]

其中大 \(O\) 常数独立于充分小的 \(\delta\)。

#### 证明结构

将

\[
\mu^2(m)\Lambda(m)
=
\mu(m)\sum_{q\mid m}\mu(q)(\log q-c)
\]

分成三个光滑区域。

| 区域 | 处理方法 | 状态 |
|---|---|---|
| \(q\le N^{1/2-\delta}\) | 保留扭曲端点 \(U_\delta\) | 未估计 |
| 平方根附近的过渡带 | 带素数权二次矩、最小质因子分组及支撑集稀少性 | 已证 |
| \(q\ge N^{1/2+\delta}\) | 互补除数换元、平方自由展开及 GRH | 已证 |

中心带的关键是对

\[
D_f(m)=\sum_{d\mid m}\mu(d)f(d)
\]

建立

\[
\sum_{m<N}\Lambda(N-m)|D_f(m)|^2
\ll SNH
\]

并将 \(m\) 按最小素因子分组。

对 \(m=pr\) 平方自由，有

\[
D_f(pr)=
\sum_{d\mid r}\mu(d)(f(d)-f(pd)).
\]

光滑差分产生 \(\log p/H\) 的导数节省。

取

\[
z=N^{\delta^{1.01}},
\]

小素因子部分得到

\[
\sum_{p\le z}\frac1p
\sqrt{\frac{\log p}{H}}
\ll\delta^{1/200}.
\]

其余粗糙整数使用成果 C 中的支撑集估计。

同样的方法还允许把 \(U_\delta(N)\) 中的反射变量限制到

\[
P^-(N-n)>N^{\delta^{1.01}},
\]

额外误差与中心带同阶。

#### 仍未解决的地方

如果能证明对一个充分小的固定 \(\delta\) 有

\[
U_\delta(N)=o(SN),
\]

则 (10) 将给出 \(R(N)\gg SN\)，从而推出哥德巴赫。

**我没有证明这一估计。**

而且剩余的粗糙数集合仍包含真正的素数。这个归约尚未消除奇偶障碍。

---

## 六、有限核验

已实际运行 `D:/anaconda/python.exe -B F2_checks.py`。

| 核验内容 | 规模 | 结果 |
|---|---:|---|
| Möbius 互补除数恒等式 | \(m\le2048\) | 通过 |
| Vaughan 分解恒等式 | \(m\le2048\)，四组截断 | 通过 |
| 纯端点及光滑三段分割 | 500 组 | 通过 |
| 分组进程 CRT 兼容性、既约性 | 15000 次抽样，保留平方自由 \(d\) | 通过 |
| Moya 的移动截断反例 | \(N=10,\alpha=2\) | 通过 |

程序退出码为 0。

这些计算仅验证有限恒等式、同余条件和边界处理，不构成渐近证明。

---

## 七、最终判定

| 项目 | 判定 |
|---|---|
| 原始假设及量词核实 | 已完成 |
| 平方模数的强度核实 | 已证明 |
| 完整量词下的短除数幂省 | 已证明 |
| 超平方根水平的对角估计例外集界 | 已证明 |
| 超平方根模数的指定符号分组幂省 | 已证明 |
| 平方根附近的光滑带贡献控制 | 已证明 |
| 平方根以下的端点归约 | 已证明归约 |
| 每个充分大偶数的完整扭曲估计 | **未证明** |
| 二元哥德巴赫 | **未证明** |

按照任务书的计分规则，**F2 本轮不计终局成果**。

直接攻击的首个断点为式 (6)。另一条哥德巴赫归约的断点为式 (10) 中剩余的 \(U_\delta(N)\)。

---

## 八、创建的全部文件

均位于指定工作目录 `G:\Projects\Ai For Math - Claude\work\goldbach-pure\wsHLF2`。

| 文件 | 内容 |
|---|---|
| [F2_proof.md](./F2_proof.md) | 中文完整研究记录，包含九节、27 个编号公式、证明细节、参数范围及断点 |
| [F2_checks.py](./F2_checks.py) | 可复现的有限恒等式与 CRT 核验程序 |

**共创建两个文件。**

Huang–Li 使用的是实际打开的 arXiv v2，未另行核读 Springer 排版版本。Moya 已读取 PDF 全文。未打开的补充研究笔记未用作证明依据。未使用超出 GRH 的猜想作为已证输入，也不主张上述部分结果已经经过同行评审或具有文献首创性。