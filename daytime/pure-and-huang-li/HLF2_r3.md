# Ji-Lab · 路线 F2 第二轮完整报告

## 一、结论

**尚未闭合。**

在题目允许的 Dirichlet GRH 下，本轮继续处理第一轮式 (6) 遗留的真正 Type II 余项，重点放在 \(h>N^{0.515}\) 以及 \(q,d,\ell,k\asymp\sqrt N\) 的平衡块。

取得了以下五项主要进展。

1. 通过重新选择 Vaughan 恒等式的两个截点，将平方根附近模数所需处理的 \(h\) 下界提高至 \(N^{0.5413}\)。
2. 在原始 Type II 系数上，证明若干 \(h>N^{0.515}\) 的新参数区域具有固定幂节省。
3. 在真正的平衡块中，将三个算术权展开后的八项中的四项分别估掉，剩下四项。
4. 将全局目标严格归约为两个 Möbius 权的双高频相关估计，并排除一批对角、反对角、斜频带和移动共振带。
5. 对平衡块色散法产生的一个典型高频和，利用真正的 Möbius 系数，将逐对素数的估计改进至 \(N(\log\log N)^{O(1)}\)。仍缺任意对数幂节省。

最重要的未解决问题是下文式 **(C28)**。它保留了逐个 \(N\)、逐个模数取绝对值、逐个模数选择截断点的全部要求。

本轮主稿及证明细节已保存在 [F2_R2.md](F2_R2.md)，其中第 12、13 节汇总了两次中断前后的结果。

---

## 二、目标与证明链

以下统一记

\[
X=N,\qquad H=\sqrt N,\qquad
L=\log N,\qquad L_2=\log L.
\]

记 \(O_*(N)\) 表示对每个固定 \(A>0\) 均为 \(O_A(NL^{-A})\)。

所有结果均针对每个充分大的偶数 \(N\)，没有对 \(N\) 取平均。

### 第 1 步【引用】原始目标的量词

定义

\[
T_q(y)=
\sum_{\substack{1\le n\le y\\q\mid N-n}}
\Lambda(n)\mu(N-n).
\]

需要证明存在固定 \(s>1/2\)，使

\[
\boxed{
\sum_{\substack{q\le N^s\\(q,N)=1}}
\max_{0\le y<N}
\left|T_q(y)-\frac{T_1(y)}{\varphi(q)}\right|
\ll_A NL^{-A}.
}
\tag{1}
\]

第一轮已经核读：

- [Huang–Li v2，第 4–5 页](https://arxiv.org/pdf/2005.03811)，原始猜想对所有单位剩余类取最大值，哥德巴赫应用只需对角类 \(a=N\)。
- [Moya 修补稿](https://zenodo.org/records/21939906)，特别是引理 4.1 和定义 5.1。所需的 \(\mu\log\) 版本可由最大截断版本分部求和取得。

### 第 2 步【已证】去掉中心项

取素数 \(p\ll L\)、\(p\nmid N\)。由于

\[
T_{p^2}(y)=0,
\]

式 (1) 控制 \(\max_y|T_1(y)|\)，损失至多固定次对数。

再利用

\[
\sum_{q\le Q}\frac1{\varphi(q)}\ll\log(2Q),
\]

原目标与下式的全对数幂族等价：

\[
\sum_{\substack{q\le N^s\\(q,N)=1}}
\max_{y<N}|T_q(y)|=O_*(N).
\tag{2}
\]

### 第 3 步【已证，第一轮】留下真正的 Type II 余项

取 \(U=V=N^{1/5}\)，定义

\[
B(n)=
\sum_{\substack{d\ell j=n\\d,\ell>N^{1/5}}}
\mu(d)\Lambda(\ell).
\]

第一轮得到

\[
\mathcal T_{\mathcal D}(\Lambda-B)
\ll_\epsilon
N^{0.9+\epsilon}
+N^{(1+s)/2+\epsilon},
\]

其中 \(\mathcal D\) 可以是允许范围内的任意模数子集。

因此剩下

\[
\boxed{
\sum_{\substack{q\le N^s\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{d\ell j+qk=N\\
d\ell j\le y\\d,\ell>N^{1/5}}}
\mu(d)\Lambda(\ell)\mu(qk)
\right|
=O_*(N).
}
\tag{3}
\]

本轮以下记 \(h=d\ell\)。

### 第 4 步【已证，本轮新增】严格归约到两侧粗糙数

置

\[
z_0=\exp(L/L_2).
\]

得到以下与原目标等价的估计：

\[
\boxed{
\sum_{\substack{q\le N^s\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{
d\ell j+qk=N\\
d\ell j\le y\\d,\ell>N^{1/5}\\
(d\ell j,N)=1\\
P^-(d\ell jk)>z_0}}
\mu(d)\Lambda(\ell)\mu(qk)
\right|
=O_*(N).
}
\tag{R14}
\]

等价性允许将水平指数缩小任意固定正量，只要仍然严格大于 \(1/2\)。

这里没有限制 \(q\) 的素因子。

证明的关键是对 \(k\) 的小素因子部分进行反演，将 \(k=vk_0\) 中的 \(v\) 移入模数 \(q'=qv\)。对 \(v>N^\delta\) 的长尾，Rankin 方法给出

\[
N\exp\left(
-\frac{\delta}{2}L_2\log L_2+O(L_2)
\right),
\]

足以吸收任意固定次除数矩和对数损失。源变量一侧另用第一轮短除数估计。

归约后有

\[
\Omega(d\ell jk)\le 2L_2.
\]

这一步将最终相关集中到了素因子数量很少的部分。

目前对 (R14) 证明的完整水平上界为

\[
\boxed{O_s(N\log L).}
\tag{R15}
\]

对单个 \(q\asymp Q\)、\(Q\ge N^b\)、固定 \(b>0\) 的倍区间，上界为

\[
O_{b,s}(NL^{-1}\log L).
\]

详情见 [F2_R2.md 第 8A 节](F2_R2.md)。

---

## 三、\(h>N^{0.515}\) 已处理的参数区域

### 3.1【已证】重新选择 Vaughan 截点

这是本轮扩大整段范围的主要结果。

设

\[
N^m\le q\le N^{1-m},
\qquad 0.437\le m\le 0.5.
\]

当 \(m=0.5\) 时理解为 \(q\asymp\sqrt N\)。

取充分小的固定 \(\delta>0\)，置

\[
v=m-\delta,\qquad
u=\frac{2-3.5v}{6}-\delta.
\]

可以将 \(\Lambda\) 或第一轮完整的 \(B\) 换成

\[
B_1(n)=
\sum_{\substack{d\ell j=n\\d>N^u,\ \ell>N^v}}
\mu(d)\Lambda(\ell).
\]

无额外筛选时替换误差具有固定幂节省；带 (R14) 的粗糙限制时误差为 \(O_*(N)\)。

于是只需保留

\[
\boxed{
h>N^{1/3+5m/12-17\delta/12}.
}
\tag{R19}
\]

取 \(\delta=0.0002\)，得到下表。下界均向下保守取整。

| 模数范围 | 新余项只需保留 |
|---|---:|
| \(N^{.437}\le q\le N^{.51}\) | \(h>N^{.5151}\) |
| \(N^{.456}\le q\le N^{.51}\) | \(h>N^{.5230}\) |
| \(N^{.485}\le q\le N^{.51}\) | \(h>N^{.5351}\) |
| \(N^{.49}\le q\le N^{.51}\) | \(h>N^{.5372}\) |
| \(N^{.499}\le q\le N^{.501}\) | \(h>N^{.5409}\) |
| \(q\asymp\sqrt N\) | \(h>N^{.5413}\) |

**范围说明：** 这里改变了两个 Vaughan 截点。结论是完整余项的等精度替换，不能据此断言原始固定截点下的每个被替换子块都分别有节省。

用户提供的 HLD 结果覆盖 \(N^{.456}\le q\le N^{.51}\)、\(h\le N^{.515}\)。本轮没有重新证明这部分，也未读取 HLD 文件。

### 3.2【已证】原始系数上直接取得固定幂节省的范围

对第一轮原系数，保留 \(d,\ell>N^{.2}\)。

若

\[
h\le N^\rho,
\qquad
\exists p_0\mid d,\quad
N^a\le p_0\le N^b,
\]

且满足

\[
\begin{aligned}
\rho-a&<m,\\
3.5\rho+2.5b&<2,\\
0.75\rho+0.25b&<m,\\
\rho+b&<1,
\end{aligned}
\tag{R20}
\]

则该部分在原逐模最大截断范数中有固定幂节省。

两个具体的新范围为：

| \(q\) 范围 | \(h\) 范围 | \(d\) 的一个除数所在范围 |
|---|---|---|
| \(N^{.456}\le q\le N^{.51}\) | \(N^{.515}<h\le N^{.522}\) | \([N^{.067},N^{.068}]\) |
| \(N^{.499}\le q\le N^{.501}\) | \(N^{.515}<h\le N^{.541}\) | \([N^{.0421},N^{.0424}]\) |

这两条直接适用于原始系数。

### 3.3【已证】上述参数范围的解析依据

经过互素反演、变量交换和端点分离，核心同余化为

\[
xy\equiv (N/a)\overline{c^2}\pmod{ep}.
\]

归一化色散误差主要由以下四项控制：

\[
N^\epsilon
\left[
\sqrt{\frac EW}
+\left(\frac EV\right)^{1/4}
+\left(\frac{E^{7/2}P^6}{(VW)^2}\right)^{1/4}
+\left(\frac{E^{3/4}P}{V}\right)^{1/2}
\right].
\tag{S6}
\]

其中 \(E,P,V,W\) 分别是 \(e,p,x,y\) 的尺度，另有已处理的主特征项。

在 (R19) 的选择下，决定性不等式是

\[
3.5v+6u=2-6\delta.
\]

它给出严格的固定幂余量。

具体证明使用两次 Cauchy、Poisson 求和、经典 Weil 界及 GRH 下的特征 Möbius 和估计，见 [F2_switch.md](F2_switch.md) 和 [F2_R2.md 第 11 节](F2_R2.md)。

---

## 四、真正平衡块的结果

本节重点处理

\[
d\ell j+qk=N,
\qquad q,d,\ell,k\approx\sqrt N.
\]

### 4.1【已证】具有足够多指定素因子的部分

取固定参数

\[
0<\kappa<\theta<1/2,\qquad
2\theta+3\kappa<1,\qquad C\ge2.
\]

定义

\[
w_1=L^\kappa,\quad
w_{i+1}=8Cw_i,
\]

以及素数区间

\[
\mathcal P_i=
\{p:e^{w_i}<p\le e^{Cw_i},\ p\nmid N\},
\qquad Cw_i\le L^\theta.
\]

记 \(\nu(v)\) 为含有 \(v\) 的素因子的上述区间个数。

证明了对每个 \(A>0\)，可以选固定整数 \(K=K(A)\)，使得在

\[
q\le N^{.6},\quad d,\ell>N^{.2},
\quad h>N^{.515}
\]

内，

\[
\boxed{
\max\{\nu(d),\nu(k),\nu(j)\}\ge K
}
\]

的部分具有任意对数幂节省。

这适用于原始 Type II 系数，允许每个模数独立选择截断点和对偶相位。

证明利用标记素数分解、有限维高次矩、反射行列式条件及随 \(N\) 变化的格点计数，见 [F2_R2.md 第 3–7 节](F2_R2.md) 和 [F2_balance.md 第 2–3 节](F2_balance.md)。

### 4.2【已证】完整五元倍区间的上界

对

\[
d\sim D,\quad\ell\sim P,\quad j\sim J,
\quad q\sim Q,\quad k\sim Y,
\]

在上述 \(q,h,d,\ell\) 范围内，得到：

| 条件 | 单个五元倍区间上界 |
|---|---:|
| 原始全部系数 | \(O_\epsilon(NL^{-1+\epsilon})\) |
| 原始全部系数，\(J\ge N^\eta\) | \(O_{\epsilon,\eta}(NL^{-3/2+\epsilon})\) |
| (R14) 粗糙限制 | \(NL^{-2+o(1)}\) |
| 粗糙限制，\(J\ge N^\eta\) | \(NL^{-3+o(1)}\) |

证明在存在较长自由变量时使用双曲线同余计数和筛法，在三个源变量都接近立方根时使用三重 Poisson 与相关和四次矩。

后者引用 [Fouvry–Kowalski–Michel，Corollary 3.4](https://arxiv.org/pdf/1405.2293) 的奇秩相关和结果，具体复合模数分解见 [F2_triple.md](F2_triple.md)。

这里是逐块上界。直接乘上所有倍区间的数量不足以得到全局目标。

### 4.3【已证】平衡块中八个展开项的四项已有节省

设

\[
N^{.499}\le q,k,d,\ell\le N^{.501},
\qquad j\le N^{.002}.
\]

取 \(T=N^{.010}\)，定义

\[
M_0(v)=-
\sum_{\substack{a\mid v\\a\le T}}(\mu*\mu)(a),
\qquad M_1=\mu-M_0,
\]

\[
L_0(v)=
(\log v)\sum_{\substack{a\mid v\\a\le T}}\mu(a),
\qquad L_1=\Lambda-L_0.
\]

简写

\[
D_i=M_i(d),\quad K_i=M_i(k),\quad L_i=L_i(\ell).
\]

外层保留

\[
\mu(q)1_{(q,k)=1}.
\]

八项展开中，以下四项已经分别取得节省：

\[
D_0L_0K_0,\quad D_0L_0K_1,
\quad D_0L_1K_0,\quad D_1L_0K_0.
\]

因此有

\[
\boxed{
\mu(d)\Lambda(\ell)\mu(k)
\simeq
D_1L_1K_1+
D_0L_1K_1+
D_1L_0K_1+
D_1L_1K_0.
}
\tag{L13}
\]

其中无筛版本误差为

\[
O(N^{1-1/3000000}),
\]

粗糙版本在 \(q,k\) 的指数范围内缩至 \([.499001,.500999]\) 后，误差为 \(O_*(N)\)。

对每个剩余项，至少两个变量的变权支撑满足

\[
P^+(v)<v/N^{.010}.
\]

这里须保留变权的符号。它不能解释为直接删除原和中含大素因子的所有整数。

#### 同侧短除数的更强结果

本轮最后将同侧两个短除数和的截点同时提高到

\[
\boxed{N^{.02899}}.
\]

具体地，设

\[
U(d)=\sum_{\substack{a\mid d\\a\le N^{.02899}}}u_a,
\qquad
V(\ell)=\sum_{\substack{b\mid\ell\\b\le N^{.02899}}}v_b,
\]

且

\[
|u_a|,|v_b|\le L^C\tau(\cdot)^C.
\]

则对 \(i=0,1\)，

\[
\sum_{\substack{q\in\mathcal Q\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{d\ell j+qk=N\\d\ell j\le y}}
U(d)V(\ell)(\log\ell)^i\mu(qk)
\right|
\ll_C N^{1-1/3000000}.
\tag{L11}
\]

其中保留了真实的 \(\mu(qk)\)。

截点提升后的最紧指数核算为

\[
3.5(.52999)+2.5(.05798)-2
+8(0.000002)
=-0.000069.
\]

跨侧估计目前仍统一使用 \(N^{.010}\) 的截点。

证明见 [F2_same.md](F2_same.md) 和 [F2_log.md 第 8、9、13 节](F2_log.md)。

---

## 五、平衡块的双高频归约

这是我认为本轮最值得继续研究的断点。

### 第 5 步【已证】同时删除两个 Möbius 权的低频及小分母邻域

对长度为 \(Z\) 的区间，取

\[
M_Z=\lceil4Z\rceil,\qquad
F_Z=\sqrt ZL^{-B}.
\]

保留频率集合

\[
\mathcal U_Z=
\left\{
u\bmod M_Z:
\begin{array}{l}
|u|_{M_Z}>ZL^{-B},\\[2mm]
\displaystyle
\left\|\frac u{M_Z}-\frac ar\right\|
>\frac{F_Z}{rM_Z}\\
\text{对所有 }(a,r)=1,\quad r\le F_Z
\end{array}
\right\}.
\]

记 \(P_Z\) 为该集合上的正交 Fourier 投影。

可以构造两个原像 \(g_D,g_Y\)，使原始 Möbius 向量满足

\[
\|f_Z-P_Zg_Z\|_2
\ll_J\sqrt ZL^{-J},
\tag{C26}
\]

其中 \(J\) 可以任意指定，再相应选择投影参数。

对粗糙目标，最后得到的一种简化构造为

\[
f_0(v)=\mu(v)1_{P^-(v)>z_0},
\qquad c=f_0*\mu,
\]

\[
g_Z(v)=1_I(v)
\left(f_0(v)+
\sum_{\substack{t\mid v\\t\le\sqrt ZL^{-D_*}}}c(t)\right).
\]

因为 \(c*1=f_0\)，所以

\[
g_Z(v)\ne0
\Longrightarrow
P^+(v)<2\sqrt ZL^{D_*}.
\]

在真正平衡区，两个向量的原像均可限于

\[
P^+(v)\le N^{1/4+o(1)}.
\]

**该支撑约束作用于 Fourier 投影之前的原像。**

证明包含 GRH 下的混合大筛、最大素因子分解、有理中心间距估计以及高频尾的二次范数估计。

### 第 6 步【已证】精确的平衡块双高频表示

先取 \(j=1\)，\(q,d,\ell,k\asymp H\)。

定义矩阵

\[
W_q(d,k)=
\mu(q)1_{(q,k)=1}
1_{1\le N-qk\le y_q}
\sum_{\substack{\ell\in I_\ell\\d\ell=N-qk}}
\Lambda(\ell).
\]

同时保留所需的区间及筛选条件。

每个绝对列和至多 \(L\)，因为

\[
\sum_{\ell\mid N-qk}\Lambda(\ell)=\log(N-qk).
\]

对每个非空行，有 \((d,q)=1\)，且

\[
\ell\equiv N\bar d\pmod q.
\]

由于 \(\ell,q\asymp H\)，每行只有 \(O(1)\) 个候选。因此

\[
\|W_q\|_{2\to2}\ll L.
\]

结合 (C26)，两个向量可以同时替换为高频投影。

记 \(G_D,G_Y\) 为两个原像的正号 Fourier 变换，\(\widehat W_q\) 为矩阵的双负号变换。

### 第 7 步【断点】真正的平衡块剩余相关

精确缺少

\[
\boxed{
\sum_{\substack{q\sim Q\\(q,N)=1}}
\frac1{M_DM_Y}
\left|
\sum_{\substack{u\in\mathcal U_D\\v\in\mathcal U_Y}}
G_D(u)G_Y(v)\widehat W_q(u,v)
\right|
\ll_A NL^{-A}.
}
\tag{C21}
\]

要求对任意独立选择的 \(y_q\) 一致成立。

本轮得到的上界为：

| 版本 | 已得上界 | 距目标的因子 |
|---|---:|---:|
| 原始平衡块 | \(NL^{-1+\epsilon}\) | \(L^{A-1+\epsilon}\) |
| 粗糙平衡块 | \(NL^{-2+o(1)}\) | \(L^{A-2+o(1)}\) |

这个断点已经同时排除了两条 Möbius 权的低频、小分母附近以及若干双高频相关区域。

详见 [F2_balance.md 第 7–9 节](F2_balance.md)。

---

## 六、进一步排除的双高频区域

### 6.1【已证】对角线和反对角线附近具有固定幂节省

在真正平衡块中选共同的素数 Fourier 周期 \(M\asymp H\)。

对固定 \(\delta>0\)，可以直接删除

\[
|u-v|_M\le H^{1/4-\delta},
\qquad
|u+v|_M\le H^{1/4-\delta}
\]

附近的频率。

证明结合单频高频界

\[
|G_Z(u)|\ll_\epsilon H^{3/4+\epsilon}
\]

和矩阵沿直线的 Parseval 估计。

核心算术事实是，若

\[
ad+bk=c,\qquad d\ell+qk=N,
\]

则

\[
d\mid bN-qc.
\]

除退化情形外，每条整数直线上的解数由除数函数控制。退化情形可以另外直接计数。

### 6.2【已证】任意有理斜率的窄频带

采用连续 Fourier 变量 \(\alpha,\beta\)。

对本原整数方向 \((a,b)\)，考虑

\[
b\alpha-a\beta\in I.
\]

在真正平衡块中，任意这类频带的总宽度若至多

\[
H^{-3/4-\delta},
\]

则可在逐频取绝对值后取得固定幂节省。

在全局长度不相等的盒中，这个结论可以推广到每盒总宽

\[
\max(D,Y)^{-3/4}N^{-\delta}.
\]

若 \(Q\gg N^{.437}\) 且两个方向分量均非零，还可以将最大值换成最小值。

### 6.3【已证，中断后新增】随 \(q,\ell\) 变化的共振带

这是恢复进度后继续计算得到的结果。

考虑乘子

\[
w_{q,\ell}(q\alpha-\ell\beta),
\qquad
\int_{\mathbb T}|w_{q,\ell}(x)|\,dx\le\eta.
\]

每对 \(q,\ell\) 均可独立选择乘子。

设其 Fourier 系数为 \(\gamma_{q,\ell}(t)\)。在平衡块中，高频积分满足

\[
\begin{aligned}
S_q(w)
={}&
\sum_{\ell,d,k}W_{q,\ell}(d,k)
\sum_{|t|\le C_*}
\gamma_{q,\ell}(t)\\
&\hspace{8mm}\cdot f_d(d-qt)f_k(k+\ell t)
+O_A(\eta HL^{-A}).
\end{aligned}
\tag{C29}
\]

关键是反射方程在变换

\[
(d,k)\mapsto(d-qt,k+\ell t)
\]

下保持不变。

把所有平移合并到同一矩阵后，其行列绝对和仍为 \(O(\eta L)\)。因此

\[
\boxed{\sum_q|S_q(w)|\ll\eta NL.}
\]

这允许删除宽度为任意充分小对数负幂的移动共振带。

同时得到一个重要限制。当 \(d\) 的区间直径小于最小的 \(q\)，且各带宽均为 \(\eta\) 时，只有 \(t=0\) 留下，故

\[
S_q(w)=\eta S_q(1)+O_A(\eta HL^{-A}).
\tag{C30}
\]

所以把该共振带压窄后再除以带宽，会重新得到原始局部相关。仅靠频带集中无法获得所缺的节省。

详见 [F2_balance.md 第 11–13 节](F2_balance.md)。

---

## 七、全局第一个未解决估计

上面的 (C21) 是局部平衡块断点。为了精确说明完整证明还缺什么，本轮另建立了全局等价版本。

### 第 8 步【已证】合并全部剩余参数盒

对 \(q<N^{.437}\)，保留

\[
d,\ell>N^{.2},
\qquad h>N^{.499}.
\]

对 \(q\ge N^{.437}\)，按照 (R19) 分段采用前述改进截点。

将余项分成不交的五元倍区间 \(\mathfrak b\)，保留 (R14) 的全部条件。设各盒矩阵为

\[
W_{\mathfrak b}(d,k)=
\sum_{\substack{q,\ell,j\\d\ell j+qk=N\\
d\ell j\le y_q\\\text{满足相应参数限制}}}
\varepsilon_q\mu(q)1_{(q,k)=1}\Lambda(\ell),
\]

其中 \(|\varepsilon_q|\le1\)。

在原和上先截去除数函数异常大的项，任意固定次矩保证合计误差为 \(O_*(N)\)。

随后可得矩阵算子范数

\[
\|W_{\mathfrak b}\|_{2\to2}
\ll \sqrt{PJQ}L^{O(1)}.
\]

由 (C26)，单盒替换误差为

\[
\ll\sqrt{DPJQY}L^{-B_3+O(1)}
\ll NL^{-B_3+O(1)}.
\]

因此全部盒均可同时完成双高频替换。

### 第 9 步【断点】全局等价的双高频相关估计

最终精确缺少

\[
\boxed{
\begin{aligned}
\sup_{\substack{|\varepsilon_q|\le1\\0\le y_q<N}}
\left|
\sum_{\mathfrak b}
\frac1{M_DM_Y}
\sum_{\substack{u\in\mathcal U_D\\v\in\mathcal U_Y}}
G_D(u)G_Y(v)
\widehat W_{\mathfrak b}(u,v)
\right|
\ll_{A,s} NL^{-A}.
\end{aligned}
}
\tag{C28}
\]

要求某个固定 \(1/2<s\le.51\)，每个固定 \(A>0\)，所有充分大偶数 \(N\)。

**同一模数在不同参数盒中必须共用同一组 \(\varepsilon_q,y_q\)。** 这一点使 (C28) 保持与原问题的双向等价性。

目前全局上界为

\[
O_s(N\log L).
\]

距离目标尚差

\[
\boxed{L^A\log L.}
\]

整个推导没有用单盒必要性替代全局必要性，也没有以平均 \(N\) 的结果代替逐个 \(N\) 的结论。

---

## 八、色散法具体卡在哪里

为了给下一轮留下可以直接继续计算的对象，本轮将一个典型高频段单独展开。

### 8.1【已证】无真实 Möbius 逆元系数时的谱节省

对同侧两个短除数项，色散后可再次使用无权 Poisson 求和，进而得到经典 Kloosterman 和。

在较大的素因子范围，使用 Kuznetsov 公式、Hecke 关系和谱大筛，控制素数因子长度至 \(N^{.251}\)。

最紧的谱指数之一为

\[
1.5(0.251)+\frac7{64}-\frac12
=-0.014125.
\]

计入各项标签和光滑化损失后，两类结算仍分别保留

\[
-0.004158,\qquad -0.008625
\]

的负指数余量。

这些负指数支撑了 (L11) 的同侧短除数结果。

### 8.2【断点】保留真实 Möbius 系数后的高频和

令

\[
E=\sqrt N,\qquad M\asymp N^{1/4},
\]

\(m_1,m_2\asymp M\) 为两个不同素数，均不整除 \(N\)。

第一次 Poisson 后产生形如

\[
\begin{aligned}
\mathcal I
={}&
\sum_{\substack{e_1,e_2\asymp E\\
(m_2e_1,m_1e_2)=1}}
\alpha_{e_1}\beta_{e_2}
\sum_{r\asymp M}\nu_r\\
&\quad\cdot
e\left(
\frac{N(m_1-m_2)r\overline{m_2e_1}}
{m_1e_2}
\right)
\end{aligned}
\tag{L15}
\]

的和。

在这里 \(\alpha,\beta\) 含真正的 Möbius 权。

若坚持固定每对 \(m_1,m_2\) 后分别估计，则对应光滑频段所希望的界为

\[
|\mathcal I|\ll_A NL^{-A}.
\]

### 8.3【已证】与已发表结果及本轮新上界的比较

直接应用 [Bettin–Chandee，Theorem 1](https://arxiv.org/pdf/1502.00769)，在上述尺度上得到

\[
|\mathcal I|
\ll_\epsilon N^{1.425+\epsilon}.
\]

直接计数为 \(O(N^{1.25})\)。

保留 \(\nu_r=\psi(r/M)\) 的固定光滑性后，对 \(r\) 作 Poisson，可以转化为

\[
m_2a-m_1b=N(m_1-m_2),
\]

其中

\[
a=e_1s,\qquad b=e_2t.
\]

两条仿射数列共享一个整数参数：

\[
a=a_0+m_1v,\qquad b=b_0+m_2v.
\]

由此得到本轮连续几次改进。

| 方法及权的要求 | 对 \(\mathcal I\) 的上界 |
|---|---:|
| Bettin–Chandee 直接代入 | \(N^{1.425+\epsilon}\) |
| 直接计数 | \(N^{1.25}\) |
| 光滑 Poisson，普通除数二次矩 | \(NL^3\) |
| 保留除数 \(e_i\asymp E\) 的位置 | \(NL\) |
| 两条系数均有 \(P^-(e_i)>z_0\) 支撑 | \(NL^{-1+o(1)}\) |
| 真实 Möbius 系数，可带多项式大小的互素限制 | \(N(\log L)^{O(1)}\) |
| 逐对方案希望达到 | \(NL^{-A}\) |

最后三项是本轮自行推导的局部估计。

其中 \(NL\) 和粗糙限制下的改进适用于

\[
2\le M\ll N^{1/4}L.
\]

真实 Möbius 版本适用于

\[
2\le M\le N^{1/3-\delta},
\]

此处 \(\delta>0\) 固定。

### 8.4【已证，中断后新增】真实 Möbius 版本的证明要点

对单位剩余类 \(a_*\bmod m\)，其中 \(m=m_i\)，定义

\[
D_l(n)=
\sum_{\substack{e\mid n,\ e\in I\\l\mid e\\(e,A_0)=1}}
\mu(e),
\qquad I\subset[cE,CE].
\]

证明了对 \(B\ge N\)，

\[
\boxed{
\sum_{\substack{n\le B\\n\equiv a_*\bmod m}}
|D_l(n)|^2
\ll
\frac{B}{ml}(\log L)^{O(1)}.
}
\tag{L27}
\]

证明分两部分。

**主特征。** 展开平方，用

\[
(e,f)=\sum_{r\mid e,f}\varphi(r)
\]

将公倍数主项归约为

\[
\sum_{\substack{l\mid a\\a\le CE}}
a\left|
\sum_{\substack{e\in I\\a\mid e\\(e,A_0)=1}}
\frac{\mu(e)}e
\right|^2.
\]

保留 Möbius 符号，对局部 Euler 因子展开，再用第一轮 GRH 下的 Möbius 部分和估计。

**非主特征。** 写

\[
e=gu,\qquad f=gv,\qquad n=guvw.
\]

保留 \(u,v\) 上的 Möbius 权，以互素反演及 GRH 控制两个矩形和。自由变量 \(w\) 用完整 Gauss 和及分部求和，得到非主部分

\[
\ll_\epsilon\frac{N^\epsilon E\sqrt m}{l}.
\]

当 \(m\le N^{1/3-\delta}\) 时，该项具有固定幂余量。

回到两条仿射直线，对 \((e_1,e_2)=1\) 反演。共同除数 \(l\) 自动满足

\[
l\mid N(m_1-m_2).
\]

所以

\[
\sum_{l\mid N(m_1-m_2)}\frac1l
\ll\log L.
\]

最后一次 Cauchy 和 (L27) 给出

\[
\boxed{
|\mathcal I|\ll N(\log L)^{O(1)}.
}
\tag{L26}
\]

**仍然丢失的正是两条仿射数列之间的联合符号相关。**

最后一次 Cauchy 分别控制两边的二次矩，没有产生目标所需的任意对数幂节省。

对该固定光滑段、固定素数对的纯 Möbius 版本，尚差

\[
L^{A+o(1)}.
\]

逐对方案是一个充分方向。保留 \(m_1,m_2\) 的平均和符号仍有可能绕过这一要求。

详细证明见 [F2_log.md 第 10、14、15 节](F2_log.md)。

---

## 九、已经证实的绝对值处理障碍

### 【已证】粗糙平衡块的绝对计数无法继续任意省对数

可以构造无穷多个偶数 \(N\)，在

\[
j=1,\qquad d,\ell,q,k\asymp\sqrt N
\]

内，取 \(d,\ell,k\) 为素数，\(q\) 为适当的奇平方自由整数。

此时对固定 \(q\)，所有非零项具有相同符号。通过先计数四元组，再按

\[
N=d\ell+qk
\]

分组，可以得到某些 \(N\) 上该子集的绝对贡献

\[
\gg N/L^2.
\]

因此，粗糙平衡块目前 \(NL^{-2+o(1)}\) 的绝对计数指数已经达到相应尺度。

这项下界只反驳将该同号子集先取绝对值的处理方式，没有反驳完整带符号和的消去。

它也解释了为什么继续增加粗糙筛条件，无法独自完成证明。

---

## 十、与第一轮相比，新增了什么

| 研究环节 | 第一轮 | 第二轮 |
|---|---|---|
| Vaughan 分解 | 留下完整 Type II 余项 | 平方根附近改进至只留 \(h>N^{.5413}\) 的新余项 |
| 原始 Type II 子块 | 短除数部分有节省 | 新增 (R20) 所列超过 \(N^{.515}\) 的直接幂省范围 |
| 反射侧 Möbius 分解 | 主要使用 GRH 特征和 | 新增标记素数分解、三变量部分消去及粗糙等价式 |
| 真平衡块 | 未完成专门处理 | 八项中的四项分别取得节省 |
| 同侧两个短除数 | 未取得所需估计 | 两截点提升至 \(N^{.02899}\)，保留真实 \(\mu(qk)\) |
| 双高频 | 未建立完整等价式 | 建立局部 (C21) 与全局 (C28) |
| 高频相关 | 未定位到具体移动频带 | 删除若干直线及窄带，证明 (C29)–(C30) |
| 典型逆元和 | 尚无针对性比较 | 真 Möbius 权下推进至 \(N(\log\log N)^{O(1)}\) |
| 绝对值障碍 | 已知平方模数约束 | 增加平衡块 \(N/L^2\) 的同号子集下界 |
| 最终目标 | 未闭合 | 仍未闭合，断点和参数范围更精确 |

---

## 十一、引用、核验及适用边界

以下为本轮推导使用的主要已发表解析输入，具体公式、归一化和权的条件已分别记入各证明稿。

| 来源 | 使用内容 |
|---|---|
| [He–Huang，Lemma 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740) | GRH 下 \(1/L(s,\chi)\) 的界 |
| [Maynard III，Lemma 10.4](https://arxiv.org/pdf/2006.08250) | 任意正整数模数的经典 Weil 界 |
| [Bettin–Chandee，Theorem 1](https://arxiv.org/pdf/1502.00769) | 三线性 Kloosterman 分数和 |
| [Fouvry–Kowalski–Michel，Corollary 3.4](https://arxiv.org/pdf/1405.2293) | 奇秩相关和四次矩 |
| [Assing–Blomer–Li](https://arxiv.org/pdf/2005.13915) | Hecke 关系、谱系数处理及单点频段 |
| [Blomer–Harcos–Michel，Lemma 2.1](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/BHM.pdf) | Bessel 变换估计 |
| [Drappeau，Lemma 4.5、Proposition 4.7](https://arxiv.org/pdf/1504.05549) | Kuznetsov 公式和谱大筛 |
| [Pascadi，Lemma B、Theorem C](https://arxiv.org/pdf/2404.04239) | 尖点对应及例外谱指数 |

另外查阅了 [Hughes](https://arxiv.org/pdf/2612.15815) 的标记素数和张量矩方法，以及 [Aquila](https://hexagonmath.org/pdf/2612.00985v1) 的反射行列式构造。相关预印本的条件性结论未作为允许的黑箱输入使用。需要的有限维估计和随 \(N\) 变化的算术计数在本稿中另行推导。

来源边界如下。

- 第一轮已核读 Huang–Li 的 arXiv v2 和 Moya 的 Zenodo PDF。
- 未逐篇核对出版社最终排版版本。
- 未打开 Kim–Sarnak 原始论文，使用的 \(7/64\) 指数依据上表已核读文献中的相应陈述。
- 未读取 HLD 或其他路线的工作文件。HLD 的覆盖范围及独立核验状态来自用户提供的信息。
- 本轮自行推导的结果尚未进行外部同行核验或形式化证明。文中“已证”表示本稿提供了相应数学推导。

### 有限计算检查

最终运行 `F2_R2_checks.py` 返回 `OK`。

| 检查内容 | 通过次数 |
|---|---:|
| 粗糙分解和反演 | 3,030,439 |
| Poisson 及公因子恒等式 | 18,714 |
| 低导子周期平均 | 2,477 |
| 相容逆元 CRT | 2,266 |
| 双 Fourier 反演 | 43 |
| 直线投影 | 258 |
| 移动共振平移 | 215 |
| 倍区间除数对分解 | 21,255 |
| 带符号二次矩主项 | 456 |
| 局部 Euler 反演 | 10,240 |
| 精确分数指数核算 | 14 |

这些检查用于排除有限恒等式和指数核算错误，不能证明尚缺的渐近抵消。

---

## 十二、创建的全部文件

全部文件均在用户指定的 `wsHLF2` 工作目录内。本轮共十个文件，加上第一轮保留的两个文件，共十二个。

| 文件 | 内容 |
|---|---|
| [F2_R2.md](F2_R2.md) | 第二轮主稿、粗糙等价式、参数范围及最终汇总 |
| [F2_typeII.md](F2_typeII.md) | 原始 Type II 余项的色散推导 |
| [F2_BC.md](F2_BC.md) | Bettin–Chandee 逆元分数和及指数计算 |
| [F2_balance.md](F2_balance.md) | 平衡块、双高频断点、移动共振带和全局等价式 |
| [F2_triple.md](F2_triple.md) | 三个变量接近立方根时的处理 |
| [F2_switch.md](F2_switch.md) | 变量交换、双重完成与 (S6) |
| [F2_arcs.md](F2_arcs.md) | 连续圆法、导子分解和混合大筛 |
| [F2_log.md](F2_log.md) | 对数节省、改进截点、真实 Möbius 高频二次矩 |
| [F2_same.md](F2_same.md) | 同侧短除数项的色散和谱估计 |
| [F2_R2_checks.py](F2_R2_checks.py) | 第二轮有限恒等式及指数检查 |
| [F2_proof.md](F2_proof.md) | 第一轮完整证明记录 |
| [F2_checks.py](F2_checks.py) | 第一轮检查程序 |

---

## 十三、最终判断

**本轮没有完成 Huang–Li 扭曲分布估计，也没有得到二元哥德巴赫的完整证明。**

目前可以明确区分三个层次的剩余问题：

1. **全局等价断点 (C28)**，现有上界 \(O(N\log\log N)\)，要求 \(O_A(N\log^{-A}N)\)。
2. **真平衡块断点 (C21)**，粗糙单块目前达到 \(N\log^{-2+o(1)}N\)，仍须证明联合符号抵消。
3. **色散逐对方案的典型高频断点 (L15)**，真实 Möbius 系数下达到 \(N(\log\log N)^{O(1)}\)，最后一次 Cauchy 丢掉了两条仿射直线间的相关。

如果由其他研究者接手核验，我建议优先检查 **[F2_balance.md 第 10–11 节](F2_balance.md)** 和 **[F2_log.md 第 14–15 节](F2_log.md)**。前者给出完整目标的精确剩余形式，后者给出本轮最后取得的、直接涉及真实 Möbius 高频系数的估计。