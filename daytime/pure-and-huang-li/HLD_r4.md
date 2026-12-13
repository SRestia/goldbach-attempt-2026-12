# Ji-Lab 路线 D 第四轮报告

**研究对象为第三轮式 (125) 的远距离相关。**

## 一、结论

**尚未闭合，但取得了对整个指定平衡块的有符号对数幂节省。**

记
\[
M=\sqrt N,\qquad L=\log N,
\]
以 \(\mathcal R_A\) 表示第三轮式 (125) 扣除四类近对角后的相关和，近对角宽度仍取
\[
D_*=\frac{M}{L^{A+10}}.
\]

本轮在允许的 Dirichlet GRH 下得到

\[
\boxed{
|\mathcal R_A|
\ll_A M^3
\left(
L^{-A}+L^{-2}\exp(C\sqrt{\log L})
\right).
}
\tag{188}
\]

其中 \(C\) 为固定常数。

因此，对于每个固定的 \(A<2\)，已经达到要求的
\[
\mathcal R_A\ll_A M^3L^{-A}.
\]

对于 \(A\ge2\)，还没有完成。

最重要的新进展是，将任意负对数幂精度下的全部困难归约到一个更小的、仍然保留真实 Möbius 符号的支撑上，并对这个剩余支撑证明了相应的绝对量上下界。

本轮始终保留每个给定的充分大偶数 \(N\)，保留逐模移动截点和任意模数对偶权。没有通过对 \(N\) 平均、排除一部分目标或指定外部 \(\mu(q)\) 符号来取得上述结果。

完整推导已写入[第四轮主稿](./route_D_r4.md)，编号从 (145) 至 (200)，另有三份证明附录。

---

## 二、与第三轮相比新增了什么

| 内容 | 第三轮 | 第四轮 |
|---|---|---|
| 四类近对角 | 已控制 | 保留原结论并统一接口 |
| 剩余远距离相关 | 式 (125) 未解决 | 整体取得 \(L^{-2+o(1)}\) 节省 |
| 符号的利用 | 单边估计、局部频率删减 | 共同商色散、行列式格与随机直线算子 |
| Möbius 再分解 | 已有部分短因子归约 | 两份 Möbius 和一份 \(\Lambda\) 同时分解，余下四项 |
| 整个长变量的频率分析 | 尚未分离 | 可去掉分母小于 \(M^{1/2-\delta}\) 的相应主弧 |
| 绝对值障碍 | 原支撑上具有主量级 | 缩小后的支撑仍有精确对数尺度障碍 |
| 两份解之间的差 | 已去掉三个物理近对角 | 证明三个差的联合整除分布公式 |
| 与已知相关问题的关系 | 未完全明确 | 精确等价于带双重窗口的反射二点相关 |
| 一般性推理的边界 | 已有局部检查 | 构造同一实符号序列，检验单变量 GRH 型界及无权相关输入 |

下面依次给出证明链。

---

## 三、第11步与第12步的四处接口

**【已证】**

统一取
\[
\eta=0.02,\qquad K=2^\nu,\qquad
k\in[K,2K),
\]
以及
\[
P=4K,\quad
w\in C_c^\infty((1/2,3)),\quad
w|_{[1,2]}=1.
\]

定义

\[
A_{q,K}(a)=
\sum_{u\ge1}\mu(u)1_{(u,qN)=1}
w(u/K)e(-au/P),
\]

\[
I_{q,K}(y)=
\{k\in[K,2K)\cap\mathbb Z:1\le N-qk\le y\},
\]

\[
B_{q,K,y}(a)=
\sum_{k\in I_{q,K}(y)}e(ak/P)
\sum_{\substack{h\mid N-qk\\
h>N^{0.4995}\\
(h,N)=1,\ \mathcal B(q,k,h)}}b_h .
\tag{145}
\]

其中 \(b_h,\mathcal B\) 沿用第二轮的原定义。

四处接口已统一如下。

1. \(K<N^{0.02}\) 的所有频率，包括非零频，按第二轮 §8.1 吸收，总量为 \(O(N^{0.53+o(1)})\)。
2. 频率代表元统一取半开区间
   \[
   -2K<a\le2K.
   \]
3. 低频取 \(|a|\le KN^{-0.02}\)，高频取严格互补的 \(|a|>KN^{-0.02}\)。
4. \(P,w,A,B\) 及 \(k\) 的半开区间均已按同一定义书写。

较大 \(K\) 的低频合计仍为

\[
O(N^{0.99+o(1)}).
\]

第三轮使用的整段插值版本则通过同一个整数和与上述版本比较。两套频率投影之间的差额，在平方求和后为

\[
O(M^3N^{-0.01+o(1)}).
\]

不需要假设两套频率逐项对应。

---

## 四、恢复远距离相关的整数形式

### 第1步　完整正交与移动截点【已证】

记

\[
I=[3M/4,4M/5],
\]

\[
\mathcal Q=
\{q\in I\cap\mathbb Z:
\mu^2(q)=1,\ (q,N)=1\}.
\]

定义
\[
F_q(y)=
\sum_{\substack{qk+d\ell=N\\
d,\ell\in I,\ d\ell\le y\\
(d\ell,N)=1,\ (k,qN)=1}}
\mu(k)\mu(d)\Lambda(\ell).
\tag{146}
\]

这里自动有
\[
0.45M\le k<0.584M.
\]

第三轮式 (125) 与本轮的接口比较给出

\[
\boxed{
\mathcal R_A=
\sum_{q\in\mathcal Q}|F_q(y_q)|^2+
O_A(M^3L^{-A}).
}
\tag{147}
\]

这对于任意逐模截点 \(y_q<N\) 一致成立。

后续算术分解全部在完整正交之后实施，最后再经 (147) 返回指定的远距离相关。这样避免在已经截去一部分 Kloosterman 频率的单项中错误地施加整数条件 \(q\mid N-d\ell\)。

由于逐模
\[
\max_y|F_q(y)|\ll M,
\]
所求任意负对数幂估计也等价于

\[
\sup_{\substack{|\beta_q|\le1\\y_q<N}}
\left|\sum_q\beta_qF_q(y_q)\right|
\ll_A NL^{-A}.
\tag{148}
\]

此处允许完全任意的 \(\beta_q\)。

---

## 五、主要新结果：有符号的共同商色散

### 第2步　抽取多组素因子【已证】

先固定
\[
0<\alpha<\beta<\frac12.
\]

把
\[
\exp(L^\alpha)<p\lesssim\exp(L^\beta)
\]
内不除 \(N\) 的素数分为区段

\[
\mathcal P_j=
\{p:e^{\lambda_j}<p\le e^{2\lambda_j},\ p\nmid N\},
\qquad
\lambda_j=2^jL^\alpha.
\]

记 \(H_t(v)\) 表示 \(v\) 的素因子命中了至少 \(3t\) 个不同区段，令
\[
E_t(v)=1-H_t(v).
\]

对命中足够多区段的 \(v\)，在最先命中的 \(3t\) 带中每隔三带选择一个活动带，写

\[
v=aw,\qquad a=p_1\cdots p_t.
\]

通过精确的素因子计数恒等式，

\[
\mu(v)1_{\rm 模式}(v)
=(-1)^t\sum_{aw=v}
\frac{\mu(w)P(w)}
{\prod_{i=1}^t(1+\omega_i(w))}.
\tag{165}
\]

平方因子导致的修正利用固定阶除数矩吸收，可达到任意负对数精度。

这一分解有两个关键用途。

- \(H_t(k)=1\) 时，写 \(k=aw\)，将 \(qw\) 合并为共同商。
- \(E_t(k)H_t(d)=1\) 时，写 \(d=aw\)，将 \(\ell w\) 合并为共同商。

两种情形都可保留原模数上的任意复权。

### 第3步　共同商二阶估计【已证，核心新推导】

设 \(\mathscr A\) 是从 \(t\) 个相互分离的活动素数带中各取一个素数所形成的乘积集合。

在主稿 §3 所列的长度、粗糙性、互素条件以及主弧特征和条件 (151) 下，证明了

\[
\boxed{
\sum_{x\ge1}
\left|
\sum_{\substack{a\in\mathscr A,\ m,n\\
ax+mn=N}}
\eta_Y(a)\alpha_m\gamma_n
\right|^2
\ll_E NYL^{-E}.
}
\tag{152}
\]

这里 \(m,n=M N^{o(1)}\)，\(mn\asymp N\)，\(a\asymp Y=N^{o(1)}\)。对于每个固定精度 \(E\)，可选择足够大的固定带数 \(t\)。

特别地，若共同商上的任意权 \(c_x\) 满足

\[
\sum_x|c_x|^2\ll (N/Y)L^{C'},
\]

则 Cauchy 给出

\[
\sum_x c_x
\sum_{ax+mn=N}\eta_Y(a)\alpha_m\gamma_n
\ll N L^{(C'-E)/2}.
\]

这一点使得原来的任意 \(\beta_q\) 可以完整保留。

#### 3.1 行列式关系

展开共同商的平方，两份解满足

\[
ax+mn=N,\qquad bx+rs=N.
\]

消去 \(x\) 得

\[
\boxed{bmn-ars=N(b-a).}
\tag{150}
\]

先处理 \(a,b\) 的共同素因子，再保留

\[
N\mid bmn-ars
\]

作圆法频率分割。

这条整除条件在整个次弧分析中都不能丢失。

#### 3.2 主弧的符号抵消【已证，GRH】

对主弧展开模 \(hN\) 的加性特征，再对单位群使用乘法 Parseval。

活动素数上的非主特征由 GRH 下的素数特征和估计控制。余下的主特征方向由真正的 Möbius 系数控制。

具体使用

\[
\sum_{\substack{u\le W\\(u,E')=1}}
\mu(u)\chi(u)u^{iv}
\ll (1+\sqrt W)N^{o(1)}.
\tag{166}
\]

这里 \(W,E'\)、特征实际模数和高度均限制在 \(N^{O(1)}\) 内。

倒 \(L\) 函数输入已核对 [He–Huang，Lemma 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740?download.pdf=#page=4)。

这一部分明确使用了 Möbius 符号。若将其全部替换成绝对值，主特征分支不能被上述论证消去。

#### 3.3 次弧的行列式格【已证】

向两个向量同时引入辅助素数乘积 \(d_0\)，构造

\[
v=(bd_0m,s)^t,\qquad
v'=(ad_0r,n)^t.
\]

其行列式为

\[
\det(v,v')=d_0(bmn-ars).
\]

两个向量属于同一张格

\[
\mathcal L_\nu=
\{(x,y)\in\mathbb Z^2:
y\equiv\nu x\bmod N\}.
\]

本轮直接证明了格原始点及辅助素数直线的联合分布。

对于所需的 \(W=N^{o(1)}\)，指定每个 \(p\mid W\) 上的一条射影直线后，归一化分布的主项为

\[
\frac{|I_1||I_2||I_3|}{\zeta(2)}
\prod_{p\mid W}\frac1{p+1},
\]

误差为

\[
O(N^{-1/4+o(1)}).
\tag{160}
\]

这里使用了普通整数的无权格点计数和完整 Kloosterman 和的 Weil 界，后者采用 [Maynard III，Lemma 10.4](https://arxiv.org/html/2006.08250v1#S10) 所列形式。

特别核对了基点首坐标与 \(N\) 不互素的情况。遗漏这些格原始点会改变联合分布。

#### 3.4 随机直线算子的高阶矩【已证】

这是本轮最长的一段证明，完整内容见[算子附录](./route_D_r4_graph.md)。

取

\[
J=\lfloor L^\iota\rfloor,\qquad
R=\lceil\sqrt L\rceil,\qquad
0<\iota<1/2-\beta.
\]

每条辅助素数直线上的函数空间精确分解为常数部分和均值零部分。

同一个素数离开活动列表后再次出现时，其原来的直线信息仍然保留。附录 (G6)–(G13) 给出了精确的算子表示和正交投影恒等式。

随后分两种边处理。

- 两端没有额外直线依赖时，用平衡格基及次弧傅里叶矩阵估计。
- 至少一端带额外直线依赖时，用直线分离条件和加权 Schur 估计。

最终得到

\[
\|\mathsf E_0\|
\ll_t
L^{\beta-A_0}
+L^{1-\iota t/2}
+O_B(L^{-B}).
\]

取 \(A_0,t\) 足够大，即有

\[
\mathfrak M_R\ll L^{-2RE_0}
\tag{164}
\]

对任意预先指定的固定 \(E_0\) 成立。

结合实际格到随机直线模型的转移公式 (163)，证明共同商估计 (152)。

这一方法的区段、辅助素数和行列式格思路参考了实际打开的 [Lichtman 预印本 §§6–11](https://arxiv.org/pdf/2611.28392) 和 [Li–Liu–Luo–Song 预印本附录 B](https://hexagonmath.org/pdf/2612.01196v1)。本稿给出了所用算子估计及转移的推导，没有把这两份预印本的主定理作为额外假设。

---

## 六、任意负对数幂能够吸收的部分

### 第4步　将共同商估计应用于真实符号【已证】

定义

\[
F_q^{00}(y)=
\sum_{\substack{qk+d\ell=N\\
d,\ell\in I,\ d\ell\le y\\
(d\ell,N)=1,\ (k,qN)=1}}
E_t(k)E_t(d)\mu(k)\mu(d)\Lambda(\ell).
\]

由上述两种素因子抽取和共同商估计，对任意 \(A\)，选择相应的 \(t=t(A)\)，有

\[
\boxed{
\sum_q\max_{y<N}
|F_q(y)-F_q^{00}(y)|
\ll_A NL^{-A}.
}
\tag{168}
\]

从而

\[
\boxed{
\mathcal R_A=
\sum_q|F_q^{00}(y_q)|^2
+O_A(M^3L^{-A}).
}
\tag{169}
\]

这是对原相关的有符号约化。

在两份解中，只要四个位置
\[
k_1,\ k_2,\ d_1,\ d_2
\]
有一个满足相应的高命中条件，其引起的全部交叉项均已在总和意义下吸收。

尚须研究的是四个位置都缺少足够多分离素因子的情形。

### 第5步　剩余支撑的逐模计数【已证】

记
\[
\sigma=\beta-\alpha.
\]

对每个 \(q\in\mathcal Q\)，证明

\[
\max_y |F_q^{00}(y)|
\ll M L^{-2\sigma+o(1)}.
\tag{170}
\]

证明可用双重 Brun 筛与第三轮逆元素数和 (132)。

本轮另给了一条独立上界证明。利用普通 Weil 界得到 \(d,\ell\) 的小模数联合等分布，再同时筛 \(d,k,\ell\) 三个变量，也可取得所需上界。

由此先得

\[
\sum_q\max_y|F_q(y)|
\ll_\epsilon NL^{-1+\epsilon},
\]

\[
\sum_q\max_y|F_q(y)|^2
\ll_\epsilon M^3L^{-2+\epsilon}.
\tag{171}
\]

这些界适用于全部指定平衡块。

### 第6步　进一步压低 \(\epsilon\) 损失【已证】

主稿 §13 改用随素因子尺度变化的活动带数。

设
\[
s=\log L,\quad
B_c=\left\lfloor\log_2\frac{\sqrt L}{s^4}\right\rfloor,
\qquad
r_c=\lceil\sqrt s\rceil.
\]

在 \(\lambda_j=2^js^4\) 的素数带中，反向编号
\[
r=B_c-1-j.
\]

把 \(r\ge r_c\) 的部分按
\[
u\le r<2u,\qquad u=2^ir_c
\]
分组。每组选取

\[
t_u=\left\lceil C_*s/u\right\rceil,\qquad
J_u=\lfloor 2^{u/3}\rfloor.
\]

若某一组命中至少 \(3t_u\) 带，记为 \(H^\dagger(v)=1\)，否则令
\[
E^\dagger(v)=1-H^\dagger(v)=1.
\]

令 \(F_q^\dagger\) 表示乘入 \(E^\dagger(k)E^\dagger(d)\) 后的原和。

逐项检查随 \(N\) 增长的带数、辅助素数数目、高阶矩路径数以及算子常数后得到

\[
\sum_q\max_y|F_q-F_q^\dagger|
\ll_B NL^{-B},
\]

\[
\max_y|F_q^\dagger|
\ll_B ML^{-1}e^{C_B\sqrt{\log L}}.
\tag{187}
\]

于是得到本轮最强整体界 (188)。

---

## 七、进一步 Vaughan 分解的结果

这是针对用户建议方向 (a) 的独立推进。

完整证明分别见 [Type I 附录](./route_D_r4_typeI.md) 和[扩大范围补充](./route_D_r4_extension.md)。

### 第7步　同时分解两份 Möbius 和一份 \(\Lambda\)【已证】

取

\[
U=\exp((\log L)^3).
\]

在目前三个长变量上，恒有

\[
\mu=\mathcal M_1+\mathcal M_2,
\]

其中

\[
\mathcal M_1=-1*\mu_{\le U}*\mu_{\le U},
\qquad
\mathcal M_2=1*\mu_{>U}*\mu_{>U}.
\]

同样，

\[
\Lambda=\mathcal L_1+\mathcal L_2,
\]

\[
\mathcal L_1=
\mu_{\le U}*\log-
1*\mu_{\le U}*\Lambda_{\le U},
\]

\[
\mathcal L_2=1*\mu_{>U}*\Lambda_{>U}.
\tag{A2}
\]

分别以 \(K_i,D_i\) 表示 \(\mathcal M_i\) 作用在 \(k,d\) 上。

### 第8步　能够吸收的 Type I 部分【已证及引用】

**两侧同时有自由变量。**

对两个自由变量作 Poisson，零频利用短 Möbius 系数的调和和抵消。

非零频出现

\[
e(\nu N\bar h_2/h_1).
\]

使用 [Bettin–Chandee，Theorem 1](https://arxiv.org/pdf/1502.00769#page=2) 的双线性特例。

在两个长度均为 \(N^{1/2+o(1)}\) 时，该界给出

\[
N^{0.975+o(1)}
\left(1+\frac{|\vartheta|}{XY}\right)^{1/2}.
\]

计入当前非零频范围和短参数，合计

\[
O(N^{0.978+o(1)}).
\]

**只有一侧自由，但另一侧可抽取素因子。**

将标出的素数 \(p\) 与另一长变量合并，使两个尺度变为约

\[
Mp,\qquad M/p.
\]

这时使用非平衡色散。主投影需要恢复正确的

\[
\frac{1_{(bw,h)=1}}{\varphi(h)}
\]

后再对两份短 Möbius 系数求和。该部分在附录 (X10)–(X13) 完成。

**自由变量在 \(k\) 一侧，模数 \(q\) 本身另有可用因子。**

固定幂范围使用 [Maynard III，Proposition 5.3](https://arxiv.org/html/2006.08250v1#S5)。

当前代入满足

\[
\log_N(Q_1^7 Q_2^{12})
\le3.995+o(1)<4-10^{-4}.
\]

更小的素因子范围使用第二次 Cauchy 与 CRT 完整化，得到补充附录 (X19) 的相位。

这一步允许任意不可分解的 \(\beta_{pw}\)。

反过来，自由变量在 \(d\) 一侧时，\(q\) 已进入待分布的卷积，原来的 \(q\) 因子论证不能直接照搬。这个不对称性在最终余项中保留下来。

### 第9步　最终剩余四项【已证的归约】

取

\[
Y_0=e^{(\log L)^4},\qquad
Z_*=N^{1/(\log L)^3},\qquad
Z_+=N^{0.001}.
\]

以 \(G_i(v)\) 表示 \(v\) 有一个不除 \(N\) 的素因子位于 \((Y_0,Z_i]\)。

令 \(\mathcal Q_0\) 表示未命中 \(G_+\)，且没有落在
\([N^{0.001},N^{0.099}]\)
内的除数的 \(q\)。

以 \(T_q(X,Y,W;\mathcal D)\) 表示在 (146) 中保留 \(E_t(k)E_t(d)\)，把三支权依次换成 \(X,Y,W\)，并施加条件 \(\mathcal D\)。

则最终可写成

\[
\begin{aligned}
A_q^{(1)}
&=T_q(K_2,D_2,\mathcal L_2;
G_*(k)\lor G_*(d)),\\
A_q^{(2)}
&=T_q(K_2,D_2,\Lambda;
\neg G_*(k),\neg G_*(d)),\\
A_q^{(3)}
&=1_{\mathcal Q_0}(q)
T_q(K_1,\mu,\Lambda;\neg G_+(d)),\\
A_q^{(4)}
&=T_q(\mu,D_1,\Lambda;\neg G_+(k)).
\end{aligned}
\]

设
\[
Z_q'=\sum_{i=1}^4A_q^{(i)}.
\]

有

\[
\boxed{
\mathcal R_A=
\sum_q|Z_q'(y_q)|^2+O_A(M^3L^{-A}).
}
\tag{181}
\]

后三项分别已取得如下二阶上界。

| 项 | \(\sum_q\max_y|A_q^{(i)}(y)|^2\) |
|---|---:|
| 第二项 | \(M^3L^{-4+o(1)}\) |
| 第三项 | \(M^3L^{-3-2\sigma+o(1)}\) |
| 第四项 | \(M^3L^{-2-2\sigma+o(1)}\) |

对于固定 \(A<3\)，可选择 \(\sigma\) 使后三项满足相应精度。此时在平方根范数意义下只需继续攻击第一项。

对于任意 \(A\)，仍须控制四项组成的同一个平方，不能直接删去后三项。

---

## 八、同时利用两份真实长 Möbius 变量

### 第10步　将两份 \(k\) 直接放入行列式【已证】

这一部分独立于前面的辅助素数算子。

令

\[
a=k_1,\quad b=k_2,\qquad
v=N-d_1\ell_1,\quad w=N-d_2\ell_2.
\]

两份解具有共同模数 \(q\) 的必要关系为

\[
bv-aw=0.
\]

但仅有这个等式不能保证共同商是整数。

记 \(g=(a,b)\)，引入

\[
\mathcal C_*=
\sum_{\substack{r\le\sqrt M,\ e\mid a,\ e'\mid b\\
g[r^2,e,e']\mid(v,w)}}
\mu(r)\mu(e)\mu(e').
\]

令

\[
f(a)=1_{a\in[0.44M,0.59M],\ (a,N)=1}\mu(a)
\]

以及

\[
G_y(v)=
1_{(v,N)=1,\ v\ge N-y}
\sum_{\substack{d,\ell\in I\\d\ell=N-v}}
\mu(d)\Lambda(\ell).
\]

以 \(W(v/a)\) 施加整数模数所在区间，定义

\[
\begin{aligned}
\Psi_y(\theta)=
\sum_{a,b,v,w}
&f(a)f(b)G_y(v)G_y(w)W(v/a)\mathcal C_*\\
&{}\times1_{N\mid bv-aw}
e\left(\theta\frac{bv-aw}{N}\right).
\end{aligned}
\tag{174}
\]

则精确有

\[
\boxed{
\int_{\mathbb T}\Psi_y(\theta)\,d\theta
=\sum_{q\in\mathcal Q}|F_q(y)|^2.
}
\tag{175}
\]

共同截点版本和逐模独立截点版本在任意负对数精度下等价，证明使用宽度 \(N/L^{A+5}\) 的网格和逐模短区间上界，见 (172)。

### 第11步　长变量的主弧估计【已证，GRH】

定义

\[
\mathcal A(H)=
\bigcup_{\substack{h\le H\\(j,h)=1}}
\left\{\theta:
\left\|\theta-\frac jh\right\|
\le\frac{2H}{hM}\right\}.
\]

证明了

\[
\boxed{
\int_{\mathcal A(H)}
|\Psi_y(\theta)|\,d\theta
\ll N^{1+o(1)}H^2,
\quad 1\le H\le\sqrt M.
}
\tag{176}
\]

关键是将同一分母的所有分子一起作 Parseval，在模 \(hN\) 的单位群上使用 Möbius 特征和的 GRH 界。

取
\[
H=M^{1/2-\delta}
\]
即得

\[
O(M^{3-2\delta+o(1)}).
\]

因此剩余困难可以精确定位到如下有理逼近尺度

\[
M^{1/2-\delta}<h\le M^{1/2+\delta}.
\]

当 \(H=\sqrt M\) 时，Dirichlet 逼近覆盖全圆，而 (176) 的上界恰为

\[
M^{3+o(1)}.
\]

这一处的幂次余量完全耗尽。

**【断点的频率版本】**

\[
\boxed{
\sup_{0\le y<N}
\left|
\int_{\mathbb T\setminus\mathcal A(M^{1/2-\delta})}
\Psi_y(\theta)\,d\theta
\right|
\ll_A M^3L^{-A}.
}
\tag{180}
\]

该式要求补集上的带符号总积分，不能再将每个求和项分别取绝对值。

---

## 九、在三个物理差上再次抽取素因子的效果

### 第12步　联合整除分布【已证】

另一个尝试是直接在

\[
k_1-k_2,\qquad d_1-d_2,\qquad \ell_1-\ell_2
\]

上标出素因子，再进行一次色散。

本轮得到了这一操作的精确一般公式。

对每个固定 \(q\)，令 \(X\) 为原方程的整数解集。对于两份解 \(x,x'\)，以 \(R_p(x,x')\) 记录上述三个坐标中哪些在模 \(p\) 下相等。

允许 \(\Phi\) 是所有这些整除模式的任意模长不超过 1 的联合函数。

则在主稿 §12 的素数范围内，

\[
\boxed{
\begin{aligned}
\sum_{x,x'\in X}
b_1(x)\overline{b_2(x')}\Phi
={}&\mathbb E_0\Phi
\left(\sum_Xb_1\right)
\overline{\left(\sum_Xb_2\right)}\\
&+O_{B,C}(M^2L^{-B}).
\end{aligned}}
\tag{182}
\]

两支 \(b_i\) 可以是包含真实 Möbius 符号和截点的权。

\(\mathbb E_0\) 表示将三个差对每个标记素数的整除事件按概率 \(1/p\) 独立计算。

证明包括三部分。

1. 对联合布尔函数作短容斥反演。
2. 利用完整 Kloosterman 和的 Weil 界，证明真实解集在小模数上的近似正交性。
3. 在每个有限域上分解常数和均值零部分，对三个坐标的退化关系分别计数，再以分块 Schur 估计求和。

这一结论对任意有界符号权成立。

例如，要求三个差同时避开整个标记素数范围，所得主项系数为

\[
L^{-3+o(1)}.
\]

要求三个差都命中足够多区段，所得主项系数为

\[
(1-L^{-\sigma+o(1)})^3.
\]

所以仅对差的整除模式分组，其中心化部分已经可以做到任意负对数幂小。保留下来的常数分量恰好包含原来的未知相关。

若写

\[
k_1-k_2=av,
\]

仍须利用

\[
\mu(k_2+av)\mu(k_2)
\]

的符号。这个系数随活动素因子 \(a\) 改变，不能直接套用共同商估计 (152)。

---

## 十、绝对值障碍在缩小支撑后仍然存在

### 第13步　剩余支撑的真实绝对量【已证】

第三轮 (141) 已经证明，在原始支撑上恢复正交后逐解取绝对值，损失具有主量级。

本轮进一步证明，对于 §6 的自适应剩余条件 \(E^\dagger\)，即使已经将所有可由共同商色散处理的部分吸收，剩余部分的二次绝对量仍满足

\[
\boxed{
M^3L^{-2}e^{c\sqrt{\log L}}
\ll
\mathcal V_{\rm abs}^\dagger
\ll
M^3L^{-2}e^{C\sqrt{\log L}},
\qquad c>0.
}
\tag{190}
\]

此处已完成频率正交，并扣除三个物理近对角。

另一个更严格的子集，要求 \(k,d\) 同时没有素因子位于

\[
(e^{(\log L)^4},N^{1/(\log L)^3}],
\]

其逐模真实绝对量为

\[
ML^{-2+o(1)},
\]

相应二次绝对量为

\[
M^3L^{-4+o(1)}.
\]

这两个下界说明，进一步缩小支撑本身仍然不能产生任意负对数幂。

需要强调，它们是逐解绝对量的下界，不能据此断言原有符号相关具有非零主项。

---

## 十一、与二点 Chowla 或已知 Type II 问题是否等价

### 第14步　反射二点相关的精确等价【已证】

定义

\[
W_I(n)=
\sum_{\substack{p\mid n,\ p\in I\ {\rm prime}\\n/p\in I}}
\log p.
\]

去掉 \(\ell\) 的高次素数幂及 \(d=p\) 的局部修正后，

\[
F_q(y)
=-\mu(q)
\sum_{\substack{n\le y\\n\equiv N\bmod q\\(n,N)=1}}
\mu(n)\mu(N-n)W_I(n)
+O(M^{1/2}L^2).
\tag{149}
\]

由于原问题取平方，右边的 \(\mu(q)\) 自动消去。

进一步令

\[
B_{\xi,\mathbf y}(m)
=\sum_{\substack{q\mid m\\q\in\mathcal Q}}
\xi_q1_{N-m\le y_q}.
\]

则原目标等价于

\[
\boxed{
\sup_{\xi,\mathbf y}
\left|
\sum_{\substack{0<n<N\\(n,N)=1}}
\mu(n)\mu(N-n)
W_I(n)B_{\xi,\mathbf y}(N-n)
\right|
\ll_A NL^{-A}.
}
\tag{194}
\]

其中 \(|\xi_q|\le1\)。

这是一个**带大素因子窗口、另一端带除数权、固定反射中心及逐模移动截点的二点 Möbius 相关问题**。

### 是否等价于标准二点 Chowla？

目前没有证明这种等价。

普通二点 Chowla 研究固定移位 \(n,n+h\)。无权的 Corrádi–Kátai 型问题研究

\[
\sum_{n<N}\mu(n)\mu(N-n).
\]

而式 (194) 具有两个额外的算术窗口，并要求任意负对数精度。

我核对了 [Li–Liu–Luo–Song 的反射相关命题](https://hexagonmath.org/pdf/2612.01196v1#page=1)，也查看了 [Hughes 的二点相关预印本摘要](https://arxiv.org/abs/2612.15815)。这些材料所列出的命题不能直接提供 (194) 所需的量词。

已经证明的等价关系包括：

- 式 (125) 与带双重窗口的反射二点相关 (194) 等价。
- 与式 (181) 的四支特定 Type II 及修正项混合估计等价。
- 与临界分母上的有符号积分 (180) 等价。

没有证明它与某个已有标准开放猜想双向等价。

### 第15步　检验无窗口推理的符号构造【已证】

本轮还构造了一个有限的实符号序列 \(f_N\)，保持

\[
|f_N(n)|=\mu^2(n).
\]

记

\[
C_N(n)=1_{(n,N)=1}f_N(n)f_N(N-n).
\]

对于每个充分大的偶数 \(N\)，可以同时满足

\[
\max_{q\in\mathcal Q}\max_{y<N}
\left|\sum_{n\le y,\ n\equiv N(q)}C_N(n)\right|
\ll M^{0.9999},
\]

\[
\max_{y<N}\left|\sum_{n\le y}C_N(n)\right|
\ll M^{3/2}L^2,
\]

但

\[
\boxed{
\sum_{q\in\mathcal Q}
\left|
\sum_{n<N,\ n\equiv N(q)}
C_N(n)W_I(n)
\right|^2
\gg\frac{M^3}{L(\log L)^4}.
}
\tag{198}
\]

还可以同时使这个序列在固定非零移位的二点相关、短区间、算术级数及单变量 Dirichlet 特征和上满足平方根乘固定对数幂的界，见 (199)。

构造先在真实平方自由支撑上将大素因子窗口减去相应的平滑密度，再利用独立符号建立反射对称，最后给每个无序反射对独立定向。

这一结果说明，仅掌握上述无权相关、支撑和单变量估计时，不能普遍推出带窗口的估计。

**适用范围必须严格限定。** 构造的 \(f_N\) 没有 Möbius 的乘法性，也不保持 \(1*\mu=\mathbf1_{\{1\}}\)。它不能否定利用真实卷积结构的进一步证明，更不是对真实 Möbius 猜想的反例。

---

## 十二、另一条精确断点：奇偶特征混合矩

### 第16步　固定模数 \(N\) 上的乘法正交【已证】

令

\[
\begin{aligned}
H(\chi)&=
\sum_{q\in\mathcal Q}\beta_q\chi(q)
\sum_{\substack{k\in[0.44M,0.59M]\\
(k,q)=1,\ qk\ge N-y_q}}
\mu(k)E(k)\chi(k),\\
D(\chi)&=\sum_{d\in I}\mu(d)E(d)\chi(d),\\
V(\chi)&=\sum_{\ell\in I}\Lambda(\ell)\chi(\ell).
\end{aligned}
\]

\(E\) 可取完整权 1 或上述剩余掩码。

由于 \(qk\) 与 \(d\ell\) 的取值区间不交，而两者之和落在 \((0,2N)\)，有精确恒等式

\[
\sum_q\beta_qF_q^E(y_q)
=
\frac1{\varphi(N)}
\sum_{\chi\bmod N}
\chi(-1)H(\chi)\overline{D(\chi)V(\chi)},
\]

\[
\frac1{\varphi(N)}
\sum_{\chi\bmod N}
H(\chi)\overline{D(\chi)V(\chi)}
=0.
\tag{191}
\]

同时

\[
\mathbf E_\chi|H|^2\ll M^2L^3,
\]

\[
\mathbf E_\chi|D|^4\ll M^2L^3,
\]

\[
\sup_{\chi\ne\chi_0}|V(\chi)|
\ll\sqrt M L^4.
\tag{192}
\]

利用这些矩估计和 GRH，可以吸收异常大小的特征和以及导子小于

\[
N\exp(-T(\log L)^2)
\]

的部分，其中 \(T=8B+100\)。

余下的三个因子均可限制在通常大小的固定对数倍范围内，得到 (193)。

仍然需要控制这些特征之间带 \(\chi(-1)\) 的联合相位。分别估计三个因子的大小不足以取得任意负对数幂。

这里的特征奇偶性专指 \(\chi(-1)\)，与筛法中素因子数目的奇偶性是两个不同概念。

---

## 十三、最终断点

**【断点】式 (200)**

使用 §13 的自适应分组，针对目标精度 \(A\) 先取一阶误差精度 \(A+5\)。

现在只需再证明

\[
\boxed{
\begin{aligned}
\sum_{q\in\mathcal Q}\max_{0\le y<N}
\left|
\sum_{\substack{
qk+d\ell=N\\
d,\ell\in I,\ d\ell\le y\\
(d\ell,N)=1,\ (k,qN)=1}}
\right.&
E^\dagger(k)E^\dagger(d)\\[-2mm]
&\left.
{}\times\mu(k)\mu(d)\Lambda(\ell)
\right|^2\\
&\ll_A M^3L^{-A}
\qquad(\forall A>0).
\end{aligned}
}
\tag{200}
\]

由 (147)、(187) 及逐模平凡界，式 (200) 与用户指定的式 (125) 在任意负对数精度下等价。

### 还差多少

| 所需精度 | 本轮结果 |
|---|---|
| 任意固定 \(A<2\) | 已达到 |
| \(A=2\) | 上界尚多 \(\exp(C\sqrt{\log\log N})\) |
| \(A>2\) | 尚需额外节省 \(L^{A-2}\exp(C\sqrt{\log L})\) |
| 任意负对数幂 | 未达到 |

这些差额描述的是本轮推导所能提供的界。

本轮已经把具有足够多分离素因子的原变量全部按有符号方式吸收。进一步只使用整除模式、单变量 GRH 型估计或逐解绝对值，均存在明确的适用性障碍。

真正需要继续解决的是剩余稀疏支撑中两份乘法符号与反射关系之间的联合抵消。

因此当前不能推出第二轮完整式 (36)，也不能据此宣布 Huang–Li 扭曲估计或哥德巴赫猜想成立。

---

## 十四、计算核验

本轮使用指定的 `D:/anaconda/python.exe`，在工作目录内运行标准库脚本。全部断言通过。

| 核验内容 | 结果 |
|---|---:|
| 半开 DFT 与严格互补频率 | 105 组通过 |
| Möbius、\(\Lambda\) 卷积恒等式 | 4,932 组通过 |
| 素因子选择重数 | 64 组通过 |
| 格原始状态 | 3,072 个通过 |
| 其中首坐标不是模 \(N\) 单位 | 1,411 个 |
| 重复直线的条件概率 | 125 组通过 |
| 有限域三坐标局部核 | 35 组通过 |
| 反射恒等式与整数共同商 | 4 个尺度通过 |
| 模 \(2^{19}\) 的全部 Dirichlet 特征 | 262,144 个通过 |

在 \(M=1822\) 的检查中，有 10,186 个零频候选项的共同商不是整数，真正通过全部算术条件的有 13 个。加入 (174) 的公因子检测后，与直接计算的平方和一致。

式 (191) 的全特征变换检查中，固定截点和逐模移动截点分别得到约 \(18.887205154\) 和 \(12.666445674\)，均与直接求和一致。

这些计算仅用于检查有限恒等式、端点和重数，不承担渐近证明。

---

## 十五、文献和证明状态说明

本轮实际打开或核对的主要资料如下。

- [He–Huang，Lemma 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740?download.pdf=#page=4)，用于 GRH 下倒 Dirichlet \(L\) 函数的界。
- [Bettin–Chandee，Theorem 1](https://arxiv.org/pdf/1502.00769#page=2)，用于双线性 Kloosterman 分数和。
- [Maynard III，Proposition 5.3](https://arxiv.org/html/2006.08250v1#S5)、[Lemma 10.4](https://arxiv.org/html/2006.08250v1#S10) 和 [§13](https://arxiv.org/html/2006.08250v1#S13)，用于 Type II、Weil 界及第二次色散的核对。
- [Lichtman 预印本](https://arxiv.org/pdf/2611.28392)，作为区段与行列式方法的来源。
- [Li–Liu–Luo–Song 预印本](https://hexagonmath.org/pdf/2612.01196v1)，作为反射问题和算子方法的来源。
- [Hughes 预印本](https://arxiv.org/abs/2612.15815)，只查看了摘要。

没有核验相关 Lean 形式化档案。未能打开的 Lin 记录没有用作证明依据。

本报告中的“已证”表示已经在稿件内给出推导，使用任务允许的 GRH 和相应公开输入。这些新增推导尚未经过独立同行评审，特别是共同商色散与算子附录，建议作为后续独立核验的重点。

---

## 十六、本轮创建的全部文件

全部位于指定目录

`G:\Projects\Ai For Math - Claude\work\goldbach-pure\wsHLD`

共五个新文件。

| 文件 | 内容 |
|---|---|
| [route_D_r4.md](./route_D_r4.md) | 第四轮主稿，式 (145)–(200) |
| [route_D_r4_graph.md](./route_D_r4_graph.md) | 行列式格、随机直线算子与高阶矩证明 |
| [route_D_r4_typeI.md](./route_D_r4_typeI.md) | 三支 Vaughan 分解、Type I 色散及绝对量证明 |
| [route_D_r4_extension.md](./route_D_r4_extension.md) | 扩大素因子标记范围、模数因子与二次色散 |
| [route_D_r4_checks.py](./route_D_r4_checks.py) | 有限恒等式及特征变换核验脚本 |

前三轮已有的五个文件保持不变：

- `route_D_proofs.md`
- `route_D_checks.py`
- `route_D_typeII.md`
- `route_D_r3.md`
- `route_D_r3_checks.py`

没有在指定工作目录之外创建文件。

---

**第四轮最终判断**

第三轮的断点是完整的远距离有符号相关。本轮已经在该相关上取得

\[
\boxed{
M^3(\log N)^{-2}
\exp\!\left(C\sqrt{\log\log N}\right)
}
\]

的整体上界，并将任意精度的剩余问题精确缩到式 (200)。

进一步推进最值得保留的是式 (152) 的共同商色散、式 (181) 的四支分解，以及式 (180) 和 (194) 提供的两个等价入口。

**任意负对数幂抵消目前仍未证明。**