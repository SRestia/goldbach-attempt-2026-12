# Ji-Lab · HLB 第二轮研究报告

## 一、结论

**本轮仍未闭合，但取得了实质性的符号消去结果。**

在任务书允许的 Dirichlet GRH 下，我得到的全模数估计为

\[
\boxed{
\begin{aligned}
&\sum_{\substack{2\le q\le N^\beta\\(q,N)=1}}
\log q\max_{0\le y<N}
\left|
\sum_{\substack{n\le y\\n\equiv N\pmod q}}
\Lambda(n)\mu(N-n)
\right|\\
&\hspace{25mm}\ll_{\beta,\varepsilon}
N(\log N)^{3/2+\varepsilon}.
\end{aligned}
}
\]

这里允许任意固定 \(1/2<\beta<1\)、任意固定 \(\varepsilon>0\)，对每个充分大的偶数 \(N\) 成立。

第一轮的直接上界为 \(O(N\log^2N)\)。本轮节省了接近半个对数幂，并保留了逐模绝对值和独立移动端点。

这距离目标 \(o(N)\) 仍有明显差距。以下“已证”表示在工作目录中给出了证明推导，尚未经外部同行审查。

### 与第一轮相比

| 项目 | 第一轮 | 第二轮 |
|---|---|---|
| 原目标上界 | \(O(NL^2)\) | \(O_\varepsilon(NL^{3/2+\varepsilon})\) |
| 逐模绝对值内部的消去 | 短除数部分 | 新增多带标记余因子的消去 |
| 移动端点 | 主要处理完整端点 | 上述上界允许每个模数独立取最大值 |
| 平方自由合数 | 整体归约至 (B) | 按素因子个数奇偶分别处理 |
| 偶数个素因子的分支 | 未单独控制 | \(O(NL(\log L)^6)\) |
| 模数上的符号 | 任意符号归约 | 新增低秩符号消去和切割范数估计 |
| 内部取绝对值障碍 | 原余项的下界 | 新余项的确切对数指数及素数侧渐近式 |
| 最终断点 | (B) | 更窄的 (3)，以及等价的正负失衡估计 (A7) |

下文记 \(L=\log N\)。

---

## 二、证明链

### 1. 【已证】沿用第一轮的均衡相关和归约

记

\[
k=N-n=qd,\qquad Q=N^\beta,
\]

\[
S_q=\sum_{\substack{n<N\\q\mid N-n}}
\Lambda(n)\mu(N-n).
\]

取

\[
D=N^{1/2-\delta},\qquad
J_s=\left\lceil C_s\frac{\log L}{\log\log L}\right\rceil,
\qquad z=N^{\delta/(4J_s)}.
\]

其中 \(C_s\) 为充分大的固定常数。

定义

\[
H_D(n)=\sum_{\substack{a\mid n\\a\le D}}\mu(a),
\]

以及平方自由合数集合

\[
\mathcal C=
\left\{
\frac N{L^{400}}<n<N:\;
z<P^-(n)\le P^+(n)\le N/D
\right\}.
\]

令

\[
B_q=\sum_{\substack{n\in\mathcal C\\q\mid N-n}}
H_D(n)\log n\,\mu(N-n).
\]

第一轮给出的带符号归约为

\[
\sum_q\log q\,|S_q+B_q|\ll NL^{-10}.
\]

而对 \(p=P^-(n)\)，

\[
H_D(n)=
\sum_{\substack{pab=n\\a\le D<pa}}\mu(a).
\]

因此本轮确实在攻第一轮的断点 (B)。

为简化以下记号，写

\[
\|A\|=\sum_{\substack{2\le q\le Q\\(q,N)=1}}
\log q\,|A_q|.
\]

在 \(S_q,B_q\) 后加方括号，表示在内和中插入关于 \(d=(N-n)/q\) 的限制。

---

### 2. 【已证】多带标记余因子的逐模消去

这是本轮最主要的进展。

选取固定参数

\[
0<\sigma<\theta<1/2,\qquad b\ge2,
\]

令

\[
w_1=L^\sigma,\qquad w_{i+1}=8b\,w_i,
\]

保留 \(bw_i\le L^\theta\) 的全部指标，并定义素数带

\[
\mathcal P_i=
\{e^{w_i}<p\le e^{bw_i}:p\text{ 为素数},\ p\nmid N\}.
\]

各带合计的素数倒数质量为

\[
\sum_i\sum_{p\in\mathcal P_i}\frac1p
=c_0\log L+O(1),
\]

其中

\[
c_0=(\theta-\sigma)\frac{\log b}{\log(8b)}.
\]

参数可以使 \(c_0\) 任意接近 \(1/2\)。

定义 \(M(d)\) 为 \(d\) 至少在 \(K\) 个不同素数带中各有一个素因子的指示函数，\(K\) 为充分大的固定整数。另记 \(U(d)=1-M(d)\)。

本轮得到

\[
\boxed{
\|S[M]\|+\|B[M]\|\ll NL^{-10}.
}
\tag{1}
\]

对原始 \(\Lambda\) 权，可以取得任意预先指定的对数精度，并相应增大 \(K\)。

这里允许每个模数独立选择符号。

#### 证明的关键步骤

1. 使用粗糙数限制和 Vaughan 恒等式，消去短除数项后保留两个长变量。

2. 从 \(d\) 命中的 \(K\) 个带各抽出一枚素数，令其乘积为 \(a\)，并写
   \[
   N=mn+ah.
   \]

3. 利用真实 Möbius 符号
   \[
   \mu(ah)=(-1)^K\mu(h)
   \]
   于 \((a,h)=1\) 的情形成立。平方因子产生的例外由稀疏性控制。

4. 将全部逐模对偶符号收集到同一个 \(W(h)\) 中，满足
   \[
   |W(h)|\le\tau(h).
   \]

5. 证明以下双线性估计
   \[
   \left|
   \sum_h W(h)
   \sum_{\substack{a\in\mathcal A\\mn+ah=N}}
   \xi(a)\alpha_m\gamma_n
   \right|\ll_E NL^{-E}.
   \]
   其中 \(\mathcal A\) 为上述带素数乘积集合，甚至允许任意 \(|\xi(a)|\le1\)。长变量的尺度、粗糙限制及特征和条件详见行列式补证第 1 节。

6. 对 \(h\) 作 Cauchy 后，核心方程变为
   \[
   b'mn-ars=N(b'-a).
   \]
   将核分成比较核与差核。比较核使用模 \(Nk'\) 的特征正交、短多项式高矩及 GRH。差核使用模 \(N\) 的直线格、对称化、张量分解和高矩。

特别处理了本题中位移本身等于 \(N\) 的问题。补证第 4 节给出原始格点根分布的直接证明，第 5–6 节给出张量矩向整数状态的转移。

该证明使用的参数限制

\[
2\theta+3\kappa<1
\]

保证路径展开涉及的离散数据总量为 \(N^{o(1)}\)。这也是目前只能把标记带推进到接近半个对数幂的技术原因。

完整证明见 `HLB_R2_determinant.md` 第 1–10 节。

---

### 3. 【已证】全部模数的上界及移动端点

对未命中部分 \(U(d)=1\)，除至多 \(K-1\) 个允许带外，\(d\) 必须回避其余带的全部素因子。

对 \(d\) 同时筛除 \(N-qd\) 的小素因子和这些禁带素因子，得到如下更强形式。

对任意固定 \(0<c<1/2\)、\(A>0\) 及任意合格模数子集 \(\mathcal D\)，

\[
\boxed{
\sum_{q\in\mathcal D}|S_q|
\ll_{\beta,c,A}
NL^{-c}\sum_{q\in\mathcal D}\frac1{\varphi(q)}
+NL^{-A}.
}
\tag{2}
\]

对于第一轮固定截断的 \(B_q\)，也可取得同一估计，其中 \(A\le10\)。

又因

\[
\sum_{q\le Q}\frac1{\varphi(q)}\ll L,
\]

所以

\[
T\ll_{\beta,c}NL^{2-c}.
\]

取 \(c\) 充分接近 \(1/2\)，即得到报告开头的上界。

我进一步证明了 (2) 可以保留每个模数独立选择的最大端点 \(y_q<N\)。核心是将

\[
ah\ge N-y_q
\]

用半整数 Perron 积分分离，使端点依赖留在 \(W(h)\) 中。

还允许对余因子 \(d\) 统一乘上

\[
\chi(d)d^{it},
\]

其中特征模数及 \(|t|\) 不超过 \(N\) 的任意固定次幂。

完整证明见 `HLB_R2_max.md`。

---

### 4. 【引用＋已证】偶数个素因子的合数分支

为取得更具体的收缩，以下固定

\[
\beta=0.5001,\qquad \delta=10^{-5}.
\]

将 \(B_q\) 分成 \(\mu(n)=+1\) 与 \(\mu(n)=-1\) 两支，分别记为 \(B_q^+,B_q^-\)。

对平方自由的 \(n\in\mathcal C\)，互补除数给出精确恒等式

\[
\boxed{
1_{\mu(n)=1}H_D(n)
=-\frac12\sum_{\substack{a\mid n\\D<a<n/D}}\mu(a).
}
\]

这允许单独处理正号分支。

设 \(P(d)\) 表示 \(d\) 有一枚满足

\[
L^{K_0}<p\le z,\qquad p\nmid N
\]

的素因子，\(K_0\) 充分大且固定。令 \(V(d)=1-P(d)\)。

得到

\[
\boxed{
\|B^+[P]\|\ll NL^{-10}.
}
\]

此处甚至可以把标记上端 \(z\) 提高到 \(N^{0.01}\)。

证明使用了已发表的 [Bettin–Chandee，Trilinear forms with Kloosterman fractions，定理 1](https://arxiv.org/pdf/1502.00769#page=2)。

在本题中，抽出的短素数尺度为 \(P_0\le N^{0.01}\)，色散模数不超过 \(N^{0.501}\)。Poisson 非零频相位保留完整位移

\[
\vartheta=hN(p_2-p_1).
\]

核对该定理中的位移因子后，非零频总计为

\[
O(P_0^2 N^{0.988}),
\]

低于所需的长变量尺度 \(M_0P_0^2L^{-A}\)，其中 \(M_0\ge N^{0.99}L^{-C}\)。

零频则通过小模数素数分布及长除数区间上的 \(\mu(a)\) 消去处理。

#### 两种标记条件的交叉

由于 \(M(d)\le P(d)\)，两个删除条件重叠。有符号和不能直接根据集合包含相减。

本轮另证了交集的消去，从而得到

\[
\boxed{
\|B^+[P]\|+\|B^+[M]\|+\|B^-[M]\|
\ll NL^{-10}.
}
\]

因此原 \(B_q\) 可以替换为

\[
B_q^{\rm rem}=B_q^+[V]+B_q^-[U].
\]

另外，对剩下的偶数分支用双禁类筛计数，得到

\[
\boxed{
\|B^+[1]\|\ll NL(\log L)^6.
}
\]

完整证明见 `HLB_R2_dispersion.md` 和 `HLB_R2_joint.md`。

---

### 5. 【已证】在剩余和中精确消去一类大素因子

将剩余的 \(d\) 唯一分解成

\[
d=st,
\]

其中 \(s\) 是全部不超过 \(z\) 的素因子部分，\(P^-(t)>z\)。

置

\[
Y=N^{5\delta/2},\qquad h=qs.
\]

通过 Rankin 界可以仅保留

\[
s\le Y,\qquad t>Y^2.
\]

按 \(n\) 是否有一枚 \((z,N^{0.01}]\) 中不整除 \(N\) 的素因子，分成 \(i=1,0\) 两支。

取

\[
W_1=N^{0.5008},\qquad W_0=\sqrt N/Y^4.
\]

经第二个方向的色散估计，可在求和意义下把 \(\mu(k)\) 替换成

\[
\mu(h)\mu^2(ht)G_{i,h}(t),
\]

其中

\[
G_{i,h}(t)=
\mu(t)+1_{h\le W_i/Y}
\sum_{\substack{r\mid t\\
r\le\min(W_i/h,\sqrt t)}}
(\mu*\mu)(r).
\]

替换误差的逐模带权绝对值和为 \(O(NL^{-10})\)。

若

\[
p\mid t,\qquad p>\max(\sqrt t,ht/W_i),
\]

且 \(h\le W_i/Y\)，则写 \(t=pu\)，截断和恰好等于

\[
\sum_{r\mid u}(\mu*\mu)(r)
=\mu(u)=-\mu(t).
\]

因此

\[
G_{i,h}(t)=0.
\]

由此得到进一步的支撑收缩。

| 分支 | 剩余项必须满足 |
|---|---|
| \(i=1\) | \(P^+(t)\le\max(\sqrt t,ht/W_1)\)，排除全部素数 \(t\) |
| \(i=1,\ h\le N^{0.0016}\) | 还排除全部半素数 \(t\) |
| \(i=0\) | \(\omega(n)\le99\)，且 \(P^+(t)\le\sqrt N\,Y^5\) |

这些结论依赖改写后的卷积权 \(G_{i,h}\)。不能据此断言原始权下相同支撑的单独贡献已经很小。

---

## 三、第一个断点的精确陈述

### 6. 【断点】未标记余因子的逐模符号抵消

取第一轮反演所允许的

\[
X=N^{\xi/\log\log\log N},
\]

其中 \(\xi>0\) 充分小。

在上述所有已证步骤之后，只剩下证明

\[
\boxed{
\begin{aligned}
&\sum_{\substack{X<q\le N^{0.5001}\\(q,N)=1}}
\log q
\left|
\sum_{\substack{n\in\mathcal C\\q\mid N-n}}
H_D(n)\log n\,\mu(N-n)
\right.\\[-2mm]
&\quad\left.
{}\times\big(
1_{\mu(n)=1}V(d)+
1_{\mu(n)=-1}U(d)
\big)
\right|
=o(N),
\qquad d=\frac{N-n}{q}.
\end{aligned}
}
\tag{3}
\]

**这与所选 \(\beta=0.5001\) 的原目标等价。**

也可以使用第 5 步收缩后的卷积形式。其完整公式是 `HLB_R2_joint.md` 中的 (J3)–(J4)。

目前只能得到

\[
O_\varepsilon(NL^{3/2+\varepsilon}).
\]

两个分支之间仍可发生抵消，所以没有把分别证明两支均为 \(o(N)\) 强加为必要条件。

---

## 四、本轮对断点难度的新定量结果

### 7. 【已证】新余项内部逐项取绝对值仍然过大

第一轮已经说明，直接对原始合数余项逐项取模存在下界障碍。

本轮进一步证明，即使已经完成多带标记消去、奇偶分支处理和卷积修正，对最终余项内部每个 \(t\) 的项分别取模，所得总量 \(\mathcal A_C\) 仍满足

\[
\boxed{
NL^{2-c_0}(\log L)^{K-1}\frac{\varphi(N)}N
\ll \mathcal A_C
\le NL^{2-c_0+o(1)}.
}
\]

因 \(N/\varphi(N)\ll\log L\)，得到确切对数指数

\[
\boxed{\mathcal A_C=NL^{2-c_0+o(1)}.}
\]

而且下界对每个充分大偶数 \(N\) 成立。

下界只需选取

\[
N^{0.49989}<q\le N^{0.49993}
\]

以及

\[
n=p_1p_2p_3
\]

的三素数乘积，其中

\[
\begin{aligned}
N^{0.26}&<p_1\le N^{0.27},\\
N^{0.30}&<p_2\le N^{0.31},\\
N^{0.40}&<p_3\le N^{0.45}.
\end{aligned}
\]

这些数满足

\[
\mu(n)=-1,\qquad H_D(n)=-2.
\]

同时 \(i=0\)，且 \(h>W_0/Y\)，因此卷积修正后的权仍有

\[
|G_{0,h}(t)|=1.
\]

这个下界说明，第二轮已经完成的支撑收缩无法单独解决问题。

它不给原始 \(T\) 提供相同的下界。

### 8. 【已证】未标记正负质量及等价的相对精度缺口

对每个合格模数定义

\[
P_q^\pm=
\sum_{\substack{1\le d<N/q\\
U(d)=1,\ \mu(d)=\pm1}}
\mu^2(qd)\Lambda(N-qd).
\]

则

\[
S_q[U]=\mu(q)(P_q^+-P_q^-).
\]

记未标记部分的全部正质量为

\[
\mathcal A_\Lambda=
\sum_{X<q\le Q}\log q\,(P_q^++P_q^-).
\]

本轮得到其渐近式

\[
\mathcal A_\Lambda
\sim
\frac{\beta^2}{2}NL^2
\mathcal L_N\mathcal V_N,
\]

其中

\[
\mathcal L_N=
\frac{\varphi(N)}N\prod_{p\nmid N}(1-2/p^2),
\]

\[
\mathcal V_N=
\prod_{p\in\cup_j\mathcal P_j}
\left(1+\frac1{pc_p}\right)^{-1}
\frac{((b-1)m)^{K-1}}{(K-1)!},
\]

\[
c_p=1-\frac1{p(p-1)},
\]

\(m\) 为素数带数量。因此

\[
\mathcal V_N\asymp
L^{-c_0}(\log L)^{K-1}.
\]

证明分别处理了平方根以下和以上的模数，并控制了两者之间的过渡区间。

定义概率权及每个模数上的正负失衡

\[
\pi_q=
\frac{\log q(P_q^++P_q^-)}{\mathcal A_\Lambda},
\]

\[
\Delta_q=
\frac{P_q^+-P_q^-}{P_q^++P_q^-}.
\]

分母为零时取 \(\Delta_q=0\)。

于是原目标又等价于

\[
\boxed{
\sum_q\pi_q|\Delta_q|
=
o\left(
\frac N{\varphi(N)}
\frac{L^{c_0-2}}{(\log L)^{K-1}}
\right).
}
\tag{A7}
\]

这是我认为本轮最清楚的剩余困难描述。

尤其值得注意的是，对任意固定 \(1/2<\alpha<\beta<1\)，已经证明

\[
\sum_{N^\alpha<q\le N^\beta}
\log q\,(P_q^+-P_q^-)
\ll_A NL^{-A}.
\]

在这一模数范围，两种符号各自的总质量渐近恰占一半。

**仍然缺少的是把绝对值放回每一个 \(q\) 之后的精度。**

详细推导见 `HLB_R2_determinant.md` 第 11 节及 `HLB_R2_residual.md` 第 6 节。

---

## 五、其他新增部分成果

### 9. 【已证】平方根附近的一类模数已经达标

对任意二进区间 \(R<q\le2R\)，限制

\[
\omega(q)\le\rho\log L,
\]

其中

\[
0<\rho<1,\qquad \rho(1-\log\rho)<1/2,
\]

例如 \(\rho=0.18\)，则存在固定 \(\eta>0\)，使该模数子族满足

\[
\sum_q\log q\,
\bigl(|S_q|+|B_q|\bigr)
\ll NL^{-\eta}.
\]

这包括平方根两侧任意固定倍数区间中的全部素数模数，以及素因子个数固定的几乎素数模数。

尚未覆盖全部模数，也未消掉所有二进区间累加的损失。

### 10. 【已证】低秩模数符号的消去

在模数本身具有标记时，将其写为 \(q=ar\)，其中 \(a\) 来自 \(K\) 个指定素数带。

对任意 \(|x_a|,|y_r|\le1\)，证明了

\[
\left|
\sum_{a,r}x_a y_r
1_{ar\le Q,\ (ar,N)=1}
\log(ar)B_{ar}
\right|
\ll_E NL^{-E},
\]

其中固定的 \(B\) 截断允许 \(E\le10\)，原素数权允许任意精度。

通过最大子式及 Cramer 法则，这可以推广到具有有界低秩矩阵延拓的符号。

对上述低秩符号，结合未命中模数的筛计数，得到全和上界

\[
O_\varepsilon(NL^{1+\varepsilon}).
\]

其中包括有界乘法函数符号。

对原目标的最优逐模符号，目前没有证明它们满足所需秩条件。

### 11. 【已证】有理弧的消去

直接对第一轮 (B) 的真实合数权作 Fourier 分解。

在 GRH 下，对任意预定 \(A>0\)，存在充分大的固定 \(H\)，使所有

\[
r\le\frac{\sqrt N}{L^H},
\qquad
\left\|\alpha-\frac ar\right\|
\le\frac2{r\sqrt N}
\]

的既约有理弧并集贡献，在逐模取绝对值后为

\[
O_A(NL^{-A}).
\]

还可以排除任意固定多项式分母范围内满足

\[
\left\|\alpha-\frac ar\right\|
\le\frac1{r^2L^{4H}}
\]

的频率。

余下的 Dirichlet 逼近分母满足

\[
\frac{\sqrt N}{L^H}<r\le\sqrt N.
\]

这条路线的断点很明确。当 \(r\asymp\sqrt N\) 时，混合大筛中的 \(R^2T\) 项达到 \(N\)，现有证明失去节省。

上述已排除弧的总测度仍趋于零，剩余区域占据圆周的大部分。

### 12. 【已证】双侧粗糙的 Goldbach 必要条件

沿用第一轮的

\[
G_h=\sum_{n+hp=N}\Lambda(n)\log p,
\qquad
E_h=G_h-\frac Nh\mathfrak S(Nh),
\]

其中 \(p\) 为素数，\(\mathfrak S\) 为通常的二元 Goldbach 奇异级数。

对平方自由、与 \(N\) 互素的 \(h\le N^{10^{-5}}\)，定义

\[
D_h=
\sum_{\substack{q\le Q\\h\mid q\\(q,N)=1}}
\mu(q)\log(q/h)
\sum_{q\mid N-n}
\Lambda(n)\mu(N-n)
1_{P^-((N-n)/h)>z}.
\]

则

\[
\boxed{
\sum_h|D_h-E_h|\ll NL^{-10}.
}
\]

因此，这个特殊符号方向可以同时要求 \(q/h\) 和 \(d\) 都没有不超过 \(z\) 的素因子。

当 \(h=1\) 时，双粗糙版本的逐项绝对质量已经可以压至

\[
O\bigl(N(\log L)^3\bigr).
\]

这进一步缩小了第一轮的必要条件，但仍依赖 \(\mu(q)\) 的特殊符号，尚未推广到任意逐模符号。

### 13. 【已证】分离变量估计的局限

我另外构造了对照模型，专门检验下面这种推理是否可行。

> 已知道普通等差数列分布和很强的有标记估计，是否足以自动推出逐模绝对值消去？

模型保留真实的 \(\mu(N-n)\)，使用人工构造的源权。在 \(N=2^j\) 上，可以同时满足有标记消去和任意分离变量权的强检验，但逐模绝对值总和仍可达到

\[
\gg NL^{3/2}.
\]

进一步使用短除数多项式逼近小素因子标签，可使人工扰动在所有等差数列、所有前缀上的和均为

\[
O_\varepsilon(N^{1/2+\varepsilon}).
\]

这里有一个重要限制。非负粗筛模型具有相应的粗筛主项，而将扰动加到真实 \(\Lambda\) 上、保留普通素数分布平方根误差的版本允许权为负。

没有构造同时满足全部真实素数性质的反例。模型只排除了凭所列统计估计直接完成证明的一种做法。

---

## 六、文献与核验说明

本轮实际打开并使用或核对了以下文献。

1. [Bettin–Chandee, *Trilinear forms with Kloosterman fractions*, Theorem 1](https://arxiv.org/pdf/1502.00769#page=2)。已打开公开论文全文及[期刊书目信息](https://colab.ws/articles/10.1016%2Fj.aim.2018.01.026)，发表于 *Advances in Mathematics* 328 (2018), 1234–1262。出版商全文未能打开。所用特例、系数条件及位移参数已写入色散补证。

2. [Ernvall-Hytönen–Palojärvi，GRH 下的等差数列素数估计，定理 3](https://arxiv.org/pdf/2003.01925#page=2)。已核对相关页面。所需普通素数分布估计也在第一轮及本轮 Fourier 补证中给出 GRH 推导。

3. [Scott D. Hughes, *Two-point Chowla and multiplicative functions at shifted primes*](https://arxiv.org/pdf/2612.15815#page=23)。已打开有关章节，用于张量矩、对称化及好状态检验的方法参考。其固定仿射形式不能直接覆盖本题的移动反射位移。

4. [Wren Aquila, *Möbius and Liouville on prime complements in arithmetic progressions*](https://hexagonmath.org/pdf/2612.00985v1#page=1)。已打开定理及有关章节，用于直线格、标记及模型构造的比较。其定理 A 所列额外假设没有作为输入。

5. [Fouvry–Radziwiłł, *Level of distribution of unbalanced convolutions*](https://arxiv.org/pdf/1811.08672#page=7)。已打开，用于方法比较。由于位移范围不同，没有直接套用其分布定理。

两份 2026 年预印本均按预印本处理。本轮重新给出了所需行列式估计的推导，没有将预印本中的附加猜想视为已证结论，也不主张相关方法的首创性。

Huang–Li 和 Moya 没有作为本轮证明输入。第一轮已经说明，Moya 只打开了记录页，未取得附件全文。

### 有限核验

使用内存中的 Python 程序进行六组精确等式检查。

| 检查内容 | 通过次数 |
|---|---:|
| 互补除数及最小素因子配对 | 50,011 |
| 全除数和与移动尾项 | 108,500 |
| 卷积修正的精确消去 | 41,019 |
| 标记带抽取重数 | 4,566 |
| 色散相位的逆元互反 | 91,658 |
| 行列式格基及相对坐标 | 107,400 |

全部通过。有限检查仅用于排错，不承担渐近证明的作用。

---

## 七、创建的全部文件

工作目录为

`G:\Projects\Ai For Math - Claude\work\goldbach-pure\wsHLB`

第二轮共新增 **10 个 Markdown 文件**。

| 文件 | 内容 |
|---|---|
| [HLB_R2_report.md](./HLB_R2_report.md) | 第二轮主报告及证明链索引 |
| [HLB_R2_determinant.md](./HLB_R2_determinant.md) | 多带标记、行列式、直线格、张量矩及大模数正负质量 |
| [HLB_R2_max.md](./HLB_R2_max.md) | 独立移动端点与特征扭曲 |
| [HLB_R2_dispersion.md](./HLB_R2_dispersion.md) | 色散估计、偶数分支、卷积修正 |
| [HLB_R2_joint.md](./HLB_R2_joint.md) | 两类标记合并、等价剩余断点及模数子族 |
| [HLB_R2_residual.md](./HLB_R2_residual.md) | 最终余项的双边数量界、全范围渐近式及 (A7) |
| [HLB_R2_rank.md](./HLB_R2_rank.md) | 模数标记、切割范数与低秩符号 |
| [HLB_R2_Fourier.md](./HLB_R2_Fourier.md) | 有理弧消去、混合大筛与频率断点 |
| [HLB_R2_dual.md](./HLB_R2_dual.md) | 双侧粗糙的 Goldbach 必要条件 |
| [HLB_R2_model.md](./HLB_R2_model.md) | 分离变量估计的障碍模型及平方根扰动界 |

第一轮的 [HLB_report.md](./HLB_report.md) 保持原样。

本轮没有保存额外的 Python 脚本、缓存或实验数据文件。

---

## 八、最终判断

第二轮最重要的成果是对第一轮 (B) 真正取得了逐模绝对值内部的符号消去，并将全模数上界从 \(NL^2\) 推进至 \(NL^{3/2+\varepsilon}\)。

同时，新的双边估计证明，经过这些消去之后，剩余内部绝对质量仍具有 \(NL^{2-c_0+o(1)}\) 的规模。

**目前最值得继续攻击的是 (A7) 的逐模正负失衡。** 大模数区间合并后的正负总质量已经能够以任意对数精度平衡，真正缺少的是防止这种平衡依赖不同模数之间的相互抵消。

本轮没有证明这一点，因此没有证明任务书的目标，也没有由此证明强 Goldbach 猜想。