# Ji-Lab · 路线 F1 第四轮报告

## 一、结论

**未闭合。** 在只允许 Dirichlet GRH 的条件下，仍未证明逐个充分大偶数的扭曲 Elliott–Halberstam 估计，也未证明平衡 Type II 块的临界 \(o(N/\log N)\) 估计。

不过，本轮取得了五项新增结果。其中最值得优先核验的是前两项。

| 新增结果 | 达到的精度 | 是否依赖第三轮命题 A |
|---|---|---|
| 真素数 \(\ell\) 条件下，固定两端小素因子模式，分别控制两个剩余奇偶符号 | \(NL^{-1-c_\tau}\) | 否 |
| 完整扭曲 EH 在每个多对数长度窗口内的平均估计 | 任意负对数幂，水平趋近 1 | 否 |
| 可变长度标记列表和更小的未标记余部 | \((N/L)\exp(O(\sqrt{\log L}))\) | 是，需核验增量证明 |
| 固定少素因子片的独立估计 | \(NL^{-3/2+\epsilon}\) | 是 |
| HLD 远距相关的加强及与 F1 的临界等价 | 可删频差带扩大到 \(M/L^{B(A)}\) | 高频比较本身不依赖 |

另有一个重要的**逐点算术下界**。在完整 (R5) 中，即使只保留典型素因子分布的 \(k\)，其奇、偶两类正质量仍各自达到 \(N/\sqrt L\) 量级。若把 \(k\) 素数片单独抽出，在全部模数范围内甚至达到 \(\gg N\)。

这说明，最终证明必须利用不同奇偶片之间的抵消。

以下记

\[
L=\log N,\qquad r=\log L,\qquad M=\sqrt N.
\]

本报告中的“已证”指本轮证明稿内给出了推导。新增证明均尚待非作者核验。依赖前轮待核结果的地方单独标出。

完整总稿为 [F1_R4_report.md](./F1_R4_report.md)。

---

## 二、目标与证明链

### 1. 原始归约【引用、已核对】

采用 [Huang–Li 原文第 4–5 页](https://arxiv.org/pdf/2005.03811#page=4) 和 [Moya 修补](https://zenodo.org/records/21939906)，接受 HL0 的归约核验意见。

定义

\[
T_q(y;N)=
\sum_{\substack{n\le y\\n\equiv N\pmod q}}
\Lambda(n)\mu(N-n).
\]

需要证明某个固定 \(\beta>1/2\) 满足，对所有固定 \(A>0\)，

\[
\boxed{
\sum_{\substack{q\le N^\beta\\(q,N)=1}}
\max_{y<N}|T_q(y;N)|
\ll_A NL^{-A}.
}
\]

任意对数精度下，这与对角中心化版本等价。平方模数论证已经在前稿中给出。

本轮始终保留移动截点。没有将只含 \(y=N-1\) 的候选充分靶子当作已核验定理。

### 2. 前轮归约【沿用，部分待非作者核验】

平衡 Type II 块记为

\[
S_q(y)=
\sum_{\substack{
d\ell+qk=N\\
d,\ell\asymp M\\
d\ell\le y}}
\mu(d)\Lambda(\ell)\mu(qk),
\qquad q\asymp M,\quad(q,N)=1.
\]

这里 \(j=1\)。

第三轮的标记命题 A、D 和典型集合归约，将临界问题缩小到

\[
\sum_q\max_{y<N}
|S_q(y;\mathcal C_\tau)|=o(N/L).
\]

第三轮已得到的单块上界是 \(NL^{-1+\epsilon}\)。本轮进一步缩小了这个误差，但仍未跨过临界线。

---

## 三、最主要的新结果：真素数条件下的双边奇偶均衡

详细证明见 [F1_R4_cov.md](./F1_R4_cov.md) 和 [F1_R4_parity.md](./F1_R4_parity.md)。

### 3. 联合小素因子分布【已证，独立于命题 A】

取

\[
P_z(x)=\prod_{p\le z}p^{\min(2,v_p(x))},
\qquad
z=M^{c_A\log r/r}.
\]

对固定 \(q\asymp M\)、任意 \(y<N\)，在真实素数 \(\ell\) 的解集上，用 \(\log\ell\) 作权。

本轮证明了对任意有界函数 \(F\)，一致有

\[
\begin{aligned}
&\sum_{\substack{d\ell+qk=N\\d\ell\le y\\
                   \ell\text{ 为素数}}}
(\log\ell)F(P_z(d),P_z(k))\\
&\qquad =
B_{q,y}\,\mathbb E_q F(D_z,K_z)
+O_A(ML^{-A}).
\end{aligned}
\tag{P1}
\]

这里的局部模型有明确形式。

- 当 \(p\nmid q\)，取模 \(p^2\) 的均匀变量 \(\xi\)，分别读取 \(\xi\) 与 \(N-\xi\) 的截断赋值。
- 当 \(p\mid q\)，\(d\) 为单位，\(k\) 取均匀赋值。
- 不同素数之间独立。

证明使用真实 \(\Lambda\) 的 Vaughan 恒等式、无权整数区间的 Fourier 展开、逆元加性能量和约数反演。

特别地，这一步明确使用了任务书所强调的无权算术结构。

该模型允许加入平方自由和互素条件，却不能直接延伸到所有大素因子的奇偶。

### 4. 两个奇偶边际分别均衡【已证，独立于命题 A】

这是本轮最接近断点 B 的新增结果。

取固定 \(0<\tau<1/20\)，令

\[
w=\exp(L^{1-4\tau}),
\qquad
\eta_d=\mu(d/P_w(d)),\quad
\eta_k=\mu(k/P_w(k)).
\]

在第三轮真正的 \(\mathcal C_\tau\) 上，把解按下列状态细分。

- \(P_w(d)\) 的完整取值。
- \(P_w(k)\) 的完整取值。
- \(d,\ell,k\) 各自的细区间编号，每个坐标允许至多 \(\lfloor w\rfloor\) 段。

记这些状态为 \(\sigma\)。

对 \(x=d\) 和 \(x=k\) **分别**证明了

\[
\boxed{
\sum_q\sum_\sigma\max_{y<N}
\left|
\sum_{\substack{
d\ell+qk=N,\ d\ell\le y\\
\mathcal C_\tau,\ \sigma}}
(\log\ell)\eta_x
\right|
\ll_\tau NL^{-1-\tau^2/3000}.
}
\tag{J11}
\]

这里隐含实际非零项所需的平方自由、互素限制。

这个结果有三个重要之处。

1. \(\ell\) 始终是真素数。
2. 最大截点和绝对值已经移入逐状态求和。
3. 两侧各自都只剩至多 \(6\tau\log\log N\) 个未知素因子。

**证明机制。** 对待估符号所在的一侧，从更大的素数区间抽出一个素因子。另一侧的小素因子模式用短约数展开。

交换 \(q\) 和 \(\ell\) 的角色后，两种方向都可以归入本工作区 F1_BC 的 (B4)。

其中的主要外部输入是 [Bettin–Chandee 定理 1](https://arxiv.org/pdf/1502.00769#page=2)。适用的模数在本轮为 \(N^{1/2+o(1)}\)，保留了该估计所需的指数余量。

为允许大量细区间，本轮另用了截短多项式

\[
J_*(x)=
\sum_{j=1}^{m_0}(-1)^{j-1}
\binom{\omega_*(x)}j .
\]

它使中心项可以展开成短约数的 Möbius 和，在 GRH 下获得固定幂省，避免细分格子的数量耗尽中心误差。

### 5. 两边均衡以后留下什么【断点】

写

\[
a=P_w(d),\qquad c=P_w(k).
\]

设 \(T_{q,y,\sigma}\) 是格子中的真实正质量，以它归一化，定义

\[
m_1=\mathbb E_\sigma\eta_d,\qquad
m_2=\mathbb E_\sigma\eta_k,
\]

及

\[
\Gamma_{q,y,\sigma}
=\operatorname{Cov}_\sigma(\eta_d,\eta_k).
\]

则

\[
\mathbb E_\sigma(\eta_d\eta_k)
=\Gamma_{q,y,\sigma}+m_1m_2.
\]

(J11) 已经足以删去 \(m_1m_2\)。

因此，剩余的临界估计精确为

\[
\boxed{
\sum_q\max_{y<N}
\left|
 \sum_\sigma
 \mu(a)\mu(c)\,
 T_{q,y,\sigma}\Gamma_{q,y,\sigma}
\right|
=o(N/L).
}
\tag{J8}
\]

这就是本轮得到的最明确的断点 B。

在每个格子内，两个符号各自均衡，仍然允许它们完全同向或完全反向。因此两个单边估计不能相乘得到 (J8)。

这个逻辑障碍已经被精确定位。

---

## 四、对第三轮命题 A 的增强

详细证明见 [F1_R4_moment.md](./F1_R4_moment.md)。

### 6. 可变列表长度【已证稿，依赖第三轮有限矩】

第三轮每个带使用相同长度的素数列表。本轮将其改成随带号变化。

令

\[
U=\frac{\sqrt L}{r^4},\qquad
w_i=2^{-i}U,
\]

取 \(w_i\ge r^4\) 的全部带

\[
\mathcal P_i=
\{e^{w_i}<p\le e^{2w_i}:p\nmid N\}.
\]

定义

\[
V(x)=\sum_{\mathcal P_i\text{ 被 }x\text{ 占据}}(i+1).
\]

使用列表长度 \(J_i+1=2^{i+1}\)。

本轮证明稿得到，对任意固定 \(A\)，存在固定 \(C_A\) 使

\[
\boxed{
\sum_q\max_y
|S_q(y;\max(V(d),V(k))\ge C_A r)|
\ll_A NL^{-A}.
}
\tag{Q1}
\]

关键参数为

\[
R=\lfloor\sqrt L\rfloor,\qquad
H=\sum_i2w_i(J_i+1).
\]

在抽取规则下同时满足

\[
H=o(R),\qquad RH=o(L).
\]

前者用于吸收格内状态维数，后者用于有限矩向算术矩的转移。

### 7. 未标记余部的精确正量【已证稿】

对

\[
\Omega=\{\max(V(d),V(k))<Cr\}
\]

得到逐项绝对质量上界

\[
\boxed{
\mathcal M_C\le
\frac NL
\exp\left(
 (2\pi\sqrt{C/3}+o(1))\sqrt r
\right).
}
\tag{Q4}
\]

因此整个平衡块达到

\[
\boxed{
\sum_q\max_y|S_q(y)|
\ll
\frac NL\exp(O(\sqrt{\log\log N})).
}
\]

相比第三轮的 \(NL^{-1+\epsilon}\)，控制了原来没有显式写出的损失。

更重要的是，(Q4) 中的指数常数在 HLD 共同单位块上也可以达到。证明利用 (P1) 和互异整数分拆计数。

因此，继续对这一余部直接取绝对值，不能得到 \(o(N/L)\)。

### 8. 未知素因子数进一步缩小【已证稿】

将 (Q1) 与本轮双边估计结合，改取

\[
w=\exp\big(L e^{-4b\sqrt r}\big).
\]

对任意固定 \(D>0\)，选取充分大的 \(b=b(C,D)\)，可以用

\[
O_D\left(\frac NL e^{-D\sqrt r}\right)
\]

的代价，把未知素因子数量限制为

\[
\boxed{
1\le \omega(d/P_w(d)),\
\omega(k/P_w(k))
\le C_D\sqrt{\log\log N}.
}
\tag{J2}
\]

两端的素因子分布偏差窗口也由固定比例 \(\tau r\) 缩小到

\[
O_D(r^{3/4}).
\]

两个边际均衡达到相同误差精度。

注意这里的 \(e^{-D\sqrt r}\) 仍然不能当作任意 \(L^{-A}\)。所以这是临界弱靶子的增强归约。

---

## 五、少素因子 \(k\) 的问题

详细证明见 [F1_R4_prime.md](./F1_R4_prime.md) 和 [F1_R4_lower.md](./F1_R4_lower.md)。

### 9. 让另一侧承担标记【已证稿，依赖第三轮有限矩】

本轮落实了用户提出的方向 (a)，并结合方向 (b)。

对任意 \(|f|\le1\)，证明稿给出

\[
\begin{aligned}
\sum_q\max_y\Bigg|
\sum_{\substack{d\ell+qk=N\\d\ell\le y\\W(d)\ge K_0}}
&\mu(d)\Lambda(\ell)\mu(qk)\\
&\times f(k/P^+(k))
\Bigg|
\ll_A NL^{-A}.
\end{aligned}
\tag{C1}
\]

交换 \(d,k\) 后亦成立。

这里 \(P^+(k)\) 为最大素因子。

特别地，取 \(f=1_{\{1\}}\) 对应素数片，取 \(f=1_{\mathbb P}\) 对应半素数片。

证明中解决了直接把 \(\mu(k)\) 换成常数所出现的主特征问题。将真权分成一个匹配小模分布的局部模型，以及扣除该模型后的差权。差权走有限矩，模型走短素因子色散。

再对缺少另一侧标记的余部使用正筛，可得

\[
\boxed{
\sum_q\max_y
|S_q(y;\omega(k)=j_0)|
\ll_{j_0,\epsilon}NL^{-3/2+\epsilon}
}
\tag{C3}
\]

其中 \(j_0\ge1\) 固定。指定 \(\omega(d)=j_0\) 同样成立。

所以，在平衡 Type II 单块内，单独指定一端为素数、两个素数的乘积，或任意固定个不同素因子的乘积，已经能够支付 \(\log q\)。

进一步，若

\[
\omega(k)\le\lambda\log L,
\]

有上界

\[
NL^{-3/2+\lambda(1-\log\lambda)+\epsilon}.
\tag{C8}
\]

当 \(\lambda(1-\log\lambda)<1/2\) 时仍足够。

### 10. 完整 (R5) 的素数片存在逐点下界【已证，独立于命题 A】

这是本轮另一个重要发现。

必须区分完整的 \(\Lambda(n)\mu(N-n)\) 和分解后的单个 Type II 块。

取

\[
\sqrt N L^{B_*}\le Q\le N^{1-\delta},
\]

其中 \(B_*\) 为充分大的绝对常数。定义

\[
A_j(N,Q)=
\sum_{\substack{Q<q\le2Q\\(q,N)=1}}
\left|
\sum_{\substack{qk<N\\W(k)=0\\\omega(k)=j}}
\Lambda(N-qk)\mu(qk)
\right|.
\]

本轮证明，对每个充分大偶数 \(N\)，每个固定 \(j\ge1\)，

\[
\boxed{
A_j(N,Q)\gg_{\delta,j}
\frac NL(\log L)^{j-1}.
}
\tag{L4}
\]

特别地，

\[
A_1(N,Q)\gg N/L,\qquad
A_2(N,Q)\gg (N/L)\log L.
\]

证明的核心是固定平方自由的 \(k\asymp N/Q\)，其全部素因子大于 \(\exp(\sqrt L)\)。利用 GRH 对模 \(kb^2\) 的素数分布进行估计，同时展开 \(\mu^2(q)\)，得到

\[
\sum_{\substack{Q<q\le2Q\\
q\text{ 平方自由}\\
(q,kN)=1\\
N-qk\text{ 素数}}}
\log(N-qk)\gg Q.
\tag{L6}
\]

随后构造指定素因子个数的 \(k\)。

因为每个固定 \(j\) 在逐模内部符号相同，以上是实际有符号分片取模后的下界。

将 \(j=1\) 在任意固定的指数区间

\[
1/2<\beta_1<\beta_2<\beta
\]

内求和，得到素数片的模数绝对和

\[
\boxed{\gg N.}
\]

因此，完整 (R5) 的素数片不能独立取得任意对数节省，甚至不能独立取得 \(o(N)\)。

### 11. 真正典型的 \(k\) 也存在同样问题【已证】

对

\[
|j-1-r/2|\le\sqrt r
\]

的整个中央窗口，进一步得到

\[
\boxed{
A_j(N,Q)\gg_\delta\frac{N}{\sqrt{Lr}}.
}
\tag{L7}
\]

把计数按奇偶分别合并，每一种都达到

\[
\boxed{\gg_\delta N/\sqrt L.}
\]

而且可以同时要求

\[
\begin{aligned}
|\nu_k(s)-(s-1/2)_+r|&\le\tau r,\\
|\nu_q(s)-sr|&\le\tau r
\end{aligned}
\qquad(0\le s\le1).
\tag{L8}
\]

这说明第三轮 (R4) 的正质量对数指数，在上述模数范围内确实已经达到。

即使只留下典型分布，仍然必须使用联合奇偶信息。

### 12. 真正平方根块的下界【已证】

在 \(Q\asymp\sqrt N\) 的准确平衡区域，(L6) 的逐点 GRH 误差无法直接吸收。

但通过真实素数构造和 Selberg 上筛，本轮证明每个大尺度都有正比例偶数分别满足

| 孤立的真实算术片 | 下界 |
|---|---:|
| 完整 \(\Lambda\) 目标中的 \(k\) 素数片 | \(\gg N/L\) |
| HLD 单位块中 \(d,k\) 同时为素数的 Type II 片 | \(\gg N/L^2\) |

见 (L1)。

第二项说明即使在 Type II 内，也不能要求所有双少素因子片都分别取得任意对数精度。

它与只指定一端的 (C3) 完全相容。

---

## 六、与 HLD 第三轮结果的关系

已读取授权的 `HLD_r3.md`，包括第 18–20 节及 (125)、(141)。

详细推导见 [F1_R4_link.md](./F1_R4_link.md) 和 [F1_R4_far.md](./F1_R4_far.md)。

### 13. 是否为同一个对象【已证】

答案是，**在相同区间和单位条件下，属于同一个算术相关问题。**

取 HLD 的

\[
I=[.75M,.8M],\qquad
\mathcal Q=\{q\in I:\mu^2(q)=1,(q,N)=1\}.
\]

将 F1 的真实解和除去外部符号 \(\mu(q)\)，记为 \(B_q(y)\)。

用 Mellin 对偶估计 HLD 插值中的低频，并用 Parseval 恢复整数点，得到

\[
\max_{q,y}|B_q(y)-S_q^{\rm HLD}(y)|
\ll M^{.98+o(1)}.
\tag{B4.2}
\]

这里使用 HLD 的低频截断 \(M^{.96}\)。

因此，HLD 的高频相关与 F1 的真实联合符号只相差一个固定幂省。

一般的 F1 块还需要处理

\[
g=(d,N)=(k,N)
\]

引起的非单位分层。这部分不能由 HLD 的单个单位块自动覆盖。

### 14. 扩大可剔除的频差范围【已证】

HLD (125) 原来允许删除长度约 \(M^{.92}\) 的频率差带。

本轮将其扩大为

\[
\boxed{
|\mathcal J_q|\le M/L^{B(A)}.
}
\tag{F4.12}
\]

频带中心可以逐 \(q\) 自由选择，误差仍为

\[
O_A(M^3L^{-A}).
\]

保留 HLD 的三个算术远距条件及逐模移动截点。

### 15. 临界尺度的无损等价【已证】

记加强后的远距相关在固定 \(q\) 上为 \(\mathcal D_q\)。

本轮将误差加强至

\[
\sum_{q\in\mathcal Q}
\left|\mathcal D_q-|B_q(y_q)|^2\right|
\ll_A M^3L^{-A}.
\tag{B4.8}
\]

利用

\[
|\sqrt{|z|}-b|^2\le |z-b^2|,
\]

得到

\[
\sum_q
\left|\sqrt{|\mathcal D_q|}-|B_q(y_q)|\right|
\ll_A NL^{-A}.
\tag{B4.9}
\]

所以对应的临界必要充分条件是

\[
\boxed{
\sup_{\mathbf y}
\sum_{q\in\mathcal Q}\sqrt{|\mathcal D_q|}
=o(N/L).
}
\tag{B4.10}
\]

普通二次矩的

\[
\sum_q\mathcal D_q=o(M^3/L^2)
\]

是充分条件。仅凭已有上确界，临界尺度下的反向推导仍有损失。

### 16. 对 HLD 绝对值障碍的进一步局部化【已证稿】

即使限于本轮的未标记集合，再限于两个奇偶边际都近乎均衡的格子，最后删除三个算术近对角，剩余真实解对的绝对质量仍至少为

\[
\boxed{
\frac{M^3}{L^2}
\exp\left(
(4\pi\sqrt{C/3}+o(1))\sqrt r
\right).
}
\tag{J13}
\]

因此，HLD (141) 所发现的取绝对值障碍，在本轮进一步缩小后的集合上仍然存在。

---

## 七、一项独立的新结果：每个短窗口内的完整扭曲估计

详细证明见 [F1_R4_far.md 第七节](./F1_R4_far.md)。

### 17. 短窗口平均【已证，独立于第三轮命题 A】

对任意固定 \(A>0\)，存在固定常数 \(B,C\)，令

\[
H=\lceil L^B\rceil,\qquad
R=\exp\left(C\frac{(\log L)^2}{\log\log L}\right).
\]

本轮证明稿得到

\[
\boxed{
\sum_{N\le x<N+H}
\sum_{q\le N/R}
\max_{y<x}
\left|
\sum_{\substack{n\le y\\n\equiv x\pmod q}}
\Lambda(n)\mu(x-n)
\right|
\ll_A HNL^{-A}.
}
\tag{F4.13}
\]

这个结果满足以下条件。

- 适用于每个充分大的窗口起点 \(N\)。
- 保留移动截断。
- 包含 \(q=1\)。
- 甚至可以保留非互素模数。
- 覆盖任意固定水平 \(\vartheta<1\)。
- 可以限制到偶数 \(x\)。

证明的四个核心步骤为

1. 将任意短弧上的 Fourier 二次矩转成 Mellin 多项式二次矩。
2. 在小频率使用 GRH 的 Möbius 特征和估计。
3. 在大频率剥离最大素因子，并单独处理主特征极点。
4. 用局部弧对偶和离散 Parseval 恢复短窗口内的移位平均。

同样的估计允许用固定数列 \(F(n)\) 替换 \(\Lambda(n)\)，只要求

\[
\sum_{n\le2N}|F(n)|^2\ll NL^{O(1)}.
\]

### 18. 推论【已证稿】

结合前稿 F1_proof.md (8)，取 \(\sigma=3/4\)，对任意固定 \(A\)，可以选取充分大的 \(B\)，使

\[
\sum_{\substack{N\le x<N+L^B\\2\mid x}}
|\mathcal R_2(x)-x\mathfrak S(x)|
\ll_A L^B NL^{-A},
\]

其中 \(\mathcal R_2(x)\) 是带对数权的有序两素数表示数。

这给出每个多对数短窗口内的任意对数精度平均结论。

**限制仍然非常明确。** 窗口长度指数 \(B\) 随精度 \(A\) 增大。不能通过先固定窗口再任意提高精度，排除指定的 \(x=N\) 为例外。

本轮还在 (F4.17) 给出任意 \(F\) 版本的近端下界，说明上述一般系数估计中的模数门槛量级有实质限制。该下界没有反驳真实 \(\Lambda\) 的原始目标。

---

## 八、第一个未证估计与已知开放问题

### 19. 临界断点【未证】

目前最小的临界断点是

\[
\boxed{
\sum_q\max_{y<N}
\left|
\sum_\sigma
\mu(a_\sigma)\mu(c_\sigma)
T_{q,y,\sigma}
\operatorname{Cov}_{q,y,\sigma}
(\eta_d,\eta_k)
\right|
=o(N/L).
}
\]

在本轮加强的典型集合上，每端剩余未知素因子只有

\[
O(\sqrt{\log\log N})
\]

个。

目前上界为

\[
\frac NL\exp(O(\sqrt{\log\log N})).
\]

因而在正量达到的最坏尺度上，需要进一步获得足以克服该指数损失的真实联合抵消。

### 20. 任意对数精度的断点【未证】

对于任意 \(A\)，仍然需要

\[
\boxed{
\sum_q\max_{y<N}
\left|
\sum_{\substack{
d\ell+qk=N\\
d\ell\le y\\
\max(V(d),V(k))<C_A r}}
\mu(d)\Lambda(\ell)\mu(qk)
\right|
\ll_A NL^{-A}.
}
\]

这里必须恢复完整未标记余部。

只证明典型集合上的临界抵消，不自动给出这条全精度估计。全部模数水平上的原始 (R5) 还需要处理其他尺度和各个 Vaughan 子块的合并。

### 21. 是否等价于某个已知开放问题

**目前没有建立与某个经典开放猜想的双向等价。**

可以确定的关系如下。

- 与 HLD (125) 在共同单位块上的远距目标，已经建立上述精确等价。
- 与固定移位二点 Chowla 存在相似的奇偶障碍，但这里还包含随 \(N\) 变化的模数、双线性方程、真实素数权及逐模截点。
- 完整扭曲 EH 配合普通分布输入足以推出充分大偶数的 Goldbach。没有证明 Goldbach 反推本轮的联合协方差估计。
- 普通 EH 或单列 GRH 界没有提供目前缺少的双边符号相关信息。

我核读了 [Hughes 预印本第 43 页 Remarks 41–42](https://arxiv.org/pdf/2612.15815#page=43)，其中关于标记带范围及未标记整数抵消的讨论，与本轮遇到的限制相近。该预印本仅用于比较和启发，没有作为已发表定理调用。

---

## 九、核验建议与实际查阅来源

建议优先独立核验以下三组。

1. **(P1)、(J3)、(J9)–(J11)**  
   检查真实素数条件下交换模数、标记多项式、细区间及独立截点。这组不需要等待第三轮有限矩核验结束。

2. **(F4.2)–(F4.7)、(F4.13)**  
   检查局部弧二次矩、最大素因子分解、主极点及接近水平 1 的参数。这是独立的完整扭曲估计平均结果。

3. **(L4)–(L8)**  
   检查完整目标的逐点素数片及典型奇偶质量下界。这组能直接排除一类错误的后续分片策略。

有限矩部分再依次核验 (Q1) 的可变列表版本、(C4)–(C6) 的局部模型及比较项。

本轮实际核读了 Huang–Li 原文、Moya 的记录页和已有本地 PDF 第 6、12 页、Bettin–Chandee 定理 1，以及 [Pascadi 第 12 页引理 3.8](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/D8E4EE07BDAA6D41CCD8C5455D81CD7A/S0010437X2500747Xa.pdf/smooth_numbers_in_arithmetic_progressions_to_large_moduli.pdf#page=12) 的完整 Kloosterman 和界。

Moya 在线 PDF 直链本轮打开失败，使用工作区已有副本。Maynard 牛津库链接本轮重开失败，相关旧稿的输入仍需按原核验记录检查。未打开转引的 IK 原书。未读取 HLD 工作目录，也未另开未经授权的 `HLF1_r3.md` 副本。

---

## 十、本轮创建的全部文件

共 **9 个文件**，均位于指定的 `wsHLF1` 工作目录。

| 文件 | 内容 |
|---|---|
| [F1_R4_report.md](./F1_R4_report.md) | 第四轮总报告与证明索引 |
| [F1_R4_cov.md](./F1_R4_cov.md) | 双边条件均衡、协方差归约、远距正质量下界 |
| [F1_R4_parity.md](./F1_R4_parity.md) | 联合小素因子模型、单边符号及双重投影 |
| [F1_R4_moment.md](./F1_R4_moment.md) | 可变标记列表、互异分拆与余部精确指数 |
| [F1_R4_prime.md](./F1_R4_prime.md) | 最大素因子局部模型和少素因子片独立估计 |
| [F1_R4_lower.md](./F1_R4_lower.md) | 真实素数片、典型奇偶片的算术下界 |
| [F1_R4_link.md](./F1_R4_link.md) | 与 HLD (125) 的等价及误差比较 |
| [F1_R4_far.md](./F1_R4_far.md) | 扩大远距删带、短窗口完整扭曲估计及限制 |
| [F1_R4_check.py](./F1_R4_check.py) | 有限恒等式核验程序 |

指定 Python 环境实际运行结果：

| 核验项目 | 通过数量 |
|---|---:|
| (J10) 标记展开 | 98,272 |
| (J4) 同余换元 | 615,472 |
| (J8) 协方差恒等式 | 350 个格子 |

这些数值测试只验证有限恒等式，不能替代渐近估计的证明。

---

**第四轮最终判断：** 第三轮确定了必须控制哪些典型整数。本轮进一步证明了，在真素数条件下，即使固定两端大量小素因子信息，剩余两个奇偶符号仍能分别均衡；同时证明典型奇、偶两类都具有不可忽略的真实算术质量。

现在缺少的是这两个已经分别均衡的符号之间的联合抵消，即 (J8)。该步尚未证明，故本轮仍不能计为终局闭合。