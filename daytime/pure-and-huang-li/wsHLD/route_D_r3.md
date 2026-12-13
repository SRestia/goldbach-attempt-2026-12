# 路线 D 第三轮　固定偶数上的高频扭曲与 Kloosterman 分数

本轮只处理 [第二轮续稿](./route_D_typeII.md) 式 (36) 及其平衡块 (37)。下文 \(N\) 始终是一个给定的充分大偶数，\(M=\sqrt N,\ L=\log N,\ e(t)=\exp(2\pi i t)\)。允许 Dirichlet GRH，包括 \(\zeta\)。\(N^{o(1)}\) 的界指对任意固定 \(\epsilon>0\) 可付 \(O_\epsilon(N^\epsilon)\)。所有复对偶系数均可随 \(N\) 变化。自作二进分块时默认 \(q\sim Q\) 为 \(Q\le q<2Q\)，包含 \(Q=q=1\)，其他变量同理。引用定理的半开区间按原文处理，可用固定倍相邻区间及零延拓调节端点。本文不取 \(N\) 的平均，不调用特定外部符号的结论。

## 读法和结论

**未闭合。** 仍缺 (62)，等价地缺 (120) 或 (125) 中远离四个对角后的相关估计。这里的等价只针对平衡块。第二轮的完整 (36) 还含其他尺度与逐模移动截点。以下给出证明与失败位置，不把局部幂省算作达标。

| 想核对的结论 | 位置 | 状态 |
|---|---|---|
| 原始联合和、精确互反、换元时如何处理非单位元 | §1 的 (38)–(41) | 恒等式 |
| 还缺哪一条 Kloosterman 估计 | §6 的 (62)，§20 的 (120)、(125) | **断点** |
| 经典 DI 与改进版逐项差多少 | §§6.2、7.3、10.2 | 原式代入最大项 \(N^{3/2+o(1)}\)，合并后 \(N^{9/8+o(1)}\) |
| 固定 \(r,a\) 做素数和，或直接做 Möbius 逆元和 | (53)，§§21–24 的 (126)、(130)、(134) | 单边已证，恢复全体频率仍不够 |
| 任取原 \(r\)、任取重排 \(b\)、移动窗口、二次相关差带 | (57)、(92)–(96)、(121)、(125)、§26、(143)–(144) | 所列范围已证，含移动截点 |
| 高频两边各自的能量与真实逐解绝对量 | (80)、(116)、(123)、(133)、(137)、(141)–(142) | 上下界或带误差主项已证 |
| 对平衡块再作两次色散和短因子分解 | §§15–17 的 (100)、(101)、(108)、(112) | 三项约化已证，第一项仍难，另两项已省约一个对数 |
| 对整式 (36) 也成立的子范围 | §§2、3、8、9、14.3 | 明确区分原高频、补回小项后的等价表示 |
| 算术、傅里叶和 CRT 的核验 | 文末 | 只验证有限恒等式 |

最重要的三个比较如下。

* 对真实 \(W\) 先求完所有逆元频率，再逐 \(d\) 取绝对值，得到 \(\asymp N(\varphi(N)/N)^2\)。目标把绝对值放到 \(d\) 求和外面，要求 \(O_A(NL^{-A})\)。在 \(N=2^m\) 上，前者确有 \(N\) 量级。
* DI 的 \(1/8\) 是指定的合法谱估计和已证系数范数相乘时的幂差。直接保留解集给最坏 \(O(N)\)，比这个谱上界小。本文不声称已有方法的普遍下限是 \(N^{9/8}\)。
* (125) 可在同一条相关和内同时去掉三个物理近对角和一条重排频率差带。其余多数删减属于不同坐标表达，不能逐个相减后把结论合并。

文中“已证”指下文在任务许可的 GRH 下给出推导。显式引用的外部输入随相应公式列出。“第一稿”指本目录的 [route_D_proofs.md](./route_D_proofs.md)，“第二轮”指 [route_D_typeII.md](./route_D_typeII.md)。\(N^{o(1)}\) 只与固定幂差配合，不能代替对数幂估计。

## 1. 目标与两种精确换元

### 1.1 平衡块

记 \(I=[3M/4,4M/5]\)，\(P=\lceil M\rceil\)，\(\mathcal Q=\{q\in I:(q,N)=1,\ \mu^2(q)=1\}\)。取固定 \(w\in C_c^\infty((0.4,0.7))\)，在 \([0.45,0.584]\) 上为 1。令
\[
 u_d=\mu(d)1_{d\in I,(d,N)=1},\qquad
 v_\ell=\Lambda(\ell)1_{\ell\in I,(\ell,N)=1},\qquad
 m_q(k)=\mu(k)1_{(k,qN)=1}w(k/M).
\]
因 \(0.45M\le(N-d\ell)/q<0.584M\)，所有实际解的 \(w\) 均为 1。原外面的 \(\mu(q)\) 已吸收到任意 \(|\beta_q|\le1\) 中。记
\[
 A_q(a)=\sum_{k=1}^{P}m_q(k)e(-ak/P),\quad
 \mathcal H=\{a\bmod P:|a|>M N^{-0.02}=M^{0.96}\}.
\]
频率取平衡代表元。固定 \(q\)，设
\[
 C_{qr}(a)=\sum_{(d,q)=1}u_d e(rN\bar d/q)
 \sum_\ell v_\ell e\left(-\frac{r\ell}q-\frac{ad\ell}{qP}\right).
\]
平衡高频块的目标等价于对所有 \(\beta\) 有
\[
 \left|\mathscr S_{\rm hi}(\beta)\right|=
 \left|\sum_{q\in\mathcal Q}\frac{\beta_q}{qP}
 \sum_{a\in\mathcal H}A_q(a)e(aN/(qP))
 \sum_{r\bmod q} C_{qr}(a)\right|\ll_A NL^{-A}. \tag{38}
\]
这儿先处理原 (37) 的 \(y=N-1\)。下文需要独立截点的地方会明确引入。对全频，精确还原为
\[
 \mathscr S(\beta)=
 \sum_{q\in\mathcal Q}\beta_q
 \sum_{d\ell+qk=N}u_d v_\ell m_q(k).
\]
第二轮 §8.1 给
\(\sup_\beta|\mathscr S-\mathscr S_{\rm hi}|\ll N^{0.99+o(1)}\)。
确实，对 \(T\ge1\)，\(\sum_{|a|\le T}|A_q(a)|^2\ll M^{1+o(1)}(1+T)\)。另侧按解的 \(k\) 合并，每个 \(k\) 的系数 \(\ll N^{o(1)}\)，Parseval 后平方和至多 \(M^{2+o(1)}\)。在 (38) 全部 \(r\) 都保留时，可以从全频估计减去此项。截断 \(r\) 时不能直接照做。

### 1.2 逆元互反和频率重排

用户建议的互反给
\[
 e(rN\bar d/q)=e(-rN\bar q/d)\,e(rN/(qd)).
 \tag{39}
\]
这是整数逆元恒等式。当 \(|r|\asymp M\) 时，末项在尺度 \(d/M,q/M\) 上的相位变化为 \(O(M)\)，不能把它当作常数级导数的光滑因子。

还有一种没有这个导数问题的代换。对每个 \(d\) 改用 \(r\equiv b d\bmod q\)，在所有 \(r\) 上是双射。此时
\[
 \frac1q\sum_{r\bmod q}C_{qr}(a)
 =\frac1q\sum_{b\bmod q} e(bN/q)
 \sum_{d,\ell}u_dv_\ell e\left(-\left(\frac bq+\frac{a}{qP}\right)d\ell\right). \tag{40}
\]
右侧可补进 \((d,q)>1\) 的项，因为它们完整求 \(b\) 后为零。若先对 \(b\) 作了截断，这个补项不再自动为零。以下明确采用**先补项、后截频**的分解。定义
\[
 G(\alpha)=\sum_{d,\ell}u_d v_\ell e(-\alpha d\ell),\qquad
 \alpha_{qba}=(bP+a)/(qP)\bmod1 .
\]
于是 (38) 的和本身精确变成
\[
 \mathscr S_{\rm hi}(\beta)=
 \sum_{q\in\mathcal Q}\frac{\beta_q}{qP}
 \sum_{a\in\mathcal H,\ b\bmod q}
 A_q(a)e(N\alpha_{qba})G(\alpha_{qba}). \tag{41}
\]
每个 \(q\) 的全频网格没有重数。特别地，\(G\) 已与 \(q\) 无关。以下将分别研究原 \(r\) 和重排后 \(\alpha\) 的可删范围，两种切分不能用集合并集直接拼接。

## 2. 一个固定 \(N\) 的有理数邻域估计

### 2.1 双线性块的局部能量

令 \(QK\ll N,\ 1\le Q,K\le 2N\)。正整数变量均在对应二进区间内，允许截短。对任意 \(|z_q|\le1\) 和逐 \(q\) 的整数区间 \(J_q\)，考虑
\[
 F(\alpha)=\sum_{q\sim Q}z_q
 \sum_{k\sim K,\ k\in J_q}
 \mu(k)1_{(k,qN)=1}e(-qk\alpha).
\]
允许再在 \(k\) 上乘固定的光滑尺度权或截短区间。若 \(\mathcal D\subset[1,M]\cap\mathbb N,\ B\ge1\) 为至多多项式大小的数，令
\[
 \mathfrak U(\mathcal D,B)=
 \bigcup_{s\in\mathcal D}\ 
 \bigcup_{b\bmod s}^{*}
 \{\alpha\in\mathbb R/\mathbb Z:\|\alpha-b/s\|\le B/(sM)\}.
\]
则有
\[
 \boxed{\displaystyle
 \int_{\mathfrak U(\mathcal D,B)} |F(\alpha)|^2\,d\alpha
 \ll N^{o(1)}\sum_{s\in\mathcal D}
 \left(s+\frac{B QK}{M}+Q\right).
 } \tag{42}
\]
常数对任意固定多项式范围一致。证明只需 GRH 下的扭曲 Möbius 和界，以及全部特征的初等混合均方。

**首先分离截点。** 逐 \(q\) 的上下界改为半整数，对 \(k\) 的区间用截断 Perron 或 [第二轮 §3.3](./route_D_typeII.md) 的对数正弦核分离。整数阈值在 \(O(N)\) 以内，\(|\log(\text{比值})|\gg1/N\)，取高度 \(N^{30}\) 即足。得到 \(O(L)\) 的总变差代价，\(z_q\) 仍可任意，\(k\) 上只多出 \(k^{it_0}\)，\(|t_0|\le N^{30}\)。也可先对固定的光滑权作分部求和。端点分离用 Minkowski，不需要假设端点慢变。

**三个基本界。** 在 GRH 下，对任意多项式大小的模数、互素附加参数和实频率，有
\[
 \sum_{\substack{u\sim U\\(u,E)=1}}\mu(u)\chi(u)u^{it}
 \ll \sqrt U N^{o(1)}. \tag{43}
\]
这来自 [He–Huang，引理 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740?download.pdf=#page=4) 的倒 \(L\) 界以及半整数 Perron 移线，见第一稿 (3)。把 \((u,E)=1\) 并入非本原特征，虚部平移 \(t\) 即可。对任意模 \(\rho\)、长度尺度 \(V\) 和 \(|z_v|\le1\)，
\[
 \sum_{\chi\bmod\rho}\int_{-T}^T
 \left|\sum_{v\sim V}z_v\chi(v)v^{it}\right|^2dt
 \ll V(\rho T+V\log(2V)),\qquad T\ge1 . \tag{44}
\]
展开并用正交，只有 \(v_1\equiv v_2\bmod\rho\)。对角为 \(O(\rho TV)\)，差为 \(l\rho\ne0\) 的积分 \(\ll V/(|l|\rho)\)，即可求和。最后，任意角色的 Gauss 和 \(|\tau_\rho(\chi)|\le\sqrt\rho\)。这由本原 Gauss 和公式和对多余素因子的容斥得出，非本原情形只有导子以外的商平方自由且与导子互素时可能非零。

**固定分母和公因子。** 暂固定 \(s\)，写 \(\alpha=b/s+\theta/(QK)\)，因而 \(|\theta|\le BQK/(sM)\)。令 \(T=1+BQK/(sM)\)。展开 \(1_{(q,k)=1}\) 为 \(w\mid(q,k)\) 的 Möbius 容斥，置 \(q=wv,\ k=wu\)，仅平方自由的 \(w\) 需要考虑。取 \(c=(s,w^2),\ m=s/c\)，再逐项分
\[
 a_1=(v,m),\quad a_2=(u,m/a_1),\quad
 v=a_1 v',\quad u=a_2u',\quad \rho=m/(a_1a_2).
\]
\(v',u'\) 均为模 \(\rho\) 的单位，其余精确公因子限制分别在各自一侧。若 \(\mu(wa_2u')\ne0\) 则可取出 \(\mu(wa_2)\)，只留 \(\mu(u')\) 和 \((u',wa_2N)=1\)。记
\[
 V=Q/(wa_1),\qquad U=K/(wa_2),\qquad
 X=QK=w^2a_1a_2UV.
\]
空区间可删，常数级尺度无影响。分数相位变成 \(e(-b(w^2/c)u'v'/\rho)\)，其中 \(w^2/c\) 与 \(\rho\) 互素。

**积分和角色。** 对 \(x=u'v'/(UV)\) 取固定光滑权 \(\psi\)，支撑紧含于 \((0,\infty)\) 且在 \([1,4]\) 上为 1。用 Mellin 反演分离 \(\psi(x)e(-\theta x)\)。其对数频率 \(\xi\) 可限在 \(|\xi|\le C T N^\epsilon\)，由非驻相多次分部积分，尾部为任意幂小。先将加性角色在单位群上按乘法特征展开，再对 \(b\) 的所有既约类作正交。模 \(s\) 到模 \(\rho\) 的单位类映射是满射，重数为 \(\varphi(s)/\varphi(\rho)\le s/\rho\)。由 Gauss 和界，固定 \(w,a_1,a_2\) 的这段在 \(\sum_b^*\int d\alpha\) 下的平方范数至多
\[
 \frac{N^{o(1)}s}{\rho X}
 \sum_{\chi\bmod\rho}
 \int_{|\xi|\le CTN^\epsilon}
 |U_\chi(\xi+t_0)V_\chi(\xi)|^2 d\xi
 +O(N^{-100}), \tag{45}
\]
其中两多项式沿 \(u'\)、\(v'\) 求和，符号正负可通过 \(\xi\) 换元调整。这里使用两次 Plancherel。对每个 \(\chi\)，在截断后的表达式中，把 \(\theta\) 积分扩到实轴，先在 \(x\) 上作普通 Fourier 等距，再在 \(\log x\) 上作等距。固定紧支撑的 \(x\) 因子有界。不能在截去 \(\xi\) 尾部之前做这个放大。

将 (43)、(44) 代入 (45)，得
\[
 \ll N^{o(1)}
 \frac{sUV}{\rho X}(\rho T+V)
 =N^{o(1)}\frac{c}{w^2}(\rho T+V).
\]
第一项至多 \(sT/w^2\)，第二项至多 \(c Q/w^3\)。最后应用 Minkowski 和
\[
 \sum_{w\ll N}\frac{\sqrt{(s,w^2)}}{w^{3/2}}\ll N^{o(1)} .
\]
为验证后一式，可按 \(c\mid s,\ c\mid w^2\) 放大，令 \(m_c=\prod_{p^a\parallel c}p^{\lceil a/2\rceil}\)，则 \(m_c\mid w\)，\(\sqrt c\,m_c^{-3/2}\le1\)。\(a_1,a_2\) 的种数也至多 \(N^{o(1)}\)。任意缩小 \(\epsilon\) 即得 (42)。证明对 \(q=1\) 以及 \(s=1\) 同样适用。

### 2.2 平衡块的离散高频结论

取固定 \(0<\delta<1\)，设 \(S=M^{1-\delta}\)，对所有 \(s\le S\) 和既约 \(b\bmod s\)，在 \(\|\alpha-b/s\|\le 1/(sM)\) 上取 1，超过 \(2/(sM)\) 取 0，中间用固定光滑函数缩放。将这些函数相加，记为 \(\Psi_S\)。不同支撑不交，因两个既约分数距离至少 \(1/(ss')\)，而 \(2(s+s')/M=o(1)\)。允许给各分数的权乘任意模长至多 1 的复数。则
\[
 \boxed{\displaystyle
 \sup_\beta\left|\sum_{q\in\mathcal Q}\frac{\beta_q}{qP}
 \sum_{a\in\mathcal H,\ b\bmod q}
 A_q(a)e(N\alpha_{qba})G(\alpha_{qba})\Psi_S(\alpha_{qba})\right|
 \ll N^{1+o(1)}\left(M^{-\delta}+M^{-\delta/2-0.02}\right).} \tag{46}
\]
这里 \(\beta_q\) 仍任意，权 \(\Psi_S\) 不随 \(q\) 变化。这是一个直接对 (41) 的高频子估计。

证明中将 \(m_q\) 换为高频投影
\[
 m_q^+(k)=P^{-1}\sum_{a\in\mathcal H}A_q(a)e(ak/P),\quad 1\le k\le P.
\]
取完整一周的代表元 \(1,\ldots,P\)，避免 \(k=0\) 使所有乘积重合。置
\(F^+(\alpha)=\sum_{q\in\mathcal Q}\beta_q\sum_{1\le k\le P}m_q^+(k)e(-qk\alpha)\)，
\(F\) 表示用 \(m_q\) 的原式。由低频能量及按 \(qk\) 的重数界，
\[
 \|F^+-F\|_{2}^2\ll N^{o(1)}
 \sum_{q\in\mathcal Q}P^{-1}\sum_{|a|\le M^{0.96}}|A_q(a)|^2
 \ll M^{1.96+o(1)},\qquad
 \|G\|_2\ll M^{1+o(1)}.
\]
对每个 \(q\) 单独看等距网格。用 \(m_q^+\) 时，网格上的 Fourier 和恰是 \(A_q(a)1_{a\in\mathcal H}\)。需要排除网格积分与真积分之间的混叠。对平方块的全部 \(1\le k\le P,\ d,\ell\in I\)，
\[
 |N-qk-d\ell|\le(0.44+o(1))N,\qquad qP\ge0.75N .
\]
故与任何非零 \(qP\) 倍数距离 \(\gg N\)。在 \(\Psi_S\) 的第 \(j\) 阶导数上界 \(O_j((SM)^j)\) 下，所有这些非零混叠频率的 Fourier 系数之和为 \(O_j((SM/N)^j)\)，任取足够大的固定 \(j\)，可以支付全部求和长度。于是 (46) 左侧在取绝对值前等于
\[
 \int_0^1 F^+(\alpha)G(\alpha)e(N\alpha)\Psi_S(\alpha)\,d\alpha+O(N^{-10}).
\]
对 \(F\) 用 (42) 得局部平方范数 \(\ll SM N^{o(1)}\)。对 \(G\) 也有同一界，外变量是 \(\ell\)，外权 \(v_\ell/L\)，内变量是 \(d\)，内权为 \(\mu(d)1_{(d,N)=1}\)。没有 \((d,\ell)=1\) 的要求，所以在 (42) 的证明中只需保留 \(w=1\) 的项，乘回 \(L^2\) 仍可吸收。对 \(F^+-F\) 用全局平方范数，再用 Cauchy，即得 (46)。例如 \(\delta=0.04\) 得 \(O(N^{0.98+o(1)})\)。这一步对高 \(a\) 仍有效，不能把它仅理解为 \(a\) 贴近 0 的原低频估计。

### 2.3 完整式 (36) 的积分形式

对每个 \(q\) 固定 \(y_q<N\)，将 (36) 逐模绝对值对偶化。第二轮式 (20)、(25)、(35)–(36) 说明，在总量 \(O_A(NL^{-A})\) 的误差内，可以先补回已消掉的低频和 Type II 子段。此处补回的是第二轮**已证明**可忽略的项。定义
\[
 \begin{split}
 F_*(\alpha)&=\sum_{\substack{q\le N^{0.51}\\(q,N)=1,\ \mu^2(q)=1}}\beta_q
 \sum_{\substack{1\le N-qk\le y_q\\(k,qN)=1}}\mu(k)e(-qk\alpha),\\
 G_*(\alpha)&=\sum_{\substack{n<N\\(n,N)=1}}
 \sum_{h\mid n}b_h e(-n\alpha),\qquad
 b_h=\sum_{\substack{d\ell=h\\d>N^{0.062},\,\ell>N^{0.4375}}}\mu(d)\Lambda(\ell).
 \end{split}
\]
此时要求
\[
 \sup_{\beta,y_q}
 \left|\int_0^1 F_*(\alpha)G_*(\alpha)e(N\alpha)\,d\alpha\right|
 \ll_A NL^{-A}. \tag{47}
\]
因 \(G_*\) 的系数 \(\ll \tau(n)L\)，其二范数 \(\ll N^{1/2+o(1)}\)。在任意 \(\mathcal D\subset[1,M]\) 上，先按 \(q\sim Q,k\sim K\) 分块。由 (42) 和 Cauchy，任何模长至多 1 且支撑于 \(\mathfrak U(\mathcal D,B)\) 的共同权所截出的 (47) 的积分至多
\[
 \ll N^{1/2+o(1)}
 \left(|\mathcal D|(BM+N^{0.51})\right)^{1/2}. \tag{48}
\]
例如 \(B=2,\ |\mathcal D|\le N^{0.47}\) 时至多 \(N^{0.99+o(1)}\)。若限于 \(Q\ll M\)，可取 \(|\mathcal D|\le N^{0.48}\) 而保持同一指数。这里覆盖任意指定的一族分母，包括靠近 \(M\) 的稀疏族。对整个 (36) 的结论是先作等价变换再删去这些积分区域，不是对 (35) 单个 \(\lambda\) 作相同删减。

## 3. 不限制 Kloosterman 频率时，哪些高 \(a\) 可以整批删去

这里直接估计原式 (36)，不作上节的补回。仍用第二轮记号
\(P_K=4K,\ A_{q,K}(a),B_{q,K,y}(a)\)。\(K\) 为二的幂。\(A\) 是 \(\mu(u)1_{(u,qN)=1}w_1(u/K)\) 的 Fourier 和，\(w_1\) 光滑支撑在 \((1/2,3)\)。\(B\) 的 \(k\) 系数只用到逐点 \(N^{o(1)}\)，故
\[
 \sum_{a\bmod P_K}|B_{q,K,y}(a)|^2\ll K^2N^{o(1)}.\tag{49}
\]
本节也适用于 (38) 的全部 \(r\) 已相加的情形，取 \(K=M,\ P_K=P\)，\(B\) 为第二轮式 (37) 第一行。

### 3.1 任意中心的移动窗口

任取 \(1\le J\le K,\ a_0\in\mathbb R/P_K\mathbb Z\)，有
\[
 \sum_{\operatorname{dist}(a,a_0)\le J}|A_{q,K}(a)|^2
 \ll N^{o(1)}K\sqrt{KJ}. \tag{50}
\]
因而对每个 \(q,K\) 独立选取任意中心、半宽 \(J\le KN^{-\delta}\) 的高频子集，完整 (36) 中这批项合计至多 \(N^{1-\delta/4+o(1)}\)。若 \(KN^{-\delta}<1\) 则该块不选。也可把这些小 \(K\) 的整块按 (49) 和 Parseval 估为 \(O(N^{0.51+\delta+o(1)})\)。例如 \(\delta=0.04\) 给 \(N^{0.99+o(1)}\)。窗口之外的所有参数和逐模截点不变。

证明如下。由第二轮第一稿中用 (43) 的倒 \(L\) 版本和 Mellin 等距证明的引理 (15)，任意多项式大小的模数与特征有
\[
 f(z)=\sum_v\mu(v)\chi(v)w_1(v/V)e(-zv/V)
 \quad\Longrightarrow\quad
 \int_{-T}^T(|f|^2+|f'|^2)\,dz\ll N^{o(1)}VT,\quad T\ge1. \tag{51}
\]
此处 \(V\) 可以是常数尺度，\(T\) 可限在任意固定多项式范围中（\(T\ge V\) 时也可直接按周期 \(V\) 用 Parseval）。其证明把 Mellin 线移至 \(1/2+\epsilon\)，对 \(|z|\le T\) 先截 Mellin 频率到 \(O(TN^\epsilon)\)，再在 \(z\) 和对数坐标上依次用 Plancherel。导数只把 \(w_1(x)\) 换为 \(-2\pi i xw_1(x)\)。对间距下界为正常数的采样点，(51) 同时控制该区间内的采样平方和，因为每一点的模平方由其不交小邻域上 \(|f|^2+|f'|^2\) 的积分乘常数控制。

取 Dirichlet 逼近 \(a_0/P_K=b/s+\beta\)，其中 \(1\le s\ll\sqrt{K/J},\ (b,s)=1,\ |\beta|\ll\sqrt{J/K}/s\)。对窗口内的 \(a\) 选择连续的提升，\(z=K(a/P_K-b/s)\) 落在 \(|z|\ll T=1+J+K|\beta|\)，格距 \(\asymp1\)。按 \(g=(u,s)\) 分组，写 \(u=gv\)，只留 \((g,qN)=1\)，非零项的权为 \(\mu(g)\mu(v)1_{(v,gqN)=1}\)，另有 \((v,s/g)=1\)。把 \(e(-bv/(s/g))\) 在单位群上展开，归一化系数的二范数为 1。用 Cauchy 和 (51)，每个 \(g\) 的采样平方和至多
\[
 N^{o(1)}\varphi(s/g)(K/g)T .
\]
合并 \(g\mid s\) 并用 \(sT\ll\sqrt{KJ}\)，得到 (50)。最后由 (49) 和 Cauchy，窗口在除以 \(P_K\) 后贡献 \(\ll KN^{o(1)}(J/K)^{1/4}\)。求和 \(K\le N/q\) 即证。即使在窗口内再乘任意模长至多 1 的系数，结论仍成立。

### 3.2 许多有理窗口的合并

还有更精细的版本。取多项式大小的分母族 \(\mathcal D_{q,K}\)，半宽参数 \(0\le J_s\le K\)（再大可截至 \(K\)，或直接用全域 Parseval 得以下上界）。覆盖所有满足
\[
 \left\|a/P_K-b/s\right\|\le J_s/K
 \quad\text{对某个 }s\in\mathcal D_{q,K},\ b\bmod s
\]
的频率。则这些频率上
\[
 \sum |A_{q,K}(a)|^2\ll N^{o(1)}K
 \sum_{s\in\mathcal D_{q,K}}s(1+J_s). \tag{52}
\]
确实，对每个 \(b\) 先按 (51) 之前的采样不等式放大为共同 \(z\) 区间上的积分，再对 \(b\bmod s\) 加性正交。按 \(g=(u,s)\) 和模 \(s/g\) 的单位群特征正交，函数值的平方和变成
\[
 s\sum_{\substack{g\mid s\\(g,qN)=1}}\frac{\mu^2(g)}{\varphi(s/g)}
 \sum_{\chi\bmod s/g}
 \left|\sum_v\mu(v)\chi(v)1_{(v,gqN)=1}
 w_1(v/(K/g))e(-zv/(K/g))\right|^2 .
\]
导数同理。将 (51) 代入即可。若每个块上 \(\sum_s s(1+J_s)\le KN^{-\delta}\)，则 (36) 这一部分总量 \(\ll N^{1-\delta/2+o(1)}\)。允许跨过模 1 的端点和任意重叠，实际估计可对并集取任意子集。特别地，固定若干远离 0 的有理中心可以和原低频同时去除。

## 4. 原 \(r\) 上的高频抵消　先固定 \(r,a\)，再保留乘积相位

这里处理 (37) 的原变量 \(r\)，**不作** (40) 的换元。设
\[
 Z_{qr}=\frac1{qP}\sum_{a\in\mathcal H}
 A_q(a)e(aN/(qP))C_{qr}(a).
\]
所需为 \(\sum_q|\sum_r Z_{qr}|\ll_A NL^{-A}\)。以下在所示范围内甚至可以把 \(r\) 的绝对值放在求和之前。

### 4.1 固定加性特征时的 GRH 成本

若 \(\xi=b/s+\gamma,\ (b,s)=1\)，令 \(J=1+M|\gamma|\)，则对多项式大小的 \(s,J\)，有
\[
 \left|\sum_\ell v_\ell e(-\xi\ell)\right|
 \ll N^{o(1)}
 \left(\frac{M}{s J}+\sqrt{MsJ}\right). \tag{53}
\]
证明先删去 \((\ell,sN)>1\) 的素数幂，代价 \(O(L^2)\)，将有理相位按单位群特征展开。主特征系数 \(\mu(s)/\varphi(s)\)，其余系数一范数至多 \(\sqrt{\varphi(s)}\)。对每个角色用 \(-L'/L\) 的 Mellin 表达式，主特征留数为区间指数积分 \(\ll M/J\)。竖线误差为 \(O(M^{1/2+o(1)}\sqrt J)\)。具体地，在平移缩放后的实区间取光滑函数等于整数点上的原指示，转折宽 \(\asymp M^{-1}\)，总变差 \(O(1)\)，第 \(i\) 阶导数 \(O_i(M^i)\)。在 \(\Re z=1/2+\epsilon\) 的 Mellin 频率 \(|t|\le C J\)，变换的一范数由 Plancherel 和 Cauchy 控为 \(O(\sqrt J)\)。在 \(CJ<|t|\le (MNJ)^{10}\) 用非驻相及总变差得到 \(O(1/|t|)\)，再往外重复分部积分。GRH 下竖线上 \(|L'/L|\ll_\epsilon\log(2s(2+|t|))\)，可由第二轮式 (23) 后的圆盘论证得到。主特征在移线时先取留数。小尺度 \(s=1\) 按 \(\zeta\) 解释。由此得 (53)。

对 (37) 取 \(\xi=r/q+ad/(qP)\)。Dirichlet 逼近允许 \(sJ\ll\sqrt M\)，于是除去主项的误差尺度至多 \(M^{3/4+o(1)}\)。若对 \(q,r,d,a\) 各自取绝对值，因 \(\sum_a|A_q(a)|\ll M^{3/2}\)，这个误差界乘回后的预算为
\[
 M^{-2}M^3 M^{3/2}M^{3/4+o(1)}=M^{13/4+o(1)} .
\]
即使设想 \(\ell\) 侧误差可逐项降到 \(M^{1/2}\)，同一求和顺序的预算仍为 \(M^3\)。而有理主项在 \(\xi\) 接近整数时可以达到 \(M\) 量级。因此单点代入本身不能给 \(M^2 L^{-A}\)。

### 4.2 对高 \(a\) 用 Mellin 和 Fourier 两次等距

写
\[
 D_{qr}(t)=\sum_{(d,q)=1} u_d e(rN\bar d/q)d^{-it},\qquad
 L_{qr}(t)=\sum_\ell v_\ell e(-r\ell/q)\ell^{-it}.
\]
对任意 \(|\lambda_r|\le1\) 和任意 \(\mathcal R\subset\mathbb Z/q\mathbb Z\)，存在绝对常数 \(c_1,c_2>0\)，使
\[
 \sum_{a\in\mathcal H}
 \left|\sum_{r\in\mathcal R}\lambda_r C_{qr}(a)\right|^2
 \ll \int_{\mathcal T}
 \left|\sum_{r\in\mathcal R}\lambda_rD_{qr}(t)L_{qr}(t)\right|^2dt
 +O(M^{-100}),
 \quad \mathcal T=\{c_1 M^{0.96}\le|t|\le c_2 M\}. \tag{54}
\]
因为 \(x=d\ell/(qP)\) 落在 \((0.6,0.95)\) 内的固定紧区间，可插入支撑在 \((0.6,0.95)\) 的光滑截断 \(\psi(x)\)。把 \(\psi(x)e(-ax)\) Mellin 反演，用
\(\int\psi(x)x^{it-1}e(-ax)dx\)
作核。区间 \(\mathcal T\) 之外相位导数远离零，以任意阶分部积分即可统一舍去尾部。截断后交换积分，先在 \(x\in(0,1)\) 对整数 \(a\) 用 Bessel，再在 \(\log x\) 上用 Plancherel，得 (54)。这里 \(qP\) 的虚幂是模长 1 的共同因子，\(\lambda_r\) 必须与 \(a\) 无关。

对 \(D\) 直接展开均方，用 \(1/|\log(d/d')|\ll M/|d-d'|\) 得
\[
 \int_{\mathcal T} |D_{qr}(t)|^2dt\ll M^2 L.
\]
以每个 \(Z_{qr}\) 的对偶符号为 \(\lambda_r\)，先对 \(a\) 用 Cauchy 和 \(\|A_q\|_2\ll M\)，再在 (54) 的 \(r\) 上用 Cauchy。因此
\[
 \boxed{\displaystyle
 \sum_{r\in\mathcal R}|Z_{qr}|
 \ll N^{o(1)}|\mathcal R|^{1/2}
 \sup_{t\in\mathcal T}
 \left(\sum_{r\in\mathcal R}|L_{qr}(t)|^2\right)^{1/2}
 +O(M^{-30}).} \tag{55}
\]
这保留了高 \(a\) 的联合抵消。若移到全 \(a\)，(54) 的 \(t\) 区间就会包含主特征极点附近的低频。

### 4.3 \(L_{qr}\) 在局部的角色均方

令 \(1\le J\le M^{0.95}\)。对每个多项式模数的特征 \(\chi\)、任意 \(t\in\mathcal T\)，有
\[
 H_\chi(z)=\sum_{\ell\in I}\Lambda(\ell)\chi(\ell)\ell^{-it}e(-z\ell/q),
 \qquad
 \int_{-2J}^{2J}(|H_\chi(z)|^2+|H_\chi'(z)|^2)dz
 \ll M^{1+o(1)}J. \tag{56}
\]
证明同 (53) 的移线，但对 \(|v|\le C J\) 的 Mellin 频率先换序，再把 \(z\) 积分扩至实轴。按 \(\ell/q\) 的实变量和其对数依次用 Plancherel，得到
\[
 \ll_\epsilon M^{1+2\epsilon}
 \int_{|v|\le CJ}
 \left|\frac{L'}L(1/2+\epsilon+i(v+t),\chi)\right|^2dv.
\]
端点可取与整数指示完全相符的平滑插值，函数有界，此处不需要以其高阶导数控制主段。截外 \(|v|>CJ\) 的变换先用一阶非驻相得 \(O(1/|v|)\)，到多项式高度以上再任意阶分部积分，逐 \(z\) 代价 \(\ll M^{1/2+o(1)}\)。若 \(\chi\) 主，留数为带 \(x^{-it}e(-zx)\) 的实积分，因 \(|t|\gg M^{0.96}\) 且 \(|z|\le2M^{0.95}\)，由非驻相及总变差得 \(O(M/|t|)\)。导数只使固定尺度权多乘 \(-2\pi i x\)。这就证明了 (56)，并允许如 (51) 一样在间距为 1 的格点上采样。删去 \((\ell,N)>1\) 代价 \(O(L^2)\)。

### 4.4 可估小的 \(r\) 区间

**第一种，靠近任意一族有理数。** 每个 \(s\) 给 \(1\le J_s\le M^{0.95}\)，取
\[
 \mathcal R_q\subset
 \bigcup_s\bigcup_{b\bmod s}
 \{r\bmod q:\|r/q-b/s\|\le J_s/q\},\qquad
 H_*=\sum_s s J_s.
\]
允许分母族及窗口因 \(q\) 而异，\(H_*\) 取共同上界，分母限于多项式范围。则
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{r\in\mathcal R_q}|Z_{qr}|
 \ll M^{3/2+o(1)} H_* .} \tag{57}
\]
对每个 \(s\) 删除 \((\ell,sN)>1\) 的素数幂。固定 \(b\)，\(z=r-qb/s\) 是间距为 1 的格点，按 (56) 的采样不等式先放大到 \([-2J_s,2J_s]\) 的函数及导数积分，再按 \(b\bmod s\) 加性正交，得到 \(s/\varphi(s)\) 乘以全部角色积分之和。因此 \(\sup_t\sum_{r\in\mathcal R_q}|L_{qr}(t)|^2\ll M^{1+o(1)}H_*\)。再用 \(|\mathcal R_q|\ll H_*\) 代入 (55)。例如 \(H_*=M^{0.49}\) 得 \(N^{0.995+o(1)}\)，包含 \(|r|\le M^{0.49}\) 的整段，也可以选位于 \(q/2\) 附近的高频段。若把 (57) 的同一推理外推到 \(H_*\asymp M\)，预算为 \(M^{5/2+o(1)}\)，多出 \(M^{1/2}=N^{1/4}\)。这只是规模对照。在全 \(r\) 时可直接按 \(\ell\bmod q\) 正交得到同一预算，不需要 (56) 延伸到 \(J=M\)。

**第二种，任意移动中心。** 每个 \(q\) 可选任意 \(r_0(q)\)，取 \(\mathcal R_q\) 为离它至多 \(H\) 的任意子集，\(1\le H\le M^{1/3}\)。则
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{r\in\mathcal R_q}|Z_{qr}|
 \ll M^{7/4+o(1)}H^{3/4}.} \tag{58}
\]
取 \(r_0/q=b/s+\gamma\)，\(s\ll\sqrt{M/H}\)，\(|\gamma|\ll\sqrt{H/M}/s\)。设 \(J=1+H+q|\gamma|\)，则 \(sJ\ll\sqrt{MH}\)，在本范围 \(J<M^{0.95}\)。固定这个 \(b/s\)，把有理相位按乘法特征展开，系数平方和为 1。由 Cauchy、(56) 和采样，\(\sum_{r\in\mathcal R_q}|L_{qr}(t)|^2\ll M^{1+o(1)}sJ\)。在 (55) 的第一因子仍只用实际窗长 \(O(H)\)，即得 (58)。例如 \(H=M^{0.32}\) 得 \(N^{0.995+o(1)}\)。两个结论只对原高 \(a\) 的 (38) 而言，不涉及模数 \(q\) 的平滑性假设。

## 5. 两侧能量的严格下界　独立使用 Cauchy 在这里会损失多少

本节针对全部 \(r\) 合并后的真正 (37)，写
\[
 c_q(k)=\sum_{d\ell=N-qk}u_d v_\ell,\quad
 B_q(a)=\sum_{k=1}^{P}c_q(k)e(ak/P),\quad
 \Omega=\{a\bmod P:\operatorname{dist}(a/P,\tfrac12\mathbb Z)\ge 10^{-3}\}.
\]
在充分大的 \(N\) 上，\(\Omega\subset\mathcal H\)，而且远离零频和奇数支撑带来的半频镜像。记 \(L_2=\log\log N\)。

**已证。** 在每个充分大的偶数 \(N\) 上，
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\frac1P
 \|A_q\|_{2,\Omega}\|B_q\|_{2,\Omega}
 \gg \frac{N\sqrt L}{L_2^{5/2}}.} \tag{59}
\]
这里二范数为计数测度。左端是若逐 \(q\) 用 Cauchy 时产生的右端量。它也是在全高频上用同一办法的下界。它大于 \(N\) 的事实不对 (38) 的真实值给出下界。

### 5.1 足够多的真实格点

取素数 \(\ell\in[0.774M,0.776M]\)，\(\ell\nmid N\)，取
\[
 q\in I_q=[0.774M,0.776M],\qquad
 k\in I_k=[0.514M,0.516M].
\]
要求 \(q\equiv1\bmod3,\ k\equiv c_N\bmod3\)，其中 \(c_N\in\{1,2\}\) 取任一不与 \(N\) 同余的数。则 \(3\nmid qk(N-qk)\)。要求 \((qk,N)=1\)、\(d=(N-qk)/\ell\) 为整数且 \(q,d\) 平方自由。由区间端点直接算得 \(0.772<d/M<0.779\)。每个解自动有 \((d\ell,N)=1\)。下界计数允许 \((q,k)>1\)，因为 \(B_q\) 本身没有这个限制。它只在 \(A_q\) 中实施。

设 \(N'=N/3^{v_3(N)}\)，用 \(a^2\mid q,\ b^2\mid d\) 展开两个平方自由指示，并用 \(e\mid(q,N'), f\mid(k,N')\) 容斥。展开平方自由指示以前已有 \((qkd,3N)=1\)，故可先限 \((ab,3N)=1\)。若 \((a,b)>1\) 则解不存在。先保留 \(a,b\le Z=M^{0.05}\)。其余在全部 \(\ell\) 上合计 \(O(M^{2+o(1)}/Z)\)。对于大 \(a\)，先枚举 \(q,k\)，再按 \(N-qk\) 的除数重数计。对于大 \(b\)，先枚举 \(d,\ell\)，按 \(N-d\ell\) 的除数重数计。这两步允许全部容斥重数。

固定小因子，令 \(q=a^2 e u,\ k=fv,\ R=\ell b^2\)。于是
\[
 uv\equiv N\overline{a^2ef}\bmod R.
\]
系数确实可逆，因 \(\ell>Z,\ \ell\nmid N,\ (a,b)=1,\ (b,N)=1\)。两个变量还各跑一个模 3 的固定类，\((R,3)=1\)。用 [Maynard III 引理 10.4 所列的 Weil 界](https://arxiv.org/html/2006.08250v1#S10)
\[
 |S(i,j;R)|\ll\tau(R)\sqrt{R(i,j,R)},\qquad
 S(i,j;R)=\sum_{x\bmod R}^{*}e((ix+j\bar x)/R),
\]
作完整化，计数得
\[
 \frac{|I_q|\,|I_k|}{9a^2ef}\frac{\varphi(R)}{R^2}
 +O(R^{1/2+o(1)}).
\]
这里区间长度小于 \(R\)。写为模 3 的进程后，用模 \(R\) 的加性变换，系数上界为 \(O((1+|i|)^{-1})\)（归一化且取重排后的平衡频率），因步长 3 可逆，公共最大公因数不变。零零频给主项，非零频按共同约数分层求和，单零频用 Ramanujan 和界，取整只带来 \(O(1)\)。合计误差每个 \(\ell\) 至多 \(M^{1/2+o(1)}Z^3\)。

将主项的 \(a,b\) 和补全，尾相对常数尺度为 \(O(1/Z)\)，由两个平方倒数和即得。每个 \(\ell\) 给出的主项为
\[
 \frac{|I_q|\,|I_k|}9
 \left(\frac{\varphi(N')}{N'}\right)^2
 \frac{\ell-1}{\ell^2}
 \left[
 \prod_{p\nmid 3N\ell}\left(1-p^{-2}-(1-p^{-1})p^{-2}\right)
 +O(1/Z)\right].
\]
乘积一致有正常数下界。GRH 下的素数定理给本区间 \(\gg M/L\) 个可用素数。又 \(\varphi(n)/n\gg1/L_2\) 对 \(n\le N^{O(1)}\) 成立。后者可把乘积分为 \(p\le L^2\) 和较大素因子。前者用 \(\sum_{p\le x}(\log p)/p\ll\log x\) 与 \(\zeta(1+1/\log x)\) 比较，给 \(\prod_{p\le x}(1-1/p)^{-1}\ll\log x\)，后者用 \(\omega(n)\ll L\) 即可。故若 \(n_q\) 表示这些解在给定 \(q\) 下的数量，
\[
 \sum_{q\in\mathcal Q,\ q\equiv1(3)} n_q
 \gg M^2/(L L_2^2),\qquad
 n_q\ll M/L. \tag{60}
\]
上界因为固定 \(q,\ell\) 后，若 \((\ell,q)>1\) 则无解，否则 \(d\equiv N\bar\ell\bmod q\) 在 \(I\) 内至多一次。这里没有在 \(N\) 上删去任何例外。

### 5.2 不靠奇偶镜像的频率下界

令 \(c_q^{\rm p}\) 只保留素数 \(\ell\)。给定 \(n=d\ell\)，若 \(I\) 内有两个不同素数 \(\ell\) 作为因子，由 \(n\le0.64M^2\) 知它们的积已经是 \(n\)，故两项 \(\mu(d)\) 同为 \(-1\)。除此之外至多一项。因此
\[
 \sum_k|c_q^{\rm p}(k)|^2\gg n_q L^2 .
\]
所有 \(q\equiv1\bmod3\) 上，若 \(k\equiv N\bar q\bmod 9\)，则 \(9\mid N-qk\)，素数 \(\ell>3\) 时 \(9\mid d\)，故 \(c_q^{\rm p}(k)=0\)。\(m_q(k)\) 在 \(9\mid k\) 时同样为零。两个序列都支撑在离周期两端距离 \(\gg M\) 的区间，沿步长 2 每九个连续位置至少一个零点。对这样的序列 \(v\)，从前一个零点用 Cauchy 逐项求差得到
\[
 \sum_k |v(k+2)-v(k)|^2\ge 9^{-2}\sum_k|v(k)|^2.
\]
即使 \(P\) 为奇数也无妨，边界附近全为零。Parseval 下乘子为 \(4\sin^2(2\pi a/P)\)，在 \(\Omega^c\) 上小于 \(1/81\)，全域至多 4。故两序列的 \(\Omega\) 能量分别占各自总能量的固定正比例。

在 \(w=1\) 的区间，平方自由且与 \(qN\) 互素的整数数目由容斥得
\[
 0.134M\frac{\varphi(qN)}{qN}
 \prod_{p\nmid qN}(1-p^{-2})+O(\sqrt M\,\tau(qN)).
\]
于是 \(\|A_q\|_{2,\Omega}\gg M/\sqrt{L_2}\)，且
\(\|\widehat c_q^{\rm p}\|_{2,\Omega}\gg\sqrt{M n_q}L\)。
高次素数幂造成的所有 \((q,k)\) 位置不超过 \(M^{3/2+o(1)}\)。先枚举 \(d\) 和 \(\ell=p^a,\ a\ge2\)，再按 \(\tau(N-d\ell)\) 计即可。每点的系数为 \(M^{o(1)}\)，故其对 (59) 的减损由 \(\|A_q\|_2\ll M\)、Parseval 和 Cauchy 总计至多 \(M^{7/4+o(1)}\)。由 (60)，
\[
 \sum_q\sqrt{n_q}\ge \frac{\sum_q n_q}{\sqrt{\max_q n_q}}
 \gg M^{3/2}/(\sqrt L L_2^2).
\]
乘回 \(\sqrt M L/\sqrt{L_2}\) 即得 (59)。尤其这不是单靠 \(a=P/2\) 附近的能量造成的损失。

由 (54)–(57) 的同一推导还得，若去掉 \(H_*\le M^{0.49}\) 的那批原 \(r\)，则对每个 \(q\) 被删去部分的 \(B_q\) 在 \(\Omega\) 上的二范数 \(\ll M^{1/2+o(1)}H_*\)，这里已除以 \(q\)。所以 (59) 的左端至多减少 \(M^{3/2+o(1)}H_*\)，下界仍成立。即便先删掉零附近和半频附近的短 \(r\) 区间，也无法通过分开两侧二范数完成这一步。

## 6. 把缺少的估计写成 DI 的同一记号

### 6.1 合法的系数和所需的界

记实变量上的插值多项式
\[
 U_q(z)=\frac1P\sum_{a\in\mathcal H} A_q(a)e(az/P).
\]
用两个频率区间的 Dirichlet 核，得到
\[
 |U_q(z)|+|U_q'(z)|\ll 1+\log M .
 \tag{61}
\]
事实上，单个频率区间的归一化核模长 \(\ll\min(1,1/(P\|\theta\|))\)，求导时新增 \(2\pi ia/P\) 由分部求和给出同一量级。在 \(\theta=(z-k)/P\) 上对 \(1\le k\le P\) 求和即可。

用 \(j\in[1,q]\) 重标 \(j\equiv rN\bmod q\)，并令 \(r_q(j)\equiv j\bar N\bmod q\)。因 \((q,N)=1\)，指标无损地一一对应。定义
\[
 W_{j,d,q}=\frac{\beta_q u_d1_{(d,q)=1}}q
 \sum_\ell v_\ell U_q((N-d\ell)/q)e(-r_q(j)\ell/q).
\]
式 (38) 的**精确需求**是
\[
 \boxed{\displaystyle
 \sup_{|\beta_q|\le1}
 \left|\sum_{q\in\mathcal Q}\sum_{d\in I,(d,q)=1}
 \sum_{1\le j\le q} W_{j,d,q}\,e(j\bar d/q)\right|
 \ll_A M^2 L^{-A}.} \tag{62}
\]
系数是指定的三变量数组，外部 \(q\) 权任意。由 \(|I|<q\) 和有限 Parseval，
\[
 \sum_{j=1}^{q}|W_{j,d,q}|^2
 =\frac{|\beta_q u_d|^2 1_{(d,q)=1}}q
 \sum_\ell |v_\ell|^2 |U_q((N-d\ell)/q)|^2.
 \tag{63}
\]
故 \(\|W\|_2\ll M L^{3/2}\)。这里 \(\sum_{\ell\in I}\Lambda(\ell)^2\ll ML\)。在 6.3 节还证明，取 \(|\beta_q|=1\) 时 \(\|W\|_2=M^{1+o(1)}\)，大 \(j\) 部分确实有这个量级。

### 6.2 DI 逐项代入

采用 [Maynard II，引理 6.12](https://arxiv.org/html/2006.07088v1#S6.L12) 明确记载并修正原定理末项笔误的 Deshouillers–Iwaniec 定理 12。已打开 [Göttingen 所提供的 DI 原刊扫描入口](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0070/LOG_0018.pdf)，该文件只含两页，未能核读原刊的定理页。下面的公式以 Maynard 所列版本为准。所有尺度为 \(N^{O(1)}\)，\(g_0\) 为支撑于 \([1/2,5/2]^2\) 的固定光滑函数。对二进块上任意 1 有界的 \(b_{j,r,s}\)，有
\[
 \left|
 \sum_{\substack{r\sim R,s\sim S\\(r,s)=1}}
 \sum_{j\sim T} b_{j,r,s}
 \sum_{\substack{u\sim C,v\sim D\\(rv,su)=1}}
 g_0(u/C,v/D)e(j\overline{vr}/(us))
 \right|\ll_{\epsilon,g_0} N^\epsilon \|b\|_2\mathscr J,
\]
\[
 \mathscr J^2=CS(RS+T)(C+DR)+C^2DS\sqrt{(RS+T)R}+D^2TR. \tag{64}
\]
由齐次性可先除掉任意固定系数数组的最大模长。原式中的 \(d,q\) 分别作为 \(r,s\)，尺度 \(R,S\asymp M\)。取 \(C=D=3/4\)，令 \(g_0(4/3,4/3)=1\)，两个光滑变量均只能取 1。取 \(b=W\)，\(1\le j\le q\) 由各块内零延拓实施，\(T\ll M\)。**这是退化但合法的代入。** 直接把 \(\mu(d)\)、逐模权或 \(U_q\) 放入 \(g_0\) 都不满足固定光滑权要求。

| (64) 中的项 | \(T\asymp M\) 时 \(\mathscr J^2\) 的贡献 | 开根乘回 \(\|W\|_2\)，忽略 \(N^{o(1)}\) | 相对 \(N\) 的多余幂 |
|---|---:|---:|---:|
| \(CS\cdot RS\cdot C\) | \(M^3\) | \(N^{5/4}\) | \(1/4\) |
| \(CS\cdot RS\cdot DR\) | \(M^4\) | \(N^{3/2}\) | \(1/2\) |
| \(CS\cdot T\cdot C\) | \(M^2\) | \(N\) | 0 |
| \(CS\cdot T\cdot DR\) | \(M^3\) | \(N^{5/4}\) | \(1/4\) |
| \(C^2DS\sqrt{(RS+T)R}\) | \(M^{5/2}\) | \(N^{9/8}\) | \(1/8\) |
| \(D^2TR\) | \(M^2\) | \(N\) | 0 |

故按 (64) 的三大项合计分别为 \(N^{3/2+o(1)},N^{9/8+o(1)},N^{1+o(1)}\)。第三项即使没有额外幂，也缺任意对数幂。若完全不重标，把 \(j=r_{\rm old}N\) 看成稀疏的 \(T\asymp M^3\) 频率，零频单列，三项分别为 \(N^{7/4+o(1)},N^{5/4+o(1)},N^{3/2+o(1)}\)。所以重标很重要。

这里的 (64) 甚至弱于对这组三维数组按元素直接 Cauchy 得到的 \(O(M^{5/2+o(1)})\)。事实上，若允许三维数组完全任意，在 \(M^{3+o(1)}\) 个单位位置（即使限于 \(\mathcal Q\)）取 \(b_{j,d,q}=M^{-1/2}e(-j\bar d/q)\)，其二范数为 \(M^{1+o(1)}\)，总和为 \(M^{5/2+o(1)}\)。因此仅靠一个适用于任意系数的二范数结论，无法在这个代入上给出 (62)。必须辨认 (63) 以前的真实系数结构。

### 6.3 真实 \(W\) 的范数并没有隐藏的幂次节省

为排除表中的差距仅来自一个过大的范数上界，以下证明在 \(|\beta_q|=1\) 时
\[
 \|W\|_2^2\gg M^2/L_2^3 . \tag{65}
\]
还可将左侧限制在 \(j\ge M^{1-\epsilon}\) 上，对任意固定小 \(\epsilon>0\) 成立。此项检验直接涉及 \(U_q\) 的高频投影。

固定 \(q\in\mathcal Q\)。令 \(d\) 跑 \(I\) 中平方自由且与 \(qN\) 互素的数，令 \(\ell\) 跑 \(I\) 中与 \(N\) 互素的素数。两个集合的元素数分别记为 \(D_q,P_N\)，有 \(D_q\gg M/L_2,\ P_N\gg M/L\)。写 \(z=(N-d\ell)/q\)，选取 \(0\le\Phi\le1\) 的非零固定光滑函数，支撑在 \((-1,1)\)。令 \(\Delta=c/L\)，其中 \(c>0\) 是充分小的绝对常数。考虑
\[
 \sum_{d,\ell}\sum_{k\in\mathbb Z,\ (k,qN)=1}
 \mu^2(k)\Phi((z-k)/\Delta).
\]
只涉及正 \(k\)（其余项约定为零）。这里 \(w\) 可预先选成在 \([0.449,0.585]\) 恒为 1，因而这些 \(k\) 上 \(w=1\)。该非负和至少为
\[
 \gg \Delta D_q P_N\,\frac{\varphi(qN)}{qN}. \tag{66}
\]

为证 (66)，先只对互素的 \(k\) 展开平方自由指示，\(a^2\mid k,\ (a,qN)=1\)，再展开 \(e\mid(k,qN)\)。截在 \(a,e\le M^{0.02}\)。对大 \(a\) 的 \(k\) 有 \(O(M^{0.98})\) 个带重数的可能，对大 \(e\mid qN\) 的 \(k\) 有 \(O(M^{0.98+o(1)})\) 个。固定 \(k,\ell\) 后 \(d\) 至多常数个，故尾为 \(O(M^{1.98+o(1)})\)。设 \(g=a^2e\le M^{0.06}\)，用
\[
 \sum_{v\in\mathbb Z}\Phi((z-gv)/\Delta)
 =\frac{\Delta}{g}\sum_{h\in\mathbb Z}\widehat\Phi(h\Delta/g)e(hz/g).
\]
零频补全后是
\[
 \Delta\widehat\Phi(0) D_qP_N
 \frac{\varphi(qN)}{qN}
 \prod_{p\nmid qN}(1-p^{-2})
\]
加上同阶可忽略尾界。非零频只需 \(|h|\le g M^{0.02}\)，其归一化 Fourier 系数一范数 \(O(1)\)。相位为 \(e(-h d\ell/(qg))\) 乘常数。约分后的分母 \(R_0\) 在 \(\gg M^{0.98}\) 至 \(O(M^{1.06})\) 之间。对 \(d,\ell\) 分别合并模 \(R_0\) 的类，再用完整加性正交和 Cauchy，所得双线性和至多
\[
 O\big(\sqrt{R_0}\,M(1+M/R_0)\big)\ll M^{1.53+o(1)} .
\]
对全部 \(a,e\) 仅多付 \(M^{0.02+o(1)}\)，足以得到 (66)。

由低频采样估计，\(\sum_{k=1}^P|U_q(k)-m_q(k)|^2\ll M^{0.96+o(1)}\)。故至多 \(M^{0.96+o(1)}\) 个 \(k\) 的偏差大于 \(1/4\)，它们在 (66) 中的损失 \(\ll M^{1.96+o(1)}\)。余下的 \(k\) 上 \(|U_q(k)|\ge3/4\)。用 (61) 并取 \(c\) 充分小，\(|U_q(z)|\ge1/2\)。每个 \((d,\ell)\) 至多被一个 \(k\) 计入。由 (63) 得每个 \(q\) 对 \(\|W\|_2^2\) 至少贡献常数倍
\[
 \frac{L^2}{M}\cdot\frac{M^2}{L^2 L_2^2}=\frac{M}{L_2^2}.
\]
再由 \(\#\mathcal Q\gg M/L_2\) 得 (65)。

为了限定到高 \(j\)，可舍去 \(\|N/q\|<M^{-\epsilon/2}\) 的 \(q\)。这些 \(q\) 整除某个 \(N-v,\ |v|\ll M^{1-\epsilon/2}\)，由除数界仅有 \(M^{1-\epsilon/2+o(1)}\) 个。其余 \(q\) 可取正整数 \(b_q\ll M^{\epsilon/2}\) 使 \(\|b_q N/q\|\ge1/10\)。若初始距离小于 \(1/10\)，取首次达到的倍数即可。因 \(|I|<q/10\)，\(I\bmod q\) 与 \(I+b_qN\bmod q\) 不交。故对固定 \(d,q\)，在 \(j\) 上将 \(|W_{j,d,q}|^2\) 乘 \(4\sin^2(\pi j b_q/q)\) 再求和，按其 Fourier 表示恰为未乘时的两倍。在 \(j<M^{1-\epsilon}\) 的部分乘子为 \(o(1)\)，全域至多 4。故高 \(j\) 确实承载固定比例的能量。这一步保证有 \(T=M^{1-o(1)}\) 的二进段承载 \(M^{2+o(1)}\) 的能量。6.2 的表列最大尺度，这里不指定某个固定常数倍的二进段。

## 7. 先合并 \(d\) 再用 DI　改善指数并控制任意一批重排频率

### 7.1 局部均方的另一种用法

设 \(A_q^*(u)=\sum_k m_q(k)e(-ku)\)。对任意长度至多 \(1/M\) 的实区间 \(\mathcal J\)，任意复系数 \(\lambda_q\)，有
\[
 \boxed{\displaystyle
 \int_{\mathcal J}
 \left|\sum_{q\in\mathcal Q}\lambda_q A_q^*(q\alpha)\right|^2\,d\alpha
 \ll M^{1/2+o(1)}\sum_q|\lambda_q|^2 .} \tag{67}
\]
此外，每个 \(q\) 的项可以另乘仅定义在本区间上的函数 \(W_q(\alpha)\)，只需其上确界与总变差均为 \(O(1)\)。

先证不带 \(W_q\) 的版本。对 \(1_{(q,k)=1}\) 展开 \(w'\mid(q,k)\) 的容斥（\(w'\) 为整数，与前面的光滑函数 \(w\) 无关）。固定 \(w'\)，写 \(q=w'v,\ k=w'u,\ Z=M/w'\)。两变量尺度均为 \(Z\)，\(u\) 权为 \(\mu(u)1_{(u,w'N)=1}w(u/Z)\) 乘一个定常符号。对区间中心 \(\alpha_0\) 取
\[
 (w')^2\alpha_0=b/s+\gamma,\quad
 s\ll\sqrt M,\quad |\gamma|\ll1/(s\sqrt M).
\]
对 \(\alpha\in\mathcal J\) 令
\[
 \theta=Z^2\big((w')^2\alpha-b/s\big),
 \qquad |\theta|\ll T=M+Z^2/(s\sqrt M),
 \qquad d\alpha=d\theta/M^2 .
\]
于是 \(sT\ll M^{3/2}\)。如 (45)，按 \(a_1=(v,s),\ a_2=(u,s/a_1)\) 分，\(\rho=s/(a_1a_2)\)。这次 \(b\) 固定，单位群展开的系数二范数为 1，可直接对全部 \(\chi\bmod\rho\) 用 Cauchy，不需要对分子求和。Mellin 截断、两次等距及 (43)–(44) 给出每组局部积分上界
\[
 \ll M^{o(1)}\frac{Z/a_2}{M^2}
        (\rho T+Z/a_1)\sum_{q:w'\mid q}|\lambda_q|^2
 \ll \frac{M^{1/2+o(1)}}{w'}\sum_{q:w'\mid q}|\lambda_q|^2 .
\]
(44) 的任意系数版本右端是 \((\rho T+V)\sum|z_v|^2\) 乘 \(N^{o(1)}\)，对非对角用 \(2|z_v z_{v'}|\le |z_v|^2+|z_{v'}|^2\) 即得。合并 \(a_1,a_2\) 损失除数界。最后对 \(w'\) 的各项平方根求和，用 \(\sum1/w'\ll L\) 及 \(\sum_{w'|q}1=\tau(q)\) 作 Cauchy 即证。

变差版本可由如下分片得到。先允许每个 \(q\) 乘独立的初段指示 \(1_{\alpha\le t_q}\)。将 \(\mathcal J\) 二分到 \(O(\log M)\) 层，末层长小于 \(M^{-20}\)。每个初段在每一层至多一个完整子区间，最后的残片由 \(\|A_q^*\|_\infty\ll M\) 和 Cauchy 估计。同一层子区间不交，每个子区间对相应系数子集用 (67)，总和仍受同样上界控制。对层数损失对数即可。一般变差函数为常数与这些指示的 Stieltjes 积分，逐 \(q\) 各自的测度按总变差归一化，取积测度后用 Minkowski。因此 (67) 的隐常数可对各权共用。

### 7.2 精确插值及二范数节省

由 (41)，令
\[
 B'_{b,q}=\frac1{qP}\sum_{a\in\mathcal H} A_q(a)
 e(N\alpha_{qba})G(\alpha_{qba}),\qquad 0\le b<q .
\]
有
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{b\bmod q}|B'_{b,q}|^2\ll M^{5/2+o(1)} .} \tag{68}
\]
直接按 \(\sum_d\) 的长度 Cauchy 只能保证 \(M^{3+o(1)}\)。此处采用 (40) 中补进非单位 \(d\) 的约定。

证明不用以硬矩形近似带限插值。取 Schwartz 函数 \(K_0\)，其 Fourier 变换支撑于 \((-0.45,0.45)\)，在 \([-0.3,0.3]\) 上为 1。固定 \(q,b\)，函数
\[
 f(u)=A_q^*(u)\, e(N(b+u)/q)\,G((b+u)/q)
\]
是实频有限指数和。所有频率 \((N-d\ell)/q-k\) 的绝对值不超过 \(0.26 P\)，因为 \(0.4M<k<0.7M\)，而 \((N-d\ell)/q\in[0.45M,0.584M]\)。故逐指数积分可得
\[
 f(a/P)=P\int_{\mathbb R} f(u)K_0(Pu-a)\,du .
\]
令 \(W_P(u)=\sum_{a\in\mathcal H}K_0(Pu-a)\)（这里 \(a\) 取平衡代表元，不作周期重复）。因此
\[
 B'_{b,q}=\int_{\mathbb R} A_q^*(q\alpha)\,
 G(\alpha)e(N\alpha) W_P(q\alpha-b)\,d\alpha . \tag{69}
\]
\(\|W_P\|_\infty+\int|W_P'|\ll1\)，而且在 \(|u|>1\) 时有任意阶快速衰减，具体为 \(O_j(P^{1-j}(1+|u|)^{-j})\)。为证变差界，注意每个频段为连续整数段，且 \(\sum_{a\in\mathbb Z}K_0(x-a)=1\)，因为 Fourier 支撑内的唯一整数为 0。在连续整数段内部将导数和换成外面两尾的负和，外部直接用快速衰减，故导数绝对值仅在每个端点的 \(O(1)\) 邻域内有常数级积分，远离端点可按距离的任意负幂积分。缩放不改变总变差。

对任意 \(\sum_{b,q}|\lambda_{b,q}|^2=1\)，将 (69) 线性组合。舍去 \(|q\alpha-b|>1\) 的部分（误差任意幂小），其余只需 \(-1\le\alpha\le2\)。把此区间分成等长、长度 \(\asymp1/M\) 且至多 \(1/M\) 的小格。对给定 \(q\)，任一小格仅与常数个 \(b\) 相交，反之每个 \((b,q)\) 的支撑也只与常数个小格相交。于每格分别用 (67) 的变差版本，并把重复的常数个 \(b\) 拆开，得
\[
 \int_{-1}^2\left|\sum_{q,b}\lambda_{b,q}
 A_q^*(q\alpha)W_P(q\alpha-b)1_{|q\alpha-b|\le1}\right|^2 d\alpha
 \ll M^{1/2+o(1)}.
\]
乘回 \(\|G\|_{L^2([-1,2])}\ll M^{1+o(1)}\)，取对偶即证 (68)。

因此对每个 \(q\) 可独立选**任意**一组 \(\mathcal V_q\subset\mathbb Z/q\mathbb Z\)，若 \(\sum_q|\mathcal V_q|\le M^{3/2-\delta}\)，则
\[
 \sum_q\sum_{b\in\mathcal V_q}|B'_{b,q}|
 \ll M^{2-\delta/2+o(1)} .\tag{70}
\]
这是联合高 \(a\) 上的真实子估计，\(b\) 是 \(r\bar d\bmod q\)，不是原 \(r\)。例如每个 \(q\) 上可任意取 \(M^{0.48}\) 个 \(b\)，合计为 \(O(N^{0.995+o(1)})\)。若用户希望在重排后始终保持 \((d,q)=1\)，也可对这个条件展开 \(f\mid(q,d)\) 容斥，在 (69) 取对应 \(G_f\)（加上 \(f\mid d\)）。有 \(\|G_f\|_2^2\ll M^{2+o(1)}/f\)，对每个 \(q\) 的 \(f\) 和先用 Cauchy 损 \(\tau(q)\)，再对 \(f\) 调和求和，(68)–(70) 仍成立。

### 7.3 改进后的 DI 代入

将 (41) 的 \(bN\bmod q\) 取成 \(1\le j\le q\)，令
\[
 \widetilde W_{j,q}=\beta_q e(-j/q)B'_{j\bar N\bmod q,q}.
\]
这次要控制 \(\sum_{q,j}\widetilde W_{j,q}e(j/q)\)。由 (68)，\(\|\widetilde W\|_2\ll M^{5/4+o(1)}\)。由于 \(d\) 已在系数内合并，(64) 可取 \(R\asymp1,\ r=1,\ S\asymp M,\ T\le M,\ C=D=3/4\)，光滑变量仍锁定在 1。\(r=1\) 可取原文二进参数 \(R=3/4\)。在最大 \(T\) 尺度，逐项得到

| DI 的项 | \(\mathscr J^2\) | 开根并乘 \(M^{5/4}\) | 与目标 \(N\) 的幂差 |
|---|---:|---:|---:|
| \(CS(RS+T)(C+DR)\) | \(M^2\) | \(M^{9/4}=N^{9/8}\) | \(1/8\) |
| \(C^2DS\sqrt{(RS+T)R}\) | \(M^{3/2}\) | \(M^2=N\) | 0，尚缺对数节省 |
| \(D^2TR\) | \(M\) | \(M^{7/4}=N^{7/8}\) | 已省 \(1/8\) |

每项容许 \(N^{o(1)}\)。这个版本改进了 6.2 节的**代入结果**，其主项与直接对 \(b,q\) 用 Cauchy 的量级一致。它没有把原和本身的 \(O(N)\) 基线改成 \(O(N^{1-\nu})\)。在这一模板中若只改进 (68)，就须达到 \(\|\widetilde W\|_2\ll_A M L^{-A}\) 并用直接 Cauchy，或者在主项中利用额外的相位相关。只优化例外谱因子不会解决第一项。事实上，对合并后的任意二维系数，取 \(\widetilde b_{j,q}=e(-j/q)\) 即得算子二范数精确为 \((\sum_{q\in\mathcal Q}q)^{1/2}\asymp M\sqrt{\varphi(N)/N}\)。所以若只输入数组二范数，DI 的第一项在幂次上已无法普遍减小。这不意味着 (68) 的上界对真实数组必然锐利。

## 8. 把有理数邻域推到 \(M\) 以下仅差对数幂

本节把 (46) 中的固定幂差推进到对数幂差。在 (41) 中，所有 \(s\le M/L^B\) 的一整族弧可以同时去掉。在 (47) 的完整目标中也有相应的等价分解。代价是这里要求同分母的所有既约分子共用弧形，以便利用 Ramanujan 和。所用的素数信息全部来自 GRH。

### 8.1 一个有任意外权和截点的中间估计

取第 2.3 节的 \(F_*\) 或第 2.2 节的 \(F\)，把系数合并成
\[
 F_0(\alpha)=\sum_{m<N}z_m e(-m\alpha).
\]
在任意一种情形中，\(|z_m|\ll\tau(m)\)。对任意 \(D_0>0\)，可取足够大的 \(B=B(D_0)>0\)，使
\[
 \boxed{\displaystyle
 \sum_{\substack{r\le 2S\\(r,N)=1}}
 \left|\sum_{\substack{m<N\\m\equiv N\bmod r}} z_m e(-tm/N)\right|
 \ll_{D_0} NL^{-D_0},
 \quad N^{0.48}/2\le S\le M/L^B,\qquad |t|\le 4M/S .} \tag{71}
\]
此处 \(r\) 是辅助分母的约数。外权 \(z_m\) 保留原始 \(q\) 的任意符号，不含 \(\Lambda(N-m)\)。绝对值是在这些 \(q\) 已带符号相加之后对 \(r\) 取的。以下给出证明，避免套用不含这些外权和截点的现成分布命题。

**容斥、导子分层。** 略去 \(m\le N^{0.99}\)，按 \(r\mid N-m\) 的计数，总成本 \(N^{0.99+o(1)}\)。在 \(m=qk\) 上按 \(w'\mid(q,k)\) 展开互素指示，\(w'>N^{0.01}\) 时有 \((w')^2\mid m\)，成本也为 \(N^{0.99+o(1)}\)，用到 \(m<N\) 严格成立。固定其余 \(w'\)，写 \(q=w'v,\ k=w'u\)。保留完整的 \(\mu(u)1_{(u,w'N)=1}\) 和任意 \(v\) 权。所需的是 \((w')^2 vu\equiv N\bmod r\)，非空必有 \((w',r)=1\)。按全部角色展开，系数模长 \(1/\varphi(r)\)。小导子 \(f\le N^{0.1}\)（包括主特征）的部分，直接逐 \(q\) 用 (43) 和分部求和，单个角色上所有项合计至多
\[
 N^{o(1)}(1+|t|)\sum_{w'}\sum_{v\le N^{0.51}/w'}
 \sqrt{\frac{N}{(w')^2v}}
 \ll N^{0.775+o(1)} .
\]
这里 \(t\) 使总变差至多 \(O(1+|t|)\)，平滑 \(w\) 权代价有界，逐 \(q\) 截点仍是区间。对 \(r=fh\) 求和，导子 \(f\) 的角色至多 \(f\) 个，故总成本 \(\ll N^{0.875+o(1)}\)。

**大导子的两组变量。** 在剩余部分 \(\mu(u)\) 先用第二轮第一稿 §5 的精确多项恒等式，取 \(J=20,\ u\le N\)。于是有不超过 20 个 \(\mu_{\le N^{0.05}}\) 因子、19 个权为 1 的因子，另有任意权的 \(v\)。互素条件分到各因子，按二进区间细分，全部尺度乘积与 \(N/(w')^2\) 至多相差一个上界常数，并且有贡献时至少为常数乘 \(N^{0.97}\)。各盒只取实际可行者。

若有因子尺度 \(Z>N^{0.8}\)，必是自由因子。先固定其他变量，此时它跑区间。对导子 \(f>N^{0.1}\) 的非主特征，可用
\(\ll\sqrt f\,N^{o(1)}\)
的区间和界。确实，本原角色展开到模 \(f\) 的加性频率，零频为零，每个系数至多 \(f^{-1/2}\)，用几何级数即得 \(O(\sqrt f\log(2f))\)。非本原和附加互素条件用除数容斥，乘 \(1+|t|\) 作分部求和。对每个 \(r\)，全部角色个数与归一化的分母相消。固定其他变量的方法数至多 \(N^{0.2+o(1)}/(w')^2\)。故所有此类项至多
\(N^{0.2+0.5+0.25+0.02+o(1)}=N^{0.97+o(1)}\)。

若所有因子规模都不超过 \(N^{0.8}\)，按任意固定顺序累乘到首次达到 \(N^{0.08}\)，此组上限 \(N^{0.88}\)，剩下的乘积至少 \(\gg N^{0.09}\)。两组长度 \(X,Y\) 均 \(\ll N^{0.92}\)，且 \(XY\ll N/(w')^2\)。依 \(v\) 而定的 \(u\) 上下界均可如 2.1 用截断 Perron 分离，\(v\) 权保留原来的阈值，\(u\) 上各因子的虚幂可分。对平衡情形的固定光滑权可先做分部求和。同一盒的 \(e(-t(w')^2vu/N)\) 在对数乘积坐标上可分离，总变差代价 \(O(\sqrt{1+|t|})\)。这是因为乘积在缩放后处于固定紧区间，变换在长 \(O(1+|t|)\) 的频段内用 Cauchy 和 Plancherel，外部任意多次非驻相分部积分。两侧合并后的二范数分别 \(\ll\sqrt X L^{C_0},\sqrt Y L^{C_0}\)，其中 \(C_0\) 固定。这由每项至多为一个固定阶除数函数及 \(\tau_j(n)^2\le\tau_{j^2}(n)\) 得出。此处不能将对数损失改成 \(N^{o(1)}\)。

按 \(r=fh,\ f\sim R\) 分组，\((uv,h)=1\) 分到两组。由第一稿 (4) 的本原角色大筛，固定 \(h,R,w'\) 的贡献至多
\[
 \frac{L^{C_1}\sqrt{1+|t|}}{h}
 \left(\frac{XY}{R}+\sqrt{XY}(\sqrt X+\sqrt Y)+R\sqrt{XY}\right).
\]
用 \(R\gg N^{0.1},\ R\le 2S,\ \sqrt{1+|t|}\ll\sqrt{M/S}\) 求和。所有二进分块、\(h,w'\) 的调和和只付固定对数幂，总结果为
\[
 \ll L^{C_2}\left(N^{0.97}+MS\sqrt{M/S}\right)
 =L^{C_2}\left(N^{0.97}+N\sqrt{S/M}\right).
\]
这里 \(C_2\) 不随目标 \(D_0,B\) 改变。充分增大 \(B\) 即证 (71)。全过程没有逐 \(q\) 假设任何良分解权。

### 8.2 两种素数侧和的局部均值

取 \(s\le M/L^B,\ T_s=2M/s,\ \alpha=b/s+t/N\)。对 (41) 采用原来的 \(G\)，对完整目标先用第二轮的短项估计补回前三项，即用
\[
 G_\Lambda(\alpha)=\sum_{n<N,(n,N)=1}\Lambda(n)e(-n\alpha).
\]
因为所要处理的是整个积分，补回这些项在整圆上的代价为 \(O(N^{0.9995+o(1)})\)。没有主张这些短项在每段弧上都小。为简化证明，可事先删去两种 \(G\) 内的高次素数幂。\(G_\Lambda\) 被删部分的二范数 \(\ll N^{1/4+o(1)}\)，平衡 \(G\) 被删部分的二范数 \(\ll N^{3/8+o(1)}\)，由除数重数界即得。与 \(F_0\) 相乘积分有幂省。以下仍将删幂后的记为 \(G_0\)。

均有与 \(b\) 无关的主项 \(P_s(t)\)，满足
\[
 |P_s(t)|\ll \frac{N L \tau(s)}{s(1+|t|)},\qquad
 \sum_{b\bmod s}^{*}\int_{-T_s}^{T_s}
 |G_0(b/s+t/N)-P_s(t)|^2\frac{dt}{N}
 \ll M L^{C_3}\tau(s)^{C_3}. \tag{72}
\]
以下说明两种情形。对主特征，素数和用相应的普通实积分作主项，其他特征主项为零。GRH 下对任意多项式大小的模数、\(|\xi|\le N^{C}\)、\(1\le V\le N\)、区间 \(J\subset[V,2V]\)，
\[
 \sum_{p\in J}(\log p)\chi(p)p^{i\xi}
 -1_{\chi=\chi_0}\int_J x^{i\xi}dx\ll_C\sqrt V L^4.
 \tag{73}
\]
用半整数 Perron 高度 \(N^{C+10}\)，移到 \(1/2+1/L\)，主特征取留数。为给出对数型损失，第二轮 (23) 的圆盘论证取外半径 \(3/2-1/(4L)\)，内半径 \(3/2-1/(2L)\)。Borel–Carathéodory 给 \(\log L(z,\chi)\) 的解析分支 \(O_C(L^2)\)，再用 Cauchy 给对数导数 \(O_C(L^3)\)，积分多一个 \(L\)。主特征先将 \(\zeta(z)\) 改成 \((z-1)\zeta(z)/(z+1)\) 再处理有限的 Euler 因子，移线时将极点项恢复。高次幂合计 \(O(\sqrt V L^2)\)，删去除 \(N\) 或多项式大小模数的素数至多损 \(O(L^2)\)。整数端点与半整数实积分只差常数。

对于 \(G_\Lambda\)，取
\[
 P_s(t)=\frac{\mu(s)}{\varphi(s)}\int_1^N e(-tx/N)\,dx .
\]
删非单位素数仅损 \(O(L^2)\)。在每个二进区间 \(p\sim V\) 上，对单位群特征展开后对 \(b\) 正交。如 (45) 那样，先截对数频率至 \(O((1+T_s V/N)L^{2})\) 或使用下述分段尾界，再将 \(t\) 的积分转到对数频率，尺度因子为 \(1/V\)。各特征误差用 (73)，故每块总量 \(\ll s(1+T_s V/N)L^{C_4}\ll M L^{C_4}\)。

对平衡 \(G\)，因 \(p=\ell\in I,\ p>s\)，可按 \(g=(d,s)\)，\(\rho=s/g\) 展开，取
\[
 P_s(t)=\sum_d u_d \frac{\mu(\rho)}{\varphi(\rho)}
 \int_I e(-tdx/N)\,dx,\qquad \rho=s/(d,s).
\]
由 \(d\asymp M,\ \#\{d:g\mid d\}\ll M/g\) 得第一个界。对每个 \(g\) 的非主部分及主特征的误差，按 (45) 的同样两次等距，有一个 \(g/N\) 乘对数幂的因子，素数角色多项式减去实积分后用 (73) 的平方界 \(M L^8\)，\(d/g\) 的多项式用 (44)。在长度 \(O(T_s L^2)\) 的对数频段，合计
\[
 \ll \frac{g}{N} L^{C_5}\, M\cdot
 \frac M g\left(\frac{s}{g}T_s+\frac M g\right)
 \ll \frac M g L^{C_5}.
\]
合并 \(g\mid s\) 即得 (72)。这里 (44) 只需一因子 \(O(L)\)，Gauss 和和欧拉函数损失也只有对数。

为明确上述 Mellin 截尾的对数代价，可在反演时取固定常数倍的主频段 \(1+T_sV/N\)（平衡时 \(T_s\)），在固定紧支撑尺度外加光滑截断。主频段之外的每个二进频段 \(|\xi|\asymp H\) 都满足非驻相，变换核逐点 \(O_j(H^{-j})\)。在多项式高度以下用 (73) 与 (44) 控制这一段的两个多项式，核的一次 Cauchy 至多给 \(H^{1-2j}\) 乘二范数平方，再乘 \(t\) 缩放后的区间长度 \(O(H)\)。取 \(j\ge4\) 后各频段可求和，仍受主段界控制。多项式高度以上可用任意阶分部积分和原系数的平凡界。这就避免了把 \(N^\epsilon\) 的损失混入 (72)。

### 8.3 合并小弧

令 \(\psi\) 为固定的光滑函数，支撑于 \([-2,2]\)，在 \([-1,1]\) 取 1，且 \(\|\psi^{(j)}\|_\infty\ll C^{j+1}(j!)^2\)。可用第二轮 §6.4 的过渡函数构造。对任意 \(|\omega_s|\le1\) 令
\[
 \Psi(\alpha)=
 \sum_{s\le M/L^B}\omega_s\sum_{b\bmod s}^{*}
 \sum_{l\in\mathbb Z}\psi\big(sM(\alpha-b/s-l)\big).
\]
充分大的 \(N\) 上各弧不交。则对任意给定 \(A>0\)，可选 \(B=B(A)\) 足够大，使
\[
 \boxed{\displaystyle
 \left|\int_0^1 F_0(\alpha)G_0(\alpha)e(N\alpha)\Psi(\alpha)\,d\alpha\right|
 \ll_A NL^{-A}.} \tag{74}
\]
这里允许把高次素数幂补回。对平衡 (41) 的**离散高频和**，以同一 \(\Psi\) 替换 (46) 的 \(\Psi_S\) 亦成立。

证明如下。\(s<N^{0.48}\) 用 (48)（平衡时用 (42)）。对其余 \(s\)，(72) 的误差由 \(\sum_{s\le X}\tau(s)^j\ll_j XL^{2^j-1}\) 和 Cauchy 给出
\(O(N L^{C_6-B/2})\)，因 \(\|F_0\|_2\ll \sqrt N L^{3/2}\)。下看主项。对各个 \(s\sim S\) 同时对 \(b\) 求和，恰得到
\[
 \sum_{m<N} z_m e(-tm/N)c_s(N-m),\qquad
 c_s(v)=\sum_{\substack{r\mid s\\r\mid v}}r\,\mu(s/r).
\]
\(e(t)\) 的公共相位无影响。因 \((m,N)=1\)，只有 \((r,N)=1\) 可以出现。对每个这样的 \(r\)，有
\[
 \sum_{m<N,\ m\equiv N(r)}|z_m|\ll NL/r .
\]
这是因为 \(|z_m|\ll\tau(m)\)，小除数至多 \(M\)，按 CRT 逐除数计数给 \(O(NL/r+M)\)。于是每个 \(s\) 的主积分绝对值至多 \(N L^{C_7}\tau(s)^2/s\)。先去掉 \(\tau(s)>L^{D_1}\) 的分母，按三次矩及调和和可使总额任意对数幂小。对其余 \(s\)，用 (72) 的主项界及 \(\sum_{s\sim S,r\mid s}r/s\ll1\)，只需估计
\[
 L^{C_8+D_1}\int_{|t|\le4M/S}\frac{dt}{1+|t|}
 \sum_{\substack{r\le2S\\(r,N)=1}}
 \left|\sum_{m<N,\ m\equiv N(r)}z_m e(-tm/N)\right|.
\]
先依 \(A\) 选 \(D_1\)，再取 (71) 的 \(D_0\) 足够大，最后依 \(D_0\) 增大 \(B\)。全部对数损耗均可付清。

平衡块的离散版本用 2.2 的同一插值。现在 \(SM/N\le L^{-B}\)，对 \(\Psi\) 分部积分 \(j=\lceil L\rceil\) 次。非零混叠频率的总和受 \(O(C^{j+1}(j!)^2 L^{-Bj})\) 控制，\(B>4\) 时小于任意固定负幂。低 \(a\) 在高频投影中的影响仍为 \(O(N^{0.99+o(1)})\)。故 (74) 直接适用于 (41) 中以上整批重排网格点的光滑加权和。

结论是，在完整 (36) 经过补回已证小项的表达式上，或在平衡块的 (41) 中，仍可取权 \(1-\Psi\) 作为未解部分，这里的 \(\omega_s=1\)。Dirichlet 逼近说明其每一点都有一个 \(M/L^B<s\le M\) 量级的分母，具体地，\(0,\alpha,\ldots,\lfloor M\rfloor\alpha\) 在圆周上的最小间距不超过 \(1/(\lfloor M\rfloor+1)\)，约分后误差仍不超过 \(1/(sM)\)。大分母仍占整圆的主要部分，不能由 (74) 断言余和已小。

## 9. 对整个 (36) 作频率重排

第 7 节的短区间论证并不依赖 \(q\) 和 \(k\) 同长。这里把它用于整个剩余问题。先补回 (20) 已控制的那部分，得到 (47)。若仍想在高频上工作，则对 (47) 再采用 (36) 的同一高频截断。补回的部分在高频亦小，因为其全频已估小，低频则由第二轮 §8.1 对任意逐点 \(N^{o(1)}\) 的系数成立。等价变换以后不再将 \(\mathcal C(k)\) 的指示单独带入 \(G_*\)。

固定 \(q\sim Q,\ k\sim K,\ P_K=4K\)，记
\[
 c(n)=1_{(n,N)=1}\sum_{h\mid n}b_h,\quad
 I_q'=\{1\le n\le y_q:K\le(N-n)/q<2K\}.
\]
这里 \(I_q'\) 是整数区间，不先施加 \(q\mid N-n\)。定义
\[
 E_{b,q}=\frac1{qP_K}
 \sum_{|a|>KN^{-0.02}} A_{q,K}(a)
 \sum_{n\in I_q'} c(n)e\left(\frac{bP_K+a}{qP_K}(N-n)\right),
 \qquad b\bmod q, \tag{75}
\]
其中 \(a\) 仍限平衡代表元。由 \(b\) 的正交，\(\sum_b E_{b,q}\) 正好还原补回后的对应高频块。取 \(K\ge N^{0.02}\)，更小的块按第二轮的短 \(k\) 界处理。则
\[
 \boxed{\displaystyle
 \sum_{q\sim Q}\sum_{b\bmod q}|E_{b,q}|^2
 \ll N^{o(1)} QK\left(1+\frac K{\sqrt Q}\right).} \tag{76}
\]
所有 \(q\) 都沿用 \((q,N)=1,\ \mu^2(q)=1,\ q\le N^{0.51}\) 的限制。

证明中先将 (67) 改为长度 \(1/Q\) 的任意区间上的算子界
\[
 \int_{\mathcal J}\left|\sum_{q\sim Q}\lambda_q
 \sum_k \mu(k)1_{(k,qN)=1}w_1(k/K)e(-qk\alpha)\right|^2 d\alpha
 \ll N^{o(1)}(1+K/\sqrt Q)\sum_q|\lambda_q|^2.
\]
照 7.1 作 \(w'\mid(q,k)\) 容斥，对 \((w')^2\alpha_0\) 取分母 \(s\ll\sqrt Q\) 的 Dirichlet 逼近。此时 \(T\ll K+QK/((w')^2 s\sqrt Q)\)，故 \(sT\ll K\sqrt Q\)。固定 \(w'\) 后相应上界因子为
\[
 \frac{K/w'}{QK}\left(sT+Q/w'\right)\ll
 (1+K/\sqrt Q)/w' .
\]
同样合并公因子并允许区间上的有界变差权即可。变差分解二分到长度小于 \(N^{-20}\)，层数 \(O(\log N)\)，这也涵盖 \(Q=1\)。

对 (75) 先删空区间，再做精确插值。非零系数的实际频率 \((N-n)/q-k\) 的模至多 \(2K=P_K/2\)，可将 7.2 中的 \(\widehat K_0\) 改为在 \([-0.51,0.51]\) 上恒 1 且支撑于 \((-0.9,0.9)\)。整数平移和仍为常数，因而变差界不变。先作插值很重要，若先移去 \(I_q'\)，就不能据此断言频带宽度小于 \(P_K\)。插值后把所有 \(n\) 限在共同区间
\(1\le n<N,\ QK\le N-n\le 4QK\)。
按半整数 Perron 分离 \(I_q'\)，起线取 \(1/L\)，把有界模长因子归一化，积分代价 \(O(L)\)，每个分离项在 \(q\) 和 \(n\) 侧的权均可取模长至多 1。必要时在 \(N-n\) 而非 \(n\) 上分离，结果相同。删去插值核 \(|q\alpha-b|>1\) 部分只损任意负幂，因 \(P_K\ge 4N^{0.02}\)。此时所有分离后的 \(G\) 多项式二范数均 \(\ll(QK)^{1/2}N^{o(1)}\)。用长度 \(\asymp1/Q\) 且不超过 \(1/Q\) 的等长小格，重复 (69) 的对偶论证即得 (76)。

于是，对每个 \(q,K\) 独立选任意一组重排频率 \(\mathcal V_{q,K}\)，若
\[
 \#\mathcal V_{q,K}\le N^{-\delta}\min(K,\sqrt Q)
\]
则在这些频率上甚至有
\[
 \sum_{Q,K}\sum_{q\sim Q}\sum_{b\in\mathcal V_{q,K}}
 |E_{b,q}|\ll N^{1-\delta/2+o(1)} . \tag{77}
\]
逐块的 Cauchy 因子为
\(QK\sqrt{\#\mathcal V_{\max}(1/K+1/\sqrt Q)}\)，再求和即可。本估计不控制任意多组的总和。特别是 \(q=1\) 时可能根本选不到一个 \(b\)，不能以 (77) 消去该模数。

## 10. 其他谱估计、互反与三线性估计的量级核对

### 10.1 保留移动相位时的 Bettin–Chandee 界

取 [Bettin–Chandee 定理 1，原文式 (1.2)](https://arxiv.org/pdf/1502.00769#page=2)，具体陈述见第二轮 §7.2。令 \(d,q\asymp M\)，在独立系数的双线性情形中，乘子 \(\theta\ne0\) 时，两个二范数以外的损失为
\[
 M^{o(1)}(1+|\theta|/M^2)^{1/2}
 \left(M^{19/20}+M^{7/8}\right). \tag{78}
\]
若取 \(\theta=rN,\ |r|\asymp M\)，它为 \(M^{1.45+o(1)}\)，大于逐项 Cauchy 的 \(O(M)\)。互反 (39) 交换两边不会改变 \(N=M^2\) 的大小。额外的 \(e(rN/(qd))\) 还需分离。实变量 \(q/M,d/M\) 上它有 \(O(|r|)\) 的一阶导数成本，用对数乘积的一维 Mellin 变换可以改为 \(O(\sqrt{1+|r|})\) 的一范数成本，但没有负幂收益。完整三线性版即使先忽略联合系数问题，以三边长度 \(M\)、乘子 \(N\) 代入，两项除去系数范数后的指数也分别为 \(1/2+1.30=1.80\) 和 \(1/2+1.375=1.875\)，大于直接 Cauchy 的 \(1.5\)。

一个真正可以应用 (78) 的方案是改用 \(j\equiv rN\bmod q\) 并固定 \(j\)。先做 (54) 的 Mellin 反演。将 \(qP\) 的虚幂、\(\beta_q\)、\(q^{-1}\) 和 \(L_{q,r_q(j)}(t)\) 及下面的 \(V_q(t)\) 都放入 \(q\) 侧，
\[
 V_q(t)=P^{-1}\sum_{a\in\mathcal H}
 A_q(a)e(aN/(qP))\int\psi(x)x^{it-1}e(-ax)\,dx .
\]
由两次等距 \(\int|V_q(t)|^2dt\ll1\)。在 \(d\) 侧只有 \(u_d d^{-it}\)，逆元条件 \((d,q)=1\) 正好是定理允许的条件。此时 \(\theta=j\le q\)，乘子成本为常数。对 \(j,t\) 先看 \(q\) 侧范数的平方积分和，由
\(\sum_{j=1}^q|L_{q,r_q(j)}(t)|^2=q\sum_\ell |v_\ell|^2\ll M^2L\)
得该量 \(\ll ML\)。再对 \(j\) 和长 \(O(M)\) 的 \(t\) 区间用 Cauchy，整个预算
\[
 \ll M^{19/20+1/2+1+1/2+o(1)}=M^{2.95+o(1)} .
\]
固定 \(j\) 时确实获得单个双线性和的节省，恢复约 \(M^2\) 个离散和连续频率尺度后仍然不够。把 \(j\) 放回独立三线性系数的位置会遗漏 \(L_{q,r_q(j)}(t)\) 的联合依赖。

### 10.2 优化的 DI 型完整 Kloosterman 和界

直接核对了 [Pascadi，Compositio Mathematica 161 (2025)，正式版定理 3.10](https://www.cambridge.org/core/journals/compositio-mathematica/article/smooth-numbers-in-arithmetic-progressions-to-large-moduli/D8E4EE07BDAA6D41CCD8C5455D81CD7A)，对应 [arXiv v3 定理 3.9](https://arxiv.org/html/2304.11696v3#S3)。对多项式尺度 \(X,Y,R,S,C\gg1\)，固定光滑紧支撑在正常数区间的 \(g\)，任意 \(\omega\in\mathbb R/\mathbb Z\) 与任意复数组 \(a_{m,r,s}\)，该结果为
\[
 \begin{split}
 &\left|\sum_{r\sim R,s\sim S,(r,s)=1}
 \sum_{m\sim X}a_{m,r,s}
 \sum_{n\sim Y}e(n\omega)\sum_{(c,r)=1}g(c/C)
 S(m\bar r,\pm n;sc)\right|\\
 &\ll_\epsilon N^\epsilon
 \left(1+\frac{C}{R\sqrt S}\right)^{\theta_{\max}}
 \|a\|_2\sqrt{YRS}
 \left(\frac{C^2}{R}(X+RS)(Y+RS)+XY\right)^{1/2},
 \qquad \theta_{\max}\le7/32 .
 \end{split} \tag{79}
\]
这里 \(n\) 方向只允许共同的加性特征。以下完整化避免在该位置直接放入 \(v_\ell U_q((N-d\ell)/q)\)。

取固定光滑紧支撑于正数区间的 \(W\)，满足 \(\sum_{l\in\mathbb Z}W(x+l)=1\)。那么
\[
 e(j\bar d/q)=\frac1q\sum_{n\ge1}W(n/q)e(-n/q)S(j\bar d,n;q).
\]
按 \(n\bmod q\) 完整求和后只剩逆元等于 1 的项。将 \(n\) 切为有限个尺度 \(Y\asymp M\)，把 \(W(n/q)e(-n/q)\) 在 \(n/M\) 上作 Fourier 反演。变换逐 \(q\) 一致快速衰减，每个频率的系数留在外部数组，\(e(n\omega)\) 的 \(\omega\) 是共同的。取 \(C\asymp1\) 并令 \(g\) 只选 \(c=1\)。下表列出两种满足原定理条件的代入。

| 参数 | 未合并 \(d\) | 用 (68) 合并 \(d\) 后 |
|---|---:|---:|
| \(X,Y,S\) 最大尺度 | \(M,M,M\) | \(M,M,M\) |
| \(R\) | \(M\) | \(3/4\)（只取 \(r=1\)） |
| 数组二范数（含 \(1/q\)） | \(M^{o(1)}\) | \(\le M^{1/4+o(1)}\) |
| 例外谱因子 | \(O(1)\) | \(O(1)\) |
| \(\sqrt{YRS}\) | \(M^{3/2}\) | \(M\) |
| 根号内第一项 | \(M^3\) | \(M^2\) |
| 根号内 \(XY\) | \(M^2\) | \(M^2\) |
| 乘回后 | \(N^{3/2+o(1)}\) | \(N^{9/8+o(1)}\) |

按正式版本的半开二进区间，含 \(m=1\) 的首段也可取 \(X=3/4\)。所以就此合法完整化而言，哪怕形式上令 \(\theta_{\max}=0\)，关键指数也不改变。文中“差 \(1/8\)”专指这条改进后仍可核验的谱估计链，绝非声称所有可能的谱变换都必须损失 \(N^{1/8}\)。

### 10.3 再核实未合并系数的准确大小

本段把 (65) 加强到常数倍。对 \(|\beta_q|=1\) 有
\[
 \boxed{\displaystyle
 \|W_{j,d,q}\|_2^2\asymp M^2 L\left(\frac{\varphi(N)}{N}\right)^3 .} \tag{80}
\]
这里的 \(W_{j,d,q}\) 是 (62) 的真实系数，与 10.2 的光滑函数无关。以下给出细节。

设 \(p_q=\varphi(qN)/(qN)\)，\(X=N-qk\asymp M^2\)。先证明在固定 \(k\) 下，
\[
 \#\{d\in I,(d,qN)=1,\ \ell\in I\text{ 为素数},\ |d\ell-X|\le q\}
 \ll M p_q/L . \tag{81}
\]
取非负光滑紧支撑函数 \(\phi\)，在 \([-1,1]\) 上至少为 1，以 \(\phi((d\ell-X)/q)\) 放大。对 \(t\le M^{0.04}\)，限定 \(t\mid\ell\)，此时先数所有整数 \(\ell\)，Poisson 给
\[
 \sum_{d\in I,(d,qN)=1}\frac q{dt}
 \sum_{h\in\mathbb Z}\widehat\phi(hq/(dt))e(-hX/(dt)).
\]
零频为 \(C_*/t,\ C_*\ll Mp_q\)，由互素容斥即得。非零频先容斥 \(s\mid(d,qN)\)，令 \(d=sv\)，则相位 \(-hX/(stv)\) 的二阶导数绝对值 \(\asymp |h|s^2/(tM)\)。任意子区间的指数和至多常数倍
\(\sqrt{|h|M/t}+\sqrt{tM/|h|}/s\)。
为说明此界，若二阶导数绝对值 \(\asymp\lambda<1\)，一阶导数单调，删去距整数不超过 \(\sqrt\lambda\) 的各段。每段刨去 \(O(1+\lambda^{-1/2})\) 个整数，总段数 \(O(1+(M/s)\lambda)\)。其余段用单调相邻差和几何和分部求和界 \(O(\lambda^{-1/2})\)。可先删去跨段的端点。得 \(O((M/s)\sqrt\lambda+\lambda^{-1/2})\)。\(\lambda\ge1\) 时用平凡界。光滑振幅及其总变差 \(\ll_j t^{-1}(1+|h|/t)^{-j}\)，所以对 \(h\ne0\) 求和并对 \(s\mid qN\) 合并，总误差 \(M^{1/2+o(1)}\)。

用第一稿 §6 的初等 Selberg 平方权，筛限 \(Z=M^{0.02}\)，此处不预先排除任何小素数。该权满足 \(\lambda_1=1,\ |\lambda_u|\le u\)，其 \([u,v]^{-1}\) 主二次型为 \(1/\sum_{j\le Z}\mu^2(j)/\varphi(j)\ll1/\log Z\)。所有被计素数均大于 \(Z\)，故由非负上界筛得 \(O(Mp_q/L+Z^4M^{1/2+o(1)})\)，即 (81)。

由 \(|a|\le P/2\) 和离散、连续两种 Parseval，
\[
 \sum_{k=1}^{P}\sup_{|x-k|\le1/2}
 \big(|U_q(x)|^2+|U'_q(x)|^2\big)
 \ll\int_0^P(|U_q|^2+|U'_q|^2+|U''_q|^2)
 \ll\sum_k |m_q(k)|^2\ll M p_q.
\]
(63) 中对每个 \((d,\ell)\) 取最近整数 \(k\)。由 (81) 及上式，每 \(q\) 的范数平方至多 \(O(ML p_q^2)\)，高次幂用 (61) 和 \(O(M^{1/2+o(1)})\) 个可能的 \(\ell\) 直接吸收。

下界重做 (66)，这次取充分小的**固定** \(\Delta>0\)。同一证明给至少 \(c_0\Delta M^2 p_q^2/L\) 的权。删去满足 \(\sup_{|x-k|\le1/2}|U'_q(x)|>1/(4\Delta)\) 的 \(k\)，至多 \(O(\Delta^2 Mp_q)\) 个，按 (81) 所失至多 \(O(\Delta^2 M^2p_q^2/L)\)。选 \(\Delta\) 使其低于原下界的一半。再删去 (66) 中的低频坏点，仍有足够多的 \((d,\ell)\) 使 \(|U_q(z)|\ge1/2\)。乘回 \((\log\ell)^2/q\) 得每 \(q\) 下界 \(\gg ML p_q^2\)。

最后 \(\sum_{q\in\mathcal Q}p_q^2\asymp M(\varphi(N)/N)^3\)。为此写 \(f(q)=\mu^2(q)(\varphi(q)/q)^2=1*h\)，则 \(h(p)=-2/p+1/p^2,\ h(p^2)=-(1-1/p)^2\)，其余高次幂为零。固定 \(\epsilon>0\) 有 \(\sum |h(u)|/u^{1/2+\epsilon}<\infty\)。展开并对另一因子的 \((v,N)=1\) 容斥，得 \(\sum_{q\in I,(q,N)=1} f(q)=|I|(\varphi(N)/N)\prod_{p\nmid N}(1+h(p)/p+h(p^2)/p^2)+O_\epsilon(M^{1/2+\epsilon}\tau(N))\)。各局部因子为正，乘积一致有界且远离 0，故 (80) 成立。

## 11. 从模 \(q\) 改到模 \(N\)　完整 Kloosterman 和的相关

### 11.1 正交恒等式

对平衡块 (38)，先补回 \(O(N^{0.99+o(1)})\) 的低频。写
\[
 x=qk,\quad y=d\ell,\quad
 f_x=\sum_{qk=x,\ q\in\mathcal Q}\beta_q m_q(k),\qquad
 g_y=\sum_{d\ell=y}u_d v_\ell .
\]
可把 \(k\) 限于 \([0.45M,0.584M]\)，并允许每个 \(q\) 进一步截成各自的区间。前一种限制不删任何解，后一种对应移动截点。于是 \(0<x,y<N,\ (xy,N)=1\)，故 \(x+y=N\) 等价于 \(x\equiv-y\bmod N\)。

记 \(K_D(z)=D^{-1/2}S(1,z;D)\)，规定 \(K_1=1\)，\(U_D=(\mathbb Z/D\mathbb Z)^\times\)，\(U_1\) 为单元素群。对单位 \(x,y\) 有
\[
 \sum_{t\bmod D}K_D(tx)\overline{K_D(-ty)}=c_D(x+y).
\]
这由展开两个 Kloosterman 和，再对 \(t\) 正交即得。结合 \(1_{N\mid z}=N^{-1}\sum_{D\mid N}c_D(z)\)，可得到只含单位 \(t\) 的公式
\[
 \boxed{\displaystyle
 \mathscr S(\beta)=\frac1N\sum_{D\mid N} w_D
 \sum_{t\in U_D} X_D(t)\overline{Y_D(t)},\quad
 \begin{cases}
 X_D(t)=\sum_x f_x K_D(tx),\\
 Y_D(t)=\sum_y g_y K_D(-ty),\\
 w_D=\displaystyle\sum_{\substack{r\mid N/D\\(r,D)=1}}\mu^2(r)/r .
 \end{cases}} \tag{82}
\]
其中 \(g_y\) 为实数。验证非单位部分时，若 \(r=(t,D_0)\) 含与 \(D_0/r\) 共用的素因子，或 \(r\) 非平方自由，则 \(K_{D_0}(tx)=0\)。事实上只要 \(p^a\parallel D_0,\ a\ge2,\ p\mid t\)，局部和中把单位变量平移 \(p^{a-1}\)，倒数项的相位不变而线性项相位非平凡。否则令 \(D_0=rD,\ t=r t'\)。CRT 给
\(K_{D_0}(tx)=\mu(r)r^{-1/2}K_D(t'\bar r x)\)。
对两个因子分别应用此式，将 \(t'\bar r\) 重新编号即得 (82)。没有在外部引入特殊的 \(\mu(q)\) 符号。

### 11.2 小 \(D\) 与大 \(D\) 的稀疏频率

在 \(U_D\) 上对乘法角色作等距。\(K_D\) 的非归一化乘法 Fourier 系数模长为 \(|\tau_D(\chi)|^2/\sqrt D\le\sqrt D\)。因而
\[
 \|X_D\|_2^2\le\frac{D}{\varphi(D)}
 \sum_{\chi\bmod D}\left|\sum_x f_x\chi(x)\right|^2
 \ll N^{1+o(1)}(D+N),
\]
末步按模 \(D\) 的类合并，用 \(|f_x|\le\tau(x)\)。在 \(Y_D\) 上用 (43) 给 \(d\) 侧 \(\sqrt M N^{o(1)}\)，\(\ell\) 侧对所有角色的归一化均方至多 \(M^{1+o(1)}(1+M/D)\)，故
\[
 \|Y_D\|_2^2\ll N^{1+o(1)}(D+M).
\]
因此 (82) 中 \(D\le N^{0.999}\) 的全部项甚至在 \(t\) 上逐项取绝对值后也至多 \(N^{0.9995+o(1)}\)。但 \(D=N\) 时这两式只给 \(N^{1+o(1)}\)。

对大 \(D\) 另可应用已发表的 [Pascadi，GAFA，定理 1.1 第二式](https://link.springer.com/article/10.1007/s00039-026-00746-0)。对整数模 \(c\)，正整数 \(X,Y\ll c^{1/2+o(1)}\)，\((a,c)=1,\ |\alpha_m|\le1\)，任意 \(\beta_n\)，该式为
\[
 \left|\sum_{\substack{m\le X,n\le Y\\(n,c)=1}}
 \alpha_m\beta_n S(am,n;c)\right|
 \ll\sqrt X\|\beta\|_2 c^{1-1/276+o(1)} . \tag{83}
\]
这里第二个变量必须为单位。\(S(am,n;c)/\sqrt c=K_c(amn)\) 在 \(n\) 为单位时成立。

给出一个扩模细节，避免在 \(D=N^{0.999}\) 邻近把 \(M=N^{1/2}\) 错当 \(D^{1/2+o(1)}\)。对每个 \(D\) 分别在 \([(N/D)L^3,2(N/D)L^3]\) 中选择 \(p\nmid N\) 的素数。素数定理和 \(\omega(N)\ll L\) 保证存在。此时 \(p\le 2N^{0.001}L^3,\ c=Dp\asymp NL^3=N^{1+o(1)}\)。随 \(D\) 改变 \(p\) 很重要，不能把 \(c\) 的 \(N^{0.001}\) 倍放大计成对数损失。对任意 \(a\in U_p\) 取 \(A\equiv tp^2\bmod D,\ A\equiv aD^2\bmod p\)，则
\[
 K_c(A mn)=K_D(tmn)K_p(a mn).
\]
考察单位模 \(D\) 的两个变量，长度上界 \(X,Y\le M\)，权逐点 \(O(L)\)。分情形处理两个变量与 \(p\) 的互素性。

1. 两者都不被 \(p\) 整除时，在等式两侧乘 \(\overline{K_p(a mn)}\) 再对 \(a\in U_p\) 平均。平均平方为 \((p-1-1/p)/(p-1)\asymp1\)，由加性正交得出。额外的乘子在 \(U_p\) 的乘法 Fourier 展开有一范数 \(O(\sqrt p)\)，因为二范数 \(O(1)\)。每个特征可分入 \(m,n\) 权。由 (83) 控制。
2. 仅一个被 \(p\) 整除时，让不被 \(p\) 整除者作 \(n\)，\(K_p(0)=-1/\sqrt p\)，损失仍为 \(\sqrt p\)。
3. 两者都被 \(p\) 整除时，除去 \(p\) 后两长度 \(\le M/p\le\sqrt D\)，直接对 \(D\) 用 (83)。

合计得到 \(O(N^{o(1)}\sqrt{XY}\sqrt p\,c^{1/2-1/276})\) 的归一化和界。对 \(Y_D\) 直接分配 \(m=d,n=\ell\)，把 \(-1\) 并入单位乘子。对 \(X_D\) 先按 \(w'\mid(q,k)\) 容斥，\(m=q/w',\ n=k/w'\) 的长度均 \(\ll M/w'\)，乘子改成 \(t(w')^2\)，仍为单位。逐 \(q\) 截点用半整数 Perron 分离，每个权的绝对值和二范数控制不变。\(w'\) 调和求和，得
\[
 \sup_{t\in U_D}(|X_D(t)|+|Y_D(t)|)
 \ll N^{1-1/276+0.0005+o(1)},\qquad D>N^{0.999}.
\]
故每个大 \(D\) 任选至多 \(N^{0.006}\) 个单位 \(t\)，在 (82) 上合计
\[
 \ll N^{1-2/276+0.001+0.006+o(1)}
 \le N^{0.999754+o(1)} .\tag{84}
\]
这些是模 \(N\) 变换下的新频率，不能与原来的 \(a,r,b\) 直接对应。即使每个小集合均可控，也无法用逐组相加覆盖 \(D=N\) 的 \(\varphi(N)\) 个频率。这里主证明只用了正式发表的 (83)。

### 11.3 同一问题的高导子形式

设 \(\mathbb E_\chi=\varphi(N)^{-1}\sum_{\chi\bmod N}\)。再用单位群正交，平衡全频和等于
\[
 \mathbb E_\chi\,
 \chi(-1)\,F_\chi\,\overline{D_\chi P_\chi},\quad
 F_\chi=\sum_x f_x\chi(x),\quad D_\chi=\sum_d u_d\chi(d),\quad
 P_\chi=\sum_\ell v_\ell\chi(\ell). \tag{85}
\]
主特征单项用 (43) 对 \(k,d\) 分别求和后，除以 \(\varphi(N)\) 至多 \(N^{1/2+o(1)}\)。对任意非主特征子集 \(\mathcal E\) 记 \(\rho=\#\mathcal E/\varphi(N)\)。则
\[
 \left|\mathbb E_\chi 1_{\chi\in\mathcal E}
 \chi(-1)F_\chi\overline{D_\chi P_\chi}\right|
 \ll NL^{19/4}\rho^{1/4}. \tag{86}
\]
由 (73)（此处补回素数幂）有 \(|P_\chi|\ll\sqrt M L^4\)。又
\(\mathbb E_\chi |F_\chi|^2\ll M^2 L,\quad
\mathbb E_\chi |D_\chi|^4\ll M^2 L\)。
两式都是乘积相等的计数，因为各乘积小于 \(N\)，无额外模 \(N\) 混叠。具体地写第一对相应变量为 \(g a,g b,\ (a,b)=1\)，其余两个为 \(b v,a v\)。按 \(h=\max(a,b)\) 计，至多 \(O(h)\) 种既约对，\(g,v\ll M/h\)。求和给 \(O(M^2L)\)。Hölder 即得 (86)。

因而固定 \(A\) 时可去掉密度 \(\le L^{-4A-20}\) 的任意非主特征。还可只留下导子
\[
 f_\chi > N\exp\big(-(4A+100)(\log L)^2\big).
\]
令 \(T=\exp((4A+100)(\log L)^2)\)，\(s=1/\log L\)。小导子的密度至多
\[
 \frac{N}{\varphi(N)}\sum_{d\mid N,d\ge T}\frac1d
 \le \frac N{\varphi(N)}T^{-s}
 \prod_{p\mid N}(1-p^{-1+s})^{-1}.
\]
\(p\le L^2\) 部分的乘积由 \(p^s\le e^2\) 和调和和的粗界得 \(O(L^{50})\)，较大素数部分用 \(\omega(N)\ll L\) 得 \(O(1)\)。故可用 (86)。在常数和幂指数有余量时，以上删减也适用于原高频问题，因补回低频已经有幂省。

这里剩下的奇偶差有具体意义。两支撑满足 \(x< N/2 < y\)。即使各取两个 \(x\) 或两个 \(y\)，前者的和小于 \(N\)，后者的和在 \((N,2N)\)。因此不带 \(\chi(-1)\) 的两侧内积严格为 0，同时
\[
 \mathbb E_\chi\chi(-1)|F_\chi|^2=
 \mathbb E_\chi\chi(-1)|D_\chi P_\chi|^2=0 .
\]
两侧各自在奇特征和偶特征上的能量完全相等。这不决定两侧交叉内积的奇偶差。高导子上这个差仍需任意对数幂节省。

## 12. 原始逆元频率的任意子集　移动相位的联合四次矩

本节将 (58) 的区间限制完全去掉。对 (38) 的原始 \(r\)，令 \(\mathcal R_q\subset\mathbb Z/q\mathbb Z\) 任意，\(|\mathcal R_q|\le H\)。则
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{r\in\mathcal R_q}|Z_{qr}|
 \ll M^{7/4+o(1)} H^{3/4}.}\tag{87}
\]
例如 \(H=M^{0.32}\) 时得 \(N^{0.995+o(1)}\)。这允许各 \(q\) 分别按 \(|Z_{qr}|\) 大小挑选最难的 \(H\) 个频率，包括散布在不同剩余类的高 \(r\)。有理邻域的 (57) 在自身范围内更强。

### 12.1 保留 \(V_q(t)\) 的移动相位

取 10.1 中的 \(V_q\)，其 \(\psi\) 沿用 (54)。新估计是
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\int_{\mathcal T}|V_q(t)|^4dt
 \ll M^{o(1)} .} \tag{88}
\]
这里 \(\mathcal T\) 在 (54) 中给出。只有给定的一个 \(N\)。为证明它，固定 \(|t|\asymp T,\ c M^{0.96}\le T\le C M\)。在 \(a\) 上只保留 \(\mathcal H_T=\mathcal H\cap\{|a|\le C' T\}\)，其余由非驻相任意幂小。展开 \(1_{(k,q)=1}\) 的容斥，固定 \(g\mid q\)。对平方自由且与 \(N\) 互素的 \(g\)，定义
\[
 A_g^{[1]}(a)=\sum_{\substack{1\le k\le P\\g\mid k,\ (k,N)=1}}\mu(k)w(k/M)e(-ak/P),\qquad
 F_g(z)=\frac1P\sum_{a\in\mathcal H_T}A_g^{[1]}(a)e(az).
\]
不再有 \(q\) 依赖。写 \(k=gv\)，在 (51) 用 \(V=M/g,\ z=aM/P\)，得
\[
 \|F_g\|_\infty\ll L,\qquad
 \int_0^1 |F_g(z)|^2 dz\ll M^{o(1)}\frac T{Mg}.
 \tag{89}
\]
第一式同 (61)，第二式用 Parseval，因 \(\sum_{|a|\le C'T}|A_g^{[1]}(a)|^2\ll (M/g)T M^{o(1)}\)。

设
\[
 V_g^{[1]}(y,t)=\int F_g(y-x)\psi(x)x^{it-1}dx,\qquad
 y_q=N/(qP).
\]
则 \(V_q(t)\) 由 \(\sum_{g\mid q}\mu(g)V_g^{[1]}(y_q,t)\) 给出，误差任意幂小。各 \(y_q\) 落在长度小于 \(1/2\) 的区间，模 1 间距 \(\gg1/M\)。对固定 \(t\)，\((V_g^{[1]})^2\) 在 \(y\) 上是次数最多 \(P\) 的三角多项式。用间距 \(c'/M\) 的采样及导数的 Parseval，有
\[
 \sum_{q:g\mid q}|V_g^{[1]}(y_q,t)|^4
 \ll M\int_0^1 |V_g^{[1]}(y,t)|^4dy.
\]
这一步并不把 \(N\) 当成变量。

### 12.2 连续四次矩

对任意 1 周期连续函数 \(F\) 和 \(T\ge2\)，有
\[
 \int_0^1\int_{T\le|t|\le2T}
 \left|\int F(y-x)\psi(x)x^{it-1}dx\right|^4dt\,dy
 \ll_\psi \frac{\log(2T)}{T}\int_0^1|F(z)|^4dz . \tag{90}
\]
证明时对 \(y\) 和 \(\tau=t/T\) 分别用非负光滑紧支撑权放大，后者支撑远离 0。展开四次方，置 \(z_i=y-x_i\)。固定四个 \(z_i\)，核的相位为
\[
 T\tau\log\frac{(y-z_1)(y-z_2)}{(y-z_3)(y-z_4)} .
\]
所有 \(y-z_i\) 在正实轴的固定紧区间内。记
\[
 h=z_1+z_2-z_3-z_4,\qquad k=z_1z_2-z_3z_4,\qquad
 D=-yh+k .
\]
分子与分母相差 \(D\)。去掉 \(T\) 后，相位对 \((y,\tau)\) 的梯度模长 \(\asymp |D|+|D'|\asymp |h|+|k|\)。这是因为对数本身控制 \(|D|\)，对数导数与 \(D\) 一起控制 \(|D'|\)。任意固定阶的高阶偏导也为 \(O_j(|h|+|k|)\)，由对数差或商法则即得。把相位先除以 \(|h|+|k|\) 再反复沿梯度方向分部积分，连同 \(dt=T\,d\tau\)，核的绝对值至多
\[
 C_j T(1+T|h|+T|k|)^{-j}.
\]
若 \(h=k=0\) 直接用平凡界。

固定 \(z_1\) 且 \(0<\delta\le1\)，\(|h|+|k|\le\delta\) 要求
\[
 z_2=z_3+z_4-z_1+O(\delta),\qquad
 |(z_3-z_1)(z_4-z_1)|\ll\delta .
\]
因此在固定有界盒内的三维体积 \(\ll\delta^2\log(2/\delta)\)，后一条件只需积分 \(\min(1,\delta/|z_3-z_1|)\)。其余三个变量任一个固定时也成立。把四个 \(|F(z_i)|\) 的积用四次幂的算术平均放大，按 \(|h|+|k|\) 从 \(1/T\) 起二进求和，即得 (90)。

将 (89) 代入 (90)，乘回采样代价 \(M\)，固定 \(g\) 的贡献
\[
 \ll M^{o(1)}\frac M T\int_0^1|F_g|^4
 \ll M^{o(1)}/g .
\]
对 \(g\mid q\) 的四次幂展开只需损失 \(\tau(q)^3\)，再按 \(g\) 调和求和，最后合并 \(T\) 即得 (88)。

### 12.3 和 \(D,L\) 两侧合并

对单个 \(q\) 有
\[
 \sum_{r\bmod q}\int_{\mathcal T} |L_{qr}(t)|^4dt\ll M^{4+o(1)}. \tag{91}
\]
展开后 \(r\) 正交给出 \(\ell_1+\ell_2=\ell_3+\ell_4\)，因和的范围短于 \(q\)。产品差绝对值为 \(|(\ell_1-\ell_3)(\ell_2-\ell_3)|\)。对角 \(O(M^2)\) 组，各付 \(O(M)\) 的积分。非对角每组付 \(O(M^2/|(\ell_1-\ell_3)(\ell_2-\ell_3)|)\)，按 \(\ell_3\) 和两个差求和共 \(O(M^3L^2)\)。再乘 \(q\) 和四个系数的上界即得。

由 Mellin 反演，
\[
 Z_{qr}=\frac1{2\pi q}\int_{\mathcal T}
 (qP)^{it}V_q(t)D_{qr}(t)L_{qr}(t)\,dt+O(M^{-100}).
\]
对 \(D,L,V\) 联合用指数 \(2,4,4\) 的 Hölder，分别代入 4.2、(91)、(88)，得到
\[
 \sum_{q,r\in\mathcal R_q}|Z_{qr}|
 \ll M^{-1+o(1)}(M^3 H)^{1/2}(M^5)^{1/4}H^{1/4},
\]
即 (87)。其中左侧求和指 \(q\in\mathcal Q,\ r\in\mathcal R_q\)。若 \(H=M\)，预算仍是 \(M^{5/2+o(1)}\)，症结在于这里没有利用不同 \(r\) 的相位相消。

### 12.4 再扩大任意子集，并去掉逐 \(q\) 个数限制

在 (91) 中若只需少量 \(r\)，可用逐个 \(r\) 的四次矩节省。对 \(r/q=b/s+\gamma,\ s\le\sqrt M,\ s(1+M|\gamma|)\ll\sqrt M\)，用 (53) 的同一证明，将 \(\ell^{-it}\) 移入角色的 \(L\) 函数，得到
\[
 \sup_{t\in\mathcal T}|L_{qr}(t)|\ll M^{3/4+o(1)} .
\]
误差项仍由 \(\sqrt{Ms(1+M|\gamma|)}\) 控制。主特征实积分中 \(|t|\gg M^{0.96}\) 而 \(M|\gamma|\ll\sqrt M\)，故主项由非驻相给出 \(O(M/|t|)\)。由逐个 \(r\) 的二次矩 \(\int_{\mathcal T} |L_{qr}(t)|^2dt\ll M^{2+o(1)}\)，逐个四次矩至多 \(M^{7/2+o(1)}\)。以 \(M^{9/2+o(1)}H\) 代替 12.3 中的 \(M^{5+o(1)}\)，得
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{r\in\mathcal R_q}|Z_{qr}|
 \ll M^{o(1)}\min(M^{13/8}H,\ M^{7/4}H^{3/4}) .}\tag{92}
\]
所以 \(H\le M^{3/8-\delta}\) 时已有 \(O(N^{1-\delta/2+o(1)})\)。例如逐 \(q\) 任取 \(M^{0.365}\) 个 \(r\)，即为 \(N^{0.995+o(1)}\)。这里的 \(r\) 也可以换成 (62) 的 \(j\)，二者仅相差逐模的置换。

若只控制总数 \(J=\sum_q|\mathcal R_q|\)，可在每个 \(q\) 上单独对 \(L,V\) 用 Cauchy，再按 \(q\) 用 Cauchy。由 (88)、(91)，
\[
 \begin{split}
 \sum_q\sum_{r\in\mathcal R_q}\int_{\mathcal T} |V_q L_{qr}|^2dt
 &\ll M^{2+o(1)}\sum_q
 \left(|\mathcal R_q|\int_{\mathcal T} |V_q|^4dt\right)^{1/2}\\
 &\ll M^{2+o(1)}\sqrt J .
 \end{split}
\]
乘回 \(D\) 的二范数 \(O(M^{1+o(1)}\sqrt J)\) 及 \(1/q\)，得
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{r\in\mathcal R_q}|Z_{qr}|
 \ll M^{1+o(1)}J^{3/4}.} \tag{93}
\]
因此总数 \(J\le M^{4/3-\delta}\) 即有幂省。这个总数条件不限制逐模个数，与 (92) 是两个独立的充分范围。

## 13. 重排后可对较宽的一族 \(b\) 逐项取绝对值

设 \(1\le R\le\sqrt M\)。每个 \(q\) 取任意
\[
 \mathcal V_q\subset
 \{b\bmod q:\ \|b/q-h/s\|\le R/(sM)
   \text{ 对某个 }1\le s\le R,\ (h,s)=1\}.
\]
这里仍是 (40)–(41) 先补非单位项后的 \(b\)。则
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{b\in\mathcal V_q}|B'_{b,q}|^2
 \ll M^{1+o(1)}R^3,\qquad
 \sum_{q\in\mathcal Q}\sum_{b\in\mathcal V_q}|B'_{b,q}|
 \ll M^{1+o(1)}R^{5/2}.} \tag{94}
\]
因此 \(R=M^{0.396}\) 时为 \(N^{0.995+o(1)}\)。每个 \(q\) 可选集合的总规模上界为 \(O(R^2)\)，因为每个 \(h/s\) 附近有 \(O(1+R/s)\) 个点。若需要一个规模下界，取 \(R\to\infty,\ R=o(\sqrt M)\) 并用全部允许点，每个 \(h/s\) 至少有一个最近的 \(b/q\)，因 \(1/(2q)<1/M\)，不同弧互不重叠。由 \(\sum_{s\le R}\varphi(s)\gg R^2\) 知有 \(\asymp R^2\) 个点，后者由对 \([1,R]^2\) 内互素点作容斥即得。这个例子允许每模 \(\asymp M^{0.792}\) 个 \(b\)，它们的位置受到上述限制。

证明沿用 (69)。截去 \(|q\alpha-b|>1\) 后，所有有贡献的小格整体包含在 \(\mathfrak U(\{s\le R\},C R)\) 的有限个周期内。每个这样的小格选择一个所对应的 \(h/s\)，整格到它的距离 \(\ll R/(sM)\)。在 (67) 的证明中，直接把 \((w')^2h/s\) 约分成 \(b'/s'\)，则 \(s'\le s\)，
\[
 |\theta|\ll M R/s,\qquad
 s'(1+M R/s)\ll MR .
\]
这里 \(\theta=(M/w')^2((w')^2\alpha-b'/s')\)，取相应的实数提升。因此 (67) 的常数从 \(M^{1/2+o(1)}\) 降至 \(R M^{o(1)}\)，变差分片用同一有理数即可。另一方面按加强过的 (46) 的证明，(42) 也适用于 \(G\)，从而
\[
 \int_{\mathfrak U(\{s\le R\},C R)}|G|^2
 \ll M^{1+o(1)}R^2 .
\]
两式乘起来即得 (94) 第一式，由总点数 \(O(MR^2)\) 得第二式。这里允许对每个 \(b,q\) 独立选任意符号，且保留了原有高 \(a\) 投影。第 8 节以同一分母的全体分子共用弧形为代价覆盖更大的范围，两个估计所容许的权不同。

还可统一写成加权估计。令
\[
 H_{q,b}=\min_{1\le s\le\sqrt M}\{s+M\|sb/q\|\}.
\]
Dirichlet 逼近给 \(H_{q,b}\ll\sqrt M\)。若 \(H_{q,b}\le R\)，约分后该点属于 (94) 覆盖的集合。按 \(R\) 二进分层，最上面的常数倍 \(\sqrt M\) 段用 (68)，则
\[
 \boxed{\displaystyle
 \sum_{q,b}\frac{|B'_{b,q}|^2}{H_{q,b}^3}\ll M^{1+o(1)} .} \tag{95}
\]
任意选取的点只需 \(\sum_{\rm 选取} H_{q,b}^3\le M^{3-\delta}\)，就有逐项绝对值和 \(\ll M^{2-\delta/2+o(1)}\)。

## 14. 允许 \(b\) 在窗口内相消时，逐模窗口可扩至 \(M^{1-\delta}\)

与第 13 节不同，此节在每个区间内部保留 \(b\) 的相消，逐模绝对值仍在。对每个 \(q\in\mathcal Q\)，任取一个长度至多 \(H\) 的连续剩余类区间 \(J_q\)（允许绕回），\(1\le H\le M\)。有
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\left|\sum_{b\in J_q}B'_{b,q}\right|
 \ll M^{2+o(1)}\left((H/M)^{1/4}+M^{-0.02}\right).} \tag{96}
\]
例如 \(H=M^{0.92}\) 时为 \(N^{0.99+o(1)}\)。不同 \(q\) 的窗口没有共同中心的要求。这个估计在 (40) 先补项的约定下成立。把每个 \(b\) 都单独取绝对值会失去以下证明中的变差控制。

### 14.1 先补全一周再插值

把 \(a\) 的高频限制移至输入端，即使用 2.2 中的 \(m_q^+\)，格点和则取完整 \(P\) 个 \(a\)。对应多项式为
\[
 A_q^+(u)=\sum_{k=1}^P m_q^+(k)e(-ku),\qquad
 A_q^-(u)=A_q^*(u)-A_q^+(u).
\]
在这些输入上，(69) 中插值所需的频率满足 \(|(N-d\ell)/q-k|\le0.59P\)。取 \(\widehat K_0=1\) 于 \([-0.6,0.6]\)，支撑于 \((-0.9,0.9)\)。将 \(J_q\) 先拆成至多两个不跨端点的整数区间。对每个这样的区间，
\[
 \sum_{b\in J_q}B'_{b,q}
 =\int_{\mathbb R} A_q^+(q\alpha)G(\alpha)e(N\alpha)
        W_{q,J_q}(\alpha)d\alpha,\qquad
 W_{q,J_q}(\alpha)=\sum_{b\in J_q}\sum_{a\bmod P}K_0(Pq\alpha-bP-a).
 \tag{97}
\]
求和中的 \(bP+a\) 现在恰为连续整数段，所有内部交界消失。由 7.2 的导数抵消，\(W_{q,J_q}\) 的上确界与总变差都是 \(O(1)\)，与 \(H\) 无关。截至 \(q\alpha\) 距该 \(b\) 区间不超过 1，只损任意幂小。

低频修正项满足
\[
 \int_{-1}^2\left|\sum_{q\in\mathcal Q}\lambda_q A_q^-(q\alpha)\right|^2d\alpha
 \ll M^{0.96+o(1)}\sum_q|\lambda_q|^2 .
\]
按 \(qk\) 合并，重数至多 \(\tau(qk)\)，用 2.2 的逐模低频平方范数即得。这里选 \(1\le k\le P\) 有实际作用。由 7.1 的二分证明，可逐 \(q\) 插入 \(W_{q,J_q}\)。低频修正乘回 \(G\) 的二范数，代价为 \(M^{1.98+o(1)}\)。

### 14.2 任意长度的局部算子

对原输入 \(A_q^*\)，任一长度至多 \(H/M\) 的区间 \(\mathcal J\) 上有
\[
 \int_{\mathcal J}\left|\sum_q\lambda_q A_q^*(q\alpha)\right|^2d\alpha
 \ll M^{o(1)}\sqrt{MH}\sum_q|\lambda_q|^2 . \tag{98}
\]
照 7.1，对 \((w')^2\alpha_0\) 取分母 \(s\ll\sqrt{M/H}\) 的逼近，误差 \(\ll\sqrt{H/M}/s\)。此时
\[
 T\ll MH+Z^2\sqrt{H/M}/s,\qquad sT\ll M^{3/2}\sqrt H.
\]
固定 \(w'\) 的估计常数至多 \(M^{o(1)}\sqrt{MH}/w'\)，合并后即为 (98)。以等长小格分割 \([-1,2]\)，格长 \(\asymp H/M\) 且至多 \(H/M\)。每 \(q\) 的 \(W_{q,J_q}\) 支撑只交常数个小格。按 (69) 的变差论证与对偶化，(98) 给
\(\|G\|_2 (\sqrt{MH}\,M)^{1/2}M^{o(1)}\)。
加上前述低频修正即得 (96)。

若所有 \(J_q\) 同在半径 \(O(H/M)\) 的某个共同角区间（中心可以是任意实数，位置按 \(b/q\) 计），甚至允许每个 \(b\) 独立取绝对值。此时由 (98) 的同一证明用于 \(G\)，省去 \(w'\) 容斥，得该扩大区间上 \(\int |G|^2\ll M^{3/2+o(1)}H^{1/2}\)。与 (69) 的 \(1/M\) 小格版本相乘再开根，得到
\[
 \sum_q\sum_{b\in J_q}|B'_{b,q}|\ll M^{3/2+o(1)}H^{3/4}.
\]
这时 \(H\le M^{2/3-\delta}\) 可得幂省。这里没有把逐模独立移动的假设和共同角区间的假设混在一起。

### 14.3 完整 (36) 上的版本

对 (75) 设 \(1\le H\le Q,\ K\ge N^{0.02}\)。允许每个 \(q,K\) 独立选长度至多 \(H\) 的连续区间 \(J_{q,K}\)，在每个 \(Q,K\) 块上有
\[
 \boxed{\displaystyle
 \sum_{q\sim Q}\left|\sum_{b\in J_{q,K}} E_{b,q}\right|
 \ll QK N^{o(1)}
   \left(K^{-1/2}+(H/Q)^{1/4}+N^{-0.01}\right).}\tag{99}
\]
仍指第 9 节的等价变换，保留逐 \(q\) 的 \(y_q\)。说明如下。

* 高投影输入用 \(1\le k\le P_K=4K\) 的代表元，实际频率绝对值至多 \(3K\)，取 \(\widehat K_0=1\) 于 \([-0.8,0.8]\)，支撑于 \((-0.95,0.95)\)。先插值再按第 9 节分离 \(I_q'\)。
* 低投影系数的逐模平方和 \(\ll N^{o(1)}(1+KN^{-0.02})\)，仍可按 \(qk\) 合并并插入有界变差权。
* 原输入上将 9 节的区间长度改为 \(H/Q\)，此时 \(s\ll\sqrt{Q/H},\ sT\ll K\sqrt{QH}\)，估计常数改为 \(N^{o(1)}(1+K\sqrt{H/Q})\)。再用 (98) 的小格划分和第 9 节的 \((QK)^{1/2}N^{o(1)}\) 二范数界。

三步给出 (99)。当 \(H\le QN^{-\delta}\) 时，合计 \(\ll N^{1-\min(0.01,\delta/4)+o(1)}\)，无可取正整数 \(H\) 时相应集合取空。在平衡块和全式上，取整周 \(H\asymp Q\) 都仍然只得到 \(N^{1+o(1)}\) 量级。即使逐段已有幂省，覆盖整周需要的段数仍会耗尽节省。

## 15. 在平衡块内重新制造长变量　两次色散与交叉项

本节恢复 (38) 中已估小的低频，在真实等式 \(qk+d\ell=N\) 上作色散。它给出一个算术分解，和第 12–14 节的频率删减相互独立。这里不假定 \(\beta_q\) 有分解。为避免符号冲突，在本节及后续算术分解中用 \(\mathcal L_1,\mathcal L_2,\mathcal M_1,\mathcal M_2\) 记新分解的四项。

记 \(T(X,Y;E)\) 为式 (38) 的全频和中将 \(\mu(k),\Lambda(\ell)\) 分别改成 \(X(k),Y(\ell)\)，另加条件 \(E\) 后的量。也就是
\[
 T(X,Y;E)=
 \sum_{\substack{q\in\mathcal Q,\ d,\ell\in I,\ qk+d\ell=N\\
     (d\ell,N)=1,\ (k,qN)=1,\ E}}
 \beta_q\,\mu(d)X(k)Y(\ell).
\]
\(k\in[0.45M,0.584M]\) 自动成立。可加逐 \(q\) 的截点 \(d\ell\le y_q\)，见下文。取
\[
 U=\exp((\log L)^3),\qquad Y_0=\exp((\log L)^4),\qquad
 Z=N^{1/(\log L)^2},\quad \mathcal P=(Y_0,Z]\cap\{\text{素数}\}.
\]
\(G_1(n)\) 表示 \(n\) 含有 \(\mathcal P\) 中的素因子，\(\omega_{\mathcal P}(n)\) 计这种不同素因子的个数。定义
\[
 \begin{array}{ll}
 \mathcal M_1=-1*\mu_{\le U}*\mu_{\le U},&
 \mathcal M_2=1*\mu_{>U}*\mu_{>U},\\
 \mathcal L_1=\mu_{\le U}*\log-1*\mu_{\le U}*\Lambda_{\le U},&
 \mathcal L_2=1*\mu_{>U}*\Lambda_{>U}.
 \end{array}
\]
这里 \(1\) 为常数函数。由 \(1*\mu=\delta_1,\ 1*\Lambda=\log\)，在本节 \(k,\ell>U\) 上两行之和分别为 \(\mu,\Lambda\)。下标 \(1,2\) 仅区分本次分解，不改变 (36) 的原参数。

### 15.1 实际结论

对任意固定 \(A>0\)，有
\[
 \begin{split}
 T(\mu,\mathcal L_1;G_1(k))&\ll_A NL^{-A},\\
 T(\mathcal M_1,\Lambda;G_1(d))&\ll_A NL^{-A},\\
 T(\mathcal M_1,\mathcal L_1;G_1(k))&\ll_A NL^{-A}.
 \end{split}\tag{100}
\]
于是由恒等式和 §1 的低频界，
\[
 \boxed{\begin{split}
 \mathscr S_{\rm hi}(\beta)
 ={}& T(\mathcal M_2,\mathcal L_2;G_1(k))\\
 &+T(\mathcal M_2,\Lambda;\neg G_1(k))\\
 &+T(\mathcal M_1,\Lambda;\neg G_1(d))+O_A(NL^{-A}).
 \end{split}}\tag{101}
\]
这是**三个和的总和**在任意负对数精度下的约化。后两项各为 \(O(N L^{-1+o(1)})\)，见 §16。因此仅以 \(o(N)\) 精度看，第一项已承接全部剩余困难。对于实际 \(NL^{-A}\) 要求，三项都须保留。这里仍只讨论平衡块，不把较弱精度的结论当成完整 (36) 的充分条件。

### 15.2 统一的丢弃规则

下列各项的权均可被固定幂的 \(\tau\) 与 \(L\) 控制。任意固定 \(j\)，
\[
 \sum_{q,k}\tau(qk)^j\tau(N-qk)^j\ll_j NL^{C_j}
 \quad(0<qk<N),
\]
因为每个 \(qk\) 重数至多 \(\tau(qk)\)，对两个因子用 Cauchy 和固定除数矩即可。交换到 \(d,\ell\) 也成立。平滑放大后同样适用于 \(0<qk\ll N,\ qk\ne N\)，此时用 \(\tau(|N-qk|)\)。所有新增的因子分解重数都能并入此界。以下的“可略”均指对任意固定 \(A\) 以 \(O_A(NL^{-A})\) 略去。

1. 若在带 \(G_1(n)\) 的 \(\mu(n)\) 上标出素因子，可用
\[
 -\sum_{\substack{n=pw\\p\in\mathcal P}}
 \frac{\mu(w)}{1+\omega_{\mathcal P}(w)}
\]
替代 \(\mu(n)1_{G_1(n)}\)。在无 \(p^2\mid n,\ p\in\mathcal P\) 时这是恒等式。其余 \(n\) 只有 \(O(M/Y_0)\) 个，按上述固定矩和 Cauchy 可略。标出后不再要求 \(p\nmid w\)。
2. 对 \(e\mid(qN)\) 的互素容斥，只要它还要求 \(e\mid k\)，即可去掉 \(e>U\)。因为
\[
 \sum_{e\mid qN,\ e>U}e^{-1}\le
 U^{-1/\log L}\prod_{p\mid qN}(1-p^{-1+1/\log L})^{-1}
 \ll \exp(-(\log L)^2)L^{50}
\]
如 §11.3，且 \(k\le M\) 的倍数计数至多 \(M/e\)。若是 \(e\mid w,\ w\mid k\) 也一样。总重数再用固定矩吸收。
3. 对 \(1_{\neg G_1(n)}\) 的容斥可以截在 \(\omega(a)\le J=\lceil C_A\log L\rceil\)，其中 \(a\mid n\) 仅含带内素数。则 \(a\le Z^J=N^{o(1)}\)。截断误差由 \(\tau(n)1_{\omega_{\mathcal P}(n)\ge J}\) 控制。这样的 \(n\le M\) 的数目不超过
\[
 M\left(\frac{\mathrm e\sum_{p\le Z}1/p}{J}\right)^J.
\]
由素数定理分部求和有 \(\sum_{p\le Z}1/p\ll\log L\)，增大 \(C_A\) 可任意对数幂小。尤其对任何多项式大小的 \(E\) 及 \(I'\subset I\) 子区间，
\[
 \sum_{\substack{n\in I'\\(n,E)=1}}\mu(n)1_{G_1(n)}
 \ll_A M L^{-A}.\tag{102}
\]
从全和减去截断容斥，每个 \(a\) 的和（令 \(n=av\)）用 (43)，至多 \(M^{1/2+o(1)}\)。取足够大的截断常数即证。
4. 逐 \(q\) 截点可把 \(y_q\) 分为宽 \(N/L^B\) 的格，在每格内固定端点。再把 \(d\) 分为宽 \(M/L^B\) 的格，把 \(d\ell\le y_q\) 改成固定的 \(\ell\) 区间。两步的误差只在 \(|qk-(N-y_q)|\ll N/L^B\) 内。这些 \((q,k)\) 共 \(O(N/L^B+M)\)，按固定矩可略。对原有 \(\ell\in I\)，若要将 \(N-zw\in dI\) 的 \(d\) 改成格内代表元，误差只落在 \(\ell\) 长度 \(O(M/L^B)\) 的边缘，按 \(d,\ell\) 数亦可略。每次先根据目标选格宽，后续估计再为格数预留固定对数幂。下面可始终令 \(q\) 权含组别，\(d,\ell\) 在独立的截短区间。

### 15.3 长变量超过模数的色散引理

取 \(P_0\) 为 \(\mathcal P\) 内素数的二进尺度，\(Y_0/2\le P_0\le Z\)。本段 \(P_1\asymp MP_0,\ K_1\asymp M/P_0,\ H_1\asymp M h_0\)，其中 \(1\le h_0\le U^3\)。用 \(R=U^{100}\)。考虑
\[
 \sum_{\substack{h\sim H_1,w\sim K_1\\(h,N)=1}}
 \lambda_h\alpha_w \sum_{\substack{z\sim P_1\\zw\equiv N\bmod h}}\gamma_z ,
 \qquad |\lambda_h|,|\alpha_w|,|\gamma_z|\le L^C\tau(\cdot)^C .
\]
按第一稿 §§4.2–4.4 的方法，在整个 \(z\) 区间上正交投影到分母 \(t\le R\) 的既约加性频率（包括常数），系数为 \(c_{b,t}\)。设该区间的整数个数为 \(P_1'\asymp P_1\)。则以上和可替换为
\[
 \sum_{\substack{h,w\\(h,N)=1,\ (w,h)=1}}
 \lambda_h\alpha_w \frac{P_1'}h
 \sum_{\substack{t\le R\\t\mid h}}\sum_{b\bmod t}^*
 c_{b,t}\,e(bN\bar w/t) \tag{103}
\]
而误差
\[
 \ll NL^{C'}\left(R^{-1/2}+ R\sqrt{H_1/P_1}
                      +R^2 H_1/P_1\right)+N^{0.991} . \tag{104}
\]
特别地，另乘 \(U^{10}\) 和任意固定对数幂仍可略。关系 \(Y_0\gg U^B\) 对每个固定 \(B\) 成立，\(P_0\le N^{o(1)}\)。

给出关键核验，因幂次量级写作 \(N^{o(1)}\) 在零频上会丢掉所需节省。归一化 Gram 矩阵对角为 1，非对角行和 \(O(R^4/P_1)\)。所以 \(\sum|c_{b,t}|\ll RL^{C'}\)，而且
\[
 c_{b,t}=(P_1')^{-1}\sum_{z\sim P_1}\gamma_z e(-bz/t)
                       +O(R^5 L^{C'}/P_1). \tag{105}
\]
每个波在 \(z\) 的进程上求和得 \(1_{t\mid h}(P_1'/h)e(bN\bar w/t)+O(t)\)，付出 (104) 第三项。

余项 \(\gamma^0\) 的二范数 \(\ll\sqrt{P_1}L^{C'}\)，逐点 \(\ll L^{C'}(\tau(z)^C+R)\)。Cauchy 去掉 \(h,w\) 权，外部平方因子 \(H_1 K_1 L^{C'}\)。按第一稿 §4.3 先化为单位类平方和再放大 \(h,w\) 并对 \(w\) 作 Poisson。零频由小分母正交和加性大筛至多
\[
 \ll (K_1/H_1)(P_1^2/R+P_1H_1)L^{C'} .
\]
非零对角由 \(h\mid N-zw\) 和固定矩至多 \(R^2 N L^{C'}+N^{1/2+o(1)}\)，末项单列 \(zw=N\)。乘回外部因子开根给出 (104) 前两项。

非零非对角可用 \(N^{o(1)}\) 的损失。按第一稿 §4.4 的精确互反 (9)，支撑上的 \(g l\ll P_1/H_1=N^{o(1)}\)，其中 \(g\) 为两 \(z\) 的最大公因子，\(l=|z-z'|/(gh)\)。Poisson 频率 \(|v|\le(H_1/K_1)N^{0.0001}\)。固定 \(g,l\) 及两边模 \(gl\) 的类，余下双线性相位乘子为 \(vNl\)，两个长度均 \(N^{1/2+o(1)}\)，长度乘积之比 \(|vNl|/(N^{1+o(1)})\ll N^{0.0001+o(1)}\)。去光滑因子时尺度导数的成本每次至多 \(N^{0.0001+o(1)}\)，因 \(P_1/(glH_1)=N^{o(1)}\)，且 \(|v|N/(P_1 H_1)\ll N^{0.0001+o(1)}\)。因此用两次分部求和，连同所有分组和频率数，由第一稿 (5) 的 [Bettin–Chandee 界](https://arxiv.org/pdf/1502.00769#page=2) 得 \(O(N^{0.977})\)。这部分乘回 \(H_1 K_1 L^{C'}\) 开根小于 (104) 的最后一项。至此 (103)–(104) 已证。这里获得节省是因为标出的因子使 \(P_1/H_1\) 超过任何固定对数幂，直接取 \(P_1\asymp H_1\asymp M\) 时对角步骤不成立。

### 15.4 在 \(k\) 上标因子，处理 \(\mathcal L_1\)

在 \(T(\mu,\mathcal L_1;G_1(k))\) 中令 \(k=pw,\ p\in\mathcal P\)，使用 15.2 的权。令 \(r\mid\ell,\ r\le U^2\) 为 \(\mathcal L_1\) 的短因子，系数至多 \(L\tau(r)\)，自由因子权为 1 或 \(\log(\ell/r)\)。保留 \((p,qN)=1,\ (w,N)=1,\ (dr,N)=1\)，将 \((w,q)=1\) 用 \(s\mid(w,q),\ s\le U\) 的容斥分开。现在
\[
 z=qp,\qquad h=dr,\qquad zw\equiv N\bmod h .
\]
有 \(\ell=(N-zw)/d\)，\((\ell,N)=1\) 自动成立。各尺度满足 15.3，\(h_0=r\)。固定 \(r,s\) 和二进块后，\(\gamma_z\) 来自合并 \(q,p\) 并保留 \(\beta_q\)，逐点只损除数函数。由 15.2 的网格处理，\(\ell\) 区间化为 \(zw\) 的固定区间，可按整数半端点分离。原 \(k\) 的区间约束由等式自动给出，无需添加。对数权
\(\log(\ell/r)=\log N-\log(dr)+\log(1-zw/N)\)
最后一项在实际固定紧支撑处可平滑延拓并用一维 Mellin 反演分离。各分离最多损固定对数幂，给 \(z,w\) 新增的权仅为虚幂或有界的固定尺度权。特别地 \(d\) 上不会产生大虚部的移动端点权。

于是只要估 (103)。固定 \(w,t,b,r\)，令 \(c=t/(t,r)\)，即 \(t\mid dr\) 等价于 \(c\mid d\)。\(d\) 上只有
\[
 \sum_{\substack{d\in I'\\c\mid d,\ (d,Nw)=1}}\frac{\mu(d)}{d}
 \ll M^{-1/2}N^{o(1)}
\]
或多一个 \(\log d\)，由 (43) 和分部求和得出。逆元波 \(e(bN\bar w/t)\) 不含 \(d\)。其余 \(P_1' K_1\ll N\)，小参数和投影系数的一范数只付 \(N^{o(1)}\)。故剩余主项 \(\ll N^{3/4+o(1)}\)，证得 (100) 第一行。

### 15.5 在 \(d\) 上标因子，处理 \(\mathcal M_1\)

对 \(T(\mathcal M_1,\Lambda;G_1(d))\) 先去掉高次素数幂 \(\ell\)，代价 \(N^{3/4+o(1)}\)。令 \(d=pw,\ p\in\mathcal P\)，要求 \(p,w,\ell\) 都与 \(N\) 互素。写 \(k=r v,\ r=u_1u_2,\ u_1,u_2\le U\)，有 \((r,qN)=1\)，再对 \((v,qN)=1\) 作 \(e\mid(v,qN)\) 的容斥，可取 \(e\le U\)。因 \((d\ell,N)=1\)，\(N-d\ell\) 与 \(N\) 互素，故含 \(e\mid qN,\ (e,N)>1\) 的项恒空。置
\[
 z=p\ell,\qquad h=qre,\qquad zw\equiv N\bmod h.
\]
此时 \(h_0=re\)。固定 \(r,e\) 后 \(\beta_q\) 全在 \(h\) 侧。对 \(pw\in I'\) 的两个端点用半整数 Perron 分离，\(\gamma_z\) 在素数 \(p\) 上的额外权只需 \(p^{i\xi}\)，\(|\xi|\le N^{30}\)，以及模长有界的缓变因子。亦可直接用虚轴对数正弦核。\(z\) 的二进切分可先固定 \(\ell\) 视为 \(p\) 的区间。总变差代价 \(O(L)\)。

用 (103)。所有 \(t\le R\) 都小于 \(p,\ell\)。由 (105) 及 (73) 对 \(p\) 用非主特征的界，并对 \(\log p\) 分部求和去权，有
\[
 c_{b,t}=
 \frac{\mu(t)}{\varphi(t)}\frac{\sum_{z\sim P_1}\gamma_z}{P_1'}
 +O\big(R L^{C'}/\sqrt{P_0}+R^5 L^{C'}/P_1\big).\tag{106}
\]
主特征系数用 \((b\ell,t)=1\)。删去 \(p\mid N\) 至多 \(O(L)\) 个，已在误差中。将误差按所有 \((b,t)\) 及小参数求和仍可略，因 \(P_0\ge Y_0/2\)。对主项求 \(b\) 和，\(c_t(N\bar w)=\mu(t)\)。于是进程被替换为
\[
 1_{(w,h)=1}\frac{\sum_z\gamma_z}{h}
 \sum_{\substack{t\mid h\\t\le R}}\frac{\mu^2(t)}{\varphi(t)}
 =1_{(w,h)=1}\frac{\sum_z\gamma_z}{\varphi(h)}
   +\text{可略的总误差}.
\]
尾项因 \(\sum_{t\mid h,t>R}\varphi(t)^{-1}\ll L\tau(h)/R\)，合计每组 \(\ll NL^{C'}/R\)，由 \(\sum_{h\sim H_1}\tau(h)^j/h\ll L^{C_j}\) 即得。

现在逆分离重合 \(p,w\) 的区间。此前对所有与原矩形相容的二进盒都使用了 (103)，没有按具体盒内是否存在等式解提前删盒。可补上 \(p\nmid h,\ p\nmid w\)，成本可略。前一项对固定 \(h\) 用 \(\sum_{p\mid h,\ p>Y_0}1/p\ll L/Y_0\)，后一项按 \(p^2\mid d\) 枚举并用 \(1/\varphi(h)\ll L/h\)。小参数至多 \(U^3\) 种，仍可吸收。此时 \(p,w\) 的权还原为
\[
 \sum_{\substack{d\in I'\\(d,hN)=1}}\mu(d)1_{G_1(d)} .
\]
由 (102) 可得任意负对数幂。这里不能再把 \(r,e\) 粗暴地按 \(U^3\) 个求和，但 \(1/\varphi(qre)\ll L/(qre)\)，并且
\[
 \sum_{u_1,u_2\le U}\frac1{u_1u_2}\ll (1+\log U)^2,\qquad
 \sum_{e\mid qN}\frac1e\ll \log L .
\]
所以只付固定对数幂，证明了 (100) 第二行。

### 15.6 交叉项必须另外控制

对 \(T(\mathcal M_1,\mathcal L_1;G_1(k))\)，按 15.2 第 3 条用 \(a\mid k\) 的短容斥（包括全项）处理带内指示。对 \(\mathcal M_1\) 仍取 \(r=u_1u_2,\ u_i\le U\)，因 \((a,r)=1\)，可写 \(k=arv\)。保留 \((ar,qN)=1\)，先只对 \((v,q)=1\) 作 \(e\mid(v,q)\) 的容斥，只需 \(e\le U\)。对 \(\mathcal L_1\) 写 \(\ell=r'j,\ r'\le U^2,\ (r',N)=1\)。因 \((qar,N)=(dr',N)=1\)，在等式上 \((v,N)=1\) 等价于 \((j,N)=1\)，这两个条件必须保留其一。另以 \(f\mid(j,N)\) 容斥，\(f>U\) 用 15.2 第 2 条的同一证明按 \(f\mid\ell\) 在 \(d,\ell\) 上计数，即可略去。写 \(j=fj'\)。令
\[
 h_1=qare,\qquad h_2=dr'f.
\]
此时 \((h_1,N)=1\)，\(h_2\) 可以与 \(N\) 有公因子。非空时仍有 \((h_1,h_2)=1\)。固定 \(q,d\) 后只要 \(j'\equiv N\bar h_2\bmod h_1\) 及 \(\ell\) 区间，\(k>0\) 自动成立。把 \(\ell\) 的截短区间用边缘宽 \(M N^{-\kappa}\) 的平滑函数 \(W(\ell/M)\) 代替，\(\kappa=0.001\)，对数权可放入其中。总边缘代价 \(N^{1-\kappa+o(1)}\)，先按 \(d,\ell\) 数即可，网格分组只损固定对数幂。对 \(j'\) 作 Poisson 给
\[
 \frac{M}{h_1r'f}\sum_{\nu\in\mathbb Z}
 \widehat W\left(\frac{\nu M}{h_1r'f}\right)e(\nu N\bar h_2/h_1). \tag{107}
\]
零频对 \(d\) 以 (43) 处理互素限制，所有系数乘回后 \(O(N^{3/4+o(1)})\)。非零频可截至 \(|\nu|\le N^{2\kappa}\)。振幅除了独立权只依赖 \(q\) 侧，把 \(h_1,h_2\) 作为两个变量，各长度 \(N^{1/2+o(1)}\)，乘子 \(\nu N\) 在第一稿 (5) 损失 \(N^{\kappa+o(1)}\)。连同频率数和所有短参数，总计 \(O(N^{0.975+3\kappa+o(1)})\)。这里没有把 \(\mu(d)\) 或 \(\beta_q\) 当作光滑函数。由此证明 (100) 第三行。

最后在 \(G_1(k)\) 上展开 \(\mathcal M_2=\mu-\mathcal M_1\)、\(\mathcal L_2=\Lambda-\mathcal L_1\)，应用 (100) 第一、三行。剩下的 \(T(\mathcal M_1,\Lambda)\) 再用第二行去掉 \(G_1(d)\)。即得 (101)。这说明在 (38) 本身的平衡区间内，长权可以通过两次不同的色散和一次交叉 Poisson 部分分离。

## 16. 为什么 (101) 的后两项还不能当作误差

### 16.1 两项都能省约一个对数

一个初等筛积估计为
\[
 \prod_{p\in\mathcal P}(1-1/p)\ll\frac{\log Y_0}{\log Z}
   =L^{-1+o(1)} .
\]
分母对数下界来自 \(\prod_{p\le Z}(1-1/p)^{-1}\ge\sum_{n\le Z}1/n\)，分子用 §5.1 的上界。即使去掉所有整除某个多项式大小整数的 \(p\in\mathcal P\)，也只多因子 \(1+o(1)\)。由 15.2 的截断容斥，对 \(r=u_1u_2,\ u_i\le U\)，
\[
 \#\{k\le M:r\mid k,\ \neg G_1(k)\}
 \ll (M/r)L^{-1+o(1)} .
\]
因为 \((a,r)=1\)，主项为 \(M/r\) 乘上述筛积，整点误差 \(O(Z^J)\)，截断后补全主项的尾由 \(\sum_{j>J}(\sum_{p\in\mathcal P}1/p)^j/j!\) 控制，取 \(J\) 足够大即可。由 \(\mathcal M_2=\mu-\mathcal M_1\) 及 \(\sum_{u_1,u_2\le U}1/(u_1u_2)\ll(1+\log U)^2=L^{o(1)}\)，
\[
 \sum_{k\le M,\ k>U,\ \neg G_1(k)}|\mathcal M_2(k)|
 \ll M L^{-1+o(1)}.
\]
固定 \(k,\ell\) 后非空必有 \((k,\ell)=1\)，因为 \((k,N)=1\)。此时 \(q\) 在 \(I\) 内至多一个，由 \(q\equiv N\bar k\bmod\ell\) 得出。再用 \(\sum_{\ell\in I}\Lambda(\ell)\ll M\)，得到 (101) 第二项的绝对上界。

第三项先以 \(\sum_{u_1,u_2\le U,u_1u_2\mid k}1\) 放大 \(|\mathcal M_1(k)|\)，去掉 \(d\) 的平方自由要求、\((k,qN)=1\)、\((d,N)=1\) 以及截点，保留 \((qr\ell,N)=1\)，其中 \(r=u_1u_2\)。对 \(1_{\neg G_1(d)}\) 用 15.2 的容斥，\(a\mid d\)。放大时也删去 \((d,N)=1\)，故容斥中允许 \(a\) 与 \(N\) 有公因子。非空仍必有 \((a\ell,qr)=1\)，因为 \((qr,N)=1\)。

令 \(d=aj\)，把 \(d\in I\) 以非负固定光滑函数放大，可选紧支撑在 \((0.7,0.85)\)。在作容斥之前完成这步。对 \(j\) 用 (107)，两边变量为 \(qr\) 与 \(a\ell\)，变化的是 \(q,\ell\)。\((qr,a\ell)=1\) 正是要求的逆元条件。非零频同 (107) 合计至多 \(N^{0.978+o(1)}\)。零频给常数乘
\[
 M\sum_{u_1,u_2\le U}
 \sum_{q,\ell}\frac{\Lambda(\ell)}{qr}
 1_{(qr,\ell)=1}
 \sum_{\substack{a\ \text{在截断容斥内}\\(a,qr)=1}}
 \frac{\mu(a)}a .
\]
这里必须保留内层符号直到补全筛积。由刚才的尾估计，这个内和 \(\ll L^{-1+o(1)}\)，而 \(\sum_{q\in I}1/q\ll1\)。故
\[
 |T(\mathcal M_2,\Lambda;\neg G_1(k))|
 +|T(\mathcal M_1,\Lambda;\neg G_1(d))|
 \ll N L^{-1+o(1)} .\tag{108}
\]

### 16.2 一项的绝对值障碍

不带移动截点或取 \(y_q=N-1\)，令所有 \(|\beta_q|=1\)。下式的左端把 (101) 第二项**在每个解处**都取绝对值，则
\[
 \boxed{\displaystyle
 \sum_{\substack{q\in\mathcal Q,\ d,\ell\in I,\ qk+d\ell=N\\
 (d\ell,N)=1,\ (k,qN)=1,\ \neg G_1(k)}}
 |\mathcal M_2(k)\mu(d)|\Lambda(\ell)
 \gg \frac{N}{L\log L}.}\tag{109}
\]
因此不能只凭未标记位置的稀疏性将它估为任意负对数幂小。这一结论也适用于将 \(|\mathcal M_2(k)|\) 换成 \(|\mu(k)|\)。它没有给保留符号的 (101) 第二项下界。

取 \(k\in[0.498M,0.502M]\) 为两个素数 \(p p'\) 的积，其中 \(M^{0.30}\le p\le M^{0.40},\ (k,N)=1\)。它们自动未标记，\(\mathcal M_1(k)=-1,\ \mathcal M_2(k)=2\)。由素数定理有 \(\gg M/L\) 个这样的 \(k\)。确实每个 \(p\) 有 \(\gg M/(pL)\) 个候选 \(p'\)，该段 \(p\) 的倒数和有正常数下界，排除 \(N\) 的素因子不影响量级，且 \(p<p'\)。令 \(\ell\in[0.778M,0.782M]\) 是不除 \(N\) 的素数，同一窄区间内对 \(q/M\) 施加一个固定、非零、非负且至多 1 的光滑权 \(W\)。则 \(d=(N-qk)/\ell\) 一旦为整数自动落在 \(I\) 内。要求 \(q,d\) 平方自由且 \((q,N)=1\)。先放掉 \((q,k)=1\)，最后扣除至少被 \(p\) 或 \(p'\) 整除的 \(q\)。其总损失 \(\ll M^{1.7+o(1)}\)，按 \(k,q\) 枚举，\(\ell\mid N-qk\)。

仿 §5.1 作 \(h^2\mid q,\ j^2\mid d,\ e\mid(q,N)\) 的容斥，先取 \((hj,N)=1,\ (h,j)=1\)。这是因为先保留 \((q,N)=1\) 时有 \((d,N)=(d,q)=1\)，可预限平方因子，最后才展开 \(e\mid(q,N)\)。三者可截至 \(N^{0.0001}\)，尾部连同固定除数重数至多 \(N^{0.9999+o(1)}\)。大 \(h,e\) 按 \(q,k\) 枚举，大 \(j\) 按 \(d,\ell\) 枚举。写 \(q=e h^2u\)，需
\[
 e h^2 k\,u\equiv N\bmod j^2\ell .
\]
非空必有 \((e h^2 k,j^2\ell)=1\)。对 \(u\) Poisson，振幅
\[
 \frac M{eh^2j^2\ell}\widehat W\left(\frac{\nu M}{e h^2j^2\ell}\right)
\]
除固定短参数外只依赖 \(\ell\)，可截频 \(|\nu|\le N^{0.001}\)。非零频两变量为 \(e h^2k\) 和 \(j^2\ell\)，长度 \(\ll N^{0.5003}\)，尺度下界 \(\gg N^{1/2}\)。按第一稿 (5)，乘子 \(\nu N\) 成本 \(\ll N^{0.0005}\)。计入 \(N^{0.001}\) 个频率及至多 \(N^{0.0003}\) 个短参数组合仍为 \(O(N^{0.98})\)。固定短参数时互素限制恰由逆元条件加单边已知限制实施。

零频补全 \(h,j,e\) 后，对每个 \(k,\ell\) 给出
\[
 \widehat W(0)\frac M\ell
 \frac{\varphi(N)}N
 \prod_{p\nmid N k\ell}(1-2/p^2)
 \prod_{p\mid k\ell}(1-1/p^2) .
\]
在 \(p\mid k\) 时禁 \(p\mid j\)，在 \(p=\ell\) 时禁 \(p\mid h\)，故这两个局部因子各只减一次。补全的尾界由平方倒数和及 \(\sum_{e\mid N,\ e>N^{0.0001}}1/e\le N^{-0.0001}\tau(N)\) 给出。因 \(2\mid N\) 且 \((k\ell,N)=1\)，两个乘积一致有正常数下界。再乘 \(\log\ell\) 求和，\(\sum_\ell\log\ell/\ell\asymp1\)，配合 \(k\) 的计数和 \(\varphi(N)/N\gg1/\log L\) 即证 (109)。

## 17. (100)–(101) 可以逐项放回原来的高频投影

若 \(X\in\{\mu,\mathcal M_1,\mathcal M_2\}\)，\(E_k\) 为不限制、\(G_1(k)\) 或 \(\neg G_1(k)\) 三者之一，记
\[
 A_{q,X,E_k}(a)=\sum_{1\le k\le P}
 X(k)1_{E_k}1_{(k,qN)=1}w(k/M)e(-ak/P).
\]
对每个 \(q\in\mathcal Q\)，每个固定 \(A>0\)，有
\[
 \boxed{\displaystyle
 \sum_{|a|\le M^{0.96}} |A_{q,X,E_k}(a)|^2\ll_A M^2 L^{-A}.}\tag{110}
\]

先按 15.2 截断带内容斥，用 \(b\mid k\) 表示其中一项，\(b\le Z^J=N^{o(1)}\)。截断错误在 \(k\) 上的平方和可任意对数幂小于 \(M\)，由固定除数矩和 15.2 的支撑计数可知，施以 Parseval 即可。若 \(X=\mu\)，固定 \(b\) 时同 (89) 的采样给
\[
 \sum_{|a|\le M^{0.96}}|\cdots|^2\ll M^{1.96+o(1)}/b .
\]
总项数 \(N^{o(1)}\)，已经足够。

若 \(X=\mathcal M_1\)，固定 \(b\) 且 \((b,qN)=1\)。由于 \(b\) 只含大于 \(Y_0\) 的素数，\((b,u_1u_2)=1\) 对 \(u_i\le U\) 自动成立。令 \(E=qN\)。按 \(k=b u_1u_2 v,\ (u_1u_2,E)=1\) 展开，容斥 \(e\mid(v,E)\)，先取 \(e\le M^{0.01}\)。被删 \(k\) 的数目至多 \(M^{0.99+o(1)}\)，所有权逐点 \(M^{o(1)}\)，按 Parseval 合计可略。对保留项令 \(h=b u_1u_2 e\)。Poisson 给
\[
 \sum_j w(hj/M)e(-ahj/P)
  =\frac Mh\sum_{l\in\mathbb Z}\widehat w\big(M(l/h+a/P)\big)
  =\frac Mh\widehat w(Ma/P)+O(M^{-100}),
\]
因 \(h\le M^{0.01+o(1)},\ |a|/P\le M^{-0.04}\)。补完主项中的 \(e\) 和至多多出 \(M^{0.99+o(1)}|\widehat w(Ma/P)|\)。完整主项按固定 \(b\) 为
\[
 -\frac Mb \widehat w(Ma/P)\frac{\varphi(E)}E
   \left(\sum_{\substack{u\le U\\(u,E)=1}}\frac{\mu(u)}u\right)^2. \tag{111}
\]
为得到足够的一致节省，不能仅写作 \(N^{o(1)}/\sqrt U\)。不带互素的和满足 \(\sum_{u\le x}\mu(u)/u\ll x^{-1/4}\)，由 (43) 以 \(x\) 为尺度，分部求和及 \(1/\zeta(1)=0\)（按解析延拓）得出。再用
\(\mu(u)1_{(u,E)=1}=(\mu*1_{v\mid E^\infty})(u)\)，其中第二因子表示所有素因子都除 \(E\) 的正整数的指示。取 \(\sigma=1/\log L<1/4\)，得
\[
 \left|\sum_{\substack{u\le U\\(u,E)=1}}\frac{\mu(u)}u\right|
 \ll U^{-\sigma}\prod_{p\mid E}(1-p^{-1+\sigma})^{-1}
 \ll \exp(-(\log L)^2)L^{50}.
\]
在 (111) 对 \(b\) 求和只损 \(\sum_{b\le Z^J}1/b\ll L\)，而
\(\sum_a|\widehat w(Ma/P)|^2\ll1\)。其余幂省误差允许 \(N^{o(1)}\) 项。这证明 \(\mathcal M_1\) 的 (110)，\(\mathcal M_2\) 由相减即得。

记 \(T_{\rm hi}(X,Y;E')\) 为在原 (38) 使用上述 \(A_{q,X,E_k}\)，把 \(G_1(d)\) 一类条件放在 \(d\) 上，并将 \(v_\ell\) 中的 \(\Lambda\) 替换为 \(Y\)。在所有 \(r\) 加完后，另一边实空间的系数仅支撑在 \(0.45M\le k\le0.584M\)，其模长至多 \(L^C\tau(N-qk)^C\)，其在 \(q,k\) 上的平方和为 \(O(NL^{C'})\)，由 15.2 即得。逐模 Parseval 后用 (110) 和 Cauchy，得到对 (100)–(101) 涉及的每一项，
\[
 T_{\rm hi}(X,Y;E')=T(X,Y;E')+O_A(N L^{-A}).\tag{112}
\]
所以 (100)、(101)、(108) 每个 \(T\) 都能换成 \(T_{\rm hi}\)。特别地，(101) 第一行的两个新系数分别支撑在至少有两个大于 \(U\) 的因子相乘整除 \(k,\ell\) 的位置。对素数 \(\ell\in I\) 有 \(\mathcal L_2(\ell)=0\)，并不说明原素数项小，它的贡献已在这一分解中转移到合数系数上。(109) 是逐解绝对值的下界，只对相应的全频表示成立。

## 18. 原 \(r\) 每模再往外推一段　哪些 \(\ell\) 乘积长度成为障碍

本节不借助 (101)，回到 (38) 原高 \(a\) 和原逆元频率 \(r\)。在
\[
 |\mathcal R_q|\le M^{0.379}\qquad(q\in\mathcal Q)
\]
时，(92) 对整个素数和已经不够。以下给出精确的部分消去。先控制两类 \(r\)，其余 \(r\) 在 \(\ell\) 上用有限卷积恒等式。对其中可分组的乘积，(92) 中的 \(13/8\) 改为 \(1.620\)，总计 \(M^{1.999+o(1)}=N^{0.9995+o(1)}\)。没有得到对所有乘积的一致改进。

### 18.1 两类有理数逼近

令 \(\xi=r/q\)，距离 \(\|x\|\) 按模 1。先去掉以下两类，直接用原 \(\Lambda\)。
* 存在 \(d_0\le M^{0.04}\) 且 \(\|d_0\xi\|\le M^{-0.48}\)。在 (56)–(57) 中取所有 \(s\le M^{0.04}\)，\(J_s\asymp M^{0.52}/s\)。有 \(H_*\ll M^{0.56}\)。在 (55) 第一因子只用实际的 \(M^{0.379}\) 个点，合计 \(\ll M^{1.5+(0.379+0.56)/2+o(1)}\)。
* 存在 \(d_0\ge1\) 且 \(d_0+M\|d_0\xi\|\le M^{0.48}\)。以最近整数得到有理数逼近，约分后 \(s(1+M|\gamma|)\le M^{0.48}\)。如 12.4，主项 \(O(M/|t|)\)，误差 \(O(M^{0.74+o(1)})\)，故逐个 \(r\) 有
\[
 \int_{\mathcal T} |L_{qr}(t)|^4dt\ll M^{3.48+o(1)}.\tag{113}
\]
代入 12.4 的联合四次矩，得所说的 \(M^{1.999+o(1)}\)。

下面只考虑两类都不满足的 \(\xi\)。第一个条件使小分母不能过于接近，第二个条件控制较大分母。

### 18.2 双线性四次矩

在 \(UV\asymp M,\ M^{0.27}\le U\le M^{0.46}\) 下，考虑
\[
 \mathcal L(\xi,t)=
 \sum_{\substack{u\sim U,v\sim V\\uv\in I}}
 \alpha_u\beta_v\,e(-\xi uv)(uv)^{-it},\qquad
 |\alpha_u|,|\beta_v|\ll M^{o(1)} .
\]
两边系数均与 \(t\) 无关。允许各自再限定子区间，或在固定倍长区间上使用同一证明，长度尺度条件也允许固定常数因子。对 18.1 剩余的 \(\xi\) 有
\[
 \boxed{\displaystyle \int_{\mathcal T}|\mathcal L(\xi,t)|^4dt
 \ll M^{3.48+o(1)}.}\tag{114}
\]
互素条件可以放在各边系数内。以下证明不假设这两个系数有算术抵消。

令 \(K_h=\min(U,\|\xi h\|^{-1})\)，整数相位时取 \(U\)。对 \(1\le H\ll V\) 记 \(S_H=\sum_{h\asymp H}K_h\)，取正 \(h\)。则
\[
 S_H\ll M^{o(1)}V,\qquad
 S_H^2/H\ll M^{o(1)}(V+UM^{0.48}).\tag{115}
\]
为证此式，按 \(1/U\le Y\le1\) 二进估计 \(|h|\le C H,\ \|h\xi\|\le Y\) 的非零 \(h\)。将行列式为 1 的格 \((h,h\xi-a)\) 限制在相应矩形内。若这些点张成二维，点数 \(\ll HY\)。一个初等证明是用全部格点三角剖分其凸包，至少有点数减 2 个非退化三角形，每个面积至少 \(1/2\)。若只在一条直线上，则必经过原点，取本原方向的第一坐标 \(d_0>0\)。非零点数
\(\ll\min(H/d_0,Y/\|d_0\xi\|)\)，第二项为无穷时按第一项。按 \(1/Y\) 加权后
\[
 S_H\ll M^{o(1)}\left(H+
 \max_{1\le d_0\le 2U}
 \min(HU/d_0,1/\|d_0\xi\|)\right),
\]
因 \(d_0>2U\) 时第一项已足够。对 \(d_0\le2U\)，由 18.1 剩余条件有
\[
 \|\xi d_0\|^{-1}\ll M^{0.52},\qquad
 (d_0\|\xi d_0\|)^{-1}\ll M^{0.48}.
\]
第二式在 \(d_0\le M^{0.04}\) 由第一类的补集得到，较大时由第二类的补集和 \(2U=o(M^{0.48})\) 得到。于是 (115) 来自 \(V\gg M^{0.54}\) 及 \(\min(A,B)^2\le AB\)。

对 \(u\) 用 Cauchy，内平方展开。对角对 \(|\mathcal L|^2\) 的上界为 \(O(M^{1+o(1)}U)\)。对角占主导的 \(t\) 直接乘回 \(\int|\mathcal L|^2dt\ll M^{2+o(1)}\)，合计 \(M^{3+o(1)}U\)。此处不能把对角上界再平方后乘积分区间长度。非对角按正差 \(h\asymp H\) 及其共轭分块，得到
\[
 R_H(t)=\sum_{h\asymp H}\sum_{v\asymp V}
 C_{v,h}\exp(-it\log(1+h/v)),\qquad
 |C_{v,h}|\ll M^{o(1)}K_h .
\]
因为对固定 \(v,v+h\)，允许的 \(u\) 的交集是区间，几何级数给出 \(K_h\)。余下只需控制 \(U^2 M^{o(1)}\sum_H\int |R_H|^2dt\)。

以非负光滑尺度 \(M\) 的权放大 \(t\) 积分。由 Fourier 快速衰减，除任意幂小的误差，展开后只需
\(
 |hv'-h'v|\ll V^2 M^{-1+\epsilon}.
\)
固定 \(h,h'\asymp H\)，令 \(g=(h,h')\)。右侧可取的整数值是 \(g\) 的倍数，每个值给至多 \(O(1+Vg/H)\) 个解，故满足条件的有序对数目为 \(O((V^2 M^{-1+\epsilon}+g)V/H)\)。由
\[
 \sum_{h,h'\asymp H}K_hK_{h'}(h,h')
 \ll M^{o(1)}UH S_H
\]
（固定 \(h\)，按 \(h\) 的约数求和），此块对四次矩的贡献至多
\[
 M^{o(1)}\left(U^2 V^3 S_H^2/H+M U^3 V S_H\right)
 \ll M^{3+o(1)}(V/U+M^{0.48}+U).
\]
\(\epsilon\) 可任意小。因为 \(V/U\ll M^{0.46}\)，(114) 得证。

### 18.3 真实素数权中剩下的长度

在 \(\ell\le M\) 的系数上，取 \(J=10,\ \mu_0=\mu_{\le M^{1/J}}\)。有限恒等式为
\[
 \Lambda=\sum_{j=1}^J(-1)^{j-1}\binom Jj
      \mu_0^{*j}*1^{*(j-1)}*\log .
\]
由 \((\delta_1-1*\mu_0)^{*J}\) 支撑在 \(>M\) 及 \(1*\Lambda=\log\) 即得。把各因子二进分块。若能合并一侧使长度 \(M^{0.27}\le U\le M^{0.46}\)，即可用 (114)。合并后支撑至多在 \([U,2^{2J}U]\)、\([V,2^{2J}V]\)，系数只损固定除数幂和对数，乘积区间 \(I\) 已保留。若有单个长度 \(V\ge M^{0.77}\)，必为 \(1\) 或 \(\log\) 的自由因子。先固定其余乘积 \(u\)。在自由因子上可先去掉与 \(N\) 不互素的限制再作处理，但这种去除需要估计，下面明确用容斥实现。

对 \(f\mid N,\ f\mid v\) 令 \(v=fv'\)。相位 \(-\xi u f v'-(t/2\pi)\log(fv')\) 二阶导数绝对值 \(\asymp |t|f^2/V^2\)。用 §10.3 的二阶导数界和分部求和，单个 \(f\) 的和
\(\ll L(\sqrt{|t|}+V/(f\sqrt{|t|}))\)。故合计点态
\[
 \ll M^{o(1)}\left((M/V)\sqrt M+M/M^{0.48}\right)
 \ll M^{0.73+o(1)}.
\]
二阶矩仍为 \(M^{2+o(1)}\)，故亦满足 (113)。

对以上各个可处理的块将 (114) 或 (113) 和 (88) 联用。若 \(H=\max_q|\mathcal R_q|\)，贡献至多
\[
 M^{-1+o(1)} (M^3 H)^{1/2}(M^{4.48}H)^{1/4}H^{1/4}
 = M^{1.620+o(1)} H.
\]
只损固定对数幂。精确剩余条件是**没有自由因子长度至少 \(M^{0.77}\)，也没有任何一组因子的尺度乘积落入 \([M^{0.27},M^{0.46}]\)**。例如两个 \(M^{1/2}\) 的自由因子，或四个 \(M^{1/4}\) 的自由因子，配合常数尺度的其余因子，均可能留下。这里把 (18.1) 所示两类先在原 \(\Lambda\) 上整体删除。不声称每个恒等式分块单独满足 (56)。因此对所有 \(r\) 任意选点时可以直接报告的全权指数仍是 (92)。

## 19. 把逆元频率全算完以后，仍须在 \(d\) 上保留多少抵消

本节针对 (62) 的真实 \(W\)，不使用替换的符号。仍取 (37) 中的 \(y=N-1\)，所有 \(|\beta_q|=1\)，记 \(\pi_N=\varphi(N)/N\)。有
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{\substack{d\in I\\(d,q)=1}}
 \left|\sum_{j=1}^q W_{j,d,q}e(j\bar d/q)\right|
 \asymp N\pi_N^2.}\tag{116}
\]
改为先对每个 \(q,\ell\) 完成 \(r\) 与 \(a\) 求和，再对 \(\ell\) 逐项取绝对值，同样成立。特别地，取 \(N\) 为 2 的幂时 (116) 的两边均为 \(N\) 量级。故必须让不同 \(d\) 或等价的不同解之间发生符号相消。相比 (59)，这里先用尽了全部逆元频率的精确正交，也实际合并了两个 Fourier 侧。

### 19.1 从高频回到正计数

固定 \(q,d\)，若 \((d,q)=1\)，则 \(\ell\equiv N\bar d\bmod q\) 在 \(I\) 中至多有一个。固定 \(q,\ell\) 同理。用有限正交及三角不等式，(116) 左端与
\[
 \mathscr C=
 \sum_{\substack{q,d,\ell\in I,\ k\ge1,\ qk+d\ell=N\\(qk,N)=1}}
 \mu^2(qk)\mu^2(d)\Lambda(\ell)
 \tag{117}
\]
相差至多 \(M^{1.98+o(1)}\)。确实，(117) 中 \(\mu^2(qk)=\mu^2(q)\mu^2(k)1_{(k,q)=1}\)，且等式和 \((qk,N)=1\) 给 \((d\ell,N)=1\)。对真实解将 \(|U_q(k)|\) 换为 \(|m_q(k)|\)，误差按每个 \(k\) 至多 \(L\tau(N-qk)\) 的总权计。用 §1 的逐模低频均方和 Cauchy 即得所述界。高次素数幂全部只占 \(M^{3/2+o(1)}\)，可先删。

### 19.2 正计数的上下界

证明
\[
 \mathscr C\asymp N\pi_N^2 .\tag{118}
\]
上界让 \(k\) 跑遍 \(0.45M\le k\le0.584M\) 中的整数，\(\ell\) 跑遍 \(I\) 中的素数，用非负光滑 \(W(q/M)\) 放大 \(q\in I\)，支撑于 \((0.7,0.85)\)，舍去 \(d\) 的区间限制，仍有 \(d>0\)。下界取 16.2 的三个窄区间以及其中的 \(W\)，这次 \(k\) 不要求是两素数的积。两者均在 \(k\) 上保留 \(\mu^2(k)1_{(k,N)=1}\)。因 \(k<\ell\) 而 \(\ell\) 为素数，自动 \((k,\ell)=1\)。取 \(\ell\nmid N\)。

先要求 \((q,N)=1\)，所以 \((d,q)=(d,N)=1\)。按下列各个因子容斥，系数是相应的 Möbius 值，
\[
 h^2\mid q,\quad j^2\mid d,\quad b\mid(q,k),\quad e\mid(q,N).
\]
可先取 \((hj,N)=(h,j)=1\)，最后才展开与 \(N\) 的互素条件。令 \(T_0=N^{0.0001}\)，四个因子均可截到 \(T_0\)。大 \(h,j,e\) 的估计同 16.2，若 \(b>T_0\)，按 \(q,k\) 的共同倍数计数只损 \(O(M^{2+o(1)}/T_0)\)。在这些尾估计中，对 \(q,k\) 计数时用 \(\tau(N-qk)\)，对 \(d,\ell\) 计数时保持 \(qk=N-d\ell\) 的原支撑，\(qk>0\)。即使已在上界中放大 \(q\) 的支撑，上述重数界仍成立。

令 \(B=e[h^2,b]\)，其中方括号为最小公倍数。此式用到了 \((e,hb)=1\)。置 \(q=B u\)，需
\[
 B k u\equiv N\bmod j^2\ell.
\]
非空时 \((Bk,j^2\ell)=1\)。对 \(u\) 作 Poisson，振幅为
\[
 \frac{M}{B j^2\ell}
 \widehat W\left(\frac{\nu M}{B j^2\ell}\right).
\]
因 \(B j^2\le T_0^6\)，仍可截至 \(|\nu|\le N^{0.001}\)。固定四个因子和非零频率，(5) 的两变量为 \(Bk,j^2\ell\)，尺度介于 \(\gg N^{1/2}\) 和 \(\ll N^{0.5004}\) 之间，\(b\mid k\) 为单边条件。两系数范数的乘积至多 \(N^{0.5004+o(1)}\)，(5) 的括号至多
\(N^{0.5004\cdot0.95+o(1)}\)，乘子成本 \(N^{0.0005+o(1)}\)。再计 \(T_0^4 N^{0.001}\) 组，非零频合计 \(O(N^{0.98})\)。

零频补全后，对允许的固定 \(k,\ell\) 得主量
\[
 \widehat W(0)\frac M\ell\ \pi_N
 (1-\ell^{-2})\frac{\varphi(k)}{k}
 \prod_{p\nmid Nk\ell}(1-2/p^2). \tag{119}
\]
计算时 \(p\mid k\) 的位置禁止 \(p\mid j\)，而 \(p\mid b\) 与 \(p\mid h\) 的四种符号合并为 \(1-p^{-1}-p^{-2}+p^{-2}=1-p^{-1}\)。\(p=\ell\) 禁 \(p\mid h\)，其余局部情形同 (109)。补全四个尾都只有 \(O(T_0^{-1}N^{o(1)})\) 的绝对误差（相对于 \(M/\ell\)）。对 \(h>T_0\) 用 \([h^2,b]\ge h^2\) 及 \(b\mid k\)，对 \(b>T_0\) 用
\[
 \sum_{h\ {\rm 平方自由}}\frac{1}{[h^2,b]}
 \ll \frac1b\prod_{p\mid b}(1+1/p)\ll N^{o(1)}/b
\]
和 \(b\mid k\)。另外两个直接用 \(\sum_{j>T_0}j^{-2}\) 和 \(e\mid N\)。

乘积一致有正常数下界。在上述任一 \(k\) 区间上有
\[
 \sum_{(k,N)=1}\mu^2(k)\frac{\varphi(k)}k\asymp M\pi_N ,
\]
按 (80) 末段的同一卷积证明，此处局部系数改成 \(h(p)=-1/p,\ h(p^2)=-(1-1/p)\)。最后 \(\sum_\ell\log\ell/\ell\asymp1\)。这就给出了 (118)，也证明了 (116)。尤其不取 \(d\) 内部的绝对值时，(118) 给原目标的逐点上界 \(O(N\pi_N^2)\)。对最坏的 \(N\) 仍是 \(O(N)\)。要求的额外节省必须来自保留 \(d\) 符号的步骤。

### 19.3 同时保持真实高频与 \(d\) 相消的精确缺口

对任意 \(q\) 记
\[
 R_{q,d}=\frac{1}{\beta_q}\sum_{1\le j\le q} W_{j,d,q}e(j\bar d/q)
 \quad (|\beta_q|=1).
\]
(116) 给 \(\sum_{q,d}|R_{q,d}|\asymp N\pi_N^2\)。而 (62) 正是要求 \(\sum_q|\sum_d R_{q,d}|\ll_A NL^{-A}\)。两者之间没有再放松任何截止或频率条件，唯一差别是 \(d\) 求和与绝对值的位置。(116) 也排除了试图先对每一个 \(q,d\) 独立证明很小的联合 \((j,a,\ell)\) 和再作绝对求和的方案。

## 20. 原高频的二次色散　可以去掉几乎整尺度宽的移动频率差区间

### 20.1 一个等价的二次估计

在 (40) 中保持 \((d,q)=1\)，不补进非单位项。记
\[
 B^\circ_{b,q}=\frac1q
   \sum_{\substack{d\in I\\(d,q)=1}}\sum_\ell
     u_dv_\ell U_q((N-d\ell)/q)e\big(b(N-d\ell)/q\big),\qquad
 C_q(h)=\sum_{b\bmod q}B^\circ_{b+h,q}\overline{B^\circ_{b,q}} .
\]
因此 \(b=r\bar d\bmod q\)。这里的 \(C_q(h)\) 是相关，区别于 (38) 中的 \(C_{qr}(a)\)。令 \(S_q=\sum_b B^\circ_{b,q}\)，则
\[
 S_q=\sum_d R_{q,d},\qquad
 \sum_{h\bmod q} C_q(h)=|S_q|^2 .
\]
由 §19.1 每 \(q,\ell\) 至多一个 \(d\)，及 (61) 得 \(|S_q|\ll ML\)。故 (62) 在任意负对数幂的量词下等价于
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{h\bmod q} C_q(h)
 \ll_A M^3 L^{-A}.} \tag{120}
\]
正向只需乘 \(ML\)，逆向用 Cauchy 并将 \(A\) 加倍。这个变换没有对 \(N\) 积分或取平均。也没有要求对每个 \(h\) 分别取绝对值。

### 20.2 逐模任意移动的差区间

每个 \(q\) 选长度至多 \(H\) 的连续剩余类区间 \(\mathcal J_q\)，允许绕回。则
\[
 \boxed{\displaystyle
 \sum_q\left|\sum_{h\in\mathcal J_q} C_q(h)\right|
 \ll M^{o(1)}
 \min\left(M^{5/2}H,\ M^{5/2}\sqrt H+M^{2.96}\right).} \tag{121}
\]
因此在 (120) 中，即使不补进非单位 \(d\)，也可去掉任意一条
\[
 r_1\bar d_1-r_2\bar d_2\bmod q\ \in\mathcal J_q
\]
的区域，宽 \(H\le M^{1-\delta}\) 对任何固定 \(\delta>0\) 都有幂省。这里分别保留两边的真实高频投影。例如 \(H=M^{0.92}\) 时右端为 \(M^{2.96+o(1)}\)。

**证明。** 第一项由 (68) 的保留单位版本和 \(b\) 上的 Cauchy 直接得到。为证第二项，先证如下区间平方和。对每个 \(q\) 取一族互不相交的整数区间 \(J\subset[0,q-1]\)，长度在 \(D\) 和 \(2D\) 之间，则
\[
 \sum_{q}\sum_{J}
 \left|\sum_{b\in J} B^\circ_{b,q}\right|^2
 \ll M^{2+o(1)}(\sqrt{MD}+M^{0.96}).\tag{122}
\]
对不带 \((d,q)=1\) 的版本，完全按照 (97)，只是将对偶系数改为任意 \(\lambda_{q,J}\)，平方和为 1。用长度 \(\asymp D/M\) 的等长小格，格长至多 \(D/M\)。每个 \(J\) 在 \(\alpha\) 上的支撑只交常数个格，每格对每个 \(q\) 也只交常数个 \(J\)，因为原区间不交且长度至少 \(D\)。对每个格，主输入用 (98)，低投影输入用 14.1 的全周期上界再限制到该格。两者均允许有界变差权。按格求和只损常数重数，最后乘回 \(\|G\|_2^2\ll M^{2+o(1)}\)。这证明了不带互素的形式。对 \(f\mid(q,d)\) 作容斥，先在每个 \(q,J\) 上用 Cauchy 损 \(\tau(q)\)，再把 \(G\) 换成 \(G_f\)，其二范数平方 \(\ll M^{2+o(1)}/f\)。对 \(f\) 调和求和即得 (122)。区间族可以有空缺，也可依赖 \(q\)。

将 \(x=b+h,\ y=b\) 都取 \(0,\ldots,q-1\) 的整数代表元，条件 \(x-y\bmod q\in\mathcal J_q\) 分成常数条不绕回的平行斜带。用公共的二进网格分割 \([0,2^m)^2\)，其中 \(M\le2^m<2M\)。对每条斜带单独选取其中极大的完整二进正方形，**在与 \([0,q-1]^2\) 相交之前**按无限斜带判定包含性，再限制到有效点。具体可将斜带视为整数格点上 \(u\le x-y<v\)，\(v-u\le H\)。每个完整正方形边长 \(D\ll H\)。若非根方形，其父方形跨过一条斜边，所以在给定 \(D\) 时，每个横区间至多对应常数个纵区间，反向亦然。否则距两条边均超过常数倍 \(D\)，父方形早已被选。与 \([0,q-1]\) 相交后至多一个横区间和一个纵区间变短。
 
长度仍为 \(D\) 的完整区间按 (122) 对两边 Cauchy。被端点截短的区间可按各自实际长度再二进分组，每个 \(q\) 只有常数个这样的配对，分别对两边求 (122) 的和，至多多付固定对数幂。于是边长 \(D\) 的所有配对合计至多 \(M^{2+o(1)}(\sqrt{MD}+M^{0.96})\)。再对 \(D\ll H\) 求和，得到 (121)。

这个二次估计直接控制两份移动 Kloosterman 相位的相关。在它的尺度上，合计所有 \(h\) 的所需界为 \(M^3L^{-A}\)。完整差区间时 (121) 只有 \(M^{3+o(1)}\)。若以 \(M/H\) 个长度为 \(H\) 的区间覆盖完整差群，第二项中含 \(\sqrt H\) 的部分会变为 \(M^3\sqrt{M/H}\)，这个损失无法由 (121) 自己补回。

### 20.3 物理解之间的非对角绝对量级

还有
\[
 \boxed{\displaystyle
 \sum_q\sum_{d\ne d'}|R_{q,d}\overline{R_{q,d'}}|
 \asymp M^3\pi_N^3,\qquad
 \sum_{q,d}|R_{q,d}|^2\asymp M^2 L\pi_N^2.} \tag{123}
\]
这是 (120) 完成 \(b,b'\) 求和之后的真实量级。证明中对全部 \(q\) 一致有
\[
 \sum_{d\in J}|R_{q,d}|\ll |J|\pi_N+M^{0.98+o(1)}
 \quad\text{对任意区间 }J\subset I. \tag{124}
\]
先把 \(U_q(k)\) 换成 \(m_q(k)\)。§19 的同一论证在单个 \(q\) 上给此项代价 \(M^{0.98+o(1)}\)。高次幂也可忽略。于是只需对
\[
 d\in J,\quad (d,N)=1,\quad \ell\in I\text{ 为素数},\quad
 d\ell\equiv N\bmod q
\]
计数。取 §10.3 的 Selberg 平方上界筛，筛限 \(Z=M^{0.02}\)，限制权在 \((a,q)=1\)，因为 \(\ell\) 自动为单位。固定 \(t=[a,a']\)，用 \(f\mid(d,N)\) 容斥。令 \(d=fu,\ \ell=tv\)，需 \(uv\equiv N\overline{ft}\bmod q\)，在两个区间内的整数对数为
\[
 \frac{\varphi(q)|J|\,|I|}{q^2ft}+O(M^{1/2+o(1)}).
\]
同 §5.1 用 Weil 界和矩形的离散 Fourier 系数即得，整数端点取整代价 \(O(1)\)。故筛的累计误差 \(\ll M^{0.58+o(1)}\)。其主二次型为
\[
 \left(\sum_{\substack{a\le Z\\(a,q)=1}}\frac{\mu^2(a)}{\varphi(a)}\right)^{-1}
 \ll \frac{q}{\varphi(q)L}.
\]
因为去掉 \((a,q)=1\) 的完整和至多是受限和乘 \(\prod_{p\mid q}(1+1/\varphi(p))=q/\varphi(q)\)。再乘回素数对数权并合并 \(f\) 即为 (124)。

由 (116)、(124) 及 \(\#\mathcal Q\asymp M\pi_N\)，有
\(\sum_q(\sum_d |R_{q,d}|)^2\asymp M^3\pi_N^3\)，下界用 Cauchy。对角上，全频时每个非零位置在素数 \(\ell\) 上权的模是 \(\log\ell\asymp L\)，故由 (118) 得 \(\asymp M^2 L\pi_N^2\)。高次幂和低频修正不改量级，后者在平方和上的差由 (61) 及 §19.1 的绝对总误差乘 \(O(L^2)\) 即得。减去对角，证明 (123)。

### 20.4 可以同时分离四个差的精确剩余式

给原逆元相位的每个单项记
\[
 P_q(d,\ell,b)=\frac{u_d v_\ell}{q}1_{(d,q)=1}
 U_q((N-d\ell)/q)\ e\big(b(N-d\ell)/q\big).
\]
这里 \(P_q\) 与 §6.3 计数用的 \(P_N\) 无关。给定 \(A>0\)，置
\(D_*=M/L^{A+10}\)，并让每个 \(q\) 独立选长度至多 \(M^{0.92}\) 的连续剩余类区间 \(\mathcal J_q\)。记 \(\mathcal T_q^*\) 为满足下列条件的两份 \((d_i,\ell_i,b_i)\)，\(i=1,2\)，\(d_i,\ell_i\in I,\ b_i\bmod q\)。
\[
 \begin{gathered}
 |d_1-d_2|>D_*,\qquad |\ell_1-\ell_2|>D_*,\\
 |d_1\ell_1-d_2\ell_2|> M D_*,
 \qquad b_1-b_2\bmod q\notin\mathcal J_q .
 \end{gathered}
\]
有
\[
 \boxed{\displaystyle
 \sum_q |S_q|^2
 =
 \sum_{q}\sum_{\mathcal T_q^*}
 P_q(d_1,\ell_1,b_1)\overline{P_q(d_2,\ell_2,b_2)}
 +O_A(M^3 L^{-A}).}\tag{125}
\]
例如 \(\mathcal J_q\) 可取以零为中心的区间，最后的条件即排除两个原始 \(r_i\bar d_i\) 靠近的情形。所得式仍必须控制**远离这些对角的总相关**，未证明该总相关满足 (120)。

先不限制 \(b_i\)，完成两份有限正交。每个 \(q\) 下给定 \(d\) 或 \(\ell\) 另一变量至多一个，给定 \(k\) 至多 \(\tau(N-qk)\) 个。对前两个近对角，\(O(M D_*)\) 个配对乘逐点 \(O(L^4)\) 的权即足（也可用 (124)）。对乘积近对角有 \(|k_1-k_2|\ll D_*\)。此处需避免用 \(N^{o(1)}\) 吞掉对数节省。先舍去 \(\ell\) 的高次素数幂，其总权 \(O(M^{3/2+o(1)})\)，另一份每 \(q\) 总权 \(O(ML)\)，可忽略。对素数 \(\ell\)，给定 \(k\) 时 \(I\) 内至多两个素因子可选，如 §5.2。因此同样 \(O(M D_*)\) 对即足。对所有 \(q\) 的总损失 \(\ll M^2 D_* L^4+M^{5/2+o(1)}\)。

再对已施加三个远离条件的和去掉 \(b_1-b_2\in\mathcal J_q\)。为此需说明 (121) 在加约束时仍可用。将 \(d,\ell,n=d\ell\) 的三个差带分别按 20.2 的极大二进正方形分割，取补集也可直接分成两条无限带再截到有效范围。用固定公共整数格，不依赖 \(q\)。各差带限定的配对在每个尺度上对左右区间都只有常数重数。在固定的三个尺度上，每侧的三维长方体 \(\mathcal B\) 在 \((d,\ell,d\ell)\) 上互不相交，只在配对时重复常数次。把 \(G_f\) 换成 \(G_{f,\mathcal B}\)，即再加这些长方体指示。由 Parseval 和除数重数，
\[
 \sum_{\mathcal B}\|G_{f,\mathcal B}\|_2^2
 \ll M^{o(1)}\sum_{\substack{d,\ell\in I\\ f\mid d}} |u_d v_\ell|^2
 \ll M^{2+o(1)}/f.
\]
于是对配对的两个长方体分别应用 (122) 并作 Cauchy，再对全部长方体求和，仍只付同样的总二范数。三个尺度的种数为固定对数幂。这样 \(b\) 差带的损失仍为 \(M^{2.96+o(1)}\)，即得 (125)。这个证明特别处理了各次删减的交集，未将来自不同换元的子估计直接作并集。

因此，在任意 \(A\) 的量词下，若能把 (125) 右边显式六变量和的模控制在 \(O_A(M^3 L^{-A})\)，则 (62) 成立，反向也成立。这给出 (62) 的另一个精确断点，不需要任何关于移位值的分布假设。

## 21. 固定 \(q,r\) 的 Möbius 逆元和　允许整个 Mellin 频段

这里进一步回答直接在 \(d\) 上做逆元和的方案。对每个 \(q\in\mathcal Q\)、每个 \(r\bmod q\)，任意 \(|t|\le C M\) 和任意子区间 \(I'\subset I\)，有
\[
 \boxed{\displaystyle
 \left|\sum_{\substack{d\in I'\\(d,qN)=1}}\mu(d)d^{-it}
               e(rN\bar d/q)\right|
 \ll_C M^{39/40+o(1)} .} \tag{126}
\]
这是 (54) 中的 \(D_{qr}\) 本身的一致估计，乘子 \(rN\) 无大小限制。以下给出证明。大模数段用倒数加性能量和一次差分，小模数段用 GRH。

### 21.1 一个初等倒数能量界

记 \(E_m(U)\) 为 \(u_i\in[U,2U]\) 且均与 \(m\) 互素、满足
\(\bar u_1+\bar u_2=\bar u_3+\bar u_4\bmod m\)
的四元组数。当 \(U\ll M^{1/2},\ M^{0.95}\ll m\ll M^{1.01}\) 时，
\[
 E_m(U)\ll M^{o(1)}(U^2+U^3\sqrt{U/m}).\tag{127}
\]
令 \(r_m(x)\) 数 \(\bar u+\bar v\equiv x\bmod m\) 的有序对。取 \(D=\lfloor\sqrt{Um}\rfloor<m\)，对每个 \(x\) 用 Dirichlet 逼近取 \(1\le t_0\le D,\ a\equiv t_0 x\bmod m,\ |a|\ll m/D\)。若 \(a\ne0\)，则
\[
 auv-t_0(u+v)=b m,\qquad
 (au-t_0)(av-t_0)=t_0^2+abm .
\]
\(b\) 有 \(O(1+U^2/D+DU/m)\) 种。右侧非零，否则若 \(au=t_0\)，第一式给 \(m\mid t_0 u\)，与 \((u,m)=1,\ 0<t_0<m\) 矛盾。故 \(r_m(x)\ll M^{o(1)}(1+U\sqrt{U/m})\)。乘 \(\sum_x r_m(x)\ll U^2\) 即控制这部分平方和。

若 \(a=0\)，令 \(c=(x,m)\)。有 \(c\ge m/D,\ c\mid u+v\)。这种 \(x\) 的全部有序对数 \(\ll\sum_{c\mid m,c\ge m/D}U^2/c\ll M^{o(1)}U^2\sqrt{U/m}\)，因正和 \(u+v\le4U\) 的可能倍数至多 \(4U/c\)。每个 \(x\) 再用 \(r_m(x)\ll U\)，得 (127)。

于是 \(UV\asymp M,\ U\ll\sqrt M,\ V\ll m\)，对任意逐点 \(M^{o(1)}\) 的系数及 \((\lambda,m)=1\)，有
\[
 \frac{\left|\sum_{\substack{u\sim U,v\sim V\\(uv,m)=1}}
 a_u b_v e(\lambda\bar u\bar v/m)\right|^4}{(UV)^4}
 \ll M^{o(1)}\frac m{UV}
 \left(\frac1U+\sqrt{\frac U m}\right).\tag{128}
\]
确实，先在 \(v\) 用四次 Hölder，再利用 \(\lambda\bar v\) 的有界重数，将第四次幂和扩大至所有剩余类，正交后至多 \(M^{o(1)}V^3m E_m(U)\)。独立的 \(u^{-it},v^{-it}\) 不影响此界，附加 \(uv\) 的区间截断用半整数 Perron 分离即可。

### 21.2 长自由因子的 Archimedean 振荡

此段引用 [D. H. J. Polymath，New equidistribution estimates of Zhang type，Algebra & Number Theory 8 (2014)，引理 4.2](https://msp.org/ant/2014/8-9/ant-v8-n9-p.pdf#page=72)。已核对原刊。对素数 \(p\) 和固定次数的有理函数 \(F=P/Q\)，\(Q\) 模 \(p\) 非零，若在 \(\mathbb F_p(X)\) 中不能写成 \(g^p-g+c\)，则去掉极点后的完整 \(e(F(x)/p)\) 和为 \(O_{\deg P,\deg Q}(\sqrt p)\)。下面用两个简单极点核验这个条件。

设 \(M^{0.95}\le m\ll M\) 平方自由，\((\lambda,m)=1\)，\(1\le W\ll M,\ |t|\le CM\)。对任意 \(J\subset[W,2W]\)，取 \(H=\lfloor M^{0.05}\rfloor\)。有
\[
 \left|\sum_{\substack{v\in J\\(v,m)=1}}v^{-it}e(\lambda\bar v/m)\right|
 \ll M^{o(1)}
 \left(W M^{-0.025}+M^{0.775}(1+W/m)^{1/2}\right). \tag{129}
\]
若 \(W<H\) 平凡。否则对补零的序列作一次 van der Corput 差分（将 \(H\) 个平移相加，用 Cauchy 后展开），所得平方至多常数倍
\[
 W^2/H + (W/H)\sum_{1\le h\le H}
 \left|\sum_{\substack{v,v+h\in J\\(v(v+h),m)=1}}
 e\big(\lambda(\overline{v+h}-\bar v)/m\big)
 (1+h/v)^{-it}\right|.
\]
对模 \(p\mid m,\ p\nmid h\) 的局部和，任一完整化频率的有理函数形如
\(\lambda'((X+h)^{-1}-X^{-1})+bX\)，\(\lambda'\) 为单位。其两个简单极点排除 \(g^p-g+c\)，因为后者有极点时极点阶为 \(p\) 的倍数。若 \(p\mid h\) 则用 \(p\)。CRT 与区间完成给未乘实振幅时任意子区间的上界
\[
 M^{o(1)}(1+W/m)\sqrt{m(h,m)} .
\]
乘上实变量的复相位只须再付变差 \(O(1+M h/W)\)。用 \(\sum_{h\le H}(h,m)^{1/2}\le H\sum_{a\mid m}a^{-1/2}\ll HM^{o(1)}\)，得平方上界
\[
 M^{o(1)}\left(W^2/H+(1+W/m)\sqrt m\,(W+M H)\right).
\]
即为 (129)。一个额外的 \(\log v\) 只损对数。

### 21.3 合成 (126)

写 \(m=q/(q,r)\)，相位化成 \(e(\lambda\bar d/m)\)，\((\lambda,m)=1\)，模 1 按常数。若 \(m\le M^{0.95}\)，在单位群按角色展开，一范数至多 \(\sqrt m\)，用 (43) 得 \(M^{1/2+o(1)}\sqrt m\le M^{0.975+o(1)}\)。其余 \(m\) 仍平方自由。

取 \(U_0=M^{0.1}\)，用 15 节的 \(\mu\) 两项恒等式，将互素指示分到每个因子。
* 对 \(1*\mu_{>U_0}*\mu_{>U_0}\)，把一份 \(\mu_{>U_0}\) 单列，另一份与 \(1\) 合并。二进后两长均 \(\gg M^{0.1}\)，短者 \(U\ll M^{1/2}\)，长者 \(V\ll M^{0.9}<m\)。(128) 右侧至多 \(M^{-0.1+o(1)}\)，取四次根正得 \(M^{-0.025+o(1)}\)。
* 对 \(-1*\mu_{\le U_0}*\mu_{\le U_0}\)，固定短乘积 \(z\le M^{0.2}\)。对自由因子除 \((v,m)=1\) 外的互素要求展开 \(e\mid(v,qN)\)，仅须取 \((e,m)=1\)。令 \(v=ev'\)，由 (129) 取 \(W\asymp M/(ze)\)。第一项按 \(z,e\) 求和至多 \(M^{0.975+o(1)}\)。第二项由
\[
 M^{0.775+o(1)}
 \sum_{z\le M^{0.2}} (1+M^{0.05}/z)^{1/2}
 \ll M^{0.975+o(1)}
\]
控制，因 \(e\) 只有 \(M^{o(1)}\) 个。这里若写成普通 Möbius 容斥，先将附加整数换为 \(qN\) 中去掉模 \(m\) 素因子的部分即可。

即得 (126)。对 \(r\) 高达 \(M\) 的部分也有真正节省，不存在 (78) 直接取 \(\theta=rN\) 的大乘子损失。但将其逐点乘回 12.3 的积分，\(\int |V_q|^2\ll1,\ \int|L_{qr}|^2\ll M^{2+o(1)}\)，只给 \(|Z_{qr}|\ll M^{0.975+o(1)}\)，全体预算 \(M^{2.975+o(1)}\)。第 12 节的联合均方更强。这个解释明确区分了“单边逆元和有无幂省”和“联合估计是否足够”。

## 22. 直接保留原始混合相位　每个 \(a,r,\ell\) 一致的 \(d\) 和节省

不作 Mellin 分离也可以得到一点幂次节省。对 \(q\in\mathcal Q,\ r\bmod q,\ I'\subset I,\ |t|\le CM\)，以及**任意**实数 \(\theta\)，有
\[
 \boxed{\displaystyle
 \left|\sum_{\substack{d\in I'\\(d,qN)=1}}
 \mu(d)d^{-it}e(rN\bar d/q+\theta d)\right|
 \ll_C M^{0.99+o(1)} .}\tag{130}
\]
因此可以直接在用户所指定的 \(d\) 侧取 \(t=0,\ \theta=-a\ell/(qP)\)。这比把大乘子 \(rN\) 直接代入 (78) 更有效。损失仍出在联合求和。

### 22.1 低模数和自由因子

仍令 \(m=q/(q,r)\)。若 \(m\le M^{0.45}\)，对模 \(m\) 的单位先将逆元相位按角色展开，一范数至多 \(\sqrt m\)。每个角色剩下的和
\[
 \sum_{d\in I',(d,qN)=1}\mu(d)\chi(d)d^{-it}e(\theta d)
 \ll M^{3/4+o(1)}.
\]
事实上取 \(\theta=b/s+\gamma\)，\(s(1+M|\gamma|)\ll\sqrt M\)，按 \(g=(d,s)\) 令 \(d=gv\)。有理相位在模 \(s/g\) 的单位群上一范数至多 \(\sqrt{s/g}\)。对剩余光滑相位在 \(v/(M/g)\) 上作 Mellin 分离，一范数 \(O(\sqrt{1+M|\gamma|})\)，如 (71) 的证明。区间指示留在 (43) 的求和中，模数和 \(|t|\) 均在多项式范围内，绝无主特征极点。各 \(g\) 的代价至多 \(M^{o(1)}\sqrt{M/g}\sqrt{s/g}\sqrt{1+M|\gamma|}\)，得证。低模数部分合计 \(M^{0.975+o(1)}\)。

下面 \(m>M^{0.45}\)。在 §21.3 中改用 \(U_0=M^{0.08}\)。对自由因子 \(v\) 的短除数部分，(129) 的差分证明仍然适用，因为任意线性相位在差分后只是常数。取 \(H=\lfloor M^{0.02}\rfloor\)。在开根前保持实际 \(m\)，任意 \(W\ll M\) 有
\[
 \left|\sum_{\substack{v\in J\\(v,m)=1}}v^{-it}e(\lambda\bar v/m+\theta'v)\right|
 \ll M^{o(1)}
 \left(W M^{-0.01}+M^{0.51}m^{1/4}
                         +M^{0.51}\sqrt W\,m^{-1/4}\right). \tag{131}
\]
此处用了 \(W+MH\ll M^{1.02}\)。固定短乘积 \(z\le M^{0.16}\) 和互素容斥因子 \(e\mid qN\)，代入 \(W\asymp M/(ze)\)。对全部 \(z,e\) 求和，三项分别至多
\[
 M^{0.99+o(1)},\qquad M^{0.51+0.25+0.16+o(1)},\qquad
 M^{0.51+0.5-0.45/4+0.08+o(1)}.
\]
第三项的指数为 \(0.9775\)。所以短除数部分满足 (130)。

### 22.2 长短因子都有符号时

将两个乘积变量按 §21.3 分组，取较短者 \(u\sim U\)，较长者 \(v\sim V\)。有
\[
 M^{0.08}\ll U\ll M^{1/2},\quad M^{1/2}\ll V\ll M^{0.92},\quad UV\asymp M.
\]
用截断 Perron 分离乘积端点，得到
\[
 B=\sum_{(uv,m)=1} a_u b_v e(\lambda\bar u\bar v/m+\theta uv),
 \qquad |a_u|,|b_v|\ll M^{o(1)}.
\]
虚幂已经放入各边系数。以下两种 Cauchy 的方向不同。

**中等模数 \(M^{0.45}<m<M^{0.95}\)。** 对 \(v\) 作 Cauchy 去掉 \(b_v\)。对角代价相对 \((UV)^2\) 是 \(O(M^{o(1)}/U)\)。非对角固定 \(u,u'\) 后，自由 \(v\) 上是
\[
 e\big(\lambda(\bar u-\bar u')\bar v/m+\theta(u-u')v\big).
\]
每个长度不超过 \(m\) 的区间用完整 Kloosterman 和的 Weil 界和线性相位的有限 Fourier 展开，一范数 \(O(\log(2m))\)，实数频率也成立。上界为 \(M^{o(1)}(1+V/m)\sqrt{m(m,u-u')}\)。对所有非零差用 \(\sum_{1\le h\le 2U}(m,h)^{1/2}\ll U M^{o(1)}\)，得到
\[
 \frac{|B|^2}{(UV)^2}
 \ll M^{o(1)}\left(\frac1U+\frac{\sqrt m}V+\frac1{\sqrt m}\right)
 \ll M^{-0.025+o(1)} .
\]

**大模数 \(m\ge M^{0.95}\)。** 此时改对 \(u\) 作 Cauchy 去掉 \(a_u\)，展开另侧平方后先固定 \(h=v'-v\)。对角代价相对 \((UV)^2\) 是 \(O(M^{o(1)}/V)\)。当 \(h\ne0\)，相应的内层和为
\[
 B_h=\sum_{\substack{v,v+h\sim V\\(v(v+h),m)=1}}
 b_v\overline{b_{v+h}}
 \sum_{u\sim U,(u,m)=1}
 e(-\theta h u)
 e\left(\frac{\lambda(\bar v-\overline{v+h})\bar u}{m}\right).
\]
线性相位只在 \(u\) 侧。映射 \(v\mapsto\lambda(\bar v-\overline{v+h})\bmod m\) 的最大重数至多 \(M^{o(1)}(h,m)\)。确实，\(V=o(m)\)，模每个 \(p\mid m,\ p\nmid h\) 固定像时 \(v(v+h)\) 为固定非零值，至多两个根。其余素因子按 \(p\) 放大。此处用到了 \(m\) 平方自由。于是 (128) 的同一 Hölder 与正交给
\[
 \left(\frac{|B_h|}{UV}\right)^4
 \ll M^{o(1)}(h,m)\frac{m}{UV}
       \left(\frac1U+\sqrt{\frac U m}\right)
 \ll (h,m) M^{-0.08+o(1)} .
\]
对 \(0<|h|\ll V\) 用 \(\sum (h,m)^{1/4}\ll V M^{o(1)}\)。乘回外部的 \(U\) 因子即得 \(|B|^2/(UV)^2\ll M^{-0.02+o(1)}\)，这就证明了 (130)。

单独代入 (38) 时，即使先合并了 \(d\) 的两个相位，再对 \(q,r,\ell,a\) 逐项用绝对值，预算仍为
\[
 M^{-2}\cdot M^3\cdot M^{3/2}\cdot M^{0.99+o(1)}
 =M^{3.49+o(1)} .
\]
这个单侧估计是有幂省的，联合求和顺序才决定能否到 \(M^2L^{-A}\)。其中 \(d\) 与 \(\ell\) 的两种逐项估计 (53)、(130) 不能相乘，因为它们各自消去的是同一双线性和中的不同内层。

## 23. 每个单独 \(q\) 上的绝对质量渐近式与逆元素数和

(116) 和 (124) 还能加强到每个 \(q\) 的渐近式。它刻画了真正的 \(d\) 符号所面对的取样，并给 (125) 的比较提供一个不依赖猜测的尺度。

### 23.1 允许 \(\ell\) 上任意线性相位

设 \(M^{0.989}\le m\le M^{1.0031},\ m=m_1m_2,\ (m_1,m_2)=1\)，其中 \(m_1\) 平方自由，\(m_2\le M^{0.0041}\)。对 \((\lambda,m)=1,\ \theta\in\mathbb R\) 及任意子区间 \(J'\subset I\) 有
\[
 \boxed{\displaystyle
 \sum_{\substack{p\in J'\ {\rm 素数}\\(p,m)=1}}(\log p)
       e(\lambda\bar p/m+\theta p)\ll M^{0.9885+o(1)} .}\tag{132}
\]
用 \(\Lambda\) 代替素数权，末尾扣除 \(O(M^{1/2+o(1)})\)。在 15 节的 \(\mathcal L_1,\mathcal L_2\) 分解中只对此处取阈值 \(M^{0.11}\)。

短除数 \(z\le M^{0.22}\) 时，固定 \(z\) 后余下是单位上的完整化逆元和，模数 \(m\)，区间长 \(O(M/z)\)。逐个完整周期或短于周期的片段，线性频率在模 \(m\) 上展开的一范数为 \(O(L)\)，逆元乘子是单位，Weil 给 \(m^{1/2+o(1)}\)。即便用 \(O(1+M/m)\) 个片段，合计也只有 \(O(M^{0.733+o(1)})\)。对数权分部求和即可。

其余按 \(\mu_{>M^{0.11}}\) 与 \(1*\Lambda_{>M^{0.11}}\) 分组，短尺度 \(U\gg M^{0.11}\)，长尺度 \(V\ll M^{0.89}<m\)。完全按 22.2 大模数段处理，映射重数改为 \(M^{o(1)} m_2(h,m_1)\)，因在 \(m_2\) 上直接放大。由 (127)，对 \(h\ne0\)
\[
 (|B_h|/(UV))^4
 \ll M^{o(1)}(h,m_1)M^{0.0041+0.0031-0.11}
 =(h,m_1) M^{-0.1028+o(1)} .
\]
对 \(h\) 求和再开根，节省 \(0.1028/8=0.01285>0.0115\)，足以得到 (132)。使用稍弱的指数，是为了保留常数倍的尺度余量。

### 23.2 渐近式

对给定 \(q,d\)，若存在合格 \(\ell\)，记为 \(\ell_d\)。这里“合格”暂只需 \(\ell_d\in I,\ (d\ell_d,N)=1,\ d\ell_d\equiv N\bmod q\)，故至多一个。没有时相应项为零。令
\[
 c_{q,N}=\pi_N\,\frac{\varphi(q)}q
              \prod_{p\nmid qN}(1-2/p^2).
\]
则对任意 \(J,J'\subset I\) 子区间，每个 \(q\in\mathcal Q\) 以及所有实数 \(\theta\) 都有
\[
 \boxed{\displaystyle
 \sum_{\substack{d\in J\\\ell_d\in J'}} |R_{q,d}| e(\theta\ell_d)
 =
 c_{q,N}\,\frac{|J|}{q}
 \sum_{\ell\in J'}\Lambda(\ell)e(\theta\ell)
 +O(M^{0.9995}).}\tag{133}
\]
(133) 中 \(d\) 的真实符号已经取绝对值。特别是即使 (133) 对所有线性相位都成立，(62) 所要求的 \(d\) 侧符号相关仍有待证明。

先把高频换成全频的绝对值，误差 \(M^{0.98+o(1)}\)，再只留 \(\ell\) 为不除 \(qN\) 的素数。现条件为 \(k=(N-d\ell)/q\) 为整数，\((d,N)=(k,q)=1,\ \mu^2(k)=\mu^2(d)=1\)。因为 \((d,N)=1\) 给出 \((k,N)=1\)，又 \((q,N)=1\) 给出 \((d,q)=1\)，展开
\[
 e\mid(q,k),\quad f\mid(N,d),\quad h^2\mid d,\quad j^2\mid k
\]
的 Möbius 容斥时，可先限 \((hj,qN)=(h,j)=1\)。其后才展开 \(e,f\)。所有四个参数均只保留至 \(T=M^{0.001}\)，尾 \(M^{0.999+o(1)}\)。大 \(f,h\) 用 \(d\) 的倍数数目和 \(\ell_d\) 唯一性，大 \(e,j\) 按 \(k\) 的倍数枚举，\(N-qk\) 的除数重数只有 \(M^{o(1)}\)。

置 \(d=fh^2u,\ Q'=q e j^2\)，则
\[
 u\equiv N\overline{fh^2\ell}\bmod Q'.
\]
因 \(h,j,e,f\) 的互素限制及 \(\ell>T,\ \ell\nmid q\)，逆元总存在。对 \(u\in J/(fh^2)\) 的指示在模 \(Q'\) 上加性展开。零频为 \(|J|/(fh^2 Q')+O(1/Q')\)，总取整误差 \(O(M^{0.004+o(1)})\)。补全零频的各个尾由平方倒数及 \(e\mid q,\ f\mid N\) 的大约数倒数和控制。\(e,f\) 给 \(\varphi(q)/q,\ \pi_N\)，\(h,j\) 给式 (133) 中的乘积。

非零频 \(a\) 取平衡代表元，归一化系数 \(O(1/|a|)\)。若 \(g=(a,Q')>M^{0.01}\)，按 \(g\mid Q'\) 分层，这批系数的一范数 \(\ll M^{-0.01+o(1)}\)，故合计 \(\ll M^{0.994+o(1)}\)。其他频率约分后模数
\[
 m=Q'/g\in[M^{0.989},M^{1.0031}]
\]
（充分大的 \(M\)），乘子为单位。模数中去掉所有除 \(ej\) 的素数所支撑的素数幂后是 \(q\) 的平方自由因子，所去部分至多 \(e^2 j^2\le M^{0.004}\)，所以 (132) 适用。与 \(\ell\mid qN\) 有关的至多损失 \(O(L^2)\)。按四参数和各频率的一范数求和，总误差 \(M^{0.9925+o(1)}\)。补回高次素数幂，放宽尾界即得 (133)。

对一般相位 (133) 是一致的加性误差公式。取 \(\theta=0,\ J=J'=I\)，才从这里读出逐模渐近式。而 \(\pi_N,\varphi(q)/q\gg 1/\log L\)，故每个模数实际都有相当多的可用解，不能只依靠少数 \(q\) 的支撑来解释 (116)。例如若
\(A_q^0=c_{q,N}|I|\sum_{\ell\in I}\Lambda(\ell)/q\)，则
\[
 \sum_{d\ne d'} |R_{q,d}\overline{R_{q,d'}}|
       =(A_q^0)^2+O(M^{1.9995})
\]
逐 \(q\) 成立，因为对角项至多 \(O(ML^4)\)。这是 (123) 第一式的逐模加强。

## 24. 一致点态估计的参数再优化

这里记录 (126)、(130) 的进一步改进。设
\[
 D(q,r;t,\theta)=
 \sum_{\substack{d\in I'\\(d,qN)=1}}\mu(d)d^{-it} e(rN\bar d/q+\theta d),
 \qquad |t|\le C M .
\]
对 \(q\in\mathcal Q,\ r\bmod q,\ \theta\in\mathbb R\) 一致有
\[
 \boxed{\begin{aligned}
 D(q,r;t,0)&\ll M^{29/30+o(1)},\\
 D(q,r;0,\theta)&\ll M^{33/34+o(1)},\\
 D(q,r;t,\theta)&\ll M^{53/54+o(1)} .
 \end{aligned}}\tag{134}
\]
第二行直接适用于原 (38) 的 \(\theta=-a\ell/(qP)\)。三行分别选取阈值。以下仅优化上界，没有证明各指数的最优性。

### 24.1 自由因子改用 Fourier 一范数

设分解阈值为 \(M^\alpha\)，差分跨度 \(H=M^b\)，\(m\ge M^c\)。在 (129) 的差分后，对 \((1+h/v)^{-it}\) 不能只看总变差。写 \(v=W x\)，在 \(x\in[1,2]\) 外添固定光滑截断，区间端点留在求和中。缩放后相位所有正阶导数均为 \(O_j(Mh/W)\)。由普通 Fourier 等距和非驻相，变换一范数
\[
 \ll (1+Mh/W)^{1/2}.
\]
具体地，在 \(|\xi|\ll 1+Mh/W\) 上用 Cauchy 和 Plancherel，超过充分大常数倍后分部积分任意多次。展开所得实线性相位用区间完成，和原来的 Weil 界只差固定对数幂。因而 \(W\ge H\) 时差分后的平方上界改为
\[
 M^{o(1)}\left(W^2/H+W(1+W/m)\sqrt m\,(1+MH/W)^{1/2}\right).
\]
若 \(W<H\)，改用平凡界 \(O(W)\)。它被下式的 \(W^{1/4}M^{(1+b)/4}m^{1/4}\) 吸收，因为表中 \(b\le1/2\)，所以 \(W^3\le M^{3b}\le M^{1+b}m\)。于是单个自由因子的上界为
\[
 M^{o(1)}\left(W M^{-b/2}
    +W^{1/4}M^{(1+b)/4}\big(m^{1/4}+W^{1/2}m^{-1/4}\big)\right).
\]
代 \(W\asymp M/(ze)\)，按 \(z\le M^{2\alpha}\) 求和，互素容斥 \(e\) 取平凡重数，得到三个指数
\[
 1-b/2,\qquad 3/4+b/4+3\alpha/2,\qquad
 1+b/4+\alpha/2-c/4. \tag{135}
\]
若 \(t=0\)，根本不需差分，直接逐周期完成带实线性频率的逆元和。每个自由因子 \(\ll(1+W/m)\sqrt m\,M^{o(1)}\)，合计的两个指数为
\[
 1/2+2\alpha,\qquad 1-c/2. \tag{136}
\]

### 24.2 两边都有系数时的精确预算

用 \(\rho\) 表示希望省去的 \(M\) 指数。取 \(c\) 使 \(m\le M^c\) 能由 21.3 或 22.1 处理。较大 \(m\) 时对二项恒等式的长乘积取 \(M^\alpha\ll U\ll M^{1/2},\ UV\asymp M\)。在允许使用 (128) 或 22.2 的 \(h\) 差分时，应把 \(m/(UV)\) 和括号一起估计，即
\[
 \frac m{UV}\left(\frac1U+\sqrt{U/m}\right)
 \ll M^{-\alpha}+M^{-1/4}.
\]
只需 \(V\ll m\) 且 \(U=o(m)\)。证明 (127) 实际只需 \(U=o(m)\)、\(m\) 为多项式大小，所以 \(m\) 下限可按此调整。无实加性扭曲时直接取四次根，省 \(\alpha/4\)（\(\alpha\le1/4\)）。有任意实加性扭曲时按 22.2 大模数方法再开一次根，省 \(\alpha/8\)。此时若 \(M^c<m<M^{1-4\rho}\)，改用 22.2 的中模数方法，三个平方界因子
\[
 M^{-\alpha},\quad M^{-2\rho},\quad M^{-c/2}
\]
都满足要求，因为下表后两行均有 \(\alpha\ge2\rho,\ c\ge4\rho\)。大模数段 \(m\ge M^{1-4\rho}\) 时 \(V\ll M^{1-\alpha}=o(m)\)。

| 情形 | \(\rho\) | \(\alpha\) | \(b\) | \(c\) | 自由因子上界 |
|---|---:|---:|---:|---:|---|
| \(\theta=0\) | \(1/30\) | \(4/30\) | \(2/30\) | \(1-2/30\) | (135) |
| \(t=0\) | \(1/34\) | \(8/34\) | 不差分 | \(1/2-2/34\) | (136) |
| 两者任意 | \(1/54\) | \(8/54\) | \(2/54\) | \(1/2-2/54\) | (135) |

第一行 \(m>M^c\) 直接用 (128)，因 \(1-\alpha<c\)。三行小模数的指数分别为 \(1/2+c/2\)、\(3/4+c/2\)、\(3/4+c/2\)，都等于 \(1-\rho\)。代入 (135) 或 (136) 全部不超过 \(1-\rho\)，得 (134)。

同理 (132) 的阈值可从 \(M^{0.11}\) 改成 \(M^{0.20}\)。短除数的指数至多 \(0.40+0.011+0.50155=0.91255\)，长项中 \(0.1028\) 改成 \(0.1928\)，因此 (132) 可用 \(M^{0.976+o(1)}\)。不必依赖这个改进即可得到 (133)。

**恢复全部频率的代价。** (134) 第一行若与 \(\int|V_q|^2\) 及 \(\int|L_{qr}|^2\) 独立结合，仍只得 \(M^{2+29/30+o(1)}\) 的全体预算。第二行直接代入 22.2 末尾的预算是 \(M^{5/2+33/34+o(1)}\)。这两条估计都没有用掉不同 \(r\) 或不同 \(d\) 的联合符号结构。

## 25. 两个联合估计的补充　范数损失与连续频率

### 25.1 真实高频上分开做 Cauchy 的准确损失

结合 (133) 与 §5 的步长 2 差分，可把 (59) 加强为
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\frac1P\|A_q\|_{2,\Omega}\|B_q\|_{2,\Omega}
 \asymp N\sqrt L\,\pi_N^2.}\tag{137}
\]
相对于 (116) 先合并全部频率再对 \(d\) 取绝对值，(137) 的额外损失精确到常数倍是 \(\sqrt L\)。此处 \(\Omega\) 仍是避开零频、半频附近固定宽度邻域的频率集。

证明时仍令 \(p_q=\pi_N\varphi(q)/q\)，只保留素数 \(\ell\)，恢复高次素数幂的代价同 §5.2。由平方自由计数有 \(\|A_q\|_2^2\ll M^2\pi_N\)。对 \(c_q^{\rm p}\) 的每个 \(k\) 至多两个素因子项，故其平方模至多各项平方模之和的两倍。由 (124) 证明中对 \((d,N)=1,\ d\ell\equiv N\bmod q\) 不加 \(k\) 限制的素数上界，
\(\sum_k|c_q^{\rm p}(k)|^2\ll ML\pi_N\)。再用 \(\#\mathcal Q\ll M\pi_N\) 即得上界。

下界只用 \(3\nmid q\) 的部分，§5.2 中的模 9 零点和差分论证完全适用。于是 \(\|A_q\|_{2,\Omega}^2\gg M^2p_q\)。对 \(B_q\)，按 (133) 取 \(\theta=0,\ J=J'=I\)，由 §5.2 的无异号重合性质，
\(\sum_k |c_q^{\rm p}(k)|^2\gg MLp_q\)，所以 \(\|\widehat c_q^{\rm p}\|_{2,\Omega}^2\gg M^2 Lp_q\)。最后按 (119) 后的同一卷积估计
\(\sum_{q\in\mathcal Q,3\nmid q}p_q\asymp M\pi_N^2\)，得到 (137)。按 §5 最后一段，先删去 \(H_*\le M^{0.49}\) 的原 \(r\) 区域，这一量级也不变。

### 25.2 全部原 \(r\) 加完时任意稀疏的 Mellin 频率可删

定义带相位的完整和
\[
 F_q^{\rm inv}(t)=\frac{(qP)^{it}}q\sum_{r\bmod q}D_{qr}(t)L_{qr}(t)
 =\sum_k c_q(k)\left(\frac{N-qk}{qP}\right)^{-it}.
\]
\(k\) 只跑真实解支撑。由 §12.3，
\[
 S_q=\frac1{2\pi}\int_{\mathcal T}V_q(t)F_q^{\rm inv}(t)dt+O(M^{-90}).
\]
取任意可测子集 \(\mathcal E_q\subset\mathcal T\)，令 \(J=\sum_q|\mathcal E_q|\) 为总 Lebesgue 测度，则
\[
 \sum_q\int_{\mathcal E_q}|V_q(t)F_q^{\rm inv}(t)|dt
 \ll M^{3/2+o(1)}J^{1/4} . \tag{138}
\]
因为 \(k\ne k'\) 时实对数频率间距 \(\gg |k-k'|/M\)，与 4.2 相同的二次矩给
\(\sum_q\int_{\mathcal T} |F_q^{\rm inv}|^2dt\ll M^{3+o(1)}\)。与 (88) 分别取 \(2,4\) 次幂，指示取四次幂即可。

因此即使集合依赖两侧系数，\(J\le M^{2-\delta}\) 的部分都可忽略到固定幂。进一步，对任意固定 \(\epsilon>0\)，只需在
\[
 M^{-1/2-\epsilon}\le |V_q(t)|\le M^{-1/2+\epsilon},
 \qquad
 M^{1/2-\epsilon}\le |F_q^{\rm inv}(t)|\le M^{1/2+\epsilon}
\]
上证明带逐模绝对值的相关估计。超上限的部分由四次矩或二次矩标出小测度集，再用 (138)，低于下限的部分直接 Cauchy。这个缩减仍包含一般位置上的两个正常量级函数的相位相关。它也说明仅靠排除大值，无法直接得到目标。

## 26. 平衡块也可以保留逐模移动截点

对 (38) 在 \(C_{qr}(a)\) 中加上 \(d\ell\le y_q<N\)，其余定义相应加上此条件。低频界及 (62) 的等价性不变。以下专门说明何处可以把 \(y_q\) 放回，尤其要防止 Mellin 平移使素数和重新遇到主特征极点。

### 26.1 原始 \(r\) 及独立上限

(57)、(58)、(87)、(92)、(93) **指数原样不变**。这些逐项取 \(r\) 绝对值的结论甚至允许 \(y_{qr}\) 随 \(q,r\) 独立变化。证明在 §12.3 的 Mellin 表达式中，把 \(\mathcal T\) 分成 \(|t|\in[T,2T]\) 的二进段。同 §12.1 截掉 \(|a|>C'T\)，由 §1 的低频局部能量界（可取任意 \(T\)）和两次等距，
\[
 \int_{T\le |t|\le2T}|V_q(t)|^2dt
 \ll M^{o(1)} T/M,\qquad
 \int_{T\le |t|\le2T}|V_q(t)|dt\ll M^{o(1)}T/\sqrt M.\tag{139}
\]
此处固定 \(q\)，未在 \(q\) 上求和。

对 \(d\ell\) 的上限用半整数阈值 \(y_0\) 及对数正弦核
\[
 1_{d\ell< y_0}=
 \tfrac12+\frac1\pi\int_0^{N^{30}}
    \sin(\xi\log(y_0/(d\ell)))\,\frac{d\xi}{\xi}
 +O(N^{-28}).
\]
空和另计。误差由 \(|\log(y_0/(d\ell))|\gg1/N\) 和一次分部积分得到，\(\xi<N^{-30}\) 也可略去。分成两支指数，相应地 \(D_{qr},L_{qr}\) 的参数变为 \(t\pm\xi\)，\(y_0^{\pm i\xi}\) 只是绝对值为 1 的系数，\(V_q(t)\) 不平移。

若 \(\xi\le T/2\)，则 \(|t\pm\xi|\asymp T\)。固定 \(\xi\) 用 (55) 的证明（在 \(t\) 上对 \(V_q\) 用 Cauchy 即可），或 §12 的 \(2,4,4\) 次 Hölder。所有对 \(D,L\) 的高频界仍成立，(88) 未改。对 \(\xi\) 积分只损对数。若 \(\xi\ge T/2\)，按 \(\xi\asymp X\) 细分，固定 \(t\)，由任意平移区间上的两个 Dirichlet 多项式二次矩，
\[
 \int_{\xi\asymp X}|D_{qr}(t\pm\xi)L_{qr}(t\pm\xi)|\frac{d\xi}{\xi}
 \ll M^{1+o(1)}(1+M/X).
\]
以 (139) 乘回 \(1/q\) 和 \(t\) 积分，对单个 \(q,r\) 至多
\[
 M^{o(1)}\frac{T}{\sqrt M}(1+M/X)
 \ll M^{1/2+o(1)}.\tag{140}
\]
这正好满足 (57)。也满足 (58)、(92) 以及 (93)，后者用 \(J\le M^2\)。两次二进求和只损对数。这一处理并未假设任意虚部上的素数和对主特征也有平方根界。

### 26.2 频率重排和二次色散

对 (68)–(70)、(94)–(96)、(121)–(122)、(125)，允许对每个 \(q\) 独立加 \(d\ell\le y_q\)，同样不损幂次。这里两个拷贝使用同一个 \(y_q\)。只需先作 (69) 或 (97) 的精确插值，再把上限按同一半整数截断分离。每个 \(\xi\) 给出的 \(G\) 系数多乘 \((d\ell)^{\pm i\xi}\)，全周期二范数依据除数重数不变，(42)、(67)、(98) 中对 \(\mu(d)\) 用 (43) 的虚部范围仍为多项式大小。因此局部二范数也有效。§20 中的长方体分割不随 \(q\) 改变，分离后仍可求和。正交完成时的物理解只减少，故近对角的上界也不变。

(133) 的移动截点版本，其左侧加 \(d\ell_d\le y_q\) 后，右侧主项改成
\[
 \frac{c_{q,N}}q\sum_{\ell\in J'}\Lambda(\ell)e(\theta\ell)
       \big|J\cap(-\infty,y_q/\ell]\big|
\]
且误差可取 \(O(M^{0.99975})\)。将 \(\ell\) 区间切为 \(O(M^{0.00025})\) 个宽 \(O(M^{0.99975})\) 的小段，\(y_q/\ell\) 在每段的变化不超过常数倍的同一宽度。以两端点夹住的矩形作差，边缘用 (133) 的 \(\theta=0\) 版本作非负上界。各段的积分长度误差在求和后总计 \(O(M^{0.99975})\)，矩形的误差也是这个量级。这是加性误差公式，对极短截点不主张相对误差小。§5、§19、§25.1 中的下界仍仅在所写明的完整区间使用。

这些逐模统一上界可通过分别选取最坏 \(y_q\) 放入逐模最大值。它们没有将所有不受限制的频率同时消去。

## 27. 保留全部频率后的参照主项

为便于比较 (62) 与绝对值基线，再把 (133) 的逐模主项求和。仍为给定的一个偶数 \(N\)，取完整区间和 \(y=N-1\)。则
\[
 \boxed{\displaystyle
 \sum_{q,d}|R_{q,d}|
 =
 \frac{\log(16/15)}{400}\,N\pi_N^2
 \prod_{p\nmid N}(1-4/p^2+3/p^3)
 +O(N^{0.99975}).} \tag{141}
\]
而在平方后的非对角上，
\[
 \boxed{\begin{aligned}
 \sum_q\sum_{d\ne d'} |R_{q,d}\overline{R_{q,d'}}|
  &=
 \frac{M^3\pi_N^3}{12\cdot20^4}
 \prod_{p\nmid N}
 \left(1-\frac1p\right)
 \left(\left(1-\frac2{p^2}\right)^2
      +\frac{(1-1/p)^2}{p}\right)\\
 &\quad+O(M^{2.9995}).
 \end{aligned}}\tag{142}
\]
乘积记号在 (142) 中作用于每个 \(p\) 的两个相邻括号。两积都一致有正常数下界。

令 \(B_p=1-2/p^2,\ w_p=(1-1/p)/B_p\)。对 \(j=1,2\) 取
\(f_j(q)=\mu^2(q)\prod_{p\mid q} w_p^j\)。
对 \((q,N)=1\) 的平方自由 \(q\)，\(c_{q,N}^j=\pi_N^j(\prod_{p\nmid N}B_p^j) f_j(q)\)。写 \(f_j=1*h_j\)，则
\(h_j(p)=w_p^j-1=O(1/p),\ h_j(p^2)=-w_p^j\)，更高次幂为零。如 §10.3，用 \(\sum |h_j(n)|/n^{1/2+\epsilon}<\infty\) 和互素容斥，有
\[
 \sum_{\substack{q\in I\\(q,N)=1}} f_j(q)q^{-j}
 =\pi_N\int_I x^{-j}dx
  \prod_{p\nmid N}(1-1/p)(1+w_p^j/p)
  +O(M^{1/2-j+o(1)}).
\]
代入 §23.2，\(\sum_{\ell\in I}\Lambda(\ell)=M/20+O(M^{1/2+o(1)})\)，实积分分别是 \(\log(16/15)\) 和 \(1/(12M)\)。这证明两式，\(j=1\) 时合并局部因子为 \((1-1/p)(B_p+(1-1/p)/p)=1-4/p^2+3/p^3\)。同样主项也适用于先补回原低频的全频表示。

两式的绝对值位置不可互换。(141) 衡量 (62) 若单独估计每个 \(d\) 的真实成本，(142) 衡量 (120) 若对不同解的交叉项逐对取绝对值的真实成本。需要的保留符号的量分别只有 \(O_A(NL^{-A})\)、\(O_A(M^3L^{-A})\)。两式不是保留符号的下界。

## 28. 在原 \((q,r,a)\) 三个指标上一起选点

最后还有一条不要求先完成任一频率的联合均方。把 \(C_{qr}(a)\) 中的 \(d\ell\) 截在 \(y<N\) 处，记成 \(C_{qr}(a;y)\)。对任意给定的 \(N\)，
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal Q}\sum_{r\bmod q}\sum_{a\bmod P}
 \max_{y<N}|C_{qr}(a;y)|^2\ll M^{5+o(1)}.}\tag{143}
\]
这一步用的是原层面的逆元，而 \(r\) 与 \(a\) 可以联合选取。其证明也不需 GRH。

先固定一个公共的 \(d\ell\) 区间。对 \(a\) 以非负光滑权 \(\Psi(a/P)\) 放大到所有整数，\(\Psi\) 紧支撑且在 \([-1/2,1/2]\) 上至少为 1。展开，\(r\) 正交强制
\[
 q\mid D=N(d'-d)+dd'(\ell'-\ell).
\]
对 \(a\) 用 Poisson，两个变量的产品之差满足
\(|d\ell-d'\ell'|\le0.08N\)，与非零 \(qP\) 倍数相距 \(\gg N\)。所以核的绝对值连同 \(r\) 正交因子至多
\[
 O_j\left(M^2 (1+|d\ell-d'\ell'|/M)^{-j}\right).
\]
若 \(D\ne0\)，先固定 \(d,\ell,d',\ell'\)，\(q\) 只有 \(\tau(|D|)=M^{o(1)}\) 种可能。固定前面三个变量后，对 \(\ell'\) 的衰减因子求和为 \(O(1)\)，因为 \(d'\asymp M\)。若 \(D=0\)，由 \((dd',N)=1\) 有 \(dd'\mid d'-d\)，只能 \(d=d',\ell=\ell'\)。对角的 \(M^2\) 个位置每个有 \(O(M)\) 个 \(q\)。乘回权的至多 \(O(L^2)\) 代价，均为 \(M^{5+o(1)}\)。对同一层互不相交的产品区间，把各自平方和相加时，每对只在一个区间被计入，以上界不变。按乘积整数的二进初段分解，用 Cauchy 后对所有层求和，仅损 \(O(L^2)\)，故 (143) 还可在每个三元组内分别取最大值。

例如对任意一批原始网格点 \(\mathcal F\subset\{(q,r,a):q\in\mathcal Q,r\bmod q,a\in\mathcal H\}\)，有
\[
 \boxed{\displaystyle
 \sum_{\mathcal F}\frac{|A_q(a)|}{qP}
       \max_{y<N}|C_{qr}(a;y)|
 \ll M^{1/2+o(1)}
       \left(\sum_{\mathcal F}|A_q(a)|^2\right)^{1/2}.}\tag{144}
\]
只需右侧平方和不超过 \(M^{3-\delta}\) 就有幂省。由 (50) 取 \(J=1\)，任意 \(M^{3/2-\delta}\) 个网格点的平方和至多 \(M^{3-\delta+o(1)}\)，故可将该条件中的 \(\delta\) 改取 \(\delta/2\)。若只取 \(|A_q(a)|\le M^{1/2+\epsilon}\) 的点，则可以取至 \(M^{2-2\epsilon-\delta}\) 个。(144) 允许选择的 \(r\) 随 \(a\) 变化，代价是选点数小于 §12 中先完成 \(a\) 求和的范围。全网格上 \(\sum |A_q(a)|^2\) 至多 \(M^4\)，(144) 给 \(M^{5/2+o(1)}\)，仍差 \(N^{1/4}\) 的幂次及对数节省。

## 29. 核验记录、适用边界与文件

### 29.1 外部输入的核读范围

本轮沿用第二轮写在本目录的 (36)–(37)，没有把单一终点的候选估计当作已证归约。没有读取另存的工作区外副本。各项外部估计的核读范围列在下面。

* [He–Huang，引理 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740?download.pdf=#page=4) 是 GRH 下倒 \(L\) 函数的输入，§2.1 说明如何得到 (43)。只用 Dirichlet GRH，未假定零点间距或相关猜想。
* [Maynard III，引理 10.4](https://arxiv.org/html/2006.08250v1#S10) 给普通完整 Kloosterman 和的 Weil 界。[D. H. J. Polymath，引理 4.2](https://msp.org/ant/2014/8-9/ant-v8-n9-p.pdf#page=72) 给 (129) 的一元有理函数 Weil 界。未另查 Weil 的最初论文。
* [Bettin–Chandee，定理 1](https://arxiv.org/pdf/1502.00769#page=2) 用的是已发表结果的作者稿。本文的数值代入见 (78)、§15–16、§19。没有把含联合依赖的数组强行分成三支独立权。未另用 Duke–Friedlander–Iwaniec 的早期双线性定理。
* [Maynard II，引理 6.12](https://arxiv.org/html/2006.07088v1#S6.L12) 给 (64) 的修正公式。DI 原刊扫描入口仅返回两页，未读到原刊定理 12 的正文。另核对了 [Pascadi 正式发表版定理 3.10](https://www.cambridge.org/core/journals/compositio-mathematica/article/smooth-numbers-in-arithmetic-progressions-to-large-moduli/D8E4EE07BDAA6D41CCD8C5455D81CD7A) 的系数、光滑变量及例外谱项，见 (79)。本文的最佳代入指对照过的这两种明确公式及给出的参数，不能作所有谱方法的最优性声明。
* §11 的辅助估计按 [Pascadi，GAFA 正式发表版定理 1.1 第二式](https://link.springer.com/article/10.1007/s00039-026-00746-0)。对每个 \(D\) 单独选择扩模素数，见 §11.2。未将检索中见到的新预印本用作证明输入，也未据此断言没有别的改进。
* 各项中使用的本原角色大筛、加性大筛、短因子恒等式和 Selberg 平方筛，出处或推导在本目录第一稿及第二轮相应章节。未调用一般 EH 或任何额外分布假设。结论不主张文献优先权。

在遇到带符号的替换模型时尤其应注意，(59)、(116)、(133)、(141) 的证明用了真实的 \(\Lambda\) 在素数处等于 \(\log p\)、\(\mu^2\) 的平方自由指示、非负的素数计数、普通 CRT 和完整整数区间的求和。§15.3 还使用无附加权的进程求和及 Poisson。这些性质不自动传给只保持卷积的替换。本文未从任何替换模型推出原目标的反例。

### 29.2 有限核验

运行命令为

~~~powershell
& 'D:/anaconda/python.exe' -I -B -X utf8 .\route_D_r3_checks.py --natural
~~~

默认运行通过 60,966 项有限检查，最终加上原阈值样本的运行共通过 **64,726 项**。测试采用 Python 标准库，不生成缓存或结果文件。包括下列项目。

* 十个小偶数共 33 个合格模数。核验 (37)–(41)、(62)–(63)、(116)–(117)、(120) 的正交、相位和归一化，并核对频率差的相关公式。真实非零支撑的解共 12 个。小 \(M\) 下 \(M^{0.96}\ge P/2\)，所以同时核验完整频带和人为改成 \(M/8\) 的非空高频带，窗口函数用有相同平台的分段线性函数替代。该替换只用于恒等式检查。
* 另以单个 \(N=1125904201814016=(33554496)^2\)、素数 \(q=26004761\) 做原阈值检查，不改 \(M^{0.96}\)。用整数 \(25\) 次幂比较，原高频恰为 \(16777248,\ \pm16777247\)。这次权函数使用光滑平台。按素数幂 \(\ell\) 和按 \(d\) 分别枚举得到同一组 1,903 个 \((d,\ell)\)，同一乘积的分解需在同一截点同时加入。共核对 1,734 个不同的移动端点，三频直接求和与先作投影再求和的最大差 \(3.65\cdot10^{-17}\)。该单模数全频有符号和约 \(212.44027\)，逐解绝对总量约 \(29170.30163\)，原高频和约 \(-0.01530736\)，高频的 \(\max_y\) 绝对值约 \(0.01960193\)。此样本特意选在高频带刚非空之处，不能据高频值很小外推到具有正比例高频的渐近范围。
* 核验 (75) 的非整段截点、(82) 的非单位项合并及 (83) 后的 CRT 扩模。在 (75) 用通用有符号测试序列，含 \(q=1\)。
* 核验 (100) 前的两个卷积恒等式、素因子标记和 (101) 的代数相减。交叉项 (107) 的 5,953 组互素检查全部通过。作为对照，若故意撤掉 \(f\mid(j,N)\) 的容斥，会有 2,281 组不一致。
* 核验倒数加性能量的正交恒等式，(130) 的按差分组与平方自由模数的像重数。固定 \(N=2^{24}\) 对 (133) 的未截断筛作 124 组检查。用有理数精确复算 (134) 的三套参数，用八个奇素数逐一枚举模 \(p^2\) 的局部条件，检验 (141)、(142) 的两个因子。
* 复数浮点检验中最大绝对误差约 \(2.86\cdot10^{-11}\)。这些测试没有验证任何渐近上界、充分大阈值或哥德巴赫结论。

### 29.3 最终状态

第三轮新增文件只有 [route_D_r3.md](./route_D_r3.md) 和 [route_D_r3_checks.py](./route_D_r3_checks.py)。前两轮的 [route_D_proofs.md](./route_D_proofs.md)、[route_D_typeII.md](./route_D_typeII.md)、[route_D_checks.py](./route_D_checks.py) 均未改动。

仍需证明 (62)，或等价地在 (125) 所列的分离条件下对两份真实系数的远距离相关取得 \(M^3 L^{-A}\)。先做 \(\ell\)、先做 \(d\)、互反、分解权、改变模数及两个谱估计的上述代入均未给出这一步。仅平衡块本身也未闭合，当然不能据此宣称整式 (36)、扭曲分布估计或哥德巴赫已证。没有得到有效 \(N_0\)。
