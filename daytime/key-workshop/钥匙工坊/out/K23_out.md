# K23｜把任意公差的偏差界接到深弧六格

**结论。交一把候选钥匙。** 已能对每个指定偶数，在它往回的每条短等差数列上给剩余六格的**合计**找到下界锚点。未证的是从锚点回到首项的六格振荡预算。另可从 packet 的异常能量里整块删去一片扩大的有理弧。

**没有证明 hDeep 或强哥德巴赫。**

## 一、核对与解锁顺序

按本轮约定使用 Alpöge＋Claude 的 Dirichlet GRH。版本据快照 `ROADMAP.md:138` 所记上游 `dc76b2788ef7ad0a6d2d4575ca3320a677c72cd9`，本库 Lean 4.36.0 移植。

实读 `lean/Migrated/lsernau/grh-lean/grh_show_term/src/{Main,Statements}.lean`，`LFunction_eq_zero_re` 的 `DirichletLZerosOnLine` 与 `FrontierGrhMediumZones:2759` 一致，即所有 \(q\ne0\)、全部 Dirichlet 特征及 \(0<\Re s<1\)，有

\[
L(s,\chi)=0\Longrightarrow\Re s=1/2.
\]

只做文本核对，未运行或构建快照。下文省略 `.lean`，标“推得”的组合未机检。

按离本体的距离排序如下。

### 1. 最靠近本体

GRH 消去 `FrontierGrhMinorFloor`、`FrontierGrhGoldbachTransfer` 的一个前提，余下 hDeep 即可。

`FrontierGrhDeepEquivalence:3` 实际只写深弧到次弧的方向。

但 `FrontierSqrtModulusArcBand:3479` 的内部定理甚至给扩带积分范数 \(o(n)\)，故 **hDeep 等价于只估更大弧集的补集**，分母上限

\[
Q_2=\left\lfloor
\frac{\sqrt n}{\lfloor\log_2(n+2)\rfloor^4}
\right\rfloor,
\]

半径为 \(256Q_2Q/(qn)\)，其中 \(Q=\lfloor\log_2(n+2)\rfloor^2\)。

这两个方向用的是范数界。

### 2. 直接供给反尖峰路线

GRH＋`KcDeviationProgressionThreshold`（下称 KC）＋中弧内部能量界＋Type II 第四列，推出下文逐窗口锚点。

`MinorShiftWindowBudget` 原用局部均方和正变差，这里改用深弧及分尺度半窗差。原 `bulk-signed-floor` 的掩码不同，未声称已填原题。

### 3. 部分清理 packet

`FrontierDeepThreeQuartersSaving` 已通过 `Main` 排空例外零点，实际深弧有

\[
|S_n(\alpha)|\le n^{3/4+\eta},
\]

强于入场表记载的 \(5/6\)。

下文另用平均能量扩大 packet 可删区域。`packet-deep-*` 用共振掩码，不能直接代替 hDeep。

### 4. 只清粗层

`FrontierGrhMediumZones:8695` 的真素数特征和界恰好供应 `DyadicCoarseReflectionBudget:491`。

取 \(2^K>n\) 最小，满足

\[
1\le k<K,\qquad 2^k\le n/\log^5 n
\]

的反射增量绝对值之和 \(\ll n/\log n\)。

由 `DyadicCarryTelescope` 只余 \(O(\log\log n)\) 个细层和可直接计算的基项。

GRH 并未供应 Ratios、谱 C 或 EH。

---

# 二、唯一候选钥匙｜六格的二进半窗差

**一句话钥匙。** 允许六格各有大而平的偏置，只向每格索取短窗口内的变化量，让 KC 负责合计的绝对位置。

## 五项

### 1. 打哪个缺口

记 \(w(p)=\log p\)，非素数为零，\(R=w*w\) 为加法卷积，\(L=\log n\)，

\[
\mathfrak S(t)=2C_2
\prod_{\substack{p\mid t\\p>2}}\frac{p-1}{p-2},
\qquad
C_2=\prod_{p>2}(1-(p-1)^{-2}),
\]

\[
x(t)=R(t)/t-\mathfrak S(t).
\]

以下 \(t\) 为偶数。令

\[
H=2^{\lceil7\log_2 L\rceil},
\qquad D=\lfloor n^{1/4}L^2\rfloor,
\]

\[
t_j=n-2dj,\qquad 0\le j<H,\quad 1\le d\le D.
\]

对序列 \(f(t_j)\)，每个对齐二进块 \(I\) 取

\[
\delta_I f=\frac{\bar f_{\rm 左}-\bar f_{\rm 右}}2,
\]

定义

\[
B_h(f;d)=
\sum_{k=1}^{\log_2 h}
\left(
\sum_{\substack{I\subset[0,h),\,|I|=2^k\\I\text{ 对齐}}}
|\delta_I f|^2
\right)^{1/2}.
\]

求证下述六格预算趋零，推出 hDeep。

若最终仅得预算 \(\le1\)，仍推出充分大本体，因 \(2C_2>1\)（与从整数 3 开始的望远镜乘积比较）。

两者均不需 Huang–Li 扭曲 EH，未建立反向蕴含。

### 2. 奇偶性信息从哪来

用 `FrontierType2MatrixBridge:3` 的实权。令 \(u=\lfloor t^{1/16}\rfloor\)，把 \((u,t^{2/3}]\) 按 \(t^{1/4},t^{1/3}\) 切成三段 \(A_i\)，

\[
\tau_i(m)=
\sum_{\substack{ab=m\\a\in A_i,\ b>u}}
\Lambda(b)\sum_{\substack{r\mid a\\r>u}}\mu(r),
\]

\[
F_{ij}(t)=
\frac{2-\mathbf1_{i=j}}{t}
\Re\int_{\mathcal D_t}
S_t(\tau_i)S_t(\tau_j)e(-t\alpha)\,d\alpha.
\]

\(S_t(v)=\sum_{m\le t}v(m)e(m\alpha)\)，\(\mathcal D_t\) 是原立方根宽弧补集，即从 \([0,1]\) 删去 \(q\le\lfloor t^{1/3}\rfloor\) 的既约中心、半径 \(256\lfloor t^{1/3}\rfloor Q(t)/(qt)\) 的弧。

每项重算截断、弧与相位。

**新估计为**

\[
\boxed{\tag{V}
\max_{d\le D}
\sum_{1\le i\le j\le3}B_H(F_{ij};d)=o(1).
}
\]

这要求带 \(\mu,\Lambda\) 的配对在同层各块同时稳定。

常量偏置完全消失。反之振幅 \(H^{-1/2}\) 的交替序列虽逐点趋零，首层代价仍为常数。故与逐格 \(o(1)\) 不可直接互换。

### 3. 在 U 模型上哪一步失效

**第 2 步用的真权逼近在 U 上必坏。**

固定 `RedTeamALiouvilleFamilyShadow:1711` 给 \(E=\mathbb P\cap[0,n]\) 的同一个 U，置 \(v=2w1_U,\ \Delta=v-w\)。

Parseval 给

\[
\int_0^1 |S_n(\Delta)|^2
=\sum_{p\le n}\log^2p\sim nL.
\]

而在分母 \(q\) 的中心偏移 \(\beta\)，分部求和及对全部分子的正交性给

\[
\sum_{a\bmod q}|S_n(\Delta)(a/q+\beta)|^2
\ll q^2 n^{1/2}L^2(1+n|\beta|)^2.
\]

半径 \(P/(qn)\)、\(q\le P\) 上总计

\[
\ll n^{-1/2}L^3P^3.
\]

原宽弧取 \(P=256\lfloor n^{1/3}\rfloor Q\)，故几乎全部差能量留在深弧。替换真素数后不可能仍以原 Vaughan 四段和达到第 2 步的 \(O(n^{11/12}L^2)\) 平方误差。

更直接地，置

\[
x_v(t)=(v*v)(t)/t-\mathfrak S(t).
\]

则 \(x_v(n)=-\mathfrak S(n)\)，但

\[
\frac1D\sum_{d\le D}x_v(n-2d)\ge-o(1).
\]

因为 \(v*v-w*w=\Delta*(v+w)\)，固定另一变量后对 \(d\) 求和只是一条公差 2 的区间，误差除以 \(nD\) 后

\[
\ll n^{1/4}L/D=o(1),
\]

分母换成 \(n\) 也只损 \(O(DL^2/n)\)。真权均值用第 3 步。

因此某个 \(d\) 的首对半差绝对值至少为

\[
\boxed{\mathfrak S(n)/2-o(1)}.
\]

连八点版也失败。

把 \(1+\lambda\) 乘到素数槽或把 \(1-\lambda(p)\lambda(t-p)\) 乘到配对槽，真素数对全灭，第 3 步的锚点直接失败。

若直接用未投影的 \(1+\lambda\) 替换 \(w\)，全周期平方能量至多 \(4n\)，而原四段和在深弧的能量由以上逼近及已验 `DeepArcSecondMomentFloor` 得到下界 \(\gg nL\)，所以第 2 步同样失效。

### 4. 阳性对照

KC 取公差 1、阈值 1，零表示必被计入，按二倍段求和即

\[
E(X)\ll\sqrt X\log^3X.
\]

同一计数对 \(d\le D\) 和 \(j<H\) 做并集界，固定容差下 \([X,2X]\) 仅 \(O(X^{3/4}\log^{12}X)\) 个起点可能有超差项。

这里只验证平均方向。

### 5. 首个可检验目标

测

\[
T_8(n)=\max_{d\le D}B_8(x;d).
\]

它是 (V) 的必要后果，因为只取固定八点时第 2 步的 \(o(1)\) 可直接传递。

- **成功信号**是真权下降、无配对对照保持常数。
- **失败信号**是真权沿无穷子列有正下限，届时否决 (V)。若有限样本与对照同量且不降，则停止放大、先查分解。
- 八点通过不能代替增长窗口检验。

## 论证骨架

### 第 1 步　[已知输入，本次推得]

原深弧实积分除以 \(t\) 为

\[
x(t)+O(t^{-1/6+o(1)}).
\]

由 `FrontierGrhMediumZones:7954,8922,8964`，在宽弧上用

\[
\frac{\mu(q)}{\varphi(q)}
\sum_{m=0}^t e(m\beta)
\]

代替素数和，总平方误差 \(\ll P^2\log^5t\)（这里 \(P\) 随 \(t\) 取原弧宽参数），Cauchy 给上述误差。

各弧最终分离，0 与 1 拼接，模型平方乘目标相位后是 Dirichlet 核模方。全周期质量 \(t+1\)，截尾损失 \(\ll tq/P\)。

合并分子得 \(c_q(t)\)，利用

\[
\sum_{q\le Y}\frac{q|c_q(t)|}{\varphi(q)^2}
\ll t^{o(1)}
\quad(Y\le t),
\]

及 \(q>Y\) 的无 \(q\) 权绝对尾

\[
\ll Y^{-1+o(1)}t^{o(1)},
\]

即得完整 Euler 积。

两界由

\[
|c_q(t)|\le(q,t)\le
\sum_{\substack{r\mid t\\r\mid q}}r
\]

逐除数求和。

### 第 2 步　[已验＋代入]

`FrontierDeepMangoldtSwap`、`FrontierVaughanType1Elimination:1541` 分别去高素数幂（非平凡素数幂的全周期平方能量为 \(O(\sqrt t\log^3t)\)）、控制 \(\Lambda\) 与四段 Type II 和的深弧平方差。

展开并用已验的四个节点

- `FrontierType2B1B4`
- `FrontierType2B2B4`
- `FrontierType2B3B4`
- `FrontierType2B4B4`

得

\[
F=\sum_{i\le j\le3}F_{ij}=x+o(1).
\]

只对合计作此断言。

### 第 3 步　[已验＋本次推得]

KC 给任意 \(m\) 项等差列内

\[
\#\{|x|>\theta\}
\ll\theta^{-2}\sqrt mL^3,
\]

其中 \(0<\theta\le1\)，目标限在 \([n/2,n]\)。

取 \(m=H,\theta=L^{-1/10}\)，坏比例 \(\ll L^{-3/10}\)。

由 \(x_-\le\mathfrak S\ll\log L\)（在 \(L\) 处分割 Euler 积，用 Mertens 界），一致有

\[
\boxed{\overline{F_-^2}=o(1),\qquad
\bar F\ge-o(1).}
\]

如需双侧均方，把长度改成约 \(L^{11}\)，取同一阈值，坏比例 \(O(L^{-23/10})\)，用 \(|x|\ll L\) 即可。

这就是本次组合已经得到的窗口锚点。

### 第 4 步　[新，需证，最脆弱]

证明 (V)。

可先攻 \(k=1\) 的六个未归一化平方和。具体可将同层差向量与任意单位 \(\ell^2\) 向量配对，得到总和为零的块权。

若各格各层这种线性型一致为 \(o(1/\log L)\)，即足够。

对齐块内冻结相位以外的因子时，乘子为

\[
(1-e(2^kd\alpha))2^{-k}
\sum_{j<2^{k-1}}e(2dj\alpha),
\]

另乘块首相位。它在整周期处消失。

动截断、动掩码的误差也须同预算估计。不能从第 3 步拆出单格，也不能把每格未知速率的 \(o(1)\) 累加 \(H\) 次。

### 第 5 步　[恒等式＋已验]

沿包含首项的嵌套左半块望远镜求和，

\[
F(n)\ge\bar F-\sum_{i\le j\le3}B_H(F_{ij};d).
\]

得 hDeep 后接 `FrontierGrhMinorFloor`、`ArcMajorFloor`、`FrontierGrhGoldbachTransfer`。

---

## 三、离靶距离与 packet 旁证

KC 在 \(m\gg L^{6+\delta}\) 可压低负部均方，到两点时计数界已空。

还差 \(O(\log\log n)\) 层的六格变化控制。即使只走一条首项路径，孤立坏点也可能吃光预算。

### 另一个已推得的跨路线组合

这是一项**对 U 也成立的删区**，不另报钥匙。

令

\[
P_*=\lfloor\sqrt n/L^4\rfloor,
\]

\(\mathcal A_*\) 取 \(q\le P_*\)、半径 \(P_* /(qn)\)。

照 `PacketDeepModerateValues` 取

\[
\ell=\lfloor\log_2 n/2\rfloor,\qquad
K=\frac1\ell\sum_{j=1}^{\ell}\cos(2\pi2^j\alpha),
\]

\[
B=\{\text{原次弧},K>1/2\},
\]

高段为 \(p^3>n\)。推得

\[
\boxed{\int_{B\cap\mathcal A_*}
|S_n(w_{\rm high})|^2=o(n).}
\]

证明如下。

第 1 步同一能量界给模型误差 \(O(n/L^3)\)，低段由 Parseval 去掉。

\(q\le Q^2\) 的模型由 `PacketAllRationalModelMass` 控制。

其余中心因 \(\|K'\|_\infty\ll\sqrt n/\ell\) 必有 \(K(a/q)>1/3\)。

奇部小于 \(\sqrt q\) 的分母在 \([Y,2Y]\) 仅 \(O(\sqrt Y)\) 个，按 \(q/\varphi(q)^2\) 求尾即可。

其余把轨道等分为长度介于 \((\log_2q)/8\) 与 \((\log_2q)/3\) 的块，至少固定长度比例的块均值 \(>1/4\)。

每块起始倍频后的全分子网格至少 \(\sqrt q\) 点，块均值导数 \(O(q^{1/3})\)，故好网格点占比至多连续均值超 \(1/5\) 的测度。

由 `PacketExponentialMoment` 及

\[
\cosh s\le e^{s^2/2}
\]

此值 \(\ll q^{-c}\)。按块长加权平均无块数损失，故总模型质量除以 \(n\) 至多常数乘

\[
\sum_{q>Q^2}\frac{q^{1-c}}{\varphi(q)^2}
=o(1)
\]

（另加上述稀疏尾）。

U 的差能量界取 \(P_*\) 仍够用。

剩下 \(\mathcal A_*^c\) 的峰能量及原频修正均未解。

---

## 四、自检表 0–7

| 条目 | 回答 |
|---|---|
| 0 | U 在第 2 步深弧平方逼近失败，首对差也有严格下界。 |
| 1 | 两个 Liouville 假权在素数槽或配对槽使第 3 步失败。 |
| 2 | 从真素数出发，只独立扣素数幂，半素数从未计作素数。 |
| 3 | 每个 \(t\) 保留 \(e(-t\alpha)\)，不用被否定的四次矩或超强 sup。 |
| 4 | 第 5 步回指定 \(n\)，取决于未证的第 4 步。 |
| 5 | KC 允许任意非零公差，未用单项分布替代配对。 |
| 6 | (V) 对常数不敏感且约束全部子块，不能单独推出正性，未用 R、S 或 Ratios。 |
| 7 | 无显式阈值，未接上 `ROADMAP:45–50` 的 \(4\cdot10^{18}+32768\)。 |

## 五、首检已做

`check_k23.py` 用零填充 FFT，\(2C_2\) 截至 \(2^{22}\)。

随机对照按每个反射轨道等概率取一端，再交素数集、权乘 2，去中点，种子 \(n\)。

它只保证零配对，未声称具备库内 U 的全部误差界。

| \(n\) | \(D\) | 真权 \(T_8\) | 随机无配对 |
|---:|---:|---:|---:|
| \(2^{16}\) | 1,967 | 0.15405 | 1.31738 |
| \(2^{18}\) | 3,522 | 0.09559 | 1.25197 |
| \(2^{20}\) | 6,149 | 0.06928 | 1.19684 |
| \(2^{22}\) | 10,523 | 0.04059 | 1.18245 |

浮点结果仅作预筛。Euler 积略去的相对损失不超过

\[
\sum_{m>2^{22}}(m-1)^{-2}<2.4\cdot10^{-7}.
\]

**仅合计必要条件通过。** 此规模原宽弧会覆盖全圆，不能据此声称六格实测成功。

---

## 六、这个社区为什么至今没打下二元哥德巴赫

库内组合绕过了寻找近邻锚点和部分有理峰控制的问题。

`MinorShiftWindowBudget` 需要额外正变差，`DyadicCoarseReflectionBudget` 在细层失去节省。两处都容许一个指定反射位置异常。

新预算把困难落在六格的短程变化上，尚未突破奇偶性。

**深攻建议。** 优先尝试 (V) 的首层六格平方和。若证明过程只能控制合计、只能控制长窗口，或需要对每个细层预设 Goldbach 渐近式，就应淘汰这把钥匙。

## 七、覆盖说明

- **[已打开]** 任务三文、现状整理、A 表与路线明细、ROADMAP、gaps.json 相关段、上述 Lean 声明及所引内部估计。快照只读。
- A 表 6,504 行中 5,150 正向，按登记文件或唯一规范化同名顶层 Lean 文件匹配 3,616 项。ID 和题面关键词检索未见同一 Haar 组合，顶层文件交叉引用抽查亦未见。不能保证首创或其余节点不存在同义证明。
- **[只看到摘要]** 无单独采用。
- **[凭记忆，未核原文]** Mertens 界、常用除数界等标准工具。
- 未开外部论文、上游网站或独立核验页，GRH 依任务约定使用。

## 八、创建的全部文件

均位于指定的 `钥匙工坊\ws\K23` 工作目录。

| 文件 | 内容 |
|---|---|
| [结果.md](./结果.md) | 中文完整研究报告 |
| [check_k23.py](./check_k23.py) | 八点检验与随机无配对对照的复算脚本 |

仅创建以上两个文件。