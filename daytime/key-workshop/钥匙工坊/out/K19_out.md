# K19｜带相位的素数限制估计在二次端点能看见什么

**结论：提交 0 把钥匙。** 本轮得到一个有分辨力的反向结果。即使保留指定相位，按通常限制尺度归一的固定 \(p>2\) 矩也能与素数相差幂小，而在 \(p=2\) 错掉整份表示权。对下文构造的权，差值在 \(p=2+c/\log n\) 恰保留 \(e^{-c/2}\) 倍。

这给出了限制理论路线必须突破的定量窗口。尚未得到素数独有的相消估计，未证明 hDeep。以下新推导均为纸笔证明，未做 Lean 机检。

## 1．先核对反例与接口

令 \(e(t)=e^{2\pi it},\ L=\log n,\ w(k)=1_{\mathbb P}(k)\log k\)（零处取零），\(S=\sum_{k\le n}w(k)e(k\alpha)\)。按本地快照 `762c8e6` 取

\[
 Q=\lfloor\log_2(n+2)\rfloor^2,\quad
 D=\lfloor n^{1/3}\rfloor,\quad H=256DQ.
\]

\(W\) 是分母 \(q\le D\) 的既约分数周围半径 \(H/(qn)\) 的弧在单位区间内的并，\(M=[0,1]\setminus W\)。记

\[
 J_b(F;A)=\int_A F^2e(-n\alpha)(|F|/n)^b\,d\alpha,
 \qquad R=J_0(S;[0,1]).
\]

零振幅处被积函数取零。hDeep 要求对每个 \(\varepsilon>0\) 和所有充分大偶数，有 \(\Re J_0(S;M)\ge-\varepsilon n\)。

### N8 的精确量词

`DeepFourthMomentRefutation.lean` 否定

\[
 \forall\eta>0\ \exists N\ \forall n\ge N,\quad
 \int_M|S|^4\le n^{2+\eta}.
\]

原式不限定偶数。证明用 \(D<q\le4D\) 的素分母、互不交的小窗，得最终下界 \(n^{9/4}/41943040\)，取 \(\eta=1/8\)。ROADMAP 第 85 行举 \(1/6\)。

另一个定理 `DenominatorCutoffFourthMomentFloor` 在 \(32D\le\sqrt n,\ H\le\sqrt n\) 时给出

\[
 \boxed{\int_M |S|^4\ge
 \frac{n^3}{12582912D^2}\gg n^{7/3}.}
\]

两条件最终满足，故每个固定 \(\eta<1/3\) 连带常数的上界也失败。

下文至多使用**全圆**四次矩 \(O(n^3)\)，并将反例中的大峰用于证明下界。

### GRH 和本体接口

按任务采用 [Alpöge 与 Claude 的 11 月 20 日公告](https://alpo.ge/remark.pdf) 对应版本。[MIT 核验页第 4 条](https://math.mit.edu/~drew/grh/) 的 `LFunction_eq_zero_re` 与 `FrontierGrhMediumZones.lean:2759` 的 GRH 一致，任意 \(q\ge1\)、任意 Dirichlet 特征（含非本原），

\[
0<\Re s<1,\quad L(s,\chi)=0
\Longrightarrow \Re s=1/2.
\]

由 `ArcMajorFloor`、`FrontierGrhMediumZones`，逐充分大偶数

\[
 \Re J_0(S;W)\ge c_0 n\quad(c_0>0).
\]

这里用主弧正常数的一半吸收中弧损失。`FrontierGrhMinorFloor` 经 `FrontierGrhDeepEquivalence` 接 hDeep 到次弧下界，再得充分大偶数的本体。

没有用 Huang–Li 扭曲 EH，也未推出它。`gaps.json` 的 `packet-deep-*` 另带 \(K>1/2\) 掩码及 \(Q^2\) 窗，不能当作整个 \(M\)。

## 2．原版 U 在整个宽弧上都能过关

[Green 定理 2.1，归于 Bourgain](https://arxiv.org/pdf/math/0302311) 取模 1 并还原权，对每个固定 \(p>2\)，

\[
 \left\|\sum_{k\le n}a_kw(k)e(k\alpha)\right\|_p
 \ll_p n^{1/2-1/p}
 \left(\sum |a_k|^2w(k)\right)^{1/2}.
\]

所以 \(0\le a_k\le2\) 一律给 \(O_p(n^{1-1/p})\)，包括 \(a=2\,1_U\)。这里完全不需要随机性。

### 新推导：宽弧整体逼近

令 \(F\) 为上述加权和，\(\Delta=F-S\)。只要求 \(a-1\) 在素数上的所有区间、模、余类计数差为 \(O(B)\)，其中

\[
 B=n^{1/4}L^{-1/8}.
\]

这由 `RedTeamALiouvilleFamilyShadow` 对全素数集给出。分部求和后每个等差区间的差权和 \(\ll BL\)。于是

\[
 \boxed{\int_W|\Delta|^2
 \ll \frac{DH^2B^2L^2}{n}
 \ll n^{1/2}L^{23/4}.}
 \tag{1}
\]

**证明。** 取 \(\delta=H/(qn),\ h=1/(2\delta)\)。将系数在长度 \(h\) 的滑窗内求和，窗口 Fourier 变换在 \(|\beta|\le\delta\) 上模长 \(\gg h\)。由 Plancherel，

\[
\begin{aligned}
 &\sum_{a\bmod q}\int_{-\delta}^{\delta}
 |\Delta(a/q+\beta)|^2d\beta\\
 &\ll h^{-2}\int_{\mathbb R}\sum_{a\bmod q}
 \left|\sum_{x<k\le x+h}
 (a_k-1)w(k)e(ak/q)\right|^2dx.
\end{aligned}
\]

内层按剩余类正交至多 \(O(q^2B^2L^2)\)，\(x\) 支长 \(\le n+h\le2n\)。代入再求和即得 (1)，分母 1 按圆周两端合并。

用 Parseval 和 Cauchy，

\[
 |J_0(F;W)-J_0(S;W)|
 \ll n^{3/4}L^{27/8}=o(n).
\]

对原版 U，全圆系数为零，故

\[
 \boxed{\Re J_0(F;M)\le-c_0 n+o(n).}
\]

这补上了从小分母附近到整个宽弧的一步。U 同时满足素数限制估计、宽弧主项近似，并在深弧上违反所需下界。

## 3．加回相位后，信息在哪个尺度消失

原版 U 的总二次质量约翻倍。下面构造两个总二次质量彼此相差 \(o(n)\) 的对照，排除靠这个差别辨别它们的解释。

### 3.1 构造

只在

\[
 X=\{p<n/2:p,n-p\text{ 均为素数}\}
\]

上选符号 \(\epsilon_p\)。

两组在 \(p\) 端的乘数都取 \(1+\epsilon_p\)，在 \(n-p\) 端分别取 \(1\pm\epsilon_p\)，其余乘数为 1，中心 \(n/2\) 两组均删。记对应和为 \(T_\pm\)。

可同时做到

\[
\begin{split}
 \sup_{I,q,r}\left|
 \sum_{\substack{p\in X\cap I\\p\equiv r(q)}}\epsilon_p
 \right|&\ll B,\\
 \|T_\pm-S\|_\infty&\ll\sqrt n L^{3/2}.
\end{split}
\tag{2}
\]

第二式只约束**人为扰动**，不假设素数小弧 sup。反射保持等差区间，故 (1) 适用。

库内小模 \(\mu/\lambda\) 测试也保留，因为改动点的补数为素数，\(d^2\mid n-p\) 只容许 \(d=1\)，两种测试均为 \(-t\)，中心至多损失 1。

### 3.2 (2) 的证明细节

沿用 `RedTeamALiouvilleFamilyShadow.lean` 的 `prime_round_assembly`、`iterate_prime_rounds`，在每轮第 799 行调用的部分染色处加约束。

设剩 \(m>0\) 个变量。`RedTeamAGeometryProgressionShadow.lean` 的 `entropy_coloring` 用自然熵至多 \(m/5\)，只需总熵 \(<m\log(4/3)\)，即可得大小 \(>(3/2)^m\) 的同编码类，取两个相距至少 \(m/10\) 的子集作差。

在步长 \(n^{-3}\) 的网格上，把两端各自的 \((\log k/L)e(k\alpha)\) 实虚部分别按步长 \(n^{-2}\) 分层。正负部分写成至多 \(n^2\) 个阈值集合指示函数乘 \(n^{-2}\) 之和，逐项误差 \(\le n^{-2}\)。

新增 \(O(n^5)\) 个集合，非空者用容差 \(12\sqrt{mL}\)。由 `entropy_coloring_single_large` 每个编码熵

\[
 \le24e^{-144L/9},
\]

总增量 \(o(1)\)，原约束全保留。

每轮网格误差 \(O(L\sqrt{mL}+mL/n^2)\)，剩余数按 \(9/10\) 递减，求和并用导数平凡界 \(O(n^2L)\) 填网格即得 (2)。

这是对库内证明的扩充。

于是全圆有

\[
\begin{aligned}
 J_0(T_-)&=0,\\
 J_0(T_+)&=2R+O(BL^2+L^2),\\
 \|T_+\|_2^2-\|T_-\|_2^2&=O(BL^2).
\end{aligned}
\]

省略区域表示全圆。第二式的误差来自 \(\sum_X\epsilon_p\log p\log(n-p)\)，此权总变差 \(O(L^2)\)，第三式同理。

两组和素数的总能量仍可差 \(O(n)\)（当 \(R\asymp n\)），并未宣称与素数精确等能。

### 3.3 过渡公式

在 \(R\asymp n\) 的偶数上，对 \(0\le b\le1\) 一致有

\[
\boxed{
 J_b(T_\pm;M)-J_b(S;M)
 =\pm e^{-bL/2}R+
 O\!\left(n\frac{\log L}{\sqrt L}\right).
}
\tag{3}
\]

这样的 \(n\) 无穷多，无需预设哥德巴赫。取两素数在 \([Y/4,Y/2]\)，由素数定理总权 \(\gg Y^2\)，而 Green 取 \(p=4\) 与 Parseval 给

\[
 \sum_{Y/2\le n\le Y}R(n)^2\ll Y^3.
\]

去掉 \(R<cY\) 和 \(R>CY\) 两尾仍有正比例目标。

**证明。** 令 \(d=T_\pm-S\)，则 \(\|d\|_2^2\ll n\)，因较小端 \(p<\sqrt n\) 至多耗 \(O(\sqrt n L^2)\)，余下两端对数可比。

令 \(A=\max(|S|,|T_\pm|)\)，\(f_b(z)=z^2(|z|/n)^b\)。取出较大模的因子，用

\[
 u^2(1-u^b)\ll b(1-u),\qquad 0\le u\le1,
\]

得

\[
 f_b(T_\pm)-f_b(S)
 =(A/n)^b[T_\pm^2-S^2+O(bA|d|)].
\]

在 \(\sqrt n L^{-5}\le A\le\sqrt n L^5\)，有

\[
 |(A/n)^b-e^{-bL/2}|+b(A/n)^b
 \ll(\log L)/L.
\]

乘 \(\int A|d|\ll n\sqrt L\) 即够。低端直接用 \(O(A^2)\)，高端由 (2) 得

\[
 \int_{A>\sqrt n L^5}A|d|
 \ll\frac{\|d\|_\infty\int A^2}{\sqrt n L^5}
 \ll nL^{-5/2}.
\]

保留相位积分，再用 (1) 即证。

对固定 \(0<b\le1\) 还有更强的

\[
\begin{aligned}
 \int |f_b(T_\pm)-f_b(S)|
 &\ll n^{-b}\|d\|_\infty\int A^{1+b}\\
 &\ll n^{1-b/2}L^{2+b/2}.
\end{aligned}
\tag{4}
\]

所以任意模长至多 1 的相位或掩码都适用。固定 \(b>1\) 用 \(A\ll n\) 归到 \(b=1\)。

### 3.4 改用深弧自身的尺度仍有损失

对任意固定 \(p=2+b>2\)，有

\[
 \int_M |S|^p\gg_p n^{p-1}D^{2-p}/L.
\]

确实，取 \(D<q\le4D\) 素数，\(1\le a<q\)，\(|\beta|\le1/(10n)\)。Farey 间距和 \(HD=o(n)\) 保证小窗互不交且在 \(M\)。由几何级数

\[
 \sum_{a=1}^{q-1}S(a/q+\beta)
 =-S(\beta)+q\log q\,e(q\beta),
\]

右边模长 \(\gg n\)，因为 \(\Re S(\beta)\gg n\)。对 \(a\) 用 Hölder，再积窗并求和约 \(D/L\) 个素分母即得。

于是 (2) 给出

\[
 \frac{\|d\|_{L^p(M)}}{\|S\|_{L^p(M)}}
 \ll_p n^{-(p-2)/(6p)}L^{3/2+1/p}.
\]

由

\[
 |f_b(T)-f_b(S)|\ll_p n^{-b}|d|A^{p-1}
\]

和 Hölder，带相位差除以 \(n^{-b}\int_M|S|^p\) 也至多为此量级。这里利用的恰是使 N8 上界不可能成立的大峰。

### 3.5 对插值的含义

只用 \(b\in[b_0,1]\) 的这些矩线性外推二次系数，若须同时对两组误差 \(o(n)\)，由 (4) 系数绝对值和至少

\[
 \gg n^{b_0/2}/L^{5/2}.
\]

反之 \(b=c/L\) 时差仍为线性量。

**必须重点检验的窗口是**

\[
\boxed{p-2\asymp1/\log n.}
\]

这限制了稳定外推，未排除带额外算术信息的估计或任意高精度解析延拓。

## 4．首检、阳性对照与淘汰

### 首检已做

`check.py` 用 PCG64 种子 \(1900+k\)，\(n=2^k\)，逐对独立取符号，检验全圆

\[
 \frac{J_b(S)-J_b(T_-)}{R}.
\]

这检验过渡机制，随机符号未认证 (2) 的等差条件。小规模下原宽弧参数会覆盖全圆，故不能作为深弧实验。

判据为 \(b=0\) 必为 1，固定 \(b=1\) 应趋零，\(b=c/L\) 应保留正比例。若细网格下端点错误或两种尺度均衰减到零，须重查。

8 倍网格结果如下。

| \(k\) | \(R/n\) | \(b=0\) | \(1/L\) | \(2/L\) | \(4/L\) | 1 |
|---:|---:|---:|---:|---:|---:|---:|
|16|1.3294|1|.6878|.4737|.2258|.01800|
|18|1.3017|1|.6813|.4647|.2169|.00932|
|20|1.3236|1|.6756|.4568|.2093|.00479|
|21|1.2978|1|.6730|.4533|.2060|.00340|

4 倍与 8 倍网格各项差 \(<2\cdot10^{-5}\)，只作稳定性检查。

\(T_-\) 直接计数均为零，\(J_0(T_+)/R\) 为 2.0025 至 2.0289。中间三列距极限 .6065、.3679、.1353 尚远。

### 阳性对照

对任一频率，\(T_\pm^3-S^3\) 的系数模由 (2) 和 Parseval 至多

\[
 O(n^{3/2}L^{5/2}).
\]

故在奇数 \(n-1\) 保留 [Vinogradov 定量三元主项，Tao 讲义定理 2](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)，去高次素数幂只损 \(O(n^{3/2}L^3)\)。

这解释了三元检验为何放过零配对组。

### 这个社区为什么至今没打下二元哥德巴赫

[Tao 的圆法分析](https://terrytao.wordpress.com/2012/05/20/heuristic-limitations-of-the-circle-method/) 所述的绝对值损失，在这里有 `DeepArcSecondMomentFloor` 的

\[
 \int_M|S|^2\gg nL.
\]

[BDG 定理 1.1](https://arxiv.org/pdf/1512.01565) 的 VMVT 平均覆盖多项式各系数，不能把高次参数直接固定为零。即使分成频率块，\(I\) 与 \(n-I\) 的乘积都投到同一频率。

对

\[
 C_m=\widehat{1_M S^2}(m),
\]

全体平方和等于深弧四次矩。`FrontierUncondDeepSecondMoment` 给 \([n,2n]\) 内平方和 \(\le n^{8/3+\eta}\)，只保证 \(|C_m|\ge\varepsilon n\) 的个数

\[
 \ll_\varepsilon n^{2/3+\eta},
\]

允许 \(m=n\) 异常。

本轮推导绕过了无相位绝对值估计带来的部分模糊性，定量定位了相位信息在 \(p\downarrow2\) 时重新出现的尺度。逐偶数反射相关的算术障碍依然存在。

## 5．自检 0–7

| 条目 | 检查结果 |
|---|---|
| 0．U 在哪一步失效 | U 通过限制界，所需下界在第 2 节反向失败。 |
| 1．假权 | 在素数支集上 \(1+\lambda\) 全灭，\(1-\lambda(k)\lambda(n-k)\) 在配对处全灭，通用上界均不能给出缺少的下界。 |
| 2．半素数 | 全程用真素数权，无半素数扣除。 |
| 3．相位及错误估计 | 保留相位，避开 N8 与虚假 sup。 |
| 4．指定偶数 | (3) 是逐点比较，未排除孤例。 |
| 5．单项到配对 | 没有从单项分布推出配对。 |
| 6．偷含结论 | 若直接要求近端带相位矩足够好，仍欠独立证明，未用谱假设。 |
| 7．终局交接 | 无显式阈值。 |

素数额外具有

\[
 w=\mu*\log-\mathbf1_{\{p^j:j\ge2\}}\Lambda
\]

的逐项恒等式，假权一般破坏它。这里没有把它转成对反射频率的相消，故不把近端矩重述列为钥匙。

## 6．覆盖说明与文件

**[已打开]**

- K19 简报、共同说明、入场表、《现状整理》、B/D 输出相关段落。
- 本地快照中上述 Lean 文件及 ROADMAP、gaps.json 的相关部分。未运行或构建快照。
- [Green，《Roth's theorem in the primes》](https://arxiv.org/pdf/math/0302311)，重点核对定理 2.1。
- [Bourgain–Demeter–Guth，VMVT 论文](https://arxiv.org/pdf/1512.01565)，重点核对定理 1.1。
- [Tao，圆法的启发式限制](https://terrytao.wordpress.com/2012/05/20/heuristic-limitations-of-the-circle-method/)及[三元圆法讲义](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)。
- [Alpöge 公告](https://alpo.ge/remark.pdf)及[MIT 核验页](https://math.mit.edu/~drew/grh/)。核对了 GRH 陈述，未自行重验内核。

**[只看到摘要]** 无据此援引的结论。

**[凭记忆，未核]** 素数定理等标准事实未另查原始论文。Bourgain、Vinogradov 原作未打开，分别据 Green 和 Tao。未打开 Huang–Li 原文。

### 创建的全部文件

均位于指定的 `钥匙工坊\ws\K19` 工作区。

| 文件 | 内容 |
|---|---|
| [结果.md](./结果.md) | 完整中文研究报告、推导、对照及覆盖说明 |
| [check.py](./check.py) | 可复现的配对符号与带相位矩 FFT 检验 |

**最终判断：** 不建议把固定 \(p>2\) 限制估计或 VMVT 高矩本身列入深攻钥匙。若后续从调和分析重新切入，应要求候选估计能在 \(p-2\asymp1/\log n\) 窗口区分真素数和上述零配对权，并明确给出产生这种区分的算术结构。