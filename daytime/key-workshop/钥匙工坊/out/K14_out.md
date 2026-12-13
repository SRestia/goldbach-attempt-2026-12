# K14｜深弧的锁孔在回到原频率

**结论。** 指定的三个未结 `packet-deep-*` 题只管一个稀疏共振集的无符号能量。它们不构成 hDeep 的等价分解。任何入场表 U 必破坏两条带符号预算中的至少一条。下文构造同一个 U，保留二次幂移频及共振能量到 \(o(n)\)，把真权与影子的线性量级差异定位在 defect。

交一把候选钥匙。数值首测通过，关键逐点估计未证，尚未证明哥德巴赫猜想。

## 1　按冻结声明还原两条链

以下 \(\log\) 为自然对数，统一在 \([0,1]\) 积分。记 \(e(t)=e^{2\pi it}\)，\(S_v=\sum_{k\le n}v(k)e(k\alpha)\)，\(w=1_{\mathbb P}\log\)，\(S=S_w\)。

令 \(A(D,H)\) 为所有 \(1\le q\le D,\ 0\le a\le q,\ (a,q)=1\) 的中心 \(a/q\)、半径 \(H/(qn)\) 的弧之并。设

\[
\begin{aligned}
Q&=\lfloor\log_2(n+2)\rfloor^2,\\
R_1&=\lfloor n^{1/3}\rfloor,\quad H=256R_1Q,\\
A&=A(Q,Q),\quad V=A(R_1,H),\quad D=V^c.
\end{aligned}
\]

### 1.1 GRH 链

按入场表采用 2026-11 Alpöge + Claude 版本为给定输入。核对 `FrontierGrhMediumZones:2759` 与 `FrontierGrhMinorFloor`，均为所有非零自然数模、所有 Dirichlet 特征满足

\[
0<\Re s<1,\quad L(s,\chi)=0
\quad\Longrightarrow\quad \Re s=1/2.
\]

以 \(A(R_1,Q)\) 切开 \(V\setminus A\)，已验的是中核与裙边**合计**实部 \(\ge-o(n)\)。仍缺

\[
\boxed{\mathrm{hDeep}\qquad
\Re\int_D S^2e(-n\alpha)\ge-\epsilon n}
\]

对任意 \(\epsilon>0\) 和一切充分大偶数成立。

`FrontierGrhDeepEquivalence` 给单向合成，`FrontierGrhGoldbachTransfer` 接充分大本体。`arc-minor-saving`、`bulk-signed-floor` 停领未证。

### 1.2 固定预算链

取 \(b(k)=w(k)1_{k^3>n}\)，\(F=|S_b|^2\)，定义

\[
\begin{aligned}
J(v)&=\Re\int_{A^c}vS_b^2e(-n\alpha),\\
L&=\max(1,\lfloor\log_2 n/2\rfloor),\\
K&=L^{-1}\sum_{i=1}^L\cos(2\pi 2^i\alpha).
\end{aligned}
\]

主弧 \(\ge n/144\)、含低段项 \(o(n)\)、分割与合成均已验。目标 `bulk-fixed-288` 未结，分配栏空。

充分条件是

\[
J(1)=\underbrace{J(K)}_{\rm packet}
+\underbrace{J(1-K)}_{\rm defect},
\]

\[
J(K),\ J(1-K)\quad\text{各}\ge-n/576.
\]

两项均在做。

前者冻结 \(n,b,A\)，只平均 \(n\pm2^i\) 的系数。后者取

\[
\tau=[2304(1+\log^2n)]^{-1},
\]

已验

\[
|J(\min(1-K,\tau))|\le n/1152.
\]

剩 `bulk-off-coherence` 要求

\[
J((1-K-\tau)_+)\ge-n/1152.
\]

固定预算足够推出线性表示质量，不能倒推任意 \(\epsilon\) 的 hDeep。

### 1.3 削峰支线与三个深弧子节点

令

\[
B=A^c\cap\{K>1/2\},\quad
W=A(Q^2,Q^2),\quad G=B\setminus W.
\]

已验

\[
J(K)\ge J(\min(K,1/2))-\tfrac12\int_B F.
\]

右边两项分别需削峰下界 \(-n/1152\) 与能量上界 \(n/576\)，均在做。

注意 \(G\) 可伸入 GRH 链的中弧，也漏掉 \(D\) 中 \(K\le1/2\) 的部分。

**有理窗口。** \(B\cap W\) 按是否落入奇分母

\[
q\mid2^i-1,\quad
1\le i\le(\lfloor\log_2 Q\rfloor+1)^2
\]

的窗口分两块，各 \(\le n/2304\) 已验。

写 \(\ell=1+\log n,\ T=n\ell^4\)。\(G\) 上 \(F\le T\) 的能量 \(o(n)\) 已验。

**三个未结节点。** 令

\[
y_j=2^jT,\qquad
E_j=G\cap\{y_j<F\le2y_j\}.
\]

| 节点 | 精确要求 | 状态 |
|---|---|---|
| `packet-deep-spike-energy` | \(\int_{G\cap\{F>T\}}F\le n/2304\) | 在做 |
| `packet-deep-weak-levels` | 所有 \(j\ge0\)，\(y_j|E_j|\le n/(10^5\ell^2)\) | 在做 |
| `packet-deep-late-levels` | 只对 \(\lfloor L/16\rfloor\le j<\lfloor\log_2n\rfloor+3\) 要求同一面积界 | 在做 |
| `packet-deep-moderate-values` | \(\int_{G\cap\{F\le T\}}F=o(n)\) | 已验 |
| `packet-resonant-low-peaks` | \(\int_{B\cap\{F\le2^{\lfloor L/16\rfloor}T\}}F=o(n)\) | 已验 |
| `packet-spikes-from-late-levels` | late 推出 spike | 条件桥已验 |

已验 \(|B|\le e^{-L/8}\)，故低层总成本

\[
\le2^{\lfloor L/16\rfloor}Te^{-L/8}
=o(n/\ell^2),
\]

顶外为空。因此渐近上有

\[
\boxed{\mathrm{weak}\iff\mathrm{late}
\Longrightarrow\mathrm{spike}.}
\]

最后一步由 \(\int_{E_j}F\le2y_j|E_j|\) 求和得到。

**spike 是三题中要求最弱的一项。** 没有反向单层预算保证。

还可直接攻 \(\int_B F\)，或改用 \(\int_B|S_\Lambda|^2\le n/640\)，或估 \(h>L^2\) 的自相关相对 \(30\,1_{(k,30)=1}/8\) 的超额，以 \(2\int_B\cos(2\pi h\alpha)\) 加权求和 \(\le n/1152\)。后两项在做，转接已验，三路任选。

按 12-12 本地 CSV，变更集 65 题中 54 题正向验收（含条件桥），10 题 working，1 题未分配。上列恰列全 11 处未结。11-27《拆分4》附录的租约已过时。

沿分层路线真正需同时突破的是 **spike、削峰带符号下界、超阈值修正**。直接攻两项 \(J\) 可绕过分层。

---

## 2　U 到底改了哪一项

### 2.1 对每个入场表 U 成立的结论

取 \(E\) 为全体至 \(n\) 的素数，\(u=2w1_U\)。

由 `RedTeamALiouvilleFamilyShadow:1711` 的区间同余误差，分余类再分部求和，在 \(a/q+\beta\in V\) 的相应弧上有

\[
\begin{aligned}
|S_u-S|
&\ll n^{1/4}\log n\ q(1+n|\beta|)\\
&\ll n^{7/12+o(1)}.
\end{aligned}
\]

而 \(|V|\ll HR_1/n\)，故差的平方积分

\[
\int_V|S_u-S|^2\ll n^{5/6+o(1)}.
\]

Cauchy 与 Parseval 给 \(V\) 任意子域、任意模长至多 1 的乘子上平方谱积分差 \(o(n)\)。

全圆原系数为零，因此

\[
\boxed{
\Re\int_D S_u^2e(-n\alpha)
\le-n/144+o(n)
}
\]

以及

\[
J_u(K)+J_u(1-K)\le-n/144+o(n).
\]

这里 \(J_u\) 同样删低段。

至少一项 \(\le-n/288+o(n)\)。仅凭零配对，不能指定每个 U 都坏在同一项。

### 2.2 更强的存在结论

**本次手推，未机检。** 可以让入场表 U 同时满足

\[
\|S_u-S\|_\infty\ll\sqrt n\log^2n,
\]

\[
(u*u-w*w)(n\pm2^i)
=O(\sqrt n\log^3n)\qquad(1\le i\le L),
\]

星号在此为加法卷积，权延零。

`RedTeamALinnikShiftShadow:752` 单独给类似结论。合并两种影子需要额外论证。

**第一步，三类反射轨道。**

按 `RedTeamALiouvilleFamilyShadow:1114` 的反射轨道选代表，双素轨道两端符号相反，单点自由，中点删除。按

\[
|p-n/2|\pmod3
\]

分三类。

和为 \(n\pm2^i\) 的异侧两点，距离中点之差的绝对值为 \(2^i\)，必异类。同侧只有 \(O(\sqrt n)\) 对，可直接付费。

**第二步，把移频配对变成着色时的线性约束。**

三类依次着色。异类乘积展开成常数、两端线性项和交叉项。到后一类时前一类已固定，交叉项成为线性测试。

每个移频每代表只涉常数条边，系数 \(O(\log^2n)\)。另加步长 \(n^{-3}\) 网格上 Fourier 实虚部测试，系数 \(O(\log n)\)。

**第三步，核对新增误差预算。**

这些测试可加入原逐轮部分着色。系数除以上界后按正负阈值集合积分，每行至多 \(O(n)\) 个集合。

`RedTeamAGeometryProgressionShadow:22–32,704` 的熵引理取 \(K_0=24\)，原 `round_assembly_main_ext` 的预算用 \(2K_0\) 配置，按 \(K_0\) 计只花 \(|X|/10\)。

余下每个非空新增集合给容差

\[
20\sqrt{|X|\log n},
\]

代价至多 \(24n^{-400/9}\)，多项式个集合仍装得下。每轮未染集 \(X\) 缩至至多九成，平方根可求和。

三个子集沿用原 AP 与 \(\mu/\lambda\) 测试，常数至多乘三。网格外用导数 \(O(n^2\log n)\) 补齐。

**结果。** 此 U 有

\[
J_u(K)=J(K)+o(n),
\]

且在 \(B\) 任意子集上能量差 \(o(n/\log^A n)\) 对任意固定 \(A\) 成立，因为掩码面积按幂衰减。削峰项也只差 \(o(n)\)。这不保证跨硬阈值逐层不变。

若真 packet 守约，影子 defect 至多

\[
-n/192+o(n),
\]

截去小项仍必击穿 off-coherence。即使不知道 packet 是否成立，也有

\[
\boxed{
J_u(1-K)-J(1-K)=-(w*w)(n)+o(n).
}
\]

这正是移频回原点时丢失的量。

### 2.3 密度一的无条件定位（采用题定 GRH）

还可以去掉“若真 packet 守约”的条件，得到密度一结论。

第 3 节第 5 步取 \(N=3X\)，Bessel 同样给深弧系数平方和 \(\le N^{5/2+o(1)}\)。

故除 \(O(X^{1/2+o(1)})\) 个 \(n\in[X,2X]\) 外，全部 \(m=n\pm2^i\) 的全圆系数为

\[
(m+1)\mathfrak S(m)+o(X).
\]

取阈值 \(X/\log X\)，平移并集仅对数损失。冻结到 \(n,b\) 只损 \(O(\sqrt X\log^2 X)\)。

窄主弧用同一模型，归一化截断误差至多

\[
O\left(\sum_q
\frac{|c_q(m)|}{\varphi(q)^2}
\min(1,q/Q)\right)+o(1).
\]

对每个固定移位，\((q,m)\le\sum_{d\mid q,d\mid m}d\) 在该区间均值 \(\ll\tau_{\rm div}(q)\)，因为只需 \(d\le3X\)。故误差均值 \(\ll Q^{-1+o(1)}+o(1)\)。

再平均移位得几乎所有偶数 \(J(K)=o(n)\)，上述 U 的 defect 因而必破。

这个论证仍允许孤立例外。

---

## 3　唯一候选钥匙

**一句话钥匙。** 用宽的偶移三角平均先拿掉容易的部分，对回原点的修正按 Möbius 除数分层，只测层间差，用一段独立可控的低层恢复总量。

### 3.1 五项

**① 打哪个缺口**

另选移频核，直接在 \(D\) 做。下述估计推出双侧 \(o(n)\)，从而 hDeep，未推出 Huang–Li 扭曲 EH。

**② 奇偶性信息从哪来**

记 \(*_D\) 为 Dirichlet 卷积，

\[
g_v=\mu*_D v,\qquad
g_\Lambda(d)=-\mu(d)\log d.
\]

取 \(M=\lfloor n^{3/5}\rfloor,\ R=\lfloor n^{1/4}\rfloor\)，定义

\[
P=\left|M^{-1}\sum_{h=0}^{M-1}e(2h\alpha)\right|^2,
\]

\[
C_v(s)=\Re\int_D(1-P)S_v e(-s\alpha).
\]

把 \((R,n]\) 切成 \(J_0\) 个

\[
I_j=(2^jR,2^{j+1}R]\cap(R,n].
\]

定义

\[
T_j(v)=\sum_{d\in I_j}g_v(d)
\sum_{1\le k\le n/d}C_v(n-kd),
\]

\[
Z_v^2=n^{-2}\sum_{i<j}(T_i-T_j)^2.
\]

新猜测为

\[
\boxed{Z_\Lambda=o(1)\quad\text{逐偶数成立}.}
\]

每个测试只比较两段带 \(-\mu\log\) 的反射等差和，公共方向已投掉。最难的是长除数、短商，尤其 \(k=1\)。

**③ 在 U 和假权上哪一步失效**

第 4 步对 \(v=u+\Lambda-w\) 必假。对所有入场表 U 都有

\[
\liminf Z_v\ge\frac1{144\sqrt{15}},
\]

证明见下。

第 1 步的算术校验

\[
|g_v(p)+\log p|<\tfrac12\log p
\]

对 \(1+\lambda\) 在大素数上失败，因为 \(g_v(p)=-2\)。乘在素数权上则为零。

对乘上 \(1-\lambda(m)\lambda(n-m)\) 的素数权，\(p<n\) 处权为零或双倍，同样失败。零权自身的 \(Z\) 恰为零。

**④ 阳性对照**

冻结上限 \(N\)，仅把目标相位移到 \(m\in[N/2,N]\)。第 5 步的 Bessel 检查可恢复 GRH 平方根例外集指数，也可检验层差。

**⑤ 首个可检验目标**

比较原得分

\[
Y_v=\frac{\sqrt{J_0\sum T_j^2}}n
\]

和剔除共同方向后的 \(Z_v\)。

每档反射组中位数须高于真权、独立抽半两组，最大档至少为较大者两倍，否则放弃该数值筛选。先为 \(Y\) 定标准，再对 \(Z\) 复核。

### 3.2 论证骨架

**第 1 步　[已知]**

`FrontierDeepMangoldtSwap` 允许换 \(\Lambda\)。真素数幂中指数至少二的部分平方和 \(O(\sqrt n\log^3 n)\)。

由 \(1*_D\Lambda=\log\) 及 Möbius 反演得上述 \(g_\Lambda\)，且 \(v=1*_Dg_v\)。

**第 2 步　[已知＋推导]**

快照 `FrontierDeepThreeQuartersSaving:54` 已经用 `Main` 的右半平面非零输入给出 \(D\) 上 \(n^{3/4+o(1)}\)，优于底稿的 \(5/6\)。

因 \(\int P=1/M\)，真权平均项绝对值

\[
\le n^{9/10+o(1)}.
\]

对 U，在 \(\|2\alpha\|\le n^{-11/20}\) 用模 2 分部求和，谱差 \(O(n^{7/10+o(1)})\)。外面 \(P\ll n^{-1/10}\)，用 Parseval。

故两者都只剩修正。

**第 3 步　[新，手推]**

任取 \(d\le Y\le n^{3/10}\) 的子集，令

\[
B_Y=\sum_dg_v(d)\sum_{k\le n/d}e(kd\alpha).
\]

两种权均有

\[
|g_v(d)|\le\sum_{a\mid d}2\Lambda(a)=2\log d.
\]

几何和按最近的 \(a/d\) 约分到 \(b/q\)，每中心上界

\[
\ll\frac{\log^2 n}{q\|\alpha-b/q\|}.
\]

在 \(D\) 距离至少 \(H/(qn)\)，故

\[
\boxed{
\int_D|B_Y|^2\ll
\log^{O(1)}n\,(nY/H+Y^2).
}
\]

对角逐中心积分再求和。异中心间距 \(\Delta\) 的核乘积积分 \(\ll\log n/\Delta\)，中心分离 \(\ge Y^{-2}\)，每行倒距和 \(\ll Y^2\log n\)，系数平方和

\[
\sum_{q\le Y}\frac{\varphi(q)}{q^2}\ll\log n.
\]

故低段及完全落入该范围的每层均为

\[
O(n^{1-1/60+o(1)}).
\]

**第 4 步　[猜测，最脆弱]**

证明上述层差平方和 \(o(n^2)\)。

令 \(\bar T\) 为层均值，则

\[
n^2Z^2=J_0\sum_j(T_j-\bar T)^2.
\]

第 3 步覆盖比例趋于 \(1/15\) 的层，故

\[
Z_v\ge
(1/\sqrt{15}-o(1))
\frac{|\sum T_j|}{n}-o(1).
\]

总和与深弧系数只差 \(o(n)\)，这同时证明 U 失效及真权猜测足够。

反向仅知道总和小不能控制层差。

**第 5 步　[已知＋推导]**

冻结 \(N\) 后 Bessel 与第 2 步给

\[
\sum_m\sum_j|T_j(m)|^2
\le N^{5/2+o(1)},
\]

因各层除数权逐点 \(\le\log N\)。所以固定正阈值的 \(Z\) 超标数 \(\ll N^{1/2+o(1)}\)。

宽弧模型由 `FrontierGrhMediumZones:8919–8972` 每分母平方误差 \(\ll H^2\log^4N/q\)，相加再 Cauchy 得系数误差 \(o(N)\)。

模型

\[
\frac{\mu(q)}{\varphi(q)}
\sum_{k=0}^Ne(k\beta)
\]

平方取系数给 \((m+1)\mathfrak S(m)+o(N)\)，其中

\[
\mathfrak S(m)=
\sum_q\frac{\mu^2(q)c_q(m)}{\varphi(q)^2},
\]

\(c_q\) 为 Ramanujan 和。

截弧及尾项误差除以 \(N\) 后

\[
\ll N^{o(1)}(H^{-1}+R_1^{-1}),
\]

由几何和尾和 \(|c_q(m)|\le(q,m)\) 求和即得。偶数 Euler 积一致为正，去素数幂后得到平方根例外集对照。

### 3.3 离靶子多远

单点 Cauchy 仅给层差平方和 \(n^{2+o(1)}\)，要省到 \(o(n^2)\)。

等价地，对所有实数列

\[
\sum_j a_j=0,\qquad \sum_j a_j^2=1,
\]

需一致证明

\[
\left|\sum_j a_jT_j\right|
=o(n/\sqrt{J_0}).
\]

这是维数仅约 \(\tfrac34\log_2n\) 的测试族，不能把 \(a_j\) 放宽到每个除数各自选符号。

冻结均方允许约 \(\sqrt N\) 个坏点。没有从均方到指定点的证明。

### 3.4 自检 0–6

0. 每个 U 在第 4 步都有正的下极限，无法趋零。
1. 第 1 步的素数处反演值排除三种假权，第 4 步另有 U 的独立反证。
2. \(\Lambda\) 不含不同素因子的半素数，平方已按素数幂单独扣除。
3. \(C_v(n-kd)\) 保留目标相位，未用虚假四次矩或平方根 sup。
4. 第 4 步必须逐偶数，目前只过平均对照。
5. 全部整数 \(d\) 分层，不从光滑模外推，不把单项当配对。
6. 层差消去公共方向，靠独立低层估计恢复总和。条件强于单侧目标，未用 R、S。

终局阈值尚未显式化，不能接 \(4\cdot10^{18}+32768\)。

### 3.5 首测已做

`check_packet.py` 在

\[
n=2^e+\{0,2,14\},\qquad e=16,18,20
\]

上计算。

这些尺度原宽弧覆盖全圆，故**只在实验中**改用 \(H=R_1\)，其余参数不变。用 Ramanujan 和及 sinc 算掩码 Fourier 系数，再卷积三角核和权。

反射组按轨道独立抛币选一侧、删中点，独立组逐素数抽半，保留者加倍。两组均保留真高次素数幂，种子 \(14000+n\)。反射组不保证 Lean 的 AP 误差。

| \(e\) | 真 \(\Lambda\) | 反射 | 独立 |
|---|---:|---:|---:|
| 16 | 0.390 / 0.387 | 6.207 / 5.565 | 0.962 / 0.961 |
| 18 | 0.289 / 0.288 | 4.674 / 3.922 | 0.576 / 0.576 |
| 20 | 0.206 / 0.204 | 6.020 / 5.420 | 0.400 / 0.383 |

表内为 \(Y/Z\) 各自中位数。

**两项通过。** 27 次归一化重组误差均小于 \(1.4\cdot10^{-14}\)。

最大档去除公共方向后，反射组得分约为真权的 26.6 倍、独立组的 14.1 倍。独立组也较低，说明只检出反射共谋，未验证素数专属机制或原弧渐近式。

---

## 4　不能走的路与覆盖

### 4.1 深弧四次矩的精确禁区

`DeepFourthMomentRefutation:883,941` 用 \(R_1<q\le4R_1\) 的素分母分离条带，得到

\[
\int_D|S|^4\ge\frac{n^{9/4}}{41943040}.
\]

取 \(\eta=1/8\) 反驳全称题，路线图的 \(1/6\) 是建议。

更强的 `DenominatorCutoffFourthMomentFloor` 在

\[
1\le r\le\sqrt n/32,\qquad0\le h\le\sqrt n
\]

给出

\[
\int_{A(r,h)^c}|S|^4
\ge\frac{n^3}{12582912r^2}.
\]

代入 \(R_1,H\) 得

\[
\boxed{\int_D|S|^4\gg n^{7/3}.}
\]

因此排除**所有 \(\eta<1/3\)** 的 \(O(n^{2+\eta})\) 上界。端点未由此排除，也不能移植到稀疏掩码 \(G\)。

### 4.2 另一份被冻结题面反驳的四次矩

`li-liu-deep-fourth-moment` 在 CSV 标反驳。

冻结式写 \(a<q\) 且用实线距离，漏了 1 端。故

\[
[1-1/(10X),1]
\]

留在补集，平台窗及素数定理给振幅 \(\gg X\)，四次矩 \(\gg X^3\)。

这是对冻结式的独立核查，不评价原论文。

### 4.3 这个社区为什么仍未打下本体

`DeepArcSecondMomentFloor` 已验

\[
\int_D|S|^2\gg n\log n.
\]

这解释为何绝对值预算过大。四次矩下界又排除了依靠拟最优四次矩直接压低深弧能量的路线。

更关键的是，U 可以保留移频信息和无符号共振能量，却把原频率完全清零。即使三个 spike 子节点全部验收，仍需解决逐偶数的带符号修正。

上述钥匙能去掉移频平均和一部分低层，没解开短商反射相关。

### 4.4 覆盖说明

**[已打开]**

- 本地任务书、共同说明、入场表、现状整理、主站节点 CSV。
- 快照 `ROADMAP.md`、`gaps.json`、`fixed-budget-binary-packet.json`、`哥德巴赫任务拆分4.md` 相关段。
- 上述 Lean 声明和关键证明段，包括 BulkBinary、Packet 的分层与接桥、FrontierGrh、GrhGoldbachExceptionDensity、RedTeamA 三份影子文件及两份四次矩下界。
- Li–Liu 深弧四次矩冻结 JSON。

**[只看到摘要]** 无单独引用。

**[凭记忆，未核]** 素数定理等标准事实未另查原典。

未打开外部 GRH 证明、Li–Liu 论文、线上 PR 或实时站点，未独立审计外部证明。状态按本地快照，未运行或构建快照中的代码。

## 5　创建文件清单

全部位于指定工作区 `G:\Projects\Ai For Math - Claude\work\goldbach-l6\钥匙工坊\ws\K14`。

| 文件 | 内容 |
|---|---|
| `结果.md` | 完整中文研究报告、推导、候选钥匙及自检 |
| `check_packet.py` | 可复现的三组数值对照与 Fourier 掩码计算 |

共创建两个文件。

**最终判断：优先继续攻 `bulk-off-coherence` 所代表的回原频率问题。** 三个深弧能量节点中，spike 最值得作为辅助任务推进。真正决定能否突破奇偶性的是指定偶数处的带符号层间相关。