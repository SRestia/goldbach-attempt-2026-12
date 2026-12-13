# K25｜短窗均方与差分和的相位

**结论。** 留一把待证候选。可以证明，库内每个素数影子 U 都在原深弧上留下线性负系数。对真素数，下面把逐点问题压到一个不含指定目标频率的四重相关估计，按绝对值预算差三个对数因子再加一点节省。

**这个估计尚未证明，二元哥德巴赫仍未解决。** 首轮数值检验通过。

## 一句话钥匙

减去截断的 Ramanujan 主项，把短窗均方写成各个间距上指数和的**复平方**之和，检验远离零位移时这些平方在方向上能否相消。

## 一、五项

### 1．缺口与方向

按入场表采用 Alpöge–Claude 版 Dirichlet GRH 为输入。所用表述与 `FrontierGrhMediumZones.lean` 第 2759 行 `GRH` 一致，即所有 \(q\ge1\)、所有模 \(q\) 的 Dirichlet 特征 \(\chi\)，若

\[
0<\Re s<1,\quad L(s,\chi)=0,
\]

则 \(\Re s=1/2\)。未独立审核外部证明。

固定截断 \(X\)，令

\[
L=\log X,\quad D=\lfloor X^{1/3}\rfloor,\quad
B=256D\lfloor\log_2(X+2)\rfloor^2.
\]

圆周上 \(q\le D\) 的既约 \(a/q\) 两侧 \(B/(qX)\) 之并为 \(W\)，补集为 \(\mathcal D\)。

写 \(e(t)=e^{2\pi it}\)，\(\widehat f(m)=\int f(\alpha)e(-m\alpha)d\alpha\)。令 \(w_p=\log p\)，其余为零，\(S=\sum_{j=0}^X w_je(j\alpha)\)。

对 \(X/2\le m\le X\) 有精确式

\[
\begin{aligned}
E(m)&=R(m)-m\mathfrak S(m)\\
&=d_m+\widehat{1_WS^2}(m)-m\mathfrak S(m),\\
d_m&=\widehat{1_{\mathcal D}S^2}(m).
\end{aligned}
\]

后两项之差为 \(o(X)\)，见下。取 \(X=m=n\) 才是原靶。

令

\[
M=\int_{\mathcal D}|S|^2,\qquad
\rho_m=\frac{\Re d_m}{M}.
\]

由 `DeepArcSecondMomentFloor` 和 Parseval，\(M\asymp XL\)。

故 hDeep 等价于偶数对角上

\[
\boxed{L(-\rho_X)_+\longrightarrow0.}
\]

仅知 \(\rho_X\to0\) 不够。

下述 (K) 加 GRH 推出双侧 \(d_X=o(X)\)，经 `FrontierGrhGoldbachTransfer` 到充分大偶数，不经 Huang–Li。

### 2．奇偶性信息从哪里来

令 \(c_q\) 为 Ramanujan 和，定义

\[
P_j=\sum_{q\le D}\frac{\mu(q)c_q(j)}{\varphi(q)},
\qquad g_j=w_j-P_j,
\]

\[
G(\alpha)=\sum_{j=0}^Xg_je(j\alpha).
\]

区间外 \(g=0\)。算术输入是 \(j\ge1\) 时

\[
w_j=\sum_{d\mid j}\mu(d)\log(j/d)
-\sum_{\substack{p^k=j\\k\ge2}}\log p.
\]

要利用这个带符号除数和在**两个相距 \(r\) 的位置**形成的

\[
A_r(t)=\sum_jg_jg_{j+r}e((j+r/2)t),
\qquad A_{-r}=A_r.
\]

设 \(H=\lceil L\rceil\)，\(K_H(t)=H(1-H|t|)_+\)，取圆周代表元。候选为

\[
\boxed{
\begin{aligned}
T_X={1\over X^2}
\int_{X^{-3/4}\le |t|\le1/H}
K_H(t)
\left|\sum_{|r|>H}A_r(t)^2\right|dt
=o(1).
\end{aligned}
}
\tag{K}
\]

所求是按 \(|A_r|^2\) 加权的二倍相角相消。

真权恒等式给出了算术来源，尚无从它到 (K) 的证明。

### 3．阴性对照

库内 U 在第 4 步必违反 (K)，第 5 步证明。

对假权先做上述真素数提取。若以 \(a(j)w_j\) 替换真权，第 1 步所用的素数恒等式要求

\[
\sum_{p\le X}|a(p)-1|\log p=o(X).
\]

取

\[
a=1+\lambda,\quad
1-\lambda(j)\lambda(X-j),\quad
2\,1_U,
\]

左侧均为 \(\vartheta(X)\)，因在素数上乘子只取 0 或 2（偶 \(X>2\)）。

反射权抹掉所有反射素数对。

对 \(1+\lambda\) 还有直接的解析反检。提取后 \(S'=0\)，第 1 步

\[
\|1_WS'-J\|_2^2\gg X
\]

只看零点附近 \(1/(10X)\) 即得，违反 \(O(B^2L^5)\)。

这里未声称裸 \(1+\lambda\) 在合数上的自卷积为零。

### 4．阳性对照

第 2 步重得 GRH 下

\[
\ll_\eta X^{1/2+\eta}
\]

个例外。每个二倍区间只用一套弧和一个截断，避免对移动的 \(S_m\) 误用 Bessel。

### 5．首个可检验目标

每个偶数重新生成零配对半样本和独立半样本，测 \(\rho_n,d_n/n,T_n\)。

预定通过条件为：

- 素数全部 \(d_n/n>-0.35\)。
- 零配对组全部 \(d_n/n<-0.75\)。
- 素数 \(T\) 中位数逐档下降且低于零配对组。

越线或不分离就退回检查模型。若沿无穷子列 \(T\) 有正下界，直接淘汰 (K)。

## 二、论证骨架

### 第 1 步 [已知输入，本文推导] 主项搬移

写 \(V=\sum_{j=0}^Xe(j\alpha)\)，\(J\) 在各宽弧上为

\[
\frac{\mu(q)}{\varphi(q)}V(\alpha-a/q),
\]

弧外为零。充分大时弧互离。

由 `FrontierGrhMediumZones.lean` 第 8964 行 `per_denominator_energy` 对 \(q\) 求和，

\[
\|1_WS-J\|_2^2\ll B^2L^5.
\]

又记 \(P(\alpha)=\sum_{j=0}^X P_je(j\alpha)\)，即把各份 \(J\) 延到全圆再求和。则

\[
\begin{aligned}
\|P-J\|_2^2
&\ll \frac XB\sum_{q\le D}\frac q{\varphi(q)}
+D^2L^3\\
&\ll X/L^2.
\end{aligned}
\]

单峰尾积分用

\[
|V(u)|\ll\min(X+1,\|u\|^{-1}).
\]

两中心距 \(s\) 时绝对交叉积分 \(\ll L/s\)，因至少一个距离 \(\ge s/2\)。中心间隔 \(\ge D^{-2}\)，逐行求和并用 \(2|ab|\le a^2+b^2\) 及 \(\sum_{q\le D}1/\varphi(q)\ll L\) 即得。

这里 \(\sum_{q\le D}q/\varphi(q)\ll D\) 由

\[
q/\varphi(q)=\sum_{d\mid q}\mu^2(d)/\varphi(d)
\]

得到。

故 Cauchy 给

\[
\boxed{\|G^2-1_{\mathcal D}S^2\|_1
\ll X/\sqrt L.}
\]

同理宽弧平方可换为 \(J^2\)，再逐峰补尾，得

\[
\widehat{1_WS^2}(m)
=(m+1)\mathfrak S(m)+O(X/L^2),
\]

\[
\mathfrak S(m)=
\sum_{q\ge1}\frac{\mu^2(q)c_q(m)}{\varphi(q)^2}.
\]

补尾只加各峰自身的平方，费用 \(\ll XD/B\)。

级数尾由 \(|c_q(m)|\le(q,m)\) 按 \(d\mid m\) 分组得 \(\ll D^{-1}X^{o(1)}\)。

偶数时 Euler 乘积给

\[
\mathfrak S(m)\ge
2\prod_{p>2}(1-(p-1)^{-2})>0.
\]

### 第 2 步 [已知＋推导] 均方能做多少

快照 `FrontierDeepThreeQuartersSaving.lean` 的 `deepSaving_of_halfPlane` 配合库内 GRH 和 \(\Re s\ge1\) 非消失（主特征极点除外），给出深弧

\[
\sup|S|\le X^{3/4+o(1)},
\]

强于简报给出的 \(5/6\)。

因此

\[
\sum_{m\in\mathbb Z}|d_m|^2
\le\sup_{\mathcal D}|S|^2 M
\le X^{5/2+o(1)}.
\]

无表示偶数各耗 \(\gg X^2\)，分段相加即得阳性对照。

任一长 \(h\) 的窗内，这只保证均方根

\[
\le X^{5/4+o(1)}/\sqrt h.
\]

即使 \(h>X^{1/2+\delta}\)，仍可漏一个点。

### 第 3 步 [本文恒等式] 短窗到方向

记 \(b_m=\widehat{G^2}(m)\)。

把两对和相等的下标写为 \((j+r,k),(j,k+r)\)，得

\[
C(t)=\sum_r A_r(t)^2
=\sum_m |b_m|^2e(mt).
\]

从而

\[
\begin{aligned}
&\int K_H(t)C(t)e(-nt)dt\\
&=\sum_m |b_m|^2
\operatorname{sinc}^2((m-n)/H)\\
&\ge |b_n|^2,
\end{aligned}
\]

其中 \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\)。

这控制宽 \(H\) 的局部平方**和**，没有除以窗长。

### 第 4 步 [本文扣除＋新，需证] 排除小间距与中心位移

\(j>0\) 时由除数界 \(g_j\ll X^{o(1)}\)，\(g_0=O(D)\)。

故

\[
\sum_j|g_j|^4\ll X^{4/3+o(1)}.
\]

Parseval 给 \(|r|\le H\) 的总费用

\[
\ll H^2X^{4/3+o(1)}.
\]

宽弧上由 `twisted_prime_interval`、特征正交和分部求和，

\[
S-J\ll\sqrt{Xq}(1+B/q)X^{o(1)}
\]

（非互素素数另计）。

其他峰总和 \(\ll D^2L\)，深弧最近峰也仅 \(\ll X^{1+o(1)}/B\)。

故

\[
\sup|G|\le X^{5/6+o(1)}.
\]

中心 \(|t|<X^{-3/4}\) 对 \(C\) 的费用至多

\[
2HX^{-3/4}C(0)
\le X^{23/12+o(1)},
\]

因 \(C(0)=\int|G|^4\)。

于是

\[
\boxed{|b_n|^2/X^2\le T_X+o(1).}
\]

**最脆弱处就是剩余间距的 (K)。**

若成立，取 \(n=X\) 用第 1 步即可。

### 第 5 步 [本文反检] U 必败

令 \(X\) 为指定偶数，\(Z=S_U-S\)，其中 \(S_U\) 用双倍权。

由 `RedTeamALiouvilleFamilyShadow.lean` 第 1720–1734 行，逐余类分部求和给误差

\[
\ll X^{1/4+o(1)}(1+X|\beta|).
\]

对分子用有限 Parseval 后，

\[
\begin{aligned}
\int_W |Z|^2
&\ll X^{1/2+o(1)}
\sum_{q\le D}q^2
\frac B{qX}(1+B/q)^2\\
&\le X^{1/2+o(1)}.
\end{aligned}
\]

所以宽弧系数只变 \(o(X)\)，全圆系数为零，得到

\[
\boxed{d_X^U=-X\mathfrak S(X)+o(X).}
\]

第 1 步搬移仍成立。

任意点取 \(q\le\sqrt X,\ |\beta|\le1/(q\sqrt X)\) 的 Dirichlet 逼近，逐余类相加给

\[
\sup|Z|\le X^{3/4+o(1)}.
\]

第 4 步两项扣除仍有效。故

\[
\boxed{T_X^U\ge
(\mathfrak S(X)-o(1))^2-o(1).}
\]

这说明库内 U 必定违反候选估计，且失败幅度有正常数下界。

## 三、离靶距离

直接 Parseval 只给

\[
\begin{aligned}
\int K_H\sum_r|A_r|^2
&\le H\Big(\sum g_j^2\Big)^2\\
&\ll X^2L^3.
\end{aligned}
\]

需要在

\[
X^{-3/4}\le |t|\le1/H
\]

把这个预算降至 \(o(X^2)\)。

对任意固定 \(\delta>0\)，甚至可先删 \(|r|\le X^{1-\delta}\) 的非零间距，因每个

\[
\int|A_r|^2\le X^{1+o(1)},
\]

含 \(g_0\) 的至多两项也够。

余下是接近线性尺度的间距。

这个对数差不能解读为容易。(K) 对所有频率和两种符号同时有效，强于所需单侧结论。

## 四、自检表

| 条目 | 答案 |
|---|---|
| 0 | U 的宽弧误差可转移，故第 4 步 (K) 必败。 |
| 1 | 三种假权均破坏第 1 步的真权输入，U 另有定量反证。 |
| 2 | Möbius 反演直接消去非素数幂，素数幂逐项扣除，无半素数预算。 |
| 3 | 保留 \(e(-nt)\) 到非负核投影后，未用被否四次矩或超强 sup。 |
| 4 | 核中心的权恰为 1，能抓指定孤点。 |
| 5 | 配对写成恒等式，未把单项估计提升成配对相消。 |
| 6 | (K) 不含指定 \(n\) 或正性前提，额外要求取绝对值后的位移积分小，未用李–刘谱假设。 |
| 7 | 无显式阈值，不能接到快照的 \(4\cdot10^{18}+32768\)。 |

## 五、首个检验已做

### 5.1 原始弧宽的限制

原常数下所有样本均满足 \(BD\ge X\)，Dirichlet 逼近保证 \(W\) 覆盖全圆。

**原深弧各组积分均为零，相关系数 \(0/0\) 未定义。**

因此另测 \(B'=2D\)，分母上限不变。只有 \(d,\rho\) 用缩宽弧，\(T\) 直接按 (K) 计算。

### 5.2 参数与对照组

每档 \(k=16,18,20\)，取

\[
n=X=2^k-2i\lfloor2^k/192\rfloor,
\qquad 0\le i<24.
\]

共 72 个偶数。

- **P** 为素数。
- **U\*** 为每对随机留一端、删中点、孤点独立半留。
- **B\*** 为独立半留。

后两者权重加倍。U* 只模拟零配对，未认证库内差异界。固定种子 250031。

### 5.3 相关系数分布

表中 \(\rho\) 依次为最小、中位、最大。最后一列每档取 \(3\mid i\) 的 8 项。

| \(k\) | 组 | \(\rho_n\) 三值 | \(d_n/n\) 范围 | \(T_n\) 中位 |
|---|---|---|---|---:|
| 16 | P | −.0228, −.0017, .0160 | −.111 至 .078 | .620 |
| 16 | U* | −.2325, −.1096, −.0820 | −3.232 至 −1.138 | 3.530 |
| 16 | B* | −.0197, −.0018, .0111 | −.280 至 .153 | 3.104 |
| 18 | P | −.0059, .0020, .0070 | −.035 至 .041 | .560 |
| 18 | U* | −.0896, −.0767, −.0719 | −1.491 至 −1.220 | 2.737 |
| 18 | B* | −.0049, −.0006, .0068 | −.084 至 .113 | 2.232 |
| 20 | P | −.0045, .0004, .0047 | −.031 至 .032 | .439 |
| 20 | U* | −.2161, −.0821, −.0654 | −4.095 至 −1.268 | 2.469 |
| 20 | B* | −.0045, −.0011, .0037 | −.088 至 .070 | 1.464 |

弧积分用 FFT 卷积和解析弧核

\[
2b_q c_q(j)\operatorname{sinc}(2b_qj),
\qquad b_q=B'/(qX).
\]

改 \(B'=D\) 复查 12 个目标，P 最低 −.081，U* 最高 −1.239。

\(T\) 用约 \(4X\) 网格，每档首例加密一倍，三组最大变化约 .000126。

另以 \(X=2048\) 的直接求和复核，弧核最大误差约 \(2.36\times10^{-15}\)，差分恒等式按 \(X^2\) 归一后的最大误差约 \(1.26\times10^{-12}\)。

### 5.4 判定

**首检通过。**

- 素数组最负为 −.111，零配对组最接近零也只有 −1.138。
- 素数的 \(T\) 中位数从 .620 降至 .439。
- 零配对组的 \(T\) 在三档都明显高于素数。

但 B* 也有较大 \(T\)，单看它不能诊断缺对。

等步长会偏选余类，尤其第 18 档步长为 2730，跨档不宜拟合指数。缩宽实验也不能替代原宽弧的渐近证明。

## 六、这个社区为什么至今没打下二元哥德巴赫

`DeepArcSecondMomentFloor` 说明绝对质量过大。

相邻深弧点独立也不能默认。令 \(f=1_{\mathcal D}S\)，由第 1 步的

\[
\|f-G\|_2\ll\sqrt X/L
\]

和平移等距，

\[
\int f(\alpha+t)\overline{f(\alpha)}d\alpha
=\sum_jg_j^2e(jt)+O(X/\sqrt L).
\]

当 \(|t|\le1/(10X)\) 时，实部仍 \(\gg XL\)，因为 \(\|G\|_2^2\asymp XL\)。

这直接排除了在该尺度上一概假设相邻深弧点独立的做法。

快照 `gaps.json` 的 `frontier-antispike-shift-transfer` 允许零权，单靠该形式不能解释正则性。这里用正核固定短窗，并证实 U 在剩余间距必败。

**已经绕开的障碍**是平均误当逐点、U 无法区分、原始深弧取绝对值以及近零位移的强相关。

**尚未绕开的障碍**是 GRH 的单特征界还未给出远间距二倍相角的相消。也没有证明 GRH 逻辑上推不出它。

建议保留这把钥匙进入下一轮，集中判断 (K) 的远间距部分能否由真素数的带符号除数结构获得对数节省。

## 七、覆盖说明

**[已打开]**

- K25 任务书、共同说明、入场表、现状整理。
- 本地快照 `ROADMAP.md`、`gaps.json`、`deep-arc-second-moment.md`。
- `FrontierGrhMinorFloor.lean`
- `FrontierGrhDeepEquivalence.lean`
- `FrontierGrhMediumZones.lean`
- `FrontierGrhGoldbachTransfer.lean`
- `FrontierDeepThreeQuartersSaving.lean`
- `DeepThreeQuartersExceptionalZeroCriterion.lean`
- `DeepArcSecondMomentFloor.lean`
- `DeepPrimeMovingDiagonal.lean`
- `RedTeamALiouvilleFamilyShadow.lean`
- `ThreeQuartersModelSqrtExceptions.lean`
- `ThreeQuartersExceptionalDirichletWindows.lean`
- `ArcMajorFloor.lean` 等相关声明和段落。

以上快照只读，未运行或构建。

**[只看到摘要]** 无另引论文。

**[凭记忆，未核]** 仅用标准初等估计和 Fourier 恒等式。外部 GRH 证明以及 Huang–Li 论文原文均未打开，未据其原文作独立认证。

## 八、创建的全部文件

均位于指定的 `钥匙工坊\ws\K25` 工作目录。

| 文件 | 内容 |
|---|---|
| [结果.md](./结果.md) | 中文完整研究报告 |
| [k25.py](./k25.py) | 可复现的数值检验程序 |
| [samples.csv](./samples.csv) | 252 条实验数据记录，含缩宽复查及网格加密结果 |

共创建 3 个文件。