# K03｜固定反射下的截断 Möbius 行均方

**结论：保留一把候选钥匙。** 本轮得到一条充分条件、其无条件“几乎全体”版本，以及一个阻断直接 Gowers 范数拼接的反例。30 个数值检验点全部通过修订后的筛选。

**指定偶数的均方界仍未证，强哥德巴赫未解决。** 建议只在能够利用真素数行内算术的方向继续。

完整报告已保存至 [结果.md](./结果.md)。

---

## 一、一句话钥匙

先剔除与目标有公共素因子的乘积，再把一侧的 Euler 乘积恒等式拆到合数上，只测反射矩阵沿一条固定截断 Möbius 向量的行均方，允许不同行任意变号。

## 二、入场表五项

### 1．打哪个缺口

令 \(X=2^k,\ X/2<n\le X\)，\(n\) 偶，\(L=\log X\)，令

\[
A=\lfloor X^{1/8}\rfloor,\quad
V=\lfloor X^{1/3}\rfloor,\quad
R=\lfloor X^{1/4}\rfloor .
\]

记

\[
w(t)=1_{\mathbb P}(t)\log t,\qquad e(x)=e^{2\pi ix},
\]

\[
c_q(t)=\sum_{u\bmod q}^{*}e(ut/q).
\]

在 \([1,X]\) 上取

\[
M(t)=\sum_{q\le R}\frac{\mu(q)c_q(t)}{\phi(q)},
\qquad f=w-M,
\]

\[
\beta(b)=\sum_{\substack{d\mid b\\d\le V}}\mu(d),
\]

区间外令 \(f=0\)。

行范围为 \(A<a\le X/(V+1)\)。定义

\[
T_a(n)=
\sum_{\substack{b>V,\ ab<n\\(ab,n)=1}}
\beta(b)f(n-ab),
\]

\[
D(n)=X^{-2}\sum_a a\Lambda(a)|T_a(n)|^2,
\]

\[
H=\sum_a\frac{\Lambda(a)}a,\qquad
K(n)=\frac Xn\sqrt{HD(n)}.
\]

提出两个不同强度的靶子。

- **弱靶**：所有充分大偶数满足 \(K(n)\le1\)。无须 GRH 即推出充分大偶数的二元哥德巴赫。
- **强靶**：一致地有 \(D(n)=o(1/L)\)。推出逐点渐近，再加 GRH 推出 hDeep。

此路线绕开 [Huang–Li 定理 1](https://arxiv.org/pdf/2005.03811) 的反射扭曲 EH，不声称推出该分布定理或反向等价。

### 2．奇偶性信息从哪里来

第一侧使用

\[
\boxed{\Lambda*1=\log}
\]

其中 \(*\) 为 Dirichlet 卷积。

第二侧需要在 \(a\) 为素数幂的行上，控制 \(f(n-ab)\) 与 \(\beta(b)\) 的相关。特别地，若 \(V<b\le2V\)，则

\[
\beta(b)=-\mu(b).
\]

第一条恒等式负责识别真假权，第二个带符号相关承担尚未解决的消去。

### 3．U 模型在哪一步失败

骨架第 1 步实际允许的容差为

\[
r_g=g*1-\log,\qquad
J(g)=\frac1n\sum_{m<n}|r_g(m)|
\le X^{-1/2}.
\]

真 \(\Lambda\) 给出 \(J=0\)。

把第一侧素数值改成 \(2\,1_U(p)\log p\)，保留高次幂，则每个素数上

\[
|r_g(p)|=\log p.
\]

因此任意库内 U 都满足

\[
\boxed{J(g)\ge\frac{\vartheta(n-1)}n=1+o(1)}.
\]

这与所需容差矛盾。

对裸权 \(1+\lambda\)、\(1-\lambda(m)\lambda(n-m)\)，有 \(g(1)+g(p)\le4\)，同样得到 \(J\ge1-o(1)\)。若作为 \(\Lambda\) 的乘子，在素数处为 0 或 2 倍，也违反该条件。

换两侧时，第一侧已经断裂。

**没有推断 U 的 \(D\) 必大。** 该均方完全看不到 \(n-t\) 为素数的列。这一区别对后面的数值解释很重要。

### 4．阳性对照

下文证明，对任意固定 \(B>0\)，除 \(O_B(X/L^B)\) 个目标外，

\[
D(n)\le L^{-3}.
\]

由此得到几乎全体偶数的二素数渐近，仅作路线校验。

### 5．首个可检验目标

取 \(X=2^k,\ k=18,20,22,24\)，各取五个目标

\[
n=X/2+2,\quad
2\lfloor37X/100\rfloor,\quad
210\lfloor X/262\rfloor,\quad
X-2,\quad X.
\]

比较去掉互素条件的 \(K_0\) 和保留互素条件的 \(K\)。

**成功信号**为最大尺度五点全部小于 1，且中位数比首档下降。

**失败信号**为未通过上述筛选，或者追加压力点越线。前者要求修改候选，后者要求追查局部结构。若存在无穷多 \(K>1\)，则弱靶为假。

同步核验 \(J\) 的素数项，并将第二侧按反射素数对随机二选一，孤立素数独立抛币，固定点删除，留下者加倍。

各行抽样只遇孤立素数，故随机版恰有

\[
\begin{aligned}
\mathbb E D_{\rm rand}
={}&D+X^{-2}\sum_a a\Lambda(a)\\
&\cdot\sum_{b\ {\rm 同}\ T_a}
\beta(b)^2w(n-ab)^2.
\end{aligned}
\]

这里是随机零配对对照，不声称具备 Lean 的全模差异界。

---

## 三、论证骨架

### 第 1 步　[已知，直接卷积]

写

\[
\mu_V=\mu1_{[1,V]},\quad
g_s=g1_{[1,A]},\quad g_l=g-g_s,
\]

令 \(\delta\) 为卷积单位。

由 \(\beta=1*\mu_V\) 得

\[
\boxed{
g=\mu_V*\log+g_s-g_s*\beta
-g_l*(\beta-\delta)+\mu_V*r_g.
}
\]

最后一项与有界于 \(L\) 的第二侧配对，损失至多

\[
LVnJ=o(X).
\]

以下取 \(g=\Lambda\)。

只留 \((m,n)=1\)。原和中被删的 \(w(n-m)\ne0\) 要求 \(n-m\) 是 \(n\) 的素因子，损失 \(O(L^3)\)。

第一侧最终去高次幂另损失 \(O(\sqrt X L^2)\)。

### 第 2 步　[已知输入，本次推导]

将第二侧写成 \(M+f\)。

使用 [Vaughan 讲义定理 3，Bombieri–Vinogradov](https://personal.science.psu.edu/rcv4/571s25/Class571-06.pdf)，得

\[
\sum_{\substack{m<n\\(m,n)=1}}
\Lambda(m)M(n-m)
=n\mathfrak S(n)+o(X),
\]

其中

\[
\mathfrak S(n)=
\sum_{q\ge1}\frac{\mu(q)^2c_q(n)}{\phi(q)^2}
\]

且对偶数

\[
\mathfrak S(n)\ge
2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)>1.
\]

具体地，

\[
M(t)=\sum_{\substack{j\le R\\j\mid t}}\gamma_j,
\]

\[
\gamma_j
=j\sum_{\substack{q\le R\\j\mid q}}
\frac{\mu(q)\mu(q/j)}{\phi(q)}
\ll L^{O(1)}.
\]

因此 \(|M(t)|\le X^{o(1)}\)，其中 \(t>0\)。

可先放回 \(m\) 与 \(n\) 不互素的素数幂，只有 \(O(L^2)\) 个。

对 \(m\equiv n\bmod j\) 用 BV，非既约类仅有素数幂。主项等于在模 \(q\) 单位群上平均 \(c_q(n-m)\)，即

\[
\frac{\mu(q)c_q(n)}{\phi(q)}.
\]

由 \(|c_q(n)|\le(q,n)\) 按 \(n\) 的约数求和，级数在 \(Y\) 后的绝对尾为

\[
O_\epsilon(X^\epsilon Y^{-1+\epsilon}).
\]

### 第 3 步　[已知输入，本次推导]

与 \(f\) 配对的前三项是短项及 Type I，模范围为

\[
d\le AV\le X^{11/24}.
\]

系数至多 \(O(L)\)，这里用到

\[
\sum_{j\mid d}\Lambda(j)=\log d.
\]

对数权用分部求和处理。

对 \(d\mid m\) 的前缀，真 \(w(n-m)\) 的密度为

\[
\frac{1_{(d,n)=1}}{\phi(d)}.
\]

BV 控制总误差，删除非互素每模至多损失 \(O(L^2)\)。

模型中展开互素条件，取 \(v\mid n,\ h=[v,d]\)。每个 \(h\) 上 \(M(n-m)\) 对全长的密度为

\[
\frac1h
\sum_{\substack{q\le R\\q\mid h}}
\frac{\mu(q)c_q(n)}{\phi(q)},
\]

取整误差为 \(O(RL^{O(1)})\)，由 \(\gamma_j\) 展开和中国剩余定理得到。

将该和补全后为

\[
\frac{1_{(h,n)=1}}{\phi(h)},
\]

容斥后正好匹配真权密度。

漏尾总量至多

\[
X^{1+o(1)}
\sum_{R<q\le X^2}
\frac{(q,n)}{q\phi(q)}
\ll\frac{X^{1+o(1)}}R,
\]

因为

\[
q\mid[v,d]\Longrightarrow
\frac{q}{(q,n)}\mid d
\]

且 \(|c_q(n)|\le\phi(q)\)。

取整总损失

\[
O(AVR X^{o(1)})=o(X).
\]

### 第 4 步　[新，需证，最脆弱]

剩余项正是

\[
-\sum_a\Lambda(a)T_a(n).
\]

由柯西不等式，

\[
\left|\sum_a\Lambda(a)T_a(n)\right|
\le\sqrt{\sum_a\frac{\Lambda(a)}a}
\sqrt{\sum_a a\Lambda(a)|T_a(n)|^2}
=nK(n).
\]

这里必须证明弱靶或强靶。

展开 \(D\)，对角项由

\[
|\beta|,|f|\le X^{o(1)}
\]

得到

\[
D_{\rm diag}\ll X^{o(1)}/V.
\]

**真正缺口被压到 \(b\ne b'\) 的带符号非对角和。**

其权重为

\[
a\Lambda(a)\beta(b)\beta(b'),
\]

被测对象为

\[
f(n-ab)f(n-ab'),
\]

强靶要求总上界为

\[
o(X^2/L).
\]

若有孤立漏点，则必有

\[
K(n)\ge\mathfrak S(n)-o(1).
\]

这里各项 \(ab\) 都是合数，没有把原素数配对放进输入。

### 第 5 步　[已知不等式，本次合成]

因 \(H\ll L\)，得到

\[
\boxed{
\left|
\sum_{m<n}w(m)w(n-m)-n\mathfrak S(n)
\right|
\le nK(n)+o(X).
}
\]

弱靶已经留下固定正余量。

强靶下再假设 GRH，使用本地 `FrontierGrhMediumZones.lean` 的 `per_denominator_energy` 与 `shifted_error_eq`。

记

\[
Q_1=\lfloor n^{1/3}\rfloor,\quad
Q=\lfloor\log_2(n+2)\rfloor^2,\quad
F=256Q_1Q.
\]

宽弧

\[
q\le Q_1,\qquad
|\alpha-u/q|\le F/(qn)
\]

最终互不交。

在弧上用

\[
\frac{\mu(q)}{\phi(q)}
\sum_{j=0}^n e(j(\alpha-u/q))
\]

代替 \(S\)，总平方误差

\[
\ll F^2L^5.
\]

由 Parseval 和柯西，带相位平方积分误差为 \(o(n)\)。

合并同分母后将核积分延至整圆，几何和尾损失为

\[
\ll\frac nF
\sum_{q\le Q_1}
\frac{q|c_q(n)|}{\phi(q)^2}
=o(n).
\]

故宽弧给出

\[
(n+1)\mathfrak S(n)+o(n).
\]

全圆减去宽弧即得到 hDeep。

因此逻辑链为

\[
\boxed{
D=o(1/L)
\Longrightarrow
R(n)=n\mathfrak S(n)+o(n)
}
\]

以及

\[
\boxed{
\mathrm{GRH}\land D=o(1/L)
\Longrightarrow \mathrm{hDeep}.
}
\]

此推导未另作机检。

---

## 四、离靶子多远及阳性证明

已有 BV 足以提供 \(11/24<1/2\) 的 Type I。

可用的列上限从约 \(X^{1/3}\) 到 \(X^{7/8}\)，只用一种 \(\beta\)。

逐点平凡估计给出

\[
D\ll X^{o(1)}.
\]

弱靶要求

\[
D\le\frac{(n/X)^2}{H}.
\]

所核来源未给出同权逐点达标结果。下面证明平均可以节省任意对数，仍差排除最后一个坏 \(n\)。

### 阳性对照的证明

令 \(D_d\) 为去掉互素条件、改限 \(d\mid b\) 的均方。

先丢掉 \((a,n)=1\) 行限制，再容斥并使用柯西，有

\[
D(n)\le\tau(n)\sum_{d\mid n}D_d(n).
\]

由

\[
\sum_{t\le X}|f(t)|^2\ll XL^{O(1)}
\]

和平移三角不等式，以及

\[
\sum_{\substack{b\le Z\\d\mid b}}|\beta(b)|
\ll (Z/d)\tau(d)L,
\]

得到

\[
X^{-1}\sum_{n\le X}D_d(n)
\ll L^{O(1)}\frac{\tau(d)^2}{d^2}.
\]

故 \(d>L^C\) 的贡献可以任意压低。

对小 \(d\)，按 \(Y<a\le2Y,\ Z=X/Y\) 分块。Parseval 后积分为 \(|\widehat f(\alpha)|^2\) 乘行谱和，另乘至多 \(O(YL/X^3)\)。

行谱和满足

\[
\begin{aligned}
&\sum_{a\asymp Y}
\left|
\sum_{\substack{V<b\le X/a\\d\mid b}}
\beta(b)e(ab\alpha)
\right|^2\\
&\ll ZL^3
\left(Y+\sum_{1\le h\le Z}
\min(Y,\|h\alpha\|^{-1})\right).
\end{aligned}
\]

证明是展开差 \(h\)，此时 \(a\) 仍跑区间，使用几何和及

\[
\sum_{b\le Z}\tau^2(b)\ll ZL^3.
\]

取 \(P=L^J\)。

在所有

\[
q\le P,\qquad
|\alpha-u/q|\le P/(qX)
\]

的既约弧外，Dirichlet 逼近给出

\[
P<q\le X/P.
\]

按长度 \(q/2\) 分块，块内间距至少 \(1/(2q)\)，上述括号

\[
\ll Y+(Z/q+1)(Y+qL),
\]

可以节省任意指定的对数。

弧内由同一 [Vaughan 讲义定理 2](https://personal.science.psu.edu/rcv4/571s25/Class571-06.pdf) 及分部求和，

\[
\widehat f\ll_{J,E}X/L^E
\]

对任意 \(E\) 成立。模型的同频项精确匹配，异频几何和总计 \(O(PR^2)\)。

再用弧长 \(O(P^2/X)\) 即可。

取 \(C,J,E\) 依次足够大，以

\[
\sum_{n\le X}\tau(n)\ll XL
\]

排除 \(\tau(n)>L^{B+2}\)，再用 Markov 不等式即得

\[
\boxed{
\#\{X/2<n\le X:D(n)>L^{-3}\}
\ll_B X/L^B.
}
\]

该推导明确依赖对 \(n\) 的平均。它没有排除某一个指定的例外。

---

## 五、自检表 0–6

| 项号 | 自检结果 |
|---|---|
| 0 | U 在第 1 步违反 \(J\le X^{-1/2}\)，与模分布精度无关。 |
| 1 | 同一步用素数处的卷积缺陷排除两种 Liouville 权。 |
| 2 | 恒等式精确消去半素数等合数，只另扣高次幂。 |
| 3 | 空间中固定 \(n-ab\)，宽弧保留 \(e(-n\alpha)\)，不用被否定的矩界。 |
| 4 | 逐点性全部落在第 4 步，平均证明不能填补。 |
| 5 | BV 只在标明的全模范围用，配对另列为猜测。 |
| 6 | 输入只读合数补数，下面的反例还表明它会惩罚行间本可抵消的误差。未使用 R、S 谱假设。 |

终局第 7 条尚未满足。没有显式阈值，未与本地连续覆盖 \(4\cdot10^{18}+32768\) 衔接。

---

## 六、首检已做

使用指定 Python 环境，单线程计算。

表中为普通五点的中位数和最大值，另列追加样本。

| \(k\) | 原版 \(K_0\) 中位数 | 原版最大值 | 修订版 \(K\) 中位数 | 修订版最大值 |
|---|---:|---:|---:|---:|
| 18 | 0.486 | 0.940 | 0.481 | 0.506 |
| 20 | 0.435 | 1.026 | 0.433 | 0.500 |
| 22 | 0.395 | 0.935 | 0.386 | 0.437 |
| 24 | 0.333 | 0.386 | 0.332 | 0.376 |
| 23，追加五点 | 0.751 | 1.568 | 0.398 | 0.530 |

原版通过普通筛选，但在 \(k=24\) 追加五个多小素因子的目标后，四个越线。

| 压力目标 \(n\) | 原版 \(K_0\) | 修订版 \(K\) | 随机对照 \(\sqrt{\mathbb E K_{\rm rand}^2}\) |
|---:|---:|---:|---:|
| 9,699,690 | 1.886 | 0.589 | 0.767 |
| 15,315,300 | 1.550 | 0.491 | 0.699 |
| 16,777,110 | 0.461 | 0.372 | 0.624 |
| 16,756,740 | 1.342 | 0.451 | 0.675 |
| 16,336,320 | 1.550 | 0.493 | 0.701 |

互素修订是在看到压力结果后作出的。随后在 \(k=23\) 另测 \(2310,30030,510510,2002\) 各自不超过 \(X\) 的最大倍数及 \(X-2\)。

**最终共 30 点，修订版全部通过。**

- 最大 \(K=0.5886408\)。
- 真 \(\Lambda\) 给 \(J=0\)。
- U 的 \(J\) 下界全部大于 0.996，最小值为 0.9969489。
- 随机对照的均方根在全部 30 点上均高于真实素数的 \(K\)。

随机行均方也能通过筛选线，真正排除 U 依靠第 1 步。

有限数据不足以验证渐近猜测。

---

## 七、这个社区为什么至今没打下二元哥德巴赫

### 7.1 固定目标的复杂度障碍

简报中的复杂度表述需要纠正。

按照 [Green–Tao《Linear equations in primes》引理 1.6](https://arxiv.org/pdf/math/0606088)，固定 \(n\) 后的两式

\[
m,\qquad n-m
\]

其 Green–Tao 复杂度是**无穷**。

任何分组中，含另一式的那组都能仿射生成目标式，无法启动广义 von Neumann 消元。

让 \(n\) 也变化时，两式才有独立方向。

密度 \(1/\log n\) 加单边分布没有普适的逐点正下界，本地 U 已给出反例。

### 7.2 一个直接阻断高阶 Fourier 拼接的反例

[Green–Sawhney §§4–7](https://arxiv.org/pdf/2410.04189) 的二次域 Type II 拼接不能原样移植。

下面给一个直接针对候选均方的反例。

取 \(n=X=2^k\)，对素数

\[
\frac X{2V}<p\le\frac{3X}{5V}
\]

独立赋公平符号 \(\epsilon_p\)。

只在

\[
t=X-pb,\qquad
V<b\le3V/2,
\]

且 \(b\) 为奇平方自由数时令

\[
f_*(t)=\epsilon_p\beta(b),
\]

别处为零。

大素因子唯一，所以定义无冲突。

每个指定行的绝对和为

\[
\left|\sum_b\beta(b)f_*(X-pb)\right|
\gg V,
\]

这里使用奇平方自由数有正密度。

故

\[
\boxed{D_*\gg1}.
\]

与此同时，目标素数配对完全未动。

对任意固定 \(s\)，在阶为 \(5X\) 的循环群补零。一个立方体的符号期望非零，必须有两个顶点同属一行。

任意两个不同顶点独立均匀，每行至多 \(O(V)\) 个点，于是

\[
\boxed{
\mathbb E\|f_*\|_{U^s}^{2^s}
\ll_s V/X.
}
\]

由于 \(V=X^{1/3}+O(1)\)，得到固定阶加性 Gowers 范数的幂次衰减。

这证明，即使具有幂次小的固定阶加性范数，也不能直接推出所需的行均方。

此例针对通用拼接，不是素数反例。

### 7.3 对候选钥匙的判断

本路线绕开了原始二元仿射系统直接使用 Gowers 逆定理的困难，把目标移至有显式乘法结构的矩阵中。

仍未绕开的障碍是，必须控制真 \(w\) 在固定 \(n\) 下的非对角行相关。

**建议保留该候选，但将通用加性 Gowers 范数直接控制 \(D\) 的方向淘汰。** 下一步应专攻真素数权与截断 Möbius 向量的相互作用。若只能获得一般加性均匀性，上述反例已经足以阻止继续推进。

---

## 八、覆盖说明

### [已打开]

本地材料：

- K03 简报、《共同说明》《入场表》《现状整理》。
- `D_out.md`、`E_out.md` 的相关段落。
- 快照 `ROADMAP.md`、`gaps.json` 的相关部分。
- `FrontierGrhMinorFloor.lean`。
- `FrontierGrhDeepEquivalence.lean`。
- `FrontierGrhMediumZones.lean` 的相关陈述及证明段。
- `RedTeamALiouvilleFamilyShadow.lean` 的 U 模型正式陈述。

以上快照仅作只读核对，没有运行或构建。

外部原文相关段落：

- [Green–Tao，Linear equations in primes](https://arxiv.org/pdf/math/0606088)。
- [Green–Sawhney，Primes of the form \(p^2+nq^2\)](https://arxiv.org/pdf/2410.04189)。
- [Huang–Li，arXiv:2005.03811](https://arxiv.org/pdf/2005.03811)。
- [Ford–Maynard，On the theory of prime-producing sieves](https://arxiv.org/pdf/2407.14368)，特别是一般 Type II 最小范围限制。
- [R. C. Vaughan，The Bombieri–Vinogradov Theorem 讲义](https://personal.science.psu.edu/rcv4/571s25/Class571-06.pdf)。

没有据此声称本次选取的 Type II 区间最优。

### [只看到摘要]

无仅据摘要采用的结论。

### [凭记忆，未核]

经典初等工具未另开原始论文。未核实 GRH 外部证明声明、Huang–Li 期刊版及有限验证原论文。

GRH 在本文中始终作为条件。

---

## 九、创建的全部文件

所有文件均位于指定的 `ws\K03` 工作目录内，共三份。

| 文件 | 内容 |
|---|---|
| [结果.md](./结果.md) | 完整中文研究报告、归约、反例、实验和自检 |
| [probe.py](./probe.py) | 单线程数值检验程序 |
| [probe.txt](./probe.txt) | 全部 30 个目标的数值输出及分组统计 |

没有创建其他文件，没有修改工作区外的文件。