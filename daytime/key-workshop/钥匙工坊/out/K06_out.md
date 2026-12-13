# K06｜反射 Type II 的长格线检验

**结论：保留一把高风险候选。** 平方根附近有一块可无条件删除的区域，余下同一二次矩可以证明平均版。逐偶数版仍缺，连最长一行都需要强的反射 Möbius 相消。没有证明二元哥德巴赫。

完整报告已保存至 [结果.md](./结果.md)，数值实验见 [probe.py](./probe.py)。

## 一把钥匙

**一句话钥匙**　合并 Vaughan 各带，两侧用同一截断对数重写，用 DFI 逆元和删除中央方块，再沿行列式为 \(N\) 的整数矩阵作平移，只求一个加权非对角上界。

### 一、五项

#### 1．打哪个缺口

令 \(X\le N\le2X\)，\(N\) 偶，取

\[
L=\log X,\qquad R=X^{.499},\qquad D=X^{.502}.
\]

置

\[
c(d)=\mu(d)\log(R/d),
\]

\[
\mathcal B=\{(D,\infty)\times(R,\infty),
(R,D]\times(D,\infty)\}.
\]

每个盒、每对正整数 \(a,b\) 为一行，求和限于盒内

\[
ad+be=N.
\]

令

\[
z_{de}=c(d)c(e),\quad
T=\sum z_{de},\quad H=X/[a,b],
\]

\[
\mathcal O_N=\sum_{\rm 行}
\frac{T^2-\sum z_{de}^2}{H},
\]

其中 \([a,b]\) 为最小公倍数，空行略去。

**唯一猜测为**

\[
\boxed{\mathcal O_N\ll X/L^4
\quad\text{逐偶数，单侧。}}\tag{K}
\]

(K) 无需 GRH 即推出

\[
\sum_{m<N}\Lambda(m)\Lambda(N-m)
=N\mathfrak S(N)+o(X),
\]

从而充分大本体。

走全圆系数路线，不主张推出 hDeep 或扭曲 EH。库的 GRH ∧ hDeep 桥仍按条件结果看待。

另有一个值得修正的细节。[Huang–Li 推论 1 后的说明](https://arxiv.org/pdf/2005.03811) 指出，其证明可以只取 \(N\bmod q\) 的既约情形，全余类最大是充分版本。

#### 2．奇偶性信息从哪里来

狄利克雷卷积

\[
\mathbf1*c=\Lambda+(\log R)\mathbf1_{\{1\}}
\]

精确到每个整数。

令 \(g=(a,b)\)，非对角实际测的是

\[
c(d)c(e)c(d+hb/g)c(e-ha/g),
\qquad h\ne0,
\]

且两点同盒。

矩阵

\[
\begin{pmatrix}d&-e\\b&a\end{pmatrix}
\]

行列式恰为 \(N\)，其第一行可加第二行除以 \(g\) 后的整数倍。

这给出保 \(N\) 的平移和逆元参数，但平移不保持 Möbius 权。需要控制的正是平移前后的乘法符号相关。

#### 3．在 U 模型上哪一步失效

第 1 步若沿用真 \(c\)，必要的

\[
\sum_{D<p<N}|w(p)-(\mathbf1*c)(p)|=o(X)
\]

对 \(2\mathbf1_U\log\)、在素数权上乘 \(1+\lambda(p)\) 或 \(1-\lambda(p)\lambda(N-p)\) 都失败，每个大素数差恰为 \(\log p\)。

原始 Selberg 序列在 FI 的 (B) 也失败，见第三节。

**给 U 修复恒等式后再试。**

保留小素数及高次素数幂权，仅把 \(p>D\) 改为 \(2\mathbf1_U(p)\log p\)，差记 \(\Delta w\)。换成

\[
c_U=c+\mu*\Delta w.
\]

则 \(d\le D\) 时系数不变，且

\[
|c_U(d)|\ll L,
\]

因为 \(\sum_{p\mid d}\log p\le\log d\)。

第 2 步混合项由库的区间等差误差及分部求和只多

\[
O(RX^{1/4}L^2)=o(X).
\]

第 3 步完全不变。

修复后的配对仅剩端点、小素数、高次幂，合计 \(o(X)\)，故长行总和为

\[
-N\mathfrak S(N)+o(X).
\]

由第 5 步反推，**第 4 步 (K) 必败**，

\[
\boxed{\mathcal O_N(c_U)\gg X/L^3.}
\]

这适用于库的 U，无需随机假设。与 (K) 相差至少一个对数因子。

#### 4．阳性对照

同一分行法无条件重现几乎全体偶数有表示。第四节给出具体推导，只作校准。

#### 5．首个可检验目标

取 \(X=N=2^{18},2^{20},2^{22}\)，测第一盒 \(a=b=1\) 的

\[
J=\frac{T^2-\sum z^2}{N^2},
\]

最小规模再测全体行的 \(\mathcal O_N/N\)。

- **成功信号**：探索性分辨标准取真权及独立抽样均值绝对值小于 0.25，零配对均值大于 0.5。
- **失败信号**：若两类均值重合，退回检验。若真权沿无穷子列 \(L^4\mathcal O_N/N\) 上无界，则严格否定 (K)。
- **对照**：随机零配对子集，以及全独立的半密度随机子集，均将入选素数权乘二。

有限阈值只用于判断分辨力。

---

### 二、论证骨架

#### 第 1 步　[已知，卷积反演] 合并六格

记

\[
W=\mathbf1*c,\qquad
F=\mathbf1*c_{\le R},\qquad P=W-F,
\]

用 \(\star\) 表加法卷积。

库 `FrontierType2MatrixBridge` 各带共用

\[
\tau_i(m)=
\sum_{\substack{ar=m\\a\in I_i,\ r>u}}
\Lambda(r)\sum_{\substack{d\mid a\\d>u}}\mu(d),
\qquad u=\lfloor N^{1/16}\rfloor ,
\]

切点为

\[
u,N^{1/4},N^{1/3},N^{2/3},\infty.
\]

内和等于

\[
-\sum_{\substack{d\mid a\\d\le u}}\mu(d).
\]

六格按对角 1、交叉 2 相加正是前三带之和的深弧平方。补回第四带及 Vaughan 其余项，才可用 \(\mathbf1*\Lambda=\log\) 重组。

具体收益是

\[
\boxed{
W\star W=2F\star W-F\star F+P\star P.
}
\]

只对合成权算主项，无需前五格各自复范数小。此处同时补回宽弧，未声称证明任一深弧格。

库 `Type2FixedTargetReciprocalError` 的 \(O(N^{125/128})\) 只界 B22 与保留逆元和减宽弧之差。

#### 第 2 步　[已知输入，本文推导] 算出两个含小除数的卷积

[BV 定理 1.3](https://scholar.harvard.edu/files/pspark/files/bv.pdf) 与 [Huang–Li 引理 1](https://arxiv.org/pdf/2005.03811) 给

\[
\begin{aligned}
(F\star W)(N)
&=N\sum_{\substack{d\le R\\(d,N)=1}}
\frac{c(d)}{\varphi(d)}+o(X)\\
&=N\mathfrak S(N)+o(X).
\end{aligned}
\]

非既约余类仅留素因子整除 \(N\) 的幂。

\(F\star F\) 用 CRT，每对误差 \(O(1)\)，共 \(O(R^2L^2)\)。其主项为 \(N\mathfrak S(N)+o(X)\)。

下述细节也用于第 3 步。

对

\[
\frac{\mu(d)\mu(e)\mathbf1_{(d,e)\mid N}}{[d,e]}
\]

的双 Dirichlet 级数提出 \(1/(\zeta(1+s)\zeta(1+t))\)，余积 \(G\) 的局部因子为

\[
\frac{1-p^{-1-s}-p^{-1-t}
+\mathbf1_{p\mid N}p^{-1-s-t}}
{(1-p^{-1-s})(1-p^{-1-t})}.
\]

于是

\[
G(0,0)=\mathfrak S(N)
\ge2\prod_{p>2}(1-(p-1)^{-2})>0.
\]

在 \(\Re s=\Re t=-1/\log L\) 绝对系数和为 \(L^{O(1)}\)，坏素数在 \(L^2\) 分割。因此 \(G\) 的任一指标 \(>X^{.1}\) 的尾可忽略。

余下逐边用经典 PNT 的

\[
\sum_{j\le y}\frac{\mu(j)}j\log(y/j)
=1+O_A(\log^{-A}y)
\]

及无对数版主项 0。

故小方块主项如上，\((R,D]^2\) 主项为 \(o(X)\)，因每边在两个端点相减，额外常数乘无对数版。

#### 第 3 步　[本文推导，依赖已知 DFI] 删除中央方块

删除 \(P\star P\) 中 \((R,D]^2\)。

写

\[
d=ku,\quad e=kv,\quad k=(d,e)\mid N,\quad M=N/k.
\]

正解数减 \(M/(uv)\) 恰为

\[
1-\langle M\bar u/v\rangle-\langle M\bar v/u\rangle ,
\]

尖括号取 \((0,1]\) 中代表，整数取 1，由两变量最小正余数即得。

- \(k>X^{.01}\) 平凡总误差 \(\ll D^2L^2X^{-.01}\)。
- 其余按正负拆权并分层，应用 [Erdős–Turán 不等式](https://doi.org/10.3792/pjaa.64.27) 控制两个锯齿，截到 \(X^{.005}\)，截断费 \(\ll D^2L^2X^{-.005}\)。

在倍区间 \(u\asymp U,v\asymp V\) 上，[DFI 定理 2](https://www.math.ucla.edu/~wdduke/preprints/bilinear.pdf) 对第 \(h\) 频给

\[
\ll L^2\sqrt{UV}
(hM+UV)^{3/8}(U+V)^{11/48+\epsilon}.
\]

用 \(U,V\ll D/k\)，按 \(1/h\) 求和，连同 \(k\) 总指数至多

\[
.502+1.005(3/8)+.502(11/48)
=0.993916\ldots
\]

另计任意小指数损失。

| 误差来源 | \(X\) 的指数，不计对数 |
|---|---:|
| 小除数 CRT | 0.998 |
| 大公因子删除 | 0.994 |
| 锯齿截断 | 0.999 |
| DFI 非零频 | 0.993917 |

结合第 2 步，整块 \(o(X)\)。

#### 第 4 步　[猜测，最脆弱] 长格线色散

余下两盒满足

\[
ab\le\frac{4X^2}{DR}=4X^{.999},
\]

故

\[
H\ge X^{.001}/4.
\]

这是长度上限的尺度，截边后可更短。每行至多 \(2H+1\) 点，对角总费

\[
\ll X^{.999}L^5.
\]

此处要证 (K)。前面所有步骤都没有证明它。

#### 第 5 步　[已知，Cauchy] 回到指定偶数

有

\[
\sum H\ll XL^2\sum_{g\mid N}1/g\ll XL^3,
\]

故

\[
\begin{aligned}
|\sum T|^2
&\le(\sum H)
\left(\mathcal O_N+O(X^{.999}L^5)\right)\\
&=o(X^2).
\end{aligned}
\]

代回第 1 步，去掉 1 及指数至少 2 的素数幂只损 \(O(\sqrt X L^3)\)，得到所称渐近式。

---

### 三、离靶子多远

#### FI 渐近筛的完整条件

已核对 [Friedlander–Iwaniec 原文](https://arxiv.org/pdf/math/9811186) §§1、9。

这里改用 \(x=N-1,\ l=\log x\)，FI 水平记 \(D_f\)。

令

\[
a_m\ge0,\quad A(t)=\sum_{m\le t}a_m,
\]

\[
A_d(t)=\sum_{\substack{m\le t\\d\mid m}}a_m
=g(d)A(t)+r_d(t).
\]

**定理 1** 要平方自由支撑及下列条件。

- 增长与粗界

\[
A(x)\gg A(\sqrt x)l^2,
\]

\[
A_d(x)\ll\tau(d)^8 A(x)/d
\qquad(d\le x^{1/3}).
\]

- \(g\) 乘性，满足

\[
0\le g(p)<1,\qquad g(p)\ll1/p,
\]

\[
\sum_{p\le y}g(p)=
\log\log y+c_0+O((\log y)^{-10})
\quad(y\ge2).
\]

- Type I 水平和误差

\[
x^{2/3}<D_f<x,
\]

对每个 \(t\le x\) 有

\[
\sum_{d\le D_f}\mu^2(d)|r_d(t)|
\le A(x)l^{-2^{22}}.
\tag{R}
\]

- Type II 条件 (B)

取 \(\delta,\Delta\ge2\)，对所有

\[
\frac{\sqrt{D_f}}{\Delta}<Y<
\frac{\sqrt x}{\delta},
\qquad 1\le C\le x/D_f,
\]

要

\[
\sum_m\left|
\sum_{\substack{Y<n\le2Y\\mn\le x}}
a_{mn}\mu(mn)
\sum_{\substack{j\mid n\\j\le C}}\mu(j)
\right|
\le A(x)l^{-2^{22}}.
\tag{B}
\]

结论为

\[
\sum_{p\le x}a_p\log p
=
A(x)\prod_p\frac{1-g(p)}{1-1/p}
\left(1+O_g\left(
\frac{\log\delta}{\log\Delta}
\right)\right).
\]

得到小相对误差才要求该比值趋零并控制常数。

**原反射权要用定理 2。** 撤平方自由支撑，另要

\[
0\le g(p^2)\le g(p),\qquad
g(p^2)\ll p^{-2},
\]

\[
\sum_{m\le x}a_m^2\le x^{-2/3}A(x)^2.
\]

以 (R3) 替换 (R)，即 \(B=l^{2^{24}}\)，每个 \(t\le x\) 有

\[
\sum_{\substack{d<D_fB^2\\d\ {\rm cubefree}}}
|r_d(t)|\le A(x)B^{-2}.
\tag{R3}
\]

其余不变。

#### 对反射序列逐项检查

对 \(a_m=\Lambda(N-m)\) 或素数指示，取

\[
g(d)=\frac{\mathbf1_{(d,N)=1}}{\varphi(d)}.
\]

| FI 条件 | 状态 |
|---|---|
| 非负性、增长 | 已知 |
| 粗除数界 | 已知 |
| 二次矩 | 已知 |
| 局部 \(g(p),g(p^2)\) | 已知 |
| 素数和正则性 | 固定 \(N\) 成立，统一性需补 |
| 平方自由支撑 | 不成立，改用定理 2 |
| (R3) | 缺 |
| (B) | 缺 |

增长、二次矩、局部界由 PNT、[Brun–Titchmarsh](https://arxiv.org/pdf/2404.01003) 及单列素数幂得到。

固定 \(N\) 的素数和条件成立，但 \(N\) 取小素数连乘时误差不一致，不能直接套 \(O_g\)。

BV 给至 \(x^{1/2}/l^C\)，按所需节省选大 \(C\)，到 (R3) 差超过 \(1/6\) 个指数。(B) 亦缺。

例如取

\[
D_f=x^{.70},\qquad
\Delta=x^{.01},\qquad \delta=l^2,
\]

需

\[
x^{.34}<Y<\sqrt x/l^2,\qquad
C\le x^{.30}.
\]

对 \(1+\lambda\)，\(C=1\) 时平方自由乘积上内项为 \(1+\mu(mn)\)，无负项，总量 \(\gg x\)。取 \(m\le x/(2Y)\)，平方自由互素对有正密度，带符号和由 PNT 去互素后消去。

#### 候选估计与已知工具的距离

(K) 绕过 FI 高水平及全套 \(C\)，代价是逐点

\[
\sum T^2/H\ll X/L^4,
\]

逐行平凡仅 \(O(XL^7)\)。

尤其 \(a=b=1\) 已要求带两对数的反射 \(\mu\mu\) 和

\[
\ll X/L^2.
\]

未找到覆盖该权和范围的逐点定理。

---

### 四、阳性对照与自检

#### 平均版的推导

固定 \(X\) 和两盒，对任意 \(K>0\) 有

\[
\boxed{
\sum_{X\le N\le2X}
\sum_{\rm 行}T^2/H
\ll_K X^2/L^K.
}
\]

取 \(a\asymp A,b\asymp B,\ Y=2X/A,Z=2X/B\)，倍区间左端为 \(A,B\)。

先把两权截到盒与 \(d\le Y,e\le Z\) 的交，再用平方非负把 \(N\) 放至全体。

展开后非对角为两截断权自相关

\[
C_Y(hb/g)C_Z(ha/g)
\]

之和，其中 \(C_Y(r)=\sum f(d)f(d+r)\)。

[Davenport 界](https://arxiv.org/pdf/1412.2237)、分部求和、Parseval 给

\[
\sum_r|C_Y(r)|^2\ll_J Y^3/L^J,
\]

故重新选择指数后

\[
\sum_{r>0}\tau(r)|C_Y(r)|
\ll_J Y^2/L^J.
\]

固定 \(g\)，按 \(r=hb/g>0\) 合并至多 \(\tau(r)\) 次，另一边平凡。代入 \(1/H\) 共

\[
\begin{aligned}
&\ll_J \frac{AB}{gX}\frac A g
ZL^2Y^2 L^{-J}\\
&\ll X^2 L^{2-J}/g^2.
\end{aligned}
\]

负移同理。对角用第 4 步，求和即得。

故例外数

\[
\ll_K X/L^K.
\]

**放宽 \(N\) 正是不能倒推逐点的地方。**

#### 自检表

| 条目 | 回答 |
|---|---|
| 0．U 在哪一步失效 | 修复卷积后库 U 仍以至少一个对数的差距违反 (K)。 |
| 1．假权 | 两种假权和 U 均过不了第 1 步真卷积检验。 |
| 2．半素数 | \(\mu*\log\) 在不同素数之积上精确为零，平方已计入去幂。 |
| 3．相位 | \(ad+be=N\) 保留完整相位，未用被否定的矩界或上确界。 |
| 4．孤例 | 只有逐点 (K) 能在此链中排孤例，平均版不能。 |
| 5．模数范围 | BV 只用至 \(R\)，中央方块用任意系数 DFI，无光滑模外推。 |
| 6．循环论证 | (K) 测同一行不同点，已扣对角，可独立证平均版，未引入正性或 Li–Liu 谱假设。 |
| 7．显式阈值 | 无显式阈值，未接有限段。 |

---

### 五、首个检验已做

使用 `probe.py`，单线程，种子 \(N\)。

对 \(p>D\) 用随机正负号乘 \(\log p\) 作增量，同一互补素数对强制反号，其余独立，另做全独立对照，各 8 次。小素数保持原权。

这是模拟，未构造库的低偏差 U。

#### 最长行的非对角值

| \(N\) | 真 \(J\) | 零配对均值 | 独立均值 |
|---|---:|---:|---:|
| \(2^{18}\) | 0.001616 | 1.735419 | 0.029065 |
| \(2^{20}\) | −0.000361 | 1.856686 | 0.000035 |
| \(2^{22}\) | 0.000643 | 1.763552 | 0.005210 |

#### \(2^{18}\) 全格线检验

| 权重 | 含对角二次矩除以 \(N\) | 对角除以 \(N\) | \(\mathcal O_N/N\) |
|---|---:|---:|---:|
| 真权 | 0.162125 | 0.156658 | **0.005467** |
| 零配对均值 | 17.335787 | 15.571250 | **1.764538** |
| 独立均值 | 15.363961 | 15.418662 | **−0.054701** |

总和另用直接除数卷积核对。

初版平方倍数筛步长有误，已修正并用前万项除数恒等式等复核，表中均为重跑值。

**分辨通过，但信号集中在最长行。**

另测六行，在 \(2^{22}\) 的同归一化非对角和，真值 0.001424、零配对均值 −0.000885。

对这些二次幂，增量协方差在首行直接读到互补素数对，因为 \(p>D\) 不可能同时除 \(d,e\)，而

\[
p+q=N,\qquad p\mid d,\quad q\mid e,\quad d+e=N
\]

迫使 \(d=p,e=q\)。

故不能据此推断一般行相消，也不能将这次数值分辨作为 (K) 成立的证据。

---

### 六、这个社区为什么至今没打下二元哥德巴赫

[Bombieri 渐近筛的 Ford 说明](https://arxiv.org/pdf/math/0401215) 中 \(\Lambda_k,\ k\ge2\) 留有合数。

[FI 四次型](https://arxiv.org/pdf/math/9811185) 有高斯整数实特征，[Heath-Brown 三次型](https://doi.org/10.1007/BF02392715) 有 \(x+y\sqrt[3]2\) 的理想分解。

固定和嵌入分裂环的范数是 \(p(N-p)\)，迹固定后只余一维。矩阵能处理逆元，不能把四个 Möbius 值拆成独立特征。

Linnik 式色散平方后仍卡在指定 \(N\) 的非对角。

本候选绕过了 FI 超过 \(2/3\) 的 Type I 要求，也避免逐一证明六格余项。留下的障碍是同一条固定行列式曲面上的四点乘法符号相关。

**深攻建议**　先攻最长行。若只能获得目标平均，不升级为终局路线。

---

### 七、文献覆盖说明

**[已打开]**

- [Friedlander–Iwaniec，Asymptotic sieve for primes](https://arxiv.org/pdf/math/9811186)，定理 1、2 及相关条件。
- [Friedlander–Iwaniec，The polynomial X²+Y⁴ captures its primes](https://arxiv.org/pdf/math/9811185)。
- [Heath-Brown，Primes represented by x³+2y³](https://doi.org/10.1007/BF02392715)。
- [Duke–Friedlander–Iwaniec，Bilinear forms with Kloosterman fractions](https://www.math.ucla.edu/~wdduke/preprints/bilinear.pdf)，定理 2。
- [Bettin–Chandee](https://arxiv.org/pdf/1502.00769) 引言，交叉核对 DFI 指数。
- [Huang–Li](https://arxiv.org/pdf/2005.03811)、[Ford](https://arxiv.org/pdf/math/0401215)、[Ford–Maynard](https://arxiv.org/pdf/2407.14368) 相关段落。
- 上文引用的 BV、Brun–Titchmarsh、Davenport、Erdős–Turán 相关文献。
- 本地任务书、共同说明、入场表、现状整理、D/E 摘段、ROADMAP、gaps、上述 Lean 声明及 `FrontierGrhMinorFloor`、`FrontierGrhDeepEquivalence`、`FrontierGrhMediumZones`、`RedTeamALiouvilleFamilyShadow` 相关段落。未运行或构建快照。

**[只看到摘要]** 无仅据摘要采用的结论。

**[凭记忆，未核原典]** PNT 标准推论、Vaughan／Heath-Brown 恒等式、Linnik、Bombieri、Pan、Davenport 原作。相关引用采用已打开的文献或直接推导。未核外部 GRH 声明。

---

## 本次创建的全部文件

均位于指定的 `钥匙工坊\ws\K06` 工作目录。

| 文件 | 内容 |
|---|---|
| [结果.md](./结果.md) | 中文完整研究报告 |
| [probe.py](./probe.py) | Möbius 筛、反射格线、随机对照及直接卷积交叉检验 |

**最终判断：候选通过首轮分辨性检验，逐点核心估计 (K) 仍未证明。**