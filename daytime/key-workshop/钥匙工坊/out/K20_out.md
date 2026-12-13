# K20｜固定和直线的带符号四环

**结论：保留一把有条件候选，未证 hDeep。**

本轮得到三项结果。

- 推出一个针对六个 Type II 格子的统一充分条件，并将其中近行、近列四环的归一化贡献压到 \(n^{-1/32+o(1)}\)。
- 给出二次特征反例，排除任意有界内权版本。即使近四环很小，远四环仍能产生常量级贡献。
- 给出 U 模型与真素数权的定量分离，明确乘法分解在哪一步不可替换。

建议只追实际算术权的远四环，先做 B22。下文推导未经 Lean 机检。

---

## 一句话钥匙

把短因子作行、列标号，长因子的直线关联逐项扣掉同一宽弧，用矩阵四阶能量同时控制外层所有权，只求相隔远的矩形有符号抵消。

## 一、五项入场要求

### 1. 打哪个缺口

下述估计 (R) 满足

\[
(R)\Longrightarrow
\text{六格绝对值均为 }o(n)
\Longrightarrow \mathrm{hDeep}.
\]

其中 B33 得到的比所需单侧界强。

按任务采用 `FrontierGrhMediumZones.lean:2759` 的 GRH，即每个非零自然数模 \(q\)、每个 `DirichletCharacter ℂ q`，若

\[
0<\Re s<1,\qquad L(s,\chi)=0,
\]

则 \(\Re s=1/2\)。

该表述与 `FrontierGrhMinorFloor` 的前提一致。经该桥、主弧正下界和 Fourier 系数恒等式推出充分大偶数的本体。

### 2. 奇偶信息从哪来

\[
\Lambda=\mu*\log
\]

使长因子权只能是 \(\Lambda\) 或短除数和

\[
c(x)=-\sum_{\substack{d\mid x\\d\le u}}\mu(d),
\qquad u=\lfloor n^{1/16}\rfloor.
\]

这两类权在同一个 \(n\) 的四条直线上重复出现。(R) 要利用其符号和乘法来源。

### 3. U 和假权在哪一步失效

第 1 步的深弧均方逼近 (P) 在 \(2\log p\,1_U(p)\) 上误差为

\[
(1+o(1))n\log n,
\]

在 \(1+\lambda\)、\(1-\lambda(m)\lambda(n-m)\) 上也为 \(\gg n\log n\)。证明见首检。

若另把假权乘在素数权上，素数点处与 \(\mu*\log\) 的差绝对值为 \(\log p\)，第 1 步的精确恒等式已断。

### 4. 阳性对照

下述行估计的同一特征展开可重得 GRH 下例外集

\[
O_\epsilon(X^{1/2+\epsilon}).
\]

推导附后。

### 5. 首个可检验目标

对全部充分大偶数测 (P) 及近四环，对 \(n=2\ell^2\)、\(\ell\) 奇素数另测特征权。

- **成功信号**为真权 (P) 有幂省、U 不省、近四环 \(o(1)\)。
- **失败信号**为真权近项本身达到常量，届时必须修改分割。
- 若特征权远项达到常量，淘汰任意有界内权版本。
- 实际权远项沿任一子列有正常量下界，也足以判死 (R)。

---

## 二、论证骨架

记

\[
R=\lfloor n^{1/3}\rfloor,\quad
Q=\lfloor\log_2(n+2)\rfloor^2,\quad H=256RQ.
\]

令 \(W\) 为模 \(r\le R\) 的既约分数半径 \(H/(rn)\) 的弧并，\(D=\mathbb T\setminus W\)。

以下 \(\ll_*\) 允许 \(n^{o(1)}\) 损失，\(e(t)=e^{2\pi it}\)。

### 第 1 步 [已知恒等式，本文估算]

置

\[
T(m)=\sum_{\substack{ax=m\\a,x>u}}c(a)\Lambda(x),
\qquad
S_f=\sum_{1\le m\le n}f(m)e(m\alpha),
\]

且 \(w=1_{\mathbb P}\log\)。有

\[
\boxed{
P(f)=\int_D|S_f-S_T|^2,\qquad
P(w)\ll_* n^{11/12}.
}
\tag{P}
\]

确实，\(a>u\) 时

\[
c(a)=\sum_{\substack{d\mid a\\d>u}}\mu(d).
\]

由 \(\log=1*\Lambda\) 展开得

\[
\Lambda-T
=\Lambda_{\le u}
+\mu_{\le u}*\log
-\mu_{\le u}*1*\Lambda_{\le u}.
\]

步长 \(d\le u^2\) 的几何和在 \(D\) 上有

\[
\|d\alpha\|>H/n,
\]

平方积分 \(\ll n/H\)，对数权用分部求和。三角不等式给 \(u^4n/H\)，高次素数幂另费 \(\ll_*\sqrt n\)。

对应库中 `FrontierDeepMangoldtSwap`、`FrontierVaughanType1Elimination`。

**这里是第一次不可替换地使用 \(\Lambda=\mu*\log\) 的地方。**

### 第 2 步 [已知拆格，本文重排]

按原 \(a\) 以 \(u,n^{1/4},R,n^{2/3}\) 为界，第四列四格沿用库证。

前三带若 \(a>\sqrt n\) 就交换 \(a,x\)，保留原带限制。重新记外标为 \(a\sim A\)（二进区间），内标为 \(x\in I_a\subset[1,n/a]\)，内权 \(v=\Lambda\) 或 \(c\)，外权相应为 \(c\) 或 \(\Lambda\)。

于是

\[
u<a\le\sqrt n.
\]

删去 \((a,n)>n^\rho,\ \rho=1/256\) 的行。按 \(d\mid n\) 求和有

\[
\sum_{a\ {\rm 删}}1/a\ll_* n^{-\rho}.
\]

乘积重数至多除数函数，Parseval 给删项平方范数 \(\ll_* n^{1-\rho}\)。列同理。

### 第 3 步 [本文恒等式]

对另一块 \(b\sim B,y\in I_b\)，令

\[
F_a(\alpha)=\sum_{x\in I_a}v(x)e(ax\alpha),
\]

\[
\boxed{
M_{ab}={\sqrt{AB}\over n}
\left(
\sum_{ax+by=n}v(x)v'(y)
-\int_W F_a F'_b e(-n\alpha)\,d\alpha
\right).
}
\]

内标始终限于各自区间。

这就是点 \((x,y)\) 与直线 \(ax+by=n\) 的关联，保留了指定相位。

B22 大素数 \(x,y>\sqrt n\) 不同时，等价于

\[
a\equiv n\bar x\pmod y,\qquad b=(n-ax)/y,
\]

还须检验区间。这里直接处理整格。

外权二范数分别 \(\ll_*\sqrt A,\sqrt B\)，故格内块贡献

\[
\ll_* n\|M\|_{\mathrm{op}}.
\]

### 第 4 步 [本文推导，依 GRH]

得到行能量界

\[
\boxed{
\sum_b|M_{ab}|^2
\ll_* n^{2\rho}/A+n^{-1/3}.
}
\tag{L}
\]

列亦然。

**全圆部分。** 每条直线至多 \(1+n(a,b)/(ab)\) 个整点。有点必 \((a,b)\mid n\)，故得首项。

**宽弧主部。** 写 \(\alpha=h/r+\beta\)，充分大时各弧互不交。以

\[
V_a=\int_{I_a}e(at\beta)\,dt
\]

乘下列系数近似 \(F_a\)：

\[
m_a(r)=
\begin{cases}
\mu(s)/\varphi(s),\quad s=r/(a,r)&(v=\Lambda),\\
-\displaystyle\sum_{\substack{d\le u\\r\mid ad}}\mu(d)/d
&(v=c).
\end{cases}
\]

两者均 \(\ll_*(a,r)/r\)。

先求和 \(h\) 得 Ramanujan 和 \(c_r(by-n)\)，利用

\[
\sum_{y\le n/b}|c_r(by-n)|
\ll_* (n/b)(b,n),
\]

\[
\int |V_a|\,d\beta\ll_*1/a
\]

（积分限该弧）。

前式由

\[
\sum_{\substack{d\mid r\\d\mid by-n}}d
\]

计同余解及 \(r\le n/b\) 得。再用

\[
\sum_{r\le R}(a,r)/r\ll_*1,
\]

主部每元 \(\ll_*n^\rho/\sqrt{AB}\)。

**宽弧误差。** 余部 \(E_a=F_a-m_aV_a\) 满足

\[
\int_W|E_a|^2\ll_* (n/A)n^{-1/3}.
\]

对 \(c\)，因 \(ad|\beta|<1/(2r)\)，非共振几何和按 \(adh\bmod r\) 求平方和 \(\ll r^2\)，重数至多 \((ad,r)\)，共振项和积分差 \(O(1)\)。故总费

\[
\ll_*u^2HR^2/n\ll_*n^{1/8}.
\]

对 \(\Lambda\)，在 \(x\asymp X\) 子段 \(J\) 用

\[
G_\chi(z)=\sum_{x\in J}\Lambda(x)\chi(x)e(zx/X)
-1_{\chi=\chi_0}\int_J e(zt/X)\,dt,
\]

\[
\int_{-Z}^Z|G_\chi(z)|^2dz\ll_*X(1+Z).
\]

细证如下。对 \(q,Z\le n,\ |t|\le n^3\)，把上式加性相位换成 \((x/X)^{it}\)，差为 \(\ll_*\sqrt X\)。

用 [Tao 讲义 §2、练习 45](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) 的局部对数导数界，对扭曲和直接作截断 Perron，半整数端点、高度 \(n^{10}\)，对 \(-L'/L(s-it,\chi)\) 的积分移线至

\[
\Re s=1/2+1/\log n.
\]

新路径上对数导数 \(\ll\log^2 n\)，主极点恰给积分，端点调整费 \(O(1+\log n)\)。

在 \(v=x/X\) 上乘一个在 \([1,2]\) 恒等于 1 的光滑截断，作 Mellin 反演。核

\[
\int\psi(v)e(zv)v^{-it}\frac{dv}{v}
\]

在 \(|t|>100(1+Z)\) 快减，取支撑 \([1/2,3]\)。其余用 \(z\) 的 Fourier Plancherel 和 \(\log v\) 的 Plancherel 即得上式。

类似地逐点有

\[
|G_\chi(z)|\ll_*\sqrt{X(1+|z|)}.
\]

以模 \(s\) 的特征展开 \(e(ahx/r)\)，系数平方和为 1，非单位素数幂费 \(\ll_*1\)。对 \(h\) 正交，取

\[
z=aX\beta,\qquad Z=aXH/(rn),
\]

每个 \(r\) 的积分费 \(\ll_*r(1+Z)/a\)，合计 \(\ll_*(R^2+RH)/a\)，得到所需估计。

最后

\[
\left\|\sum_b z_bF'_b\right\|_2^2
\ll_* (n/B)\sum|z_b|^2
\]

由除数重数得，与余部配对即证 (L)。

### 第 5 步 [本文推导]

展开

\[
\mathcal C=\operatorname{tr}((MM^*)^2)
\]

\[
=\sum_{a,a',b,b'}
M_{ab}\overline{M_{a'b}}
M_{a'b'}\overline{M_{ab'}}.
\]

令 \(K=n^{1/64}\)。

对 \(|a-a'|\le K\) 先求和两列再用 (L)，即使逐乘积取绝对值也至多

\[
\begin{aligned}
&\ll_* AK(n^{2\rho}/A+n^{-1/3})^2\\
&\ll_* n^{-1/32}.
\end{aligned}
\]

近列同理，故并集可删。

这里用了

\[
n^{1/16}\ll A,B\le\sqrt n.
\]

**交换长短因子很关键。**

### 第 6 步 [新，需证，最脆弱]

只对第 2 步实际内权、区间和每个大偶数，证明某个固定 \(\eta>0\) 下

\[
\boxed{
\mathcal C_{\ |a-a'|>K,\ |b-b'|>K}
\ll_* n^{-\eta}.
}
\tag{R}
\]

这是带符号的四条线关联，不能先去掉各自宽弧减项。

由

\[
\|M\|_{\mathrm{op}}^4\le\mathcal C,
\]

块节省指数为

\[
\frac{\min(\eta,1/32)}4,
\]

另有删行损失界 \(O_*(n^{1-\rho/2})\)。

每格 \(O(\log^2 n)\) 块，任何固定幂省都够。

`FrontierType2MatrixBridge` 按两次替换及十格重数 \(2+16=18\) 分配 \(\epsilon/18\)，仅 B33 允许单侧。

---

## 三、离靶子多远

### 3.1 直接关联界差多少

实平面 [Szemerédi–Trotter 界，见 Warren–Wheeler 定理 1](https://arxiv.org/pdf/2107.12286) 对 \(AB\) 条线和约 \(n^2/(AB)\) 个点给

\[
n^{4/3}+AB+n^2/(AB).
\]

相对全部点线对有省，相对逐乘积取除数的 \(n^{1+o(1)}\) 无省，混合幂项还差 \(1/3\) 次幂。

库 `Type2FixedTargetReciprocalError` 的 \(125/128\) 只管删除，`Type2B22IntermediatePrimeGap` 还处理了 \(n^{2/5}\) 内不同大素数的宽弧近项。这里近的是外标。

本文 (L) 加除数算子界 \(\|M\|_{\rm op}\ll_*1\) 只给

\[
\mathcal C\ll_*1+\min(A,B)n^{-1/3}.
\]

| 区域 | 本文可得四环上界 | 所需 |
|---|---:|---:|
| B22 | \(n^{o(1)}\) | \(n^{-\eta+o(1)}\) |
| 最平衡 B33 | \(n^{1/6+o(1)}\) | \(n^{-\eta+o(1)}\) |
| 近行或近列 | \(n^{-1/32+o(1)}\) | 已够 |

B22 要把零指数降到负数，最平衡 B33 从 \(n^{1/6}\) 起。未查到实际权 (R) 的现成界。

### 3.2 Huang–Li 扭曲水平

[Huang–Li §1、推论 1](https://arxiv.org/pdf/2005.03811) 要

\[
f(m)=\Lambda(m)\mu(N-m)
\]

满足

\[
\sum_{q\le N^{1/2+\delta}}\max_{y<N}\max_{(h,q)=1}
\left|
\sum_{\substack{m\le y\\m\equiv h(q)}} f(m)
-\frac{\sum_{m\le y}f(m)}{\varphi(q)}
\right|
\ll_C\frac{N}{\log^C N}.
\]

在 \(q\asymp N^{1/2+\delta}\) 平均每模预算为

\[
N^{1/2-\delta}/\log^C N.
\]

平衡 \(m=ax,\ a,x\asymp\sqrt N\) 时，\(x\equiv h\bar a\bmod q\) 每行至多一项。若容许针对单个模和余类自由选取有界权，可沿匹配逐边抵消 \(\mu(N-ax)\) 的符号，故靠关联数看不到相消。

还需控制中心项和全部截点。

[Bourgain–Garaev 定理 3](https://arxiv.org/pdf/1309.1124) 虽准合数模，估计的是两段逆元乘积的加性相位且频率互素，未给上述扭曲。

取 \(\theta=1/2-\delta\)，普通侧由 BV 足够。扭曲侧连同形的 \(1/2\) 都未在此得到。(R) 也未推出它。

---

## 四、自检表

| 编号 | 自检结论 |
|---|---|
| 0 | U 在 (P) 失败，证明见下。 |
| 1 | 三种假权均过不了第 1 步，几何恒等式本身不排假。 |
| 2 | 半素数由卷积恒等式精确消掉，高次幂独立用平方范数扣除。 |
| 3 | 始终保留 \(e(-n\alpha)\)，矩阵四环不等于深弧 \(\int|S|^4\)，未用禁界。 |
| 4 | (R) 逐偶数要求，阳性对照不能排除孤例。 |
| 5 | 两侧同一 \(n,W\)，未从素模外推合数模或从单项外推配对。 |
| 6 | (R) 控制所有外向量，未预设正性或 Li–Liu 假设，代价是可能过强。 |
| 7 | 无显式阈值，接不上 ROADMAP 的 \(4\cdot10^{18}+32768\)。 |

---

## 五、首检已做（解析）

### 5.1 U 的对照值

取

\[
g=(2\,1_U-1)w.
\]

由 `RedTeamALiouvilleFamilyShadow` 的区间余类界，分部求和后每类带 \(\beta\) 的和

\[
\ll_* n^{1/4}(1+n|\beta|).
\]

对全部分子正交得

\[
\begin{aligned}
\int_W|S_g|^2
&\ll_*n^{-1/2}
\sum_{r\le R}r^2(H/r)^3\\
&\ll_*n^{1/2}.
\end{aligned}
\]

全圆为

\[
\sum_{p\le n}\log^2p\sim n\log n.
\]

结合 (P) 得

\[
\boxed{P(2w1_U)\sim n\log n.}
\]

对有界假权，全圆能量 \(O(n)\)，而

\[
\int_D|S_w|^2
\ge(2/3-o(1))n\log n.
\]

后者由第 4 步取 \(a=1\)，主部宽弧能量至多

\[
n\sum_{r\le R}\frac{\mu^2(r)}{\varphi(r)}
\sim n\log R.
\]

这里 Dirichlet 级数除以 \(\zeta(1+s)\) 后 Euler 积在 \(s=0\) 处绝对收敛、值 1。

反三角不等式即得分离。

| 权 | 与同一 \(T\) 的深弧平方误差 |
|---|---:|
| 真素数 \(w\) | \(\ll_*n^{11/12}\) |
| U 模型 \(2w1_U\) | \(\sim n\log n\) |
| \(1+\lambda\) | \(\gg n\log n\) |
| \(1-\lambda(m)\lambda(n-m)\) | \(\gg n\log n\) |

因此该检验具有分辨力。

### 5.2 同尺度对比

在下述方块先把内权换成 1。

由 (P) 的几何和界，每行深弧能量 \(\ll n/H\)，所以

\[
|M_{ab}|\ll A/H,
\]

绝对四环总量

\[
\ll A^8/H^4=o(1).
\]

### 5.3 反例：任意有界内权版被淘汰

取

\[
n=2\ell^2,\qquad A=B\asymp n^{1/14},
\]

其中 \(\ell\) 为奇素数。

两侧外标同取 \([A,2A)\)，内权均换成 Legendre 符号 \(\chi\bmod\ell\)，区间 \(u<x\le n/a\)。

外向量取 \(\chi(a),\chi(b)\)。

全圆每个非零贡献同号，因为

\[
\chi(a)\chi(x)\chi(b)\chi(y)
=\chi(ax)\chi(n-ax)=\chi(-1).
\]

正比例互素外标对各有 \(\asymp n/A^2\) 解，沿解步长 \(b\) 与 \(\ell\) 互素，仅

\[
O(1+n/(A^2\ell))
\]

解被抹掉。故归一化全圆算子范数 \(\gg1\)。

宽弧上展开 Gauss 和，非零频率 \(j/\ell\) 平移 \(ah/r\) 后距整数至少 \(1/(\ell r)\)，而

\[
a|\beta|=o(1/(\ell r)).
\]

按间隔 \(1/\ell\) 求和得

\[
|F_a|\ll_*\sqrt\ell\,r.
\]

故行积分

\[
\ll_*\ell HR^3/n\ll_*n^{5/6}.
\]

宽弧矩阵每元 \(\ll_* A n^{-1/6}\)，算子范数

\[
\ll_*A^2n^{-1/6}=o(1).
\]

全圆每元 \(\ll_*1/A\)，故近项

\[
\ll_*K/A=o(1).
\]

于是

\[
\boxed{\mathcal C_{\rm far}\gg1.}
\]

**任意有界内权版确实失败。真权远项未判定。**

这个反例直接说明，乘法特征本身便可能制造指定 \(n\) 的反射相关。单凭乘法结构、集合大小和近对角稀疏性不足以得到 (R)。

### 5.4 阳性复验

对 \([X/2,X]\) 冻结素数和至 \(X\)，在 \(r\le\sqrt X\)、半径 \(1/(3r\sqrt X)\) 的对称弧取 \(a=1\) 主部 \(M_0\)，外面置零。

第 4 步逐点式及特征系数一范数 \(\le\sqrt r\) 给

\[
S_w=M_0+O_*(X^{3/4}).
\]

弧外用 Dirichlet 逼近到 \(O(1/(r\sqrt X))\)，此时主部也仅 \(\ll_*\sqrt X\)。

两者平方积分 \(\ll_*X\)，所以

\[
\int|S_w^2-M_0^2|^2\ll_*X^{5/2}.
\]

延长主部积分至实线并补分母尾，单系数误差

\[
\ll_*
\sum_{r\le\sqrt X}(r,m)\frac{\sqrt X}{r}
+X\sum_{r>\sqrt X}\frac{(r,m)}{r^2}
\ll_*\sqrt X.
\]

故偶数 \(m\) 的主系数为

\[
m\mathfrak S(m)+O_*(\sqrt X)\gg X
\]

（奇异级数见 [Huang–Li 式 (2)](https://arxiv.org/pdf/2005.03811)）。

Bessel 给至多 \(X^{1/2+o(1)}\) 个例外。阳性对照通过，但此处的平均不能解决指定偶数。

---

## 六、这个社区为什么至今没打下二元哥德巴赫

[Elekes 型点线计数所用的 ST 界](https://arxiv.org/pdf/2107.12286) 与 [Rudnev 点平面界](https://arxiv.org/pdf/1407.0426) 控制关联总数，未扣同靶宽弧。

[BGK 的素域乘法子群机制](https://people.math.ethz.ch/~kowalski/small-subgroups.pdf) 需要额外结构。[Shkredov 高阶能量](https://arxiv.org/pdf/1212.6414) 启发了重复指标分离。

本轮严格处理了近项，保留了逐条直线的宽弧减项。反例说明，哪怕近项很小，乘法特征仍可在固定和上锁定符号。

**尚未绕开的障碍是实际算术权的远距离带符号相关。**

如果进入深攻，我建议优先检验 B22 的 (R)。该格现有推导距离目标只差从零指数跨到负指数，且内权均为 \(\Lambda\)，无需同时处理交换因子产生的短除数权。

## 七、覆盖说明

**[已打开]**

- K20 任务书、共同说明、入场表、现状整理、E_out 相关段。
- 库 `ROADMAP.md`、`gaps.json`、上述 Lean 声明及相关证明段。只读，未运行或构建。
- [Huang–Li 原文](https://arxiv.org/pdf/2005.03811)。
- [Bourgain–Garaev 原文](https://arxiv.org/pdf/1309.1124)。
- [Rudnev 原文](https://arxiv.org/pdf/1407.0426)。
- [Shkredov 原文](https://arxiv.org/pdf/1212.6414)。
- [Warren–Wheeler 原文](https://arxiv.org/pdf/2107.12286)，用于核对 ST 表述。
- [Kowalski 的 BGK 证明讲解](https://people.math.ethz.ch/~kowalski/small-subgroups.pdf)。
- [Tao 解析数论讲义](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)。

**[只看到摘要]**

- [Korolev 合数模素数 Kloosterman 和](https://doi.org/10.1070/SM8939) 的检索摘要，原 PDF 跳转，未用作引理。

**[凭记忆，未核]**

初等除数估计、Gauss 和、Perron、Plancherel 等标准工具未逐一核原始文献。未打开 Bourgain 和积、BGK、Elekes、ST 原论文，未独立核验外部 GRH 证明。

---

## 八、创建文件清单

本轮仅创建 **1 个文件**，已回读核对内容。

- [结果.md](./结果.md) — 完整中文研究报告、推导、反例及覆盖说明。

未创建计算脚本或其他辅助文件。首检以解析推导完成。

**最终判定：保留实际权远四环候选，淘汰任意有界内权版本。没有证出 hDeep、Huang–Li 扭曲 EH 或二元哥德巴赫本体。**