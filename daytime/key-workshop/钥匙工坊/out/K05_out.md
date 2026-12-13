# K05｜用互补除数把反射扭曲截到平方根以下

**结论：保留一把候选钥匙。** 本次得到一个窄带估计和一条条件归约，尚缺逐偶数的混合二次矩。未证明整数二元哥德巴赫，也未假定 GRH。窄带估计是本次推导，未经独立审定，不主张文献首创。

完整结果已写入 [结果.md](./结果.md)，数值检验程序为 [check.py](./check.py)。

## 一、一把候选钥匙

**一句话钥匙。** 把函数域证明里的长因子 Möbius 和改写在平方自由补数上，用关于 \(\sqrt m\) 反对称的对数权配对，在窄带内先合并小素因子的符号，再对剩下的短模取二次矩。

### 五项

#### 1．打哪个缺口

固定偶数 \(N\)，令

\[
L=\log N,\qquad W=L^{1/40},\qquad D=\sqrt N e^{-W}.
\]

下文 \(p<N\) 为素数，\(p\nmid N\)，记 \(m=N-p,\ w=\log p\)。\(d\) 只取与 \(N\) 互素的平方自由数。定义

\[
\begin{aligned}
f_d(m)&=(\log(\sqrt m/d))_+,\\
B_d&=\sum_{\substack{p<N\\d\mid m}}w\,\mu(m)f_d(m),\\
H&=\sum_{d\le D}\frac1d,\\
Q^2&=H\sum_{d\le D}d|B_d|^2.
\end{aligned}
\]

候选输入为某固定 \(\eta>0\)，对每个充分大偶数都有

\[
\boxed{Q\le(1-\eta)N\mathfrak S(N)}
\tag{K}
\]

其中

\[
\mathfrak S(N)=\prod_{\ell\ {\rm prime}}
\frac{1-(1+\mathbf1_{\ell\nmid N})/\ell}
{(1-1/\ell)^2}.
\]

**K 单独推出充分大偶数有真素数对。**

这是直接通向本体的另一条路。不声称推出 hDeep 或 [Huang–Li 推论 1](https://arxiv.org/pdf/2005.03811) 的全余类中心化扭曲 EH。

这里仅取 \(p\equiv N\bmod d\)，但**不减均值**，连 \(d=1\) 都要控制。

#### 2．奇偶性信息从哪里来

写 \(m=dk\)，则

\[
\mu(m)=\mu(d)\mu(k)\mathbf1_{(d,k)=1}.
\]

所需对象是同一个 \(N\) 下的 \(\mu(k)\) 对 \(N-dk\) 素数权的相关。平方展开后非对角项含

\[
\mu(k)\mu(k')w(N-dk)w(N-dk'),
\]

其中 \(w(x)=\mathbf1_{\mathbb P}(x)\log x\)。

这给出可直接攻击的乘法结构。单边余类频数没有这些符号。

#### 3．在 U 模型上的失效步骤

第一步的必要校验为

\[
\sum_{\substack{r<N\\r\ {\rm prime}}}
|w_V(r)-(\mu*\log)(r)|=o(N),
\qquad w_V=Vw.
\]

真权左边为零。这是用同一套 Möbius 系数重建右端素数权所必需的检验，不能单靠它判定反射相消。

对于

\[
V=2\mathbf1_U,\quad 1+\lambda(r),\quad
1-\lambda(r)\lambda(N-r),
\]

权重在每个素数上都取 0 或 2，故左边均为 \(\sim N\)。直接把裸 \(1+\lambda\) 当权，在素数上也为零。

还可以让 U 通过第一步，再看 K 在哪里破裂。

两端同换 \(V=2\mathbf1_U\)，保留平方自由指示，令

\[
\nu_V(r)=
\begin{cases}
1-2V(r),&r\text{ 为素数},\\
\mu(r),&\text{其他}.
\end{cases}
\]

把下文恒等式中的 \(\mu(m)\) 换成 \(\nu_V(m)\)，小除数系数 \(\mu(d)\) 不换，恒等式仍精确。

此时第四步必有

\[
Q_U\ge(1-o(1))N\mathfrak S(N),
\]

与 K 矛盾，证明见下。

只把第一端换成 U 会误测 \(U+\mathbb P\)。

#### 4．阳性对照

[Sawin–Shusterman，预印本 §6](https://arxiv.org/pdf/1808.04001) 式 (6.22) 正好对固定短因子 \(M\) 估计

\[
\sum_g\mu(g)\Lambda(a+Mg).
\]

长因子一侧有幂节省，另一侧用推论 5.3，合成定理 6.3。下文区分其次数范围。

#### 5．首个可检验目标

取

\[
N=2^j+h,\qquad j=20,22,24,\quad h=0,2,8,
\]

检验第三、四步的

\[
\frac{Q+C}{A}<1.
\]

- **成功信号**：真权全部通过，零配对子集全部失败。
- **失败信号**：真权达到 1 就修改有限尺度方案，若零配对也通过则公式或实现有误。
- 有限失败本身不反驳渐近 K。

---

## 二、论证骨架

### 第一步 [已知恒等式，直接推导]

令

\[
F=\sum_{\substack{d\le D\\d\mid m}}\mu(d)f_d(m),
\qquad
G=\sum_{\substack{d>D\\d\mid m}}\mu(d)f_d(m).
\]

对平方自由 \(m>1\)，将 \(d,m/d\) 配对，用 \(\sum_{d\mid m}\mu(d)=0\) 得

\[
\boxed{w(m)=(\mu^2(m)-\mu(m))(F+G).}
\]

因为

\[
\sum_{d\mid m}\mu(d)\log(\sqrt m/d)=\Lambda(m).
\]

非平方自由时两侧都为零，\(m=1\) 也成立。

若 \(m\) 为素数则 \(F+G=\tfrac12\log m\)，故上面的双端替换成立。

### 第二步 [已知输入，推导]

有

\[
A=\sum_p w\,\mu^2(m)F
=(\mathfrak S(N)+o(1))N.
\]

在 \(m<D^2\) 去掉正部造成的总误差

\[
\ll D^2L^3=o(N).
\]

展开

\[
\mu^2(m)=\sum_{b^2\mid m}\mu(b),
\]

截在 \(Z=L^{20}\)。大平方只涉及 \(\ll N/Z\) 个整数，由

\[
\sum_{m\le N}\tau^2(m)\ll NL^3
\]

和柯西得 \(o(N)\)。

小平方用 [Vaughan §1 的 Bombieri–Vinogradov](https://personal.science.psu.edu/rcv4/Bombieri.pdf) 和分部求和，模 \([d,b^2]\le DZ^2\)，重数至多 \(\tau^2\)，用柯西与平凡余类界吸收任意固定对数损失，参见 [Huang–Li §3.1、引理 1–2](https://arxiv.org/pdf/2005.03811)。

主项延回全部 \(b\) 的尾部由

\[
\sum_{d\le D}\frac1{\varphi([d,b^2])}
\ll\frac{L\tau(b)\log(2bN)}{b^2}
\]

控制。

局部密度在 \(\ell\nmid N\) 时分两种。若 \(\ell\nmid d\) 则排除 \(\ell^2\mid m\)，若 \(\ell\mid d\) 则要求恰好一次，密度分别为

\[
1-\frac1{\varphi(\ell^2)},\qquad \frac1\ell.
\]

主项按 \(d^{-s}\) 的级数为

\[
\prod_{\ell\nmid N}
\left(1-\frac1{\ell(\ell-1)}-\frac{\ell^{-s}}\ell\right).
\]

除以

\[
\prod_{\ell>2}\left(1-\frac{\ell^{-s}}{\ell-1}\right)
\]

后，商在 \(s=0\) 的值是 \(\mathfrak S(N)/\mathfrak S(2)\)。

商系数在 \(\Re s=-1/\log L\) 的绝对和为 \((\log L)^{O(1)}\)，坏素数按 \(\ell\le L\) 和 \(>L\) 分开。卷积时截商系数于 \(\sqrt D\)，尾部指数小，对其余用引理 1 的 \(N=2\) 两式，常数权项消失，负对数项给所求。

对库内 U，每个小平方余类另损失至多 \(O(N^{1/4}L^2)\)，共 \(O(DZ)\) 项，故

\[
A_U=A+o(N).
\]

### 第三步 [新，自证，宜复核]

**窄带绝对损失满足**

\[
\boxed{
C=\sum_p w\,|(\mu^2(m)-\mu(m))G|
\ll NL^{-0.01}.
}
\]

以下筛估计的 \((\log L)^{O(1)}\) 统一记为 \(L^{o(1)}\)。只看平方自由 \(m\)。以下 \(\ell\) 均指素数，\(\tau\) 为约数个数。

令

\[
z=N^{1/(\log L)^2},
\]

将 \(m\) 的所有 \(\le z\) 素因子乘成 \(a\)。丢去 \(p\le z\) 可忽略。

\(a>N^{1/8}\) 的个数至多

\[
Ne^{-(\log L)^2/8}
\prod_{\ell\le z}(1+\ell^{-1+1/\log z}),
\]

再用第二步的除数二矩即可。

写 \(d=rb,\ r\mid a,\ m=abc\)，\(b,c\) 不含 \(\le z\) 的素因子。

将 \(G\) 按 \(b\) 分组，固定 \(a,b,c\) 后对对数权作层积分，得到

\[
\left|\mu(b)
\sum_{\substack{r\mid a\\rb>D}}
\mu(r)f_{rb}(m)\right|
\le \int_0^W |J_a(\log(D/b),v)|\,dv,
\]

其中

\[
J_a(t,v)=
\sum_{\substack{r\mid a\\t<\log r\le t+v}}\mu(r).
\]

实际积分上限为 \((\log(\sqrt m/D))_+\)，取绝对值后才放宽。

这里 \(D/a<b\le\sqrt N\)，且 \(N/(ab)\ge N^{3/8}\)。

筛 \(c\) 与 \(N-abc\)，每个 \(\ell\le z\) 排两类，整除 \(aN\) 时排一类，故上界为

\[
L^{o(1)}\frac{N}{ab\log^2z}.
\]

对 \(b\) 的调和加权和再筛一次，得

\[
C\ll
\frac{NL^{1+o(1)}}{(\log z)^3}
\int_0^W\sum_a\frac1a
\int_{\mathbb R}|J_a(t,v)|\,dt\,dv
+o(N/L).
\]

细节是按 \(J_a\) 的 \(O(\tau(a))\) 个断点及二进区间切开。两次筛均可用 Bonferroni 偶数阶 \(2\lceil100\log L\rceil\)，乘积截尾 \(\ll L^{-10}\)，因为第 \(j\) 项至多为

\[
\frac{(2\log L+O(1))^j}{j!}.
\]

每段计数取整误差 \(z^{O(\log L)}=N^{o(1)}\)。对 \(b\) 分部求和后误差再乘 \(a/D\)，即使计入 \(\tau(a)^2\) 也可忽略。这里用到素数倒数和的经典 Mertens 估计。

支撑长度至多 \(\min(v\tau(a),2L)\)，故按 \(1/a\) 加权的总支撑至多

\[
\begin{aligned}
&\ll (WL)^{1/2}
\prod_{\ell\le z}(1+\sqrt2/\ell)\\
&\ll W^{1/2}L^{1/2+\sqrt2}.
\end{aligned}
\]

另一方面，Plancherel 后把 \(a\) 放至全部平方自由 \(z\)-光滑数，二矩至多常数倍

\[
\int_{\mathbb R}\min(W^2,u^{-2})
\prod_{\ell\le z}
\left(1+\frac{2-2\cos(u\log\ell)}{\ell}\right)du
\ll L^2.
\]

确实，乘积

\[
\ll(\log z)^2
|\zeta(1+1/\log z+iu)|^{-2},
\]

因把 \(1/\ell\) 换成 \(\ell^{-1-1/\log z}\) 并补尾的对数误差为 \(O(1)\)。

用 [Leong 推论 4](https://arxiv.org/pdf/2405.04869) 的 \(1/\zeta\ll\log(2+|u|)\)，有界段用经典无零性，尤其 \(|u|\le1\) 时由极点得

\[
1/|\zeta|\ll |u|+1/\log z,
\]

消去低频的 \(W\) 损失。

柯西合并给

\[
\boxed{
C/N\ll L^{-(3/2-\sqrt2)/2+o(1)}W^{5/4}.
}
\]

代入 \(W=L^{1/40}\)，指数为

\[
-0.01164\ldots+o(1).
\]

因为在素数 \(m\) 上 \(G=0\)，有 \(C_U\le2C\)。

### 第四步 [已知柯西，K 为猜测、最脆弱]

只数 \(p\nmid N\) 的有序真素数对权 \(R\)，则

\[
\left|R-A+\sum_{d\le D}\mu(d)B_d\right|\le C.
\]

由柯西，

\[
\left|\sum_{d\le D}\mu(d)B_d\right|
\le
\left(\sum_{d\le D}\frac1d\right)^{1/2}
\left(\sum_{d\le D}d|B_d|^2\right)^{1/2}
=Q.
\]

所以

\[
R\ge A-Q-C.
\]

K 给

\[
R\ge\eta N\mathfrak S(N)-o(N)>0.
\]

而 \(R_U=0\) 强制

\[
Q_U\ge A_U-C_U
=(1-o(1))N\mathfrak S(N).
\]

故即使允许修补素数处的符号，K 仍排除全部库内影子。

---

## 三、离靶子多远

只用 Brun–Titchmarsh 和 \(|\mu|\le1\) 至多直接给

\[
Q\ll NL^2,
\]

用余类上界 \(B_d\ll NL/\varphi(d)\) 即可。须降到主项以下。

例如当 \(N\) 为 2 的幂时，\(H\asymp L\)，仅 \(d=1\) 就要求

\[
|B_1|\ll N/\sqrt L,
\]

普通素数分布只给 \(O(NL)\)。

与 Huang–Li 的 \(N^{1/2+\delta}\) 相比，模上限少了因子 \(N^\delta e^W\)，代价是未中心化二矩。

函数域的这一步要求短、长因子次数比至多为固定的 \(\alpha<1\)，整数这里

\[
\frac{\log d}{\log(N/d)}
\]

可到 \(1-O(L^{-39/40})\)。

**未找到可用的整数逐点混合界。**

## 四、自检表

| 项目 | 结论 |
|---|---|
| 0．U 在哪一步失效 | 双端 U 必败于第四步。 |
| 1．三种假权 | 沿用真卷积均败于第一步。 |
| 2．半素数 | 由恒等式精确消掉，平方单独归零。 |
| 3．目标相位 | 固定 \(m=N-p\) 保留完整反射相位，未用禁界。 |
| 4．孤立例外 | K 要求逐 \(N\)，平均无效。 |
| 5．模范围 | 只需指定余类的平方自由模，没有从光滑模外推。 |
| 6．循环论证 | K 是所有系数方向的范数约束，正性只约束一方向，未用 R、S 谱假设。 |
| 7．有限交接 | 无显式阈值，接不上本地 ROADMAP 的 \(4\cdot10^{18}+32768\)。 |

## 五、首个检验已做

每对素数随机留一端，孤点独立抛币，固定点删去，种子 \(N\)。

这是零配对对照，未认证全部余类误差。

表中是理论截点 \(D=\sqrt N\exp(-(\log N)^{1/40})\) 下的

\[
\frac{Q+C}{A}.
\]

| \(N\) | \(D\) 取整 | 真素数 | 双端 U |
|---:|---:|---:|---:|
| 1,048,576 | 351 | 0.147067 | 1.877210 |
| 1,048,578 | 351 | 0.060355 | 1.608509 |
| 1,048,584 | 351 | 0.067815 | 1.613441 |
| 4,194,304 | 702 | 0.120580 | 1.921376 |
| 4,194,306 | 702 | 0.053855 | 1.666302 |
| 4,194,312 | 702 | 0.053530 | 1.674672 |
| 16,777,216 | 1401 | 0.103690 | 1.976923 |
| 16,777,218 | 1401 | 0.046562 | 1.718994 |
| 16,777,224 | 1401 | 0.044923 | 1.718017 |

**九组全部分离。**

先测的 \(D=\sqrt N/2\) 也全部分离，真权最大 0.1141，对照最小 1.6315。

程序初版平方倍数步长有误，已修正，重跑前验证前 1000 个 Möbius 除数和，并逐例核对带符号恒等式。

测试仅证明有限分辨力。

---

## 六、函数域证明中的奇偶性信息

### 6.1 大 \(q\) 的二元证明

[Bender–Pollack 定理 1.1、§2](https://arxiv.org/pdf/0912.1702) 对奇 \(q\)、给定首一 \(F\) 次数 \(n\ge2\)，数首一次数 \(n-1,n\) 的表示，主项

\[
\frac{q^{n-1}}{n(n-1)}.
\]

好直线上两个分裂域的合成是几何扩张，群为

\[
S_{n-1}\times S_n,
\]

Chebotarev 数两个整循环。

只知道两投影各自满射，仍容许两符号锁死，例如两边同号的子群。

[Bank–Bary-Soroker–Rosenzweig 命题 3.6](https://arxiv.org/pdf/1302.0625) 给条件下的单群计算，[Bank–Bary-Soroker §2–3](https://arxiv.org/pdf/1410.1283) 做联合线性族。

[Bary-Soroker 引理 3.3–3.4、命题 2.1](https://arxiv.org/pdf/1206.3930) 对同次数不同低次移位，用判别式平方类独立得到直积，再对几何不可约的辅助覆盖用 Lang–Weil，双素主项

\[
\frac{q^n}{n^2},
\]

误差 \(O_n(q^{n-1/2})\)。

**奇偶来自 Frobenius 的符号，素性还需整循环，点数定理负责兑现密度。**

整数中相应的对象是指定反射下两个因子分解的联合分布。尚没有同样的固定维代数族及几何直积定理可供使用。

### 6.2 固定 \(q\) 的 Sawin–Shusterman

[Sawin–Shusterman v2 引理 3.2、定理 2.1、6.3](https://arxiv.org/pdf/1808.04001) 设特征 \(p_0\) 为奇数。

Pellet 公式把 \(\mu(f)\) 写成

\[
(-1)^{\deg f}\chi_2(\operatorname{disc} f).
\]

沿 \(r+s^{p_0}\) 导数不变，结式化为移位二次特征。

超平面排列与消失循环把维数 \(t\) 的短和上同调限制在 \(t,t+1\)，控制秩后用 Deligne 权界。另需逆元指数和与超过半水平的平方自由模素元分布。

对

\[
q>685090p_0^2,
\]

首一 \(a\)、\(\deg a<n\)，有一致估计

\[
\sum_{g\in\mathcal M_n}\Lambda(g)\Lambda(g+a)
=\mathfrak S_q(a)q^n+
O_q(q^{(1-\lambda)n}).
\]

故 \(a=(g+a)+(-g)\) 给指定目标的等次数、首项相消版本。

注 1.2 提及 Goldbach，不能仅据此把定理 6.3 写成相邻次数首一版，也不覆盖任意小域或固定 \(q\) 全部多元素元组。

**可迁移信号有三层。**

1. 把素元指标分解成长短因子。
2. 在长因子上取真正的 Möbius 混合相关。
3. 在几何上以导数不变和判别式实现相消。

前两层可在整数中精确书写。第三层依赖正特征，当前没有直接整数替代物。

### 6.3 函数域中的 U 模型 [本次推导]

对上述奇特征、至多两张首项固定的次数层，令 \(X=q^n\)。

反射成对放相反符号，孤点自由，至多一个固定点删去。能同时匹配所有模所有余类，误差

\[
O(X^{1/4}\log^{3/2}X).
\]

精确匹配被单点余类排除。

证明用 [Lovett–Meka 定理 4](https://arxiv.org/pdf/1203.5747)。

余类行在配对变量上取两端指示之差。剩 \(k\) 变量时，次数 \(\le n/2\) 的模共 \(O(\sqrt X)\)，故这些行平方范数和为 \(O(k\sqrt X)\)。

更高次数每行平方范数 \(O(\sqrt X)\)，至 \(n\) 共 \(O(X^2)\) 行，更大模只见单点。

每轮容差

\[
T=C_0X^{1/4}\sqrt{\log X}.
\]

低次用 \(e^{-x}\le1/x\)，高次直接代入，得

\[
\sum_{v\ne0}
e^{-T^2/(16\|v\|^2)}
\le k/16.
\]

令舍入误差趋零，折半迭代即得。

取正号点为 \(U\)，行和就是 \(2\mathbf1_U-\mathbf1_E\) 的计数误差，固定点另计 1。

影子在大域证明的“整循环即入选”处失效，在固定域证明中没有对应的 Pellet 符号与卷积。

### 6.4 整数几何化与 Katz 型等分布

[Katz 定理 4.1、5.10](https://web.math.princeton.edu/~nmk/dirichlet32.pdf) 在规定非退化条件下算出 \(GL(n-1)\)，固定平方自由模次数、域增大时得到全分歧特征族的 \(U(n-1)\) 等分布。

整数中单模特征展开仍要求把

\[
\overline{\chi(N)}
\sum_p w\chi(p)\mu(N-p)f_d(m)
\]

相干求和。

单族谱统计缺少这个固定反射。取特征正交只会还原原来那一条余类，不能从导子增大的平均等分布推出 K 或带 \(e(-N\alpha)\) 的深弧单侧界。

整数也缺少导数恒定的大纤维。

**窄带处理移走了跨越半水平的要求，仍缺能证明 K 的相消机制。** 这就是本社区尚未打下整数二元哥德巴赫的具体障碍。

---

## 七、覆盖说明

### [已打开]

- [Bender–Pollack，On quantitative analogues of the Goldbach and twin prime conjectures](https://arxiv.org/pdf/0912.1702)
- [Bary-Soroker，Hardy–Littlewood tuple conjecture over large finite field](https://arxiv.org/pdf/1206.3930)
- [Bank–Bary-Soroker–Rosenzweig，Prime polynomials in short intervals and in arithmetic progressions](https://arxiv.org/pdf/1302.0625)
- [Bank–Bary-Soroker，Prime polynomial values of linear functions in short intervals](https://arxiv.org/pdf/1410.1283)
- [Sawin–Shusterman，On the Chowla and twin primes conjectures，v2](https://arxiv.org/pdf/1808.04001)
- [Katz，On a question of Keating and Rudnick](https://web.math.princeton.edu/~nmk/dirichlet32.pdf)
- [Huang–Li，On the connection between the Goldbach conjecture and the Elliott–Halberstam conjecture](https://arxiv.org/pdf/2005.03811)
- [Lovett–Meka，Constructive Discrepancy Minimization by Walking on The Edges](https://arxiv.org/pdf/1203.5747)
- [Vaughan，The Bombieri–Vinogradov Theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf)
- [Leong，Explicit estimates for the logarithmic derivative and the reciprocal of the Riemann zeta function](https://arxiv.org/pdf/2405.04869)

以上均打开原文相关段落。另读本地任务书、共同说明、入场表、现状整理、D/E 相关段落、四个指定 Lean 文件的声明或证明段、ROADMAP 和 gaps.json 相关条目。未运行快照。

### [只看到摘要]

[Sawin–Shusterman 期刊页面](https://annals.math.princeton.edu/2022/196-2/p01)。本文编号与常数均据预印本。

### [凭记忆，未核原典]

Mertens 估计、Brun–Titchmarsh、经典无零性、除数二矩等标准工具。Lang–Weil 和 Deligne 原典未另开，按上述论文中的使用核对。

Huang–Li 期刊版、外部 GRH 声明未核。

## 八、创建文件清单

全部位于指定 K05 工作目录内，共两个文件。

| 文件 | 内容 |
|---|---|
| [结果.md](./结果.md) | 中文完整研究结果、条件归约、窄带估计证明、自检及文献覆盖 |
| [check.py](./check.py) | 九个偶数、两种截点、真素数和双端 U 的可复现检验 |

**工坊评议建议：保留候选 K，优先独立复核第三步。** 有限试验具有分辨力，归约未调用 GRH，待攻的逐点二次矩仍属于实质性奇偶障碍。