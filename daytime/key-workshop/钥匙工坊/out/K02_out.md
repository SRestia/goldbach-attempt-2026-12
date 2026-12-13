# K02｜固定总位移的 Dirichlet 比值

**结论：保留一把候选钥匙。条件归约成立的论证骨架已写出，关键猜测尚未证明，未证明哥德巴赫本体。**

这次找到的切入点是把 Gou–Wang–Xu（下称 GWX）的两个独立分子位移限制在 \(u,-u\)，在固定半径的圆上取二阶系数，尝试把平均误差的放大倍数限制在 \(O((\log\log q)^2)\)。关键是多出的两个单边导数项各有一个空变量，可以单独移线。

首次数值筛查通过，具有区分真素数和随机零配对模型的能力。

---

## 一、候选钥匙与五项入场

### 1. 打哪个缺口

提出下述比值猜测 B，目标链为

\[
\boxed{
\mathrm{GRH}+\mathrm B
\Longrightarrow
G_\Lambda(n)=n\mathfrak S(n)+o(n)
\Longrightarrow hDeep
\Longrightarrow \text{充分大偶数的哥德巴赫本体}
}
\]

其中

\[
G_\Lambda(n)=\sum_{m+k=n}\Lambda(m)\Lambda(k).
\]

全程保留指定偶数 \(n\)。不经过 Huang–Li，不声称推出扭曲 EH。

### 2. 奇偶性信息从哪里来

使用 \(-L'/L\) 的精确 Dirichlet 系数和本原特征的两种无穷处因子。

对 \(q>1\)，记 \(m_q=\varphi^*(q)>0\)，星号限本原特征。取

\[
\begin{aligned}
L_q&=\log q,\qquad \ell=\log L_q,\qquad \eta=1/L_q,\\
s&=\tfrac12+\eta+ix,\qquad t=\tfrac12+\eta+iy,\\
T&=100\ell .
\end{aligned}
\]

只对大导子使用这些参数。令

\[
a=s+u,\qquad b=t-u,\qquad |u|=1/8.
\]

使用 [GWX (2.1)–(2.2)、(3.2)](https://arxiv.org/pdf/2611.18825) 的归一化误差

\[
\begin{aligned}
E(a,b)
={}&\frac1{m_q}\sum_\chi^*
\frac{L(a,\chi)L(b,\bar\chi)}
{L(s,\chi)L(t,\bar\chi)}\\
&-Z_q(a,b;s,t)\\
&-\langle X_e(a)X_e(b)\rangle
 Z_q(1-b,1-a;s,t).
\end{aligned}
\]

其中 \(e=(1-\chi(-1))/2\)，尖括号为本原特征平均，

\[
X_e(v)=
(q/\pi)^{1/2-v}
\frac{\Gamma((1-v+e)/2)}{\Gamma((v+e)/2)}.
\]

\(Z_q\) 是下式按原文抽出 ζ 因子后的解析延拓，不能在临界带直接相乘。

\[
\prod_{p\nmid q}
\frac{1-p^{-a-t}-p^{-b-s}+p^{-s-t}}
{1-p^{-a-b}}.
\]

写 \(E^\vee=E(1-b,1-a)\)，分母不动。

**唯一新猜测 B** 是沿所有有本原特征的大导子，

\[
\boxed{
\begin{aligned}
\mathcal B(q):={}&
\iint_{[-T,T]^2}
\frac{e^{-|x+y|/2}}{\eta+|x+y|}\\
&\quad\cdot
\operatorname{Avg}_{|u|=1/8}
(|E|+|E^\vee|)\,dx\,dy\\
={}&o(1).
\end{aligned}}
\]

圆上采用均匀概率测度。

该二维权重总量满足

\[
\iint_{[-T,T]^2}
\frac{e^{-|x+y|/2}}{\eta+|x+y|}\,dx\,dy
\asymp\ell^2.
\]

因此要求的归一化平均误差仅为

\[
o((\log\log q)^{-2}).
\]

输入 B 中没有目标整数、反射计数或奇偶扭权。

### 3. U 模型在哪一步失效

**第①步的精确素数系数检验已经失败。**

写 \(c_u(d)\) 为

\[
\frac{L(s+u,\chi)}{L(s,\chi)}
\]

在绝对收敛区的 Dirichlet 系数，则

\[
c'_0(p)=-\chi(p)\log p.
\]

若试图用原谱代表

\[
w_U(p)=2\,1_U(p)\log p,
\]

必要的系数匹配条件

\[
\sum_{\substack{p\le n\\p\nmid n}}
|c'_0(p)+\chi(p)w_U(p)|^2=o(n),
\qquad q\mid n
\]

实际上左端为

\[
\sum_{\substack{p\le n\\p\nmid n}}\log^2p
\sim n\log n.
\]

这与如何选取 U 无关，包括入场表中具有 \(n^{1/4}\) 差异界的 U。

同样：

- \(1+\lambda\) 在素数处为零，也失败。
- \(1-\lambda(p)\lambda(n-p)\) 在 \(p<n\) 取 0 或 2，也失败。

若改造 Euler 因子，将指数 1 改成 0 或 2，则新旧 L 函数之商在 \(\Re s=0\) 有未抵消的非实零或极点，而在 \(\Re s=1\) 没有对应点。不同素数对数比无理可排除非实点的交叉抵消。因此第③步的原函数方程也失效。

不能笼统断言有限集的生成函数没有零点。真正需要的是精确 Euler 系数与相应函数方程同时成立。

### 4. 阳性对照

同一套移线、特征展开和 Mellin 估计可重得

\[
E_{\mathrm{exc}}(X)\ll_\epsilon X^{1/2+\epsilon}
\]

这一 GRH 下的经典例外集量级。具体推导见第五节。

### 5. 首个可检验目标

取

\[
q=2^j,\quad j=12,14,16,18,20,
\quad x=y=0,\quad u=1/8,\ i/8,
\]

测量上述 \(|E|\)。

对照模型中，每个反射素数对随机留一个，其余奇素数独立留半，使用种子 0–6。定义

\[
L_U(s,\chi)=L(s,\chi)
\prod_{2<p<q}
(1-\chi(p)p^{-s})^{1-2\,1_U(p)}.
\]

用 \(L_U\) 替换比值四处的 L，仍与相同主项比较。

**筛选标准**

- 两个最大导子、两种位移都要求真误差 \(<0.03\)。
- 对照中位误差须大于真误差的 3 倍。
- 任一项失败则退回修改检验或主项。
- 若无穷多导子在正权区域使 B 的积分有固定正下界，则判猜测死亡。

前两项是数值筛选阈值，不是渐近命题的证明标准。

---

## 二、论证骨架

### ① [已知，GWX §§3.3、3.5] 精确选择指定整数

取

\[
w(v)=e^{20(1-v)}
\left(\frac{\sin\pi(v-1)}{\pi(v-1)}\right)^2,
\]

\[
W(r,v)=w(r+v).
\]

其双 Mellin 变换为

\[
\widehat W(s,t)=
\frac{\Gamma(s)\Gamma(t)}{\Gamma(s+t)}
\widehat w(s+t).
\]

模 \(n\) 的

\[
\chi(-1)\chi(m)\bar\chi(k)
\]

平均选出互素部分 \(n\mid m+k\)，而 \(w\) 只留下 \(m+k=n\)。

非互素的两项必须同为某个 \(p\mid n\) 的幂，损失 \(O(\log^3 n)\)。

按 \(q\mid n\) 分本原导子，移两条线到上述 \(\Re s=\Re t\)。主特征双留数为

\[
\frac{n^2}{\varphi(n)}\widehat W(1,1).
\]

删补 Euler 因子的那条线可以移到 \(1/8\)，另一条到 \(1/2+\eta\)，单留数另除以 \(\varphi(n)\)。

对 \(q<\sqrt n\) 统一使用 \(1/2+1/\log n\)。由

\[
\sum_{\substack{q\mid n\\q<\sqrt n}}m_q
\le\sqrt n\,\tau(n)
\]

得到小导子余项 \(O(n^{1/2+o(1)})\)。

### ② [新，本文推导] 平衡方向提取混合导数

设

\[
D_\chi=L'/L,\qquad J_\chi=L''/L.
\]

直接展开得到

\[
\begin{aligned}
[u^2]&\frac{L(s+u,\chi)L(t-u,\bar\chi)}
{L(s,\chi)L(t,\bar\chi)}\\
={}&-D_\chi(s)D_{\bar\chi}(t)
+\frac12\big(J_\chi(s)+J_{\bar\chi}(t)\big).
\end{aligned}
\]

这就是候选钥匙的核心。

原本需要两个方向的混合导数，现在只取一个复变量的二阶系数。代价是多出两个单边导数。

在全高度积分中，\(J_\chi(s)\) 项把空的 \(t\) 线移到 \(1/8\)，另一项同理。

GRH 局部零点展开给

\[
D_\chi(s)\ll
\eta^{-1}\log(q(2+|x|)).
\]

再用半径 \(\eta/2\) 的 Cauchy 界估 \(D'_\chi\)。

所以两项经 \(n^{s+t}\widehat W\) 积分和家族平均后仅贡献

\[
O(n^{5/8}\log^4 n)=o(n).
\]

这里必须先处理全高度积分，再截断。

### ③ [已知恒等式＋新猜测 B] 恢复奇偶扭权

**这是最脆弱的一步。**

令

\[
h_e=X_e(1-b)X_e(1-a).
\]

由 [GWX (3.3)–(3.4)](https://arxiv.org/pdf/2611.18825)，函数方程消去根数，带 \(\chi(-1)\) 的比值误差恰为

\[
E_-=
\frac{2E^\vee-(h_0+h_1)E}{h_0-h_1}.
\]

关键在于

\[
a+b-1=z=2\eta+i(x+y).
\]

它完全不依赖 \(u\)。整个固定圆盘都避开行列式零点。

由原文 (3.4)、(3.21)–(3.23) 在移动线上重新估计得到

\[
|\widehat W|
\frac{2+|h_0+h_1|}{|h_0-h_1|}
\ll
\frac{e^{-|x+y|/2}}{\eta+|x+y|}.
\]

具体而言：

- \(1/\sin(\pi z/2)\) 在零附近产生右式分母。
- 远处的指数衰减抵消 \(1/\Gamma(s+t)\) 的增长。
- 两组 Γ 商的幂损失至多 \((1+|x+y|)^{1/8}\)。
- 余下 \((1+T)^{2\eta}=O(1)\)。

固定半径取二阶系数只付常数 \(8^2=64\)。

截窗外直接估计二阶系数，真项由②、模型由④的 Euler 积控制，均至多为对数幂乘高度多项式。又有

\[
\widehat W\ll
(1+|x|+|y|)^C e^{-|x|-|y|},
\]

故截窗外为 \(o(1)\)。

对 \(q\ge\sqrt n\)，

\[
n^{2\eta}\le e^4,\qquad
\sum_{q\mid n}m_q=\varphi(n).
\]

所以若 B 成立，全部比值误差合计只付 \(o(n)\)。

### ④ [已知核＋新方向核对] 恢复奇异级数

直项 \(Z_q\) 单边位移时恒为 1，交换项含有

\[
\frac1{\zeta_q(1-u)\zeta_q(1+u)}
\]

的双零，故模型的负二阶系数正是原混合导数。

由 GWX (2.4)、(3.10)–(3.13)，除奇偶人数差不超过 2 的项外，归一化带符号主核为

\[
q^{-z}
\frac{\Gamma(1-s)\Gamma(1-t)}
{\Gamma(1-z)}D_q(z),
\]

其中

\[
\begin{aligned}
D_q(z)={}&
\left(\frac q{\varphi(q)}\right)^2\zeta(z)\\
&\cdot\prod_{p\nmid q}
\frac{1-2/p+p^{-1-z}}{(1-1/p)^2}
\prod_{p\mid q}(1-p^{z-1}).
\end{aligned}
\]

在移动线上，无限积绝对值

\[
\ll\zeta(1+2\eta).
\]

有限积用 \(p^{2\eta}\le e^2\) 和 \(q/\varphi(q)\ll\log\log q\)，故只损对数幂。人数差项总计 \(n^{o(1)}\)。

内积分给出

\[
F(v)=v w(v)
\]

的 Mellin 变换。

各 \(q>1\) 移至 \(\Re z=3/2\)，小导子模型可按①同界补回。

使用 GWX (1.9) 的精确投影

\[
\frac1{\varphi(n)}
\sum_{q\mid n}m_q q^{-z}D_q(z)
=
\sum_{n\mid h}\mathfrak S(h)h^{-z}.
\]

扣除 \(q=1\) 时移回 \(1/4\)，极点抵消主特征双留数，余项为 \(O(n^{1/4+o(1)})\)。

最终得到

\[
\begin{aligned}
G_\Lambda(n)
&=n\sum_{k\ge1}\mathfrak S(kn)F(k)+o(n)\\
&=n\mathfrak S(n)+o(n).
\end{aligned}
\]

这里最后一步使用 \(F(1)=1\)，并且 \(F(k)=0\) 对所有整数 \(k\ge2\) 成立。

### ⑤ [已知输入，本文拼接] 回到原 hDeep

真素数幂 \(p^a,a\ge2\) 的总损失为

\[
O(\sqrt n\log^2 n)=o(n).
\]

取库中的精确参数

\[
R=\lfloor n^{1/3}\rfloor,\qquad
H=256R\lfloor\log_2(n+2)\rfloor^2.
\]

由本地 `FrontierGrhMediumZones.lean` 的 `per_denominator_energy`，宽弧上以

\[
M=\frac{\mu(q)}{\varphi(q)}
\sum_{j=0}^ne(j\beta)
\]

替换 \(S(a/q+\beta)\)，总平方误差

\[
\ll H^2\log^5 n.
\]

Cauchy 不等式给出平方积分差 \(o(n)\)。

宽弧最终互斥，保留 \(e(-n\alpha)\) 后模型按 Ramanujan 和 \(c_q(n)\) 合并。补齐核到一周期的误差及级数尾合计

\[
\begin{aligned}
&\ll n\sum_{q\ge1}
\frac{|c_q(n)|}{\varphi(q)^2}\min(1,q/R)\\
&\ll n^{1+o(1)}/R=o(n).
\end{aligned}
\]

这里使用几何和衰减、\(|c_q(n)|\le(q,n)\) 及按公因子求和。

完整核系数为 \(n+1\)，故宽弧贡献

\[
n\mathfrak S(n)+o(n).
\]

与④的全圆系数相减得到

\[
\boxed{
\Re\int_{\mathrm{wideArcs}^c}
S(\alpha)^2e(-n\alpha)\,d\alpha=o(n).
}
\]

这比 hDeep 要求的单侧下界更强。

随后接入 `FrontierGrhMinorFloor` 和已有主弧下界。

---

## 三、离靶子多远

[GWX 假设 1.1、附录 A](https://arxiv.org/pdf/2611.18825) 对 Dirichlet 族使用固定偏移、全导子 \(q^{1-\omega+\epsilon}\) 的误差。

本候选的参数变化如下。

| 参数 | GWX 原路线 | 本候选 B |
|---|---|---|
| 分子位移 | 两个独立方向 | 固定总位移 \(u,-u\) |
| 分母离临界线 | 固定 \(\eta>0\) | \(1/\log q\) |
| 高度范围 | \(O(\log q)\) | \(100\log\log q\) |
| 误差要求 | 正幂节省 | 加权平均 \(o((\log\log q)^{-2})\) |
| 导子范围 | 全部 | 全部有本原特征的导子 |
| 取导数损失 | 依赖位移圆盘 | 固定常数 64 |

**必须保留的限定**：两者参数域不同，没有证明两个假设的逻辑强弱。B 的精度要求明显降低，却需要更贴近临界线的分母控制。

未找到 B 的现成定理。

GRH 单项界在二阶提取后只给 \(O(\log^4 q)\) 量级，仍须实现家族相消至积分误差 \(o(1)\)。这就是实际缺口。

---

## 四、首个检验已经完成

### 计算结果

下表每格为真误差 / 七个随机零配对对照的中位误差。

| \(q\) | 实位移 \(u=1/8\) | 纯虚位移 \(u=i/8\) |
|---:|---:|---:|
| 4,096 | 0.00531 / 0.11326 | 0.01051 / 0.14499 |
| 16,384 | 0.01081 / 0.16240 | 0.00467 / 0.28376 |
| 65,536 | 0.00102 / 0.15877 | 0.00299 / 0.37476 |
| 262,144 | 0.00336 / 0.17376 | 0.00090 / 0.53856 |
| 1,048,576 | 0.00123 / 0.16511 | 0.00138 / 0.73554 |

**两组均通过预设筛选。**

最大导子上，对照与真误差之比分别约为 134 倍和 532 倍。

### 数值方法与限制

使用 Hurwitz ζ 的 Euler–Maclaurin 展开与

\[
(\mathbb Z/2^j\mathbb Z)^\times
\simeq\{\pm1\}\times\langle5\rangle
\]

上的 FFT，取 5 方向奇频以筛出本原特征。

主项收敛 Euler 积截点从 \(10^6\) 换到 \(4\cdot10^6\)，变化小于 \(6\cdot10^{-9}\)。另行抽查 Hurwitz ζ 与高精度计算的最大绝对差约为 \(2.01\cdot10^{-13}\)。

限制有三项：

1. 双精度数值抽查，未形成严格区间证书。
2. 随机样本保证零配对，未保证库 U 的等差数列差异界。真正的库 U 由第一节的解析检验排除。
3. 只测了直项的两个位移点，未覆盖整个圆、反射项或其他导子。

因此，数值结果说明该检验有分辨力，不能据此外推 B 成立。

---

## 五、自检表

| 条目 | 回答 |
|---|---|
| 0. U 在哪里失效 | ①的素数系数均方检验，误差实际为 \(\sim n\log n\)。 |
| 1. 如何排除假权 | 两种 Liouville 假权也在①失败，改造 Euler 因子又失去③的函数方程。 |
| 2. 半素数怎样独立扣除 | Λ 不计异素因子半素数，同素数平方随高幂独立扣除。 |
| 3. 是否保留相位 | ⑤保留 \(e(-n\alpha)\)，未使用被否定的四次矩或上确界。 |
| 4. 能否回到指定整数 | B 逐导子，④逐 \(n\) 反演，不能放宽成几乎所有导子。 |
| 5. 是否偷渡模数范围 | 所有本原导子依正交分解进入，没有从二幂样本推全模。 |
| 6. 是否偷含结论 | B 约束一族无扭比值的绝对误差，尚无逆推等价论证。不使用 R 或特定宽度 S。 |
| 7. 能否显式交接 | 无显式阈值，接不上 \(4\cdot10^{18}+32768\)。 |

---

## 六、这个社区为什么至今没打下二元哥德巴赫

### 1. 真正需要的零点统计

直接看深弧。令 \(f\) 光滑紧支于 \((0,1)\)，并令

\[
f_\beta(v)=f(v)e(n\beta v).
\]

在 \(\alpha=a/q+\beta\) 处，互素部分的光滑 Λ 和精确为

\[
\frac1{\varphi(q)}
\sum_{\chi\bmod q}
\left(\sum_{r\bmod q}e(ar/q)\bar\chi(r)\right)
\sum_m\Lambda(m)\chi(m) f_\beta(m/n).
\]

内和移线后，除主极点、平凡零点和缺失 Euler 因子外为

\[
-\sum_{\rho_{\chi^*}}
n^\rho\widehat f_\beta(\rho).
\]

平方后出现跨特征的

\[
n^{i(\gamma+\gamma')}
e(-na/q-n\beta)
\]

联合核。

此处没有把光滑近似直接当成原切断。本候选改走整圆投影，最后再扣宽弧。

[Li–Liu 定理 1.2、§8](https://hexagonmath.org/pdf/2612.01076v1) 对中央对称光滑权 \(f\) 得到归一化对角项减去

\[
\frac2{\varphi(n)}
\sum_{\chi\bmod n}^{\rm odd}
\left|
\sum_{\rho_{\chi^*}}
n^{i\gamma}\widehat f(1/2+i\gamma)
\right|^2
\]

至 \(o(1)\) 即加权相关。

这里有 \(n^{i(\gamma-\gamma')}\)，要从 \(\asymp\log n\) 中分出含奇异级数的常数精度。

[Montgomery 原文式 (1)–(2)](https://public.websites.umich.edu/~hlm/paircor1.pdf) 研究的是 ζ 的高度平均差统计，不能直接给出该逐模次项。LI 也不指定这一相位处的误差。

B 避开了直接假定等价的 PC，仍未解决逐导子精度问题。

### 2. 阳性对照与指定整数信息丢失的位置

取固定非负光滑权，支于 \((0,1)\)，在 \([1/5,3/5]\) 正，计 \(X/2\le n\le X\)。

在 \(\lfloor\sqrt X\rfloor\) 阶 Farey 分区，以

\[
M=
\frac{\mu(q)X}{\varphi(q)}
\int f(v)e(X\beta v)\,dv
\]

逼近光滑 Λ 和 \(S_f\)。

移线如②。Mellin 核在高度 \(O(1+X|\beta|)\) 内由 Plancherel 和 Cauchy 付平方根，外部反复分部积分。

Gauss 和展开给

\[
\begin{aligned}
\|S_f-M\|_\infty
&\ll X^{1/2+\epsilon}
\sqrt{q(1+X|\beta|)}\\
&\ll X^{3/4+\epsilon}.
\end{aligned}
\]

以对称半径 \(1/(3q\sqrt X)\) 截主模型，外侧由快速衰减仍满足此界。

⑤同法给偶数模型系数 \(\gg X\)。两者平方范数均 \(\ll X^{1+\epsilon}\)，于是

\[
\begin{aligned}
X^2 E_{\rm exc}([X/2,X])
&\ll\sum_n|\widehat{S_f^2-M^2}(n)|^2\\
&\ll X^{5/2+\epsilon}.
\end{aligned}
\]

这里帽指 Fourier 系数。

因此

\[
E_{\rm exc}(X)\ll X^{1/2+\epsilon}.
\]

**指定整数的信息恰好在对所有 \(n\) 求平方和时丢失。**

一个大小为 \(X\) 的坏系数只消耗 \(X^2\) 的预算，完全容得下。进一步改善例外集指数也未必能排除孤立例外。

### 3. 函数域可借鉴的部分

[GWX §1.5、定理 1.5](https://arxiv.org/pdf/2611.18825) 给出的函数域固定目标结构，还使用平方自由模分布、Möbius 两点相关及上同调估计。

可借鉴的是如何引入额外平均而保持目标固定。该原文没有提供整数 B 所需的替代估计。不能仅以 Katz–Sarnak 对称类或大族等分布替代逐导子误差。

---

## 七、覆盖说明

### [已打开]

本地材料：

- `K02_零点统计GRH深层.md`
- `_共同说明.md`
- `入场表.md`
- `00_现状整理/现状整理.md`
- `tasks/D_out.md`、`tasks/E_out.md` 相关段落
- `FrontierGrhMinorFloor.lean`
- `FrontierGrhDeepEquivalence.lean`
- `FrontierGrhMediumZones.lean` 相关声明与估计
- `RedTeamALiouvilleFamilyShadow.lean` 相关声明
- `research/ROADMAP.md`、`research/gaps.json` 相关段落

外部原文：

- [Montgomery, The Pair Correlation of Zeros of the Zeta Function](https://public.websites.umich.edu/~hlm/paircor1.pdf)
- [Gou–Wang–Xu, Landau's problems through ratios of L-functions](https://arxiv.org/pdf/2611.18825)
- [Li–Liu, A Conditional Proof of the Goldbach Conjecture](https://hexagonmath.org/pdf/2612.01076v1)

均打开了所引部分，未独立审计全文。未运行或构建本地快照。

### [只看到摘要]

无据此采用的定理。

### [凭记忆，未核]及未打开材料

未另核 Hardy–Littlewood 原文，阳性对照为本文推导。

GRH 证明声明、R/S 反驳原文、Huang–Li 原文均未打开，相关背景只据本地材料。Montgomery–Soundararajan、Goldston–Gonek、Rudnick–Sarnak、Katz–Sarnak 的原始论文也未逐篇打开，未将其未经核对的定理作为本归约输入。

---

## 八、创建的全部文件

均位于指定工作目录 `G:\Projects\Ai For Math - Claude\work\goldbach-l6\钥匙工坊\ws\K02`。

| 文件 | 内容 |
|---|---|
| [结果.md](./结果.md) | 完整中文研究报告、候选猜测、条件归约、数值结果与自检 |
| [probe.py](./probe.py) | 可复现的 Dirichlet 比值及随机零配对对照实验 |

**最终建议：保留这把钥匙进入下一轮检验。** 优先攻击 B 的反射项与近反对角区域 \(|x+y|\lesssim1/\log q\)。这是当前数值实验尚未覆盖、又最容易推翻候选的部分。现阶段的成果限于提出更窄的条件估计及其归约，不能据此宣称已解决逐点奇偶障碍。