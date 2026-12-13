# K10｜反射 Möbius 扭曲能否退到平方根以下

**结论：交一把条件钥匙。** 下文推得，只要在某个充分小的固定 \(h>0\) 上控制 \(d\le N^{1/2-h}\) 的一组有符号分块和，就能推出充分大偶数的二元哥德巴赫。给出中间除数误差 \(O(h^{3/2-\sqrt2})\) 的独立推导。

**分块相消未证，中间误差的推导待独立复核，尚无终局证明。**

## 一、先核 Huang–Li 原文

令 \(L=\log N,\ r=N-m,\ T(y)=\sum_{m\le y}\Lambda(m)\mu(r)\)。

[Huang–Li v2，第4–5页](https://arxiv.org/pdf/2005.03811#page=4) 的 \(EH_\mu(N^\beta)\) 要求每个 \(A>0\) 有

\[
\boxed{
\sum_{q\le N^\beta}\max_{y<N}\max_{(a,q)=1}
\left|\sum_{\substack{m\le y\\m\equiv a\bmod q}}
\Lambda(m)\mu(N-m)
-\frac{T(y)}{\varphi(q)}\right|
\ll_A NL^{-A}.
}
\]

中心是全前缀。模无光滑、平方自由或良分解限制。

定理1配普通 \(EH(N^\theta L^{2A+8})\) 与 \(\beta=1-\theta\)，推论1用 \(L^{12+\epsilon}\)。取 \(\theta<1/2\) 可用 BV。

**作者已明说两边只取 \(a=N\bmod q,\ (q,N)=1\) 即可。** 该整数随 \(N\) 增长，平均余类不保证命中它。

两处核查改变了归约的读法。

### 1. 原文换序需要保留移动端点

[§3.2 式(18)](https://arxiv.org/pdf/2005.03811#page=16) 末行换序漏掉 \(m<N-\alpha k\)，其中 \(\alpha=N^\theta,\ k=r/d,\ d>\alpha\)。

修复时保留此端点，对 \(\log(k/r)\) 分部求和，每模总变差连端点 \(O(L)\)。中心换回先求 \(k<r/\alpha\)，由引理1，

\[
\sum_{\substack{k<r/\alpha\\(k,N)=1}}
\frac{\mu(k)\log(k/r)}{\varphi(k)}
=-\mathfrak S(N)+O_A(L^{-A})
\]

对 \(r\ge N^{(1+\theta)/2}\) 成立，更小的 \(r\) 总计 \(O(N^{(1+\theta)/2}L^3)\)。配合 §3.1 小除数项恢复式(22)。

### 2. 平方模实际上迫使扭曲总和消失

取素数 \(\ell\nmid N,\ \ell\ll L\)（由素数定理），令 \(q=\ell^2,a=N\)。内和恒零，故

\[
\max_{y<N}|T(y)|\ll_A NL^{-A},
\]

只损失两次对数幂。

于是原假设甚至给

\[
\sum_{m<N}\Lambda(m)\Lambda(N-m)
=\mathfrak S(N)N+O_A(NL^{-A}).
\]

仅假设平方自由模时不能照搬。这个观察也说明，原版扭曲 EH 比单纯的配对正性强得多。

---

# 二、唯一钥匙

**一句话钥匙：把互补除数的线性权在中点挖去一个光滑奇函数，用除数两边的素因子和 Plancherel 控制挖掉的部分，只向色散法索取余下的 dyadic 分块相消。**

## 五项

### 1. 打哪个缺口

以下均逐充分大偶数，\(m<N/2,\ w(m)=1_{\mathbb P}(m)\log m,\ x_d=\log d/\log r\)。

取 \(0<h<1/16\)（检验含端点），令 \(\rho(s)\) 在 \(s\le0\) 为零，在 \(s\ge1\) 为一，中间取

\[
\rho(s)=\left(1+\exp(1/s-1/(1-s))\right)^{-1}.
\]

写

\[
\begin{aligned}
f(x)&=(1/2-x)\rho((1/2-x)/h-1),\\
g(x)&=1/2-x-f(x)+f(1-x).
\end{aligned}
\]

令

\[
H_j(r)=
\sum_{\substack{d\mid r\\2^j\le d<2^{j+1}}}
\mu(d)f(x_d),
\qquad H=\sum_{j\ge0}H_j,
\]

\[
G(r)=\sum_{d\mid r}\mu(d)g(x_d).
\]

定义

\[
O=\sum_m w(m)\mu^2(r)H(r),
\]

\[
D=\sum_j\left|\sum_m w(m)\mu(r)H_j(r)\right|,
\qquad M=\frac{\mathfrak S(N)N}{2L}.
\]

**候选输入**

\[
\boxed{X_h:\quad D\le M/2.}
\]

原扭曲 EH 由平方模及分部求和推出 \(X_h\)（去掉高次幂和 \(m\mid N\) 的素数只费 \(N^{1/2+o(1)}\)）。

这里只用固定半段、零中心、平方自由 \(d\le N^{1/2-h}\)，块内保留符号。

\(X_h\) 对充分小固定 \(h\) 直接推出充分大本体，无需 GRH。

### 2. 奇偶性信息从哪来

平方自由 \(r=db\) 上

\[
\mu(d)\mu(r)=\mu(b).
\]

每块实际测

\[
\sum_{\substack{d\sim2^j,\,b\\N/2<db<N}}
\mu^2(d)1_{(d,b)=1}\mu(b)
w(N-db)f\left(\frac{\log d}{\log(db)}\right).
\]

大因子 \(b\) 的符号被保留。

此换元还有一个好处。对每个 \(d\)，两次 Möbius 权相乘消去了 \(d\) 的符号，留下平方自由和互素条件。因而可以尝试直接在 \(d\) 上做光滑求和。代价是 \(b\gg N^{1/2+h}\) 且 \(N-db\) 要取素数，不能把 \(b\) 当作短系数。

平方自由支撑上精确有

\[
\boxed{
1_{\mathbb P}(r)=(1-\mu(r))H(r)+G(r).
}\tag{1}
\]

半素数在两项同时消失。单边 AP 计数看不到这一乘法符号。

### 3. U 模型上在哪一步失效

只把 \(w\) 换成 \(2w1_U\) 测的是 \(U+\mathbb P\)，不能宣称原扭曲必败。

为检验两端，给素数着色

\[
\chi(p)=2\,1_U(p)-1,
\]

完全乘法延拓，令 \(c=1+\chi,\ w'=cw\)。

将 (1) 乘 \(c(r)\)，使普通项不动，扭曲项相应换为

\[
\nu_c=\mu^2-c(\mu^2-\mu).
\]

即 \(O'\) 用 \(w'\)，\(D'\) 用 \(w',\nu_c\)，余项用 \(w'c\mu^2G\)。这是同一提取式的模型版本，真权 \(c\equiv1\)。

U 的 AP 误差经 Abel 求和，累加到 BV 范围仍仅 \(N^{3/4+o(1)}\)，故 \(O'\sim M\)。

因左边零，

\[
D'\ge O'-4\sum w\mu^2|G|.
\]

结合下文的中段误差界，**第4步的 \(M/2\) 界必败**。

在补数端取 \(c=1+\lambda,\ w'=w\) 时，有

\[
\nu_c=\mu^2,\qquad D'\ge O.
\]

反射权 \(1-\lambda(m)\lambda(r)\) 在素数源上正是此例。

### 4. 阳性对照

第2步重现 BV 的平方自由移位主项，令 \(H=1\) 得 \(\mathcal A(N)N/2\)。

整条链在平坦源 \(w=1\) 给半段素数定理。此时每个 \(d\) 用

\[
\sum_{\substack{b\le y\\(b,d)=1}}\mu(b)
\ll_A yL^{-A},\qquad y\asymp N/d,
\]

可由经典 Mertens 强界卷积仅含 \(p\mid d\) 的整数得到（截在 \(\sqrt y\)，尾用 Rankin 指数 \(1/4\)）。

由此逐模误差为 \(O_A(N/(dL^A))\)，求和只损失一对数。普通密度换成 \(1/d\)，中段筛只需筛一个素数。

这是相容性检验，已用素数定理级输入。

### 5. 首个可检验目标

测 \(D/O\) 和

\[
E/O=\frac{\sum w\mu^2|G|}{O}.
\]

有限样本通过线取真权两者之和小于 \(1/2\)，两种假权 \(D'/O'>0.8\)。

- **成功信号**为真权和零配对模型显著分离。
- **失败信号**为两者不分离，届时退回检验。如果任意小固定 \(h\) 都有无穷多 \(N\) 使 \(D>M/2\)，淘汰 \(X_h\) 路线。

## 论证骨架

### 第1步 [已知，互补恒等式]

平方自由 \(r>1\) 上

\[
\sum_{d\mid r}\mu(d)(1/2-x_d)
=\frac{\Lambda(r)}{\log r}.
\]

配 \(d,r/d\) 得 (1)。

奇中段构想见 [Aquila §2、§14](https://hexagonmath.org/pdf/2611.01251v1)，不主张首创。

### 第2步 [已知，BV 与 Huang–Li 引理1、2]

\[
O=M+o(N/L).
\]

展开 \(\mu^2(r)=\sum_{a^2\mid r}\mu(a)\)，截 \(a\le L^{100}\)，尾由 Cauchy、\(\sum_{r\le N}\tau^4(r)\ll NL^{15}\) 及大平方倍数个数 \(\ll N/L^{100}\) 控制。

模

\[
[a^2,d]\le L^{200}N^{1/2-h},
\]

重数至多 \(\tau^2\)，用 [BV](https://kskedlaya.org/ant/chap-bombieri.html)（Cauchy 配平凡 AP 界吸收重数，光滑权分部求和）。

主项延回全部 \(a\)，尾用 \([a^2,d]^{-1}=(a^2,d)/(a^2d)\) 求和。局部因子变成

\[
\mathcal A(N)\frac{\mu(d)}{\varphi(d)}
\prod_{p\mid d}\frac{(p-1)^2}{p^2-p-1},
\quad(d,N)=1,
\]

\[
\mathcal A(N)=\prod_{p\nmid N}
\left(1-\frac1{p(p-1)}\right).
\]

其负对数矩由引理2给 \(\mathfrak S(N)\)，零阶矩由引理1卷入局部修正（系数在 \(p\) 为 \(O(p^{-2})\)，高幂几何衰减）得任意对数节省。

因 \(f\) 在 \(x\le1/4\) 线性，余段分部求和，得

\[
\int_{N/2}^N\frac{\mathfrak S(N)}{\log r}\,dr.
\]

### 第3步 [新推导，待独立复核]

设 \(\kappa=3/2-\sqrt2>0\)。以下给出

\[
\boxed{
E\ll M h^\kappa
\qquad(L^{-1/4}\le h\le1/16).
}\tag{2}
\]

记 \(t_a=\log a/L,\ A=t_r,\ J(k)=k/\varphi(k)\)。

把 \(g(x_d)\) 写成 \(t_d(t_r-t_d)^2F_A(t_d)\)，其中

\[
F_A(x)=\frac{g(x/A)}{x(A-x)^2},
\]

支撑外取零。

展开前因子，选 \(q\mid d,\ p,p'\mid r/d\) 三个素因子，允许 \(p=p'\)，取 \(p\ge p'\)，异素数重数2。令 \(s=1\) 若相同，否则 \(s=p'\)，写 \(r=qpsk\)。

**先对剩下的除数求和才取绝对值**，各组上界为

\[
B_{k,A}(t_q)=\sum_{b\mid k}\mu(b)F_A(t_q+t_b)
\]

的绝对值乘 \(t_qt_pt_{p'}\)。

固定 \(q,s,k\)，置 \(a=qsk,\ P=N/a\)。

[Selberg 上界筛](https://kskedlaya.org/ant/chap-selberg.html) 给 \(p\le P\) 且 \(p,N-ap\) 均为素数的个数

\[
\ll J(N)J(a)\frac{P}{\log^2(2P)}.
\]

筛 \(u(N-au)\)，对 \(\ell\nmid 2aN\) 剔除两根，对 \(\ell\mid 2aN\) 只剔除 \(u=0\pmod\ell\)，取水平 \(P^{1/4}\)、筛素数至 \(P^{1/100}\)。

定理13.1的 \(H\) 由 Euler 积截断得

\[
H\gg\frac{\log^2(2P)}{J(N)J(a)}
\]

（按 \(\log d\) 一阶矩丢尾），余项 \(\ll\sum_{d<P^{1/4}}6^{\omega(d)}\)，小素数另计。

乘源权 \(L\)，同素数时 \(t_p^2\) 抵掉两次对数。异素数时余比至多 \(\log s/\log(2P)\)，而 \(s^2\le N/(qk)\)，故按素数 \(s\) 带 \(1/s\) 求和为 \(O(1)\)。

因 \(J(N)\asymp\mathfrak S(N)\)，

\[
\frac EM\ll
\sum_{k\le N}^{\rm sf}\frac{J(k)}k
\sum_{\substack{q\le N\\q\ {\rm prime}}}
\frac{t_q}q
\sup_{1-\log2/L\le A\le1}|B_{k,A}(t_q)|.
\]

每长 \(1/L\) 的区间内 \(q\) 权质量 \(\ll1/L\)（Chebyshev）。区间上用均值加导数积分，再对 \(A\) 用微积分基本定理，内和至多常数倍

\[
\sum_{i,j=0,1}L^{-i-j}
\sup_A\|\partial_x^i\partial_A^j B_{k,A}\|_2
\]

（先在 \(x\in[0,1]\) 用 Cauchy，再放至全轴）。

频带 \(|\xi|\asymp T\)（首带 \(|\xi|\le1\)，其余二进）上，乘子为

\[
P_k(\xi)=\prod_{\ell\mid k}(1-e^{i\xi t_\ell}).
\]

取 \(z=1/\sqrt2,\ v(\ell)=z^{-1}\min(1,Tt_\ell)\)，平方自由乘法延拓。对 \(T\le L\) 有

\[
\sum_{k\le N}^{\rm sf}\frac{J(k)v(k)}k\ll T^{1/z},
\]

\[
\sum_{k\le N}^{\rm sf}
\frac{J(k)|P_k(\xi)|^2}{kv(k)}
\ll T^{2z}.
\]

展开 Euler 积，小素数 \(t_\ell<1/T\) 只费 \(O(1)\) 的对数，大素数用

\[
\sum_{1/T\le t_\ell\le1}
\frac{\cos(\xi t_\ell)}{\ell}\gg-1,
\]

由带 \(O(1/\log^2 x)\) 余项的素数倒数公式分部求和，积分误差 \(O(T^2/L^2)\)。

\(T>L\) 两积平凡界为 \(O(L^{1/z}),O(L^{4z})\)。

由

\[
|\partial_A^j\widehat F_A|
\ll_B h^{2-j}(1+h|\xi|)^{-B},
\]

Plancherel 后在 \(k\) 上带 \(v\) 用 Cauchy，每带至多

\[
\ll_B h^2(1+hT)^{-B}
T^{1/2+1/(2z)+z}
(1+T/L)(1+1/(hL)).
\]

这里 \(T\le L\)，更高带取 \(B=20\) 即可忽略。相加得 (2)。

这里可先把每带的 \(\widehat F_A\) 用与 \(A\) 无关的包络代掉，再对 \(k\) 求和，因而无需交换上确界与平均。

指数的选择来自极小化 \(z+1/(2z)\)。若直接对每个除数取绝对值，这一论证的乘子就失去了小素数给出的零点。正指数来自保留同一 \(k\) 的全部除数符号。

### 第4步 [猜测，最脆弱]

证明

\[
X_h:\qquad D\le M/2.
\]

上面的平方平均只控制中段，尚未估计 \(D\)。

### 第5步 [已知，由(1)]

真配对质量

\[
\sum_m w(m)1_{\mathbb P}(r)\ge O-D-E.
\]

取固定 \(h\) 使 (2) 小于 \(M/16\)，即得正性。

---

## 三、离靶子多远

[Stadlmann 引言及定理1](https://arxiv.org/pdf/2309.00425) 的光滑平方自由模路线从 Zhang、[Polymath8](https://arxiv.org/pdf/1402.0811) 到 \(1/2+1/40-\epsilon\)。

良分解方向有 Fouvry–Iwaniec、BFI \(4/7\)，三重良分解有 [Maynard](https://arxiv.org/pdf/2006.07088) 的 \(3/5\)、[Lichtman 定理1.7](https://arxiv.org/pdf/2309.08522#page=4) 的 \(66/107\) 及大余数版本 \(153/256\)、[Pascadi 定理1.3](https://arxiv.org/pdf/2505.00653#page=2) 固定非零余数 \(5/8\)，均略去 \(-\epsilon\)。[Drappeau](https://arxiv.org/pdf/1307.7554) 处理光滑整数。

| 条件 | Huang–Li 原版 | 本钥匙 |
|---|---|---|
| 扭曲模水平 | \(1/2+\delta\) | \(1/2-h\) |
| 余类 | 全部最大，原文允许固定 \(N\) | 只取 \(N\) |
| 模支撑 | 全模 | 平方自由模 |
| 求和方式 | 逐模绝对值 | 块内保留符号 |
| 精度 | 任意对数节省 | 固定主项比例 |

这里 \(d\) 可为接近水平的大素数，等分水平即排除良分解。

**差距在反射相关。** 连 \(d=1\) 块都需半段

\[
\left|\sum_{m<N/2}w(m)\mu(N-m)\right|\le M.
\]

没有从现有超半水平结果获得这一估计。

## 四、自检 0–7

0. **U** 在第4步失败，模型两端均换权。
1. 两种 Liouville 假权都把扭曲项变为普通项。
2. 半素数由 (1) 逐项消失，奇合数误差由 (2) 独立控制。
3. 始终固定 \(m+db=N\)，未用被否的矩或上确界。
4. 没有对 \(N\) 平均。
5. 全部所用模直接写进输入，无光滑模外推。
6. \(D\) 逐块取绝对值，比总和单侧约束强，未假设配对正性或 Li–Liu 谱条件。
7. 没有显式阈值，接不上快照的 \(4\cdot10^{18}+32768\)。

## 五、首检已做

取

\[
N\in\{100000,120120,500000,510510,
1000000,1000002,2000000,2042040\},
\]

\(h=1/16,1/32\)。

以 \(N\) 为种子随机二染素数，互补素数强制异色，中点排除。这是零配对样本，未认证 Lean 的全 AP 偏差。

初跑 Möbius 筛步长有误，修正后重跑，并独立枚举互补除数核对 \(G\)，误差低于 \(10^{-12}\)。

| 16组范围 | 真权 | 随机零配对 | 补数 \(1+\lambda\) |
|---|---:|---:|---:|
| \(D/O\)（模型用对应量） | 0.02332–0.12262 | 1.00082–1.14926 | 1.42120–5.34688 |
| \(E/O\) | 0.00128–0.12255 | 0.00158–0.12353 | 0 |

**检验通过，分块扭曲项具有分辨力。** 单看中段误差则不分离。

这些数不证明渐近界，也不确定可取的固定 \(h\)。

---

## 六、为什么色散法仍卡住

交叉分解后

\[
uv+dst=N.
\]

在 \((u,ds)=1\) 的光滑 \(v\) 求和中，Poisson 产生

\[
e\left(\frac{kN\bar u}{ds}\right),
\]

补全 \(u\) 得 \(S(a,kN;ds)\)。

若 \(t\) 带 Type II 系数，它随 \(v\) 变化，不能当常数。Linnik 色散平方还会遇到两组逆元相位差及相关系数。

例如设 \(Q_i=d_i s_i\)，两份同用一个 \(u\)，则必须兼顾 \(u\mid N-Q_it_i\)。在仅保留光滑权的模型中，相位为

\[
e\!\left(N\left(
\frac{k_1\bar u_1}{Q_1}
-\frac{k_2\bar u_2}{Q_2}\right)\right),
\qquad u\bar u_i\equiv1\pmod{Q_i}.
\]

回到原系数时，在 \(v_i=v_{0,i}+Q_i j_i\) 上，\(t_i=t_{0,i}-u j_i\)，平方展开含

\[
\beta(t_{0,1}-uj_1)
\overline{\beta(t_{0,2}-uj_2)}.
\]

这个相关项说明光滑变量假设在哪里失效。单个 Kloosterman 界没有给出此逐 \(N\) 相消。

退到半水平以下绕过了普通模数障碍，反射符号仍在。

## 七、和 hDeep 的关系

GRH 下，由本地 `FrontierGrhMediumZones.lean` 的 `per_denominator_energy`，宽弧模型的误差平方积分

\[
\ll H_*^2L^5=o(N/L),
\]

其中

\[
H_*=256\lfloor N^{1/3}\rfloor Q,\qquad
Q=\lfloor\log_2(N+2)\rfloor^2.
\]

Cauchy 配 Parseval 后，宽弧系数为

\[
\mathfrak S(N)N+o(N).
\]

几何和截尾及分母尾用

\[
\sum_q\frac{q^{1/2}\mu^2(q)|c_q(N)|}{\varphi(q)^2}
\ll N^{o(1)},
\]

其中 \(c_q\) 为 Ramanujan 和。

具体地，单个分母的几何核平方积分延至整周期，尾的相对代价是 \(O(q/H_*)\)。对 \(q\le N^{1/3}\) 用 \(q/H_*\le(q/H_*)^{1/2}\)，其余分母用 \(1\le q^{1/2}N^{-1/6}\)。

上述加权绝对和在 \(\ell\nmid N\) 处因子 \(1+O(\ell^{-3/2})\)，在 \(\ell\mid N\) 处 \(1+O(\ell^{-1/2})\)，所以两尾都是 \(o(N)\)。高次素数幂对总系数只费 \(O(\sqrt N L^3)\)。

故有

\[
\boxed{
\mathrm{GRH}+EH_\mu(N^{1/2+\delta})
\Longrightarrow \mathrm{hDeep}.
}
\]

这里合用了 BV 和前述平方模观察。

\(X_h\) 只保证正常数比例，不能据此推出 hDeep。hDeep 的单侧总量也未给各块界。没有证明逻辑独立。

两者共同要求指定 \(N\) 的带符号相消，但强度和量词不同。

---

## 八、覆盖说明

- **[已打开]** 上链 Huang–Li、Aquila、Polymath8、Maynard、Lichtman、Pascadi、Stadlmann、Drappeau 论文 PDF 相关页及 Kedlaya 讲义。
- **[已打开]** 本地任务书、共同说明、入场表、现状整理、D/E 节选、MinorFloor、DeepEquivalence、MediumZones、LiouvilleFamilyShadow、ROADMAP、gaps.json 相关声明或条目。快照未运行。
- **[只看到摘要]** 搜索返回的 2611.29075 摘要片段，未用于证明。
- **[二手，未打开原文]** Huang–Li 期刊版、Linnik、Fouvry、BFI、Zhang、BV 和 Selberg 原作。Aquila §14 引用的 `comparison/` 研究笔记也未打开，不据此认领水平纪录。
- **[凭记忆，未核]** 经典素数定理余项、除数矩及 Rankin 技巧，无额外文献编号。

GRH 只作条件。

## 九、创建的全部文件

均位于指定的 `ws\K10` 工作目录。

| 文件 | 内容 |
|---|---|
| [结果.md](./结果.md) | 完整中文数学研究报告 |
| [check.py](./check.py) | 可复现的16组数值检验、假权对照与恒等式交叉验证 |

**最终判断：值得保留这把钥匙进入独立复核。** 优先复核第3步的中段误差估计。若成立，下一轮应集中攻击第4步的反射 Möbius 分块相消。此次尚未消除那个真正的奇偶性缺口。