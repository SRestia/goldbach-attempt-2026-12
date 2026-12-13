# 路线 D 第三轮报告：高频 Möbius 系数与移动 Kloosterman 分数和

**结论：未闭合。** 即使只取第二轮式 (37) 中 \(q,d,\ell\asymp\sqrt N\) 的平衡困难块，并暂时固定终点 \(y=N-1\)，仍缺一条联合抵消估计。

本轮得到的主要进展是：

1. 对带任意附加线性相位的 Möbius 逆元和，证明了逐模、逐频率的幂次节省，适用于题目建议的 \(d\) 侧。
2. 对真实高频系数证明了新的联合均方及四次矩界。将其代入 Deshouillers–Iwaniec 谱估计，最大项从 \(N^{3/2+o(1)}\) 降至 **\(N^{9/8+o(1)}\)**。
3. 证明了若干允许逐模移动的频率子范围，并在同一个二次相关和中同时去掉三个算术近对角和一个频率差带。
4. 对真实系数的逐解绝对总量证明了带幂次误差的渐近公式，确定了直接取绝对值究竟损失在哪里。
5. 将未解决的估计精确写成式 (62)，以及进一步缩小后的等价断点式 (125)。

完整推导、引用核对和数值检查共 29 节，已写入 [route_D_r3.md](G:/Projects/Ai%20For%20Math%20-%20Claude/work/goldbach-pure/wsHLD/route_D_r3.md)。

以下是完整结果摘要。全文固定一个充分大的偶数 \(N\)，只允许 Dirichlet GRH，包括 \(\zeta\)。没有对 \(N\) 平均，没有采用例外集结论，也没有依赖特定外部 \(\mu(q)\) 符号。

---

## 一、精确目标

记
\[
M=\sqrt N,\qquad L=\log N,\qquad e(x)=e^{2\pi ix},
\]
\[
I=[3M/4,4M/5],\qquad P=\lceil M\rceil,
\]
\[
\mathcal Q=\{q\in I:\mu^2(q)=1,\ (q,N)=1\}.
\]

沿用第二轮的平衡块，令
\[
u_d=\mu(d)1_{d\in I,(d,N)=1},
\qquad
v_\ell=\Lambda(\ell)1_{\ell\in I,(\ell,N)=1}.
\]

取固定光滑函数 \(w\)，支撑于 \((0.4,0.7)\)，在 \([0.45,0.584]\) 上为 1。定义
\[
m_q(k)=\mu(k)1_{(k,qN)=1}w(k/M),
\]
\[
A_q(a)=\sum_{k=1}^{P}m_q(k)e(-ak/P).
\]

高频集合取中心化代表元
\[
\mathcal H=\{a\bmod P:|a|>M^{0.96}\}.
\]

这里的 \(M^{0.96}=MN^{-0.02}\) 是第二轮的原阈值。

再令
\[
C_{qr}(a;y)=
\sum_{\substack{(d,q)=1\\d\ell\le y}}
u_dv_\ell
e\left(
\frac{rN\bar d}{q}
-\frac{r\ell}{q}
-\frac{ad\ell}{qP}
\right),
\]
\[
Z_{qr}(y)=
\frac1{qP}\sum_{a\in\mathcal H}
A_q(a)e(aN/(qP))C_{qr}(a;y).
\]

平衡块需要证明
\[
\boxed{
\sum_{q\in\mathcal Q}
\max_{y<N}
\left|\sum_{r\bmod q}Z_{qr}(y)\right|
\ll_A M^2L^{-A}.
}
\tag{38}
\]

其中任意固定 \(A>0\)。

原第二轮式 (36) 还包含其他尺度。解决这个平衡块本身尚不足以覆盖全部 (36)。

---

## 二、证明链

### 1. 高频表示和互反换元　【已证】

定义实变量上的高频插值
\[
U_q(z)=\frac1P\sum_{a\in\mathcal H}A_q(a)e(az/P).
\]

由有限傅里叶反演和 Dirichlet 核估计，
\[
|U_q(z)|+|U_q'(z)|\ll 1+\log M.
\tag{61}
\]

利用 \((q,N)=1\)，作置换
\[
j\equiv rN\pmod q,\qquad
r_q(j)\equiv j\bar N\pmod q.
\]

引入任意复权 \(|\beta_q|\le1\)，定义
\[
W_{j,d,q}=
\frac{\beta_qu_d1_{(d,q)=1}}q
\sum_{\ell:d\ell\le y_q}
v_\ell U_q((N-d\ell)/q)
e(-r_q(j)\ell/q).
\]

那么精确目标成为
\[
\boxed{
\sup_{\substack{|\beta_q|\le1\\y_q<N}}
\left|
\sum_{q\in\mathcal Q}
\sum_{\substack{d\in I\\(d,q)=1}}
\sum_{1\le j\le q}
W_{j,d,q}e(j\bar d/q)
\right|
\ll_A M^2L^{-A}.
}
\tag{62}
\]

**这是第一条尚未证明的具体 Kloosterman 分数和估计。**

另外，题目建议的互反公式精确成立：
\[
e(rN\bar d/q)
=
e(-rN\bar q/d)e(rN/(qd)).
\tag{39}
\]

也可以令 \(r\equiv bd\pmod q\)，将两个相位合并为
\[
e\left(\frac{b(N-d\ell)}q+
\frac{a(N-d\ell)}{qP}\right).
\tag{40}
\]

完整求完 \(b\) 后，非单位元 \(d\) 自动消失。如果尚未求完 \(b\)，则必须保留互素条件，或显式处理补入的非单位元。

---

### 2. 固定 \(r,a\)，先做 \(\ell\) 上的素数指数和　【已证，未达目标】

令
\[
\xi=\frac rq+\frac{ad}{qP}
=\frac bs+\gamma,\qquad (b,s)=1,
\qquad J=1+M|\gamma|.
\]

在 GRH 下，本轮证明
\[
\boxed{
\left|\sum_\ell v_\ell e(-\xi\ell)\right|
\ll N^{o(1)}
\left(\frac{M}{sJ}+\sqrt{MsJ}\right).
}
\tag{53}
\]

该估计允许截短 \(\ell\) 区间。

证明使用单位群上的特征展开。主特征产生指数积分，其余特征通过 \(-L'/L\) 的 Mellin 表达式和 GRH 控制。积分权的 Mellin 一范数由 Plancherel 和非驻相估计控制。

结果有两个限制。

- 小分母有理点附近存在真实的素数主项，不能统一删除。
- 即使按通常的 \(\sqrt M\) 分母尺度取得 \(M^{3/4+o(1)}\) 误差，恢复全部 \(q,r,a,d\) 后，逐项取绝对值的预算仍达
  \[
  M^{13/4+o(1)}.
  \]

即使额外假定每个素数和都达到平方根量级，这种求和次序仍只得到 \(M^{3+o(1)}\)，目标是 \(M^2L^{-A}\)。

因此，建议 (a) 可用于频率子范围，单独使用不能完成联合估计。

---

### 3. 固定 \(q,r\)，直接估计 Möbius 逆元和　【已证，本轮新增】

这是针对建议 (b) 得到的主要单边结果。

对任意 \(I'\subset I\)，定义
\[
D(q,r;t,\theta)=
\sum_{\substack{d\in I'\\(d,qN)=1}}
\mu(d)d^{-it}
e\left(\frac{rN\bar d}{q}+\theta d\right).
\]

对所有 \(q\in\mathcal Q\)、\(r\bmod q\)、\(|t|\le CM\) 和任意实数 \(\theta\)，本轮得到
\[
\boxed{
\begin{aligned}
D(q,r;t,0)&\ll M^{29/30+o(1)},\\
D(q,r;0,\theta)&\ll M^{33/34+o(1)},\\
D(q,r;t,\theta)&\ll M^{53/54+o(1)}.
\end{aligned}
}
\tag{134}
\]

三个指数分别选择了不同的分解参数。

特别地，第二行直接允许原问题要求的
\[
\theta=-\frac{a\ell}{qP}.
\]

#### 证明要点

**3.1　Möbius 的双线性分解【已证】**

令 \(\mu_{\le U}\)、\(\mu_{>U}\) 表示截断的 Möbius 函数。对 \(d>U\)，有
\[
\mu(d)=
-(1*\mu_{\le U}*\mu_{\le U})(d)
+(1*\mu_{>U}*\mu_{>U})(d).
\]

把逆元相位约到模数
\[
m=q/(r,q).
\]

小模数用 GRH 及特征展开，中间范围用完整和的 Weil 界，大模数利用倒数加性能量。

**3.2　倒数加性能量【已证】**

记 \(E_m(U)\) 为四个模 \(m\) 单位元在长度 \(U\) 区间内满足
\[
\bar u_1+\bar u_2\equiv
\bar u_3+\bar u_4\pmod m
\]
的解数。

证明了所需范围内
\[
E_m(U)\ll
M^{o(1)}
\left(U^2+U^3\sqrt{U/m}\right).
\tag{127}
\]

核心是对固定逆元和作有理逼近，再利用整数分解
\[
(au-t_0)(av-t_0)=t_0^2+abm
\]
和除数界计数。

**3.3　带线性相位的 Type II【已证】**

在 \(d=uv\)、\(UV\asymp M\) 的双线性块，对较短变量施 Cauchy，展开后按
\[
h=v'-v
\]
分组。

附加相位变为 \(e(-\theta hu)\)，对固定 \(h,u\) 与 \(v\) 无关。

又因 \(m\) 平方自由，映射
\[
v\longmapsto \bar v-\overline{v+h}\pmod m
\]
的像重数至多
\[
2^{\omega(m)}(m,h).
\]

随后使用四次 Hölder 和上述加性能量。

这一处理使任意线性相位得以保留，没有要求 \(a\) 或 \(\ell\) 很小。

**3.4　完整和输入【引用】**

普通 Kloosterman 和采用 [Maynard III，引理 10.4](https://arxiv.org/html/2006.08250v1#S10) 所列的 Weil 界。有理函数差分采用 [D. H. J. Polymath，引理 4.2](https://msp.org/ant/2014/8-9/ant-v8-n9-p.pdf#page=72)，核对了非退化条件及平方自由模数逐素数分解。

#### 为什么仍然不够

直接将第二行代回原式，逐个恢复其余变量，得到的预算为
\[
M^{5/2+33/34+o(1)},
\]
仍然远大于 \(M^2L^{-A}\)。

这里已经有真正的 Möbius 逆元和幂次节省。损失发生在恢复高频系数、素数变量和全部逆元频率时。

---

### 4. 对 \((q,d)\) 互反及 Bettin–Chandee　【已证代入，未达目标】

互反后，
\[
e(rN\bar d/q)
=e(-rN\bar q/d)e(rN/(qd)).
\]

当 \(r\asymp M\) 时，最后的实相位在平衡矩形上的变化可达 \(M\) 量级，不能无代价地吸收到固定光滑权里。

核对 [Bettin–Chandee，定理 1](https://arxiv.org/pdf/1502.00769#page=2) 后，固定 \(r\) 的直接代入产生的乘子部分为
\[
M^{19/20+o(1)}(1+|r|)^{1/2}.
\]

在 \(r\asymp M\) 上达到 \(M^{1.45+o(1)}\)，尚未计入系数二范数。

改用 \(j=rN\bmod q\) 可以消除大乘子。对乘积变量再作 Mellin 分离，固定 \(j,t\) 的双线性估计确实有节省，但恢复全部 \(j,t\) 的预算仍为
\[
M^{2.95+o(1)}.
\]

这里不能直接把 \(j\) 当成独立的第三支权，因为素数和中的 \(r_q(j)\) 同时依赖 \(j,q\)。

因此，建议 (c) 改善了相位的组织方式，仍未产生足够的联合抵消。

---

## 三、与 Deshouillers–Iwaniec 逐项比较

### 5. 经典 DI 公式　【引用】

采用 [Maynard II，引理 6.12](https://arxiv.org/html/2006.07088v1#S6.L12) 记载的修正版 Deshouillers–Iwaniec 定理 12。

对具有固定光滑权的两个变量 \(u\sim C,v\sim D\)，其余变量 \(r\sim R,s\sim S,j\sim T\) 允许任意复系数 \(b_{j,r,s}\)，相位为
\[
e\left(\frac{j\overline{vr}}{us}\right).
\]

相应估计为
\[
\ll N^\epsilon\|b\|_2\mathscr J,
\]
其中
\[
\boxed{
\mathscr J^2=
CS(RS+T)(C+DR)
+C^2DS\sqrt{(RS+T)R}
+D^2TR.
}
\tag{64}
\]

我打开了 [DI 原刊扫描入口](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0070/LOG_0018.pdf)，但该文件只返回两页，未读到原刊定理 12 正文。以上精确公式及末项修正以已核读的 Maynard 版本为准。

### 6. 未合并的真实系数　【已证】

对式 (62)，直接用
\[
R,S,T\asymp M,\qquad C=D=3/4.
\]

选取光滑函数，使两个光滑变量只能取整数 1。

这是合法的退化代入。若把 \(\mu(d)\)、任意 \(\beta_q\) 或 \(U_q\) 直接塞入固定光滑权，将不满足原定理条件。

本轮进一步证明了，在完整终点、\(|\beta_q|=1\) 下，
\[
\boxed{
\|W\|_2^2\asymp
M^2L\left(\frac{\varphi(N)}N\right)^3.
}
\tag{80}
\]

因此该系数的幂次尺度确为 \(M^{1+o(1)}\)。

逐项代入得到：

| DI 中的项 | \(\mathscr J^2\) 的尺度 | 开根并乘系数范数 | 距目标 \(N\) 的幂差 |
|---|---:|---:|---:|
| \(CS(RS+T)(C+DR)\) | \(M^4\) | \(N^{3/2+o(1)}\) | \(+1/2\) |
| \(C^2DS\sqrt{(RS+T)R}\) | \(M^{5/2}\) | \(N^{9/8+o(1)}\) | \(+1/8\) |
| \(D^2TR\) | \(M^2\) | \(N^{1+o(1)}\) | 仍缺对数节省 |

直接代入的第一项过大。

### 7. 先合并 \(d\)，再作 DI　【已证，本轮主要改进】

通过 \(r\equiv bd\bmod q\) 重新排列频率。

令
\[
G(\alpha)=\sum_{d,\ell}u_dv_\ell e(-\alpha d\ell),
\qquad
\alpha_{qba}=\frac{bP+a}{qP},
\]
并定义
\[
B'_{b,q}=
\frac1{qP}\sum_{a\in\mathcal H}
A_q(a)e(N\alpha_{qba})G(\alpha_{qba}).
\]

这里采用先补入非单位 \(d\)、完成所有 \(b\) 后再消去的约定。保留互素条件的版本也可通过除数容斥取得相同的幂次界。

本轮证明了
\[
\boxed{
\sum_{q\in\mathcal Q}\sum_{b\bmod q}
|B'_{b,q}|^2\ll M^{5/2+o(1)}.
}
\tag{68}
\]

直接在 \(d\) 上用长度 Cauchy 只能给出 \(M^{3+o(1)}\)。

式 (68) 使用长度约 \(1/M\) 的短频率区间、GRH 下 Möbius 系数的混合大筛，以及带限插值。完整证明在第三轮稿第七节。

令
\[
j\equiv bN\pmod q,\qquad
\widetilde W_{j,q}=\beta_qe(-j/q)B'_{b,q}.
\]

这时
\[
\|\widetilde W\|_2\ll M^{5/4+o(1)}.
\]

DI 可以取
\[
R\asymp1,\qquad S,T\asymp M,\qquad C=D=3/4.
\]

新的逐项比较为：

| DI 中的项 | \(\mathscr J^2\) 的尺度 | 开根并乘 \(M^{5/4}\) | 距目标 \(N\) 的幂差 |
|---|---:|---:|---:|
| \(CS(RS+T)(C+DR)\) | \(M^2\) | **\(N^{9/8+o(1)}\)** | **\(+1/8\)** |
| \(C^2DS\sqrt{(RS+T)R}\) | \(M^{3/2}\) | \(N^{1+o(1)}\) | 仍缺对数节省 |
| \(D^2TR\) | \(M\) | \(N^{7/8+o(1)}\) | 已有 \(1/8\) 幂省 |

**故这条经过合并的 DI 估计链，明确差在第一项的 \(N^{1/8}\)，第二项也尚未提供所需的任意负对数幂。**

### 8. 改进型完整 Kloosterman 和谱界　【引用及已证代入】

另行核对了 [Pascadi，Compositio Mathematica 正式版定理 3.10](https://www.cambridge.org/core/journals/compositio-mathematica/article/smooth-numbers-in-arithmetic-progressions-to-large-moduli/D8E4EE07BDAA6D41CCD8C5455D81CD7A)。

其相关估计为
\[
\begin{aligned}
\ll N^\epsilon&
\left(1+\frac C{R\sqrt S}\right)^{\theta_{\max}}
\|a\|_2\sqrt{YRS}\\
&\times
\left(
\frac{C^2}{R}(X+RS)(Y+RS)+XY
\right)^{1/2},
\end{aligned}
\]
其中 \(\theta_{\max}\le7/32\)。

通过完整 Kloosterman 和的傅里叶反演，保持原定理对各支系数和共同加性相位的限制，所得最大项仍为
\[
N^{9/8+o(1)}.
\]

这个代入中例外谱因子已经是 \(O(1)\)。即使形式上令 \(\theta_{\max}=0\)，关键指数也不会改变。

因此这里的主要问题不能归结为尚未证明 Ramanujan 猜想。

### 9. 如何解读 \(1/8\) 的差距

这个 \(1/8\) 是上述两种已核实的谱公式和本轮已证系数范数相乘后的差距。

对合并后的任意数组，Cauchy 所产生的 \(M\) 倍二范数因子可以达到，取与 \(e(j/q)\) 相反的相位即可。

要通过这一表示继续改进，需要利用真实数组 \(\widetilde W\) 的额外结构，或者证明更强的系数范数界。

**不能由此断言所有谱方法都必然损失 \(N^{1/8}\)。** 事实上，直接保留真实解集已经可以得到最坏 \(O(N)\) 的界，见下文。

---

## 四、高频联合估计取得的部分成果

### 10. 高频 Mellin 系数的四次矩　【已证】

取固定光滑权 \(\psi\)，定义
\[
V_q(t)=
\int\psi(x)U_q(N/q-Px)x^{it-1}\,dx.
\]

在高频驻相范围
\[
\mathcal T=\{t:cM^{0.96}\le|t|\le CM\},
\]
本轮证明
\[
\boxed{
\sum_{q\in\mathcal Q}
\int_{\mathcal T}|V_q(t)|^4dt
\ll M^{o(1)}.
}
\tag{88}
\]

这里的 \(N\) 固定。

证明利用 \(N/(qP)\) 的采样结构，并在四次矩展开后同时控制两对变量的和与积。相较逐模二次矩，这一步利用了高频系数随 \(q\) 的实际移动关系。

### 11. 原始逆元频率的任意子集　【已证】

每个 \(q\) 可独立选取任意集合
\[
\mathcal R_q\subset\mathbb Z/q\mathbb Z,
\qquad |\mathcal R_q|\le H.
\]

有
\[
\boxed{
\sum_q\sum_{r\in\mathcal R_q}|Z_{qr}(y_q)|
\ll M^{o(1)}
\min\left(M^{13/8}H,\,
M^{7/4}H^{3/4}\right).
}
\tag{92}
\]

因此，只要
\[
H\le M^{3/8-\delta},
\]
就已经取得固定幂次节省。

此处的子集可以随 \(q,N\) 任意变化，也可经 \(j=rN\bmod q\) 置换。

### 12. 重排频率 \(b=r\bar d\bmod q\) 的任意子集　【已证】

由式 (68)，若逐模任选集合 \(\mathcal V_q\)，且
\[
\sum_q|\mathcal V_q|\le M^{3/2-\delta},
\]
则
\[
\sum_q\sum_{b\in\mathcal V_q}|B'_{b,q}|
\ll M^{2-\delta/2+o(1)}.
\tag{70}
\]

这里的 \(b\) 和原始的 \(r\) 是不同坐标，不能将两个结论直接叠加。

### 13. 逐模移动的连续频率区间　【已证】

每个 \(q\) 独立选择长度至多 \(H\) 的连续剩余类区间 \(J_q\)，允许绕回。

保留区间内部符号后，有
\[
\boxed{
\sum_q\left|\sum_{b\in J_q}B'_{b,q}\right|
\ll M^{2+o(1)}
\left((H/M)^{1/4}+M^{-0.02}\right).
}
\tag{96}
\]

只要 \(H\le M^{1-\delta}\)，便有幂次节省。

例如 \(H=M^{0.92}\) 时，右侧为
\[
N^{0.99+o(1)}.
\]

这些区间不要求共同中心。

### 14. 原始 \(r,a\) 的联合均方　【已证】

另有一条不需要 GRH 的估计：
\[
\boxed{
\sum_{q\in\mathcal Q}\sum_{r\bmod q}\sum_{a\bmod P}
\max_{y<N}|C_{qr}(a;y)|^2
\ll M^{5+o(1)}.
}
\tag{143}
\]

证明通过展开平方、利用逆元同余及整数
\[
N(d'-d)+dd'(\ell'-\ell)
\]
的除数结构完成，并作最大部分和分解。

上述频率子范围的移动截断处理见第三轮稿第 26 节。没有把固定终点的结论直接替代题目要求的 \(\max_{y<N}\)。

---

## 五、进一步对真实算术系数作色散

### 15. 两次色散后的三项约化　【已证，部分成果】

在已经估小低频的条件下，回到真实等式
\[
qk+d\ell=N.
\]

记
\[
T(X,Y;E)=
\sum_{\substack{q\in\mathcal Q,\ d,\ell\in I\\
qk+d\ell=N\\
(d\ell,N)=1,\ (k,qN)=1,\ E}}
\beta_q\mu(d)X(k)Y(\ell).
\]

设
\[
U=\exp((\log L)^3),
\]
并令 \(G_1(n)\) 表示 \(n\) 含有位于
\[
\left(\exp((\log L)^4),\,
N^{1/(\log L)^2}\right]
\]
中的素因子。

定义
\[
\mathcal M_1=-1*\mu_{\le U}*\mu_{\le U},
\quad
\mathcal M_2=1*\mu_{>U}*\mu_{>U},
\]
\[
\mathcal L_2=1*\mu_{>U}*\Lambda_{>U}.
\]

通过标记素因子、两次色散、交叉项 Poisson 求和及 Bettin–Chandee 估计，得到
\[
\boxed{
\begin{aligned}
\mathscr S_{\rm hi}(\beta)
={}&T(\mathcal M_2,\mathcal L_2;G_1(k))\\
&+T(\mathcal M_2,\Lambda;\neg G_1(k))\\
&+T(\mathcal M_1,\Lambda;\neg G_1(d))\\
&+O_A(NL^{-A}).
\end{aligned}
}
\tag{101}
\]

其中后两项各自已经有
\[
O(NL^{-1+o(1)}).
\]

因此在 \(o(N)\) 精度下，第一项承接了主要困难，即 Möbius 与素数两侧同时进入长因子余项的情形。

但原目标要求任意对数幂节省，所以三项仍须保留。

本轮还核对了交叉项中的互素容斥。式 (107) 必须保留 \(f\mid(j,N)\) 的条件。漏掉该条件会造成实际错误，详见数值核验部分。

---

## 六、精确确定直接取绝对值造成的损失

### 16. 真实绝对总量的渐近公式　【已证，本轮新增】

令
\[
\pi_N=\frac{\varphi(N)}N,
\qquad
R_{q,d}=\sum_{j=1}^q W_{j,d,q}e(j\bar d/q),
\]
在此取 \(\beta_q=1,y=N-1\)。

由于 \(|I|<q\)，固定 \(q,d\) 后，同余条件至多选出一个 \(\ell\)。

通过固定模数的逆元素数分布、平方自由筛、CRT 局部计数及前述 Möbius 逆元和估计，本轮得到
\[
\boxed{
\begin{aligned}
\sum_{q,d}|R_{q,d}|
={}&
\frac{\log(16/15)}{400}\,
N\pi_N^2\\
&\times\prod_{p\nmid N}
\left(1-\frac4{p^2}+\frac3{p^3}\right)
+O(N^{0.99975}).
\end{aligned}
}
\tag{141}
\]

所以
\[
\sum_{q,d}|R_{q,d}|
\asymp N\pi_N^2.
\]

特别是在 \(N=2^m\) 上，该量具有真正的 \(N\) 量级。

这精确说明了为什么完成全部逆元频率后，再逐 \(d\) 取绝对值，无法得到所需的任意对数幂节省。

这里没有得到有符号目标和的下界，不能据此否定式 (62)。

### 17. 与奇偶障碍的关系

上述渐近计数使用了真实 \(\Lambda\) 的素数幂支撑、平方自由指示 \(\mu^2\)，以及无符号 CRT 局部计数。

这些步骤识别了真实解集的大小。它们尚未控制
\[
\mu(d)\mu(k),\qquad qk+d\ell=N
\]
在真实解集上的联合符号。

因此，这部分结果没有越过任务书所说的奇偶障碍。

---

## 七、最终断点可以进一步缩小

### 18. 转化为二次相关　【已证】

定义
\[
P_q(d,\ell,b)=
\frac{u_dv_\ell}{q}
1_{(d,q)=1}1_{d\ell\le y_q}
U_q((N-d\ell)/q)
e\left(\frac{b(N-d\ell)}q\right),
\]
\[
S_q=\sum_{d,\ell,b\bmod q}P_q(d,\ell,b).
\]

由于 \(|S_q|\ll ML\)，在要求任意负对数幂的量词下，式 (62) 等价于
\[
\boxed{
\sum_{q\in\mathcal Q}|S_q|^2
\ll_A M^3L^{-A}.
}
\tag{120}
\]

从左侧的二次矩返回原目标只需 Cauchy，并把所需对数指数加倍。

### 19. 同时去掉四类近对角　【已证】

固定 \(A>0\)，令
\[
D_*=\frac{M}{L^{A+10}}.
\]

允许每个 \(q\) 独立选择长度至多 \(M^{0.92}\) 的剩余类区间 \(\mathcal J_q\)。

记 \(\mathcal T_q^*\) 为满足以下四项条件的两份变量：
\[
\begin{aligned}
|d_1-d_2|&>D_*,\\
|\ell_1-\ell_2|&>D_*,\\
|d_1\ell_1-d_2\ell_2|&>MD_*,\\
b_1-b_2\bmod q&\notin\mathcal J_q.
\end{aligned}
\]

本轮证明了
\[
\boxed{
\begin{aligned}
\sum_q|S_q|^2
={}&\sum_q\sum_{\mathcal T_q^*}
P_q(d_1,\ell_1,b_1)
\overline{P_q(d_2,\ell_2,b_2)}\\
&+O_A(M^3L^{-A}).
\end{aligned}
}
\tag{125}
\]

其中三个算术近对角先通过正交恢复真实解集处理，再用分块和频率差带估计处理第四项。

这四项可以在同一条相关和中同时删除。

### 20. 剩余远距离相关　【断点】

因此最终需要的估计可以写成
\[
\boxed{
\left|
\sum_{q\in\mathcal Q}
\sum_{\mathcal T_q^*}
P_q(d_1,\ell_1,b_1)
\overline{P_q(d_2,\ell_2,b_2)}
\right|
\ll_A M^3L^{-A}.
}
\]

要求对每个充分大的固定偶数 \(N\)，并允许各个模数独立选择 \(y_q<N\)。

这里仍然保留了：

- 两份真实的高频 Möbius 系数；
- 两份真实的素数权；
- 逐模移动的 Kloosterman 相位；
- 远离算术对角与频率对角的联合相关。

尚未证明其具有所需抵消。

这是本轮能够给出的最具体的剩余断点。

---

## 八、与第二轮相比新增了什么

| 项目 | 第二轮状态 | 第三轮结果 |
|---|---|---|
| 高频 Möbius 与逆元相位 | 提出式 (36)、(37) | 式 (62) 的精确三变量数组 |
| 素数侧加性指数和 | 未完成联合估计 | 得到含主项及分母依赖的式 (53) |
| Möbius 逆元和 | 单边结构有待利用 | 任意线性相位下 \(M^{33/34+o(1)}\) |
| Möbius 逆元与 Mellin 联合扭曲 | 未取得对应逐模界 | \(M^{53/54+o(1)}\) |
| 真实系数范数 | 缺少准确量级 | 证明式 (80) |
| 合并频率联合均方 | 长度 Cauchy 为 \(M^{3+o(1)}\) | 降至 \(M^{5/2+o(1)}\) |
| DI 逐项预算 | 尚未精确定位 | 合并后 \(N^{9/8},N,N^{7/8}\) |
| 高频 Mellin 四次矩 | 未取得 | 式 (88) |
| 原逆元频率任意子集 | 未覆盖 | 每模 \(M^{3/8-\delta}\) 个 |
| 逐模移动连续频率区间 | 未覆盖 | 长度 \(M^{1-\delta}\) |
| 实际逐解绝对量 | 粗略尺度 | 带 \(O(N^{0.99975})\) 误差主项 |
| 算术二次相关 | 未作最终分离 | 式 (125) 同时删除四类近对角 |
| 完整平衡困难块 | 未闭合 | **仍未闭合** |

---

## 九、数值及代数核验

第三轮脚本共通过 **64,726 项有限检查**。

检查内容包括：

- 原始逆元正交、互反、频率重排及归一化；
- 高频投影和移动截点；
- 两个卷积恒等式及素因子标记；
- 二次相关中的频率差；
- 倒数加性能量及平方自由模数的像重数；
- 式 (134) 的三套指数参数；
- 式 (141)、(142) 的局部因子。

交叉项式 (107) 共核验 5,953 组互素条件。若故意撤掉 \(f\mid(j,N)\) 的容斥，则有 2,281 组不一致。

另外，用原第二轮阈值完成了一个非空高频样本：
\[
N=1125904201814016=(33554496)^2,
\quad q=26004761.
\]

| 检查项目 | 结果 |
|---|---:|
| 两种独立枚举得到的 \((d,\ell)\) | 均为 1,903 个 |
| 不同移动截点 | 1,734 个 |
| 原阈值高频个数 | 3 |
| 全频有符号和 | \(212.440273747\) |
| 逐解绝对总量 | \(29170.3016336\) |
| 高频有符号和 | \(-0.0153073607151\) |
| 高频移动最大绝对值 | \(0.0196019301399\) |
| 两种高频计算最大差 | \(3.65\times10^{-17}\) |

所有复数浮点检查的最大绝对误差约为 \(2.86\times10^{-11}\)。

该大样本特意选在原高频带刚非空的位置，只有三个高频。它只能验证公式和端点实现，不能用于外推渐近抵消。

复现命令已写入报告：

```powershell
& 'D:/anaconda/python.exe' -I -B -X utf8 .\route_D_r3_checks.py --natural
```

---

## 十、文献核读范围

本轮实际打开并使用的外部输入包括：

- [He–Huang，引理 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740?download.pdf=#page=4)，GRH 下倒 \(L\) 函数估计。
- [Maynard II，引理 6.12](https://arxiv.org/html/2006.07088v1#S6.L12)，修正后的 Deshouillers–Iwaniec 公式。
- [Maynard III，引理 10.4](https://arxiv.org/html/2006.08250v1#S10)，普通完整 Kloosterman 和。
- [D. H. J. Polymath，引理 4.2](https://msp.org/ant/2014/8-9/ant-v8-n9-p.pdf#page=72)，有限域有理函数和。
- [Bettin–Chandee，定理 1](https://arxiv.org/pdf/1502.00769#page=2)，Kloosterman 分数三线性估计。
- [Pascadi，正式版定理 3.10](https://www.cambridge.org/core/journals/compositio-mathematica/article/smooth-numbers-in-arithmetic-progressions-to-large-moduli/D8E4EE07BDAA6D41CCD8C5455D81CD7A)，改进的完整 Kloosterman 和谱估计。
- [Pascadi，GAFA 正式版定理 1.1](https://link.springer.com/article/10.1007/s00039-026-00746-0)，用于第十一节的辅助 CRT 与扩模估计。

没有读到 DI 原刊定理 12 的正文，没有另查 Weil 最初论文，也没有独立使用 Duke–Friedlander–Iwaniec 的早期双线性定理。

本轮没有将未核实的预印本用作证明输入。前述最佳谱代入仅限于实际核对过的公式及参数。

---

## 十一、创建的全部文件

本轮新增两个文件，均位于授权的 `wsHLD` 目录。

| 文件 | 内容 |
|---|---|
| [route_D_r3.md](G:/Projects/Ai%20For%20Math%20-%20Claude/work/goldbach-pure/wsHLD/route_D_r3.md) | 第三轮完整中文研究稿，29 节，式 (38)–(144)，170,933 字节 |
| [route_D_r3_checks.py](G:/Projects/Ai%20For%20Math%20-%20Claude/work/goldbach-pure/wsHLD/route_D_r3_checks.py) | 恒等式、参数、局部计数及原阈值高频核验，21,540 字节 |

前两轮创建的三个文件均保持原样：

- [route_D_proofs.md](G:/Projects/Ai%20For%20Math%20-%20Claude/work/goldbach-pure/wsHLD/route_D_proofs.md)
- [route_D_typeII.md](G:/Projects/Ai%20For%20Math%20-%20Claude/work/goldbach-pure/wsHLD/route_D_typeII.md)
- [route_D_checks.py](G:/Projects/Ai%20For%20Math%20-%20Claude/work/goldbach-pure/wsHLD/route_D_checks.py)

---

## 十二、最终判断

本轮最重要的结论可以归结为两个定量差距。

**谱估计方面**，合法合并系数后，已经把 DI 最大项降到
\[
N^{9/8+o(1)}.
\]
其中第一项仍差 \(1/8\) 个 \(N\) 的指数，第二项仍缺任意负对数幂。

**直接算术估计方面**，真实逐解绝对总量已经确定为
\[
\asymp N\left(\frac{\varphi(N)}N\right)^2.
\]
在最坏情形已有正确的 \(N\) 幂次，剩下的是联合符号的任意负对数幂抵消。

两条路线最终都归结到式 (62)，或等价地归结到式 (125) 的远距离相关。

**第三轮未证明平衡块，未证明完整式 (36)，未证明所需的扭曲 Elliott–Halberstam 估计，也没有得到有效的 \(N_0\)。** 所列成果全部按部分成果交付。