# F1　对新增两份报告的核验与 Type II 剩余项

此处的依据是授权查阅的 HL0_r1.md 第十节与 HLF2_r1.md 第三节，未访问另外两个工作区的底稿。以下给出独立核算。补充文件 F1_dispersion.md、F1_composites.md 采用本节记号或在文内重定义。只用任务准许的 Dirichlet GRH，使用其他已发表估计的地方另列出处。

## 1　端点与短约数部分

HL0 所述遗漏的 $(z,N)=1$ 必须保留。F1_proof.md 的 (6) 对 $z=[b^2,d]$ 非互素的项只数素数幂，未套用主项。其 (8) 独立证明了 HL0 第十节的端点公式。因此 HL0 的加权端点绝对和若为 $o(N)$，确实足够。这个蕴含未证明前提本身。

以下 $H,D\le N$。记
\[
 \mathcal M_H(a)=
 \sum_{\substack{q\le H\\(q,N)=1}}\max_{y<N}
 \left|\sum_{n\le y,\ q\mid N-n}a(n)\mu(N-n)\right|.
\]
也可把模数范围换成其任何子集。对于 $|b_d|\le1$，
\[
 \boxed{\quad
 \mathcal M_H\left(\sum_{d\le D,d\mid n}b_d\right)
 \ll_\epsilon N^{1/2+\epsilon}(D+\sqrt H).
 \quad}\tag{T1}
\]
先核对 HLF2_r1.md 声明的这个界。以下给出从乘法大筛到逐模最大值的细节。

### 1.1　大筛及单序列扭曲

对 $v\le V$ 上的复系数有
\[
 \sum_{R\le r<2R}\ \sum_{\chi\bmod r}^{*}
 \left|\sum_{v\le V}z_v\chi(v)\right|^2
 \ll (R^2+V)\sum_{v\le V}|z_v|^2 ,
\tag{T2}
\]
星号表示本原特征。简证如下。对 $Z(t)=\sum z_v e(vt)$，既约分数 $a/r\bmod1$ 的间距至少 $1/(4R^2)$。以每点为中心取等长不交小区间，用区间平均和 $\int 2|ZZ'|$ 控制点值平方。求和后用 Parseval，得到 $\sum_{a/r}|Z(a/r)|^2\ll(R^2+V)\sum|z_v|^2$。对本原特征，$\sum_{a\bmod r}\overline{\chi(a)}e(av/r)=\chi(v)G(\bar\chi)$，$|G(\bar\chi)|^2=r$。可逆 $v$ 由换元，非可逆 $v$ 用模 $r/(r,v)$ 约化映射核上的非平凡性使和为零，模长由加法 Parseval 得到。以此表示各本原特征和，再把平方和延伸到所有特征用正交，系数为 $\varphi(r)/r\le1$，得到 (T2)。$r=1$ 单独用 Cauchy。

对 $w\le W\le N$ 与模数、$|t|$ 都为 $N$ 的固定多项式量级的特征 $\xi$ 和实数 $t$，
\[
 \sum_{w\le W}\mu(w)\xi(w) w^{it}\ll_\epsilon N^\epsilon\sqrt W .
\tag{T3}
\]
按 F1_proof.md 第 2 节的 Perron 证明，将被积函数换成 $1/L(s-it,\xi)$ 即可。截断误差只用系数模长，若 $t$ 很大仍可直接在平移后的多项式高度使用该节 (4)。固定的互素限制可并入主特征。

### 1.2　共同的乘法大筛变量

在 $Q\le q<2Q$ 中固定达到极值的 $y_q$ 和外部相位，令 $N-n=qk$。对 $d\mid n$，若 $(d,q)>1$ 则与 $(q,N)=1$ 矛盾。设 $g=(d,N)$，$d=ge$，$X=N/g$，则 $(e,X)=1$，$g\mid k$，写 $k=gu$。$\mu(qgu)$ 非零时 $q,g$ 互素且平方自由。展开
\[
 \mu(qgu)=\mu(qg)\mu(u)1_{(u,g)=1}
 \sum_{c\mid(q,u)}\mu(c).
\]
写 $q=cv,u=cw$，则 $\mu(c)\mu(cw)=\mu^2(c)\mu(w)1_{(c,w)=1}$，同余条件和范围变为
\[
 c^2vw\equiv X\pmod e,\qquad
 \frac{N-y_{cv}}{gc^2v}\le w<\frac{X}{c^2v}.
\]
$e\le D/g$，$(c,e)=1$，$v\asymp Q/c$，$w\le W=X/(cQ)$。若 $W<1$ 无项。外部符号、$\mu(qg)$ 和对 $q$ 的筛选全都只依赖 $v$（已固定 $c,g$）。对 $e$ 用乘法特征正交，端点按 $v$ 取整。每个非空区间由两个前缀相减，零前缀忽略。在半整数端点 $x_v$ 对 $w\le W$ 用截断 Perron 核
\[
 1_{w<x_v}=\frac1{2\pi i}\int_{\lambda-iN^8}^{\lambda+iN^8}
 (x_v/w)^s\frac{ds}{s}+O(N^{-7}),\qquad
 \lambda=1/\log(2N).
\]
误差来自 $|\log(x_v/w)|\gg1/N$，即使对全部 $c,g,d,v,w$ 平凡求和也足够。注意 $x_v$ 不依赖 $e$。对每个积分频率，$w$ 和由 (T3) 及分部求和给出 $\ll_\epsilon N^\epsilon\sqrt W$，$v$ 系数含 $x_v^s$ 仍为 $O(1)$。积分的绝对核仅损 $O(\log N)$。

将模 $e$ 的特征按导子 $r$ 分组，$e=hr$，$R\le r<2R$。诱导特征的 $v$ 部分等于本原特征乘 $1_{(v,h)=1}$，这最后一个系数只依赖已固定的 $h$。因此 (T2) 可用。令 $V=2Q/c$，以 $1/\varphi(hr)\ll_\epsilon N^\epsilon/(hR)$，对 $O(R^2)$ 个特征用 Cauchy，固定 $g,c,h,R$ 的总界是
\[
 \ll_\epsilon N^\epsilon\frac{\sqrt W}{hR}
 R\sqrt{(R^2+V)V}
 \ll_\epsilon\frac{N^{1/2+\epsilon}}{hc\sqrt g}
 \left(R+\sqrt{Q/c}\right).
\]
这里已对 $b_{ge}$ 取模，但没有在 $v$ 求和内部丢掉共同系数。再用 $R\le D/(gh)$，对 $R$ 二进求和，对 $h,c$ 作调和和，对 $g\mid N$ 用约数界，最后求和 $Q$ 即得 (T1)。这也适用于 $b_d$ 具有 $N^{o(1)}$ 界的情况，把它吸收入 $\epsilon$。

### 1.3　Vaughan 恒等式与精确剩余项

记 $a_{\le U}(n)=a(n)1_{n\le U}$，以下 $*$ 是 Dirichlet 卷积。由 $\mu*1=1_{n=1}$ 及 $\Lambda*1=\log$，
\[
 \Lambda=\Lambda_{\le V}+\mu_{\le U}*\log
 -\mu_{\le U}*\Lambda_{\le V}*1
 +\underbrace{\mu_{>U}*\Lambda_{>V}*1}_{\mathcal V_{U,V}} .
\]
第一项用 $\sum_{n\le V}\Lambda(n)\tau(N-n)\ll V N^{o(1)}$。第二项用 $\log(n/d)=\log n-\log d$ 与分部求和。第三项将 $s=d\ell$ 合并，系数绝对值 $\le\sum_{\ell\mid s}\Lambda(\ell)=\log s$。故
\[
 \mathcal M_H(\Lambda-\mathcal V_{U,V})
 \ll_\epsilon N^\epsilon\left(V+\sqrt N(UV+\sqrt H)\right).
\tag{T4}
\]
取 $U=V=N^{1/5}$ 复得 F2 第三节 (5)。这里的证明用到普通对数和未加权的 $1$。若对卷积所有因子都作完全积性加权，余下的 $1$ 会携带数值，(T1) 的模数转换不能直接照搬。

## 2　直接处理 Type II 的一部分

即使固定 F2 的 $U=V=N^{1/5}$，对 $d\ell j=n$ 仍可直接按 $s=d\ell$ 合并。对 $s\le N^{1/2-\eta}$ 全部适用 (T1)。剩下 $j<N^{1/2+\eta}$，但 $s$ 的大小已超过上述界的有效范围。

对 $N^{0.47}\le Q\le N^{0.502}$，在 $q\in(Q,2Q]$ 中，F1_dispersion.md 在保留真实扭曲、每个模数的独立相位和截点下处理以下附加区域。
\[
 N^{0.499}<s\le N^{0.520},\qquad
 s=ur,\quad u\le N^{0.452},\quad r\le N^{0.068}.
\tag{T5}
\]
这里 $u,r$ 不必等于 $d,\ell$。只要有一种分解即可。取各自二进下端点时，必要的下界分别为 $u>N^{0.431},r>N^{0.047}$，常数倍端点不影响幂次余量。可选取任何只依赖 $d,\ell$ 的子集。例子是 $d$ 有约 $N^{0.067}$ 大小的因子、$d$ 约 $N^{0.28}$、$\ell$ 约 $N^{0.235}$ 且余下因子的乘积符合上界。该区域属于原来的 Type II，不是前三项。

还有一个不要求额外分解的表述。只在这一段 $q$ 上改选
\[
 U=N^{0.452},\qquad V=N^{0.068},
\]
或对调二者。Vaughan 第三项里每个 $s>N^{0.499}$ 自动符合 (T5)，故仍有幂次节省，虽然 $UV=N^{0.520}$。第二项与第三项较小的 $s$ 仍由 (T1) 控制。于是剩下的 Type II 可以取 $j<N^{0.480}$。这没有把所有 $d\ell>N^{0.499}$ 都处理掉。特别是不能据此对 $s\sim N^{0.7}$ 或任意 $q$ 使用 (T5)。

## 3　利用可分解模数进一步删掉支撑

这是把上面的色散估计应用到整体 Type II 的另一种方式。在同样的 $Q$ 范围内，令
\[
 \mathcal D=\{d\le N^{0.48}\}\ \cup\
 \{d=ur:\ u\le N^{0.452},\ r\le N^{0.068}\},\qquad
 F_{\mathcal D}(n)=\log n\sum_{d\mid n,d\in\mathcal D}\mu(d).
\]
$\mathcal D$ 对取约数封闭。任意 $d'\mid ur$，可逐素因子从 $u,r$ 分配指数，得 $d'=u'r'$ 且 $u'\mid u,r'\mid r$。由 (T1)、(D1) 和分部求和，
\[
 \mathcal M_{(Q,2Q]}(F_{\mathcal D})\ll N^{1-0.00003}.
\]
这里下标表示只对该区间求和，端点可在原来较大的模数段中取子集。先舍去 $n\le N^{0.9}$ 和高次素数幂，代价 $O(N^{0.9+o(1)})$。对其余素数 $n$，$F_{\mathcal D}(n)=\Lambda(n)$。对合数 $n$，若有素因子 $p>N^{0.48}$，并且 $n/p\in\mathcal D$，则所有含 $p$ 的约数都不在 $\mathcal D$，其余约数恰为 $n/p$ 的全部约数，故 $F_{\mathcal D}(n)=0$。特别是 $P^+(n)>N^{0.52}$ 的合数全被排除。令
\[
 \mathcal E=\{N^{0.9}<n<N:\ n\text{ 为合数且不是真素数幂},
 \quad \forall p\mid n,\ p>N^{0.48}\Rightarrow n/p\notin\mathcal D\},
\]
其中 $p$ 取素数。于是对新的 Vaughan 参数
\[
 \boxed{\quad
 \mathcal M_{(Q,2Q]}(\mathcal V_{U,V}+1_\mathcal E F_{\mathcal D})
 \ll N^{1-0.00003}.
 \quad}\tag{T6}
\]
的确，先将 $\mathcal V_{U,V}$ 换成 $\Lambda$，再将 $\Lambda+1_\mathcal E F_{\mathcal D}$ 换成 $F_{\mathcal D}$，只损失已计的误差。该缩减不强行插入 $\mu^2(n)$，因为插入它会改变约数集合。它与 F1_composites.md 中使用平滑权的另一种缩减不能简单地对支撑取交集。

## 4　直接断点及另一条端点路线

可固定 $\vartheta=0.501$ 作具体攻击目标。对 $q\le N^\vartheta$，先在每个二进块 $(Q,2Q]$ 用在第 2 节指定范围内的新参数，其余块和 $q=1$ 仍用 $U=V=N^{1/5}$。舍去 $s\le N^{0.499}$。于是还须对每个固定 $A>0$ 证明对所有充分大偶数统一有
\[
 \boxed{\displaystyle
 \sum_{\substack{Q<q\le \min(2Q,N^\vartheta)\\(q,N)=1}}
 \max_{y<N}
 \left|\sum_{\substack{d>U,\ \ell>V,\ j\ge1,\ d\ell>N^{0.499}\\
 d\ell j\le y,\ q\mid N-d\ell j}}
 \mu(d)\Lambda(\ell)\mu(N-d\ell j)\right|
 \ll_A N L^{-A}.}
\tag{T7}
\]
取 $Q=1/2$ 包括 $q=1$。对给定水平，这是与原目标等价的整族估计，求和仅损失 $O(L)$，可由提高 $A$ 吸收。每个块能证明的逐点上界是 $O_\vartheta(N)$，由 F1_proof.md 第 7 节的素数上界筛和上述已证误差得到。最小块仍无任意对数节省。换成大筛或傅里叶均方时余下的例外见主稿 (19)。

若只求哥德巴赫，可以避开 (T7) 中的逐模最大值，见 F1_composites.md 的 (C16)–(C17)。那条充分路线需要控制两个带符号合数权的相关，不能将两边都是半素数的正性推到其它因数组合。例如三个平衡素因子的乘积对两个极不平衡素因子的乘积可产生负项。现有绝对上界只给主项同阶，常数尚不足以推出正性。两条路线均未闭合。

## 5　保留全部截点，去掉最小的模数

这里给出独立于上一节端点切分的补充。固定 $1/2<\sigma<1$ 和 $0<\rho<\sigma-1/2$。令 $Q_*=N^\sigma$，$R_*=N^\rho$。在任意对数精度的意义下，原对角任务等价于只证
\[
 \boxed{\displaystyle
 \sum_{\substack{R_*<q\le Q_*\\(q,N)=1}}\max_{y<N}|T_q(y)|
 \ll_{A,\sigma,\rho} N L^{-A}\qquad(A>0).}
\tag{T8}
\]
注意是未中心化和，不能在中心化和中先丢掉所有平方模数再用平方模论证。

为证此事，对 $(r,N)=1$，定义
\[
 C_r(y)=\sum_{\substack{r\mid q,\ q\le Q_*\\(q,N)=1}}\mu(q/r)T_q(y).
\]
若 $r$ 非平方自由该量为零。对平方自由 $m=N-n$ 且 $r\mid m$，先假设 $(m,N)=1$，则
\[
 \mu(m)\sum_{k\mid m/r,\ k\le Q_*/r}\mu(k)
 =\mu(r)\left(1_{m=r}-\sum_{d\mid m/r,\ d<m/Q_*}\mu(d)\right).
\tag{T9}
\]
这是用 $d=m/(rk)$ 后对完整约数和取补集。所排除的 $(m,N)>1$ 对每个原素数幂 $n$ 只涉及约数个数的固定幂，而底数只能整除 $N$，合计 $N^{o(1)}$。故
\[
 \sum_{\substack{r\le R_*\\(r,N)=1}}\tau(r)\max_{y<N}|C_r(y)|
 \ll_\epsilon N^{1-\kappa'+\epsilon},\quad
 \kappa'=\tfrac12\min(\sigma-\tfrac12-\rho,1-\sigma).
\tag{T10}
\]
细节如下。$1_{m=r}$ 贡献 $O(R_*N^{o(1)})$。其余在 $\mu^2(m)$ 下只保留 $(d,r)=1$，$rd\le R_*N/Q_*$。每个 $r$ 可先独立选取 $y_r$ 和对偶符号。按 $a=rd$ 合并，每 $a$ 至多 $\tau(a)$ 对，权含 $1_{m>dQ_*}1_{m\ge N-y_r}$ 及对偶系数，总变差与大小均为 $N^{o(1)}$。在 F1_proof.md (6) 取 $\beta=\sigma-1/2-\rho$。因平方自由标记，普通主项按 $r$ 计，绝对值至多
\[
 C_N\sum_{r\le R_*}\tau(r)|a_N(r)|
 \int_{Q_*}^N\left|\sum_{d<m/Q_*}a_{Nr}(d)\right|dm
 \ll_\epsilon N^\epsilon\sqrt{NQ_*}.
\]
用了主稿 (7) 在 $Nr\le N^2$ 上的一致性与 $\sum_{r\le R_*}\tau(r)|a_N(r)|\ll_\epsilon N^\epsilon$。这里的 $C_N$ 指主稿 (6) 的欧拉积。严格切分允许在恰好整除时取左极限。由此 (T10) 成立。

对每个 $y$，有限反演给 $T_s(y)=\sum_{s\mid r,\ r\le Q_*,(r,N)=1}C_r(y)$。取最大值并把 $r>R_*$ 的部分重新展开，得到
\[
 \sum_{\substack{s\le R_*\\(s,N)=1}}\max_y|T_s(y)|
 \ll_\epsilon N^{1-\kappa'+\epsilon}
 +\sum_{\substack{R_*<q\le Q_*\\(q,N)=1}}\tau(q)^2 \max_y|T_q(y)|.
\]
最后一项由 Cauchy 不超过 (T8) 左边平方根乘以
$\left(NL\sum_{q\le Q_*}\tau(q)^4/q\right)^{1/2}\ll \sqrt N(1+L)^{17/2}$。
此处 $\max|T_q|\le NL/q$，并且 $\tau^4\le\tau_{16}$ 可逐素数幂检查。因此 (T8) 蕴含全部小模数的任意对数精度，反向显然。再用主稿 (2) 即得等价性。

所以 (T7) 可以只要求 $q>N^\rho$，在端点块按该限制剪裁。例取 $\vartheta=0.501,\rho=0.0005$。若追求更高水平，取 $\vartheta=0.98,\rho=0.47$，就只剩 $N^{0.47}<q\le N^{0.98}$，但由此新增加的大模数没有被 (D1) 全部覆盖。两组参数不可混用。

## 6　临界模数带与带标记的 Type II 子段

### 6.1　逼近 $13/24$ 的可分解乘积

固定 $0<e\le0.01$，
\[
 N^{1/2-e/4}\le Q\le N^{1/2+e/4},\qquad
 U_0=N^{1/2-e},\qquad V_0=N^{1/24}.
\]
在 F1_dispersion.md 的 (D1) 中将可分解区间改为
\[
 a=u_0 r_0>N^{1/2-e/4},\quad u_0\le U_0,\quad r_0\le V_0.
\]
则同一方法给 $\mathcal T_Q\ll_e N^{1-e/300}$，这里仍然是系数绝对值至多 1 的短约数形式，未经分解的所有模数并不在内。核算如下。改取 $\eta=e/100$。由 $U\ll U_0,R\ll V_0,KQ\gg N^{1-2\eta}$ 和 $K\le O(N^{1/2+e/4})$，
\[
 UR^2\gg N^{1/2+e/2-2\eta}\gg K,\qquad
 U^{7/2}R^6\ll N^{2-7e/2},\quad
 U/Q\ll N^{-3e/4},\quad U/K\ll N^{-3e/4+2\eta}.
\]
故 (D4) 后的第二次 Cauchy 比值的两项为
$O(N^{-3e/4+\eta+o(1)}+N^{-7e/2+6\eta+o(1)})$。
取 $Z_h$ 相对节省 $N^{-e/3}$，对 $h$ 求和后 $E/E_0\ll_e N^{-3e/10}$，故 $\mathcal B\ll_e KQ N^{-3e/20}$。网格损失 $N^{2\eta+o(1)}$，边界和大公因子误差 $O(N^{1-\eta+o(1)})$，均满足所述结论。下段 $a\le N^{1/2-e/4}$ 由 (T1) 控制。

因此这段 $Q$ 上的 Vaughan 参数可取 $(U_0,V_0)$ 或对调，前三项合计 $\ll_e N^{1-e/400}$，余项严格要求
\[
 d\ell>N^{13/24-e},\qquad j<N^{11/24+e}.
\]
允许 $e$ 任意小但固定，不能取 $e=0$。这里的 $13/24$ 是 $d\ell$ 这个乘积的截断指数，绝非已经证明扭曲 EH 达到此水平。以 $e=0.004$ 为例，$Q$ 的区间为 $[N^{0.499},N^{0.501}]$。

### 6.2　回到更小的 $q$ 时能处理的一部分

还可把 (D1) 用在 $(N-n)/q$ 带标记约数的情形。令 $\mathcal A$ 取原始 (D1) 的集合，$F(n)=\sum_{a\mid n,a\in\mathcal A}w_a$，$|w_a|\le1$。对每个 $q$ 指定任意整数集合 $\mathcal P_q$，每个 $p\in\mathcal P_q$ 满足
$N^{0.47}<qp\le N^{0.502}$。则
\[
 \sum_{\substack{q\le N^{0.502}\\(q,N)=1}}\sum_{p\in\mathcal P_q}
 \max_{y<N}\left|\sum_{\substack{n\le y\\qp\mid N-n}}\mu(N-n)F(n)\right|
 \ll N^{1-0.00003}
 \tag{T11}
\]
须附加 $(p,N)=1$。证明只须按 $a'=qp$ 合并，每个值重数 $\le\tau(a')$，再以至多 $O(L)$ 个 (D1) 区间覆盖。若 $q\le N^{0.001}$ 且标记限于 $N^{0.501}<qp\le N^{0.502}$ 的素数，则 $(N-n)/q$ 不可能有两个这样的不同素因子，因为它们的积大于 $N^{1.002}/q^2>N/q$。于是此时 (T11) 是原来小 $q$ 及该约数权中有这个大素因子的实际子集估计，连 $q=1$ 也适用。它没有处理未带标记的其余项。

