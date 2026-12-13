# F2 补充证明　平衡块上的连续加法圆法

**未闭合。** 本文只针对 $j=1$ 的原始平衡块，$d,\ell,q,k\asymp\sqrt N$，其中 $h=d\ell$ 为 $N$ 量级。以下每个估计都逐个 $N$，不允许对偶数取平均。只用题给 Dirichlet GRH 及下文注明的标准估计。

## 1　对象与结论

设 $H=\sqrt N,\ L=\log N,\ e(x)=\exp(2\pi i x)$。取 $D,E,Q,K\asymp H$，各自在 $(D,2D],(E,2E],(Q,2Q],(K,2K]$ 内任选一个子区间，记为 $I_d,I_\ell,I_q,I_k$。隐常数允许依赖于四个倍区间和 $H$ 的固定比例界。置
\[
 S(\alpha)=\sum_{d\in I_d,\ell\in I_\ell}\mu(d)\Lambda(\ell)e(\alpha d\ell),\quad
 T(\alpha)=\sum_{q\in I_q,k\in I_k}\lambda_q\mu(qk)1_{N-qk\le y_q}e(\alpha qk),
 \qquad |\lambda_q|\le1,\quad 0\le y_q<N .
\]
可任意将若干 $\lambda_q$ 置零，因而允许 $(q,N)=1$ 等模数限制。所需的逐模绝对值、独立截断等价于对任意这些参数控制
\[
 \mathcal C=\int_{\mathbb T} S(\alpha)T(\alpha)e(-N\alpha)\,d\alpha,\qquad
 \mathbb T=\mathbb R/\mathbb Z .
\]
确实，$\mathcal C$ 保留恰好 $d\ell+qk=N$ 的项，且此时 $N-qk\le y_q$ 就是原截断。对反射侧不需要先分离截断。Parseval 与 $\sum_{n\le x}\tau(n)^2\ll x(\log(2x))^3$ 给出
\[
 \int_{\mathbb T}|T|^2\ll NL^3,\qquad
 \int_{\mathbb T}|S|^2\ll NL^2,\tag{C1}
\]
第二式因 $\sum_{\ell\mid n}\Lambda(\ell)=\log n$。真素数幂 $\ell=p^b,b\ge2$ 在 $S$ 中的部分，平方积分 $\ll N^{3/4}L^4$，因这样的 $(d,\ell)$ 至多 $O(D\sqrt E\log E)$ 对，每个乘积处聚合后的系数至多 $\log(4DE)$。以下可去掉它们。

**连续主弧界。** 若 $1\le R\le\min(D,E,H)$，写
\[
 \mathfrak M(R)=\bigcup_{r\le R}\bigcup_{a\bmod r}^{*}
 \{\alpha:\|\alpha-a/r\|\le R/(rN)\}.
\]
星号指单位。则对任意固定 $0<\eta<1/2$，
\[
 \int_{\mathfrak M(R)} |S|^2\ll_\eta
 L^{16}\big(R^2+DR+ER(D/R)^{2\eta}+N^{3/4}\big).\tag{C2}
\]
于是 $R=H/L^B,\ B\ge4A+60$ 时，该部分对 $\mathcal C$ 的贡献为 $O_A(NL^{-A})$，取 $\eta=1/4$ 即可。文中还会在整个圆上进一步剔除低导子、低连续频率。

## 2　基本引理

### 2.1　GRH 给出的两种界

对 $r\le N$、$X\ge1$ 及 $0<\eta<1/2$，有
\[
 \sum_{n\le X,(n,r)=1}\mu(n)\ll_\eta X^{1/2+\eta}G_\eta(r),
 \qquad G_\eta(r)=\prod_{p\mid r}(1-p^{-1/2-\eta})^{-1}.\tag{C3}
\]
用已打开的 [He–Huang 引理 3.2，印刷页 204](https://www.impan.pl/shop/en/publication/transaction/download/product/91740)，其零点余量参数取 0，给出 $\Re z\ge1/2+\epsilon$ 上 $1/L(z,\chi)\ll_\epsilon (s(1+|\Im z|))^\epsilon$，适用于任意模 $s$ 的 Dirichlet 特征。取模 1 即得 $1/\zeta$ 的相应界。对 $X$ 的半整数截点用 Perron，初线 $1+1/\log(2X)$、高度 $(2X)^3$，移到 $1/2+\eta/2$，在引理中取足够小的 $\epsilon$，即得 $\sum_{n\le X}\mu(n)\ll_\eta X^{1/2+\eta}$。再用
$\mu(n)1_{(n,r)=1}=\sum_{ab=n,\ p\mid a\Rightarrow p\mid r}\mu(b)$
并求和 $a^{-1/2-\eta}$ 得 (C3)。同一引理对 $1/L(z-iv,\chi)$ 的 Perron 移线给出
\[
 \left|\sum_{n\in J}\mu(n)\chi(n)n^{iv}\right|
 \ll_\epsilon N^\epsilon\sqrt X,\qquad
 J\subseteq[1,X],\quad X\le 4N,\quad |v|,s\le N^{10},\tag{C4}
\]
其中 $J$ 是区间。此时取高度 $N^{20}$，先取引理的指数远小于 $\epsilon/100$。标准截断误差逐项至多为常数乘 $(x/n)^\sigma\min(1,1/(N^{20}|\log(x/n)|))$，其中 $x$ 是半整数端点，$\sigma=1+1/\log(4N)$。对相邻 $n$ 用调和求和，其余用绝对收敛。水平边也可忽略。含多项式大小互素限制时提升特征即可。

对任意模 $s\le N$ 的特征，$|v|\le N^4$，令
\[
 P_\chi(v)=\sum_{p\in I_\ell}(\log p)\chi(p)p^{iv}
           -1_{\chi=\chi_0}\int_{I_\ell} x^{iv}\,dx ,
\]
其中 $p$ 仅取素数，$\chi_0$ 是主特征。则
\[
 |P_\chi(v)|\ll\sqrt E L^4 .\tag{C5}
\]
这里不能损 $N^\epsilon$。说明推导。取 $F(z)=L(z,\chi)$，主特征时改为 $L(z,\chi)(z-1)/(z+1)$。对 $|\tau|\le2N^{12}$，以 $2+i\tau$ 为心、半径 $3/2-1/(4L)$，GRH 给出 $\log F$ 的解析分支，中心值有界。由周期求和减均值后分部求和，$\log |F|\le C L$。Borel–Carathéodory 在半径 $3/2-1/(2L)$ 内给 $|\log F|\ll L^2$，再用 Cauchy 得去极点后的对数导数在 $\Re z\ge1/2+1/L$ 上为 $O(L^3)$，$\Re z>2$ 也可直接绝对求和。对 $-L'/L(z-iv,\chi)$ 用高度 $N^{12}$ 的半整数截断 Perron，从 $1+1/L$ 移至 $1/2+1/L$。主特征极点 $z=1+iv$ 的留数正给出所示积分，端点改到真实端点误差 $O(1)$，竖线损失另一个对数。扣掉高次素数幂代价 $O(\sqrt E L^2)$，即得 (C5)。

### 2.2　乘法大筛

对 $U\ge1$，长度不超过 $Y$ 的初始段上的序列 $z_n$，有
\[
 \sum_{U\le h<2U}\sum_{\chi\bmod h}^{*}
 \left|\sum_{n\le Y}z_n\chi(n)\right|^2
 \ll (U^2+Y)\sum_{n\le Y}|z_n|^2.\tag{C6}
\]
这里特征上的星号指原始特征。为说明输入，给出短证。记 $F(t)=\sum_{n\le Y}z_ne(nt)$。原始特征的加法 Fourier 变换在非单位类为零，这是因为若在 $(n,h)>1$ 时不为零，特征在所有 $a\equiv1\bmod h/(n,h)$ 的单位上均为 1，会降导子。其在单位类的模长由 Parseval 为 $\sqrt h$。因而由 Gauss 和展开和角色正交，对固定 $h$ 的左侧不超过 $\sum_{a\bmod h}^{*}|F(a/h)|^2$。各既约分数在圆周上间距至少 $1/(4U^2)$，用不交短弧内的平均加 $\int 2|FF'|$ 控制 $|F|^2$ 的中心值，再用 Parseval 即得 (C6)。

## 3　连续频率与特征分解

取 $1\le r\le\min(D,E,H)$，$\alpha=a/r+t/N$，$(a,r)=1$。只算 $S$ 中 $\ell$ 为素数的部分。按 $g=(d,r)$，写 $d=gn,\ s=r/g$，则 $(n,r)=1$，因为 $\mu(d)$ 强制 $(n,g)=1$，而 $(n,s)=1$ 由 $g$ 的定义。现 $n,p$ 都是模 $s$ 的单位。设
\[
 M_{g,\chi}(v)=\sum_{gn\in I_d,(n,r)=1}\mu(n)\chi(n)n^{iv},\qquad
 \tau_s(\bar\chi)=\sum_{a\bmod s}^{*}\bar\chi(a)e(a/s).
\]
由乘法正交，$e(anp/s)=\sum_{\chi\bmod s}\chi(anp)\tau_s(\bar\chi)/\varphi(s)$。有 $|\tau_s(\bar\chi)|\le\sqrt{s}$。确实若导子 $h\mid s$，$s=b h$，对附加互素条件 $(a,b)=1$ 用容斥，按模 $h$ 求和，只有容斥除数等于 $b$ 的项可能非零，得 $\mu(b)\bar\chi^*(b)\tau_h(\bar\chi^*)$，其中 $\chi^*$ 为对应原始特征。主特征的 Gauss 和等于 $\mu(s)$。

将连续积分与离散余项分开。设
\[
 C_g^0(t)=\sum_{gn\in I_d,(n,r)=1}\mu(n)\int_{I_\ell} e(tgnx/N)\,dx .
\]
固定光滑函数 $\rho$，紧支撑在正实轴上，覆盖所有 $d\ell/N\in[DE/N,4DE/N]$ 的区间上取值 1。定义
\[
 K_t(v)=\int_0^\infty \rho(u)e(tu)u^{-iv}\,\frac{du}u,\qquad
 C_{g,\chi}(t)=\frac1{2\pi}\int_{\mathbb R}
 K_t(v)(g/N)^{iv} M_{g,\chi}(v)P_\chi(v)\,dv .
\]
Mellin 反演给精确分解
\[
 S_{\rm prime}(a/r+t/N)=
 \sum_{g\mid r}\mu(g)\frac{\mu(s)}{\varphi(s)}C_g^0(t)
 +\sum_{g\mid r}\frac{\mu(g)}{\varphi(s)}
    \sum_{\chi\bmod s}\chi(a)\tau_s(\bar\chi) C_{g,\chi}(t).\tag{C7}
\]
主特征也在右侧第二和中，已经扣去连续部分。

对 $1\le T_0\le N$，记 $\mathcal W_{T_0}(v)=(1+|v|/T_0)^{-8}$。有
\[
 \int_{-T_0}^{T_0}|C_{g,\chi}(t)|^2dt
 \ll E L^8 \int_{|v|\le N^4}\mathcal W_{T_0}(v)|M_{g,\chi}(v)|^2dv+O(N^{-100}).\tag{C8}
\]
理由是对 $|v|\le c_\rho T_0$，映射 $f\mapsto \int K_t(v)f(v)dv$ 在 $L^2(dv)\to L^2(dt)$ 上范数有界。先在 $\log u$ 上用 Fourier 等距，再乘 $\rho(u)/u$ 后在 $u$ 上用同一等距即可，支撑远离零。取 $c_\rho$ 充分大后，对 $|v|>c_\rho T_0,\ |t|\le T_0$，相位关于 $\log u$ 的导数绝对值 $\gg |v|$，反复分部积分给 $K_t(v)\ll_J |v|^{-J}$。在各倍区间 Cauchy，再对倍区间求和，可用 $\mathcal W_{T_0}$ 覆盖该尾。比如 $J=12$ 时 Cauchy 的第二因子平方积分至多 $\int_{|v|>c_\rho T_0}|v|^{-24}\mathcal W_{T_0}(v)^{-1}dv\ll T_0^{-23}$，再对 $t$ 积分仍有余量。$|v|>N^4$ 处用更大的 $J$ 和平凡界。最后用 (C5) 即得。

## 4　连续部分与离散部分的均方

下文对所有分子 $a$、分母 $r$ 的弧直接相加，允许重叠。因为各估计的对象都是非负平方，任何不交子弧分配都可沿用。

### 4.1　连续部分

对 $C_g^0$ 作 $u=gnx/N$ 的变量替换。其在 $t$ 上的 Fourier 原函数为
\[
 \sum_{\substack{gn\in I_d,\ (n,r)=1\\ Nu/(gn)\in I_\ell}}
        \mu(n)\frac{N}{gn}.
\]
固定 $u$ 后 $n$ 落在一个区间内，权 $N/(gn)$ 单调且 $\ll E$。由 (C3) 和分部求和，此函数 $\ll_\eta E(D/g)^{1/2+\eta}G_\eta(r)$。其支撑长度有界，故 Parseval 给
\[
 \int_{\mathbb R}|C_g^0(t)|^2dt
 \ll_\eta E^2(D/g)^{1+2\eta}G_\eta(r)^2.
\]
对 (C7) 第一和用 Cauchy，对任意 $r\le P\le\min(D,E,H)$、所有分子相加并计 $d\alpha=dt/N$，总平方积分至多
\[
 \begin{aligned}
 &\ll_\eta \frac1N\sum_{gs\le P}
   \frac{\varphi(gs)\tau(gs)}{\varphi(s)^2}
      E^2(D/g)^{1+2\eta}G_\eta(gs)^2\\
 &\ll_\eta L^3 E D^{2\eta}P^{1-2\eta}.\tag{C9}
 \end{aligned}
\]
这里用了 $s/\varphi(s)\ll L$，以及
$\sum_{n\le x}\tau(n)G_\eta(n)^2\ll_\eta x\log(2x)$。后一式可将 $G_\eta^2$ 写为 $1*f$，$f$ 支撑在平方自由数上，$f(p)=O_\eta(p^{-1/2-\eta})$，从而 $\sum f(n)\tau(n)/n<\infty$。于是 $g$ 的加权求和为 $O_\eta((P/s)^{1-2\eta} L)$，剩下的 $s$ 级数由 $\sum \tau(s)G_\eta(s)^2/s^{2-2\eta}<\infty$ 控制。

### 4.2　离散部分

对 (C7) 第二和，$g$ 上先用权 $1/g$ 的 Cauchy，再对分子 $a$ 利用字符正交。因单位类从模 $r$ 到模 $s$ 等重满射，固定 $g$ 时分子平均的平方和恰为 $\varphi(r)\sum_\chi|\tau_s(\bar\chi) C_{g,\chi}|^2/\varphi(s)^2$。由 $|\tau_s|\le\sqrt{s}$ 及 (C8)，所求离散部分的平方积分，取 $r\le P,\ |t|\le T_r$，满足
\[
 \mathcal I_\Delta\ll \frac{L^{11}}D
 \sum_{\substack{gbh\le P}}g^2
 \sum_{\chi^*\bmod h}^{*}
 \int_{|v|\le N^4}\mathcal W_{T_r}(v)
    \left|\sum_{gn\in I_d,(n,gb)=1}
           \mu(n)\chi^*(n)n^{iv}\right|^2dv
 +O(N^{-90}).\tag{C10}
\]
此处 $r=gbh,\ s=bh$，$h$ 是导子。原条件 $(n,h)=1$ 由原始特征实现。对指定的某些 $(r,g,\chi)$ 独立保留，估计仍然成立，只须在 (C10) 的相应求和中保留这些指标。选择不能依赖分子 $a$，但可在求平方前把各分子对应的 $t$ 区间缩小。

对 (C2)，取 $T_r=R/r,\ P=R$。固定 $g,b$，按 $U\le h<2U$ 分组，$U=1,2,4,\ldots$。有 $\mathcal W_{T_r}\le\mathcal W_{R/(gbU)}$，对每个 $v$ 施 (C6)。除去 $L^{11}$ 后每组费用至多
\[
 \frac{g^2}{D}(U^2+D/g)\frac Dg\frac{R}{gbU}
 =\frac{R U}{b}+\frac{R D}{g b U}.
\]
将 $U\le R/(gb)$ 的倍区间求和再对 $g,b$ 求和，至多 $O(R^2 L+R D L^2)$。这与 (C9) 及真素数幂的全圆积分界合并，证得 (C2)。

## 5　把整个圆缩减到大分母、大导子和外沿连续频率

为下一步取较大的常数。给定 $A\ge1$，设
\[
 b_0=100(A+100),\qquad B=1000 b_0,\qquad
 P=\lfloor H/L^B\rfloor,\qquad Z=H/L^{2B}.
\]
用 $P$ 阶 Farey 分数以相邻分数的中项为界分割圆周。相邻既约分数 $a/r,a'/r'$ 满足 $|ar'-a'r|=1,\ r+r'>P$，从 $a/r$ 到中项的距离为 $1/(r(r+r'))$。这里按圆周在 $0/1$ 两侧延拓。故每条弧上有唯一表示
\[
 \alpha=a/r+t/N,\qquad |t|\le N/(rP).
\]
端点重合处任意分配。也可直接用 Dirichlet 近似选取满足上界的既约分数，但后文的精确分子和用到中项端点。

定义 $S_1$ 为在此分割上只保留 (C7) 的第二和，且只取导子 $h>Z$ 的字符和 $|t|>L^B$ 的部分，其余置零。则
\[
 \int_{\mathbb T}|S-S_1|^2\ll_A N L^{-B/2+16}.\tag{C11}
\]
第一和由 (C9) 取 $\eta=1/4$ 得到该界。令 $W=N/P$，则 $T_r=W/r$。对 (C10) 中所有 $h\le H^{3/4}$，用 (C4)，每个字符平方为 $O_\epsilon(N^\epsilon D/g)$。只计 $g^2$ 的粗权会过大，这里改在 (C7) 对 $g$ 直接用不带权 Cauchy，费用 $\tau(r)\ll_\epsilon N^\epsilon$，所以 (C10) 的 $g^2$ 换成 $g$ 并附上 $N^\epsilon$。于是总费用
\[
 \ll_\epsilon N^\epsilon\sum_{gbh\le P,\ h\le H^{3/4}}
       h\frac{W}{gbh}
 \ll_\epsilon N^\epsilon W H^{3/4} L^2 .
\]
对 $H^{3/4}<h\le Z$ 同样用这个不带权 Cauchy 但须避免 $N^\epsilon$。改为先按相同原始特征合并，再用 Cauchy。具体说，模 $s\mid r$ 的特征提升到模 $r$ 后，分子 $a$ 上的特征由其原始特征唯一决定。不同原始特征先正交相加。给定导子 $h$ 和该原始特征，$g$ 只能整除 $r/h$，每个 $g$ 至多给一项，故费用至多 $\tau(r/h)=\tau(gb)$。这样 (C10) 的 $g^2$ 可以换成 $g\tau(gb)$。在 (C6) 中 $U^2>D/g$，分组后总费用
\[
 \ll L^{11}\sum_{gb\le P}\frac{\tau(gb) W}{gb}
         \sum_{U\le Z}^{\rm dyadic} U
 \ll L^{15} W Z .
\]
此处 $\sum_{m\le x}\tau(m)/m\ll\log^2(2x)$。在剩余的 $h>Z$ 中对 $|t|\le L^B$ 取 $T_r=L^B$，仍用 (C6) 与 $g\tau(gb)$ 权，费用
\[
 \ll L^{11+B}\sum_{gb\le P}\tau(gb)(P/(gb))^2
 \ll L^{11+B}P^2 .
\]
这就证明了 (C11)。在 $S_1$ 上必有
\[
 Z<h\le r\le P,\quad g b=r/h\le L^B,\quad
 L^B< |t|\le 2L^{3B} .\tag{C12}
\]
由 (C1)、(C11)，在 $\mathcal C$ 中把 $S$ 换成 $S_1$ 的误差是 $O_A(NL^{-A})$。就此已不必估计任何小分母的尾弧，也不必假设 $\mu(d)$ 的所有特征和只损对数。

## 6　反射侧也可限制到近满导子

### 6.1　辅助均值与截断

先给出 (C6) 的混合版本。若 $Y\ge1/2,\ V\ge1$，则
\[
 \sum_{U\le h<2U}\sum_{\chi\bmod h}^{*}\int_{\mathbb R}
   (1+|v|/V)^{-8}
   \left|\sum_{n\asymp Y} z_n\chi(n)n^{iv}\right|^2dv
 \ll (U^2 V+Y)\sum_n |z_n|^2.\tag{C13}
\]
先只积 $|v|\le V$。以 $\log n$ 为中心、长 $1/V$ 的区间指示函数在这些频率上的 Fourier 变换模长 $\gg 1/V$，故由 Plancherel，上式无权短积分至多为常数乘
\[
 V^2\int_{\mathbb R}
 \sum_{U\le h<2U}\sum_{\chi\bmod h}^{*}
 \left|\sum_{|\log n-x|\le1/(2V)} z_n\chi(n)\right|^2 dx .
\]
每个 $x$ 上用 (C6)，其中初始段可换为长度 $O(1+Y/V)$ 的任意区间，因其证明中 $F$ 可乘单位指数使频率平移到从 0 开始。每个 $n$ 的积分长度 $1/V$，得到所需上界。对更高的倍区间加权求和即得 (C13)。同证适用于指数 $-7$。

把 $I_k$ 分为至多 $O(L^{b_0})$ 个长度 $O(H/L^{b_0})$ 的区间。固定 $q$ 时 $N-qk\le y_q$ 至多切断其中一个。舍去切断的部分，损失的 $(q,k)$ 对数 $\ll N/L^{b_0}$。以
\[
 \mu(qk)=\mu(q)\mu(k)\sum_{c\mid q,\ c\mid k}\mu(c)
\]
展开，再舍去 $c>L^{b_0}$ 的部分，受影响的 $m=qk$ 至多 $\sum_{c>L^{b_0}} O(N/c^2)\ll N/L^{b_0}$ 个。两种误差在 $m$ 处的绝对系数各不超过 $O(\tau(m)^2)$。由 Parseval 与 Cauchy，误差的平方积分
\[
 \ll (N/L^{b_0})^{1/2}
       \left(\sum_{m\ll N}\tau(m)^8\right)^{1/2}
 \ll NL^{-b_0/2+128}.\tag{C14}
\]
这里用 $\tau^8\le\tau_{256}$。对每个保留的区间和 $c$，写 $q=c v_0,\ k=c w$，吸收所有固定的模长至多 1 的因子，得到至多 $O(L^{2b_0})$ 个
\[
 T_c(\alpha)=\sum_{v_0\asymp H/c,\ w\in I}
       A_{v_0}\mu(w)1_{(w,c)=1}e(\alpha c^2 v_0 w),\qquad |A_{v_0}|\le1,\quad
 I\subseteq(K/c,2K/c].
\]
保留的区间是否满足原截断只依赖 $v_0$，已经并入 $A_{v_0}$。

### 6.2　分解及低导子所需的均方

只在第 5 节的弧 $Z<r\le P,\ L^B<|t|\le2L^{3B}$ 讨论。写
\[
 r_0=(r,c^2),\quad r'=r/r_0,\quad
 g=(w,r'),\quad w=g n,\qquad f=(v_0,r'/g),\quad v_0=f m,
 \quad u=r'/(g f).
\]
若有贡献，$g$ 平方自由，$(g,c)=1$，$(n,c g f u)=1$，$(m,u)=1$。有理相位为 $e(a(c^2/r_0)mn/u)$，其中 $c^2/r_0$ 是模 $u$ 的单位。模 $u$ 的角色展开与第 3 节一致，连续相位改为 $e(tc^2 g f n m/N)$，核函数的支撑可作固定常数调整。对每条弧保留此展开中原始导子
\[
 h>Y_0=H/L^{6B}
\]
的项，并把所有保留的小块相加，称为 $T_1$。在其它弧上置零。下面证明
\[
 \int_{\operatorname{supp}(S_1)}|T-T_1|^2\ll_A NL^{-2A-10}.\tag{C15}
\]

固定一个小块。写 $u=b h$，$V=2L^{3B}$，$X_1=K/(cg),\ X_2=Q/(cf)$。对 $\chi$ 为模 $h$ 原始特征定义
\[
 M_\chi(v)=\sum_{\substack{gn\in I\\(n,cgfb)=1}}\mu(n)\chi(n)n^{iv},\qquad
 A_\chi(v)=\sum_{\substack{m\asymp X_2\\(m,b)=1}} A_{fm}\chi(m)m^{iv}.
\]
把 $A_{fm}$ 在 $v_0$ 的真实范围外设为零。具体地，设 $\chi_u$ 是 $\chi$ 提升到模 $u$ 的特征，则一项为
\[
 \frac{\mu(g)\chi_u(a c^2/r_0)\tau_u(\overline{\chi_u})}{2\pi\varphi(u)}
 \int_{\mathbb R} K_t(v)(c^2 gf/N)^{iv}
                  M_\chi(v)A_\chi(v)\,dv,\qquad (g,c)=1 .
\]
核 $K_t$ 的光滑函数在 $[QK/N,4QK/N]$ 上等于 1。对 $g,f,h,b,\chi$ 按上述分拆求和，且 $T_c$ 中 $A_{v_0}$ 包含所有外部符号。落在 $h\le Y_0$ 的项的平方积分至多为
\[
 \frac{C L^2}{N}
 \sum_{r_0\mid c^2}
 \sum_{r_0 g f b h\le P,\ h\le Y_0}
 \frac{r_0 gf}{b}\tau(gfb)^4
 \sum_{\chi\bmod h}^{*}
 \int_{|v|\le N^4}\mathcal W_V(v)|M_\chi(v)A_\chi(v)|^2 dv
 +O(N^{-90}).\tag{C16}
\]
这里 $C$ 是绝对常数或只依赖固定区间比例。求和中只需取 $X_i\gg1$ 的组。为验证 (C16)，固定 $r$ 对分子 $a$ 正交，给定原始特征后最多有 $\tau(r'/h)^2$ 个 $(g,f)$，各自决定 $b$。先 Cauchy 再用 $|\tau_u(\bar\chi_{\rm lifted})|\le\sqrt h$，并用 $u/\varphi(u)\ll L$，得到 $\varphi(r)h/\varphi(u)^2\ll L^2 r_0gf/b$。连续核的处理如 (C8)，这次两侧 Dirichlet 多项式都保留。放宽与 $h$ 有关的模数筛选条件只增大非负上界。

### 6.3　导子不超过 $H^{1/2}$

取 $\eta=1/1000$，定义 $F(j)=\tau(j)^4G_\eta(j)^2$。第 4.1 节同样的卷积论证给
$\sum_{j\le z}F(j)\ll z\log^{15}(2z)$，且 $F(ij)\le F(i)F(j)$。按 $U\le h<2U$ 分组，先用
\[
 |M_\chi(v)|\ll X_1^{1/2+\eta}
          \big(U(1+|v|)\big)^\eta G_\eta(cgfb).
\]
推导为 (C4) 改用 $(2X_1)^3$ 的 Perron 高度、引理中指数小于 $\eta/10$，对额外互素限制使用 (C3) 的卷积，保留依赖于 $U,v$ 的因子。$X_1$ 有界时直接估计即可。将 $(1+|v|)^{2\eta}$ 并入 $\mathcal W_V$，代价 $O(V^{2\eta})$ 且剩余权不超过 $(1+|v|/V)^{-7}$。对 $A_\chi$ 用 (C13)，注意 $X_1X_2\asymp N/(c^2gf)$，以及 $G_\eta(c)^2\le 12^{\omega(c)}\le c^4$。这一段 (C16) 的费用至多
\[
 \ll L^{2+4b_0}\sum_{r_0\mid c^2}\frac{r_0}{c^2}
 \sum_{\substack{r_0gfbU\le P\\U\le H^{1/2}}}^{U\ {\rm dyadic}}
 \frac{F(g)F(f)F(b)}b
 (H/g)^{2\eta}(UV)^{2\eta}(U^2 V+H/f).\tag{C17}
\]
先看含 $U^2V$ 的部分。用 $(H/g)^{2\eta}U^{2\eta}\le H^{3\eta}$，
$\sum_{gfb\le x}F(g)F(f)F(b)\ll xL^{47}$，再按倍区间求和，得到
$O(L^{49+6b_0}V^{1+2\eta}P H^{1/2+3\eta})\ll N^{0.8}$。

含 $H/f$ 的部分不能直接损 $N^\epsilon$。先用
$\sum_{g\le z} F(g)/g^{2\eta}\ll z^{1-2\eta}L^{15}$
作 $g$ 的求和，剩下的两个数列 $\sum_{f,b}F(f)F(b)/(fb)^{2-2\eta}$ 和 $\sum_U^{\rm dyadic}U^{-1+4\eta}$ 都收敛。用 $r_0^{2\eta}/c^2\le1,\ \tau(c^2)\le L^{2b_0}$，得
\[
 \ll L^{17+6b_0} P H (VH/P)^{2\eta}
 \ll N L^{-B/2}.
\]

### 6.4　中等导子至 $Y_0$

设 $H^{1/2}<h\le Y_0$。此时 $g\le P/H^{1/2}$，故 $X_1\gg H^{0.49}$。对每个 $U$ 倍区间有
\[
 \sum_{U\le h<2U}^{H^{1/2}<h\le Y_0}\ \sum_{\chi\bmod h}^{*}
 \int_{|v|\le N^4}\mathcal W_V(v)|M_\chi(v)A_\chi(v)|^2\,dv
 \ll_A L^{25}X_1X_2
       \left(U^2V+\frac{X_1X_2}{L^{6B}}\right).\tag{C18}
\]
这里特意在后一项争取对数节省，避免在主导子附近用单个 $\mu$ 特征和的 $N^\epsilon$ 界。

**证明。** 设 $W_0=L^{6B}$。先看 $n$ 的素因子均不超过 $W_0$ 的部分。取 $\lambda=1/(12B)$，这些 $n$ 的个数至多
\[
 (2X_1)^{1-\lambda}\prod_{p\le W_0}(1-p^{-1+\lambda})^{-1}
 \ll_A X_1^{1-\lambda}\exp(O_A(L^{1/2}))
 \ll_A X_1H^{-\lambda/3}.
\]
最后用 $X_1\gg H^{0.49}$。与 $m$ 的系数卷积后支撑个数至多 $O(X_1 X_2 H^{-\lambda/3})$，系数绝对值至多 $\tau(nm)$，由 Cauchy 和四次除数矩，二次范数平方 $\ll_A X_1X_2 H^{-\lambda/6}L^8$。对该卷积用 (C13) 即足够。

其余的 $n$ 按最大素因子 $p>W_0$ 唯一写为 $n=xp,\ p>P^+(x)$，约定 $P^+(1)=1$。严格大于来自 $\mu(n)$ 的平方自由支撑，此时 $\mu(n)=-\mu(x)$。取 $p\sim W_1,\ x\asymp X_1/W_1$ 的倍区间。条件 $gxp\in I$ 和 $p>P^+(x)$ 可用两次 Perron 积分分离。对第一个条件拆成两个前缀，端点取 $x p$ 的半整数截点，对第二个条件用 $P^+(x)+1/2$。取实部 $1/L$、高度 $N^{100}$，绝对积分各损 $O(L)$，逐项误差 $O(N^{-98})$，对 (C18) 的总影响可忽略。变换后的 $x$ 权与 $m$ 权均有界，除去共同的 $x^{iv},m^{iv}$ 与 $\chi(x),\chi(m)$ 后，与导子、角色、$v$ 无关。

因为 $h>H^{1/2}$ 且 $\chi$ 原始，它是非主特征。对 $p$ 的和用 (C5) 及分部求和，得 $O(\sqrt{W_1}L^4)$。这里 (C5) 同一证明可将上限 $|v|\le N^4$ 改为 $3N^{100}$，只需把 Perron 高度改成 $N^{110}$，倍区间改成 $p\sim W_1$。互素限制只排除整除 $cgfb$ 的 $O(L)$ 个素数。其余 $(x,m)$ 卷积后长度为 $O(X_1X_2/W_1)$，二次范数平方 $\ll (X_1X_2/W_1)L^3$，用 (C13) 即得
\[
 \ll L^{11}X_1 X_2(U^2V+X_1X_2/W_1)
\]
作为固定分离参数的平方积分界。将 Perron 积分与分块的损失按三角不等式算入二次范数，至多再付 $L^8$，因为两次积分各损 $O(L)$、两个倍区间至多 $O(L^2)$ 种。$W_1\ge W_0/2$，故 (C18) 成立。

将 (C18) 代入 (C16)，由 $X_1X_2\asymp N/(c^2gf)$，费用至多
\[
 \ll_A L^{27}
 \sum_{r_0\mid c^2}\frac{r_0}{c^2}
 \sum_{\substack{r_0gfbU\le P\\U\le Y_0}}^{U\ {\rm dyadic}}
 \frac{\tau(gfb)^4}{b}
       \left(U^2 V+\frac{N}{g f L^{6B}}\right).
\]
用 $\sum_{gfb\le x}\tau(gfb)^4\le \sum_{j\le x}\tau(j)^6\ll x L^{63}$ 以及
$\sum_{gfb\le x}\tau(gfb)^4/(gfb)\ll L^{64}$，得
\[
 \ll_A L^{92+2b_0}\big(PY_0 V+N L^{-6B}\big)\ll_A N L^{-B/2}.
\]
加上 (C17)，对至多 $O(L^{2b_0})$ 个小块用二次范数的三角不等式，再结合 (C14)，即得 (C15)。

因此，保持全部对偶参数不变，有
\[
 \mathcal C=\int_{\mathbb T}S_1(\alpha)T_1(\alpha)e(-N\alpha)\,d\alpha
            +O_A(N L^{-A}).\tag{C19}
\]
两侧导子分别大于 $H/L^{2B}$ 和 $H/L^{6B}$，且都整除同一 $r\le H/L^B$。中间不曾对 $N$ 或模数的对偶符号作平均。

## 7　乘积特征的近对角部分

本节处理两边的特征相乘后导子降低的情形，特别包括完全对角 $\xi=\bar\chi$。这里先按导子分组再求范数，逐个估计每个角色对会损失过大。

### 7.1　完整分子盒上的二次范数

令 $Z<r\le P,\ L^B<|t|\le V=2L^{3B}$。在 (C7) 及第 6 节的保留部分中，把所有原始角色提升到模 $r$，将 $a$ 以外的因子合并为
\[
 \mathscr S_{r,t}(a)=\sum_{\chi\bmod r}s_\chi(r,t)\chi(a),
 \qquad
 \mathscr T_{r,t}(a)=\sum_{\xi\bmod r}b_\xi(r,t)\xi(a).
\]
这里对每个单位 $a$ 都定义这两个式子，不论对应点是否落入其 Farey 弧。落在时分别是 $S_1(\alpha)$ 和 $T_1(\alpha)$。写
\[
 \mathcal N(s)=\frac1N\sum_{Z<r\le P}\varphi(r)
   \int_{L^B<|t|\le V}\sum_\chi |s_\chi(r,t)|^2dt
\]
并同样定义 $\mathcal N(b)$。有
\[
 \mathcal N(s)+\mathcal N(b)\ll_A N L^{2B}.\tag{C20}
\]
对 $s$ 在第 5 节最后一项把 $L^B$ 换为 $V$，得 $O(L^{11} V P^2)$。对 $b$ 在 (C16) 中取全部导子至 $P$。直接对 $M_\chi A_\chi$ 的卷积用 (C13)，以
$L^3X_1 X_2 (U^2V+X_1 X_2)$
代替 (C18) 的右侧，因系数二次范数平方 $\ll L^3 X_1 X_2$。照第 6.4 节最后的求和给出 $O(L^{92+2b_0}(P^2 V+N))$，对小块合并再损 $O(L^{4b_0})$，仍满足 (C20)。

定义 $\operatorname{sq}(r)=\prod_{p^j\parallel r,\ j\ge2}p^j$。下列任一条件成立的 $r$ 可以整体舍弃
\[
 \tau(r)>L^{100B},\qquad
 \operatorname{sq}(r)>L^{100B},\qquad
 (r,N)>\exp((\log L)^2).\tag{C21}
\]
事实上，固定 $r$ 的 $\mathcal N(s)$ 至多
\[
 \ll \frac{L^{11} V}{D}
     \sum_{g\mid r} g^2(s'+D/g)D/g
 \ll L^{11}V H \tau(r),\qquad s'=r/g.
\]
这是 (C10) 在拆导子之前对模 $s'$ 的全部特征用正交，长度 $O(D/g)$ 的每类至多有 $O(1+D/(gs'))$ 个值。上述三个条件下的 $\sum_r\tau(r)$ 可分别估计。第一项用 $\sum_{r\le P}\tau(r)^2\ll P L^3$。第二项因为 $\operatorname{sq}(r)>Y$ 时存在 $v^2\mid r,\ v>Y^{1/3}$，这样的 $r$ 数目 $\ll P Y^{-1/3}$，再 Cauchy。第三项按 $a=(N,r)\mid N$ 计数，对 $Y=\exp((\log L)^2)$ 及 $\rho=(\log\log L)/(4\log L)$ 有
\[
 \sum_{a\mid N,\ a>Y}\frac1a
 \le Y^{-\rho}\prod_{p\mid N}(1-p^{-1+\rho})^{-1}\ll_J L^{-J}
\]
对任意固定 $J$ 成立。确实 $p\le L^2$ 部分的乘积对数 $\ll (\log L)^{1/2}\log\log L$，而更大素数至多 $O(L)$ 个，每个 $p^{-1+\rho}\ll L^{-2}(\log L)^{1/2}$。故第三项也可用 Cauchy。综上 (C21) 中各分母对 $\mathcal N(s)$ 合计 $\ll_A NL^{-10B}$。与 (C20) 配对，舍弃它们代价 $O_A(NL^{-A})$。

### 7.2　分母内的算子

令 $J_{r,t}(a)$ 为 $a/r+t/N$ 落在对应 Farey 弧内的指示函数。把它写作单位逆元 $\bar a\bmod r$ 的函数，它是一个循环区间的指示函数在单位上的限制。因为相邻分母 $r_\pm$ 唯一落在 $(P-r,P]$，并满足 $r_\pm\equiv\mp\bar a\bmod r$，固定 $t$ 的弧内条件只在相应的一侧要求 $|t|\le N/(r(r+r_\pm))$。因此可展开
\[
 J_{r,t}(a)=\sum_{j\bmod r} c_j e(j\bar a/r),\qquad
 \sum_j |c_j|\ll L
\]
（有限几何级数求和）。定义
\[
 K_{r,t}(\psi)=\frac1{\varphi(r)}\sum_{a\bmod r}^{*}
                 J_{r,t}(a)e(-Na/r)\psi(a).
\]
矩阵 $\big(K_{r,t}(\chi\xi)\big)_{\chi,\xi}$ 的算子范数至多 1。列指标先换成逆元后，这是角色群上的卷积矩阵，乘法 Fourier 变换将它化为乘子 $J_{r,t}(a)e(-Na/r)$，至多差一个取逆。

给定 $d_0\mid r$，把矩阵的核乘以 $1_{\operatorname{cond}(\chi\xi)\mid d_0}$，即只保留可由模 $d_0$ 提升的乘积特征。卷积对角化仍适用，所得范数等于
\[
 \max_{x\bmod d_0}^{*}
 \frac{\varphi(d_0)}{\varphi(r)}
 \left|\sum_{\substack{a\bmod r\\a\equiv x\bmod d_0}}^{*}
             J_{r,t}(a)e(-Na/r)\right|.\tag{C22}
\]
这由模 $d_0$ 的特征正交直接得到，保留的是所有导子整除 $d_0$ 的特征。

令 $m_0=r/d_0$，$m_1=\prod_{p\parallel r,\ p\nmid d_0}p$。则 $(m_1,r/m_1)=1,\ d_0\mid r/m_1,\ m_0/m_1\le\operatorname{sq}(r)$。在 (C22) 中固定模 $r/m_1$ 的单位分量，对每个频率 $j$，模 $m_1$ 的分量是 Kloosterman 和。用经典 Weil 界，公式核对自 [Maynard III 引理 10.4，预印稿第 25 页](https://arxiv.org/pdf/2006.08250)。对任意正整数 $m$ 及整数 $v,w$，
\[
 \left|\sum_{x\bmod m}^{*}e((vx+w\bar x)/m)\right|
 \ll \tau(m)\sqrt{m(v,w,m)}.
\]
此处线性相位系数是 $-N$ 乘一个单位，故对 $j$ 一致得到 $\tau(m_1)\sqrt{m_1(N,m_1)}$。模 $r/m_1$ 取平凡界，恰有 $\varphi(r/m_1)/\varphi(d_0)$ 个提升。代回 (C22)，用 $m_1/\varphi(m_1)\ll L$，范数至多
\[
 \ll L^2\tau(r)
     \sqrt{\frac{(N,m_1)}{m_1}}
 \le L^2\tau(r)\sqrt{\frac{\operatorname{sq}(r)(N,m_0)}{m_0}}.\tag{C23}
\]
若要求 $\operatorname{cond}(\chi\xi)=d_0$，按导子作 Möbius 反演。模数换成 $d'\mid d_0$ 时，$r/d'$ 是 $m_0$ 的倍数，$(N,r/d')/(r/d')$ 不会增大。于是 (C23) 至多再损 $\tau(r)$。

### 7.3　缩减后的精确断点

记 $\mathcal G$ 为 $Z<r\le P$ 中不满足 (C21) 任一条件的分母。对其中每个 $r$，只保留
\[
 \mathcal E_r=
 \left\{(\chi,\xi):\
 \operatorname{cond}(\chi)>H/L^{2B},\
 \operatorname{cond}(\xi)>H/L^{6B},\
 m_0/(N,m_0)\le L^{1000B},\
 m_0=r/\operatorname{cond}(\chi\xi)\right\}.
\]
其余乘积导子合计的核范数由 (C23) 至多
$O(L^2\tau(r)^3\operatorname{sq}(r)^{1/2} L^{-500B})=O(L^{-100B})$。
由 (C20) 和 Cauchy，得到
\[
 \boxed{\displaystyle
 \mathcal C=\frac1N\sum_{r\in\mathcal G}\varphi(r)
 \int_{L^B<|t|\le V} e(-t)
    \sum_{(\chi,\xi)\in\mathcal E_r}
     s_\chi(r,t)b_\xi(r,t)K_{r,t}(\chi\xi)\,dt
  +O_A(NL^{-A}).}\tag{C24}
\]
注意 $K_{r,t}$ 已经含 $e(-Na/r)$。$s_\chi,b_\xi$ 分别由 (C7)、第 6.2 节的自然特征展开给出，保留了原始 $\mu,\Lambda$ 权及 $q$ 的独立选择。在 (C24) 中 $\operatorname{cond}(\chi\xi)\ge H L^{-1002B}\exp(-(\log L)^2)$，因为 $(N,m_0)\le(N,r)$。因而两侧及其乘积不仅是非主特征，而且各自的导子都是 $H^{1-o(1)}$。

**断点。** 仍需把 (C24) 右侧显式积分一致估到 $O_A(NL^{-A})$。本证明没有给出该步。算子 $\big(K_{r,t}(\chi\xi)\big)$ 的完整范数在相应弧非空时等于 1，(C23) 的节省只在 $m_0/(N,m_0)$ 大时出现。若只对完整弧用 Cauchy 与 (C1)，可得 $O(NL^{5/2})$，用绝对计数还有改进，但离任意对数幂仍远。即使有 (C2)、(C11)、(C15) 以及低乘积导子估计，仍然需要素数和与两个 Möbius 和、任意模数权之间的高频相关消去。上述缩减仅属于指定平衡块，无从推出全体 Type II 或哥德巴赫。

## 8　去掉分子截断，得到只含普通 Gauss 和的断点

本节给出 (C24) 的另一形式。它有两个好处。第一，核中没有 Farey 分子的截断，因而无需 Kloosterman 和的估计。第二，乘积导子和 $(N,r)$ 之间有精确的整除关系。代价是加一个显式光滑权，分母上限改为 $2P$。

### 8.1　光滑的等式检测

取非负非零光滑函数 $W$ 紧支撑在 $(1,2)$，取光滑函数 $\psi$ 紧支撑在 $(-1,1)$，$\psi(0)=1$。令
\[
 c_P=\frac1P\sum_{d\ge1}W(d/P)\asymp1,\qquad
 \mathcal H(x,y)=\psi(y)\sum_{j\ge1}
 \frac{W(jx)-W(|y|/(jx))}{jx},\qquad x>0 .
\]
对任意整数 $n$，
\[
 1_{n=0}=\frac{\psi(n/P^2)}{P c_P}
    \sum_{d\mid n,\ d>0}\left(W(d/P)-W(|n|/(dP))\right)
 =\frac1{P^2 c_P}\sum_{r\le2P}\sum_{a\bmod r}^{*}
   e(an/r)\mathcal H(r/P,n/P^2). \tag{C25}
\]
$n\ne0$ 时第一式的和在配对 $d\leftrightarrow |n|/d$ 下相消，$n=0$ 时按定义取全部正整数为除数，第二项恒零。再将 $1_{d\mid n}$ 用模 $d$ 的加法正交展开，按约分后的分母 $r$ 汇总 $d=rj$ 即得第二式。函数支撑保证没有超出分母上限的项。

记 $\widehat{\mathcal H}(x,w)=\int_{\mathbb R}\mathcal H(x,y)e(-wy)dy$。对任意固定 $J\ge0$，有
\[
 |\widehat{\mathcal H}(x,w)|\ll_J (1+x|w|)^{-J},\qquad 0<x\le2 .\tag{C26}
\]
给出证明以说明权的均匀性。对 $z>0$ 取 $F_1(z)=W(z)/z,\ F_2(z)=W(1/z)/z$，向负半轴作零延拓。两者都是光滑紧支撑函数，且积分同为 $I_W$。当 $x\le1$ 时，Poisson 求和给
\[
 \sum_{j\ge1}F_1(jx)=I_W/x+O_k(x^{k-1}),\qquad
 \frac1{|y|}\sum_{j\ge1}F_2(jx/|y|)
 =I_W/x+O_k\big(x^{-1}(x/|y|)^k\big)\quad (|y|\ge x).
\]
第二个余项的 $i$ 阶 $y$ 导数是 $O_{i,k}(x^{-1}|y|^{-i}(x/|y|)^k)$，因为 Poisson 的非零频率为 $x^{-1}\widehat F_2(j|y|/x)$，对每项求导后用 $k+i+2$ 阶衰减即可。当 $|y|\le x$ 时第二个和恒零。故两和作差后乘 $\psi$，对 $k\ge2$ 直接积分得 $\|\partial_y^i\mathcal H(x,\cdot)\|_1\ll_i x^{-i}$。$1<x\le2$ 时由有限项同样成立。这就证明 (C26)。

在 (C25) 中用 $n=d\ell+qk-N$，Fourier 反演并置 $w=tP^2/N$，有
\[
 \mathcal C=\frac1{N c_P}\sum_{r\le2P}
 \int_{\mathbb R}\widehat{\mathcal H}(r/P,tP^2/N)e(-t)
 \sum_{a\bmod r}^{*} e(-Na/r) S(a/r+t/N)T(a/r+t/N)\,dt .\tag{C27}
\]
这里的 $e(-Na/r)$ 与 $e(-t)$ 均保留，$t$ 频率的自然尺度为 $N/(rP)$。

### 8.2　均方剔除仍然成立

对圆上任意非负可积函数 $F$，由 (C26) 得
\[
 \frac1N\sum_{r\le2P}\sum_{a\bmod r}^{*}\int_{\mathbb R}
 |\widehat{\mathcal H}(r/P,tP^2/N)| F(a/r+t/N)\,dt
 \ll L\int_{\mathbb T} F(\alpha)d\alpha .\tag{C28}
\]
如只积 $|t|>U N/(rP),\ U\ge1$，右侧可再乘 $O_J(U^{1-J})$，取 $J>1$。事实上，在 $R\le r<2R$ 内各既约分数及其整数平移的最小间距为 $1/(4R^2)$ 或更大。$|t|\le U N/(rP)$ 时每点被覆盖至多 $O(1+U R/P)=O(U)$ 次。按 $R$ 和 $rP|t|/N$ 的倍区间求和即得。

取 $U=L^{b_0},\ J=10000$。由 (C1)、(C28) 与 Cauchy，(C27) 的尾 $|t|>U N/(rP)$ 可忽略。在余下积分中，仍按第 5、6 节要求保留 $s_\chi,b_\xi$，即 $|t|>L^B$、两边导子分别大于 $Z,Y_0$。此时必有
\[
 Z<r\le2P,\qquad L^B<|t|\le V'=2L^{3B+b_0}.
\]
下面列出均方界中变动的各处。

* 对真素数幂、(C14) 的区间和公因子截断，使用 (C28) 的带权全局界，只多损一个 $L$。原来的 (C1) 也适用同样处理。
* 在第 5 节的平方界中，分母上限改为 $2P$，变动的 $t$ 上限为 $U N/(rP)$。绝对值权由 (C26) 至多为常数。连续部分 (C9) 同阶。导子 $\le H^{3/4}$ 的费用仍有幂节省，较大但 $\le Z$ 的导子费用变为 $O(L^{15}U N Z/P)\ll NL^{-B+b_0+15}$。低频 $|t|\le L^B$ 的费用仍为 $O(L^{11+B}P^2)$。
* 在 (C16) 至 (C20) 中，分母上限改成 $2P$，只须把积分长度 $V$ 换成 $V'$。在 (C17) 含 $H/f$ 的部分中 $(V'H/P)^{2\eta}\ll L^{(4B+b_0)/500}$，其余部分仍有幂节省。在 (C18) 求和后 $P Y_0 V'\ll NL^{-4B+b_0}$，故低导子平方界仍充分。完整分子盒上 $P^2 V'\ll NL^{B+b_0}$，故 (C20) 仍成立。
* 固定分母的 $\mathcal N(s)$ 上界改成 $O(L^{11}V'H\tau(r))$，仍可舍去 (C21) 诸项。以下记 $\mathcal G'$ 为 $Z<r\le2P$ 中不满足 (C21) 任一条件的分母。

上述各项先在带 $|\widehat{\mathcal H}|$ 的测度中用 Cauchy，故合计误差为 $O_A(NL^{-A})$。将保留的系数延拓到整个 $L^B<|t|\le V'$ 盒上，超出 $|t|\le U N/(rP)$ 的部分由 (C26) 与 (C20) 至多为 $O_A(NL^{2B}U^{-10000})$。

### 8.3　普通 Gauss 核及其精确支撑

在 (C27) 中分子和给出
\[
 K_r^0(\omega)=\frac1{\varphi(r)}\sum_{a\bmod r}^{*}e(-Na/r)\omega(a).
\]
取 $\omega=\chi\xi$，设原始特征为 $\omega^*$，导子为 $d_0$，$r=d_0m_0$。对 $(a,m_0)=1$ 容斥，写 $a=j b$。若 $(j,d_0)>1$ 则该项为零。否则 $b$ 遍历模 $d_0 m_0/j$ 的剩余类。分成模 $d_0$ 的类后，须有 $m_0/j\mid N$，再用原始 Gauss 和即得
\[
 K_r^0(\omega)=
 \frac{\tau_{d_0}(\omega^*)}{\varphi(r)}
 \sum_{\substack{j\mid m_0,\ (j,d_0)=1\\m_0/j\mid N}}
     \mu(j)\omega^*(j)\frac{m_0}{j}
     \overline{\omega^*}\left(-\frac{N}{m_0/j}\right).\tag{C29}
\]
设 $a_p=\nu_p(r),\ n_p=\nu_p(N)$。若 $p\mid d_0$，非零项要求 $\nu_p(m_0)=n_p$，因为 $p\nmid j$ 且必须 $(N/(m_0/j),d_0)=1$。若 $p\mid r,\ p\nmid d_0$，则 $n_p\ge a_p-1$，因为 $\mu(j)\ne0$。这两个条件合起来说明，非零时必有
\[
 R_N=\frac r{(r,N)},\qquad
 d_0\mid R_N,\qquad M=\frac{R_N}{d_0}=\frac{m_0}{(m_0,N)}
 \quad\text{平方自由},\qquad (M,d_0)=1.\tag{C30}
\]

对 $M$ 大的部分，(C22) 取 $J_{r,t}\equiv1$ 即可。固定单位 $x\bmod d_0$，写 $a=x+d_0z,\ z\bmod m_0$。若对 $j\mid m_0,\ (j,d_0)=1$ 限制 $j\mid a$，则 $z$ 在模 $j$ 的一个剩余类内，几何级数给出的模长为 $(m_0/j)1_{m_0/j\mid N}$。容斥得到
\[
 \max_{x\bmod d_0}^{*}
 \frac{\varphi(d_0)}{\varphi(r)}
 \left|\sum_{a\equiv x\bmod d_0}^{*} e(-Na/r)\right|
 \ll L\tau(r)\frac{(N,m_0)}{m_0},
\]
其中 $a$ 遍历模 $r$ 的单位类，且 $\varphi(r)\ge\varphi(d_0)\varphi(m_0)$。对导子恰等于 $d_0$ 的要求再损 $\tau(r)$，如第 7.2 节。故所有 $m_0/(m_0,N)>L^{1000B}$ 之和的算子范数为 $O(L^{1-1000B}\tau(r)^3)$，配合 (C20) 可忽略。

记 $\mathcal E_r'$ 为 $\operatorname{cond}(\chi)>Z,\ \operatorname{cond}(\xi)>Y_0$ 且 $\omega=\chi\xi$ 的导子满足 (C30)、$M\le L^{1000B}$ 的角色对。于是
\[
 \boxed{\displaystyle
 \mathcal C=\frac1{N c_P}\sum_{r\in\mathcal G'}\varphi(r)
 \int_{L^B<|t|\le V'}\widehat{\mathcal H}(r/P,tP^2/N)e(-t)
 \sum_{(\chi,\xi)\in\mathcal E'_r}
     s_\chi(r,t)b_\xi(r,t) K_r^0(\chi\xi)\,dt
 +O_A(NL^{-A}).}\tag{C31}
\]
例如 $r$ 为素数、$r\nmid N$ 时，保留下来的三个角色 $\chi,\xi,\chi\xi$ 全部原始，核模长恰为 $\sqrt r/(r-1)$。完整矩阵的范数仍为 1，这个逐项模长界不能独立给出需要的相关节省。对 (C31) 的显式积分证明一致的 $O_A(NL^{-A})$ 界，与解决本节开头的原始平衡块等价。

## 9　两侧都没有小素因子的平衡块

这里把第 8 节的归约直接用于 [F2_R2.md](F2_R2.md) 中 (R14) 的 $j=1$ 平衡块。设
\[
 L_2=\log L,\quad L_3=\log L_2,\quad
 z_0=\exp(L/L_2),\qquad \Delta=\exp(L/\sqrt{L_3}).
\]
记 $\mu_z(n)=\mu(n)1_{P^-(n)>z_0}$，其中 $P^-(1)=\infty$。在第 1 节的 $S$ 上加入 $(d\ell,N)=1$、$P^-(d\ell)>z_0$，在 $T$ 上加入 $P^-(k)>z_0$，分别记作 $S_z,T_z$，所得积分为 $\mathcal C_z$。以下得到 (C31) 的粗糙版本，分母仍为 $H^{1-o(1)}$，连续频率在 $\Delta$ 以上。为使主特征估计在所有公因子上统一，分母上限从 $2H/L^B$ 降到 $2H/\Delta$。

### 9.1　粗糙 Möbius 和的统一估计

取固定 $0<\eta<1/4,\ J>0$，$I\subseteq[X,2X]$ 为任意区间，
$\Delta^{1/2}\le X\le 4N,\ |v|\le N^4$，$\chi$ 为模 $h\le N^4$ 的特征，$b\le N^4$。在 GRH 下
\[
 \left|\sum_{n\in I,\ (n,b)=1}\mu_z(n)\chi(n)n^{iv}\right|
 \ll_{\eta,J}
 X^{1/2+\eta}L^2
 +1_{\chi=\chi_0}\,X L^{-J}(1+|v|)^{-2/3}.\tag{C32}
\]
主特征的第二项在 $v$ 上平方可积，这一点对 $t$ 长区间重要。单有 $O_J(X L^{-J})$ 的上界不足以照搬第 5、6 节。

**证明。** 把 $(n,b)=1$ 吸收入模 $\operatorname{lcm}(h,b)$ 的提升特征 $\chi_b$。单位群向模 $h$ 的约化是满射，故提升保持主、非主的分类。记
\[
 \mathcal D(s)=\sum_{n\ge1}\frac{\mu_z(n)\chi_b(n)}{n^s}
 =\frac1{L(s,\chi_b)}\prod_{p\le z_0}(1-\chi_b(p)p^{-s})^{-1}
 \qquad(\Re s>1).
\]
此函数在 $\Re s>1/2$ 解析，主特征在 $s=1$ 处有零点。先对固定 $\tau$，$|\tau|\le 2N^{20}$，$x\ge z_0$，使用
\[
 \sum_{z_0<p\le x}(\log p)\chi_b(p)p^{-i\tau}
 -1_{\chi=\chi_0}\int_{z_0}^x u^{-i\tau}\,du
 \ll \sqrt x\,\log^4(2xN).
\]
这是 (C5) 对前缀作差，Perron 高度及对数尺度按 $(2xN)^{100}$ 选取，模数 $\le N^8$ 仍在范围内。记这个差为 $E_\tau(x)$。对复变量 $w$ 定义
\[
 \begin{aligned}
 R_1(w)&=-\int_{z_0}^\infty E_\tau(x)\,
              \frac{d}{dx}\left(\frac{x^{-w}}{\log x}\right)dx,\\
 R_2(w)&=\sum_{p>z_0}\sum_{j\ge2}
          \frac{\chi_b(p)^j}{j p^{j(w+i\tau)}} .
 \end{aligned}
\]
这两个式子在 $\Re w>1/2$ 的每个紧子集上绝对且一致收敛，故解析。这里对一次项先扣除主项，再对其误差作分部求和。没有假定素数一次项在 $\Re w<1$ 绝对收敛。对实数 $1/2+\eta\le\sigma\le2$，
\[
 |R_1(\sigma)|\ll\int_{z_0}^\infty x^{-\sigma-1/2}\log^4(2xN)\,dx
 \ll_\eta z_0^{1/2-\sigma} L^4,\qquad
 |R_2(\sigma)|\ll_\eta z_0^{1-2\sigma}.
\]
由此得到
\[
 \log\mathcal D(\sigma+i\tau)=
 -1_{\chi=\chi_0}\,\mathcal J(\sigma+i\tau)
 +O_\eta\left(z_0^{1/2-\sigma}L^4\right),\qquad
 \mathcal J(s)=z_0^{1-s}\int_0^\infty
          \frac{e^{-u\log z_0}}{s-1+u}\,du .\tag{C33}
\]
式中主特征要求 $\tau\ne0$。说明延拓的含义。在 $\Re s>1$ 时 $\mathcal J(s)=\int_{z_0}^\infty x^{-s}dx/\log x$，由 $1/\log x=\int_0^\infty x^{-u}du$ 及绝对收敛得到。故 $\Re w>1$ 时
\[
 \mathcal D(w+i\tau)=
 \exp\big(-1_{\chi=\chi_0}\mathcal J(w+i\tau)-R_1(w)-R_2(w)\big).
\]
非主特征时删去 $\mathcal J$，可直接延拓到 $\Re w>1/2$。主特征时在 $\Re w>1/2,\ |\Im w|<|\tau|/2$ 的连通域内用恒等定理，因 $\mathcal J(w+i\tau)$ 的分母在其中无零点且积分局部一致收敛。取 $w=\sigma$ 即得到 (C33) 的指数形式，无需指定全域的对数分支。另有
\[
 |\mathcal J(\sigma+i\tau)|\le\frac{z_0^{1-\sigma}}{|\tau|\log z_0}.
\]

对区间两端选择半整数截点 $y\asymp X$，Perron 初线 $\sigma_0=1+1/L$，高度 $T$。由于系数模长至多 1，截断误差为
\[
 \ll\sum_{n\ge1}(y/n)^{\sigma_0}
       \min\{1,(T|\log(y/n)|)^{-1}\}\ll XL/T .
\]
在 $y/2<n<2y$ 内，用 $|\log(y/n)|\gg |y-n|/y$ 和半整数处的调和求和，其余用 $\zeta(\sigma_0)\ll L$。此式同样适用于先减掉常数项的级数。若移线矩形中所用函数模长至多 $B_1$，水平边合计 $\ll B_1 X/T$。

若 $\chi$ 非主，沿 $1/2+\eta\le\sigma\le 2$ 及所需高度有 $\mathcal D\ll_\eta1$。对 $\mathcal D(s-iv)$ 取 $T=N^{20}$，移到 $1/2+\eta$，得到 (C32) 的第一项。若 $\chi$ 为主、$|v|\ge z_0^{3/5}$，用高度 $|v|/2$。在全部矩形中 $|\Im(s-iv)|\ge z_0^{3/5}/2$，故 (C33) 仍给 $\mathcal D\ll_\eta1$。竖线为 $O_\eta(X^{1/2+\eta}L)$，水平边及截断误差为 $O_\eta(X L/|v|)$，这满足 (C32)，因为 $|v|^{1/3}$ 压倒任意固定对数幂。

最后设 $\chi$ 为主、$|v|<z_0^{3/5}$。取 $\delta=L_3/(2\log z_0)$，在矩形 $1-\delta\le\sigma\le 1+1/L,\ |\tau|\le 2N^{20}$ 上有某个绝对常数 $C_0$ 使
\[
 |\mathcal D(\sigma+i\tau)-1|
 \ll L^{C_0}\left((1+|\tau|)^{-1}+z_0^{-2/5}\right).\tag{C34}
\]
当 $|\tau|\ge1$，(C33) 中 $z_0^\delta=\sqrt{L_2}$，故 $\mathcal J\ll\sqrt{L_2}/(|\tau|\log z_0)$，误差 $\ll z_0^{-2/5}$，取指数即得。当 $|\tau|\le1$，用紧集上 $1/\zeta$ 的有界性，主特征的有限因子代价至多
\[
 \prod_{p\le z_0\ {\rm or}\ p\mid bh}(1-p^{-1+\delta})^{-1}\ll L^{C_0}.
\]
这里 $\sum_{p\le z_0}1/p\ll\log\log z_0$ 可由 $\log\zeta(1+1/\log z_0)$ 直接上界，且
$\sum_{p\le z_0}(p^\delta-1)/p\ll \delta\sqrt{L_2}\log z_0=o(L_2)$，由 $\sum_{p\le z_0}(\log p)/p\ll\log z_0$，后者也由 (C5) 的模 1 情形分部求和得到。$p\mid bh,\ p>z_0$ 的因子总共 $1+o(1)$。

区间 $I$ 不含 $1$，所以先将级数的常数项减掉。用高度 $N^{20}$ 的 Perron 将 $\mathcal D(s-iv)-1$ 的积分移到 $\Re s=1-\delta$。水平边和截断误差合计 $\ll XL^{C_0+1}N^{-20}$。由 (C34)，竖线至多
\[
 \ll X^{1-\delta}L^{C_0+1}
     \left((1+|v|)^{-1}+z_0^{-2/5}\right).
\]
这里用 $\int_{|t|\le N^{20}}(1+|t|)^{-1}(1+|t-v|)^{-1}dt\ll L/(1+|v|)$，按两者中较大的一个分开即可。由 $X\ge\Delta^{1/2}$ 得 $X^{-\delta}\le\exp(-L_2\sqrt{L_3}/4)$，压倒任意 $L^{-J}$。又 $z_0^{-2/5}\ll(1+|v|)^{-2/3}$，故得到 (C32)。

### 9.2　粗糙块的分母、导子和连续频率

本节取
\[
 P=\lfloor H/\Delta\rfloor,\quad Z=H/\Delta^2,\quad
 Y_0=H/\Delta^6,\quad U_0=\Delta^{1/10},\quad V_z=2\Delta^{31/10}.
\]
用 (C25)–(C28) 检测等式。先去掉 $|t|>U_0 N/(rP)$，取 (C26) 中 $J=1000$。在 $S_z$ 中舍去真素数幂，并将余下的素数和补全至区间 $I_\ell$ 内所有素数。这些素数都大于 $z_0$，补入的 $p\mid N$ 至多涉及 $O(D L)$ 个 $(d,p)$，同 (C1) 的计数足够。在 $T_z$ 中改写 $\mu(qk)$ 为 $\mu(q)\mu(k)$ 的损失只涉及某个 $p>z_0$ 同时整除 $q,k$ 的情形，至多 $O(N/z_0)$ 对，按 (C14) 估计可忽略。端点仍以 $O(L^{b_0})$ 个区间分离。故第 6.2 节只用 $c=r_0=1$。

粗糙块在 (C7) 中令 $g$ 也满足 $P^-(g)>z_0,\ (g,N)=1$，$n$ 的权改为 $\mu_z(n)1_{(n,N)=1}$。在第 6.2 节把 $g,n$ 限制为 $P^->z_0$。两处均有 $D/g$ 或 $K/g$ 至少为常数乘 $\Delta$，因 $g\le2P$。故 (C32) 的区间长度参数假设成立。对于 $t$ 的全部积分，仍用 (C8) 的连续核不等式。下面列出变化。

1. 对 (C9) 用 (C32) 取 $v=0$，$C_g^0$ 的 Fourier 原函数改由 $O_J(E(D/g)L^{-J})$ 控制。因此总平方积分
\[
 \ll_J NL^{2-2J}\sum_{gs\le2P}\frac{\tau(gs)}{gs}
 \ll_J NL^{6-2J}.
\]
2. 对 (C10) 使用第 5 节的 $g\tau(gb)$ 权。$h\le H^{3/4}$ 时 (C32) 取 $\eta=1/1000$，第一项在 $W=U_0 N/P$ 的弧 $|t|\le W/r$ 上总费用
\[
 \ll L^{19} D^{2\eta} W H^{3/4}\ll N^{0.9}.
\]
第二项只有 $h=1$，其平方对 $v$ 的积分收敛，费用
\[
 \ll_J D L^{11-2J}\sum_{gb\le2P}\frac{\tau(gb)}g
 \ll_J D P L^{13-2J}.
\]
对 $H^{3/4}<h\le Z$ 与第 5 节一样用 (C6)，因粗糙限制不依赖原始导子，费用 $O(L^{15}W Z)\ll NL^{15}\Delta^{-9/10}$。剩余 $h>Z,\ |t|\le\Delta$ 的费用 $O(L^{11}\Delta P^2)\ll NL^{11}/\Delta$。
3. 在第 6 节的 (C16) 中，$h\le H^{1/2}$ 时对 (C32) 第一项照 (C17) 求和。取 $V=V_z$，只额外损 $O(L^4)$，可保留原来的上界因子 $(UV_z)^{2\eta}\ge1$。其中含 $H/f$ 的部分至多 $O(L^{21}PH(V_zH/P)^{2\eta})\ll N\Delta^{-1/2}$，含 $U^2V_z$ 的部分仍有固定幂节省。对第二项只有 $h=1$，取 $|A_\chi(v)|\ll X_2$，因平方可积，总费用
\[
 \ll_J NL^{2-2J}\sum_{gfb\le2P}\frac{\tau(gfb)^4}{gfb}
 \ll_J NL^{66-2J}.
\]
4. 对 $H^{1/2}<h\le Y_0$，(C18) 中每个 $n$ 的最大素因子都大于 $z_0$。按原证明分离 $p=P^+(n)$，$x=n/p$ 仍保留粗糙限制，$p>z_0$ 为一个区间截断。无需光滑数项，(C18) 的 $L^{6B}$ 可直接改为 $z_0$。故总费用
\[
 \ll L^{92}\left(PY_0 V_z+N/z_0\right)\ll L^{92}N\left(\Delta^{-39/10}+1/z_0\right).
\]

具体取 (C32) 中的 $J=10b_0$。在带 $|\widehat{\mathcal H}|$ 的平方积分中，以上四步包含小块合并的总损失
\[
 \ll_A N L^{66+2b_0-2J}
      +N L^{92+2b_0}(\Delta^{-1/2}+1/z_0)+N^{0.9}L^{2b_0}.
\]
这里第 3 步中的固定幂节省来自 (C17) 的 $O(N^{0.8})$，而 $\Delta=N^{o(1)}$。分离端点的 (C14) 再乘 (C28) 的 $O(L)$，给出 $O(NL^{129-b_0/2})$。粗糙原和在这一带权测度中的平方积分均 $\ll NL^4$，由三角不等式，剔除后的平方积分也满足此界。因此逐次用 Cauchy 配对，所有误差在 (C27) 合计为 $O_A(NL^{-A})$。这里没有将只省对数的误差与下文完整盒的 $\Delta$ 次幂损失配对。

粗糙限制不增加 (C20) 中用到的系数二次矩。整个 $Z<r\le2P,\ \Delta<|t|\le V_z$ 盒内，
\[
 \mathcal N(s)+\mathcal N(b)
 \ll_A L^{92+6b_0}(P^2 V_z+N)\ll_A N\Delta^2.
\]
故可以把截断延拓到这个盒上，超出的部分因 $U_0^{-1000}$ 可忽略。与 (C21) 同样可去掉 $\tau(r)>\Delta^{100}$ 和 $(r,N)>\Delta^{100}$ 的分母。前者用除数二次矩。后者在 (C21) 的 Rankin 界取 $\rho=(\log L_2)/(4L_2)$，所得节省为 $\Delta^{-100\rho}$，需注意这还不足以直接抵消这里的 $\Delta^2$ 损失。下面改用固定的 $\rho$。

取 $\rho=1/8$，有
\[
 \sum_{a\mid N,\ a>\Delta^{100}}\frac1a
 \le\Delta^{-100/8}\prod_{p\mid N}(1-p^{-7/8})^{-1}
 \ll\Delta^{-12}.
\]
因为 $p\le L^2$ 的素数部分的乘积对数 $\ll L^{1/4}$，其余至多 $O(L)$ 个。故坏分母的总数 $\ll P\Delta^{-12}$，其 $\tau(r)$ 之和 $\ll PL^2\Delta^{-6}$。用 (C21) 的固定分母界 $O(L^{11}V_z H\tau(r))$，它们对 $\mathcal N(s)$ 的总贡献至多 $O(N L^{13}\Delta^{-39/10})$，与 $\mathcal N(b)\ll N\Delta^2$ 配对足够。普通核不需要控制平方满部分。

记 $\mathcal G_z$ 为 $Z<r\le2P$ 中 $\tau(r),(r,N)\le\Delta^{100}$ 的分母。在 (C30) 中保留 $M\le\Delta^{1000}$，其它乘积导子由第 8.3 节的算子估计剔除。记相应角色对集为 $\mathcal E_{r,z}$，同时要求 $\operatorname{cond}(\chi)>Z,\ \operatorname{cond}(\xi)>Y_0$。用 $s_{\chi,z},b_{\xi,z}$ 表示上述粗糙版本的自然展开系数，就有
\[
 \boxed{\displaystyle
 \mathcal C_z=\frac1{N c_P}\sum_{r\in\mathcal G_z}\varphi(r)
 \int_{\Delta<|t|\le V_z}\widehat{\mathcal H}(r/P,tP^2/N)e(-t)
 \sum_{(\chi,\xi)\in\mathcal E_{r,z}}
     s_{\chi,z}(r,t)b_{\xi,z}(r,t) K_r^0(\chi\xi)\,dt
 +O_A(NL^{-A}).}\tag{C35}
\]
因此 (R14) 中 $j=1$ 的平衡块也只剩三个导子均为 $H^{1-o(1)}$ 的高频相关，精确地有 $\operatorname{cond}(\chi\xi)\ge H/\Delta^{1102}$。这里没有声称 (C35) 的显式部分已经产生对数节省。
