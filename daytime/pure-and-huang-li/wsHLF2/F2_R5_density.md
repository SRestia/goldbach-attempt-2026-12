# F2 第五轮补证　未标记平方自由数的逐层密度与完整素数权主项

本稿处理未标记集合的计数。所有结论逐个充分大的偶数 $N$ 成立。§§1–4 是单变量密度，§5 是对 $q\le N^{b_0}$、固定 $b_0<1/2$ 的完整 $\Lambda$ 正权主项。§7 给出平方根以上按 $\Omega$ 分层的正权渐近式，§8 给出连续标记方案的典型层和高斯平移。这些正权主项不能当作 $T(N)$ 本身的下界。

## 1　参数、标记带与带外素因子

沿用 [F2_R4.md §3](F2_R4.md) 的固定参数 $0<\kappa<\theta,\ 2\theta+3\kappa<1,\ C\ge2,\ K\ge1$，其中 $K$ 为固定整数。记
\[
 L=\log N,\qquad L_2=\log L,\qquad w_i=(8C)^{i-1}L^\kappa,
 \qquad b=\log C,\qquad
 \gamma=\frac{(\theta-\kappa)b}{\log(8C)} .
\]
取所有 $i\ge1,\ Cw_i\le L^\theta$。共有
\[
 s=1+\left\lfloor\frac{(\theta-\kappa)L_2-b}{\log(8C)}\right\rfloor,
 \qquad sb=\gamma L_2+O_C(1).
\]
第 $i$ 组由 $e^{w_i}<p\le e^{Cw_i},\ p\nmid N$ 的素数组成。$\nu(k)$ 为命中组数，即不同组中至少有一个素因子整除 $k$ 的组的个数。写 $\mathcal E=\{k:\nu(k)<K\}$。$\Omega(k)$ 计重数，在 $\mu^2(k)=1$ 时等于不同素因子数。

固定 $0<\eta<1$，$N^\eta\le X\le N$，$F=Nq,\ q\le N^\beta$，$0<\beta<1$。特别允许 $X=N/q$ 或 $X=H=\sqrt N$。本稿 $O_*(X)$ 表示对每个固定 $A>0$ 为 $O_A(XL^{-A})$。常数可依赖固定参数，不依赖 $q,X,j$，若用固定的 $C_0,R$ 也可依赖它们。主项中的 $s$ 和下面的 $\lambda$ 保留精确值，避免将有界波动误当成 $o(1)$。
\[
 \lambda=\log\log X-H_F-sb,\qquad H_F=\sum_{p\mid F}\frac1p .
 \tag{D5.1}
\]
由 [F2_proof.md §2 (6)](F2_proof.md) 在模 1 下的素数定理和分部求和，单组内 $p\nmid F$ 的素数调和质量为 $b+O_*(1)$，因为最小素数 $>e^{L^\kappa}$，整除 $F$ 的素数至多 $O(L)$ 个。此处用到实际素数指示。将整除 $F$ 的素数按 $p\le L^2$ 与 $p>L^2$ 分成两段，得到
\[
 H_F\le \log L_2+O(1),\qquad
 \lambda=(1-\gamma)L_2+O(\log L_2).
\]
带外且不整除 $F$ 的 $p\le X$ 的调和质量是 $\lambda+B_{\rm M}+o(1)$，$B_{\rm M}$ 是素数调和和的常数项。这个常数存在也可直接由 (6) 分部求和得到。更具体地，**首组以前、各间隙、末组以后**三部分的调和质量依次为
\[
 \kappa L_2-H_F+O(1),\qquad
 (s-1)\log8+O_*(1),\qquad
 (1-\theta)L_2+O(1).
\]
第一段中 $p>e^{L^\kappa}$ 且 $p\mid F$ 的多扣仅为 $O_*(1)$。最后一段用 $\log(Cw_s)=\theta L_2+O_C(1)$。只禁止标记组不能排除间隙中的素数，也不限制末组以后有多少个素因子。

下文定义
\[
 A_j(X,F)=\#\{k\le X:\mu^2(k)=1,\ (k,F)=1,\ \nu(k)<K,\ \Omega(k)=j\},
 \quad A(X,F)=\sum_{j\ge0} A_j(X,F).
\]
正整数 1 在 $j=0$ 贡献一项。改作 $k<X$ 不影响以下主项。

## 2　任意 $j$ 的显式上界和总密度【已证】

置
\[
 \mathfrak c_F=\prod_{p\mid F}(1-1/p)\prod_{p\nmid F}(1-1/p^2)
 \asymp \frac{\varphi(F)}F,\qquad
 \mathcal D_K=C^{-s}\sum_{r=0}^{K-1}\binom{s}{r}(C-1)^r
 \asymp L^{-\gamma} L_2^{K-1}.
\]
则
\[
 \boxed{ A(X,F)=X\mathfrak c_F\mathcal D_K+O_*(X).}
 \tag{D5.2}
\]
并且存在固定 $B>0$，对全部 $j\ge1$ 都有
\[
 \boxed{\displaystyle
 A_j(X,F)\ll\frac X{\log X}
 \sum_{r=0}^{K-1}\binom{s}{r}
       \frac{(\lambda+rb+B)^{j-1}}{(j-1)!}.}
 \tag{D5.3}
\]
因而可以在这些界中直接求和，不需要把依赖 $j$ 的常数外推。

**证明 (D5.2)。** 设 $U\subseteq\{1,\ldots,s\}$ 为允许命中的组，$|U|<K$。设 $P$ 为全部其余组中不整除 $F$ 的素数的乘积。先只要求组外未命中，即 $(k,P)=1$。将此条件反演为 $\sum_{d\mid(k,P)}\mu(d)$。取固定 $0<\delta<\eta/4$，
\[
 \sum_{d\mid P,\ d>N^\delta}\frac1d
 \le e^{-\delta L^{1-\theta}}
       \prod_{p\mid P}(1+p^{-1+L^{-\theta}})=O_*(1).
 \tag{D5.4}
\]
最后一个乘积至多 $L^{O(1)}$。计正整数倍数用 $\lfloor X/d\rfloor\le X/d$，故长尾总计 $O_*(X)$。对 $d\mid P,d\le N^\delta$，写 $k=du$，须有 $\mu^2(u)=1,(u,dF)=1$。由 $\mu^2(u)=\sum_{a^2\mid u}\mu(a)$ 和 $(u,dF)=1$ 的容斥，
\[
 \sum_{\substack{k\le X\\d\mid k,\ (k,F)=1}}\mu^2(k)
  =\frac Xd\mathfrak c_{dF}
    +O(\sqrt{X/d}\,\tau(dF))
  =X\mathfrak c_F\prod_{p\mid d}\frac1{p+1}
    +O(\sqrt{X/d}\,\tau(dF)).
\]
使用 $\tau(dF)=N^{o(1)}$ 后对 $d$ 求和的误差有固定幂省。由 (D5.4) 补回长尾，主项变成
\[
 X\mathfrak c_F\prod_{p\mid P}\frac p{p+1}
   = X\mathfrak c_F C^{-s+|U|}+O_*(X),
\]
这里 $\sum_{p\mid P}1/p^2=O_*(1)$。

为计恰好命中组集 $V$，对 $U\subseteq V$ 用系数 $(-1)^{|V|-|U|}$ 求和。主因子变为 $C^{-s}(C-1)^{|V|}$。再对 $|V|<K$ 求和，误差只乘 $O_K((1+s)^{K-1})$，可吸收。这证明 (D5.2)。

**证明 (D5.3)。** 对任意允许组集 $U$，令 $\mathcal A_U$ 为不整除 $F$ 且不在禁组中的素数。固定 $Z\le X$，对 $Z/2<k\le Z$、$k\ge2$ 的合格数用
$\log k=\sum_{p\mid k}\log p$。分解 $k=pm$，固定 $m$ 时用 $\sum_{p\le Z/m}\log p\ll Z/m$。$m$ 含 $j-1$ 个互异的 $\mathcal A_U$ 中素数，故该段个数至多
\[
 \ll \frac Z{\log(2Z)}
  \sum_{\substack{m\ {\rm sf}\\\Omega(m)=j-1\\p\mid m\Rightarrow p\in\mathcal A_U,\ p\le X}}\frac1m
 \le\frac {O(Z)}{\log(2Z)}
  \frac{(\sum_{p\in\mathcal A_U,\ p\le X}1/p)^{j-1}}{(j-1)!}.
\]
最后一步在有序排列后放开重复限制。括号为 $\lambda+|U|b+O(1)$。对 $Z=X/2^i\ge2$ 求和，$\sum Z/\log(2Z)\ll X/\log X$，再遍历 $U$ 即证。

(D5.2) 和 (D5.3) 可用于任何比例固定的区间 $[cX,dX]$，$0<c<d\le1$。总数主项将 $X$ 换成 $(d-c)X$，上界仍可用 (D5.3)。特别可取第四轮的 $[.45H,7H/12]$。

## 3　固定倍对数层内的逐层渐近式【已证，题给 GRH 下】

令
\[
 B_F(z)=\frac1{\Gamma(1+z)}
 \prod_{p\mid F}(1-1/p)^z e^{z/p}
 \prod_{p\nmid F}(1-1/p)^z(1+z/p),
 \qquad J_C(z)=\frac{C^z-1}{z},\qquad J_C(0)=b.
\]
这两个函数在任意固定闭圆盘内一致有界。在任意固定有界非负实区间上均有一致正常数下界，因大素数处因子为 $1+O_R(p^{-2})$，小素数有限、两种因子均严格为正。固定任意 $C_0>0$，则 $1\le j\le C_0L_2$ 一致有
\[
 \boxed{\displaystyle
 A_j(X,F)=\frac X{\log X}
 \sum_{0\le r\le \min(K-1,j-1)}
 \binom{s}{r}\frac{\lambda^{m_r}}{m_r!}
 \left(B_F(u_r)J_C(u_r)^r+O_{C_0,K}(L_2^{-1})\right),
 \quad m_r=j-1-r,\quad u_r=m_r/\lambda.}
 \tag{D5.5}
\]
特别得到更简单的两侧界
\[
 A_j(X,F)\asymp_{C_0,K}\frac X{\log X}
 \sum_{0\le r\le \min(K-1,j-1)}
 \binom{s}{r} b^r\frac{\lambda^{j-1-r}}{(j-1-r)!}.
 \tag{D5.6}
\]
这些式子保留 $F$ 中小素数的影响，对 $\lambda$ 只用 $(1-\gamma)L_2$ 代替时一般不保持常数型精度。对固定比例的区间 $[cX,dX]$，(D5.5) 的 $\frac X{\log X}$ 乘上 $d-c$ 即可，$\lambda$ 的端点改动仅 $O(1/L)$，利用 $m_r=O(L_2)$ 及有界导数可吸收。

### 3.1　统一的生成函数

给出解析证明，避免把针对固定素数集合的定理直接套给随 $N$ 变化的标记。默认 $0^0=1$。固定允许组集 $U$，$P$ 同 §2，令 $\mathcal B=\{p:p\mid FP\}$。对 $|z|\le R$，$R$ 为任意固定常数，记
\[
 \mathcal A(X,z;U)
 =\sum_{k\le X,\ (k,FP)=1}\mu^2(k)z^{\Omega(k)}.
\]
将在该圆盘上一致证明
\[
 \mathcal A(X,z;U)=\frac X{\log X}
 e^{z(\lambda+|U|b)}
 \left(z B_F(z)+O_R(L^{\theta-1})\right).
 \tag{D5.7}
\]

对 $\Re v>1$，Dirichlet 级数为 $\zeta(v)^z D(v,z)$，其中
\[
 D(v,z)=
 \prod_{p\in\mathcal B}(1-p^{-v})^z
 \prod_{p\notin\mathcal B}(1-p^{-v})^z(1+zp^{-v}).
\]
幂的对数按绝对收敛的局部级数定义。第二乘积的局部因子为 $1+O_R(p^{-2\Re v})$，对 $\Re v\ge3/4$ 一致有界，且允许某些小素数因子取值为零。设 $h=L^{-\theta}/10$，在 $\Re v\ge1-3h$ 上 $\sum_{p\in\mathcal B}p^{-\Re v}\ll L_2$，因为对 $p\le e^{L^\theta}$ 有 $p^{3h}=O(1)$，以上只有整除 $F$ 的 $O(L)$ 个素数。故 $|D(v,z)|\le L^{O_R(1)}$。另记 $H_{\mathcal B}=\sum_{p\in\mathcal B}1/p$。在 $|v-1|\le3h$ 上
\[
 |e^{zH_{\mathcal B}}D(v,z)|\ll_R 1.
\]
理由是小于等于 $e^{L^\theta}$ 的素数给
$\sum |p^{-v}-p^{-1}|\ll |v-1|\sum (\log p)/p\ll 1$，以上整除 $F$ 的素数的贡献可忽略，大于一次的项绝对收敛。这个局部归一化保证误差对复参数 $z$ 的实部也一致。

### 3.2　短轮廓展开

取 $D_0$ 为依赖 $R$ 的充分大常数，$\Delta=L^{-D_0}$。用在 $[0,1]$ 等于 1、在 $[1+\Delta,\infty)$ 为零的光滑函数 $w$ 替代截断，$0\le w\le1$，第 $i$ 阶导数 $\ll_i\Delta^{-i}$。因
\[
 \sum_{n\le2X}\mu^2(n)|z|^{2\Omega(n)}
 \le 2X\prod_{p\le2X}(1+R^2/p)\ll_R X L^{O_R(1)},
\]
Cauchy 给截断误差 $\ll_R X L^{-D_0/2+O_R(1)}$。它可小于 (D5.7) 的误差，即使 $\Re z=-R$ 也一样。Mellin 变换 $\widehat w(v)=\int_0^\infty w(u)u^{v-1}du$ 在 $3/4\le\Re v\le2$ 满足
\[
 |\widehat w(v)|\ll_i (1+|\Im v|)^{-1-i}\Delta^{-i},
 \quad \widehat w(v)=1/v+O(\Delta)\quad(|v-1|\le1/4).
\]
由 Mellin 反演在 $\Re v=1+1/\log X$ 计算
$\frac1{2\pi i}\int X^v \zeta(v)^z D(v,z)\widehat w(v)\,dv$。

GRH 对 $\zeta$ 的情形保证 $\Re v>1/2$ 中 $g_0(v)=\zeta(v)(v-1)/(v+1)$ 无零且解析，选择在实轴右侧取实值的对数。在 $\Re v\ge3/4,\ \Re v\le2$ 有
$\log g_0(v)\ll\log(2+|\Im v|)$。为说明一致性，以 $2+i\Im v$ 作圆心，取半径 $11/8$，$\log |g_0|$ 由 $\zeta$ 的部分求和延拓
$\zeta(v)=v/(v-1)-v\int_1^\infty\{u\}u^{-1-v}du$
得同阶上界，中心对数由 Euler 积有界，于是 Borel–Carathéodory 在半径 $5/4$ 给所需界。沿实轴 $v\le1$ 切开，取 $(v-1)^{-z}$ 的主支。因此 $\zeta(v)^z$ 在远离极点之处至多为 $|\Im v|+2$ 的固定次幂，极点邻域还有 $|v-1|^{-\Re z}$ 的因子。

将积分线移至 $1-h$，保留绕实轴切口 $[1-h,1]$ 的 Hankel 路径，圆半径 $1/\log X$。两条水平边取高趋于无穷，按上面的变换衰减令 $i$ 足够大即可。新的竖线费用为 $O_R(X^{1-h}L^{O_R(1)})=O_*(X)$。在 Hankel 路径上，将 $X^v(v-1)^{-z}e^{-zH_{\mathcal B}}$ 提出，剩余因子由局部有界性和 Cauchy 导数估计得到
\[
 ((v-1)\zeta(v))^z e^{zH_{\mathcal B}}D(v,z)\widehat w(v)
 =e^{zH_{\mathcal B}}D(1,z)+O_R(\Delta+|v-1|/h).
\]
这里 $(v-1)\zeta(v)$ 在 1 的值为 1。换元 $t=(v-1)\log X$，圆半径为 1，负实轴两边可补到无穷，补尾按 $e^{-h\log X}$ 指数衰减。标准 Hankel 积分
$\frac1{2\pi i}\int e^t t^{-z}dt=1/\Gamma(z)$
对全复平面成立。简证是在 $\Re z>1$ 对 $1_{u>0}u^{z-1}e^{-u}/\Gamma(z)$ 于 $u=1$ 作 Fourier 反演，所得直线 $\Re t=1$ 向左移至负轴上下沿与单位圆，再据两边整性延拓。该路径上 $\int |e^t t^{-z}|(1+|t|)|dt|\ll_R1$。所以原积分为
\[
 X(\log X)^{z-1}e^{-zH_{\mathcal B}}
 \left(\frac{e^{zH_{\mathcal B}}D(1,z)}{\Gamma(z)}
       + O_R\big(\Delta+(h\log X)^{-1}\big)\right).
\]
因为 $H_{\mathcal B}=H_F+(s-|U|)b+O_*(1)$，而 $\mathcal B$ 与 $\{p:p\mid F\}$ 只在 $p>e^{L^\kappa}$ 处不同，归一化局部因子的差之和 $\ll_R\sum_{p>e^{L^\kappa}}p^{-2}$，故括号中的主项是 $z B_F(z)+O_{*,R}(1)$。这证得 (D5.7)。

### 3.3　抽取系数

按 §2 同样的容斥，用 $[z^j]$ 表示取 $j$ 次系数，则
\[
 \sum_{j\ge0}A_j(X,F) z^j
 =\frac X{\log X} e^{z\lambda}
 \left(z B_F(z)\sum_{r<K}\binom{s}{r}(C^z-1)^r
             +O_R((1+s)^{K-1}L^{\theta-1})\right).
 \tag{D5.8}
\]
对 $1\le j\le C_0L_2$ 取半径 $\varrho=\max(1,j-1)/\lambda$，一致落在固定圆盘内。Cauchy 公式和 Stirling 界给
\[
 e^{\varrho\lambda}\varrho^{-j}
 \ll_{C_0} (1+L_2)^{3/2}\frac{\lambda^{j-1}}{(j-1)!}.
\]
所以误差的 $j$ 次系数可吸收到 (D5.5) 的 $r=0$ 项。对主项，$r\ge j$ 时无该次幂，其余用 $(C^z-1)^r=z^r J_C(z)^r$。对任意在充分大固定圆盘一致有界的解析函数 $f$ 及 $0\le m\le C_0L_2$，
\[
 [z^m]e^{\lambda z}f(z)
 =\frac{\lambda^m}{m!}\left(f(m/\lambda)+O_{C_0,f}(\lambda^{-1})\right).
\]
事实上展开 $f$ 后只须将下降阶乘 $(m)_i/\lambda^i$ 换成 $(m/\lambda)^i$，两者之差至多 $\binom i2 (m/\lambda)^{i-1}/\lambda$，可用重复选择的并集界，对 $i>m$ 将下降阶乘置零。$m=0$ 时直接取常数。用半径大于 $2\max(m/\lambda,1)$ 的 Cauchy 界求和即可。代入 $f=B_F J_C^r$ 完成 (D5.5)。

## 4　求和、集中与大偏差【已证】

由 $\mathfrak c_F\asymp e^{-H_F}$ 与 (D5.2)–(D5.3) 得固定常数 $B_1>0$，置 $\lambda'=\lambda+B_1$，所有 $j\ge1$ 同时满足
\[
 \frac{A_j(X,F)}{A(X,F)}
 \ll e^{-\lambda'}\frac{{\lambda'}^{j-1}}{(j-1)!}.
 \tag{D5.9}
\]
若 $m\ge\lambda'$，右尾 $j\ge1+m$ 的质量占比至多
$\ll \exp(-\lambda' I(m/\lambda'))$。若 $0\le m\le\lambda'$，左尾 $1\le j\le1+m$ 的占比同界。其中
\[
 I(u)=u\log u-u+1,\qquad I(0)=1.
\]
证明是给 (D5.9) 乘以 $v^{j-1-m}$ 求和并取 $v=m/\lambda'$。$m=0$ 用极限。特别地，对任意固定 $A$，可取 $C_0=C_0(A)$ 足够大使 $j>C_0L_2$ 的质量占比 $\ll_A L^{-A}$。

对趋于固定常数 $a>0$ 的 $j/L_2$，由 (D5.5) 及 Stirling 公式，
\[
 \frac{A_j(X,F)}{X}
 =L^{-\gamma-(1-\gamma)I(a/(1-\gamma))+o(1)} .
 \tag{D5.10}
\]
固定 $j\ge1$ 时，(D5.6) 给 $A_j(X,F)\asymp_j X L_2^{j-1}/L$。特别地，若只需对固定 $j$ 的粗上界，可取绝对常数 $C_1$（依赖固定的标记参数）使
\[
 A_j(X,F)\ll_{C_0}\frac X{\log X}
 \frac{(C_1 L_2)^{j-1}}{(j-1)!},
 \qquad 1\le j\le C_0L_2.
\]
这由 (D5.6) 和 $\binom{s}{r}\le s^r/r!$ 直接得到。为了全体求和应使用保留 $\lambda$ 的 (D5.9)，不宜把 $C_1$ 带进指数。

还可以从 (D5.5) 看出局部高斯形状。在 $|j-\lambda|\le B_2\sqrt\lambda$ 内，$B_2$ 固定，$r=K-1$ 的项占比 $1+O(1/L_2)$，$u_r=1+O_{B_2}(\lambda^{-1/2})$。因 $B_F(1)=e^{H_F}\mathfrak c_F$，$J_C(1)=C-1$，得到
\[
 \frac{A_j(X,F)}{A(X,F)}
 =(1+o(1))\frac{\exp(-(j-\lambda)^2/(2\lambda))}{\sqrt{2\pi\lambda}}.
 \tag{D5.11}
\]
(D5.9) 控制尾部，因此 $(\Omega(k)-\lambda)/\sqrt\lambda$ 在合格集合的均匀概率下收敛至标准正态。$\lambda$ 也可换为 $(1-\gamma)L_2$，因为 $H_F=O(\log L_2)=o(\sqrt{L_2})$。

这些是 $k$ 的无权计数公式。加入 $\Lambda(N-qk)$ 或其它真实解权之后，要独立证明相应的筛或均值估计。单变量公式本身不允许直接把密度乘到一个带权相关和上。

## 5　完整 $\Lambda(N-qk)$ 的无符号质量，逐 $q$ 的一致主项【已证】

固定 $0<b_0<1/2$。令 $2\le q\le N^{b_0}$，$(q,N)=1$。设
\[
 \mathfrak r_{N,q}=\prod_{p\nmid Nq}\left(1-\frac1{p(p-1)}\right).
\]
因 $2\mid N$，该乘积有绝对正常数下界。则
\[
 \boxed{\displaystyle
 S_q^{\rm abs}:=\sum_{\substack{k\ge1,\ qk<N,\ k\in\mathcal E\\
                         (k,Nq)=1}}\mu^2(k)\Lambda(N-qk)
 =\frac Nq\,\mathfrak r_{N,q}\mathcal D_K
       +O_{*,b_0}(N/q).}
 \tag{D5.12}
\]
绝对误差可对每个预指定的 $A$ 达到 $O_{A,b_0}((N/q)L^{-A})$，故这里保留了全部 $0\le r<K$ 项和整数 $s$。还可把 $\nu(k)<K$ 换成 $\nu(k)=r<K$，这时 $\mathcal D_K$ 只取第 $r$ 项。

**证明。** 固定允许组集 $U$，令 $P$ 如 §2。去掉 $(k,N)=1$ 至多增加 $O(L^2)$，因 $\Lambda(N-qk)\ne0$ 且 $(k,N)>1$ 要求 $N-qk$ 为整除 $N$ 的素数之幂。对这些素数也可以不检查平方自由。对其余 $k$ 条件写成
\[
 \left(\sum_{c\mid(k,q)}\mu(c)\right)
 \left(\sum_{h\mid(k,P)}\mu(h)\right)
 \left(\sum_{\substack{d^2\mid k\\(d,NqP)=1}}\mu(d)\right).
\]
在被略去的 $N-qk$ 素数幂上，完整乘积仍是零或一。于是先有上述 $O(L^2)$ 代价，然后才截断。三类除数两两互素。取固定 $\delta>0$ 满足 $4\delta<1/2-b_0$，各只留至 $N^\delta$。按 $chd^2\mid k$ 计倍数，$h$ 尾用 (D5.4)，$c$ 尾用 $\sum_{c\mid q,c>N^\delta}1/c\le N^{-\delta}\tau(q)$，$d$ 尾用 $\sum_{d>N^\delta}1/d^2\ll N^{-\delta}$。另两组完整调和和各至多为固定对数幂，$\Lambda\le L$，故三类长尾之和为 $O_*(N/q)$。

固定短项，设 $a=chd^2$，则
\[
 \sum_{\substack{k\ge1,\ qk<N\\a\mid k}}\Lambda(N-qk)
 =\sum_{\substack{1\le n<N\\n\equiv N\bmod qa}}\Lambda(n)
 =\frac{N}{\varphi(qa)}+O_\epsilon(N^{1/2+\epsilon}).
\]
用的是 [F2_proof.md §2 (6)](F2_proof.md) 已推导的题给 GRH 结论，因 $(qa,N)=1$，$qa\le N^{b_0+4\delta}$，去掉 $n=N$ 最多 $O(L)$。短项个数 $\le N^{3\delta}$，误差有固定幂省。补回主项长尾时可直接用
\[
 \frac{\varphi(q)}{\varphi(qa)}
 =\frac1{chd^2}
  \prod_{p\mid hd}(1-1/p)^{-1}.
\]
$h$ 的乘积因子至多 $L^{O(1)}$，$d$ 的乘积因子用 $d^{1/2}$ 乘绝对常数控制长尾，且 $\sum_d 1/\varphi(d^2)<\infty$。这足以把主项延至完整 Euler 积，费用 $O_*(N/q)$。

Euler 积为
\[
 \frac N{\varphi(q)}
 \prod_{p\mid q}(1-1/p)
 \prod_{p\mid P}\left(1-\frac1{p-1}\right)
 \prod_{p\nmid NqP}\left(1-\frac1{p(p-1)}\right).
\]
首乘积与 $1/\varphi(q)$ 合成 $1/q$。把 $\mathfrak r_{N,q}$ 提出后，$p\mid P$ 上的比值为 $1-1/p+O(1/p^2)$，积为 $C^{-s+|U|}+O_*(1)$。最后照 §2 容斥即得 (D5.12)。

### 5.1　对调取模次序的损失

对平方自由 $q$，$\Omega(k)=j$ 时 $\mu(qk)$ 非零值均为 $\mu(q)(-1)^j$。于是
\[
 \sum_{j\ge0}\left|\sum_{\substack{qk<N,\ k\in\mathcal E\\
                            \Omega(k)=j}}\mu(qk)\Lambda(N-qk)\right|
 = S_q^{\rm abs}+O(L^2).
 \tag{D5.13}
\]
$O(L^2)$ 只来自 $(k,N)>1$ 的素数幂。若 $q$ 非平方自由，左侧恒为零。对任意固定 $0<a_0<b_0<1/2$，由平方自由互素计数
$\sum_{q\le x,(q,N)=1}\mu^2(q)=\mathfrak c_N x+O(\sqrt x\,\tau(N))$
及分部求和，
\[
 \sum_{\substack{N^{a_0}<q\le N^{b_0}\\(q,N)=1}}\frac{\mu^2(q)\log q}{q}
 \sim \frac{b_0^2-a_0^2}2 \mathfrak c_N L^2.
\]
因此在该段对 (D5.13) 左侧乘 $\log q$ 求和，得到
\[
 \boxed{\displaystyle
 \sum_{\substack{N^{a_0}<q\le N^{b_0}\\(q,N)=1}}\log q
 \sum_{j\ge0}
 \left|\sum_{\substack{qk<N,\ k\in\mathcal E\\\Omega(k)=j}}
          \mu(qk)\Lambda(N-qk)\right|
 \asymp_{a_0,b_0,K}
 N\,\frac{\varphi(N)}N L^{2-\gamma}L_2^{K-1}.}
 \tag{D5.14}
\]
此式逐个充分大偶数成立，特别可取 $a_0=.30,b_0=.40$。单独拿出素数片或精确控制按 $j$ 的常数，都无法通过把完整 $\Lambda$ 各层的绝对值相加达到 $o(N)$。真正的目标要求先在层间保留符号。这里没有给原有符号和的下界。

## 6　输入及证明边界

本稿使用前轮 [F2_proof.md §2 (6)](F2_proof.md) 由 Dirichlet GRH 推得的进程素数和，以及基础复分析、Gamma 积分、Mellin 反演和无权整除计数。逐层渐近的 Hankel 轮廓及尾估计在 §3 自证，未把针对固定禁素数集合的外部定理当作可随参数变化的黑箱。本轮撰写本补稿时没有另行打开外部论文。

## 7　平方根以上逐层的完整素数权渐近式【已证】

沿用 [F2_R5.md (V1)、(V16)](F2_R5.md) 的 $a_{q,j}(E)$，仍是本稿 §1 的旧方案 $E=\mathcal E$。固定 $1/2<b_1<b_2\le\beta<1$，$1\le j\le C_0L_2$，记
\[
 \mathfrak r_N=\prod_{p\nmid N}\left(1-\frac1{p(p-1)}\right),\qquad
 g(p)=
 \begin{cases}(1-1/(p(p-1)))^{-1},&p\nmid N,\\1,&p\mid N.\end{cases}
\]
令 $g(k)=\prod_{p\mid k}g(p)$，$B_N^g(z)$ 为 §3 的 $B_N(z)$ 中将 $p\nmid N$ 的 $1+z/p$ 换成 $1+zg(p)/p$ 得到的函数。设
\[
 \lambda_0=L_2-H_N-sb,\quad m_r=j-1-r,\quad u_r=m_r/\lambda_0,\qquad
 J_{12}(u)=\int_{b_1}^{b_2} t(1-t)^{u-1}\,dt .
\]
则下式给出 (V16) 的主项及一致相对 $O(1/L_2)$ 误差。
\[
 \boxed{\displaystyle
 \sum_{\substack{N^{b_1}<q\le N^{b_2}\\(q,N)=1}}
 (\log q)a_{q,j}(E)
 = NL\,\mathfrak r_N
 \sum_{0\le r\le\min(K-1,j-1)}
 \binom sr\frac{\lambda_0^{m_r}}{m_r!}
 \left[B_N^g(u_r)J_C(u_r)^r J_{12}(u_r)
       +O_{b_1,b_2,C_0,K}(L_2^{-1})\right].}
 \tag{D5.15}
\]
特别 $j=1$ 时主项恰为
\[
 NL\,\mathfrak r_N
 \left(\log\frac{1-b_1}{1-b_2}-(b_2-b_1)\right).
\]
固定 $j=1$ 的主项误差还可直接由素数定理和 §5 的方法进一步改善。

**证明。** 每个合格 $k$ 都有 $k<N^{1-b_1}$。固定 $\mu^2(k)=1,(k,N)=1$ 的 $k$，对长变量 $q$ 限制 $N^{b_1}<q\le N^{b_2},q<N/k$。仿 §5 取 $k$ 为固定短变量、去掉组限制，保留 $(q,Nk)=1,\ \mu^2(q)=1$。因 $1-b_1<1/2$，§5 中所有误差以 $N/k$ 为基准仍为任意对数负幂，且一致于长变量的任意截断区间。实际上反演长尾仍在整个 $[1,N/k)$ 按倍数计，短项的进程式将 $N$ 换成 $k$ 乘 $q$ 区间实长度，误差不变。再对 $\log q$ 作分部求和，故固定 $k$ 的贡献为
\[
 \mathfrak r_{N,k}
 \int_{\substack{N^{b_1}<v\le N^{b_2}\\v<N/k}}\log v\,dv
 +O_*(N/k).
\]
这里 $\mathfrak r_{N,k}=\mathfrak r_N g(k)$。原式添加 $(k,N)=1$ 的例外按 $N-qk$ 为整除 $N$ 的素数幂合计，至多 $N^{o(1)}$。对 $k$ 求和的误差仍为 $O_*(N)$。

交换积分与 $k$ 和。因 $g(k)$ 一致有界，$g(p)=1+O(p^{-2})$，§3 的 Euler 积估计、截断误差和抽取系数均适用于加入 $g(k)$ 的计数，$B_N$ 换成 $B_N^g$ 即可。确切说，大素数局部因子仍为 $1+O_R(p^{-2\Re v})$，禁组上的归一化改动仍小于任意对数负幂。以 $X=N/v$、$t=(\log v)/L$ 作变量，则
\[
 (\log v)\frac X{\log X}\,dv=NL\,\frac{t}{1-t}dt,\qquad
 \lambda=\lambda_0+\log(1-t).
\]
区间内 $m_r=O(L_2)$，故 $\lambda^{m_r}=\lambda_0^{m_r}(1-t)^{u_r}(1+O(1/L_2))$，$m_r/\lambda=u_r+O(1/L_2)$。代入 (D5.5) 的加权版本即得 (D5.15)。求和的 $O_*(N)$ 相对于该范围内最小主项也足够小，因该主项由 Stirling 界至少为 $NL^{-O_{C_0}(1)}$。

与 §5 的差异在于此处固定的短变量为 $k$，所以保留了 $k$ 的整条素因子数限制。左侧已对外层 $q$ 汇总，未得到每个长模数的单独渐近式。

## 8　连续标记新方案的典型层位置【已证，接主稿 (V12)–(V15) 的正权估计】

本节专用 [F2_R5_marker.md §1](F2_R5_marker.md) 的四类连续标记方案，$M=L_2$，固定 $B_*>0$，$w_i=2^{i-1}M^4,\ 2w_i\le\sqrt L$，$r_i=\log(\sqrt L/w_i)$，组数 $s_-$。$E_-$ 的条件是每类 $i\bmod4$ 上所有实际命中组的 $r_i$ 之和均 $<B_*M$。主稿 (V10) 中独立公平命中模型的合格概率记为 $U_-$。定义
\[
 I_0=\int_0^\infty\log(1+e^{-x})\,dx=\frac{\pi^2}{12},
 \qquad c_* =4(\log2)\sqrt{B_*(\log2)/I_0}.
\]
积分值可由展开对数、积分并用交错平方倒数和得到。则
\[
 \log U_-=-s_-\log2
       +4\sqrt{B_* I_0/(\log2)}\,\sqrt M+o(\sqrt M).
 \tag{D5.16}
\]
在主稿 (V1) 的 $U_{E_-}^{\rm abs}$ 正权归一化下，
\[
 \boxed{\displaystyle
 \frac{\Omega(k)-M/2-c_*\sqrt M}{\sqrt{M/2}}
      \ \Longrightarrow\ \mathcal N(0,1).}
 \tag{D5.17}
\]
特别地，若漏掉 $c_*\sqrt M$，在标准差尺度上就会遗漏一个非零的平移。本节只需主稿的无符号分布及上界筛，不需要重新调用其标记张量估计。

**证明。** 在独立公平命中模型下，每一类的实际命中集在满足分数阈值的子集上均匀分布，各类相互独立。按 $r_i$ 从小到大排序，一类内分数除以 $4\log2$ 后是 $h+\delta$，$0\le h<J$，$J\asymp M$，$1/4\le\delta<5/4$。令 $Y=B_*M/(4\log2)$，对固定实参数 $\sigma$ 定义
\[
 Z(\sigma)=\sum_{\substack{S\subseteq\{0,\ldots,J-1\}\\
                \sum_{h\in S}(h+\delta)<Y}}e^{\sigma |S|},
 \qquad I(\sigma)=\int_0^\infty\log(1+e^{\sigma-x})\,dx .
\]
这里 $I(\sigma)$ 是本节的积分函数，与 §4 的大偏差率函数分别使用。紧区间内的 $\sigma$ 一致满足
\[
 \log Z(\sigma)=2\sqrt{Y I(\sigma)}+o(\sqrt M).
 \tag{D5.18}
\]
为证此式，取 $t\asymp Y^{-1/2}$，$F(t,\sigma)=\prod_{h<J}(1+e^{\sigma-t(h+\delta)})$。黎曼和比较得 $\log F(t,\sigma)= I(\sigma)/t+O(1)$。因为 $J\asymp M$，去掉 $h\ge J$ 的尾误差指数小。取 $t=\sqrt{I(\sigma)/Y}$，由 $Z(\sigma)\le e^{tY}F(t,\sigma)$ 得上界。下界改取 $t=\sqrt{I(\sigma)/Y}(1+Y^{-1/8})$，给每个 $h$ 赋独立 Bernoulli 概率 $e^{\sigma-t(h+\delta)}/(1+e^{\sigma-t(h+\delta)})$。此时 $D=\sum_{h\in S}(h+\delta)$ 的期望为 $I(\sigma)/t^2+O(1/t)$，方差 $O(t^{-3})$。两式由同一黎曼和估计给出，均值积分以一次分部积分化为 $I(\sigma)$。Chebyshev 不等式给 $Y-4Y^{7/8}\le D<Y$ 的概率趋于 1。对这部分回乘权重，得到
\[
 Z(\sigma)\ge(1-o(1))F(t,\sigma)e^{t(Y-4Y^{7/8})},
\]
与上界在 $\sqrt M$ 尺度相同。由四个类各取 $\sigma=0$ 并乘 $2^{-s_-}$，得到 (D5.16)。

进一步，$I'(0)=\log2$。用 (D5.18) 分别对 $\sigma$ 为小正、小负固定数时的矩母函数 $Z(\sigma)/Z(0)$ 应用指数 Markov 不等式，得到每类
$|S|/\sqrt Y\to (\log2)/\sqrt{I_0}$，依概率成立。具体地，$\sigma$ 足够小时，
$2(\sqrt{I(\sigma)}-\sqrt{I(0)})=\sigma(\log2)/\sqrt{I_0}+O(\sigma^2)$，
故任一固定偏移的失败概率至多 $e^{-c\sqrt Y}$。合并四类，命中组总数 $R_-$ 满足
\[
 R_-/\sqrt M\ \longrightarrow\
 2\sqrt{B_*\log2/I_0}.
\]

由主稿 (V12)–(V13) 的独立局部模型，$k$ 的每个标记素数命中率为 $(p-1)/(p^2-2)$。各带总命中概率为 $1/2+O_*(1)$，各带素数个数的无条件均值为 $\log2+O_*(1)$，二次矩一致有界。同公平模型的总变差 $O_*(1)$ 在除以 $U_-\ge2^{-s_-}$ 后仍可忽略，故上述组数集中保持成立。给定整个命中集后，命中组内的素因子数仍按组独立，每组均值为 $2\log2+O_*(1)$，方差有界。由 $R_-=O(\sqrt M)$ 与 Chebyshev，全部组内素因子数为 $c_*\sqrt M+o_{\mathbb P}(\sqrt M)$。

带外且至多为 $Z_1=\exp(L/M^6)$ 的素因子数与命中集独立，根据主稿 §4.4 的特征函数计算，中心和方差都是 $M/2+O(\log M)$，标准化后为高斯极限。$>Z_1$ 的部分由该节指数矩界得 $O_{\mathbb P}(\log M)$。主稿 §4.3 已证被略去的两段模数在正总质量中为 $o(1)$。所以这些独立模型的概率和极限都可在原正权下使用。相加得 (D5.17)。

本节描述新方案未标记质量所在的 $\Omega$ 范围。高斯极限只在 $\sqrt M$ 尺度检验分布，不能将其特征函数直接代入随 $M$ 发散的奇偶频率以声称符号节省。
