# F2 附记　近均衡色散在反射式 (27) 中的一个无标记范围

**部分结果，未闭合。** 只用题给 Dirichlet GRH 以及已发表的 Bettin–Chandee 界。本附记中的式 (27)、(5)、(6) 指同目录的 [F2_proof.md](F2_proof.md)。所有命题逐个 $N$ 成立。写 $z\sim Z$ 表示 $Z<z\le 2Z$，$e(x)=\exp(2\pi i x)$，$\bar a$ 在指数内表示相应模数的乘法逆元。

## 1　结果及范围

令 $\gamma>0$ 固定，取
\[
 Q^{36}R^3\ge N^{19+36\gamma},\qquad R\ge N^{1/2},\qquad QR\le N^{1-\gamma}.
 \tag{B1}
\]
第一条在 $Q\ge N^{35/72+\gamma}$ 时自动满足。若允许按 $Q$ 选 $R$，可取任意 $16/33<\alpha<1/2$ 及 $Q=N^\alpha$，再在 $\max(1/2,(19-36\alpha)/3)<\rho<1-\alpha$ 内选 $R=N^\rho$，并取充分小的 $\gamma$。例如 $\gamma=0.001,\ Q=N^{0.496},\ R=N^{0.501}$。有
\[
 \sum_{\substack{q\sim Q\\(q,N)=1}}\sum_{r\sim R}
 \max_{I\subset[1,N/q)}
 \left|\sum_{\substack{k\in I\\r\mid N-qk}}\mu(qk)\right|
 \ll_\gamma N^{1-\gamma/200}.
 \tag{B2}
\]
这里 $I$ 遍历区间，可以由 $q,r$ 共同决定。两重绝对和允许任意联合对偶系数。没有给 $r$ 或 $k$ 加质因子分布条件。

限制 $k$ 为素数时先要减去一项。有
\[
 \sum_{\substack{q\sim Q\\(q,N)=1}}\sum_{r\sim R}
 \max_{I\subset[1,N/q)}
 \left|\sum_{\substack{k\in I\\ k\ \mathrm{prime}}}\mu(qk)
 \left(1_{r\mid N-qk}-
 \frac{1_{(r,Nqk)=1}}{\varphi(r)}\right)\right|
 \ll_\gamma N^{1-\gamma/200}.
 \tag{B3}
\]
此处中心化是对 $r$ 的整除条件而言。它与 Huang–Li 猜想中对 $q$ 的中心化不同。

在 (27) 取 $r=d\ell$，$U=V=N^{1/5}$。由 (B2) 得
\[
 \sum_{\substack{q\sim Q\\(q,N)=1}}\max_{y<N}
 \left|\sum_{\substack{d>U,\ \ell>V,\ d\ell\sim R,\ j\ge1\\
 d\ell j\le y,\ q\mid N-d\ell j}}
 \mu(d)\Lambda(\ell)\mu(N-d\ell j)\right|
 \ll_\gamma N^{1-\gamma/300}.
 \tag{B4}
\]
同一界也适用于在内层要求 $(N-d\ell j)/q$ 为素数的情形。后者需利用 $\mu(d)$ 消去 (B3) 的主项，见第 6 节。这里 $r$ 超过平方根，$q$ 仍在平方根下方。尤其 $Q=R=\sqrt N$ 和 $Q\ge\sqrt N$ 均未由 (B1) 覆盖。

## 2　输入

近均衡色散中以差商消去模数的做法见 [Fouvry–Radziwiłł，式 (34)–(40)](https://arxiv.org/pdf/1812.00562)。下文直接估计二次矩，采用在差变量上作 Fourier 反演的方式处理权，不引用该文的分布定理。

用 [Bettin–Chandee，Theorem 1，式 (1.2)](https://arxiv.org/pdf/1502.00769)。对 $u\sim X,\ v\sim Y,\ B/2<a\le B$ 上任意复权 $\alpha,\beta,\nu$ 和任意非零整数 $D$，有
\[
 \begin{aligned}
 \left|\sum_{a}\sum_{(u,v)=1}\alpha_u\beta_v\nu_a e(Da\bar u/v)\right|
 &\ll_\epsilon \|\alpha\|_2\|\beta\|_2\|\nu\|_2
 \left(1+\frac{|D|B}{XY}\right)^{1/2}
 (BXY)^\epsilon\\
 &\quad{}\times
 \left((BXY)^{7/20}(X+Y)^{1/4}+(BXY)^{3/8}(BX+BY)^{1/8}\right).
 \end{aligned}
 \tag{B5}
\]
原文的区间为 $[M/2,M]$ 等，取 $M=2X$ 并把多出的端点系数设为零即可。文献为 *Advances in Mathematics* **328** (2018), 1234–1262，发表信息已核对[作者目录第 26 项](https://sandrobettin.github.io/publications.html)与 [arXiv 期刊记录](https://arxiv.org/abs/1502.00769)。公式核自公开 PDF，未取得出版社排版全文。特别地，$X,Y\ll Z$ 且 $B\ll Z^{1/2}$ 时括号内两项之和
\[
 \ll B^{7/20}Z^{19/20}+B^{1/2}Z^{7/8}\ll B^{7/20}Z^{19/20}.
\]

还用 (5) 的 GRH 推论。若 $|v|\le N^{11}$，$T$ 为 $N$ 的固定正幂量级，模数及附加互素条件的整数均为 $N^{O(1)}$，则
\[
 \sum_{t\sim T}\mu(t)1_{(t,B)=1}\chi(t)t^{iv}
 \ll_\epsilon N^\epsilon \sqrt T
 \tag{B6}
\]
对所有特征成立。其解析输入为 [He–Huang，引理 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740) 的零点参数为零的情形。将 $\mu(t)$ 换成素数指示函数、且 $\chi$ 非主时同样成立。后一结论只需对 $-L'/L(s-iv,\chi)$ 用 (6) 证明中的去极点估计移线，因特征非主而没有留数。先对 $\Lambda$ 得到任意前缀的界，扣掉 $O(\sqrt T\log^2 N)$ 的高次素数幂，再分部求和。提升特征可加入 $(t,B)=1$，非主特征提升后仍非主。所有 $N^\epsilon$ 损失均可通过起初取更小的指数合并。

## 3　约化和独立截断

令 $\delta=\gamma/100$。先舍去 $qk<N^{1-\delta}$ 的项。每个 $m_0=qk$ 在原始和中至多按 $\tau(m_0)\tau(N-m_0)$ 计，在 (B3) 的中心项至多按 $\tau(m_0)\sum_{r\sim R}1/\varphi(r)$ 计，故总成本 $\ll_\epsilon N^{1-\delta+\epsilon}$。

对 (B2) 写 $b=(r,N)$。由 $r\mid N-qk$ 与 $(q,N)=1$ 得 $b\mid k$。$b>N^\delta$ 时按 $b\mid N,\ b\mid m_0$ 计，再乘上述除数界，成本 $\ll_\epsilon N^{1-\delta+\epsilon}$。展开
\[
 \mu(qk)=\mu(q)\mu(k)\sum_{c\mid(q,k)}\mu(c).
\]
因 $c^2\mid m_0$，$c>N^\delta$ 的总成本也 $\ll_\epsilon N^{1-\delta+\epsilon}$。固定剩余的 $b,c$，写
\[
 r=bs,\quad q=cm,\quad k=bct,\quad N'=N/b,\qquad
 S=R/b,\quad M=Q/c .
\]
此处 $(b,c)=1$，故 $(t,bc)=1$ 时 $\mu(k)=\mu(bc)\mu(t)$，其余项为零。原始条件为
\[
 (s,cN')=1,\qquad c^2mt\equiv N'\pmod s .
 \tag{B7}
\]
若 $(s,c)>1$ 则不可能满足同余。$m$ 原有的互素限制留在外部系数中。

对 (B3)，剩余区间内 $k\ge N^{1-\delta}/(2Q)>2R$ 且 $k>2Q$。当 $k$ 是素数时，原始项必有 $(r,N)=1$，因为 $(r,N)\mid k$。又 $\mu(qk)=-\mu(q)$。故直接取 $b=c=1$，仅保留 $(s,N)=1$，用 $1_{t\ {\rm prime}}$ 为内层权。

将 $t$ 按 $t\sim T$ 分段，非空块满足
\[
 \frac{N^{1-\delta}}{4Qbc}\le T\le\frac{N}{Qbc},\quad
 MT\le\frac{N}{bc^2},\quad
 \frac{N'}{c^2 MT}\le 4N^\delta,\quad
 \frac ST\ll N^{-\gamma+2\delta},\quad
 \frac{T^{19/20}}{M^{17/20}S^{3/20}}\le N^{-36\gamma/20}.
 \tag{B8}
\]
最后一项的二十次方至多 $N^{19}/(Q^{36}R^3 b^{16}c^2)$。此外 $S\ll MT$。把每个区间拆成两个前缀，非空前缀的上端换成半整数 $x_{m,s}$。用 $\sigma=1/\log N$、高度 $N^{10}$ 的截断 Perron 积分表示 $1_{t<x_{m,s}}$。核误差逐项 $O(N^{-9})$，因为上端离任意整数至少 $1/2$，变量皆 $\ll N$。总误差可忽略，积分绝对权 $O(\log N)$。每一频率 $v$，$x_{m,s}^{\sigma+iv}$ 可吸入有界的联合外部权，剩下的 $t^{-\sigma-iv}$ 进入内层。记
\[
 \beta_t=
 \begin{cases}
 \mu(t)1_{(t,bc)=1}t^{-\sigma-iv}, &\text{(B2)},\\
 1_{t\ {\rm prime}}t^{-\sigma-iv}, &\text{(B3)} .
 \end{cases}
\]
两种权都支撑在平方自由数上，且 $|\beta_t|\le1$。实部平滑因子不影响 (B6)。

## 4　Cauchy 与 Poisson 求和

令 $\omega=0$ 对应 (B2)，$\omega=1$ 对应 (B3)。定义
\[
 C_s=\sum_{t\sim T,(t,s)=1}\beta_t,\qquad
 F_s(m)=\sum_{t\sim T}\beta_t 1_{c^2mt\equiv N'\ (s)}
       -\omega\,1_{(m,s)=1}C_s/\varphi(s).
\]
取固定非负光滑函数 $\psi$，在 $[1,2]$ 上等于 1，支撑于 $(1/2,3)$。由 Cauchy，只需控制
\[
 \sum_{m\sim M}\sum_{\substack{s\sim S\\(s,cN')=1}}|F_s(m)|
 \ll (MS\,\mathcal V)^{1/2},\quad
 \mathcal V=\sum_{(s,cN')=1}\psi(s/S)\sum_m\psi(m/M)|F_s(m)|^2 .
 \tag{B9}
\]
这一步撤去了 $m$ 的全部外部限制，仍保留 $s$ 与 $cN'$ 的互素条件。

把 $m$ 按模 $s$ 的类作 Poisson 求和，约定 $\widehat\psi(y)=\int_{\mathbb R}\psi(x)e(-xy)\,dx$。每个类 $m\equiv a$ 的频率 $h$ 权是 $(M/s)\widehat\psi(hM/s)e(ha/s)$。零频项由乘法特征正交写为
\[
 M\widehat\psi(0)\!
 \sum_{(s,cN')=1}\frac{\psi(s/S)}{s\varphi(s)}
 \sum_{\substack{\chi\bmod s\\ \omega=0\ {\rm 或}\ \chi\ne\chi_0}}
 \left|\sum_{t\sim T}\beta_t\chi(t)\right|^2
 \ll_\epsilon MTN^\epsilon
 \tag{B10}
\]
（在 $\omega=1$ 时仅取非主）。这是 (B6) 的直接应用。

先处理原始项乘原始项的非零频。对角 $t_1=t_2$ 可用所有频率的实际计数加上零频的绝对值控制。当 $c^2mt\ne N'$，每个 $m,t$ 对应的 $s$ 至多 $\tau(|N'-c^2mt|)\ll_\epsilon N^\epsilon$ 个。当 $c^2mt=N'$，虽每对可对应 $O(S)$ 个 $s$，但这样的 $m,t$ 只有 $O_\epsilon(N^\epsilon)$ 对。这一情形在舍去外部权后必须计入。零频对角为 $O(MT)$，所以非零频对角总计 $\ll_\epsilon(MT+S)N^\epsilon$。

以下只需 $0<|h|\le H=N^\delta S/M$，因 $\widehat\psi$ 快速衰减，更高频率的和可取为 $O_\gamma(N^{-10})$。若 $H<1$ 则没有这些项。按符号和 $B/2<|h|\le B\le 2H$ 分段。注意 (B1) 强制 $N^{16/33}\le Q\le N^{1/2-\gamma}$ 和 $\gamma<0.01$，所以 $B\ll N^{2\delta}N/Q^2\ll N^{0.04}$，而 $T\gg N^{1/2-3\delta}$，可用 $B\ll\sqrt T$。

## 5　非对角逆分数

由共轭对称性只算 $t_1>t_2$。两个同余同时成立等价于 $s\mid t_1-t_2$ 及一个 $m$ 的类，且 $(t_1t_2,s)=1$。令
\[
 g=(t_1,t_2),\quad t_1=gx,\quad t_2=gy,\quad
 x-y=ws,\quad G=c^2g .
\]
有 $1\le g\ll T/S,\ 1\le w\ll T/(gS)$。由平方自由支撑及 $(t_i,c)=1$，有 $(xy,G)=1$ 和 $(x,y)=1$。反之 $s=(x-y)/w$ 为正整数且 $(s,G N')=1$ 时，$(xy,s)=1$ 由 $(x,y)=1$ 自动成立。

**相位。** 写 $Gmx=N'+s n$。由 $ws=x-y$ 得 $n\equiv N'w\bar y\pmod x$。更精确地，以模 $Gx$ 的逆元写
\[
 n\equiv N'w\bar y+x j_0 \pmod{Gx},\qquad
 j_0\equiv-N'\bar s\bar y\pmod G.
\]
确实，代入 $N'+sn$ 模 $Gx$ 得 $x(N'\bar y+s j_0)$。因此
\[
 e(hm/s)=
 e\!\left(\frac{hN'}{Gxs}\right)
 e\!\left(\frac{hN'w\bar y}{Gx}\right)
 e\!\left(-\frac{hN'\bar s\bar y}{G}\right).
 \tag{B11}
\]
$G=1$ 时最后因子取 1。这里的 $s$ 已由差商给定。

**离散分离。** 固定 $g,w$ 与 $h$ 的符号和倍区间。记 $h_0\equiv h\bmod G$。把 (B11) 最后的因子连同 $(s,G)=1$ 对 $s$ 作有限 Fourier 展开，得
\[
 \sum_{a\bmod G}U_{a,h_0}(y)e(as/G),\qquad
 U_{a,h_0}(y)=\frac1G\sum_{\substack{v\bmod G\\(v,G)=1}}
 e\left(\frac{-h_0N'\bar v\bar y-av}{G}\right).
\]
$G=1$ 时此式解作常数 1。对每个 $(y,G)=1$，Parseval 给
$\sum_a|U_{a,h_0}(y)|^2=\varphi(G)/G\le1$。用 $\sum_{l\mid N',\ l\mid s}\mu(l)$ 展开 $(s,N')=1$，费用 $N^\epsilon$。条件 $s$ 是整数且 $l\mid s$ 等价于 $x-y\equiv0\bmod wl$，用加性正交展开，平均权的绝对和为 1。$e(as/G)=e(a(x-y)/(wG))$ 也已分开成两个单变量相位。

**连续分离。** 设 $h=\eta |h|$，$\eta=\pm1$。令 $u=gx/T$，$z=(x-y)/(wS)$，$v=|h|/B$，取 $\phi$ 为支撑于 $(1/4,3)$、在 $[1/2,2]$ 上等于 1 的固定光滑函数。除去 $M/S$，平滑部分是
\[
 \phi(u)\phi(v)\frac{\psi(z)}z\,
 \widehat\psi\!\left(\frac{\eta BvM}{Sz}\right)
 e\!\left(\frac{\eta BvN'}{c^2 TS\,u z}\right).
 \tag{B12}
\]
按 (B8)，$BN'/(c^2TS)\le 8N^{2\delta}$。由 Schwartz 衰减，$\widehat\psi$ 因子在上述支撑上的任意固定阶导数一致有界。因此总阶至多 4 的偏导为 $O(N^{8\delta})$，三元 Fourier 变换的 $L^1$ 范数也为 $O(N^{8\delta})$（用两次 $1-\Delta$）。反演后 $u,z,v$ 均为 $x,y,|h|$ 的线性函数，故只产生三个单变量相位。这个处理在 $w$ 很小时也成立。

**应用 (B5)。** 剩余逆分数的变量为 $y\sim T/g$、$Gx\sim GT/g=c^2T$ 和 $|h|\in(B/2,B]$，分母权仅在 $G$ 的倍数上有支撑，互素恰为 $(y,Gx)=1$。非零整数 $D=\eta N'w$ 满足
\[
 \frac{BN'w}{(T/g)(GT/g)}
 \ll N^\delta\frac{N'}{c^2 MT}\ll N^{2\delta}.
\]
分母权的二次范数至多 $O(\sqrt{T/g})$。将 $y$ 权记为 $\alpha^{a,h_0}$，其绝对值至多 $|U_{a,h_0}(y)|$。记 $|h|$ 权为 $\nu^{h_0}$，其绝对值至多 $1_{h\equiv h_0\bmod G}$。对每个 $h_0$ 先用 Parseval 和 Cauchy，再对 $h_0$ 用 Cauchy，得
\[
 \sum_{h_0\bmod G}\|\nu^{h_0}\|_2
 \sum_{a\bmod G}\|\alpha^{a,h_0}\|_2
 \ll \sqrt{GB}\sqrt{GT/g}.
\]
因而模 $G$ 的分组只损一个 $G$。每个固定 $g,w,B$ 和符号的费用，计入 (B12)，为
\[
 \ll_\epsilon \frac MS N^{9\delta+\epsilon}
 G\,\frac Tg B^{17/20}(c^2T)^{19/20}
 \ll_\epsilon \frac MS N^{13\delta+\epsilon} B^{17/20}T^{39/20}.
\]
再用 $\sum_{g\ll T/S}T/(gS)\ll (T/S)\log N$ 及 $\sum_B B^{17/20}\ll H^{17/20}$，原始非对角非零频总计
\[
 \ll_\epsilon N^{14\delta+\epsilon} \frac{T^{59/20}}S
 \left(\frac MS\right)^{3/20}.
 \tag{B13}
\]
若对 $h$ 逐个用 (B5) 的单频特例，只要先固定 $s\bmod G$ 就可分离 (B11) 最后一项。此时去掉 (B13) 的 $(M/S)^{3/20}$ 因子，得到较窄但也非空的 $Q\ge N^{19/39+\gamma}$ 范围。

**素数版交叉项。** 只有 $\omega=1$ 时出现，故 $b=c=1$。原始项与中心项的乘积中的非零频，除去共轭，形如
\[
 \sum_{0<|h|\le H}\sum_{(s,N)=1}\psi(s/S)\frac Ms\widehat\psi(hM/s)
 \frac{\overline{C_s}}{\varphi(s)}
 \sum_{\substack{t\sim T\\(t,s)=1}}\beta_t e(hN\bar t/s).
\]
分若干倍区间后直接用 (B5)，$|C_s|/\varphi(s)\ll_\epsilon N^\epsilon T/S$，$BN/(ST)\ll N^{2\delta}$。此处只需将 $\psi(z)\widehat\psi(\eta Bv M/(Sz))/z$ 对 $z=s/S,v=|h|/B$ 作上述连续分离，补上 $\phi(v)$ 后 Fourier 范数一致有界。合计每个倍区间为
$O_\epsilon((M/S)(T/S)\sqrt{ST}\, B^{17/20}T^{19/20}N^{\delta+\epsilon})$。对倍区间求和后相对 $MT^2/S$ 的比例至多
\[
 O_\epsilon\!\left(N^{2\delta+\epsilon}\sqrt{S/T}\,
 \frac{T^{19/20}}{M^{17/20}S^{3/20}}\right).
\]
中心乘中心的非零频只需 $\sum_{(m,s)=1}\psi(m/M)=M\widehat\psi(0)\varphi(s)/s+O(\tau(s))$，由容斥和积分比较即得，故总成本 $\ll_\epsilon N^\epsilon T^2/S$。

综上，(B10)、对角及 (B13) 给两种情形共同的界
\[
 \mathcal V\ll_\epsilon \frac{MT^2}{S} N^\epsilon
 \left(\frac ST+N^{14\delta}\frac{T^{19/20}}{M^{17/20}S^{3/20}}+\frac1M\right)
 \ll_\gamma \frac{MT^2}S N^{-3\gamma/4}.
\]
最后一步取足够小的 $\epsilon$ 并用 (B8)。由 (B9) 每块至多 $O_\gamma(MT N^{-3\gamma/8})$。Perron 的积分和分块只损对数，$\sum_{b\mid N,c\ge1} N/(bc^2)\ll_\epsilon N^{1+\epsilon}$。加回第 3 节的两个尾部并缩小 $\epsilon$，得 (B2)、(B3)。

## 6　回到 (27)，检验素数版中心

记
\[
 B_r=\sum_{\substack{d\ell=r\\ d>U,\ \ell>V}}\mu(d)\Lambda(\ell).
\]
有 $|B_r|\le\sum_{\ell\mid r}\Lambda(\ell)=\log r$。对每个 $q$，给定 $y$ 后条件是 $(N-y)/q\le k<N/q$ 和 $r\mid N-qk$，此时 $j=(N-qk)/r$ 被唯一确定。由 (B2) 立即得到 (B4)。

仅取素数 $k$ 时 (B3) 除误差外还给出内层中心 $\sum_{r\sim R,(r,Nqk)=1} B_r/\varphi(r)$。在 (B4) 中 $y$ 随 $q$ 而定，对同一 $q$ 的各个 $r$ 相同，故可先合并这个中心。对任意 $A\le N^3$，有
\[
 \sum_{\substack{r\sim R\\(r,A)=1}}\frac{B_r}{\varphi(r)}
 \ll_\epsilon N^\epsilon U^{-1/2}.
 \tag{B14}
\]
确实，对 $\ell=p^j$ 固定，$1/\varphi(d\ell)$ 等于 $1/(\varphi(d)\varphi(\ell))$ 乘 $1-p^{-1}1_{p\mid d}$。后一个因子可写成常数与 $1_{(d,p)=1}$ 的线性组合。对 $d\sim R/\ell,\ d>U$ 用
\[
 \sum_{d\in I,(d,B)=1}\frac{\mu(d)}{\varphi(d)}
 \ll_\epsilon N^\epsilon D^{-1/2}\qquad
 (I\subset[D,2D],\ B\le N^5,\ 1\le D\le N).
\]
这一界由 (B6) 后分部求和与卷积给出。具体地，$\mu(d)d/\varphi(d)$ 限于 $(d,B)=1$ 后是 $\mu(d)1_{(d,B)=1}$ 与乘法函数 $h$ 的卷积，$h(p^j)=-1/(p-1)$ 对 $p\nmid B,\ j\ge1$，其余正次幂处为零，故 $\sum |h(n)|/\sqrt n\ll1$。非空块 $R/\ell>U/2$，再用 $\sum_{\ell\le N}\Lambda(\ell)/\varphi(\ell)\ll_\epsilon N^\epsilon$ 即得 (B14)。取 $A=Nqk$，共至多 $O(N)$ 对 $q,k$，中心累计 $\ll_\epsilon N^{9/10+\epsilon}$，完成素数版 (B4) 的证明。

## 7　边界

本证明依赖于 (27) 中 $j$ 无权，才能把它精确替换成一个整除条件。若 $j$ 另带任意完全积性权，(B7) 不再表示原和。另一个关键是 $t$ 的平方自由性，用于 (B11) 的模 $G$ 逆元。两者都是实际取值条件。

这里 $\mathcal V$ 的对角占目标尺度的比例为 $S/T$。当 $QR\asymp N$ 时该比值通常不小，估计失去节省。事实上若 $QR>N$，每个 $q,r$ 对至多出现一个 $k$，对 $r$ 先取绝对值会抹去跨模数的抵消。故 (B2) 这种加强式不提供 (27) 在 $Q\ge\sqrt N,\ R\ge\sqrt N$ 的所需估计，且不能代替 (27) 的全范围结论。
