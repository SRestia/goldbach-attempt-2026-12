# F1 第二轮　所有 Type II 单块的估计

本稿在 [F1_mirror.md](./F1_mirror.md) 命题 D 基础上，把原题逐模数取最大截断的 Type II 单块估计扩展到所有三因子比例。尤其补 $d,\ell,j$ 同为立方根量级时逐个模数用 Weil 界没有余量的情形。这里额外用 [F1_spectral.md](./F1_spectral.md) 的固定层谱大筛 (S3)。所有结论受这些新推导的有效性约束，只用题准 Dirichlet GRH，仍缺全体范围所需的任意对数节省。

## 1　结果

逐个充分大的偶数 $N$，记 $L=\log N$，$x\sim X$ 取 $X\le x<2X$。固定 $\delta>0$，设
\[
 N^{.456}\le Q\le N^{.510},\qquad d,\ell>N^\delta.
\]
原始和为
\[
 \mathcal V=
 \sum_{\substack{q\sim Q\\(q,N)=1}}\max_{y<N}
 \left|\sum_{\substack{d\ell j+qk=N\\d\ell j\le y}}
        \mu(d)\Lambda(\ell)\mu(qk)\right|.
\]
允许任意固定的 $d,\ell,j,d\ell,\ell j$ 区间约束，及 $q$ 的任意子集。下述对数精度均对任意固定 $\epsilon>0$ 成立。

1. 同时固定 $d\sim D,\ell\sim T,j\sim J$，则
\[
 \boxed{\mathcal V\ll_{\epsilon,\delta} N L^{-1+\epsilon}.}
 \tag{X1}
\]
若还知 $J\ge N^{\delta'}$，$\delta'>0$ 固定，则
\[
 \boxed{\mathcal V\ll_{\epsilon,\delta,\delta'} N L^{-3/2+\epsilon}.}
 \tag{X2}
\]
因而 (X2) 即使再乘 $\log q$，**单块**也达到 $o(N)$。
2. 只固定 $d\sim D$ 或只固定 $\ell\sim T$，另外两因子遍历全部允许值，均有 $O_{\epsilon,\delta}(NL^{-1/2+\epsilon})$。只固定 $d\ell\sim H$ 且 $H\le N^{1-\delta'}$，也有此界（常数另依赖 $\delta'$）。涵盖 $d\ell>N^{.515}$ 中每个这样的二进区间。
3. 若只固定 $d\sim D$ 或 $\ell\sim T$，且 $j\le\exp(L^a)$，$0\le a\le1$ 固定，界可写成 $O(NL^{-1+\max(0,a-1/2)+\epsilon})$。在 $j=1$ 或 $j\le\exp(\sqrt L)$ 的真正平方根平衡块，给出 $O(NL^{-1+\epsilon})$，尚未在这些短 $j$ 块中得到乘 $\log q$ 后的 $o(N)$。

第 1 项的 $d,\ell$ 允许限于任意给定的二进子区间，隐常数不依赖区间端点。没有对每个三元组 $(d,\ell,j)$ 取独立相位的自由。

## 2　统一去除与大因子情形

记 $W,\theta,\kappa,\gamma$ 如 F1_moments.md，取 $\gamma>1/2-\eta$，$\eta>0$ 为任意充分小的固定常数。$(q,N)=1$。由 F1_mirror.md 命题 D，取充分大的固定 $K_0$ 后，除了任意次对数小量，只须估计
\[
 W(k),W(d),W(j)<K_0.
 \tag{X3}
\]
这一步保留原权和独立截点。下文只对 (X3) 放宽并取正上界。可先去掉 $d\ell j<N/L^{B_0}$，任取目标对数精度后选择固定大 $B_0$，由固定次约数矩可行。还可去掉 $\ell$ 为高次素数幂或底数整除 $N$ 的情形，因这一组 $\ell>N^\delta$ 的倒数和为 $O(N^{-\delta/2+o(1)})$。故余下 $\ell$ 为不整除 $N$ 的素数。各变量的二进尺度只须满足
\[
 N/(8L^{B_0})\le DTJ\le N.
 \tag{X4}
\]

一段 $u\sim U$ 上 $W(u)<K_0$ 的调和和记为 $b(U)$。若 $U\ge N^{\delta_1}$，$\delta_1>0$ 固定，则 $b(U)\ll L^{-\gamma+o(1)}$。这是因允许至多 $K_0-1$ 个例外带，组合数 $L^{o(1)}$，其余禁用素数的倒数和为 $(\gamma+o(1))\log L$。用 $C_1\log L$ 量级偶阶 Bonferroni，筛因子和项数均 $N^{o(1)}$。对所有 $U$ 平凡 $b(U)\ll1$。

**若 $D>N^{.37}$**，则 $TJ\le N^{.63}$。逐个固定 $\ell j$ 用 F1_mirror.md (M6) 的 $d,k$ 双筛。给定上述三段，主项
\[
 \ll N L^{-2\gamma+o(1)} b(J),
 \tag{X5}
\]
因为 $\sum_{\ell\sim T}\Lambda(\ell)/\ell\ll1$。计数误差依该稿第 7.1 节至多 $N^{o(1)}(Q+N/Q+(TJ)^{3/2})$，有固定幂省。

**若 $T>N^{.37}$**，则 $DJ\le N^{.63}$。逐个固定 $d,j$，如 (M5)–(M6) 把 $H$ 改成 $dj$，这次筛 $k$ 的禁用带以及 $\ell=(N-qk)/H$ 的全部小素数 $p\le Z=\exp(L^{1-\eta})$。可删去 $p\mid HN$ 的筛素数，损失 $O(\log\log L+1)$ 的素数倒数和。若 $g=(H,N)$，$k=gx,\ r=H/g$，先放宽到 $q\sim Q,\ x\le N/(gQ)$，$qx\equiv N/g\bmod r$，再做交错容斥。这里 $\ell$ 在扩大集上是任意整数，上界筛排除了 $\ell$ 被上述小素数整除的情形。对 $x$、$\ell$ 两类事件的局部概率仍是 $1/p$、$(p-1)/p^2$，二者不能同时发生。Bonferroni 的阶数仍为 $O(\log L)$，因 $Z^{O(\log L)}=N^{o(1)}$，计数误差同上把 $TJ$ 改成 $DJ$ 即可。主项乘素数权上界 $L$，再对 $d,j$ 的 (X3) 条件求和，代价
\[
 \ll N L\cdot L^{-\gamma-1+\eta+o(1)} b(D)b(J)
 \ll N L^{-2\gamma+\eta+o(1)}b(J).
 \tag{X6}
\]
这两种情形在 $\eta$ 足够小时都给 (X1) 和 (X2)。

## 3　两个带权因子的尺度均至多 0.37

现在 $D,T\le N^{.37}$，由 (X4)，$J\gg N^{.26}L^{-B_0}$。固定 $d$，令 $g=(d,N),\ h=d/g,\ X=N/g$。可先删去 $g>N^{.001}$，因为 $g\mid n$ 且 $g\mid N$，这些 $n$ 至多 $N^{.999+o(1)}$ 个，重数为 $N^{o(1)}$。余下 $(h,X)=1$，由 $(q,N)=1$ 有 $g\mid k$，写 $k=gx$。方程变为
\[
 qx+h\ell j=X,\qquad 1\le x\le B=N/(gQ),\qquad W(x)=W(k).
\]
对 $x,j$ 各选至多 $K_0-1$ 个例外带，其余禁用。对 $\ell$ 禁止 $p\le Z$。这三类筛素数中都删去 $p\mid Nd$，至多损 $O(\log\log L+1)$ 的素数倒数和。对 $\ell$ 先用 $L$ 代替 $\log\ell$。与前两种情形不同，这里必须在 $\ell$ 上留出完整的模数平均。

用三个固定非负光滑函数 $f_1,f_2,f_3$，分别在 $[1,2],[0,1],[1,2]$ 上至少为 1，支撑于 $[1/2,3],[-1,2],[1/2,3]$。以权 $f_1(q/Q)f_2(x/B)f_3(\ell/T)$ 放宽基础集。允许 $j=(X-qx)/(h\ell)$ 是任意整数，保留 $(q,h\ell)=1$，因为原 $(q,N)=1$ 时方程迫使这一点。不再要求 $(\ell,N)=1$。筛选交集记作
\[
 u\mid \ell,\quad z\mid j,\quad v\mid x .
\]
$u,z,v$ 各平方自由，均由对应禁用素数相乘，$(uzv,Nd)=1$。若 $(v,uz)>1$ 则无解，$u,z$ 可有公共素数。令 $x=v y,\ H=hz\ell$，须有 $(v,H)=1$，交集恰为
\[
 u\mid\ell,\qquad (v,\ell)=1,\qquad
 q\in(\mathbb Z/H\mathbb Z)^*,\qquad qy\equiv X\bar v\bmod H.
 \tag{X7}
\]
模 $z$ 的单位条件由 $p\mid z$ 时 $p\nmid X$ 给出。即使 $X$ 与 $\ell$ 不互素，这个表示仍有效。所有阶数截在充分大的常数倍 $\log L$，所以 $u,z,v$ 自身、组合总数均为 $N^{o(1)}$。

### 3.1　零频的局部计算

在 (X7) 的 $q,y$ 上用 Poisson，交集的光滑计数为
\[
 \sum_{\substack{u\mid\ell\\(v,\ell)=1}}
 f_3(\ell/T)\frac{QB}{vH^2}
 \sum_{m,n\in\mathbb Z}
 \widehat f_2(mB/(vH))\widehat f_1(nQ/H)
 S(Xm\bar v,n;H).
 \tag{X8}
\]
此处外和遍历全部正整数 $\ell$，不再是素数和。Fourier 取负指数的变换，$S$ 记号见 (S3)。

双零频给常数乘
\[
 \frac{N}{d}\frac1{zv}
 \sum_{\substack{u\mid\ell\\(v,\ell)=1}}
 \frac{f_3(\ell/T)}{\ell}\,\frac{\varphi(hz\ell)}{hz\ell}.
 \tag{X9}
\]
将 $\varphi(hz\ell)/(hz\ell)$ 写为
$\frac{\varphi(hz)}{hz}\sum_{b\mid\ell,(b,hz)=1}\mu(b)/b$，
再将 $(v,\ell)=1$ 展开。对 $l\mid v$，模 $[u,l,b]$ 的光滑调和和为
$\int f_3(t)dt/t$ 除以 $[u,l,b]$ 加 $O(1/T)$；这在模数超过 $3T$ 时也成立。先对 $b\le3T$ 求和再延伸主项，代价 $\ll N^{o(1)}/T$，因 $1/[u,l,b]\le1/b$。故 (X9) 误差 $\ll N^{1+o(1)}/(dT)$，合计是幂省。

未筛时密度含 $\varphi(h)/h\prod_{p\nmid h}(1-1/p^2)$。对 $p\nmid Nd$，相对此密度，$p\mid\ell,\ p\mid j,\ p\mid x$ 的单事件主项概率各为 $1/(p+1)$。例如 $p\mid j$ 时模数多 $p$，插入 $(1-1/p)/p$ 并去掉原平均因子 $1-1/p^2$。$p\mid x$ 时抽出 $1/p$ 并要求 $p\nmid\ell$，同样得到 $1/(p+1)$。$p\mid\ell$ 与 $p\mid j$ 同时发生的概率为 $1/[p(p+1)]$，$p\mid x$ 与任一另一个事件的交集为空。不同素数上的主项相乘，给出真正的局部概率模型。将同一素数的坏事件先合并后再按不同素数用偶阶 Bonferroni，主项乘子
\[
 \ll L^{-2\gamma-1+\eta+o(1)}.
\]
这里 $p$ 处多个事件的交集修正总计 $O(\sum p^{-2})$，截断余项可取 $O(L^{-10})$。乘 $\ell$ 权 $L$，再对满足 (X3) 的 $d$ 求和，合计 $\ll N L^{-3\gamma+\eta+o(1)}$。

### 3.2　单零频与双非零频

令 $H_0=hzT$。对任意固定小 $\lambda>0$，由 Schwartz 衰减将 (X8) 截在
\[
 |m|\ll N^\lambda v H_0/B,\qquad |n|\ll N^\lambda H_0/Q
\]
之外的误差可取 $O(N^{-100})$。当 $m=0,n\ne0$ 时 Ramanujan 和模长 $\le(n,H)$；当 $m\ne0,n=0$ 时模长 $\le(X,H)(m,H)$。用 $\sum_{1\le i\le V}(i,H)\le V\tau(H)$，以及 $(X,H)=(X,\ell)$、$\sum_{\ell\asymp T}(X,\ell)\ll T\tau(X)$，得到两种单零频按 $d,\ell$ 合计
\[
 \ll N^{\lambda+o(1)}\sum_{d\sim D}\frac{B+Q}{h}
 \ll N^{\lambda+o(1)}(N/Q+Q).
\]
末步用 $\sum_{d\sim D}(d,N)/d\ll\tau(N)$。

双非零频，须先处理 (X8) 中依赖模数的 $\bar v$。当 $(v,H)=1$，CRT 给
\[
 S(Xm\bar v,n;H)=
 \frac{S(Xm,n v;H v)}{c_v(Xm)},\qquad
 c_v(b)=\sum_{x\bmod v}^{*}e_v(bx).
 \tag{X10}
\]
$v$ 平方自由，故 $c_v(b)=\prod_{p\mid v}(p1_{p\mid b}-1)$ 从不为零，且其倒数模长至多 1。只有在替换为右侧之后，才把 $(v,\ell)=1$ 用容斥 $\sum_{e\mid v,\ e\mid\ell}\mu(e)$ 展开。替换后的表达式对非互素的 $\ell$ 也有定义，加入的各项相消。因 $(u,v)=1$，固定 $e\mid v$，令
\[
 c=H v,\quad A=h z v u e,\quad C=H_0 v .
\]
$u\mid\ell,\ e\mid\ell$ 精确对应 $A\mid c$，且 $(A,X)=1$，$C\ll A\sqrt X$。无须假定 $c/A$ 与 $X$ 互素。

分 $|m|\sim M, |n|\sim R$ 和各符号。对 F1_spectral.md (S3) 的两向量用指标 $|m|,v|n|$，长度尺度为 $M,vR$，实际二范数积仅 $\ll\sqrt{MR}$。由于 $T\le N^{.37}$，$B=N/(gQ)\ge N^{.489}$，$Q\ge N^{.456}$，有
\[
 M\ll A,\qquad vR\ll A,\qquad
 \frac{\sqrt{X M vR}}C\ll N^\lambda,
\]
最后一式用 $QB=X$。在 (X8) 提出 $QB/(vH_0^2)$，余下权只涉及 $c/C$、$|m|/M$ 和 $|n|/R$。可先在两个频率比上乘固定光滑截断，再作 Fourier 展开，各阶归一化偏导数一致有界，因 $x^j\widehat f_i^{(j)}(x)$ 有界且 $c/C$ 离 0 有界。展开后每项的 $c/C$ 试函数也有任意阶导数界，系数按 Fourier 频率快速衰减。故可对各项用 (S3)，总代价仅 $N^{o(1)}$。若改变 $m$ 的符号则同时变号两指标。

于是固定 $d,u,z,v,e$ 的贡献
\[
 \ll N^{\lambda+o(1)}
       \frac{X}{vH_0^2}\ C X^{7/64}\sqrt{MR}
 \ll N^{2\lambda+o(1)} X^{1/2+7/64}.
\]
这里 $\sqrt{MR}\ll N^\lambda H_0 \sqrt{v/X}$ 且 $v=N^{o(1)}$。对 $D\le N^{.37}$ 个尺度内的 $d$ 求和，指数至多 $.37+.5+7/64+2\lambda=.979375+2\lambda$，取 $\lambda=.001$ 有固定幂省。所有筛选组合、例外带选择及二进分组仅多 $N^{o(1)}$。至此第 3 节得 $O(NL^{-3\gamma+\eta+o(1)})$。这一估计从谱大筛获得，直接逐个 $H$ 用 Weil 界在 $D,T,J$ 都在 $N^{1/3}$ 量级时达不到同样的幂省。

## 4　合并尺度及余下缺口

由 (X5)、(X6) 及第 3 节，(X1)、(X2) 成立。欲只固定 $D$ 或 $T$，先枚举 $J$，由 (X4) 另一未定尺度只取 $O(\log L)$ 个二进区间。第 3 节的情形必有 $J\gg N^{.26}L^{-B_0}$，即便付出 $O(L\log L)$ 也仍有 $NL^{-1/2+\epsilon}$。当 $a<1$ 时，第 3 节的 $J\gg N^{.26}L^{-B_0}$ 与 $j\le\exp(L^a)$ 最终不相容。其余用 (X5)、(X6) 原样求和 $b(J)$。当 $j\le\exp(L^a)$，由 F1_mirror.md (M7) 后的调和和界，
\[
 \sum_J b(J)\ll L^{a-\gamma_a+o(1)},\qquad
 \gamma_a=(\min(a,\theta)-\kappa)_+\frac{\log c}{\log(8c)}.
\]
这里上端放大常数 2 无妨。各带参数可选使 $\gamma_a\ge\min(a,1/2)-2\eta$，故得第 1 节第 2、3 项。若固定 $d\ell\sim H\le N^{1-\delta'}$，则 (X4) 使 $J\ge N^{\delta'/2}$ 对充分大的 $N$ 成立，$D,T,J$ 总共有 $O(L\log L)$ 组，直接用 (X2) 即可。

这没有给全部 $H$ 同时相加后的任意对数精度，也未把 $H\asymp N$、$j=1$、$D,T$ 均未指定的情形证明到单块 $o(N)$。真正 $D,T,Q\asymp\sqrt N$ 时的缺口仍是 $N L^{-1+\epsilon}$ 与所需任意次对数节省之间的差距。对不加额外区间的全部 Vaughan 余项，另有 F1_frontier.md (R1) 的整体单尺度结论。

## 5　对 $h>N^{.515}$ 的进一步合并

设 $r<192/359$ 固定，$N^{.515}<d\ell\le N^r$，其他变量和任意区间条件如第 1 节。使用 [F1_trispectral.md](./F1_trispectral.md) §8 的 (B1) 扩展，则
\[
 \boxed{\mathcal V\ll_{\delta,r,\epsilon}N L^{-2+\epsilon}
           \quad\text{只固定 }d\sim D,\ \ell\sim T.}             \tag{X11}
\]
这里 $j$ 可取全范围。如果只固定 $d,\ell,d\ell$ 三个量中的一个的二进尺度，则 $\mathcal V\ll N L^{-1+\epsilon}$。若下游 [F1_adaptive.md](./F1_adaptive.md) 的自适应推导通过复核，$r$ 可同样取任何固定的 $r<377/704$。仅用 [F1_trilinear.md](./F1_trilinear.md) 的初等放大，则可取 $r<14/27$，无须 (J2)。这些上限的改变均只影响去掉下述 $J_*(k)=1$ 的步骤。

**证明。** 选小量 $\eta>0$ 使 $10\eta<\epsilon$，条件 $J_*(k)=1$ 表示 $k$ 有素因子位于 $[\exp(L^\eta),\exp(L^{1-\eta})]$，与 $j$ 的尺度 $J$ 无关。与 (B1) 一样，取 $h=d\ell$，合并系数的绝对值至多 $\sum_{\ell\mid h}\Lambda(\ell)=\log h$。故 $J_*(k)=1$ 有任意次对数节省。若另有对 $j$、$\ell j$ 的区间限制，这一步须保留 $j$ 的自由性，处理如下。

将 $h,d$ 分成公比 $1+L^{-B}$ 的几何小段，$B$ 为可任取的大常数。分别用本小段左端 $h_0,d_0$ 代替 $j=n/h,\ \ell j=n/d$ 的分母，把新增区间换成 $n$ 的固定区间。每对小段上仍可取相应 $h$ 权并调用 (B1)，多项对数损失由预选精度吸收。对 $n/h$ 的一个正端点 $z$，有差异时 $j$ 距 $z$ 至多 $2z L^{-B}$，并有 $z\ll N/h$。故在**全部小段合计**，可能出现差异的 $n$ 个数至多
\[
  \ll\sum_{h\le N^r}(1+NL^{-B}/h)
  \ll N^r+N L^{1-B}.
\]
对 $n/d$ 的端点逐 $d$ 数 $\ell j$ 也一样。固定次约数矩和 Cauchy 足够，零或无穷端点无需近似。这样并未把一个随 $h$ 变化的任意相位带入 (B1)。

现在保留 $J_*(k)=0$。按 F1_mirror.md 命题 D 的证明，用 (M3) 去掉 $W(d)\ge K_0$ 和 $W(d)<K_0,\ W(j)\ge K_0$，仍有任意对数节省。这里第一列改为 $\mu(k)1_{J_*(k)=0}$ 加原小模条件与虚幂。(M1)–(M2) 由该稿 §1.1 逐字取禁用素数集为上述整段，Rankin 参数改成 $L^{-1+\eta}$，尾部衰减变为 $\exp(-c_\delta L^\eta)$，对固定对数幂仍充分。因 $Q\ge N^{.456}$、$Q\le N^{.51}$，两列仍为固定幂长度。上一步的几何分段只在 $J_*(k)=1$ 内使用，已回到未近似的权。

于是可以正计数。取 $\gamma>1/2-\eta$，先删去 $n<N/L^{B_0}$，此时 $J\ge N^{(1-r)/2}$，对固定的 $D,T$ 只有 $O(\log L)$ 个 $J$。同时 $D,T\ll N^r$。若 $D>N^{.37}$ 或 $T>N^{.37}$，在 (X5)、(X6) 的双筛中将 $k$ 所禁的带改成 $J_*$ 的整段，删掉整除 $N\ell j$ 或 $Ndj$ 的素数即可。若二者均不超过 $N^{.37}$，在 (X7)–(X10) 将 $v$ 所用素数改成同一整段。三种论证的误差都不变，因为整段的 $O(\log L)$ 阶筛因子及组合数仍均为 $N^{o(1)}$，删去整除指定整数的素数只损 $o(1)$ 的倒数和，且与 $j$ 的禁用事件相交时仍用原局部模型。故原先 $k$ 贡献的 $L^{-\gamma+o(1)}$ 换成 $L^{-1+2\eta+o(1)}$，连同 $d,j$ 的 $L^{-2\gamma+o(1)}$ 及素数筛至多 $L^\eta$ 的损失，总界为
\[
    N L^{-1+3\eta-2\gamma+o(1)}\ll N L^{-2+\epsilon}.
\]
这证明了 (X11)。若只指定其中一个二进尺度则 $D,T$ 共 $O(L)$ 组，结论随即成立。对一个 $Q$ 段，$(D,T)$ 一起占 $O(L^\lambda)$ 个区间对时，只要 $\lambda<1$，(X11) 可同时支付 $\log q$ 和区间对求和。这里没有累计所有 $Q$ 段。

(X11) 依赖真实的 $\Lambda(\ell)$ 支撑、自由 $j$ 和大位移谱估计或相应初等替代。在 $d,\ell\asymp\sqrt N$ 时 $h$ 的指数接近 1，本文第 5 节不适用。

