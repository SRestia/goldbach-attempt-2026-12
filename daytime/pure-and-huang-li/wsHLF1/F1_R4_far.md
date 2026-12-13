# 第四轮 F1　移位二次矩与 HLD 的远距离相关

## 1　结果与限制

采用授权报告 HLD_r3.md 的平衡块，$N$ 大偶数，$M=\sqrt N$，$L=\log N$，$I=[.75M,.8M]$，$q,d,\ell\in I$。以下使用 Dirichlet GRH。$w$ 为支撑在 $(.4,.7)$ 的固定光滑函数，在 HLD 需要的区间为 1。所有固定次约数矩只花费固定对数幂，$\tau(n)$ 表示约数个数。

先列平衡块的两条估计。更一般的完整扭曲和见 §7 的 (F4.13)，典型集与无标记尾见 §8，任意系数的两种适用限制见 §§9–10。

* 对任意复系数 $f_{d,\ell}$ 满足 $|f_{d,\ell}|\le L$，置
\[
 G_q(h,y)=\sum_{\substack{d\ell+qk=N+h,\ d\ell\le y\\
                         (d,q)=1,\ (k,qN)=1}}
 f_{d,\ell}\mu(k)w(k/M).
\]
任意固定 $A>0$ 可取固定 $B=B(A)$，对任意整数 $h_0$ 和 $H=\lceil L^B\rceil$ 有
\[
 \sum_{h_0\le h<h_0+H}\sum_{q\in I}\max_y|G_q(h,y)|^2
 \ll_A H M^3 L^{-A}.
 \tag{F4.1}
\]
$H=\lceil M^{.1}\rceil$ 时右侧可取 $H M^{3-.0004}$。不要求 $q$ 平方自由，$q$ 集合可任意缩小。这里允许 $f_{d,\ell}$ 任意扭转，$q$ 的权重由对偶产生，$k$ 未加典型性限制。
* HLD (125) 中 $b_1-b_2$ 可删频带由长度 $M^{.92}$ 扩到 $M/L^{B(A)}$，仍允许中心逐 $q$ 任取，合计误差 $O_A(M^3 L^{-A})$。亦可删固定对数个数幂的此类频带，放大 $B$。这个结论不涉及任何比 $M^{.92}$ 更短频带的既有估计。

(F4.1) 对任一固定中心的例外移位数有任意对数比例节省，但未排除 $h=0$ 为例外。第二条仍留有占正比例的远距离频差。两条均未证明固定 $N$ 的断点 B。

## 2　局部弧积分

令 $e(x)=\exp(2\pi i x)$，
\[
 K_q(\alpha)=\sum_{(k,qN)=1}\mu(k)w(k/M)e(qk\alpha).
\]
设 $\mathscr I$ 是圆周上任意长 $1/H$ 的弧，$a_q$ 任意复数。先证当 $2\le H\le \exp(L^{1/3})$ 时
\[
 \int_{\mathscr I}\bigg|\sum_{q\in I}a_qK_q(\alpha)\bigg|^2d\alpha
 \ll M H^{-1/200} L^{C}\sum_q\tau(q)^7 |a_q|^2.
 \tag{F4.2}
\]
$C$ 是绝对常数，不依赖 $B$。当 $H=\lceil M^{.1}\rceil$ 时允许 $M^{o(1)}$ 代替 $L^C$。

先把 $(k,q)=1$ 按 $z\mid(k,q)$ 展开。$Z=H^{1/100}$。对 $z>Z$ 的合计部分用全圆 Parseval。一个 $n=qk$ 的分解不超过 $\tau(n)$ 种，内层大约数和模长也不超过 $\tau(n)$，故积分
\[
 \ll\sum_q|a_q|^2\tau(q)^3
       \sum_{\substack{k\le M\\(k,q)>Z}}\tau(k)^3
 \ll M L^C Z^{-1}\sum_q\tau(q)^7|a_q|^2.
\]
末步对每个 $z\mid q,\ z>Z$ 写 $k=zr$，用 $\tau(zr)\le\tau(z)\tau(r)$ 与 $\sum_{r\le X}\tau(r)^3\ll X\log^7(2X)$。

小 $z$ 固定后 $q=zv,\ k=zu$，$\mu(k)=\mu(z)\mu(u)1_{(u,z)=1}$，另有 $(zu,N)=1$。Dirichlet 逼近弧中心为 $b/s+\beta_0$，$(b,s)=1,\ s\le\sqrt H,\ |\beta_0|\ll1/(s\sqrt H)$。整段写成 $\alpha=b/s+\beta,\ |\beta|\ll1/(s\sqrt H)$。取 $T=C_0N/(s\sqrt H)$，其中 $C_0$ 足够大。对 $n\asymp N$ 上的任意系数 $c_n$ 有
\[
 \int_{|\beta|\ll1/(s\sqrt H)}\bigg|\sum_n c_ne(\beta n)\bigg|^2d\beta
 \ll {1\over N}\int_{-T}^T\bigg|\sum_n c_n n^{it}\bigg|^2dt
       +N^{-50}\sum_n|c_n|^2.
 \tag{F4.3}
\]
确实，用 $\psi(x)e(N\beta x)$ 的 Mellin 反演，$\psi$ 固定光滑紧支撑于正轴且在 $n/N$ 的范围等于 1。$|t|>T$ 时对 $\log x$ 分部积分任意次，变换 $\ll_D |t|^{-D}$。截断后把 $\beta$ 积分延伸到实轴，用 $x$ 的 Fourier Plancherel 得到 $N^{-1}$，再以 $\log x$ 为变量用 Mellin Plancherel。支撑上 $dx$ 与 $dx/x$ 可比，得到 (F4.3)。同一论证允许把 $N$ 改为其它长度 $X$ 且 $T$ 取大于频宽乘 $C_0 X$ 的 $X$ 固定正幂。

将 $e(bz^2vu/s)$ 并入 $c_n$。记 $s'=s/(s,z^2)$，固定 $g=(v,s'),\ j=(u,s')$，写 $v=g v',\ u=j u'$。新的加法模为 $m=s'/(s',gj)$，易见 $(v'u',m)=1$。在单位群上把相位展开为 $\sum_{\chi\bmod m}\gamma_\chi\chi(v')\chi(u')$，$\sum|\gamma_\chi|^2=1$。固定 $z,g,j$ 后 Cauchy 只需把每个特征的平方积分相加，特征个数 $\le s$。去掉平凡单位相位后，被积 Dirichlet 多项式是
\[
 A(t)D(t)=
 \bigg(\sum_{v'\asymp M/(zg)}a_{zgv'}1_{(v',s'/g)=1}\chi(v')v'^{it}\bigg)
 \bigg(\sum_{u'\ge1}\mu(u')\xi(u')w(zj u'/M)u'^{it}\bigg).
\]
这里保留原区间限制，$\xi$ 是 $\chi$ 乘模 $zNj(s'/j)$ 的主特征。$\mu(j)$、$\mu(z)$、$(zj,N)=1$、$(j,z)=1$ 等常因子均取模上界 1。退化 $m=1$ 取恒等特征。下面证
\[
 \int_{-T}^{T}|A(t)D(t)|^2dt
 \ll T M L^C \mathcal A,\qquad
 \mathcal A=\sum_q \tau(q)|a_q|^2 .
 \tag{F4.4}
\]
固定幂 $H$ 版本允许 $M^{o(1)}$。由此 (F4.3) 给 $sTM/N\ll M/\sqrt H$。各 $z,g,j$ 用三角不等式合并，平方至多另损 $Z^2\tau(s)^4\ll H^{.03}$，可被余量吸收。截断小误差按平凡的系数二次矩多项式界处理。


## 3　消除 GRH 中的次幂损失

记 $X=M/(zj)$，$D(t)$ 长度 $\asymp X$。使用
\[
 \int_{-V}^V\bigg|\sum_{n\le Y}c_n n^{it}\bigg|^2dt
 \ll(V+Y\log(2Y))\sum_n|c_n|^2 .
 \tag{F4.5}
\]
展开后对非对角项用 $|\log(n/m)|^{-1}\le Y/|n-m|$ 和 $2|c_nc_m|\le |c_n|^2+|c_m|^2$ 即得。按 F1_TypeII.md (T3) 和光滑分部求和，$|D(t)|\ll M^{1/2+o(1)}$，特征模和高度均为 $M$ 的固定多项式。故对固定幂 $H$，(F4.4) 已由 (F4.5) 成立。对较小 $H$，先用这个估计处理 $|t|\le M^{3/4}$，贡献 $\ll M^{2+o(1)}\mathcal A$，而 $TM=M^{3-o(1)}$。

其余 $t$ 用最大素因子。设 $P_0=(2HL)^4$。$u'$ 的最大素因子 $P^+(u')\le P_0$ 时，Rankin 法给
\[
 \#\{u'\le M:P^+(u')\le P_0\}
 \ll M\exp(-\log M/\log P_0)L^C\ll M(HL)^{-300}.
\]
这里 $P^+(1)=1$。取指数 $1-1/\log P_0$，Euler 乘积的对数 $\ll \sum_{p\le P_0}1/p\ll \log\log(3P_0)$，后者也可由 $\log\zeta(1+1/\log P_0)$ 得到。$\log P_0\ll L^{1/3}$ 保证末步。用 Cauchy 及 $\sum_{n\le M}\tau(n)^2\ll ML^3$，这些 $u'$ 上的 $\tau(u')$ 总和 $\ll M(HL)^{-140}$。对 $A$ 与此部分的乘积用 (F4.5)，系数平方和由逐乘积 Cauchy 界为
\[
 \ll\sum_{v'}|a_{zgv'}|^2\tau(v')
       \sum_{u'\text{ 光滑}}\tau(u')\ll M(HL)^{-140}\mathcal A.
\]
因 $N/T\ll H$，满足 (F4.4)。

其余非零项唯一写成 $u'=pr,\ p>P_0,\ p>P^+(r)$，其中 $p$ 素，$\mu(u')=-\mu(r)$。把 $p,r$ 分为二进区间 $p\sim P,r\sim R$，$PR\asymp X$。$p>P_0$ 保留为单变量截断。把 $w(pr/X)$ 用 Mellin 反演成 $(pr/X)^{i\theta}$，系数绝对积分有界，$|\theta|>M^{.1}$ 部分任意幂小。严格比较 $p>P^+(r)$ 用
\[
 {1\over2\pi}\int_{-M^{10}}^{M^{10}}
 { (p/(P^+(r)+1/2))^{1/L+i v}\over 1/L+i v}\,dv.
\]
半整数间隔使每项误差 $\ll M^{-9}$，分离的实幂有界，测度总变差 $\ll L$。

对任意 $|\lambda|\le 2M^{10}$，GRH 给
\[
 \sum_{\substack{p\sim P\\p>P_0}}\xi(p)p^{i\lambda}
 =1_{\xi\ {\rm principal}}\int_{\substack{x\sim P\\x>P_0}}{x^{i\lambda}\over\log x}\,dx
   +O(\sqrt P\, L^C).
 \tag{F4.6}
\]
非主情况即 F1_BC.md (B5) 的 Perron 证明，模数至多 $M^{O(1)}$ 足够。为清楚起见，$\Lambda(n)\xi(n)n^{i\lambda}$ 的 Dirichlet 级数为 $-L'/L(s-i\lambda,\xi)$。在 $\Re s\ge1/2+1/L$ 的多项式高度，去掉主特征的 $1/(s-1-i\lambda)$ 后为 $O(L^C)$。对非主本原特征用中心 $2+iu$ 半径 $3/2-1/(4L)$ 的无零圆盘取对数，$\log |L|\ll L$ 由特征部分和的平凡界得出，中心值有界，用 Borel–Carathéodory 及 Cauchy 内缩 $O(1/L)$。主特征对 $(s-1)\zeta(s)/(s+1)$ 同理，$\zeta$ 的多项式上界由一阶 Euler 求和给出。非本原因子对导数的修正 $O(L)$。半整数端点 Perron 从 $1+1/L$ 移至 $1/2+1/L$，高度 $M^{100}$，水平边与截断误差可忽略，主极点给出 $Y^{1+i\lambda}/(1+i\lambda)$，直线积分 $\ll\sqrt Y L^C$。去高次幂，再对 $1/\log x$ 分部求和，半整数端点换回原端点只损 $O(1)$。

须单独处理主极点，因为 $\lambda=t+v+\theta$ 可能接近 0。积分主项模长 $\ll P/(1+|\lambda|)$。对 $v$ 先绝对积分，利用
\[
 \int_{|v|\le M^{10}}
 {dv\over (1/L+|v|)(1+|t+\theta+v|)}
 \ll {L\over |t|}\quad (|t|\ge M^{3/4},\ |\theta|\le M^{.1})
\]
（至少一个分母 $\gg |t|$）。$r$ 和平凡估计，所得 $D$ 部分 $\ll PR L^C/|t|\ll M^{1/4}L^C$。搭配 (F4.5) 足够。

剩余误差项模长 $\ll\sqrt P L^C$，对每个 $v,\theta$，余下 $r$ 多项式形如 $\sum_{r\sim R}\rho_r r^{it}$，$|\rho_r|\ll1$，系数与 $t$ 无关。和 $A$ 相乘长度 $\ll MR\ll N/P\ll T$，系数平方和 $\ll R L^C\mathcal A$，再次用 (F4.5)。乘回 $P L^C$，结果 $\ll T M L^C\mathcal A$。二进分段与积分由 Minkowski 合并，仅耗固定对数幂，得到 (F4.4) 及 (F4.2)。

这个步骤允许 $u'$ 本身是素数，届时 $r=1$。其代价是只得到局部积分增益，尚不能直接代入固定移位。

## 4　从弧到移位

对任意数列 $F(n)$ 支撑 $1\le n\le N$，写 $F^*(\alpha)=\sum F(n)e(n\alpha)$。由 (F4.2) 的 Hilbert 空间对偶，任一弧上
\[
 \sum_q\tau(q)^{-7}
 \left|\int_{\mathscr I} V(\alpha) K_q(\alpha)\,d\alpha\right|^2
 \ll M H^{-1/200}L^C\int_{\mathscr I}|V|^2 .
\]
取整数 $H$，把圆周等分为 $H$ 段。对 $0\le j<H$，第 $j$ 段左端为 $j/H$，令 $\beta=H\alpha-j$。对 $h=h_0+r,\ 0\le r<H$，相位的余项
\[
 e(-r\alpha)=e(-rj/H)\sum_{\nu\ge0}
 {(-2\pi i r/H)^\nu\over\nu!}\beta^\nu.
\]
每个 $\nu$ 固定时，分段取 $V=F^*(\alpha)e(-(N+h_0)\alpha)\beta^\nu$。先对 $r$ 用模 $H$ 离散 Parseval，再用弧上对偶，最后按 $\sum_\nu (2\pi)^\nu/\nu!=e^{2\pi}$ 合并。得到
\[
 \sum_{h_0\le h<h_0+H}\sum_q\tau(q)^{-7}
 \left|\sum_{n+qk=N+h}F(n)\mu(k)1_{(k,qN)=1}w(k/M)\right|^2
 \ll M H^{1-1/200}L^C\sum_n|F(n)|^2 .
 \tag{F4.7}
\]
用二进前缀分解处理 $n\le y$，每个前缀含 $O(L)$ 个区间，Cauchy 后求所有层所有区间，再损 $O(L^2)$，允许逐 $(h,q)$ 取最大值。

对 $(d,q)=1$ 展开 $\sum_{a\mid(d,q)}\mu(a)$，取 $F_a(n)=\sum_{d\ell=n,a\mid d} f_{d,\ell}$。每个 $q$ 用含 $\tau(q)$ 项的 Cauchy，故左端改权 $\tau(q)^{-8}$ 即可。因
\[
 \sum_{a,n}|F_a(n)|^2\le L^2\sum_{n\le N}\tau(n)^3\ll NL^9,
\]
得到加权版 (F4.1)，右端 $M^3H^{1-1/200}L^C$。固定幂版本用 $\tau(q)=M^{o(1)}$ 即得所述幂次。小 $H$ 时，给定 $q,h,d$，若 $(d,q)=1$，$\ell$ 被指定模 $q$ 的一个剩余类，$|I|<q$，故 $|G_q|\ll ML$。用 Cauchy 把加权估计和 $\sum_{h,q}\tau(q)^8 \max_y|G_q|^2\ll M^3H L^C$ 合并，得无权界 $M^3 H^{1-1/400}L^C$。取 $B$ 足够大即得 (F4.1)。


## 5　高频插值回到整数

沿用 HLD_r3.md 第 1、18 节的 $P=\lceil M\rceil$，$m_q(k)=\mu(k)1_{(k,qN)=1}w(k/M)$，$A_q(a)=\sum_{k=1}^P m_q(k)e(-ak/P)$，$a$ 用中心代表元。写
\[
 U_q(x)=P^{-1}\sum_{|a|>M^{.96}}A_q(a)e(ax/P),\qquad
 B_q(b)=q^{-1}\sum_{\substack{d,\ell\in I\\(d,q)=1\\ d\ell\le y_q}}
 f_{d,\ell} U_q((N-d\ell)/q)e(b(N-d\ell)/q).
\]
当 $f_{d,\ell}=u_d v_\ell$ 时 $B_q(b)=\sum_{d,\ell}P_q(d,\ell,b)$。令
\[
 F_q(h)=\sum_{b\bmod q} B_q(b)e(-bh/q).
\]
正交后 $q\mid N-d\ell-h$，$k=(N-d\ell-h)/q$，插值点 $k+h/q$。对 $|h|\le M$，$k/M\in[.44,.60]$（$M$ 足够大），每个 $k$ 对应的 $(d,\ell)$ 至多 $\tau(N-h-qk)=M^{o(1)}$ 种，计数时只取 $N-h-qk=d\ell>0$。

先证两个频率边缘的均方。固定 $0<\delta\le .04$，有
\[
 {1\over P}\sum_{\substack{|a|\le 3M^{1-\delta}\\
                      \text{或 } P/2-|a|\le3M^{1-\delta}}}|A_q(a)|^2
 \ll M^{1-\delta+o(1)}.
 \tag{F4.8}
\]
对 $\mathcal D(x)=\sum_k m_q(k)e(-kx)$，用 (F4.3) 的长度 $M$ 版本，$T\asymp M^{1-\delta}$，配合 (T3)，得原点周围 $|x|\ll M^{-\delta}$ 的积分 $\ll M^{1-\delta+o(1)}$。$M^{-1}\mathcal D'$ 同理。以各 $a/P$ 为心取长 $1/P$ 的不交小段，用小段平均及 $\int2|\mathcal D\mathcal D'|$ 控制点值平方，即得离散版。因 $N$ 偶，$m_q(k)$ 只支撑奇数，$\mathcal D(x+1/2)=-\mathcal D(x)$，从而另一边缘同理。

Dirichlet 核及分部求和给 $\|U_q'\|_\infty+\|U_q\|_\infty\ll L$。具体地，插值的离散卷积核为 $P^{-1}\sum_{a\in\mathcal H} e(a(x-k)/P)$，求导后系数 $2\pi i a/P$ 在两个区间各有有界变差，两核均 $\ll(1+\operatorname{dist}(x-k,P\mathbb Z))^{-1}$。按 $k$ 求和即可。故对 $|h|\le M^{1-\epsilon}$ 任意固定 $\epsilon>0$，先移回整数，再用 (F4.8) 取 $\delta=.04$，离散 Parseval、Cauchy 和上述每个 $k$ 的重数界给
\[
 F_q(h)=G_q(-h,y_q)+O(M^{1-\epsilon+o(1)}+M^{.98+o(1)}).
 \tag{F4.9}
\]

还需对全部 $|h|\le M$ 证明某固定 $\sigma>0$ 的
\[
 \sum_q\sum_{|h|\le M}|F_q(h)|^2\ll M^{4-\sigma}.
 \tag{F4.10}
\]
取 $\delta=10^{-5}$，截去 Fourier 代表元靠近 $\pm P/2$ 的边缘，选 $0\le\eta\le1$ 光滑支撑在 $(-1/2,1/2)$，当 $1/2-|x|\ge 2M^{-\delta}$ 时为 1，各阶导数 $\ll_i M^{i\delta}$，一阶导数的 $L^1$ 范数有界。把 $1_{\mathcal H}(a)$ 换为 $\eta(a/P)$，包括补回低频。每个 $q,h$ 的 $F_q(h)$ 误差依 (F4.8) 和离散 Parseval 为 $O(M^{1-\delta/2+o(1)})$，相位 $e(ah/(qP))$ 不改变此界。令 $c_j(x)$ 为 $\eta(v)e(xv)$ 在 $[-1/2,1/2]$ 上的 Fourier 系数。对 $|x|\le2$，
\[
 |c_j(x)|\ll(1+|j|)^{-1},\qquad
 |c_j(x)|\ll_D M^{D\delta}(1+|j|)^{-D}.
\]
取 $J=\lceil M^{2\delta}\rceil$，则 $|j|>J$ 的尾和任意幂小。对其余项 $k+j$ 不会绕过 $P$，乘子 $e(aj/P)$ 就是整数平移。因此
\[
 F_q(h)=\sum_{|j|\le J} c_j(h/q)G_q(-h+qj,y_q)
           +O(M^{1-\delta/2+o(1)}).
\]
对每个 $j,q$，$-h+qj$ 无重地落入 $[-3MJ,3MJ]$。先扩大区间后求 $q$，把该区间用长度 $\lceil M^{.1}\rceil$ 的段覆盖，用固定幂版 (F4.1)。$j$ 的三角不等式损失 $\ll L$，从而 (F4.10) 左端
\[
 \ll L^2 J M^{4-.0004}+ M^{4-\delta+o(1)}.
\]
可取 $\sigma=\delta/2$。


## 6　扩大 (125) 的可删频带

设每个 $q$ 有独立选择的模 $q$ 连续区间 $\mathcal J_q$，长度至多 $M/L^B$。任意两套 $f_{d,\ell}^{(i)}$、端点 $y_q^{(i)}$ 分别生成 $B_q^{(i)}$。则对每个 $A>0$，只要 $B=B(A)$ 足够大，
\[
 \sum_{q\in I}\left|\sum_{\substack{b_1,b_2\bmod q\\ b_1-b_2\in\mathcal J_q}}
 B_q^{(1)}(b_1)\overline{B_q^{(2)}(b_2)}\right|
 \ll_A M^3L^{-A}.
 \tag{F4.11}
\]
证明是模 $q$ 展开区间指标，系数模长 $\ll\min(L^{-B},(1+|h|)^{-1})$，$h$ 为中心代表元。逐 $h,q$ 用 $2|F_q^{(1)}(h)F_q^{(2)}(h)|\le |F_q^{(1)}(h)|^2+|F_q^{(2)}(h)|^2$。对 $|h|>M^{1-\sigma/2}$ 以 (F4.10) 处理，得到 $O(M^{3-\sigma/2})$。其余以 (F4.9) 替换，误差平方之和带权 $\ll M^{3-\sigma+o(1)}$。将 $h$ 从 0 向两边分长 $\lceil L^{B}\rceil$ 的段，在第 $j$ 段（从 1 开始）上权 $\ll L^{-B}/j$。取 (F4.1) 的指数 $A+2$ 再求调和和即得。有限个或 $\ll L^R$ 个区间的并，分解成不交区间并，取 $A+R+2$ 即可。

加回算术限制时，可把 $|d_1-d_2|>D_*$、$|\ell_1-\ell_2|>D_*$、$|d_1\ell_1-d_2\ell_2|>MD_*$ 分别看作模 $4N$ 的区间指标，$D_*=M/L^{A+10}$。每个指标的归一 Fourier 系数绝对和 $\ll L$。各展开项仅扭转两套 $f_{d,\ell}^{(i)}$，故 (F4.11) 同样成立，放大 $B$ 即可。

取 $q\in\mathcal Q$ 及 $f_{d,\ell}=u_dv_\ell$ 同 HLD。$b_1,b_2$ 不限时算术近对角的剔除也可直接计数。求和恢复真实同余 $d\ell\equiv N\bmod q$，于是每个 $d$ 或 $\ell$ 至多对应一解。每个 $k$ 的非零权解数记 $r_q(k)$。$r_q(k)$ 只含 $\Lambda(\ell)\ne0$ 的配对。每个 $n=d\ell\asymp N$ 至多有 $O(L)$ 个不同的素数幂约数，因为每个 $p^a\parallel n$ 仅贡献 $a$ 个，故 $r_q(k)\ll L$。又 $\sum_k r_q(k)\ll M$。每个 $q$，差 $|k_1-k_2|\ll D_*$ 的解对至多 $O(M D_* L)$，两个单变量差近对角也各至多 $O(MD_*)$。单解系数绝对值 $\ll L^2$，合计 $O(M^2D_* L^5)$。这给出 (125) 的加强版
\[
 \sum_{q\in\mathcal Q}|S_q|^2
 =\sum_{q\in\mathcal Q}
   \sum_{\substack{|d_1-d_2|,\,|\ell_1-\ell_2|>D_*\\
                    |d_1\ell_1-d_2\ell_2|>MD_*\\
                    b_1-b_2\bmod q\notin\mathcal J_q}}
 P_q(d_1,\ell_1,b_1)\overline{P_q(d_2,\ell_2,b_2)}
 +O_A(M^3L^{-A}),
 \quad |\mathcal J_q|\le M/L^{B(A)}.
 \tag{F4.12}
\]



## 7　推论到完整扭曲估计，任意多对数短区间内的例外

这里不再要求 $N$ 偶，也不依赖命题 A、命题 C、HLD 的既有估计或任何预印本。以下记号中 $x$ 为待检验的整数，$N$ 只是区间左端，$L=\log N$。

**推论。** 对每个固定 $A>0$，可取常数 $B,C>0$。令
\[
 H=\lceil L^B\rceil,\qquad R=\exp(C(\log L)^2/\log\log L),\qquad Q_{\max}=N/R .
\]
则在 Dirichlet GRH 下，对所有充分大的整数 $N$，
\[
 \boxed{
 \sum_{N\le x<N+H}\sum_{q\le Q_{\max}}
 \max_{y<x}\left|\sum_{\substack{1\le n\le y\\ n\equiv x\bmod q}}
                  \Lambda(n)\mu(x-n)\right|
 \ll_A H N L^{-A}.}
 \tag{F4.13}
\]
特别可取任意固定水平 $\vartheta<1$ 的 $q\le x^\vartheta$。这里保留移动截断，甚至可不加 $(q,x)=1$，且允许 $q=1$。若拣出偶数 $x$，相对密度的结论不受影响。提高 $A$ 后由 Markov，对任意固定 $A_1,A_2>0$，每个这样的短区间中，除 $O(HL^{-A_2})$ 个 $x$ 外，内层模数和 $\ll N L^{-A_1}$。该结论不能逐点选择 $x=N$。

**证明。** 取固定光滑函数 $w_0$ 支撑在 $[1/2,2]$，在正轴上 $\sum_{X\in 2^\mathbb Z} w_0(k/X)=1$，可由两个相差二倍的光滑截断相减构造。分 $Q\le q<2Q$ 与该 $k\asymp X$ 分段。对 $x-n=qk$ 用 $\mu(qk)=\mu(q)\mu(k)1_{(q,k)=1}$，因此此处的核改为
\[
 K_q^X(\alpha)=\sum_{(k,q)=1}\mu(k)w_0(k/X)e(qk\alpha).
\]
关键是此处完全去掉了 $(k,N)=1$ 和 $(k,x)=1$，不把随 $x$ 移动的互素条件引入核。

取 $D>A+5$。$QX<N/L^D$ 时 $x-n\le4N/L^D$，按绝对值直接求和，每个 $x$ 代价
\[
 \ll L\sum_{m\le 4N/L^D}\tau(m)\ll N L^{2-D}.
\]
使用了每个 $(q,k)$ 只有常数种分段。其余只考察 $N/L^D\le QX\le 4N$，$X\ge R/L^D$。为明确参数顺序，先取 $B$ 大于 10，随后依 $B,D$ 选 $C$ 足够大。在这些尺度对任意长 $1/H$ 的弧有
\[
 \int_{\mathscr I}\left|\sum_{Q\le q<2Q}a_qK_q^X(\alpha)\right|^2d\alpha
 \ll X H^{-1/200}L^{C_1}\sum_q\tau(q)^7|a_q|^2 ,
 \tag{F4.14}
\]
其中 $C_1$ 是不依赖 $A,B,C,D$ 的绝对常数。下面核算 §2、3 的尺度变化。

1. $z>Z$ 部分把 $M$ 换为 $X$。小 $z$ 时，(F4.3) 的长度为 $QX$，取 $T=C_0 QX/(s\sqrt H)$。此时 $QX=N^{1-o(1)}$ 或更大，截断仍有任意幂余量。分解为长度 $\ll Q$ 与 $\ll X$ 的 $A(t),D(t)$。$\xi$ 现只含模 $m$ 与 $zj(s'/j)$ 的因子，模数 $\le H^{O(1)}$，与 $Q$ 的大小无关。所需 (F4.4) 为 $TXL^{C_1}\mathcal A$。
2. 当 $|t|\le X^{3/4}$，由 $\log X\ge (C/2)(\log L)^2/\log\log L$，模数与高度皆为 $X$ 的固定多项式，故 (T3) **以 $X$ 为基准**给 $|D(t)|\ll X^{1/2+o(1)}$。不能在 $X=N^{o(1)}$ 时误用 $X^{1/2} N^{o(1)}$。由 (F4.5)，贡献 $\ll (Q L+X^{3/4})X^{1+o(1)}\mathcal A$，因 $T\gg QX/H$ 且 $H=X^{o(1)}$ 而足够。
3. 在此重新取 $P_0=(2HL)^4$，$u_0=\log L,\ v_0=\log u_0$，$\rho=v_0/\log P_0$。对 $p\le P_0$，指数函数的凸性给 $p^\rho\le1+(u_0-1)\log p/\log P_0$。由 $\sum_{p\le P_0}1/p\ll\log\log(3P_0)$ 及
\[
  \sum_{p\le P_0}{\log p\over p}
  \le -e\,{\zeta'\over\zeta}(1+1/\log P_0)\ll\log P_0
\]
可知 $\sum_{p\le P_0}p^{-1+\rho}\ll u_0$。高次幂在 $\rho\le 1/4$ 时总和有界，故 Euler 乘积损失 $\exp(O(u_0))$。这里 $B$ 固定，$N$ 充分大，常数可取绝对常数。Rankin 法以 $1-\rho$ 为指数，得到
\[
 \#\{n\le 2X:P^+(n)\le P_0\}
 \ll X\exp(-\rho\log X+O(u_0))\ll X(HL)^{-300}.
\]
末步因为 $\log P_0\le5(B+1)u_0$，故 $\rho\log X\ge C u_0/(10(B+1))$，只须 $C$ 为 $(B+1)^2$ 的充分大固定倍数。这些项与 $A$ 相乘的长度 $\ll QX$，与 $T$ 的比至多常数倍 $H$，故平滑例外可按 §3 处理。

4. 其余按 §3 在 $u'=pr$ 上提取最大素因子，$PR'\ll X$（记 $r\sim R'$ 以免混淆）。Mellin 的 $\theta$ 截至 $X^{.1}$，此处保留任意 $X^{-D'}$ 的绝对误差即可，乘积积分用 (F4.5) 单独估计 $A$，因 $Q L\ll T$。Perron 的 $v$ 可截至 $N^{10}$，对数损失仍为 $O(L)$。$|t|\le C_0 QX$ 为 $N$ 的固定多项式，(F4.6) 只损固定 $L$ 次幂。主极点在 $|t|>X^{3/4}$ 时对 $D(t)$ 的贡献 $\ll X^{1/4} L^{O(1)}$。非极点用 $A$ 和 $r$ 的乘积，长度 $\ll QR'\ll QX/P\ll T$，故 (F4.4) 的对应结论成立。
5. 最后 $sTX/(QX)\ll X/\sqrt H$，合并各小因子如 §2，得到 (F4.14)。

由 (F4.7) 的对偶和前缀证明，$F$ 支撑 $[1,2N]$，
\[
 \sum_{N\le x<N+H}\sum_{Q\le q<2Q}\tau(q)^{-7}
 \max_{y<x}
 \left|\sum_{\substack{n+qk=x\\n\le y}} F(n)\mu(k)1_{(k,q)=1}w_0(k/X)\right|^2
 \ll XH^{1-1/200}L^{C_1+2}\sum_n|F(n)|^2 .
\]
取 $F(n)=\Lambda(n)$，由 $\sum_{q\sim Q}\tau(q)^7\ll Q L^{127}$ 与 Cauchy，单段一阶绝对和
\[
 \ll H\sqrt{NQX}H^{-1/400}L^{C_2}
 \ll HN H^{-1/400}L^{C_2}.
\]
$C_2$ 绝对固定，$\mu(q)$ 可在绝对值外省略。至多 $O(L^2)$ 对分段，先取 $B>400(A+C_2+4)$，再选 $C$，得 (F4.13)。

同样允许 $\Lambda(n)$ 换成任何固定于整个区间的数列 $F$，若 $\sum_{n\le 2N}|F(n)|^2\ll N L^{C_3}$，小 $QX$ 的尾部用 Cauchy 和 $\sum_{m\le Y}\tau(m)^2\ll YL^3$，将 $D$ 取大于 $2A+C_3+5$ 即可。$B,C$ 也相应依赖 $C_3$。尤其可取 $F(n)=\sum_{d\ell=n}\mu(d)\Lambda(\ell)$ 加上固定的 $d,\ell$ 区间。若端点为 $.75\sqrt x,.8\sqrt x$ 等，在整个短区间变化 $O(H/\sqrt N)<1$，每个截点取整至多两种，分别估计固定区间即可。逐 $x,q$ 的 $y$ 仍然允许。

若把模数上限固定改为 $q\le x^\vartheta$，$0<\vartheta<1$ 固定，还可取 $H=\lceil \exp(L^{1/3})\rceil$。此时因 $X\ge N^{1-\vartheta-o(1)}$，§3 的原 Rankin 估计适用。把小 $QX$ 的标准改成 $QX<N/H$，同一证明给 (F4.13) 右端 $O_\vartheta(HN H^{-1/500})$，故在这种长度的每个窗口中，例外比例也有超对数节省。

**限制。** (F4.13) 针对绝对模数和。若另外减去模 $q$ 的全和平均项 $\varphi(q)^{-1}\sum_{n\le y}\Lambda(n)\mu(x-n)$，该项由 $q=1$ 和 $\sum_{q\le N}\varphi(q)^{-1}\le\sum_{q\le N}\tau(q)/q\ll L^2$ 同样处理。该估计只在平均 $x$ 下成立，不使用或推出逐点普通 EH。


## 8　随目标变化的互素条件及典型集

对平衡块中常用的额外要求 $(n,x)=1$，同样有每个多对数窗口的任意负对数幂节省。这里 $F(n)=\sum_{d\ell=n}f_{d,\ell}$，$|F(n)|\le L\tau(n)$。由 $x=n+qk$，该要求等价于 $(q,x)=1$ 且 $(k,x)=1$。第一项直接缩小模数子集，第二项用
\[
 1_{(k,x)=1}=\sum_{g\mid (k,x)}\mu(g).
\]
设 $Z_1=L^E$，$E$ 待取。$g>Z_1$ 的总绝对误差对每个 $x$ 至多
\[
 \ll\sum_{\substack{0<m<x\\\exists g>Z_1:\ g\mid(m,x)}}\tau(m)^2 |F(x-m)|
 \ll N L^{C_4}\left(\sum_{\substack{g\mid x\\g>Z_1}}1/g\right)^{1/2}.
\]
第二步对 $m$ 用 Cauchy，再用 $\tau^8,\tau^4$ 固定次矩。平均 $x$ 后括号内均值 $\ll Z_1^{-1}+L/H$，因每个 $g$ 在窗口中最多出现 $H/g+1$ 次。先取 $E$ 足够大，随后取 $B$ 充分大，误差合格。

对 $g\le Z_1$，写 $k=g r$。$\mu(q g r)=\mu(qg)\mu(r)1_{(r,qg)=1}$，$g\mid x$ 在求绝对值后可放宽。按 (F4.14) 对应尺度 $Q\asymp M,\ X\asymp M/g$ 使用核
\[
 \sum_{(r,qg)=1}\mu(r)w_0(r/X)e(qr\alpha).
\]
这里允许把 $g$ 作为额外主特征，因 $g\le L^E$，(T3) 与 (F4.6) 的模数范围足够。需要把 $\alpha$ 换成 $g\alpha$ 时，弧积分换元后为 $g^{-1}$ 倍的长 $g/H$ 积分，切成 $g$ 个长 $1/H$ 小弧即可，界不变。故 §7 的对偶与截断继续适用，对 $g$ 逐个求和至多损 $L^E$，可被 $B$ 吸收。这给出 HLD 原权（允许 $(n,x)=1$）的真实解集在窗口中的任意节省。由于单个模数的单和上界 $\ll M L$，同样有
\[
 \sum_{\substack{N\le x<N+H\\2\mid x}}\sum_{q\in\mathcal Q_x}
       \max_y |S_{q,x}(y)|^2
 \ll_A H M^3 L^{-A}.
 \tag{F4.15}
\]
此处可把 $S_{q,x}$ 理解为 HLD 高频和，因每个 $x$ 的零移位低频误差由 (F4.9) 一致控制。亦可理解为 F1_bulk.md 的原和，不加额外 $(n,x)=1$，此时直接用 §7。

最后专看 F1_bulk.md 原定义的 $\mathcal C_\tau(x)$，模数和只取该稿要求的 $(q,x)=1$，取该稿 (U1) 已选的小 $\eta$，令 $3\eta<c_\tau/4$。下面一步依赖第三轮 (U1) 及 (U2)，与独立的 (F4.13) 区分。对每个固定 $x$，(U1) 给两者差的一阶模数和 $\ll_\tau NL^{-1-c_\tau}$，(U2) 给典型和逐模上界 $\ll_\tau M L^{-1+c_\tau/2}$（枚举因子 $L^{o(1)}$ 已包含）。由 §7 对原和的一阶估计和三角不等式，
\[
 \sum_{\substack{N\le x<N+H\\ 2\mid x}}\sum_q\max_{y<x}
 |S_{q,x}(y;\mathcal C_\tau(x))|^2
 \ll_\tau H M^3 L^{-2-c_\tau/2}.
 \tag{F4.16}
\]
因此断点 B 所需的 $o(N/L)$ 及所询的 $o(M^3/L^2)$ 在每个多对数窗口的平均上均成立，后一条在这里使用了第三轮的结果。不能从中推出任一指定偶数上的同样结论。特别地，单个指定偶数占窗口比例 $1/H$，小于证明所给的上界损失 $H^{-1/400}$。



### 8.1　还可直接保留固定的无标记条件

在 (F4.1) 中可把 $k$ 权换成 $\mu(k)1_{W(k)<K}$ 并保留原互素要求。这里 $K$ 固定，标记带总数 $O(\log L)$，最高素数 $\le\exp(L^\theta)$，固定 $\theta<1/2$，带集在窗口内固定。此处只断言 $H=\lceil L^B\rceil$ 及 $H\le\exp(L^{1/3})$ 的 (F4.2) 型界，不断言带这些筛选后的固定幂版。对 $d$ 的同类限制本来即可并入 $f_{d,\ell}$。

确实，按 F1_mirror.md §1.1 的容斥，$1_{W(k)<K}$ 可写为 $O_K((1+\log L)^K)$ 个 $1_{(k,\Pi)=1}$ 的有符号和，$\Pi$ 为若干带素数的乘积。分解 §2 时对固定的 $z,j$ 先检查 $(zj,\Pi)=1$，只需在 $D(t)$ 添加 $(u',\Pi)=1$。不能把 $\Pi$ 当作多项式大小的特征模数。

在 $|t|\le M^{3/4}$ 时用
\[
 \mu(u')1_{(u',\Pi)=1}=\sum_{ab=u',\ p\mid a\Rightarrow p\mid\Pi}\mu(b).
\]
对 $a\le M^{1/8}$，(T3) 和分部求和给 $D$ 的这部分 $\ll M^{9/16+o(1)}$。对较大 $a$，直接把 $b$ 求和取绝对值，再按 $1/a$ 求和，用指数 $1-1/L^\theta$ 的 Euler 乘积，得
\[
 \ll M\sum_{a>M^{1/8},\ p\mid a\Rightarrow p\mid\Pi}1/a
 \ll M L^{O(1)}\exp(-c L^{1-\theta}).
\]
必要时调大固定的 $\theta$ 使其为正。配以 (F4.5) 对 $A$ 的均方，因 $T\gg M^2/H$ 和 $1-\theta>1/3$，两项均满足 (F4.4)。对 $|t|>M^{3/4}$ 把 $P_0$ 提高至 $\max((2HL)^4,\exp(L^\theta))$。平滑例外仍有 $M(HL)^{-300}$ 的界，而抽出的 $p>P_0$ 自动不整除 $\Pi$，余下限制只在 $r$ 权内。其余证明完全同 §3。

这样，$d,k$ 同时不带足够多标记的原始奇偶和在固定带组的窗口平均上也有任意负对数幂。这一步不需要第三轮的命题 A。加上 $\mathcal C_\tau$ 内全部连续参数分布筛选后，此证明不再直接适用，尤其低 $t$ 项不能照抄。对于该筛选用 (F4.16) 的界。

## 9　任意系数版的近端门槛有实质限制

这里只说明 §7 中允许任意固定 $F$ 的一致结果为何有门槛，**不构造 $\Lambda$ 的反例，也不反驳指定偶数的原目标**。设 $u_0=\log L,\ v_0=\log u_0$，给定固定 $c>0$，
\[
 X=\exp(cu_0^2/v_0),\qquad
 \mathcal Q_0=\{N/(4X)\le q\le N/(3X)\}.
\]
给定任意固定 $B>0$ 与 $H=\lceil L^B\rceil$。存在同一数列 $|F(n)|\le 1$，对该窗口有
\[
 \sum_{N\le x<N+H}\sum_{\substack{q\in\mathcal Q_0\\(q,x)=1}}
 \max_{y<x}
 \left|\sum_{\substack{n\le y\\n\equiv x\bmod q}}F(n)\mu(x-n)\right|
 \ \gg_{B,c}\ HN L^{-c-o(1)}.
 \tag{F4.17}
\]
同样可限偶数 $x$。例如对要求固定 $L^{-A}$ 节省的任意系数版本，$c<A$ 就不可能。因此 §7 的指数门槛量级在任意系数意义下已不能降阶。

取 $T=N^{1/2}$，$\varepsilon=1/v_0$，$Y=L^{1-\varepsilon}$，在 $0\le t\le T$ 上平均非负权
\[
 W(t)=\prod_{p\le Y}\left(1-\cos(t\log p)\right).
\]
展开为 $(m/n)^{it}$ 的有限线性组合，$m,n\le Y^Y=N^{o(1)}$，系数绝对和 $\le 2^Y=N^{o(1)}$。对 $k\le 4X$，若 $km\ne n$，则 $|\log(km/n)|\ge N^{-o(1)}$。唯一分解给
\[
 {1\over T}\int_0^T W(t)\, k^{it}\,dt
 =1_{P^+(k)\le Y}\mu(k)2^{-\omega(k)}+O(N^{-1/2+o(1)}).
\]
特别 $k=1$ 时平均质量 $1+o(1)$。

令 $F_t(n)=1_{N/2\le n\le4N/5}(N-n)^{it}$（支撑外直接取零）。每个 $x,q$ 取 $y=x-1$，把和乘以 $\mu(q)q^{-it}$ 后取实部。对 $x-n=qk$ 且支撑内的项，$k\le4X$，$qk\gg N$，故
\[
 q^{-it}(N-n)^{it}
 =k^{it}\big(1+O(H/\sqrt N)\big).
\]
按 $W$ 平均后，主项逐项非负，恰为
\[
 \mu(q)^2 1_{(q,k)=1}1_{P^+(k)\le Y}\mu(k)^2 2^{-\omega(k)}.
\]
总误差 $\ll HN^{1/2+o(1)}$。

只保留 $r$ 个不同素数之积 $k$，其中 $r$ 是不小于 $\log X/((1-2\varepsilon)u_0)$ 的最小偶数。令
\[
 P=X^{1/r},\qquad \Delta=.01/r,\qquad
 J_0=\lfloor \varepsilon\log P/\Delta\rfloor .
\]
把素数放到 $-J_0\le i\le J_0$ 的小段 $[P e^{i\Delta},P e^{(i+1)\Delta})$，此处 $i$ 是整数下标。各段都在 $[L^{1-o(1)},Y]$ 中，因为 $(1+\varepsilon)(1-2\varepsilon)<1-\varepsilon$，且 $\Delta=o(\varepsilon^2 u_0)$。由 (F4.6) 的主特征证明以每段左端为基准（只用 $\zeta$ 的 RH），每段的素数倒数和 $\gg\Delta/\log P$。要求这 $r$ 个素数互异时，逐个选择，每一步剔除前面至多 $r$ 个素数，仍有此下界。

只选下标总和恰为零的有序 $r$ 元组。把前 $r/2$ 个下标的和按值分类，再用对称性与 Cauchy，可选元组数至少 $(2J_0+1)^r/(rJ_0+1)$。于是 $X\le k\le e^{.01}X$，所有 $q\in\mathcal Q_0$ 均满足上述支撑。按唯一分解除以 $r!$，得到
\[
 \sum_k {2^{-r}\over k}
 \gg { (c_1\varepsilon)^r\over r!(rJ_0+1)}
 \ge L^{-c-o(1)}
\]
其中 $c_1>0$ 绝对固定。确因 $r=(c+o(1))u_0/v_0$，$\log r=(1+o(1))v_0$，$\log(1/\varepsilon)=o(v_0)$，$\log(rJ_0+1)=o(u_0)$。因此这些 $k$ 的 $2^{-r}$ 总质量至少 $X L^{-c-o(1)}$。

固定 $x,k$，以 $\mu^2(q)=\sum_{z^2\mid q}\mu(z)$ 及对 $(q,xk)=1$ 的容斥，合用得可取模数数量
\[
 {N\over12X}{\varphi(xk)\over xk}
  \prod_{p\nmid xk}(1-p^{-2}) + O(\sqrt{N/X}\,\tau(xk)).
\]
因 $\sum_{p\mid xk,\,p>L^2}1/p\ll1$，其余素数倒数和 $\ll \log\log(3L)$，故数量 $\gg (N/X)L^{-o(1)}$。合并各式，$W$ 的非负性保证存在某个共同的 $t$，取 $F=F_t$ 即得 (F4.17)。同一构造在 $X=L^D$（固定 $D>0$）时取固定足够大的 $r$，给出 $HN L^{-o(1)}$，因此一般系数的近端 $q\asymp N/L^D$ 连一个固定负对数幂也无法保证。



## 10　固定移位下，一般权的远距相关确实可以饱和

这一步限定 (F4.12) 一致估计的适用范围。沿用授权报告 HLD_r3.md (141) 的渐近式，按用户说明该式已经非作者核验。这里没有另读该报告所链接的工作目录底稿。取 $N=2^m$，$y_q=N-1$，把两套 $f_{d,\ell}$ 都取成同一个与 $q$ 无关的权
\[
 f_{d,\ell}=|u_d v_\ell|\mu(N-d\ell).
\]
对真实解 $d\ell+qk=N$，$w(k/M)=1$，且 $\mu(N-d\ell)=\mu(q)\mu(k)1_{(q,k)=1}$。于是 $G_q(0,N-1)$ 中非零项具有同一符号 $\mu(q)$。恢复 (141) 的逐解绝对量时，$U_q(k)$ 替换为 $m_q(k)$ 的总误差 $\ll M^{1.98+o(1)}$，正是 (F4.9) 在 $h=0$ 的低频 Cauchy 证明，逐解取绝对值仍有效。因此
\[
 \sum_{q\in\mathcal Q}|F_q(0)|\gg M^2,\qquad
 \sum_{q\in\mathcal Q}|F_q(0)|^2\gg M^3 .
\]
算术近对角的计数依旧有效，因为 $f_{d,\ell}$ 仍支撑于素数幂 $\ell$。故任意按 (F4.12) 删去的三项算术近对角和长 $M/L^B$ 频差带之后，**这个替代权的剩余远距二次相关模长仍为 $\gg M^3$**。它说明 (F4.1)、(F4.11) 对 $f_{d,\ell}$ 的一致性一旦延伸到固定移位、全体远距，结论就会失败。替代权显式含有反射因子 $\mu(N-d\ell)$，故这项饱和现象没有给出原题的反例。

## 11　结论与来源范围

本稿独立部分使用 Dirichlet GRH 及工作区 F1_TypeII.md (T3)、F1_proof.md (4) 的自证推导，素数权的 (F4.6) 已在文内给出论证。§8 最后的典型集推论另用 F1_bulk.md (U1)、(U2)，沿用第三轮待复核的条件。§10 另用已经获准查阅的 HLD_r3.md (141)。未以任何预印本为黑箱。关于外部文献的探索没有用作本稿证明，未另核 Huang–Li、Moya 原文，不对其作新增引述。

结果中最强的正面结论是 (F4.13)，它可直接取原始 $\Lambda(n)\mu(x-n)$，并包含每个逐模移动截断。固定偶数下的新范围是 (F4.12) 的扩大频差带。两者都不排除某个指定偶数恰为例外。对任意 $y_q$ 与原系数 $u_dv_\ell$，仍需证明 (F4.12) 右侧远距主和为 $O_A(M^3L^{-A})$。在典型集上，单块支付 $\log q$ 的目标仍需把 (F4.16) 的窗口平均提升为每个固定 $x$ 的 $o(M^3/L^2)$，这是一个充分的二阶目标。这里没有证明其与任一已知开放猜想等价，也未得出有效的 $N_0$。



