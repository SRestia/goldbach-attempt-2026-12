# F1 第五轮分稿　总账、素因子数截断的逐点障碍及可用的中心化

本稿只以 Dirichlet GRH 为假设。标记命题 A 已通过有条件核验由委托人通报。下文只在由真和去掉标记部分时依赖 A。主项、上下界和两种门槛的推导不依赖 A。可将本文的 $j$ 直接理解为 $\omega(k)$，和 Vaughan 分解里的第三个变量无关。未看到 F2 第五轮具体公式，下文分别处理真权、扣主项和带符号合并三种可能的接口。本文引用的前稿以本工作区文件为准。没有将外部预印本作为定理输入。

## 1　全局目标及结论

设 $N$ 是充分大的偶数，$L=\log N,\ r=\log L$，固定 $1/2<\beta<1$。写 $m=N-n=qk$。使用委托人所述 $L^{3/2+\epsilon}$ 对应的加权端点总账
\[
 T(N)=\sum_{\substack{2\le q\le N^\beta\\(q,N)=1}}\log q
 \left|\sum_{1\le k<N/q}\mu(qk)\Lambda(N-qk)\right|.
\]
也定义 $T^*(N)$ 在每个绝对值处改取 $N-qk\le y<N$ 的最大值，后者更强。$T(N)=o(N)$ 是 F1_proof.md (8) 给出的充分条件。若要求完整扭曲 EH 的任意精度，仍须保留移动截点，另计 $q=1$。

先用 F1_frontier.md §§1–3 的 (R2) 把 $W(k)\ge K$ 去掉，给定精度后 $K\ge1$ 固定，可把 $\log q$ 预付。以下所有片保留 $W(k)<K$。记 $T_{\mathcal J}$ 是在绝对值以内再限 $\omega(k)\in\mathcal J$ 的同型量，不同 $j$ 可以在 $\mathcal J$ 内互相抵消。$\mu(qk)\ne0$ 自动要求 $q,k$ 平方自由且互素。用 (R2) 作此删减时只在**未指定 $j$** 的整个和上使用。

更一般地，以下对任意两两不交的素数带 $\mathcal P_i$ 有效，要求带数 $s_N\asymp r$，各带倒数和介于两个固定正常数间，带并集 $\mathcal P$ 不含 $p\mid N$，且
\[
 \max\mathcal P\le e^{L^\theta},\quad\theta<1,\qquad
 \sum_{p\in\mathcal P}p^{-1}=\gamma r+O(1),\quad 0<\gamma<1 .
\]
这是正量与下界的参数，不预设标记估计可延伸。原稿的 $w_1=L^\kappa,w_{i+1}=8cw_i,cw_i\le L^\theta$ 符合此条件，$\gamma=(\theta-\kappa)\log c/\log(8c)$。端点误差以及素数倒数和的 $O(1)$ 可由 F1_R4_parity.md §1.3 的初等计算取得。以下记
\[
 b=1-\gamma,\quad \lambda_N=\log(N/\varphi(N))=O(\log r),\quad
 \nu_N=\lambda_N-\sum_{p\in\mathcal P}\log(1-1/p),\quad
 S_*=r-\nu_N=br-\lambda_N+O(1).
\]
$\lambda_N$ 的上界只需在 $p=L^2$ 切开。常数可依赖 $\theta,\beta,\gamma,K$ 及固定的带常数。

**总账结论。** 下文给出推导。

1. 直接用密度的总上界为 $N L^{2-\gamma+o(1)}$。$\gamma$ 每升 $\Delta$，本项的 $L$ 指数下降 $\Delta$。只凭 $\gamma\to1^-$，指数仍趋向 $1$。没有 $\log q$ 的移动绝对和对应 $N L^{1-\gamma+o(1)}$。少掉绝对值而允许乘性模数权，是另一个目标。
2. 固定 $a>0$，$J=ar+o(r)$ 取整数。对原始的低阶累计片和其余片，**每片分别**有逐点下界
\[
  T_{[0,J]},\ T_{(J,\infty)}
      \ \gg\ N L\,r^{K-1} \frac{S_*^J}{J!}
      =N L^{\,1+a\log(eb/a)+o(1)}.                              \tag{G1}
\]
这允许每片内的所有奇偶相消。它加强了只看孤立 $j$ 的下界。若 $j_0\ge1$ 固定，也有 $T_{[0,j_0]},T_{(j_0,\infty)}\gg NL r^{j_0-1}$。孤立 $j=j_0$ 同样成立。
3. 令 $a_*(b)>eb$ 为唯一满足 $a_*\log(a_*/(eb))=1$ 的实数。$a>a_*(b)$ 时，$T^*_{(J,\infty)}=o(N)$，甚至逐项取模仍成立。$0<a<a_*(b)$ 时，两半分开做 $o(N)$ 是不可能的。恰在幂次临界点上应保留 (G1) 的次级因子。$K\ge2$ 时沿 $N=2^v,\ J=\lfloor a_* r\rfloor$，(G1) 至少为 $\gg N r^{K-3/2}$。
4. 若改为先扣匹配主项，则可使用对 $j$ 一致的逐片误差界。§6 给出一套显式且在全量取奇偶符号后具有任意对数节省的主项。单独证明原始真权 $j$ 片都小，与证明其扣主项误差都小，适用范围不同。

## 2　正量的上界

对 $t\ge1$ 固定，先证任一二进块 $Q<q\le 2Q,\ q\le N^\beta$ 上
\[
 \sum_q^{(q,N)=1}\ \sum_{\substack{k<N/q\\W(k)<K}}
       t^{\omega(k)}\Lambda(N-qk)\ll_t N L^{bt-1+o(1)} .
                                                                    \tag{G2}
\]
允许在右边再乘任意固定 $L^\epsilon$ 并相应调整隐常数。为明确 $o(1)$，下面取 $Z_0=\exp(L/r^3)$，$Z_0>\max\mathcal P$。高次素数幂或 $N-qk\le Z_0$ 按 $n$ 先数，总代价 $\ll N^{1/2+o(1)}$，因 $q\mid N-n$ 且 $\tau(u)^C=N^{o(1)}$ 对 $u\le N$ 固定 $C$ 成立。令 $X=N/q\ge N^{1-\beta}$。

把 $\omega(k)$ 分为 $p\le Z_0$ 和 $p>Z_0$ 两段，分别记 $u,v$。$p>Z_0$ 的倒数和为 $O(\log r)$。删去 $v>C r/\log r$ 或 $u>C'r$ 的整数，代价可以任意 $O(XL^{-A})$。确因该段至少有 $h$ 个素因子的整数数目 $\le X(\sum 1/p)^h/h!$，取 $C,C'$ 足够大后配合 Cauchy 及
$\sum_{k<X} t^{2\omega(k)}\le X\prod_{p\le X}(1+(t^2-1)/p)\ll_t X L^{t^2-1}$
即可。保留下来的 $t^v=L^{o(1)}$。

枚举至多 $K-1$ 个例外带，代价 $O_K((1+r)^{K-1})$。其余带皆禁，其并集记 $\mathcal B$，倒数和 $\gamma r+O_K(1)$。对 $p\le Z_0$ 禁 $p\mid N-qk$，另对 $p\in\mathcal B$ 禁 $p\mid k$。两种禁类不同，因为 $p\nmid N$ 在后一种情况下成立。每个 $p$ 的禁类数为 $\nu_p=1_{p\nmid q}+1_{p\in\mathcal B}$。用
\[
 t^u=\sum_{\substack{d\mid k\\ d\text{ 平方自由}\\p\mid d\Rightarrow p\le Z_0}}
                   (t-1)^{\omega(d)}
\]
展开，只需保留 $\omega(d)\le C'r$，然后去掉 $u,v$ 的限制。各项非负，$p\mid d$ 时先在模 $p$ 上施加其全部约束，其他素数上用充分大常数倍 $r$ 的偶阶 Bonferroni 上筛。相关模数、组合数、余项系数绝对和均 $\le \exp(O(r\log Z_0))=N^{o(1)}$。筛尾的主密度误差由 $(\sum\nu_p/p)^h/h!$ 任意压小，求 $d$ 只额外损 $\prod(1+(t-1)/p)=L^{O_t(1)}$。故带权主项上界为
\[
 X\prod_{p\le Z_0}\left(1-\frac{\nu_p}{p}
           +\frac{t-1}{p}1_{p\notin\mathcal B}\right)
 \le X \exp\{(-1-\gamma+(t-1)b)r+O_t(\log r)\}.
\]
这里 $\sum_{p\mid q}1/p=O(\log r)$。乘回 $\log(N-qk)\le L$，得 (G2)。

取 $t=1$ 并加权、合并 $O(L)$ 个尺度得第 1 条。对 $\omega(k)>J$，再乘 $t^{-J}$。取 $a>b,\ t=a/b$，则
\[
 T^*_{(J,\infty)}
 \ll N L^{1+a\log(eb/a)+o(1)}.                                  \tag{G3}
\]
在这个符号中最大值仍保留。上述证明实际控制了逐解正量。它也给出任何乘性权进一步限制 $W(q)<K$ 时的减项，但不能无条件在 $T$ 中把 $W(q)<K$ 添进去。


## 3　超平方根模数的真均值

取 $\sqrt N L^{B_A}\le Q$, $2Q\le N^\beta$，$X=N/Q$，$I\subset(Q,2Q]$ 任意区间。令
\[
 C_D=\prod_{p\nmid D}\left(1-\frac1{p(p-1)}\right),\qquad
 \ell_I(k)=\operatorname{length}(I\cap(0,N/k)).
\]
若 $D$ 偶则 $C_D\asymp1$。对任意 $A$，$B_A$ 充分大，每个充分大的 $N$ 有
\[
 \sum_{1\le k<X}
 \left|
 \sum_{\substack{q\in I,\ qk<N\\ (q,kN)=1}}\mu^2(q)\Lambda(N-qk)
 -1_{(k,N)=1}\ell_I(k)C_{Nk}
 \right|\ll_A NL^{-A}.                                         \tag{G4}
\]
可允许 $I=I_k$ 逐 $k$ 选择，即对每个 $k$ 自己的任意子区间取上确界。这不允许模数上的任意相位。

证明。若 $p\mid (k,N)$ 或 $p\mid(q,N)$，则非零项的 $n=N-qk$ 是底数整除 $N$ 的素数幂，按 $n$ 及其 $N-n$ 的约数计数共 $N^{o(1)}$。故只算 $(k,N)=1$，暂去掉 $(q,N)=1$。将 $\mu^2(q)$ 展开为 $b^2\mid q$ 的 Möbius 和，截到 $b\le T=L^{A+6}$，尾部总量 $\ll NL/T$。可直接限 $(b,kN)=1$，其中与 $N$ 不互素处额外乘约数权仍无害。将 $1_{(q,k)=1}$ 展开为 $\sum_{d\mid(q,k)}\mu(d)$。每个 $b,d$ 对应 $n\equiv N\bmod kb^2d$，可逆且模数 $\le N^{O(1)}$。由 Dirichlet GRH，模 $h\le N^{O(1)}$ 的任一可逆类在 $[1,N]$ 内任意实区间之 $\Lambda$ 和为区间长度除以 $\varphi(h)$ 加 $O(\sqrt N L^{C_*})$。此处只用 F1_R4_far.md (F4.6) 的对数导数 Perron 证明，在去真幂前作特征正交平均，$C_*$ 绝对固定。因此总误差
$\ll T\sqrt N L^{C_*}\sum_{k<X}\tau(k)\ll T X\sqrt N L^{C_*+1}$
合格。

主项里
\[
 \varphi(kb^2d)=\varphi(k)\varphi(b^2)d,\qquad
 \sum_{d\mid k}\mu(d)/d=\varphi(k)/k .
\]
故 $n$ 区间长度 $k\ell_I(k)$ 恰恢复 $\ell_I(k)$，$b$ 和延长至无穷产生 $C_{Nk}$，尾和 $\ll \sum_{b>T}\tau(b)/b^2\ll (\log T)/T$。这就证明 (G4)。

对 $I=(Q,2Q]$，写 $\ell_I(k)=Q\psi(k/X)$，其中
\[
 \psi(u)=\begin{cases}1&0<u\le1/2,\\1/u-1&1/2<u<1,\\0&u\ge1.\end{cases}
 \quad \widehat\psi(s)=\int_0^\infty \psi(u)u^{s-1}du
         =\frac{1-2^{1-s}}{s(s-1)}\quad(\Re s>0).
\]
$\widehat\psi(1)=\log 2$。定义有限多项式
\[
 P(z)=\sum_{\substack{k<X,\ (k,N)=1\\ W(k)<K}}
 \mu^2(k)\,C_{Nk}\,z^{\omega(k)}\psi(k/X).
\]
将逐模和乘实相位 $\mu(q)$ 再合并，用 (G4) 和三角不等式，得到
\[
 T_{\mathcal J}(Q,2Q]\ \ge\
 (\log Q)\left(Q\left|\sum_{j\in\mathcal J}(-1)^j[z^j]P(z)\right|
                           -O_A(NL^{-A})\right).                 \tag{G5}
\]
误差与 $\mathcal J$ 无关。这里外部加权绝对值用 $\log Q$ 下界后才取相位。

## 4　所需的带限制 Dirichlet 级数估计

为说明复参数和随 $N$ 变的素数带都可用，给出 Mellin 推导。设 $g_p=(1-1/(p(p-1)))^{-1}$（$p\ge3$），$S_X=\log\log X-\nu_N=S_*+O_\beta(1)$。固定任意圆盘 $|z|\le D$。存在解析函数 $G_N(z)$，在每个固定圆盘上一致有界，在每个固定正实紧区间上有一致正下界，并有
\[
 P(z)=\frac{C_N X\log 2}{\log X}\ r^{K-1}\, e^{S_X z}
                 \left(G_N(z)+O_D(L^{-c})\right)                \tag{G6}
\]
其中 $c>0$ 仅需依赖 $\theta$，且
\[
                         P(-1)\ll_A X L^{-A}\qquad(A>0).        \tag{G7}
\]
误差函数按 (G6) 定义，亦为 $z$ 的解析函数。下文证明中 $K=1$ 时 $r^{K-1}=1$。

在 $\Re s>1$ 写 Dirichlet 级数为 $C_N\zeta(s)^z H_N(s,z)$，枝取 Euler 乘积。令 $\mathcal E=\mathcal P\cup\{p:p\mid N\}$。具体有
\[
\begin{split}
 H_N(s,z)&=\prod_{p\notin\mathcal E}(1+g_p z p^{-s})(1-p^{-s})^z
            \prod_{p\in\mathcal E}(1-p^{-s})^z\,D_N(s,z),\\
 D_N(s,z)&=\sum_{\substack{\mathcal I\subset\{1,\ldots,s_N\}\\|\mathcal I|<K}}
      \prod_{i\in\mathcal I}
        \left(\prod_{p\in\mathcal P_i}(1+g_p z p^{-s})-1\right).
\end{split}
\]
$\mathcal I$ 恰是占用带的集合。外部无限积局部因子为 $1+O_D(p^{-2\Re s}+p^{-2-\Re s})$，故在 $\Re s\ge3/4$ 一致解析有界（有限个小素数因子允许零）。设 $\eta=L^{-(1+\theta)/2}$。在 $\Re s\ge1-\eta$，$p\in\mathcal P$ 时 $p^\eta=1+o(1)$，各带质量有界，故 $D_N\ll_D r^{K-1}$。另对 $p\mid N$ 在 $p=L^2$ 切开，得 $\sum_{p\mid N}p^{-1+\eta}\ll\log r$。从而整个 $H_N\ll_D L^{O_D(1)}$。在 $|s-1|\le2\eta$ 更有
\[
 e^{z\nu_N}H_N(s,z)=e^{z\nu_N}H_N(1,z)+
             O_D\big(r^{K-1}|s-1| L^\theta\big).
\]
这是对两段素数积分别求导。禁用部分对数导数由 $\sum_{p\in\mathcal E}(\log p)p^{-1+2\eta}\ll L^\theta+\log L$ 控制，$D_N$ 内每带乘积直接逐因子求导，无需对可能为零的因子取对数。由 $2\eta L^\theta=o(1)$ 得到该式。

在 $1+1/L$ 直线上用 $\widehat\psi$ 反演，截到 $|t|\le L^B$ 的误差为 $O_D(X L^{O_D(1)-B})$，因为绝对级数有此固定对数幂上界而 $\widehat\psi\ll(1+|t|)^{-2}$。在矩形内把 $(s-1)\zeta(s)$ 取解析对数。对 $|t|\ge2$ 及 $\sigma\ge1-\eta$ 的移线带，$\log\zeta$ 的连续分支由 F1_proof.md (4) 的三圆证明给出
$\ll(\log(2+|t|))^\alpha+O(1)$，某 $\alpha<1$（在 $\sigma\ge3/4$ 使用固定半径余量）。必要时对 $(s-1)\zeta(s)/(s+1)$ 先用三圆，另加有界的 $\log((s+1)/(s-1))$。所以水平边在上述多对数高度均可通过增大 $B$ 压到 $O_D(XL^{-A})$。直线 $1-\eta$ 上的代价 $\ll X e^{-\eta\log X} L^{O_D(1)}$，同样任意小。若 $z=-1$，$1/\zeta$ 在 1 处延拓为零，完全没有割线项，这已经证明 (G7)。

一般 $z$ 只余从 $s=1-\eta$ 到 1 的割线上下沿及半径 $1/\log X$ 的绕行。在其上
\[
 \widehat\psi(s)\big((s-1)\zeta(s)\big)^z H_N(s,z)
 =e^{-z\nu_N}\left[
   (\log 2)e^{z\nu_N}H_N(1,z)
   +O_D\big(r^{K-1}|s-1|L^\theta\big)\right].
\]
置 $v=(s-1)\log X$，$X^s=Xe^v$。主项积分 $ (2\pi i)^{-1}\int e^v v^{-z}dv=1/\Gamma(z)$，两尾延至无穷误差指数小。此等式在 $\Re z<1$ 先让小圆半径趋零，算两岸跳跃为 $\sin(\pi z)\Gamma(1-z)/\pi$，再由欧拉反射式和解析延拓得到，取正实 $v$ 上实对数。误差积分相对 (G6) 的前置因子至多 $O_D(L^\theta/\log X)$，因为固定圆盘上半径 1 的圆及两条负半轴上 $\int |e^v|\,|v|^{1-\Re z}|dv|$ 一致有界。此前的任意精度误差同样可吸收。于是
\[
 G_N(z)=\frac{e^{z\nu_N}H_N(1,z)}{r^{K-1}\Gamma(z)}
\]
满足 (G6)。对固定 $0<d\le z\le D$，外部无限积有一致正下界，且 $D_N(1,z)\gg_{d,D}r^{K-1}$，只取 $K-1$ 带且利用每带倒数和的下界即可。因此 $G_N$ 具有所述性质。


## 5　交错和的末项效应

固定 $0<a_0<a_1<\infty$，一致地对 $a_0 r\le J\le a_1 r$，
\[
 \sum_{j\le J}(-1)^j[z^j]P(z)
 =(-1)^J \frac{C_N X\log 2}{\log X}\,
       r^{K-1}\frac{S_X^J}{J!}
  \left(\frac{G_N(J/S_X)}{1+J/S_X}+O(r^{-1})\right).             \tag{G8}
\]
因为 $P(-1)$ 为任意对数精度小量，$P(z)/(1+z)$ 看似有极点的障碍可完整去掉。具体令
\[
 U(z)=\frac{P(z)-P(-1)}{1+z}.
\]
在大于 $a_1/b+3$ 的一个固定圆盘上，把 $U$ 除以 (G6) 中 $G_N$ 之前的所有因子。所得 $D_N^*(z)$ 为解析函数，由 (G6)、(G7) 及最大值原理在整个圆盘一致有界。对正实 $z$ 的紧区间，则
$D_N^*(z)=G_N(z)/(1+z)+O(L^{-c})$。
现用以下直接的系数引理。若 $D(z)=\sum d_i z^i$ 在半径 $R$ 圆盘上有界，$0<J/S\le R'<R$，则
\[
 [z^J]e^{Sz}D(z)=\frac{S^J}{J!}
 \left(D(J/S)+O_{R,R'}(\|D\|_\infty/J)\right).
\]
因 $|d_i|\le\|D\|_\infty/R^i$，而 $0\le1-\prod_{u=0}^{i-1}(1-u/J)\le i(i-1)/(2J)$ 对 $i\le J$ 成立，$i>J$ 的尾部为几何级数。将其用于 $D_N^*$，最后加回 $P(-1)$，即证 (G8)。孤立 $j=J$ 的式子将括号中的 $1+J/S_X$ 换成 1 即可。

若 $J=j_0\ge1$ 固定，在零点附近将 (G6) 的 $G_N$ 展开。$1/\Gamma(z)=z+O(z^2)$，外部无限积在 0 处为 1。记 $T_i=\sum_{p\in\mathcal P_i}g_p/p$，用 $e_h(T_i)$ 表示第 $h$ 个基本对称多项式，$e_0=1$。则
\[
 [z^J]P(z)=\frac{C_N X\log 2}{\log X}
 \left[\sum_{h=0}^{\min(K-1,J-1)}
       e_h(T_i)\frac{S_X^{J-1-h}}{(J-1-h)!}
       +O_{J,K}(r^{J-2})\right].
\]
对于 $D_N$ 中含 $h$ 个带的项，零点至少 $h$ 阶，首项为 $e_h(T_i)z^h$。再高一个固定阶的系数仍只 $O_{J,K}(r^h)$，故降一幂。由 (G6) 的解析误差在半径 $1/r$ 上提取系数，损 $O(r^J)$ 亦可吸收。$[z^0]P$ 只有 $k=1$。于是交错累计到 $J$ 时，前面的所有阶只合计 $O(Xr^{J-2}/L)+O(1)$。这给出固定阶的下界。

对任意 $1/2<\beta_1<\beta_2<\beta$，在 $[N^{\beta_1},N^{\beta_2}]$ 有 $\asymp L$ 个不交二进块。(G5) 取 $A$ 充分大，(G8) 括号有正下界，$S_X^J\asymp S_*^J$。合并各块，并用 (G7) 处理 $j>J$ 的总和，即得 (G1)。$J=\lfloor a_*r\rfloor,\ N=2^v$ 时 $\lambda_N=\log2$，用 Stirling 展开即可得 §1 的临界次级下界。这些下界先在各模数合并所有允许的 $j$，随后才取模，避免了用正质量下界去冒充交错和的下界。

另一个后果是，若把 $a_0r\le j\le a_1r$ 中的相邻两片直接相减，且 $J/S_X$ 与 1 保持固定距离，按 (G8) 的孤立版，两片的均值比趋近 $S_X/J$（误差 $O(1/r)$）。故相邻数目一一配对也不能普遍把真权主项消去。

## 6　允许逐 $j$ 合并的正确中心

这里给出一个可显式计算的选择。写
\[
 \mathfrak S(N)=2\prod_{p>2}(1-(p-1)^{-2})\prod_{\substack{p\mid N\\p>2}}\frac{p-1}{p-2},
 \quad f(u)=\prod_{\substack{p\mid u\\p>2}}\frac{p-1}{p-2},
 \quad \mathfrak M_N(q,k)=\mathfrak S(N) f(qk).
\]
只在 $\mu^2(qk)=1,\ (qk,N)=1$ 上用这个主项，其余取零。$\mathfrak M_N(q,k)\ll L^{O(1)}$。非互素 $k$ 的真和总计仅 $N^{o(1)}$。以下有两项性质。

**第一，逐个模数的整个奇偶和自动抵消。** 对 $q\le N^\beta,\ (q,N)=1$，一致有
\[
 \max_{I\subset[1,N/q]}
 \left|\sum_{\substack{k\in I,\ (k,qN)=1\\W(k)<K}}
            \mu(k)\mathfrak M_N(q,k)\right|
 \ll_A (N/q)L^{-A}\qquad(A>0).                                \tag{G9}
\]
这里 $I$ 是任意区间。固定 $q$ 可提出 $\mathfrak S(N)f(q)$。用 F1_frontier.md (R3) 的带集容斥，需处理
$\mu(k)f(k)1_{(k,qN\Pi)=1}$，$\Pi$ 为若干带内素数的积。把它写成 $\mu(k)1_{(k,qN)=1}$ 与权 $h$ 的 Dirichlet 卷积。对 $p\nmid qN$，$h$ 的局部级数为
\[
 \frac{1-f(p)z}{1-z}=1+(1-f(p))\sum_{v\ge1}z^v
       \quad(p\nmid\Pi),\qquad
 (1-z)^{-1}\quad(p\mid\Pi).
\]
对 $p\mid qN$ 取 1。则 $\sum |h(d)|d^{-1+L^{-\theta}}\ll L^{O(1)}$，因为 $\Pi$ 外非平凡项绝对一阶为 $O(p^{-2+L^{-\theta}})$，$\Pi$ 内 $p^{L^{-\theta}}\le e$。$Z=N/q$，对 $d>\sqrt Z$ 用 Rankin 得相对 $\ll L^{O(1)}e^{-c_\beta L^{1-\theta}}$，对 $d\le\sqrt Z$ 用 GRH 下前稿 (T3) 取模 $qN$ 的主特征，代价至多 $N^{o(1)}Z^{3/4}$。故 (G9) 成立。这里没有把 $\Pi$ 用作多项式模数。

**第二，超平方根方向的逐 $k$ 均值也与真和匹配。** 在 (G4) 范围内，对 $(k,N)=1$ 有
\[
 \sum_{\substack{q\in I,\ qk<N\\(q,kN)=1}}\mu^2(q)\mathfrak M_N(q,k)
 =\ell_I(k) C_{Nk}+O(Q^{2/3}N^{o(1)}).                        \tag{G10}
\]
证明。将 $a(q)=\mu^2(q)f(q)1_{(q,kN)=1}$ 写成 $1*h_0$。$p\nmid kN$ 时 $h_0$ 的局部级数为
$1+(f(p)-1)z-f(p)z^2$，$p\mid kN$ 时为 $1-z$。所以 $\sum |h_0(d)|/d^{2/3}\ll N^{o(1)}$，区间计数与主项尾和合计误差 $\ll Q^{2/3}N^{o(1)}$。密度的局部因子是 $(1-1/p)$ 或 $(1-1/p)(1+f(p)/p)$，前者用于 $p\mid kN$。乘回 $\mathfrak S(N) f(k)$，$p\mid kN$ 的积为 1，$p\nmid kN$ 的积为 $1-1/(p(p-1))$。故主密度为 $C_{Nk}$。

因此定义
\[
 E_{q,j}(y)=
 \sum_{\substack{1\le k<N/q,\ N-qk\le y\\(k,qN)=1,\ \mu^2(k)=1\\
                  W(k)<K,\ \omega(k)=j}}
    (\Lambda(N-qk)-\mathfrak M_N(q,k)).
\]
由 (R2)、(G9)，有同精度的等价式
\[
 T(N)=\sum_{\substack{2\le q\le N^\beta,\ (q,N)=1\\\mu^2(q)=1}}
       \log q\left|\sum_{j\ge0}(-1)^j E_{q,j}(N-1)\right|
       +O_A(NL^{-A}).                                          \tag{G11}
\]
$K$ 按所需精度选定。移动截点版本同理，最大值放在 $j$ 已合并后。固定 $j$ 真权下界和本式没有矛盾。由 (G4)、(G10)，对 $\sqrt N L^{B_A}\le Q,\ 2Q\le N^\beta$ 还得到
\[
 \sum_j\left|\sum_{\substack{Q<q\le2Q\\(q,N)=1}}
            \mu^2(q) E_{q,j}(N-1)\right|\ll_A NL^{-A}.
\]
这是先跨模数合并后才取模，不能与 (G11) 交换顺序。

对主项的正量也有 (G3)。只需在 §2 的筛里撤去素数条件及其 $\Lambda$ 权，只保留 $\mathcal B$ 带禁类，此时直接以 $L^{o(1)}$ 界 $\mathfrak M_N$，因 $\sum_{p\mid Nqk}1/p\ll\log r$。因此一个可行的 F2 接口为
\[
 \sum_{0\le j\le ar}\ \sum_{\substack{2\le q\le N^\beta,\ (q,N)=1\\ \mu^2(q)=1}}
           \log q\, |E_{q,j}(N-1)|=o(N)
       \quad\text{某固定 }a>a_*(1-\gamma).                     \tag{G12}
\]
不需要对 $j$ 超过此范围给新估计。逐片加权误差一致 $o(N/r)$ 即足够，或允许先在 $j$ 上交错合并后直接达到 $o(N)$。只要求固定 $j$、不给可用的增长范围和总损耗，不足以推出 (G12)。如果有的是每个二进模数段不带 $\log q$ 的均匀上界，则逐片 $o(N/(L^2r))$ 足够，$NL^{-2-\delta}$ 更足够。所有这些均是充分门槛，并未在此证明。


参考数值由 $a\log(a/(eb))=1$ 单调二分得到。

| $\gamma$ | $2-\gamma$ | 单纯按 $\omega(k)$ 截断的 $a_*$ |
|---:|---:|---:|
| 0.5 | 1.5 | 2.15957 |
| 0.6 | 1.4 | 1.86093 |
| 0.75 | 1.25 | 1.39310 |
| 0.9 | 1.1 | 0.86440 |
| 0.95 | 1.05 | 0.64327 |
| 0.99 | 1.01 | 0.37937 |
| 0.999 | 1.001 | 0.22618 |

## 7　改进接口，只需中心化无带限制的 $j=o(\log\log N)$

下面的转换不要求 F2 有带限制版本。$E^0_{q,j}(y)$ 表示从 §6 的 $E_{q,j}(y)$ 直接删掉 $W(k)<K$。设 $1/2<\beta<\beta'<1$，$c>2-\gamma$ 固定。定义
\[
 Y=N^{1/r^4},\qquad J=\left\lceil c\,r/\log r\right\rceil .
\]
以下假设蕴含 $T(N)=o(N)$：
\[
 \max_{0\le j\le J}\ 
  \sum_{\substack{2\le q'\le N^{\beta'},\ (q',N)=1\\\mu^2(q')=1}}
  \log q'\, |E^0_{q',j}(N-1)|\ll L^{-A}N.                     \tag{G13}
\]
可取足够大的固定 $A$，下文给出显式选项。若用移动最大值版假设，相应推出 $T^*(N)=o(N)$。若要目标为 $NL^{-D}$，可取 $c>2-\gamma+D$ 并相应放大 $A$。只要使用 (R2) 的既得参数即可将 $c$ 取至略大于 $3/2$。若标记进展到接近 $\gamma=1$，则 $c$ 可取至略大于 1。完全不用 (R2) 时可取 $c>2$，去掉所有 $W$ 限制即可。

**步骤一，大素因子个数的尾。** 记 $k=ab$ 为唯一分解，$p\mid a$ 时 $p\le Y$，$p\mid b$ 时 $p>Y$。此节 $b$ 仅用作整数，不作 $1-\gamma$。于是 $W(k)=W(a)$。断言去掉 $\omega(b)>J$ 的真实、主项两种正量，总账均至多
\[
                         NL^{2-\gamma-c+o(1)}.                 \tag{G14}
\]
按 §2 先去真素数幂和很小的 $n$。固定 $q$，$X=N/q$。若 $\omega(b)>J$，取其最小 $H=J-\lceil\sqrt J\rceil$ 个素因子的积 $d$。由于最小 $H$ 个对数的平均不超过全体平均，有
\[
 d\le X^{H/J}\le X^{1-1/\sqrt J},\qquad
 \sum_{\text{可能的 }d}\frac1d
 \le \frac{(\sum_{Y<p\le N}p^{-1})^H}{H!}=O(L^{-c+o(1)}).
\]
最后使用 $\sum_{Y<p\le N}1/p=O(\log r)$ 及
$H\log H=(c+o(1))r$。固定 $d$，写 $k=dv$。用 §2 的禁带上筛于 $v\le X/d$，$W(v)<K$，另筛去 $N-qdv$ 在 $p\le Z_0$ 上的非素数情形。可设 $(qd,N)=1$，非互素真和已由 §3 处理。两类禁类仍不重合，素数筛缺失部分有 $\sum_{p\mid qd}1/p=O(\log r)$。于是每个 $d$ 贡献
\[
 \ll (X/d)L^{-\gamma+o(1)}+\exp(O(L/r^2))
\]
（已付 $\Lambda$ 的权）。对于主项只筛禁带，结果相同。CRT 误差可逐 $d$ 吸收，因为 $\log(X/d)\gg_\beta L/\sqrt J$。冗余枚举所有 $d$ 正向上界即可。乘 $\log q$ 并对 $q$ 求和得 (G14)。

**步骤二，准确移入模数。** 此后保留 $\omega(b)\le J,\ W(a)<K$。因 $b$ 为粗数，原和中 $W$ 的限制已完全落在 $a$ 上。现在对每个这样的 $a$，在 $b$ 上写
\[
  1_{\forall p\mid b,\ p>Y}
      =\sum_{\substack{d\mid b\\p\mid d\Rightarrow p\le Y}}\mu(d).
\]
展开后 $b$ 暂时可含小素因子，这时仍只检查 $W(a)<K$，绝不能重新检查 $W(ab)<K$。令 $b=dk',\ e=ad,\ q'=qe$。全程只取 $q',k'$ 平方自由、$q'k'$ 与 $N$ 互素且 $(q',k')=1$。故 $\omega(b)=\omega(d)+\omega(k')$，$qk=q'k'$。真和的 $\Lambda$、中心 $\mathfrak M$、移动条件均逐项不变。对固定 $q$，原来的带符号中心化和（符号为 $\mu(k)$）精确等于
\[
 \sum_{\substack{e<N/q,\ p\mid e\Rightarrow p\le Y\\
                  (e,qN)=1,\ \mu^2(e)=1}}
   \sum_{j=0}^J(-1)^j B_j(e)E^0_{qe,j}(y),
 \qquad
 B_j(e)=\sum_{\substack{ad=e,\ W(a)<K\\ \omega(d)\le J-j}}\mu(a).   \tag{G15}
\]
确实 $\mu(a)\mu(d)\mu(k')\mu(d)=\mu(a)(-1)^j$。这里 $E^0$ 的定义自然延长到 $qe<N$。仅需 $W(a)<K$ 的原因是，当 $b$ 含小素因子时，在移入模数之前同一 $a,b$ 下的权本来就被容斥消掉。公式没有要求 $E^0$ 的估计能处理最小素因子截断。

取固定 $\lambda=\beta'-\beta$。$e>N^\lambda$ 的展开尾，即使舍弃符号且按 $L^{O(1)}$ 控制被加项，也有
\[
 \sum_{\substack{e>N^\lambda,\ \mu^2(e)=1\\p\mid e\Rightarrow p\le Y}}
   \frac{2^{\omega(e)}}e
 \le e^{-\lambda r^4}
       \prod_{p\le Y}(1+2p^{-1+1/\log Y})
 \ll \exp(-\lambda r^4+O(r)).
\]
按 $N/(qe)$ 计 $k'$ 并求 $q$ 后任意小。余下 $q'\le N^{\beta'}$，每个 $j$ 的总重数至多
\[
 \sum_{e\mid q'}|B_j(e)|\le3^{\omega(q')}.
\]
$\omega(q')>20r$ 的部分任意固定精度可通过加大 20 处理。具体地，对目标 $o(N)$，
\[
 \sum_{\substack{q'\le N^{\beta'}\\\omega(q')>20r}}
       \frac{\mu^2(q')3^{\omega(q')}}{q'}
 \le 2^{-20r}\prod_{p\le N}(1+6/p)\ll L^{6-20\log 2}.
\]
真权加主项总计逐 $q'$ 粗界 $O(NL/q')$，$\log q'\le L$，所以此尾已足够。其余 $3^{\omega(q')}\le L^{20\log 3}$，故 (G13) 取 $A=23$ 即可。此证在移动版本中允许多种 $q$ 对应同一 $q'$ 时原先的 $y_q$ 完全不同，只需对每个 $E^0_{q',j}$ 取最大值。结合 (G11) 和 (G14) 得到所述结论。


### 7.1　(G13) 所需对数精度的改进

$A=23$ 是便于复核的粗界。实际足够
\[
   A>\rho_b:=\inf_{t>1}\frac{1+b(2^t-1)}{t-1},
             \qquad b=1-\gamma .                              \tag{G16}
\]
例如 $\gamma=0.5,0.75,0.9,0.99$ 时分别为 $2.20488,1.37497,0.81226,0.32054$（取略大值）。这些为整个含 $\log q'$ 平均的精度，若换成单个二进段无权的统一精度，需额外预留 2 个对数幂。

证明。仍先删 $\omega(q')>20r$。此后 $d\mid q',\ \omega(d)\le J$ 的可能数至多
$\sum_{i\le J}\binom{\lfloor20r\rfloor}i=L^{o(1)}$。故 $\sum_{e\mid q'} |B_j(e)|\le L^{o(1)}M(q')$，其中
\[
 M(q')=\#\{a\mid q':P^+(a)\le Y,\ W(a)<K\},\qquad P^+(1)=1 .
\]
固定 $t>1$。枚举 $a$ 允许占用的 $\le K-1$ 条带，对应的可用素数集合 $\mathcal A$ 为 $p\le Y$ 扣去其余带，质量 $\sum_{p\in\mathcal A}1/p\le br+O_K(1)$。枚举数为 $L^{o(1)}$，每项可能的 $a$ 数量至多 $2^{\omega_{\mathcal A}(q')}$，故
\[
 \sum_{q'\le N}\frac{\mu^2(q')M(q')^t}{q'}
 \ll L^{o(1)}\max_{\mathcal A}
      \prod_{p\le N}\left(1+\frac{1+(2^t-1)1_{\mathcal A}(p)}p\right)
 \ll L^{1+b(2^t-1)+o(1)} .
\]
另一方面，除去总计 $N^{1/2+o(1)}$ 的高次素数幂与很小的 $n$ 后（可带固定次约数权），每个 $q'\le N^{\beta'}$ 有
\[
 \sum_{0\le j\le J}\max_{y<N}|E^0_{q',j}(y)|
     \ \ll\ (N/q') L^{-1+o(1)}.
\]
给出正量证明。固定 $u$ 为 $k'$ 的所有 $p\le Z_0$ 的不同素因子之积。则 $\omega(u)\le J$，
$\sum_u1/u\le\sum_{i\le J}(r+O(1))^i/i!=L^{o(1)}$。写 $k'=uv$，对 $p\le Z_0,\ p\nmid u$ 禁止 $p\mid v$。真权再禁止 $p\mid N-q'uv$。$p\mid u q'N$ 可直接跳过，两类的剩余密度分别为 $L^{-1+o(1)}$ 与 $L^{-2+o(1)}$。用 §2 偶阶筛，CRT 余项加上枚举 $u\le Z_0^J=N^{o(1)}$ 的代价仍为 $N^{o(1)}$。付真权 $L$ 或中心 $L^{o(1)}$，正好得该界。

在 (G15) 中 $M(q')>L^\rho$ 的部分总量因此至多
$NL^{1+b(2^t-1)-(t-1)\rho+o(1)}$。若 $A>\rho_b$，选 $\rho_b<\rho<A$ 并取合适 $t$，则这部分为 $o(N)$，其余部分由 (G13) 得 $NL^{\rho-A+o(1)}$。这证明了 (G16)。极小点由
$b2^t((t-1)\log2-1)=1-b$ 唯一确定。


## 8　把中心化条件精确换成 Type II，逐 $j$ 误差仍可测

本节给出一条独立于 (G4) 的解释，说明 (G13) 的中心从何而来。设 $U=V=N^{1/5}$，$\mathcal V=\mu_{>U}*\Lambda_{>V}*1$，且 $qk<N$。保持 $\mu^2(qk)=1,\ (qk,N)=1$。令 $\mathcal C$ 为无限制、$W(k)<K$ 或 $W(k)\ge K$ 中任一种，$K$ 任意固定。则在 Dirichlet GRH 下，任意 $\beta'<1$ 和 $A>0$ 有
\[
\begin{split}
 &\sum_{j\ge0}\sum_{\substack{q\le N^{\beta'},\ (q,N)=1\\\mu^2(q)=1}}
   \max_{y<N}\left|
     \sum_{\substack{k<N/q,\ (k,qN)=1\\\mu^2(k)=1,\ \omega(k)=j\\
                   k\in\mathcal C,\ N-qk\le y}}
      \big\{\Lambda(N-qk)-\mathfrak M_N(q,k)-\mathcal V(N-qk)\big\}
    \right| \ll_A NL^{-A}.                                     \tag{G17}
\end{split}
\]
这条结论不依赖命题 A。尤其 (G13) 中 $E^0$ 可直接换成相同支撑上的 $\mathcal V$ 真和。该替换保留 $(qk,N)=1$，不允许在 $\mathcal V$ 上单独删掉这一条件。如果只拿到原始 $\Lambda$ 的真和，§5 的大主项确实存在。

### 8.1　非主特征

先记 $u_z(k)=\mu^2(k) z^{\omega(k)},\ |z|\le1$。对非主特征 $\chi$，模数和 $|t|$ 均为 $N$ 的固定多项式量级，$X\le N$，有
\[
          \sum_{k\le X}u_z(k)\chi(k)k^{it}\ll_\epsilon N^\epsilon\sqrt X .
                                                                    \tag{G18}
\]
事实上其 Dirichlet 级数是
\[
 L(s-it,\chi)^z
 \prod_p(1+z\chi(p)p^{-s+it})(1-\chi(p)p^{-s+it})^z.
\]
乘积在 $\Re s\ge1/2+\delta$ 一致绝对收敛并有界。由前稿 F1_proof.md (4) 的三圆论证，非主 $L$ 在此半平面取自 Euler 乘积的对数，对多项式高度为 $O_\delta(L^{\alpha_\delta})$，某 $\alpha_\delta<1$。所以第一因子为 $N^{o(1)}$。半整数截点 Perron 取高 $N^4$，移至 $1/2+\delta$，再取 $\delta$ 充分小，得 (G18)。将 $\chi$ 乘以一个多项式模数的主特征仍非主，可将额外互素限制并入。这里不能接着让 $\chi$ 取主特征，主特征需单算。

具体令 $D=N^{2/5},\ |c_h|\le L^C$，将 (G17) 花括号替成
\[
 \sum_{\substack{h\le D\\(h,N)=1}}c_h
  \left(1_{h\mid N-qk}-\frac{1_{(h,qk)=1}}{\varphi(h)}\right).       \tag{G19}
\]
断言同一结论成立。$j$ 至多 $O(L)$ 个，只需对每个 $j$ 分别算。用单位圆上系数提取换成 $u_z(k)$，外部相位及每个 $q$ 的端点可先固定，损失 $O(L)$ 可承受。无限制时不用带集。对 $W<K$ 和 $W\ge K$，仿 F1_frontier.md (R3) 只需做 $1_{(k,\Pi)=1}$，$\Pi$ 为若干整带之积。此时精确地
\[
 u_z(k)1_{(k,\Pi)=1}
  =\sum_{\substack{a\mid k\\p\mid a\Rightarrow p\mid\Pi}}
      (-z)^{\Omega(a)}u_z(k/a),
\]
$\Omega$ 数重数。这是局部多项式 $1+zX$ 的倒数展开。取
$0<\lambda<\min(1/5,1-\beta')$，$a>N^\lambda$ 由 §6 的 Rankin 界及固定次约数矩任意省。详言之，此时 $qk$ 有一个这样的大因子，合格的 $qk$ 数目 $\le NL^{O(1)}e^{-c_\lambda L^{1-\theta}}$，每个 $qk$ 的总权至多
$L^{O(1)}\tau(qk)^2(1+\tau(N-qk))$，Cauchy 即可。

固定 $a\le N^\lambda$，只保留 $(a,qN)=1$。对 $k=aw$ 展开 $(w,q)=1$ 为 $\sum_{b\mid(w,q)}\mu(b)$。令 $w=bv,\ q=bu$，则
$u_z(bv)=u_z(b)u_z(v)1_{(b,v)=1}$。固定 $q\asymp Q$，有 $u\asymp Q/b,\ v\le Z\asymp N/(abQ)$，$v$ 上含 $(v,bN)=1$。对 (G19) 展开乘法特征，因 $(h,N)=1$ 主特征恰好消失。其余特征的变量为 $\chi(ab^2uv)$。半整数截点 Perron 分离 $v$ 的上下端点，端点与 $h$ 无关，$v$ 和由 (G18) 得 $N^{o(1)}\sqrt Z$。每个频率对 $u$ 的相位和截点权模长为 $O(1)$，绝对积分损 $O(L)$。这一步与 F1_TypeII.md §1.2 相同。

把 $h=fr$ 按导子 $r\asymp R$ 分组。$u$ 上的额外限制 $(u,f)=1$ 只依赖固定的 $f$。乘法大筛 (T2) 与 Cauchy 给每组
\[
 \ll N^{o(1)}\frac{\sqrt Z}{f}\sqrt{(R^2+2Q/b)\,2Q/b}
 \ll \frac{N^{1/2+o(1)}}{bf\sqrt a}(R+\sqrt Q).
\]
求和 $R\ll D/f,\ f,b,\ a\le N^\lambda$（仅 $a$ 受 $N^\lambda$ 所限），以及 $Q$ 和带集、系数提取，总计
$N^{1/2+\lambda/2+o(1)}(D+N^{\beta'/2})$，有固定幂省。这证明 (G19) 的声明。若再乘 $\log(N-qk)$，对每个 $q,j$ 分部求和仍足够。

### 8.2　主特征

$(qk,N)=1$ 保证 $n=N-qk$ 与 $N$ 互素，整除和可限 $(h,N)=1$。对偶数 $R=Nqk$ 及其固定多项式量级的倍数，置
\[
 A_R(x)=\sum_{\substack{d\le x\\(d,R)=1}}\frac{\mu(d)}{\varphi(d)},\qquad
 F_R(s)=\sum_{(d,R)=1}\frac{\mu(d)}{\varphi(d)d^s}
              =\zeta(1+s)^{-1} H_R(s),
\]
\[
 H_R(s)=\prod_{p\mid R}(1-p^{-1-s})^{-1}
         \prod_{p\nmid R}
          \frac{1-p^{-s}/(p-1)}{1-p^{-1-s}}.
\]
$H_R(0)=\mathfrak S(R)$。若 $H_R=\sum h(v)v^{-s}$，则
$\sum |h(v)|v^{1/4}\ll N^{o(1)}$。事实上后一个乘积的局部非平凡绝对和 $\ll p^{-7/4}$，前一个乘积取对数 $\ll\sum_{p\mid R}p^{-3/4}=o(L)$。由 GRH 下 T3 在主特征的版本及分部求和，$\sum_{m\le T}\mu(m)/m\ll T^{-1/4}$，因为延至无穷的值 $1/\zeta(1)=0$。故卷积得 $A_R(x)\ll N^{o(1)}x^{-1/4}$。沿实轴令 $s\to0^+$ 并分部求和，有
\[
 -\sum_{\substack{d\le U\\(d,R)=1}}\frac{\mu(d)\log d}{\varphi(d)}
     =F_R'(0)+O(N^{o(1)}U^{-1/4})
     =\mathfrak S(R)+O(N^{o(1)}U^{-1/4}).
\]
所以 $\mu_{\le U}*\log$ 的主特征为
$\mathfrak S(R)+O(N^{o(1)}U^{-1/4})$，$\log n$ 项由 $A_R(U)$ 吸收。因 $(qk,N)=1$，$\mathfrak S(R)=\mathfrak M_N(q,k)$。对 $\ell=p^\nu\le V,\ (p,R)=1$，
\[
 \sum_{\substack{d\le U\\(d,R)=1}}\frac{\mu(d)}{\varphi(d\ell)}
  =\frac{(1-1/p)A_R(U)+p^{-1}A_{pR}(U)}{\varphi(\ell)} .
\]
这是把 $p\mid d$、$p\nmid d$ 分开，故 $\mu_{\le U}*\Lambda_{\le V}*1$ 的主特征乘回 $\Lambda(\ell)$ 并求和仍有固定幂省。两项都满足 (G19) 的系数上界。$\Lambda_{\le V}$ 本身总计仅 $N^{1/5+o(1)}$。由完整 Vaughan 恒等式，得 (G17)。

### 8.3　标记部分已允许逐 $j$ 先取模

在命题 A 已有参数下，对 $W(k)\ge K$，(G17) 中直接把花括号换成 $\Lambda-\mathfrak M_N$ 后仍成立，只需依精度取 $K$。理由是 F1_moments.md §2 取 $k=ab$，$a$ 来自 $K$ 个不同带各一个素数。排除带素数平方后，$\omega(k)=K+\omega(b)$，$(k,N)=1$ 只需检查 $(b,N)=1$。固定 $j$ 后，这两个条件只会改写其 (2) 的 $g(h)$，仍有 $|g(h)|\le\tau(h)$，而 $\mu(qk)$ 符号可乘 $\mu(q)(-1)^j$ 去掉。$O(L)$ 个 $j$ 的损失可预付，平方例外仍由原稿 §2 控制。对 $W(k)\ge K$ 的中心化逐 $j$ 误差这就给出任意精度。保留 $k$ 的所有超过 $\max\mathcal P$ 的素因子组成的整数所满足的任意附加筛选，也可对命题 A 的 Type II 部分用同一理由。本文未在 (G17) 的非主特征上使用这种任意附加筛选。

