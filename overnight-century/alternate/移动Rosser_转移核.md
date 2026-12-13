# 移动 Rosser 下界与两个精确转移核

2026-12-12 UTC，作者稿。沿用 Century 的 $L=\log N$、$P(n)=1_{n\ {\rm 素}}\log n$ 和 $\mathfrak S(N)$。假设 Dirichlet GRH。由 [hardstep/03](../hardstep/03_正幂自由商的下界筛恒等式.md) 的偶前缀条件得到启发。这里将筛限改成所筛整数的平方根，并把每一条余类上的下限随 $d$ 移动。以下与[续稿](./移动Rosser_标记下界.md)合读。只得到充分条件，所需的真实余类素数误差没有证明。

## 1　目标只保留一项普通 AP 误差

固定 $0<3\beta<\kappa<\theta<1/2$，置
\[
 Q=\exp(L^\beta),\qquad J=2\lceil(\log L)^2\rceil+1.
\]
对平方自由 $d=p_1\cdots p_k$，按 $p_1>\cdots>p_k$ 排序，写 $E_i=p_1\cdots p_i$。定义 $T_1=1$，$d>1$ 时
\[
 T_d=\max\left(\{1,p_1^2/d\}
   \cup\{E_i p_i^2/d: i\le k,\ i\ {\rm 为正偶数}\}\right). \tag{R1}
\]
下文带 $\mu(d)$ 的和只取平方自由 $d$。写
\[
 \mathcal E(N)=
 \sum_{\substack{\sqrt N/L^{10}<d\le N/Q\\(d,N)=1}}\mu(d)
 \left\{
   \sum_{T_d\le q<N/d}P(N-dq)
    -\frac d{\varphi(d)}(N/d-T_d)_+
 \right\}. \tag{R2}
\]
内层遍历全部正整数 $q$，没有互素、粗糙或 Möbius 条件。这里 $q$ 的左端依 $d$ 而定，$d\le N/Q$ 保证名义长度 $N/d\ge Q$，不保证 $N/d-T_d$ 很长。若要严格从 $q\ge Q$ 起，可在本稿末节按相同费用删 $q<Q$。

本稿及续稿合计主张存在 $c_{\kappa,\theta}>0$，对每个充分大的偶数有
\[
 \boxed{\quad
 \sum_{\substack{p<N\\p\ {\rm 素}}}P(N-p)
 \ \ge\ \mathcal E(N)+c_{\kappa,\theta} N L^{\kappa-2}/J .
 \quad} \tag{R3}
\]
故只需普通 AP 在这一组特定有符号权下满足 $\mathcal E(N)\ge-o(N L^{\kappa-2}/J)$。例取 $\kappa=.45,\ \beta=.14$，要求误差 $o(N/(L^{1.55}(\log L)^2))$。这与固定正幂自由商结论有区别。$Q$ 是次幂量，不能取成 $N^\epsilon$。目前没有推到 $4\cdot10^{18}$ 的显式起点。

## 2　移动筛的精确奇层支撑

对每个 $n\ge1$，令
\[
 F(n)=\sum_{d\mid n}\mu(d)1_{n/d\ge T_d}.
\]
定义 $K(n)$ 为满足以下条件的有序递减素数列 $p_1>\cdots>p_j$ 的个数。长度 $j\ge2$ 为偶数，$E_j\mid n$，$p_1\le\sqrt n$，$p_j=P^-(n)$，且
\[
 E_i p_i^2\le n\quad(0<i<j,\ i\text{ 偶}),\qquad E_jp_j^2>n.
\]
则
\[
 F(n)=1_{n=1}+1_{n\ {\rm 素}}-K(n),\qquad
 K(n)>0\Longrightarrow \Omega(n)=j+1\ \text{为奇数}. \tag{R4}
\]
先对 $p\le\sqrt n$ 的素因子作完整容斥。违规除数按首次不满足偶前缀不等式的列分组，列长为偶数，剩余可选位置恰为小于 $p_j$ 的不同素因子。故每个违规列只在 $p_j=P^-(n)$ 时有净值 1，证明第一式。再写 $n=E_j l$。因 $l<p_j^2$ 且 $l$ 的素因子都至少是 $p_j$，故 $l=1$ 或是素数。若 $l=1$ 且 $j=2$，有 $p_1>\sqrt n$；若 $l=1$ 且 $j\ge4$，则 $E_{j-2}p_{j-2}^2>n$。因此 $l$ 必为素数，可以与列中某一素数重复。全程没有要求 $n$ 平方自由。

## 3　反向增长与调和质量

固定 $q_0\ge1$。若 $T_d\le q_0$，可将条件等价地改写为
\[
 p_i\le q_0\prod_{r>i}p_r\quad(i\text{ 奇}),\qquad
 p_i^2\le q_0\prod_{r>i}p_r\quad(i\text{ 偶}). \tag{R5}
\]
奇数 $i=1$ 是原条件，$i\ge3$ 时由
$p_i^2\le p_{i-1}^2\le q_0 p_i\prod_{r>i}p_r$ 得到。现从最小素数向上生长。当前参数 $u$ 为 $\log q_0$ 加上已选素数的对数和，$t$ 为上一个选出的素数的对数，要求新选的素数 $p$ 满足
\[
 t<\log p\le c_\sigma u,\qquad c_A=1,\quad c_B=1/2 .
\]
其中 $A$ 表即将选奇位置，$B$ 表即将选偶位置，二者交替。选后 $u'=u+\log p,\ t'=\log p$。最高位置总是在 $A$ 选出。约定 $r=t/u>0$，定义
\[
 f_A(r)=\frac{(1-r)^2}{r}\ (0<r\le1),\qquad
 f_B(r)=\frac{1-2r}{r}\ (0<r\le1/2)
\]
并在各自定义域右方延零。直接积分给出两条精确式
\[
 \begin{aligned}
 \int_r^1(1+v)f_B\left(\frac v{1+v}\right)\frac{dv}{v}
     &=\int_r^1(v^{-2}-1)dv=f_A(r),\\
 \int_r^{1/2}(1+v)f_A\left(\frac v{1+v}\right)\frac{dv}{v}
     &=\int_r^{1/2}v^{-2}dv=f_B(r).
 \end{aligned} \tag{R6}
\]
上限低于下限时积分定义为零。

把当前数的倒数记作 $w$，每加入一个素数就乘 $1/p$。给每个状态赋量
\[
 \mathcal M=w\,u f_\sigma(t/u).
\]
若 $t\ge s$, $s\to\infty$, $1\le u\le2L$，每个状态的全体子状态的量之和等于
\[
 \mathcal M+O(w L^3e^{-s/4}). \tag{R7}
\]
这里允许去掉整除 $N$ 的素数及一个额外指定素数。确实，由 RH 素数定理分部求和，
$\sum_{p\le x}1/p=\log\log x+b+O(x^{-1/3})$，见 [signed 01 §2](../signed/01_双边粗糙有符号和.md)。两式中的被积函数在 $dv/v$ 之前分别为 $1/v-v,\ 1/v$，非负非增，最大值 $\le u/t$。用素数倒数和与 $dv/v$ 的区间差分部求和，乘回 $wu$ 后误差 $\ll w L^2 e^{-s/3}$。删去至多 $O(L)$ 枚素数的费用 $\ll w L^3 e^{-s}$。这证明 (R7)。

## 4　小商对应的全部模数上界

取 $s=L^\beta$，$Q=e^s$。对 $N^{1/2}\le X\le N$ 有
\[
 \#\{d\le X:\mu^2(d)=1,\ T_d\le Q\}
       \ll X s^2 J/L^2 . \tag{R8}
\]
先去掉 $d<X/L^{10}$ 或 $\omega(d)>J$ 的项。其数至多 $X/L^{10}+2^{-J}\sum_{d\le X}\tau(d)\ll X/L^{10}$。其余 $\log d\ge L/3$，最大素因子对数至少 $L/(3J)>s$。

将 $d$ 中 $\le Q$ 的素因子之积记作 $b$，放宽它们的条件。用 $u=s+\log b,t=s,w=1/b$ 起步，分别试两种起始类型，按 (R5) 增添 $>Q$ 的素数。在两种类型上初始总量
\[
 \ll\sum_{b\mid P_Q}\frac{(s+\log b)^2}{bs}
 \ll s\prod_{p\le e^s}(1+p^{-1+1/s})\ll s^2,\qquad P_Q=\prod_{p\le Q}p.
\]
最后一步用了 $\sum_{p\le e^s}(p^{1/s}-1)/p\ll s^{-1}\sum_{p\le e^s}(\log p)/p\ll1$。生长时删去已选素数之积超过 $N$ 的状态。所有保留的前缀按其平方自由整数唯一恢复，起始类型至多两种，故 (R7) 的总误差 $\ll L^4e^{-s/4}$。每个深度的总量均为 $O(s^2)$。

在最后一次加素数之前，必为 $A$ 状态。设已选之积为 $b'$，$w=1/b'$。因为最后的素数对数 $\le u$，有 $u\ge L/6$。若上一枚已是 $>Q$ 的素数，则它处在 $B$ 位置，故 $r=t/u\le1/3$；若还未加入过大素数，则 $r=s/u<1/3$。于是
\[
 \mathcal M=\frac{u}{b'}f_A(t/u)
       \gg \frac{L^2}{b't}.
\]
最后素数的个数 $\le\pi(X/b')\ll X/(b't)$，因为有解时 $X/b'\ge e^t$。按最后一次添素数前的深度求和，至多 $J$ 种深度，得 (R8)。

还有对真素数权的一致上界。对每个 $1\le q\le Q$，令 $X=N/q$，则
\[
 \sum_{\substack{d<X\\\mu^2(d)=1,\ T_d\le q}}
      P(N-dq)\ll X s^2 J^2\log L/L^2 . \tag{R9}
\]
仍将例外项乘 $L$ 后删去。如上固定 $b'$，令 $X'=X/b'$，候选末素数 $p$ 有 $\log X'\ge L/(3J)$。若 $(N,q b')>1$，则 $N-qb'p$ 只能等于公共素因子，至多一个 $p$。其余情形对 $p<X'$ 同时筛 $p$ 与 $N-qb'p$。按 [主控 01 §3](../01_双侧合数余项.md) 的分块 Bonferroni 上界，筛限 $(X')^{.001}$，取整误差 $O((X')^{.1}\log X')$，小素数例外 $O((X')^{.001})$。素数 $l\mid N q b'$ 时禁一类，其余禁两类，$2\mid N$。故乘回 $L$ 后总和
\[
 \ll \mathfrak S(Nqb') X' L/(\log X')^2
 \ll (J\log L) X/(b't).
\]
这里对 $N\mid R\le N^2$ 有 $\mathfrak S(R)\ll\log L$，在 $L^2$ 两侧分开取 Euler 积即可。加总所有状态同 (R8)，得到 (R9)。特别
\[
 \sum_{d>N/Q}\sum_{\substack{T_d\le q<N/d\\\mu^2(d)=1}}P(N-dq)
 \ll N s^3 J^2\log L/L^2
 =o(N L^{\kappa-2}/J). \tag{R10}
\]
右侧条件用了 $3\beta<\kappa$。实际 (R10) 对所有 $d$ 上 $q\le Q$ 的部分都成立。

## 5　普通 AP 主项的精度

置
\[
 W(n)=1_{(n,N)=1}\mathfrak S(Nn)(1+\lambda(n)),\qquad
 \lambda(n)=(-1)^{\Omega(n)}.
\]
由 (R4)，$\sum_{n<N}F(n)W(n)=W(1)$。因为 $W(n)\ll\log L$，用 (R8) 固定 $q\le Q$ 再求和，$d>N/Q$ 的贡献为 $O(Ns^3J\log L/L^2)$。

对 $d\le N/Q$，写 $X=N/d\ge Q$。当 $(d,N)=1$ 时，
\[
 W(dq)=\mathfrak S(Nd)(1+\lambda(d)\lambda(q)) (1*h_d)(q),
\]
$h_d$ 为平方自由支撑的乘性函数，$h_d(p)$ 在 $p\mid N,p\mid d,p\nmid Nd$ 时分别为 $-1,0,1/(p-2)$。直接乘局部因子得
$\mathfrak S(Nd)\sum_v h_d(v)/v=d/\varphi(d)$。取 $a=\beta/2<1/4$，
\[
 \sum_v|h_d(v)|v^{-1+a}\ll_\beta \exp(O_\beta(L^a)).
\]
这是因 $p\nmid Nd$ 处绝对可和，$p\mid N$ 处按最小的 $O(L)$ 个整数作上界。又 $\sum_{m\le x}\lambda(m)\ll x^{3/4}$，由 $\lambda(m)=\sum_{u^2v=m}\mu(v)$ 与主控 01 §2.1 的 Mertens 界得出。展开卷积，在任意不超过 $X$ 的端点，普通项的取整及主项尾、含 $\lambda$ 项的内和均可用 $(X/v)^{1-a}$ 支付。故
\[
 \sum_{T_d\le q<X}W(dq)=
   \frac d{\varphi(d)}(X-T_d)_+
       +O_\beta(X e^{-a L^\beta/2}).
\]
若 $T_d\ge X$ 则两项主量均为零，若 $(d,N)>1$ 则 $W(dq)$ 全零。于是
\[
 \sum_{\substack{d\le N/Q\\(d,N)=1}}
        \mu(d)\frac d{\varphi(d)}(N/d-T_d)_+
  \ll N s^3 J\log L/L^2 . \tag{R11}
\]
即使在 (R2) 同时以 $\max(T_d,Q)$ 替代 $T_d$ 也只改动 $o(N L^{\kappa-2}/J)$。真素数和用 (R10)，积分按 $1\le q<Q$ 交换次序，套 (R8) 于 $X=N/q$，再用 $d/\varphi(d)\ll\log L$ 即可。

真素数和里 $d\le N/Q,\ (d,N)>1$ 时逐 $d$ 至多一个 $q$，合计 $O(NL/Q)$。当 $d\le\sqrt N/L^{10}$ 且 $(d,N)=1$，用 Dirichlet GRH 下奇模数的真素数定理（出处同 [audit03/01 §1](../audit03/01_主控03独立复核.md)），对两个端点的单模误差 $O(\sqrt N L^2)$。结合 (R10)、(R11) 得
\[
 \sum_{n<N}F(n)P(N-n)=\mathcal E(N)+o(N L^{\kappa-2}/J).
\]
由 (R4)，只须在续稿证明
\[
 \sum_{n<N}K(n)P(N-n)\gg_{\kappa,\theta} N L^{\kappa-2}/J. \tag{R12}
\]
$n=1$ 的 $P(N-1)$ 仅费 $O(L)$。本稿尚未估计 $\mathcal E(N)$。
