# F1 第二轮　只留下偶数个素因子的合数对

**结论。** 本文在题准 GRH 下，把一个直接的哥德巴赫充分条件限制到两侧都是平方自由合数、两侧素因子个数都是偶数的相关。两侧均为半素数的项非负。与 [F1_composites.md](./F1_composites.md) (C17) 相比，所有含三个素因子的项都严格消失。仍没有控制半素数与四素数乘积等项的总负贡献。这里关键用到带符号的双变量高频抵消 [F1_signed_k.md](./F1_signed_k.md) (K13)，不依赖本轮的有限矩或谱大筛稿。

## 1　精确奇偶投影

逐个充分大的偶数 $N$，记 $L=\log N,\ S=\mathfrak S(N)$，以及
\[
 G(N)=\sum_{n+m=N}\Lambda(n)\Lambda(m),\qquad
 \langle f,g\rangle_N=\sum_{\substack{n+m=N\\n,m\ge1\\(n,N)=1}} f(n)g(m),\qquad
 P(n)=\mu^2(n)\Lambda(n).
\]
固定一个偶的光滑函数 $F$，在 $|t|\ge1$ 时为 $|t|$，且 $0\le F(t)\le1$ 于 $|t|\le1$。例如取光滑偶截断 $\psi=0$ 于 $[-1/2,1/2]$，$\psi=1$ 于 $|t|\ge1$，$0\le\psi\le1$，令 $F(t)=|t|\psi(t)$。后文固定此例，故 $F(0)=0$。取固定 $0<h\le1/200$，$W=hL$，令
\[
 x_n(d)=\log(d/\sqrt n),\quad
 E_h(n)=\frac{\mu^2(n)}2\sum_{d\mid n}\mu(d)\, W F(x_n(d)/W),
\quad
 A_h(n)=\frac{\mu^2(n)}2\sum_{d\mid n}\mu(d)\{W F(x_n(d)/W)-x_n(d)\}.
 \tag{E1}
\]
有三个精确事实。

1. 若 $n$ 平方自由且 $\omega(n)$ 为奇数，互补约数 $d,n/d$ 具有相反的 Möbius 值，$F$ 为偶函数，所以 $E_h(n)=0$。$n=1$ 时同样为零。这里 $\omega$ 数不同的素因子。
2. 由 $\sum_{d\mid n}\mu(d)\log d=-\Lambda(n)$ 以及 $n>1$ 时 $\sum_{d\mid n}\mu(d)=0$，
\[
       A_h=E_h+\tfrac12 P .
       \tag{E2}
\]
3. $A_h$ 只使用 $d\le\sqrt n e^W\le N^{.505}$。超过 $\sqrt n$ 的少量约数可在两个 $A_h$ 的乘积中用 (K13) 控制。若只用两组短约数的逐对 CRT 误差，则总误差有可能大于 $N$。

下文证明
\[
 \langle A_h,P\rangle_N=SN+O_F(h^{1/40}SN)+o_h(N),
 \qquad
 \langle A_h,A_h\rangle_N=SN+O_h(N^{1-c_h}),\qquad c_h>0.
 \tag{E3}
\]
由于 $\langle P,P\rangle_N=G(N)+O(N^{1/2+o(1)})$，(E2) 直接给
\[
 \boxed{G(N)=4\langle E_h,E_h\rangle_N+
              O_F(h^{1/40} SN)+o_h(N).}
 \tag{E4}
\]
尤其主项 $SN$ 在此式中相消。必须给出右侧的**正下界**，不能仅仅控制其负部。

## 2　一个普通素数与一个 A 的主项

取 F1_proof.md 第 5 节的光滑 $\chi$，非正及 $t\le1$ 时取 0，$t\ge2$ 时取 1。将 $A_h(m)$ 的约数权拆为
\[
 -x_m(d)\chi(-x_m(d)/W)+W F_0(x_m(d)/W),\qquad
 F_0(t)=\tfrac12(F(t)-t)+t\chi(-t).
\]
$F_0$ 光滑，支撑 $[-2,2]$。第一项只涉及 $d\le N^{1/2-h}$，对 $m$ 的上确界和总变差为 $O_F(L)$，在 $m=0$ 处按零延拓。由 F1_proof.md (6)–(7) 得 $SN+o_h(N)$。具体地，$m\ge N^{.9}$ 时对 $d\le N^{1/4}$ 恰为 $\frac12\log m-\log d$，其后用两条尾和界及分部求和，误差每单位积分 $O(N^{-1/8+o(1)})$；$m<N^{.9}$ 用绝对调和界。更换 $\Lambda$ 为 $P$、增加互素限制只付 $N^{1/2+o(1)}$。

第二项使用 F1_proof.md (10) 的如下变体
\[
 \sum_{m<N}\Lambda(N-m)\mu^2(m)
 \left|\sum_{d\mid m}\mu(d) W F_0((\log d-\tfrac12\log m)/W)\right|
 \ll_F SN(W/L)^{1/40}.
 \tag{E5}
\]
这里中心为 $\tfrac12\log m$。核对原证明的改动如下。仍固定 $X\le m<2X$，剥去最大素因子 $p$，$m=b p$ 平方自由。对含 $p$ 的约数用 $m/d$ 取补，所得两种权分别为 $F_0$ 和 $F_0(-\,\cdot\,)$，中心均为 $\frac12\log m$，变化范围长至多 $(\log2)/2$。在 $m\ge N^{.9}$ 中，两种支持区间下端均大于 $.3L$。所以原 (11) 的素数对上界、(13) 的支撑界、(14) 的欧拉积以及 (15) 中对长至多 $\log 2$ 的中心区间取上确界的步骤逐项不变。对固定 $h$ 充分大 $N$ 时有 $\sqrt L\le W\le L/100$，常数不依赖 $h$。这证明 (E5) 及 (E3) 第一式。

## 3　两个 A 的高频部分

先把 $A_h$ 在 $d\le D=N^{.49}$ 截为 $A_{\rm s}$，记 $A_{\rm c}=A_h-A_{\rm s}$。证明
\[
 \langle A_{\rm c},A_h\rangle_N,\ \langle A_{\rm c},A_{\rm s}\rangle_N
      \ll N^{1-c}\quad(c>0).
 \tag{E6}
\]
这就允许将 $\langle A_h,A_h\rangle_N$ 换成 $\langle A_{\rm s},A_{\rm s}\rangle_N$。

为使变量截断不破坏分离性，设 $U(x)=(WF(x/W)-x)/2$，$U(x)=0$ 于 $x\ge W$，$|U'|\ll_F1$。对 $n\le N$ 有
\[
 U(x_n(d))=-\int_{-L}^{W} U'(u)1_{d<\sqrt n e^u}\,du .
\]
更适于 (K13) 的等价处理是，直接对两个变量 $\log d$、$\log n$ 的函数 $U(\log d-\frac12\log n)$ 使用二维分部求和。矩形为 $[0,.505L]\times[0,L]$，端值、两条边的一阶导数积分和混合偏导绝对积分合计 $\ll_F L$，因 $U''=O_F(1/W)$ 且仅在 $|x|\le W$ 非零。因此只需对 $d,n$ 的独立区间限制证明 (E6)，另一侧对 $k,m$ 同理。$n+m=N$ 使 $m$、$n$ 的限制合为一个 $kq=m$ 的区间。

令 $n=dj,\ m=kq$，$d>D$，$d,k\le N^{.505}$。在两侧展开平方自由条件 $t^2\mid n,\ u^2\mid m$，另用 $1_{(n,N)=1}$ 展开 $v\mid(n,N)$，并**预先保留** $(k,N)=1$（原和已满足）。取 $T=N^\rho$，$\rho=10^{-9}$，只保留 $t,u,v\le T$；其余用固定次约数界及
\[
 \sum_{t>T}N/t^2+\sum_{\substack{v\mid N\\v>T}}N/v\ll N^{1-\rho+o(1)}
\]
控制，$u$ 同理。固定三者，记 $a=[t^2,v],\ b=u^2$。按 $z=(a,d),\ z'=(b,k)$ 分组。因 $d$ 平方自由，
\[
 d=z d',\quad (d',a)=1,\quad
 \mu(d)=\mu(z)\mu(d'),\quad j=(a/z)j',
 \qquad m=b(k/z')q',\quad q=(b/z')q'.
\]
这里若 $z$ 非平方自由则该组无贡献。$k'=bk/z'$ 对 $k$ 单射，$k'$ 权允许任意，包含 $\mu(k)$、指定公因子及区间。因原 $(m,N)=1$，可以且必须在最初展开时将 $u$ 限为 $(u,N)=1$，使 $(k',N)=1$。即先在 $(n,N)=1$ 的和中使用仅对 $(u,N)=1$ 的平方筛恒等式，再展开互素限制。

于是要求估计的方程为
\[
 d' a j'+k' q'=N ,
\]
正是 (K13) 取 $\ell=a$ 单点、$M_0=a$、$e=0,\ \zeta=1$。$m$ 的限制给每个 $k'$ 一个 $q'$ 区间。二进切开后 $d'\ge N^{.49-3\rho}$，$d'a,k'\le N^{.505+3\rho}$，(K12) 的两式都可以留 $\xi=.001$。$k'=1$ 由 (K13) 的单独说明涵盖。 (K13) 节省 $\xi/3000$，足以支付 $T^3N^{o(1)}$ 个组合与全部对数损失。得到 (E6)。这一处依赖 $\mu(d)$ 的零频抵消和 Bettin–Chandee 高频三线性和，不能将外层 $q$ 改为任意权。

## 4　两个短 A 的 CRT 主项

记 $U_d(x)=U(\log d-\frac12\log x)$，$x=0$ 时按零延拓。它在 $0\le x\le N$ 上的上确界及总变差为 $O_F(L)$。与上节相同地展开两个平方筛，截 $t,u\le T$，在 $(n,N)=1$ 条件下只保留 $(tu d k,N)=1$。令 $a=[t^2,d], b=[u^2,k]$，还须 $(a,b)=1$。在这些条件下，CRT 加互素容斥及分部求和给出
\[
 \frac{\varphi(N)}{Nab}\int_0^N U_d(x)U_k(N-x)\,dx+O_F(\tau(N)L^2).
\]
总误差 $\ll D^2 T^2 N^{o(1)}$。在主项把平方筛延至无穷，误差 $\ll N^{1-\rho+o(1)}$，因为
$\sum_{d\le D}1/[t^2,d]\le (1+L)\tau(t^2)/t^2$。于是每单位积分的主项为
\[
 C_0\sum_{d,k\le D} b_N(d,k)U_d(x) U_k(N-x),
\quad
 C_0=\frac{\varphi(N)}N\prod_{p\nmid N}(1-2/p^2),
\]
\[
 b_N(d,k)=1_{(dk,N)=(d,k)=1}\ \mu(d)\mu(k)
                    \prod_{p\mid dk}\frac{p-1}{p^2-2}.
\]
$p\nmid N$ 处若 $p\nmid dk$，两侧平方自由的局部因子为 $1-2/p^2$；若 $p$ 只整除指定一侧的短约数，则局部密度为 $1/p-1/p^2$。兼容性排除了同时整除两侧的情形。

当 $\min(x,N-x)\ge N^{.995}$ 时，$d,k\le D$ 使 $U_d(x)=\frac12\log x-\log d$，另一侧同理。两端其余积分绝对值 $\ll N^{.995+o(1)}$。写
\[
 \sum_{d,k\ge1}\frac{b_N(d,k)}{d^s k^t}
 =\frac{\mathcal H_N(s,t)}{\zeta(1+s)\zeta(1+t)} .
\]
$\mathcal H_N$ 的系数 $h_N(a,b)$ 满足 $\sum |h_N(a,b)|(ab)^{1/5}\ll N^{o(1)}$。事实上 $p\nmid N$ 的局部因子为
\[
 \frac{1-\frac{p-1}{p^2-2}(p^{-s}+p^{-t})}
      {(1-p^{-1-s})(1-p^{-1-t})}.
\]
一阶系数差 $O(p^{-2})$，二阶以上在这个绝对范数中总计 $O(p^{-8/5})$。$p\mid N$ 只有分母，代价 $\prod_{p\mid N}(1-p^{-4/5})^{-2}=N^{o(1)}$，由逐素数与 $p^\epsilon$ 比较即可。

将系数卷积展开。在 $a\le D$ 时，按 GRH 和 F1_proof.md 第 2 节的估计，
\[
 \sum_{r\le D/a}\frac{\mu(r)}r
   \left(\tfrac12\log x-\log a-\log r\right)
 =1+O_\epsilon(L N^\epsilon(a/D)^{1/5}).
\]
全和的 1 来自 $1/\zeta(1+s)$ 在原点的一阶项；$a>D$ 时左侧视作 0，同一误差式仍可用。对 $b$ 相同，利用上述绝对范数，主项密度为 $C_0\mathcal H_N(0,0)+O(N^{-.098+o(1)})$。逐素数比对有
\[
 C_0\mathcal H_N(0,0)
 =\prod_{p\mid N}(1-1/p)^{-1}
  \prod_{p\nmid N}(1-2/p)(1-1/p)^{-2}=S .
\]
这证明 (E3) 第二式和 (E4)。

## 5　粗糙化及精确缺口

对任意 $0<\alpha<1/20$、整数 $K\ge5$，令 $\mathcal E(\alpha,K)$ 为下列有序对。

- $n+m=N,\ (n,N)=1,\ \min(n,m)\ge N^{.9}$，$nm$ 平方自由。
- $P^-(nm)>N^\alpha,\ \Omega(nm)<K$，$\Omega(n),\Omega(m)$ **均为正偶数**。
- 对 $r=n,m$，若 $\Omega(r)\ge4$，还要求 $P^+(r)\le N^{1/2+h}$。

最后一条是自动的。若 $r=pb$、$p>N^{1/2+h}$，则含 $p$ 的约数都落在 $A_h$ 的零权区；其余约数 $d\mid b$ 全有 $d<\sqrt r e^{-W}$，因为 $b=r/p<\sqrt r e^{-W}$。于是 $A_h(r)=\Lambda(b)$。若 $\Omega(r)\ge4$ 且平方自由，则为零，故 $E_h(r)=0$。

由 F1_composites.md (C12)–(C15) 的同一双侧筛，有
\[
 \boxed{\displaystyle
 G(N)=4\!\sum_{(n,m)\in\mathcal E(\alpha,K)} E_h(n) E_h(m)
 +O_F(h^{1/40}SN)+O_{F,h}((\alpha+2^{-K})SN)+o_h(N).
 }\tag{E7}
\]
具体地，对 $f_h(x)=h F(x/h)$ 在 $[-1/2,1/2]$ 外光滑紧支撑延拓。由 (E1) 及 Fourier 反演，
\[
 |E_h(r)|\le\frac{L}{4\pi}\int|\widehat f_h(t)|
              \prod_{p\mid r}\min(2,|t|\log p/L)\,dt
\]
对平方自由 $r$ 成立，中心平移只给模长 1 的因子。故可用 (C12) 的 $J=2$ 和 (C13) 的 $J=1$，常数依赖 $h$，不依赖 $\alpha,K$。小端点总代价 $O(N^{.9+o(1)})$。先选小的固定 $h$，再选小的固定 $\alpha$ 和大的固定 $K$，才令 $N$ 趋于无穷。

若 $r=p_1p_2\ge N^{.9}$ 为不同素数的乘积，则
\[
 E_h(r)=\tfrac12\log r-W F\!\left(\frac{\log(p_1/p_2)}{2W}\right)
 \ge\log\min(p_1,p_2)>0
\]
（这里使用固定选法 $F\le|\,\cdot\,|$）。若 $r$ 为四个尺度均在 $N^{.25\pm.001}$ 的不同素数之积，各单素数约数权可直接计算，(E1) 给 $E_h(r)=-\frac12\log r+O((h+.001)L)$，为负。更直接地，各单素数项对 $A_h$ 的合计为 $-\log r$，单位约数给 $\frac12\log r$，六个双素数项至多各贡献 $(h+.004)L$，三个以上素因子的约数全为零。这说明半素数与四素数乘积的混合项没有逐项正性。

**断点是主尺度的正下界。** 例如若存在固定 $c>0$，能先选 $h,\alpha,K$ 使 (E7) 中前两个误差的上界之和小于 $cSN$，同时证明对每个充分大偶数
\[
 \sum_{(n,m)\in\mathcal E(\alpha,K)} E_h(n)E_h(m)\ \ge cSN,
 \tag{E8}
\]
则 $G(N)\gg SN$，去除高次素数幂仍为正。当前只得总绝对值 $\ll_{F,h} SN$，未得 (E8)，也没有有效起点。只证明该和非负亦不够。此处的偶数个素因子条件来自平方自由性及真实互补约数上未扭曲的对数差。

## 6　去掉平滑参数，给出明确的对数误差

上面的 (E4) 还有一个不带 $h$ 的版本。记
\[
 E(n)=\frac{\mu^2(n)}{2}\sum_{d\mid n}\mu(d)\,|\log(d/\sqrt n)|,
 \qquad
 A(n)=\mu^2(n)\sum_{d\mid n,\ d\le\sqrt n}\mu(d)\log(\sqrt n/d).
\]
则逐点 $A=E+P/2$，$E$ 仅支撑在平方自由且 $\Omega$ 为正偶数的合数上。令
\[
 \gamma=1-\frac{1+\log\log 2}{\log 2}>.086 .
\]
我们有
\[
 \boxed{\displaystyle
 G(N)=4\langle E,E\rangle_N+O\left(SN L^{-.04}\right).
 }\tag{E9}
\]
更一般地 $.04$ 可替换为小于 $\gamma/2$ 的任意固定正数。本式没有用 $O_h$ 中常数对 $h\to0$ 的任何一致性。

### 6.1　两个 A

第 3 节的分部求和用下式直接代替
\[
 (\log(\sqrt n/d))_+
 =\int_1^{\sqrt N} 1_{d\le z}1_{n\ge z^2}\frac{dz}{z}.
\]
两次积分总质量为 $O(L^2)$，故 (E6) 仍成立。第 4 节在 $x\ge N^{.995}$、$d\le N^{.49}$ 上的权也仍精确等于 $\frac12\log x-\log d$，两端用总变差估计。因而 $\langle A,A\rangle_N=SN+O(N^{1-c})$。

### 6.2　混合项的普通分布部分

令 $W_*=(\log L)^2$。以第 2 节的 $\chi$ 作同样切分，第一项仍是 $-x_m(d)\chi(-x_m(d)/W_*)$，$d\le\sqrt N e^{-W_*}$。这里要加强 F1_proof.md (3) 中的 $N^\epsilon$ 以适应非固定宽度。由 GRH，对 $z\le N$、$r\le N$、$(a,r)=1$ 有
\[
 \sum_{n\le z,\ n\equiv a\bmod r}\Lambda(n)
   = z/\varphi(r)+O(\sqrt N L^{O(1)}).
 \tag{E10}
\]
证明同 F1_BC.md (B5)。在 $\Re s\ge1/2+1/L$、$|\Im s|\le N^{10}$ 内，对非主特征的 $L$ 和主特征的 $(s-1)L(s,\chi)/(s+1)$ 用内缩宽度 $1/(4L)$ 的圆盘对数界与 Cauchy，得到对数导数 $\ll L^{O(1)}$，非本原因子同样满足。对每个 $z$ 取半整数端点作 Perron，移动到这条直线，主特征只在 $s=1$ 取出留数，水平边在 $N^{10}$ 高度可忽略，垂直边至多 $\sqrt N L^{O(1)}$。特征正交后仍为所示误差。

在 F1_proof.md (6) 的平方筛展开中，截 $u^2\mid m$ 到 $u\le \exp(W_*/4)$。取 $D_*=\sqrt N e^{-W_*}$，则 $[u^2,d]\le\sqrt N$，有 $( [u^2,d],N)=1$ 才用 (E10) 主项，否则仅有整除 $N$ 的素数幂。总分布误差
$\ll \sqrt N L^{O(1)}D_* \exp(W_*/4)$。
实际平方筛尾涉及 $O(N e^{-W_*/4})$ 个 $m$，权至多 $L^{O(1)}\tau(m)^2$，由 Cauchy 及固定次矩即为 $O(NL^{-B})$，任意固定 $B$。主项延拓的尾部亦如此，因为
\[
 \sum_{d\le D_*}\frac1{\varphi([u^2,d])}
 \ll \frac{(L+\log(2u))^2\tau(u^2)}{u^2},
\]
可用 $v/\varphi(v)\ll\log(2v)$、$\sum_{d\le D_*}(d,u^2)/d\le \tau(u^2)(1+L)$，再对 $u$ 的尾部用固定次约数矩分段求和。于是第一项仍给 $SN+O_B(NL^{-B})$，因为 $m\ge N^{.9}$ 且 $d\le N^{1/4}$ 时权与原来相同，(7) 的尾部仍是固定幂省。

### 6.3　有折角的中央权

第二项是
\[
 W_* F_*(x_m(d)/W_*),\qquad F_*(t)=(-t)_++t\chi(-t).
\]
这是紧支撑的连续函数，分段光滑，一阶导数有界变差，故 $\widehat F_*(u)\ll(1+|u|)^{-2}$。其反射也满足同一估计。证明 (E5) 此时右边可改为
\[
 \ll SN L^{-\gamma/2}(\log(2L))^{O(1)}.
 \tag{E11}
\]
下面承接 F1_proof.md 第 4 节的 $m=bp$、$X,v$ 分组、(11) 的上界筛及 (13)–(15) 的记号。两个中心的变化均按本稿 (E5) 处理。支撑的区间长度 $O(W_*)$ 且下端大于 $.3L$，故 (13) 仍成立；该式的证明对 $W_*\ge1$ 即有效。

低频块取 $T=2^j/W_*\le c_0$。原 (15) 仅将 $(1+W_*T)^{-2A}$ 换成 $(1+W_*T)^{-4}$。所以固定 $X,v,j$ 后，除以 $SX$ 的代价
\[
 \ll v^2 e^{-.15v} (W_*T)^{5/2}(1+W_*T)^{-2}
             (LT)^{-\gamma/2}\sqrt{\log(2LT)}.
\]
用 $1/W_*\le T\le c_0$，求和可得 (E11) 所需量级。此处 $W_*$ 只为 $\log L$ 的固定次幂。

高频块 $T>c_0$ 不再用平凡的 $\tau(b)$ 尾界。把 (13) 的 $g_T$ 全取为 1，按原证明取 $B=L$，得到
\[
 \sum_{b\in\mathcal B_I}\frac{(b/\varphi(b))^2}{b}
   \ll e^{-.3v} W_* L^{1-\gamma}.
 \tag{E12}
\]
确因素数权和此时为 $\log L+O(1)$ 的上界，固定区间中 $\sum w(r)\log r\ll W_*$ 仍成立。$\mathcal B_I$ 保留原来的平方自由限制。

置 $c=1+1/L$，$|t|,|s|\in[T/2,T]$。与原 (14) 相同的欧拉积比较给出
\[
 \left|\sum_b\frac{\mu^2(b)Z_b(t)\overline{Z_b(s)}}{b^c}\right|
 \ll_{\epsilon,c_0} L(1+T)^\epsilon
           \left(1+\frac1{L^{-1}+|t-s|}\right).
 \tag{E13}
\]
这里 $g_T=1$，每个局部因子与相应 ζ 比的差均为 $O(p^{-2})$。在 $c+i\tau$ 处，$|\tau|\ge c_0/2$ 时 ζ 及其倒数为 $O_{\epsilon,c_0}((1+|\tau|)^\epsilon)$，由 F1_proof.md (4) 的同一圆盘证明（已经控制了对数的绝对值）得到。对 $\tau=t-s$ 靠近零时保留 ζ 的极点，此处合并了固定个任意小幂损失。

记该块的反演部分为 $S_{b,T}(u)$，积分核 $W_*^2\widehat F_*(W_*t)e^{-itu}/(2\pi)$ 的大小 $\ll T^{-2}$。由 (E13)，对任何固定 $u$，$i=0,1$，
\[
 \sum_{b\le N}\frac{\mu^2(b)}b|\partial_u^i S_{b,T}(u)|^2
 \ll_{\epsilon,c_0}
 L(1+T)^\epsilon T^{-4+2i}\{T^2+T\log(2+LT)\}.
\]
如原 (15)，先将非负平方的 $1/b$ 换成 $e/b^c$ 才可放大至无穷。对长度 2 的中心区间改用
$\sup|f|^2\ll\int|f|^2+\int|f f'|$。Cauchy 后，
\[
 \sum_{b\le N}\frac{\mu^2(b)}b \sup_u|S_{b,T}(u)|^2
 \ll_{\epsilon,c_0} L(1+T)^{-1+\epsilon}\log(2+LT).
\]
乘以 (E12) 开平方，配合 F1_proof.md (11) 的 $v^2/L$，除以 $SX$ 后至多
\[
 \ll v^2e^{-.15v} W_*^{1/2} L^{-\gamma/2}
           (1+T)^{-(1-\epsilon)/2}\sqrt{\log(2+LT)}.
\]
取 $\epsilon=1/4$，对所有二进高频可和。再求和 $v$ 和 $X$ 即得 (E11)。故 $\langle A,P\rangle_N=SN+O(SN L^{-\gamma/2}(\log(2L))^{O(1)})$，与第 6.1 节合并即为 (E9)。

### 6.4　精确权的首批取值

若 $n=p_1p_2$ 平方自由，$E(n)=\log\min(p_1,p_2)$。若 $n$ 是四个不同素数之积，记 $a\le b\le c\le d$ 为四个素数的对数，$T=a+b+c+d$，则
\[
 E(n)=-\min(2a,(T-2d)_+).
 \tag{E14}
\]
$d\ge T/2$ 时 $A(n)$ 只取最小三个素数的约数，和为零。$d<T/2$ 时单位约数和四个单素数项合计 $-T/2$，互补的三对双素数中只须取较小者，故再加 $T/2-a-b,\ T/2-a-c,\ |T/2-a-d|$，化简得 (E14)。$\Omega(n)\ge4$ 时若最大素因子大于 $\sqrt n$，同样得到 $E(n)=0$。

(E9) 可直接把目标改为给 $\langle E,E\rangle_N$ 证明足够大的正下界，例如 $\gg SN$。未建立这种界。第 5 节的粗糙化仍针对固定光滑 $h$；不能未经额外估计把其 $O_{F,h}$ 直接用于 $h=0$。
