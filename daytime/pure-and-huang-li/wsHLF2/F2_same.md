# F2 补证　平衡块中两条短除数权同在源侧

## 1　命题与量词

本稿只处理 $j=1$，并假设 Dirichlet GRH。写 $X=N$，$N$ 是任意充分大的偶数，$H=X^{1/2}$。记 $\ll_*$ 表示对每个 $\epsilon>0$ 允许损失 $O_\epsilon(X^\epsilon)$。所有使用 $\ll_*$ 的地方都有固定幂余量。采用下列刻意保守的常数
\[
 \lambda=10^{-8},\quad \eta=10^{-6},\quad \sigma=10^{-5},
 \quad \gamma=.0002,\quad \alpha=.001,\quad \beta=.251 .
\]
取 $D,E\asymp H$，$H X^{-\lambda}\ll Q,K\ll H X^\lambda$ 且 $QK\asymp X$。变量 $d,\ell,q,k$ 各自限制在对应倍区间 $(D,2D],(E,2E],(Q,2Q],(K,2K]$ 的任意子区间内。设
\[
 U(d)=\sum_{a\mid d,\ a\le X^\lambda} u_a,\qquad
 V(\ell)=\sum_{b\mid\ell,\ b\le X^\lambda}v_b,\qquad
 |u_a|,|v_b|\ll_*1 .
\]
则对 $i=0,1$ 和任意模数子集 $\mathcal Q$ 有
\[
 \boxed{\displaystyle
 \sum_{\substack{q\in\mathcal Q\\(q,N)=1}}\max_{0\le y<N}
 \left|\sum_{\substack{d\ell+qk=N\\d\ell\le y}}
   U(d)V(\ell)(\log\ell)^i\mu(qk)\right|
 \ll X^{1-1/2000000}.}\tag{D1}
\]
对 $u_a,v_b$ 的隐常数依赖其 $\ll_*$ 界。特别可取 $u_a=-(\mu*\mu)(a)$、$v_b=\mu(b)$，两个截点可不同。所有区间和截点均可随 $N$ 变化。外层可先对每个 $q$ 独立选 $y_q$ 和模长至多 1 的对偶符号。下文把这一选择保持到证明结束。

关键是用低导子部分作为中心，使去中心后的和能任意分拆 $k$。先使用 [F2_balance.md](F2_balance.md) 的跨侧 (C10)，再在第 2–5 节给出不使用谱理论的计算，最后第 6 节处理一个素数因子可达 $X^{.251}$ 的情形。第 2–5 节中使用的经典 Weil 界已核对 [Maynard III，Lemma 10.4](https://arxiv.org/pdf/2006.08250)，Dirichlet GRH 下 Möbius 和的输入见 [F2_arcs.md](F2_arcs.md) (C4)。本文没有对真实的 $\mu(d)\Lambda(\ell)$ 两权证明 (D1)。

### 1.1　只需处理余项 $M_1(k)$

以下固定 $a,b$，最后直接相加。记
\[
 T=X^{.01},\qquad \nu_2=\mu*\mu,\qquad
 M_0(k)=-\sum_{t\mid k,\ t\le T}\nu_2(t),\qquad M_1(k)=\mu(k)-M_0(k).
\]
先用 $\mu(qk)=\mu(q)1_{(q,k)=1}\mu(k)$。在上述外部条件下，$\mu(k)$ 换成 $M_1(k)$ 的误差 $\ll X^{1-1/10000}$，因为跨侧 (C10) 可取 $t=d,z=\ell$、$D_0(d)=1_{a\mid d}$、$F(\ell)=1_{b\mid\ell}(\log\ell)^i$。这里的 $t$ 是该公式中的变量，和前一行短除数的哑指标无关。该输入允许所取的四个区间及独立截断。本节没有用到任何对 $k$ 的分解限制。

若 $k=pv>T^2$ 且 $p$ 为素数、$v\le T$，则 $p>T$，故 $M_0(k)=-\sum_{t\mid v}\nu_2(t)=-\mu(v)=\mu(k)$，从而
\[
 M_1(k)\ne0\quad\Longrightarrow\quad P^+(k)<k/T.\tag{D2}
\]

### 1.2　同余和光滑权

只把 $d,\ell$ 两个区间以相对宽度 $X^{-\eta}$ 光滑化，例如用适当缩放的紧支撑光滑概率核卷积区间指示。边界误差为 $O_*(X^{1-\eta})$。因为固定其中一个边界上的整数和另一变量后，若 $N-d\ell>0$，另一边的 $(q,k)$ 有 $O_*(1)$ 种分解。无需光滑化 $q,k$ 或各自的截点。在真实方程上 $d\ell\le y_q$ 等价于 $k\ge (N-y_q)/q$。

写 $d=au,\ell=bv$，模数为 $r=ab u=bd$，令 $R=bH$。则 $r\mid N-qk$，且 $d=r/b,\ \ell=b(N-qk)/r$。故对任意固定 $a,b$，剩下的和为
\[
 \sum_q \lambda_q\!\sum_{k\in I(q)} 1_{(q,k)=1} M_1(k)
       \sum_{ab\mid r} f(r/R,qk/X)1_{qk\equiv N\bmod r} .\tag{D3}
\]
这里 $|\lambda_q|\le1$ 吸收了 $\mu(q)$、模数限制及对偶符号，仍要求 $(q,N)=1$。$I(q)$ 是原 $k$ 区间与独立的下截点的交。$f(x,y)$ 光滑，支撑在 $x\asymp1,\ y\asymp1,\ 1-y\asymp1$，偏导数满足
\[
 |\partial_x^j\partial_y^l f|\ll_{j,l}(\log X) X^{(j+l)\eta}.
\]
这是把两光滑区间权代入 $d=Hx,\ell=H(1-y)/x$ 得出的函数，包含 $\log\ell$ 时也满足该界。可加一个在所有可能的 $qk/X$ 上为 1 的固定光滑截断。支撑使 $N-qk>0$ 自动成立，因而同余和方程可逆。

## 2　对所有 $k$ 一起扣去低导子项

取 $F=X^\sigma$。对 $r$ 写 $A=(N,r),\ t=r/A$。定义
\[
 \mathcal P_r(n)=
 \frac{1_{A\le F}1_{A\mid n}}{\varphi(t)}
   \sum_{\substack{\chi\bmod t\\{\rm cond}(\chi)\le F}}
       \chi(n/A)\overline{\chi(N/A)},\qquad
 \mathcal D_r(n)=1_{n\equiv N\bmod r}-\mathcal P_r(n).\tag{D4}
\]
约定 $A\nmid n$ 时第一式为零。因为 $(t,N/A)=1$，去掉 $A$ 与导子的上限后，第一式就是完整同余条件。对任意 $n$ 有
\[
 \sum_{r\asymp R}|\mathcal P_r(n)|\ll_* F^3,\qquad
 \sum_{r\asymp R}|\mathcal D_r(n)|\ll_* F^3
       \quad(0<n\ll X,\ n\ne N).\tag{D5}
\]
确实导子至多 $F$ 的角色数 $\le \sum_{h\le F}\varphi(h)\ll F^2$，且 $1/\varphi(t)\ll_*F/r$。完整同余用 $\tau(|N-n|)$。

在 (D3) 中把同余换成 $\mathcal P_r$，所得和 $\ll_*X^{1-.004}$。固定 $q,r$，因 $(q,N)=1$，须 $k=Az$，$(q,z)=1$。$\chi$ 连同 $(q,z)=1$ 的条件可提升为某个多项式大小模数的特征 $\xi$，其导子仍至多 $F$。对任意子区间 $J\subset(K/A,2K/A]$ 有
\[
 \left|\sum_{z\in J} M_1(Az)\xi(z)\right|
 \ll_* \sqrt{K/A}+TF+\frac K A\sqrt{A/T}.\tag{D6}
\]
其中 $\mu(Az)$ 项由 (C4) 得到，$A$ 非平方自由时此项为零。短除数项中取 $c=(t',A),\ t'=cy$，则 $t'\mid Az$ 当且仅当 $y\mid z$，另有 $(y,A/c)=1$。对 $z\in J,\ y\mid z$ 求和，若 $\xi$ 非主，由导子模的周期和以及对提升后的额外互素条件作容斥，绝对值 $\ll_* F$。若 $\xi$ 为主，写其模数为 $B$，则该和为
$1_{(y,B)=1}|J|\varphi(B)/(By)+O_*(1)$。对 $t'\le T$ 相加，误差 $\ll_*TF$。主项使用
\[
 \sum_{\substack{y\le Y\\(y,L_0)=1}}\frac{\nu_2(cy)}y\ll_*Y^{-1/2},
 \qquad L_0=(A/c)B,\quad Y=T/c.
\]
证明与 [F2_balance.md](F2_balance.md) (C12) 同理。级数 $\sum_{(y,L_0)=1}\nu_2(cy)y^{-s}$ 是 $\zeta(s)^{-2}$ 乘有限 Euler 修正。若 $p^3\mid c$ 则恒零。$p\mid cL_0$ 上的修正是次数至多二的多项式除以 $(1-p^{-s})^2$，分子系数绝对值至多 2，故 $\Re s\ge1/2+\epsilon$ 上所有修正合计 $\ll_*1$。由 (C4) 证明所用的 $1/\zeta$ 界与 Perron 移线，普通前缀至 $Y'$ 为 $O_\epsilon((XY')^\epsilon\sqrt{Y'})$。级数在 $1$ 处为零，对尾用分部求和即得所需估计。对 $c\mid A$ 求和给 (D6)。

对 $f$ 的第二变量作分部求和损失 $O_*(X^\eta)$，于是 (D5) 的角色计数和 (D6) 给出 (D3) 中 $\mathcal P$ 部分的上界
\[
 \ll_* Q X^\eta F^3(\sqrt K+TF+K\sqrt{F/T})\ll_*X^{1-.004}.
\]
从此只估计 $\mathcal D_r$。分拆 $k$ 的任何步骤都在扣去这个公共中心之后进行。

## 3　把 $M_1(k)$ 分成短因子和任意长侧

记 $G=\prod_{p\mid N}p^{\nu_p(k)}$。可舍去 $G>X^\gamma$，因为这些 $k$ 的个数
\[
 \ll K X^{-\gamma/2}\prod_{p\mid N}(1-p^{-1/2})^{-1}
 \ll_* K X^{-\gamma/2}.
\]
最后一步可将素数按 $\log X$ 分开，乘积的对数为 $o(\log X)$。由 (D5)，总损失 $\ll_* X^{1-\gamma/2}F^3$。令 $k'=k/G$，于是真有 $(k',N)=1$，且 $G$ 可始终留在长侧。以下选取一个 $m\mid k'$，写
\[
 k=m v,\qquad w=qv,\quad m\sim M,\quad w\asymp W=X/M .
\]
这里 $\sim$ 表示倍区间。选取法有两种。

1. 若 $k'$ 有 $[X^\alpha,X^\beta]$ 内的素因子，取其中最小的素数 $m$。除去 $m\mid w$ 的情形，代价 $\ll_* X^{1-\alpha} F^3$，因为 $m^2\mid qk$，而每个 $qk$ 的分解数 $\ll_*1$。重建时要求 $m$ 为区间内不整除 $N$ 的素数，$v$ 的 $N$ 素因子部分至多 $X^\gamma$，$v$ 中不整除 $N$ 且落在该区间的素因子均大于 $m$。若 $v$ 没有这样的素因子则末条自动成立。$m\nmid q$ 也可在分离后取消，加入的项仍有 $m^2\mid qk$。同理，在以下各项已按 $m\nmid v$ 简化系数后，可将素数比较放宽成大于等于 $m$，甚至允许这时出现的重复素因子，误差仍由这个计数控制。
2. 若 $k'$ 没有这些素因子，则它是全部素因子小于 $X^\alpha$ 的整数 $s$ 乘至多一个大于 $X^\beta$ 的素数。因为 $2\beta>.5+\lambda$，不可能有两个。由 (D2) 得 $s\ge X^\alpha$，否则要么 $k=Gs$ 太小，要么 $k=(Gs)p,\ Gs\le T$。按升序并计重数取 $s$ 的素因子，使前缀乘积首次达到 $X^\alpha$，令该乘积为 $m$。于是 $X^\alpha\le m<X^{2\alpha}$，$m/P^+(m)<X^\alpha$，$P^+(m)<X^\alpha$，$P^+(m)\le P^-(v/G)$。约定 $P^-(1)=\infty$。这些条件与 $(m,N)=1$、$v$ 自身的 $G\le X^\gamma$ 和 $v/G$ 无上述区间的素因子，恰好重建这一次取法。前缀的末素数可重复，相等时前缀乘积仍唯一。

下面把各权写成分离形式。第一种情况中 $m$ 是素数且可先假定 $m\nmid w$。此时 $\mu(k)=-\mu(v)$，$\nu_2$ 的短除数部分为
\[
 \sum_{t\mid v,\ t\le T}\nu_2(t)
   -2\sum_{t\mid v,\ mt\le T}\nu_2(t) .
\]
互素条件简化为 $(q,v)=1$。第二种情况中，$\mu(k)=\mu(m)\mu(v)1_{(m,v)=1}$。对短除数项使用如下确切展开，以处理 $m,v$ 不互素的情形。写 $xy\mid mv,\ xy\le T$，权为 $\mu(x)\mu(y)$，取
\[
 x_1=(x,m),\quad x_2=x/x_1,\qquad
 y_1=(y,m/x_1),\quad y_2=y/y_1 .
\]
于是 $(x_1 y_1)\mid m,\ (x_2 y_2)\mid v$，并有
\[
 (x_2,m/x_1)=(y_2,m/(x_1y_1))=1.
\]
反之这些条件正好唯一重建 $x,y$ 及其两次公因子。乘上 $(x_1,x_2)=(y_1,y_2)=1$ 的指示后，就能将权替换为四个 $\mu$ 之积。另有 $(q,m)=(q,v)=1$。每个跨侧互素条件均为某个 $m$ 的因数和某个 $w$ 的因数互素。

交叉不等式只有整数或整数乘积之间的比较，以及 $mv\in I(q)$。用半整数截点的 Perron 积分逐个分离。具体地，形如 $u\le B$ 的条件中 $u$ 为整数，先换到 $\lfloor B\rfloor+1/2$，若是 $m_1 v_1\le B$ 就以 $(\lfloor B\rfloor+1/2)/(m_1 v_1)$ 作底。比较两个整数时把半整数截点留在选定的一侧。这里只比较多项式大小的正整数，空比较单独处理。取实部 $1/\log X$、高度 $X^{100}$，每次的绝对积分费用 $O(\log X)$，截断误差由半整数距离和 (D5) 计入 $O(X^{-10})$。单变量权均 $\ll_*1$。所有原 $q$ 的符号、截点和区间选择都留在 $w$ 侧，固定 $w$ 后对 $qv=w$ 求和至多损失 $\tau(w)$。这样的分离也允许先把 $w$ 限于 $w\asymp W$，因为乘积条件已保证这个必要限制。

对第二种情况中的至多五个跨侧互素条件分别作 Möbius 容斥，设容斥指标的最小公倍数为 $l$，则同时 $l\mid m,\ l\mid w$，固定 $l$ 后指标组数至多 $\tau(l)^5$。所有 $x_1,y_1$ 和 $x_2,y_2$ 求和的次数分别由 $m,w$ 的固定次除数函数控制，无需将这些因数固定在外部。第一种情况取 $l=1$。总之，只需对
\[
 \sum_{w\asymp W,\ l\mid w} b_w
 \sum_{\substack{m\sim M,\ l\mid m\\(m,N)=1}}a_m
 \sum_{ab\mid r} f(r/R,mw/X)\mathcal D_r(mw),\qquad
 |a_m|,|b_w|\ll_*1\tag{D7}
\]
作估计，再在第二种情况下对 $1\le l\le2M$ 以至多 $\tau(l)^5$ 的重数相加。第一种情况 $a_m$ 只支撑在素数上，$X^\alpha/2\le M\le X^\beta$。第二种情况的 $a_m$ 可任意，$X^\alpha/2\le M\le X^{2\alpha}$。

## 4　色散的主项、重合项与大公因子

对 (D7) 的 $w$ 作 Cauchy。用支撑在正实轴固定紧区间的光滑非负函数 $\Psi(w/W)$ 扩大平方和，取它在所需支撑上至少为 1。可去掉 $w$ 的 $l$ 限制。于是 (D7) 的平方
\[
 \ll_* \frac Wl \mathcal V,\qquad
 \mathcal V=\sum_{w\ge1}\Psi(w/W)
  \left|\sum_{m,r}a_m f(r/R,mw/X)\mathcal D_r(mw)\right|^2 .\tag{D8}
\]
内层指标仍满足 (D7) 中 $m,r$ 的所有条件。展开平方，$m_1=m_2$ 的对角部分由 (D5) 至多 $O_*(W(M/l)F^6)$，因为 $m>1$ 与 $(m,N)=1$ 保证 $mw\ne N$。下文固定 $m_1\ne m_2$，记
\[
 \Delta=m_1-m_2,\quad r_i=g e_i,\quad g=(r_1,r_2),\quad
 (e_1,e_2)=1,\quad ab\mid g,\qquad
 A_i=(N,r_i),\quad t_i=r_i/A_i .
\]
若 $(m_i,r_i)>1$，因 $(m_i,N)=1$，完整同余和投影都为零。以下均取 $(m_i,r_i)=1$。各项共同的光滑函数为
\[
 \mathcal W(x;x_1,x_2)=\Psi(x) f(x_1,m_1 W x/X)
                           \overline{f(x_2,m_2 W x/X)},\qquad
 x_i=r_i/R .
\]
三个变量均在固定正紧区间，任意 $j$ 阶偏导数为 $O_*(X^{j\eta})$。为精确区分两种误差，先把 $w$ 的求和换成两周期函数乘积的周期平均，乘以 $W\int\mathcal W(x;x_1,x_2)dx$。两个完整同余之积的非零频留到第 5 节。以下证明其余代价。

### 4.1　至少一项为低导子投影时的离散误差

单个 $\mathcal P_{r_i}(m_i w)$ 是 $A_i\mid w$ 时以 $1/\varphi(t_i)$ 为外因子的角色和。每个导子 $h\le F$ 的原始角色提升时，多出的互素条件可由至多 $\tau(t_i)$ 个 $d\mid t_i$ 的容斥处理。给定 $d$，在 $d\mid w/A_i$ 的限制下该项是至多 $h$ 个模 $A_i d h$ 的剩余类指示乘有界系数。与另一条完整同余合并时，每对类的交为空或单个剩余类。对任意模数和任意类，光滑权求和与周期平均积分之差至多 $\int |\partial_x\mathcal W|dx\ll_* X^\eta$，由分部求和即得。这对周期超过 $W$ 的类仍然成立。

故固定 $m_1,m_2$ 后，所有至少含一个投影的离散误差，连 $r_1,r_2$ 求和，至多
\[
 \ll_* X^\eta\left(R F^4+F^8\right)
 \ll_* W X^{-.2} .\tag{D9}
\]
这里单个投影的系数绝对值总和至多 $O_*(F^4/R)$，而 $W\gg X^{.749},\ R\ll X^{.5+\lambda}$。

### 4.2　全部周期平均

令 $g_0=(t_1,t_2)=g/(g,N)$，$A=[A_1,A_2]$，$t=[t_1,t_2]$，其中方括号表示最小公倍数。逐素数比较指数得 $[r_1,r_2]=At$，$(A/A_i,t_i)=1$。把完整同余也按 (D4) 不截断地展开。周期平均中须 $A\mid w$，写 $w=Au$，$u$ 遍历模 $t$ 的类。将模 $t_i$ 的特征提升到模 $t$，正交后必须来自同一原始特征，导子 $h\mid g_0$。两边额外相位相消，因为 $N/A_i=(N/A)(A/A_i)$，且这些因子在相应模数下为单位。于是
\[
 \mathop{\rm Avg}_w
 \mathcal D_{r_1}(m_1w)\overline{\mathcal D_{r_2}(m_2w)}
 =
 \frac{g}{r_1 r_2\varphi(g_0)}
 \sum_{\substack{h\mid g_0\\ h>F\ {\rm or}\ \min(A_1,A_2)>F}}
        \sum_{\chi\bmod h}^{*}\chi(m_1)\overline{\chi(m_2)}.\tag{D10}
\]
系数由 $\varphi(t)/(At\varphi(t_1)\varphi(t_2))$ 得出。星号指原始特征。若两边都未扣投影，即 $\min(A_1,A_2)>F$，完整平均等于
$g\,1_{g_0\mid\Delta}/(r_1r_2)$。此时 $g\mid N\Delta$，且每边至少有一个 $d\mid N,\ d>F$ 整除 $r_i$。固定 $g$ 两边分别计数，因此这部分绝对值求和
\[
 \ll \sum_{g\mid N\Delta}g
  \left(\sum_{\substack{d\mid N\\d>F}}\frac1{[g,d]}\right)^2
 \ll_* F^{-1}.
\]
若至少一边扣过投影，则 (D10) 的特征和为零或只含 $g_0>F$。对导子用 Möbius 反演，单个 $h$ 的和至多 $\sum_{j\mid(h,\Delta)}\varphi(j)=(h,\Delta)$。因此 (D10) 的模长至多
$O_*((g,N)(g_0,\Delta)/(r_1r_2))=O_*((g,N\Delta)/(r_1r_2))$，只在 $g>F$ 出现。对两模数相加
\[
 \ll_*\sum_{g>F}\frac{(g,N\Delta)}{g^2}
 \ll_*\frac1F .
\]
最后一步将公因子按 $d\mid N\Delta$ 展开，用 $\sum_{j>F/d}j^{-2}\ll\min(1,d/F)$。以上允许任意大小的 $g$，没有假定 $N$ 与两模数互素。故周期平均对每个非对角 $m_1,m_2$ 合计仅 $O_*(W/F)$。

## 5　两个完整同余的非零频

### 5.1　CRT 相位

固定 $m_1\ne m_2$。两个同余 $m_iw\equiv N\bmod ge_i$ 相容当且仅当 $g\mid N\Delta$。此时 $w$ 在模 $g e_1e_2$ 的一个类 $w_0$ 中。取整数 $\overline m_2$ 满足 $m_2\overline m_2\equiv1\bmod ge_2$，置
\[
 C=\frac{N(m_1\overline m_2-1)}g\in\mathbb Z .
\]
因为 $(m_2,g)=1$ 且 $g\mid N\Delta$，这个商确为整数。变动逆元代表只令 $C$ 增加 $Nm_1e_2$ 的倍数。写 $w_0=(N+g e_1 v)/m_1$，则所需且充分的条件是
$e_1 v\equiv C\bmod m_1e_2$。事实上这等价于 $N+g e_1 v\equiv m_1N\overline m_2\bmod m_1g e_2$，自动保证分子可被 $m_1$ 整除。因此
\[
 \frac{w_0}{g e_1e_2}
 \equiv \frac{N}{m_1g e_1e_2}+
         \frac{C\overline{e_1}}{m_1e_2}\pmod1,\qquad
 \overline{e_1}e_1\equiv1\bmod m_1e_2 .\tag{D11}
\]
这里 $(e_1,m_1e_2)=1$ 来自 $(m_1,r_1)=1$ 及 $(e_1,e_2)=1$。同时
\[
 (C,m_1)=1,\qquad C m_2\equiv N\Delta/g\bmod m_1e_2 .\tag{D12}
\]
前者因为 $g C\equiv -N\bmod m_1$ 且 $(m_1,N)=1$。后者由 $m_2\overline m_2-1$ 被 $g e_2$ 整除得到。特别 $(C,m_1e_2)=(N\Delta/g,e_2)$。以上并不要求 $(m_1,m_2)=1$。

### 5.2　两次 Poisson

固定 $g\mid N\Delta$，只需 $ab\mid g,\ (g,m_1m_2)=1$。令
\[
 E_0=R/g,\qquad H_0=g E_0^2/W=b^2M/g,\qquad x_i=e_i/E_0.
\]
如 $e_i\asymp E_0$ 无整数可取则本组为空。对 $\mathcal W$ 的第一个变量用 Fourier 变换 $\widehat{\mathcal W}(\xi;x_1,x_2)=\int\mathcal W(x;x_1,x_2)e(-\xi x)\,dx$，$e(t)=\exp(2\pi i t)$。首先在 $w\equiv w_0\bmod g e_1e_2$ 上作 Poisson。零频已经计入 (D10)。非零频为
\[
 \frac W{g E_0^2}
 \sum_{\substack{e_2\asymp E_0\\(e_2,m_2)=1}}
 \sum_{h\ne0}\ \sum_{\substack{e_1\ge1\\(e_1,m_1 e_2)=1}}
  \mathcal B_h(x_1,x_2)
   e\left(\frac{h C\overline{e_1}}{m_1e_2}\right),
\]
其中
\[
 \mathcal B_h(x_1,x_2)=
 \frac1{x_1x_2}\widehat{\mathcal W}
       \left(\frac h{H_0x_1x_2};x_1,x_2\right)
 e\left(\frac {h N}{m_1g E_0^2x_1x_2}\right) .
\]
注意 $N/(m_1W)=M/m_1\asymp1$。反复分部积分可只留 $0<|h|\le H_1=X^{2\eta}H_0$，因超出部分有任意次 $(X^\eta H_0/|h|)$ 的衰减。尤其 $H_1<1$ 时全组可略。

再对 $e_1$ 按模 $m_1 e_2$ 完成，用
$S(j,z;c)=\sum_{x\bmod c}^{*}e((jx+z\bar x)/c)$。得当前非零频等于
\[
 \frac W{g E_0^2 M}
 \sum_{0<|h|\le H_1}
 \sum_{|j|\le J_1}
 \sum_{\substack{e_2\ge1\\(e_2,m_2)=1}}
     \mathcal F(h,j,e_2/E_0)
     S(j,h C;m_1 e_2)+O(X^{-10}),\qquad J_1=X^{4\eta}M,\tag{D13}
\]
其中 $j$ 是 Poisson 频率，和原方程中的固定 $j=1$ 不同，且
\[
 \mathcal F(h,j,y)=\frac M{m_1 y}\int_0^\infty
     \mathcal B_h(x,y)e\left(-\frac{j x}{m_1 y}\right)\,dx .
\]
截断理由是 $\partial_{x}^v\mathcal B_h\ll_{v,*} X^{2v\eta}$，故尾部有任意次 $(X^{2\eta}M/|j|)$ 的衰减。两次 Poisson 尾均可用足够大的固定分部积分次数吸收其余全部多项式因子，每组误差可任取 $O(X^{-10})$。$\mathcal F$ 支撑在 $y\asymp1$，且对 $h,j$ 的任意固定符号、倍区间 $|h|\sim U,\ |j|\sim V$，$U\le H_1,\ V\le J_1$，归一化变量 $(h/U,j/V,y)$ 上的任意 $l$ 阶偏导数为
\[
 O_{l,*}(X^{4l\eta}).\tag{D14}
\]
这由两重实积分直接求导，$\mathcal W$ 的导数每次损失 $X^\eta$，$h$ 相关的相位至多 $O(X^{2\eta})$，$j$ 相关的相位至多 $O(X^{4\eta})$。上端截断可放在倍区间指标上，不要求在该端点光滑。

### 5.3　第二次完成的零频与短 $m$ 的全部贡献

$j=0$ 时用 Ramanujan 和界与 (D12)，
\[
 |S(0,h C;m_1e_2)|\le (h,m_1)(hN\Delta/g,e_2).
\]
固定 $h$ 后对 $e_2\asymp E_0$ 的第二因子求和 $\ll_* E_0$，由 $(v,e_2)\le\sum_{d\mid v,\ d\mid e_2}d$。同理 $\sum_{0<|h|\le H_1}(h,m_1)\ll_*H_1$。故此频在 (D13) 中至多
\[
 \ll_* W H_1/(g E_0 M)= W X^{2\eta} b/(g H).
\]
对 $j\ne0$ 可用经典 Weil 界
\[
 |S(j,h C;m_1 e_2)|\ll_* (M E_0)^{1/2}
    (h,m_1)^{1/2}(h N\Delta/g,e_2)^{1/2}.
\]
按刚才的估计求和，(D13) 的全部 $j\ne0$ 至多
\[
 \ll_* W X^{6\eta}\frac{b^{3/2}M^{3/2}}{X^{1/4}\sqrt g} .\tag{D15}
\]
此界对每对 $m_1\ne m_2$ 成立，并且可对 $g\mid N\Delta$ 直接求和。对于第 3 节的第二种情况 $M\le X^{.002}$，这个量 $\ll_* WX^{-.24}$。更一般地，只要 $M\le X^{.1666}$，便 $\ll_* W/F$。至此不需要谱理论。

### 5.4　不依赖谱输入的结论

若 (D7) 中 $M\le X^{.1666}$，由 (D8) 到 (D15) 有
\[
 \mathcal V\ll_* W\left(\frac M l F^6+\frac{M^2}{l^2 F}\right),
\qquad
 \big|{\rm(D7)}\big|\ll_* W\left(\frac{\sqrt M F^3}l+
                                \frac{M}{l^{3/2}\sqrt F}\right).\tag{D16}
\]
这里 $(m_i,N)=1$、$m_i>1$，但不需要素数条件。即使对 $l\le2M$ 以 $\tau(l)^5$ 为上界相加，由 $M\ge X^{.001}/2$ 也只有 $O_*(X/\sqrt F)$。特别除第 3 节所选的最小中等素因子 $m$ 落在 $X^{.1666}$ 至 $X^{.251}$ 的那段之外，**去中心的** (D3) 已得到固定幂节省。不能将这一表述误用于先对原和限制 $k$ 的子集，因为第 2 节在所有 $k$ 上一起扣去中心。

## 6　素数因子到 $X^{.251}$ 的谱估计

本节取第 3 节第一种情况，$l=1$，$m_1,m_2$ 是不同素数且都不整除 $N$。上限 $M\le X^{.251}$。以下只在同时满足 $g\mid N\Delta,\ (g,m_1m_2)=1,\ ab\mid g$ 的组内计算。

### 6.1　实际使用的文献

所列论文均有已发表版本。公式和页码按所链接的公开稿核对，未比对期刊排版中的公式编号。前两项的发表资料见 [Blomer 的发表目录](https://www.math.uni-bonn.de/people/blomer/publications.html)，后两项见相应 arXiv 的期刊信息。

* [Assing、Blomer、Li，Uniform Titchmarsh divisor problems](https://arxiv.org/pdf/2005.13915)，Adv. Math. 393 (2021), 108076。使用公开稿第 7–11 页 (3.1)、(3.2)、Lemma 3.2、(3.7)、(3.8)。只用乘数与整个水平互素、平凡特征的情形。它同时处理全纯、Maass 与 Eisenstein 三种谱。有限处指数取该文第 3 页的 $\theta=7/64$。
* [Blomer、Harcos、Michel，A Burgess-like subconvex bound for twisted L-functions](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/BHM.pdf)，Forum Math. 19 (2007), 61–106。用第 6 页 Lemma 2.1 (2.11)、(2.12)、(2.14) 的 Bessel 变换估计，特别保留 (2.14) 的谱参数下限。
* [Drappeau，Sums of Kloosterman sums in arithmetic progressions, and the error term in the dispersion method](https://arxiv.org/pdf/1504.05549)，[Proc. London Math. Soc. 114 (2017), 684–732](https://arxiv.org/abs/1504.05549)。用第 11–14 页 Lemma 4.5 (4.13)–(4.19) 与 Proposition 4.7 的 Kuznetsov 公式和普通谱大筛，取平凡特征，即 $\kappa=0$。第 11 页说明与上一项 Bessel 归一化相差常数。
* [Pascadi，Large sieve inequalities for exceptional Maass forms and the greatest prime factor of $n^2+1$](https://arxiv.org/pdf/2404.04239)，[Forum Math. Pi 14 (2026), e8](https://arxiv.org/abs/2404.04239)。用 v3 第 13–14 页 Lemma B (3.12) 的尖点与经典 Kloosterman 和对应，以及 Theorem C 中无穷处的 $7/64$。本文未直接核对 Kim–Sarnak 原文。

### 6.2　固定素数对与稀疏频率

记
\[
 g_0=g/(g,N),\quad D_*=\frac{|\Delta|}{g_0},\qquad
 A_*=\frac{N}{(g,N)},\qquad
 r_*=m_2,\quad s_*=m_1,\quad Q_*=r_*s_* .
\]
$D_*$ 是正整数，$A_*D_*=N|\Delta|/g$，$(A_*,Q_*)=1$。因 $(m_2,m_1 e_2)=1$，由 (D12) 知
\[
 S(j,h C;m_1e_2)
   =S(j\overline{r_*},\ {\rm sgn}(\Delta)\, h A_*D_*;\ s_* e_2).
 \tag{D17}
\]
这一步用 $x\mapsto\overline{r_*}x$ 把逆元从第二个参数转到第一个参数。为使第一个参数对应正频率，若 $j<0$，对两个参数同时改号，和不变。故按正负号分组后取 $j,h>0$，第二参数前可有任一符号。按 Pascadi (3.12) 的尺度矩阵，(D17) 正好是 $\Gamma_0(Q_*)$ 的尖点 $\infty,1/s_*$ 之间、广义模数为
$c_*=s_*\sqrt{r_*}\,e_2$ 的 Kloosterman 和，频率是 $j,\pm A_*D_* h$。该尖点对的允许模数恰由 $(e_2,r_*)=1$ 描述。若改用其它等价尺度矩阵，额外相位为两个单频率因子，其模长为 1。

可先用 (D15) 的证明处理 $|j|=1$，只需将 (D15) 的右端除以 $J_1$，为 $O_*(WX^{-.12})$。$|h|=1$ 也要纳入下文的谱估计，因为单纯将 (D15) 除以 $H_1$ 会多出 $\sqrt g$ 而非 $1/\sqrt g$。以下取 $|h|\sim U,\ |j|\sim V$，$1/2\le U\le H_1,\ 1\le V\le J_1$，其中 $U=1/2$ 专指 $|h|=1$。在以下表达式中只用正的 $h,j$。置
\[
 Z=s_*\sqrt{r_*}\, E_0,\qquad
 Y=\frac{4\pi\sqrt{A_*D_*UV}}Z,\qquad
 Y^2\asymp \frac{U V|\Delta|g}{M^3 b^2}\ll X^{6\eta}.
\]
对 $n=D_*h$，第二个频率为 $\pm A_* n$，其中 $n$ 处在长度尺度 $D_*U$ 的倍区间内，且只取 $D_*$ 的倍数。第一、第二个频率序列在取出 $A_*$ 后的长度尺度分别满足
\[
 V/Q_*\ll X^{4\eta}/M,\qquad
 D_* U/Q_*\ll X^{2\eta} b^2 .
\]

具体写出所需的大筛形式。记 $\mathcal L_{\mathfrak a}(B,z,A;T_0)$ 表示在尖点 $\mathfrak a$、谱参数绝对值至多 $T_0\ge1$、水平 $Q_*$ 上，对序列 $z_n$（$n\sim B$）及频率 $\pm A n$ 形成的任一种谱二次式。使用 Assing–Blomer–Li (3.2) 的归一化，即全纯形式用 $\sqrt{A n}\rho_{f,\mathfrak a}(A n)$ 和外权 $\Gamma(k)$，Maass 和 Eisenstein 用 $\sqrt{A n}\rho_{f,\mathfrak a}(\pm A n)$ 和 $1/\cosh(\pi t)$，连续谱另对各奇异尖点求和并积分。全纯谱只在同号时出现。这个归一化正与 Drappeau (4.15)–(4.19) 配对。普通大筛给
\[
 \mathcal L_\infty(V,z,1;T_0)
       \ll_* (T_0^2+V/Q_*)\|z\|_2^2.
\]
对 $\mathfrak a=1/s_*$，在 Assing–Blomer–Li (3.1)、(3.7)、(3.8) 中依次取其 $q=q_0=1,\ r=r_*,\ s=s_*,\ Q=Q_*,\ Q''=1,\ K=1,\ a=A_*$。确实 $(r_*,s_*)=1$ 且 $(A_*,r_*s_*)=1$。其 $N$ 参数为 $B=D_*U$。于是
\[
 \mathcal L_{1/s_*}(B,z,A_*;T_0)
 \ll_* A_*^{2\theta}
 \sum_{\substack{d\mid A_*^\infty\\d\le2B}}
 d^{2\theta}\left(T_0^2+\frac B{d Q_*}\right)
       \sum_{n\sim B/d}|z_{dn}|^2,\qquad \theta=7/64 .\tag{D18}
\]
$d\mid A_*^\infty$ 表示 $d$ 的每个素因子都整除 $A_*$。这里已放宽 (3.7) 的互素条件，线性相位在取模后消失。并未使用对任意旧形式的逐项完全积性。上述二次式估计均包含所需范围内的例外谱。

**单点端点。** Assing–Blomer–Li 在 (3.2) 后写 $B\ge1$，故需另说明 $B=1/2$，即 $D_*=1,\ h=1$ 时的使用。此时按其 Lemma 3.2 的证明直接处理唯一的下标 $n=1$。在 (3.4) 中分拆 $n=n_1n_2$ 只有 $n_1=n_2=1$，且 $(A_*,Q_*)=1$，所以对每个底层新形式及其平移 $f_d$，Lemma 3.1 取其 $n=A_*,\,m=1$ 时 $K=1$。它把 $\sqrt{A_*}\rho_{f_d,1/s_*}(\pm A_*)$ 写成 $\rho_{f_d,1/s_*}(\pm1)$ 乘单位相位及一个绝对值至多 $O_*(A_*^\theta)$ 的 Hecke 特征值。先按 (3.3)–(3.4) 对旧形式展开并用 Cauchy，所用平移指标和系数平方和只损 $O_*(1)$。对每个平移后的单向量按该文第 10 页 Lemma 3.2 前的步骤补成其旧空间的正交基，利用正性，得到至多
$O_*(A_*^{2\theta})$ 乘频率 $1$ 的普通谱二次式。全纯和连续谱用该引理证明后半段同样的基变换，只有这个单点，无区间估计。最后用 Drappeau Proposition 4.7，原文长度参数明确允许 $N\ge1/2$，故所得上界为 $O_*(A_*^{2\theta} T_0^2 |z_1|^2)$，足以给出 (D18)。当 $U=1/2,\ D_*\ge2$ 时 $B=D_*/2\ge1$，已在 (3.8) 的原范围。

设 $|z_n|\le1$，并要求 $D_*\mid n$。则 (D18) 最后一个和至多 $2U(d,D_*)/d$，因为 $d\mid D_* h$ 等价于 $d/(d,D_*)\mid h$。令 $D_N=\prod_{p\mid N}p^{\nu_p(D_*)}$。于是
\[
 \sum_{d\mid A_*^\infty} d^{2\theta-1}(d,D_*)
 \le D_N^{2\theta}
 \prod_{p\mid N}(1-p^{-2\theta})^{-1}
                 (1-p^{-(1-2\theta)})^{-1}
 \ll_* D_N^{2\theta}.
\]
逐素数证明为在指数 $\nu_p(D_*)$ 处分开两段等比级数。对任意固定 $c>0$ 有 $\prod_{p\mid N}(1-p^{-c})^{-1}\ll_*1$，例如先对大素数用 $(1-p^{-c})^{-1}\le p^\epsilon$。因此
\[
 \mathcal L_{1/s_*}(D_*U,z,A_*;T_0)
 \ll_* A_*^{2\theta}D_N^{2\theta}U(T_0^2+D_*U/Q_*).\tag{D19}
\]
多出的 $D_N^\theta$ 在第 6.4 节对 $\Delta$ 求和时处理，不能在这里逐项认作 $X^{o(1)}$。

### 6.3　权函数、Kuznetsov 与谱参数

记 $\mathcal K$ 为 (D13) 中固定倍区间和符号后对 $h,j,e_2$ 的和，不含前面的 $W/(gE_0^2 M)$。要证
\[
 |\mathcal K|\ll_*
 X^{80\eta} Z\sqrt{UV}\, A_*^\theta D_N^\theta
     (1+Y^{-2\theta})
     (1+V/Q_*)^{1/2}(1+D_*U/Q_*)^{1/2}.\tag{D20}
\]
先说明分离。取 $u=h/U,\ v=j/V,\ z=4\pi\sqrt{A_*D_*hj}/(c_*Y)$，则 $e_2/E_0=\sqrt{uv}/z$。在归一化权中补入 $e_2/E_0$，把 (D17) 改写为 $Z$ 乘 $S_{\infty,1/s_*}(j,\pm A_*D_*h;c_*)/c_*$。余下的光滑函数是
\[
 \Phi(u,v,z)=\frac{\sqrt{uv}}z
    \mathcal F(\pm Uu,\pm Vv,\sqrt{uv}/z)
\]
乘以在 $1\le u,v\le2$ 上为 1 的固定光滑截断。三变量均在固定正紧区间，所取符号与原 $\mathcal F$ 一致。若指数块上端需截短，在 $h,j$ 的序列系数中直接截断即可。由 (D14)，对 $u,v$ 作 Fourier 反演，分部积分各两次或零次，所得 $z$ 函数满足
\[
 |\partial_z^l\widehat\Phi(\xi,\nu,z)|
 \ll_{l,*}\frac{X^{(16+4l)\eta}}{(1+\xi^2)(1+\nu^2)}.
\]
因此只须处理可分的模长至多 1 的 $j$、$h$ 系数，以及形如
$\phi(4\pi\sqrt{A_*D_* h j}/c_*)$ 的权，总费用 $O_*(ZX^{16\eta})$。$\phi$ 在 $x\asymp Y$ 有紧支撑，满足
$|\phi^{(l)}(x)|\ll_l (Z_1/Y)^l$，$Z_1=X^{4\eta}$。这里由光滑积分推得的 $\ll_*$ 只含原权的固定次对数，可先整体抽出。需要时用有限个光滑倍区间覆盖该支撑。

现在用 Drappeau Lemma 4.5。对三种谱分别 Cauchy，式 (D19) 及 $\infty$ 处普通大筛给出不计变换权时，在谱参数至多 $T_0$ 的贡献上界
\[
 \ll_*\sqrt{UV}\, A_*^\theta D_N^\theta
     (T_0^2+V/Q_*)^{1/2}(T_0^2+D_*U/Q_*)^{1/2}.
\]
全纯谱的参数可用权 $k$。对例外 Maass 谱用 $T_0=1$ 和 $|\Im t|\le\theta$，后者来自 Pascadi Theorem C 所记的 Kim–Sarnak 界。Blomer–Harcos–Michel Lemma 2.1 (2.11) 给变换至多
$O_*(Z_1^{2\theta}(1+Y^{-2\theta}))$。对实参数与全纯谱权，先用 (2.12) 的对数界覆盖至 $T_*=X^{5\eta}$，损失至多 $O_*(T_*^2)$。对更高的倍区间 $T_0/2<|t|\le T_0$，因 $T_*\gg 2Y+1$，用 (2.14) 取次数 4，变换至多
\[
 \ll (Z_1/T_0)^4(T_0^{-1/2}+Y/T_0) .
\]
首个区间可直接从 $T_*$ 起分倍，故满足该式所要求的下限。乘 $T_0^2$ 后对各倍区间求和 $\ll_* X^{16\eta}$，即便保留谱大筛中的 $T_0^\epsilon$ 损失也收敛。合并这些代价，小于 (D20) 预留的 $X^{80\eta}$。这里只用了已知的无条件谱指数。

### 6.4　合并和指数

由 $UV\le X^{6\eta}b^2 M^2/g$ 及 $1/2-\theta>0$，
\[
 \sqrt{UV}(1+Y^{-2\theta})
 \ll X^{3\eta}\frac{b M}{\sqrt g}
          \left(\frac M{|\Delta|}\right)^\theta .
\]
若端点取常数倍，改变隐常数即可。又 $(1+V/Q_*)^{1/2}(1+D_*U/Q_*)^{1/2}\ll X^{3\eta}b$。故 (D20) 乘回 (D13) 的前因子，使用 $Z\asymp M^{3/2}E_0$，当前 $m_1,m_2,g$ 的全部非零频（除已处理的频率）至多
\[
 \ll_* W X^{100\eta}\frac{bM^{3/2}X^\theta}{H\sqrt g}
     \left(\frac M{|\Delta|}\right)^\theta D_N^\theta.\tag{D21}
\]
对 $g\mid N\Delta$ 只有 $O_*(1)$ 种，$D_N$ 可增大为 $|\Delta|_N=\prod_{p\mid N} p^{\nu_p(|\Delta|)}$。固定非零差值时有 $O(M)$ 对。利用
\[
 \begin{aligned}
 \sum_{1\le j\le 2M}(M/j)^\theta j_N^\theta
 &\le M^\theta\sum_{d\mid N^\infty,\ d\le 2M}
                  \sum_{v\le2M/d}v^{-\theta}\\
 &\ll M\prod_{p\mid N}(1-p^{-(1-\theta)})^{-1}\ll_* M ,
 \end{aligned}
\]
得到所有不同素数对在 (D21) 中的总贡献
\[
 \ll_* W M^2 X^{100\eta+\lambda+(3/2)\beta+7/64-1/2}
      = W M^2 X^{-.01402499}.
\]
这小于 $O_*(WM^2/F)$。故 (D16) 对第 3 节的第一种情况在 $M\le X^{.251}$ 全段也成立，取 $l=1$。关键的余量来自 $\tfrac12-\tfrac7{64}-\tfrac32\cdot.251=.014125$。使用 Weil 界逐个 $e_2$ 取绝对值时，(D15) 没有这段余量。

## 7　结算

每个固定 $a,b$ 的代价如下。

* 跨侧替换误差 $O(X^{1-.0001})$，光滑边界 $O_*(X^{1-\eta})$。
* 低导子中心 $O_*(X^{1-.004})$，$G$ 的尾 $O_*(X^{1-\gamma/2}F^3)$，重复素因子及相应的互素条件 $O_*(X^{1-\alpha}F^3)$。
* 去中心和的两种取法合计 $O_*(X/\sqrt F)$，包括 $l$ 求和、区间分离和倍区间费用。所有分离发生在取定逐个 $q$ 的符号与截点以后。

最大者为 $O_*(X^{1-10^{-6}})$。对 $a,b\le X^\lambda$ 的全部项逐个相加，系数也只损 $X^{o(1)}$，得到 (D1)。特别，短除数侧可以同时用 $M_0(d)$ 与 $L_0(\ell)$，只要两者截点都不超过 $X^{10^{-8}}$。辅助的 $M_0(k)$ 截点固定为 $X^{.01}$，最终 (D1) 中 $k$ 仍带原始权。没有在原 $k$ 上另乘粗糙指示。

## 8　粗糙限制下的直接推论

取 $D,E,Q,K\asymp H$，$L=\log X$，$L_2=\log L$，$z_0=\exp(L/L_2)$。仍取任意子区间、独立截断和任意模数子集。对 $i=0,1$，任意 $A>0$，有
\[
 \boxed{\displaystyle
 \sum_{\substack{q\in\mathcal Q\\(q,N)=1}}\max_{0\le y<N}
 \left|\sum_{\substack{d\ell+qk=N,\ d\ell\le y\\
                  (d\ell,N)=1,\ P^-(d\ell k)>z_0}}
   (\log\ell)^i\mu(qk)\right|
 \ll_A XL^{-A}.}\tag{D22}
\]
这是 [F2_log.md](F2_log.md) 同侧两短除数项在截点小于 $z_0$ 时的粗糙情形，常数符号可吸收。它不包含 $\mu(d)\Lambda(\ell)$ 中未由短除数表示的部分。

取 $P_*=\prod_{p\le z_0\ {\rm or}\ p\mid N}p,\ P_0=\prod_{p\le z_0,\ p\nmid N}p$。原式中 $d,\ell$ 分别要求与 $P_*$ 互素，而 $k$ 只需与 $P_0$ 互素，因为 $(d\ell,N)=1$ 已迫使 $(k,N)=1$。这是在作任何展开前的等价改写。用 Möbius 容斥展开三个条件，各截于 $Y=X^{\lambda/3}$。说明截断误差。令 $\xi=\log L_2/(2\log z_0)$，则
\[
 \sum_{\substack{u\mid P_*\\u>Y}}\frac1u
 \le Y^{-\xi}\prod_{p\mid P_*}(1+p^{-1+\xi})
 \ll L^{O(1)}\exp(-\lambda L_2\log L_2/6).
\]
乘积估计同 [F2_arcs.md](F2_arcs.md) (C34) 后的有限因子证明。$P_0$ 亦同。于是出现这种长除数的 $n=d\ell$ 或 $m=qk$ 总共至多 $O_B(XL^{-B})$ 个，对任意 $B>0$ 成立。给定 $n$ 或 $m$ 后，计入三重容斥与全部分解的绝对权至多为固定次对数及 $\tau(n),\tau(m)$ 的固定次幂。由 Cauchy 和固定次除数矩，误差仍可省任意对数幂。

$d,\ell$ 两边的短除数系数直接满足 (D1)。对 $k$ 边固定一个 $t\mid P_0,\ t\le Y$，写 $q'=qt,\ k'=k/t$，则 $(q',N)=1$ 且 $\mu(qk)=\mu(q'k')$，不拆开后者。$q'$ 的范围为原模数集合乘以 $t$，固定 $t$ 后原 $q$ 由 $q'$ 唯一确定，截断照搬。新的长度为 $Qt,K/t$，满足 (D1) 的全部条件，包括两者乘积 $\asymp X$。逐个 $t$ 用 (D1) 后相加至多付 $Y$，仍有固定幂节省。与长除数误差合并得 (D22)。

## 9　扩至整个窄平衡带并允许 $j$ 求和

下面把原方程中的额外因子记为 $j_0$，以区别 (D13) 的 Fourier 频率 $j$。将第 1 节改为 $q,k,d,\ell$ 各在
$[X^{.499},X^{.501}]$ 的任意子区间内，$j_0$ 在 $[1,X^{.002}]$，允许任意 $|\gamma_{j_0}|\ll_*1$。其它量词及 $U,V$ 的截点不变。则
\[
 \boxed{\displaystyle
 \sum_{\substack{q\in\mathcal Q\\(q,N)=1}}\max_{0\le y<N}
 \left|\sum_{\substack{d\ell j_0+qk=N\\d\ell j_0\le y}}
       \gamma_{j_0} U(d)V(\ell)(\log\ell)^i\mu(qk)\right|
 \ll X^{1-1/2000000}.}\tag{D23}
\]
这覆盖 $h=d\ell\ge X^{.998}$ 的上述参数带。以下逐项说明第 1–7 节证明的变化。

### 9.1　分块和光滑尺度

先固定 $a,b$，仍用跨侧 (C10)。其中 $j_0$ 允许在给定区间的情形已经足以处理区间指示。对于任意 $\gamma_{j_0}$，该证明的非零频将 $U_{\rm BC}=j_0 a z$ 作为 Bettin–Chandee 的一个指标，固定 $U_{\rm BC}$ 时求和的每个分解可直接乘 $\gamma_{j_0}$，合并系数仅损 $O_*(1)$。其零频中用来消去的短除数在 $k$ 侧，$j_0$ 始终固定至 (C12) 之后，最后的调和求和允许此权。边界与大公因子误差原本就以除数矩或 $O_*(1)$ 的重数计。因此这一处跨侧误差仍为 $O_*(X^{1-.0001})$。

将五个变量按倍区间 $D,E,J,Q,K$ 分组。无解的组舍去，其余有 $DEJ,QK\ll X$。当其中任一个小于 $X^{1-\eta}$，可按相应乘积 $d\ell j_0$ 或 $qk$ 计数，合计 $O_*(X^{1-\eta})$。剩余的 $d,\ell$ 光滑化仍用相对宽度 $X^{-\eta}$。例如 $d$ 的边界有 $O(1+D X^{-\eta})$ 个整数，乘以 $O(E J)$ 和对侧除数界，给出同阶代价。

按 $J_N=\prod_{p\mid N}p^{\nu_p(j_0)}$ 分组，固定共同的 $J_N$。分组数仅 $O_*(1)$，因为任意 $\epsilon>0$ 下不超过 $X^{.002\epsilon}\prod_{p\mid N}(1-p^{-\epsilon})^{-1}$。改取
\[
 r=b j_0 d,\quad R=bJD,\quad B_0=R/\sqrt X,\qquad
 X^{-.001}\ll B_0\ll X^{.001+\lambda}.
\]
上界使用 $DJ\ll X/E$。现在 (D3) 的内层为
\[
 \sum_{j_0}\gamma_{j_0}\sum_{abj_0\mid r}
 f_{j_0}(r/R,qk/X)1_{qk\equiv N\bmod r}.
\]
在 $x=r/R,\ y=qk/X$ 下有 $d=(J/j_0)D x,\ \ell=X(1-y)/(JD x)$。因此 $x\asymp1$，$y$ 限于 $X^{-\eta}\ll y\ll1$，$1-y\gg X^{-\eta}$。可补入相应的光滑截断。因为 $X/(DEJ)\le X^\eta$，$f_{j_0}$ 的每阶导数至多损失 $O(X^{2\eta})$，整个函数另有一个对数的上界。下文将第 2–6 节估计中的 $\eta$ 改成 $\eta'=2\eta$。仍取 $W=X/M$，现在 $X^{-\eta}W\ll w\ll W$，(D8) 的 $\Psi$ 也可在 $x\asymp X^{-\eta}$ 附近过渡到零，导数费用被 $\eta'$ 包含。所有需要 $w$ 数量的地方只用上界 $O(W)$，限制 $l\mid w$ 时为 $O(W/l)$。

### 9.2　投影以及第一轮色散

给定 $r$，$j_0$ 的取法至多 $\tau(r)$。因此 (D5)、(D6) 及第 2 节中心求和的费用只多 $O_*(1)$ 和把 $\eta$ 改为 $\eta'$ 的损失，仍为 $O_*(X^{1-.004})$。第 3 节照旧，因为 $k\le X^{.501}<X^{2\beta}$ 且 $k\ge X^{.499}>T^2$。$j_0$ 与 $m,w$ 的取法无关。

把 $j_0$ 求和保留在 (D8) 的绝对值里面。在对角、至少有一个低导子项的离散误差以及全部周期平均中，固定 $r_1,r_2$ 后分别计至多 $\tau(r_1),\tau(r_2)$ 个 $j_0$ 即可，因各权及导数满足一致界。故 (D9)、(D10) 后的各界均不变，特别没有在这几项上损失 $J^2$。

### 9.3　两个不同的 $j_0$ 如何改变双 Poisson

只在非对角的两个完整同余的非零频中，固定平方后两边的指标 $j_1,j_2$。二者均有上述同一个 $J_N$。沿用 $r_i=g e_i,\ (e_1,e_2)=1$。因 $ab j_i\mid r_i$，必有 $ab J_N\mid g$。置
\[
 c_i=\frac{abj_i}{(abj_i,g)},\qquad e_i=c_i z_i .
\]
这恰好给出全部整除限制，且 $c_i\mid j_i/J_N$，故 $c_i\le X^{.002},\ (c_i,N)=1$。只须 $(c_1,c_2)=1$，否则 $(e_1,e_2)=1$ 不可能。也只须 $(c_i,m_i)=1$。

(D11)、(D12) 不变。第一次 Poisson 的 $H_0$ 变为 $B_0^2M/g$，定义 $H_1=X^{2\eta'}H_0$。第二次完成取变量 $z_1$，模数仍为 $m_1 e_2=m_1 c_2 z_2$。因为 $c_1$ 与模数互素，(D13) 的对应式为
\[
 \frac W{g E_0^2 M c_1}
 \sum_{0<|h|\le H_1}
 \sum_{|j|\le X^{4\eta'} M c_1}
 \sum_{\substack{z_2\ge1\\(z_2,m_2 c_1)=1}}
 \mathcal F(h,j/c_1,c_2 z_2/E_0)
   S(j,h C\overline{c_1};m_1c_2 z_2)+O(X^{-10}).\tag{D24}
\]
这里还要求 $(g,m_1m_2)=1$。条件 $(z_2,m_2c_1)=1$ 来自 $(e_2,m_2)=(e_2,c_1)=1$，因为已检查 $(c_2,m_2c_1)=1$。$\mathcal F$ 同第 5 节，把两端光滑权分别换成 $f_{j_1},f_{j_2}$。$E_0=R/g$，第二次完成的积分长度从 $E_0$ 改为 $E_0/c_1$，这解释了外因子和频率截断的变化。若 $E_0/c_i$ 比固定小常数还小，则该组原来就为空。

在第 5.3 节取绝对值后仍可对全部 $e_2\asymp E_0$ 求和，逆元 $\overline{c_1}$ 不改变公因子。故 $j=0$ 的界至多为 $O_*(WX^{2\eta'}B_0/(gH))$。对 $j\ne0$，频率长度多出的 $c_1$ 与外部 $1/c_1$ 抵消，(D15) 中只把 $b$ 换成 $B_0$、$\eta$ 换成 $\eta'$。若 $M\le X^{.16}$，逐个 $j_1,j_2$ 相加也至多为
\[
 O_*\big(WX^{.004+6\eta'+(3/2)(.001+\lambda)+(3/2).16-1/4}\big)
 \ll_* W/F .
\]
同理 $|j|=1$ 在 $M\le X^\beta$ 时仍可单独用 Weil 界。以下素数对上保留 $|h|=1$ 进入谱估计。

### 9.4　新的谱水平

剩下 $M>X^{.16}$，所以 $m_1,m_2$ 是不同素数，都大于 $c_1,c_2$。将第 6 节的参数改为
\[
 r_*=m_2 c_1,\qquad s_*=m_1 c_2,\qquad Q_*=m_1m_2 c_1 c_2,\qquad
 Z=s_*\sqrt{r_*}\,E_0/c_2 .
\]
于是 $(r_*,s_*)=1$，$(A_*,Q_*)=1$，这里仍有 $A_*=N/(g,N)$ 和 $D_*=|\Delta|/g_0$。由 (D12)，$C\overline{c_1}$ 正好同余于 $(N\Delta/g)\overline{r_*}\bmod s_* z_2$。所以 (D17) 中将 $e_2$ 换成 $z_2$，其余形式完全不变。$Q_*$ 不必平方自由，Assing–Blomer–Li (3.8) 仍用 $q=1,\ Q''=1$。现在
\[
 \begin{aligned}
 &U\le X^{2\eta'}B_0^2 M/g,\qquad V\le X^{4\eta'}M c_1,\\
 &Y^2\asymp\frac{U V|\Delta|g}{M^3 B_0^2 c_1}\ll X^{6\eta'},\qquad
 \frac V{Q_*}\ll X^{4\eta'}/M,\quad
 \frac{D_*U}{Q_*}\ll X^{2\eta'} B_0^2 .
 \end{aligned}
\]
在第 6.3 节的分离中 $c_*/Z=c_2z_2/E_0$，$j$ 替换成 $j/c_1$ 后归一化导数仍满足 (D14)，所以 (D20) 仍适用。合并时
\[
 \sqrt{UV}(1+Y^{-2\theta})
 \ll X^{3\eta'}\frac{B_0 M\sqrt{c_1}}{\sqrt g}
       (M/|\Delta|)^\theta .
\]
这里的 $\sqrt{c_1}$ 与 $Z\asymp M^{3/2}E_0\sqrt{c_1}$ 中的另一个 $\sqrt{c_1}$ 恰好抵消 (D24) 外面的 $1/c_1$。两项谱大筛的长度损耗至多 $O(X^{3\eta'}(1+B_0))$。因而 (D21) 只须把 $b$ 换成 $1+B_0$、$\eta$ 换成 $\eta'$。对全部非对角素数对沿用第 6.4 节的 $\Delta$ 求和，再对 $j_1,j_2$ 逐个相加，至多
\[
 \ll_* WM^2 X^{.004+100\eta'+.001+\lambda+(3/2)\beta+7/64-1/2}
      \ll_* WM^2/F .
\]
这已计入全部 $j_1,j_2$。故两种取法的 (D16) 及第 7 节结算仍然成立，证明 (D23)。

**粗糙推论。** 对 $d,\ell$ 保留 $[X^{.499},X^{.501}]$，对 $q,k$ 取稍内缩的 $[X^{.499001},X^{.500999}]$，则 (D23) 在去掉 $U,V$、加入 $(d\ell j_0,N)=1,\ P^-(d\ell j_0 k)>z_0$ 后有 $O_A(XL^{-A})$ 上界。按第 8 节对 $d,\ell,k$ 展开，$j_0$ 的限制直接放入 $\gamma_{j_0}$。内缩保证对 $t\le X^{\lambda/3}$ 有 $q'=qt,\ k'=k/t$ 满足 (D23) 的区间条件。长尾仍按 $n=d\ell j_0,\ m=qk$ 的固定次除数矩处理。
