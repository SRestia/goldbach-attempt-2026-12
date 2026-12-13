# F2 补充证明　Vaughan 双线性余项的幂省区间与小模数估计

**部分结果，未闭合。** 本文处理《F2_proof.md》式 (27) 的一部分，保留逐个模数的绝对值与各自选择的截点。下文 $X=N$ 为任一充分大的正偶数，采用题给 Dirichlet GRH。大小参数随 $X$ 变化，$\sim D$ 表示 $(D,2D]$。小写 $p$ 在本文没有保留给素数的专门含义，表中 $p$ 可以是合数。

## 1　结论与适用范围

令 $r=d\ell$，$d,\ell>X^{1/5}$。下表中的 $[a,b]$ 表示取值区间 $[X^a,X^b]$。固定任一行，要求 $r$ 落在给定区间，且 $d$ **至少有一个**除数 $p$ 落在该行最后一列。每对 $(d,\ell)$ 只计一次。

| 行 | $q$ | $r=d\ell$ | $p\mid d$ |
|---|---|---|---|
| A | $[0.491,0.509]$ | $[0.500,0.505]$ | $[0.020,0.090]$ |
| B | $[0.430,0.570]$ | $[0.500,0.505]$ | $[0.080,0.090]$ |
| C | $[0.499,0.501]$ | $[0.500,0.539]$ | $[0.042,0.043]$ |

令 $\mathcal D$ 为该行中允许的任意 $(d,\ell)$ 子集，$\mathcal Q$ 为该行中允许的任意 $q$ 子集。$\mathcal D$ 不随 $q$ 变化。对每对 $(d,\ell)$ 任选一个正整数区间 $I_{d,\ell}$，可取全体正整数。有

\[
 \boxed{\displaystyle
 \sum_{\substack{q\in\mathcal Q\\(q,N)=1}}
 \max_{0\le y<N}
 \left|\sum_{\substack{(d,\ell)\in\mathcal D,\ j\in I_{d,\ell}\\
                     d\ell j\le y,\ q\mid N-d\ell j}}
 \mu(d)\Lambda(\ell)\mu(N-d\ell j)\right|
 \ll X^{1-1/3000}. }\tag{T1}
\]

这三个区间有重叠。若取其并集，可按 $q$ 对三行的所属关系分成至多八组，各组使用一次容斥或对 $\mathcal D$ 作不交分割。$q$ 是题目所求的外层模数，$r$ 是把无权变量 $j$ 消去后出现的另一个模数。两者在这些范围中可以同时超过平方根。式 (T1) 不涉及全部 $(d,\ell)$，也没有处理 $q=1$。

## 2　输入和记号

前七节除 GRH 外所用的非初等算术估计为经典 Kloosterman 和的 Weil 界。第八节另用 Maynard 的三个已发表命题，第九节另用 Fouvry、Kowalski、Michel 的四项相关和界。记 $e_m(t)=\exp(2\pi i t/m)$，$\bar u$ 表示相应模数下的逆元。对任何正整数 $m$、整数 $a,b$，
\[
 \left|\sum_{u\bmod m}^{*}e_m(au+b\bar u)\right|
 \ll \tau(m)m^{1/2}(a,b,m)^{1/2}.\tag{T2}
\]
星号表示只对单位求和。已核对 James Maynard 的 [牛津大学存档稿 Lemma 10.4 及第 13 节](https://ora.ox.ac.uk/objects/uuid%3Ada3b7279-d413-4ab1-962e-afa5d67507c2/files/s6w924c97m) 和 [arXiv 版 Lemma 10.4 及第 13 节](https://arxiv.org/pdf/2006.08250)。该文《Primes in arithmetic progressions to large moduli III: uniform residue classes》发表于 *Memoirs of the AMS* 306 (2025), no. 1544。没有核读 AMS 排印版。第 3 节的两次 Cauchy 和完成求和受该文第 13 节启发，估计 (T6) 的证明只引用 (T2)。第 8 节才直接引用该文的分布命题。

用 $\ll_* B$ 表示对任意固定 $\epsilon>0$ 均有 $\ll_\epsilon X^\epsilon B$。所有长度、模数及频率至多为 $X$ 的固定次幂，固定次幂的除数函数损失、对数损失均可吸收在 $\ll_*$ 中。下文只在有界次的估计中使用这个记号，初始 $\epsilon$ 可取得任意小。

题给 GRH 有以下推论。若 $M,|t|,W\le X^{C}$，$W\ge1$，$\chi$ 为任意模 $M$ 的 Dirichlet 特征，$J\subseteq(W,2W]$ 是区间，则
\[
 \sum_{w\in J}\mu(w)\chi(w)w^{it}\ll_* \sqrt W .\tag{T3}
\]
这里常数允许依赖固定的 $C$。重述其推导以说明一致性。若 $\chi$ 非主，取 $F=L(s,\chi)$，若为主特征则取 $F=(s-1)L(s,\chi)/(s+1)$。在 $\Re s>1/2$ 上 $F$ 非零解析。由周期求和减均值后分部求和，固定右移半平面上 $F$ 至多按 $M(2+|\Im s|)$ 的固定次幂增长。对 $0<\delta<1/4$，在 $2+i\tau$ 为心、半径 $3/2-\delta/4$ 的盘上取解析对数，中心值取 Euler 积给出的有界分支。Borel–Carathéodory 定理给出半径 $3/2-\delta/2$ 内 $|\log F|\ll_\delta\log(2M(2+|\tau|))$。半径 $1/2$ 内有常数上界，三圆定理给半径 $3/2-\delta$ 内的上界 $O_\delta((\log(2M(2+|\tau|)))^{1-c_\delta})$，其中 $c_\delta>0$。故 $\sigma\ge1/2+\delta$ 且 $|\tau|\le X^{O(1)}$ 时 $1/L(\sigma+i\tau,\chi)\ll_*1$。将 $1/L(s-it,\chi)$ 的 Perron 积分在半整数端点从 $1+1/\log X$ 移至 $1/2+\delta$，取高度 $X^{10C+10}$。截断核误差逐项由 $(z/w)^{1+1/\log X}\min(1,X^{-10C-10}/|\log(z/w)|)$ 控制，$z$ 为截点。水平边和截断误差可忽略，竖边损失对数与 $W^\delta$。取足够小的 $\delta$ 即得 (T3)。额外的多项式大小互素限制并入提升后的特征即可。

## 3　一个带任意外系数的估计

令 $E,P,V,W\ge1$ 满足
\[
 E\le W,\qquad W\le EP^2\le VW .\tag{T4}
\]
令 $A$ 为固定有理数，以下出现的每个 $ep$ 均与其分子、分母互素，故 $A$ 在每个相关模数下都是单位。设 $p\sim P$ 为平方自由数，$(p,e)=1$。取 $|a_v|,|\lambda_{e,p}|,|b_w|\ll_*1$，$b_w$ 支撑于 $w\sim W$，且对以下用到的所有多项式大小模数、包括主特征在内的每个 $\chi$ 都有
\[
 \left|\sum_w b_w\chi(w)\right|\ll_*\sqrt W.\tag{T5}
\]
其余两个系数无分布条件。置
\[
 \mathcal B=\sum_{e\sim E}\sum_{p\sim P}\lambda_{e,p}
 \sum_{v\sim V}a_v\sum_w b_w\,1_{vw\equiv A\bmod ep}.
\]
则
\[
 \frac{|\mathcal B|}{VW}\ll_*
 \left(\frac EW\right)^{1/2}
 +\left(\frac EV\right)^{1/4}
 +\left(\frac{E^{7/2}P^6}{(VW)^2}\right)^{1/4}.\tag{T6}
\]

### 3.1　第一次 Cauchy 和零频

取固定非负光滑函数 $\psi$，支撑在 $(1/2,3)$，在 $[1,2]$ 上至少为 1。对 $e,v$ 用 Cauchy 后
\[
 |\mathcal B|^2\ll_* EVZ,\qquad
 Z=\sum_{e\sim E}\sum_v\psi(v/V)
 \left|\sum_{p}\lambda_{e,p}\sum_w b_w1_{vw\equiv A\bmod ep}\right|^2 .
\]
目标尺度是 $VW^2/E$。展开 $Z$，记 $g=(p_1,p_2)$，$p_i=gr_i$，$R=P/g$，$m=eg$。此时 $r_1,r_2\sim R$，且 $m,r_1,r_2$ 两两互素。$R$ 最小可为 $1/2$，以下计数仍成立。两个同余式等价于
\[
 w_1\equiv w_2\bmod m,\quad(w_i,mr_i)=1,\qquad
 v\equiv v_0\bmod mr_1r_2,\quad v_0\equiv A\bar w_i\bmod mr_i .
\]

若 $g>W/E$ 则 $m>W$，故 $w_1=w_2$。固定 $e,p_1,p_2$ 后，按乘积 $vw_1$ 的除数数目计，项数 $\ll_* VW/(mr_1r_2)$，用到 $mr_1r_2\ll EP^2\le VW$。对每个 $g$ 有 $O(E(P/g)^2)$ 组，故此部分合计 $\ll_* VW$。

现取 $g\le W/E$。对 $v$ 由光滑周期化的 Fourier 级数，令 $M=mr_1r_2$，则
\[
 \sum_{v\equiv v_0\bmod M}\psi(v/V)
 =\frac VM\sum_{h\in\mathbb Z}\widehat\psi(hV/M)e_M(hv_0).
\]
零频中，给定 $e,p_1,p_2$，用模 $m$ 特征正交展开 $w_1\equiv w_2\bmod m$ 的单位类，限制 $(w_i,r_i)=1$ 由提升特征处理。由 (T5)，两和之积平均后 $\ll_* W$。因此零频总计
\[
 \ll_*\sum_{g\le2P} E(P/g)^2\frac{Vg}{EP^2}W\ll_* VW .
\]

### 3.2　第二次 Cauchy

取任意小的固定 $\nu>0$，记 $H=X^\nu EP^2/V$。由于 $\widehat\psi$ 快速衰减，可将非零频截于 $0<|h|\le H/g$，总误差可小于 $X^{-100}$，所需分部积分次数允许依赖 $\nu$。若 $H/g<1$ 则没有保留的频率。

为使两次展开后的交叉因子互素，把所有相关素数独立等概率染红或蓝。对 $(r_1,r_2)=1$，其所有素因子分别全红与全蓝的概率为 $2^{-\omega(r_1r_2)}$。乘倒数再取期望，等于原和，且倒数 $\ll_*1$。因而只需对任意固定染色估计，限制 $r_1$ 全红、$r_2$ 全蓝，允许 $r_i=1$。

固定 $g$，抽出 $Vg/(EP^2)$，余下不依赖于 $w_i$ 的系数记为 $c_{e,r_1,r_2,h}$，包括染色的倒数权，均 $\ll_*1$。三元组 $e,w_1,w_2$ 在 $w_1\equiv w_2\bmod eg$ 下有 $O(W^2/g)$ 个，这里用 $g\le W/E$。对它们用 Cauchy，得到该 $g$ 的非零频部分
\[
 |Z_g^*|\ll_* \frac{Vg}{EP^2}\frac W{\sqrt g}\sqrt{Y_g},\qquad
 Y_g=\sum_{e\sim E}\ \sum_{\substack{w_1,w_2\sim W\\ w_1\equiv w_2\bmod m}}
 \left|\sum_{\substack{r_1,r_2,h\\(w_i,mr_i)=1}}
 c_{e,r_1,r_2,h} e_{mr_1r_2}(hv_0)\right|^2 .\tag{T7}
\]
这里 $b_w$ 的全部支撑和互素条件除了式中显示的单位条件，均已在 Cauchy 中去掉。

展开 $Y_g$，另一组指标记为 $s_1,s_2,h'$，并置
\[
 \Delta=h s_1s_2-h'r_1r_2,\quad
 R_i=[r_i,s_i],\quad D_i=(r_i,s_i).
\]
若 $\Delta=0$，给定 $h,s_1,s_2$ 后，$h',r_1,r_2$ 仅有 $O_*(1)$ 种分解。该部分
\[
 Y_{g,=}\ll_*(W^2/g)(H/g)R^2 .\tag{T8}
\]

### 3.3　非对角项的两次完成

设 $\Delta\ne0$。染色保证 $m,R_1,R_2$ 两两互素。CRT 展开后的相位在模 $m$ 的部分为
\[
 e_m\left(A\Delta\,\overline{r_1r_2s_1s_2}\,\bar w_1\right),
\]
因为 $w_1\equiv w_2\bmod m$。在模 $R_i$ 的部分是某个 $e_{R_i}(B_i\bar w_i)$。若素数 $l\mid r_i$ 且 $l\nmid s_i$，则 $B_i\bmod l$ 为 $h$ 的单位倍。交换 $r_i,s_i$ 时则为 $h'$ 的单位倍。这里用到 $r_i,s_i$ 平方自由及 $A$ 为单位。

分别将 $w_i\sim W$ 对模 $mR_i$ 完成。具体地，区间在每个剩余类内的计数函数，其归一化 Fourier 系数的绝对和 $\ll W/(mR_i)+\log(2mR_i)$，由有限几何级数即得。给定两个 Fourier 频率，两个 $w_i$ 在模 $m$ 共用一个单位变量，在模 $R_1,R_2$ 各有独立的单位变量。各加性频率经 CRT 分解仍为线性相位。故完整和分为三个 Kloosterman 和的乘积。

模 $m$ 的因子由 (T2) 至多 $\ll_*\sqrt{Eg}\,(eg,\Delta)^{1/2}$。在模 $R_i$ 的因子中，$l\mid D_i$ 时取平凡界 $l$，其余用 (T2)。所得上界为
\[
 \ll_* \sqrt{R_iD_i}\,(r_i,h)^{1/2}(s_i,h')^{1/2}
 \ll_* R\,(r_i,h)^{1/2}(s_i,h')^{1/2}.
\]
区间完成的两个费用分别为 $\ll_*1+\theta D_i$，其中 $\theta=Wg/(EP^2)$。以下三个求和界控制所有公因子损失。

* 固定非零 $\Delta$，有 $\sum_{e\sim E}(eg,\Delta)^{1/2}\ll_* E\sqrt g$，由展开 $(e,\Delta)$ 的因数并计倍数得到。
* 固定 $r_1,r_2$，有 $\sum_{0<|h|\le H/g}(r_1,h)^{1/2}(r_2,h)^{1/2}\ll_* H/g$，因为 $(r_1,r_2)=1$，对 $r_1r_2$ 的因数计非零倍数即可。$h'$ 同理。
* $\sum_{r,s\sim R}(1+\theta(r,s))\ll_*R^2(1+\theta)$，由 $\sum_{d\le2R}d(R/d)^2\ll R^2\log(2+R)$ 得到。

按以上顺序，先对 $e$ 求和，之后可在非负上界中放宽 $\Delta\ne0$ 的限制。得到
\[
 Y_{g,\ne}\ll_* E^{3/2}g R^6(H/g)^2
 \left(1+\frac{Wg}{EP^2}\right)^2 .\tag{T9}
\]
将 (T8)、(T9) 代入 (T7)，相对于目标尺度 $VW^2/E$，贡献至多为
\[
 \ll_* \frac{\sqrt H}{P g^{3/2}}
 +\frac{E^{3/4}PH}{Wg^3}\left(1+\frac{Wg}{EP^2}\right).
\]
因 $W\le EP^2$，对 $g$ 求和后，再加上第 3.1 节的贡献，得到
\[
 \frac Z{VW^2/E}\ll_* \frac EW+\frac{\sqrt H}{P}
 +\frac{E^{3/4}PH}{W}.
\]
取平方根并代入 $H$，初始 $\nu$ 可任意小，故得 (T6)。

## 4　还原到逐模绝对值和独立截断

对每个 $q$ 固定最大化的 $y_q$，并用复数 $z_q$，$|z_q|\le1$，将各自的和变为非负实数。记 $n=d\ell j$，$m=N-n=qk$。以下 $\kappa=0.0004$。

先作几项舍弃。每个 $n$ 的 $(d,\ell,j)$ 分解数和每个 $m$ 的 $(q,k)$ 分解数均 $\ll_*1$，$\Lambda(\ell)$ 的对数也可吸收。

1. $m<X^{1-\kappa}$ 的贡献 $\ll_* X^{1-\kappa}$。
2. $\ell$ 为真素数幂时，按 $\ell\mid n$ 计数，代价 $\ll_* X^{0.9}$，因为大于 $X^{1/5}$ 的真素数幂的倒数和 $\ll_* X^{-1/10}$。此处只需按倍区间用 $[1,T]$ 内至多 $O(\sqrt T\log(2T))$ 个真素数幂。若 $\ell$ 为素数且 $\ell\mid d$，则 $\ell^2\mid n$，同样有幂省。其余有贡献的 $r=d\ell$ 均平方自由。
3. 设 $a=(r,N)$。若 $a>X^\kappa$，则 $a\mid n,a\mid N$，故总计 $\ll_* X^{1-\kappa}$。其余 $r$ 选表内允许的最小除数 $p\mid d$，这个选择仅依赖于 $(d,\ell)$。统一取 $p'=p/(a,p)$，故只知 $p'\ge p/X^\kappa$，需相应核算指数。

因为 $(q,N)=1$，由 $a\mid m$ 得到 $k=ak'$。展开
\[
 \mu(m)=\mu(q)\mu(a)\mu(k')1_{(k',a)=1}
                 \sum_{c\mid q,\ c\mid k'}\mu(c).
\]
其中 $c>X^\kappa$ 必满足 $c^2\mid m$，这一段按 $\sum_{c>X^\kappa}X/c^2$ 计，误差仍为 $\ll_* X^{1-\kappa}$。记 $q=cv,\ k'=cw$，于是
\[
 m=ac^2vw,\qquad r=aep',\qquad
 vw\equiv (N/a)\overline{c^2}\pmod{ep'},\qquad
 \mu(k')=\mu(c)\mu(w)1_{(c,w)=1}.
\]
由 $(N/a,ep')=1$，只需考虑 $(c,ep')=1$ 的项。$p'$ 平方自由且 $(p',e)=1$。固定 $a,c$ 后，单位分数 $A=(N/a)/c^2$ 与 $e,p'$ 无关。

按 $e,p',v,w$ 取倍区间 $E,P,V,W$。同余式保证 $j=(N-m)/r$ 为整数。余下的范围可按下述方式分离。

* $m\ge X^{1-\kappa}$ 和 $1\le N-m\le y_{cv}$ 是随 $v$ 变化的 $w$ 区间。
* $j\in I_{d,\ell}$ 是随 $(d,\ell)$ 变化的 $vw$ 区间。

对前者的两个前缀以 $w$ 为变量，对后者以 $vw$ 为变量。将端点截到相应倍区间的总范围，空集取零，其余截点用 $\lfloor z\rfloor+1/2$。在 $\Re s=1/\log X$、高度 $X^{20}$ 使用截断 Perron 核，每个指示函数逐项误差 $O(X^{-16})$，因为真实变量为整数且至多 $O(X^2)$。即使去掉全部范围限制，其余变量的项数也远小于 $X^{16}$。每个核的绝对积分费用 $O(\log X)$。固定积分参数后，$v$ 权仅含 $z_{cv}$、$\mu(cv)$、互素及区间限制、端点因子和有界复幂。$w$ 权为 $\mu(w)1_{(w,ac)=1}$ 乘有界复幂，故由 (T3) 和分部求和满足 (T5)。给定 $a,e,p'$ 后，$d\ell=aep'$ 只有 $\ll_*1$ 种分解，其权包括 $j$ 区间的端点因子，合并为 $\lambda_{e,p'}$。这证明所有限制都与 (T6) 相容。特别地，$z_{cv}$ 没有任何分解条件。

## 5　参数核算

设该行 $r,p,q$ 的上下端指数分别为 $r_\pm,p_\pm,q_\pm$。在一个有贡献的倍区间内，取实际出现的一组参数，只差绝对常数因子可写作
\[
 E\asymp\frac{r}{ap'},\qquad P\asymp p',\qquad
 V\asymp q/c,\qquad W\asymp m/(aqc).
\]
记 $b=(a,p)$，则 $p'=p/b$，有 $1\le b\le a\le X^\kappa$。因此下列四项的 $X$ 指数上界分别为
\[
\begin{aligned}
 E/W &: r_+-p_-+q_+-1+3\kappa,\\
 E/V &: r_+-p_--q_-+\kappa,\\
 W/(EP^2) &: 1-r_--q_--p_-+\kappa,\\
 E^{7/2}P^6/(VW)^2 &: \tfrac72 r_++\tfrac52 p_+-2+6\kappa .
\end{aligned}
\]
第一项用了 $b\le X^\kappa$，第二项用了 $b/a\le1$。第四项来自 $r^{7/2}(p')^{5/2}c^4/(a^{3/2}m^2)$。另有 $EP^2/(VW)\asymp rp'c^2/m\ll X^{0.539+0.09-1+3\kappa}$。逐行计算前四项得到

| 行 | $E/W$ | $E/V$ | $W/(EP^2)$ | $E^{7/2}P^6/(VW)^2$ |
|---|---:|---:|---:|---:|
| A | $-0.0048$ | $-0.0056$ | $-0.0106$ | $-0.0051$ |
| B | $-0.0038$ | $-0.0046$ | $-0.0096$ | $-0.0051$ |
| C | $-0.0008$ | $-0.0016$ | $-0.0406$ | $-0.0036$ |

所有行均满足 (T4)。按 (T6) 各段的归一化界 $\ll_* X^{-0.0004}$。有 $VW\ll X/(ac^2)$，故对 $a\mid N$、$c\le X^{0.0004}$、所有倍区间求和后，连同 $O_*(X^{1-0.0004})$ 的舍弃项，得到 (T1)。这里 $0.0004>1/3000$，可以吸收 $\ll_*$ 的损失。

## 6　断点

本法在 (T6) 中需要 $E$ 同时小于 $V,W$ 并留有幂次余量。若忽略 $a,c$ 等短因子，取 $r=X^{1/2+\delta}$、$p=X^\gamma$、$q=X^{1/2+\sigma}$、$m\asymp X$，便需要
\[
 \delta+|\sigma|<\gamma,\qquad
 \tfrac72\delta+\tfrac52\gamma<\tfrac14 .
\]
这是此估计给出的可用范围，不是对其他方法的否定。特别是 $d$ 为大素数时未必存在适用的 $p$。$q=1$ 时 $v$ 只有一个取值，这一路的非零频对角项失去节省。还未证明《F2_proof.md》式 (27) 在剩余区域的全对数幂界，更未证明全体充分大偶数的哥德巴赫结论。

## 7　不对称 Vaughan 截点的推论

上述三行使用原式 (27) 的对称截点。若要去掉额外的除数要求，可以改变 Vaughan 恒等式中的两个截点。现取
\[
 U=X^{0.04},\quad V_0=X^{0.455},\qquad
 X^{0.484}\le q\le X^{0.516}.
\]
令 $T_q(y)=\sum_{n\le y,\ q\mid N-n}\Lambda(n)\mu(N-n)$，并记
\[
 B_q(y)=
 \sum_{\substack{d>U,\ \ell>V_0,\ d\ell>X^{0.521}\\
                 j\ge1,\ d\ell j\le y,\ q\mid N-d\ell j}}
 \mu(d)\Lambda(\ell)\mu(N-d\ell j).
\]
则
\[
 \sum_{\substack{X^{0.484}\le q\le X^{0.516}\\(q,N)=1}}
 \max_{0\le y<N}|T_q(y)-B_q(y)|
 \ll X^{1-1/3000}.\tag{T10}
\]

**证明。** 《F2_proof.md》式 (26) 在任意正的 $U,V_0$ 下都是恒等式。首项按 $\tau(N-n)$ 计重是 $O_*(X^{0.455})$，中间两项按该文件的式 (25) 取 $D\le UV_0=X^{0.495}$，$H_0=X^{0.516}$，再用分部求和吸收对数，合计为 $O_*(X^{0.995})$。

末项在 $d\ell\le X^{0.521}$ 时必有
\[
 X^{0.495}<r=d\ell\le X^{0.521},\qquad
 X^{0.04}<d<X^{0.066}.
\]
因此在第 4 节中直接取 $p=d$。此处 $\ell>X^{0.455}$，剔除真素数幂的费用比第 4 节更小，$\ell$ 为素数时更不可能整除 $d$。$d>X^{1/5}$ 这个旧条件在第 3、4 节的证明中没有其他用途。将 $(r_-,r_+,p_-,p_+,q_-,q_+)=(0.495,0.521,0.04,0.066,0.484,0.516)$ 代入第 5 节，所得四个指数上界依次为
\[
 -0.0018,\qquad -0.0026,\qquad -0.0186,\qquad -0.0091 .
\]
其余条件 $(EP^2)/(VW)\ll X^{0.521+0.066-1+3\kappa}$ 也满足。故 (T6) 加舍弃项仍给 (T1) 的幂省，证得 (T10)。

这一调整把一个合适的除数直接作为 Vaughan 变量，因而该模数带内与 $r\le X^{0.521}$ 有关的部分全部处理完毕。仍要控制 $B_q(y)$。若考虑中心化偏差 $T_q(y)-T_1(y)/\varphi(q)$，则另须保留 $T_1(y)/\varphi(q)$，式 (T10) 本身未估该项。带粗糙性限制的相应应用还要在两端截断容斥，未将这一步列入 (T10) 的结论。

## 8　包含 $q=1$ 的另一族部分结果

本节恢复 $d,\ell>X^{1/5}$。取固定的正数 $\alpha,\beta$，满足
\[
 \gamma=\alpha+\beta\in[0.1005,0.1247],\qquad
 \beta-\alpha\ge0.0005,\qquad 0.6\alpha+\beta\le0.0999 .
\]
用 $\log_X t=(\log t)/\log X$。将 (T1) 的集合限制改为以下条件。

* $1\le q\le X^{2\gamma-0.0005}$。
* $0.500005\le\log_X r\le0.500015$，其中 $r=d\ell$。
* $d$ 有两个互素的除数 $p_2,p_3$，满足 $|\log_X p_2-\alpha|,|\log_X p_3-\beta|\le0.00001$。

其余仍允许任意子集 $\mathcal D,\mathcal Q$ 以及区间 $I_{d,\ell}$，重复的除数选择不重复计数。此时对每个固定 $A>0$，
\[
 \sum_{\substack{q\in\mathcal Q\\(q,N)=1}}
 \max_{0\le y<N}
 \left|\sum_{\substack{(d,\ell)\in\mathcal D,\ j\in I_{d,\ell}\\
                     d\ell j\le y,\ q\mid N-d\ell j}}
 \mu(d)\Lambda(\ell)\mu(N-d\ell j)\right|
 \ll_{A,\alpha,\beta} X(\log X)^{-A}.\tag{T11}
\]
例如 $(\alpha,\beta)=(0.005,0.096)$ 给出 $q\le X^{0.2015}$，$(0.062,0.06265)$ 给出 $q\le X^{0.2488}$。本节的 $q=1$ 结论只含上面指定的 $(d,\ell)$，没有推出全和 $T_1(y)$ 的节省。

### 8.1　引用的三个分布命题

出处为 [Maynard III，牛津大学存档稿，Definition 1 及 Propositions 5.2–5.4](https://ora.ox.ac.uk/objects/uuid%3Ada3b7279-d413-4ab1-962e-afa5d67507c2/files/s6w924c97m)，亦核对了 [arXiv 版第 8–10 页](https://arxiv.org/pdf/2006.08250)。以下按本文符号列明所用形式。令 $x$ 为该命题的大参数，$\varepsilon$ 为足够小的固定正数，取 $\varepsilon\le10^{-6}$。设 $D>0$ 为拟取得的对数幂。对模数 $h$ 和单位类 $b$，置
\[
 \Delta_h(t;b)=1_{t\equiv b\bmod h}-\frac{1_{(t,h)=1}}{\varphi(h)} .
\]
对两个长度 $Z,M$，$ZM\asymp x$，记
\[
 F_h(b)=\sum_{u\sim Z,v\sim M}A_u B_v\Delta_h(uv;b).
\]
要求 $|A_u|\le\tau(u)^D$，$|B_v|\le\tau(v)^D$，且 $A_u$ 满足式 (4.1) 的 Siegel–Walfisz 条件，即对所有正整数 $d_0,k$、$(b,k)=1$ 和任意 $J>1$，
\[
 \left|\sum_{\substack{u\sim Z\\(u,d_0)=1}} A_u\Delta_k(u;b)\right|
 \ll_J Z\tau(d_0)^{O(1)}(\log Z)^{-J}.
\]

1. **Proposition 5.2。** 设 $Q_1Q_2Q_3=x^{1/2+\delta}$，并满足
\[
 Q_2 x^{6\delta+5\varepsilon}\le Q_3\le
 \frac{x^{1/10-3\delta-5\varepsilon}}{Q_2^{3/5}},\quad
 \max(Q_1 x^{2\delta+5\varepsilon},Q_2Q_3 x^{1/4+13\delta/2+5\varepsilon})
 <Z<\frac{x^{1/2-3\delta-5\varepsilon}}{Q_2}.
\]
则对 $h_i\sim Q_i$ 求和、$h=h_1h_2h_3$，有 $\sum_{h_1,h_2,h_3}\max_{(b,h)=1}|F_h(b)|\ll_D x(\log x)^{-D}$。

2. **Proposition 5.3。** 设 $QR=x^{1/2+\delta}$，
\[
 Q^7R^{12}<x^{4-10\varepsilon},\qquad
 x^{2\delta+\varepsilon}Q<Z<x^{1-\varepsilon}/Q .
\]
则
\[
 \sum_{h_1\sim Q}\max_{(b_0,h_1)=1}
 \sum_{h_2\sim R}\max_{\substack{(b,h_1h_2)=1\\b\equiv b_0\bmod h_1}}
 |F_{h_1h_2}(b)|\ll_D x(\log x)^{-D}.
\]
尤其需要核实不同 $h_2$ 之间的同余兼容性。

3. **Proposition 5.4。** 设 $QR=x^{1/2+\delta}$，$MN_1N_2N_3\asymp x$，且
\[
 M<(\log x)^{-C}\min(Rx^{-4\delta},\,Q^{1/2}x^{-2\delta}),
\]
其中 $C=C(D)$ 足够大。令 $|B_v|\le\tau(v)^D$，令三个光滑函数 $\psi_i$ 支撑在 $[1,2]$，各阶导数满足 $\|\psi_i^{(j)}\|_\infty\ll ((j+1)\log x)^{Dj}$。则对 $h_1\sim Q,h_2\sim R$，$h=h_1h_2$，有
\[
 \sum_{h_1,h_2}\max_{(b,h)=1}
 \left|\sum_{v\sim M}B_v
 \sum_{n_i\sim N_i}\prod_{i=1}^3\psi_i(n_i/N_i)
 \Delta_h(vn_1n_2n_3;b)\right|
 \ll_D x(\log x)^{-D}.
\]
该命题没有对 $B_v$ 加 Siegel–Walfisz 要求。证明使用已发表的命题整体，包括其中的高维指数和工具。

### 8.2　先去中心项，再作恒等式分解

写 $L=\log X$。沿用第 4 节的 $m,q,k,a,c,v,w$ 和对偶符号。保留 $m\ge X/L^B,c\le L^B$，$B$ 仅依赖于 $A$ 且足够大。真素数幂和 $\ell\mid d$ 仍按原界舍弃。以下说明如何处理不能直接以 $X^\epsilon$ 计费的误差。

对任意固定正整数 $j$，$\sum_{t\le 2X}\tau_j(t)^2\ll_j XL^{j^2-1}$，这是因为 $\tau_j^2\le\tau_{j^2}$，再对卷积中的前 $j^2-1$ 个因子求调和和。前一不等式可逐素数将两组指数分拆视作一个非负整数矩阵的行和、列和，每对分拆都对应至少一个矩阵。任意固定次的除数矩也可这样处理。

舍去的 $m<X/L^B$ 或某 $c>L^B$ 满足 $c^2\mid m$ 的整数共有 $O(X/L^B)$ 个。在每个整数上按固定个数的除数函数乘积计重，Cauchy 和上述矩界给总费用 $O(XL^{C_0-B/2})$，$C_0$ 为绝对常数。对 $a=(r,N)$，同一截点会牵涉 $\sum_{a\mid N,\ a>L^B}1/a$，不能直接用 $\tau(N)$ 的逐点界。为此对 $a$ 另取截点

\[
 Y=\exp((\log L)^3).
\]
对 $a>Y$，Rankin 界给
\[
 \sum_{a\mid N,\ a>Y}\frac1a
 \le Y^{-1/\log L}\prod_{p\mid N}(1-p^{-1+1/\log L})^{-1}
 \ll \exp(-(\log L)^2)(\log L)^{O(1)} .
\]
确实，$p\le L^2$ 时 $p^{1/\log L}\le e^2$，其余 $p\mid N$ 至多 $O(L)$ 个。对 $n$ 按倍数计、再用上述矩界和 Cauchy 即可舍弃。

保留 $a\le Y$，并置 $h=r/a$。如第 4 节，固定 $a,c$，要求 $(c,h)=1$，$m=ac^2vw$，原始同余为 $vw\equiv b_*\bmod h$，其中 $b_*=(N/a)/c^2$ 是单位分数类。$v$ 有任意有界权，$w$ 权为 $\mu(w)1_{(w,ac)=1}$。对每个 $r$，所有相关 $(d,\ell)$ 权的绝对值之和至多 $\sum_{\ell\mid r}\Lambda(\ell)=\log r$。

将同余指示函数换为 $\Delta_h(vw;b_*)$。给定 $v,d,\ell$ 后，$w$ 受一个区间限制，故换出的中心项由 (T3) 在该区间上给出 $O_*(\sqrt{X/v}/\varphi(h))$，互素限制包括 $ach$。用 $\sum_{h\le X}1/\varphi(h)\ll L$ 和 $v\le X^{0.249}$，再对 $a\le Y,c\le L^B$ 求和，总费用 $\ll_* X^{0.625}$。

令 $\mu_0=\mu 1_{[1,(2X)^{1/5}]}$。对 $w\le2X$ 用精确恒等式
\[
 \mu(w)=\sum_{i=1}^{5}(-1)^{i-1}\binom5i
       (\mu_0^{*i}*1^{*(i-1)})(w).\tag{T12}
\]
这里 $1^{*0}$ 为卷积单位。证明是展开 $\mu*(1_{\{1\}}-\mu_0*1)^{*5}$，其在该范围内为零，因为括号中的函数仅支撑于大于 $(2X)^{1/5}$ 的整数。将 $(w,ac)=1$ 加在每个因子上。对系数为 $1$ 的每个变量 $n_i$，以 $\sum_{t_i\mid (ac,n_i)}\mu(t_i)$ 去掉互素条件，代入 $n_i=t_i z_i$。写 $T=\prod t_i$，空积为 1。若 $(T,h)>1$ 则偏差两项都为零，否则改用单位类
\[
 b=(N/a)/(c^2 T)\pmod h.
\]
对固定 $a,c,t_i$，此分数不随 $h$ 改变。以后系数为 $1$ 的变量称为自由变量。余下的积包括 $v$、至多五个带 $\mu_0$ 的因子、至多四个自由因子，其总积为 $m/(ac^2T)$。

### 8.3　可分离的短区间与光滑权

取 $\rho=L^{-B'}$，其中 $B'$ 在 $B$ 之后取得足够大。对 $v$ 及带 $\mu_0$ 的变量按相邻端点之比 $1+\rho$ 切分。自由变量使用非负的光滑单位分解，分别支撑在 $[s_i,s_{i+2}]$，$s_i=(1+\rho)^i$，$i\in\mathbb Z$。具体取
\[
 f(t)=1_{t>0}e^{-1/t},\qquad
 F(t)=\frac{\int_{-\infty}^t f(z)f(1-z)\,dz}
             {\int_0^1f(z)f(1-z)\,dz}
\]
（$t\le0$ 时 $f$ 按零定义）。使用
$F((t-s_i)/(s_{i+1}-s_i))-F((t-s_{i+1})/(s_{i+2}-s_{i+1}))$。
它们望远镜求和为 1。正实 $t\le1$ 处以半径 $t/2$ 作 Cauchy 导数估计，得 $|f^{(j)}(t)|\le C^{j+1}(j!)^2$。故按 $N_i=3s_i/4$ 归一化后，所得函数支撑于 $[1,2]$，上界 1，总变差至多 2，$j$ 阶导数至多 $(C(j+1)^2 L^{B'})^j$（$j\ge1$）。这符合第 8.1 节中足够大的 $D$。

每个非空小盒取各变量一个实际正整数代表，令 $x$ 为这些整数之积，$m_0=ac^2Tx$。把原范围
\[
 X/L^B\le m<N,\quad 1\le N-m\le y_{cv},\qquad (N-m)/r\in I_{d,\ell}
\]
中的 $m$ 换成 $m_0$，最后的区间解释为实区间，原同余部分通过 $r\mid N-m$ 自动保证整数性。对中心项也始终按实区间解释。更换后第一条件只选盒子，第二条件只改 $v$ 权，第三条件只改 $(d,\ell)$ 权。保留盒子满足
\[
 X/L^B\le m_0<X,\qquad x=X^{1+o(1)},\qquad x\le X/(ac^2T).
\]
每个固定的 $a,c,t_i$ 只有 $L^{O_{B'}(1)}$ 个相关小盒。

以下核实更换范围的误差。仅当 $m$ 距某一端点 $O(\rho X)$ 时会造成差异，且 $1\le m\le 2X$。同一实际元组在所有光滑小盒上的绝对分解权合计为 1，所以毋须再乘盒数。对固定 $a,c,t_i$ 有如下计数。

* 对不依赖 $(d,\ell)$ 的端点，按 $v$ 数 $z=m/(ac^2Tv)$ 的可能整数值，坏对数 $\ll \rho XL+X^{0.249}$。若 $m\ne N$，原始同余中所有 $r$ 均整除 $|N-m|$，按 $\tau_j(|N-m|)$ 计重即可。中心项权重按 $\sum_h L/\varphi(h)\ll L^2$ 计。$m=N$ 的原始同余部分直接按所有 $r\le X^{0.500015}$ 计费 $\ll_* X^{0.501}$。
* 对依赖 $(d,\ell)$ 的端点，先按 $d,\ell$ 固定区间。原始同余中 $m\equiv N\bmod r$，未加权的 $(m,d,\ell)$ 数至多
\[
 \ll \sum_{d\ell\le X^{0.500015}}(1+\rho X/(d\ell))
 \ll X^{0.501}+\rho XL^2 .
\]
中心项按每个端点 $O(1+\rho X)$ 个整数和 $\sum_h L/\varphi(h)\ll L^2$ 计。

上述两项再以 Cauchy 加入各变量分解数和对数权。原始同余在 $m\ne N$ 时，二次矩至多为固定次除数函数在 $m,|N-m|$ 上乘积的和再乘固定对数幂，因而为 $O(XL^{C_1})$。中心项同样使用 $m$ 的除数矩与调和和。$C_1$ 可取绝对常数。于是每个固定 $a,c,t_i$ 的误差至多为 $O(XL^{C_2}\rho^{1/2}+X^{0.8})$。

为避免在最后一界上直接损失 $Y$，可在求坏对数和矩界**之前**将 $a,c,t_i$ 全部合并。第一种端点在原变量 $q,m$ 上只依赖 $q$，故坏 $(q,m/q)$ 的计数仍为 $O(\rho XL+X^{0.249})$。第二种端点的 $(m,d,\ell)$ 计数无需改变。原始同余中 $a$ 由 $r,N$ 决定，$c,t_i$ 及其余变量的选择数至多是 $m$ 的固定次除数函数。中心项对固定 $m$ 只需计 $a\mid m$，每个 $a$ 的 $h$ 和仍为 $O(L^2)$。所有额外乘数均可用同一除数矩论证吸收，$m=N$ 另按 $O_*(X^{0.501})$ 计。合计误差 $\ll XL^{C_3}\rho^{1/2}+X^{0.8}$，$C_3$ 与 $B'$ 无关。取 $B'$ 足够大即可。

### 8.4　模数分组及 Siegel–Walfisz 条件

保留的 $r$ 平方自由，$\ell$ 是大于 $X^{1/5}$ 的素数，$\alpha,\beta<0.1$。故 $r$ 的两个所需小除数必已整除 $d$。按 $r$ 唯一选择一组，例如按字典序取第一组。写
\[
 h_2=p_2/(p_2,a),\qquad h_3=p_3/(p_3,a),\qquad
 h_1=h/(h_2h_3).
\]
三者两两互素。对 $h_i$ 或下文指定的两两乘积各自作倍区间切分。指定 $a$ 后，分组后的任一模数元组都决定 $r$，且 $r$ 仅有一种指定分组。故各元组的系数只损失至多 $\log r$，不需以逐点的除数上界支付多重分解费用。

令 $u_i=\log_x Q_i$ 为三个模数因子的倍区间长度指数，合并两因子时用其乘积实际所在的倍区间。给定小盒后，$x=X^{1+o(1)}$，$a,c,T=X^{o(1)}$。因而各组可取
\[
 0.000004\le\delta\le0.000016,\qquad
 |u_2-\alpha|,|u_3-\beta|\le0.000011,
\]
其中 $\delta$ 是该组模数长度乘积的 $\log_x$ 减去 $1/2$。合并时相应的 $u_i$ 之和与新长度指数只差 $o(1)$。下述不等式都留有固定余量。

各变量按代表值计算 $\log_x$ 指数，这些指数非负，和为 1。一个子乘积若有指数 $z\in[\lambda,1/2]$，其中
\[
 \lambda=0.50015-\gamma ,
\]
则取该子乘积作 $u$，其余作另一个变量。各自的长度取代表值之积的 $3/4$ 即可包含整盒。这两个卷积系数都受某固定次的 $\tau$ 控制。指数 $z\ge0.37545$，而任意外系数的变量 $v$ 指数至多 $0.249$，故子乘积中有一个带 $\mu_0$ 的因子或自由因子，长度至少 $x^{0.01}$。

核实这个子乘积满足第 8.1 节的 Siegel–Walfisz 条件。对于 $k>(\log x)^{C(J)}$，以系数的二次矩和单类中至多 $1+Z/k$ 个整数作 Cauchy，中心项用 $\varphi(k)\gg\sqrt k$，取 $C(J)$ 充分大即可。对于更小的 $k$，按非主特征展开。条件 $(u,d_0)=1$ 分配到各因子。对刚指出的长因子以容斥去掉与 $d_0$ 的互素条件，至多 $\tau(d_0)$ 项。若为自由因子，按周期求和后分部求和给出每项 $O(k)$。若为带 $\mu_0$ 的因子，固定倍数 $f\mid d_0$ 后写成 $f n$，用 $\mu(fn)=\mu(f)\mu(n)1_{(n,f)=1}$，非空时 $f\le 2X$，再用 (T3)，把额外的 $(n,acf)=1$ 并入特征。两种情况均有相对于该因子长度的固定幂省，余因子按其长度平凡估计。这给出任意所需的对数幂和允许的 $\tau(d_0)$ 损失。归组后整个小盒都在相应的倍区间内，因而此处特征和能逐因子分离。

### 8.5　覆盖每一个小盒

**有上述子乘积。** Proposition 5.2 的两个 $Q_3$ 约束来自 $\beta-\alpha\ge0.0005$ 和 $0.6\alpha+\beta\le0.0999$。下界的两个指数至多为
\[
 0.500075-\gamma,\qquad 0.250131+\gamma,
\]
均小于 $\lambda$，上界指数至少为 $0.499936-\alpha$。故可取该命题覆盖 $\lambda\le z\le0.4999-\alpha$。

余下 $0.4999-\alpha<z\le1/2$ 用 Proposition 5.3，合并 $h_1h_2$ 作第一因子，$h_3$ 作第二因子。下界指数至多为 $0.500061-\beta$，上界指数大于 $1/2$。另有
\[
 \log_x(Q^7R^{12})=7(1/2+\delta)+5\log_x R<4-10\varepsilon ,
\]
因为条件推出 $\alpha\ge0.0015$ 和 $\beta\le0.099$。所选 $b=(N/a)/(c^2T)$ 是固定分数，在所有保留的模数上为单位。故固定 $h_1h_2$ 后各 $h_3$ 的 $b$ 在前一模数下相同，满足相容要求。

**没有上述子乘积。** 由取补集，也不存在和在 $[\lambda,1-\lambda]$ 的指数子集。若某因子的指数大于 $1-\lambda$，它必为自由因子。固定其余变量后，在该因子上逐类计数并用总变差，单个模数的偏差为 $O(1+\tau(h)/\varphi(h))$。因为类计数的误差至多常数，中心项的互素限制以容斥计。模数至多 $x^{0.501}$，其余变量长度积至多 $x^{0.4}$，故此类小盒有幂省。

否则全部因子指数都小于 $\lambda$。从大到小记为 $s_1,s_2,s_3,\ldots$。若 $s_3\le1-2\lambda$，从 $s_2$ 起依次累加至首次达到 $\lambda$。由于 $1-s_1>\lambda$，一定可以达到，且最后一步增加至多 $1-2\lambda$，矛盾。故
\[
 s_1\ge s_2\ge s_3>1-2\lambda=2\gamma-0.00030.
\]
三个因子均为自由因子，因为 $v$ 的指数至多 $2\gamma-0.0005+o(1)$，带 $\mu_0$ 的因子至多 $0.2+o(1)$。三者两两之和均大于 $\lambda$（用 $\gamma\ge0.1005$），所以都大于 $1-\lambda$。因此三者总和大于 $3(1-\lambda)/2$，其余变量合并后的长度 $M$ 满足
\[
 \log_x M\le0.250225-1.5\gamma+o(1).
\]
取 $Q$ 对应 $h_1$，$R$ 对应 $h_2h_3$，则 $\log_x R\ge\gamma-0.000022+o(1)$。上式指数严格小于 $\log_x R-4\delta$ 及 $\tfrac12\log_x Q-2\delta$，且有固定余量。故任意固定的 $(\log x)^C$ 因子均可容纳。三个自由因子使用第 8.3 节的光滑权，合并后剩余系数为固定次除数函数所控制，正好可用 Proposition 5.4。

### 8.6　总费用及局限

每个小盒在每个模数组上的上界为 $O_D(x(\log x)^{-D})$，模数系数另付 $O(L)$。有幂省的小盒同样满足此界。模数组数、小盒数都只有 $L$ 的固定次幂。因 $x\le X/(ac^2T)$，对所有外层参数求和只需估计
\[
 \sum_{a\mid N}\sum_{c\ge1}\frac{\tau(ac)^4}{ac^2}
 \le
 \left(\sum_{c\ge1}\frac{\tau(c)^4}{c^2}\right)
 \prod_{p\mid N}\left(\sum_{j\ge0}\frac{(j+1)^4}{p^j}\right)
 \ll L^{O(1)} .
\]
先按 $A$ 选 $B,B'$，再取 $D$ 足够大以覆盖导数界、系数界和全部对数损失。合并误差即得 (T11)。

若将本证明的外层模数直接增至 $X^{0.3}$，则 $v$ 可能是最后三个大因子之一。例如指数为 $0.30,0.35,0.35$ 时，任意 $v$ 权不符合 Proposition 5.4 所需的三个光滑权，而两个因子合并后的较短边也进不了上述 Type II 区间。这是本节推导的具体断点。

## 9　用两个光滑变量和 Kloosterman 和四次矩扩大范围

保留第 8 节的 $\alpha,\beta,\gamma$、$r$、$d,\ell$ 及两个互素除数的全部条件。式 (T11) 的外层模数范围可扩大至
\[
 \boxed{1\le q\le X^{\gamma+0.1493}.}\tag{T13}
\]
例如 $(\alpha,\beta)=(0.06205,0.06265)$ 时 $\gamma=0.1247$，可取 $q\le X^{0.274}$。以下的额外估计对每个保留的平方自由模数分别成立。

### 9.1　平方自由模数的四次矩

对正整数 $H$ 记
\[
 S_H(a,b)=\sum_{z\bmod H}^{*} e_H(az+b\bar z),\qquad
 K_H(y)=H^{-1/2}S_H(1,y).
\]
用到 Fouvry、Kowalski、Michel《A study in sums of products》的 [正式发表版 Corollary 3.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4375377/)（[arXiv 稿第 18 页 Corollary 3.3](https://arxiv.org/pdf/1405.2293)）。取秩 2、四个变换 $w\mapsto a_iw$、加性扭曲为零。若 $p$ 为素数且四个 $a_i\bmod p$ 均非零，其中有某个值出现奇数次，则
\[
 \left|\sum_{w\bmod p}\prod_{i=1}^4 K_p(a_iw)\right|\ll \sqrt p.
\]
文献的整体负号在四次乘积中消去，$w=0$ 单项可单独计。若有 $p\mid a_i$，则以 $K_p(0)=-1/\sqrt p$ 和 (T2) 也有此界。

对平方自由 $H$、$U\ge1$、$|c_u|\le1$，下证
\[
 \sum_{w\bmod H}
 \left|\sum_{0<|u|\le U} c_u K_H(uw)\right|^4
 \ll_* \sqrt H\, U^4+H U^2 .\tag{T14}
\]
由于 $K_H$ 为实数，展开后每个四元组的完整和按 CRT 分解。模 $p\mid H$ 的局部参数 $u_i w$ 同乘单位 $\overline{H/p}^{\,2}$，不改变相等关系。记 $D\mid H$ 为使四个 $u_i$ 在模 $p$ 下能配成两对相同值的所有素数 $p\mid H$ 的乘积。由上述相关界和 (T2)，完整和 $\ll_* \sqrt{HD}$。

按所选配对把 $D$ 分成两两互素的 $D_1D_2D_3$，依次对应配对 $(12)(34),(13)(24),(14)(23)$。固定此分解后，先选 $u_1$，再选 $u_2,u_3,u_4$，它们依次属于指定的模 $D_1,D_2D_3,D$ 的一个类。故可能的四元组数
\[
 \ll U(1+U/D_1)(1+U/(D_2D_3))(1+U/D)
 \ll U^4/D^2+U^2 .
\]
后一界在 $D\le U$ 时直接展开，在 $D>U$ 时用 $(1+U/D_1)(1+U/(D_2D_3))\ll U$。所有分解只有 $O_*(1)$ 种，乘 $\sqrt{HD}$ 后求和便得 (T14)。

### 9.2　两个光滑变量的同余偏差

令 $h$ 平方自由，$h=x^{1/2+\delta'}$，$0\le\delta'\le0.000017$，$a_0$ 为任意单位类。以下 $P=x^b$ 表示其余所有变量合并后的长度，$1\le P\le x^{0.299}$。设
\[
 PN_1N_2\asymp x,\quad
 x^{0.3504}\le N_2\le N_1\le x^{0.3997}.
\]
取第 8.3 节的光滑权 $\psi_i$，任意 $|C_j|\ll_*1$。则
\[
 \mathcal E=\sum_{j\asymp P}C_j\sum_{n_1,n_2}
 \psi_1(n_1/N_1)\psi_2(n_2/N_2)
 \Delta_h(jn_1n_2;a_0)
 \ll_*\frac{x}{h}x^{-0.0005} .\tag{T15}
\]

**证明。** 只需 $(j,h)=1$。对两变量按模 $h$ 作 Poisson 展开，频率 $v_1,v_2$ 的系数为
\[
 \frac{N_1N_2}{h^2}
 \widehat\psi_1(v_1N_1/h)\widehat\psi_2(v_2N_2/h)
 \left(S_h(v_1,a_0\bar j v_2)-
 \frac{c_h(v_1)c_h(v_2)}{\varphi(h)}\right),
\]
其中 $c_h(v)=\sum_{z\bmod h}^{*}e_h(vz)$。任一频率为零时括号恒为零。设 $\eta=10^{-6}$，由光滑导数界，可忽略 $|v_i|>T_i=x^\eta h/N_i$ 的项，反复分部积分给总误差 $O(x^{-100})$。对非零频，由 $|c_h(v)|\le (v,h)$ 和求倍数得 $\sum_{0<|v|\le T_i}|c_h(v)|\ll_* T_i$，故括号中第二项相对于 $x/h$ 的总贡献 $\ll_* T_1 T_2/h^2$。

处理第一个和时，按 $d=(v_1,v_2,h)$ 分组，令 $v_i=d u_i$，$H=h/d$。模 $H$ 的每个单位有 $\varphi(d)$ 个模 $h$ 的单位提升，故
\[
 \frac{S_h(v_1,a_0\bar j v_2)}{\sqrt h}
 =\frac{\varphi(d)}{\sqrt d}\,K_H(a_0\bar j u_1u_2).
\]
这里用到 $(u_1,u_2,H)=1$，在每个素因子上，两个系数至少一个可逆，交换 $z$ 与 $\bar z$ 并作单位代换即得。此步之后，以 $\sum_{e\mid (u_1,u_2,H)}\mu(e)$ 插入该互素条件，展开后频率系数可分离。

固定 $d,e$，记 $U_i=T_i/d$，只需考虑 $U_i\ge1$。把 $(j,u_2)$ 按
\[
 w\equiv a_0\bar j u_2\pmod H
\]
分组，未加权重数记为 $m_w$，有
\[
 \sum_w m_w\ll P U_2,\qquad \sum_w m_w^2\ll_* P U_2.
\]
确实，$P T_2\le x^{0.449}<h$，并留有幂次余量。两个相同类必有 $u_2 j'=u'_2 j$，按该非零乘积的除数数目计即得第二界。对 $w$ 用 Hölder 的指数 $2,4,4$，前两因子分别为 $(\sum m_w)^{1/2},(\sum m_w^2)^{1/4}$，最后一因子用 (T14)。因而固定 $d,e$ 后，带有 $C_j$ 和两个 Fourier 权的归一化和
\[
 \sum_{j,v_1,v_2} C_j
 \widehat\psi_1(v_1N_1/h)\widehat\psi_2(v_2N_2/h)
 S_h(v_1,a_0\bar j v_2)/\sqrt h
\]
在上述展开中的对应部分，绝对值
\[
 \ll_*\sqrt d\, (P U_2)^{3/4}
   \left(H^{1/8}U_1+H^{1/4}U_1^{1/2}\right).
\]
代回 $U_i,H$ 后两项分别带有 $d^{-11/8},d^{-1}$，对 $d,e$ 求和损失 $O_*(1)$。乘回 $N_1N_2/h^{3/2}$，相对于 $x/h$ 的界为
\[
 \ll_*\frac{T_1T_2}{\sqrt h}
 \left\{\left(\frac{\sqrt h}{PT_2}\right)^{1/4}
 +\left(\frac{h}{PT_2T_1^2}\right)^{1/4}\right\}.
\]
由 $T_1T_2\asymp P x^{2\delta'+2\eta}$、$T_2\ge\sqrt{T_1T_2}$、$T_1\ge x^{0.1003}$，两项的指数分别至多
\[
 \tfrac58 b-0.1875+\tfrac{11}8\delta'+\tfrac74\eta,\qquad
 \tfrac12 b-0.150075+\tfrac54\delta'+\tfrac32\eta .
\]
二者均小于 $-0.0005$，证得 (T15)。

### 9.3　合并

沿用第 8 节证明，把第 8.2–8.4 节中 $v$ 的指数上界 $0.249$ 换成 $0.275$，中心项界换为 $O_*(X^{0.638})$，边界误差仍满足原结论。核验 Siegel–Walfisz 时，$z\ge0.37545$，去掉 $v$ 后其余至多九个因子仍有一个长度至少 $x^{0.01}$。

只需补第 8.5 节中不存在落在 $[\lambda,1-\lambda]$ 的子乘积、且每个因子指数都小于 $\lambda$ 的情形。仍然有 $s_3>2\gamma-0.00030>0.2$，前三个因子中除 $v$ 外均为自由变量，三者两两之和均大于 $1-\lambda$。若三者全为自由变量，仍用 Proposition 5.4。否则其中两个是自由变量，其指数均大于
\[
 1-\lambda-(\gamma+0.1493)-o(1)=0.35055-o(1)
\]
并且小于 $\lambda\le0.39965$。将另外的变量（包括 $v$）合并为 $j$，其代表长度 $P$ 至多 $x^{0.2989+o(1)}$。此处 $j$ 为局部求和记号。故 (T15) 的所有条件成立，对每个模数 $h$ 使用该式，再按 $\sum_{h\le X}(\log X)/h\ll L^2$ 求和。余下步骤照第 8.6 节，即得 (T13)。

在 $q$ 指数达 $0.30$ 时，三个指数 $0.30,0.35,0.35$ 的情形使 (T15) 证明中第一项指数在 $\delta'=\eta=0$ 时恰为零。若保留 $\delta'>0$ 则更大。因此上述两种方法合用仍未覆盖 $q\le X^{0.30}$ 的全段，也没有去除对 $d$ 的除数限制。

**用到的无权结构。** 第 4 节把 $j$ 消成一个同余条件及区间，依赖于 Vaughan 恒等式中 $j$ 的权恒为 1。第 3 节两次 Cauchy 后的同余计数、CRT 和完成求和都是无权整数格点上的计算。第 8–9 节更直接地使用了 $\mu*1=1_{\{1\}}$ 里的常数函数 $1$，在 (T12) 的自由变量上才能按周期求和、施用三光滑变量命题或作双 Poisson 展开。若两边都乘上完全积性符号，这些常数权一般会变为带符号的权，以上各步不能原样移植。
