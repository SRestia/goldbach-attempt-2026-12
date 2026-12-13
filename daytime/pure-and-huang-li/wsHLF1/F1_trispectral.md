# F1 第二轮　逆元和的异尖点谱估计

本稿是 [F1_trilinear.md](./F1_trilinear.md) 的独立扩展，沿用其 (H1)–(H9) 的记号。第 1–7 节给出分步推导，第 8–12 节加强结论。已由 F1 组内另一位复核者逐节核对，仍属研究稿。没有证明全部平衡块的逐模绝对和。

**本稿最强的通用范围。** (J1) 可取 $\gamma=25/192$，不必加平方自由支撑条件，见 (J15) 或第 9.1 节。由此有三个不同的应用。

* 第 8.4 节中，两条自由变量的 (K13) 两个尺度指数均可取固定小于 $192/359$ 的值。非对称条件见 (J20)，另有 [F1_long.md](./F1_long.md) 的较强版本 (L11)。
* 对逐模任意截点和绝对值的 (B1)，须保留 $k$ 含短素因子标记且 $j$ 自由。第 11 节 (J23) 给 (B4) 的充分条件为 $359r_0+551p_0<192$。利用 [F1_adaptive.md](./F1_adaptive.md) 中 (AD4) 的估计，第 12 节 (J25) 将条件进一步改进至 $704r_0+871p_0<377$，其中 $r_0,p_0$ 分别为模数、标记素数的上限指数。于是 (B1) 中标记素数为 $N^{o(1)}$ 时，$h=d\ell$ 的上限指数可取任意固定小于 $377/704$ 的值。
* 第 10 节的 (J21) 对 (A10) 的部分区间给出固定幂省，限定 $\mu(q)$ 符号和共用截点。未给出整个 (A11) 的固定幂省。

## 1　结论

设 $X^{1/2}\le Y\le X$，$1\le |T|\le X^{C_0}$ 为整数，$C_0$ 固定。设 $P=10X^\gamma$，$1\le A\le X^\gamma$。记
\[
 Z=1+|T|A/(XY),\qquad
 \mathcal S=\sum_{\substack{m\sim X,\ n\sim Y,\ (m,n)=1\\1\le a\le A}}
         \alpha_m\beta_n\nu_a\,e_n(Ta\bar m).
\]
这里各系数模长至多 1，$w\sim W$ 为 $W<w\le2W$，$e_c(x)=\exp(2\pi i x/c)$。允许 $\beta_n$ 支撑在非平方自由数上，除非另外说明。设
\[
 \gamma=\begin{cases}
  1/9&\text{一般情形},\\
  3/25&\text{若短边 }\beta_n\text{ 支撑于平方自由数}.
 \end{cases}
\]
当 $Z=X^{o(1)}$ 时有
\[
 \boxed{|\mathcal S|\ll X^{3/2+o(1)}\sqrt{YA/P}.}
 \tag{J1}
\]
同样允许相位取 $e_m(Ta\bar n)$，仍以 $n$ 为短边。由 (H1) 后的逆元互易及分部求和，只会多付 $O(Z^3)$。所有 $X^{o(1)}$ 按序列理解，即固定任一满足 $Z=X^{o(1)}$ 的尺度序列，任意固定 $\epsilon>0$ 时，足够大 $X$ 下损失至多 $O_\epsilon(X^\epsilon)$。第 6 节说明如何由此得到固定幂省，不需要显式知道谱估计依赖多少阶导数。

换成原题的约数尺度，(J1) 给一般情形所有固定小于 $9/17=0.52941176\ldots$ 的双上限。若能保证短边平方自由，允许固定小于 $25/47=0.53191489\ldots$ 的双上限。两者均指本稿第 6 节的受限情形。

## 2　允许位移与层有公因子的谱估计

使用 [F1_spectral.md](./F1_spectral.md) 第 2 节的归一化。下文的 [P]、[A]、[Y]、[B] 的实际核验位置见第 7 节。设 $R,Q$ 互素正整数，层 $B_*=RQ$，$V>0$，$C=VQ\sqrt R$。$T$ 为非零整数。设 $1/2\le M,F\le X^{o(1)} B_*$，全部参数和尺度的倒数至多是 $X$ 的固定次幂。$W$ 支撑在固定的正紧区间上，其每一固定阶导数均为 $X^{o(1)}$。记
\[
 \vartheta=7/64,\quad Y_*=\frac{\sqrt{|T|MF}}{C},
 \qquad \|a\|_{T,B_*}^2=\sum_{m\sim M}(Tm,B_*)|a_m|^2 .
\]
对两个固定方向的符号，有
\[
 \begin{aligned}
 &\left|\sum_{\substack{v\ge1\\(v,R)=1}} W(v/V)
       \sum_{m\sim M,\ f\sim F}a_m b_f\, S(Tm\overline R,\pm f;vQ)\right|\\
 &\quad\ll X^{o(1)} C(1+Y_*)
     \left(|T|^\vartheta+(V^2/R)^\vartheta\right)
       \|a\|_{T,B_*}\|b\|_2 .
 \end{aligned}
 \tag{J2}
\]
$S(h,k;c)=\sum_{x\bmod c}^* e_c(h\bar x+kx)$。不假定 $(T,RQ)=1$。这一点需要比 (S3) 更强的旧形式处理。

### 2.1　尖点和试函数

先利用 $S(-h,-k;c)=S(h,k;c)$ 使第一指标为正。按 [P] 式 (3.9)、引理 3.2 的 (3.12)，取尖点 $\infty,1/Q$，模数恰为 $vQ\sqrt R$，其中 $v\ge1$ 且 $(v,R)=1$。几何和恰为 (J2) 中所写的普通和。为核对逆元和长度，取 $aR-bQ=1$，尺度矩阵
\[
 W_R=\begin{pmatrix}\sqrt R&b/\sqrt R\\Q\sqrt R&a\sqrt R\end{pmatrix}.
\]
右乘 $W_R^{-1}$ 即可检查 $\Gamma_0(RQ) W_R$ 中下左元为 $vQ\sqrt R$ 的代表恰有形式
\[
 \begin{pmatrix}A_1\sqrt R&B_1/\sqrt R\\vQ\sqrt R&D_1\sqrt R\end{pmatrix},
 \qquad A_1D_1R-B_1 vQ=1 .
\]
所以 $A_1\bmod vQ$ 遍历单位，$D_1\equiv\overline{R A_1}\bmod vQ$。普通和的两指标可交换，亦可将 $\overline R$ 移到任一指标上。

用 [P] 命题 3.5 的 Kuznetsov 公式。提出 $C$ 和模数的倒数，在 $y=4\pi\sqrt{|T|mf}/(vQ\sqrt R)$ 下，把
\[
 \frac{4\pi Y_*\sqrt{st}}{y} W\left(\frac{4\pi Y_*\sqrt{st}}y\right),
 \qquad s=m/M,\quad t=f/F
\]
按 $s,t$ 作光滑 Fourier 分离，详见 F1_spectral.md 第 2.1 节。所得变换核支撑 $y\asymp Y_*$，第 $j$ 阶导数损失 $Y_*^{-j} X^{o(1)}$。若需要归一化为逐阶一致有界的函数族，可选缓慢增加的整数 $J(X)\to\infty$，使前 $J(X)$ 阶的归一化导数上界最大值为 $X^{o(1)}$，提出该数即可。选法为对每个 $j$ 先保证前 $j$ 阶均被 $X^{1/j}$ 控制，再逐段提高 $j$。对 Fourier 系数可同样处理，留出 $(1+|\nu_1|+|\nu_2|)^{-4}$ 的绝对可和衰减。

### 2.2　无穷尖点的旧形式与指标 $Tm$

按 [P] 引理 3.9 的正指标归一化，把 Maass 系数、全纯系数乘 $m^{-(k-1)/2}$、Eisenstein 系数乘 $m^{it}$ 后统一记为 $\rho(m)$。全纯权重 $k$ 及各谱参数的常数仍留在谱测度中。连续谱上的 $m^{it}$ 来自把 $\big((x+d/c)^2+y^2\big)^{-s}$ 作 Fourier 积分后的 $m^{s-1/2}$ 因子，$s=1/2+it$。对两尖点的谱和先作 Cauchy，下述变基仅用于无穷尖点上的平方范数。连续谱只需在几乎所有固定 $t$ 的平方范数中取正交归一基。

据 [A] 式 (3.3) 及该文第 10–11 页对全纯和连续谱的说明，按新形式 $f$（新层 $B_1\mid B_*$）分解。将 $f$ 在层 $B_*$ 归一化。在同一旧空间内可取正交归一基 $f^{(g)},\ g\mid B_*/B_1$，含 $f^{(1)}=f$，且
\[
 \rho_{f^{(g)}}(n)
   =\sum_{\substack{d\mid g\\ d\mid n}}\xi_{f,g}(d)\sqrt d\,
          \rho_f(n/d),\qquad |\xi_{f,g}(d)|\ll X^{o(1)} .
 \tag{J3}
\]
这是 $f(dz)$ 的 Fourier 展开给出的 $\sqrt d$，全纯情形用 $d^{k/2}f(dz)$ 再归一化，也恰为 $\sqrt d$。Eisenstein 新空间取成对本原特征，参见 [Y] 第 8 节；按 [A] 的同一旧空间正交化使用 (J3)。取平凡中心特征。在所有三个谱上，$\rho_f(n)=\rho_f(1)\lambda_f(n)$，其中 $\lambda_f$ 为归一化新形式特征值，满足
\[
 \lambda_f(ab)=
 \sum_{\substack{j\mid(a,b)\\(j,B_1)=1}}
           \mu(j)\lambda_f(a/j)\lambda_f(b/j),\qquad
 |\lambda_f(n)|\ll \tau(n)n^\vartheta .
 \tag{J4}
\]
对没有分歧的素数，局部系数的生成函数为 $(1-\lambda_f(p)z+z^2)^{-1}$，其递推给出 (J4)；分歧素数的局部因子至多一次的倒数，因而那里系数完全乘性。局部参数界见 [B]，全纯和 Eisenstein 还可取指数 0。对 Eisenstein 系数可直接核对 [Y] (4.2) 的局部因子。

在 (J3) 中固定 $d$，写 $x=(d,|T|),\ e=d/x$。则 $d\mid Tm$ 等价于 $e\mid m$。用 (J4) 分离 $|T|/x$ 和 $m/e$，得
\[
 \begin{aligned}
 \sum_m a_m\rho_{f^{(g)}}(|T|m)
  =\sum_{d\mid g}\xi_{f,g}(d)\sqrt d
       \sum_{\substack{j\mid |T|/x\\(j,B_1)=1}}
        \mu(j)\lambda_f(|T|/(xj))
              \sum_{w\sim M/(ej)}a_{ejw}\rho_f(w).
 \end{aligned}
\]
关键是不以层的平方根统一代替 $\sqrt d$。对每个内向量
\[
 d\sum_{w\sim M/(ej)} |a_{ejw}|^2
 \le \sum_m (Tm,B_*)|a_m|^2,
\]
因为 $d\mid B_*$ 且 $d\mid T(ejw)$。在谱平方范数开根后用三角不等式，按 $B_1,g,d,j$ 求和只损 $X^{o(1)}$。固定这四者后，$\xi_{f,g}(d)$ 与 $\lambda_f(|T|/(xj))$ 可用上界，剩下的 $f$ 是层 $B_*$ 正交基中 $g=1$ 的子列，可扩至完整大筛。此举把位移损失限制为 $X^{o(1)}|T|^\vartheta$，向量长度缩至 $M/(ej)$，范数为上述加权范数所控。无项的短段直接跳过。

### 2.3　谱求和

两尖点均有 [P] 的参数 $\mu(\mathfrak a)=1/B_*$。普通谱按参数 $H\ge2$ 的二进段用 [P] 引理 3.9，因两向量长度 $\ll B_* X^{o(1)}$，两边大筛平方根乘积至多 $H^2 X^{o(1)}$ 乘向量范数。由 [P] 引理 3.4 (3.21) 的核界 $O(H^{-5/2}+Y_*H^{-3})$ 求和，低谱用 (3.20) 及实参数零处的连续极限。总计至多额外损失 $X^{o(1)}(1+Y_*)$。

例外参数 $0<\vartheta_j=i\kappa_j\le\vartheta$。用 F1_spectral.md 第 2.3 节从 [P] (3.18) 核对的宽松变换界 $O((1+|\log Y_*|)(1+Y_*)(1+Y_*^{-2\vartheta_j}))$，并利用
\[
 Y_*^{-2\vartheta_j}\le
 \max\left(1,\left(\frac{C}{B_*\sqrt{|T|}}\right)^{2\vartheta}\right)
 \left(\frac{B_*}{\sqrt{(M/(ej))F}}\right)^{2\vartheta_j}.
\]
用 [P] 定理 1.2 (1.5)，两列的例外加权参数取 $\max(1,B_*ej/M)$ 与 $\max(1,B_*/F)$，平方根乘积覆盖最后一个因子及常数项。首因子乘 $|T|^\vartheta$ 后至多 $|T|^\vartheta+(V^2/R)^\vartheta$。恢复 $C$，证得 (J2)。

## 3　放大、排序和两种 Cauchy 界

以下使用 F1_trilinear.md (H3) 的 $\mathcal Q$，仍按 $np\bmod100m$ 放大，素数集取全部 $p\sim P$ 且 $p\nmid T$ 的素数。由 (H3)，证明 (J1) 只需
\[
             \mathcal Q\ll X^{o(1)}XYPA.
\]
因这里的 $P$ 较大，先细化第一次对角 $n_1p=n_2q=n_*$ 的估计。当 $ap=bq$ 时仍为 $O(XYPA)$。否则令 $H=T(ap-bq)\ne0$，对 $m$ 作 (H2) 的补全，但分开零频。其归一化系数 $\ll X/n_*$，完全和为 Ramanujan 和，模长 $\le(H,n_*)$。其余频率的归一化系数绝对值和 $\ll\log(2n_*)$，因为整周期的和为零，可先估计任意子区间再分部求和。故 $m$ 和
\[
 \ll X^{o(1)}\left(\frac{X}{YP}(H,n_*)+\sqrt{YP\,(H,n_*)}\right).
\]
对固定 $p,q,a,b$ 有 $\sum_{n_*\le4YP}(H,n_*)\ll YP X^{o(1)}$。本部分合计 $\ll X^{o(1)}P^2 A^2(X+(YP)^{3/2})$，相对 $XYPA$ 的两项比值为 $PA/Y$ 和 $Y^{1/2}P^{5/2}A/X$，均有幂省。

非对角 $n_1p\ne n_2q$ 按 (H4)–(H6) 处理，增设
\[
 t_1=(n_1/g,g^\infty),\qquad t=(n_2/g,g^\infty),
 \qquad g=(n_1,n_2),\quad n_1=gu,\quad n_2=gtv.
\]
在染色和切段前，由两组变量互换共轭，只需估计 $t_1\ge t$，其中等号单独取一次。于是 $u\sim U=Y/g,\ v\sim V=Y/(gt)$，且 $t_1\mid u$。当短边支撑于平方自由数时 $t_1=t=1$。

沿用 (H4)，有 $d=(up-tvq)/m$ 非零、$100\mid gd$、$|gd|\le 8YP/X$，所以每个放大素数都与 $gtd$ 互素。沿用原稿第 4 节的染色和 $|d|\sim D$ 分段。固定染色、$g,t,t_1,D$ 后对 $\mathcal Q$ 的贡献记成 $\mathcal Q_0$，略去染色常数 4。以下两种估计均作用在同一 $\mathcal Q_0$ 上。

**第一种。** 在原稿第二次 Cauchy 的第一个因子中，$u$ 只有 $O(U/t_1)$ 个，因为非空时 $t_1\le2U$。平方和因子则可放宽至所有 $u\sim U$，保留 $(u,tv)=(v,g)=1$。由 (H8)、(H9) 及该稿第 5 节的计算，$Z=X^{o(1)}$ 时
\[
 \frac{|\mathcal Q_0|}{XYPA}
 \ll X^{o(1)}
 \left(\frac{1}{g^2t\sqrt{t_1}}+
     \frac{X^{-1/4}P^{5/2} A}{g^{9/4}t^{3/4}\sqrt{t_1}}\right).
 \tag{J5}
\]
这里 (H8)、(H9) 本身只用了 $A<P,\ P\le X^{3/25+o(1)}$ 等宽松条件，并未用 (H1) 最后合并时才用的 $P^{5/2}A\ll X^{1/4}$。

**第二种。** (H5) 中记 $B=ap-bq$，在第二次 Cauchy **之前**，对固定 $u,v$ 按照
\[
         r=B\overline{m q}\pmod{gt}
\]
分组。这样 (H5) 的最后一项给出的相位为 $e_{gt}(T r\bar v)$。对 $u,v,r$ 同时用 Cauchy，将此相位与 $\beta_{gu}\overline{\beta_{gtv}}$ 一起消去。对平方和放宽 $u,v$ 的支撑至权 $\Phi(u/U)\Phi(v/V)$，其中 $\Phi\ge0$ 为 (H3) 的函数；放弃关于 $t_1$ 及 $\beta$ 支撑的条件。于是
\[
       |\mathcal Q_0|^2\ll \frac{UVgt}{t_1}\mathcal E
                      =\frac{Y^2}{g t_1}\mathcal E.
 \tag{J6}
\]
$\mathcal E$ 的外层保留 $(u,tv)=(v,g)=1$ 和 $r\bmod gt$，内层指标 $p,q,a,b,d$ 及其条件同 (H4)–(H6)，保留该 $r$ 的同余条件、$\nu_a\overline{\nu_b}$、实相位权 (H6) 和大模相位 $e_{vq}(TdB\overline{upgt})$，然后取内层平方模。由于是在取平方模之后放宽支撑，原先精确的二进端点不再限制下面的 Poisson 求和。

展开 $\mathcal E$，用撇号指代第二组指标，且设
\[
 \begin{gathered}
 p_0=(p,p'),\quad q_0=(q,q'),\quad P_1=[p,p'],\quad Q=[q,q'],\\
 L_0=[|d|,|d'|],\quad l=L_0gt,\quad R=P_1gtl,\quad
 \Delta=\frac{dB P_1 Q}{p q}-\frac{d'B'P_1 Q}{p'q'}.
 \end{gathered}
\]
这里 $Q$ 专指两个放大素数的最小公倍数。由染色及 (H4)，$(R,Q)=1$。与 (H7) 相比，$\Delta$ 除去了重复的 $p_0q_0$。通分后的大模相位为
\[
           e_{vQ}(T\Delta\overline{uP_1gt}).
\]
当 $\Delta=0$ 时，直接用 (H8) 的计数即可。每组内层数据对应唯一 $r$，故求和时不多付 $gt$。这部分 $\mathcal E^{=}\ll X^{o(1)}P^2 A^2 UV$，代入 (J6) 后相对 $XYPA$ 的上界为
\[
              X^{o(1)}g^{-3/2}t^{-1/2}t_1^{-1/2}.
\]

以下固定两组内层指标，$\Delta\ne0$。在原条件下，$(v,R)=1$，其中 $(v,dd')=1$ 来自 $d\mid up-tvq$、$(up,tvq)=1$ 及其带撇号版本。故可把原有的 $u$ 类写成 $u\equiv zv\bmod l$，其中
\[
 zp\equiv tq\bmod|d|,\qquad zp'\equiv tq'\bmod|d'|.
\]
这两条件若相容，给出至多 $gt$ 个 $z\bmod l$。设
\[
          w_z=(zp-tq)/d,\qquad w'_z=(zp'-tq')/d'.
\]
保留 $(z,t)=1$ 以及
\[
 (w_z w'_z,gt)=1,\qquad B\overline{w_z q}
                    \equiv B'\overline{w'_z q'}\pmod{gt}.
 \tag{J7}
\]
事实上 $m\equiv v w_z,\ m'\equiv v w'_z\bmod gt$，两次出现的 $r$ 相等恰为 (J7) 中的同余。于是以上关于 $z$ 的条件**全部独立于 $v$**。反过来，这些条件连同 $(v,R)=1,\ (u,vQ)=1,\ u\equiv zv\bmod l$ 和光滑权，恢复平方和展开后的全部约束，见原稿 (H4) 之后的反向验证。尤其允许 $(v,Q)>1$。在 $gt=1$ 时小模条件均按平凡条件处理。

## 4　Poisson 求和与两列的长度

对第 3 节的固定指标和 $z$，令
\[
        x=u/(tv),\qquad y=v/V,\qquad \eta=DX/(PU).
\]
则 $0<\eta\le8$。把 $\Phi(u/U)\Phi(v/V)$ 及 (H6) 与其带撇共轭的乘积记作 $w(x,y)$。支撑上 $x,y\asymp1$，且 $|x-q/p|\ll\eta$。定义 $w_0(\omega,y)=w(q/p+\eta\omega,y)$，支撑在固定紧集内。其每一固定阶的各偏导数为 $X^{o(1)}$。理由是两个主截断变成 $\Phi(Uy(xp-q)/(dX))$ 及其带撇版本，$\omega$ 的系数有界；$y$ 微分时在各自支撑上一样有界。两个实相位的大小及任意固定阶导数在支撑上皆为 $O_j(Z)$。光滑函数延拓至支撑外时，远离 $x=0$ 和 $y=0$ 即可。

以 $e(z)=\exp(2\pi i z)$、Fourier 变换核 $e(-z\xi)$，对 $u$ 按模 $lvQ$ 作 Poisson 求和：
\[
 \begin{aligned}
 &\sum_{\substack{u\equiv zv\bmod l\\(u,vQ)=1}}
    w(u/(tv),y)e_{vQ}(T\Delta\overline{uP_1gt})\\
 &\qquad=\frac{t}{lQ}\sum_{f\in\mathbb Z}
   e_l(fz\overline Q)\,\widehat w\left(\frac{ft}{lQ},y\right)
   S(T\Delta\overline R,f;vQ).
 \end{aligned}
 \tag{J8}
\]
这里 $\widehat w$ 只变换第一个变量。CRT 中，$u$ 的模 $l$ 分量给 $e_l(fzv\overline{vQ})=e_l(fz\overline Q)$。模 $vQ$ 分量的线性项为 $f\overline l$，把 $\overline l$ 移至逆元项正得到 $\overline R$。$(l,vQ)=1$ 由第 3 节保证。

记
\[
                F_0=\frac{lQ}{t\eta}=\frac{L_0gQ}{\eta}.
\]
(J8) 中变换权连同前因子为
\[
     \frac{1}{F_0}\,e\!\left(-\frac{ftq}{lQp}\right)
        \int_{\mathbb R}w_0(\omega,y)e(-f\omega/F_0)\,d\omega .
\]
零频 $f=0$ 的完全和至多 $(T\Delta,vQ)\le Q(T\Delta,v)$，对 $v\asymp V$ 求和并乘 $1/F_0$ 后至多 $X^{o(1)}V$，因为 $Q/F_0\le8$。计入 $gt$ 个类和至多 $O(P^4 D^2 A^4)$ 组内层指标，得
\[
 |\mathcal E^{\ne,0}|\ll X^{o(1)}Y P^4 D^2 A^4 .
\]
代入 (J6)，再用 $D\le8YP/(Xg)$，相对 $XYPA$ 至多
\[
         X^{-1/2+o(1)}P^2 A g^{-3/2}t_1^{-1/2}.
\]

非零频只需 $|f|\ll X^{o(1)}F_0$。接着在 $y$ 上把 $w_0(\omega,y)$ 作 Fourier 反演，频率 $\tau$ 也只需 $|\tau|\ll X^{o(1)}$。为明确截尾，固定大整数 $j$，先把上述两个截断因子都取成 $X^{1/j}$，先后分部积分足够多阶，使总尾项 $O(X^{-100})$。每次可用的导数上界都是 $X^{o(1)}$，所有平凡计数和尺度至多是 $X$ 的固定次幂，故 $j$ 的充分大固定倍数阶即足够。再如第 2.1 节取 $j=j(X)\to\infty$ 足够慢。反演时乘以在 $[1/2,3]$ 恒等于 1 的固定光滑正紧支撑截断。于是对固定 $\omega,\tau$ 和固定 $p,q,p',q',d,d',z$，各权分成三部分：

* $v$ 列只带 $W(v/V)$，即上述固定截断乘 $e(\tau v/V)$。
* $f$ 列带上述三个线性指数相位，模长为 1。
* 四元组 $a,b,a',b'$ 上有 (J7)、原系数和 $w_0$ 对 $y$ 的 Fourier 系数，模长 $\ll X^{o(1)}$。按 $\Delta$ 合并成一列。

对 $m=|\Delta|\sim M$ 和 $|f|\sim F$ 分符号作二进切分。用 (J2)，其中位移为 $\pm T$，$R,Q$ 取自第 3 节。条件逐个为
\[
 \begin{aligned}
 M&\ll D A P_1 Q/P,\qquad F\ll X^{o(1)} F_0,\\
 M/B_*&\ll DA/(P g t l)\ll 1,\qquad
 F_0/B_*=\frac{1}{P_1 g t^2\eta}\ll1,\\
 Y_*^2&\ll X^{o(1)}\frac{|T| D A}{P g t^2 V^2\eta}
         =X^{o(1)}\frac{|T| A}{XY}.
 \end{aligned}
 \tag{J9}
\]
这里 $P_1\ge P,\ D\ge1/2,\ X\ge U$，且 $l\ge Dgt$。故 (J2) 中 $1+Y_*\ll X^{o(1)}$，$|T|^\vartheta+(V^2/R)^\vartheta\ll X^{2\vartheta+o(1)}$。$f$ 列的二范数至多 $X^{o(1)}\sqrt{F_0}$，因而把 $1/F_0$ 纳入后，尺度为
\[
         C/\sqrt{F_0}=V\sqrt{P_1 Qg t^2\eta}
                \ll \frac{Y P^2}{\sqrt{g p_0 q_0}} .
 \tag{J10}
\]

## 5　层的公因子平均及合并

用 $e_0=1_{p=p'}+1_{q=q'}$ 记重复类型。若 $p\ne p'$，则模 $p,p'$ 考察 $\Delta$，分别唯一确定 $b,b'$，因 $1\le b,b'<P$，且相应系数为单位；若 $q\ne q'$，则模 $q,q'$ 分别唯一确定 $a,a'$。故固定带符号的 $\Delta$ 时，四元组的重数至多 $A^{2e_0}$。并且在上述不重复情形，各相应素数均不整除 $\Delta$。结合所有放大素数不整除 $T$，有
\[
       (T\Delta,B_*)\le p_0 q_0 (gt)^2 (T\Delta,L_0).
\]
对固定放大素数组，设
\[
   J_{d,d'}=\sum_{\substack{a,b,a',b'\le A\\ \Delta\ne0}} (T\Delta,L_0).
\]
由 Cauchy，$\Delta$ 列在 (J2) 的加权范数至多
\[
      X^{o(1)} A^{e_0}\sqrt{p_0q_0}\ gt\, J_{d,d'}^{1/2}.
\]
此处可丢弃 (J7) 的同余筛选，因为上界按原始四元组绝对计数。

对所有允许的带符号 $d,d'$，
\[
      \sum_{d,d'}J_{d,d'}\ll X^{o(1)}D^2 A^4.
 \tag{J11}
\]
固定四元组，令 $c=(d,d')>0,\ d=ci,\ d'=ci'$。则 $(i,i')=1$，由所有放大素数与 $dd'$ 互素，得
\[
      (T\Delta,L_0)=c\,(TB',|i|)(TB,|i'|).
\]
因 $B,B'$ 都非零，先对 $|i|,|i'|\le 2D/c$ 按公因子和的约数界估计，再用 $\sum_{c\le 2D} c(D/c)^2\ll D^2\log(2+2D)$，即得 (J11)。故 $\sum_{d,d'}J_{d,d'}^{1/2}\ll X^{o(1)}D^2 A^2$。利用 (J10)，至多 $gt$ 个类 $z$，以及 $\sum_{p,q,p',q'}A^{e_0}\ll P^4$，得到
\[
       |\mathcal E^{\ne,\ne}|
            \ll X^{2\vartheta+o(1)} Y P^6 D^2 A^2 g^{3/2}t^2 .
\]
恢复 (J6)，再用 $D\le8YP/(Xg)$，得第二种估计
\[
 \frac{|\mathcal Q_0|}{XYPA}
 \ll X^{o(1)}\left(
     \frac{1}{g^{3/2}\sqrt{tt_1}}+
     \frac{X^{-1/2}P^2 A}{g^{3/2}\sqrt{t_1}}+
     \frac{X^{\vartheta-1/2}P^3 t}{g^{3/4}\sqrt{t_1}}
                      \right).
 \tag{J12}
\]

固定 $g\ll P$，满足 $t\mid g^\infty,\ t\le 2Y$ 的个数 $\ll X^{o(1)}$，因为对任意固定 $\epsilon>0$ 可用 $(2Y)^\epsilon\prod_{p\mid g}(1-p^{-\epsilon})^{-1}$，乘积为 $X^{o(1)}$。$t_1$ 同理，$D$ 只有对数多个。故 (J5) 第一项及 (J12) 前两项均可求和。剩余项分两种情形。

* 若短边支撑在平方自由数上，$t=t_1=1$。用 (J12) 的末项对 $g\ll P$ 求和，至多 $X^{-25/64+o(1)}P^{13/4}=X^{-1/1600+o(1)}$，这里取 $\gamma=3/25$。
* 一般情形，$t_1\ge t$。逐段在 (J5) 和 (J12) 取小，再用几何平均，末项至多
\[
 \begin{aligned}
 X^{o(1)}
 \min\left( X^{-1/4}P^{7/2}g^{-9/4}t^{-5/4},\
            X^{-25/64}P^3g^{-3/4}t^{1/2}\right)
 &\le X^{-157/448+o(1)}P^{22/7}g^{-33/28}\\
 &=X^{-5/4032+o(1)}g^{-33/28}.
 \end{aligned}
\]
权重为 $2/7,5/7$，这里取 $\gamma=1/9$。$g$ 的幂次可求和。

恢复染色、排序和第一次对角项，得所需 $\mathcal Q$ 界，证明 (J1)。

## 6　对两种不同原题和的推论

为得到固定幂的结论，先记录一个量词变化。对任意固定 $\delta>0$ 和固定 $C_0$，存在固定 $\sigma>0$，使 (J1) 及其互易版在 $Z\le X^\sigma$ 时一致成立，右侧 $X^{o(1)}$ 换成 $X^\delta$。若不然，则可依次取 $\sigma=1/i$，选出 $X_i\to\infty$ 上违背该界的例子。它们形成 $Z=X^{o(1)}$ 的序列，与 (J1) 矛盾。以下仅断言某个固定幂省，不给出具体的幂或有效起点。

### 6.1　$k$ 侧取绝对值，两条自由变量

沿用 [F1_signed_k.md](./F1_signed_k.md) 第 9 节，仅把 (K12) 改成
\[
        D\ge N^\xi,\qquad
        \max(u,\kappa)\le \frac{1}{2-\gamma}-\xi,
       \qquad 0<\xi<1/100.
 \tag{J13}
\]
则 (K13) 以 $O(N^{1-c})$ 成立，$c=c(\xi)>0$。先取一般情形 $\gamma=1/9$。若 $\zeta=1$ 且 (K14) 中 $m$ 列和对偶 $k$ 列的**较短一列**支撑在平方自由数上，允许 $\gamma=3/25$。此处 $k$ 列支撑有限制时，相应地只对这些 $k$ 取绝对值后求和。

具体地，对 $\zeta=1$ 沿用原稿第 9.2 节。令 $\delta=\xi/100$，取上文对应的 $\sigma$，再取 $0<\lambda<\min(\xi,\sigma)/100$ 为固定数。平滑格、端点误差及 (K14) 的零频估计仍成立。非零频若存在，
\[
 H=N^{2\lambda}MK/N\ge1,\qquad X=\max(M,K),\quad Y=\min(M,K),
 \quad A=H,\quad T=\pm N.
\]
由 (J13)，$X\ge N^{1/2-\lambda}$，且 $Y\ge N^{1-1/(2-\gamma)+\xi-2\lambda}\ge X^{1/2}$。又有
\[
       \frac{A}{X^\gamma}\le\frac{XA}{Y X^\gamma}
       =N^{2\lambda-1} X^{2-\gamma}
       \le N^{2\lambda-(2-\gamma)\xi},\qquad
       Z\ll N^{2\lambda}\le X^\sigma/2
\]
对充分大 $N$ 成立。把对数、约数权的 $N^{o(1)}$ 提出，按该稿相同的三次分部求和，计入 $O(N^\lambda)$ 个格子，(J1) 给非零频总贡献相对 $N$ 至多
\[
         N^{7\lambda+\delta+o(1)}
                 \sqrt{XA/(Y X^\gamma)}
         \le N^{8\lambda+\delta-(2-\gamma)\xi/2+o(1)}.
\]
若需计入单点 $k=K$，非零频存在时直接按 $n\equiv N\bmod k$ 的计数和约数界估该单点即可，此时 $K\ge Y$ 有固定幂大小；无非零频时原证明的零频已含该点。总计有固定幂省。

对 $\zeta=\mu^2(q)1_{(q,kN)=1}$，一般情形取 $\gamma=1/9$。先在 $\xi/2$ 下取 $\zeta=1$ 版本的固定幂省 $c_0>0$，再令原稿第 9.3 节中的截断指数 $\rho<\min(\xi,c_0)/100$。展开后两个尺度的指数增量都至多 $3\rho$，求和损失至多 $N^{2\rho+o(1)}$，尾部 $O(N^{1-\rho+o(1)})$。这就完成了该情形。由于展开时会给 $k$ 乘 $[z,t^2]$，这里没有沿用平方自由的改进。

例如，(K15) 中取 $V=N^{.005}$ 时，允许 $N^{.2}<d\le N^{.52440}$、$k\le N^{.52940}$。此处须把 $\ell>V$ 的全体与自由 $j$ 一起合并为 $\log(\ell j)$ 减短约数和。若直接以两次 $\Lambda=\mu*\log$ 展开，$\zeta=1$，则 $m=d$ 与 $k$ 都带 Möbius 权，因而可将两约数上限同时取为 $N^{.53190}$，其中 $D\ge N^\xi$。均未给 $q$ 添加任意逐点对偶符号。

### 6.2　保留 $q$ 侧的独立截点和绝对值，要求 $k$ 有标记

沿用 [F1_BC.md](./F1_BC.md) 和 F1_trilinear.md 第 6.2 节的记号。以下 $P$ 指 (B4) 的标记素数尺度。在 (B4) 中，$R\le N^{r_0},\ P\le N^{p_0}$ 可取任意固定正指数满足
\[
                   17r_0+44p_0<9.
 \tag{J14}
\]
其他条件不动。只改 (B8) 的非零频估计，因 $r_0+p_0<9/17$，其余步骤的 $R/M$ 仍有幂省。

记 $\gamma=1/9$，$r=\log_N R,\ p_*=\log_N P$。固定 $p_1\ne p_2\sim P$、$h\mid p_1-p_2$ 和 $|b|\sim B,\ B\le N^\varepsilon R^2/(h M)$，令 $S=R/h$，
\[
     X=\max(p_1,p_2)S,\quad Y=\min(p_1,p_2)S,\quad
     A=2B,\quad T=\pm X_0(p_1-p_2)/h .
\]
非空段 $B\ge1/2$，故 $X\asymp Y\gg PM/(N^\varepsilon R)\gg N^{.46}$，$\varepsilon$ 取充分小。由 $MP=N^{1+o(1)}$ 及 $X_0/(MP)\le N^{o(1)}$ 有
\[
 \frac{A}{X^\gamma}
 \ll N^{\varepsilon+o(1)+(2-\gamma)r+(1-\gamma)p_*-1}h^{-1+\gamma},
 \qquad Z\ll N^{\varepsilon+o(1)} .
\]
在第 6 节开头的量词变化中，先取 $\delta$ 远小于 (J14) 的固定余量，再按 $\sigma$ 和该余量取 $\varepsilon$ 充分小。则可直接对 $p_2s_1,p_1s_2,|b|$ 三列使用 (J1) 或其互易版，互素和光滑分离仍按 (B8)。注意两长列按稀疏支撑零延拓，计入 $X^2/S^2\ll P^2$ 的损失。故固定上述指标和频率段，非零频贡献除以 $M/h$ 后至多
\[
 \begin{aligned}
 &N^{O(\varepsilon)+O(\delta)+o(1)}\frac{X^2}{S^2}
        \sqrt{A/X^\gamma}\\
 &\quad\ll N^{O(\varepsilon)+O(\delta)+o(1)+(17r+44p_*-9)/18}
                           h^{-4/9}.
 \end{aligned}
\]
故有固定幂省。$h^{-4/9}/h$ 可求和，恢复素数对和对数次切分足够用于 (B6)。由此得 (B4)。

若保留 $p_0=.00002$，可取 $r_0=.52935$。在 (B1) 所用 $\exp(L^{.1})$ 至 $\exp(L^{.95})$ 的标记下，$P=N^{o(1)}$，故任意固定 $r_0<9/17$ 都允许。此时对 $N^{.456}\le Q\le N^{.51}$，(B1) 的 $h=d\ell$ 上限可改为 $N^{r_0}$。仍保留逐个 $q$ 的移动截点和绝对值、$k=(N-n)/q$ 有标记及 $j=n/h$ 自由的条件。无标记部分按 (B2) 原稿将计数误差改成 $N^{3r_0/2+o(1)}$ 即可，仍要求 $\sum |a_h|/h\ll1$ 才能直接用该稿所述的对数节省。

## 7　文献与核验边界

下列均实际打开并核过相应位置。这里另用 F1_trilinear.md 所列文献和题准 GRH，未将网上未查看的转引作为独立核验。

* [P] [A. Pascadi, Large sieve inequalities for exceptional Maass forms and the greatest prime factor of $n^2+1$](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DC9B30CB4824955671C7B018C473863A/S2050508626100250a.pdf/large-sieve-inequalities-for-exceptional-maass-forms-and-the-greatest-prime-factor-of-dollarn21dollar.pdf)，定理 1.2 的 (1.5)，式 (3.9)，引理 3.2，式 (3.16)–(3.18)，定理 3.3，引理 3.4，命题 3.5，引理 3.9。式 (3.12) 中根号范围在网页的文本提取下可能有歧义。本稿以第 2.1 节的矩阵直接核出模数 $vQ\sqrt R$。
* [A] [E. Assing, V. Blomer, J. Li，arXiv:2005.13915](https://arxiv.org/pdf/2005.13915)，第 3.1 节式 (3.3)，第 10–11 页引理 3.2 的证明中关于旧形式、全纯和连续谱的说明。
* [Y] [M. P. Young，arXiv:1710.03624](https://arxiv.org/pdf/1710.03624)，式 (4.2)，第 8 节式 (8.3) 与命题 8.2。
* [B] [F. Brumley、J. Thorner、A. Zaman，EMS 全文第 1508 页](https://ems.press/content/serial-article-files/32671#page=38)，包括分歧素数的局部参数界。未另开 Kim–Sarnak、Deligne 的原文，也未另开 [A]、[Y] 的期刊版本。

本稿第 3–5 节的关键是把 (H5) 的小模相位通过一次剩余类 Cauchy 消去，把 (J7) 化为不依赖于 $v$ 的同余条件，保住 (J8) 中完整的 $v$ 和。直接把小模相位作为任意的 $v$ 权会使 (J2) 失去依据。第 6 节仅给上述两种受限应用。

## 8　进一步加强，通用 $\gamma=25/192$

这一节与 F1 组内另一位复核者共同推得。保留前文范围便于独立检查。这里**无须**短边平方自由，可把 (J1) 中的 $\gamma$ 提高至
\[
             \boxed{\gamma=25/192.} \tag{J15}
\]
新步骤是按平方满因子分组以消去 $t,t_1$，再利用 (J7) 的必要条件对放大素数求平均。仍取 $P=10X^\gamma,\ A\le X^\gamma$。本节不需要 (J5)。

### 8.1　平方满因子

把 $n$ 写成 $s h$，其中 $s$ 为 $n$ 中所有指数至少为 2 的素幂的乘积，$h$ 平方自由，$(s,h)=1$。这样的 $s$ 称平方满数，包含 $s=1$。每个平方满数都能写成 $j^2 k^3$，其中 $k$ 平方自由，故不超过 $W$ 的个数 $\ll W^{1/2}\sum k^{-3/2}\ll W^{1/2}$。由二进切分，
\[
       \sum_{s>P^2}^{\rm 满}s^{-1}\ll P^{-1},\qquad
       \sum_{s\le P^2}^{\rm 满}s^{-1/2}\ll\log(2P).
\]
$s>P^2$ 的总贡献平凡估计 $\ll XYA/P$，满足 (J1)。对固定 $s\le P^2$，只保留该 $s$ 对应的 $\beta_n$，把 (H3) 的 $\mathcal Q$ 记成 $\mathcal Q_s$，只需证
\[
                  \mathcal Q_s\ll X^{o(1)}XYPA/s.
 \tag{J16}
\]
因为代回 (H3) 开根，对 $s$ 求和仅损对数。所有放大素数都不整除 $s$，否则 $s\ge p^2>P^2$。

第一次对角 $n_1p=n_2q=n_*$ 且 $ap=bq$ 只计 $s\mid n_1$，至多 $O(XYPA/s)$。若 $H=T(ap-bq)\ne0$，令 $j_0=[p,q]$，则 $s j_0\mid n_*$ 且 $(H,j_0)=(p,q)$，因为放大素数不整除 $T$ 且 $a,b<P$。对每组 $p,q,a,b$，用 $n_*=s j_0 w$ 及 $\sum_{w\le W}(H,w)\le W\tau(|H|)$，得
\[
 \sum_{n_*}(H,n_*)\ll X^{o(1)}YP\frac{(p,q)}{j_0},\qquad
 \sum_{n_*}\sqrt{(H,n_*)}
     \ll X^{o(1)}YP\frac{\sqrt{(p,q)}}{j_0\sqrt s}.
\]
分别对 $p=q$ 和 $p\ne q$ 计数，
$\sum_{p,q}(p,q)/j_0\ll P$，$\sum_{p,q}\sqrt{(p,q)}/j_0\ll\sqrt P$。
代入第 3 节的分频估计，本部分总计
\[
     \ll X^{o(1)} A^2\left(XP+(YP)^{3/2}\sqrt{P/s}\right).
\]
除以 $XYPA/s$ 得 $X^{o(1)}(As/Y+AP\sqrt{sY}/X)\ll X^{-1/2+o(1)}P^3$，足够。

非对角自动有 $s\mid g$ 且 $t=t_1=1$，因为两次出现的 $n_i=s h_i$ 中 $(s,h_i)=1$，而 $h_i$ 均平方自由。因此可直接用第 3 节第二种 Cauchy，(J6) 至 (J12) 的推导中均取 $t=t_1=1$。这些步骤只需要 $A<P$、(H4) 和参数为固定多项式规模，较大的 $\gamma$ 不造成问题。以下将 (J12) 最后一项的 $g^{-3/4}$ 加强为 $g^{-1}$。

### 8.2　无重复素数时对 $z$ 的求和

取 $p\ne p',\ q\ne q'$，则四个放大素数两两不同。记 $c=(d,d')>0,\ d=ci,\ d'=ci'$，并令
\[
          H_1=\Delta/c=i B p'q'-i'B' p q,\quad h_0=(H_1,g).
\]
沿用 (J7)，考虑所有允许的 $z\bmod L_0 g$ 的数目 $N_z$。若两条整除条件相容则 $z=z_0+L_0 j,\ j\bmod g$，其中 $L_0=c|ii'|$。同余
\[
      B w'_z q'-B' w_z q\equiv0\pmod g
\]
作为 $j$ 的线性式，其系数为 $\pm H_1$，故至多 $h_0$ 个解。将同余的两边乘 $c i i'$，得到
\[
      z H_1-i B q'^2+i'B' q^2\equiv0\bmod g .
\]
因此
\[
        N_z\le \sum_{h\mid g}h\,1_{\,iBq'^2\equiv i'B'q^2\bmod h}.
 \tag{J17}
\]
这里右侧没有再要求 $h\mid H_1$。

令 $J_{d,d',z}$ 为 (J11) 中 $J_{d,d'}$ 的同一加权和，但仅保留这个 $z$ 允许的四元组。目标是
\[
   \sum_{\substack{p,q,p',q',d,d',z\\p\ne p',\ q\ne q'}} J_{d,d',z}
                  \ll X^{o(1)} P^4 D^2 A^4.
 \tag{J18}
\]
直接丢弃 (J7) 会在这里多出 $g$。由 (J11) 证明中的恒等式，权为 $c\,(TB,|i'|)(TB',|i|)$。固定 $c,i,i',a,b,a',b'$ 及 (J17) 的 $h$。展开两个公因子，分别用
\[
 \sum_{\substack{w\mid |i'|\\ w\mid TB}} w,\qquad
 \sum_{\substack{w'\mid |i|\\ w'\mid TB'}} w'
\]
作上界。令 $u_0=(a,b),\ u_0'=(a',b')$ 及
\[
      w_0=\frac{w}{(w,Tu_0)},\qquad
      w'_0=\frac{w'}{(w',Tu'_0)}.
\]
则 $w\mid TB$ 等价于 $w_0\mid B/u_0$，带撇号的同理。

由 (H4)，$q$ 为模 $h w_0$ 的单位，$q'$ 为模 $h w'_0$ 的单位。并且
$h w_0,\ h w'_0 \le2g D\le16P$。
故素数对 $p,q$ 可放大至所有模 $h w_0$ 的剩余类对（第二坐标为单位），每个类对至多 $O((P/(h w_0))^2)$ 个原像。先在这些类上作双射
\[
            (\tilde p,\tilde q)=(p\overline q^{\,2},\overline q)
              \pmod{h w_0},
\]
再将变换后两坐标放大至全部剩余类。对 $p',q'$ 独立作同样变换。变换后
\[
       x=(a/u_0)\tilde p-(b/u_0)\tilde q
                \equiv (B/u_0)\overline q^{\,2}\pmod{h w_0}
\]
为满射线性型，带撇号的 $x'$ 同理。于是 $w_0\mid x,\ w'_0\mid x'$ 的比例恰是 $1/(w_0w'_0)$，其后 $x/w_0,x'/w'_0$ 独立均匀遍历模 $h$ 的剩余类。(J17) 的同余变成 $i u_0 x\equiv i'u'_0 x'\bmod h$，额外比例为
\[
               \frac{(i u_0 w_0,i'u'_0 w'_0,h)}{h}.
\]
把 (J17) 的 $h$ 和展开的 $ww'$ 恢复后，以上放大所得的素数四元组加权计数至多
\[
      \ll P^4 (w,Tu_0)(w',Tu'_0)\,(i u_0 w_0,i'u'_0 w'_0,h)
      \le O\!\left(P^4 u_0 u'_0 (w,Tu_0h)(w',Tu'_0h)\right).
\]
末步用 $(i,i')=1,\ w_0\mid i',\ w'_0\mid i$，故不含 $u_0,u'_0$ 时的第三个公因子为 $(w_0w'_0,h)$，可分别吸入两项。先对 $w,w'$ 求和可用 $\tau(|i'|)(i',Tu_0h)$ 及其对称式。对 $|i|,|i'|\le 2D/c$ 求和用公因子约数界，再将 $c$ 恢复并求和，用
\[
   \sum_{c\le2D} c(D/c)^2\ll X^{o(1)}D^2,\qquad
   \sum_{a,b\le A}(a,b)\ll X^{o(1)}A^2.
\]
$h\mid g$ 只损 $X^{o(1)}$，证得 (J18)。

在第 5 节的谱估计中，以 $J_{d,d',z}$ 替换 $J_{d,d'}$。对合计至多 $O(g P^4 D^2)$ 个 $p,q,p',q',d,d',z$ 用 Cauchy 及 (J18)，有
\[
        \sum_{p,q,p',q',d,d',z}^{\rm 无重复}
               J_{d,d',z}^{1/2}
        \ll X^{o(1)}\sqrt g\, P^4 D^2 A^2.
\]
这就使该部分的 $\mathcal E^{\ne,\ne}$ 节省了 $g^{1/2}$。

### 8.3　有重复素数的贡献

若 $p=p',\ q\ne q'$，对固定 $\Delta$，模 $q,q'$ 先分别确定 $a,a'$；随后 $db-d'b'$ 已定，至多有 $A$ 种 $b,b'$。若 $q=q',\ p\ne p'$，同理先确定 $b,b'$。若两对都重复，则 $dB-d'B'$ 已定，固定 $a,b$ 后至多一对 $a',b'$。因此第 5 节的重数可改为 $A^{e_0}$，加权范数中的 $A^{e_0}$ 则改成 $A^{e_0/2}$。对 $e_0=1,2$，
\[
      \sum_{p,q,p',q'}^{\rm 有重复} A^{e_0/2}
                    \ll P^4 \frac{\sqrt A}{P}
                    \ll P^4 g^{-1/2},
\]
因为 $g\le8P$。这部分直接用 (J11) 和 $g$ 个 $z$ 类的平凡计数，同样使 $\mathcal E^{\ne,\ne}$ 节省 $g^{1/2}$。

### 8.4　合并及应用

将第 8.2–8.3 节代入 (J6)，(J12) 变为
\[
    \frac{|\mathcal Q_0|}{XYPA}
     \ll X^{o(1)}
     \left(g^{-3/2}+X^{-1/2}P^2 A g^{-3/2}
                     + X^{-25/64}P^3 g^{-1}\right).
\]
此时 $X^{-25/64}P^3=10^3$ 为常数。对 $s\mid g,\ g\le8P$ 求和，右端为 $O(X^{o(1)}/s)$，再恢复 $D$ 的分段、染色与第 8.1 节的对角项，证明 (J16)。因此 (J15) 成立。

第 6 节的量词转换直接适用。于是两条应用分别得到

* (J13) 的双上限改成 $192/359-\xi$，$\zeta$ 的两种情形均允许，且不另要求较短列平方自由。因为 $192/359=0.53481894\ldots$，(K15) 中 $V=N^{.005}$ 时例如可同时取 $d\le N^{.52980}$、$k\le N^{.53480}$，仍是整个长 $\ell$ 与自由 $j$ 的合并。双侧直接展开 $\Lambda=\mu*\log$ 的有符号组合，两约数上限可同取 $N^{.53480}$，保留 $D\ge N^\xi$。
* (J14) 改成 $359r_0+935p_0<192$，因为第 6.2 节的原始条件是 $(2-\gamma)r_0+(5-\gamma)p_0<1$，固定 $h$ 后的衰减仍有 $h^{-(1-\gamma)/2}$。当 $p_0=.00002$ 时，可取 $r_0=.53475$。若标记只需 $P=N^{o(1)}$，则 (B1) 允许 $h=d\ell\le N^{r_0}$，任意固定 $r_0<192/359$。其余条件和缺口均同第 6.2 节。

## 9　非对称范围和第 8 节的另一证明

以下给出另一条较短的证明，不用 (J18)，同样可恢复 (J15)。这是放大较短一列的版本。另一条放大较长一列的论证与此独立。

### 9.1　随机指定素因子指数

对每个素数 $p\le2Y$ 独立指定一个正整数 $c_p$，取 $j$ 的概率为 $1/(j(j+1))$，$j=1,2,\ldots$。把 $\beta_n$ 换成
\[
           \beta_n\prod_{p^j\parallel n} j(j+1)\,1_{c_p=j}.
\]
期望恰为原系数。任一抽样下模长至多 $\tau(n)^2=X^{o(1)}$，可先提出该上界。在每一组非零支撑中，两个 $n_1,n_2$ 里凡是公共素因子，其指数全相等，故自动有 $t=t_1=1$，而 $g$ 允许任意变化。

仍取 $X^{1/2}\le Y\le X$，$Z=X^{o(1)}$，$P$ 可在 $X^{\epsilon_0}\le P\le X^{.4}$ 内变化，$\epsilon_0>0$ 固定，$A<P$。记
\[
              \Xi=|T|^\vartheta+Y^{2\vartheta}.
\]
若
\[
       \frac AY+\frac{AP\sqrt Y}{X}
            +\frac{\sqrt\Xi\,Y^{3/2}P^3}{X^2}\ll1 ,
 \tag{J19}
\]
则仍有 (J1)。其互易版同样成立。第一次对角相当于第 8.1 节的 $s=1$ 计数；那里只用了 $s\mid n_i$，并未用到 $n_i/s$ 的平方自由性。故只需 (J19) 的前两项。对 (J6)–(J11) 的谱估计保留 $\Xi$，不放大到 $X^{2\vartheta}$。$\Delta=0$ 的对角在 (J6) 后除以 $XYPA$ 至多为 $X^{o(1)}(Y/X)g^{-3/2}$，$f=0$ 的部分则至多为 $X^{o(1)}Y^{3/2}P^2A/(X^2 g^{3/2})$。后者由 (J19) 及 $A<P$ 控制。

对 $\Delta\ne0,\ f\ne0$，固定 $D$，把 $g$ 限在 $g\sim G$。此处按所有放大素数及有符号 $d,d'$ 分别估计，最后再相加，容许 $g$ 有所限制。对包括重复素数的所有情形，(J17) 之前关于线性同余的计算给出
\[
     N_z\le(g,\Delta_*),\qquad
     \Delta_*=\frac{dB p'q'-d'B'pq}{(d,d')}
              =\frac{p_0q_0\,\Delta}{(d,d')}\ne0 .
\]
这是固定两组内层指标后的界，$\Delta_*$ 独立于 $g$。$J_{d,d',z}$ 的筛选现在还依赖 $g$，因而记为 $J_{g,d,d',z}$。由
$\sum_{g\sim G}(g,\Delta_*)\ll X^{o(1)}G$，得
\[
   \sum_{g\sim G,z} J_{g,d,d',z}\ll X^{o(1)}G J_{d,d'},\qquad
   \sum_{g\sim G,z} J_{g,d,d',z}^{1/2}
            \ll X^{o(1)} G^{3/2}J_{d,d'}^{1/2}.
\]
第二式用 Cauchy，因为不检查 (J7) 前每个 $g$ 只有至多 $g$ 个候选类。剩余权仍取第 5 节的 $A^{e_0}$，不需要第 8.3 节的重数改进。用 (J10)、(J11) 和 $\sum A^{e_0}\ll P^4$，得到
\[
   \sum_{g\sim G}|\mathcal E^{\ne,\ne}|
        \ll X^{o(1)} \Xi Y P^6 D^2 A^2 G^2 .
\]
事实上 (J10) 中 $g^{-1/2}$ 与加权范数中的 $g$ 合计为 $g^{1/2}$，再乘上述 $G^{3/2}$ 即为 $G^2$。将此项代入 (J6) 后对 $g\sim G$ 用 Cauchy，因 $\sum_{g\sim G}1/g\ll1$，对 $\mathcal Q$ 的贡献除以 $XYPA$ 至多为
\[
        X^{o(1)}\frac{\sqrt\Xi\,Y^{1/2} P^2 D G}{X}
        \ll X^{o(1)}\frac{\sqrt\Xi\,Y^{3/2}P^3}{X^2}.
\]
这里只用 $DG\le8YP/X$。$D,G$ 均为对数次分段。由 (J19) 得 (J1)。当 $P=10X^{25/192}$ 时，$A\le P/10,\ \Xi\ll X^{2\vartheta+o(1)}$，上述证明各处也允许 (J19) 的右侧为 $X^{o(1)}$，故恢复 (J15)。

### 9.2　(K13) 的非对称推论

令 $x=\max(u,\kappa),\ y=\min(u,\kappa)$，沿用第 6.1 节的条件，只把 (J13) 改成
\[
     \boxed{\displaystyle
     D\ge N^\xi,\qquad
     4x+\frac32 y+\frac7{64}\max(1/2,y)\le3-\xi,\qquad
         0<\xi<1/100.}
 \tag{J20}
\]
则 (K13) 对两种 $\zeta$ 都有固定幂省。先取 $\zeta=1$，如第 6 节取固定但可足够小的 $\lambda$。非零频存在时
\[
   X=N^x,\quad Y=N^y,\quad x+y\ge1-2\lambda,\quad
   A=N^{x+y-1+2\lambda},\quad T=\pm N .
\]
由 (J20) 有 $1/2-\lambda\le x<.58,\ y>.41$，故 $Y\ge X^{1/2}$。令 $\eta=\xi/20$，取
\[
                P=N^{2x-1+\eta}.
\]
当 $\lambda<\eta/100$ 时，$P\ge X^{\eta/2},\ P\le X^{.4},\ A<P$。由 (J20)，(J19) 末项的 $N$ 指数为
\[
        4x+\frac32y+\frac7{64}\max(1/2,y)-3+3\eta
                  \le -\xi+3\eta .
\]
前两项的指数分别为 $x-1+2\lambda$ 和 $2x+\tfrac32 y-2+\eta+2\lambda$，第二个利用 $x\ge1/2-\lambda$ 代入 (J20) 可得小于 $-.04$。故第 6 节的量词转换可对 (J19) 的版本同样使用。具体地，先取 $\delta=\eta/100$ 及对应的 $\sigma$，再取 $\lambda<\min(\eta,\sigma)/100$。非零频相对 $N$ 至多
\[
       N^{7\lambda+\delta+o(1)}
              \sqrt{XA/(YP)}
             =N^{8\lambda+\delta-\eta/2+o(1)},
\]
有固定幂省。平滑误差、零频及 $\zeta$ 的附加展开均按第 6.1 节，后者取 $\rho<\min(\xi,c_0)/100$，使 (J20) 左边增量至多 $(4+3/2+7/64)\cdot3\rho<\xi/2$。

当较短一列至多 $N^{1/2}$ 时，较长一列的尺度指数允许固定小于 $281/512$，即 $x<.548828125$ 有固定余量。特别地，$k\le N^{.544}$、$d\ell\le N^{.511}$ 时，(J20) 左边至多 $2.998390625$，两种 $\zeta$ 均可取。若只需 $d\ell\le\sqrt N$，左边至多 $2.9806875$。

## 10　(A10) 中较大 $q$ 的固定幂省

本节用 (J20) 的非对称版本。沿用 [F1_transfer.md](./F1_transfer.md) 的 $A,\widetilde E,R_q,R_q^*$ 和 (A4)、(A10)。固定
\[
        231/512<\alpha\le\sigma<1,\qquad
        \mathcal J\subset [N^\alpha,N^\sigma]
\]
为整数区间。则对 $e=0,1$ 存在 $c=c(\alpha,\sigma)>0$ 使
\[
   \boxed{\displaystyle
    \max_{0\le y<N}
    \left|\sum_{\substack{q\in\mathcal J\\(q,N)=1}}
               \mu(q)(\log q)^e R_q^*(y)\right|
        \ll_{\alpha,\sigma} N^{1-c}.}
 \tag{J21}
\]
可取 $\alpha=.456$。允许带或不带 $q\le k=(N-n)/q$，但截点 $y$ 共用，符号限定为式中所写。本节不需要 (M3) 与有限矩转移。

**底层替换及小 $d$。** 由精确投影
$\Lambda(n)+2\widetilde E(n)=2A(n)1_{(n,N)=1}$，仅在高次素数幂和整除 $N$ 的素数上有差异。其代价在对 $q\mid N-n$ 求和之后仍为 $N^{1/2+o(1)}$。展开
\[
         A(n)=\mu^2(n)\sum_{d\mid n}\mu(d)
              \int_1^{\sqrt N}1_{d\le z}1_{n\ge z^2}\frac{dz}z .
\]
对 $d\le N^{.2}$，直接如 F1_transfer.md 第 2 节用 (T1)。把 $\mu^2(n)$ 及 $1_{(n,N)=1}$ 展开，分别截在 $t^2\mid n,\ t\le N^{.02}$ 和 $v\mid(n,N),\ v\le N^{.02}$，尾部至多 $N^{.98+o(1)}$。其余合并约数 $[d,t^2,v]\le N^{.26}$ 的权 $\ll N^{o(1)}$。对于固定 $z$，$n$ 的区间为 $[z^2,y]$，若有 $q\le k$ 再加上界 $N-q^2$，可用 (T1) 的两个移动截点。取 $\epsilon$ 足够小，$N^{1/2+\epsilon}(N^{.26}+N^{\sigma/2})$ 有固定幂省。对数权和积分均可吸收。

**较大 $d$。** 此时 $N^{.2}<d\le z$。从一开始保留 $(q,N)=1$，于是 $(n,N)=1$ 等价于 $(k,N)=1$，也可附加 $(d,N)=1$。用严格恒等式
\[
     1_{(q,N)=1}\mu(q)\mu(qk)
          =\mu(k)\,\mu^2(q)1_{(q,kN)=1}.
\]
取 $\mu^2(n)=\sum_{t^2\mid n,\,(t,N)=1}\mu(t)$，这是在 $(n,N)=1$ 上的等式。只留 $t\le N^\rho$，$\rho>0$ 稍后取定。尾部用 $N\sum_{t>N^\rho}t^{-2}$ 和固定次约数界，代价 $N^{1-\rho+o(1)}$。

固定 $t$ 和 $b=(d,t)$。非零项中 $d,t$ 都平方自由，故写成 $d=b d'$ 后 $(d',tN)=1$，$\mu(d)=\mu(b)\mu(d')$，且
\[
         [d,t^2]=t^2d',\qquad
         n=t^2d'j,\quad t^2d'j+kq=N.
\]
反之 $b\mid t,\ (d',tN)=1$ 保证 $(bd',t)=b$，没有重复计数。尤其这里的乘子是整个 $t^2$。对固定 $k,z,y$，$q$ 只需属于
\[
         \mathcal J\ \cap\ [(N-y)/k,(N-z^2)/k]
\]
并可再与 $[1,k]$ 相交，故为 (K13) 的 $k$ 独立区间。取其中 $d$ 变量为 $d'$，$M_0=tN,\ c_\ell=1_{\ell=t^2}$，$\zeta=\mu^2(q)1_{(q,kN)=1}$，$j$ 上无对数，$b_k(q)=(\log q)^e$。外部 $\mu(k)$ 可在按 $k$ 取绝对值时去掉。按 $d',k$ 作二进切分，$d'$ 的区间由 $N^{.2}<bd'\le z$ 给出。

有 $K\le N^{1-\alpha},\ M=t^2 D'\le N^{1/2+2\rho},\ D'\ge N^{.2-\rho}/2$，其中 $D'$ 为 $d'$ 的尺度。因为 $1-\alpha<281/512$，在 $\rho=0$ 的两个上限处 (J20) 有固定余量。先选足够小的固定 $\xi>0$ 保住该余量，再在 $0<\rho\le\rho_0(\xi)$ 上统一应用 (J20) 得固定幂省 $c_0>0$。最后取 $\rho<\min(\rho_0,c_0/100)$，对 $t,b$ 求和至多损 $N^{\rho+o(1)}$，对二进段和 $z$ 积分只损对数幂。这样证得 (J21)。

**对 (A11) 的界限。** 当 $q\le\sqrt{N-n}$ 时，$q\le k$ 恰是这个约束。因而 (J21) 对 (A11) 证明中的 $N^\alpha\le q\le\sqrt{N-n}$ 给出固定幂省，另有 $\log(N-n)$ 时可在共用截点上分部求和。它没有覆盖 $1\le q<N^\alpha$，故没有将整个 (A11) 提高到固定幂省，也未控制 $\langle E,E\rangle_N$ 的符号。

## 11　两列支撑在倍数上的改进

在 (J15) 中再假设 $\alpha_m$ 只支撑在 $r_1\mid m$，$\beta_n$ 只支撑在 $r_2\mid n$，两个正整数不必是素数，也不必平方自由。则
\[
             |\mathcal S|\ll X^{3/2+o(1)}
                            \sqrt{\frac{YA}{P r_1 r_2}} .
 \tag{J22}
\]
无项则跳过，故可令 $r_1\le2X,\ r_2\le2Y$。从放大素数中预先删去整除 $r_2$ 的素数，仅删 $O(\log X)$ 个。按第 8.1 节对 $n$ 的精确平方满部分 $s$ 分组，令 $s_0=[s,r_2]$，必有 $s_0\mid n$。有
\[
         \sum_{s\le2Y}^{\rm 满}\frac1{\sqrt{s_0}}
                    \ll X^{o(1)}r_2^{-1/2}.
\]
确实，把 $s$ 分成支撑在 $r_2$ 的素因子上的部分 $s_a$ 及其余部分 $s_b$。$s_a$ 至多 $X^{o(1)}$ 种，见第 5 节对 $t\mid g^\infty$ 的计数；$s_b$ 仍平方满，且 $s_0\ge r_2s_b$。

当 $s_0>P^2$，总和绝对值平凡估计至多
\[
        \ll \frac{XYA}{r_1}
                \sum_{\substack{s\le2Y\\s_0>P^2}}^{\rm 满}\frac1{s_0}
        \ll X^{o(1)}\frac{XYA}{P r_1\sqrt{r_2}},
\]
满足 (J22)。当 $s_0\le P^2$，固定 $s$，对角与非对角逐处用 $s_0$ 代替 (J16) 中的 $s$。对角仅需 $s_0\mid n$、$s_0\le P^2$ 且每个放大素数都不整除 $s_0$。非对角仍由精确平方满部分为 $s$ 得 $t=t_1=1$，另外 $s_0\mid g$，故第 8.4 节对 $g$ 的和节省 $s_0$。于是 $\mathcal Q_s\ll X^{o(1)}XYPA/s_0$。在 (H3) 第一个 Cauchy 因子保留 $r_1\mid m$，即
$\sum_{m\sim X}100m|\alpha_m|^2/|\mathcal P_m|^2\ll X^{2+o(1)}/(r_1P^2)$。开根后按上式求和 $s$，即证 (J22)。逆元互易和第 6 节的量词转换仍适用。

在第 6.2 节，仍以 $P$ 表示标记素数尺度，(J22) 中的放大参数为 $10X^{25/192}$。两长列恰支撑在两个标记素数的倍数上，故应用 (J22) 省下 $\asymp P$，原 $X^2/S^2\ll P^2$ 的损失只余 $O(P)$。于是 (B4) 的充分条件可从第 8.4 节的条件进一步改成
\[
                 \boxed{359r_0+551p_0<192.}\tag{J23}
\]
这是 $(2-\gamma)r_0+(3-\gamma)p_0<1$，$A/X^\gamma$ 仍有固定幂省，$h$ 的衰减因子及其他条件不变。这里只提高了带固定正指数的标记素数范围，$P=N^{o(1)}$ 时的乘积上限仍为 $192/359$。

## 12　保留第一列的倍数限制

这是接续第 11 节和 [F1_adaptive.md](./F1_adaptive.md) (AD4) 的额外推导。取 $r_1,r_2$ 为满足 $r_1\le2r_2$ 的不同素数，$\alpha_m$ 支撑在 $r_1\mid m$、$\beta_n$ 支撑在 $r_2\mid n$。设
\[
 X^{1/2}\le Y\le X,\quad X^{\epsilon_0}\le P\le X^{.14},
 \quad 1\le A,\quad 2r_1A\le P,\quad
       X^{-25/64}A^{-7/128}P^3r_1^{5/4}\ll 1 ,
\]
其中 $\epsilon_0>0$ 固定，$T,Z$ 沿用 (J1) 的条件。则
\[
              |\mathcal S|\ll X^{3/2+o(1)}
                    \sqrt{\frac{YA}{P r_1^2 r_2}} .
 \tag{J24}
\]
这里 $P$ 由本节独立选取。

**证明。** 可预先删除 $r_1\mid n$ 的项，因为 $(m,n)=1$。放大素数集中排除 $r_1,r_2$。仍作第 11 节的分组，$s_0>P^2$ 时的平凡界与 (J24) 之比至多 $X^{o(1)}\sqrt{YA/(XP)}$。对 $s_0\le P^2$，现在将 (H3) 中的 $\mathcal Q_s$ 缩为只对 $r_1\mid m$ 求和，记成 $\mathcal Q'_s$。只需证明
\[
                 \mathcal Q'_s\ll X^{o(1)}XYPA/(r_1s_0)
\]
即可，因为 (H3) 的第一个因子仍有第 11 节的 $1/r_1$ 节省。第一次对角中令 $m=r_1m'$，按 $m'$ 补全模 $n_*$。这里 $(r_1,n_*)=1$，故 $H$ 换成 $H\overline{r_1}$ 不改变公因子。第 8.1 节计数以 $X/r_1$ 代替 $X$，相对新目标的非平凡部分上界为
\[
   X^{o(1)}(As_0/Y+APr_1\sqrt{s_0Y}/X)
          \ll X^{-1/2+o(1)}P^3 .
\]

非对角仍以原始 $m$ 定义 $d$，$g$ 与 $r_1$ 互素且 $s_0\mid g$。在 (J6) 后，$r_1\mid m$ 精确地由
\[
       up\equiv vq\bmod r_1|d|,\qquad
       up'\equiv vq'\bmod r_1|d'|
\]
保证，两个模数的最小公倍数为 $r_1L_0$。原来的分母 $d,d'$ 和 (H5) 不变。$\Delta=0$ 时，(H8) 对 $u$ 的计数改为 $O(U/(r_1D))$，因 $r_1D/U\ll r_1 P/X\ll1$。所以 (J6) 后相对 $XYPA$ 至多 $X^{o(1)}g^{-3/2}r_1^{-1/2}$。由于 $s_0\ge r_2\ge r_1/2$，对 $s_0\mid g$ 求和后符合新目标。

$\Delta\ne0$ 时，(J7) 的 $w_z,w'_z$ 按原分母定义，而 $z$ 的整除条件使用上述放大的两个模数。仍至多有 $g$ 个类，因 $l$ 改为 $r_1 L_0 g$。这时 $(v,r_1)=1$ 来自 $m$ 的倍数条件和 $(m,n_2)=1$，亦由新整除条件与 $(up,vq)=1$ 推出。在 (J8)–(J10) 中，$l,R,B_*,F_0$ 均乘 $r_1$，$C$ 乘 $\sqrt{r_1}$，因此 $Y_*$ 的界、$C/\sqrt{F_0}$ 和 $F_0/B_*$ 不变，$M/B_*$ 不增。零频的 $Q/F_0$ 改善 $r_1$ 倍，故 (J6) 后相对 $XYPA$ 至多 $X^{-1/2+o(1)}P^2A g^{-3/2}r_1^{-1/2}$，同样足够。

非零频用 (AD4)。在 (J17) 之前，$z=z_0+r_1 L_0 j$ 的同余系数乘了 $r_1$，但 $(r_1,g)=1$，故解数界仍相同，必要同余 $iB q'^2\equiv i'B' q^2\bmod h$ 也未变。(J18) 可照用，重复素数组仍用第 8.3 节。唯一新增损失在 (J2) 的加权范数，因层乘 $r_1$，范数至多增加 $\sqrt{r_1}$。于是代回 (J6) 并开根后，相对 $XYPA$ 的上界为
\[
        \ll \frac{X^{o(1)}}g
          X^{-25/64} P^3 A^{-7/128} r_1^{1/4}
              (Y/X)^{3/2+7/128}
          \ll \frac{X^{o(1)}}{g r_1}.
\]
对 $s_0\mid g$ 求和即得所需界。两种相位方向、固定幂的量词转换同第 6 节。

**应用。** 在 (AD9) 中，令 $P_{\rm tag}$ 为标记素数尺度，$r_1,r_2$ 即两列各自的标记素数，故 $r_1\le2r_2$。令
\[
       P=X^{25/192}A^{7/384}r_1^{-5/12}.
\]
则 (J24) 中最后的参数量等于 1。所需的 $P_{\rm tag} A/P$ 以 $N$ 为底的指数至多
\[
       \frac{704r+871p_*-377}{384}
              +O(\varepsilon)+o(1)
\]
并带额外衰减 $h^{-327/384}$，因为 $X\asymp P_{\rm tag}R/h,\ A\ll N^\varepsilon R^2/(hM)$ 及 $P_{\rm tag}M=N^{1+o(1)}$。所以若
\[
                     704r_0+871p_0<377 ,
 \tag{J25}
\]
取 $\varepsilon$ 足够小，则有固定幂省，从而 $P\ge X^{\epsilon_0}$，$P\ge2r_1 A$。又 $A\le P$ 代入 $P$ 的定义有 $P\le X^{50/377}\le X^{.14}$。(AD9) 第一行的 $X^2/S^2$ 因 (J24) 多除 $r_1\sqrt{r_2}$，合计至多 $O(\sqrt{P_{\rm tag}})$，故非零频相对 $M/h$ 的代价为 $N^{O(\delta)+O(\varepsilon)+o(1)}\sqrt{P_{\rm tag}A/P}$。由 (J25) 取 $\delta$ 和 $\varepsilon$ 足够小即可，截尾和其余步骤同 (AD9)。这个改进只针对 (B4) 允许的标记素数尺度。


