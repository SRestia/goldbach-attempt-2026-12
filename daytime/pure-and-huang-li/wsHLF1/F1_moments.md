# F1 第二轮　平衡 Type II 的带标记估计与单块界

本稿给出一条需要非作者复核的证明。大移位始终是原题的正整数 $N$，不对它求平均。只在比较项用 Dirichlet GRH。全文 $L=\log N$，$x\sim X$ 指 $X\le x<2X$，$e(t)=e^{2\pi i t}$，$\tau$ 是约数函数。所有隐常数可依赖文中固定参数。

## 1　结论和限制

固定小常数 $\delta>0$，任取 $A>0$ 和 $\eta>0$。取常数 $c\ge2$、$0<\kappa<\theta<1/2$ 满足
\[
 2\theta+3\kappa<1,\qquad
 \gamma=(\theta-\kappa)\frac{\log c}{\log(8c)}>1/2-\eta/2 .
\]
可先让 $\theta$ 接近 $1/2$，再取小 $\kappa$ 和大 $c$。令 $w_1=L^\kappa,\ w_{i+1}=8cw_i$，保留 $cw_i\le L^\theta$ 的带
\[
 \mathcal P_i=\{p\text{ 素数}:e^{w_i}<p\le e^{cw_i},\ p\nmid N\},\qquad
 V_i=\sum_{p\in\mathcal P_i}p^{-1}=\log c+o(1).
\]
末式由素数倒数和的 Mertens 公式，去掉 $p\mid N$ 总共损失 $O(L e^{-L^\kappa})$。记 $\omega_i(k)=\#\{p\in\mathcal P_i:p\mid k\}$，$W(k)=\#\{i:\omega_i(k)>0\}$，$f=e^{L^\kappa}$。下文的 $K$ 是依赖精度和带参数的足够大**固定**整数。

**命题 A（带标记）。** $U,V\ge N^\delta$，$I\subset (U,\infty)$、$J_\ell\subset(V,\infty)$、$J_j\subset[1,\infty)$ 为任意区间，可取无上界，或 $J_j=\{1\}$。下式成立
\[
\sum_{\substack{q\le N\\(q,N)=1}}\max_{y<N}
\left|\sum_{\substack{d\ell j+qk=N,\ d\ell j\le y\\
 d\in I,\ \ell\in J_\ell,\ j\in J_j\\ W(k)\ge K}}
 \mu(d)\Lambda(\ell)\mu(qk)\right|\ll_A NL^{-A}. \tag{1}
\]
允许再限制 $q$ 到任意子集。对 (1) 可以额外限制 $d\ell$ 在任意区间，故也适用于 $d\ell>N^{0.515}$ 的部分。允许的额外对数损失通过预先增大 $A,K$ 支付。

**命题 B（单块，无标记条件）。** 在 (1) 中令 $j=1$，限制 $q\sim Q,\ell\sim T$，去掉 $W(k)\ge K$。若
\[
 N^\delta\le Q\le N^{1-\delta},\qquad N^\delta\le T\le N^{2/3-\delta},
\]
则左端 $\ll_{\delta,\eta} N L^{-1/2+\eta}$。因此 $q,d,\ell\asymp\sqrt N$ 的固定比例块，含任意模数符号和移动截断，得到 $o(N)$。任意固定个这样的块、乃至 $\log^{O(1)}N$ 倍宽度的尺度区间（只需 $O(\log\log N)$ 个二进块）亦可。若 $j$ 取其他值，命题 B 不能直接照搬。

**缺口。** (1) 对未标记 $k$ 没有任意对数节省。命题 B 的节省支付不了 $\log q$，也支付不了一整个固定指数区间的二进求和。特别地，没有得到无标记的扭曲 EH、加权端点 $o(N)$ 或哥德巴赫。$\theta$ 只可趋近 $1/2$，本法不能把带延到 $\exp(L^{0.95})$。原因是第 6 节的矩长既要超过 $\log(d_0Y)$，又要使路径总复杂度为 $N^{o(1)}$。

**来源。** 已打开 [Scott D. Hughes，Two-point Chowla and multiplicative functions at shifted primes](https://arxiv.org/pdf/2612.15815) 的有关章节（尤其 §§4–8）。沿用其分带、列表、张量矩与主弧比较想法。该文第 8 节把移位当固定常数，不能代入本题的 $N$。此处不调用它或其上游预印本的定理，以下重证所需的有限矩估计。大移位引入的全部指数 $N$ 子格、根的均匀计数及大模特征比较项在本稿中推导。完整 Kloosterman 和的界核对了已发表论文 [Smooth numbers in arithmetic progressions to large moduli，Lemma 3.8](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/D8E4EE07BDAA6D41CCD8C5455D81CD7A/S0010437X2500747Xa.pdf/smooth_numbers_in_arithmetic_progressions_to_large_moduli.pdf)。没有查阅该文转引的 IK 原书。GRH 所用的单特征 Möbius 和为本工作区 F1_TypeII.md 的 (T3)。

## 2　核心双线性估计与应用

从带中任选 $K$ 个，按顺序重编号为 $1,\ldots,K$，$\mathcal A=\{\prod_i p_i:p_i\in\mathcal P_i\}$。各带仍满足 $w_{i+1}\ge 8cw_i$。固定
\[
 M,T\ge N^{\delta/2},\qquad N L^{-B_0}\le X=MT\le N
\]
其中 $B_0$ 固定。设
\[
 \alpha_m=1_{m\sim M}\sum_{\substack{dj=m\\ d\in I,\ j\in J_j}}\mu(d)d^{it_0},
\quad |t_0|\le N^{10},\qquad
 |\beta_\ell|\le L,\quad \ell\sim T,\quad(\ell,N)=1,
\]
且 $\beta$ 仅支撑在素数上。设 $\xi(a)=\prod_{p\mid a}\xi_p$，$|\xi_p|=1$；$g$ 任意，$|g(h)|\ll\tau(h)$。将证明对任意 $D_*>0$，取 $K$ 充分大即有
\[
 \left|\sum_{a\in\mathcal A}\xi(a)\sum_{m\ell+ah=N,\ h\ge1}\alpha_m\beta_\ell g(h)\right|
 \ll N L^{-D_*}. \tag{2}
\]
此处 $\beta_\ell$ 是素数变量的权，原问题中 $q$ 的任意权会进入 $g$。

先证 (2) 蕴含 (1)。取到各个极值的整数 $y_q$ 及任意外部相位。按 $m=dj,\ell$ 二进分块。有 $n=m\ell$ 时原权的总绝对值至多 $L\tau(n)^2\tau(N-n)$。故 $n<4NL^{-B_0}$ 可由 Cauchy 和固定次约数矩以任意对数精度删掉。这里和下文使用 $\tau^r\le\tau_{2^r}$（素幂上归纳，亦可由 $r$ 个约数的逐层成员集合编码），$\sum_{n\le x}\tau_s(n)\ll_s x(1+\log x)^{s-1}$。$\ell>N^\delta$ 的真素数幂或素数 $\ell\mid N$，在每个二进段仅 $O(T^{1/2}L+L)$ 个，逐个计 $m$，由 $\tau(n)=N^{o(1)}$ 有幂次节省。若带内某 $p$ 满足 $p^2\mid N-n$，这样的 $n$ 共 $O(N/f)$，由固定次矩亦可忽略。

对 $W(k)\ge K$ 选前 $K$ 个被占据的带，指标集记 $\mathcal T$。写 $k=ab$，$a$ 在这些带中各取一个素数，给 $b$ 配权
\[
 \rho_{\mathcal T}(b)=
 \prod_{i\in\mathcal T}\frac1{1+\omega_i(b)}
 \prod_{\substack{i<\max\mathcal T\\ i\notin\mathcal T}}1_{\omega_i(b)=0}.
\]
排除上述平方后，对所有 $\mathcal T$ 和 $a\mid k$ 的这些权之和恰为 $1_{W(k)\ge K}$。此时 $\mu(qk)=(-1)^K\mu(qb)$，置 $h=qb$，$q$ 的相位、$(q,N)=1$、$\rho_{\mathcal T}(h/q)$ 和 $\mu(h)$ 在 $q\mid h$ 上相加，所得权 $\ll\tau(h)$。把平方例外加回到展开式时，同一 $n$ 至多增加固定次 $\tau(N-n)$ 的因子，仍可忽略。

移动截断通过 $ah=N-n\ge N-y_q$ 分离。在 $ah\le N$ 用半整数端点的截断 Perron 公式表示补集 $ah<N-y_q-1/2$，实部 $1/L$，高度 $N^8$，误差 $O(N^{-7})$，绝对核质量 $O(L)$。$a^{-1/L}$ 可直接写为独立单位相位的平均（每个素数取两个共轭相位使均值为 $p^{-1/L}$）。$a^{-it}$ 已是允许的相位，端点因子只进 $q$ 权。额外截断 $d\ell$ 同样用 Perron，$d^{-1/L}$ 用分部求和调节 $I$，$\ell^{-s}$ 进 $\beta_\ell$。若额外限制 $\ell j$，同样分离 $\ell^{-s}j^{-s}$，其中 $j^{-it}=m^{-it}d^{it}$，$j^{-1/L}$ 在 $J_j$ 上分部求和。$m$ 上的虚幂可带入 (7) 的同一 GRH 界，所得高度仍为固定多项式。固定个这样的截断各付 $O(L)$。端点超出 $[1,N]$ 时先裁切。估计 (2) 的固定精度提高后能吸收 $O(L^2)$ 个尺度、两次 $O(L)$ 和 $O((\log L)^K)$ 个带组合。这里 $K$ 固定后才让 $N$ 趋于无穷。

同样可加 $k$ 的区间（它对每个 $q$ 是两个端点），或 $\ell j$ 的区间。后者的 $j^{it}=m^{it}d^{-it}$，只需在 (2) 额外允许 $\alpha_m$ 的整体虚幂。它在 (7) 中与已经出现的整体虚幂合并，不改变证明。

## 3　Cauchy 与比较项

将 $a$ 切成 $Y\le a<2Y$，非空时 $Y\gg f$，$\log Y\le K L^\theta$。有 $O(L)$ 个 $Y$。下文 $a,b$ 都在此段的 $\mathcal A$ 中。Cauchy 去掉 $g$，平方代价是 $O((N/Y)L^3)$，因为 $h\le N/Y$。将余下平方和延伸到所有整数 $h$，展开得
\[
 \mathcal Q=\sum_{a,b}\xi(a)\bar\xi(b)
 \sum_{(N-m\ell)/a=(N-rs)/b\in\mathbb Z}
 \alpha_m\bar\alpha_r\beta_\ell\bar\beta_s .
\]
目标是 $\mathcal Q\ll NY L^{-D}$，取 $D>2D_*+8$ 即够。若 $a,b$ 共用某个素数，这样的对数 $\ll Y^2/f$。任给 $a$ 和固定整数 $v$，
\[
 \sum_{\substack{n\le4N\\ n\equiv N\bmod a}}\tau(n)^v
 \ll_v (N/Y)L^{2^v}. \tag{3}
\]
事实上在 $\tau_{2^v}$ 中去掉一个最大因子，剩余乘积 $\le(4N)^{1-2^{-v}}$，与 $a$ 互素才有项。计数误差 $1$ 由主项的常数倍吸收。故 Cauchy 和 (3) 给公共素数对的贡献 $\ll NY L^{O(1)}/f$。互素时条件恰好为
\[
 t=bm\ell-ars=N(b-a).
\]
选常数 $A_0$，令 $\mathfrak M\subset\mathbb R/\mathbb Z$ 是分母 $\le L^{A_0}$ 的既约分数周围半径 $2L^{A_0}/Y$ 的并，令
\[
 H(t;a,b)=1_{N\mid t}\int_{\mathfrak M} e(\lambda(t/N-b+a))\,d\lambda. \tag{4}
\]
在本题 $|t|\le 16NY$，不需要固定移位文献的截断。用 $H$ 替换精确等式并对全部 $a,b$ 求和，记为 $\mathcal Q_{\rm maj}$。每个 $m\ell$ 对给定 $a,b$ 至多对应 $O(1)$ 个 $rs\le4N$，反向也成立，因为 $a,b$ 与 $N$ 互素。故 $|H|\ll L^{3A_0}/Y$、约数矩及 Cauchy 给出所有比较项的绝对和 $\ll NY L^{3A_0+O(1)}$，公共素数对再省 $f$。取 $D(a,b)$ 为内层带权的精确等式指示减 (4)（仅 $(a,b)=1$）。于是
\[
 \mathcal Q=\mathcal Q_{\rm maj}
  +\sum_{(a,b)=1}\xi(a)\bar\xi(b)D(a,b)
  +O(NY L^{3A_0+O(1)}/f). \tag{5}
\]

### 3.1　大移位比较项的估计

对每个固定 $A_0,D$ 有 $\mathcal Q_{\rm maj}\ll NY L^{-D}$。将 $\lambda=u/v+\lambda'/Y$，其中 $v\le L^{A_0}$，$|\lambda'|\le 2L^{A_0}$。相位中 $-b+a$ 已分开，连续部分 $e(\lambda'bm\ell/(NY))$ 在 $b/Y,m/M,\ell/T$ 上可用光滑截断后的三重 Fourier 展开，或按对数坐标 Mellin 展开。采用后者，三个归一化变量在 $[1,2]$，乘积前系数 $\lambda'X/N\ll L^{A_0}$。各变量反复分部积分给出 $L^{O(A_0+1)}$ 的绝对质量，频率超过 $L^{A_0+2}$ 的尾部可省任意对数（用足够多次分部积分及上一段的绝对界）。右侧 $ars$ 同理。这一步只给各系数乘虚幂。

记 $g_0=(m,N)=(r,N)$，等号由同余和 $\ell,s$ 与 $N$ 互素推出。设 $H_0=N/g_0,\ x=b(m/g_0)\ell,\ z=a(r/g_0)s$。$x,z$ 都是模 $H_0$ 的单位。尚需分离的核为
\[
 1_{x\equiv z\bmod H_0}\ e\left(\frac{u(x-z)}{H_0v}\right).
\]
写 $v=v_1v_2$，$v_1$ 只含 $H_0$ 的素因子，$(v_2,H_0)=1$。中国剩余定理将相位分为分母 $H_0v_1$ 和 $v_2$ 的两部分。后者只需固定六个变量 $b,m/g_0,\ell,a,r/g_0,s$ 模 $v_2$ 的剩余类。前者拆成 $j_0\bmod v_1$，
\[
 x\equiv (1+H_0j_0)z\pmod{H_0v_1}.
\]
在此条件下相位只依赖 $z\bmod v_1$，同样固定各变量剩余类即可。同余可由模 $H_0v_1$ 的乘法特征正交表示，归一化因子是 $1/\varphi(H_0v_1)$，乘数 $1+H_0j_0$ 可逆。总拆分数是 $L^{O(A_0+1)}$，不要求 $(v,N)=1$。

对两侧用 Cauchy 后，除 $Y^2$ 和 $d\lambda=d\lambda'/Y$ 外，只要任意 $E>0$ 下有
\[
 \sum_{g_0\mid N}\mathbb E_{\chi\bmod H_0v_1}
 |B(\chi) M_{g_0}(\chi) P(\chi)|^2\ll_E N L^{-E}. \tag{6}
\]
其中 $B=Y^{-1}\sum_b c_b\chi(b)$，$|c_b|\le1$；$M_{g_0}=\sum_{(m,N)=g_0}\alpha_m\chi(m/g_0)$，$P=\sum_\ell\beta_\ell\chi(\ell)$，允许各自额外的上述虚幂和剩余类限制。各参数可依赖 $g_0$。归一化平均的正交性直接给
\[
 \sum_{g_0\mid N}\mathbb E |M_{g_0}P|^2
 \ll \sum_{n\le4N} L^2\tau(n)^4 \ll NL^{18}.
\]
因 $m\ell\equiv rs\bmod N$，每个 $n=m\ell$ 只在一个 $g_0$ 内，且对应 $O(1)$ 个 $rs$。当 $g_0>N^{\delta/4}$ 时右边限到 $(n,N)>N^{\delta/4}$，由约数界共 $\ll N^{1-\delta/4+o(1)}$。故只需处理较小的 $g_0$，并可要求 $|B|>L^{-E-20}$。

取最大整数 $k_0$ 使 $(2Y)^{k_0}<H_0v_1$。将 $\sum_\chi|B|^{2k_0}$ 展开后，模相等即乘积相等，给定一侧，另一侧每带的素数最多有 $k_0!$ 种排列。因此
\[
 \#\{\chi:|B|>L^{-E-20}\}
 \le L^{2k_0(E+20)}\varphi(H_0v_1)(k_0!)^K (2/Y)^{k_0}
 =N^{o(1)}
\]
（右端取上界），因 $k_0\ll L^{1-\kappa}$ 且 $\log Y=o(L)$。

最后 $|P|\ll TL$，且 GRH 给出一致的
\[
 |M_{g_0}|\ll M U^{-1/2} N^{o(1)}. \tag{7}
\]
固定 $j\ll M/U$，写 $d=d_0d'$，$d_0=g_0/(g_0,j)$。此时 $m/g_0=d'j/(g_0,j)$，$(m/g_0,H_0)=1$ 由特征自动限制。$\mu(d)=\mu(d_0)\mu(d')1_{(d',d_0)=1}$。对 $m/g_0$ 的小模剩余类先约去 $j/(g_0,j)$ 与模数的公因子，若得 $d'\equiv b'\bmod v'$，抽出 $(b',v')$ 后在单位类上用特征正交，抽出的固定因子和互素条件同上处理。由 (T3)，每个 $j$ 贡献 $\ll N^{o(1)}\sqrt{M/j}$。区间端点和虚幂均符合 (T3)，相加得 (7)。故例外特征在 (6) 中总贡献 $\ll N^{1-3\delta/4+o(1)}$。这证明比较项估计，且没有遗留主项。

## 4　有限矩估计

以下用 $D_0$ 表示辅助乘积的二进尺度，$D'$ 表示其实际值，与 (5) 的 $D(a,b)$ 无关。取
\[
 J=\lfloor L^\kappa\rfloor,\qquad R=\lceil L^{\theta+2\kappa}\rceil,\qquad
 \log D_0\ll_K J L^\theta .
\]
每个列表 $G=(G_i)$ 在每个带里选 $J+1$ 个不同素数，$P_G$ 为总乘积。删去每带一个素数得到的乘积叫 $G$ 的删积。两个列表 $G,G'$ 相邻指每带公共部分恰有 $J$ 个素数。记公共乘积 $D'$，$P_G=D'b,P_{G'}=D'a$，其中 $a=\prod_i a_i,b=\prod_i b_i$。

令 $\mathcal Z$ 为有限个原始整数向量，含 $e_1$，对某个实数 $\rho$ 有 $\tau_0(z)=z_1+\rho z_2>0$ 且所有两两比在 $[1/16,16]$。取 $\det(z,w_z)=1$，$r_z=\tau_0(w_z)/\tau_0(z)\pmod 1$，与补向量的选择无关。给定 $j$ 时 $\det(z,z')=j$ 的 $z'$ 至多 16 个，因为 $z'=jw_z+hz$，$h+jr_z$ 的实值必须落在上述区间（固定 $r_z$ 的相应实提升）。

称 $(z,G)$ 合格，若满足以下两条。

1. 对所有 $D'\sim D_0$ 的删积、所有 $1\le l\le Y^{0.2}$ 均有 $\|lD'r_z\|>Y^{-0.7}$，$\|\cdot\|$ 为到整数的距离。
2. 对每个非空带子集 $I_0$，记 $i_*=\max I_0$。让 $T_f$ 在其余带中各抽一个素数相乘，每带独立、每个素数的概率 $1/(pV_i)$。除去总概率至多 $e^{-w_{i_*}/4}$ 的 $T_f$，对任意删积 $D',D''$ 及在 $I_0\setminus\{i_*\}$ 各取一素数之积 $Z,Z'$，只要 $D'Z\ne D''Z'$ 就有
\[
 \|(D'Z-D''Z') T_f r_z\|\ge 100 e^{-w_{i_*}} . \tag{8}
\]

对任一固定 $G$，若 $r_z$ 取圆周的均匀测度，不合格的测度 $\ll_K f^{-1/3}$。第一条的并界为 $2(J+1)^K Y^{-1/2}$。第二条中可能的 $D'Z$ 的对数个数至多 $K\log(J+1)+\sum_{i<i_*} cw_i\le w_{i_*}/6$。对每个 $T_f$，任一非零乘数在圆周上保测度，故并界及 Markov 给出 $O(e^{-5w_{i_*}/12})$。

只在 $D'\sim D_0,\ a,b\sim Y,\ D'\mid\det(z,z')$ 时取下列核，其余记 0。写 $t'=\det(z,z')/D'$，
\[
 \Psi=\frac{D_0}{D'}\psi(t'/Y)
 \left\{1_{t'=b-a}-\int_{\mathfrak M}e(\lambda(t'-b+a))\,d\lambda\right\}. \tag{9}
\]
$\psi$ 为偶光滑函数，支撑 $[-40,40]$，在 $[-20,20]$ 上为 1。定义矩阵 $A$，在相邻且均合格的 $(z,G),(z',G')$ 间取值 $\Psi\prod_i[V_i(J+1)]^{-1}$，其余为零。每个带素数 $p$ 独立抽均匀直线 $\lambda_p\in\mathbb P^1(\mathbb F_p)$；仅保留对每个 $p\in G$ 都满足 $\lambda_p=[z]_p$ 的行列（其余置零），得到 $A_\lambda$。记
\[
 C_*^2=\prod_i (J+1)! V_i^{-(J+1)}.
\]
所需的有限矩结论为
\[
 C_*^2\sum_G\mathbb E_\lambda
 [(A_\lambda A_\lambda^*)^R]_{(e_1,G),(e_1,G)}
 \le L^{-2RE_*}. \tag{10}
\]
任意固定 $E_*>0$，先取 $A_0>E_*+3$，再取 $K$ 使 $\kappa K>2E_*+\theta+2\kappa+4$，则 $N$ 充分大时 (10) 成立。对 $\mathcal Z,\rho$ 一致。

### 4.1　把随机直线改写成算子

每个 $p$ 取概率空间的 $L^2$，以归一化单点指标 $|\lambda\rangle$ 为正交基，$|0\rangle$ 为常数 1，故 $\langle0|\lambda\rangle=(p+1)^{-1/2}$。在 $(z,G)$ 处分配所有 $p\notin G$ 的张量积空间。插入 $p\in G$ 上的 $|[z]_p\rangle$ 就将其等距嵌入全概率空间，对应保留的行列。于是 $A_\lambda$ 的逐点作用等价于如下分块算子 $\mathcal B$。从 $(z',G')$ 到 $(z,G)$，取标量 $A$ 的相应元素，对 $b_i$ 用 $\langle[z]_{b_i}|$ 收缩，对 $a_i$ 插入 $|[z']_{a_i}\rangle$，其余张量因子恒等。公共素数上的向量相同，因为 $D'\mid\det(z,z')$。

对 (10) 中每个根单独取起始向量 $C_*\prod_{p\in G}(p+1)^{-1/2}$ 倍的全常数向量，仅支撑在该根。归一化直接来自单点指标，故左端是这些向量各自施以 $R$ 个交替的 $\mathcal B^*,\mathcal B$ 后的平方范数和。初始平方范数和 $\le1$，因为 $\sum_{p\in\mathcal P_i}1/(V_i(p+1))\le1$。这里不引入不同起始列表的交叉项。

每个因子正交分成常数及均值零两部分，用集合 $E$ 记录选择了均值零的素数。每步至多新引入 $K$ 个，故只须估计限制在 $|E|\le B=KR$ 的算子范数。把每个收缩和插入按这两部分展开，记 $I_0$ 为在均值零部分收缩的带，$S_0$ 为插入均值零部分的带，至多 $4^K$ 项。只需总范数 $\le L^{-E_*}$。

### 4.2　空集项

当 $I_0=S_0=\varnothing$，每个 $E$ 保持不变，算子是下述矩阵的压缩（排除与 $E$ 有交的列表），乘以在其余因子上的恒等
\[
 (J+1)^{-K}\sqrt{m(a)m(b)}\,1_{\rm 合格}1_{\rm 合格}'\Psi,
 \quad m(a)=\prod_i[V_i(a_i+1)]^{-1}.
\]
将无序列表等距提升为各带有序列表，函数值除以 $((J+1)!)^{K/2}$。在有序空间只更换最后一位，删去 $(J+1)^{-K}$ 因子，压回正好给原矩阵，因为每相邻对有 $(J!)^K$ 种公共排序。可固定各带前 $J$ 位即 $D'$，暂时也允许某个 $a_i=b_i$。

按 $z_2/\tau_0(z)$ 划长度 $D_0Y$ 的段，因两坐标之差为 $\det(z,z')/(\tau_0(z)\tau_0(z'))$，每段只与有界多个段交互。再按 $p\mid D'$ 的直线 $[z]_p$ 划块。固定一对交互段及公共直线，若有非零项，取其中一个合格点 $z_*$。所有相关位置写作
\[
 z=h z_*+lD'w_{z_*},\quad |l|\ll Y,\quad
 h+l D'r_{z_*}=\tau_0(z)/\tau_0(z_*)\asymp1.
\]
格 $(l/Y,h+lD'r_{z_*})$ 的余体积 $Y^{-1}$，最短长度 $\lambda_1$ 由第一条合格条件至少为 $Y^{-0.8}$，由二维抽屉原理至多 $O(Y^{-1/2})$。用最短向量及一个补向量作约化基（平移补向量，使沿最短方向的投影不超过半个最短长度），坐标在整数矩形 $|k_1|\le A', |k_2|\le B'$ 中，$A'\asymp1/\lambda_1,\ B'\asymp Y\lambda_1$。于是
\[
 A'B'\asymp Y,\quad Y^{0.1}\le A',B'\le Y^{0.9},\qquad
 z=B_D k,\quad \det B_D=D'
\]
（调整基的定向）。特别地，$t'=\det(k,k')$。

$Ym(a),Ym(b)\ll_K1$。去掉有界行列乘子、延伸 $a,b$ 到全整数，再在这两个变量上作 Fourier 变换，算子范数至多为常数倍的
\[
 \sup_{\lambda\notin\mathfrak M}Y^{-1}
 \|(\psi(\det(k,k')/Y)e(\lambda\det(k,k')))_{k,k'}\| .
\]
因 (9) 的花括号正好是补弧积分。对 $\psi$ 作 Fourier 反演，频率 $|v|>L^{A_0}/2$ 由快速衰减及矩阵平凡界可忽略。其余令 $\zeta=\lambda+v/Y$，Dirichlet 逼近给既约 $b_0/d_1$，$d_1\le\lceil Y/L^{A_0}\rceil$，误差 $\le1/(d_1\lceil Y/L^{A_0}\rceil)$。必有 $d_1>L^{A_0}$，否则 $\lambda\in\mathfrak M$。去掉 $\psi$ 后矩阵置换列即为 $(e(\zeta h l))_{|h|\le A',|l|\le B'}$ 与其共轭转置的张量积，范数由几何和及行和界至多
\[
 \ll\sum_{|h|\le 2A'}\min(B',\|h\zeta\|^{-1})
 \ll(A'/d_1+1)(B'+d_1\log(2d_1)).
\]
末步按长度 $\le d_1/2$ 分段，段内距离至少 $1/(2d_1)$。除以 $Y$ 后得 $O_K(L^{\theta-A_0}+Y^{-0.1}\log(2Y))$。

最后删去某 $a_i=b_i$ 的项。按权 $\sqrt{m(a)}$ 作双向 Schur 检验，每个固定 $a,b$ 的精确项有至多 16 个位置，比较项有 $O(Y)$ 个位置、每个 $O(L^{3A_0}/Y)$。指定一位相等的概率 $\ll_K 1/f$，范数损失 $\ll_K L^{3A_0}/f$。

### 4.3　至少一个非空的项

在均值零部分用单点基的正交投影作 Parseval 框架，即投影 $Q_p$ 满足 $\sum_\lambda Q_p|\lambda\rangle\langle\lambda|Q_p=Q_p$。故可在添有 $(E,\lambda_E)$ 的指标空间上界算子范数。具体地，从 $(z',G',E',\lambda')$ 到 $(z,G,E,\lambda)$ 的矩阵元为
\[
 A((z,G),(z',G'))\prod_{i\notin I_0}(b_i+1)^{-1/2}
 \prod_{i\notin S_0}(a_i+1)^{-1/2}.
\]
条件是 $b_i\in E'$ 当且仅当 $i\in I_0$，此时 $\lambda'_{b_i}=[z]_{b_i}$。$E$ 从 $E'$ 删去这些 $b_i$ 并加入 $i\in S_0$ 的 $a_i$，新增标签为 $[z']_{a_i}$，其余保持。该矩阵经框架的分析与合成压回给上述算子，故只须界其范数。

Schur 权取 $\prod_{p\in G\cup E}(p+1)^{-1/2}$。固定输入后，加权绝对列和中每项成为
\[
 |\Psi|(J+1)^{-K}\prod_{i\in I_0}V_i^{-1}
 \prod_{i\notin I_0}[V_i(b_i+1)]^{-1}. \tag{11}
\]
加权行和交换输入输出和 $S_0,I_0$ 即可。$I_0=\varnothing$ 时，删积的选择是平均，$b_i$ 总质量 $\le1$，位置计数如上，精确项和比较项的列和分别 $\ll1$ 和 $\ll L^{3A_0}$。

若 $I_0\ne\varnothing$，固定其余带的 $b_i$，乘积 $T_f$。取 $i_*=\max I_0$，固定 $p_*=b_{i_*}\in E'$，至多 $B$ 种。记 $P=P_{G'}$，$Z=\prod_{i\in I_0\setminus\{i_*\}} b_i$。精确项满足
\[
 j_1=\det(z',z)=P-D'p_*ZT_f\equiv P\not\equiv0\pmod{p_*}.
\]
写 $z=j_1 w_{z'}+h z'$。标签 $[z]_{p_*}=\lambda'_{p_*}$ 或不可能，或固定 $h\equiv h_*\bmod p_*$，其中 $h_*$ 与 $D',Z$ 无关。故
\[
 \left\|D'ZT_f r_{z'}-\frac{P r_{z'}+h_*}{p_*}\right\|\le 16/p_*.
\]
非例外 $T_f$ 时 (8) 至多允许一个 $D'Z$。由于 $D'$ 的素数来自 $G'$，$Z$ 的来自 $E'$ 且二者不交，这唯一确定删积和各个 $b_i$。故 (11) 的精确项列和 $\ll_K B(J+1)^{-K}+B^K f^{-1/4}$，第二项按例外概率和粗计 $B^K$ 种选择。比较项中固定删积和各 $b_i$，由 $D'\mid\det(z',z)$ 及合格性可用上节 $z_*=z'$ 的矩形。$p_*\nmid D'$，指定直线给矩形坐标一次非平凡线性同余，解数 $\ll A'B'/p_*+\max(A',B')$。比较项列和遂 $\ll_K B^K L^{3A_0}(f^{-1}+Y^{-0.1})$。

对精确、比较分别取行列界乘积的平方根。非空项至少一个方向有节省；连同空集项，限制后的算子范数
\[
 \ll_K L^{\theta-A_0}+\sqrt{B(J+1)^{-K}}+
 L^{O_K(1)+3A_0} f^{-1/20}.
\]
按 (10) 下方参数选择即得 (10)。

## 5　指数 $N$ 的子格与根分布

与固定移位的证明不同，在此要容许 $N$ 有很多小素因子。考虑 **全部** 指数 $N$ 的子格 $\mathcal L\subset\mathbb Z^2$，把重合的位置在不同子格中分别列为状态。一个位置 $P$ 需在其所在子格内原始，即它可以扩充成该子格的基。到最后作端点配对时，再把在 $\mathbb Z^2$ 中不原始的位置权设为 0。若 $P$ 在 $\mathbb Z^2$ 中原始，则唯一包含它的指数 $N$ 子格为
\[
 \mathcal L_P=\{Q:N\mid\det(P,Q)\}.
\]
这是因为 $P$ 能补成 $\mathbb Z^2$ 的基，在该基中取第二个坐标的像必须恰为 $N\mathbb Z$。故两个普通原始点在同一格内的条件恰为所需同余。

### 5.1　均匀的矩阵计数

用如下初等引理。$A_1,B_1$ 介于 $N^{\delta/4}$ 与 $N^2$，$A_1\le B_1$，$1\le H\le N$，$S=N^{o(1)}$ 平方自由且 $(S,H)=1$。取 $u_0/A_1,v_0/B_1$ 在 $[1,16]$ 内的任意区间 $I_1,I_2$，$(u_0,v_0)=1$。唯一取
\[
 g_0=\begin{pmatrix}u_0&z_0\\v_0&t_0\end{pmatrix},\quad
 \det g_0=H,\qquad r=z_0/u_0\in[0,1).
\]
令 $r\in I_3\subset[0,1)$，$g_0$ 模 $S$ 指定为任一行列式 $H$ 的矩阵。则数目为
\[
 \frac{A_1B_1 |I_1||I_2||I_3|}{\zeta(2)|{\rm SL}_2(\mathbb Z/S)|}
 +O\left(A_1B_1 N^{o(1)}A_1^{-1/2}\right). \tag{12}
\]
若 $B_1<A_1$，改取 $r=t_0/v_0\in[0,1)$，误差用较小尺度。交换行并改变第二列符号可得此式，端点 $r=0$ 单独对应 $0$，其余对应 $1-r$（换基把第二列加第一列，剩余类随之改变）。区间可含单点。

**证明。** 固定 $u_0=u\equiv x\bmod S$，另三项 $v_0,z_0,t_0$ 的指定类记为 $y,z,t$，有 $xt-yz\equiv H\bmod S$。写 $v_0=y+Sw,z_0=z+Sn$，须有
\[
 (y+Sw,u)=1,\qquad
 (y+Sw)n\equiv (ut-H-yz)/S-zw\pmod u.
\]
$w\bmod u$ 合格时唯一确定 $n\bmod u$。记在该图上的完整和为 $K(a,b)=\sum e((aw+bn)/u)$，$S_0=(S,u), S_1=S/S_0$。则
\[
 K(0,0)=\varphi(u)S_0/\varphi(S_0),\qquad
 |K(a,b)|\le N^{o(1)}\sqrt{u\,(H,u)\,(a,b,u)}. \tag{13}
\]
事实上 $W=y+Sw$ 跑遍模 $uS_0$ 下 $W\equiv y\bmod S_0$ 的单位，因为 $p\mid S_0$ 时 $p\nmid y$。相应 $Sn+z\equiv(ut-H)\bar W\bmod uS_0$。相位变为
\[
 e\left(\frac{\overline{S_1}}{uS_0}
 \{a(W-y)+b((ut-H)\bar W-z)\}\right).
\]
将 $W\equiv y\bmod S_0$ 用加性特征展开，第一系数至多改变一个 $u$ 的倍数，故与第二系数及模数的公因子至多 $S_0(a,bH,u)$。使用前引 Lemma 3.8 的 Weil 界即得 (13)。

对 $w,n$ 两个区间作有限 Fourier 展开。按最小绝对剩余表示，归一化系数在非零频率 $\ll 1/|a|,1/|b|$，零频率分别 $\ll 1+B_1/u,1$。除 $(0,0)$ 外，加权 $(a,b,u)^{1/2}$ 的系数绝对和 $\ll (1+B_1/u)N^{o(1)}$，由 $\sum_{d\mid(a,b,u)}\sqrt d$ 展开即得，包括恰有一个零频率的项。故总误差
\[
 \ll N^{o(1)}\sum_{u\asymp A_1}\sqrt{u(H,u)}(1+B_1/u)
 \ll N^{o(1)} A_1^{1/2}B_1 ,
\]
最后用了 $\sum_{u\asymp A_1}\sqrt{(H,u)}\ll A_1\tau(H)$。零频率取整误差 $O((A_1+B_1)N^{o(1)})$，主项为
\[
 \frac{B_1 |I_2||I_3|}{S^2}
 \sum_{u/A_1\in I_1,\ u\equiv x(S)}
 \frac{\varphi(u)}u\frac{S_0}{\varphi(S_0)}.
\]
展开为 $\sum_{d\mid u,(d,S)=1}\mu(d)/d$，主密度 $S^{-1}\zeta(2)^{-1}\prod_{p\mid S}(1-p^{-2})^{-1}$，误差 $O(\log(2A_1))$。由 $|{\rm SL}_2(\mathbb Z/S)|=S^3\prod_{p\mid S}(1-p^{-2})$ 得 (12)。

### 5.2　根的参数化

写 $A_2=D_0YM,\ B_2=T$，本节的位置在
\[
 \mathcal W=[A_2,16A_2]\times[B_2,2B_2].
\]
固定根 $P=(u,v)$ 相对于 $\mathcal L$ 原始，令 $c_0=(u,v)$，$P=c_0 P_0$。补成格基行列式为 $N$，所以 $c_0\mid N$。取上节 $g_0=(P_0,W_0)$，$H=N/c_0$，尺度为 $A_2/c_0,B_2/c_0$，第二列以较小坐标约化。包含该根且根在其中原始的所有可能子格，恰有 $c_0$ 个，分别有基
\[
 g=(P,W)=(c_0P_0,W_0+iP_0),\qquad 0\le i<c_0.
\]
确因一切补列相差 $P_0$ 的倍数，而同格相差 $P$ 的倍数。给定 $c_0$ 的根及所在子格的总对数 $\ll A_2B_2/c_0$，此粗界也适用于 $c_0$ 大至坐标尺度。

写 $\sigma=u/A_2,\ \upsilon=v/B_2,\ r$ 如 (12)。设 $\rho=W_1/u,\ \rho'=W_2/v$。有
\[
 \rho=\frac{r+i}{c_0}-1_{B_2<A_2}\frac N{uv},\qquad
 \rho'=\rho+\frac N{uv}. \tag{14}
\]
此式将 $N$ 的大小保留在实坐标中。定义 $\mathcal Z$ 为所有原始 $z$ 使 $gz\in\mathcal W$，其中
\[
 gz=(u(z_1+\rho z_2),\ v(z_1+\rho' z_2)).
\]
这些向量满足第 4 节的条件，且 $|z|\ll D_0Y$，因为 $Nz_2=\det(P,gz)$，$A_2B_2/N=D_0YX/N\le D_0Y$，$N/(uv)\ll L^{B_0}/(D_0Y)=o(1)$。每固定 $z_2$ 仅 $O(1)$ 个 $z_1$，所以每个非空格内位置总数 $\ll D_0Y$。合格性定义的 $r_z$ 就是格内以 $gz$ 为首列的补列第一坐标与 $(gz)_1$ 的比模 1。对 $p$ 为带素数，
\[
 p\mid(gz)_1 \quad\Longleftrightarrow\quad
 [z]_p=\ker (u,W_1)\bmod p .
\]
当 $g_0$ 在 (12) 的行列式类中均匀时，因 $c_0$ 与 $S$ 互素，$g$ 在行列式 $N$ 的类中均匀，故上述直线在各个 $p\mid S$ 上独立均匀。这里没有假设 $N$ 无小素因子。

## 6　把有限矩转到算术矩

格内状态为 $(P,G)$，$P$ 对该格原始、$P\in\mathcal W$，并要求 $P_G\mid P_1$。不同格之间无边。核 $K_{\rm ar}$ 按 (9) 及其下方的归一化定义，$t'=\det(P,Q)/(ND')$ 必须为整数，暂不要求合格。加上两端合格得到 $A_{\rm ar}$。以下两个估计中的求和、迹均含全部格
\[
 C_*^2\operatorname{tr}((A_{\rm ar} A_{\rm ar}^*)^R)
 \ll A_2 B_2\{L^{-2RE_*}\tau(N)_{\rm harm}+N^{-\epsilon_0}\}, \tag{15}
\]
\[
 C_*^2\sum_{s,t}|(K_{\rm ar}-A_{\rm ar})(s,t)|
 \ll A_2 B_2\{(1+L^{3A_0})f^{-1/3}\tau(N)_{\rm harm}+N^{-\epsilon_0}\}, \tag{16}
\]
其中 $\tau(N)_{\rm harm}=\sum_{c_0\mid N}c_0^{-1}\le1+L$，$\epsilon_0>0$ 仅需依赖 $\delta$，$s,t$ 此处指状态。

**转移细节。** 展开 (15) 为从 $(e_1,G)$ 出发回到原状态的 $2R$ 步路径，取其格内 $z$ 坐标。一个路径记录各 $z$、各列表，因子是各步 (9) 与列表归一化的乘积（伴随步取相应共轭转置）。因行列式已除以 $N$，在固定路径上这些权与实根坐标及 $g_0$ 的剩余类无关。剩下的是各点属于 $\mathcal W$ 且合格的实条件，以及每个用到的 $p$ 的直线条件。后者若不一致则贡献零；若一致则在均匀行列式类下概率恰为 $\prod_{p\mid S}(p+1)^{-1}$，$S$ 为全路径列表素数的无重复乘积。

所用路径、边界测试数量以及绝对路径权和（含 $C_*^2$）均为 $N^{o(1)}$。确实每步位置选择至多 $O((D_0Y)^2)$，每列表至多 $\exp(O_K((J+1)L^\theta))$ 种，单步权至多 $L^{O_K(1)+3A_0}$，测试 (8) 包括所有枚举也只增加每状态 $\exp(O_K((J+1)L^\theta))$ 的计数。故总对数
\[
 \ll_K R(J+1)L^\theta+ R(J+1)\log L
 =O_K(L^{2\theta+3\kappa}+L^{\theta+3\kappa}\log L)=o(L).
\]
$S$ 也至多 $N^{o(1)}$。此处若把 $\theta$ 提到 $1/2$ 以上便不能再使用这一步。

取 $\sigma_0=\delta/100$，$c_0>N^{\sigma_0/3}$ 的根由粗计和 $\tau(N)=N^{o(1)}$ 贡献 $\ll A_2 B_2 N^{-\sigma_0/3+o(1)}$。其余逐 $c_0,i$ 用 (12)，两尺度均 $\ge N^{\delta/4}$。为说明可对实条件应用 (12)，把 $(\sigma,\upsilon,r)$ 盒分成边长约 $N^{-\sigma_0}$ 的小盒。坐标条件的边界是 $\sigma(z_1+\rho z_2)=1,16$ 和 $\upsilon(z_1+\rho'z_2)=1,2$。$z_2\ne0$ 时对 $r$ 的导数绝对值 $\gg1/c_0$，其余一阶导数 $\ll N^{o(1)}$；$z_2=0$ 时边界是坐标平面。合格测试只在 $1/16\le\tau_0(z)\le16$ 内有用，另加这两条边界。可取 $|w_z|\ll 1+|z|$，则 $\tau_0(w_z)/\tau_0(z)$ 对 $\rho$ 的导数为 $1/\tau_0(z)^2$。每条测试的跳变在 $\rho$ 的 $N^{o(1)}$ 个值上，因为所有整数乘数、测试数及函数值范围均 $\ll N^{o(1)}$，概率阈值也只在各组成测试跳变时改变。由 (14) 这些边界所碰小盒的总体积 $\ll c_0N^{-\sigma_0+o(1)}$。例如固定前两坐标的小方格，边界在第三坐标占长度 $O(c_0N^{-\sigma_0+o(1)})$ 即得，坐标平面则直接计数。

故对路径可用 (12) 的体积主项，边界盒也用 (12) 控制。$O(N^{3\sigma_0})$ 个盒及 $S^{O(1)}$ 个矩阵类的总相对尺度误差 $\ll N^{3\sigma_0-\delta/8+o(1)}+c_0N^{-\sigma_0+o(1)}$，这里以 $A_2B_2/c_0^2$ 为尺度。所有误差加总均允许某个 $\epsilon_0>0$。主项为逐 $c_0,i$ 的实盒积分乘 $A_2B_2/(c_0^2\zeta(2))$，被积函数恰为 (10) 左边，因而得到 (15)。

对 (16) 只展开一步，先取不合格端为根，反向相同。给定根列表及其删积，另一端新素数各自给概率 $1/(p+1)$，与列表因子合并后总质量 $\le1$；删积平均因子为 $(J+1)^{-K}$。根的 $C_*^2\prod_{p\in G}(p+1)^{-1}$ 对 $G$ 求和 $\le1$。固定 $D',a,b$ 后另一点精确部分至多 16 个，比较部分 $O(Y)$ 个，故位置总权 $\ll1+L^{3A_0}$。根不合格的指标需对 (14) 的 $\rho$ 积分，固定 $\sigma,\upsilon$ 后把 $0\le i<c_0$ 的平均与 $r\in[0,1)$ 的积分合并，模 1 恰好均匀。因此可用第 4 节的 $O_K(f^{-1/3})$，得到 (16)。

## 7　端点配对和参数闭合

先将 (5) 的差项内 $\alpha_m$ 改为 $\alpha_m 1_{\tau(m)\le L^{C-1}}$，记为 $\alpha_m^{\rm cut}$。这里只改差项，比较项第 3.1 节仍用全系数。对任意固定整数 $p_0$，截断产生的总误差
\[
 \ll_{p_0} NY L^{3A_0+C(p_0)-p_0(C-1)}, \tag{17}
\]
其中 $C(p_0)$ 与 $A_0,C,K$ 无关。确因 $\tau(m)>L^{C-1}$ 可用 $\tau(m\ell)^{p_0}L^{-p_0(C-1)}$ 控制，比较部分逐 $a,b$ 用第 3 节的有限对应数及固定次矩，精确部分用 (3) 和 Cauchy。这一误差的参数顺序见下。

令状态端点权
\[
 F(P,G)=\overline{\xi(P_G)}\ \alpha^{\rm cut}_{P_1/P_G}\ \overline{\beta_{P_2}}
 \,1_{P\ {\rm 在}\ \mathbb Z^2\ {\rm 原始}},
\]
其中 $\xi(P_G)$ 用同一批素数相位延拓。显然 $\|F\|_\infty\le L^C$。用 $C_*^2$ 倍的计数测度，平方范数
\[
 \|F\|_*^2\ll L^{2C}A_2B_2 ,
\]
因为每个普通原始点只在一个格内，且 $C_*^2\sum_G1/P_G\le 1$。每格内至多 $O(D_0Y)$ 个位置，每个位置至多 $L^{O_K(J)}$ 个列表，由 $P_1$ 的素因子个数 $O(L)$ 即可。于是最大状态数 $H_{\max}$ 满足 $\log H_{\max}=o(R)$。

对各格用 $\|A_{\rm ar}\|^{2R}\le\operatorname{tr}((A_{\rm ar} A_{\rm ar}^*)^R)$（格内），求和时用 Hölder，得到
\[
 \left|C_*^2\sum_{s,t}F(s)\overline{F(t)}A_{\rm ar}(s,t)\right|
 \le \|F\|_*^{2-1/R}
 \left(H_{\max} L^{2C} C_*^2
   \operatorname{tr}((A_{\rm ar} A_{\rm ar}^*)^R)\right)^{1/(2R)}
 \ll A_2B_2 L^{2C-E_*}.
\]
这里 $R\log L=o(L)$，故 (15) 的幂次误差无碍。由 (16) 可换回 $K_{\rm ar}$，额外误差 $\ll A_2B_2 L^{2C+3A_0+2} f^{-1/3}$（缩小幂次误差后吸收）。

将此配对除以 $D_0$，再对 $D_0$ 的所有可能二进段求和。为验证所得正是 (5) 的差项，注意
\[
 P=(D'bm,s),\quad Q=(D'ar,\ell),\qquad
 \det(P,Q)=D'(bm\ell-ars).
\]
十六倍位置盒足以覆盖这些端点，且 (9) 的 $\psi$ 恒为 1。$F(P,G)\overline{F(Q,G')}$ 正给出 $\xi(a)\overline{\xi(b)}\alpha_m^{\rm cut}\overline{\alpha_r^{\rm cut}}\beta_\ell\overline{\beta_s}$。若 $t'=(bm\ell-ars)/N\ne0$，则 $|t'|\le16Y$。$s,\ell$ 为大于所有带素数及 $40Y$ 的素数且不整除 $N$，故 $P,Q$ 都在 $\mathbb Z^2$ 内原始。否则其公因子须整除 $D'Nt'$，矛盾。于是该对在同一个格中恰计一次。$t'=0$ 只会在比较核出现，因 $a,b$ 互素且大于 1。此时 $m\ell=az,rs=bz,\ z\ll N/Y$，利用 $\tau(az)\le 2^K\tau(z)$ 和固定次矩，每 $a,b$ 对应的未乘核权和 $\ll_K (N/Y)L^{O(1)}$，乘核再加总 $\ll_K NL^{3A_0+O(1)}$，可忽略。

还需核算公共列表的重数。归一化系数
\[
 C_*^2\prod_i[V_i(J+1)]^{-1}=\prod_i J!\,V_i^{-(J+2)} .
\]
除以 $D_0$ 后 (9) 的系数变成 $1/D'$，故每带的 $J!$ 正将公共列表换成有序抽样。给定 $a,b$，结果是 $\prod_i V_i^{-2}$ 乘以从每带按概率 $1/(pV_i)$ 独立有放回抽 $J$ 次、无重复且不抽到 $a_i,b_i$ 的概率。该概率差 1 至多 $O_K((J+1)^2/f)$。由第 3 节绝对界，恢复为 1 的代价仍可忽略。常数 $\prod_i V_i^{-2}\asymp_K 1$ 可除去。

$D_0$ 有 $O_K(L)$ 个尺度，故 (5) 的差项 $\ll_K NY L^{2C+1-E_*}$ 加上 (17) 及可忽略项。可取 $p_0=30$，先取 $C$ 充分大（依赖 $D,C(30)$），再取 $E_*=2C+D+5,\ A_0=E_*+4$，最后按 (10) 选 $K$。此时 $3A_0+C(30)-30(C-1)<-D$，没有截断损失的循环。结合第 3.1 节，得到 $\mathcal Q\ll NY L^{-D}$，证毕 (2) 与命题 A。

## 8　单块的未标记部分

证明命题 B 只需估计 $W(k)<K$。取绝对值，丢弃对 $d$ 的区间、移动截断及互素限制，但仍要求 $d\ell=N-qk>0$。和第 2 节一样去掉 $\ell$ 真素数幂及 $\ell\mid N$。对每个余下素数 $\ell\sim T$，放宽为
\[
 q\sim Q,\quad k\le N/Q,\quad qk\equiv N\bmod\ell .
\]
若 $W(k)<K$，则可选至多 $K-1$ 个例外带，使 $k$ 不含其他带中任何素因子。这样的选择数 $O_K((\log L)^K)$。固定选择，令 $\mathcal P$ 为禁用素数的并集。对平方自由 $D'$ 由这些素数相乘且 $D'=N^{o(1)}$，有
\[
 \#\{q\sim Q,\ k\le N/Q,\ D'\mid k,\ qk\equiv N\bmod\ell\}
 =\frac{N(\ell-1)}{D'\ell^2}
 +O\left(\frac Q\ell+\frac N{QD'\ell}+\sqrt\ell\,L^2\right). \tag{18}
\]
确因 $k=D'v$，余类 $v\equiv N\overline{D'q}\bmod\ell$，两区间 Fourier 展开。两零频率给主项及取整误差，一零频率的完整和绝对值为 1（其几何和系数在非零频率合计 $O(L)$，所以若用直接展开可在前两误差另加 $L$）。更精确地，零频率的一侧先对另一侧的单位类计数，偏差至多常数，得到所写误差。两非零频率用完整 Kloosterman 和的 Weil 界。

用 Bonferroni 取偶数阶 $2r\asymp C_1\log L$ 截断容斥，$C_1$ 充分大。所用全部 $D'$ 及其个数均为 $\exp(O(C_1 L^\theta\log L))=N^{o(1)}$。将 (18) 乘 $\log\ell$ 再对 $\ell$ 求和，总误差
\[
 \ll N^{o(1)}(Q+N/Q+T^{3/2})\ll N^{1-\delta+o(1)}.
\]
主项的截断乘子至多
\[
 \prod_{p\in\mathcal P}(1-1/p)+
 \frac{(\sum_{p\in\mathcal P}1/p)^{2r+1}}{(2r+1)!}
 \ll L^{-\gamma+o(1)},
\]
因为禁用带的个数为 $(\theta-\kappa)\log L/\log(8c)+O_K(1)$，素数倒数和为 $(\gamma+o(1))\log L$，余项可令小于 $L^{-2}$。最后用 $\sum_{\ell\sim T,\ \ell\ {\rm 素数}}(\log\ell)/\ell\ll1$，即得 $N L^{-1/2+\eta}$。这一步未利用未标记项本身的正负抵消。

## 9　建议非作者核验的关键点

1. (6) 的例外特征计数只在两边的标记素数各带固定一个时成立，不能将 $b$ 换成任意稠密整数。
2. (10) 用的是各列表分别开始的对角矩。算术转移时先把所有格列入，最后端点才取普通原始点。若从一开始只允许普通原始点，(14) 的实坐标计数还带模 $N$ 的可见性限制。
3. (12) 对模数 $u$ 与 $S$ 有公因子的部分需用 $S_0$，并保留 $K(0,0)$ 的修正。将 $H$ 当固定而将其大小吸入隐常数是不允许的。
4. (17) 的截断只在差项进行，比较项中的 GRH 估计始终针对全 $\alpha$。原始向量的论证用了素数 $\ell,s$，不能直接将本稿 (2) 的 $\beta$ 改为一般模数权。

### 9.1　可选增强，任意标记权

原稿 (2) 及 F1_mirror.md 的 (M3) 其实允许任意 $|\xi(a)|\le1$，不要求 $\xi$ 为素数相位的乘积。为此在 (9) 的边权上乘 $\xi(a)\overline{\xi(b)}$，同时从 §7 的端点权中删去 $\overline{\xi(P_G)}$，双部矩同理。§4.2 固定有序公共列表后，$a,b$ 各自仅由一端决定，故这两个因子成为范数至多 1 的左右对角乘子。其余 Schur 估计只用绝对值。§6 固定路径后相位仍与实根及剩余类无关，伴随步用相应共轭。§3.1 的高矩只用 $|c_b|\le1$。所以各个上界不变。此增强只容许依赖 $a$ 的权，若权同时任意依赖 $a,h$，Cauchy 后不能按上述方式吸收。
