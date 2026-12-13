# HLF2 第四轮第 7–8 节独立核验

**判定：四式在原量词下均成立。** 取题准 Dirichlet GRH。最容易误用的地方是把 (P6) 从指定的 Type II 块移到完整 $\Lambda(n)$ 的素数 $k$ 分片。这个推论是错的，原四式没有作此推论。

| 式 | 结论 | 核验边界 |
|---|---|---|
| (P6) | 成立 | 每个固定 $j\ge1$，$\Omega(k)=j$，一、二阶均保留逐模最大端点 |
| (R3′) | 成立 | 素模 $\ell\in[.774H,.776H]$，$\ell\nmid b$，$A=H^{o(1)}$，单位类及子区间一致 |
| (R2′) | 成立 | 每个充分大偶数，$j=1,2$ 分别成立。先合并源侧，再取绝对值，远指 $k$ 差超过 $H/L^8$ |
| (R4′) | 成立 | $y=N-1$ 的行差与真实质量汇总比。仅证明这两种 $j$ 内的源侧抵消 |

记 $L=\log N,\ H=\sqrt N,\ I=[.75H,.8H],\ J=[.45H,7H/12]$，$q\in\mathcal Q$ 即 $q\in I$ 平方自由且 $(q,N)=1$。取
\[
 C_y(m)=1_{1\le N-m\le y,\ (m,N)=1}
 \sum_{d\ell=N-m,\ d,\ell\in I}\mu(d)\Lambda(\ell),\quad
 B_{q,j}(y)=\sum_{k\in J,\ (k,qN)=1,\ \Omega(k)=j}\mu(k) C_y(qk).
\]
这里 $|C_y|\le L$。$d,\ell,q\in I$ 强制 $k\in J$，$q$ 的外部 $\mu(q)$ 在行绝对值中消失。以下 $O_*(X)$ 表示对任意预指定 $A_0$ 为 $O_{A_0}(XL^{-A_0})$。

## 1. (R3′) 的真实能量和指数

据 F2_R4_parity.md §4.1，能量由稿内直接证明。令 $\mathcal M\subset[M,2M]$ 取整数，$1\le M\ll\sqrt H$，$\ell$ 取上述素数。记 $r(z)$ 为 $\bar x+\bar y=z\bmod\ell$ 的有序对数，则
\[
 E_\ell(\mathcal M)=\sum_{z\bmod\ell}r(z)^2
 =\ell^{-1}\sum_{w\bmod\ell}\left|\sum_{m\in\mathcal M}e(w\bar m/\ell)\right|^4 .
\]
若代入模长 $\le H^{o(1)}$ 的复权，展开四次矩并取模只多 $H^{o(1)}$。$4M<\ell$ 使 $r(0)=0$。固定非零 $z$，取 $B=\lfloor\sqrt{\ell/M}\rfloor$。抽屉给 $1\le v\le B,\ u\equiv v/z\bmod\ell,\ 0<|u|\ll\ell/B$。于是
\[
 vxy-u(x+y)=h\ell,\quad |h|\ll BM^2/\ell+M/B\ll M^{3/2}/\sqrt\ell\ll\sqrt M,
 \qquad (vx-u)(vy-u)=u^2+hv\ell .
\]
右侧是多项式大小的非零整数，模 $\ell$ 为 $u^2$。每个 $h$ 至多 $2\tau(|u^2+hv\ell|)=H^{o(1)}$ 对。因此 $E\le\max r(z)\sum r(z)\ll M^{5/2}H^{o(1)}$。只用短变量在原点附近的倍段。没有对任意平移作同一断言。

Vaughan 取 $U=H^{1/5}$。在 $K_0=[.514H,.516H]$ 的子区间上逐项核算如下。

* $\mu_{\le U}*\log$ 固定一个乘子，费用 $H^{.2+.5+o(1)}$。
* $-\mu_{\le U}*1*\Lambda_{\le U}$ 固定两个，费用 $H^{.4+.5+o(1)}$。这两项剩下的进程步长 $A$ 模 $\ell$ 可逆，乘子不合单位类时无项。完成后的逆元系数非零，区间 Fourier 一范数与分部求和只损对数。所用完整和界见 [Maynard III，Lemma 10.4](https://arxiv.org/pdf/2006.08250#page=25)。
* $\Lambda_{\le U}$ 无支撑。
* $\mu_{>U}*(1*\Lambda_{>U})$ 的两因子均 $>U$。写短长尺度为 $M\le D,\ MD\asymp H$，$M\ge H^{.2}/2$。先拆模 $A$ 的单位类配对，费用至多 $\varphi(A)$。半整数 Perron 分离乘积端点，截高 $H^{20}$，整数乘积到端点至少 $1/2$，积分费用 $O(L)$。各 $n<\ell$，$b\bar n$ 互异。Hölder 和正交给
\[
 |S|^4\ll H^{o(1)}D^3\ell M^{5/2},\qquad
 |S|\ll H^{1+o(1)}M^{-1/8}\ll H^{.975+o(1)}.
\]
四次方相对费用为 $\ell/(DM^{3/2})\asymp M^{-1/2}$。去高次素数幂费 $H^{1/2+o(1)}$，再分部求和去对数，足得 $.99$。对 $k=ab$ 的指定双素数子集直接用末项的双线性估计，$M\ge H^{.1}/2$，得 $.9875+o(1)<.991$。求遍辅助频率是四次矩正交，结果一致于固定 $b$。无 $N$、平移、目标剩余类的平均。

## 2. (P6) 的有符号部分

这里核验主稿 F2_R4.md §§3.1–3.4、4，使用 F2_R2.md §§2.1、3–7、F2_balance.md §2 和 F2_switch.md §8.4。不能直接把已核过的命题 A 截成素数支撑。

### 2.1 保留最大端点

取主稿的标记带 $\mathcal P_i=(e^{w_i},e^{Cw_i}]\cap\{p\text{ 素},p\nmid N\}$，$w_1=L^\kappa,\ w_{i+1}=8Cw_i,\ Cw_i\le L^\theta$，$2\theta+3\kappa<1$。$\nu$ 数命中带。取 $\theta<\xi<1,\ Z=\exp(L^\xi)$，写 $k=by'$，$b$ 是全部 $\le Z$ 素因子的乘积，计重数。$b>N^{.01}$ 用 Rankin 参数 $1/\log Z$，在 $m=qk$ 上的计数
$\ll NL^{O(1)}\exp(-.01L^{1-\xi})$。补入 $(q,y')>1$ 只多 $p^2\mid m,\ p>Z$ 的 $O(N/Z)$ 个整数。固定除数矩及 Cauchy 吸收重数。$(q,b)=1$ 精确保留。

各 $q$ 独立选 $y_q$ 和对偶相位，$qby'\ge N-\lfloor y_q\rfloor$ 以及 $by'\in J$ 用半整数 Perron 分离。按 $\Omega(y')=j'$ 分组，令 $x=qb$。对偶相位、端点、$\mu(b)$、$\Omega(b)=j-j'$ 和 $(q,b)=1$ 进 $x$ 权，至多 $\tau(x)$ 倍常数。$y'$ 权是实际的 $\mu(y')1_{\Omega(y')=j',\ P^-(y')>Z}$ 乘复幂，尺度 $\gg H/N^{.01}$。特别 $j=1$ 时在非尾部分就是 $b=1$ 和负的素数指示。这里需要 (P2) 接受任意有界粗糙支撑权，未对该指示作光滑替换。

### 2.2 (P2) 的余项与周期项

* $x\asymp V,\ y'\asymp S,\ VS\asymp N$。截掉超出 $L^{C_1}$ 的权只需固定次除数矩。在每个细格的 $(x,N)=1$ 子集，投影到模数 $r\le R=L^{B_1}$ 周期函数张成的空间。分开整除 $N$ 的素数与其余素数，前者用本原乘法角色，后者用既约加性角色。不同基在整周期按单位密度归一后正交。每项 Gram 误差 $O(R^2\tau(N))$，格长 $\asymp VL^{-D_0}$，基数 $L^{O(B_1)}$，归一化绝对行和误差 $\le N^{-1/2+o(1)}$。投影的周期展开只损固定对数，正交余项在每一格、每个小模类上和为零。
* 对余项，在 $d$ 最先命中的 $K$ 带各抽一个素数成 $a\sim Y$，$d=ab'$，选择重数由 $\rho_T(b')$ 消掉，$\mu(d)=(-1)^K\mu(b')$。补回共同素因子只涉及 $p^2\mid d\ell,\ p>f=e^{L^\kappa}$。在 $b'\ell$ 上 Cauchy，第一因子平方 $\ll(N/Y)L^5$。第二因子的互素标记对给 $a'xy'-ax'y''=N(a'-a)$。比较核按 $m=(x,r)$ 在模 $Nr/m$ 的单位群展开。非小导子角色对一个标记素数用 GRH，得 $YL^{O(1)}f^{-1/2}$。这是因为提升到 $Nr$ 后乘模 $r$ 的角色若为主，原导子必除 $(r,Nr/m)=r/m$。小导子角色用每格的精确零和，冻结 $|t|\le L^{2B_1+10}$ 的复幂损失 $\ll L^{2B_1+10-D_0}\sqrt V\|\alpha^\perp\|_2$。大频率由光滑变换衰减和乘积 Parseval 处理。先前的高 Perron 频率只落在抽取的两个因子上。
* 差核交叉点为 $(Da'x,y'')$ 和 $(Dax',y')$。行列式商非零时，公共素因子若存在就大于 $Z$ 且整除绝对值至多 $4Y$ 的商，不可能。零商只需比较核，$xy'=at,\ x'y''=a't$，$t\ll VS/Y$，总费 $O(VS L^{O(1)})$。这解释了为何只需第二坐标粗糙。复核 (R7)–(R13) 时，列表长度参数 $J_0=\lfloor L^\kappa\rfloor$、矩阶 $R_0=\lceil L^{\theta+2\kappa}\rceil$ 使闭路选择费 $\exp(O_K(L^{2\theta+3\kappa}))=N^{o(1)}$。空正交补块由小弧外矩阵界得 $O(L^{\theta-B_1}+Y^{-.1}\log(2Y))$，非空块的 Schur 节省来自 $\sqrt{KR_0/(J_0+1)^K}$，另有超对数尾。给定 $E$ 取 $B_1>E+2,\ \kappa K>2E+3$ 足够。根计数针对固定 $N$，当 $V>S$，F2_balance.md §2.3 的换向误差相对 $WX$ 为 $O(N^{-.019})$，$O(N^{.012})$ 盒仍留幂省。格向量平方和含 $C_0^2$ 归一后 $\ll WVS L^{4C_1}$，由投影二范数控制。新点态损失在 $1/(2R_0)$ 次根内或乘 $f^{-1/3}$。可先选 $E$ 再选 $B_1,K,D_0$，无参数循环。
* 对周期项，固定小模类后交换为 $s=y'$，$(s,Nr)=1$，减去中心 $1_{(d\ell,s)=1}/\varphi(s)$。中心按禁带容斥，长于 $N^{.005}$ 的光滑除数尾由 Rankin 给任意对数省。短项提出 $b\mid d$，余类提出公因子后用 GRH 的 $\mu$ 特征和界，中心总量 $\ll N^{.005+\epsilon}H^{3/2}$ 加超对数尾。这里用到真正的 $\mu$。倒数界已核对 [He–Huang，Lemma 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740#page=4)，GRH 取 $\delta=0$。非主素数和的纯对数损失见 F2_R2.md (R3) 的对数导数移线。
* 去中心后取最小标记素数 $p$，$d=mp,\ w=p\ell$，$p\sim Y_1,\ M_1\asymp H/Y_1,\ W_1\asymp HY_1$。$\ell$ 取素数后 $w$ 平方自由，表示唯一。Perron 分开区间和先后限制。对 $\chi\bmod s$ 非主，乘模 $r$ 角色仍非主，$\ell$ 和 $\ll\sqrt H L^{O(1)}$，$p$ 由 $2Y_1<s$ 作正交，故 (S14) 均方 $\ll W_1 L^{O(1)}$。相对 Cauchy 后基准 $M_1W_1^2/S$，Poisson 零频与重合项均 $\ll (S/W_1)L^{O(1)}$，这里必须保留纯对数损失，$S/W_1\ll 1/Y_1$。重合项全频按 $s\mid N-mw$ 及固定除数矩求和，$mw=N$ 单列 $O(SN^{o(1)})$。
* 差商非零频沿 F2_switch.md §8.4。$w_1=l x_1,w_2=l x_2,\ x_1-x_2=rs$（此处 $r$ 是差商），$l\ll W_1/S$。平方自由保证 $(x_2,lx_1)=1$。分 $s\bmod l$ 后余下主要逆分数相位为 $hNr\bar x_2/(lx_1)$。核对 [Bettin–Chandee，Theorem 1 (1.2)](https://arxiv.org/pdf/1502.00769#page=2)，第三变量固定 1 时两项指数为 $2(7/20)+1/4=19/20$ 和 $2(3/8)+1/8=7/8$。$|h|\le N^\eta S/M_1$ 使附加比值 $\ll N^\eta$。计入 Fourier 分离、类数、频数及 $\sum_{l,r}1\ll (W_1/S)L$，三种非零频相对代价
\[
 \ll N^{10\eta+o(1)}
 \left((1+\sqrt{S/W_1})W_1^{19/20}/M_1+1/M_1\right).
\]
$\eta=.0001$ 时最大指数 $-.025+.001+o(1)<0$。还原 Cauchy 即得任意目标对数省。由此主稿 (P4) 成立，含各模独立端点。

### 2.3 模型稿交叉检查

F2_R4_model.md 中的 (P6) 是非主特征和，主报告的 (P6) 一阶对应模型稿 (P2)。模型稿固定光滑部 $s$，用 Ramanujan 和匹配 $1_{u\mid q}$，粗糙部分以细格实际占比匹配主特征。非主特征提取最大素因子，固定余积 $w$ 后有真实素数区间，故费用
$\ll L^{D+5}\sum_{w\le 2X_2/Z}\sqrt{X_2/w}\ll X_2L^{D+5}/\sqrt Z$。比较核须保留 $A_\chi C_\chi-A_\chi^0 C_\chi^0$。短除数化后 $se\mid k$，交换为 $(q,k,\ell t,d/t)$，用 $\mu(d)=-\mu(d\ell)$，$d=\ell$ 单列。核对 F2_same.md (D1) 的适用条件，$RN^\lambda,N^{3\lambda}<N^{10^{-8}}$，$2\lambda<1/2000000$。此处只核对 (D1) 接口，未重审其整套谱证明。上面主稿证明不需要 (D1)。模型稿 §6 固定 $\ell$ 后合计 $q$ 的上筛只给一阶总量，逐模二阶用下节主稿 (P5)。

## 3. (P5) 的筛与 (P6) 的两阶

固定 $q\in\mathcal Q$。高次素数幂 $\ell$ 只给 $H^{1/2+o(1)}$，因每个 $\ell$ 至多一个 $d$。取 $Z_1=\exp(L/(\log L)^3)$。固定 $k$ 的小素因子部分 $b_1$，$\Omega(b_1)\le j$，$(b_1,qN)=1$。枚举 $d$ 可命中的至多 $K-1$ 带。略去 $p\mid 2b_1qN$，在其余素数上禁 $d$ 的未允许带、$\ell$ 和 $k$ 的 $\le Z_1$ 素因子。将 $\ell$ 素数权上界为 $L$，并放松额外互素条件。

指定 $a\mid d,c\mid\ell,b_1t\mid k$。若 $(ac,b_1t)>1$ 无解，否则对 $d/a,\ell/c$ 作模 $Q'=qb_1t$ 的双区间完成，右端 $N\overline{ac}$ 为单位。允许 $(a,c)>1$。由 F2_balance.md (C6) 或直接完成得
\[
 \frac{|I|_{\mathbb R}^2\varphi(Q')}{ac(Q')^2}
 +O\left(N^{o(1)}\left(\sqrt{Q'}+\frac H{aQ'}+\frac H{cQ'}\right)\right).
\]
双非零频用 Weil 界，单零频用 Ramanujan 和。故 $p\mid d,\ell,k$ 的三个局部概率为 $1/p,1/p,(p-1)/p^2$。前二交集 $1/p^2$，第三个与前二各自互斥。三个都禁的幸存率为 $(1-1/p)(1-2/p)$。

按每个素数的坏事件之并作偶阶 Bonferroni **上界**。取偶数 $r=100\log L+O(1)$。主项独立模型的坏事件概率和 $\le 3\log L+O(1)$，截断误差至多 $(3\log L+O(1))^{r+1}/(r+1)!\ll L^{-100}$。筛素数积 $\le Z_1^r=N^{O(1/(\log L)^2)}$，即使同时计 $a,c$ 的重叠，$actb_1\le Z_1^{2r+j}=N^{o(1)}$。展开数、$b_1$ 数和标签数合计 $N^{o(1)}$，故每模总余项 $H^{1/2+o(1)}$。用的是整数双区间计数，无需在模 $Q'$ 上假设 BV 或素数均分布。

$O_K((1+\log L)^K)$ 个标签、$\sum_{b_1}1/b_1\ll_j(1+\log L)^j$ 及略去的坏素数只损 $L^{o(1)}$。标记调和质量为 $(\gamma+o(1))\log L$，$\gamma=(\theta-\kappa)\log C/\log(8C)$。三个筛合计省 $L^{-2-\gamma+o(1)}$，付 $L$ 后每模绝对余部 $\ll H L^{-1-\gamma+o(1)}$，一致于端点。模型稿另用 $\rho=10^{-5}/(1+h+h')$、$et\le N^{8\rho}$，相对误差最差指数 $-1/4+(12+h+3h'/2)\rho+o(1)<-.2$，同样无分布越界。

设标记部分最大值为 $u_q$，余部为 $v_q$。有 $\sum u_q=O_*(N),\ u_q\ll HL$。故
\[
 \sum_q\max_y|B_{q,j}(y)|\ll NL^{-1-\gamma+o(1)},\qquad
 \sum_q\max_y|B_{q,j}(y)|^2
 \le 2HL\sum_q u_q+2\sum_q v_q^2\ll H^3L^{-2-2\gamma+o(1)}.
\]
取 $\gamma>1/2-\epsilon/4$ 即得 (P6)。只用一阶界乘 $HL$ 无法推出所需二阶。

## 4. (R2′) 的逐个偶数下界

取 $I_0=[.774H,.776H]$，$q,\ell\in I_0,\ \ell$ 素且 $\ell\nmid N$，$p\in K_0$ 素且 $p\nmid N$。$d/H$ 在 $[.77265,.77800]$ 内。固定 $\ell$，对模 $A=H^{o(1)}$ 的 $p,q$ 两类，令其候选数为 $P_a,Q_c$。由 $q\equiv N\bar p\bmod\ell$ 的加法正交，计数为
\[
 Q_cP_a/\ell+O(H^{.991}).
\]
非零频的 $b$ 是非零频号乘 $\pm N$，$\ell\nmid b$。$q$ 端归一化 Fourier 一范数 $O(L)$，可用 (R3′)。无须 $P_a$ 等分布。

令 $U=(\log L)^3,\ W=\prod_{r\le U,\ r\nmid N}r^2$（素数 $r$），$G=e^U$。固定 $p$ 单位类后在每个 $r^2$ 禁 $q\equiv 0,N\bar p$，二者不同。再按 $u\mid(q,N),\ u\le G$ 反演。模 $A=Wu$，$\log A=O(U)=o(\log H)$。允许的 $q$ 类占比为 $u^{-1}\prod(1-2/r^2)$，与 $p$ 无关。取整及全部分组总误差 $O(H^{1.991+o(1)})$。容斥实尾和主项尾均可控，令 $\delta=1/\log L$，
\[
 \sum_{u\mid N,\ u>G}u^{-1}
 \le e^{-(\log L)^2}\prod_{r\mid N}(1-r^{-1+\delta})^{-1}
 \ll e^{-(\log L)^2}(\log L)^{O(1)} .
\]
按 $r\le L^2$ 与其余拆积即得。实尾固定 $q,p$ 时 $\ell\mid N-qp$ 至多两选。故小平方筛后无权主量 $\gg N\pi_N/L^2$，其中 $\pi_N=\varphi(N)/N\gg1/\log L$。

* $U<r\le L^4$ 重用模 $r^2$ 计数，放弃其余筛，费用 $O(N/(UL^2)+H^{1.992})$。
* $r>L^4$ 按 $q,p$ 或 $d,\ell$ 计，余下大素数须为固定整数的除数。费用 $O(N/L^5)$。$r\mid N$ 自动规避。去 $d=\ell$ 只费 $O(H)$。这是先小平方精确计数再扣并集尾的下界，不需下界素数筛。
* 剩余 $n=d\ell$ 平方自由，所有非零表示都有 $\mu(d)=-\mu(n)$，没有高次素数幂混入。加权后合并不损质量。$p<q<2p$ 保证 $(p,q)=1$。
* 双素数取 $k=ab\in K_0,\ H^{.1}<a\le H^{.2}$，$a,b$ 素且不整除 $N$。由 $\sum 1/a\sim\log2$ 和素数定理，个数 $\gg H/L$。两因子都大于 $H^{.1}$，固定 $d,\ell$ 仅 $O(1)$ 个 $k$，额外删 $(q,k)>1$ 费 $O(H^{1.9})$。前两处的 $.991,.992$ 可放成 $.992,.993$。所有尾仍为低阶。

写 $C=C_{N-1}$，$T_q=\sum_{k\in J,(k,qN)=1,\Omega(k)=j}|\mu(k)C(qk)|$。两个 $j$ 分别有 $\sum T_q\gg N\pi_N/L$。Cauchy 给 $\sum T_q^2\gg H^3\pi_N^2/L^2$。删 $|k_1-k_2|\le H/L^8$ 最多损 $O(H^2(1+H/L^8)L^2)=o(H^3\pi_N^2/L^2)$。这给远对式，全程固定 $N$。

## 5. (R4′) 与影子

令 $D_q=A_q^+-A_q^-=B_{q,j}(N-1)$。由上两节
\[
 \frac{\sum|D_q|}{\sum T_q}\ll L^{-1/2+\epsilon'}/\pi_N,\qquad
 \frac{\sum D_q^2}{\sum T_q^2}\ll L^{-1+\epsilon'}/\pi_N^2 .
\]
取 $\epsilon'<\epsilon$ 即得所报比例。二阶分母是逐行平方再求和。结论不保证每行或每个短端点都有这种比例。固定 $j$ 时非零 $\mu(k)=(-1)^j$，故变化的是 $\mu(d)$ 的符号。真实质量是先合并同一 $q,k$ 的系数再取模。

在素数支撑令 $\widetilde\mu(p)=-\eta(p)$，$\eta(p)\in\{\pm1\}$ 任意且对所有行共用。主稿 (P2) 允许这个权，(P5) 不变，(R3′) 只用于无翻号的素数计数，分母也不变。故不能用这种单变量翻号制造主量差。若把 (R3′) 另行改成带任意翻号的素数逆元和，则 Vaughan 分解并不保证它。

取联合权 $\widetilde\mu_q(p)=\operatorname{sgn}C(qp)$（零处取 $1$），确能让每行差等于 $T_q$，却丢失 (P2) 的乘积结构。有限见证 $N=2^{30}$，按列 $16273,17891$ 的实际 $(d,\ell)$ 如下。

| $q$ | $16273$ | $17891$ |
|---|---|---|
| 24869 | $(25829,25903)$ | $(24585,25577)$ |
| 25187 | $(25513,26021)$ | $(24681,25247)$ |

符号矩阵为 $\left(\begin{smallmatrix}+&+\\+&-\end{smallmatrix}\right)$，行列式非零。允许任意行相位亦无法分离。再如令源侧 $\mu(d)$ 变为 $\mu^2(d)$，符号也会锁死，但标记抽取的负号和中心项的主特征根号界都失效。这里确有超出局部筛密度的算术输入，与奇偶障碍相容。

## 6. 对 HL0 单端点的核算

HL0_out.md §十的 $Y(N)$ 有外部 $\mu(q)$。简报的 $T(N)$ 逐模取绝对值并乘 $\log q$，可上界 $|Y(N)|$。完整和可先去 $(n,N)>1$，此时 $\Lambda(n)\ne0$ 只可能是底素数整除 $N$ 的素数幂，计入 $\tau(N-n)$ 和对数权仍仅 $N^{o(1)}$。

1. HLF1_r3.md §6–7 的命题 A 配前三项所得 (R2) 对 $W(k)\ge K$ 给任意对数省，付 $\log q$ 后仍 $o(N)$。对任意固定有限个 $j$ 可预增门槛，使 $K>\max j$。
2. 对指定平衡块，$j$ 固定的 (P6) 付 $\log q$ 后为 $O(NL^{-1/2+\epsilon})=o(N)$。未标记仍可有无界个带外素因子，不能对所有 $j$ 相加。并且 (P6) 单独没有覆盖其他尺度和 Vaughan 项。
3. HLF1 的 (R4) 针对完整 $\Lambda(N-qk)$，余部逐模 $\ll(N/q)L^{-1/2+\epsilon}$。按 $q\sim Q$ 付权只给 $O(N\log(2Q)L^{-1/2+\epsilon})$，全范围直接加给 $O(NL^{3/2+\epsilon})$，未到 $o(N)$。
4. 更直接的核对见 wsHLF1/F1_R4_lower.md §5 (L4)–(L6)。固定 $1/2<\beta_1<\beta_2<\beta$ 和 $N^{\beta_1}\le Q,\ 2Q\le N^{\beta_2}$。取素数 $N/(5Q)<k\le N/(4Q),\ k\nmid N$，均未标记。固定 $k$，按 $b^2\mid q$ 展开平方自由到 $L^4$，尾 $\ll QL^{-3}$。模 $kb^2$ 用 GRH，累计误差 $\ll\sqrt N L^{O(1)}=o(Q)$，主项为
\[
 \frac{Qk}{\varphi(k)}\left(\prod_{p\nmid N}(1-1/(p(p-1)))+o(1)\right)\gg Q.
\]
$N$ 偶确保乘积正下界，去 $k\mid q$ 费 $O(QL/k)$，真幂至多 $O(\sqrt N L^{O(1)})$。有 $\gg N/(QL)$ 个这样的 $k$，每行的完整素数片同号，未付权每块 $\gg N/L$，付权 $\gg N$，合计 $\gg NL$。这是**先孤立完整素数片**的下界，不能传给原 $T(N)$。因此将 (P6) 写成完整素数片的 $o(N)$ 是错误的。四个局部结论与命题 A、(R4) 合并仍不证明终局。

## 7. 核验记录

在工作目录运行 D:/anaconda/python.exe -B -X utf8 verify_sparse.py，末次约 1.16 秒，退出 0。检验了 8,000 个 Vaughan 系数（把对数线性组合转成有理数乘积精确比较）、228 组能量共 771,417 个有序对、148 组局部密度、270 个偶阶截断、$H=4096,10010,16384$ 下合计 485 个非零候选格的合并与行质量关系，以及上面的四格符号。小样本中 $H/L^8<1$，远对检查只区分相等与不相等。有限检验不证明渐近省量。

已读任务简报、HLF2_r4.md、F2_R4.md、F2_R4_parity.md、F2_R4_model.md。交叉核对使用了上文列明的前轮段落，并查阅 F2_R4_energy.md 开头、F2_R4_mellin.md §1、F2_proof.md §2、HLF1_r4.md 相关段及 F2_R4_checks.py 开头。未运行原稿检查脚本。外部仅核对上文链接的三处陈述，未打开其余原稿外链，未以这些未打开的文献作独立背书。
