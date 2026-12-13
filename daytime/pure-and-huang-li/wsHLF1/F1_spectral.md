# F1 第二轮　分离权的约数和与固定层谱大筛

**状态。** 这是待非作者复核的推导。以下假设全体 Dirichlet 特征的 GRH（含 ζ），其余所用谱估计均为无条件已发表结果。保留逐个模数的移动截断。本文改进了 [F1_dispersion.md](./F1_dispersion.md) 的一类权，代价是必须保持两个因子之间的权可分离。结论包括 $d\ell>N^{0.515}$ 的若干真实 Type II 子段，以及一个重新选取 Vaughan 参数的归约。没有解决 $q,d,\ell$ 三者都约为 $\sqrt N$ 的平衡块。

## 1　结论

设 $N$ 为充分大的偶数，$v\sim V$ 表示 $V<v\le 2V$。令
\[
 \mathcal T_Q(F)=\sum_{\substack{q\sim Q\\(q,N)=1}}
 \max_{0\le y<N}\left|\sum_{\substack{1\le n\le y\\q\mid N-n}}
 \mu(N-n)F(n)\right|.
\]
模数可取任意子集。下文 $N^{o(1)}$ 容许任意固定正次幂损失，隐常数可依赖该正数及固定参数。

**命题 S。** 取固定 $0<\sigma\le 0.01$，并设
\[
 N^{0.4}\le Q\le N^{0.6},\qquad U_*,R_*\ge 1,\qquad
 U_*\le N^{-\sigma}\min(Q,N/Q),\qquad
 U_*R_*^4\le N^{57/64-\sigma}.                                      \tag{S1}
\]
对任意支撑于 $u_0\le U_*,r_0\le R_*$ 的分离权 $a_{u_0}b_{r_0}$，两个序列均逐项 $\ll N^{o(1)}$，有
\[
 F(n)=\sum_{u_0r_0\mid n}a_{u_0}b_{r_0},\qquad
 \boxed{\mathcal T_Q(F)\ll_\sigma N^{1-\sigma/200}.}                 \tag{S2}
\]
更一般地，可把分离权写成若干对有界序列乘积的线性组合，只需组合系数绝对值之和 $\ll N^{o(1)}$。这里没有对 $n/(u_0r_0)$ 加其他权或独立区间限制。可附加 $u_0r_0$ 的任意区间限制，见第 6 节。不能由 (S2) 把权改成任意有界矩阵。

取 $U_*=N^u,R_*=N^r$。下表可对调两个因子的角色，最后一列给 Vaughan 余项中 $j=n/(d\ell)$ 的严格上界指数。

| $Q$ 的指数范围 | $\sigma$ | $u$ | $r$ | $u+r$ | $1-u-r$ |
|---|---:|---:|---:|---:|---:|
| $[0.456,0.510]$ | 0.001 | 0.455 | 0.1085 | 0.5635 | 0.4365 |
| $[0.490,0.510]$ | 0.001 | 0.489 | 0.100 | 0.589 | 0.411 |
| $[1/2-e/4,1/2+e/4]$, $0<e\le0.01$ | $e/2$ | $1/2-e$ | $25/256+e/8$ | $153/256-7e/8$ | $103/256+7e/8$ |

前两行 $u+4r$ 均为 $0.889$，小于 $0.889625=57/64-0.001$。第三行 $u+4r=57/64-e/2$。当 $Q=N^{1/2+o(1)}$ 时，(S1) 中 $u+r$ 的上确界为 $153/256=0.59765625$。这是分离约数权所能取的一对因子的乘积指数，不能解读为任意约数模数均达此界，也不是扭曲分布水平。

关键在第二次 Cauchy 后，尚未展开平方时，把 $u$ 放大为一个完整的光滑和。补全后的 Kloosterman 模数为 $uA$，可在固定层 $A$ 上同时保留两个频率向量。位移 $X$ 与层互素，Hecke 关系把长边 $X\Delta$ 缩回 $\Delta$，付出 $X^{7/64+o(1)}$。最后两边向量的长度都不超过层，例外谱也可直接用大筛。

## 2　所需的谱估计

设 $A,X$ 为互素的正整数，$C>0$，$M,T\ge1/2$，$M,T\ll A$，$C\ll A\sqrt X$。这些量及 $1/C$ 至多为 $N$ 的固定次幂。记
\[
 S(m,n;c)=\sum_{x\bmod c}^{*} e_c(m\bar x+nx),\quad
 e_c(z)=\exp(2\pi i z/c),\qquad Y=\sqrt{XMT}/C.
\]
设 $W$ 为支撑在固定正紧区间的光滑函数，各阶导数一致有界。则对任意复向量 $v_m,w_n$ 和任意固定符号有
\[
 \left|\sum_{\substack{c\ge1\\A\mid c}} W(c/C)
  \sum_{m\sim M,n\sim T}v_m w_n S(Xm,\pm n;c)\right|
 \ll N^{o(1)} C X^{7/64}(1+Y)\|v\|_2\|w\|_2.                      \tag{S3}
\]
此处允许 $m,n$ 与 $A$ 有公因子，也允许 $c/A$ 与 $X$ 有公因子。所有谱公式的核验出处见第 7 节。

### 2.1　试函数的分离

先提取 $C$ 和 $1/c$，令 $y=4\pi\sqrt{Xmn}/c$，$s=m/M,t=n/T$。余下光滑函数为
\[
 \Phi(y,s,t)=\frac{4\pi Y\sqrt{st}}{y}
 W\!\left(\frac{4\pi Y\sqrt{st}}{y}\right).
\]
对 $s,t$ 附加在 $[1,2]$ 等于一、支撑于正紧区间的光滑截断。对这两个变量作周期充分大的 Fourier 展开。各项是两个单变量模长一的相位和一个仅依赖 $y$ 的试函数的乘积。该试函数支撑于 $y\asymp Y$，第 $j$ 阶导数为 $O_{j,B}(Y^{-j}(1+|\nu_1|+|\nu_2|)^{-B})$，因为 $y/Y$ 位于固定正紧区间。可抽出绝对可和的频率因子后使用统一的试函数界。相位并入 $v,w$ 不改变范数。以下只需处理一个这样的试函数。

### 2.2　Hecke 关系与大位移

用 [P] 命题 3.5 的 Kuznetsov 公式，层为 $A$，两个尖点均为 $\infty$，尺度矩阵为单位阵。这时模数恰为全部正倍数 $A\mid c$，Kloosterman 和为上面的普通和。式 (3.24) 采用几何侧只有 Kloosterman 和的版本，正号侧包括全纯谱。负号侧不需全纯谱。负的第一自变量可先用 $S(-m,-n;c)=S(m,n;c)$ 变号。两符号均可在谱侧按 Cauchy 化成正指标系数的模平方。

按 [P] 引理 3.9 的归一化，单个谱向量在 $\infty$ 处的正指标系数 $\rho(n)$ 依次取 Maass 系数、$n^{-(k-1)/2}$ 乘全纯系数、$n^{it}$ 乘 Eisenstein 级数式 (3.16) 的系数。与 $n$ 无关的谱权另留在求和或积分测度中。可在每一项的平方范数中选择远离层 $A$ 的 Hecke 特征基。连续谱在固定 $t$ 处先取平方范数，再用酉变基，故不要求异号交叉项在任意复基下逐项不变。

具体地，对 $n>0,\ \Re s>1$，把 Eisenstein 级数按下行 $(c,d)$ 展开后，非零频所用的 Fourier 积分为
\[
 \int_{\mathbb R}\frac{y^s e^{-2\pi i n x}\,dx}
 {((x+d/c)^2+y^2)^s}
 =e_c(nd)\frac{2\pi^s}{\Gamma(s)}\,n^{s-1/2}\sqrt y\,
 K_{s-1/2}(2\pi n y).
\]
平移 $x$ 后以 Gamma 积分表示负幂并作高斯 Fourier 变换即可。乘 $c^{-2s}$ 求和再延拓至 $s=1/2+it$，可见 $\sqrt y K_{it}(2\pi ny)$ 的系数恰为 $n^{it}\varphi_{\mathfrak c\infty}(n;1/2+it)$ 乘与 $n$ 无关的因子，其中 $\mathfrak c$ 为 Eisenstein 级数所附尖点。连续谱变基只需对几乎处处 $t$ 成立，$t=0$ 可排除。

对 $(z,A)=1$，该基逐向量满足
\[
 \lambda(z)\rho(m)=\sum_{d\mid(z,m)}\rho(zm/d^2),\qquad
 |\lambda(z)|\le \tau(z)z^{7/64}.                                   \tag{S4}
\]
在无分歧素数 $p$ 处，归一化 Hecke 算子给
$\lambda(p)\rho(m)=\rho(pm)+1_{p\mid m}\rho(m/p)$，由素数幂递推及互素乘法得到首式。亦可在新形式上用 $\lambda(p^j)=\sum_{i=0}^j\alpha^i\beta^{j-i}$，$\alpha\beta=1$ 验证。Maass 新形式用 [B] 所列 Kim–Sarnak 有限处界，全纯新形式用 Deligne 界。旧形式的每个平移 $f(dz)$，$d\mid A$，归一化系数为常数乘 $1_{d\mid m}\rho_f(m/d)$，因 $(z,d)=1$，同一旧空间内的线性组合仍满足 (S4)。连续谱由 [Y] 的成对本原特征 Eisenstein 级数及同类平移组成，式 (4.2) 给出的两个局部参数在 $p\nmid A$ 均为模一，平凡中心特征使两者之积为一。这也证明连续谱的 (S4)。没有对坏素数假定任何 Hecke 递推。

在 (S4) 中以 $z=X/d,m\mapsto m/d$ 代入并反演，得到
\[
 \rho(Xm)=\sum_{d\mid(X,m)}\mu(d)\lambda(X/d)\rho(m/d).             \tag{S5}
\]
这一步不需要 $(X,m)=1$。事实上展开右边后，$\rho(Xm/j^2)$ 的系数为 $\sum_{d\mid j}\mu(d)$。因此在第一向量的加权平方范数开根后用三角不等式，至多损失 $N^{o(1)} X^{7/64}$，留下各 $d\mid X$ 下长度 $M/d$ 的向量 $(v_{dm'})_{m'\sim M/d}$，范数至多 $\|v\|_2$。无项则略去。

### 2.3　正则谱与例外谱

对谱参数大小约 $L\ge 2$ 的正则谱，包括全纯权与 Eisenstein 连续谱，用 [P] 引理 3.9，尖点参数 $\mu(\infty)=1/A$。两边向量在 (S5) 后的长度 $M/d,T$ 均 $\ll A$，故大筛取平方根相乘给 $O(N^{o(1)}L^2)$ 乘两向量范数。按 [P] 引理 3.4 的 (3.21)，变换核至多 $O(L^{-5/2}+YL^{-3})$，对二进 $L$ 求和共得 $O(1+Y)$。低正则谱用 (3.20)，在实谱参数零处取连续极限，$1+|\log Y|\ll N^{o(1)}$。

对例外 Maass 谱按 [P] 的记号设 $\theta_j=i\kappa_j>0$，由该文定理 3.3 有 $\theta_j\le 7/64$。变换核可用
\[
 \ll (1+|\log Y|)(1+Y)(1+Y^{-2\theta_j}).
\]
这里特意保留对数，以便在 $\theta_j$ 趋零时一致。由 [P] 式 (3.18) 可直接核对。对 $J_{\pm2\theta}(x)$ 的差商，在 $|\nu|\le7/32$ 使用
\[
 J_\nu(x)=\frac{(x/2)^\nu}{\sqrt\pi\,\Gamma(\nu+1/2)}
 \int_{-1}^1 e^{ixt}(1-t^2)^{\nu-1/2}\,dt .
\]
该式可将指数逐项展开并用 Beta 积分验证。对阶数求一次导只多 $O(1+|\log x|)$ 与可积的端点对数，足以抵消分母 $\sin(\pi\theta)$。对 $K_{2\theta}(x)$ 用实积分 $\int_0^\infty e^{-x\cosh t}\cosh(2\theta t)\,dt$，在 $\log^+(2/x)$ 分开即可得同样的宽松界。这里 $x\asymp Y$。

因 $C\ll A\sqrt X$，有
\[
 Y^{-2\theta_j}\ll
 \left(\frac{A}{\sqrt{(M/d)T}}\right)^{2\theta_j}.
\]
对 $M/d$ 与 $T$ 分别用 [P] 定理 1.2，参数取 $\max(1,A/(M/d))$ 及 $\max(1,A/T)$。两边权重的几何平均恰好覆盖上式与常数项，且两边大筛的 $1+\text{长度}/A$ 都有界。例外谱的 $\cosh(\pi\kappa_j)^{-1}$ 一致有界。结合第 2.1 节提取的 $C$ 与 (S5) 的代价即得 (S3)。

## 3　去掉公共因子并保留移动截断

取 $\eta=\sigma/100$，$B=N^\eta$。先对每个 $q$ 固定 $y_q<N$ 和对偶相位，按定义向外求和。若 $g=(u_0r_0,N)>B$，则 $g\mid n$。每个 $1\le n<N$ 的 $(q,u_0,r_0)$ 重数 $\le \tau(N-n)\tau(n)^2$，故这部分至多
\[
 N^{1+o(1)}\sum_{\substack{g\mid N\\g>B}}1/g\ll N^{1-\eta+o(1)}.
\]
其余用唯一选择
\[
 g_1=(u_0,N),\quad g_2=(r_0,N/g_1),\quad g=g_1g_2,\quad
 u=u_0/g_1,\quad r=r_0/g_2,\quad X=N/g .
\]
固定 $g_1,g_2$ 后条件等价于 $(u,N/g_1)=1,(r,X)=1$。特别地 $(ur,X)=1$，且所有这些限制可独立吸入两列权。因 $(q,N)=1$，令 $N-n=qgk$，约数条件变为 $qk\equiv X\bmod ur$。每个 $q$ 对应单个 $k$ 区间 $I_q\subset[1,X/Q]$，始终有 $qk<X$。若 $g$ 非平方自由则无贡献。否则
\[
 \mu(qgk)=\mu(g)\mu(q)\mu(k)1_{(k,g)=1}
             \sum_{\delta\mid(q,k)}\mu(\delta).
\]
截去 $\delta>B$，所涉对数加重数至多 $O(X\sum_{\delta>B}\delta^{-2})=O(X/B)$。把 $[0,X/Q]$ 按长度 $X/(QB)$ 划成公共网格，去掉第一格及每个 $I_q$ 的两端不完整格。代价为 $O(X/B+Q)$ 对。所有被删对均有 $X-qk\ne0$，故 $(u,r)$ 及约数展开重数至多 $N^{o(1)}$。用 (S1) 与 $g\le B$，两项总代价 $\ll N^{1-\eta+o(1)}$。

固定 $\delta\le B$ 及一个完整格，切成 $u\sim U,r\sim R,k\sim K$。取 $U\le U_*, R\le R_*$，令 $\alpha_k=\mu(k)1_{(k,g)=1,\ \delta\mid k,\ k\text{ 属该格}}$，$\beta_q$ 吸收对偶系数、$\mu(q)$、模数筛选、$\delta\mid q$ 及该格完整属于 $I_q$ 等条件。归一化掉 $N^{o(1)}$ 后，所有序列逐项模长 $\le1$。需求界
\[
 \mathcal B=\sum_{u\sim U,r\sim R} c_u b'_r
 \sum_{k\sim K,q\sim Q}\alpha_k\beta_q\,1_{qk\equiv X\bmod ur}.
                                                                    \tag{S6}
\]
此处 $b'_r$ 仅依赖 $r$，支撑于 $(r,X)=1$。由尺度选取
\[
 N^{1-2\eta}\ll KQ\ll X\le N,\quad
 U/Q\le N^{-\sigma},\quad U/K\ll N^{-\sigma+2\eta},\quad
 U\le\sqrt X,\quad U R^4\le N^{57/64-\sigma}.                     \tag{S7}
\]

**GRH 的唯一用途。** 对任意模数 $\le N^{O(1)}$ 的 Dirichlet 特征 $\xi$，
\[
 \sum_{k\sim K}\alpha_k\xi(k)\ll \sqrt K N^{o(1)} .                  \tag{S8}
\]
若 $\delta$ 非平方自由或与 $g$、特征模数不互素，原和为零。其余写 $k=\delta w$，把 $(w,\delta g)=1$ 并入主特征。以下补述 [F1_TypeII.md](./F1_TypeII.md) 的 (T3) 在此处所需的情形。对非主特征取 $L_0(s)=L(s,\xi)$，对主特征取 $L_0(s)=(s-1)L(s,\xi)/(s+1)$。在 $\Re s>1/2$，由 GRH 可取解析对数。固定 $0<\epsilon<1/4$，在以 $2+it$ 为心、半径 $3/2-\epsilon/4$ 的圆盘上，$|t|\le N^{10}$ 时 $|L_0|\ll_\epsilon N^{O(1)}$。非主特征用周期部分和作分部求和，主特征用 $\zeta(s)=s/(s-1)-s\int_1^\infty\{x\} x^{-s-1}dx$ 并乘有限 Euler 因子。在半径 $1/2$ 内由绝对收敛取有界的对数分支。Borel–Carathéodory 给半径 $3/2-\epsilon/2$ 上 $|\log L_0|\ll_\epsilon\log N$，再用 Hadamard 三圆于半径 $3/2-\epsilon$ 得 $|\log L_0|=o_\epsilon(\log N)$。于是 $1/L(s,\xi)\ll_\epsilon N^{o(1)}$ 在 $1/2+\epsilon\le\Re s\le2,|\Im s|\le N^{10}$ 一致成立。对 $W\le N$ 的半整数端点用高度 $N^{10}$、初始实部 $1+1/\log(2N)$ 的截断 Perron，系数模长 $\le1$ 令误差 $O(N^{-7})$。平移至 $1/2+\epsilon$ 得 $\sum_{w\le W}\mu(w)\xi(w)\ll_\epsilon W^{1/2+\epsilon}N^{o(1)}$。取任意小的 $\epsilon$ 并相减两个前缀即可。

## 4　两次 Cauchy 及平滑放大

固定非负光滑 $\psi$ 支撑于 $[1/2,5/2]$，在 $[1,2]$ 为一，$\widehat\psi(t)=\int_{\mathbb R}\psi(x)e^{-2\pi i tx}dx$。对 $u,q$ 作第一次 Cauchy，完全去掉 $c_u,\beta_q$，但先保留 $(u,X)=1$。得到
\[
 |\mathcal B|^2\ll UQ E,\qquad
 E=\sum_{\substack{u\sim U\\(u,X)=1}}\sum_{q\in\mathbb Z}\psi(q/Q)
 \left|\sum_{r\sim R,k\sim K} b'_r\alpha_k1_{qk\equiv X\bmod ur}\right|^2,
 \qquad E_0=K^2Q/U.
\]
展开平方，记两个短因子为 $r,s$，令 $h=(r,s)$。本节 $h$ 专指该公因子，与题中 $d\ell$ 无关。因 $(urs,X)=1$，两条同余推出 $(k_1,ur)=(k_2,us)=1$ 和 $k_1\equiv k_2\bmod uh$。若 $h>2K/U$，则 $k_1=k_2$。对 $qk_1\ne X$，$u,r,s$ 都是 $|qk_1-X|$ 的约数，合计 $O(KQN^{o(1)})$。对放大后可能出现的 $qk_1=X$，代价 $O(UR^2N^{o(1)})$。相对 $E_0$ 分别为 $U/K$ 和 $U^2R^2/(K^2Q)$ 乘 $N^{o(1)}$。

固定 $h\le2K/U$，写 $r=ha,s=hb$，$D=R/h$，于是 $(a,b)=1$，$a,b\sim D$，有项则 $D\ge1/2$。令 $z$ 为下式唯一确定的模 $uhab$ 的类
\[
 z\equiv X\bar k_1\bmod uha,\qquad z\equiv X\bar k_2\bmod uhb.
\]
对 $q$ 作 Poisson，得到
\[
 \frac{Q}{uhab}\sum_{l\in\mathbb Z}\widehat\psi\!\left(\frac{lQ}{uhab}\right)e_{uhab}(lz).
\]
取 $H_0=UhD^2/Q$，截至 $|l|\le N^\eta H_0$，由 Schwartz 衰减，任意固定 $\eta>0$ 时总误差可取 $O_\eta(N^{-100})$。零频按模 $uh$ 的乘法特征检测 $k_1\equiv k_2$，分别附带模 $a,b$ 的主特征。由 (S8) 两和的乘积至多 $K N^{o(1)}$，特征正交平均不损模数。零频对每个 $h$ 合计 $\ll KQ N^{o(1)}/h$。

抽去 $Q/(UhD^2)$ 后将非零频和记作 $Z_h$。为在平方后得到 $(aa',bb')=1$，对涉及的素数独立等概率染成两色，要求 $a$ 全为第一色、$b$ 全为第二色，补乘 $2^{\omega(a)+\omega(b)}$。期望恢复 $(a,b)=1$ 的原和，补偿权 $\ll N^{o(1)}$。以下固定任一染色，记
\[
 W_{a,b,l}(u/U)=
 b'_{ha}\overline{b'_{hb}}\,
 2^{\omega(a)+\omega(b)}
 \frac{UD^2}{u ab}\widehat\psi\!\left(\frac{l Q}{uhab}\right),
\]
并令不符合染色者权为零。对 $u,k_1,k_2$ 作第二次 Cauchy，第一因子至多 $O(UK(1+K/(Uh)))\ll K^2/h$。第二因子**仍为平方模之和**，现才可去掉 $(u,X)=1$ 并平滑放大 $u,k_1,k_2$。准确地说
\[
\begin{split}
 |Z_h|^2&\ll (K^2/h)Z_{2,h},\\
 Z_{2,h}&=\sum_{u\ge1}\psi(u/U)
 \sum_{k_1\equiv k_2\bmod uh}\psi(k_1/K)\psi(k_2/K)\\
 &\quad\times\left|
 \sum_{\substack{a,b\sim D,\ 0<|l|\le N^\eta H_0\\
 (k_1,uha)=(k_2,uhb)=1}}
 W_{a,b,l}(u/U)e_{uhab}(lz)
 \right|^2 .                                                       \tag{S9}
\end{split}
\]
这里对固定染色的 $Z_h$ 求统一界即可。新增 $u$ 上，因 $k_i$ 同余且可逆，$X\bar k_i$ 在模 $uh$ 下一致，$z$ 仍然有定义。无需新增 $u$ 对应原问题的同余等价。放大操作只用了非负性。特别注意，不能在展开 (S9) 后把 $u$ 和逐项取绝对值。

## 5　补全、双频率大筛及参数核验

展开 (S9)，记另一次出现的变量为 $a',b',l'$，令
\[
 \Delta=l a'b'-l'ab,\quad A=h aa'bb',\quad
 P_1=uh aa',\quad P_2=uh bb',\quad P=uA,\quad F_0=UhD^2/K .
\]
四个权均非零时 $(A,X)=1$ 是由 $(r,X)=(s,X)=1$ 等支撑给出的，不依赖 $u$ 的扩展。若 $\Delta=0$，给定 $l,a',b'$ 后，其余三元组由分解非零整数 $la'b'$ 得到，至多 $N^{o(1)}$ 种。对每个 $u$ 有 $O(K^2/(Uh))$ 对 $k_i$。故
\[
 Z_{2,h}^{\Delta=0}\ll N^{\eta+o(1)}H_0 D^2 K^2/h.                 \tag{S10}
\]

以下 $\Delta\ne0$。因 $(aa',bb')=1$，相容单位类 $k_1\bmod P_1,k_2\bmod P_2$ 对应唯一单位类 $k\bmod P$。这里 $P_i$ 可为所需最小周期的倍数，$(P_1,P_2)=uh$ 及 $[P_1,P_2]=P$ 保证补全完全正确。$z,z'$ 各自是 $X\bar k$ 的像，故相位之积为 $e_P(X\Delta\bar k)$。对两个 $k_i$ 分别按 $P_i$ 作 Poisson，完全和为
\[
 S(X\Delta,n;uA),\qquad n=fbb'+f'aa',
\]
权为
\[
 \frac K{P_1}\frac K{P_2}
 \widehat\psi(fK/P_1)\widehat\psi(f'K/P_2).
\]
截取 $|f|,|f'|\le N^\eta F_0$，总误差与之前一样可忽略。提出 $F_0^{-2}$ 后，所有剩余权及其关于 $v=u/U$ 的任意固定阶导数在支撑上至多 $N^{o(1)}$，因为 $x^j\widehat\psi^{(j)}(x)$ 一致有界。若 $N^\eta F_0<1$，仍须保留 $(f,f')=(0,0)$。若 $N^\eta H_0<1$ 则原非零频和为空。

### 5.1　$n=0$ 的 Ramanujan 和

由于 $(aa',bb')=1$，$n=0$ 强制 $(f,f')=t(aa',-bb')$，至多 $O(1+N^\eta F_0/D^2)\ll N^\eta$ 种。按 [P] 引理 3.7 和 $(X,A)=1$，
\[
 \sum_{u\asymp U}|S(X\Delta,0;uA)|
 \le(\Delta,A)\sum_{u\asymp U}(X\Delta,u)
 \ll UN^{o(1)}(\Delta,A).
\]
其中利用 $\sum_{u\asymp U}(m,u)\ll U\tau(|m|)$ 对任意 $m\ne0$ 成立。记 $\Gamma=(ab,a'b')$。有
\[
 (\Delta,A)\le h\,\Gamma^2(l,ab)(l',a'b'),\quad
 \sum_{a,b,a',b'\sim D}\Gamma\ll D^4 N^{o(1)},\quad
 \sum_{a,b,a',b'\sim D}\Gamma^2\ll D^6 N^{o(1)}.
\]
第一式由分别与 $ab,a'b'$ 取公因子得到。后两式将两个乘积视为 $\le4D^2$ 的整数，分解重数由约数界控制，再按共同约数展开。又 $\sum_{0<|l|\le L}(l,ab)\ll L\tau(ab)$。故
\[
 |Z_{2,h}^{\Delta\ne0,n=0}|
 \ll N^{3\eta+o(1)} U hD^6 (H_0/F_0)^2
 =N^{3\eta+o(1)} U hD^6 (K/Q)^2 .                                \tag{S11}
\]

### 5.2　$\Delta n\ne0$ 的两条向量

固定 $a,b,a',b'$。提出 $F_0^{-2}$ 后的权是一个公共光滑截断、一个依赖 $l,l',v$ 的因子和一个依赖 $f,f',v$ 的因子的乘积。给后两因子分别加上在 $\operatorname{supp}\psi$ 上为一的正紧区间光滑截断，并各自对 $v$ 作 Fourier 展开。系数对其余指标一致快速衰减。两条向量的系数因而可看作分别仅依赖 $l,l'$ 和 $f,f'$，余下公共光滑权中的相位频率为二者 Fourier 指标之和。可将每个 Fourier 系数的任意固定次幂衰减转移给公共光滑权以控制导数。更精确地，可对每条展开取第 $\nu$ 项系数的上界 $B_\nu$，抽出 $B_\nu^{1/2}$ 并入公共权，另一半绝对可和。这样公共权每阶导数均一致有界，零系数直接跳过。此操作不需把 $u$ 和取绝对值。

分符号及二进 $|\Delta|\sim M,|n|\sim T$。令 $v_m$ 为 $|\Delta|=m$ 的有符号方向固定后的 $l,l'$ 加权和，$w_n$ 类似。已抽掉可求和因子与 $N^{o(1)}$ 后，系数可视为逐项 $\le1$。记 $H=N^\eta H_0,F=N^\eta F_0$。当前分支有项要求 $H,F\ge1$。给定 $\Delta$ 时，两解之差沿 $(ab/\Gamma,a'b'/\Gamma)$，所以重数 $\ll1+H\Gamma/D^2$。给定 $n$ 的重数同理 $\ll1+F/D^2$。由解的总数乘最大重数，
\[
 \|v\|_2\ll H(1+H\Gamma/D^2)^{1/2},\qquad
 \|w\|_2\ll F(1+F/D^2)^{1/2}.
\]
因 $U/Q\le1,\ Uh/K\le2,\ h\ge1$，乘积至多
$O(N^{3\eta}H_0F_0\sqrt{h\Gamma})$。尤其
\[
 \sum_{a,b,a',b'\sim D}\|v\|_2\|w\|_2
 \ll N^{3\eta+o(1)}D^4 H_0 F_0\sqrt h .                          \tag{S12}
\]
另一方面
\[
 M\ll N^\eta U A/Q,\quad T\ll N^\eta U A/K,\quad
 C=UA,\quad \frac{\sqrt{XMT}}{UA}\ll N^\eta\sqrt{\frac X{KQ}}
 \ll N^{2\eta}.
\]
由 (S7) 逐条满足 (S3) 的假设。用 $c=uA$，$c/C=v$，对完整的 $u$ 和应用 (S3)，再恢复 $F_0^{-2}$ 并用 (S12)，得到
\[
\begin{aligned}
 |Z_{2,h}^{\Delta n\ne0}|
 &\ll N^{7/64+5\eta+o(1)}
 F_0^{-2} UhD^4 D^4 H_0 F_0\sqrt h\\
 &= N^{7/64+5\eta+o(1)} U h^{3/2}D^8 K/Q .
\end{aligned}                                                       \tag{S13}
\]

### 5.3　合并

把 (S10) 至 (S13) 代入 (S9)，用 $D=R/h$ 得
\[
 \frac{|Z_h|^2}{K^4D^4}\ll N^{o(1)}\left(
 \frac{N^\eta U}{hQ}
 +\frac{N^{3\eta} U R^2}{h^2 Q^2}
 +\frac{N^{7/64+5\eta} U R^4}{h^{7/2}KQ}
 \right).                                                         \tag{S14}
\]
逐项检查如下。

- 第一项 $\ll N^{-\sigma+\eta}$。
- $UR^2=(U\cdot UR^4)^{1/2}\le N^{89/128-\sigma}$，而 $Q^2\ge N^{0.8}$，第二项 $\ll N^{-0.1-\sigma+3\eta}$。
- 由 $KQ\gg N^{1-2\eta}$ 和 (S1)，第三项 $\ll N^{-\sigma+7\eta}$。

所以 $|Z_h|/(K^2D^2)\ll N^{-0.46\sigma}$。恢复 $Q/(UhD^2)$ 后按 $h^{-1}$ 求和。第 4 节大公因子与零频相对代价为
\[
 \ll N^{o(1)}\big(U/K+U^2R^2/(K^2Q)\big)
 \ll N^{o(1)}\big(N^{-\sigma+2\eta}
                   +N^{153/128-1.4+4\eta}\big),
\]
其中 $U^2R^2=U(UR^2)$ 且 $K^2Q\gg N^{1.4-4\eta}$。故 $E/E_0\ll N^{-0.44\sigma}$，(S6) 至多 $KQ N^{-0.22\sigma}$。网格与 $\delta$ 展开总损失 $\ll N^{2\eta}$，$g_1,g_2$ 与二进切分至多 $N^{o(1)}$ 种。连同第 3 节误差，得到
\[
 \mathcal T_Q(F)\ll N^{1-\eta+o(1)}+N^{1-0.22\sigma+2\eta+o(1)}.
\]
主导误差已有固定余量，可吸收任意上述分离表示的 $N^{o(1)}$ 总系数，遂得 (S2)。

## 6　实际覆盖范围

### 6.1　分离比较条件

对两个独立指标 $x,y$，若各自可能值的数量是 $N^{O(1)}$，则 $1_{L(x)\le R(y)}$ 能精确分离成总系数绝对值 $O(\log(2N))$ 的组合。把两个值域合并排序，给相等值同一秩。秩数为 $J$ 时，在模 $2J+1$ 上将差 $\operatorname{rank}R-\operatorname{rank}L$ 落于 $[0,J]$ 的指示作离散 Fourier 展开即可。非零频 $\nu$ 的归一化系数为 $O(1/\min(\nu,2J+1-\nu))$，零频有界。严格比较、反向比较及固定有限个比较的交均可。此法不依赖实数阈值之间的间距。比如 $u_0r_0\le H$ 即 $u_0\le H/r_0$。

### 6.2　固定旧 Vaughan 参数下的实际子段

对原 $d,\ell>N^{1/5}$ 考虑
\[
 F_{\mathcal E}(n)=
 \sum_{\substack{d\ell\mid n,\ d,\ell>N^{1/5}\\(d,\ell)\in\mathcal E}}
 \mu(d)\Lambda(\ell).
\]
固定 $U_*,R_*$ 满足 (S1)，取 $1<S\le R_*$，令 $H=U_* S$。以下每种 $\mathcal E$ 均附带 $N^{0.515}<d\ell\le H$。若该区间非空，则各自有 (S2) 的幂省。

1. **中等素因子。** 要求 $d$ 有素因子在 $[S,R_*]$。取该区间内最小的一个 $r_0$，写 $d=r_0 v$。设 $P_I(v)$ 为 $v$ 在该区间内的最小素因子，无则取 $+\infty$。强制 $r_0<P_I(v)$，便有 $(r_0,v)=1$，$\mu(d)=\mu(r_0)\mu(v)$。平方因子导致的零权无影响。令 $u_0=v\ell$，则 $u_0\le H/S=U_*$。把 $r_0$ 与 $(v,\ell)$ 的比较条件用第 6.1 节分离，再按 $u_0=v\ell$ 合并，单个 $u_0$ 的重数至多 $\tau(u_0)$。所以满足 (S2)。
2. **小素因子前缀。** 在 $\mu(d)\ne0$ 时，把 $d$ 的素因子由小到大排列。要求存在首个乘积达到 $S$ 的前缀，且该乘积 $r_0\le R_*$。只需对 $d=r_0v$ 强制 $S\le r_0\le R_*$、$r_0/P^+(r_0)<S$、$P^+(r_0)<P^-(v)$，取 $P^-(1)=+\infty$。无重无漏且再有 $\mu(d)=\mu(r_0)\mu(v)$。与上项相同分离即可。特别地，$d\ge S$ 且 $P^+(d)\le R_*/S$ 的子段全部适用。该额外光滑限制分别施于 $r_0,v$ 即可。

若需处理两种集合的并，取第二种在第一种之外的部分，要求 $r_0$ 和 $v$ 都没有 $[S,R_*]$ 中的素因子即可。不能将以上规则无条件推广成任意存在某个合适约数的集合，因为选择和去重可能破坏分离性。

例如第一行参数，取 $H=N^{0.535}$，则 $S=N^{0.080}$。原 Type II 在 $N^{0.515}<d\ell\le N^{0.535}$ 且 $d$ 有 $[N^{0.080},N^{0.1085}]$ 中的素因子时已获幂省，另有 $P^+(d)\le N^{0.0285}$ 的部分。上述限制都不依赖 $j=n/(d\ell)$，逐个 $q$ 的截断依然独立。若 $d,\ell$ 均为约 $N^{0.27}$ 的素数，这种分解就可能完全失效。

### 6.3　重选 Vaughan 参数

使用卷积恒等式
\[
 \Lambda=\Lambda_{\le R_*}+\mu_{\le U_*}*\log
 -\mu_{\le U_*}*\Lambda_{\le R_*}*1+\mu_{>U_*}*\Lambda_{>R_*}*1.
\]
第一项平凡为 $O(R_* N^{o(1)})$。第二项将 $\log(n/d)$ 分解为 $\log n-\log d$，由 [F1_TypeII.md](./F1_TypeII.md) 第 1 节 (T1) 及分部求和得 $\ll N^{1/2+o(1)}(U_*+\sqrt{2Q})$。第三项直接用 (S2)。故在表中各行，前三项均有幂省。交换 $U_*,R_*$ 在该表中亦可，第二项仍属 (T1) 的范围。剩下的真实余项为
\[
 \mathcal T_Q\!\left(
 \sum_{\substack{d\ell j=n\\d>U_*,\ \ell>R_*}}\mu(d)\Lambda(\ell)
 \right).
\]
此时 $d\ell>U_*R_*$，$j<N/(U_*R_*)$。这是一条对整个扭曲和的等价归约，不能推成原来固定小参数分解中的所有 $d\ell\le U_*R_*$ 逐块已获证明。尤其表格中的 $0.5635,0.589$ 和极限 $153/256$ 只有在此意义下排除小乘积。对于原分解，直接可声明的子段是 (S2) 的分离矩形、比较条件及第 6.2 节等可明确构造的集合。

## 7　核验来源与待复核点

以下列出实际查看的文献及位置。本文的 (S3) 与后续推导为本轮组合，未在文献中见到原样结论。[A]、[Y] 实际打开的是 arXiv 作者稿。两篇 ScienceDirect 出版记录的题名、刊物等来自检索结果，直接打开这两个出版页面均受阻，未核期刊正文。

- **[P]** A. Pascadi，[Large sieve inequalities for exceptional Maass forms and the greatest prime factor of $n^2+1$](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DC9B30CB4824955671C7B018C473863A/S2050508626100250a.pdf/large-sieve-inequalities-for-exceptional-maass-forms-and-the-greatest-prime-factor-of-dollarn21dollar.pdf)，Forum of Mathematics, Pi，2026。打开了出版社 PDF，查看定理 1.2、注 1.3 和 1.10、式 (3.16) 至 (3.18)、定理 3.3、引理 3.4、命题 3.5、引理 3.7 和 3.9。使用的是 $i\kappa_j$ 记号，其他文章可能把该量乘二。没有另开 Deshouillers–Iwaniec、Kuznetsov 原文。例外参数趋零时本文另给带对数的宽松界。
- **[A]** E. Assing、V. Blomer、J. Li，[Uniform Titchmarsh divisor problems 作者稿](https://arxiv.org/pdf/2005.13915)，另查到[出版记录](https://www.sciencedirect.com/science/article/pii/S0001870821005156)。查看第 3 节 (3.3) 和第 10 至 11 页旧形式、全纯与连续谱的选基讨论。本文只需无分歧位移，给出了 (S4) 至 (S5) 的简化论证，未套用该文关于其他尖点的一般定理。
- **[Y]** M. P. Young，[Explicit calculations with Eisenstein series 作者稿](https://arxiv.org/pdf/1710.03624)，另查到[出版记录](https://www.sciencedirect.com/science/article/pii/S0022314X18303457)。查看式 (4.2)、第 8 节正交基与旧空间讨论，以及第 30 页关于基变换的说明。依据作者稿编号，未比对期刊版逐页排版。
- **[B]** F. Brumley、J. Thorner、A. Zaman，[出版社 PDF，第 1508 页](https://ems.press/content/serial-article-files/32671#page=38)。核对其明列的有限素数处 Satake 参数 $p^{7/64}$ 界及对无分歧情形的归属。未另开 Kim–Sarnak 或 Deligne 原文。
- 本地读过 [F1_dispersion.md](./F1_dispersion.md) 与 [F1_TypeII.md](./F1_TypeII.md)。前者提供两次 Cauchy、染色及补全的布局，后者的 (T1) 仅用于第 6.3 节。本文不使用其他路线的数值阈值作为证明前提。

建议非作者复核时优先检查 (S5) 的连续谱归一化、(S9) 扩展 $u$ 的先后位置、(S12) 的解重数与 (S14) 的幂次。三处常见误用会使结论无效，即先对每个 $u$ 取绝对值、在尚未得到平方模之和时删除 $(u,X)=1$、或把任意依赖两因子的约数权当作分离权。本稿未证明完整扭曲估计、有效阈值或哥德巴赫。
