# 第四轮附录　两处标记与三支 Vaughan 分解

本附录处理 [第四轮正文](./route_D_r4.md) (146)–(148) 中的整数和，给出能放回 [第三轮](./route_D_r3.md) (125) 的带符号分解。下列论证只使用给定的一个充分大偶数 \(N\)、Dirichlet GRH 及前稿已列的公开输入。这里不以正文其他部分对高命中个数的处理为前提。

## A　精确结论

沿用 \(M=\sqrt N,\ L=\log N,\ I=[3M/4,4M/5]\)，\(q\in\mathcal Q=\{q\in I:\mu^2(q)=1,\ (q,N)=1\}\)。对 \(0<\alpha<\beta<1/2\) 以及固定正整数 \(t\)，取正文 §2.2 的 \(\mathcal P_j,J(v), E_t(v)=1_{|J(v)|<3t}\)。记 \(\mathcal B_0=\bigcup_j\mathcal P_j\)，它覆盖 \((\exp(L^\alpha),\exp(2^B L^\alpha)]\) 内所有不除 \(N\) 的素数，其中 \(B=\lfloor(\beta-\alpha)\log L/\log 2\rfloor\)。允许把 \(E_t\) 在两支上换成任意两个依赖命中区段集合、绝对值至多 1 的函数。以下关于稀疏度的数值只给原来的 \(E_t\) 或在其支撑上的权。

取
\[
 \beta<\beta'<\gamma<1-\delta<1,\qquad
 U=\exp((\log L)^3),\quad V=\exp(L^{\beta'}),\quad Z=\exp(L^{1-\delta}).
\]
在 \((\exp((\log L)^4),Z]\) 中另选一段
\[
 \mathcal P=\{p\text{ 素数}:\exp(L^\gamma)<p\le Z,\ p\nmid N\},\qquad
 G(v)=1_{\exists p\in\mathcal P,\ p\mid v}.
\]
写 \(G_k=G(k),\ G_d=G(d)\)，用逻辑联结词连接这些条件。留出 \(\beta'<\gamma\) 的间隔有实际用途。粗区段的容斥可能把模数增大到 \(MV\)，所选的每个辅助素数均大于 \(V^C\) 对任意固定 \(C\) 成立。因而本附录的“无标记”专指没有命中 \(\mathcal P\)，仍保留粗区段条件。若不加任何粗区段条件，可直接用完整的 \((\exp((\log L)^4),Z]\) 作辅助带，详见 §H。

下面 \(T_q(X,Y,W;\mathcal D)\) 依次表示 \(k,d,\ell\) 上三支权的和，默认同时保留 \(E_t(k)E_t(d)\)。精确定义是
\[
 T_q(X,Y,W;\mathcal D)=
 \sum_{\substack{qk+d\ell=N,\ d,\ell\in I,\ d\ell\le y_q\\
             (d\ell,N)=1,\ (k,qN)=1,\ \mathcal D}}
 E_t(k)E_t(d)\,X(k)Y(d)W(\ell).
 \tag{A1}
\]
省略 \(\mathcal D\) 即不再附加条件。\(F_q^{00}(y_q)=T_q(\mu,\mu,\Lambda)\)。记 \(X_q\doteq Y_q\) 表示对任意固定 \(A>0\) 有
\[
 \sum_{q\in\mathcal Q}\max_{y_q<N}|X_q-Y_q|\ll_A N L^{-A}.
\]
证明可等价地取任意 \(|\beta_q|\le1\) 及任意独立的 \(y_q\)，对 \(\sum_q\beta_q(X_q-Y_q)\) 作估计。所有 \(\doteq\) 均在这个意义下，不主张每个模数都有任意对数节省。

取下列固定分解，\(1\) 为常数函数，星号为 Dirichlet 卷积。
\[
 \begin{array}{ll}
 \mathcal M_1=-1*\mu_{\le U}*\mu_{\le U},&
 \mathcal M_2=1*\mu_{>U}*\mu_{>U},\\
 \mathcal L_1=\mu_{\le U}*\log-1*\mu_{\le U}*\Lambda_{\le U},&
 \mathcal L_2=1*\mu_{>U}*\Lambda_{>U}.
 \end{array}
 \tag{A2}
\]
由 \(1*\mu=\mathbf1_{\{1\}}\) 及 \(1*\Lambda=\log\)，在 \(n>U\) 上分别有 \(\mu=\mathcal M_1+\mathcal M_2,\ \Lambda=\mathcal L_1+\mathcal L_2\)。以下用 \(K_i,D_i\) 指 \(\mathcal M_i\) 分别作用在 \(k,d\) 上。\(k\in[0.45M,0.584M]\) 自动成立。

**主结论【已证，部分约化】。** 有
\[
\boxed{\begin{aligned}
 F_q^{00}(y_q)\ \doteq\ &
 T_q(K_2,D_2,\mathcal L_2;G_k\lor G_d)\\
 &+T_q(\mu,\mu,\Lambda;\neg G_k,\neg G_d)\\
 &+T_q(K_1,\mu,\Lambda;G_k,\neg G_d)\\
 &+T_q(\mu,D_1,\Lambda;\neg G_k,G_d).
\end{aligned}}\tag{A3}
\]
第一项在两种标记同时命中时只算一次。第二项保留四个真实 Möbius 符号在二次式中出现的可能性。第三、四项恰是自由因子只在自己有标记而另一支没有时留下的两个修正。四项合在一起给出上述精度的约化，不能把其中某个修正仅凭稀疏度删去。

设
\[
 \sigma=\beta-\alpha,\qquad \rho=\sigma+1-\delta-\gamma.
\]
对原 \(E_t\)，(A3) 右边第二、三、四项的**逐模逐截点**上界依次为
\[
 M L^{-2\rho+o(1)},\qquad
 M L^{-\rho-\sigma+o(1)},\qquad
 M L^{-\rho-\sigma+o(1)} . \tag{A4}
\]
在完整端点的第二项，每个解取绝对值，再删去第三轮 (125) 的三个物理近对角，所得二次总量仍是 \(M^3L^{-4\rho+o(1)}\)。这是恢复完整频率后的物理量。它不给带符号和或截断频率和的下界。

## B　共同约定、截断和误差控制

### B.1　固定矩与逐模移动的上限

这里所有算术系数和所引入的分解重数，均由 \(L^C\) 乘若干固定次幂的除数函数控制。求和按 \(q,k\) 遍历时，\(d\ell=N-qk\) 的重数不超过 \(\tau(N-qk)\)。按 \(d,\ell\) 遍历时同理。对任何固定 \(j\)，
\[
 \sum_{0<qk<N}\tau(qk)^j\tau(N-qk)^j
 \ll NL^{C_j}.
 \tag{A5}
\]
按乘积合并后用 Cauchy 和 \(\sum_{n\le X}\tau(n)^r\ll_r X(1+\log X)^{2^r-1}\) 即可。后一式来自素数幂上 \(\tau^r\le\tau_{2^r}\) 及调和和。因此，投影到 \(q,k\) 或 \(d,\ell\) 平面后仅 \(O(NL^{-B_0})\) 个格点的支撑，按 Cauchy 至多损失固定对数幂。根据目标精度先取 \(B_0\) 足够大。

具体地，某一支自由时，把另外三个变量各分成长 \(\asymp M/L^{B_0}\) 的小格（首尾允许截短）。在所在小格内用格中心计算自由变量和 \(d\ell\)，\(y_q\) 也按宽 \(N/L^{B_0}\) 分组并吸入 \(q\) 权。由于 \(q,d,\ell\) 的分母至少为正常数乘 \(M\)，自由变量的误差 \(O(M/L^{B_0})\)，乘积的误差 \(O(N/L^{B_0})\)。把所有格的误差一次合计，截点差仅有 \(|qk-(N-y_q)|\ll N/L^{B_0}\) 的 \(O(N/L^{B_0}+M)\) 个 \((q,k)\)。任一 \(d,\ell,k\) 边缘则分别按 \(d,\ell\) 或 \(q,k\) 计数。可先将自动的 \(k\) 区间放宽为 \([0.44M,0.59M]\) 并将自由支的边缘放宽常数倍格宽，保证所有参与误差的变量仍为正常数乘 \(M\)。自由支有对数权时可冻结在中心，误差 \(O(L^{-B_0})\)。格内施加固定区间裁剪的代价是固定对数幂，后续任意对数幂小的估计均可预留。两支同时自由而对其中一个作 Poisson 时，只需把 \(y_q\) 和另一个因子按格分组，将 \(d\ell\le y_q\) 改为被 Poisson 变量的固定区间，不必冻结被 Poisson 支的对数。

对 \(s\mid(q,k)\) 的互素容斥可截在 \(s\le U\)，大项计数 \(\ll N\sum_{s>U}s^{-2}\ll N/U\)。若 \(s\mid k,\ s\mid q\) 中 \(k\) 被更小的因子 \(v\mid k\) 代替，尾界相同。对 \(f\mid(n,N)\) 且 \(n\) 整除 \(d,\ell\) 或 \(k\) 之一的容斥，\(f>U\) 的尾用
\[
 \sum_{f\mid N,\ f>U}\frac1f
 \le U^{-1/\log L}\prod_{p\mid N}(1-p^{-1+1/\log L})^{-1}
 \ll \exp(-(\log L)^2)L^{O(1)} .
 \tag{A6}
\]
此处及以下，产品对 \(N^{O(1)}\) 大小的任意正整数都成立。对 \(p\le L^2\) 有 \(p^{1/\log L}\le e^2\)，用素数倒数和即可，对 \(p>L^2\) 按素因子数 \(O(L)\) 估计。尾部的重数仍由 (A5) 吸收。

### B.2　保留命中区段信息的短容斥

令 \(\mathcal S\) 为 \(\mathcal B_0\)、\(\mathcal P\) 或它们的并。一个由 \(\{p\in\mathcal S:p\mid n\}\) 确定、绝对值至多 1 的函数 \(H(n)\) 可有限反演为
\[
 H(n)=\sum_{\substack{a\mid n,\ \mu^2(a)=1\\ p\mid a\Rightarrow p\in\mathcal S}} c_a,
 \qquad |c_a|\le 2^{\omega(a)}.
\]
这是对子集作包含排除。截到 \(\omega(a)\le J_0=\lceil C_A\log L\rceil\) 后，误差支撑在至少 \(J_0\) 个不同素数命中的位置，且所有截断和的模不超过 \(3^{\omega(n)}\ll\tau(n)^2\)。这样的 \(n\le M\) 个数至多
\[
 M\left(\frac{\mathrm e\sum_{p\in\mathcal S}1/p}{J_0}\right)^{J_0}.
\]
取 \(C_A\) 足够大即能付出 (A5) 的损失。截断后均有 \(a\le Z^{J_0}=N^{o(1)}\)，若只有粗区段则 \(a\le\exp(L^\beta J_0)\le V\)。特别地，以下在短波投影前先对真实整数和截断。截断误差由 (A5) 估计，不乘以投影维数。

标出 \(v=pw,\ p\in\mathcal P\) 时，用
\[
 \mu(v)G(v)=-\sum_{\substack{v=pw,\ p\in\mathcal P\\p\nmid w}}
                 \frac{\mu(w)}{1+\omega_{\mathcal P}(w)},\qquad
 \omega_{\mathcal P}(w)=\#\{p\in\mathcal P:p\mid w\}.
 \tag{A7}
\]
若 \(v\) 非平方自由，右边每个保留项的 \(\mu(w)\) 都为零。可忽略所有 \(p^2\mid v,\ p\in\mathcal P\)，因为这种 \(v\le M\) 只有 \(O(M\exp(-L^\gamma))\) 个。此后可撤去 \(p\nmid w\)，或保留它。对 \(D_1\) 有 \(D_1(pw)=D_1(w)\)，因为 \(p>U^2\)。因此在标出的 \(D_2(d)\) 上用 \((-\mu(w)-D_1(w))/(1+\omega_{\mathcal P}(w))\)，误差同样可略。标记后的 \(E_t(v)=E_t(w)\)。在 \(w\) 上截断包含排除时，\(w\mid v\)，过多命中仍推出 \(v\) 命中过多，故 (A5) 仍有效。

### B.3　小分母振荡的控制

使用 [第三轮](./route_D_r3.md) (43) 的 GRH 推论。对模数、互素限制和高度均为 \(N^{O(1)}\)，区间 \(\mathcal I\subset[1,Y]\)，有
\[
 \left|\sum_{\substack{u\in\mathcal I\\(u,E)=1}}\mu(u)\chi(u)u^{i\xi}\right|
 \ll N^{o(1)}\sqrt Y.
 \tag{A8}
\]
若还有限制 \(s\mid u,\ s=N^{o(1)}\)，以及在 B.2 已截断的因子 \(H(u)\)，仍可用右侧。对每个短 \(a\)，令 \(u=[a,s]j\) 并保留 \((j,[a,s])=1\)，非平方自由的最小公倍数贡献零。所有 \(a\) 的项数及其系数合计仅 \(N^{o(1)}\)。模 \(t_0=N^{o(1)}\) 的任意 1 有界单位类权可按角色分解而只损 \(N^{o(1)}\)。若需要任意加性波 \(e(cu/t_0)\) 而 \(u\) 不必为单位，先按 \((u,t_0)\) 分组并约分，所得额外开销同样允许。

对 \(pw\) 的区间限制，必要时先以整数半端点 \(x\) 写
\[
 1_{pw<x}=\tfrac12+\frac1\pi\int_{N^{-30}}^{N^{30}}
       \sin(\xi\log(x/(pw)))\,\frac{d\xi}{\xi}+O(N^{-27}).
\]
这是截断正弦积分，因 \(|\log(x/(pw))|\gg N^{-1}\) 可一次分部积分。积分系数一范数 \(O(L)\)，新增虚幂不影响 (A8) 或除数固定矩。

## C　跨两侧的两个自由因子

**引理 C【已证】。** 设 \(\mathcal D\) 为 \(G_k,G_d\) 两个条件的任意布尔组合。对任意固定的除数有界单支权 \(Y,W\)，即绝对值至多 \(L^C\tau(n)^C\)，有
\[
 T_q(K_1,D_1,W;\mathcal D)\doteq0,\qquad
 T_q(K_1,Y,\mathcal L_1;\mathcal D)\doteq0 . \tag{A9}
\]
这里 \(Y,W\) 可随 \(N\) 变化，但不另行依赖 \(q\)。

两式统一写作 \(qk+y z=N\)，\(y,z\) 代表 \(d,\ell\) 中较自由的 \(z\) 及余下的 \(y\)。\(k\) 上短因子 \(r=u_1u_2,\ u_i\le U\)，系数 \(-\mu(u_1)\mu(u_2)\)。\(z\) 上短因子 \(r'\le U^2\)，自由权为 1 或 \(\log(z/r')\)。把 \(\mathcal D\) 分成至多四个矩形。用 B.2 展开 \(k\) 上的指示为 \(a\mid k\)，若 \(z=d\) 再展开 \(b\mid z\)，若 \(z=\ell\) 则 \(b=1\)，\(d\) 上的指示留在 \(Y\) 内。因 \((a,r)=(b,r')=1\)，可令 \(k=ar v,\ z=br' w\)。

保留 \((ar,qN)=(ybr',N)=1\)，对 \((v,q)=1\)、\((w,N)=1\) 各作 \(e\mid(v,q),\,f\mid(w,N)\) 的容斥，按 B.1 可截至 \(U\)。由于 \((yz,N)=1\) 推出 \((k,N)=1\)，不需要另加一重容斥。写 \(v=ev',w=fw'\)，设
\[
 h_1=qare,\qquad h_2=ybr'f.
\]
有 \((h_1,N)=1\)，故非空必有 \((h_1,h_2)=1\)。保留 \(f\mid N\) 十分重要，\(h_2\) 不必与 \(N\) 互素。固定 \(q,y\) 后 \(w'\equiv N\bar h_2\bmod h_1\)，由 \(y,z\in I\) 保证 \(k>0\)。按 B.1 令 \(z\) 的截点固定。取 \(\kappa=0.001\)，平滑其端点至 \(O(MN^{-\kappa})\) 宽，按 \(y,z\) 计数总损失 \(O(N^{1-\kappa+o(1)})\)。把 \(z\) 的自由权放入光滑函数 \(W_0(z/M)\)，其 \(j\) 阶导数 \(O_j(L N^{j\kappa})\)。对 \(w'\) 用 Poisson，得
\[
 \frac{M}{h_1br'f}\sum_{\nu\in\mathbb Z}
  \widehat W_0\left(\frac{\nu M}{h_1br'f}\right)
  e(\nu N\bar h_2/h_1).
 \tag{A10}
\]
这里 \(\widehat W_0(x)=\int W_0(u)e(-xu)\,du\)。

**零频。** 不能先对 \(u_1,u_2\) 取绝对值。固定其余参数后，它们各自只带 \((u_i,qNh_2)=1\) 和 \(1/u_i\) 的限制及原符号。注意是否互素的 \(q,y\) 条件不随 \(u_i\) 改变，依赖 \(u_i\) 的恰由上述限制承担。对任意 \(E\le N^{O(1)}\)，
\[
 \left|\sum_{u\le U,(u,E)=1}\frac{\mu(u)}u\right|
 \ll \exp(-(\log L)^2)L^{O(1)} . \tag{A11}
\]
确实，无互素条件时由 GRH 下 \(1/\zeta\) 的区间求和、分部求和与 \(1/\zeta(1)=0\) 得 \(O(U^{-1/4})\)。这里用 \(U\) 本身作 (A8) 的大参数。加入互素条件以 \(\mu*1_{n\mid E^\infty}\) 表示，后者的第二因子指素因子全除 \(E\) 的整数。取 \(\epsilon=1/\log L<1/4\)，用 \(U^{-\epsilon}\prod_{p\mid E}(1-p^{-1+\epsilon})^{-1}\) 即得 (A11)。其他短变量均带各自的调和权，例如 \(\sum_a|c_a|/a\le\prod_{p\in\mathcal B_0\cup\mathcal P}(1+2/p)\ll L^{O(1)}\)，\(b\) 同理。\(q,y\) 的总损失由 \(M\sum_q q^{-1}\sum_{y\in I}L^C\tau(y)^C\ll NL^{O(1)}\) 控制。零频可略。

**非零频。** 可截至 \(|\nu|\le N^{2\kappa}\)，因 \(h_1br'f/M=N^{o(1)}\)，尾由多次分部积分吸收。使用 [第一稿](./route_D_proofs.md) (5) 给出的 Bettin–Chandee 双线性界。对两个长度 \(X,Y=N^{1/2+o(1)}\)，逐点 \(N^{o(1)}\) 的独立系数，非零整数 \(\vartheta\)，相位 \(e(\vartheta\bar m/n)\)，互素和界为
\[
 N^{0.975+o(1)}(1+|\vartheta|/(XY))^{1/2}. \tag{A12}
\]
本式来自该界的 \((XY)^{7/20}(X+Y)^{1/4}\) 及 \((XY)^{3/8}(X+Y)^{1/8}\) 两项乘以系数二范数的积。固定所有短参数后两变量为 \(h_2,h_1\)，\(\widehat W_0\) 因子只依赖 \(q\) 一侧，互素约束已如上处理。取 \(\vartheta=\nu N\)，计入频率数及全部 \(N^{o(1)}\) 个小参数组合，合计 \(O(N^{0.975+3\kappa+o(1)})\)。这证明 (A9)。

## D　从对面的标记分出长变量

**引理 D【已证】。** 有
\[
\begin{aligned}
 T_q(K_1,\mu,\Lambda;G_d)&\doteq0,\\
 T_q(\mu,D_1,\Lambda;G_k)&\doteq0,\\
 T_q(\mu,Y,\mathcal L_1;G_k)&\doteq0
\end{aligned}\tag{A13}
\]
其中第三行 \(Y\) 允许任意如引理 C 的单支权，包括 \(D_2\)。注意第一行对 \(k\)、第二行对 \(d\) 仍有 \(E_t\)，但不能直接在该支另加 \(\neg G\) 的扩展容斥。

### D.1　色散引理的参数与投影

采用 [第三轮](./route_D_r3.md) §15.3 的 (103)–(105)，把其短参数上界 \(U\) 换成 \(V\)，取 \(R=V^{100}\)。这里 \(P_1\asymp MP_0,\ K_1'\asymp M/P_0,\ H\asymp Mh_0,\ 1\le h_0\le V^3,\ \exp(L^\gamma)/2\le P_0\le Z\)。\(K_1'\) 是本段区间长度参数。对三个独立的除数有界权，
\[
 \sum_{\substack{h\sim H,w\sim K_1'\\(h,N)=1}}
 \lambda_h\alpha_w\sum_{\substack{z\sim P_1\\z w\equiv N\bmod h}}\gamma_z
\]
可替换为
\[
 \sum_{\substack{h,w\\(h,N)=1,\ (h,w)=1}}
 \lambda_h\alpha_w\frac{P_1'}h
 \sum_{t_0\mid h,\ t_0\le R}\ \sum_{c\bmod t_0}^{*}
 C_{c,t_0}e(cN\bar w/t_0),
 \quad \sum_{c,t_0}|C_{c,t_0}|\ll R L^{O(1)} ,
 \tag{A14}
\]
其中 \(P_1'\) 是完整 \(z\) 区间内的整数个数。误差至多
\[
 NL^{O(1)}
 \left(R^{-1/2}+R\sqrt{H/P_1}+R^2H/P_1\right)+N^{0.991}.
 \tag{A15}
\]
说明参数替换为何有效。小分母 Gram 矩阵的行和误差 \(O(R^4/P_1)\) 仍为幂次小，投影余项在分母 \(\le R\) 的波上精确为零。色散平方的零频仍为 \(O((K_1'/H)(P_1^2/R+P_1H)L^{O(1)})\)，非零频对角按 \(h\mid N-zw\) 及 (A5) 估为 \(O(R^2NL^{O(1)}+N^{1/2+o(1)})\)。非对角互反所需的全部长度比、公共因子、分组数除显式截频 \(N^{0.0001}\) 外仍为 \(N^{o(1)}\)。故第三轮同一 (A12) 计算给出 (A15)。这里 \(P_0/V^C\to\infty\) 对一切固定 \(C\) 成立，误差再乘 \(V^{10}\) 仍可略。

三行中 \(\alpha_w\) 都含 \(\mu(w)\)，另带与 \(N\) 互素、至多一个 \(s\mid w,\ s\le U\) 的限制，虚幂及 B.2 **预先截断**的区段权和标记分母。故固定 \(h,t_0,c\) 后，(A14) 内 \(w\) 和由 (A8) 至多 \(N^{o(1)}\sqrt{K_1'}\)。投影主项的总量是
\[
 \ll N^{o(1)}P_1\sqrt{K_1'}=N^{3/4+o(1)}.
\]
这里可以将 \((w,h)=1\) 并入 (A8)，逆元波只依赖 \(w\bmod t_0\)。此法直接使用短支 \(w\) 的 Möbius 符号，不需要先证明 \(z\) 系数在小模数上分布。

### D.2　三种代入与互素条件

1. 第一行按 \(d=pw\) 标记，\(p\sim P_0\)。\(k\) 上写 \(k=arv\)，\(a\le V\) 来自 \(E_t(k)\)，\(r=u_1u_2\) 来自 \(K_1\)，\((a,r)=1\)。保留 \((ar,qN)=1\) 及 \((pw\ell,N)=1\)。只须对 \((v,q)=1\) 展开 \(e\mid(v,q),e\le U\)。置
\[
 z=p\ell,\qquad h=qare,\qquad zw\equiv N\bmod h .
\]
有 \(h_0=are\le V^3\)，固定 \(a,r,e\) 后 \(\beta_q\) 在 \(h\) 一侧，\(e\mid q\) 也只在此侧。区间 \(pw\in I\) 及网格截断以 B.3 分离。没有 \(p\nmid q\) 或 \(p\nmid ar\) 的额外耦合需要处理，因为 \(p\mid z,(h,N)=1\) 时同余本身要求 \((p,h)=1\)。 
2. 第二行按 \(k=pw\) 标记，在 \(d\) 上写 \(d=arv\)，\(a\le V\) 来自 \(E_t(d)\)，\(r\) 来自 \(D_1\)。保留 \((ar\ell,N)=(pw,N)=(p,q)=1\)，对 \((w,q)=1\) 展开 \(s\mid(w,q),\ s\le U\)。置
\[
 z=qp,\qquad h=\ell ar,\qquad zw\equiv N\bmod h .
\]
在等式中 \((qk,N)=1\) 已推出 \((d\ell,N)=1\)。\(h_0=ar\le V^3\)。\(\beta_q,(p,q)=1,s\mid q\) 全在 \(z\) 一侧，\(s\mid w\) 在 \(w\) 一侧。
3. 第三行仍按 \(k=pw\) 标记，\(\ell=r v,\ r\le U^2\)，用第二行相同的 \(s\) 容斥，保留 \((dr,N)=(pw,N)=(p,q)=1\)，置
\[
 z=qp,\qquad h=dr,\qquad zw\equiv N\bmod h .
\]
此时 \(E_t(d),Y(d)\) 都在 \(h\) 一侧。自由权 \(\log(\ell/r)\) 可按 B.1 冻结。

三处都先按 B.1 对非自由变量作独立网格，标记后 \(pw\) 的格条件按 B.3 处理，完整二进 \(z\) 区间上以零延拓构造 \(\gamma_z\)。合并一项乘积所需重数至多 \(\tau(z)\)。进入 (A15) 的外层枚举只有短参数 \(a\le V,\ u_i\le U,\ e,s\le U\) 及固定对数幂个网格、分块，至多 \(V^{10}\)。\(w\) 上截断的容斥仍作为系数留在色散中，只在处理 (A14) 时才展开。由此得 (A13)。

## E　标记只在模数内时的色散

**引理 E【已证】。** 对 \(Y=\mu,D_1,D_2\)，有
\[
 T_q(\mu,Y,\mathcal L_1;\neg G_k,G_d)\doteq0 . \tag{A16}
\]
与 (A13) 第三行不同，此时 \(k\) 没有可移动的辅助素数。改为把 \(d\) 中的 \(p\) 留在同余模数内，再将其与另一份 \(p'\) 一起处理。

### E.1　先固定单位类，再放大

按 B.1 令 \(q,k,d\) 的区间互相独立。标记 \(d=pw\)，\(p\sim P_0\) 在 \(\mathcal P\) 内。按 B.2 处理 \(Y(pw)\)，保留 \((p,w)=1\)。写 \(\ell=r v,\ r\le U^2\)，对 \((q,k)=1\) 展开 \(s\mid(q,k),\ s\le U\)。因 \((qk,N)=1\) 推出 \((d\ell,N)=1\)，可保留 \((dr,N)=1\) 并在 \(v\) 上不再加互素条件。令
\[
 h=rw,\quad q=sx,\quad
 H=Mr/P_0,\quad X=M/s .
\]
分离 \(pw\) 的区间后，固定短参数及虚幂，待估计的是
\[
 \sum_{\substack{h\asymp H,x\asymp X\\(h,N)=1}}
 \lambda_h\beta'_x
 \sum_{\substack{p\sim P_0,\ k\in I_k\\
                 (p,h)=1,\ sxk\equiv N\bmod hp}}
     \gamma_p\alpha_k,\qquad I_k\subset[0.44M,0.59M].
 \tag{A17}
\]
\(\lambda_h\) 含 \(r\mid h\)、\(Y\) 的标记权、\(E_t(w)\)，除数有界。 \(\beta'_x\) 含原 \(\beta_{sx}\) 和对 \(q\) 的全部限制。 \(\gamma_p\) 是素数支撑、\(p\nmid N\) 的有界权。 \(\alpha_k\) 是 \(\mu(k)1_{s\mid k,(k,N)=1}\) 乘 B.2 已截断的 \(E_t(k)1_{\neg G_k}\)，除数有界且具有 (A8) 的小分母估计。这里必须先截断该因子再做平方。\((p,h)=1\) 因 \(p>r\) 等价于 \((p,w)=1\)。

固定非负光滑函数 \(\psi,\omega\) 在原来的 \(h/H,\ x/X\) 上至少为 1，\(\psi\) 支撑在正常数区间，\(\omega\) 支撑在 \([0.7,0.9]\)。可取统一的 \(\psi\)，因为 \(w=d/p\asymp M/P_0\)。由 Cauchy，(A17) 的模平方至多 \(HX L^{O(1)}\mathcal W\)，其中
\[
\begin{aligned}
 \mathcal W={}&\sum_{\substack{h\ge1\\(s,h)=1}}\psi(h/H)
 \sum_{a\bmod h}^{*}\ 
 \sum_{\substack{x\in\mathbb Z\\x\equiv N\overline{sa}\bmod h}}
 \omega(x/X)\\
 &\qquad\times
 \left|\sum_{\substack{p,k\\(p,h)=1,\ k\equiv a\bmod h\\
      (sk,p)=1,\ x\equiv N\overline{sk}\bmod p}}
     \gamma_p\alpha_k\right|^2 .
\end{aligned}\tag{A18}
\]
理由是原支撑上 \((h,N)=1\)，有解时 \((sxk,h)=1\)，从 \(x\) 确定唯一的 \(a=k\bmod h\)。先用唯一性写成单位类平方和，才依非负性放掉 \((h,N)=1\)。放大后的式子不再依赖这条唯一性。

### E.2　两种对角

展开 (A18)，记两份为 \((p,k),(p',k')\)。当 \(p=p'\) 时，因 \((p,N)=1\)，有 \(hp\mid k-k'\)。\(hp\asymp Mr\) 且 \(X\le M\)，固定 \(h,p,k\) 后 \(k'\) 及 \(x\) 各仅 \(O(1)\) 种。用 \(2|\alpha_k\alpha_{k'}|\le|\alpha_k|^2+|\alpha_{k'}|^2\)，合计
\[
 \ll H P_0 M L^{O(1)}\ll N r L^{O(1)}.
\]
当 \(k=k',\ p\ne p'\) 时有 \(hpp'\mid N-sxk\) 且 \(0<s x k<0.54N\)。固定 \(x,k\) 时，\(h,p,p'\) 的重数至多 \(\tau(N-sxk)^3\)。按 (A5) 并保留 \(sx\) 是整数可得 \(O(NL^{O(1)})\)。这两部分乘回 \(HX\) 并开根，相对 \(N\) 至多损 \(L^{O(1)}r/\sqrt{P_0}\)，足以支付 \(r,s\) 的所有枚举。

### E.3　零频

对 \(p\ne p',\ k\ne k'\)，在 \(x\) 上作 Poisson，模数为 \(hpp'\)。把零频按 \(1/(pp')\) 的权补到全部 \(p,p',k,k'\)，得到
\[
 \mathcal W_0=X\widehat\omega(0)
 \sum_{\substack{h\\(h,s)=1}}\frac{\psi(h/H)}h
 \sum_{a\bmod h}^{*}
 \left|\sum_{k\equiv a\bmod h}\alpha_k
         \sum_{p:(p,hk)=1}\frac{\gamma_p}p\right|^2 .
 \tag{A19}
\]
补入的 \(k=k'\) 项绝对值合计 \(\ll XM L^{O(1)}\)，补入的 \(p=p'\) 项使用的是 \(1/p^2\)。给定 \(h,k\) 对应 \(O(1+M/H)\) 个 \(k'\)，故后者合计
\[
 \ll X M L^{O(1)}(1+M/H)/P_0\ll NL^{O(1)} .
\]
此处没有把异素数的 Poisson 模数误用到真实的 \(p=p'\) 上。

在 (A19) 的 \(p\) 上用带权 \(1/p\) 的 Cauchy。交换 \(p,h\)，放掉 \((p,h)=1\)，把单位类扩至全部类，作有限 Parseval。写 \(F_p(\theta)=\sum_{(k,p)=1}\alpha_k e(\theta k)\)。则
\[
 \mathcal W_0
 \ll \frac XH L^{O(1)}
 \max_p\sum_{h\asymp H}\frac1h
             \sum_{j\bmod h}|F_p(j/h)|^2.
\]
每个分母为 \(t_0\) 的既约频率在此总权至多 \(O(1/t_0)\)。对 \(t_0\le R=V^{100}\)，(A8) 给 \(|F_p|\ll M^{1/2+o(1)}\)，这部分贡献至多 \(M^{1+o(1)}\)，已包括前面的 \(X/H\)。对 \(t_0\sim T>R/2\) 用间隔 \(\gg T^{-2}\) 的加性大筛以及 \(\sum|\alpha_k|^2\ll ML^{O(1)}\)，得
\[
 \mathcal W_0\ll
 \frac XH L^{O(1)}\left(M^2/R+HM\right)+M^{1+o(1)} .
\]
乘 \(HX L^{O(1)}\) 开根后为
\[
 \ll N L^{O(1)}(R^{-1/2}+\sqrt{r/P_0})+N^{3/4+o(1)} .
 \tag{A20}
\]

### E.4　非零频的精确互反

对不同素数固定 \(p,p'\)，记 \(b=spp'\)，取 Poisson 非零频 \(\nu\)。除掉 \(\psi\) 和独立权外，各项为
\[
 \frac{X}{hpp'}\widehat\omega\left(\frac{\nu X}{hpp'}\right)
 e\left(\nu N\left\{
    \frac{\overline{bk}}h
   +\frac{\overline{s k h p'}}p
   +\frac{\overline{s k' h p}}{p'}
 \right\}\right).
 \tag{A21}
\]
因 \(hpp'/X\asymp srP_0=N^{o(1)}\)，可截到 \(|\nu|\le N^{0.0001}\)，尾任意幂小。取 \(k>k'\)，另一侧相同。记
\[
 k=g a_1,\quad k'=g a_2,\quad (a_1,a_2)=1,\quad
 a_1-a_2=j h,\quad j\ge1,\quad g j\ll P_0/r.
\]
等式用到了 \((k,h)=1\)。这时将 [第一稿](./route_D_proofs.md) (9) 用在 \(bk,bk'\) 上，公共因子为 \(G=bg\)。取 \(G_1\) 是 \(G\) 中由 \(a_2\) 的素因子支撑的全部素数幂之积，\(G_2=G/G_1\)，并令
\[
 B_1=G_1 a_2,\qquad J_1=G_2 a_1 .
\]
有 \((B_1,J_1)=1\) 且
\[
 \frac{\overline{bk}}h
 \equiv\frac1{bk h}
   -\frac{\overline{J_1 h}}{G_1}
   +\frac{j\overline{B_1}}{J_1}
   -\frac{\overline{G_1 h a_2}}{G_2}\pmod1 . \tag{A22}
\]
先将 \(-\bar h/(bk)\) 按 \(G_1,J_1\) 分开，再用
\(j\bar B_1\equiv(a_1-a_2)\overline{G_1 h a_2}\bmod J_1\) 即得。模 1 的项按零处理。并不要求 \((k,p')=(k',p)=1\)。

固定 \(a_1,a_2\bmod G j\) 即固定 \(h\bmod G\)，因而决定 (A21) 后两项、(A22) 中模 \(G_i\) 的项、\((h,G)=1\)、\(G_1,G_2\) 的选择和各个局部互素限制。条件 \((a_1,a_2)=1\) 正由 \((B_1,J_1)=1\) 配合已固定的局部限制实施。 \(h=(a_1-a_2)/j\) 为整数，\((a_1 a_2,h)=1\) 自动成立。此时没有隐藏的联合算术权。

剩余非光滑相位是 \(e(\nu N j\bar B_1/J_1)\)，两个变量长度均为 \(N^{1/2+o(1)}\)，
\[
 \frac{|\nu|Nj}{(G_1M/g)(G_2M/g)}\ll N^{0.0001+o(1)} .
\]
光滑因子由 (A21) 的傅里叶振幅、\(\psi(h/H)\) 和 \(e(\nu N/(bk h))\) 组成。在 \(k/M,k'/M\) 上各微分至多一次，所有混合导数均为 \(O(N^{0.0002+o(1)})\)，因为 \(M/(g j H)=N^{o(1)}\)、\(N/(b M H)=N^{o(1)}\)，支撑上 \(h\asymp H>0\)。可在支撑外平滑延拓为零。二维分部求和后按 (A12) 估计。\(p,p',g,j\) 及固定的剩余类共 \(N^{o(1)}\) 种，频率数 \(O(N^{0.0001})\)。故 (A18) 的非零异素数非对角合计至多
\[
 N^{0.975+0.00005+0.0002+0.0001+o(1)}\ll N^{0.977}.
\]
乘回 \(HX L^{O(1)}\) 开根后为 \(O(N^{0.989+o(1)})\)。结合 E.2、(A20)，即使再付固定对数幂和 \(U^{O(1)}\) 个短参数仍可略。这证明 (A16)。在这一步，真正的符号作用在 (A19) 中 \(\mu(k)\) 的小分母和。若替成绝对值，常数波已经不能按这个预算处理。

## F　合并并放回远距离相关

先把 \(G_k\lor G_d\) 分成 \(G_k\) 和 \(\neg G_k,G_d\)。在这两个区域各自有
\[
 T_q(K_2,D_2,\mathcal L_1;\cdot)\doteq0 .\tag{A23}
\]
证明是把 \(K_2\) 展开为 \(\mu-K_1\)。含 \(K_1\) 的用 (A9)，含 \(\mu\) 的分别用 (A13) 第三行与 (A16)。同理，若把 \(D_2\) 换成 \(D_1\) 也成立。

在并集上作精确代数展开
\[
 \mu(k)\mu(d)=
 K_2(k)D_2(d)+K_1(k)\mu(d)+\mu(k)D_1(d)-K_1(k)D_1(d).
\]
第一项用 (A23) 把 \(\Lambda\) 换成 \(\mathcal L_2\)。第二项由 (A13) 第一行只留 \(G_k,\neg G_d\)，第三项由其第二行只留 \(\neg G_k,G_d\)。最后一项由 (A9) 消去。再加上两处均未标记的精确原和，即证 (A3)。

还有两种有用的写法。按 (A9)，第三项 \(T_q(K_1,\mu,\Lambda;G_k,\neg G_d)\) 可换成
\[
 T_q(K_1,D_2,\mathcal L_2;G_k,\neg G_d) .
\]
第四项 \(T_q(\mu,D_1,\Lambda;\neg G_k,G_d)\) 可换成
\[
 T_q(K_2,D_1,\mathcal L_2;\neg G_k,G_d) ,
\]
因为 (A9) 消去 \(K_1D_1\)，(A23) 的 \(D_1\) 版消去 \(\mathcal L_1\)。在完全双未标记区仍可展开 \(K_1+K_2,D_1+D_2,\mathcal L_1+\mathcal L_2\)。由 (A9) 至少消去 \(K_1D_1\) 与 \(K_1\mathcal L_1\)，保留
\[
 K_2D_2\mathcal L_2,\quad
 K_1D_2\mathcal L_2,\quad
 K_2D_1\mathcal L_2,\quad
 K_2D_2\mathcal L_1,\quad
 K_2D_1\mathcal L_1 . \tag{A24}
\]
特别是 \(D_1,\mathcal L_1\) 同在 \(d\ell\) 一侧的最后一项没有由跨侧 Poisson 消去。也不能以 \(\mathcal L_2(p)=0\) 推断原素数项小，实际贡献在卷积恒等式中转移到了合数。

**二次式的误差。** 记 (A3) 的四项之和为 \(\mathcal Z_q(y_q)\)。对任何上面出现的有限个原整数和 \(H_q\)，每个固定 \(j\ge1\) 都有
\[
 \sum_q\left(\max_{y_q}|H_q|\right)^j\ll M^{j+1}L^{C_j}.
 \tag{A25}
\]
这是因为固定 \(q\) 后先按 \(O(M)\) 个 \(k\) 估计第 \(j\) 次幂，另一支的分解重数至多 \(\tau(N-qk)\)，后用 (A5)。若 \(\Delta_q=\max_{y_q}|F_q^{00}-\mathcal Z_q|\)，则
\[
 \sum_q\Delta_q^2
 \le\left(\sum_q\Delta_q\right)^{1/2}
     \left(\sum_q\Delta_q^3\right)^{1/2}
 \ll_A M^3L^{-A}.
\]
结合 (A25) 和 Cauchy，得到
\[
 \sum_q|F_q^{00}(y_q)|^2=\sum_q|\mathcal Z_q(y_q)|^2+O_A(M^3L^{-A}).
 \tag{A26}
\]
与粗区段高命中部分的混合项也可同样替换。若正文已控制 \(F_q-F_q^{00}\) 的 (148) 形上界，则由正文 (147)，(125) 左侧所需的远距离相关估计等价于
\[
 \sup_{y_q<N}\sum_{q\in\mathcal Q}|\mathcal Z_q(y_q)|^2\ll_A M^3L^{-A}.
 \tag{A27}
\]
对目标中的每一精度 \(A\)，这里的 \(t=t(A,\alpha,\beta,\zeta)\) 取到使正文 (168) 达到该精度，不要求同一 \(t\) 对全部 \(A\) 有效。这里的四项是在求和以后共同平方，(A27) 仍是断点。若不调用正文的高命中结果，相应无条件的等价式在平方内加回 \(F_q-F_q^{00}\)。整段计算都先借 (147) 回到真实整数和，再对总和作替换，未在 \(b\) 已局部截断时强加 \(q\mid N-d\ell\)。

## G　双未标记下绝对值的实际损失

### G.1　逐模计数工具

本节固定 \(q\in\mathcal Q\)，令 \(\ell\) 在 \(I\) 中取不除 \(qN\) 的素数。使用 [第三轮](./route_D_r3.md) §23.1 的逆元素数和 (132)。若
\[
 Q'=q c,\qquad c\le M^{0.0025},\qquad
 Q'=Q_1Q_2,\quad Q_1\ \text{平方自由},\quad (Q_1,Q_2)=1,\quad
 Q_2\le M^{0.004},
\]
并且 \((mN,Q')=1\)，则对 \(m\ge1\) 有
\[
 \sum_{\ell}(\log\ell)
 \#\{u\in I/m:\ m u\ell\equiv N\bmod Q'\}
 =\frac{|I|}{m Q'}\sum_\ell\log\ell+O(M^{0.990+o(1)}).
 \tag{A28}
\]
这里 \(|I|=M/20\)。因 \(c<\ell,\ \ell\nmid q\)，逆元存在。把 \(I/m\) 的指示在模 \(Q'\) 上有限 Fourier 展开，零频取整误差 \(O(1)\)，非零频归一化系数 \(\ll1/|a|\)（中心代表元）。对 \((a,Q')>M^{0.01}\) 的系数按除数分组总一范数 \(O(M^{-0.01+o(1)})\)。其余约分后的模数介于 \(M^{0.989}\) 与 \(M^{1.0031}\) 之间，且非平方自由部分满足 (132) 所列上限。故 (132) 给 \(O(M^{0.9885+o(1)})\)。删去除 \(qN\) 的素数至多损 \(O(L^2)\)。

### G.2　含标记限制的逐模筛上界

令 \(\mathcal S_k,\mathcal S_d\subset\mathcal B_0\cup\mathcal P\) 为各自要避开的素数集合，删掉除 \(qN\) 的素数。对满足 \(k,d\) 限制的 (A1)，先在绝对值上将 \(|\mu|\) 放大为 1，并按
\[
 |\mathcal M_1(n)|\le\sum_{u_1,u_2\le U,\ u_1u_2\mid n}1
\]
处理短因子。设固定的短因子为 \(r\mid k,\ s\mid d\)，没有该限制时取 1。可预限 \((rs,qN)=(r,s)=1\)，因为原解必有 \((k,qN)=(d,qN)=(k,d)=1\)。丢掉其他互素条件及截点。对各自的禁用集合用偶数阶 \(J_0\asymp C_A\log L\) 的上界容斥。两支截断多项式均非负且逐点为上界，因为 \(\sum_{j=0}^{J_0}(-1)^j\binom vj=(-1)^{J_0}\binom{v-1}{J_0}\) 对 \(v>0\) 成立。

令 \(a\mid k,b\mid d\) 为两支容斥中的平方自由除数。若 \((a,b)>1\) 则矛盾于 \((ab,N)=1\) 和原等式。对互素的 \(a,b\) 在 (A28) 取 \(Q'=qra,\ m=sb\)，\(k=(N-d\ell)/q\) 的正性自动成立。\(r,s\le U^2\) 且 \(a,b\le Z^{J_0}=N^{o(1)}\)，满足 (A28)。补全主项的两支尾，由
\(\sum_{j>J_0}(\sum_{p\in\mathcal S_i}1/p)^j/j!\ll_A L^{-A}\)
控制，另一支绝对和至多 \(L^{O(1)}\)。合计给出上界
\[
 \frac{|I|}{qrs}\sum_\ell\log\ell\
 \prod_p\left(1-\frac{1_{p\in\mathcal S_k}+1_{p\in\mathcal S_d}}p\right)
 +O_A\left(\frac M{rs}L^{-A}+M^{0.990+o(1)}\right).
 \tag{A29}
\]
对 \(E_t(n)\)，枚举允许有素因子的至多 \(3t-1\) 个区段，其他区段全部禁用，得非负上界。选择数 \(\ll_t (1+\log L)^{3t}=L^{o(1)}\)。每个被允许的区段的素数倒数和 \(O(1)\)，除 \(qN\) 的被删素数因均大于 \(\exp(L^\alpha)\) 也只损 \(o(1)\)。素数倒数和的 Mertens 估计给
\[
 \sum_{p\in\mathcal B_0}\frac1p=\sigma\log L+O(1),\qquad
 \sum_{p\in\mathcal P}\frac1p=(1-\delta-\gamma)\log L+O(1).
\]
此处只需上下有界的加性误差，也可由 [第三轮](./route_D_r3.md) §§5、16 的欧拉乘积双边常数界对两个端点取对数相减。故每支只带 \(E_t\) 时付 \(L^{-\sigma+o(1)}\)，再带 \(\neg G\) 时付 \(L^{-\rho+o(1)}\)。两支的因子相乘有效，因为每个局部因子为 \(1-(1_{\mathcal S_k}+1_{\mathcal S_d})/p\)，与这两个一维因子的积相差 \(O(1/p^2)\)。通过
\(\sum_{u_1,u_2\le U}1/(u_1u_2)\ll(1+\log U)^2=L^{o(1)}\)
收回短因子。原和中的高次素数幂按固定 \(q,\ell\) 至多一个 \(d\)，总损失 \(M^{1/2+o(1)}\)。这就证明 (A4)。

还有一项单模推论。由同样的上界，不要求 \(\neg G\) 时 \(\max_y|F_q^{00}(y)|\ll M L^{-2\sigma+o(1)}\)。如果正文已处理高命中部分，则给出 \(M^3L^{-4\sigma+o(1)}\) 的二次总上界。该指数只来自已控制其补集后的剩余支撑。

### G.3　对真实的绝对量给上下界

令 \(\mathcal S=(\mathcal B_0\cup\mathcal P)\setminus\{p:p\mid qN\}\)。在 \(y_q=N-1\) 考察完全没有命中 \(\mathcal B_0,\mathcal P\) 的子集，\(k,d\) 均要求如此，自动包含于 (A3) 的第二项支撑内。令 \(\mathcal A_q\) 是这个子集上的真实逐解绝对总量，即保留 (A1) 全部互素条件，权为 \(\mu^2(k)\mu^2(d)\Lambda(\ell)\)。有
\[
\boxed{\begin{aligned}
 \mathcal A_q={}&
 \frac{|I|}q\sum_{\ell\in I}\Lambda(\ell)\,
 \frac{\varphi(q)}q\frac{\varphi(N)}N
 \prod_{\substack{p\nmid qN\\p\notin\mathcal S}}(1-2/p^2)
 \prod_{p\in\mathcal S}(1-2/p)\\
 &+O_A(M L^{-A}).
\end{aligned}}\tag{A30}
\]

证明按 [第三轮](./route_D_r3.md) §23.2 细化。先只留不除 \(qN\) 的素数 \(\ell\)。固定 \(q,d\) 时至多一个可能的 \(\ell\)，固定 \(q,k\) 时至多两个不同的素数 \(\ell\in I\) 整除 \(N-qk\)。先保留真实互素和筛选条件，然后对
\[
       e\mid(q,k),\quad f\mid(N,d),\quad h^2\mid d,\quad j^2\mid k
\]
作 Möbius 容斥。可以预限 \((hj,qN)=(h,j)=1\)，且 \(h,j\) 的素因子均不在 \(\mathcal S\)。这是先在原本合格的位置作平方自由筛，再扩展 \(e,f\) 两个互素条件，不在不合格的位置擅自使用预限。容斥 \(f\mid (d,N)\) 已保证求完后 \((k,N)=1\)。四个参数截在 \(T=M^{0.0005}\)。用固定 \(q\) 下 \(d\) 或 \(k\) 的倍数计数，\(e,f\) 大约数的倒数和至多 \(T^{-1}\tau(qN)\)，\(h,j\) 用平方倒数和。连同其他除数重数，尾为 \(O(M^{0.9995+o(1)})\)。

对 \(k,d\) 避开 \(\mathcal S\) 的条件用 B.2 的短容斥，令 \(a\mid k,\ b\mid d\)。截断错误先在真实整数和中估计。命中至少 \(J_0\) 个标记的 \(k\) 或 \(d\) 的个数至多 \(M L^{-B_1}\)，其中 \(B_1\) 可任意给定。每个 \(k\) 至多两个 \(\ell\)，每个 \(d\) 至多一个 \(\ell\)，而所有绝对重数最多是 \(\tau(k)^C\tau(d)^C\)。故在这个解集上任一固定次矩 \(\ll M L^{O(1)}\)，对 \(k,d\) 的除数权先用 Cauchy 分开即得。这样截断误差任意对数幂小，未把它乘上 \(T^4\)。

有 \((a,b)=1\)，用 (A28) 取
\[
 Q'=q e j^2 a,\qquad m=f h^2 b.
\]
原来的互素条件及预限保证 \((mN,Q')=1\)。因 \(q\) 平方自由，\(e\mid q\)，可把 \(e^2j^2\le M^{0.002}\) 取为 \(Q_2\)，其余部分 \((q/e)a\) 平方自由且与它互素。非零频及端点误差合计 \(\ll T^4 M^{0.990+o(1)}\)。补全零频的四个短参数尾和两支标记容斥尾，同 (A29)，只损固定对数幂。局部上 \(p\mid q\) 或 \(p\mid N\) 时分别由 \(e,f\) 贡献 \(1-1/p\)。其余素数在 \(\mathcal S\) 外禁止同时 \(p\mid h,j\)，给 \(1-2/p^2\)。在 \(\mathcal S\) 内禁止同时 \(p\mid a,b\)，给 \(1-2/p\)。补回全 \(\Lambda\) 总量所差 \(O(M^{1/2}L^2)\)，即得 (A30)。

因此每个 \(q\) 均有 \(\mathcal A_q=M L^{-2\rho+o(1)}\)，因为 \(\varphi(q)/q,\varphi(N)/N\gg1/\log L\)，\(N\) 为偶数且被筛的辅助素数都很大。由 (A4) 的实际逐解绝对值证明，允许 \(E_t\) 的少量粗区段命中后同样有这个双边量级。平方后对 \(q\) 求和，\(\#\mathcal Q=M L^{o(1)}\) 由 [第三轮](./route_D_r3.md) §20 使用的平方自由计数可知。按 (125) 去掉三个物理近对角，每个 \(q\) 仅损 \(O(MD_*L^2+M^{3/2+o(1)})\)，因为 \(d,\ell\) 各自能确定另一个变量，乘积近对角推出 \(|k_1-k_2|\ll D_*\)，每个 \(k\) 至多两个素数选择。这里 \(D_*=M/L^{A+10}\)。故剩下的真实物理逐解绝对二次量为
\[
 M^3 L^{-4\rho+o(1)} .\tag{A31}
\]
在 (A31) 中，两份的 \(b\) 频率都已完成正交。若先把每一项换成绝对值，就没有依据用第三轮的频率差带删减。式 (A31) 只说明恢复物理解之后逐解取绝对值的办法不足以满足任意负对数幂的目标。

## H　适用边界与未解处

若不附加任何粗区段条件，可令 \(\mathcal B_0=\varnothing,\ E_t\equiv1,\ V=U\)，把 \(\mathcal P\) 的下端改为 \(\exp((\log L)^4)\)，上端仍取 \(Z\)。因为 \(P_0\gg U^C\) 对任意固定 \(C\) 成立，且 \(Z^{J_0}=N^{o(1)}\)，B–F 原样适用。G 中相应取 \(\sigma=0,\rho=1-\delta\)。这给出在整个平衡块上不依赖正文高命中结果的 (A3)–(A4) 及双重未标记绝对质量公式。

在带 \(E_t\) 的做法中，(A3) 的第一项是 \(k,d\) 两侧分别出现 \(1*\mu_{>U}*\mu_{>U}\)，\(\ell\) 上出现 \(1*\mu_{>U}*\Lambda_{>U}\)，并有一个辅助标记的三支余项。其余三项在绝对值上已经比 \(M\) 省下明确的对数幂，但为达 (A27) 仍须利用它们的符号。尤其不能把 \(E_t(k)\) 和 \(G_k\) 同时按短容斥加入 (A13) 第一行的自由支，后者会把 \(h\) 的附加因子推到 \(Z^{J_0}\)，(A15) 中 \(H/P_1\) 未必再小。第三、四项的保留正对应这个范围缺口。

本附录引用的外部不等式沿用本目录前稿已经核对的版本，未另用新的分布假设或未发表定理。小分母消除真正使用了 \(\mu\) 的符号。Poisson 和格点计数使用未染色的完整整数类，(A28)–(A31) 另使用真实素数与平方自由支撑，不能由纯粹的卷积恒等式推广到任意完全积性染色。
