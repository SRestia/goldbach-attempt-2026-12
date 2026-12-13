# 同模两份反射的联合特征公式

本稿接 [F2_R4_energy.md](F2_R4_energy.md) 第 3 节。和那里删去小分母弧的路线并行，在真实等式上重新选核。保留两个反射、相反方向的 $k$、共同的特征、共同的实频率。所得 (M9) 只涉及模 $N$ 上接近满导子的非主特征，且是一个显式扣除对角的乘积。本稿未证明 (M9)。

## 1　从实际平方消去大公因子参数

固定 $H=\sqrt N,L=\log N,I,J,\mathcal Q$ 如 [F2_R4.md](F2_R4.md) §1。用 $C_y(m)$ 记能量稿的合并系数。约定 $O_*(H^3)$ 可达任意固定对数负幂。权有两种取法，$\lambda(k)=\mu(k)$，或 $\lambda(k)=\mu(k)1_{\Omega(k)=j}$，$j\ge1$ 固定。置
\[
 \mathcal V(y)=\sum_{q\in\mathcal Q}
 \left|\sum_{\substack{k\in J\\(k,qN)=1}}\lambda(k)C_y(qk)\right|^2 .
\]
按能量稿 (E1) 它的公共端点上确界就足够。首先删 $k_1=k_2$，费用 $O(H^2L^2)$。用能量稿 §3 对 $q$ 平方自由、$(q,k_i)=1$ 反演，固定
\[
 s_0,t_1,t_2,g\le T=L^{B_0},\qquad
 W=[s_0^2,t_1,t_2],\qquad D=Wg,\qquad (D,N)=1 .
\]
$g=(k_1,k_2)$，截断误差 $\ll H^3L^{O(1)}T^{-1/2}$；$B_0$ 按目标精度选。写 $k_2=gh a,k_1=gh b$，$h$ 是对 $(k_1/g,k_2/g)=1$ 的完整反演变量，$Y=H/(gh)$。定义
\[
 \begin{split}
 f_i(u)&=\mu(u)1_{u\in J/(gh)}1_{(u,ghN)=1}1_{t_i\mid ghu}\,\Delta(ghu),\\
 \Delta(k)&=1\quad\text{或}\quad 1_{\Omega(k)=j},\qquad
 c(m)=C_y(m)1_{D\mid m},\\
 \sigma&=\mu(s_0)\mu(t_1)\mu(t_2)\mu(h)\mu^2(gh)1_{(h,N)=1}.
 \end{split}
\]
全部求和只看 $Y\ge1$。由能量稿 §3 的整除判据，得到
\[
 \mathcal V(y)=
 \sum_{s_0,t_1,t_2,g,h}\sigma
 \sum_{\substack{a\ne b,\ a m_1=b m_2}}
 f_2(a) f_1(b)c(m_1)\overline{c(m_2)}
 1_{m_1/(gh b)\in I} +O_A(H^3L^{-A-3}).
 \tag{M1}
\]
尤其 $D\mid m_i$ 含的是 $g$，不能补上 $h$。$h$ 反演之后 $m_1/(gh b)$ 暂可非整数，只有对 $h$ 完成反演后才强制整数。

**完整 Möbius 权的额外节省。** 在 $\Delta=1$ 时可在 (M1) 先删
\[
 h>G=\exp((\log L)^3)
 \tag{M2}
\]
而误差 $O_*(H^3)$。固定 $g,t_i,s_0$，分 $h\asymp U$，固定 $a,b,m_i$ 后，$h$ 受几个区间、$(h,gabN)=1$、$t_1\mid ghb,\ t_2\mid gha$ 限制。若 $\mu(g)\ne0$，实际符号为 $\mu(h)$ 乘与 $h$ 无关的量。两条强制整除合成 $w\mid h,w\le T^2$，提出 $w$ 后至多增加与 $w$ 互素的条件。对任意 $F\le N^{O(1)}$，$\delta=1/\log L$，由 [F2_arcs.md (C3)](F2_arcs.md) 证明中的卷积及 $\sum_{v\le x}\mu(v)\ll x^{3/4}$，
\[
 \left|\sum_{n\le x,(n,F)=1}\mu(n)\right|
 \ll x^{1-\delta}\prod_{p\mid F}(1-p^{-1+\delta})^{-1}
 \ll x^{1-\delta}(\log L)^{O(1)} .
\]
最后一项分 $p\le L^2$ 与更大素数。故 $h$ 和是 $O_*(U)$。对 $Y_0=H/(gU)$，$a,b\asymp Y_0$ 的等式数至多
\[
 \ll \sum_{a,b\asymp Y_0}N(a,b)/Y_0\ll NY_0 L.
\]
这来自 $m_1$ 必是 $b/(a,b)$ 的倍数。乘回 $L^2$ 及 $h$ 和，再对各组相加即可。固定 $\Omega$ 时不作这一步，因为 $\mu(h)$ 的符号可能被锁死。

下文 $\Delta=1$ 时对删减后的 (M1) 在每一侧附加 $P^+(u)>P_0$，
\[
 P_0=\exp(100 L/\log L).
\]
此时 $Y\ge H/(TG)=N^{1/2-o(1)}$。对 $P_0$ 光滑的 $a$，式中解数至多 $O(N\tau(a))$，因为 $\sum_{b\asymp Y}(a,b)\ll Y\tau(a)$。能量稿 §5.1 同一 Rankin 证明给坏 $a$ 个数 $O_*(Y)$，常数 100 不影响 $\delta'\log Y\gg(\log L)\log\log L$，其中 $\delta'=(\log\log L)/(2\log P_0)$。用二次除数矩并求 $\sum_h 1/h$，总费 $O_*(H^3)$。$b$ 同理。以后 $f_i$ 包含此限制。固定 $\Omega$ 的情形不附加。

## 2　两个同时出现的整数等式

把 $1_{m_1/(gh b)\in I}$ 换为 $\Psi(m_1/(Hgh b))$，采用能量稿的对数坐标光滑化和实频率截断
\[
 \Psi(z)=\int_{|\xi|\le L^{B_2}} b_0(\xi) z^{i\xi}\,d\xi,\qquad
 \int |b_0|\ll L^{O_A(1)} .
\]
**平滑在 (M2) 前实施最方便**，即在有整数 $q$ 及未反演 $h$ 时实施，代价如 (E4) 前。此时 (M2) 的证明中 $h$ 多一个 $h^{-i\xi}$，分部求和只付固定对数幂。余下光滑尾和 $P_0$ 光滑数误差同前。取实偶光滑函数 $\rho$，支撑在 $(-1,1)$，$\rho(0)=1$。若 $am_1\equiv bm_2\bmod N$ 而两边不相等，因二者均 $\le YN\le HN$，有
\[
 H|\log(am_1/(bm_2))|\ge 1.
\]
所以有**精确**的检测
\[
 1_{am_1=bm_2}=
 1_{am_1\equiv bm_2\bmod N}\rho\big(H\log(am_1/(bm_2))\big).
 \tag{M3}
\]
该式与加法弧 (E4) 可各自使用，它们的局部频率没有逐点对应关系。令 $\widehat\rho(v)=\int_{\mathbb R}\rho(x)e^{-ivx}dx$，$\chi$ 遍历模 $N$ 的乘法特征。记
\[
 \begin{split}
 P_i(\chi,t)&=\sum_u f_i(u)\chi(u)u^{it},\qquad
 F(\chi,t)=\sum_m c(m)\chi(m)m^{it},\\
 \Pi(\chi,t,\xi)&=P_2(\chi,t)\overline{P_1(\chi,t+\xi)}
          -\sum_u f_2(u)f_1(u)u^{-i\xi},\\
 \mathcal J(\chi,t,\xi)&=\Pi(\chi,t,\xi)\,F(\chi,t+\xi)\overline{F(\chi,t)} .
 \end{split}
\]
本式中 $f_i,c$ 省略了固定整数下标。由 (M3)、所有变量与 $N$ 互素及反演得到
\[
 \boxed{\displaystyle
 \mathcal V(y)=
 \sum_{s_0,t_1,t_2,g,h}\sigma
 \int b_0(\xi)(Hgh)^{-i\xi}
 \frac1{2\pi H\varphi(N)}
 \sum_{\chi\bmod N}\int_{\mathbb R}
    \widehat\rho(t/H)\mathcal J(\chi,t,\xi)\,dt\,d\xi
 +O_A(H^3L^{-A-2}).}
 \tag{M4}
\]
减去的项完全对应 $a=b$。若不减，原始平方的真正对角虽小，反演后的每个单项却可能有大对角。把减法放在特征和及连续积分之内，上式仍然成立。特别 $k$ 为素数时，删对角后 $g=h=t_1=t_2=1$，因 $k<q<2k$，$k\nmid q$，且在 $h$ 反演后若 $gh>1$，只可能 $a=b=1$，扣除项使 $\Pi=0$。此时 $\Pi$ 在 $\xi=0$ 正是
\[
 \left|\sum_{p\in J,\ p\nmid N}\chi(p)p^{it}\right|^2
       -\#\{p\in J:p\nmid N\}.
 \tag{M5}
\]
两个 $F$ 均为 $N-d\ell$ 的同一条和，且在同一特征、相距至多固定对数幂的频率上评价。这里没有把 $F$ 和 $P$ 当成独立变量。

## 3　统一的混合均值

小写 $s$ 表示整除 $N$ 的导子。固定 $s$ 后把导子恰为 $s$ 的特征投到模 $s$ 的原始特征，求正上界时可再加入全部模 $s$ 的特征。全部系数已含与 $N$ 互素的限制。对任意支撑在 $1\le n\le Z'$ 的 $a_n$，$U\ge1$，有
\[
 \sum_{\chi\bmod s}\int_{-U}^U
       \left|\sum_n a_n\chi(n)n^{it}\right|^2dt
 \ll (sU+Z')\sum_n |a_n|^2.
 \tag{M6}
\]
证明同能量稿 (E6) 的末段。加 $|\log n-x|\le1/(2U)$ 的窗，窗内每个剩余类至多 $O(1+Z'/(sU))$ 个整数。特征正交、Cauchy、Plancherel 和窗宽 $1/U$ 即得。这里即使 $s$ 为合数也无额外对数。

固定任一 $\xi$ 及整数下标。以下正量上界适用于 $P_i(\chi,t+\xi')F(\chi,t+\xi'')$，$\xi',\xi''$ 可各自取 $0,\xi$。包括从 $\mathcal J$ 取绝对值后由 $2|zw|\le |z|^2+|w|^2$ 得到的两项。扣除项用 $|\sum f_2 f_1 u^{-i\xi}|\ll Y$ 及特征正交
\[
 \sum_{\chi\bmod s}|F(\chi,t)|^2\ll (s+N)NL^2.
\]
这个粗界在 $s$ 小时不够；此处应再用 (M6)，其积分版本为 $\ll(sU+N)NL^2$。

给任意 $U\ge1$，若不提取素数，组合 $um$，系数模长 $\le L\tau(um)$，得
\[
 \sum_{\chi\bmod s}\int_{-U}^{U}|\mathcal J(\chi,t,\xi)|\,dt
 \ll L^{O(1)}(sU+NY)NY.
 \tag{M7}
\]
当左侧用模 $s$ 特征时仍在系数中排除与 $N$ 不互素的数。由 $s=N$ 及 $\widehat\rho$ 的快速衰减，$|t|>HL$ 的尾在 (M4) 总费 $O_*(H^3)$。所有按 $Y$ 线性计的界对 $h$ 只付 $\sum 1/h\ll L$。因此下文只需 $U\le 2HL$。
## 4　非主特征上的关键分离

下面在 $s=N$ 取全部非主特征，或在固定 $s\mid N$ 只取非主的导子 $s$ 特征。对任意这样的集合 $\mathcal X_s$（视作模 $s$ 特征），有
\[
 \boxed{\displaystyle
 \sum_{\chi\in\mathcal X_s}\int_{-U}^{U}|\mathcal J(\chi,t,\xi)|\,dt
 \ll L^{C_*}NY
 \begin{cases}
 sU+N+NY/P_0,&\lambda=\mu,\\
 sU+N,&\Omega(k)=j .
 \end{cases}}
 \tag{M8}
\]
$C_*$ 可依赖 $B_0,B_2$ 和固定 $j$，与 $U$ 无关。对主特征暂不使用。

**完整权。** 从 $u$ 提出最大素数 $p>P_0$，写 $u=pv$，则 $p>P^+(v)$。$t_i/(t_i,gh)$ 强制整除 $v$，其余互素、平方自由等限制可独立分到 $p,v$。分 $p\sim P$，给 $v$ 先加 $v\ll Y/P$，用 $p/(P^+(v)+1/2)>1$ 在余因子侧放置半整数偏移，以 Perron 分离此条件及 $pv$ 的区间，截高 $N^{40}$，一范数费用 $L^{O(1)}$，所有未分离权均预先限于原变量可能范围的固定倍。若使用 $1/L$ 的实部，产生的实幂在支撑上有界。对非主 $\chi$，素数和由 [F2_arcs.md (C5)](F2_arcs.md) 部分求和统一为 $O(\sqrt P L^{O(1)})$，去掉 $ghN$ 的素因子只需 $O(L)$，该式高度如该文 §6.4 提至多项式。剩下 $v,m$ 的卷积长度 $O(NY/P)$，复幂中的 $t$ 以 $(vm)^{it}$ 出现，其余权独立于 $t,\chi$，模长 $\ll L\tau(vm)$。用 (M6) 再乘回 $P L^{O(1)}$ 得 (M8)。多次积分可用 Minkowski 或带绝对权的 Cauchy。扣除项用第 3 节的积分估计。

**固定 $\Omega$。** 先提出 $w=t_i/(t_i,gh)$，若 $(w,ghN)>1$ 或 $w$ 非平方自由则相应和为零。其余需要 $u=w v$，$v$ 平方自由、$(v,wghN)=1$、$\Omega(v)=j-\Omega(gh)-\Omega(w)$。当这个数非负，逐个非主 $\chi$ 有 $|P_i(\chi,t+\xi')|\ll_j\sqrt Y L^{O_j(1)}$。证明是把 $v$ 写成 $r'=j-\Omega(gh)-\Omega(w)$ 个有序互异素数的乘积后除以 $r'!$，在各倍区间上仅用半整数 Perron 分离乘积区间。用 $1-1_{p_i=p_j}$ 对每对位置作容斥。每个等值块若有 $b$ 个位置，就要估一个 $\chi(p)^b p^{ib\alpha}$ 的素数和，可能有有界的实幂。$b=1$ 用非主特征的 (C5)，剔除 $O(L)$ 个素数也满足同一带对数界。$b\ge2$ 用平凡界 $O(P)\ll P^{b/2}$，允许 $\chi^b$ 为主。各块的 $\prod P^b\ll_j Y/w$，倍段个数至多 $O_j(L^j)$。截高 $N^{40}$ 的分离误差由整数间距直接控制。空积、无解或极短区间均适用。于是只须对 $F$ 用 (M6)，即证第二行。这一步保留了 $k$ 为两不同素数且一大一小时的全部范围。

## 5　主特征和截短

对于 $\chi_0\bmod N$，一致于所有 $D\le T^5$、$(D,N)=1$ 及 $|t|\le 3HL$，有
\[
 |F(\chi_0,t)|\ll_\epsilon H^{3/2}N^\epsilon .
\]
以下给出包括锐截点的理由。将条件 $D\mid m$ 写成 $d\ell\equiv N\bmod D$，乘法特征展开，$(d\ell,N)=1$ 仍在权中。从而只需对 $\chi'\bmod D$ 的权 $\chi'(d\ell)$ 估计。用固定光滑窗 $\omega$，支撑在 $(.5,.7)$，在 $I\cdot I/N$ 上等于 1。对 $\omega(z)(1-z)^{it}$，$z=d\ell/N$，在 $\log z$ 上展开，Mellin 变换在 $|v|>10(1+|t|)$ 有任意固定次幂衰减，因相位导数的绝对值 $\gg |v|$；在内部 $L^1$ 范数 $\ll\sqrt{1+|t|}$，由 Plancherel。$d\ell\le y$ 另用半整数 Perron，高度 $N^{20}$。对 $\ell$ 先去掉真素数幂，费用 $\ll H^{3/2}L^2$。用 (C5) 将素数和分成主特征时的连续积分和统一的 $O(\sqrt H L^{O(1)})$。先将 Mellin 频率截至 $N^2$，余项由快速衰减任意省幂。$d$ 和由 (C4) 的固定多项式高度版本（[F2_R2.md (R3)](F2_R2.md)，提高移线截高）为 $\ll N^\epsilon\sqrt H$，故离散误差的总界 $\ll N^{2\epsilon} H\sqrt{1+|t|}$。实部 $1/L$ 的权按分部求和处理。主特征连续项则先还原两次反演，再对每个固定 $w=d x$ 求 $d$。精确的积分为
\[
 \int_{w\le y+O(1)} (N-w)^{it}
    \sum_{\substack{d\in I,\ w/d\in I\\(d,DN)=1}}\frac{\mu(d)}d\,dw ,
\]
其中上限取 Perron 的同一半整数。完整 Perron 对连续变量的尾可由
$\min(1,N^{-20}/|\log((\lfloor y\rfloor+1/2)/w)|)$ 积分，费用可忽略。内部 $d$ 和为 $O_\epsilon(N^\epsilon H^{-1/2})$，故得所述主特征估计（调小初始 $\epsilon$）。这里真素数幂只从原和扣一次，$\chi'$ 主时删去整除 $ND$ 的素数至多 $O(L)$ 个，已并入误差。

对 $P_i(\chi_0,\cdot)$ 用 (M6) 的模 1 情形，$|t|\le HL$ 上积分平方 $\ll (HL+Y)Y$，平移 $\xi$ 后同样。扣除项的积分费用 $\ll HLY$。故 (M4) 中主特征总计
\[
 \ll_\epsilon (H\varphi(N))^{-1} H^{3}H^2 N^\epsilon
 \ll_\epsilon H^2 N^{2\epsilon},
\]
调整 $\epsilon$ 吸收对数，留有固定幂省。

对非主特征，先在 (M8) 取 $s=N$，对 $|t|\le H/L^{B_3}$ 的费用为
\[
 \ll H^3 L^{C'}(L^{-B_3}+1/H+1/P_0).
\]
$C'$ 只依赖前面已选的参数。再对 $s\mid N$ 且 $s<N/G$ 作 (M8)，$U=HL$。总量与 $H^3$ 的比至多
\[
 \ll L^{C'+2}\left(
 \sum_{\substack{d\mid N\\d>G}}\frac1d
 +\frac{\tau(N)}H+\frac{\tau(N)}{P_0}
 \right).
\]
第一项用 (M2) 证明中的 Rankin 乘积为任意对数负幂。末项因 $\tau(N)\le\exp(4L/\log L)$ 足够小，这个粗界可把 $p\mid N$ 分成 $p\le \sqrt L$ 和更大两种。前者 $\log\tau$ 至多 $O(\sqrt L\log L)$，后者的指数之和 $\le2L/\log L$。因此取 $B_3$ 足够大得到如下精确结论。

## 6　剩余的中心化相关

\[
 \boxed{\displaystyle
 \sup_y\left|
 \sum_{s_0,t_1,t_2,g,h}\sigma
 \int b_0(\xi)(Hgh)^{-i\xi}
 \frac1{2\pi H\varphi(N)}
 \sum_{\substack{\chi\bmod N\\\operatorname{cond}(\chi)\ge N/G}}
 \int_{H/L^{B_3}<|t|\le HL}
 \widehat\rho(t/H)\,\Pi(\chi,t,\xi)
    F(\chi,t+\xi)\overline{F(\chi,t)}
 \,dt\,d\xi\right| \ll_A H^3 L^{-A}.}
 \tag{M9}
\]
给定 $A$，先在 (M1) 等式中选择 $B_0$ 和光滑过渡精度，再取 $B_2$，最后取 $B_3$。$G=\exp((\log L)^3)$，区间及其余整数下标完全按 §1。对完整 $\mu$ 权采用 (M2) 和 $P_0$，对固定 $\Omega$ 不采用。按 (M4)–(M8)，(M9) 等价于相应的局部真平方的全对数幂目标。若只保留一组 $s_0,t_i,g,h$ 并先取模，会提出更强的问题。由能量稿 (E3) 及主稿 (P6)，现有整个积分的有符号界分别为 $H^3L^{-2+\epsilon}$ 与 $H^3L^{-3+\epsilon}$，未得到任意负幂。

这里可再标明 $F$ 的实际振荡带。由于 $\chi(N-d\ell)=\chi(-1)\chi(d)\chi(\ell)$，对 $D\mid N-d\ell$ 展开特征并实施 §5 的两个反演后，$F$ 仅需 $\mu(d),\Lambda(\ell)$ 在同一特征 $\chi\chi'$、同一 Mellin 频率下的乘积。对 $t$ 在 (M9) 中、上述平滑窗支撑，$v/t\notin[-3,-.8]$ 的核由反复分部积分为 $O_J((|t|+|v|)^{-J})$，因驻点满足 $v/t=-z/(1-z)$。锐截点的 Perron 另有一个共用平移。可预先将公共 $y$ 的界以宽 $NL^{-B_4}$ 作光滑化，每个 $q$ 边界权 $\ll (1+HL^{-B_4})L$，取 $B_4$ 足够大，便可直接把截点写入光滑窗，导数损失固定次对数，振荡带无额外高频平移。应用这种变体应在 (M1) 前进行。两个实际素数和的 GRH 根号界，配合 (M6)，到 $s=N,U\asymp H$ 时只给对角尺度乘对数。缺的是扣除 (M5) 型对角后与两份 $F$ 保持同特征、同频率的抵消。

**状态。** (M1)–(M8) 及 (M9) 的归约在题给 GRH 下由上文推导。采用的输入只涉及能量稿第 3 节和上轮 [F2_arcs.md](F2_arcs.md) §2 及 §6.4 已证明的 GRH 估计，混合均值有自证。没有使用零点间距或关于相关的猜想。
## 7　扣掉对角并合并平方自由反演后的绝对值下界

固定 $k$ 为素数，取 $y=N-1$，使用原锐截点。$g=h=t_i=1$，只剩 $s_0$ 反演。记
\[
 \begin{split}
 F_r(\chi,t)&=\sum_{r^2\mid m} C_{N-1}(m)\chi(m)(m/N)^{it},\\
 W_\chi(t,u)&=\sum_{r\le T,(r,N)=1}\mu(r)F_r(\chi,u)\overline{F_r(\chi,t)},\\
 P_\chi(t)&=\sum_{p\in J,\,p\nmid N}\chi(p)(p/H)^{it},\\
 K(t,u)&=\sum_{p\in J,\,p\nmid N}(p/H)^{i(t-u)},\\
 R_\chi(t,u)&=P_\chi(t)\overline{P_\chi(u)}-K(t,u).
 \end{split}
\]
最后三行的 $p$ 限素数。取 $u=t+\xi$，则 $R_\chi W_\chi$ 正好是 (M9) 的 $(Hgh)^{-i\xi}\mathcal J$ 连同 $\sigma$ 对 $r=s_0$ 合并的值，因 $H^2=N$。素数权的负号出现两次。取 $\rho$ 非负、实偶，$\rho(0)=1$，支撑在 $(-1,1)$，从而 $\widehat\rho(0)>0$。用趋于区间指示的非负光滑过渡构造 $b_0$，则对某个固定 $c_0>0$，$|b_0(\xi)|\gg1$ 在 $|\xi|\le c_0$ 成立。事实上传入 Fourier 变换的函数在 $\log z$ 上一致有紧支撑，积分趋于 $\log(16/15)$，截频不影响原点邻域。

记 $\pi_N=\varphi(N)/N$，有对**每个充分大的偶数** $N$ 的下界
\[
 \boxed{\displaystyle
 \frac{1}{2\pi H\varphi(N)}
 \sum_{\substack{\chi\bmod N\\\operatorname{cond}(\chi)\ge N/G}}
 \int_{H/L^{B_3}<|t|\le HL}\!
 \int_{|\xi|\le L^{B_2}}
 \left|b_0(\xi)\widehat\rho(t/H)
 R_\chi(t,t+\xi) W_\chi(t,t+\xi)\right|\,d\xi\,dt
 \gg H^3\pi_N .}
 \tag{M10}
\]
下界已经在正频 $t\asymp H$ 及 $|\xi|\le c_0$ 内取得。与 (M9) 的差别只有最后一步把绝对值移入积分和特征求和。因 $\pi_N\gg1/\log L$，这与已证有符号上界 $H^3L^{-3+\epsilon}$ 至少相差 $L^{3-o(1)}$。此下界不使用 (141)，对象也有别于该式中的 $R_{q,d}$。

### 7.1　$W$ 的对角质量

令 $C=C_{N-1}$，$Z_N=NL\pi_N$。首先
\[
 \sum_{m}\mu^2(m)|C(m)|^2\gg Z_N,\qquad
 \sum_{r\le T,(r,N)=1}\sum_{r^2\mid m}|C(m)|^2\ll Z_N .
 \tag{M11}
\]
第二式因 $|C(m)|\le L$，可留一因子为 $\sum_{d\ell=N-m}\Lambda(\ell)$，仅计 $(d\ell,N)=1$。固定 $r,\ell$，若 $(r,\ell)>1$ 则无解。否则 $d$ 落在一个模 $r^2$ 的类且与 $N$ 互素，计数 $\ll H\pi_N/r^2+\tau(N)$。结合 $\sum_{\ell\in I}\Lambda(\ell)\ll H$ 得证，$T$ 为固定对数幂。

为证第一式，令 $\ell\in I$ 为不整除 $N$ 的素数。取 $(d,N)=1$，同时要求 $d$ 及 $m=N-d\ell$ 平方自由。对不整除 $N$ 的 $p\le U=(\log L)^3$，两个禁类 $d\equiv0,N\bar\ell\bmod p^2$ 不同。按 CRT 和 $a\mid N$ 容斥，$d\in I$ 的初筛计数为
\[
 |I|_{\mathbb R}\pi_N
 \prod_{\substack{p\le U\\p\nmid N}}(1-2/p^2)
 +O\!\left(\tau(N)\prod_{p\le U}p^2\right)\gg H\pi_N .
\]
$p\mid N$ 自动避开。对 $U<p\le H^{.4}$，逐个 $p$ 计两类的费用 $\ll H/U+H^{.4}=o(H\pi_N)$。对 $p>H^{.4}$ 的 $p^2\mid d$ 可继续数到 $\sqrt H$。$p^2\mid m$ 的大素数需合并 $\ell$ 再计，有 $O(N/H^{.4})$ 个可能的 $m$，每个至多 $\tau(N-m)\ll N^{o(1)}$ 个分解，故总量 $o(N\pi_N/L)$。由素数定理，删去 $d=\ell$ 后余下 $\gg N\pi_N/L$ 对。对这些对，$n=N-m$ 平方自由，故 $\ell$ 无真素数幂竞争，所有分解的 $\mu(d)$ 都等于 $-\mu(n)$。每个 $n$ 至多两个 $I$ 内的素因子，且 $|C(m)|\gg L$。即得下界。

此外
\[
 \sum_m |C(m)|^2\sum_{r>T,\ r^2\mid m}1
 \ll L^2 N/T=o(Z_N).
\]
以模 $N$ 全部特征作正交，因 $0<m<N$，不同 $m$ 无碰撞。对每个实 $t$ 因而有
\[
 \sum_\chi W_\chi(t,t)\gg\varphi(N) Z_N,\qquad
 \sum_\chi\sum_{r\le T,(r,N)=1}
       \big(|F_r(\chi,t)|^2+|\partial_t F_r(\chi,t)|^2\big)
 \ll\varphi(N) Z_N .
 \tag{M12}
\]
后一式用 $\log(m/N)=O(1)$。此前已把相位归一化，故导数没有 $L$ 损失。

取 $0<c<1$ 足够小，使 $|\widehat\rho(v)|\gg1$ 于 $[c,2c]$。在 $[cH,2cH]$ 积分 (M12)，第一式仍可只保留 $\operatorname{cond}(\chi)\ge N/G$。其余特征对绝对值的费用用 (M6) 及 (M11) 至多
\[
 \ll Z_N\sum_{\substack{s\mid N\\s<N/G}}(sH+N)
 =o(H\varphi(N)Z_N),
\]
如 §5。对长度 $\asymp H$ 的子区间同理。

### 7.2　短区间上的秩与正质量

取固定小 $\eta>0$，$\eta<c_0$。把上述正频区间截成恰好整数个长度 $\eta$ 的区间 $B$，只在一端损 $<\eta$。对每个保留的 $\chi,B$ 定义
\[
 Y_B=\int_B W_\chi(t,t)\,dt,\qquad
 Z_B=\int_B \sum_r (|F_r(\chi,t)|^2+|F'_r(\chi,t)|^2)\,dt .
\]
$Y_B$ 实，$|Y_B|\le Z_B$。由 (M12)，可取不依赖 $\eta,N$ 的小常数 $\delta>0$，保留 $Y_B\ge\delta Z_B>0$ 的区间后，$\sum_{\chi,B} Y_B\gg H\varphi(N)Z_N$。记向量 $\mathbf F(t)=(F_r(\chi,t))_r$，$W$ 为其配对，中间的对角矩阵范数 $\le1$。区间上
\[
 \|\mathbf F(t)-\mathbf F(v)\|\le\sqrt{\eta Z_B},\qquad
 \|\mathbf F(t)\|\le (1+\eta)\sqrt{Z_B/\eta}.
\]
第一条由微积分和 Cauchy，第二条取一个模长不超过均方根的点。取 $v\in B$ 使 $W_\chi(v,v)=Y_B/\eta$。故 $|W_\chi(t,u)-Y_B/\eta|\le2(1+\eta)Z_B$，选 $\eta$ 比 $\delta$ 足够小后，所有 $t,u\in B$ 都满足 $|W_\chi(t,u)|\ge Y_B/(2\eta)$。

最后，任意复函数 $P\in L^2(B)$ 都有
\[
 \int_{B^2}|P(t)\overline{P(u)}-K(t,u)|\,dt\,du
 \gg_\eta H/L .
 \tag{M13}
\]
证明为将 $B$ 平分为两半，取在这两半分别为 $z_1,z_2$ 的函数 $v$，其中 $|z_1|^2+|z_2|^2=1$ 且 $\int_B \overline v P=0$。以 $\overline v(t)v(u)$ 测试，秩一项消失，而 $K$ 项给
\[
 \sum_{p\in J,p\nmid N}
 \left|\int_B\overline v(t)(p/H)^{it}dt\right|^2
 \gg \eta^2\sum_{p\in J,p\nmid N}
     |\overline z_1+\overline z_2 e^{i(\eta/2)\log(p/H)}|^2 .
\]
这里用了长度 $\eta/2$ 上指数函数的积分模长 $\gg\eta$。在 $J/H$ 内取两个互相隔开的固定短区间，如 $[.46,.47],[.55,.56]$，各有 $\gg H/L$ 个合格素数。任选各一个，其对应的两个指数值相距 $\gg\eta$，所以二维矩阵两行 $(1,e^{i(\eta/2)\log(p/H)})$ 的最小奇异值 $\gg\eta$。不交配对即可证 (M13)。

现在在每个保留区间的 $B^2$ 上取 $P=P_\chi$，以 $u=t+\xi$ 作变量，Jacobian 为 1。合并 $W$ 的下界、(M13) 及 $b_0,\widehat\rho$ 的下界，再加总 $Y_B$ 并除以 $2\pi H\varphi(N)$，得到 $\gg (H/L) Z_N=H^3\pi_N$，即 (M10)。这说明在这个明确的联合表示里，即使先实施了真正的对角扣除，仍须在实频率或特征之间保留符号。

