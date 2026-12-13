# F1 第五轮分稿　累计条件、自适应列表及可抽取集合的极限

本文专看 F1_moments、F1_mirror、F1_R4_moment 的带选择、删积收缩和参数优化。沿用三稿证明中所需的条件（包括 Dirichlet GRH）。本轮已查 [Hughes 预印本，Remark 41](https://arxiv.org/pdf/2612.15815#page=43) 对混合时间的说明。该文固定平移部分的优先性与本地 $N$ 一致结论分开。本稿不以预印本为定理输入，其他前轮所列外部文献未在本分支重开。

## 1　结论

记 $L=\log N,\ r=\log L$。任取充分大的固定 $C$，其下限依所需对数精度 $A$ 和各尺度条件而定。对每个固定 $\alpha>2$，固定足够小的 $\Delta>0$，采用下述新的 $S(k)$。可用带中素数的对数从 $r^4$ 延伸到
\[
 U=\frac{\sqrt{Lr}}{\log r}.
\]
上端的 $\log r$ 可改成任意趋于无穷、对数为 $O(\log r)$ 的正因子。以下取上式。比第四轮的 $\sqrt L/r^4$ 增大了 $r^{9/2}/\log r$ 倍。这里说的是参与联合抽取的最大许可带，**不表示仅有上端带因子的 $k$ 可以获得节省**。

**已证稿，依赖前稿。** F1_moments (1) 的 $W(k)\ge K$ 可换成 $S(k)\ge Cr$，保留其中全部逐模截点及任意对数节省。F1_R4_moment (Q1) 的 $\max(V(d),V(k))\ge Cr$ 可换成 $\max(S(d),S(k))\ge Cr$。在相同的各项代价要求下，原先第四轮选择的阈值若为 $C_{\rm old}$，本稿可用 $C=C_{\rm old}(\log 2)/4$，不再另有四组的分配损失。

令
\[
 \Phi_\rho(s)=\int_{\log(1+\rho)}^\infty
       \frac{\rho e^{-s u}}{(1-e^{-u})^2}\,du,\qquad
 B_\rho=\int_0^1\log\Phi_\rho(s)\,ds \quad(\rho>1).
\]
任意 $\epsilon>0$，可依次取 $\alpha\downarrow2,\Delta\downarrow0$，得到单变量未达标集合 $S(k)<Cr$ 的相对密度上界
\[
 L^{-1/2}\exp\big((2\sqrt{C B_2}+\epsilon)\sqrt r\big).             \tag{A5.1}
\]
对 $(q,N)=1,\ q\le N^\sigma$，固定 $\sigma<1$，该密度乘 $N/q$ 也是
$\sum_{k<N/q,\ S(k)<Cr}\Lambda(N-qk)$ 的上界（允许隐常数）。对 $j=1,\ q,d,\ell\asymp\sqrt N$ 的双变量余部即使逐项取模，也有
\[
 (N/L)\exp\big((4\sqrt{C B_2}+\epsilon)\sqrt r\big).                \tag{A5.2}
\]
借 F1_frontier (R2) 的同一论证，单变量标记条件同样适用于完整 $\Lambda$ 的逐模绝对和。因而对端点或逐模最大值的 $\log q$ 加权总账，得到
\[
 T(N)\ll_{\epsilon,\sigma} NL^{3/2}
              \exp\big((2\sqrt{C B_2}+\epsilon)\sqrt r\big).        \tag{A5.3}
\]
本稿没有得到 $o(N)$。以上对 (A5.3) 用一个足够的固定 $A$ 即可，各结论的 $C$ 不必选成各自最小值。

**精确限制。** 本稿还给出在指定复杂度条件、按 F1_moments (8) 的全并集条件做收缩、固定所需 $\log\mathcal J\ge Cr$ 的类中，与 (A5.1) 一致到 $\sqrt r$ 系数的整数未标记密度下界。故单靠调整带宽、累积次序和各带列表长度，即便允许看完整数的全部素因子再最优选带，也无法改变 $1/2$ 的主指数或去掉全部 $\exp(c\sqrt r)$ 损失。这个最优性以固定矩证明的定量要求为条件，不能排除新的矩转移或新的收缩估计。

## 2　构造及其有限矩证明

取 $h$ 最大使 $w_h=U e^{-h\Delta}\ge r^4$，按 $i=h,h-1,\dots,1$ 扫描
\[
 \mathcal P_i=\{e^{w_i}<p\le e^{e^\Delta w_i},\ p\nmid N\},
 \qquad w_i=Ue^{-i\Delta}.
\]
从小的 $\log p$ 向大扫描。遇到已占据的带，若其 $w_i$ 满足
\[
 w_i\ge\alpha e^\Delta\!\!\sum_{j\text{ 已选}} w_j,              \tag{A5.4}
\]
就将它加入选集，否则略过（无须查询该带占据情况）。$S(k)$ 是整轮已选带的 $i\Delta$ 之和。空和取零。对任意满足 (A5.4) 的候选选集，贪心的第一项 $w$ 不大于候选第一项，按累积和递推，每个对应项均不大于候选项，且贪心项数不少于候选。因此 $S(k)$ 也等于在所有许可子集中的最大总分。第一次达到 $Cr$ 即可停止。

记录已选带即确定其间哪些带被测试为空。达到阈值的前缀有总分不超过 $Cr+\log U$，未达标的完整选集类似。互异正整数分拆或 F1_R4_moment §2 的生成函数给出记录数 $\exp(O_{C,\Delta}(\sqrt r))=L^{o(1)}$，每个记录有 $K\ll_{C,\Delta}\sqrt r$ 个选中带。从每个选中带取一个素数，和 F1_R4_moment §2 一样，在余因子配上 $\prod_i(1+\omega_i)^{-1}$ 及所有已测试空带的禁用条件，忽略带内平方例外后恰得归一化。被略过的带无需加条件。在另一侧需要未达标指示时，对记录内的所有选中带容斥强制非空，仍只有 $L^{o(1)}$ 项。因而分离移动截点、去平方、大值特征、额外小模、小公因子和比较项各步只需保留和第四轮相同的对数余量。

各带列表长度及矩长取
\[
 n_i=J_i+1=\max\big(2,\lfloor e^{i\Delta}/(i+1)^2\rfloor\big),
 \qquad
 R=\lfloor\sqrt{L/r}\rfloor,\qquad
 H=\sum_{i\text{ 已选}}n_i e^\Delta w_i .
\]
有
\[
\begin{split}
 Cr-o(r)&\le\log\mathcal J:=\sum_{i\text{ 已选}}\log n_i
                \le Cr+\log U+o(r),\\
 H&\ll_\Delta U,\quad
 R(H+r+\log\mathcal J)=o(L),\quad H=o(Rr),\\
 r^4-O(1)&\le\log Y\le H,\qquad \log D_0\le H .
\end{split}                                                      \tag{A5.5}
\]
第一行损失 $O_{C,\Delta}(\sqrt r\log r)=o(r)$，第二行用 $\sum_i (e^{-i\Delta}+(i+1)^{-2})=O_\Delta(1)$。$\log Y$ 是所抽取素数乘积的二进尺度对数，$D_0$ 是公共删积的尺度。注意 $H$ 不必 $o(R)$，这正是一步实质可放宽的地方。

**收缩。** 原来分开的四个组只用来使 (8) 的全并集足够小。现对每个非空收缩子集，取 $i_*$ 为其最大 $w$ 所在带。令 $\mathfrak D$ 表示 (8) 中所有候选 $D'Z$ 的集合，则
\[
 \log|\mathfrak D|
 \le \log\mathcal J+\sum_{\substack{i\text{ 已选}\\w_i<w_{i_*}}}e^\Delta w_i
 \le O_C(r)+w_{i_*}/\alpha .
\]
于是对每个固定 $T_f$，两两不同的候选对给出的不合格测度并界至多
\[
 O(F_0^3)|\mathfrak D|^2 e^{-w_{i_*}}
   \le \exp(-c_\alpha w_{i_*}),\qquad
             c_\alpha=\tfrac12(1-2/\alpha)>0.
\]
这里 $F_0$ 为 F1_mirror §4 的固定对数幂。Markov 后将 (8) 中可例外 $T_f$ 的概率改成 $\exp(-c_\alpha w_{i_*}/2)$，再对至多 $2^K$ 个子集取并。第一合格测试和第四轮相同。故不合格测度、非空项中的例外概率均可取 $\exp(-c'_\alpha r^4)$。这足以吸收第四轮的 $\exp(O(r^{3/2}))$ 误差。

各带素数倒数和为 $\Delta+o(1)$，故原稿 §4 的约化基、几何和、Schur 以及有序提升中逐带的固定常数至多产生 $\exp(O_\Delta(K))=L^{o(1)}$。原稿 F1_R4_moment §4 的逐项界给
\[
 \|\mathcal B_{\le KR}\|
 \ll L^{o(1)}
 \left(F_0^{10}L^{1-A_0}+F_0\sqrt{KR/\mathcal J}\right)
    +O(\exp(-c''_\alpha r^4)).
\]
所有按前稿次序选择的 $E_*,A_0,B$ 均可沿用，只需本稿 $C>2E_*+2B+6$。对 F1_moments 原始的有约数界 $\alpha_m$，仍用原稿 §7 的 (17) 先截断差项，选 $E_*$ 时再吸收该处的固定次幂。F1_moments (6) 的 $k_0\ll L/r^4$，故 $K\log(k_0!)+O(k_0 r)=o(L)$，余项仅损 $\exp(O(\log Y))=N^{o(1)}$。因此该段也不要求 $H=o(R)$。

**算术转移。** F1_R4_moment §5 中的路径、列表、模数、实边界以及逐项误差的总复杂度仍由 $\exp(O(R(H+r+\log\mathcal J)))=N^{o(1)}$ 支付。每格位置数 $\ll F_0(D_0Y+1)$，每位置可能列表数至多 $L^{O(\sum_i n_i)}$，且 $\sum_i n_i\ll H/r^4$，故最大状态数的对数为 $O(H+r)$。沿用原稿 §7 的 Hölder 不等式，损失只需
\[
 \exp(O((H+r)/R))=L^{o(1)},
\]
可由预留一个固定对数幂吸收。无需该损失为 $1+o(1)$。归一化 $C_*^2$ 的对数至多 $O(H)$，端点配对恢复的额外抽样碰撞概率被 $\exp(-c r^4)$ 吸收。其余各步相同，得到声称的标记结论。

**完整 $\Lambda$ 的转移。** 用 F1_frontier §§2–3 的同一证明。未达标指示写成 $L^{o(1)}$ 种禁用素数并集，最大禁用素数不超过 $e^U$，其中 $L/U\gg r$。以 $1/U$ 为 Rankin 参数，长约数具有任意对数节省；短约数逐一用 Type I 的 GRH 估计并按长度求和。达到阈值的指示可用 1 减去未达标指示，Type II 则直接使用本节的标记结果。下一节估计未标记正量。


## 3　累计条件下的精确密度计算

这一步只用点过程的初等积分，可以独立于数论估计检查。设 $T=r/2+O(\log r)$，在 $[0,T]$ 上取强度 1 的 Poisson 点过程。写每个点 $x$ 为 $v=e^{-x}\in[e^{-T},1]$。对固定 $\rho>1$ 令
\[
 \mathcal G_\rho=\max
 \left\{\sum_{j=1}^m\log(1/v_j):
   v_1<\dots<v_m,\quad
   v_{j+1}\ge\rho\sum_{i=1}^j v_i\right\},
\]
在过程中的有限子集上取最大，含空集。仍由贪心法实现。结论为
\[
 \Pr(\mathcal G_\rho<Cr+o(r))=
 \exp\big(-T+(2\sqrt{C B_\rho}+o(1))\sqrt r\big).
                                                               \tag{A5.6}
\]

### 3.1　从贪心轨迹化成间距积分

若选中 $v_1,\dots,v_m$，写 $s_j=\sum_{i\le j}v_i$。允许出现任意额外点的区间为 $[v_j,\min(1,\rho s_j))$，其余未选部分必须为空。端点是零测度。由独立增量和强度 $dv/v$，这些选中点的密度为
\[
 e^{-T}\prod_{j=1}^m\frac{dv_j}{v_j}
                      \frac{\min(1,\rho s_j)}{v_j}.
\]
当 $m=0$ 时概率为 $e^{-T}$。除最后一个因子外，$\min(1,\rho s_j)=\rho s_j$，最后的修正因子在 $[1/(1+\rho),1]$ 内，因为 $s_m\le 1+1/\rho$。改用 $x_j'=-\log s_j$，雅可比为 $\prod_j s_j$。记 $g=\log(1+\rho),\ d=\log(1+1/\rho)$，则
\[
 x_{j-1}'-x_j'\ge g,\qquad
 -d\le x_m'<\dots<x_1'\le T,\qquad
 x_j'\le \log(1/v_j)\le x_j'+d.
\]
反过来，$0\le x_m'<\dots<x_1'\le T$ 且间隔 $\ge g$ 一定合格，因 $v_1\ge e^{-T}$ 且 $s_m\le1$。除去 $e^{-T}$ 及末项有界修正，换元后的测度为
\[
 \rho\prod_{j=2}^m\frac{\rho}{(1-e^{-(x_{j-1}'-x_j')})^2}
          \prod_{j=1}^m |dx_j'|.
\]
在总分约束下 $m=O(\sqrt r)$，因为间隔有正下界。故可将 $x'_j$ 倒序，在上界中全部平移 $d$ 以取非负值。两向代价都是改变总分阈值 $O(\sqrt r)$，并改变区间长度 $O(1)$。因此只需求下述测度在 $0\le x_1<\dots<x_m\le T$、$\sum x_j<Cr+o(r)$ 上的总质量
\[
 \rho\prod_{j=2}^m K_\rho(x_j-x_{j-1})\prod_{j=1}^m dx_j,\quad
 K_\rho(u)=\frac{\rho\,1_{u\ge g}}{(1-e^{-u})^2},
\]
并计入空轨迹的单位质量。

### 3.2　Laplace 变换与取回总分阈值

给上述测度加权 $e^{-t\sum_j x_j}$，在长度 $Y$ 内求和记为 $Z(t,Y)$。放宽到无穷远后，利用首点和每个间距独立积分，
\[
 Z(t,\infty)=1+\sum_{m\ge1}
  \frac{\rho}{mt}\prod_{j=1}^{m-1}\Phi_\rho(jt).
\]
$\Phi_\rho(s)$ 严格递减，$\Phi_\rho(1)=1$，且 $s\downarrow0$ 时 $\log\Phi_\rho(s)=-\log s+O_\rho(1)$。故乘积的最大值在 $m=1+\lfloor1/t\rfloor$ 达到，取对数为 $B_\rho/t+O_\rho(\log(1/t))$，这是对单调函数的积分比较。$m>2/t+2$ 后余项以比率至多 $\Phi_\rho(2)<1$ 递减。故
\[
  \log Z(t,\infty)=B_\rho/t+O_\rho(\log(1/t)).
\]
当 $t\asymp r^{-1/2},\ Y=r/2+O(\log r)$，同一公式也对 $Z(t,Y)$ 成立。仅取上述最大乘积项，将加权积分归一化，首点为参数 $mt$ 的指数分布，间距的密度分别为 $K_\rho(u)e^{-jtu}/\Phi_\rho(jt)$。由于 $u\ge g$ 时 $K_\rho(u)$ 介于两个正的固定常数之间，最末点的期望 $\ll_\rho t^{-1}\log(2/t)=o(Y)$。用 Markov 只删去 $o(1)$ 比例即可限制到长度 $Y$。

取 $t=\sqrt{B_\rho/(Cr)}$，正向指数上界给所需总质量 $\le\exp((2\sqrt{C B_\rho}+o(1))\sqrt r)$。反向取固定 $0<\lambda<1/4$，$t=\sqrt{B_\rho/((1-\lambda)Cr)}$，按 $Z(t,Y)$ 归一化。对 $J=\sum x_j$，用 $Z((1\pm a)t,Y)/Z(t,Y)$ 估计相对 $B_\rho/t^2$ 的偏差。例如
\[
 \Pr_t\big(J\ge(1+\lambda/2)B_\rho/t^2\big)
 \le\exp\left(\frac{B_\rho}{t}
 \left(\frac1{1-a}-1-a(1+\lambda/2)\right)+O_\rho(\log(1/t))\right).
\]
$a=\lambda/8$ 时括号为负。下尾换为 $1/(1+a)-1+a(1-\lambda/2)$，也为负。故以 $1-o(1)$ 的概率，$J$ 处在 $[(1-2\lambda)Cr,(1-\lambda/2)Cr]$。去掉权的反向下界为 $(1-o(1))Z(t,Y)\exp(t(1-2\lambda)Cr)$。令 $\lambda\downarrow0$ 即得所需指数下界，从而证明 (A5.6)。

积分常数还可写成收敛很快的有界积分
\[
 B_\rho=1+\log\rho-\tfrac12\log(1+\rho)
 +\int_0^1\log\left(
 1+\sum_{n\ge1}\frac{n+1}{(1+\rho)^n}\frac{s}{n+s}\right) ds.
                                                               \tag{A5.7}
\]
直接将 $(1-e^{-u})^{-2}$ 作正项级数再积分即得。特别地，$B_\rho$ 在 $\rho=2$ 处连续。


以 (A5.7) 中 $\rho=2$ 为例，截到 $n=30$，尾部不超过 $\sum_{n>30}2/3^n=3^{-30}$。用 $10^5$ 等分的左右端点和夹住单调被积函数，计算给 $1.39835<B_2<1.39837$，即 $2\sqrt{B_2}\simeq2.3650$，这里只供读数，精确结论始终用积分本身。第四轮在相同 $\log\mathcal J\ge Cr$ 的保证下，单边正量相应系数为 $\pi\sqrt{4/(3\log2)}\simeq4.3572$。

## 4　回到离散的实际素因子及正质量

在单个变量的局部模型上各素数独立整除，概率 $1/p+O(1/p^2)$，去掉 $p\mid N$。若另去掉 $p\mid q$，因 $q\le N$，对所有带合计只损 $O(L e^{-r^4})$ 的倒数质量。由 Mertens（误差 $O(1/\log x)$），每带为空概率为
$e^{-\Delta}(1+O_\Delta(r^{-4}))$，与区间 $((i-1)\Delta,i\Delta)$ 内 Poisson 过程的空事件概率一致到所写误差。非空事件同样有相对 $1+O_\Delta(r^{-4})$ 的比较。带数 $O_\Delta(r)$，所有具体占据图样的概率同时相对 $1+o(1)$。双变量模型亦然，所需仅为每个带内两者同空的概率 $e^{-2\Delta}(1+O_\Delta(r^{-4}))$ 及两个边际，见 F1_R4_moment §6。

将 Poisson 过程中的点视为真实带中的 $\log p/U$ 所对应的 $v$。任何满足 $\rho=\alpha e^{2\Delta}$ 累计条件的点集，每带至多一项。舍入到带对数下端 $w_i$ 后满足 (A5.4)，分数只会增大。因此事件 $S(k)<Cr$ 的模型概率至多
\[
 (1+o(1))\Pr(\mathcal G_{\alpha e^{2\Delta}}<Cr)
 \le L^{-1/2}
  \exp\big((2\sqrt{C B_{\alpha e^{2\Delta}}}+o(1))\sqrt r\big),
\]
这里 $T=h\Delta=r/2+O(\log r)$。相反，满足 (A5.4) 的选集在所占据的各带任选一个 Poisson 点，都满足参数 $\rho=\alpha$ 的连续条件，分数少至多 $O_\Delta(\sqrt r)$（第一次达到 $Cr$ 的前缀即可）。因此也有以 $B_\alpha$ 为常数的下界。取 $\alpha\downarrow 2,\ \Delta\downarrow0$ 得 (A5.1) 的系数。

**整数与素数的上界。** 用 §2 的记录分解为 $L^{o(1)}$ 项带禁用条件，作 $O_A(r)$ 阶双向截断容斥。每个交集的测试模数与总项数至多 $\exp(O_{A,\Delta}(rU))=N^{o(1)}$，模型中的尾可压至 $L^{-A}$，因为被排除概率总和 $O(r)$。均匀整数 $k\le X,\ X\ge N^\epsilon$ 上每个模数取整误差 $O(1)$，所以 (A5.1) 成立。对完整 $\Lambda(N-qk)$，还要筛掉 $N-qk$ 上所有 $p\le Z=\exp(L/r^3)$，真素数幂和极小素数先用 F1_frontier §4 同一论证删去。每个 $p\le Z,\ p\nmid q$ 禁一类，$p\in\mathcal P_i$ 时这一类与 $p\mid k$ 的类不同。先条件化在素数筛存活下，带内 $p\mid k$ 的概率改为 $1/(p-1)$ 或 $1/p$，仍有上述相对比较。额外筛存活率
\[
 \prod_{p\le Z,\ p\nmid q}(1-1/p)\ll L^{-1}r^{O(1)} ,
\]
其中 $\sum_{p\mid q}1/p=O(\log r)$（在 $L^2$ 处分开）。乘 $\log N$ 只损 $\exp(O(\log r))$，不会影响 $\sqrt r$ 的系数。全部模数和项数仍至多 $\exp(O_A(r\log Z))=N^{o(1)}$，因此可逐 $q$ 使用。再对 $q$ 求加权调和和，得到 (A5.3)。

双变量的 (A5.2) 直接将 F1_R4_moment §6 的两套带占据条件换成本稿记录，正量上界的放宽矩形、$qk\equiv N\bmod\ell$ 的完整和几何误差、两侧占据条件的容斥截断精度均原样成立。两种整除事件互斥且概率各为 $1/p$ 和 $(1-1/p)/p$，同空概率符合上面的比较。

## 5　固定复杂度框架内的最优性

下面讲清“不能”针对哪些步骤。设对任一整数可以自适应选取不同的素因子 $p_1<\dots<p_m$，$v_i=\log p_i$，任取整数列表长 $n_i\ge1$。假定仍需满足以下**数值预算**，允许全部参数随该整数改变，隐常数一致。
\[
 H\ge\sum_i n_i v_i,\qquad RH=O(L),\qquad H=O(Rr),
 \qquad\sum_i\log n_i\ge(C-o(1))r.                             \tag{A5.8}
\]
这是采用第四轮的转移总复杂度、格内状态数估计并容许固定对数损失、以及原 Schur 指定精度的充分条件。有了这些条件，$H\le U_+=C_+\sqrt{Lr}$，从而
\[
 \sum_i \log n_i\le \sum_i\log(U_+/v_i).                       \tag{A5.9}
\]
因此含有 $\log p=L^{1/2+\delta}$ 的一次带抽取已不可能满足预算，和其余列表怎样选无关。

**不要求任何带间隔时的障碍。** 即使可以任意多选素因子，不能达到 (A5.8) 的整数在 $k\le X,\ X\ge N^\epsilon$ 中的相对密度仍至少
\[
 L^{-1/2}\exp((2\sqrt C-o(1))\sqrt r).                         \tag{A5.10}
\]
**保留 (8) 的全并集条件时更精确。** 若选取的素数还满足
\[
 v_j\ \ge\ (2-o(1))\sum_{i<j}v_i\qquad(2\le j\le m),             \tag{A5.11}
\]
则上式常数 $2\sqrt C$ 可换成 $2\sqrt{CB_2}$，与 (A5.1) 任意接近。这个下界给的是任何可选子集都不合格，故即使多次重排或更换分层也不能救回这些整数。

下面证明两式。先只取不含 $p\le\exp(r^4)$ 的整数，模型概率 $\exp(-O(\log r))$，代价低于本题精度。对 $r^4<v=\log p\le U_+$ 的部分，把 $x=\log(U_+/v)$ 切成长度至多 $r^{-2}$ 的小段，末端截短。令模型中各素数按 $1/p$ 独立进入。每个素数的 Bernoulli 指示可替为参数 $1/p$ 的 Poisson 变量，总代价 $O(\sum_{p>e^{r^4}}p^{-2})$，因为单个分布在 0、1、其余三种情形的总误差 $O(1/p^2)$。可直接按**累计**质量排列这些原子。将单位强度 Poisson 点过程中 $x$ 从 0 开始按素数从大到小切成 $1/p$ 的分段，每段的点移到对应素数坐标，Mertens 给每个点的位移 $\ll r^{-4}$。区间总长 $T=r/2+O(\log r)$。这种排法避免把 $O(r^{-4})$ 的加性误差逐带重复。若指定去掉 $p\mid N$，其影响 $\ll Le^{-r^4}$，也可直接放宽为所有素数均可选。

为使以上比较作用于实际整数，只需按小段统计各小段素因子数，并限制总数至多 $K_1 r$，$K_1$ 是充分大的固定常数。模型尾与整数尾都由
$\sum_{a\mid k,\ \omega(a)=\lceil K_1r\rceil}^{\flat}1$ 的均值上界 $(O(r))^{\lceil K_1r\rceil}/\lceil K_1r\rceil!\ll L^{-10}$。
对总数不超过 $K_1r$ 的模式，枚举所有恰好出现的素数集合，对其余全部素数（包括 $p\le e^{r^4}$）作充分大固定常数倍 $r$ 的上下 Bonferroni。全部选中集合及截断组合数连同误差权上界为 $\exp(O(rU_+))=N^{o(1)}$。模型的排除尾先取 $L^{-30}$，再乘 $\prod_{p\le e^{U_+}}(1+1/p)\ll L$ 仍足够。故任意此类模式集合都能从独立模型转移回来，误差至多 $O(L^{-10})+N^{o(1)}/X$。其实该论证直接适用于精确素数集合，无须先按小段粗化。


在 (A5.11) 下，任意固定 $\rho<2$ 且 $\rho>1$，位移前对应的 Poisson 点集都满足 $\rho$ 的累计条件（在 $v$ 坐标只是 $1+O(r^{-4})$ 相对扰动）。分数误差 $O(r^{-3})$。故 $\mathcal G_\rho<(C-\epsilon')r$ 足以阻止任何合格抽取，其中 $\epsilon'>0$ 固定可任意小。用 (A5.6)，先令 $\epsilon'\downarrow0$，再令 $\rho\uparrow2$，即得所述精确下界。在没有间隔约束的情形，将总分取为全部 Poisson 点的 $x$ 之和。乘 $e^T$ 后其 Laplace 变换恰为
$\exp(\int_0^T e^{-t x}dx)=\exp(1/t+o(1))$，$t\asymp r^{-1/2}$。按 §3.2 完全相同的上下指数矩推理，得到 (A5.10)。

(A5.11) 也可从原 (8) 的估值方式推出。若每带是常规对数区间，第 $j$ 带作 $i_*$，前 $j-1$ 带都作非空收缩，仅固定一个 $D'$，则 $D'Z$ 的候选数至少为前 $j-1$ 个带的素数个数之积。逐对作并界时，要求这个数的平方乘 $1/p_{j,\min}$ 足够小。若每带有至少 $p_i^{1-o(1)}$ 个候选，便是 (A5.11)。对非标准稀疏带，只要预先允许测试的所有候选集总数 $\le e^{o(r^4)}$，也可忽略其中个数 $<p_i^{1-\eta}$ 的超稀疏选择。事实上每个集合按 $p_i$ 二进分段，每段内这样的候选的倒数和 $\ll e^{-\eta r^4}$；对 $p_i\le e^{U_+}$ 的所有二进段及所有集合求和仍 $\ll_\eta L^{-10}$，$\eta>0$ 固定任意。再让 $\eta\downarrow0$。这条推论只针对把候选对数目直接乘最坏小区间长度的论证，若能估计差值重叠、使用其他几何信息或不同范数，不必受它限制。

## 6　固定参数时的另一条改进及真正需要的新输入

对于原稿固定 $K$、等长 $J=\lfloor L^\kappa\rfloor$，在保留原路径枚举时，取 $R=\lceil L^{\theta+\kappa}\rceil$，即足以令 $H=O_K(R)$，Hölder 只损固定常数。若 $2\theta+2\kappa<1$，全部复杂度仍 $N^{o(1)}$。所以原 $2\theta+3\kappa<1$ 已可改成 $2\theta+2\kappa<1$。若再按相邻列表只换一位及每个 $D'$ 固定后有 $O(Y)$ 个行列式选项计路径，可进一步减轻 $J$ 因子；这一改进与本文主结论不同，仍需处理 $R\log Y$。

事实上，假如把每步辅助列表开销完全去掉，采用更乐观的预算
\[
 W=\sum_i v_i,\quad R W=O(L),\qquad
 H=O(Rr),\qquad H\ge\sum_i n_i v_i,                             \tag{A5.12}
\]
也有 $W^2\le WH=O(Lr)$。故仍然不容纳 $L^{1/2+\delta}$。对于满足 (A5.11) 的选取，(A5.12) 仍然迫使常数级的 $\exp(c\sqrt r)$ 损失，见下文单独核算。

要令 $w\asymp L^\theta,\ \theta>1/2$，若保持 $R\gg w/r$ 的混合时间要求，则至少要把每步有效模数或计数开销的对数从 $w$ 降至 $O(Lr/w)$，即省下 $L^{2\theta-1}/r$ 的因子。反过来若保持每步使用 $w$ 的预算，$R\ll L/w$，那么从迹到端点的损失需要在 $e^{O(Rr)}$ 内，也就是把当前 $e^{\asymp w}$ 级的格内维数代价改为 $e^{O(Lr/w)}$。仅调带宽、改换 $J_i$、多次分组都不包含这一新的估计。


## 7　结合 F1_R5_walk 的 (W1) 后继续优化

§§1–5 通过原路径预算给出基准常数。下面改用 F1_R5_walk.md §1 的 (W1)，所求二阶系数还可下降，而且在保留 (A5.11) 时同样求出该预算内的精确极限。这里只用那份稿件中 $o(L)$ 的版本，其余证明独立。

### 7.1　按最后一个带的大小再调全部列表长

仍取 §2 的带和贪心。设选中带的下标为 $i_1>\dots>i_m$，记 $x_j=i_j\Delta$。新分数为
\[
 S_*(k)=\max_{1\le b\le m}
                   \Big(\sum_{j\le b}x_j+b x_b\Big),            \tag{A5.13}
\]
空集取零。因为同长子序列的各坐标都不超过贪心的对应项，这也在所有许可子序列上实现最优。测试时对贪心的每个前缀都检查一次，第一次 $\sum_{j\le b}x_j+b x_b\ge Cr$ 就停。虽然这个分数可能不单调，但正增量不超过 $2x_b$。故前缀的普通总分不超过 $Cr+2\log U$，全部记录和空带条件仍如 §2。

置 $x_*=x_b$，在此**同一记录内**用统一的
\[
 n_{i_j}=\max\left(2,\left\lfloor
                   \frac{\exp(x_j+x_*)}{(i_j+1)^2}\right\rfloor\right),
 \qquad R=\Big\lceil\sqrt{L/r}\,e^{x_*}\Big\rceil .
\]
记 $H$ 同 §2，$W=\log(2Y)$。则
\[
 \begin{split}
 \log\mathcal J&=\sum_{j\le b}x_j+b x_*+O_{C,\Delta}(\sqrt r\log r),\\
 W&\ll_{\alpha,\Delta} Ue^{-x_*},\quad H\ll_\Delta Ue^{x_*},\\
 H+R(W+r)&=o(L),\quad H=o(Rr).
 \end{split}                                                     \tag{A5.14}
\]
第三行用 $e^{x_*}\le U/r^4$。由于上式中的 $R$ 至多 $L$，原 Schur 中 $\sqrt{KR/\mathcal J}$ 仍被 §2 给出的 $C$ 吸收，完整的 $\log\mathcal J=O_C(r)$ 也未破坏 (8)。§2 的其余条件均成立，故可将 §1 已证标记结论中的 $S$ 全部换成 $S_*$。若将 $U$ 提为固定倍数的 $\sqrt{Lr}$，可如 F1_R5_walk §2.2 选 $R$ 前常数以满足 (W1) 的小常数版，再加大 $C$。为使 $C$ 与 §2 直接可比，这里保留 $U=\sqrt{Lr}/\log r$。

反过来，(A5.12) 给 $WH\le U_+^2$。把任意备选素数按 $v_j$ 递增排列，置 $x_j=\log(U_+/v_j)$。此时
\[
 \sum_{j\le m}\log n_j\le
 \sum_{j\le m}\log(U_+^2/(W v_j))
 \le \sum_{j\le m}x_j+m x_m.                                    \tag{A5.15}
\]
故新分数也给出这种预算下可以达到的必要条件。注意这里以 (A5.12) 为数值假定，$W$ 是已抽出素数的对数之和，与 (W1) 中 $W=\log(2Y)$ 相差至多固定常数。

### 7.2　匹配的常数

仍用 §1 的 $\Phi_\rho$，并定义
\[
 m(s)=-\frac{\Phi_\rho'(s)}{\Phi_\rho(s)}.
\]
下式有唯一的解 $s=s_\rho\in(0,1)$，证明见下节。
\[
 s\,m(s)^{2/3}=\int_s^1 m(v)^{2/3}dv,\qquad
 B_\rho^*=s_\rho^2m(s_\rho)+\int_0^{s_\rho}v\,m(v)dv.           \tag{A5.16}
\]
把 (A5.6) 中的分数换成在所有许可子集上取到的 (A5.13) 后，结论恰为
\[
 \Pr(\mathcal G_{\rho,*}<Cr+o(r))
    =\exp\big(-T+(2\sqrt{C B_\rho^*}+o(1))\sqrt r\big).          \tag{A5.17}
\]
其中 $B_\rho^*<B_\rho$。若完全去除间隔条件，把 $\mathcal G_{\rho,*}$ 换成任意子集的 (A5.13)，则相同结论适用于 $\Phi(s)=1/s,\ m(s)=1/s,\ s_*=(3/4)^3,\ B^*=27/32$。这是未作任何间距筛选时的纯 Poisson 模型。

用 (A5.17) 替代 (A5.6)，§4 原论证逐字适用。特别地，(A5.1)–(A5.3) 的指数中，$B_2$ 可全部换作 $B_2^*$。在 (A5.12) 的预算、$\sum\log n_i\ge(C-o(1))r$ 及 (A5.11) 的间隔下，由 (A5.15) 和 §5 同样得到下界
\[
 L^{-1/2}\exp\big((2\sqrt{C B_2^*}-o(1))\sqrt r\big).
\]
连 (A5.11) 也去掉时可得 $2\sqrt{27C/32}$ 的下界系数。若一项子集分数超过阈值，在未排序坐标误差 $\le\eta$ 的扰动下，每个排序后坐标误差仍 $\le\eta$，该子集分数改变不超过 $2m\eta$。因此 §4、§5 的离散比较依然有效，无需对最优前缀的下标作稳定性假设。

**数值读数。** 对 $\rho=2$，有 $s_2\simeq0.458675,\ B_2^*\simeq1.135161,\ 2\sqrt{B_2^*}\simeq2.130878$。用
\[
 v\,m(v)=v\log(1+\rho)+
 \frac{1+\sum_{n\ge1}\frac{n+1}{(1+\rho)^n}\big(\frac v{n+v}\big)^2}
      {1+\sum_{n\ge1}\frac{n+1}{(1+\rho)^n}\frac v{n+v}}
\]
截至 $n=50$，一维二分求根，右端积分用 1000 等分复合 Simpson，末式积分用 20000 等分，得此近似。精确结论不依赖数值。这把相同 $C$ 的系数从第四轮 $4.3572\sqrt C$ 降到 §2 的 $2.3651\sqrt C$，再降到 $2.1309\sqrt C$。最后一步使用 (W1) 及依赖记录的 $J_i,R$。


## 8　(A5.17) 的证明

这是纯积分估计。§3.1 中的换元仍然可用，因为 (A5.13) 支配普通总分，在总分 $O(r)$ 内点数 $O(\sqrt r)$。各坐标有界位移只会将所有前缀分数改变 $O(\sqrt r)$。故仍只需估计间距核 $K_\rho$ 给出的质量，最后再乘 $e^{-T}$。无间距的版本则直接在有序点集上用密度 1，首点因子为 1，间距核为恒等于 1 的函数，无需 §3.1 的换元或有界位移。

令 $n=\sqrt r$，记有序点为 $u_j$，缩放坐标 $y_j=u_j/n$。对正测度 $\nu$ 定义
\[
 J_\nu(a)=\int_{[a,\infty)}(y+a)d\nu(y),\qquad
 \nu_n=n^{-1}\sum_j\delta_{y_j}.
\]
样本总分除以 $r$ 即 $\sup_{a\ge0}J_{\nu_n}(a)$，因为取最大时可以令 $a$ 恰等于某个点。以下在所有有序点数上求积分，含空集质量 1。

### 8.1　带权积分的极限

对任意实数 $z$，以 $s=P(z)>0$ 表示 $\log\Phi_\rho(s)=z$ 的解。它存在且唯一，$P(0)=1$，并记 $f(z)=-P'(z)=1/m(P(z))>0$。对 $K=1$，则 $P(z)=f(z)=e^{-z}$。固定 $M>0$，设 $V$ 在 $[0,M]$ 有界、仅有有限个跳跃、各段连续至端点，记 $Z_{n,M}(V)$ 为对 $0\le u_j\le Mn$ 的间距核质量乘上 $\exp(-\sum_j V(y_j))$ 后的积分。则
\[
 \lim_{n\to\infty}\frac1n\log Z_{n,M}(V)=\int_0^M P(V(y))\,dy.      \tag{A5.18}
\]
满区间 $[0,\infty)$ 亦成立，只要 $V(y)\ge c y$ 对充分大的 $y$ 成立，$c>0$。实际截断在 $T=r/2+O(\log r)$ 的情形自然夹于二者之间。

先证常数 $V\equiv z$。当 $K=1$，直接用指数级数可得 (A5.18) 且允许一般 $V$。有正间隔 $g$ 时，把相邻间距视为密度
$K_\rho(u)e^{-z-P(z)u}$ 的独立正变量，积分为 1，有有限均值 $d_z>0$ 及有限方差。在长度 $t$ 内，点数至多 $t/g+1$，首点至多有长度 $t$，还原总间距因子至多 $e^{P(z)t}$，故质量 $\ll_z (1+t)^2 e^{P(z)t}$。反向只计首点在 $[0,1]$，再取 $\lfloor(1-\epsilon)t/d_z\rfloor$ 个间距。由 Chebyshev，总间距在 $[(1-2\epsilon)t,t-1]$ 的概率趋于 1。这给出下界 $\gg_z e^{(1-2\epsilon)P(z)t}$。令 $\epsilon\downarrow0$ 即得常数势结论。

若 $V$ 分段常数，先固定分段数。在各段分别计算质量，跨段间距的核相对添加一个首点所需的常数有定上界。反向只需将每段两端各删去物理长度 $g$，全部跨段核相对首点常数都有正下界。故累加各段主指数即得 (A5.18)。再以上下阶梯函数逼近即可。若 $V(y)\ge cy$，在 $[Mn,\infty)$ 上用 $K_\rho\ll_\rho1$ 及有序单纯形积分，额外的质量因子至多
$O_\rho(1)\exp(O_\rho(n e^{-cM}/c))$。又 $P(z)=O_\rho(e^{-z})$ 当 $z\to\infty$，因此可令 $M\to\infty$。

还有一个直接后果。固定有限区间 $[0,M]$ 上，以 $Z_{n,M}(V)$ 归一化后，对任意固定的分段连续有界函数 $h$，有依概率的收敛
\[
 \int h\,d\nu_n\ \longrightarrow\
            \int_0^M h(y)f(V(y))\,dy.                           \tag{A5.19}
\]
事实上在 (A5.18) 中将 $V$ 改为 $V\pm t h$，由 $P'=-f$ 及 $t=0$ 附近的 Taylor 展开，对任一固定正偏差以足够小的 $t>0$ 有指数小的两侧偏差概率。取 $h=1$ 及固定细网格上的 $h_a(y)=(y+a)1_{y\ge a}$，即可控制所有 $a$ 的上侧偏差。如果网格间隔为 $\delta$，对 $a_i\le a<a_i+\delta$ 有 $J_{\nu_n}(a)\le J_{\nu_n}(a_i)+\delta\nu_n([0,M])$。无间隔版本的点数也由此受控。

### 8.2　构造同时控制所有前缀的权

对有限非负测度 $\lambda$ 在 $[0,\infty)$ 上记
\[
 V_\lambda(y)=\int_{[0,y]}(y+a)d\lambda(a).
\]
于是 $\int V_\lambda\,d\nu=\int J_\nu\,d\lambda$。下面显式给出一个总量为 1 的 $\lambda$，使 $F(y)=f(V_\lambda(y))$ 满足
\[
 J_{Fdy}(a)\le B_\rho^*\quad(a\ge0),\qquad
 J_{Fdy}(a)=B_\rho^*\quad(a\in\operatorname{supp}\lambda),
 \qquad \int_0^\infty P(V_\lambda(y))dy=B_\rho^*.                \tag{A5.20}
\]

**微分不等式。** 设
\[
 Q(z)=\frac{P(z)P''(z)}{f(z)^2}.
\]
有 $0<Q(z)\le2$。事实上 $s=P(z)$，以 $K_\rho(u)e^{-su}/\Phi_\rho(s)$ 为概率密度时，均值是 $m(s)$，方差是 $-m'(s)$。因此 $Q=s\,\operatorname{Var}(u)/m(s)$。把 $(1-e^{-u})^{-2}$ 作正项展开，该分布是 $g+\operatorname{Exp}(s+j)$ 的混合，$j\ge0$，其中 $\operatorname{Exp}$ 指以所给数为速率的指数分布。故
$s\operatorname{Var}(u)\le s\mathbb E[(u-g)^2]\le2\mathbb E[u-g]\le2m(s)$。当 $K=1$ 时可取 $g=0,j=0$。特别地，$f'=-P''<0$。

令 $z_1>0$ 由下式决定
\[
 \frac{P(z_1)}{f(z_1)^{2/3}}=\int_0^{z_1} f(z)^{1/3}dz.
\]
左右差的导数为 $\tfrac23 f^{1/3}(Q-3)<0$，在 0 为正，在无穷远为负（$f(z)\asymp P(z)\asymp e^{-z}$）。故解唯一，令 $s_\rho=P(z_1)$，换元 $z=\log\Phi_\rho(s)$ 就是 (A5.16)。上述式子对 $\rho$ 在 2 附近连续，因为正项级数在此处一致收敛且 $s\,m(s)$ 有界，根的严格单调条件也已证明。

**显式构造。** 置
\[
 y_1=\frac{P(z_1)}{2f(z_1)},\qquad
 y(z)=y_1\left(\frac{f(z_1)}{f(z)}\right)^{2/3},\quad
 0\le z\le z_1,\qquad y_0=y(0).
\]
在 $[y_0,y_1]$ 上以 $V(y(z))=z$ 定义 $V$，在其左取 0，右取 $V(y)=z_1+y-y_1$。在中间段定义累积分布
\[
 \Lambda(y(z))=
         \frac1{2\sqrt{y(z)}}\int_0^z\frac{dt}{\sqrt{y(t)}}.
\]
两端值恰为 0 和 1，在外部续以对应常数。由 $z_1$ 的唯一根性质，
\[
 y(z)\Lambda(y(z))=
      \frac1{2f(z)^{1/3}}\int_0^z f(t)^{1/3}dt
 \ \le\ \frac{P(z)}{2f(z)}.
\]
求导得 $\frac{d\Lambda(y(z))}{dz}=(1-\Lambda(y(z))y'(z))/(2y(z))$，而
$\Lambda(y(z))y'(z)\le Q(z)/3<1$。所以 $d\lambda=d\Lambda$ 是支撑在 $[y_0,y_1]$ 上的概率测度。由 $dV=\Lambda\,dy+2y\,d\Lambda$ 及 $V(0)=0$，知 $V=V_\lambda$。

**验证。** 写 $M(a)=\int_a^\infty F(y)dy$，则
$J_{Fdy}'(a)=M(a)-2aF(a)$。在 $a=y_1$ 有 $M(y_1)=P(z_1)=2y_1F(y_1)$。在 $[y_0,y_1]$ 上 $F(y)$ 正比于 $y^{-3/2}$，于是 $M(a)=2aF(a)$ 恒成立。在左侧 $F$ 常值，$M(a)-2aF(a)>0$。在右侧 $M(a)=P(V(a))$，且 $\frac{d}{da}\frac{P(V(a))}{2f(V(a))}=(Q(V(a))-1)/2<1$，故 $M(a)-2aF(a)<0$。最大值恰为
\[
 J_{Fdy}(y_1)=2y_1P(z_1)+\int_{z_1}^\infty P(z)dz
              =s_\rho^2m(s_\rho)+\int_0^{s_\rho}v\,m(v)dv .
\]
最后分部积分给 $\int P(V(y))dy=\int yF(y)V'(y)dy$。利用定义，
\[
 \int F(y)(yV'(y)-V(y))dy
  =\int (2a^2 F(a)-aM(a))d\lambda(a)=0,
\]
所以 $\int P(V)dy=\int FVdy=\int J_{Fdy}d\lambda=B_\rho^*$，即 (A5.20)。


还有 $B_\rho^*<B_\rho$。由严格递减函数的反函数面积公式，$\int_0^\infty P(y)dy=B_\rho$。在 $V(y)$ 处取凸函数 $P$ 的切线，积分得
\[
 B_\rho\ge\int P(V)dy+\int F(V-y)dy
              =2B_\rho^*-J_{Fdy}(0)>B_\rho^*,
\]
最后一步来自 $y_0>0$ 及上述严格单调性。这里 $F(V-y)$ 表示 $F(y)$ 乘 $(V(y)-y)$。

### 8.3　取回前缀阈值

令 $V_b(y)=V(by)$，$b>0$。它对应于将 $\lambda$ 按 $a\mapsto a/b$ 推前再乘 $b$ 的测度，故总质量为 $b$。在目标事件上
$\sum_j V_b(y_j)=n\int V_b d\nu_n\le nb(C+o(1))$。用 (A5.18) 全区间上界，得目标质量的对数除以 $n$ 后上极限至多
\[
 Cb+B_\rho^*/b.
\]
取 $b=\sqrt{B_\rho^*/C}$ 得 $2\sqrt{CB_\rho^*}$。

反向固定任意 $b>\sqrt{B_\rho^*/C}$ 及任意 $M>0$，只计间距积分中全部选中点 $u_j\le Mn$ 的部分。在以 $Z_{n,M}(V_b)$ 归一化的概率下，用 (A5.19) 及其细网格结论，
\[
 \sup_a J_{\nu_n}(a)
 \ \le\ \sup_a J_{F(by)dy}(a)+o_{\Pr}(1)
 \ =\ B_\rho^*/b^2+o_{\Pr}(1)< C
\]
以趋于 1 的概率成立，最后的间隔为一固定正数。又 $\int V_b d\nu_n$ 以概率收敛至 $\int_0^M V_b(y)F(by)dy$。去掉权后，目标质量的对数除以 $n$ 的下极限至少为
\[
 \int_0^M\big(P(V_b(y))+V_b(y)F(by)\big)dy .
\]
令 $M\to\infty$，由 (A5.20) 及其证明，得到 $2B_\rho^*/b$。再令 $b\downarrow\sqrt{B_\rho^*/C}$，上下界相合。补回 $e^{-T}$，(A5.17) 得证。

## 9　这一优化的适用边界

精确常数优化的是**以指定列表积 $\mathcal J\ge L^{C-o(1)}$ 为门槛的抽取可行性**。它不等价于原算术和的最优上界，不能把整数密度下界误读成带 $\Lambda$ 时的下界，更不能由此推断带符号的 $T(N)$ 没有节省。在 §7 的累计提取中，若希望保持更小的 $C$，还可另行优化 Schur 各项和算术比较项的阈值。无论常数如何选，只要高带混合及路径许可仍结合成 (A5.12)，便不能得到 $\gamma>1/2$。

还可把 (A5.12) 中的 $W$ 换成 $v_{\max}$，把 $H$ 换成 $\max_i n_i v_i$。这两项更乐观且依然推出 (A5.15)，所以同样的全部下界成立。即使可以把所有较低带的标号和维数开销在数值上完全抹掉，在常数 $C$ 固定的框架内也不能再改善相应的 $\sqrt r$ 系数。要移走 $1/2$ 的主指数，需要在单个最高带处打破 §6 提出的两个数量级之一，或改用另一种标记对象。

