# F2 第五轮附稿　连续标记区间、逐组列表长度与全模数总量

只用题给 Dirichlet GRH、前稿 [F2_R2.md](F2_R2.md) §§1–8 和 [F2_proof.md](F2_proof.md) §2 中已列的输入。以下直接对完整 $\Lambda$ 的扭曲和结账，无须将单个平衡盒外推。$N$ 为任意充分大偶数，$L=\log N,\ M=\log L$，$1/2<\beta<1$ 固定。记
\[
 T(F;E)=
 \sum_{\substack{2\le q\le N^\beta\\(q,N)=1}}
 (\log q)\max_{y<N}\left|
 \sum_{\substack{n\le y,\ n+qk=N\\k\in E}}
 F(n)\mu(qk)\right|.
\]
定义 $T(F)$ 取 $E$ 为全体正整数。这里保留了较强的截断最大值，故任务方的单端点 $T(N)\le T(\Lambda)$。沿用旧稿
$B(n)=\sum_{d\ell j=n,\ d,\ell>N^{1/5}}\mu(d)\Lambda(\ell)$。

## 1　标记规则与结论

令
\[
 w_i=2^{i-1}M^4,\qquad
 \mathcal P_i=\{p\nmid N:\ e^{w_i}<p\le e^{2w_i}\},\qquad 2w_i\le\sqrt L ,
 \qquad r_i=\log(\sqrt L/w_i).
\]
$p$ 为素数，$r_i\ge \log2$。区间无间隙覆盖从 $e^{M^4}$ 到 $e^{c\sqrt L}$，其中 $1/2<c\le1$。按 $i\bmod4$ 分为四类。在同一类内相邻 $w_i$ 比值为 16，正好符合旧稿 $8C$，这里 $C=2$。定义
\[
 \omega_i(k)=\#\{p\mid k:p\in\mathcal P_i\},\qquad
 V_v(k)=\sum_{i\equiv v\ (4)}r_i 1_{\omega_i(k)>0}.
\]
给定 $A\ge1$，存在固定 $B_*=B_*(A,\beta)$，使得
\[
 E_+=\{k:\max_{0\le v<4}V_v(k)\ge B_*M\},\qquad E_-=\mathbb N\setminus E_+,
\]
满足
\[
 \boxed{ T(\Lambda;E_+)+T(B;E_+)\ll_{A,\beta}NL^{-A}.}\tag{W1}
\]
对任意这些固定 $B_*$，有
\[
 \boxed{T(\Lambda;E_-)+T(B;E_-)
 \ll_{A,\beta}N L^{3/2}\exp(O_{A,\beta}(\sqrt{\log L})).}\tag{W2}
\]
因此完整单端点目标得到
\[
 \boxed{T(N)\ll_{\beta}N L^{3/2}\exp(O_\beta(\sqrt{\log L})).}\tag{W3}
\]
这里在 (W1) 取 $A=1$ 即可。相比固定 $\epsilon>0$ 的 $NL^{3/2+\epsilon}$，(W3) 给出一个不含 $\epsilon$ 的显式余因子。尚未取得 $o(N)$，也尚未把 $3/2$ 降低一个固定常数。

与旧稿不同，这里允许每次抽出的组数 $K$ 增长，且各组的补充列表长度 $J_i$ 不同。以下逐项说明这两处变动。旧稿中本来固定的 $K$ 不能通过让常数无控制地随 $N$ 增长得到本结论。

## 2　标记、选择与短除数

$r_i$ 以步长 $\log2$ 排列，故任意 $S$ 满足 $\sum_{i\in S} r_i\le b M$ 时
\[
 |S|\ll_b\sqrt M,\qquad
 \sum_{\sum_{i\in S} r_i\le b M} C_1^{|S|}
 \le e^{b\sqrt M}\prod_{j\ge1}(1+C_1 e^{-j(\log2)/\sqrt M})
 \le \exp(O_{b,C_1}(\sqrt M))
 \tag{W4}
\]
对每个固定 $b,C_1>0$ 成立。第二步用了 $\sum_{j\ge1}2^{-j/\sqrt M}\ll\sqrt M$。$E_-$ 的实际命中集合 $S$ 满足 $\sum_{i\in S}r_i<4B_*M$。对给定 $S$，在 $S$ 内将“必须命中”的指示作容斥，$S$ 外禁止命中。因此整个 $E_-$ 指示为至多 $\exp(O_{B_*}(\sqrt M))=L^{o(1)}$ 个无命中指示的带符号和，$E_+$ 再取补即可。

令 $Z=\exp(L^{3/4})$，$R(n)=1_{(n,N)=1,\ P^-(n)>Z}$。所有标记素数均小于 $Z$。由 [F2_R2.md §2.2](F2_R2.md) 的 (R4) 同一证明，$F=\Lambda$ 或 $B$ 时
\[
 T(F-RB;E_\pm)=O_*(N),\tag{W5}
\]
其中 $O_*(N)$ 可达任意固定的负对数幂。具体而言，该节将 $E$ 化成无命中指示后，每个指示只需筛掉 $Z$ 以下任意一批素数；取 $\lambda$ 满足 $.4+3\lambda<.5,\ \beta+4\lambda<1$，长尾的 Rankin 因子现在是 $e^{-\lambda L^{1/4}}$。短项按 (R4) 末段以乘法大筛和 (R3) 得 $N^{1/2+\lambda+\epsilon}(N^{.4+\lambda}+N^{\beta/2})$；以上固定次数的损失及 $L^{o(1)}$ 次容斥、外层 $L$ 均可吸收。权的选择不依赖 $q$。

对 $k\in E_+$，按固定次序取首个过阈的类，再按该类自然次序取前若干个命中的区间，恰好首度使 $r_i$ 之和达到 $B_*M$，记这批区间为 $T_0$。则
\[
 B_* M\le\sum_{i\in T_0}r_i\le (B_*+1)M,\qquad K=|T_0|\ll_{B_*}\sqrt M.
\]
按 (W4)，$T_0$ 的总选择数 $L^{o(1)}$。固定 $T_0$ 后，$a$ 在其中每组取一素数，构成平方自由积。对平方自由 $k$，在 $k=ab$ 下，选择权为
\[
 \rho_{T_0}(b)=
 \prod_{i\in T_0}\frac1{1+\omega_i(b)}
 \prod_{\substack{j\equiv i\ (4),\ j<\max T_0\\ i\in T_0\ \text{任取固定一个},\ j\notin T_0}}
     1_{\omega_j(b)=0}\,
 \prod_{\text{更早的类 }v}1_{V_v(b)<B_*M}.
\]
中间乘积只在所选类内取一次。$T_0$ 的 $r_i$ 总和及最后一个入选前的总和已经限定了首度过阈。对所有 $a\mid k$ 求和恰得这批标记被选中的指示。其余权只依赖 $b$。

按 [F2_R2.md §3](F2_R2.md) 以 $qk=ah,\ b=h/q$ 合并，$\rho_{T_0}(h/q)$ 与任意逐模相位和截断放在 $h$ 上。三变量块仍为 (R5)，$\alpha_x,\beta_y$ 分别是 $R(x)\mu(x)1_{x>N^{1/5}}$ 与 $R(y)\sum_{\ell\mid y,\ \ell>N^{1/5}}\Lambda(\ell)$，另一系数在除去外层 $\log q/L$ 后至多 $\tau(h)$。补入非互素项的误差仍由 $p^2\mid qk,\ p>f=\exp(M^4)$ 及固定次除数矩吸收。展开重数至多 $\tau(qk)^2$，与 $K$ 无关。$a\sim Y$ 时
\[
 f/2\le Y\le\exp(O(\sqrt L)),
\]
因所选区间的 $w_i$ 至少按 16 倍增长。此处及以下 (R5)–(R13) 的旧符号 $M$（变量 $x$ 的长度）改记为 $M_x$，本稿 $M$ 恒为 $\log L$。

## 3　矩参数的预算

给定到最后开方前需要的固定节省指数 $E=2A+60$。取 $B_1=E+5$，$B_*=8(E+5)$。对每个所选的 $i$ 令
\[
 J_i=\lfloor e^{r_i/2}\rfloor,\qquad
 \mathcal J=\prod_{i\in T_0}(J_i+1),\qquad
 R_0=\lceil\sqrt{L/M}\rceil,\qquad B_0=K R_0.
\]
各组列表 $G_i$ 取 $J_i+1$ 个互异素数，共有列表取 $J_i$ 个。$V_i=\sum_{p\in\mathcal P_i}p^{-1}=\log2+o(1)$，由前轮 (R3) 前的素数定理一致成立。$p\mid N$ 的影响至多 $O(L/f)$。有
\[
 \begin{split}
 L^{B_*/2}\le\mathcal J&\le L^{(B_*+1)/2+o(1)},\\
 \sum_i(J_i+1)w_i&\ll \sqrt L\sum_i e^{-r_i/2}\ll \sqrt L,\\
 \sum_i(J_i+1)&\ll L^{1/4},\qquad B_0\ll_{B_*}\sqrt L.
 \end{split}\tag{W6}
\]
归一常数 $C_0^2=\prod_i((J_i+1)!V_i^{-J_i-1})$ 满足 $\log C_0^2\ll L^{1/4}M$。沿用旧稿删除各组一素数后的积为 $D\in[d_0,2d_0)$，$W=d_0Y$。于是
\[
 \log W\ll\sqrt L,\qquad
 R_0\big(\log(2W)+\sum_i(J_i+1)w_i\big)
 \ll L/\sqrt M=o(L).
 \tag{W7}
\]
这同时控制路径枚举和真实整数根的 CRT 模数。

## 4　逐项复核模型矩及恢复

### 4.1　比较核

[旧稿 §3–4](F2_R2.md) 先按 (R5) 将 $h$ 作 Cauchy，再展开不同标记积 $a,b$ 的相关。$a,b$ 共享素数的对数 $\ll Y^2/f$ 可直接计所有 $p>f$ 的倍数，长和上的除数二次矩只用 $Y=N^{o(1)}$。比较核频率宽 $2L^{B_1}/Y$，分母至多 $L^{B_1}$。非例外特征下固定位于其余 $K-1$ 组的乘积 $b_0$，对一个标记素数用 (R3) ，损失来自 $\sum1/b_0\le\prod_i(1+V_i)\le e^{O(K)}$ 和固定次对数，节省 $f^{-1/2}$ 足够。例外特征仍按 (R5) 的粗糙 Möbius 和处理，$Z$ 使 Rankin 尾为 $\exp(-c L^{1/4})$ 乘固定次对数。比较核可达任意对数负幂。

### 4.2　模型中的两条良好条件

照旧稿 §5 用 $r_z$ 表示模型位置的实参数，区别于本稿标记分数 $r_i$。

* 第一条需枚举 $\mathcal J$ 种删法，$h\le Y^{.2}$，故总失败概率 $\ll\mathcal J Y^{-.5}$。
* 第二条的失败概率需固定非空组集 $I$ 及其中最大下标 $i_*$，$w_*=w_{i_*}$。在 $I$ 中较小组选出的积为 $Z_1$。$\log\#\{D Z_1\}\le\log\mathcal J+\sum_{i<i_*}2w_i\le w_*/6$，因同一类中 $w_i$ 比 16 及 $w_*\ge M^4$。故整圆上关于 $(D Z_1-D' Z'_1) T_f r_z$ 的小距离事件仍按旧稿的并集和 Markov 给 $O(e^{-5w_*/12})$，其中 $T_f$ 是 $I$ 外各选一素数之积。合计至多 $2^K$ 个 $I$。

因此坏根概率 $\ll f^{-1/3}$，所有常数对增长的 $K$ 已计入。

### 4.3　模型算子

沿用 §5.2 每个 $p$ 上的正交拆分。标量归一因子改成 $\prod_i(V_i(J_i+1))^{-1}$，排列计数中分子为 $\prod_iJ_i!$，分母为 $\prod_i(J_i+1)!$。在 §5.3 的两个正交补下标集都为空的块里，要求新旧素数相异的排除代价由 Schur 检验至多 $e^{O(K)}L^{3B_1}/f$。补齐标记积的系数 $\sqrt{Y\prod_i\nu_i(a_i)}\ll e^{O(K)}$。故该节矩形 Fourier 计算原样给算子界
\[
 e^{O(K)}
 \big(L^{1/2-B_1}+Y^{-.1}\log(2Y)+L^{3B_1}/f\big).
\]
这里 $\log(2Y)\ll\sqrt L$，故不需另取固定 $\theta<1/2$。

在 §5.4 至少一个下标集非空的块，Schur 检验对输入的删法取平均给 $1/\mathcal J$。若输入消耗某个正交补的素数，下标最大的该素数 $p_*$ 有至多 $B_0$ 种。良好条件对每个 $p_*$ 和给定其它自由素数，除质量 $\le f^{-1/4}$ 的情形外，仍使 $D Z_1$ 唯一。$D$ 与 $Z_1$ 的素数由列表与正交补的互斥性区分。故原核的这一方向的绝对和至多
\[
 e^{O(K)}(B_0/\mathcal J+B_0^K f^{-1/4}).
\]
另一方向若没有消耗，原核至多常数乘 $e^{O(K)}$。比较核有消耗的一边为
$e^{O(K)} B_0^K L^{3B_1}(f^{-1}+Y^{-.1})$，另一边至多同一粗界或 $O(e^{O(K)} L^{3B_1})$。这里 $e^{O(K)}$ 覆盖所有 $\prod V_i^{-1}$，原核和比较核分别作 Schur。依 §5.2，保留的正交补集合大小不超过 $B_0$。因 $\log(B_0^K)\ll_{B_*}M^{3/2}$，$f$ 的任意固定正幂足够。合并至多 $4^K$ 个块，总模型范数
\[
 \ll e^{O(K)}
 \left(L^{1/2-B_1}+\sqrt{B_0/\mathcal J}
             + B_0^K L^{3B_1} f^{-.04}\right)\le L^{-E}
\]
由 (W6) 和参数选择成立。根权总量 $\le1$ 仍按每组无序互异列表的概率给出。由此得旧稿 (R7)。

### 4.4　真实格点转移与根号损失

由 (W7)，旧稿 §6.3 长度 $2R_0$ 的每条闭路的全部相对位置、列表的选择数以及指定直线素数总积皆 $\le\exp(O(L/\sqrt M))=N^{o(1)}$。路径权的粗界亦如此。每个良好条件的测试次数、参与的整数乘子和在 $\zeta$ 坐标上可能的端点数均为 $N^{o(1)}$，因本条路径中的单个积至多 $\exp(O(\sqrt L))$ 且下标子集数仅 $2^K$。因此 (R10) 逐根计数和 §6.3 的网格仍有同一固定幂余量，给出 (R11)–(R12)。

需单独核对旧稿 §7.1 在每格取迹后的状态数。在 $u$ 的 $O(L)$ 个不同素因子中选各组的 $J_i+1$ 项，有
\[
 D_0\ll W\exp(O(M\sum_i(J_i+1)))\le\exp(O(\sqrt L)),\qquad
 D_0^{1/(2R_0)}\le\exp(O(\sqrt M))=L^{o(1)}.
\]
旧稿原来此处用 $O(1)$，现在是 $L^{o(1)}$，只在开根后出现一次。参数 $E=2A+60$ 已预留。归一常数虽大，因 $C_0^2\sum_G1/\Pi G\le1$ 和 (R7) 原样成立，不能再把 $C_0^2$ 作为单独的对数损失乘入。回到 (R13) 得 $WX L^{2-E+o(1)}$。

§7.2 恢复原式时，各组的共有列表相异性和避开指定两素数的乘积误差为 $O(\sum_i (J_i+1)^2/f)=O(L^{1/2}/f)$，由独立抽样的并集界。$\prod V_i^{\pm2}$ 的费用 $\exp(O(K))=L^{o(1)}$。恢复标记复幂的随机相位校正 $\exp(2\sum_i 2w_i/L)=O(1)$。$d_0$ 及 $x,y,a$ 的各倍区间仍只需 $O(L)$ 种。故按旧稿 §7.3 开方并合并 (W4) 的选择数、Perron 截点和外层 $\log q\le L$ 的费用，得到 (W1)。

## 5　未标记部分与总和

固定 $q$，用 [F2_R2.md §8](F2_R2.md) 的真实上界筛。在 $E_-$ 上指定允许命中的组集 $S$，$\sum_{i\in S}r_i\le4B_* M$。忽略允许组内必须被命中的条件。对 $p\le N^{(1-\beta)/100},p\nmid q$ 排除 $k\equiv N\bar q\bmod p$。对每个不在 $S$ 的标记素数另排除 $k\equiv0\bmod p$。同时出现两类时它们不同，这是标记时排除 $p\mid N$ 的用途。两类的保留概率 $1-2/p\le(1-1/p)^2$。真素数幂和过小源素数先按 $n$ 计，全部模数合起来 $O(N^{1/2+o(1)})$。由无权 CRT 及旧稿 §8 的分组上界筛，筛误差全体 $q$ 合计为 $O(N^{\beta+.08(1-\beta)+o(1)})$。主项为
\[
 \ll_\beta \frac{N}{\varphi(q)}
 \prod_{\substack{i\notin S\\p\in\mathcal P_i}}(1-1/p)
 \ll_\beta \frac{N}{\varphi(q)}L^{-1/2} M^4\exp(O(|S|)).
\]
末式中全部连续标记素数的乘积由 Mertens 界给出 $O(M^4/\sqrt L)$，$p\mid N$ 的修正为 $1+o(1)$。每个允许组损失有界。以 (W4) 求和后，未标记部分的这个逐模上界为
\[
 \ll_\beta \frac{N}{\varphi(q)} L^{-1/2}\exp(O_{B_*}(\sqrt M)).
\]
对 $\log q$ 加权求和，由 $\sum_{2\le q\le N^\beta}\log q/\varphi(q)\ll L^2$ 推出 (W2) 的 $\Lambda$ 版本，结合 (W5) 即得 $B$ 版本。再由 (W1) 证 (W3)。

## 6　对 $\theta>1/2$ 的限制

本稿优化了每组列表长度，仍未越过最高标记的 $\log p\asymp\sqrt L$。在当前逐轨道传递的充分条件里，即使所有 $J_i$ 取最小常量，只要某组的 $\log p\ge L^\theta$，则 $Y$（选取标记积的倍段）与 $W$ 至少是 $\exp(cL^\theta)$。若继续使用 §4.4 的状态数上界和 (R13) 的固定负对数幂模型节省，需使 $(\log W)/R_0\ll M$。逐路枚举按 (W7) 要求 $R_0\log W=o(L)$。合并要求 $(\log W)^2=o(LM)$，排除固定 $\theta>1/2$。这是所用上界与参数选择的限制，未证明所有迹方法均有这一障碍。

## 7　保留原来的固定标记未命中条件

若仍要求 $k\in E_{\rm old}=\{\nu_{\rm old}(k)<K_{\rm old}\}$，旧参数 $0<\kappa<\theta<1/2,\ C\ge2,\ K_{\rm old}$ 固定，则 (W1) 仍然成立，把 $E_+$ 改为 $E_+\cap E_{\rm old}$。为证此点，先把 $1_{E_{\rm old}}$ 展开为 $O_{K_{\rm old},C}((1+M)^{K_{\rm old}})$ 项不命中指定素数并集的指示 $1_{(k,P)=1}$，这些素数均小于 $Z$。在 (W5) 中合并禁素数并集即可。在 $k=ab$ 上，$1_{(b,P)=1}$ 进入合并的 $h$ 权，$1_{(a,P)=1}$ 进入标记权。§4.1 比较核中，给定其余 $K-1$ 个素数后，单个标记素数的搜索范围被切成 $O_C(1+M)$ 个子区间，(R3) 仍可逐区间应用。§4.4 恢复随机相位时，在 $p\mid P$ 的坐标取期望为零的单位相位，在其它坐标按原构造，因 $(a,b')=1$（此处 $b'$ 是展开平方后的另一标记积），正好恢复两侧标记权；同素数的交叉项已作为小误差另计。故无须筛后的标记组本身具有正密度。以上额外费用均为 $L^{o(1)}$。

对 $E_-\cap E_{\rm old}$，直接以 §5 的非负筛上界覆盖，(W5) 如上取并。于是
\[
 \boxed{\displaystyle T(\Lambda;E_{\rm old})+T(B;E_{\rm old})
 \ll_{\beta,\kappa,\theta,C,K_{\rm old}}
 NL^{3/2}\exp(O_{\beta,\kappa,\theta,C,K_{\rm old}}(\sqrt{\log L})).}
 \tag{W8}
\]
更一般地，若 $E_{\rm old}$ 为 $L^{O(1)}$ 项无命中指示的有界系数线性组合、每项禁素数为 $Z$ 以下 $L^{O(1)}$ 个区间与素数集之交，同一处理仍可使用，只需按给定的对数次数提高 §4 预设精度与 $B_*$。此时若 $E_{\rm old}$ 的指示模长至多 1，未标记部分的正上界仍无额外费用。

## 8　对直接迹估计的实际下界

以下把 §6 的参数比较加强成一项可核验的限制。继续使用 [F2_R2.md §5–7](F2_R2.md) 的模型与真实格矩阵，允许各组 $J_i$ 不同。取非空的一批标记区间，$w_i\ge M^4$，区间对数上下限之比为 2，相邻选定 $w_i$ 比至少 16。假定
\[
 \sum_i (J_i+1)w_i=o(L),\qquad
 \max_i w_i\ge L^\theta,\qquad 1/2<\theta<1,\qquad J_i\ge1.
 \tag{W9}
\]
这里的 $\theta$ 刻意越过 §1 的选择，测试在更大尺度直接使用原证明的可能性。$K\ll M,\ \sum_i\log(J_i+1)\ll M^2$。保留旧稿的良好条件及比较核参数 $B_1$ 为任意固定常数。

有实际的倍区间 $Y,d_0$，$W=d_0Y$，以及两长变量的尺度 $M_x,P\asymp\sqrt N$，使
\[
 \begin{split}
 D_{\max}&\ge W^{1-o(1)},\\
 \frac{C_0^2}{WX}\sum_{\mathcal L}
  \operatorname{tr}_{\rm prim}\big(
   (\mathcal A_{\mathcal L}\mathcal A_{\mathcal L}^*)^R\big)
 &\ge \exp(-O(R M^2))\qquad (R\ge1\text{ 整数}).
 \end{split}\tag{W10}
\]
$D_{\max}$ 为所有格中允许的状态数的最大值，若仅计良好状态结论也成立。$X=M_xP$。这里与旧稿一样，迹的出发点取通常本原的点，中间点允许只在格内本原。下界仅涉及一条边的格点转移，再由 Jensen 得全部高次矩。

### 8.1　指定标记积与一条边

对每组取二进数 $P_i\in[e^{1.2w_i},2e^{1.2w_i}]$，令 $Y=\prod_i P_i$。$a_i,b_i$ 各为不整除 $N$ 的不同素数，落在
$(P_i,(1+10^{-4}/K)P_i]$，记 $a,b$ 为乘积。于是 $Y<a,b\le1.0002Y$，$a\ne b$。所选素数的调和质量逐组 $\gg1/(K w_i)$，由旧稿 (6) 的模 1 素数定理及区间长度可知，剔除 $O(L)$ 个禁素数不影响。每组另取 $J_i$ 个无序互异素数，组成共有列表，避开 $a_i,b_i$，各组的全部共有积为 $D$。$G,G'$ 的积分别为 $D b,D a$。

先不固定 $d_0$。称每组的归一化为 $\mathcal D_i=V_i(J_i+1)$。按 $1/p$ 权、用 §4.4 相同的互异抽样，并取出 $\prod_i \mathcal D_i^{-2}$，有
\[
 C_0^2\prod_i\mathcal D_i^{-2}
 \sum_{D,a,b} \frac1{Dab}
 \gg
 \prod_i\frac{c}{(J_i+1)V_i^3(K w_i)^2}
 \ge\exp(-O(M^2)).
 \tag{W11}
\]
$D$ 在此只按标记素数的无序集合计一次，因不同组互异。每组的成对选取质量在去除对角后仍 $\gg1/(K w_i)^2$。共有列表的无序调和质量为 $(1+o(1))V_i^{J_i}/J_i!$，总相对误差 $\ll\sum (J_i+1)^2/e^{M^4}=o(1)$。将 $D$ 分到至多 $O(L)$ 个二进区间，选其中一个 $D\in[d_0,2d_0)$，(W11) 的最后一个下界仍成立。于是 $\log W\ge\log Y\ge L^\theta,\ \log W=o(L)$。

取 $M_x=P=\sqrt N/3$，$X=N/9$。以通常本原点 $P_1=(u,v)$ 为根，固定 $u/(W M_x)\in[1.5,1.6],\ v/P\in[1.3,1.4]$。写
\[
 j=D(b-a),\qquad z=(h,j),\quad
 \tau=h-j\zeta\in[1.01,1.02],\qquad (h,j)=1 .
\]
由 (R9)，新点 $(u\tau,v\tau+Nj/u)$ 在 (R8) 范围并在格内本原，因为 $0<|j|\le .0004W$。相对行列式恰为 $j$，原核等于 1，比较核模长 $\ll L^{3B_1}/Y=o(1)$。若两状态均良好且标记素数直线符合，矩阵元模长至少为 $\frac14\prod_i\mathcal D_i^{-1}$。根上 $G$ 的直线是 $[\mathbf e_1]_p$，另一点 $G'$ 的直线是 $[z]_p$，在 $p\mid D$ 时相容。故 (R10) 所需指定的直线总概率为 $\prod_{p\mid Dab}1/(p+1)\asymp1/(Dab)$。

### 8.2　保证两个端点均良好

在 $\zeta$ 的 Lebesgue 测度下对 $h$ 相加，上述 $\tau$ 条件及 $(h,j)=1$ 的总量为 $.01\varphi(|j|)/|j|\gg 1/M$。这是固定 $\tau$ 后 $h$ 在长 $|j|$ 的半开区间内，恰好各取一个模 $|j|$ 的类。根的坏条件质量 $\ll e^{-M^4/3}$，因每个 $\zeta$ 最多一个可取的 $h$。§4.2 对现在的 $K\ll M,\log\mathcal J\ll M^2$ 仍适用。

对第二点不能简单乘 $|j|$。取补向量 $(s,t)$，$ht-js=1$，则
\[
 r_z=\frac{t}{j}-\frac{1}{j\tau}\pmod1,\qquad t\equiv h^{-1}\bmod |j|.
\]
对于每个单位类 $h$，用 $d\zeta=d\tau/|j|$ 的绝对测度作变量替换。随着 $\tau$ 在指定区间内变化，$r_z$ 在长小于 $1/|j|$ 的区间中变化，不同的 $h$ 类对应的这些区间互不相交，且相对于 $dr_z$ 的密度为 $\tau^2\le2$。故第二点的坏条件总量也 $\ll e^{-M^4/3}$。留存良好边的 $\zeta$ 质量 $\gg1/M$。

对每个 $D,a,b,h$，相应的 $\zeta$ 约束为至多 $N^{o(1)}$ 个区间，按旧稿 §6.3 的端点计数即可。所有 $D,a,b,h$ 的组数、各指标的绝对权和 $C_0^2$ 也在 $N^{o(1)}$ 内，由 (W9) 即得。此时只使用一次 (R10)，总误差 $\ll WX N^{-.05+o(1)}$。因此 (W11) 给出
\[
 C_0^2\sum_{\mathcal L}\operatorname{tr}_{\rm prim}
 (\mathcal A_{\mathcal L}\mathcal A_{\mathcal L}^*)
 \ge WX\exp(-O(M^2)).
\]
这里各选择不会对同一有向边重复计数，因两列表唯一给出 $D,a,b$，根补向量按 (R9) 固定后 $h$ 亦唯一。

### 8.3　高次矩、状态数以及对 (R13) 的含义

通常本原根的数目乘 $C_0^2$ 至多 $O(WX)$，因为指定 $G$ 后计 $u$ 的倍数及 $v$ 即可，用 $C_0^2\sum_G1/\Pi G\le1$。对正半定矩阵 $\mathcal B=\mathcal A\mathcal A^*$ 有 $(\mathcal B^R)_{ss}\ge(\mathcal B_{ss})^R$。对根再用一次 Jensen，即得 (W10) 第二式，且与 $R$ 的上限无关。

要估状态数，在上述一条边计数中，固定根与列表 $G$ 后，可供选择的另一端状态数粗计 $\le W^{1+o(1)}$ 并不足够。可直接改为只要求根列表。上面 $D,b$ 的选择给 $W<\Pi G<3W$。同一 $G$ 至多 $\mathcal J$ 种删法，和每个 $D,b$ 兼容的 $a$ 按 $1/a$ 求和至多 $O(1)$。由 (W11) 得
\[
 C_0^2\sum_{\substack{G\\ W<\Pi G<3W}} 1/\Pi G
 \ge\exp(-O(M^2)).
\]
对于各个这样的 $G$，根在规定盒上满足良好条件的 $\zeta$ 测度为 $1-o(1)$，用 (R10) 即有满足条件的通常本原根总数 $\gg WX \exp(-O(M^2))/C_0^2$。格的总数为 $N\prod_{p\mid N}(1+1/p)\ll N M$，由模素数幂的本原向量数除以单位数再用 CRT 得出。又
\[
 \log C_0^2\ll M\sum_i(J_i+1)=o(\log W)
\]
因 $w_i\ge M^4$ 且 $D\ge\prod_i e^{J_iw_i}$。由 $X=N/9$ 即有 (W10) 第一式。

旧稿 (R13) 的向量 $F$ 在这里也有
\[
 C_0^2\sum_{\mathcal L}\|F\|_2^2\gg WX\exp(-O(M^2)).
\]
事实上在 $W<\Pi G<3W$ 上，取 $u=(\Pi G)x,v=y'$，$x,y'$ 为 $[M_x,2M_x]$ 内两个不同的大素数且不整除 $N$。$u,v$ 通常本原，落入 (R8)，$\alpha_x=-1,\ \beta_v=\log v$。这只用到旧稿 §7.1 未乘良好条件的 $F$。即使要求根良好，也可按 (R10) 的坏根上界扣去 $O(WX e^{-M^4/3})$ 的归一化数量，远小于素数对的贡献。

所以若在 (R13) 中继续把向量二次型换成 $D_0 L^2\operatorname{tr}_{\rm prim}(\mathcal B^R)$，$D_0\ge D_{\max}$，则该**上界表达式本身**除以 $WX$ 至少为
\[
 \exp\left(\frac{(1-o(1))\log W}{2R}-O(M^2)\right).
\]
当 $R\log Y\ll L$，指数至少 $c L^{2\theta-1}-O(M^2)$，连固定负对数幂都不可能得到。该约束比旧稿直接路径枚举的 $R\log W=o(L)$ 更宽。这一结论只排除保留上述换迹损失并停留在该矩阶的方案。未给出原扭曲和的下界，也未排除通过保留 $F$ 的相关或改造核得到新的估计。

## 9　新方案剩余概率的渐近常数

接 [F2_R5_density.md §8](F2_R5_density.md) 的记号。那里的 (D5.16) 和 (D5.17) 已给出对数渐近及 $\Omega(k)$ 的中心位移。以下只精化子集分拆计算。令
\[
 h_0=4\log2,\quad Y=B_*M/h_0,\quad
 I(\sigma)=\int_0^\infty\log(1+e^{\sigma-x})\,dx,\quad I_0=I(0)=\pi^2/12 .
\]
这里的 $Y$ 是本节的分数门槛。独立公平模型下 $U_-=\mathbb P(E_-)$ 的渐近式为
\[
 \boxed{\displaystyle
 U_-\sim\frac{h_0 M^3}{16\sqrt2\,\pi^2 I_0 B_*\sqrt L}
 \exp\!\left(8\sqrt{I_0B_*M/h_0}\right).}
 \tag{W12}
\]
特别，由 [F2_R5.md (V11)](F2_R5.md) 可代入完整正权的主项。下文证明也给出实际命中组数在 $M^{1/4}$ 尺度的极限。

### 9.1　带实权的子集计数

每一类内按分数上升排列，令 $x_j=j+\delta$，$0\le j<J$，$J\asymp M$，$1/4\le\delta<5/4$，使分数为 $h_0 x_j$。对固定紧区间内的实 $\sigma$ 一致有
\[
 \begin{split}
 Z(\sigma)&=\sum_{S\subseteq\{0,\ldots,J-1\},\ \sum_{j\in S} x_j<Y} e^{\sigma|S|},\qquad
 t=\sqrt{I(\sigma)/Y},\\
 Z(\sigma)&=(1+o(1))(1+e^\sigma)^{1/2-\delta}
 \frac{\sqrt t}{\sqrt{4\pi I(\sigma)}}\exp(2\sqrt{I(\sigma)Y}).
 \end{split}\tag{W13}
\]
证明如下。独立 Bernoulli 变量 $X_j$ 取 1 的概率为
$p_j=(1+e^{t x_j-\sigma})^{-1}$。令 $U=\sum x_j X_j,\ W=t(U-Y),\ F=\prod_j(1+e^{\sigma-t x_j})$。则
\[
 Z(\sigma)=e^{tY}F\,\mathbb E[e^W1_{W<0}].
\]
用逐段梯形公式，函数 $f(x)=\log(1+e^{\sigma-x})$ 及其前两阶导数在非负半轴上均 $\ll e^{-x}$，故
\[
 \sum_{j<J} f(t x_j)
 =t^{-1}\int_{t\delta}^{\infty}f(x)\,dx+\tfrac12 f(t\delta)+O(t)
 =I(\sigma)/t+(1/2-\delta)\log(1+e^\sigma)+O(t).
\]
这里补去 $j\ge J$ 的费用为 $O(e^{-tJ}/t)$。同一计算用于 $x/(1+e^{x-\sigma})$ 和 $x^2 e^{x-\sigma}/(1+e^{x-\sigma})^2$，分部积分得
$\mathbb EU=I(\sigma)/t^2+O(1)$ 及 $\operatorname{Var}U=2I(\sigma)/t^3+O(1/t)$。又
$\sum x_j^3\mathbb E|X_j-p_j|^3\ll t^{-4}$。

记 $\phi(u)=\mathbb E e^{iuW}$。由三阶展开，对有界 $v$ 一致有
$\phi(v\sqrt t)=e^{-I(\sigma)v^2}+o(1)$。确切说，中心化后各项的三阶余量总和 $\ll |v|^3 t^{9/2}t^{-4}$，最大单项二阶量 $\ll v^2 t$，均足够。为控制其它频率，从 $0\le j\le1/t$ 这批 $p_j$ 与 $1-p_j$ 均有统一正下界得
\[
 |\phi(u)|\le\exp\!\left(-c\sum_{0\le j\le1/t}(1-\cos(ut x_j))\right)
 \le
 \begin{cases}
 \exp(-c' u^2/t), &|u|\le1,\\
 \exp(-c'/t), &1\le |u|\le t^{-1/2}.
 \end{cases}
\]
第一段直接用二次下界。第二段在 $1\le |u|\le20$ 用黎曼和及 $\int_0^1(1-\cos(ux))dx$ 的正下界，$20\le |u|\le t^{-1/2}$ 用几何和的界 $\pi/(|u|t)$。

故对每个光滑紧支撑函数 $g$，
\[
 t^{-1/2}\mathbb E g(W)=
 \frac1{\sqrt{4\pi I(\sigma)}}\int_{\mathbb R}g(w)\,dw+o(1).
\]
事实上对 $\widehat g(u)=\int g(w)e^{-iuw}dw$ 作 Fourier 反演，$|u|>t^{-1/2}$ 的尾由光滑性可略，余段按上述估计及 $u=v\sqrt t$ 即得。取覆盖单位区间的非负光滑上界及其任意平移，因 Fourier 变换模长不变，亦得 $\mathbb P(a\le W\le a+1)\ll\sqrt t$ 一致于 $a$。于是 $g(w)=e^w1_{w<0}$ 也成立，先在有限区间用光滑上下界夹逼，再对负半轴尾部按单位区间求几何和。此步允许分数恰好落在阈值，严格不等号保留。积分为 1，代回得 (W13)。

### 9.2　四类相乘及波动

记总组数为 $s_-$，最小分数为 $r_{\min}=\log(\sqrt L/M^4)-(s_--1)\log 2$。四个偏移量依次为 $(r_{\min}+j\log 2)/h_0$，$j=0,1,2,3$。因此
\[
 2^{-s_-}\prod_{v=0}^3 2^{1/2-\delta_v}
 =2^{-s_-+1/2}e^{-r_{\min}}=\frac{M^4}{\sqrt{2L}}.
\]
四个 (W13) 的其余因子在 $\sigma=0$ 给出 $\exp(8\sqrt{I_0Y})/(16\pi^2 I_0Y)$。此即 (W12)，不含偏移造成的周期振荡。

设 $R_-$ 为四类总命中组数，令
\[
 D(\sigma)=8\sqrt{I(\sigma)},\qquad
 D'(0)=4\log 2/\sqrt{I_0},\qquad
 D''(0)=2(I_0-(\log2)^2)/I_0^{3/2}>0 .
\]
将 (W13) 的四类乘积除以其在零点的值，令 $\sigma=uY^{-1/4}$，对固定实 $u$ 用 Taylor 展开，即有
\[
 \mathbb E\!\left[\exp\!\left(u\frac{R_--D'(0)\sqrt Y}{Y^{1/4}}\right)\ \middle|\ E_-\right]
 \ \longrightarrow\ \exp(D''(0)u^2/2).
\]
故 $(R_--D'(0)\sqrt Y)/Y^{1/4}$ 在条件分布下趋于均值 0、方差 $D''(0)$ 的正态分布。由主稿 (V12)–(V13) 的总变差及 §4.3 的两端控制，分布收敛也适用于主稿 (V1) 的 $U_{E_-}^{\rm abs}$ 正权归一化结果。这里仅转移分布收敛，未将无界矩母函数直接移植到被舍去的模数段。

