# F1 第二轮　依频率长度调整逆元和的放大参数

以下以 [F1_trispectral.md](./F1_trispectral.md) 的 (J2)、第 3–5 节及第 8 节为前提，沿用其中的已发表谱估计和题准 Dirichlet GRH。这是对工作稿的进一步推导，仍待独立复核。两处应用分别保留 [F1_signed_k.md](./F1_signed_k.md) (K13) 及 [F1_BC.md](./F1_BC.md) (B4) 的条件。前者要求两条自由变量，后者用到一个短素因子标记。没有得到对全部模数及未标记项的任意对数节省。

## 1　尺度随参数变化的估计

记 $m\sim X$ 为 $X<m\le2X$，$e_n(u)=\exp(2\pi i u/n)$。设 $X^{1/2}\le Y\le X$，$1\le |T|\le X^{C_0}$ 为整数，$C_0$ 固定，$A\ge1$。对三列模长至多 1 的任意复系数，记
\[
 \mathcal S=\sum_{\substack{m\sim X,\ n\sim Y,\ (m,n)=1\\1\le a\le A}}
       \alpha_m\beta_n\nu_a e_n(Ta\overline m),
 \qquad Z=1+\frac{|T|A}{XY}.
\]
令
\[
 \vartheta=\frac7{64},\quad
 \alpha=\frac{25}{192},\quad \beta=\frac7{384},\quad
 \gamma=\frac{\alpha}{1-\beta}=\frac{50}{377},\qquad
 U_0=\frac{XA}{Y}.
\]
本文的 $P$ 专指放大素数的尺度。取
\[
 1\le A\le X^\gamma,\qquad
 P=10 X^\alpha\min(X^\gamma,U_0)^\beta .
 \tag{AD1}
\]
当 $Z=X^{o(1)}$ 时，无须任何平方自由支撑条件，有
\[
 \boxed{\quad |\mathcal S|\ll X^{3/2+o(1)}\sqrt{YA/P}.\quad}
 \tag{AD2}
\]
相位换成 $e_m(Ta\overline n)$ 时也成立。实际应用中用以下两式分别控制长短边不等和长短边相近的情形。
\[
 \sqrt{\frac{U_0}{P}}=\frac1{\sqrt{10}}
   \left(\frac{U_0}{X^\gamma}\right)^{377/768}
      \quad(U_0\le X^\gamma),\qquad
 \sqrt{\frac{A}{P}}\le \frac1{\sqrt{10}}
   \left(\frac{A}{X^\gamma}\right)^{377/768}
      \quad(A\le X^\gamma).
 \tag{AD3}
\]
第二式使用 $\min(X^\gamma,U_0)\ge A$，对任意 $Y$ 都成立。由于 $P$ 随 $A$ 变化，不能在 (AD2) 右侧一律把 $P$ 换为 $10X^\gamma$。

### 1.1　证明

由 (AD1) 有 $P\ge10X^\alpha A^\beta\ge10 A$，且 $10X^\alpha\le P\le10X^\gamma$。按 (J16) 先固定短边 $n$ 的平方满部分 $s\le P^2$。尾部 $s>P^2$ 的总贡献为 $O(XYA/P)$，因为 $\sum_{s>P^2}^{\rm 满}1/s\ll1/P$。它与 (AD2) 主尺度的比为 $O(\sqrt{YA/(XP)})=O(1)$。固定 $s$ 时，两次出现的 $n_i=s h_i$ 都有 $h_i$ 平方自由、$(h_i,s)=1$，故 $s\mid g=(n_1,n_2)$ 且 $t=t_1=1$。

第一次对角仍用原稿第 8.1 节。放大素数 $p>P$ 不能整除 $s$，因为 $p^2>P^2$。对 $n_1p=n_2q$ 且 $ap\ne bq$ 的部分，按 $p=q$ 和 $p\ne q$ 分别使用该节的公因子和界，相对 $XYPA/s$ 的代价为
\[
 X^{o(1)}\left(\frac{As}{Y}+\frac{AP\sqrt{sY}}X\right)
 \ll X^{-1/2+o(1)} P^3.
\]
这里 $3\gamma<1/2$。$ap=bq$ 的计数仍为 $O(XYPA/s)$。

非对角上，使用原稿的 $|d|\sim D$、$Dg\le8YP/X$ 以及第二种 Cauchy (J6)。沿用 (J7)–(J10) 时，(J2) 的层为 $RQ$，其中 $R=P_1gtl$，$P_1=[p,p']\ge P$，$V=Y/g$。保留以下更小的谱因子
\[
 |T|^\vartheta+(V^2/R)^\vartheta
 \ \le\ \Xi^\sharp:=|T|^\vartheta+(Y^2/P)^\vartheta
 \ \ll X^{o(1)}(XY/A)^\vartheta .
 \tag{AD4}
\]
末步用了 $Z=X^{o(1)}$ 和 $A\le P,\ Y\le X$。这一步同时控制普通谱和例外谱，旧形式产生的公因子范数仍按 (J11) 处理。这里无须 (J5)。原稿 (J9) 对 $M/(RQ)$ 的估计只用了 $A<P$ 及 $l\ge Dgt$，对 $F_0/(RQ)$ 用了 $P_1\ge P,\ D\ge1/2,\ U\le X$，均保持不变。

对 $\Delta\ne0,\ f\ne0$，(J10) 与加权范数合计给每组 $p,q,p',q',d,d',z$ 的界
\[
 X^{o(1)}\Xi^\sharp YP^2\sqrt g\ A^{e_0/2} J_{d,d',z}^{1/2},
 \qquad e_0=1_{p=p'}+1_{q=q'}.
\]
这里使用第 8.3 节的重数估计。无重复时由 (J18) 及 $O(gP^4D^2)$ 个候选项，根号之和至多 $X^{o(1)}\sqrt g\,P^4D^2 A^2$。有重复时用 (J11)、至多 $g$ 个 $z$ 及 $\sum^{\rm 重复} A^{e_0/2}\ll P^3\sqrt A+P^2 A\ll P^4/\sqrt g$，得到同一界。这里 $g\le8P$。证明 (J18) 所需的剩余类模数界仍由 $2gD\le16P$ 给出。故
\[
 |\mathcal E^{\ne,\ne}|\ll X^{o(1)}\Xi^\sharp Y P^6 D^2 A^2g .
\]
代回 (J6) 的 $Y^2/g$ 因子并开平方，保留 $Y/X$ 的比例。这部分相对 $XYPA$ 的代价至多
\[
 \begin{aligned}
 X^{o(1)}\frac{\sqrt{\Xi^\sharp}\sqrt Y\,P^2 D}{X}
 &\ll \frac{X^{o(1)}}g
      X^{-25/64} P^3 A^{-7/128}
        (Y/X)^{3/2+7/128}\\
 &\ll \frac{X^{o(1)}}g .
 \end{aligned}
 \tag{AD5}
\]
确因 $3\alpha=25/64,\ 3\beta=7/128$，故 $X^{-25/64}P^3 A^{-7/128}\le10^3(X/Y)^{7/128}$。

其余两项分别是 (J12) 中的 $g^{-3/2}$ 和 $X^{-1/2}P^2 A g^{-3/2}$，仍至多为 $O(g^{-3/2})$，另许 $X^{o(1)}$ 损失。对 $s\mid g,\ g\le8P$ 求和，$\sum 1/g\ll\log(2P)/s$。这就给出 $\mathcal Q_s\ll X^{o(1)}XYPA/s$。由 [F1_trilinear.md](./F1_trilinear.md) (H3) 开根再用 $\sum_{s\le P^2}^{\rm 满}s^{-1/2}\ll\log(2P)$，证得 (AD2)。相位方向互换按该稿 (H1) 后的互易及三次分部求和，额外代价 $O(Z^3)$。

### 1.2　固定幂的量词

同原稿第 6 节，任取固定 $\delta>0$ 和 $C_0$，存在固定 $\sigma>0$，使 $Z\le X^\sigma$ 时 (AD2) 的两方向估计均可将 $X^{o(1)}$ 换为 $X^\delta$。否则对 $\sigma=1/i$ 依次取 $X_i\to\infty$ 的反例，由 (AD2) 在该序列上取损失 $O(X_i^{\delta/2})$ 矛盾。这一量词包括所有符合 (AD1) 的 $A$ 和 $Y$。

## 2　以 k 取绝对值，两条自由变量

沿用 [F1_signed_k.md](./F1_signed_k.md) 第 9 节 (K13) 的 $M=N^u,\ K=N^\kappa$，原来的区间、系数、互素条件、$b_k(q)$ 总变差及 $\zeta(k,q)$ 的两种选择均保留。将 (K12) 替换为
\[
 \boxed{\quad D\ge N^\xi,\qquad
     \max(u,\kappa)\le\frac{377}{704}-\xi,\qquad 0<\xi<1/100.\quad}
 \tag{AD6}
\]
则 (K13) 的左侧为 $O(N^{1-c})$，其中 $c=c(\xi)>0$。两列均无平方自由的额外要求。

先令 $\zeta=1$。在第 1.2 节取 $\delta=\xi/100$、$C_0=4$，再取固定 $0<\lambda<\min(\xi,\sigma)/100$。如 (K13) 的证明作平滑分格和 Poisson，端点误差为 $O(N^{1-\lambda+o(1)})$，(K14) 给出的零频总计 $O(N^{1-\xi/2+\lambda+o(1)})$。当非零频上限 $H=N^{2\lambda}MK/N$ 至少为 1，取
\[
  X=\max(M,K),\qquad Y=\min(M,K),\qquad A=H,\qquad T=\pm N.
\]
有 $X\ge N^{1/2-\lambda}$，$Y\ge N^{1-377/704+\xi-2\lambda}\ge\sqrt X$，$Z=1+N^{2\lambda}\le X^\sigma$。又
\[
 \frac{U_0}{X^\gamma}=N^{2\lambda-1}X^{2-\gamma}
       \le N^{2\lambda-(704/377)\xi}<1 ,
\]
故 $A\le U_0\le X^\gamma$。在全部频率子段均使用同一上限 $A=H$，以系数截断子段。提出 $N/(MK)$，光滑权分离损 $N^{6\lambda+o(1)}$，格子数 $O(N^\lambda)$。由 (AD2) 和 (AD3) 第一式，非零频总贡献除以 $N$ 后至多
\[
 N^{7\lambda+\delta+o(1)}\sqrt{\frac{XA}{YP}}
 \ll N^{(7+377/384)\lambda+\delta-(11/12)\xi+o(1)}.
\]
这有固定余量。若计入 $k=K$ 这个左端点，$H\ge1$ 时 $K\ge Y$ 有幂次下界，原和按 $n\equiv N\bmod k$ 计数即可，$H<1$ 时原零频估计已包含该点。

当 $\zeta=\mu^2(q)1_{(q,kN)=1}$ 时，先以 $\xi/2$ 取得前述固定幂省 $c_0>0$，再令 (K13) 证明第 9.3 节的截断指数 $0<\rho<\min(\xi,c_0)/100$。两尺度指数各至多增加 $3\rho$，仍满足换成 $\xi/2$ 的 (AD6)。求和损失至多 $N^{2\rho+o(1)}$，尾部 $O(N^{1-\rho+o(1)})$，得到所需结论。

例如 $377/704=0.53551136\ldots$，在 (K15) 中取 $V=N^{.005}$，可同时取 $N^{.2}<d\le N^{.53050}$、$k\le N^{.53550}$，用 $\xi=.00001$ 即可。这里仍须把全部 $\ell>V$ 和自由 $j$ 合为长约数和。直接以两次 $\Lambda=\mu*\log$ 展开的有符号组合，两约数上限可同取 $N^{.53550}$，保留 $D\ge N^\xi$。没有给自由变量 $q$ 逐个任意相位。

### 2.1　与非对称条件的关系

也可在 F1_trispectral.md §9 的证明中直接用 (AD4) 的 $\Xi^\sharp$ 代替 (J19) 中的 $\Xi$。该证明在 $t=t_1=1$ 下先对 $g$ 平均，而 (AD4) 的上界与 $g$ 无关。令 $x=\max(u,\kappa),\ y=\min(u,\kappa)$。与 (AD6) 相同的结论可用更宽的条件
\[
 D\ge N^\xi,\qquad 4x+\frac32 y+\frac7{128}\le3-\xi,\qquad
 0<\xi<1/100 .
 \tag{AD7}
\]
此处直接选 $P=N^{2x-1+\eta}$，$\eta=\xi/20$，不用 (AD1)。若 $H\ge1$ 且 $\lambda<\eta/100$，则 $x+y\ge1-2\lambda$，联立 (AD7) 得 $1/2-\lambda\le x<.58,\ y>.41$。因而 $X^{\eta/2}\le P\le X^{.4}$，$A<P$。此时 $Y^2/P=N^{2(y-x)+1-\eta}\le N$，故 $\sqrt{\Xi^\sharp}\ll N^{7/128}$。(J19) 的第三项指数至多 $4x+3y/2+7/128-3+3\eta\le-\xi+3\eta$。前两项指数为 $x-1+2\lambda$ 及 $2x+3y/2-2+\eta+2\lambda$，后者由 (AD7) 与 $x\ge1/2-\lambda$ 至多 $-7/128-\xi+\eta+4\lambda$。

这里的量词转换在满足上述三项有界的参数族内进行，先取 $\delta=\eta/100$ 和相应的 $\sigma$，再取 $\lambda<\min(\eta,\sigma)/100$。非零频相对界为 $N^{7\lambda+\delta+o(1)}\sqrt{XA/(YP)}=N^{8\lambda+\delta-\eta/2+o(1)}$。附加平方筛时 (AD7) 左边增加至多 $(4+3/2)3\rho<\xi/2$，其余同上。

## 3　以 q 取绝对值，短素因子标记

本节以 $P_{\rm tag}$ 表示 [F1_BC.md](./F1_BC.md) (B4) 的标记素数尺度，$R$ 表示该式的模数尺度，$P$ 仍为 (AD1) 的放大尺度。将 (B4) 中的两个上限改为 $R\le N^{r_0}$、$P_{\rm tag}\le N^{p_0}$，其中 $r_0,p_0>0$ 固定且满足
\[
       \boxed{\qquad 704r_0+1863p_0<377 .\qquad}
 \tag{AD8}
\]
其余条件不动，(B4) 的结论仍成立。特别保留 $MP_{\rm tag}=N^{1+o(1)}$ 的原窄范围和 $X_0/(M P_{\rm tag})\le N^{o(1)}$。

只需重算 (B8) 的非零频。因 $r_0+p_0<377/704$，$R/M$ 有固定幂省。原稿删去 $p\mid X_0$、第一次对角和零频的界均仍成立。固定两个不同的标记素数 $p_1,p_2\sim P_{\rm tag}$，$h\mid p_1-p_2$，令 $S=R/h$。取非空频率段 $|b|\sim B$，$1/2\le B\le N^\varepsilon R^2/(hM)$，并取
\[
 X=\max(p_1,p_2)S,\quad Y=\min(p_1,p_2)S,\quad
 A=2B,\qquad T=\pm X_0(p_1-p_2)/h .
\]
有 $X\asymp Y\gg P_{\rm tag}M/(N^\varepsilon R)\gg N^{.46}$，$\varepsilon$ 按固定余量取得足够小，$T$ 非零且受 $X$ 的固定次幂控制。由 $|p_1-p_2|\ll P_{\rm tag}$ 得 $Z\ll N^{\varepsilon+o(1)}$。写 $r=\log_N R,\ p_*=\log_N P_{\rm tag}$，则
\[
 \frac{A}{X^\gamma}
  \ll N^{\varepsilon+o(1)+(704r+327p_*-377)/377}
               h^{-327/377}.
\]
由 (AD8) 得 $A\le X^\gamma$。先取第 1.2 节的 $\delta$ 远小于 (AD8) 的余量，再按所得 $\sigma$ 和余量取 $\varepsilon$，可保证 $Z\le X^\sigma$。

对 $p_2s_1,p_1s_2,|b|$ 三列用 (AD2) 或互易版。固定 $p_1,p_2,h$ 后两长列按稀疏支撑零延拓，互素限制和剩余相位按 (B8) 分离。提出 $Mh/R^2$，以 $M/h$ 为单位，所得界为
\[
 \begin{aligned}
 &N^{O(\varepsilon)+O(\delta)+o(1)}
       \frac{X^2}{S^2}\sqrt{\frac A P}\\
 &\quad\ll
 N^{O(\varepsilon)+O(\delta)+o(1)}
   P_{\rm tag}^2\left(\frac{A}{X^\gamma}\right)^{377/768}\\
 &\quad\ll
 N^{O(\varepsilon)+O(\delta)+o(1)+(704r+1863p_*-377)/768}
        h^{-327/768}.
 \end{aligned}
 \tag{AD9}
\]
第二行特意用 (AD3) 的第二式。频率段缩小时 $P$ 可以一起缩小，$\sqrt{A/P}$ 的上界仍带正幂 $A^{377/768}$，故可直接代入 $B$ 的上限。$1863=327+2\cdot768$ 已含稀疏支撑的代价。恢复 $1/h$ 后对 $h$ 的级数收敛，再对频率段和至多 $O(P_{\rm tag}^2)$ 个素数对求和，相对 $MP_{\rm tag}^2$ 仍有固定幂省。由此得到 (B6) 和 (B4)。

当 $p_0=.00002$ 时，可取 $r_0=.53545$，因为 $704r_0+1863p_0=376.99406$。若标记限于 (B1) 的 $\exp(L^{.1})$ 至 $\exp(L^{.95})$，其中 $L=\log N$，则 $P_{\rm tag}=N^{o(1)}$，可先取任意固定 $r_0<377/704$，再取足够小的 $p_0$。因此在 $N^{.456}\le Q\le N^{.51}$ 中，(B1) 的 $h=d\ell$ 上限可改为 $N^{r_0}$，$k$ 仍须带标记且 $j=n/h$ 自由。无标记的 (B2) 中，误差的模数和项改成 $N^{3r_0/2+o(1)}$，仍有固定幂省，原调和质量条件不变。

### 3.1　保留两列的倍数条件

结合 F1_trispectral.md 第 11 节 (J22) 的倍数支撑及第 9.1 节的随机赋值，(AD8) 可以进一步放宽到
\[
        \boxed{\qquad 704r_0+1095p_0<377 .\qquad}
        \tag{AD10}
\]
例如 $p_0=.00002$ 时可取 $r_0=.53548$，此时左边为 $376.99982$。对于 $P_{\rm tag}=N^{o(1)}$，得到的上限仍是固定小于 $377/704$。

先证明在 (AD1) 下，若 $\alpha_m,\beta_n$ 分别只支撑于 $r_1\mid m,\ r_2\mid n$，则 (AD2) 右侧可再除以 $\sqrt{r_1 r_2}$。无项的情形跳过。若 $r_2>P^2$，平凡界 $O(XYA/(r_1 r_2))$ 与所需尺度之比至多
\[
       O\!\left(\sqrt{\frac{YAP}{Xr_1r_2}}\right)=O(1).
\]
若 $r_2\le P^2$，先剔除整除 $r_2$ 的放大素数，只损 $O(\log X)$ 个。对短列用随机赋值代替按平方满部分切分。每个素数 $p\le2Y$ 独立选取正整数 $c_p$，取 $j$ 的概率为 $1/(j(j+1))$。把 $\beta_n$ 乘
$\prod_{p^j\parallel n}j(j+1)1_{c_p=j}$，期望恢复原列，代价至多 $\tau(n)^2=X^{o(1)}$。固定选择后，两次出现的 $n_i$ 有 $t=t_1=1$ 且 $r_2\mid g$。

在 (H3) 的第一个因子中只数 $r_1\mid m$，因子至多 $X^{2+o(1)}/(r_1P^2)$。第一次对角的计算仅需 $r_2\mid n_i$ 及放大素数不整除 $r_2$，故第 1.1 节的对角界取 $s=r_2$，给出 $X^{o(1)}XYPA/r_2$。非对角上 (AD5) 是逐个 $g$ 的估计，其余两项有更强的 $g^{-3/2}$ 衰减。对 $r_2\mid g,\ g\le8P$ 求和，$\sum 1/g\ll\log(2P)/r_2$，故非对角也满足相同上界。开根即得所需改进。量词转换对 $r_1,r_2$ 一致，因非空时 $r_1\le2X,\ r_2\le2Y$。

在 (B8) 的两长列中，$r_1,r_2$ 正好是 $p_1,p_2$ 的某种排列。故 (AD9) 的 $X^2/S^2$ 代价降到 $O(P_{\rm tag})$，其末行的 $1863$ 换成 $327+768=1095$。条件 (AD10) 仍保证 $r_0+p_0<377/704$ 及 $704r_0+327p_0<377$，可沿用前述尺度、频率上限和光滑分离，求和即得结论。

### 3.2　保留长列的整除条件至第二次 Cauchy 之后

另一个充分条件是
\[
       \boxed{\qquad 704r_0+839p_0<377,\qquad 0<p_0\le .04 .\qquad}
       \tag{AD11}
\]
这里的 $p_0$ 限制用来保证两列的倍数小于放大素数。下文先在 (AD2) 的记号下证明加强的估计，再回到 (B4)。沿用 (J2) 至 (J12) 的局部记号时，$p_0,q_0$ 表示重复放大素数的公因子。

令 $r_1,r_2$ 是两个不同的素数，$1/2\le r_1/r_2\le 2$，支撑如第 3.1 节。记 (AD1) 右侧的放大尺度为 $P_0$，实际取
\[
       P=P_0 r_1^{-1/3},\qquad
       \max(A,r_1,r_2)<P .
\]
则 $P\ge P_0^{3/4}$，特别仍有固定次幂下界。在 (AD1) 的 $A$ 范围及 $Z=X^{o(1)}$ 下有
\[
        |\mathcal S|\ll X^{3/2+o(1)}
              \sqrt{\frac{YA}{P r_1^2 r_2}}
        =X^{3/2+o(1)}\sqrt{\frac{YA}{P_0}}\,
                       r_1^{-5/6} r_2^{-1/2}.
        \tag{AD12}
\]

仍作第 3.1 节的随机赋值。在 (H3) 的第一个因子中只数 $r_1\mid m$，平方和 $\mathcal Q$ 中也保留 $r_1\mid m$，因而现在所需为 $\mathcal Q\ll X^{o(1)}XYPA/(r_1r_2)$。所有可能的 $n_i$ 与 $r_1$ 互素。第一次对角 $n_1p=n_2q=n_*$ 中，若 $ap=bq$，直接计数即够。否则令 $H=T(ap-bq)$，按 $m=r_1m'$ 补全，两种频率的估计为
\[
       X^{o(1)}
       \left(\frac X{r_1 YP}(H,n_*)+\sqrt{YP\,(H,n_*)}\right),
\]
因为 $r_1$ 在模 $n_*$ 下可逆。按原稿第 8.1 节取 $s=r_2$ 后相对所需尺度两项的代价为
\[
       X^{o(1)}\left(\frac{A r_2}Y+
                         \frac{AP r_1\sqrt{r_2 Y}}X\right)
       \ll X^{-1/2+o(1)} P^{7/2}\ll1 .
\]

非对角中 $r_2\mid g$ 且 $(g,r_1)=1$。仍用 (H4) 至 (J6)，保留 $r_1\mid m$ 作为内层条件，$t=t_1=1$。展开 (J6) 后，原来涉及 $d,d'$ 的整除条件成为
\[
        r_1 d\mid up-vq,\qquad r_1d'\mid up'-vq'.
\]
当 $\Delta=0$ 时，(H8) 中每个 $v$ 对应的 $u$ 个数降为 $O(U/(r_1D))$，因为 $r_1D/U\ll r_1P/X\ll1$。故这部分相对 $XYPA$ 的代价为 $X^{o(1)}g^{-3/2}r_1^{-1/2}\ll X^{o(1)}/(g r_1)$，这里用了 $g\ge r_2\ge r_1/2$。

当 $\Delta\ne0$ 时，令 $l'=r_1l=r_1L_0g$，取 $u\equiv zv\bmod l'$。此处 $l'$ 为新模数。两条整除条件化为
\[
      zp\equiv q\bmod r_1 |d|,\qquad
      zp'\equiv q'\bmod r_1 |d'|.
      \tag{AD13}
\]
保留 (J7)，仍用 $w_z=(zp-q)/d$，$w_z'$ 同理。将 (J8) 中 $l,R$ 改为 $l',r_1R$，$v$ 的限制变成 $(v,r_1R)=1$。确实 $r_1\mid m$ 强制 $(v,r_1)=1$，反过来 (AD13) 已保证 $r_1\mid m,m'$ 且 $(u,r_1)=1$。因 $r_1<P$，仍有 $(r_1R,Q)=1$。即使 $r_1\mid dd'$ 也只需按上述乘积模数处理。于是 $F_0,B_*,C$ 分别变为 $r_1F_0,r_1B_*,\sqrt{r_1}C$，所以 $F_0/B_*$、$C/\sqrt{F_0}$ 及 $|T||\Delta|F_0/C^2$ 均不变。零频比原界省 $r_1$，代回 (J6) 后同样至多付 $X^{o(1)}/(g r_1)$。

非零频的 (AD4) 仍适用。由 $(T\Delta,r_1B_*)\le r_1(T\Delta,B_*)$，向量范数至多增加 $\sqrt{r_1}$。为抵消这一项，注意 (AD13) 若相容，必有
\[
                   p q'\equiv p' q\bmod r_1 .
\]
固定 $p,q,p'$ 便确定 $q'$ 的一个类，至多 $O(P/r_1)$ 个可能。无重复情形的候选数降到 $O(gP^4D^2/r_1)$。(J18) 的加权和上界仍然成立。具体地，(AD13) 相容时 $z=z_0+r_1 L_0 j,\ j\bmod g$，(J17) 前的线性同余系数变为 $\pm r_1 H_1$，因 $(g,r_1)=1$，解数仍至多 $(H_1,g)$。乘 $cii'$ 得到的必要条件也仍为原式，故按 (J17) 到 (J18) 的推导即可。配合候选数用 Cauchy，根号之和节省 $\sqrt{r_1}$。有重复时，用同一相容条件有
\[
       \sum^{\rm 重复} A^{e_0/2}
           \ll P^3\sqrt A/r_1+P^2 A
           \ll P^4/\sqrt{g r_1},
\]
因为 $g\le8P$ 且 $A,r_1<P$。于是有重复部分按 (J11) 和至多 $g$ 个 $z$ 类也足够。

综上，(AD5) 中 $P^3$ 已成为 $P_0^3/r_1$，没有其他损失，故相对 $XYPA$ 至多付 $X^{o(1)}/(g r_1)$。对 $r_2\mid g$ 求和再开根，得到 (AD12)，原互易和量词转换仍适用。

回到 (B8)。由 (AD11) 和第 3 节的 $A/X^\gamma$ 上界，取 $\varepsilon$ 充分小，有某固定 $\delta_1>0$ 使
\[
       \frac A{X^\gamma}\ll N^{-\delta_1}P_{\rm tag}^{-512/377}.
\]
由 (AD3) 得 $A/P_0\ll N^{-377\delta_1/384}P_{\rm tag}^{-4/3}$，故 $A<P$。又 $X\gg N^{.46}$ 及 $r_i\le2N^{.04}$ 保证 $P\ge10 X^{25/192}r_1^{-1/3}>\max(r_1,r_2)$。因此可用 (AD12)，在 (AD9) 中 $P_{\rm tag}^2$ 降为 $O(P_{\rm tag}^{2/3})$，给出 $327+(2/3)\cdot768=839$。其余求和不变，证得 (AD11)。例如 $p_0=.00002$ 时可取 $r_0=.53548$，$p_0=.01$ 时可取 $r_0=.5235$。
