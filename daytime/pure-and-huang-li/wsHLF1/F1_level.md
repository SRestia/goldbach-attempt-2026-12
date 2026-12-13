# F1 第二轮补遗　真实 Type II 的正幂标记及谱层公因子

**状态。** 以下为待非作者复核的候选改进。使用同目录 [F1_adaptive.md](./F1_adaptive.md) §3、[F1_trispectral.md](./F1_trispectral.md) (J2)–(J12)、[F1_long.md](./F1_long.md) §4.2、[F1_BC.md](./F1_BC.md) (B4)–(B11) 及 [F1_TypeII.md](./F1_TypeII.md) (T3)。本补遗没有另开文献，依赖这些稿中列出的已查谱输入及题准 Dirichlet GRH。

## 1　结论

取 $N$ 为充分大的偶数，$N^\xi\le Q\le N^{1-\xi}$、$q\sim Q$、$(q,N)=1$、$L=\log N$，$\xi>0$ 固定。设 $r_0>.515$，固定 $\delta>0$，$d,\ell\ge N^\delta$，$N^{.515}<h=d\ell\le N^{r_0}$。允许 $d,\ell,h$ 各限于固定区间。先取以下任一已推导的充分条件
\[
 \begin{array}{ll}
 704r_0+1863p_0<377 &\text{(AD8)},\\
 704r_0+1095p_0<377 &\text{(AD10)},\\
 704r_0+871p_0<377 &\text{(J25)},\\
 704r_0+839p_0<377,\quad p_0\le .04 &\text{(AD11)} ,
 \end{array}
 \qquad p_0>0.                                                     \tag{LV1}
\]
另有第 4 节的候选加强 $704r_0+743p_0<377,\ 0<p_0\le.04$。各指数均固定。记
\[
   J(k)=1_{\,\exists p\mid k,\ p\ {\rm prime},\
                   \exp(L^{.1})\le p\le N^{p_0}} .
\]
则对任意固定 $A>0$，
\[
 \boxed{\displaystyle
    \sum_{\substack{q\sim Q\\(q,N)=1}}\max_{y<N}
    \left|\sum_{\substack{d\ell j+qk=N\\d\ell j\le y}}
            \mu(d)\Lambda(\ell)\mu(qk) J(k)\right|
     \ll_{A,\delta,\xi,r_0,p_0} N L^{-A}.}                           \tag{LV2}
\]
若把标记下限改为任意固定的 $N^a$，$0<a<p_0$，则右端可改为 $O(N^{1-c})$，某个固定 $c>0$。$j$ 遍历全体正整数，可加固定的 $j,\ell j$ 区间，见 §3。若 $p_0>1-\xi$ 亦只在非空素数段使用相应估计。这里必须保留 $\mu(d)$ 的结构以及 $\Lambda(\ell)$ 的真实支撑。没有将 (B1) 中任意 $a_h$ 的结论延伸到正幂标记。若希望不使用本补遗最后的候选加强，可只用 (LV1) 和 §2–3。

## 2　中心项，改在 d 列使用 GRH

(B11) 的 Rankin 尾部使用了 $\log p\le L^{.95}$，不能直接允许 $p$ 达到固定正幂。本节在 $h=d\ell$ 的实际系数上避开 (B11)。先处理自由 $j$。对 $q$ 任选相位以及其自己的 $y_q$，把 $\ell$ 限成不整除 $N$ 的素数。高次素数幂和底数整除 $N$ 的例外 $\ell\ge N^\delta$ 的倒数和 $\ll N^{-\delta/2+o(1)}$，每个 $\ell$ 先数 $\ell\mid n$ 后用固定次约数界，误差有固定幂省。

如 F1_BC.md §4 记 $g=(h,N)$，此时 $g=(d,N)$，令
\[
       d=gD,\quad h=gr,\quad r=D\ell,\qquad X_0=N/g .
\]
仅考察 $\mu(d)\ne0$，于是 $g$ 平方自由、$(D,g)=1$。精确的 $g=(d,N)$ 给 $(D,N/g)=1$，两者合并才给 $(D,N)=1$。反过来，$g\mid N$ 平方自由且 $(D,N)=1$ 时，$(gD,N)=g$、$\mu(gD)=\mu(g)\mu(D)$。因此固定 $g,\ell$ 后 $D$ 除区间限制、Möbius 权、$(D,N)=1$ 外没有别的条件。特别允许 $\ell\mid D$。

先截 $g\le Z$，写 $k=gu$，展开 $\mu(qgu)=\mu(q)\mu(g)\mu(u)1_{(u,g)=1}\sum_{b\mid(q,u)}\mu(b)$。截 $b\le Z$，令 $u=bw$，则 $\mu(b)\mu(bw)=\mu^2(b)\mu(w)1_{(b,w)=1}$。原条件化为
\[
    qbw\equiv X_0\bmod r,\quad (r,X_0)=1,\qquad
    qgbw=N-n,\quad (w,gb)=1 .
\]
这里 $q$ 满足 $b\mid q,\ (q,N)=1$。对数版取 $Z=\exp(L^{.02})$，幂省版取 $Z=N^\omega$，$0<\omega<\min(\xi,\delta,a)/10$ 还须依 §3 缩小。删去 $k<N/(QZ)$ 并保留 $n\le y_q$。对数版截断代价见 F1_BC.md §4。幂省版的 $g>Z$ 要求 $(n,N)>Z$，计数 $\ll N\tau(N)/Z$，$b>Z$ 要求 $b^2\mid N-n$，计数 $\ll N/Z$，小 $k$ 计数 $\ll N/Z$。重数和全部权 $\ll N^{o(1)}$，故三个尾部皆有幂省。$g,b$ 均小于标记素数下限，故 $J(k)=J(w)$，且 $w\ge N/(QZ^3)$。$q$ 自己的区间仅涉及 $w$。

将同余指标减去 $1_{(qbw,r)=1}/\varphi(r)$，其差交由 §3。所减的中心可以在所有 $w$ 的标记展开及端点分离**之前**单独处理。固定 $q,g,b,w,\ell$，若 $(\ell,qbw)>1$ 则中心为零，否则需估计
\[
 \sum_{\substack{D\in I\\(D,Nqbw)=1}}
          \frac{\mu(D)}{\varphi(D\ell)}, \qquad D\ge N^\delta/g,
                                                                       \tag{LV3}
\]
其中 $I$ 为固定 $g,\ell$ 后的 $D$ 区间。注意 $Nqbw\le N^2$。即使 $\ell\mid D$，
\[
 \frac1{\varphi(D\ell)}
       =\frac{1-\ell^{-1}1_{\ell\mid D}}{\varphi(D)(\ell-1)}.
\]
含 $\ell^{-1}$ 的修正项，括号外提取 $(\ell-1)^{-1}$ 后绝对值至多 $O(L/\ell)$，因为 $\sum_{D\le N}1/\varphi(D)\ll L$。

对 $D\asymp B$ 的任意区间和任意 $M\le N^2$，由
\[
 \frac D{\varphi(D)}=\sum_{t\mid D}\frac{\mu^2(t)}{\varphi(t)}
\]
及 (T3)，有
\[
 \left|\sum_{\substack{D\asymp B,\ D\in I\\(D,M)=1}}
         \frac{\mu(D)}{\varphi(D)}\right|
 \ll N^{o(1)} B^{-1/2}\sum_{t\le 2B}\frac{1}{\varphi(t)\sqrt t}
 \ll N^{o(1)}B^{-1/2}.
\]
具体地令 $D=t v$，仅取平方自由的 $t$ 且 $(t,M)=1$，用 $\mu(tv)=\mu(t)\mu(v)1_{(t,v)=1}$。对 $v\asymp B/t,\ (v,tM)=1$ 用 (T3) 的主特征情形得 $N^{o(1)}\sqrt{B/t}$，再对 $1/D$ 分部求和。级数由 $\varphi(t)\gg t^{1-o(1)}$ 收敛。故 (LV3) 为
\[
   \ll \frac{N^{o(1)}}{\ell-1}
           \left((g/N^\delta)^{1/2}+N^{-\delta}\right).
\]
对 $\ell$ 计入 $\log\ell$ 仍只损对数。对固定 $g,b$ 所有 $(q,w)$ 至多 $O(N)$ 个，甚至平凡付 $Z^2$，中心总计 $\ll N^{1-\delta/2+o(1)}Z^{5/2}$，两种选择都有固定幂省。这里没有对有标记的 $\mu(w)$ 假定单和抵消。


## 3　差值项与正幂标记

对固定 $g,b$ 用 (B10) 将 $\mu(w)J(w)$ 按最小标记素因子 $p$ 写成 $-\mu(v)$，$w=pv$，要求 $p$ 严格小于 $v$ 中的最小标记素因子（没有时视为无穷）。等式对含平方的 $w$ 也成立。$p\nmid gb$ 自动，于是 $(w,gb)=1$ 转为 $(v,gb)=1$。对 $w,p,v$ 二进分段，保留实际非空段。用 (B10) 后的半整数端点 Perron 分离 $pv$ 的独立区间和最小素数条件。$q$ 权允许依 $q$ 的相位，$p$ 权为 $p^{it}$ 乘可分部求和的缓变实幂，$|t|\le N^{31}$。令 $m=qbv$，其权受 $\tau(m)L^{O(1)}$ 控制，$m\asymp M,\ p\asymp P_{\rm tag}$，$MP_{\rm tag}\in[N/O(Z^4),O(N)]$，$X_0/(MP_{\rm tag})\ll Z^4$。合并 $r=D\ell$ 的权受 $\sum_{\ell\mid r}\Lambda(\ell)\le L$ 控制。于是正是 (B4) 的差值项。

对数版 $Z=\exp(L^{.02})$ 时，用 (LV1) 的相应扩大范围的 (B4)（或 §4 给出的候选加强）。代价 $Z^2 L^{O(1)}$ 由 $\exp(-L^{.06})$ 吸收。这里 $p$ 的上限可以是固定正幂，(B10) 没有限制最大的一档素数。

**固定幂版本。** 标记下限为 $N^a$，$P=P_{\rm tag}\gg N^a$，$Z=N^\omega$。在 (B4) 的证明中存在 $c_0>0$，对充分小的固定 $\omega>0$ 保持差值项 $O(N^{1-c_0})$，其中 $c_0$ 可独立于 $\omega$。$r_0+p_0\le 377/704$ 给 $R_{\rm mod}/M\ll N^{-.46+4\omega}$。所有对数损失并入 $N^{o(1)}$。

1. 删去 $p\mid X_0$ 的代价由原稿 §2 至多 $N^{o(1)}(\sqrt{M(MP+X_0)}+R_{\rm mod})\ll N^{1-a/2+o(1)}+N^{r_0+o(1)}$。以下 $mp=X_0$ 不可能。Cauchy 后以 $MP^2$ 为二次矩单位。$p_1=p_2$ 的代价除以此单位至多 $N^{-a+4\omega+o(1)}$。互素计数误差除以单位至多 $R_{\rm mod}/M$ 乘 $N^{o(1)}$。
2. (B7) 的 $h=(r_1,r_2)$ 截断改为 $N^{a/2}$。较大 $h$ 的两项按原稿合计相对 $\ll N^{-a/2+o(1)}$。较小 $h$ 用 (B5) 的同一 GRH 证明，因其只需要多项式导子和高度，删去的素数至多 $O(L)$ 个，且 $h<P$。相对界 $N^{o(1)}/P$。
3. (B8) 的非零频 $1\le |b'|\ll N^\epsilon R_{\rm mod}^2/(hM)$。在 (AD9) 等推导中，把 $MP=N^{1+o(1)}$ 改成上述区间后，$X\gg N^{1-4\omega-\epsilon-r_0}\gg N^{.46}$，$1+|T|A/(XY)\ll N^{\epsilon+4\omega}$。光滑分离单次代价改为 $N^{O(\epsilon+\omega)}$，因为 $X_0/(MP)\ll N^{4\omega}$，只需固定阶归一化导数。$A/X^{50/377}$ 的上界只另乘 $O(N^{4\omega})$。若用 (J25)，同理用该式前的 $P_{\rm tag}A/P_{\rm amp}$ 上界。原先严格的不等式有固定余量，先按余量选谱估计的任意小损失 $\delta_1>0$ 和相应的 $Z_{\rm phase}\le X^{\sigma_1}$ 容许范围，再选 $\epsilon,\omega$ 充分小，使 $\epsilon+4\omega<.46\sigma_1$ 并吸收所有 $O(\epsilon+\omega)$。每个频率段相对于 $M/h$ 的界有固定幂省，对 $h$ 至多再付调和和，$O(P^2)$ 个素数对由二次矩的分母支付。

故二次矩相对 $MP^2$ 有固定幂省，开根并恢复 $m$ 权的二次矩即可得 $c_0$。再要求 $\omega<c_0/10$，则截断 $g,b$ 求和损失 $Z^2$ 后仍有幂省。合并 §2 即得固定幂版。

**区间条件。** 若加 $j,\ell j$ 区间，则如 F1_boxes.md §5 对 $d,h$ 切公比 $1+\Delta_0$ 的小段，将 $j=n/h,\ell j=n/d$ 中的分母均用小段左端代替。端点差影响的全部 $n$ 至多 $O(N^{r_0}+NL\Delta_0)$ 个。对数版取 $\Delta_0=L^{-B}$，按目标选足够大 $B$，固定次约数矩、Cauchy 处理误差，另付多项对数个小段。幂省版先取得自由 $j$ 的幂省 $c_1$，再取 $\Delta_0=N^{-c_1/10}$，误差由逐点约数界，段数 $O(N^{c_1/5}L^2)$ 仍足够。小段内 $n$ 的固定附加区间用两个端点之差处理。(LV2) 在 (LV1) 下至此证毕。

若针对无标记余项在 (M3) 的第一列上再用 $\mu(k)1_{J(k)=0}$，这里的正幂上限会使 (M2) 的 Rankin 尾部论证失效。故这一推广本身不增强 (X11) 最终的对数指数。


## 4　用层的整除消去公因子，候选加强

沿用 (AD12) 的记号，$r_1,r_2$ 是不同素数，$1/2\le r_1/r_2\le2$，$\alpha_m,\beta_n$ 分别支撑在 $r_1\mid m,\ r_2\mid n$。另要求 $(T,r_1r_2)=1$。改取
\[
       P_0=10X^{25/192}\min(X^{50/377},XA/Y)^{7/384},\qquad
       P=P_0 r_1^{-1/12},\qquad
       \max(A,r_1,r_2)<P .
\]
$X^{1/2}\le Y\le X,\ 1\le A\le X^{50/377},\ Z_{\rm phase}=X^{o(1)}$ 以及 $T$ 的多项式尺度约定同 (AD1)。我们证明在新 $P$ 下仍有
\[
       |\mathcal S|\ll X^{3/2+o(1)}
           \sqrt{\frac{YA}{P r_1^2 r_2}}
       \ll X^{3/2+o(1)}\sqrt{\frac{YA}{P_0}}\ r_1^{-35/24}.
       \tag{LV4}
\]
这里 $-35/24=-3/2+1/24$。两个方向的相位都可用。

先依 (AD12) 做随机赋值及两次 Cauchy，保留 $r_1\mid m$，故 $r_2\mid g$ 且 $(g,r_1)=1$。所需平方和是 $O(X^{o(1)}XYPA/(r_1r_2))$。第一次对角零频、非零频与此目标之比分别至多 $X^{o(1)}Ar_2/Y$ 和 $X^{o(1)}APr_1\sqrt{r_2Y}/X$（相位恰相等的对角直接计数）。均至多 $X^{-1/2+o(1)}P^{7/2}\ll 1$，因 $P\le10X^{50/377}$。非对角重复 (AD13)，$gD\le8YP/X$，$\Delta=0$ 及 $f=0$ 两项按该稿相对 $XYPA$ 至多为
\[
          X^{o(1)}(1+X^{-1/2}P^2 A)g^{-3/2}r_1^{-1/2}
          \ll X^{o(1)}/(g r_1) .
\]
这些界只用 $g\ge r_2,\ A<P$ 及 $r_1P/X\ll1$。$P\ge P_0^{12/13}$，放大素数仍有固定幂下界。

现只考虑 $f,\Delta$ 均非零，固定放大素数 $p,q,p',q'$ 及 $d,d',g$ 和 (AD13) 的剩余类。以下 $Q=[q,q']$、$P_1=[p,p']$、$L_0=[|d|,|d'|]$ 均属局部符号，$p_{\rm rep}=(p,p'), q_{\rm rep}=(q,q')$。 (AD13) 后，(J8) 的参数写成
\[
 R_*=r_1P_1L_0g^2,\qquad B_*=R_*Q,\qquad C_*=VQ\sqrt{R_*},
 \qquad V=Y/g.
\]
变换后的频率尺度记为 $F_*=r_1 L_0 g Q/\eta,\ \eta=DXg/(PY)$。由 (J9)–(J10)，若 $|\Delta|\sim M,\ |f|\sim F$，
\[
 \frac{M}{B_*}\ll1,\quad
 \frac{F}{B_*}\ll\frac{X^{o(1)}}{P_1g\eta}\ll X^{o(1)},\quad
 \frac{|T|MF}{C_*^2}\ll X^{o(1)},\quad
 \frac{C_*}{\sqrt{F_*}}\ll \frac{YP^2}{\sqrt{g p_{\rm rep}q_{\rm rep}}}.
\]
令
\[
                 b=r_1r_2^2\mid R_*,\qquad w=(|\Delta|,b).
\]
按至多六个 $w$ 分组，在 (J8) 的 Kloosterman 和中，令 $m'=|\Delta|/w,\ R'=R_*/w$。由于 $(vQ,R_*)=1$，精确地有
\[
 S(T|\Delta|\overline{R_*},\pm f;vQ)
            =S(Tm'\overline{R'},\pm f;vQ).
\]
负 $\Delta$ 时同时变号。对 $(v,R')=1$ 之外尚余的互素条件，用 $\sum_{z\mid\operatorname{rad}(w),\ (z,R')=1,\ z\mid v}\mu(z)$。置 $v=zv'$ 后在 (J2) 取
\[
 V'=V/z,\quad Q'=zQ,\quad (R',Q')=1,\quad
 B'=zB_*/w,\quad C'=C_*/\sqrt w,\quad M'=M/w.
\]
此前 (AD13) 的剩余类已固定，这里的 $z$ 只表示容斥约数。试函数参数 $v/V=v'/V'$，$f$ 列中的 $e_l(fz_{\rm old}\overline Q)$ 仍是原参数，不随 $v'$ 变动。$M'/B'\le M/B_*$，且 $|T|M'F/(C')^2$ 不变。$V'^2/R'\le Y^2/P$，因 $w\le r_1g^2$。例外谱因子仍可用 (AD4) 的 $\Xi^\sharp$。若 $F$ 长于 $B'$，按 F1_long.md §4.2，(J2) 只需另乘 $(1+F/B')^{1/2}$。

新的加权范数逐项满足
\[
 (Tm',B')\le z\,p_{\rm rep}q_{\rm rep}
                   (g/r_2)^2(T\Delta,L_0).
 \tag{LV5}
\]
确因 $(Tm',b/w)=1$，可从 $B_*/w$ 中去掉 $b/w$。余下 $P_1 Q L_0(g/r_2)^2$，其中非重复放大素数均与 $T\Delta$ 互素，参见 (J11) 之前的说明。重数仍按 $A^{e_0}$，因固定 $w$ 后 $m'$ 确定 $|\Delta|$。$z$ 所引入的损失连同谱尺度及长向量因子合计恰为
\[
 \frac{C'}{C_*}\sqrt z\,\sqrt{1+F/B'}
           =\sqrt{z/w+F/B_*}\ll X^{o(1)}.
\]
所以相对于 (AD5) 对固定指标组的估计，额外省去 $r_2$，且没有 (AD12) 的 $\sqrt{r_1}$ 加权范数代价。

再由 (AD13) 的必要条件 $p q'\equiv p' q\bmod r_1$，无重复型用 (J18) 和候选数减少 $r_1$ 倍，再省 $\sqrt{r_1}$。重复型同该稿用 $P^3\sqrt A/r_1+P^2 A\ll P^4/\sqrt{g r_1}$ 也省 $\sqrt{r_1}$。故在 (J6) 开根后 (AD5) 右端多因子 $r_2^{-1/2}r_1^{-1/4}$。又 $P^3=P_0^3r_1^{-1/4}$，合计相对 $XYPA$ 至多 $X^{o(1)}/(gr_1)$。对 $r_2\mid g$ 求和再开根，证得 (LV4)。

**应用。** 在 (B8) 已删去 $p_i\mid X_0$，且 $p_1\ne p_2$，故 $T=\pm X_0(p_1-p_2)/h$ 与 $p_1p_2$ 互素。两者正是 $r_1,r_2$ 的某种排列。设 $r=\log_N R_{\rm mod}$，$p_*=\log_N P_{\rm tag}$，则按 (AD9)
\[
 A/X^{50/377}\ll N^{O(\omega+\epsilon)+o(1)+(704r+327p_*-377)/377}h^{-327/377}.
\]
若 $704r_0+743p_0<377,\ 0<p_0\le.04$，则由 (AD3) 有 $A/P_0\ll N^{-c}P_{\rm tag}^{-13/12}$，某个 $c>0$，所以 $A<P$。$X\gg N^{.46}$ 保证 $P>r_i$。原 (AD9) 的 $P_{\rm tag}^2$ 代价乘 $r_1^{-35/24}$ 后变为 $O(P_{\rm tag}^{13/24})$，合计指数为
\[
     \frac{704r+743p_*-377}{768}+O(\omega+\epsilon)+o(1),
       \qquad 743=327+(13/24)\cdot768 .
\]
按原稿选定固定余量和谱损失，再取 $\omega,\epsilon$ 足够小即有幂省。§3 其余步骤不变。

