# F1 第二轮　放大较长一列的非对称估计

本稿使用 [F1_trispectral.md](./F1_trispectral.md) 的异尖点谱引理 (J2)，以及 [F1_trilinear.md](./F1_trilinear.md) 的相位恒等式 (H5)。记号作局部调整。**本次新推导已由本组另一位成员独立核阅，仍待组外复核**。仅讨论两条自由变量的带符号和，未控制外层逐模任意符号。

## 1　结论

令 $N\to\infty$，$N^\epsilon\le M\le L\le N^{O(1)}$，这里 $L$ 是较长一列的长度，不是对数。$w=L/M$，$\vartheta=7/64$，$T\ne0$ 为多项式大小的整数。$P\ge N^\epsilon$，$1\le A<P$，其中 $\epsilon>0$ 固定，所有尺度均为多项式大小。假设
\[
 Z=1+\frac{|T|A}{ML}=N^{o(1)},\qquad
       (|T|+L^2)^{\vartheta/2}\frac{\sqrt L\,P^3}M\ll 1.
 \tag{L1}
\]
各列系数模长至多 1。$m\sim M$ 指 $M<m\le 2M$。则
\[
 \boxed{\displaystyle
 \left|\sum_{\substack{m\sim M,\ n\sim L,\ (m,n)=1\\1\le a\le A}}
        \alpha_m\beta_n\nu_a e_n(Ta\overline m)\right|
        \ll N^{o(1)} ML\sqrt{A/P}.}
 \tag{L2}
\]
同样可取 $e_m(Ta\overline n)$，由互易后分部求和只多 $O(Z^3)$。与 (J1) 不同，这里把放大素数乘在长列 $n$ 上。第 6 节给出 $M\approx\sqrt N$ 时 $L$ 的新范围。

## 2　两次随机限制

取 $\mathcal P$ 为 $P<p\le 2P$ 内不整除 $T$ 的素数集，大小为 $P^{1+o(1)}$，理由同 (H3)。以下所有随机选择都是有限集上的平均。

* 每个素数 $s\le 2L$ 独立选一个允许的正赋值 $c_s$，取 $j$ 的概率为 $j^{-2}/\sum_{1\le i\le J}i^{-2}$，其中 $1\le j\le J=\lceil\log_2(2L)\rceil$。只保留所有 $s\mid n$ 都满足 $v_s(n)=c_s$ 的 $n$，并把 $\beta_n$ 乘以其被保留概率的倒数。代价至多 $2^{\omega(n)}\tau(n)^2=N^{o(1)}$。取期望恰好恢复原列。于是固定选择后，列中任何两个数 $n_1,n_2$ 的共同素因子在两数上的赋值都相同。若 $g=(n_1,n_2),\ n_1=gu,\ n_2=gv$，则 $(uv,g)=1$，故 (J6) 中 $t=t_1=1$。
* 独立地在 $\mathcal P$ 中等概率选出 $\lfloor\#\mathcal P/2\rfloor$ 个红素数，记为 $\mathcal R$。只保留不含红因子的 $n$，再乘保留概率的倒数。因为每个 $n$ 的 $\mathcal P$ 因子数 $O_\epsilon(1)$，倒数有界。取期望仍恢复原和。

因此只需对每个固定选择证明 (L2)，可把 $\beta$ 上的 $N^{o(1)}$ 直接提出。现在所有红素数都与列内全部 $n$ 互素。对每个 $m$ 在 $\mathcal R$ 中不整除 $m$ 的素数上插入平均，按 $np\bmod m$ 归类，照 (H3) 对 $m$ 和剩余类作 Cauchy。得到
\[
 |S|^2\ll N^{o(1)}\frac{M^2}{P^2}\mathcal Q,\qquad
 \mathcal Q=\sum_{m\ge1}\Phi(m/M)\sum_{r\bmod m}
 \left|\sum_{\substack{p\in\mathcal R,\ n\sim L,\ 1\le a\le A\\
       (m,np)=1,\ np\equiv r\bmod m}}\beta_n\nu_a e_n(Ta\bar m)\right|^2 .
\]
$\Phi$ 与 (H3) 相同，$S$ 是固定选择后的和。以下只需 $\mathcal Q\ll N^{o(1)}L^2 P A$。

## 3　放大素数相同的部分

两组放大素数记为 $p,q$。当 $p=q$ 时，不要求 $n_1=n_2$。每个模 $m$ 的类中至多 $O(L/M)$ 个 $n$，用 Cauchy 得这一部分至多
\[
 \ll P\frac LM
 \sum_{m\asymp M}\sum_{\substack{n\sim L\\(m,n)=1}}
   \left|\sum_{a\le A}\nu_a e_n(Ta\bar m)\right|^2.
\]
这里已用正性放宽所有其他限制，只保留 $m$ 在 $\Phi$ 支撑的整个区间。平方展开的对角给 $O(MLA)$。非对角用 (H2) 对 $m$ 求和，模数为 $n$，再用
$\sum_{n\sim L}(T(a-b),n)\ll LN^{o(1)}$，得 $O(N^{o(1)}L^{3/2}A^2)$，由 (L1) 不超过 $N^{o(1)}MLA$。这就够了。

## 4　不同素数与谱估计

现在 $p\ne q$。由第 2 节，$up-vq\ne0$。这里以 $m$ 为模，故
\[
 d=\frac{up-vq}{m}\in\mathbb Z\setminus\{0\},\qquad
       g|d|\le 8LP/M,\qquad (pq,gd)=1.
 \tag{L3}
\]
最后一个互素来自 $p,q$ 红、均不整除 $n_1n_2$，并非来自 $|gd|<P$。

再对 $\mathcal R$ 的素数独立等概率二分染色，只保留第一色的 $p,q$，并要求 $d$ 的全部红素因子是第二色，乘 $2^{2+\omega_{\mathcal R}(|d|)}$ 后取平均即恢复，$\omega_{\mathcal R}$ 数不同红因子。此处的权是 $O_\epsilon(1)$，因为 $|d|$ 多项式大小，且在后续第二次 Cauchy 的内层仅依赖 $d$。最后用 (H7) 前的分色法把 $p,q$ 的集合分离。于是对固定选择，**每一个允许的放大素数都与 $g$ 及每一个允许的 $d$ 互素**。在放宽支撑时，保留 $g$ 与全部红素数互素以及上述 $d$ 的限制。这样既保证 (H4) 后的反向验证，也保证所有带撇号交叉项所需的互素性。

固定 $g$ 和 $|d|\sim D$，$D\ge1/2$，$Dg\le 8 P L/M$。仿 (J6) 前按 $B\overline{mq}\bmod g$ 分组，$B=ap-bq$。Cauchy 后以 $\Phi(u/U)\Phi(v/U)$ 放宽，$U=L/g$。保留 $(u,v)=(v,g)=1$，放弃 $(u,g)=1$、$u,v$ 不含红素因子的共同限制以及关于 $u,v$ 的其余支撑限制。内层仍保留 $(u,q)=(v,p)=1$，允许 $(u,p)>1$ 或 $(v,q)>1$。得
\[
          |\mathcal Q_{g,D}|^2\ll \frac{L^2}{g}\mathcal E_{g,D}.
 \tag{L4}
\]
这里 $\mathcal Q_{g,D}$ 是该段在 $\mathcal Q$ 展开中的贡献。$\mathcal E_{g,D}$ 是 (J6) 后同一平方和，其中 $t=t_1=1$、没有 $100\mid gd$，并附加仅依赖 $d$ 的有界权。实相位 (H6) 保留，$X,Y$ 分别替换为 $M,L$。因为 $Dg\ll LP/M$，该相位仍为 $O(Z)$，没有丢失实相位项。

### 4.1　Poisson 后的两种简单项

为便于核算，重列 (J7)–(J10) 所需记号。用撇号表示第二组变量，置
\[
 \begin{gathered}
 p_0=(p,p'),\quad q_0=(q,q'),\quad P_1=[p,p'],\quad Q=[q,q'],\\
 L_0=[|d|,|d'|],\quad l=L_0g,\quad R=P_1gl,\quad
 \Delta=\frac{dB P_1 Q}{p q}-\frac{d'B'P_1 Q}{p'q'}.
 \end{gathered}
\]
$Q$ 是最小公倍数，与 $\mathcal Q$ 不同。大模相位为 $e_{vQ}(T\Delta\overline{uP_1g})$。当 $\Delta=0$ 时，按 (H8) 仍有
\[
          \mathcal E_{g,D}^{=}\ll N^{o(1)}P^2 A^2 U^2.
\]
这里 $D/U\ll P/M\ll1$，允许的 $u$ 个数 $\ll U/D$。模 $p,q$ 的无重复排除照旧成立，因为全部放大素数都与 $dd'$ 互素。

$\Delta\ne0$ 时，在 $(v,R)=1,\ (u,vQ)=1$ 下，固定 $u\equiv zv\bmod l$，要求 $zp\equiv q\bmod |d|,\ zp'\equiv q'\bmod |d'|$，另有
\[
 w_z=(zp-q)/d,\quad w'_z=(zp'-q')/d',\qquad
 (w_z w'_z,g)=1,\quad B w'_z q'\equiv B'w_z q\bmod g .
 \tag{L5}
\]
这是 (J7)，与 $v$ 无关。$z$ 至多有 $g$ 个类。按 (J8) 对 $u$ 作 Poisson，参数
\[
 \eta=\frac{DM}{PU},\qquad F_0=\frac{L_0 g Q}{\eta},\qquad
 C=UQ\sqrt R,\qquad B_*=RQ .
\]
$0<\eta\le 8$，设 $x=u/v,\ y=v/U$ 时，权支撑在 $x,y\asymp1,\ |x-q/p|\ll\eta$，以 $\omega=(x-q/p)/\eta$ 换元后，逐固定阶偏导数仍为 $N^{o(1)}$。与 (J8) 一样，主变量 $v$ 留下光滑权，频率 $f$ 的前因子为 $1/F_0$，Kloosterman 和为 $S(T\Delta\overline R,f;vQ)$。特别地 $f=0$ 时，$Q/F_0\le8$，对 $v$ 用 Ramanujan 和界，得到
\[
          |\mathcal E_{g,D}^{\ne,0}|
            \ll N^{o(1)} L P^4 D^2 A^4 .
\]

### 4.2　非零频与长向量

按 (J8) 后的 Fourier 分离，保留 $|f|\ll N^{o(1)}F_0$，对 $|\Delta|\sim H>0,\ |f|\sim F>0$ 各自分符号和二进段。由 (J9) 的计算有
\[
 \begin{aligned}
 H&\ll D A P_1 Q/P,\qquad H/B_*\ll DA/(P g l)\ll1,\\
 \frac{F_0}{B_*}&=\frac1{P_1g\eta}
              =\frac{P w}{P_1 Dg^2}
              \le\frac{w}{Dg^2},\\
 \frac{|T|HF}{C^2}&\ll N^{o(1)}\frac{|T|A}{ML}\ll N^{o(1)},\qquad
 \frac C{\sqrt{F_0}}\ll\frac{LP^2}{\sqrt{g p_0 q_0}}.
 \end{aligned}
 \tag{L6}
\]
第二行用了 $P_1\ge P$。这里 $F$ 可能超过 $B_*$。对 (J2) 作一个直接延拓，$F$ 允许任意多项式大小时，只需额外乘 $(1+F/B_*)^{1/2}$。确实，在该稿第 2.3 节的普通谱大筛中，$f$ 列在参数 $\mathcal H\ge 1$ 的二进段上的平方根代价至多 $N^{o(1)}\mathcal H(1+F/B_*)^{1/2}$。例外谱取 $\max(1,B_*/F)$，在同一处原有不等式中仍足以控制变换所需的幂，且大筛右侧只在 $f$ 一边增大 $1+F/B_*$。特别地，$F>B_*$ 时 $f$ 列可直接用含例外谱的普通大筛 $\mathcal H=2$，不需要额外的例外谱权。第 2.2 节分歧素数的旧形式处理不涉及该列。故延拓成立。由 $U\le L$，(J2) 的谱幂损失至多
\[
                    \mathcal R_* \ll (|T|+L^2)^\vartheta .
\]
这里及下文可直接取 $\mathcal R_*= (|T|+L^2)^\vartheta$。

固定素数组、$d,d',g,z$ 后，令
\[
 J_{g,d,d',z}=\sum_{\substack{1\le a,b,a',b'\le A\\
                 \Delta\ne0,\ \text{满足 (L5)}}}(T\Delta,L_0).
\]
对固定带符号的 $\Delta$，四元组重数至多 $A^{e_0}$，其中 $e_0=1_{p=p'}+1_{q=q'}$。无重复时模四个素数分别确定四个变量；若只有 $p=p'$，模 $q,q'$ 先确定 $a,a'$，再由 $db-d'b'$ 已定知至多有 $A$ 对，只有 $q=q'$ 时同理。双重复时固定 $a,b$ 即确定 $B'$，故至多一对 $a',b'$。结合 (J11) 前的公因子界，有
\[
 (T\Delta,B_*)\le p_0 q_0 g^2(T\Delta,L_0).
\]
故 (J2) 中 $\Delta$ 列的加权范数至多 $N^{o(1)} A^{e_0/2}\sqrt{p_0q_0}\,g\,J_{g,d,d',z}^{1/2}$。已含 $1/F_0$ 和 $f$ 列范数后，用 (L6) 得上述固定指标的非零频代价
\[
   \ll N^{o(1)}\mathcal R_* L P^2 \sqrt g\,
           A^{e_0/2} (1+w/(Dg^2))^{1/2} J_{g,d,d',z}^{1/2}.
 \tag{L7}
\]
不同符号、二进段、绝对可和的光滑 Fourier 系数以及 $N^{o(1)}$ 的频率截断都已吸收入界。

## 5　对 g 求和

此处不把 $g$ 限在某个预定平方满数的倍数上，第 2 节的随机赋值已保证 $t=t_1=1$。固定四个放大素数，$g\sim G,\ |d|,|d'|\sim D$。记 $c=(d,d')$。两条 $z$ 的整除限制若相容，令 $z=z_0+L_0 j$，$j\bmod g$。则 (L5) 的线性同余对 $j$ 的系数是
\[
          \pm\frac{d B p'q'-d'B' p q}{c}
              =\pm p_0 q_0\Delta/c.
\]
这是与 $g$ 无关的非零整数，也适用于放大素数有重复的情形。故固定 $d,d',a,b,a',b'$ 且 $\Delta\ne0$ 后，对 $g\sim G$ 求和的允许 $z$ 类总数至多
\[
      \sum_{g\sim G}(p_0q_0\Delta/c,g)\ll GN^{o(1)} .
\]
这里可以把 $g$ 的范围放大到整段。由 (J11) 的公因子平均得到
\[
     \sum_{g\sim G,\ d,d',z} J_{g,d,d',z}
        \ll N^{o(1)} G D^2 A^4 .
\]
具体地，写 $d=ci,\ d'=ci'$，有 $(T\Delta,L_0)=c(TB,|i'|)(TB',|i|)$。先对两个非零 $|i|,|i'|\le2D/c$ 求和，再对 $c$ 求和即可，因 $B,B'$ 都不为零。Cauchy 用至多 $O(G^2 D^2)$ 个 $g,d,d',z$，给出
\[
      \sum_{g\sim G,\ d,d',z} J_{g,d,d',z}^{1/2}
        \ll N^{o(1)} G^{3/2} D^2 A^2 .
\]
又因 $A\le P$，
\[
      \sum_{p,q,p',q'} A^{e_0/2}\ll (P^2+P\sqrt A)^2\ll P^4.
\]
由 (L7)，
\[
       \sum_{g\sim G} |\mathcal E_{g,D}^{\ne,\ne}|
               \ll N^{o(1)}\mathcal R_* L P^6 G^2 D^2 A^2(1+w/(DG^2))^{1/2}.
\]
这里
\[
 GD(1+w/(DG^2))^{1/4}\ll Pw
\]
由 $GD\le 8Pw$、$G\ge 1/2$ 得到，因四次方为 $(GD)^4+(GD)^3w/G$。这就支付了 (L6) 中长 $f$ 列的额外代价。于是 (L4) 右侧的平方和按第 4.1 节及此式估计，利用 $\sum_{g\sim G}g^{-1}\ll1$ 和 $GD\le8LP/M$，得到
\[
 \frac{\sum_{g\sim G}|\mathcal Q_{g,D}|}{L^2 P A}
 \ll N^{o(1)}
 \left(G^{-1/2}+\frac{\sqrt L\,P^2 A}{M\sqrt G}
       +\frac{\mathcal R_*^{1/2}\sqrt L\,P^3}{M}\right)
 \ll N^{o(1)} .
\]
最后一步由 (L1)、$A<P$ 及 $G\ge1/2$。求和各段、恢复染色平均及第 3 节，即证 (L2)。

## 6　两个自由变量的参数区域

保留 [F1_signed_k.md](./F1_signed_k.md) 第 9 节 (K13) 的全部权、区间及互素条件，特别是内层 $d\ell j+kq=N$ 中 $j,q$ 自由，外层是对 $k$ 取绝对值。现在 $D$ 恢复为 $d$ 的尺度，$u=\log_N(\text{尺度 }d\ell)$，$\kappa=\log_N(\text{尺度 }k)$。写 $x=\max(u,\kappa),\ y=\min(u,\kappa)$。在题准 GRH 下，可将 (K12) 换成
\[
 \boxed{\displaystyle
       D\ge N^\xi,\qquad 231x+128y\le192-64\xi,\qquad
       0<\xi<1/100.}
 \tag{L8}
\]
结论为 (K13) 的左侧 $\ll N^{1-c}$，其中 $c=c(\xi)>0$。两种 $\zeta$ 都允许。

先取 $\zeta=1$。从 (L2) 及其互易版可知，任给 $\delta>0$，固定各参数的多项式上界与下界，可取 $\sigma>0$，使在 (L1) 第二个量至多 1 的前提下，$Z\le N^\sigma$ 时仍有 (L2)，其中 $N^{o(1)}$ 换成 $N^\delta$。否则按 $\sigma=1/i$ 选 $N_i\to\infty$ 的反例便违背原命题。这里不需给出绝对常数或有效起点。

在 (K14) 之后照旧平滑、Poisson，平滑格宽为 $N^{-\lambda}$。置
$\rho=\xi/40,\ \delta=\rho/10$，取上述 $\sigma$，再取 $0<\lambda<\min(\rho,\sigma)/100$。非零频存在时，在本稿中取
\[
     M=N^y,\quad L=N^x,\quad A=N^{2\lambda} ML/N\ge1,\quad
     P=N^\rho A,\quad T=\pm N .
\]
此时 $x\ge1/2-\lambda$ 且 $y\ge1-2\lambda-x>0.1$，因为 $x\le192/231$。因此上述多项式上下界可事先用仅依赖 $\xi$ 的参数给出。$Z\ll N^{2\lambda}$。检验 (L1) 第二式的左侧，其以 $N$ 为底的指数至多
\[
 \begin{aligned}
  \vartheta(x+\lambda)+x/2+3(x+y-1+2\lambda+\rho)-y+o(1)
    &=\frac{231x+128y-192}{64}
             +(6+\vartheta)\lambda+3\rho+o(1)<0.
 \end{aligned}
\]
故 (L2) 可用。短列与长列由两个原尺度的大小决定。原相位以 $k$ 为模，若 $k$ 在短列上，使用 (L2) 的互易版。按 (K14) 后同样三次分部求和，$O(N^\lambda)$ 个格子、混合偏导 $O(N^{6\lambda+o(1)})$ 及原来的 $N/(ML)$ 前因子合计，使非零频相对 $N$ 至多
\[
             N^{7\lambda+\delta+o(1)}\sqrt{A/P}
              =N^{7\lambda+\delta-\rho/2+o(1)} .
\]
若在 $k$ 列需计入二进段左端单点，有非零频时 $k\gg N^{.1}$，直接用 $n\equiv N\bmod k$ 的计数及约数界。无非零频时 (K14) 已含该点。零频用 (K14) 的 GRH 消去，平滑格误差和零频分别为 $O(N^{1-\lambda+o(1)})$ 和 $O(N^{1-\xi/2+\lambda+o(1)})$。

对 $\zeta=\mu^2(q)1_{(q,kN)=1}$，在 $\xi/2$ 下先取 $\zeta=1$ 的固定幂省 $c_0$。再将 (K13) 证明第 9.3 节中的截断指数改成 $\rho_0<\min(\xi,c_0)/100$。两列的尺度指数各增加至多 $3\rho_0$，故 $231x+128y$ 增量至多 $1077\rho_0<32\xi$。损失 $N^{2\rho_0+o(1)}$，尾部 $O(N^{1-\rho_0+o(1)})$，仍有固定幂省。

当 $x=y$ 时，(L8) 的上确界是 $192/359$。当 $y\le1/2$ 时，任意固定 $x<128/231=0.55411255\ldots$ 都可用。若 $y=0.456$，可取 $x< (192-128\cdot0.456)/231=0.5784935\ldots$。不含临界等号。

## 7　对带符号替换的一个直接应用

在 [F1_transfer.md](./F1_transfer.md) 的 (A10) 第一行，加限制
\[
             k=(N-n)/q\le N^{128/231-\xi}
 \tag{L9}
\]
则所得和有**固定幂省**。这里 $0<\xi<1/100$ 固定，$\lambda(q)=\mu(q)$，$y$ 是全部 $q$ 共用的截点，可选 $q\le k$。只限 (L9) 这一部分时，证明不依赖有限矩 (M3)。原 $q$ 权多乘 $\log q$ 仍可用区间分部求和。特别地，当 $N^{0.456}\le q\le N^{0.51}$ 时，$k\le N^{0.544}$，(L9) 自动成立，例如取 $\xi=0.001$。

证明时如 (A4) 用 $2A(n)1_{(n,N)=1}$ 换底层，先去素数幂例外。$d\le N^{.2}$ 的部分仍由该稿第 2 节的 (T1)，因 (L9) 及 $q\le k$ 对固定 $q$ 只给区间。$d>N^{.2}$ 时先展开 $\mu^2(n)$ 为 $\sum_{t^2\mid n}\mu(t)$，只留 $t\le N^\omega$。这里 $\omega>0$ 在使用 (L8) 获得固定幂省后再选得充分小。越界的总误差至多 $N^{1-\omega+o(1)}$，由固定次约数界直接求和。

取 $z_0=(t,d)$。只需考虑平方自由的 $t,d$，故 $t^2\mid n=dj$ 此时等价于 $t^2/z_0\mid j$。置 $d=z_0 d',\ j=(t^2/z_0)j'$，则 $(d',t)=1,\ \mu(d)=\mu(z_0)\mu(d')$，方程成为
\[
              d't^2 j'+kq=N .
\]
$(n,N)=1$ 等价于 $(qk,N)=1$，而
$\mu(q)\mu(qk)1_{(q,N)=1}=\mu(k)\mu^2(q)1_{(q,kN)=1}$。故固定 $t,z_0$ 后可在 (K13) 中取 $\ell=t^2$ 的单点系数、$M_0=t$。外列 $\mu(k)$ 被允许的绝对值吸收。(A4) 中固定 $z$ 后，$d\le z$ 是 $d'$ 的固定区间，$z^2\le n\le y$、$q\in\mathcal J$ 以及可选 $q\le k$ 均给每个 $k$ 一个 $q$ 区间。这一步明确用到共用截点。

$d'\gg N^{.2-\omega}$，$d't^2\le N^{1/2+2\omega}$。只要 $\omega<\xi/100$，(L9) 及这两个上界就符合 (L8) 的固定余量，可先按 $\xi/2$ 取 (L8) 的幂省 $c_1$。再要求 $\omega<c_1/10$，支付 $t,z_0$ 的 $N^{\omega+o(1)}$ 和二进切分、(A4) 积分。结论成立。

此应用保留的是两条自由变量的组合及特定模数符号，不能对 $q$ 逐个独立选择相位和截点，也未估计 (A10) 换入的 $\widetilde E$ 本身。

## 8　核验来源及风险

本稿直接核阅了同目录 F1_trilinear.md 的 (H2)–(H8)，F1_trispectral.md 的 (J2)–(J12)、(J17)–(J18)，F1_signed_k.md 第 9 节及 F1_transfer.md 第 1–3、9–11 节。谱归一化及大筛的文献与 F1_spectral.md、F1_trispectral.md 中的 [P]、[A]、[Y]、[B] 相同，已核对相应网页或作者稿，本文没有另核期刊版或这些文章转引的全部原始文献。关键风险是第 4.2 节对 $F>B_*$ 的延拓、第 5 节在 $g$ 求和前保留 (L5) 以及不同指标间的互素条件。参数上限是本推导给出的充分条件，未声称是最优值。

## 9　保留谱因子中层的大小

结合 [F1_adaptive.md](./F1_adaptive.md) 的 (AD4) 以及本稿第 5 节的 $g$ 平均，可进一步放宽 (L8)。本节不改 (J2) 的层或权。只把 (L1) 第二个条件改为
\[
              (|T|+ML/P^2)^{\vartheta/2}
                 \frac{\sqrt L\,P^3}{M}\ll1 .
 \tag{L10}
\]
这是更弱的条件，因为 $M\le L$。其余条件不动时 (L2) 仍成立。

**证明。** 谱因子在 (J2) 中是
\[
 |T|^\vartheta+(U^2/R)^\vartheta,\qquad
             R=P_1g^2L_0\ge P g^2 D .
\]
在 $g\sim G$ 的同一段，记 $b=GD/(Pw)$，于是 $0<b\le 8$，并有
\[
 \frac{U^2}{R}
   \le\frac{L^2}{P D g^4}
   \ll\frac{ML}{P^2 b\, G^3}
   \ll\frac{ML}{P^2 b}.
\]
因此 (L7) 及第 5 节的计算中可统一用
$\mathcal R_*=(|T|+ML/P^2)^\vartheta b^{-\vartheta}$，隐常数绝对。另一方面
\[
 GD(1+w/(DG^2))^{1/4}
     =Pw\,b(1+1/(bPG))^{1/4}
     \ll Pw\,b^{3/4}.
\]
故在 (L4) 求和开根后，(L10) 左侧只多乘 $O(b^{3/4-\vartheta/2})=O(1)$。第 3 节与零频部分仅需 $\sqrt L\,P^3/M\ll1$，由 (L10) 和 $|T|\ge1$ 已知。参数的量词同第 6 节。

**应用。** 在 (K13) 中可把 (L8) 进一步改成
\[
 \boxed{\displaystyle
       D\ge N^\xi,\qquad 448x+256y\le377-128\xi,\qquad
       0<\xi<1/100.}
 \tag{L11}
\]
这同时包含 (AD7) 的严格范围和 (L8) 的严格范围。严格地说，若 $x<1/2$，(L11) 有绝对余量。若 $x\ge1/2$，则 $(7/2)x+2y+7/128\le(7/2+7/64)x+2y$，同时因 $x\ge y$，也不超过 $4x+(3/2)y+7/128$。严格范围均允许重新选较小的 $\xi$。

沿用第 6 节的 $\rho,\delta,\lambda$ 及量词顺序。非零频存在时 $x\le377/448$，仍有 $y>0.1$。又
\[
 \frac{ML}{P^2}=\frac{N^{1-2\lambda-2\rho}}A\le N .
\]
故 (L10) 左侧的 $N$ 指数至多
\[
 \frac7{128}+\frac x2+3(x+y-1+2\lambda+\rho)-y+o(1)
       =\frac{448x+256y-377}{128}+6\lambda+3\rho+o(1)<0 .
\]
其他步骤均不变。附加平方筛时增量至多 $704\cdot 3\rho_0<64\xi$。

因此对 $x=y$，允许任意固定 $x<377/704$。当较短列尺度至多 $\sqrt N$，较长列可取任意固定 $x<249/448=0.55580357\ldots$。当 $y=0.456$ 时可取 $x<(377-256\cdot0.456)/448=0.58094642\ldots$。第 7 节的 (L9) 随之可换成
\[
        \boxed{\displaystyle
        k\le N^{249/448-\xi}.}
 \tag{L12}
\]
确因 $x\le249/448-\xi,\ y\le1/2+2\omega$ 给出的余量至少为 $448\xi-512\omega$，与 $\omega<\xi/100$ 相容。在 $q\in[N^\alpha,N^\sigma]$ 上，若 $199/448<\alpha\le\sigma<1$ 固定，取足够小的 $\xi$ 就无需再加 (L12)。$199/448=0.44419642\ldots$。这些仍是第 7 节的符号及截点条件。没有覆盖 $\mu(q)$ 以外的逐点对偶符号。

## 10　低总变差的矩阵权与部分移动截点

上文 (L12) 在 $q,k$ 两个方向所需的正则性不同，可以直接用矩阵表述。对有限有序整数区间上的复数列 $a_j$，记
\[
          \mathcal B(a)=\max_j |a_j|+\sum_{j,j+1\ \text{都在区间}}|a_{j+1}-a_j|.
\]
固定 $0<\sigma<1,\ 0<\xi<1/100$。在 $1\le q\le N^\sigma,\ 1\le k\le N^{249/448-\xi}$ 的整数矩形上，令复数矩阵 $B(q,k)$ 每行及每列的 $\mathcal B$ 都至多 $V$。则存在 $c=c(\xi,\sigma)>0$ 使
\[
 \boxed{\displaystyle
 \left|\sum_{\substack{q,k\ \text{在该矩形}\\ qk<N,\ (q,N)=1}}
       \mu(q)\mu(qk) B(q,k)
         (\Lambda+2\widetilde E)(N-qk)\right|
       \ll_{\xi,\sigma} V N^{1-c}.}
 \tag{L13}
\]
矩形外可补零，代价至多一个绝对常数倍。$\mu(q)$ 不算在 $B$ 的变差之内。

证明可先归一化到 $V=1$。沿用第 7 节和第 9 节，高次幂、底数整除 $N$ 及大平方因子等误差只用上确界。对 $d\le N^{.2}$ 的部分，固定 $q$ 后 $n=N-qk$ 随 $k$ 单调。利用 $k$ 方向的变差逐行分部求和，所得上界至多为常数乘 (T1) 的逐模数最大截断范数。此处 $(q,N)=1$ 仅为行限制。在 $d>N^{.2}$ 的部分，如第 7 节先将 $\mu(q)\mu(qk)1_{(q,N)=1}$ 换为 $\mu(k)\zeta(k,q)$，另保留 $(k,N)=1$。此时对每个固定 $k$，取 (K13) 中 $b_k(q)=B(q,k)$，由 $q$ 方向的变差满足该式要求。(A4) 的条件 $N-qk\ge z^2$ 给一个 $q$ 区间，仍可直接用 (L11)。这就得到 (L13)。

特别地，可以取
\[
     B(q,k)=1_{q\in\mathcal J}\, b(q)\,
                     1_{\,k\ge (N-y_q)/q},
\]
也可多乘 $1_{q\le k}$。若对每个 $k$，集合
$\{q\in\mathcal J:(N-y_q)/q\le k\}$ 均为至多 $H$ 个整数区间的并，则只需 $V\ll (1+H)\mathcal B(b)$。例如 $y_q$ 非降，或 $(N-y_q)/q$ 可切成多对数个单调段时，取 $b(q)=1,\log q$ 均保有固定幂省。这放宽了第 7 节关于共用截点的条件。若 $\mathcal J\subset[N^\alpha,N^\sigma]$ 且 $\alpha>199/448$，同样可按第 9 节选择 $\xi$，使 $k$ 的上限自动成立。任意独立相位与截点可能有很大的列变差，因此 (L13) 没有推出逐模数绝对和的同一估计。
