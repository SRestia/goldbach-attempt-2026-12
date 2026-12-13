# F1 第二轮　保留大位移的三线性逆元和

**结论与口径。** 本稿给出逐项有界权的估计，允许外部整数位移与所考虑的两个长尺度之积同级。应用到 [F1_signed_k.md](./F1_signed_k.md) 第 9 节的两条自由变量时，两个约数尺度都可达到任意固定小于 $14/27$ 的指数。应用到 [F1_BC.md](./F1_BC.md) 时，对 $k$ 有短素因子标记的原逐模扭曲和，可以把 $h=d\ell$ 的上限提高到任意固定小于 $14/27$ 的指数，仍须保留原稿中对 $j$ 与权的条件。两者均未证明全部平衡 Type II 或哥德巴赫。本稿为研究推导，需继续核验。

参考了 [A. Pascadi，Sums of Kloosterman fractions and applications，2026 年 11 月作者稿](https://arxiv.org/pdf/2611.34917)，尤其第 13–18 页的放大布局、式 (3.13) 和第 30 页定理 3.10。该预印本的 (3.16) 把一个实相位估成误差，直接套其定理 3.10 会带来本题规模上不小的 $|\vartheta|A/(MN)$ 项。下文不以该预印本的结论为前提。这里直接在第二次 Cauchy 后保留相位，以总变差控制，另用逐项有界条件及一个短的放大长度简化公因子和补全。下文使用的非初等输入为 [J. Maynard，Primes in arithmetic progressions to large moduli III，牛津库全文第 26 页引理 10.4](https://ora.ox.ac.uk/objects/uuid%3Ada3b7279-d413-4ab1-962e-afa5d67507c2/files/s6w924c97m#page=26) 所列完全 Kloosterman 和 Weil 界，及题准 GRH。已核对上述位置，没有另开 Weil 界转引的专著。GRH 在第 1–5 节只用于保证有足量放大素数，代之以常见的素数区间下界亦可。

## 1　定理和不完全和

令 $w\sim W$ 表示 $W<w\le2W$，$e_c(x)=\exp(2\pi i x/c)$，横线在模运算中表示乘法逆元。$X$ 足够大，
\[
 X^{1/2}\le Y\le X,\qquad 1\le A\le X^{1/14},\qquad
 P=10X^{1/14},\qquad 1\le |T|\le X^C,\quad T\in\mathbb Z,\qquad
 Z=1+\frac{|T|A}{XY}.
\]
这里 $C$ 为固定常数，$X^{o(1)}$ 表示对任意给定 $\epsilon>0$ 允许 $O_{\epsilon,C}(X^\epsilon)$。对 $|\alpha_m|,|\beta_n|,|\nu_a|\le1$，有
\[
 \boxed{\displaystyle
 \left|\sum_{\substack{m\sim X,\ n\sim Y,\ (m,n)=1\\1\le a\le A}}
       \alpha_m\beta_n\nu_a\, e_n(Ta\bar m)\right|
 \ll X^{3/2+o(1)}\sqrt{\frac{YA}{P}}\,Z^{1/4}.}
 \tag{H1}
\]
不要求 $n$ 平方自由或 $(n,T)=1$。若把相位换成 $e_m(Ta\bar n)$，则右边可多乘 $O(Z^3)$。事实上
\[
 e_m(Ta\bar n)=e_n(-Ta\bar m)\exp(2\pi i Ta/(mn)),
\]
在 $m/X,n/Y,a/A$ 三个变量中，各至多一次的混合偏导数均 $O(Z^3)$。逐变量分部求和即可，任意子区间可直接裁入各列系数。

以下反复使用这个推论。设 $c\ge1$，$(c,l)=1$，$l\ge1$，整数区间长度 $\le U$，$w$ 的上确界与总变差之和 $\le V_0$。则
\[
 \left|\sum_{\substack{u\ {\rm 在区间内},\ u\equiv u_0\bmod l\\(u,c)=1}}
               w(u)e_c(H\bar u)\right|
 \ll V_0\,\tau(c)\log(2c)\left(1+\frac{U}{lc}\right)
          \sqrt{c(H,c)} .
 \tag{H2}
\]
分部求和后按 $u=u_0+lj$，对 $j$ 补全模 $c$。归一化区间 Fourier 系数的绝对值和 $\ll(1+U/(lc))\log(2c)$，由非零频率的几何和界即得。每个完全和是模长一相位乘 $S(H,b;c)=\sum_{x\bmod c}^* e_c(H\bar x+bx)$，用上述 Weil 界 $|S|\ll\tau(c)\sqrt{c(H,b,c)}$。模数 1 显然符合。

## 2　以 $100m$ 为模放大

取所有 $p\sim P$ 的素数，记为 $\mathcal P$。可去掉整除 $T$ 的素数。对 $m\sim X$，令 $\mathcal P_m=\{p\in\mathcal P:p\nmid m\}$。有 $|\mathcal P_m|\gg P/\log P$，由 [F1_proof.md](./F1_proof.md) (3) 的模 1 情形以 $P$ 为尺度、删去高次幂即得。整除 $mT$ 的素数个数 $\ll_C\log X$。记 (H1) 内的和为 $S$，固定非负光滑函数 $\Phi$ 支撑于 $[1/2,3]$，在 $[1,2]$ 上至少为 1。

在 $S$ 中先对每个 $m$ 插入 $p\in\mathcal P_m$ 的平均，再按 $np\bmod 100m$ 分组，对 $m$ 和剩余类作 Cauchy。得到
\[
 |S|^2\ll \frac{X^{2+o(1)}}{P^2}\mathcal Q,\qquad
 \mathcal Q=
 \sum_{m\ge1}\Phi(m/X)\sum_{r\bmod 100m}
 \left|\sum_{\substack{p\in\mathcal P,\ n\sim Y,\ a\le A\\
              (m,np)=1,\ np\equiv r\bmod 100m}}
       \beta_n\nu_a e_n(Ta\bar m)\right|^2 .
 \tag{H3}
\]
第一因子来自 $\sum_{m\sim X}100m|\alpha_m|^2/|\mathcal P_m|^2$。全稿中 $a,b$ 一类指标均取正整数。

展开，用 $(n_1,p,a)$ 和 $(n_2,q,b)$ 表示两次出现的变量，$q$ 也是放大素数。先估计 $n_1p=n_2q=n_*$ 的贡献。

- 若 $ap=bq$，因 $a,b<P$，必有 $p=q,\ a=b,\ n_1=n_2$，故总计 $O(XYPA)$。
- 若 $ap\ne bq$，相位为 $e_{n_*}(T(ap-bq)\bar m)$。固定 $p,q,a,b$，以 (H2) 估计 $m$ 和。先用 $YP<n_*\le4YP$ 控制 (H2) 的两个尺度因子，再把公因子和放大至所有 $n_*\le4YP$，并利用对任意非零整数 $H$ 有 $\sum_{n\le W}(H,n)\le W\tau(|H|)$。于是本部分总计
\[
 \ll X^{o(1)}P^2 A^2(YP)^{3/2}
           \left(1+\frac X{YP}\right)
 \ll X^{o(1)}XYPA .
\]
末步除以 $XYPA$ 后两个比值是 $Y^{1/2}P^{5/2}A/X$ 和 $P^{3/2}A/\sqrt Y$，用 $X^{1/2}\le Y\le X$ 即足够。

## 3　换约数与保留实相位

以下 $n_1p\ne n_2q$。令
\[
 g=(n_1,n_2),\qquad n_1=gu,\qquad n_2=gtv,
 \qquad t=(n_2/g,g^\infty).
\]
最后一个记号指 $n_2/g$ 中由 $g$ 的素因子组成的最大约数。故 $(u,tv)=1,\ (v,g)=1,\ t\mid g^\infty$。由 $100m\mid g(up-tvq)$ 及 $(m,g)=1$，
\[
 d=\frac{up-tvq}{m}\in\mathbb Z\setminus\{0\},\qquad
 100\mid gd,\qquad |gd|\le 8YP/X\le 8P .
 \tag{H4}
\]
因为 $0<|gd|/100<P$ 且 $P>100$，**全部**放大素数都与 $gd$ 互素，因而也与 $t$ 互素。若 $p=q$，或 $p\mid v$、$q\mid u$，则 $up-tvq$ 被相应放大素数整除，而 $m$ 与之互素，这与 (H4) 矛盾。所以
\[
 (up,tvq)=1,\qquad (dm,uptvq)=1 .
\]
反过来，在 $(u,tv)=1,\ (v,g)=1,\ p\ne q,\ (u,q)=(v,p)=1$、$t\mid g^\infty$ 及放大素数与 $gd$ 互素下，只要 $d\mid up-tvq,\ 100\mid gd,\ (m,g)=1$ 且 $m=(up-tvq)/d$ 在正支撑中，就恢复原条件。这是后面换元时使用的完整互素限制。

记 $B=ap-bq\ne0$。相位的精确表达式为
\[
 a\frac{\bar m}{gu}-b\frac{\bar m}{gtv}
 \equiv -\frac{da}{gtuvq}
       +\frac{dB\,\overline{upgt}}{vq}
       +\frac{B\,\overline{mvq}}{gt}\pmod1 .
 \tag{H5}
\]
若 $gt=1$ 末项按零处理。为核对该式，先用逆元互易
\[
 \frac{\bar m}{gu}
 \equiv \frac1{mgu}-\frac{\overline{gu}}m
 \equiv \frac1{mgu}-\frac{p}{mgtvq}
                  +p\frac{\bar m}{gtvq}\pmod1 ,
\]
因为 $up\equiv tvq\bmod m$。前两个实分数之差为 $-d/(gtuvq)$。又 $\bar m/(gtv)\equiv q\bar m/(gtvq)$，对剩余分数用 $(gt,vq)=1$ 作 CRT，并用 $dm\equiv up\bmod vq$ 即得 (H5)。

本题需要第一项乘以 $T$ 以后可达常数量级。故保留
\[
 \Phi\!\left(\frac{up-tvq}{dX}\right)
         \exp\!\left(-2\pi i\,\frac{Tda}{gtuvq}\right).
 \tag{H6}
\]
固定其余变量，$u\sim U=Y/g,\ v\sim V=Y/(gt)$。作为 $u$ 的函数，(H6) 模长 $O(1)$，总变差 $O(Z)$。第一因子是固定函数的仿射替换，变差不随 $d$ 变小而增加。第二因子的相位单调，且由 (H4) 和 $q>P$，相位绝对值 $\ll |T|A/(XY)$。两个这样的权相乘仍有同样的总变差界。

## 4　第二次 Cauchy

把每个放大素数独立等概率染为两色，限制 $p$ 取第一色，$q$ 取第二色，乘 4 取期望就恢复原和，因为 $p\ne q$。以下对固定染色给统一界。

固定 $g,t$ 和 $|d|\sim D$，$1/2\le D\ll YP/(Xg)$。该段对 $\mathcal Q$ 的贡献记作 $\mathcal Q_{g,t,D}$，暂不计常数 4。对 $u,v$ 消去 $\beta_{gu}\overline{\beta_{gtv}}$，则
\[
 |\mathcal Q_{g,t,D}|^2\ll UV\,\mathcal E_{g,t,D}.
\]
这里 $\mathcal E_{g,t,D}$ 是对 $u\sim U,v\sim V,\ (u,tv)=(v,g)=1$ 求和，把内层 $p,q,a,b,d$ 连同第 3 节全部条件、$\nu_a\overline{\nu_b}$、(H6) 及 (H5) 的最后两个模相位乘 $T$ 后作平方模。所有非空段都有 $U,V\ge1/2$。

展开平方，以撇号表示第二组变量，令
\[
 B'=a'p'-b'q',\qquad
 \Delta=dB p'q'-d'B'pq,\qquad
 c=vqq',\qquad l=[|d|,|d'|]gt.
\]
有 $(pp',qq')=1$，允许 $p=p'$ 或 $q=q'$。两条大模相位的差为
\[
 e_c\!\left(T\Delta\,\overline{upp'gt}\right).
 \tag{H7}
\]
确实，原模数 $vq,vq'$ 都整除 $vqq'$，各自乘 $q'$ 或 $q$，再统一逆元即可，不需要 $q,q'$ 不同。

### 4.1　$\Delta=0$

模 $q$ 考察 $\Delta$。若 $q\ne q'$，则 $d a p p'q'\not\equiv0\bmod q$，矛盾。故 $q=q'$。模 $p$ 同理，若 $p\ne p'$，则 $-d b q p'q'\not\equiv0\bmod p$，故 $p=p'$。这里用了 $a,b<P$ 以及 (H4) 对所有放大素数的互素性。此后 $d B=d' B'$。固定 $p,q,d,a,b$，$d'$ 为非零整数 $dB$ 的带符号约数，故有 $X^{o(1)}$ 种可能。$B'$ 给定后至多一对 $(a',b')$，因 $p,q$ 互素且 $1\le a',b'<P$。

对每个 $v$，$up\equiv tvq\bmod |d|$ 固定 $u$ 的一个类，计数 $\ll1+U/D\ll U/D$，因 $D/U\ll P/X$。所以
\[
 \mathcal E_{g,t,D}^{=}
 \ll X^{o(1)}P^2 A^2 D (UV/D)
 = X^{o(1)}P^2 A^2 UV .
 \tag{H8}
\]

### 4.2　$\Delta\ne0$

固定两组 $p,q,a,b,d$ 和 $v$。无项的情形忽略。两整除条件
\[
 up\equiv tvq\bmod |d|,\qquad up'\equiv tvq'\bmod |d'|
\]
若相容，只有一个模 $[|d|,|d'|]$ 的类。分至多 $gt$ 个模 $l$ 的类后，$(u,t)=1$、$(m,g)=(m',g)=1$ 以及 (H5) 两条小模相位均固定。特别是 $m,m'$ 虽然有分母，但 $u$ 改变 $l$ 的倍数时，$m,m'$ 的改变量均为 $gt$ 的倍数。其余关于 $u$ 的互素仅需 $(u,vqq')=1$。此处 $(d d',v)=1$ 来自第 3 节，由 $d\mid up-tvq$、$(up,tvq)=1$ 自动满足，可以在外部预先加入。还有 $(gt,v)=1$ 且放大素数与 $gtd d'$ 均互素，因此
\[
 (l,c)=1,\qquad \frac U{lc}\ll\frac1{P^2}.
\]
两条 (H6) 的乘积在 $u$ 上具有 $O(Z)$ 的变差，$m,m'$ 的支撑条件也已由 (H6) 表示。以 (H2) 用于 (H7)，$u$ 的和至多
\[
 \ll X^{o(1)} Z gt\sqrt{V P^2}\,
              (T\Delta,v)^{1/2}(T\Delta,qq')^{1/2}.
\]
对 $v\sim V$ 用 $\sum(T\Delta,v)\ll V\tau(|T\Delta|)$，此处 $\Delta$ 非零且与 $v$ 无关。放大素数均不整除 $T$。由上小节模 $q,q'$ 的同一计算，若 $q\ne q'$，则 $(\Delta,qq')=1$。若 $q=q'$，可用 $(\Delta,qq')^{1/2}\ll P$，但这样的素数对只有 $O(P)$ 个。所有剩余指标平凡相加，得到
\[
 \mathcal E_{g,t,D}^{\ne}
 \ll X^{o(1)} Z gt\,V^{3/2}P^5 A^4 D^2.
 \tag{H9}
\]
这里在按 $v$ 求和前已对 $u$ 的不完全逆元和使用抵消，没有要求跨不同 $v$ 的额外抵消。

## 5　合并

由 (H8) 和 (H9)，
\[
 \begin{aligned}
 |\mathcal Q_{g,t,D}|
 &\ll X^{o(1)}
 \left(UV P A+Z^{1/2}(UVgt)^{1/2}V^{3/4}P^{5/2}A^2D\right)\\
 &\ll X^{o(1)}
 \left(\frac{Y^2 P A}{g^2t}
 +\frac{Z^{1/2}Y^{11/4}P^{7/2}A^2}{Xg^{9/4}t^{3/4}}\right).
 \end{aligned}
\]
用到了 $D\ll YP/(Xg)$。对 $g\ll YP/X$，有
\[
 \sum_{t\mid g^\infty} t^{-3/4}
 =\prod_{p\mid g}(1-p^{-3/4})^{-1}\ll X^{o(1)},
\]
因为对每个固定 $\epsilon>0$，大素数的局部因子至多 $p^\epsilon$，小素数只贡献固定常数。$g$ 的两项幂次均可求和，$D$ 只有对数多个。恢复染色平均和第 2 节已估计的部分，得
\[
 \mathcal Q\ll X^{o(1)}
       \left(XYPA+ Z^{1/2} Y^{11/4}P^{7/2}A^2/X\right)
 \ll X^{o(1)}Z^{1/2} XYPA ,
\]
因为第二项除去 $Z^{1/2} XYPA$ 后为
$Y^{7/4} P^{5/2}A/X^2\le X^{-1/4}P^{5/2}A\ll1$。
代入 (H3) 即得 (H1)。$X^{1/14}$ 的选择正使 $P^{5/2}A\ll X^{1/4}$。

## 6　两个应用

以下 $N$ 是原题的大偶数。两处应用中，(H1) 的 $T$ 都可与 $N$ 同级或更大，这也是第 3 节保留 (H6) 的缘由。$14/27=0.5185185\ldots$ 是下述参数的上确界，等号不计入。

### 6.1　提高两条自由变量估计的范围

保留 [F1_signed_k.md](./F1_signed_k.md) (K13) 的全部变量、权、互素及每个 $k$ 独立区间条件。可将 (K12) 换成
\[
    \max(u,\kappa)\le\frac{14}{27}-\xi,\qquad
    D\ge N^\xi,\qquad 0<\xi<1/100.
 \tag{H10}
\]
结论及 (K13) 的 $\xi/3000$ 仍然成立。也可以取 (K12) 与 (H10) 各自适用区域的并集。

**证明。** 先取 $\zeta=1$，沿用该稿第 9.2 节的 $\lambda=\xi/100$、平滑格、(K14) 零频估计及非零频上限 $H=N^{2\lambda}MK/N$。只有非零频部分需要重算。若 $H\ge1$，置
\[
  X=\max(M,K),\quad Y=\min(M,K),\quad A=H,\quad T=\pm N.
\]
则 $X\ge N^{1/2-\lambda}$，$Y\ge N^{13/27+\xi-2\lambda}\ge X^{1/2}$，且
\[
 \frac{A}{X^{1/14}}\le N^{2\lambda-27\xi/14},\qquad
 Z\ll N^{2\lambda}.
\]
可对任一符号、任一频率子段用 (H1)，若逆元方向与所需相反则使用互易版。该稿第 9.2 节中的三列系数逐项至多 $N^{o(1)}$，提出 $N/(MK)$ 后，光滑权的分离代价至多 $N^{6\lambda+o(1)}$。因此所有非零频贡献相对 $N$ 的上界，计入至多 $O(N^\lambda)$ 个平滑格及对数次二进切分后为
\[
 \ll N^{7\lambda+o(1)} Z^{13/4}
     \left(\frac{XA}{Y X^{1/14}}\right)^{1/2}
 \ll N^{(29/2)\lambda-27\xi/28+o(1)}.
\]
这远小于原平滑化误差的相对尺度 $N^{-\lambda+o(1)}$。对 $\zeta(k,q)=\mu^2(q)1_{(q,kN)=1}$，该稿第 9.3 节的 $\rho=\xi/2000$ 只使 $u,\kappa$ 各增至多 $3\rho$，所以换成 $\xi/2$ 后仍满足 (H10)。其余步骤保持不变。

具体地，(K15) 中 $V=N^{0.005}$，将 $d\le N^{0.510}$ 换成 $d\le N^{0.51350}$，同时把 $k\le N^{0.515}$ 换成 $k\le N^{0.51850}$，仍有固定幂省。取 $\xi=0.00001$ 即可。此结论仍须把 $\ell>V,\ j\ge1$ 作为整体，先以 $\sum_{\ell\mid s,\ell>V}\Lambda(\ell)=\log s-\sum_{\ell\mid s,\ell\le V}\Lambda(\ell)$ 换元。若直接展开双侧的 $\Lambda=\mu*\log$，则两大约数 $d,k$ 的上限都可取 $N^{0.51850}$，此处只估计 $d$ 仍满足下限 $D\ge N^\xi$ 的部分。

### 6.2　提高有标记的真实扭曲区间

沿用 [F1_BC.md](./F1_BC.md) 的记号。为避免混淆，以下 $P$ 专指该稿 (B4) 的短素数尺度，(H1) 的放大参数直接写成 $10X^{1/14}$。在 (B4) 中，将 $R,P$ 的上限改为 $N^{r_0},N^{p_0}$，其中 $r_0,p_0>0$ 固定且
\[
      27r_0+69p_0<14 .
 \tag{H11}
\]
其他条件不变，特别是 $P\ge Y_{.1}/2$、符号允许为短素数虚幂，$MP=N^{1+o(1)}$ 满足原稿给出的更窄范围。则 (B4) 的结论仍成立。

**证明。** 只有原稿第 2 节 (B8) 后非零频估计需要替换。其余对角与零频的计算仍可用，因为 $r_0<14/27$ 且 $p_0<14/69$，从而 $R/M$ 仍有固定幂省。

令 $r=\log_N R,\ p_*=\log_N P$。该稿中 $h=(r_1,r_2)$，$S=R/h$，$p_1,p_2\sim P$ 为不同素数，$h\mid p_1-p_2$，$\delta=(p_1-p_2)/h\ne0$。对 (B8) 的非零频 $|b|\sim B$ 取
\[
 B\le N^\varepsilon R^2/(hM),\quad
 x=p_2s_1,\quad y=p_1s_2,\quad
 X=\max(p_1,p_2) S,\quad Y=\min(p_1,p_2) S,\quad
 A=2B,\quad T=\pm X_0\delta .
\]
$\varepsilon$ 是可取得任意小的固定正数，依 (H11) 的余量选择。非空段有 $B\ge1/2$，故 $X\asymp Y\asymp PR/h\gg PM/(N^\varepsilon R)\gg N^{0.46}$，$T$ 非零且大小是 $X$ 的固定多项式以内。并有
\[
 \frac A{X^{1/14}}\ll
       N^{\varepsilon+o(1)+(27r+13p_*-14)/14}h^{-13/14},
 \qquad
 Z\ll N^{\varepsilon+o(1)}.
\]
这里只用了 $|\delta|\ll P/h$、$X_0/(PM)\le N^{o(1)}$。由 (H11) 可用 (H1)。

(B8) 余下的实相位和光滑权仍按原稿分部求和，总代价 $N^{O(\varepsilon)+o(1)}$。$r_i=hs_i$ 的原系数分别按 $x=p_2s_1,\ y=p_1s_2$ 零延拓，逐项有界即可。原有的单变量互素限制也可加入，$(x,y)=1$ 等价于剩余的两变量互素条件，参见 (B8)。提出 $Mh/R^2$ 后应用 (H1)，得到固定 $p_1,p_2,h$ 与频率段的贡献除以 $M/h$ 后至多
\[
 \ll N^{O(\varepsilon)+o(1)}\frac{X^2}{S^2}
                      \sqrt{A/X^{1/14}}
 \ll N^{O(\varepsilon)+o(1)+(27r+69p_*-14)/28} h^{-13/28}.
\]
原 (B9) 利用了稀疏支撑的二范数，这里只用上确界，所以保留了 $X^2/S^2\ll P^2$，已计在 $69p_*$ 中。按 (H11) 取充分小 $\varepsilon$，对 $h$、频率段及 $O(P^2)$ 个素数对求和，所得相对 $MP^2$ 有幂省，足够用于 (B6)。

例如，保留 (B4) 的 $p_0=0.00002$ 时，可取 $r_0=0.51845$。若只用 (B1) 中 $\exp(L^{.1})$ 至 $\exp(L^{.95})$ 的标记，$P=N^{o(1)}$，故可先取任意固定 $r_0<14/27$，再取足够小的固定 $p_0>0$。于是对 $N^{.456}\le Q\le N^{.51}$，(B1) 的 $h=d\ell$ 上限可改成 $N^{r_0}$，不要求 $h$ 有额外分解。该处 $h$ 恢复原题的约数乘积记号。仍然需要 $k=(N-n)/q$ 含标记，且 $j=n/h$ 没有额外权。该稿 (B2) 无标记筛的总误差中的 $N^{.773+o(1)}$ 可改成 $N^{3r_0/2+o(1)}$，其余误差不变，故仍适用。允许按该稿第 6 节改变两端标记指数，在总调和质量有界时合并两部分得 $O_\epsilon(NL^{-1+\epsilon})$，没有得到原题的任意对数节省。

## 7　核验重点

本稿与 $14/27$ 有关的两处应用只使用上面独立推出的 (H1)。主要检查点是 (H4) 对全部放大素数的互素性，(H5) 第一项不可省略，第二次 Cauchy 后先在模 $[|d|,|d'|]gt$ 的类上保留 $u$ 和，再用 (H2)。在 (H9) 不能把 $q=q'$ 的公因子界无代价地用于所有素数对。最后，(H10) 与 (H11) 的标记、自由变量以及允许的任意符号并不相同。它们没有给出全部高频块的统一结论。

