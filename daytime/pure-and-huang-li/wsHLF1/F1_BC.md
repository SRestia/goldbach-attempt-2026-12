# F1 第二轮　位移为 N 的短素因子色散与超过 0.515 的乘积

逐个充分大的偶数 $N$，记 $L=\log N,\ Y_b=\exp(L^b)$，$v\sim V$ 表示 $V<v\le2V$。用题准 Dirichlet GRH。以下为部分结果。

## 1　标记与结论

置
\[
 \mathcal I=\{p\text{ 素数}:Y_{.1}\le p\le Y_{.95}\},
 \qquad J(v)=1_{\exists p\in\mathcal I:\ p\mid v}.
\]
给定 $H\le N^{.51510}$，$N^{.456}\le Q\le N^{.51}$，$|a_h|\le L^C$，$C$ 固定。定义
\[
 F(n)=\sum_{h\mid n,\ h\le H}a_h,\qquad
 \mathcal T_Q(F;f)=
 \sum_{\substack{q\sim Q\\(q,N)=1}}\max_{0\le y<N}
 \left|\sum_{\substack{1\le n\le y\\q\mid N-n}}\mu(N-n)f((N-n)/q)F(n)\right|.
\]
本稿证明
\[
 \boxed{\displaystyle\mathcal T_Q(F;J)\ll_{A,C} N L^{-A}\qquad(A>0).}\tag{B1}
\]
可取 $h=d\ell,\ a_h=\sum_{d\ell=h} c_{d,\ell}\mu(d)\Lambda(\ell)$，$|c_{d,\ell}|\le1$，保留所有 $j=n/h$。对 $N^{.515}<h\le N^{.51510}$，约数 $h$ 无分解要求。保留独立截点和逐模数绝对值，但限定了 $k=(N-n)/q$ 有标记。这里不把 $h$ 与原模数 $q$ 混同。

另外若 $\sum |a_h|/h\ll1$，则
\[
 \boxed{\mathcal T_Q(F;1-J)\ll_C N L^{-.85+o(1)}.}\tag{B2}
\]
特别地，一个 $d,\ell$ 各自局限于一个二进区间的 Vaughan 子块，有无标记合计也得 $o(N)$，因 $\sum_{d\sim D}1/d,\ \sum_{\ell\sim E}\Lambda(\ell)/\ell\ll1$。不允许在 (B2) 后随意再乘 $\log q$ 或累加所有二进块仍声称 $o(N)$。

动机见 [Fouvry–Radziwiłł，Corollary 1.1](https://arxiv.org/pdf/1811.08672#page=3)。其中前两项明确限制 $|a|\le x/12$，这里 $a$ 可与 $x$ 等大，故不用该推论作黑箱。使用 [Bettin–Chandee，Trilinear forms with Kloosterman fractions，Theorem 1](https://arxiv.org/pdf/1502.00769#page=2) 的已发表结果（核对 arXiv 全文定理，未打开付费版）。具体地，对非零整数 $\theta$ 和任意三列复权，正整数变量各限于一段二进区间，$e(t)=\exp(2\pi it)$，
\[
 \left|\sum_{\substack{x\sim X,y\sim Y,b\sim B\\(x,y)=1}}
     u_x v_y w_b e(\theta b\bar x/y)\right|
 \ll_\epsilon
 \|u\|_2\|v\|_2\|w\|_2
 (1+|\theta|B/(XY))^{1/2}
 \big\{(BXY)^{7/20+\epsilon}(X+Y)^{1/4}
 +(BXY)^{3/8+\epsilon}(BX+BY)^{1/8}\big\}.
 \tag{B3}
\]
$\bar x$ 是模 $y$ 的逆元。权可零延拓，端点的二倍差别不影响。$\epsilon$ 指可任取的固定小常数。

## 2　基本色散引理

令 $X_0$ 正整数，$X_0\le N Y_{.03}^{10}$，
\[
 N/Y_{.03}^{10}\le MP\le N Y_{.03}^{10},\quad
 \tfrac12 Y_{.1}\le P\le N^{.00002},\qquad 1/2\le R\le N^{.51510}.
\]
令 $c_r$ 支撑于 $r\sim R,\ (r,X_0)=1$ 且 $|c_r|\le L^C$，$|b_m|\le L^C\tau(m)^C$。
令 $p\sim P$ 只取某个子区间内的素数，$\alpha_p=p^{it}$，$|t|\le N^{100}$。则一致地
\[
 \left|\sum_{r\sim R} c_r\sum_{p}\sum_{m\sim M}\alpha_p b_m
 \left(1_{pm\equiv X_0\bmod r}-\frac{1_{(pm,r)=1}}{\varphi(r)}\right)\right|
 \ll_C N/Y_{.06}.
 \tag{B4}
\]

**小模数的素数和。** 若 $h\le Y_{.09}$ 且 $\chi$ 为模 $h$ 非主特征，则
\[
 \sum_p \alpha_p\chi(p)\ll P^{1/2} L^{O(1)}.
 \tag{B5}
\]
对本原非主特征，GRH 下 $\sigma\ge1/2+1/L$、多项式高度有 $|L'/L(\sigma+iu,\chi)|\ll L^{O(1)}$。在以 $2+iu$ 为心、半径 $3/2-1/(4L)$ 的无零圆盘取 $\log L$，由非主特征部分和 $\ll h$ 得 $\log |L|\ll L$，中心有界，应用 Borel–Carathéodory 后在内缩 $1/(4L)$ 的圆盘有 $|\log L|\ll L^2$，再用 Cauchy。非本原遗漏的欧拉因子对对数导数影响 $\ll\log(2h)$。对 $\Lambda(n)\chi(n)n^{it}$ 在半整数端点用 Perron，初线 $1+1/L$，高度 $N^{110}$，移至 $1/2+1/L$，水平边和截断误差可忽略，垂直积分另付 $O(L)$。去除高次素数幂且按 $\log p$ 分部求和即得。这里直接控制了 $t$，不付 $|t|$ 的分部求和损失。

**二次矩。** 先在 (B4) 线性式中删去 $p\mid X_0$。对每个这样的 $p$，在 $mp\ne X_0$ 处对 $r$ 的绝对值和 $\ll L^{O_C(1)}(\tau(|mp-X_0|)+1)$。对 $m$ 用 Cauchy，平方约数和延拓到全部 $1\le v\ll MP+X_0$，得 $\ll_C\sqrt{M(MP+X_0)}L^{O_C(1)}$。等号处单独估为 $O_C(RN^{o(1)})$。至多 $O(L)$ 个 $p$，因 $P\ge Y_{.1}/2$，总计满足 (B4)，且 (B5) 不变。固定次约数矩用 $\tau(n)^b\le \tau_{2^b}(n)$（正整数 $b$，逐素数幂由各约数指数分层编码）及调和和。

以 Cauchy 消去 $b_m$，其平方和 $\ll_C ML^{O_C(1)}$。归一为 $|c_r|\le1$，取固定非负光滑 $\psi$，支撑 $[1/2,3]$，在 $[1,2]$ 上至少为 1。只需证明
\[
 \sum_m\psi(m/M)
 \left|\sum_{\substack{p,r\\(p,r)=1}}\alpha_p c_r
 \left(1_{mp\equiv X_0\bmod r}-\frac{1_{(m,r)=1}}{\varphi(r)}\right)\right|^2
 \ll MP^2/Y_{.07}.
 \tag{B6}
\]
展开中 $p_1=p_2$ 的整部分可直接上界为
\[
 \ll\sum_p\sum_{m\asymp M}\big(\tau(|pm-X_0|)+L^{O(1)}\big)^2
 \ll (MP+X_0)L^{O(1)} .
\]
按 $n=pm$ 聚合，重数至多 $\tau(n)$，再用 Cauchy 和固定次约数矩。

**零频。** 对 $p_1\ne p_2$，记 $h=(r_1,r_2),\ r_i=h s_i$，$(s_1,s_2)=1$，且 $(p_i,r_i)=1$。两个同余相容恰当 $h\mid p_1-p_2$。将二次矩乘开，两个同余的积用 Poisson，另外三项对互素条件用 Möbius 展开和无权计数。合计主项为
\[
 M\widehat\psi(0)\frac h{r_1r_2}
 \left(1_{p_1\equiv p_2\bmod h}-\frac1{\varphi(h)}\right).
 \tag{B7}
\]
例如一个同余取定后，另一个互素条件的条件密度为 $(\varphi(r_2)/r_2)/(\varphi(h)/h)$。单同余项误差 $\ll\tau(r_2)/\varphi(r_2)$ 或对称式，双互素项误差 $\ll\tau(r_1r_2)/(\varphi(r_1)\varphi(r_2))$，总计 $\ll P^2 R L^{O(1)}$。

对 $h>Y_{.09}$，不同素数对满足同余的数目 $\ll P^2/h$（$h>2P$ 时为零），另一项用 $1/\varphi(h)\ll L/h$。对每个 $h$，$\sum_{(r_1,r_2)=h}h/(r_1r_2)\ll 1/h$，故尾部 $\ll MP^2 L/Y_{.09}$。对 $h\le Y_{.09}$ 可先补回 $p_1=p_2$，代价 $\ll MPL$。固定 $r_1,r_2$，各自删除的 $p_i\mid r_i$ 也至多 $O(L)$ 个。用模 $h$ 乘法正交，(B7) 中主特征抵消，(B5) 给素数对和 $\ll P L^{O(1)}$。若 $h=1$，括号直接为零。

**非零频相位。** 固定相容的 $p_1\ne p_2$ 及 $h$，置 $\delta=(p_1-p_2)/h$。模 $h s_1s_2$ 的解 $m=z$ 满足
\[
 \frac{z}{h s_1s_2}
 \equiv\frac{X_0}{p_1 h s_1s_2}
       +\frac{X_0\delta\,\overline{p_2s_1}}{p_1s_2}\pmod1 .
 \tag{B8}
\]
写 $p_1z=X_0+h s_1w$，则 $p_2s_1w\equiv X_0\delta\bmod p_1s_2$。其模 $p_1$ 的部分确保 $z$ 是整数，反代得到第二同余。分母 $p_1s_2$ 与 $p_2s_1$ 互素，只用了 $\gcd(p_i,r_i)=1$、$p_1\ne p_2$ 和 $\gcd(s_1,s_2)=1$。交叉整除 $p_1\mid s_2$ 或 $p_2\mid s_1$ 均允许。

Poisson 给因子 $M/(h s_1s_2)$，频率 $b\ne0$ 的权为
$\widehat\psi(bM/(h s_1s_2))e(bz/(h s_1s_2))$。
令 $S=R/h$、$B_0=R^2/(hM)$。$\widehat\psi$ 快速递减，可截 $|b|\ll N^\epsilon B_0$，误差小于 $N^{-100}$，再分正负及 $|b|\sim B$。固定 $p_1,p_2,h$，以 $x=p_2s_1,\ y=p_1s_2,\ \theta=\pm X_0\delta$ 用 (B3)。区间尺度 $X,Y\asymp PS$，且
\[
 \frac{|\theta|B}{XY}\ll N^\epsilon\frac{X_0}{PM}\ll N^{\epsilon+o(1)}.
\]
$bX_0/(p_1h s_1s_2)$ 的绝对值也满足相同上界。除去 $M h/R^2$ 后其余光滑权，在 $s_i/S,|b|/B$ 上取各至多二阶导数仅损 $N^{O(\epsilon)+o(1)}$。逐变量分部求和，或先乘光滑截断再作三维 Fourier 展开，分离的总代价不超过这一量级。$c_{hs_i}$、单变量互素限制和稀疏支撑分别吸收入 $u,v$，故二范数之积 $\ll S B^{1/2}$。$(s_1,s_2)=1$ 由 (B3) 中的互素保证。

因此固定一对素数和 $h$ 的贡献除以 $M/h$ 后至多
\[
 N^{O(\epsilon)+o(1)}
 \left(P^{19/20} S^{-1/20} B^{17/20}
        +P^{7/8} S^{-1/8} B\right).
 \tag{B9}
\]
因 $S=R/h$ 和 $B\ll N^\epsilon R^2/(hM)$，两个上界对 $h$ 分别有 $h^{-4/5},h^{-7/8}$ 衰减。写 $r=\log_N R,\ p_*=\log_N P$，在 $h=1$ 的最坏指数分别为
\[
 1.65 r-.85+1.8p_*\le-.000049,\qquad
 1.875r-1+1.875p_*<-.034 .
\]
取 $\epsilon$ 充分小，求和 $h$ 及至多 $O(P^2)$ 个素数对，得幂次节省。这完成 (B6) 及 (B4)。极小的标记在第一条指数中允许 $r$ 趋向 $17/33=0.5151515\ldots$，没有跨过该边界。

## 3　标记的选择和中心项

记 $p_{\mathcal I}(v)$ 为 $v$ 在 $\mathcal I$ 中的最小素因子，不存在时取 $2N$。对 $u\le N$ 有精确分解
\[
 \mu(u)J(u)=-\sum_{\substack{pv=u\\p\in\mathcal I,\ p<p_{\mathcal I}(v)}}\mu(v).
 \tag{B10}
\]
若最小标记素因子重复，右边为空，左边亦为零。其余情形只有一个选法。不等式可用半整数端点 Perron 分离为 $p^{it}$ 乘 $v$ 的有界系数以及缓变幂权，代价 $O(L)$。具体做法为在阈值 $p_{\mathcal I}(v)-1/2$ 取 $1/L$ 竖线，截至 $N^{30}$，误差 $O(N^{-28})$。$p^{-1/L}$ 用分部求和，任意子区间均可套 (B4)。同理可同时分离 $pv$ 或其他固定个数整数乘积的区间条件，下文乘积至多 $N^4$，故误差仍足够小。频率叠加后 $\ll N^{31}$。

对 $N^{.2}\le U\le N$、正整数 $T\le N^{10}$、$|t|\le N^{60}$，任意子区间 $I\subset[U,2U]$，有
\[
 \left|\sum_{\substack{u\in I\\(u,T)=1}}\mu(u)J(u)u^{it}\right|
 \ll U\exp(-cL^{.05}) .
 \tag{B11}
\]
无 $J$ 时由 F1_TypeII.md (T3) 得 $\ll N^\epsilon\sqrt U$。对 $1-J$ 用恒等式
\[
 \mu(u)(1-J(u))=
 \sum_{\substack{a\mid u\\p\mid a\Rightarrow p\in\mathcal I}}\mu(u/a)
\]
（逐素数幂核对，$a$ 可带平方）。$a\le U^{1/2}$ 用 (T3) 合计 $O(N^\epsilon U^{3/4})$。对更大 $a$ 的贡献至多
\[
 O\left(U^{1-\lambda/2}\prod_{p\in\mathcal I}(1-p^{-1+\lambda})^{-1}\right),
 \qquad\lambda=L^{-.95}.
\]
因 $p^\lambda\le e$ 且 $\sum_{p\le N}1/p\ll\log L$，乘积至多 $L^{O(1)}$，从而得 (B11)。



## 4　回到真实扭曲

取 $Z=Y_{.02}$。对任意对偶系数和独立 $y_q$，置 $k=(N-n)/q$。写
$g=(h,N),\ h=gr,\ X_0=N/g$，故 $(r,X_0)=1$，又 $(q,N)=1$ 强制 $g\mid k$。以下先截 $g\le Z$。被舍去的 $n$ 满足 $(n,N)>Z$，个数至多
\[
 N\sum_{\substack{g\mid N\\g>Z}}\frac1g
 \ll N L^{O(1)}\exp(-L^{.02}/\log L).
\]
为此置 $\lambda=1/\log L$，右端的 Rankin 乘积 $\prod_{p\mid N}(1-p^{-1+\lambda})^{-1}$，在 $p\le L^2$ 上以 $p^\lambda\le e^2$ 控制大素数、小的固定素数分别控制，在 $p>L^2$ 上用个数 $\ll L$ 即可。对每个 $n$ 有 $\tau(n)\tau(N-n)$ 的计数代价，乘固定对数幂后用 Cauchy 和约数矩，总损失仍为任意对数节省。同理删去 $k<N/(QZ)$，涉及 $N-n\le2N/Z$。这些尾部估计同时适用于 (B1)、(B2)。

写 $k=gu$。平方自由的 $g$ 才有贡献。展开
\[
 \mu(qgu)=\mu(q)\mu(g)\mu(u)1_{(u,g)=1}\sum_{b\mid(q,u)}\mu(b).
\]
$b>Z$ 时 $b^2\mid N-n$，这种 $n$ 个数 $\le N\sum_{b>Z}b^{-2}\ll N/Z$，重数仍由固定次约数矩控制。对 $b\le Z$ 置 $u=bw$，则
\[
 q b w\equiv X_0\bmod r,\qquad
 \mu(b)\mu(bw)=\mu^2(b)\mu(w)1_{(w,b)=1}.
\]
$g,b$ 均小于标记下限，所以 $J(k)=J(w)$。对固定 $g,b$，$w$ 依 $q$ 限在一个区间，且 $w\ge N/(Q Z^3)$。先对 $w,r$ 分二进区间，用 (T1) 证明中的半整数 Perron 分离 $w$ 的独立端点，保留 $w^{it}$ 和缓变实幂，后者可用分部求和。此时 $q$ 权任意且有界，含 $b\mid q$、$(q,N)=1$；$w$ 权为 $\mu(w)J(w)1_{(w,gb)=1}$ 乘上述幂。若 $(qb,r)>1$，同余和中心项均为零。

先减去 $1_{(qbw,r)=1}/\varphi(r)$。对差值项用 (B10)，设 $w=pv$，按 $p,v$ 分二进区间并分离大小条件，限制 $(p,gb)=1$ 自动。合并 $m=qbv$，每个 $m$ 的系数绝对值 $\ll \tau(m)L^{O(1)}$，令 $m$ 再分二进区间。因只保留可能有解的原区间，$MP$ 在 $[N/O(Z^4),O(N)]$，所以可用 (B4)。条件 $(r,X_0)=1$ 已包含在 $r$ 权中。至多 $Z^2 L^{O(1)}$ 的总代价被 $Y_{.06}$ 吸收。对减出的中心项在 (B10) 之前直接用 (B11)，取 $T=gbr$，对 $r$ 求 $1/\varphi(r)$ 仅损对数幂。$w$ 尺度至少 $N^{.48}$，故 (B11) 适用。$Z^2 L^{O(1)}$ 也被 $\exp(cL^{.05})$ 吸收。得到 (B1)。

## 5　没有标记的上界

先记一个无权计数。若 $1\le r\le N,\ (a,r)=1$，两整数区间长度（整数个数）为 $B,C\le N$，则
\[
 \#\{(u,v):uv\equiv a\bmod r\}
 =\frac{\varphi(r)}{r^2}BC+
 O_\epsilon\big(N^\epsilon(\sqrt r+(B+C)/r)\big).
 \tag{B12}
\]
对两区间作有限 Fourier 展开。双零频如式，单零频用 Ramanujan 和 $|c_r(s)|\le(s,r)$，两频非零用 F1_dispersion.md (D2) 所引 [Maynard III，Lemma 10.4](https://arxiv.org/pdf/2006.08250) 的 Weil 界。归一化区间 Fourier 系数在频率 $1\le|s|\le r/2$ 至多 $O(1/|s|)$。例如双非零项提取公共因子 $d\mid(s,t,r)$ 后剩 $\sum_{d\mid r}\sqrt d\,(\log(2r)/d)^2$，单零项同样以 $\sum_{d\mid r} d\log(2r)/d$ 控制。$r=1$ 直接成立。

对 (B2) 保留 $g\le Z$，放大到 $q\sim Q$ 全区间、$k=gu,\ u\le W=N/(gQ)$。只要求 $qu\equiv X_0\bmod r$ 及 $u$ 无标记。对 $\mathcal I$ 作偶数阶 Bonferroni 上界，阶数 $2\lceil 100\log L\rceil$。每个筛因子 $t$ 是至多该数个不同标记素数的积，$t\le\exp(O(L^{.95}\log L))=N^{o(1)}$，因而项数也是 $N^{o(1)}$。若 $(t,r)>1$ 则无解，否则令 $u=tv$，用 (B12)，$\lfloor W/t\rfloor$ 可用 $W/t$ 代替，端点误差被 (B12) 吸收。对全体 $g\le Z$ 和 $r\le N^{.51510}/g$，总误差 $\ll N^{.773+o(1)}+N^{.544+o(1)}$。这里 $|a_h|\le L^C$。

每个 $h$ 的主项至多常数乘
\[
 \frac{N}{h}\left(\prod_{\substack{p\in\mathcal I\\p\nmid r}}(1-1/p)+O(L^{-100})\right)
 \ll \frac{N}{h} L^{-.85}.
\]
事实上 $\sum_{p\in\mathcal I}1/p=.85\log L+O(1)$，去掉整除 $r$ 的素数只损 $O(L/Y_{.1})$。截断尾由 $(\sum 1/p)^s/s!$ 求和即可。乘 $|a_h|$ 求和完成 (B2)。这个证明甚至允许非单一约数区间，只需保持总调和质量 $\sum |a_h|/h\ll1$。更一般地右端的主界按这一质量成比例，另加上述幂省及第 4 节任意对数节省的尾误差。

## 6　可调范围与未解决处

把 $\mathcal I$ 两端指数换作任意固定 $0<a<b<1$，可将 (B2) 的 $.85$ 换成 $b-a$。依次将 $Z$ 的指数取小于 $\min(a,1-b)/10$，(B4) 到 (B6) 各指数取在其与 $a$ 之间，(B11) 用 $1-b$。其余计算不变。因此对固定有界调和质量的上述子块，合并 (B1)、(B2) 得 $O_\epsilon(NL^{-1+\epsilon})$。这不够原题任意 $A$，也不足以给全端点绝对和再付一个 $\log q$。

本引理的高频节省依赖长变量 $m$ 在 Cauchy 后为**无权**整数、(B8) 的逆元恒等式和 (B3) 三线性平均。原题的 $\mu(k)$ 在 (B10) 及 (B11) 中用到了本身的素数取值和 Euler 因子。若 $d,\ell$ 同为平方根量级，则 $h=d\ell\asymp N$，超过 (B9) 的范围，不能据此结案。
