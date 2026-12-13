# F1　Vaughan 余项的一个逐点幂次节省区间（非终局）

**结论。** 在题准 Dirichlet GRH 下，固定每个充分大的偶数 $N$。对 $N^{0.47}\le Q\le N^{0.502}$，通过交换模数、两次 Cauchy 和完全 Kloosterman 和，可把特定乘积约数处理到 $N^{0.520}$。模数的两个因子都允许合数。仍未解决所有 Type II 项。

记 $v\sim V$ 表示 $V<v\le 2V$，$L=\log N$，$e_c(x)=\exp(2\pi i x/c)$。定义
\[
 \mathcal T_Q(F)=\sum_{\substack{q\sim Q\\(q,N)=1}}
 \max_{0\le y<N}\left|\sum_{\substack{1\le n\le y\\q\mid N-n}}\mu(N-n)F(n)\right|.
\]
可以在外和中任取子集。损失 $N^{o(1)}$ 表示对任意固定正数 $\varepsilon$ 允许 $O_\varepsilon(N^\varepsilon)$，以下涉及固定常数个这样的损失。

## 一、具体估计

令 $\mathcal A$ 中的每个整数 $a$ 至少有一个分解
\[
 a=u_0 r_0>N^{0.499},\qquad u_0\le N^{0.452},\quad r_0\le N^{0.068}.
\]
对任意 $|w_a|\le1$，有
\[
 \boxed{\quad \mathcal T_Q\left(\sum_{a\mid n,\ a\in\mathcal A}w_a\right)
 \ll N^{1-0.00004}.\quad}                                      \tag{D1}
\]
不要求 $(a,N)=1$、$(u_0,r_0)=1$ 或 $r_0$ 平方自由。选择每个 $a$ 的一种分解即可。权可依赖 $N$，但不随 $q,n/a$ 变化。

取 $w_a=L^{-1}\sum_{d\ell=a}c_{d,\ell}\mu(d)\Lambda(\ell)$，$|c_{d,\ell}|\le1$，则 $|w_a|\le\log(a)/L\le1$。故 (D1) 处理 $d\ell\in\mathcal A$ 上任意选取的 $(d,\ell)$ 对及全部 $j\ge1,\ n=d\ell j$。例如它覆盖 $N^{0.499}<d\ell,\ d\le N^{0.452},\ \ell\le N^{0.068}$ 或反向的全区间。它也覆盖 $d,\ell>N^{1/5}$ 中 $d\ell$ 另有上述分解的项，例如 $d$ 有一个约 $N^{0.067}$ 的因子，$d,\ell$ 大小分别约为 $N^{0.28},N^{0.235}$。这最后一例属于原 $U=V=N^{1/5}$ 的 Type II 余项。

本证明参考了 Maynard 的 Zhang 型色散布局，但下文独立处理合数因子、共同因子和主频。所用唯一额外数论界为 [J. Maynard，Primes in arithmetic progressions to large moduli III，牛津库全文，第 26 页引理 10.4](https://ora.ox.ac.uk/objects/uuid%3Ada3b7279-d413-4ab1-962e-afa5d67507c2/files/s6w924c97m#page=26) 的 Weil 界。对任意正整数 $c$、任意整数 $m,n$，
\[
 S(m,n;c)=\sum_{x\bmod c}^{*}e_c(m\bar x+nx),\qquad
 |S(m,n;c)|\ll \tau(c)c^{1/2}(m,n,c)^{1/2}.                       \tag{D2}
\]
星号表示可逆类，横线表示乘法逆元。GRH 所用的统一倒数界及 Perron 推导见同目录 F1_proof.md 第 2 节。特别是模数及附加互素条件的乘积为 $N^{O(1)}$ 时，$\mu(k)$ 乘相应特征在 $k\sim K$ 内任一子区间上的和为 $O(\sqrt K N^{o(1)})$。

## 二、交换模数及独立截断

令 $\eta=0.0001,\ B=N^\eta$。每个 $q$ 先独立选 $y_q$ 与模长至多 1 的对偶系数。若 $g=(a,N)>B$，按 $g\mid n$ 计数，每个 $n$ 至多有 $\tau(n)\tau(N-n)$ 对 $(a,q)$，此部分代价
$\ll N^{1+o(1)}\sum_{g\mid N,g>B}1/g\le N^{1-\eta+o(1)}$。

对 $g\le B$，取 $g_1g_2=g$，$g_1\mid u_0,\ g_2\mid r_0$，每个 $a$ 只取一种，写 $u=u_0/g_1,\ r=r_0/g_2,\ X=N/g$。此时 $(ur,X)=1$。有 $n=N-qgk$，因为 $(q,N)=1$ 且 $g\mid n$。条件 $a\mid n$ 恰为
\[
 qk\equiv X\pmod{ur}.
\]
由 $1\le n\le y_q$ 得 $k\in I_q\subset[1,X/Q]$，其中 $I_q$ 为单一区间且 $qk<X$。若 $g$ 非平方自由则无贡献。否则
\[
 \mu(qgk)=\mu(g)\mu(q)\mu(k)1_{(k,g)=1}
             \sum_{b\mid(q,k)}\mu(b).
\]
截去 $b>B$，涉及的 $(q,k)$ 数至多 $\ll X\sum_{b>B}b^{-2}\ll X/B$。将 $[0,X/Q]$ 按长度 $X/(QB)$ 作公共网格，去掉第一格以及每个 $I_q$ 的不完整格，涉及的整数对也至多 $O(X/B+Q)\ll X/B$。每个有效对至多有 $\tau(X-qk)$ 个模数，展开权额外至多 $\tau(k)$，故两项合计 $\ll X N^{o(1)}/B$。这里严格的 $qk<X$ 很重要。

权按 $u\sim U,r\sim R$ 分组。将完整格再按 $k\sim K$ 切开。对每个 $b\le B$ 与每个格，$\alpha_k=\mu(k)1_{(k,g)=1,b\mid k}1_{k\text{ 在该格}}$，$\beta_q$ 吸收 $\mu(q)$、对偶系数、$b\mid q$、$(q,N)=1$ 和完整格属于 $I_q$ 的限制。剩下的和为
\[
 \mathcal B=\sum_{u\sim U,r\sim R}c_{u,r}
  \sum_{k\sim K,q\sim Q}\alpha_k\beta_q\,1_{qk\equiv X\bmod ur},
 \qquad |c_{u,r}|,|\alpha_k|,|\beta_q|\le1.                      \tag{D3}
\]
其中 $c_{u,r}$ 支撑于 $(ur,X)=1$。对任意模数为 $N^{O(1)}$ 的特征 $\xi$，有
$|\sum_{k\sim K}\alpha_k\xi(k)|\ll\sqrt K N^{o(1)}$。若 $b$ 非平方自由或与模数、$g$ 不互素则和为零，否则写 $k=bw$，以主特征加入 $(w,bg)=1$ 即从 GRH 得到。

各尺度满足
\[
\begin{gathered}
 N^{0.431-\eta}\ll U\le N^{0.452},\qquad
 N^{0.047-\eta}\ll R\le N^{0.068},\qquad UR\le N^{0.520},\\
 N^{1-2\eta}\ll KQ\ll N,\qquad N^{0.498-2\eta}\ll K\ll N^{0.53},\\
 UR^2\gg N^{0.546-2\eta}\gg K,\qquad U^{7/2}R^6\le N^{1.990}.
\end{gathered}                                                     \tag{D4}
\]
$UR^2$ 的下界来自 $u_0r_0^2=(u_0r_0)^2/u_0>N^{0.546}$。二进端点常数无影响。以下证明 $\mathcal B\ll KQ N^{-0.002}$。格与 $b$ 至多造成 $O(B^2)$ 损失，$g,g_1,g_2$ 及二进区间总数为 $N^{o(1)}$，所以足以推出 (D1)。

## 三、第一次 Cauchy，消去零频

取固定非负光滑 $\psi$ 支撑于 $[1/2,5/2]$，在 $[1,2]$ 为一。对 $u,q$ 用 Cauchy，
\[
 |\mathcal B|^2\ll UQ E,\quad
 E=\sum_{u\sim U}\sum_{q\in\mathbb Z}\psi(q/Q)
 \left|\sum_{r\sim R,k\sim K}c_{u,r}\alpha_k1_{qk\equiv X\bmod ur}\right|^2,
 \qquad E_0=K^2 Q/U .
\]
展开，写两次出现的第二因子为 $r,s$，令 $h=(r,s)$，必要条件为 $k_1\equiv k_2\pmod{uh}$。若 $h>2K/U$，则 $k_1=k_2$。当 $qk_1\ne X$ 时，$u,r,s$ 均整除 $|qk_1-X|$，故这些项总计 $\ll KQ N^{o(1)}$。平滑放大后也可能有 $qk_1=X$，单独计至多 $O(UR^2\tau(X))$。相对 $E_0$ 两项均为幂省。

以下固定 $h\le2K/U$，写 $r=ha,s=hb'$，下文简记 $b'$ 为 $b$，与第 2 节已经固定的网格展开指标无关。令 $D=R/h$，则 $a,b\sim D$，$(a,b)=1$，若有项则 $D\ge1/2$。还需 $(k_1,uha)=(k_2,uhb)=1$。两同余条件按 CRT 给 $q$ 唯一剩余类 $z\bmod uh ab$，满足
\[
 z\equiv X\bar k_1\pmod{uha},\qquad z\equiv X\bar k_2\pmod{uhb}.
\]
对 $q$ 作 Poisson，得
$\frac Q{uh ab}\sum_{l\in\mathbb Z}\widehat\psi(lQ/(uh ab))e_{uh ab}(lz)$，
其中 $\widehat\psi(t)=\int\psi(x)e^{-2\pi i tx}\,dx$。截至 $|l|\le H=N^\eta U h D^2/Q$，由任意阶分部积分总误差可取 $O(N^{-100})$。

零频中，对每个 $u,a,b$ 保留 $\alpha_{k_1}\bar\alpha_{k_2}$（此处横线为复共轭）。用模 $uh$ 的乘法特征正交检测 $k_1\equiv k_2$，再分别附加模 $a,b$ 的主特征。由 (D3) 后的特征界，两个和的乘积绝对值 $\ll K N^{o(1)}$，特征平均不损模数。故每个 $h$ 的零频贡献 $\ll KQ N^{o(1)}/h$。

## 四、第二次 Cauchy，合成一条完全和

抽去 $Q/(UhD^2)$ 后，将非零频和记作 $Z_h$。除 $\alpha_{k_1}\bar\alpha_{k_2}$、互素与同余条件及相位外，各权只依赖于 $u,a,b,l$，绝对值 $O(1)$。

对出现的素数独立等概率染成两色，强制 $a$ 的所有素因子为第一色、$b$ 的为第二色，乘 $2^{\omega(a)+\omega(b)}$。对互素 $a,b$ 取期望恰好恢复原权，放大因子至多 $N^{o(1)}$。因此可固定一种染色求统一上界。平方展开后必有 $(aa',bb')=1$，不要求 $(a,a')=(b,b')=1$。

对 $u,k_1,k_2$ 用 Cauchy，保留 $k_1\equiv k_2\bmod uh$，把两个 $k_i$ 的范围用 $\psi(k_i/K)$ 放大。由于 $h\le 2K/U$，第一因子计数为 $O(UK(1+K/(Uh)))\ll K^2/h$。设第二因子展开后逐个频率和因子元组的平滑 $k$ 核绝对值之和为 $Z_{2,h}$，则
\[
 |Z_h|^2\ll N^{o(1)}(K^2/h)Z_{2,h}.
\]
设 $\Delta=l a'b'-l'ab$。若 $\Delta=0$，给定 $l,a',b'$ 后其余三元组至多 $N^{o(1)}$ 种。每个 $u$ 的 $k$ 核绝对值 $\ll K^2/(Uh)$，故对角贡献 $\ll N^{o(1)}HD^2 K^2/h$。

若 $\Delta\ne0$，令 $P_1=uh aa',\ P_2=uh bb',\ P=uh aa'bb'$。满足相容条件的单位类 $k_1\bmod P_1,k_2\bmod P_2$ 与单位类 $k\bmod P$ 一一对应，因为 $(P_1,P_2)=uh$。两次 CRT 给的 $z,z'$ 即 $X\bar k$ 在相应模数下的像，故相位之积为 $e_P(X\Delta\bar k)$。这一步即使 $a,a'$ 或 $b,b'$ 有公因子也成立。

分别按周期 $P_1,P_2$ 补全两个 $k_i$。频率 $(f,f')$ 的完全和恰为
\[
 S(X\Delta, f bb'+f'aa'; P).
\]
归一化 Fourier 权为 $(K/P_1)\widehat\psi(fK/P_1)(K/P_2)\widehat\psi(f'K/P_2)$，总绝对值 $\ll J^2$，其中
$J=1+K/(UhD^2)=1+Kh/(UR^2)\ll h$。因 $(P,X)=1$，由 (D2) 及 $(\Delta,h)\le h$，平滑核上界为
\[
 N^{o(1)} J^2 U^{1/2}hD^2(\Delta,u aa'bb')^{1/2}.
\]
固定 $a,b,a',b',l,l'$ 后 $\sum_{u\sim U}(\Delta,u)\ll U\tau(|\Delta|)$。同时
\[
 (\Delta,aba'b')^{1/2}\le(ab,a'b')\,(l,ab)\,(l',a'b').
\]
这可由 $(\Delta,ab)\le(ab,a'b')(l,ab)$ 以及交换两组变量后的同式相乘开方得到。再用
$\sum_{1\le |l|\le H}(l,ab)\ll H\tau(ab)$
和 $\sum_{a,b,a',b'\sim D}(ab,a'b')\ll D^4 N^{o(1)}$。后式将两乘积写成 $\le4D^2$ 的整数，以约数界控制重数，再按公约数展开即可。故非对角部分
\[
 Z_{2,h}^{\ne}\ll N^{o(1)} J^2 U^{3/2}hD^6 H^2.
\]
若 $H<1$ 则非零频为空。否则合并两部分得到
\[
 \frac{|Z_h|^2}{K^4D^4}
 \ll N^{o(1)}\left(\frac{H}{h^2D^2}
             +\frac{J^2U^{3/2}D^2H^2}{K^2}\right)
 =N^{o(1)}O\left(\frac{N^\eta U}{hQ}
       +\frac{N^{2\eta}U^{7/2}R^6J^2}{h^4(KQ)^2}\right).
\]
由 (D4)，两项指数至多 $-0.0179$ 与 $-0.0094$，所以 $|Z_h|\ll K^2D^2 N^{-0.0045}$。乘回 $Q/(UhD^2)$ 并对 $h$ 求和，合计 $\ll E_0 N^{-0.0045}\log N$。大 $h$ 与零频的相对代价 $\ll N^{o(1)}(U/K+U^2R^2/(K^2Q))$ 更小。于是 $E\ll E_0 N^{-0.004}$，从而 $\mathcal B\ll KQ N^{-0.002}$。这就证明了 (D1)。
## 五、接到短约数估计

这里使用同目录 [F1_TypeII.md](./F1_TypeII.md) 第 1 节独立证明的 (T1)。对 $D\le N$ 和绝对值至多 1 的权，
\[
 \mathcal T_Q\left(\sum_{d\mid n,\ d\le D}w_d\right)\ll N^{1/2+o(1)}(D+\sqrt Q).\tag{D5}
\]
该证明在写 $q=bv,k=bw$ 后保留了 $(w,bg)=1$，因为在 $b$ 平方自由时 $\mu(bw)=\mu(b)\mu(w)1_{(b,w)=1}$。

## 六、新 Vaughan 参数与尚未覆盖的部分

令 $(U_0,V_0)=(N^{0.452},N^{0.068})$，也可交换两者。以下 $*$ 为 Dirichlet 卷积。由 $\mu*1=\mathbf 1_{n=1}$、$\Lambda*1=\log$ 可验
\[
 \Lambda=\Lambda_{\le V_0}+\mu_{\le U_0}*\log
 -\mu_{\le U_0}*\Lambda_{\le V_0}*1+\mu_{>U_0}*\Lambda_{>V_0}*1.
\]
第一项平凡为 $O(V_0 N^{o(1)})$，按 $q\mid N-n$ 计。第二项展开 $\log(n/d)=\log n-\log d$，用 (D5) 及分部求和。第三项按 $a=d\ell$ 切，$a\le N^{0.499}$ 用 (D5)，其余全用 (D1)，无需选择方便因子的额外子集。因此在本文件的 $Q$ 区间，前三项各自的 $\mathcal T_Q$ 合计 $\ll N^{1-0.00003}$，已吸收 $L$ 损失。这一步明确用了未加权的普通对数及无权卷积因子 $1$。

对于 F2 原参数 $U=V=N^{1/5}$，第四项中可用 (D1) 删去 $d\ell\in\mathcal A$，其中 $\mathcal A$ 取第一节所有可分解整数的集合。还可用 (D5) 删去 $d\ell\le N^{0.499}$。在本节新参数下这两部分自动为空，余下须证明
\[
 \sum_{\substack{q\sim Q\\(q,N)=1}}\max_{y<N}
 \left|\sum_{\substack{d>U_0,\ \ell>V_0,\ j\ge1\\
 d\ell j\le y,\ d\ell\notin\mathcal A\\ q\mid N-d\ell j}}
 \mu(d)\Lambda(\ell)\mu(N-d\ell j)\right|
 \ll_A N(\log N)^{-A}\quad(\forall A>0).
\]
由于 $d\ell>U_0V_0=N^{0.520}$，这里 $j<N^{0.480}$。本证明没有得到这一估计，也没有处理本文件 $Q$ 范围外的全部余项。未证明原扭曲分布估计或哥德巴赫。
