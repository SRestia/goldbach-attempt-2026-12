# 平衡块的两条仿射数列：保留互斥整除类的 Cauchy 估计

本稿接续 [F2_log.md 第 10、15 节](F2_log.md)。在题给 Dirichlet GRH 下，对其中 (L15) 的纯 Möbius 系数、固定光滑频率窗取得负对数幂，并给出这种局部权 Cauchy 的精确限制。仍未证明全局 (C28) 或 HLD 的 (125)。本稿的 $m_i$ 是色散中抽出的两个因子，通常不是原始模数 $q$。

## 1　结果与范围【已证】

令 $X=N$，$E=\sqrt X$，$L=\log X$，$\mathfrak e(t)=\exp(2\pi it)$，$\delta>0$ 固定。设
\[
 2\le M\le X^{1/2-\delta},\quad m_1,m_2\asymp M,\quad
 m_1\ne m_2,\quad m_i>1,\quad (m_1m_2,X)=1.
\]
记
\[
 a=m_1v-X,\qquad b=m_2v-X,\qquad
 D=X(m_1-m_2)=m_2a-m_1b .
\]
这里 $v$ 是共同整数变量，$a,b$ 均非零。固定 $0<c<C$，$C_1>0$，取任意区间 $I_i\subset[cE,CE]$ 及整数 $1\le A_i\le X^{C_1}$、实数 $|t_i|\le X^{C_1}$，定义
\[
 F_{i,l}(n)=\sum_{\substack{e\in I_i,\ e\mid n,\ l\mid e\\(e,A_i)=1}}
     \mu(e)\exp(it_i\log e),\qquad
 T_i=1+\log(2+|t_i|),\quad \eta=3-2\sqrt2=0.171572875\ldots .
\]
对 $B=ZX$，$1\le Z\le X$，一致有
\[
 \boxed{\displaystyle
 \sum_{\substack{l\mid D\\ l\ {\rm squarefree}}}
 \ \sum_{\substack{v\in\mathbb Z\\|a|,|b|\le B}}
 |F_{1,l}(a)F_{2,l}(b)|
 \ll T_1T_2\,\frac{B}{M} L^{-\eta+o(1)} .}
 \tag{J1}
\]
特别可以只取 $l=1$。对任意 $\mathcal M\subset[M,2M]$、$(m,X)=1$、$|\xi_m|\le1$、每条数列允许独立 $I_m,A_m$，取 $t_m=0$，记 $F_m=F_{m,1}$，有
\[
 \sum_{1\le v\ll X/M}
 \left|\sum_{m\in\mathcal M}\xi_m F_m(X-mv)\right|^2
 \ll \frac XM L^{o(1)}\left(|\mathcal M|+|\mathcal M|^2L^{-\eta}\right).
 \tag{J2}
\]
对角项由下文第 4 节取全部局部权为 1 得到。非对角项先保留共同 $v$，再对两份**已经带符号求过和**的除数和的乘积取绝对值。甚至允许用任意模长不超过 1 的依赖 $m,v$ 的系数替换 $\xi_m$。该估计本身不含任意负对数幂的结论。

若再设 $(m_1,m_2)=1$，$\psi$ 为固定的紧支撑光滑函数，$\alpha_e,\beta_e$ 分别为 $F_{1,1},F_{2,1}$ 中的系数（含区间），则
\[
 \boxed{\displaystyle
 \left|\sum_{(m_2e_1,m_1e_2)=1}\alpha_{e_1}\beta_{e_2}
 \sum_{h\in\mathbb Z}\psi(h/M)
 \mathfrak e\!\left(\frac{D h\overline{m_2e_1}}{m_1e_2}\right)\right|
 \ll_\psi T_1T_2 X L^{-\eta+o(1)} .}
 \tag{J3}
\]
这特别处理了 (L15) 中的两个不同素数、$M\asymp X^{1/4}$、$t_i=0$、$\psi$ 支撑在 $(1,2)$ 的情形。相较 (L26)，记录了负对数幂，且模数指数从 $1/3-\delta$ 提升到 $1/2-\delta$。此处 $h$ 是 Poisson 频率，勿与原题的 $d\ell$ 混淆。若 $T_i$ 太大，(J3) 不保证有净节省。此处的 $A_i$ 只允许多项式大小，故不可借它强行加入所有小素数的筛选。两条 $e$ 系数均粗糙时原 (L24) 在其适用范围内给出更好的 $XL^{-1+o(1)}$。

## 2　两条数列的互斥整除类【已证】

设
\[
 Y=\exp(L/(\log L)^3),\qquad
 \mathcal P=\{p\le Y:\ p\nmid Dm_1m_2 A_1A_2\},\qquad
 \omega(n)=\#\{p\in\mathcal P:p\mid n\}.
\]
由 $m_2a-m_1b=D$，每个 $p\in\mathcal P$ 对 $a,b$ 的整除给出 $v\bmod p$ 的两个互斥类。取 $z=1/\sqrt2$，用
\[
 R_1=z^{\omega(a)-\omega(b)},\qquad R_2=R_1^{-1}
\]
作两条数列的二次权。后面为核验这种方法的极限，也允许 $p$ 各自选择 $z_*\le z_p\le1$（$z_*>0$ 固定），即
\[
 R_1=\prod_{p\in\mathcal P}z_p^{1_{p\mid a}-1_{p\mid b}},\qquad R_2=R_1^{-1}.
\]
关键是同一素数上的两条数列不能被当作两份独立的筛余项。由 Cauchy，
\[
 \sum_v|F_{1,l}(a)F_{2,l}(b)|
 \le \left(\sum_v |F_{1,l}(a)|^2R_1\right)^{1/2}
      \left(\sum_v |F_{2,l}(b)|^2R_2\right)^{1/2}.
 \tag{J4}
\]
两边使用相同的 $v$ 范围，也可在右边各自扩大。以下推导右边的二次矩。

### 2.1　筛选的统一截断

固定任意 $J>0$，取足够大的常数 $C_0=C_0(J,z_*)$，$K=\lceil C_0\log L\rceil$。把
\[
 \prod_{p\mid a,\ p\in\mathcal P}z_p,\qquad
 \prod_{p\mid b,\ p\in\mathcal P}z_p^{-1}
\]
分别按平方自由 $r\mid a$、$s\mid b$ 展开，系数为
\[
 \lambda_r=\prod_{p\mid r}(z_p-1),\qquad
 \gamma_s=\prod_{p\mid s}(z_p^{-1}-1).
\]
两者只用 $\mathcal P$ 中的素数，截于 $\omega(r),\omega(s)\le K$。于是 $r,s\le Y^K=X^{o(1)}$，且 $(r,s)=1$。在 $\omega(a),\omega(b)\le K$ 上是精确等式。

在 $|a|,|b|\ll B$ 内，余下 $v$ 的个数至多
\[
 \ll \frac BM\,\frac{(\sum_{p\in\mathcal P}1/p)^K}{K!}.
\]
确实，只需任选同一条线上 $K$ 个整除素数，按唯一的剩余类计数。因 $Y^K\ll B/M$，每个模的取整误差都可吸收。由 Mertens 和与阶乘下界，右端可小于 $(B/M)L^{-J'}$，其中 $J'$ 可任意预定，继而取 $C_0$ 足够大。

真权及截断权的绝对值连同固定次的除数和均由 $\tau(|a|)^{C'}\tau(|b|)^{C'}$ 控制。对 $m\asymp M$、单位剩余类 $c_0$、固定 $j$，有
\[
 \sum_{\substack{1\le n\ll B\\n\equiv c_0\bmod m}}\tau(n)^j
 \ll_j (B/m)L^{O_j(1)}.
\]
一种初等证明是先取出 $>X^{.2}$ 的素因子，其数目按重数至多 15。其余素因子依次分组，每组第一次达到 $X^{.2}$ 即结束。至多 16 组，每组乘积不超过 $X^{.4}$，包括未满一组的尾部，因为 $n\le X^3$。于是
$\tau(n)^j\le2^{15j}\sum_{d\mid n,\ d\le X^{.4}}\tau(d)^{16j}$。
逐 $d$ 计数并用固定次除数调和矩即得。两条线的对应剩余类都是单位类。由 Hölder，截断对于每个 $l$ 的二次矩代价至多 $O_J((B/M)L^{-J})$。

为避免在 $l$ 求和时损失 $\tau(D)$，在证明 (J1) 时把坏集**统一先去掉**。原和在坏集上每个 $v$ 的绝对值和至多 $\tau(|a|)^2\tau(|b|)$，因为可用的 $l$ 均整除 $a,b$。对好集应用 (J4) 时令 $K$ 取偶数。第一条截断是对 $\prod (1-(1-z_p))$ 的偶阶 Bonferroni 上界，非负；第二条是正项和，亦非负。故右侧可以扩大到所有 $v$ 使用截断权，**无逐 $l$ 的坏集误差**。交换两数列时作同样的截断。若只研究固定 $l$ 的真二次矩，也可直接用上一段的误差。

## 3　带局部权的二次矩渐近【已证】

取 $m=m_1$，$A=A_1$，$t=t_1$，$I=I_1$，固定符号 $\sigma=\pm1$，令 $n=\sigma a>0$。记 $R_1^{[K]}$ 为上节的截断权。令 $\Phi$ 为 $[0,\infty)$ 上的固定光滑紧支撑函数，允许在 0 处非零，$\mathcal C_\Phi=\int_0^\infty\Phi(x)\,dx$。定义
\[
 W_l=\sum_{v:\sigma a>0}\Phi(n/B)|F_{1,l}(a)|^2 R_1^{[K]}.
\]
以下 $l\le CE$ 平方自由，$l\mid D$。记
\[
 c_p=z_p+z_p^{-1}-2,\quad
 C_{\mathcal P}=\prod_{p\in\mathcal P}(1+c_p/p),\quad
 h(p)=
 \begin{cases}
 z_p/(1+c_p/p)&p\in\mathcal P,\\
 1&p\notin\mathcal P.
 \end{cases}
\]
令 $h$ 乘法且 $h(p^k)=h(p)$ 对所有 $k\ge1$。置
\[
 \mathcal B_l=\sum_{\substack{e,f\in I,\ l\mid e,f\\(ef,Am)=1}}
 \mu(e)\mu(f)\exp(it\log(e/f))\frac{h([e,f])}{[e,f]}.
\]
直接计算得到
\[
 \boxed{
 W_l=\frac{B}{m}\mathcal C_\Phi C_{\mathcal P}\mathcal B_l+
 O_J\!\left(\frac{B}{ml}L^{-J}\right)
 +O_\epsilon\!\left(X^\epsilon E\sqrt Z\right).}
 \tag{J5}
\]
这里 $X^\epsilon$ 误差不含 $1/l$，但对 $l\mid D$ 的总和仍有固定幂余量，因为 $M\ll X^{1/2-\delta}$ 且 $\tau(|D|)=X^{o(1)}$。非主特征估计是扩大模数范围的关键。

### 3.1　一次筛模及主项

固定 $r,s$。由 $m_2a-mb=D$，有 $r\mid n$ 且 $n\equiv c_{s,\sigma}\pmod{ms}$ 一个单位类，因为 $(s,m_2mD)=1$ 且 $(m,X)=1$。令 $R=ms$。按模 $R$ 的特征展开。写
\[
 e=g u,\quad f=g u',\qquad (u,u')=1,\qquad
 n=g u u' w,\qquad r'=\frac r{(r,g u u')}.
\]
于是 $l\mid g$，$r'\mid w$。因两个 Möbius 权，非零时 $g,u,u'$ 两两互素，$g$ 权为 $\mu^2(g)$，另有 $\mu(u)\mu(u')(u/u')^{it}$，最后一项指复幂。主特征下 $w$ 和的连续主项为
\[
 \frac{B\,\mathcal C_\Phi}{g u u' r'}\,\frac{\varphi(R)}R,
 \qquad (g u u',R)=1 .
\]
来自特征正交的 $1/\varphi(R)$ 与此式相乘。故在 $B\mathcal C_\Phi/m$ 和 $1/[e,f]$ 之外，得到
\[
 \frac{(r,[e,f])}{r}\frac{1_{(s,ef)=1}}s
\]
以及 $(ef,m)=1$。先将 $r,s$ 恢复到全 Euler 展开。对 $p\mid ef$，$s$ 不得取 $p$，局部因子 $1+(z_p-1)=z_p$。对 $p\nmid ef$，因 $r,s$ 的互斥，局部因子为 $1+c_p/p$。这便是 (J5) 的主项。

补回的尾可逐 $(e,f)$ 作 Rankin 上界，在系数绝对值内乘 $2^{\omega(r)+\omega(s)-K}$。所得乘积至多
$2^{-K}L^{O(1)}3^{\omega(ef)}$，这里 $\omega$ 仍只计 $\mathcal P$。因 $e,f$ 平方自由且 $p\mid l$ 都在 $\mathcal P$ 之外，求和
\[
 \sum_{l\mid e,f,\ e,f\le CE}^{\rm sf}
 \frac{3^{\omega(ef)}}{[e,f]}
 \le \frac1l\prod_{p\le CE}(1+9/p)\ll L^9/l.
\]
增大 $C_0$ 得到 (J5) 第一项误差。


### 3.2　突破 $m<X^{1/3}$ 时的旧余量限制

这里给出 (J5) 第二项误差。只用 [F2_proof.md 式 (5)](F2_proof.md) 在题设 GRH 下的结论，任意多项式大小模数的 Dirichlet 特征 $\chi$、多项式大小的 $t'$ 和 $1\le U'\ll X$ 满足
\[
 \sum_{n\le U'}\mu(n)\chi(n)n^{it'}\ll_\epsilon X^\epsilon\sqrt{U'}.
\]
额外的多项式大小互素条件可提升到特征中。该输入在第一轮由 [He–Huang Lemma 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740) 的倒数界经截断 Perron 推出。

固定 $r,s$ 和 $g\sim G$ 的倍区间（包含首段 $G=1/2$）。置 $U=E/G$，于是 $u,u'\asymp U$，$U\gg1$。再分别固定 $(r,g),(r,u),(r,u')$，组数 $\le\tau(r)^3=X^{o(1)}$，$r'$ 已固定。把三个两两互素条件分别反演为
\[
 d_1\mid g,u,\qquad d_2\mid g,u',\qquad d_3\mid u,u'.
\]
记
\[
 j_0=[d_1,d_2],\quad j_1=[d_1,d_3],\quad j_2=[d_2,d_3].
\]
每个 $d_i$ 都可限于平方自由。$l\mid g$ 与 $g$ 的其余限制只缩短其支撑。

说明如何分离共同核，以便在 $g$ 上也用模 $R$ 的平均。对 $g u\in I,\ g u'\in I$ 的四个边界，各自用半整数端点截断 Perron，实部 $1/L$，高度 $X^{30}$。因乘积为整数且 $\ll E$，每个边界误差为 $O(X^{-28})$，积分绝对费用 $O(L)$，各变量获得可分的多项式高度复幂。可先将 $u,u'$ 放入包含其所有可能值的固定比例区间，且 $g$ 仍在本倍段。对主特征连续项作同一分离，误差均可按变量个数及固定次除数函数平凡吸收。

在 $g/G,u/U,u'/U$ 上乘等于 1 的固定光滑截断，取三重对数坐标 Fourier 展开。写 $w=r'w'$，$W=B/(r' G U^2)=ZG/r'$。各频率 $\boldsymbol\xi$ 的 $w'$ 核变成 $K_{\boldsymbol\xi}(w'/W)$。这是对
\[
 \Phi(e^{x_0+x_1+x_2} y)
\]
乘三个固定紧支撑光滑截断后沿 $x$ 作变换，$y=w'/W$。故对 $y\ge0$ 有固定紧支撑，函数、一次导数和总变差均为 $O_C((1+|\boldsymbol\xi|)^{-C})$，$C$ 可任取。连续主项用同一变换，$w'$ 和的连续积分给 $W\int K_{\boldsymbol\xi}$。可在 $|\boldsymbol\xi|\le X$ 截断，尾用快速衰减和平凡多项式界吸收。

以下估计各频率并省略可积的衰减因子。对 $u,u'$，每个 $\chi\bmod R$ 下由 (5) 给出
\[
 \ll_\epsilon X^\epsilon
 \sqrt{U/j_1}\sqrt{U/j_2}.
 \tag{J6}
\]
例如 $u$ 必为 $[j_1,(r,u)]$ 的倍数，提取该平方自由因子后，$\mu(u)$ 迫使余因子与它互素。再要求与 $r/(r,u)$ 及 $A$ 互素即可，若原有限制不相容就没有贡献。所得区间与新上界 $U/[j_1,(r,u)]$ 同阶，非空时该上界至少为固定正数。Perron 实部造成的实幂用分部求和吸收。

对 $g$ 不取逐特征绝对界。因 $g$ 都是 $j_0$ 倍数，模平方平均的平方根至多
\[
 \left(\frac1{\varphi(R)}\sum_{\chi\bmod R}
     \left|\sum_{g\sim G}c_g\chi(g)\right|^2\right)^{1/2}
 \ll \left(\frac G{j_0}\left(1+\frac G{j_0 R}\right)\right)^{1/2}.
 \tag{J7}
\]
这里 $|c_g|\ll1$，含 $g$ 的全部单变量限制及复幂。若 $(j_0,R)>1$ 则和为零；否则按 $g/j_0$ 的剩余类计对即得。

对非主 $\chi$ 的 $w'$ 和，以及主特征的 $w'$ 和扣掉
$W\varphi(R)\int K_{\boldsymbol\xi}/R$ 后的差，合在一起的模平方平均的平方根至多
\[
 \ll_\epsilon X^\epsilon\sqrt{\min(ZG,R)} .
 \tag{J8}
\]
若 $W\le R$，未扣主项的全特征平方平均由正交直接给 $O(\sqrt W)$ 的均方根，$W\ll1$ 时按支撑理解；主特征离散差也可直接用 $O(\tau(R))$，且 $ZG\gg1$。若 $W>R$，非主特征任一区间和 $\ll\tau(R)\sqrt R\log(2R)$，再分部求和。该界可先对导子 $f>1$ 的原始特征 Fourier 完成：单位频率的完整和模长为 $\sqrt f$，非单位频率为零。后者由原始性在模 $f/(a,f)$ 的单位提升核上选特征值不为 1 的元素、乘变量得出；前者再由 Parseval 与单位频率间的变量替换得出。区间 Fourier 系数只损调和和，提升至 $R$ 时对额外互素条件容斥。主特征差由 $1_{(w',R)=1}$ 容斥的求和积分误差 $O(\tau(R))$ 即得。因 $(r',R)=1$，提取 $r'$ 不增加模长。

在特征平均中对 (J7)、(J8) 作 Cauchy，连 (J6) 后费用至多
\[
 X^\epsilon\frac{U}{\sqrt{j_1j_2}}
 \sqrt{\frac G{j_0}(1+G/R)}\sqrt{\min(ZG,R)}
 \ll X^\epsilon\frac{E\sqrt Z}{\sqrt{j_0j_1j_2}}.
\]
最后一步分别看 $G\le R$ 与 $G>R$。这一步保留了 $G$ 倍段的模平均，避免原来对每个 $g$ 单独付出 $\sqrt m$。反演求和满足
\[
 \sum_{d_1,d_2,d_3}^{\rm sf}\frac1{\sqrt{j_0j_1j_2}}
 \le \prod_{p\ll E}(1+3/p+4/p^{3/2})\ll L^3
\]
（只取非空支撑）。三个反演数中某素数只出现一次时进入两个 $j_i$，出现至少两次则进入全部三个。累加 $O(L)$ 个 $G$ 段、所有 $r,s$ 和分离积分，缩小起始 $\epsilon$ 即得 (J5)。

## 4　保留主项中的 Möbius 符号【已证】

令 $z_p=z$ 固定，$1/2<z\le1$。被排除的素数只来自多项式大小的整数，故 $\sum_{p\in\mathcal P}p^{-1}=\log L+O(\log\log L)$。于是
\[
 C_{\mathcal P}=L^{z+1/z-2+o(1)} .
\]
在平方自由的 $e,f$ 上有
\[
 \frac{h([e,f])}{[e,f]}=\frac{h(e)h(f)}{ef}\sum_{r\mid(e,f)}J(r),
 \qquad J(p)=p/h(p)-1,
\]
其中 $J$ 在平方自由数上乘法。故 $\mathcal B_l\ge0$。按 $d=[r,l]$ 合并，重数之和 $\le\sum_{r\mid d}J(r)=d/h(d)$。提取 $e=d u$ 后得
\[
 \mathcal B_l\le
 \sum_{\substack{d\le CE\\l\mid d}}\frac{h(d)}d
 \left|\sum_{\substack{u\in I/d\\(u,Amd)=1}}
       \mu(u)h(u)u^{it-1}\right|^2 .
 \tag{J9}
\]
允许右侧补入非平方自由 $d$。在 $z=1$ 的情形，此处即 (L27) 主项上界中的公因子合并。

### 4.1　有权 Möbius 调和和

令 $\mu(u)h(u)1_{(u,Amd)=1}=(\mu*b)(u)$。$b$ 为非负乘法函数，且对 $k\ge1$ 有
\[
 b(p^k)=
 \begin{cases}
 1,&p\mid Amd,\\
 1-h(p),&p\nmid Amd .
 \end{cases}
\]
对 $1\le V\ll E$ 满足
\[
 \sum_{n\le V} b(n)\ll V(\log(2V))^{-z}(\log L)^{O(1)},
 \qquad
 \sum_{n\le V}h(n)\ll V(\log(2V))^{z-1}(\log L)^{O(1)}.
 \tag{J10}
\]
对任一非负、素数幂处不超过 1 的乘法函数 $b_0$，按 $p^k\parallel n$ 展开 $\log n$，用 $\sum_{p^k\le V}k\log p\ll V$ 得
$\sum_{n\le V}b_0(n)\log n\ll V\sum_{r\le V} b_0(r)/r$。
取 $n>\sqrt V$，其余平凡估计。最后的调和和用 Euler 乘积，$p\mid AmdDm_1m_2A_1A_2$ 只损 $(\log L)^{O(1)}$，$p>Y$ 在 $V\ll E$ 的范围也只损 $(\log L)^{O(1)}$，得到 (J10)。

在长度尺度 $U_0=E/d$ 上展开 $\mu*b$。对卷积中不带互素限制的普通 Möbius 和，用第一轮 (5) 的模 1 情形在自身尺度 $W_0$ 上配合分部求和，任一 $[cW_0,CW_0]$ 的子区间上
\[
 \left|\sum_u\mu(u)u^{it-1}\right|
 \ll \min(1,(1+|t|)W_0^{-1/4}).
\]
此处先在 $t=0$ 使用 GRH 界，再分部求和。若 $\log(2+U_0)\le 20(1+\log(2+|t|))$，直接对 (J9) 内和取调和上界 $O(1)$。否则把 $b$ 的因子按倍段 $V$ 划分。$V\le\sqrt{U_0}$ 时，$W_0\asymp U_0/V$，上述幂省可吸收 $1+|t|$ 和全部对数。$V>\sqrt{U_0}$ 时，每段的 $b$ 调和和由 (J10) 为 $O((\log(2+U_0))^{-z}(\log L)^{O(1)})$，而按 $W_0$ 的倍段累加 $\min(1,(1+|t|)W_0^{-1/4})$ 只费 $O(1+\log(2+|t|))$。因此
\[
 \left|\sum_{\substack{u\in I/d\\(u,Amd)=1}}
       \mu(u)h(u)u^{it-1}\right|
 \ll T_1(\log(2+E/d))^{-z}(\log L)^{O(1)}.
\]

### 4.2　合计

在 (J9) 写 $d=l b$，因 $l\mid D$，$h(lb)=h(b)$。对 $b$ 按倍段 $V$ 用 (J10) 的第二项，所需的和为
\[
 \sum_{V\ {\rm dyadic},\ V\ll E/l}
 (\log(2+V))^{z-1}(\log(2+E/(lV)))^{-2z}
 \ll_z (\log(2+E/l))^{z-1}.
\]
取 $V\le\sqrt{E/l}$ 时右侧可由 $O((\log(2+E/l))^{-z})$ 控制；其余用 $2z>1$ 的级数收敛。由此
\[
 C_{\mathcal P}\mathcal B_l\ll
 \frac{T_1^2}{l}L^{z+1/z-2+o(1)}
 (\log(2+E/l))^{z-1}.
\]
在 $l\le\sqrt E$，右端至多 $(T_1^2/l)L^{2z+1/z-3+o(1)}$。在 $l>\sqrt E$，用 $\sum_{l\mid D,l>\sqrt E}1/l\le\tau(|D|)/\sqrt E$。小 $l$ 用 $\sum_{l\mid D}1/l\ll\log L$。将 (J5) 的幂次误差按 $l\mid D$ 累加，因
\[
 \tau(|D|)X^\epsilon E\sqrt Z \ll (B/M) X^{-\delta/2}
\]
（取 $\epsilon$ 充分小），故可忽略。两条线分别相加后用 (J4)，对 $l$ 亦用 Cauchy，得 $T_1T_2 (B/M)L^{2z+1/z-3+o(1)}$。取 $z=1/\sqrt2$ 使指数最小，即证 (J1)。$z=1$ 以及 $l=1$ 的单线二次矩给 (J2) 对角。该对角可另选任何同尺度的另一条数列，也可直接取 $\mathcal P=\varnothing$，此时无需第二条线，因 $r=s=1$。


## 5　回到 (L15) 的高频段【已证】

采用 $\widehat\psi(\xi)=\int\psi(x)\mathfrak e(-x\xi)\,dx$。对 $h$ 作 Poisson，设
\[
 s\equiv D\overline{m_2e_1}\pmod{m_1 e_2},\qquad
 m_2e_1s-m_1e_2t'=D .
\]
令 $a=e_1s,\ b=e_2t'$。由于 $(m_1,m_2)=1$，全部整数解恰是 $a=m_1v-X,\ b=m_2v-X$。因 $(a,m_1)=(b,m_2)=1$，原互素条件余下 $(e_1,e_2)=1$。原和恰为
\[
 M\sum_{v\in\mathbb Z}
 \sum_{\substack{e_1\mid a,e_2\mid b\\(e_1,e_2)=1}}
 \alpha_{e_1}\beta_{e_2}\,
 \widehat\psi\left(-\frac{Ma}{m_1e_1e_2}\right).
\]
互素条件用 $\sum_{l\mid(e_1,e_2)}\mu(l)$ 展开，自动 $l\mid D$。在 $|a|\le X$ 及 $ZX/2<|a|\le ZX$，$Z=2,4,\ldots$ 上有 $|b|\ll ZX$。在两个 $e_i$ 方向各一次尺度微分后的核和原核均为 $O_{\psi,J}(Z^{-J})$，首段取 $Z=1$。按固定矩形的角点、两条边、内部作二次微积分基本定理，得到截断到任意子区间的两和乘积。虽然核依赖 $v$，积分端点可统一选在固定矩形内，再对 $v$ 用 (J1) 的绝对值界。每段含外因子 $M$ 后的代价为
\[
 \ll_{\psi,J} T_1T_2 Z^{1-J}X L^{-\eta+o(1)}
\]
（常数倍的 $B$ 可在第 2–4 节直接容纳）。$Z>X$ 时用 $\tau(n)\ll\sqrt{|n|}$ 与核衰减，直接得到 $O_{\psi,J}(X^2 Z^{2-J})$。求和证得 (J3)。

## 6　这种加权 Cauchy 的精确限制【已证】

仅考察 $z_*\le z_p\le1$ 的逐素互逆比率权。以下给出两个二次矩各自的下界，说明在这些权中改进 $z_p$ 不会得到任意对数幂。结论针对 (J4) 右端的单线二次矩，不是原符号和的下界。

取 $m_i\in[M,1.01M]$、$v\in[.39X/M,.41X/M]$，沿用上述互素和相异条件，$I_i=[.75E,.80E]$，$l=1$。对两条线，$n=|a|$ 或 $|b|$ 的子区间 $[.596X,.600X]$ 都自动满足 $v$ 限制，且 $a,b<0$。在该子区间用一个非负光滑下界 $\Phi(n/X)$，积分为正。(J5) 可以用于真权，因为 $l=1$ 时第 2.1 节给出任意对数精度的截断。

在 (J9) 之前、$l=1$ 的精确非负平方展开中，仅保留 $r=d\in I_1$ 的项。此时 $e\in I_1$ 且 $d\mid e$ 强制 $e=d$。故
\[
 \mathcal B_1\ge
 \sum_{\substack{d\in I_1\\(d,Am)=1}}
 \frac{\mu^2(d)h(d)}{d}\prod_{p\mid d}(1-h(p)/p).
\]
由 $0<h(p)\le1$、$z_p\ge z_*$ 以及 $d\ll E$，得
\[
 h(d)\prod_{p\mid d}(1-h(p)/p)
 \gg(\log L)^{-O(1)}
 \prod_{p\mid d,\ p\in\mathcal P} z_p.
\]
剩下的平方自由平均有初等计算。记
$\kappa_B=\zeta(2)^{-1}\prod_{p\mid B}(1+1/p)^{-1}$。
对平方自由 $r$ 且 $(r,Am)=1$，
\[
 \sum_{\substack{d\in I_1,\ r\mid d\\(d,Am)=1}}\mu^2(d)
 =|I_1|\kappa_{Am}\prod_{p\mid r}\frac1{p+1}
 +O_\epsilon(X^\epsilon\sqrt E)
 \qquad(r=X^{o(1)}).
\]
这由 $d=r u$、$(u,rAm)=1$，再对平方自由和互素条件容斥得到。对 $\prod z_p$ 用奇阶 Bonferroni 下界至 $O(\log L)$ 阶，阶数常数足够大。余项的主密度尾由阶乘界，取整误差有固定幂余量。故
\[
 \mathcal B_1\gg
 (\log L)^{-O(1)}
 \prod_{p\in\mathcal P}\left(1+\frac{z_p-1}{p+1}\right).
\]
乘 $C_{\mathcal P}$ 后，乘积对数为
$\sum_{p\in\mathcal P}(2z_p+1/z_p-3)/p+O_{z_*}(1)$。因 $2z_p+1/z_p-3\ge-\eta$，可知
\[
 \boxed{\displaystyle
 \sum_{.39X/M\le v\le .41X/M}
 |F_{1,1}(a)|^2R_1\gg
 \frac XM L^{-\eta-o(1)} .}
 \tag{J11}
\]
第二条线相同。在 $t_i=0$ 及 $z_p=1/\sqrt2$ 时，第 4 节的上界匹配此量级至 $L^{o(1)}$。因此这个权族以两边的二次矩为最终输入时已经达到自身上限。未排除其他依赖 $v$ 的权或保留联合符号的处理。

## 7　真实 $\Lambda$ 权下的检验【已证，局部障碍】

取第 6 节的区间和 $A_1=A_2=X$，将单线系数换成
\[
 F^\Lambda(n)=\sum_{\substack{e\ell=n,\ e,\ell\in[.75E,.80E]\\(e\ell,X)=1}}
 \mu(e)\Lambda(\ell).
\]
取 $n=X-m_1v>0$，另一线仍为 $b=m_2v-X$。对同一权族，有
\[
 \boxed{\displaystyle
 \sum_{.39X/M\le v\le .41X/M}|F^\Lambda(X-m_1v)|^2R_1
 \gg\frac XM L^{1-o(1)} C_{\mathcal P}.}
 \tag{J12}
\]
第二条线亦然。特别固定 $z_p=1/\sqrt2$ 时，$C_{\mathcal P}=L^{3/\sqrt2-2+o(1)}$，故在这里上述权反会增加代价。

**证明。** 取 $I'=[.773E,.774E]$。当 $n=e p$，$e,p\in I'$、$e$ 平方自由、$p$ 为素数、$(ep,X)=1$，任何非零贡献中的 $\ell$ 若被 $p$ 整除就必等于 $p$。若不被 $p$ 整除，则 $\ell\mid e$，因两个区间的长度比例，必有 $\ell=e$。这时 $e$ 平方自由且为素数幂，故为素数，两个贡献同号。因此在每个 $n$ 上，$|F^\Lambda(n)|^2$ 至少是这些有序对 $(e,p)$ 的 $(\log p)^2$ 之和。这里显式使用了真实素数幂支撑和平方自由性。$n/X\in[.597529,.599076]$，所以 $v$ 自动落在所需区间。只需给出下列和的下界：
\[
 \sum_{\substack{e,p\in I',\ p\ {\rm prime}\\
 (ep,X)=1,\ ep\equiv X\bmod m_1}}
 \mu^2(e)(\log p) R_1 .
 \tag{J13}
\]

将第一乘积 $\prod_{r_0\mid a,\ r_0\in\mathcal P}z_{r_0}$ 用奇阶 Bonferroni 下界，第二乘积用正系数部分和下界，均至 $O(\log L)$ 阶。两部分之积仍为下界，因第二个部分和非负，第一乘积的真值非负。仍以 $r,s$ 表示两个反演数，$(r,s)=1$。$p>Y$，故 $r\mid e$。固定 $r,s$ 后，条件为 $ep\equiv c_s\bmod R$ 的一个单位类，$R=m_1s$。对非主特征，用 [F2_R2.md (R3)](F2_R2.md) 的 GRH 素数和估计，含 $\log p$ 时上界 $\sqrt E L^{O(1)}$。因 $p\mid X,\ p\asymp E$ 只有 $O(1)$ 个，去掉它们仍成立。对 $e$ 和用特征均方正交，均方根至多
\[
 \ll \sqrt{E(1+E/R)}\ll E/\sqrt R .
\]
所以全部非主项合计 $\ll E^{3/2}R^{-1/2} L^{O(1)}$，相对于 $X/m_1$ 有固定幂节省，因为 $m_1\ll E X^{-\delta}$。这一步仍容许 $X^{o(1)}$ 个筛模。

主特征的素数和为 $|I'|+O(\sqrt E L^{O(1)})$；$p>R$ 对充分大 $X$ 成立。$e$ 的平方自由计数同第 6 节，主项为
\[
 |I'|\kappa_{m_1X}
 \prod_{\rho\mid r}\frac1{\rho+1}\prod_{\rho\mid s}\frac{\rho}{\rho+1},
\]
误差为 $O_\epsilon(X^\epsilon\sqrt E)$。由 $\varphi(R)=\varphi(m_1)\prod_{\rho\mid s}(\rho-1)$，恢复完整主项乘积得到
\[
 \frac{|I'|^2\kappa_{m_1X}}{\varphi(m_1)}
 \prod_{\rho\in\mathcal P}
 \left(1+\frac{z_\rho-1}{\rho+1}
 +\frac{(z_\rho^{-1}-1)\rho}{(\rho-1)(\rho+1)}\right).
\]
截断的尾由阶乘界可小于任意预定的负对数幂。每个局部因子为 $1+c_\rho/\rho+O_{z_*}(\rho^{-2})$，且为正，故乘积 $\asymp_{z_*} C_{\mathcal P}$。前因子至少为 $(X/M)(\log L)^{-O(1)}$。再乘 $\log p\asymp L$ 即得 (J12)。

这只给某个交换变量后的带真 $\Lambda$ 单线模型的二次矩下界。没有给出两条线联合符号和或 HLD (125) 的下界。自由变量模型中 $e$ 与商的两个素因子来源使平方权的局部密度与邻线不同；真实素数模型中的大素数没有这种小素因子，(J13) 显示剩下的密度变化只给 $C_{\mathcal P}$。原始奇偶问题仍需跨两条线的带符号抵消。

## 8　使用边界

* (J3) 对应前轮典型光滑频率段。以固定素数对估计这一段的目标若为 $XL^{-A}$，新界还差 $L^{A-\eta+o(1)}$，这里取 $t_i=0$。未估计全部 Perron 频率及全部色散标签之和。
* (J1)–(J3) 使用真实 Möbius 权和无权商变量。(J12) 说明在真实素数块内，这一类 Cauchy 对权没有继续给出负对数幂。$m_i\asymp\sqrt X$ 的端点也不在本稿的误差范围内。
* 这里只使用此前工作目录中 [F2_proof.md](F2_proof.md) 与 [F2_R2.md](F2_R2.md) 给出的 GRH 下两个基础推论以及上文的初等论证。He–Huang 链接沿用第一轮文献记录，本附记未重新打开该外部原文。未使用额外假设。所有下界均针对所述非负二次矩，不能据此否定联合符号和所需的估计。

