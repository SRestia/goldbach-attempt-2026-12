# F2 补充证明　三因子都在立方根附近时的筛计数

**结论属部分结果。** 本文给出 [F2_balance.md](F2_balance.md) 中标记不足部分的计数界。它覆盖 $j,d,\ell$ 三者都不超过 $N^{.34}$ 尺度的情形，逐个偶数 $N$ 成立。这个参数区内 $d\ell>N^{.515}$ 可以原样保留。本文只用绝对值上界，尚未证明任意对数幂的消去。

## 1　范围和结果

记 $L=\log N$，$n=jd\ell$，$n+qk=N$。固定五个倍区间
\[
 j\sim J,\quad d\sim D,\quad \ell\sim P,\quad q\sim Q,\quad k\sim K_1,\qquad
 J,D,P\le N^{.34},\quad 1\le q\le N^{.6},\quad(q,N)=1 .
\]
可以任意缩短这些区间。$U$ 表示下列两种条件中任一种，沿用 [F2_R2.md](F2_R2.md) 第 1 节与第 8A 节记号。

|施加于整数 $v$ 的条件 $U(v)$|记号 $\beta$|
|---|---|
|$\nu(v)<K$，其中 $K$ 固定|$\gamma=(\theta-\kappa)\log C/\log(8C)$|
|$P^-(v)>z_0=N^{1/\log L}$|$1$|

则有
\[
 \sum_{\substack{jd\ell+qk=N\\U(j),\,U(d),\,U(k)}}
      |\mu(d)\Lambda(\ell)\mu(qk)|
 \ll N L^{-3\beta+o(1)} .\tag{Z1}
\]
和中含上述倍区间限制。取 $\gamma$ 充分接近 $1/2$，第一种给 $O_\epsilon(NL^{-3/2+\epsilon})$。第二种给 $NL^{-3+o(1)}$，当然允许另要求 $P^-(\ell)>z_0$。正项计数允许逐 $q$ 独立截点、任意 $\ell d$ 区间以及模长至多 1 的任意权。没有对全部倍区间求和后保留同一精度的断言。

以下 $N^{o(1)}$ 只与固定幂节省合并。常数可依赖所有固定参数。若 $JDP<N^{.9999}$，则 $n\le 8N^{.9999}$，每个 $n$ 在 $n,N-n$ 上的分解数为 $N^{o(1)}$，可舍。$qk<N^{.9999}$ 同理可舍。因此下文可取
\[
 N^{.9999}\le JDP\le N,\qquad
 \min(J,D,P)\ge N^{.3199},\qquad K_1\gg N^{.3999}.
\]
先去掉 $\ell$ 为真素数幂或为整除 $N$ 的素数的项。对前者按 $n$ 为其倍数计，$\ell\sim P$ 的真素数幂至多 $O(\sqrt P L)$ 个，对后者至多 $O(L)$ 个，故总成本 $\ll N P^{-1/2}N^{o(1)}$。下文使 $\ell$ 避开小素数，用 $L$ 控制 $\Lambda(\ell)$。$q,k$ 只需考虑平方自由数。

## 2　所引文献及四次矩

核读了 Fouvry、Kowalski、Michel，[*A study in sums of products*，arXiv:1405.2293v2](https://arxiv.org/pdf/1405.2293) 第 18–19 页 §3.3 及 Corollary 3.4。[论文记录](https://arxiv.org/abs/1405.2293) 给出的出版 DOI 为 [10.1098/rsta.2014.0309](https://doi.org/10.1098/rsta.2014.0309)。本节的引理编号和内容据公开作者稿，未打开出版社排版正文。这里用的是奇秩的情形，与 [F2_typeII.md](F2_typeII.md) 的秩 2 情形不同。

令 $e_p(x)=e^{2\pi i x/p}$，定义
\[
 F_p(x)=p^{-1}\sum_{y_1 y_2 y_3=x\ \mathrm{in}\ \mathbb F_p}
                 e_p(y_1+y_2+y_3).
\]
所用的已发表结果在本题中的具体形式如下。对固定 $r\ge1$，各 $a_i\in\mathbb F_p^\times$，各 $\sigma_i$ 为恒等或复共轭，
\[
 \sum_{x\bmod p} e_p(hx)\prod_{i=1}^r F_p(a_i x)^{\sigma_i}\ll_r\sqrt p
 \tag{Z2}
\]
在 $h\not\equiv0\bmod p$ 时无其它条件。在 $h=0$ 时我们只用如下充分条件，有某个系数 $a_i$ 的符号轨道 $\{a_i,-a_i\}$ 只出现一次。事实上在原文的特殊对合 $x\mapsto-x$ 下，这一轨道的正负计数差是 $\pm1$，不可被 3 整除，满足原文的 3-normal 条件。$p=2$ 直接用常数界即可。

为自足说明点值大小，对任意固定 $\epsilon>0$ 有 $|F_p(x)|\ll_\epsilon p^\epsilon$。模 $p$ 乘法正交和 Gauss 和给 $\sum_{x\ne0}|F_p(x)|^2\ll p$，因为相应 Mellin 系数的模为 $|\tau_p(\chi)|^3/p\le\sqrt p$。取某个 $y$ 使 $|F_p(y)|\ll1$。对 $|F_p|^{2R}$ 用 (Z2) 的非零加性频率情形，其中所有 $a_i=1$，半数取共轭。Fourier 反演后 $|F_p(x)|^{2R}-|F_p(y)|^{2R}\ll_R\sqrt p$，取 $R$ 足够大即可。若在 $0$ 点采用由单位变量延拓为零的约定，因原定义在该点的值为 $1/p$，不影响这些估计。

对平方自由 $h>1$，设
\[
 \mathcal K_h(y)=\frac1{h\varphi(h)}
   \sum_{\chi\bmod h}^{*}\tau_h(\chi)^3\overline{\chi(y)},\quad
 \tau_h(\chi)=\sum_{x\bmod h}\chi(x)e_h(x),
\]
星号只取原始特征。由 CRT 和原始特征的局部分解，$\mathcal K_h$ 是局部因子的乘积。对 $p\mid h$，在 $p\nmid y$ 时局部因子为
\[
 F_p(u_p y)+\frac1{p(p-1)},\qquad u_p=\overline{h/p}^{\,3}\pmod p ,
\]
在 $p\mid y$ 时为零。确实，CRT 把加性角色变为每个 $p$ 上系数为 $\overline{h/p}$ 的角色，非主特征的和是全部特征的和扣去主特征，后者的 Gauss 和为 $-1$。故 $\mathcal K_h(y)\ll N^{o(1)}$ 对 $h\le N$ 一致成立。

对 $1\le T\le N$ 和任意 $|c_v|\le1$，有
\[
 \sum_{w\bmod h}\left|\sum_{0<|v|\le T}c_v\mathcal K_h(vw)\right|^4
 \ll N^{o(1)}\left(\sqrt h\,T^4+h T^2\right).\tag{Z3}
\]
展开左边。某 $v_i$ 非单位时该项为零。对四个单位 $v_i$，令 $H\mid h$ 为能在模 $p$ 下分成两对且每对相差一个正负号的所有 $p\mid h$ 的乘积。若 $p\nmid H$ 且 $p\mid h$，四个数在模 $p$ 下的符号轨道中必有一个只出现一次，否则所有轨道大小为 $4$ 或 $2+2$，可按要求配对。故由 (Z2) 给出 $O(\sqrt p)$。删掉 $w=0$、展开局部因子中的加法常数至多产生 $O(p^{o(1)})$ 的费用，因每个常数 $O(p^{-2})$。$p\mid H$ 时用点值界。因此整个完整相关至多为 $N^{o(1)}\sqrt{hH}$。

固定 $H$，按模各素数所取配对把它分成两两互素的 $H_1 H_2 H_3$，分别对应 $(12)(34),(13)(24),(14)(23)$，并逐素数固定两个符号。总选择数 $N^{o(1)}$。顺次指定 $v_1,\ldots,v_4$ 时，后三个依次被限制在模 $H_1,H_2 H_3,H$ 的一个类中，故数目至多
\[
 \ll T(1+T/H_1)(1+T/(H_2H_3))(1+T/H)
 \ll T^4/H^2+T^2.
\]
在 $H\le T$ 时直接展开，在 $H>T$ 时用 $(1+T/H_1)(1+T/(H_2H_3))\ll T$。乘上完整相关界再求和 $H\mid h$ 即得 (Z3)。

## 3　三变量在平方自由模数下的计数

取非负固定光滑权 $\psi_i$，支撑在 $[1/2,3]$，在 $[1,2]$ 为 1。假设
\[
 m\le N^{.51001}\ \text{平方自由},\quad(c,m)=1,\quad
 M_i\le N^{.34},\quad M_1 M_2 M_3=V\ge N^{.9998}.
\]
则
\[
 \sum_{\substack{n_1n_2n_3\equiv c\pmod m\\n_i\ge1}}
    \prod_i\psi_i(n_i/M_i)
 =\frac{\varphi(m)^2}{m^3}V\prod_i\int\psi_i
  +O\!\left(\frac Vm N^{-.0008}\right).\tag{Z4}
\]
证明只用 (Z2) 及初等变换。先用模 $m$ 的乘法正交。主特征项由
$\sum_{(n,m)=1}\psi_i(n/M_i)=\varphi(m)M_i\int\psi_i/m+O(\tau(m))$
给出，因 $M_i\ge N^{.3198}$，误差足够。$m=1$ 至此已毕。

将非主特征按原始导子 $h\mid m,\ h>1$ 分类。为去掉其它素数带来的 $(n_i,m/h)=1$，插入 $c_i\mid m/h$ 的容斥，置 $n_i=c_i u_i$，$B_i=M_i/c_i$，$C_*=c_1c_2c_3$。对原始 $\chi\bmod h$ 作 Poisson 求和，
\[
 \sum_{u}\chi(u)\psi_i(u/B_i)
 =\frac{B_i}{h}\tau_h(\chi)\sum_{v}
          \overline{\chi(v)}\,\widehat\psi_i(v B_i/h),
\qquad
 \widehat\psi(\xi)=\int_{\mathbb R}\psi(t)e^{-2\pi i t\xi}\,dt.
\]
这里 $v=0$ 和所有非单位均无贡献，因原始特征的加性变换在这些点为零。固定 $h,c_1,c_2,c_3$ 后，除去 Möbius 符号，非主项即
\[
 \frac{\varphi(h)}{\varphi(m)}\frac{V}{C_*h^2}
 \sum_{v_1,v_2,v_3}
 \mathcal K_h(c\overline{C_*} v_1 v_2 v_3)
 \prod_i\widehat\psi_i(v_i B_i/h).
\]
相对于 $V/m$ 的外系数至多 $N^{o(1)}/(C_*h)$。记 $\eta=10^{-6}$，$T_i=N^\eta h/B_i$。由固定光滑权的快速衰减，仅保留 $0<|v_i|\le T_i$ 的误差小于 $N^{-100}$，分部积分次数取充分大即可。若某个 $T_i<1$ 已结束。

用点值界给出相对误差 $N^{3\eta+o(1)}h^2/V$，对 $h\le N^{.49}$ 足够。其余 $h$ 有 $T_i\ge N^{.15}$，又 $T_i\le N^\eta m/M_i$，所以 $T_1T_2\le N^{.381}<h/2$。将前两个频率按 $w=c\overline{C_*}v_1v_2\bmod h$ 分组。乘数是单位，不同的整数乘积不重合。若重数为 $m_w$，则 $\sum m_w\ll T_1T_2$，$\sum m_w^2\ll N^{o(1)}T_1T_2$，由非零乘积的除数计数即可。用 Hölder 指数 $2,4,4$ 分别估 $m_w^{1/2},m_w^{1/2}$ 及 $v_3$ 上的和，再用 (Z3)，得相对误差
\[
 \ll N^{3\eta+o(1)}\frac{h^2}{V}
 \left\{\left(\frac{\sqrt h}{T_1T_2}\right)^{1/4}
       +\left(\frac{h}{T_1T_2 T_3^2}\right)^{1/4}\right\}.
\]
因 $T_i\ge h N^{-.34}$，两项至多
\[
 N^{3\eta+o(1)}
  \big(h^{13/8}N^{-.8298}+h^{5/4} N^{-.6598}\big).
\]
代入 $h\le N^{.51001}$，第一项的指数不超过 $-.00103075+o(1)$，第二项不超过 $-.02228+o(1)$。因 $h,c_i$ 只有 $N^{o(1)}$ 种选择，得到 (Z4)。

## 4　筛的约定

取 $Y=N^\rho$，$\rho=10^{-6}$，筛只用 $p\le Y$。所有标记素数、以及 $z_0$ 以下素数都在此范围内（$N$ 充分大）。第一种条件 $U$ 对每个变量分别选出小于 $K$ 个允许命中的组，禁止所有其余标记素数整除该变量。各组选择总数为 $L^{o(1)}$。第二种条件直接禁止 $p\le z_0$ 整除该变量。对 $\ell$ 总是禁止 $p\le Y$。可以从所有禁类中去掉 $p\mid N$ 及某一个不超过 $N$ 的整数的素因子来求上界。

在这两种条件下，每个带 $U$ 的变量剩余禁素数的倒数和为 $\beta\log L+o(\log L)$，$\ell$ 的为 $\log L+o(\log L)$。这来自主稿 (R2) 中各标记区间的 Mertens 求和，以及 $\log\log z_0=\log L-\log\log L$。删除上述两个整数的素因子只损 $O(\log\log L)$，因为对 $p\le L$ 用 Mertens，对 $p>L$ 用素因子个数 $O(L)$。

为明确余项，使用第一轮文件式 (7) 的初等分组办法。设 $B_p$ 是任一禁类出现的指示函数。只对 $p\ge3$ 使用，因 $N$ 偶。按 $Y^{2^{-i-1}}<p\le Y^{2^{-i}}$ 分组，每组对 $\prod(1-B_p)$ 展开到第 $2i+2$ 阶。每个部分和均非负并在上方控制原积，故可相乘。出现的平方自由根积 $r$ 至多 $Y^8$，因为 $\sum_{i\ge0}(2i+2)2^{-i}=8$。每个 $B_p$ 内再按各变量禁类作有限容斥，固定 $r$ 的项数及系数绝对值之和至多 $15^{\omega(r)}=N^{o(1)}$。这也容许同一个素数同时整除两个或三个不同变量。

下文逐项的计数主项将给出跨素数相乘的局部概率，记单个素数的坏概率为 $\delta_p$。各处均有 $0\le\delta_p\le4/p$ 且 $1-\delta_p\ge c>0$，故每组 $\sum\delta_p=O(1)$，每组全幸存的概率有正常数下界。在独立模型中，相邻奇阶 Bonferroni 下界给这个偶阶近似的误差至多 $C_1^{2i+3}/(2i+3)!$。因此全部主项至多是筛前主项乘 $\prod(1-\delta_p)$ 的绝对常数倍。余项逐项以绝对值求和。实际整数不被假定独立。

## 5　固定 $q\le N^{.51}$

固定平方自由 $q$，筛时排除 $p\mid Nq$。只要 $q\mid N-jd\ell$，就令 $k=(N-jd\ell)/q$。可以放弃 $k$ 的长度和符号限制，但保留其禁类。用第 3 节的非负光滑权放大 $j,d,\ell$ 倍区间。对 $p\nmid Nq$，$p\mid k$ 与 $p$ 整除 $j,d,\ell$ 中任何一个互斥。展开后，若要求
\[
 e\mid k,\qquad t_1\mid j,\quad t_2\mid d,\quad t_3\mid \ell,
\]
则非零项有 $(e,t_1 t_2 t_3)=1$，$e$ 和各 $t_i$ 平方自由且都与 $Nq$ 互素，$e\,\operatorname{rad}(t_1t_2t_3)\le Y^8$。不要求 $t_i$ 两两互素。模数 $m=qe$ 平方自由，$m\le N^{.510008}$，相应的三重同余是
\[
 (j/t_1)(d/t_2)(\ell/t_3)\equiv N\overline{t_1t_2t_3}\pmod{qe}.
\]
取 $M_i=J/t_1,D/t_2,P/t_3$，满足 $V\ge N^{.9999-24\rho}>N^{.9998}$。故 (Z4) 适用。

记 $C_\psi=\prod_i\int\psi_i$。筛前主项为 $C_\psi JDP\varphi(q)^2/q^3$，指定上述四个除数的主项与它的比值为
\[
 \frac1{t_1t_2t_3}\prod_{p\mid e}\frac{(1-1/p)^2}{p}.
\]
因此若 $p$ 对 $j,d,\ell$ 中的 $r_p$ 个变量设禁类，并按 $\epsilon_p\in\{0,1\}$ 表示是否另禁止 $p\mid k$，则
\[
 1-\delta_p=(1-1/p)^{r_p}
       -\epsilon_p(1-1/p)^2/p
 =1-(r_p+\epsilon_p)/p+O(p^{-2}).
\]
最小可能值不少于 $4/27$，因为 $p\ge3$。例如同时有四个禁类时，局部幸存因子为 $(1-1/p)^2(1-2/p)$。第 4 节给出乘积 $L^{-1-3\beta+o(1)}$。筛展开的余项合计至多
\[
 \ll (JDP/q) N^{-.0008+8\rho+o(1)}.
\]
回乘 $L$ 以控制 $\Lambda$，再用 $\sum_{q\sim Q}1/q\ll1$，得到 (Z1) 的这部分。

## 6　当 $N^{.51}<q\le N^{.6}$ 时改固定 $k$

此时 $k<N^{.49}$。令 $g=(k,N)$，只需 $g\le N^{.00004}$。否则按 $g\mid N,\ g\mid N-n$ 计 $n$ 的数目，再乘 $N^{o(1)}$ 的分解数，总量至多 $N^{1-.00004+o(1)}$。固定满足 $U(k)$ 的平方自由 $k$。由 $\ell\nmid N$ 知 $g\mid jd$，选 $g=g_0g_1$，$g_0\mid j,\ g_1\mid d$，对至多 $\tau(g)$ 种分配全取上界。写
\[
 m=k/g,\qquad j=g_0 j',\qquad d=g_1d'.
\]
$q$ 是唯一确定的整数，放弃它的长度等限制。余下的同余为
\[
 j'd'\ell\equiv N/g\pmod m,\qquad (N/g,m)=1 .
\]
$U(j),U(d)$ 分别推出 $U(j'),U(d')$。对 $j',d',\ell$ 用第 4 节的三个禁类，排除 $p\mid Nm$。在每项除以相应 $t_i$ 后，$V\ge N^{.9999-.00004-24\rho}>N^{.9998}$，仍满足 (Z4)。此处筛前主项为
$C_\psi (JDP/g)\varphi(m)^2/m^3\ll JDP/k$，
局部幸存因子为 $(1-1/p)^{r_p}$，乘积 $\ll L^{-1-2\beta+o(1)}$，余项相对于 $JDP/k$ 仍有幂省。故乘回 $L$ 后，每个 $k$ 连同所有分配的贡献
\[
 \ll \frac{JDP}{k}\tau((k,N))L^{-2\beta+o(1)}.
\]

最后
\[
 \sum_{\substack{k\sim K_1,\ U(k)\\(k,N)\le N^{.00004}}}
       \frac{\tau((k,N))}{k}
 \ll L^{-\beta+o(1)}.
\]
确实，展开 $\tau((k,N))$，每个 $b\mid N,\ b\le N^{.00004}$ 下 $k=bv$，$U(k)$ 推出 $U(v)$。在 $v\sim K_1/b$ 上用第 4 节的单变量上界筛，逐模余项至多 $Y^8 N^{o(1)}$，远小于 $K_1/b\gg N^{.3998}$。于是每个 $b$ 的调和成本至多 $b^{-1}L^{-\beta+o(1)}$，再用 $\sum_{b\mid N}1/b\ll\log L$ 即证。该界也吸收带固定幂节省的误差，合并得到 (Z1)。

**界的含义。** 三重 Poisson 在这里处理无权单位乘积的实际整数计数，消去的是这个计数问题的非主特征误差。它没有给原来带 $\mu(d)\mu(qk)$ 符号的平衡和提供任意对数幂，也不涵盖 $j=1$ 的主平衡块。
