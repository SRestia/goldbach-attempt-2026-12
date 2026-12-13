# 第二轮补充定理：大于 1 的整数系数与两个素数

仍按任务书给定 GRH。用同目录《round2_products_zh.md》第 7 节的加权筛下界、乘积主项以及四因子交换上界。下文把两个未决的乘积估计换为**一个素数相关的二阶矩条件**，再独立证明它的均方版本。用来证明二阶矩的定理允许两个截点逐个中心、逐个系数变化。

## 1. 只统计 \(p+m q=N\)，其中 \(m>1\)

记 \(X=2^k,\ X/2<N\le X,\ 2\mid N,\ L=\log N\)，令 \(z=X^{1/10},\ y=X^{23/100}\)。写
\[
 \mathfrak S(N)=2\prod_{\ell>2\ {\rm prime}}(1-(\ell-1)^{-2})
 \prod_{\ell\mid N,\ \ell>2\ {\rm prime}}\frac{\ell-1}{\ell-2}.
\]
对奇素数 \(p\) 取 \(\vartheta(p)=\log p\)，其余整数处取零。定义
\[
 \sigma_m(N)=
 \begin{cases}
 0,&(m,N)>1,\\
 \mathfrak S(N)\displaystyle\prod_{\ell\mid m,\ \ell\ {\rm prime}}
               \dfrac{\ell-1}{\ell-2},&(m,N)=1.
 \end{cases}
\]
第二种情形的 \(m\) 必为奇数。对任意实区间 \(I\subset[y,\infty)\)，记
\[
 C_{m,I}(N)=\sum_{q\in I,\ q\ {\rm prime}}\vartheta(N-mq),\qquad
 E_{m,I}(N)=C_{m,I}(N)-
   \sigma_m(N)\int_{I\cap[y,N/m]}\frac{dt}{\log t}.
\]
空集积分为零。下面的主要充分条件只在 \(m\) 为一个或两个不同的素数之积时用到。各素因子均至少为 \(z\)。置
\[
 c_m=\left(1-\frac{\#\{\ell\mid m:\ell\ {\rm prime},\ \ell<y\}}2\right)_+,
 \quad h_m=\max(y,P^+(m)+1/2),\quad u_m=\min(1,m/\sqrt X),
\]
其中 \(P^+(m)\) 为最大素因子。只取 \(c_m>0,\ m h_m\le N\) 的 \(m\)，这个集合记为 \(\mathcal M_N\)，取 \(I_m=[h_m,\infty)\)，记 \(E_m=E_{m,I_m}(N)\)。每个这样的 \(m\) 都满足 \(m\le N^{2/3}\)。

设
\[
 A_N=\sum_{\mathcal M_N}\frac{c_m}{u_m},\qquad
 \tag{J}
 J(N)=\frac{L^2 A_N}{\mathfrak S(N)^2 N^2}
             \sum_{\mathcal M_N} c_m u_m |E_m|^2.
\]
**逐点条件为 \(J(N)\le 0.16\)**，要求对充分大的每个偶数成立。

### 1.1 为什么充分

每个有正权的二因子或三因子乘积，均有唯一最大的素因子 \(q\)，且 \(q\ge y\)。删去这个因子得到 \(m\)。反向加入 \(q\ge h_m\) 时不会和已有的素因子重复。因此逐个整数精确地有
\[
 T_2^w(N)+T_3^w(N)=\sum_{m\in\mathcal M_N}c_m C_{m,I_m}(N).
\]
这个公式没有用到任何 \(m=1\) 的项。把 \(C\) 换为主项得到
\[
 \tag{26}
 \sum_{\mathcal M_N}c_m \sigma_m(N)\int_{h_m}^{N/m}\frac{dt}{\log t}
  =(C_2^w+C_3^w+o(1))\mathfrak S(N) N/L.
\]
事实上互素时 \(\sigma_m/\mathfrak S=1+O(1/z)\)，非互素的 \(m\) 所失去的整数质量至多
\(O(X\log X\sum_{\ell\mid N,\ell\ge z,\ \ell\ {\rm prime}}1/\ell)=O(X\log X/z)\)。
对固定 \(m\) 把积分换成素数计数的误差为 \(O(\sqrt{X/m}\log^5 X)\)，由《round2_proof_zh.md》(6) 及部分求和可得。对 \(m\le X^{2/3}\) 求和得 \(O(X^{5/6}\log^5 X)\)。然后就是上一文件第 7.2 节两类无权乘积的主项。端点 \(m q=N\) 即使被计入，也只多 \(O(\tau(N))\)。

由 Cauchy，
\[
 \left|\sum_{\mathcal M_N}c_m E_m\right|
 \le\sqrt{J(N)}\,\mathfrak S(N)N/L .
\]
这一步对每个系数内部**已经同时含 \(p,q\)** 的相关误差取平方，其中主项的交叉项仍保留。它没有把两个素数端各自的能量作为输入。写 \(G(N)\) 为有序表示数。结合加权筛的逐点结果，有
\[
 \tag{27}
 \frac{G(N)L^2}{\mathfrak S(N) N}\ \ge\
 C_0^w-\frac{2}{0.499} C_4^w-C_2^w-C_3^w-\sqrt{J(N)}-o(1).
\]
前四项之和严格大于
\(3.028662-(2/0.499)0.039205-1.702793-0.715316>0.4534\)。
故条件给出 \(G(N)\ge 0.05\,\mathfrak S(N) N/L^2\)。此处的 \(0.05\) 比直接采用两个乘积上界时的 \(0.06\) 略小。对任意 \(N\)，式 (27) 中的误差 \(o(1)\) 与 \(J(N)\) 的大小无关。

### 1.2 这个条件额外预言什么

按素数定理，取不同的两个素因子都在 \([0.4X^{1/3},0.5X^{1/3}]\) 可得
\[
 X^{2/3}/L^2\ll A_N\ll X^{2/3}+\sqrt X\log X\ll X^{2/3}.
\]
因而对于 \(X^{1/10}\le m\le X^{1/6-\delta}\) 的每个素数 \(m\nmid N\)，若条件成立，单项控制即给出
\[
 |E_m|\ll \mathfrak S(N) X^{11/12}/\sqrt m .
\]
相对于主项的误差为 \(O(L X^{-\delta/2})\)，在此 \(h_m=y\)。也就是说这个条件同时要求这一整段素数系数的二素数相关各自符合渐近式。只知道 \(G(N)\ge1\) 没有提供这些估计。本观察不构成形式逻辑上的不可推导性证明。下面给出的部分定理不使用 \(G\)。

## 2. 极大均方定理

**定理。** 设 \(1\le M\le X/y,\ Y=X/M\)。则
\[
 \tag{28}
 \sum_{\substack{X/2<N\le X\\2\mid N}}
 \sum_{M\le m<2M}
 \sup_{I\subset[y,Y]}|E_{m,I}(N)|^2
 \ll_\epsilon X^{1+\epsilon}Y(M+\sqrt X).
\]
上确界取遍单个实区间，两个端点可随 \(N,m\) 变化。若 \(Y=y\)，单点的情形直接由 \(O(\log X)\) 处理。下文可设 \(Y>y\)。

乘上 \(\min(1,2M/\sqrt X)\)，由 \(M Y=X\)，每个二倍区间的右端至多 \(O_\epsilon(X^{2+\epsilon})\)。按 \(M\) 求和可得
\[
 \tag{29}
 \sum_{X/2<N\le X,\ 2\mid N} J(N)\ll_\epsilon X^{2/3+\epsilon}.
\]
因此除 \(O_{B,\epsilon}(X^{2/3+\epsilon})\) 个中心外，\(J(N)\le L^{-B}\)，这里 \(B>0\) 可任取固定值。这个结论比只要求 \(0.16\) 强，但仍留下可能的例外。它控制的是一整族相关值的平方误差，不必先相信误差按 \(m\) 相互抵消。

### 2.1 角色短区间变差

以下用 \(e(t)=\exp(2\pi it)\)，\(r\ll\sqrt X\)，\(\chi\bmod r\)，\(\delta_\chi\) 表示主特征指示。对于任意不相交实区间族 \(\mathcal I\) 在 \([1,H]\) 内，\(H\le X\)，有
\[
 \tag{30}
 \sum_{I\in\mathcal I}\left|
 \sum_{n\in I}\vartheta(n)\chi(n)-\delta_\chi |I|
 \right|^2 \ll_\epsilon H X^\epsilon .
\]
由《round2_proof_zh.md》第 3.2 节 (8) 的论证，对
\(a_\chi(n)=\Lambda(n)\chi(n)-\delta_\chi\)
用同一 Mellin 平方积分。其狄利克雷级数
\(-L'/L(s,\chi)-\delta_\chi\zeta(s)\)
极点抵消，在 \(\Re s\ge1/2+\eta\) 有任意小次幂界，见《round2_products_zh.md》第 5 节。移去所有高次幂及 2 的总变差为 \(O(\sqrt H\log^2(2H))\)，其平方足够。剩余整数计数换成长度时，含整数的区间最多 \(H\) 个，每个误差至多 2。不含整数的区间长度至多 1，长度平方和至多 \(H\)。这就证明了 (30)。对每个区间再乘一致有界且全变差有界的函数，逐段分部求和，选取达到上确界或任意逼近上确界的子区间，仍有同样估计。特别可在 \([y,Y]\) 乘 \(1/\log t\) 或 \(t/(Y\log t)\)。实区间端点可以开或闭，始终要求所用区间互不相交。

### 2.2 同一有理逼近下的采样

置
\[
 P(\alpha)=\sum_{p\le X}\vartheta(p)e(p\alpha),\quad
 Q_I(t)=\sum_{q\in I,\ q\ {\rm prime}} e(qt).
\]
取 \(\alpha=a/r+\beta,\ (a,r)=1,\ T=1+X|\beta|,\ rT\ll\sqrt X\)，令 \(c_r\) 为 Ramanujan 和，并定义
\[
 P_0=\frac{\mu(r)}{\phi(r)}\int_0^X e(t\beta)dt,\qquad
 Q_{m,I,0}=\frac{c_r(m)}{\phi(r)}
          \int_I e(mt\beta)\frac{dt}{\log t}.
\]
对任意不相交区间族 \(\mathcal I\subset[y,Y]\)，有
\[
 \tag{31}
 \sum_{m\sim M}\sum_{I\in\mathcal I}
 |Q_I(m\alpha)-Q_{m,I,0}|^2
 \ll_\epsilon X^\epsilon Y(M+rT),
\]
其中 \(m\sim M\) 表示 \(M\le m<2M\)。

对 \(s\bmod r\) 引入复测度
\[
 d\nu_s(t)=\sum_{q\ {\rm prime},\ y\le q\le Y} e(sq/r)\,d\delta_q(t)
      -\frac{c_r(s)}{\phi(r)}1_{[y,Y]}(t)\frac{dt}{\log t}.
\]
这里 \(\delta_q\) 是单位点质量。对同一不相交区间族，先在剩余类上用加法 Parseval，再在单位类上用乘法特征 Parseval 和 (30)，得
\[
 \sum_{s\bmod r}\sum_{I\in\mathcal I}|\nu_s(I)|^2
 \ll_\epsilon r Y X^\epsilon.
\]
具体地，单位类 \(b\) 上的误差为素数计数减 \(1/\phi(r)\) 倍的积分。对所有单位类的平方和为 \(1/\phi(r)\) 倍的全部角色误差平方和。加法 Parseval 再乘 \(r\)。非单位素数只可能整除 \(r\)，总个数为 \(O(\log(2r))\)。给测度再乘 \(t/Y\) 时证明相同。

令 \(F_{s,I}(v)=\int_I e(vt/Y)d\nu_s(t)\)。有
\[
 \tag{32}
 \sum_{s,I}\int_{-3T}^{3T}
 (|F_{s,I}(v)|^2+|F'_{s,I}(v)|^2)\,dv
 \ll_\epsilon r Y T X^\epsilon .
\]
确实，取 \(H=Y/(20T)\)，把测度限制到 \(I\) 再与长 \(H\) 的区间卷积。其乘子的模在 \(|v|\le3T\) 上下界为常数倍的 \(H\)。按 Plancherel，左端函数值部分不超过常数倍的
\[
 \frac{Y}{H^2}\int_{\mathbb R}
 \sum_{s,I}|\nu_s(I\cap(t,t+H])|^2dt.
\]
写 \(t=t_0+jH,\ 0\le t_0<H\)，固定 \(t_0\) 时所有 \(I,j\) 给出不相交区间，故此式为 \(O_\epsilon(rY^2 X^\epsilon/H)\)。导数只需多乘 \(2\pi it/Y\)。这里也覆盖 \(H<1\)。

实际的样本为 \(s=ma\bmod r,\ v=Ym\beta\)，频率 \(v\) **不取模**。固定 \(s\)，每个长 1 的区间内样本数为 \(O(1+M/(rT))\)。当 \(T<2\) 用同余类总数，当 \(T\ge2\) 用相邻间距 \(Yr|\beta|\)。因为 \(|v|\le2T\)，在每个单位区间使用
\(\sup |F|^2\ll\int (|F|^2+|F'|^2)\)，代入 (32) 即得 (31)。

### 2.3 在单位圆分离两个误差

令 \(U=\sqrt X/3\)，取两两不交的内弧
\[
 \mathcal A=\bigcup_{r\le U,\ (a,r)=1}
  \left\{\alpha:\ |\alpha-a/r|\le U/(rX)\right\}.
\]
在补集用分母至多 \(\lfloor\sqrt X\rfloor\) 的 Dirichlet 逼近，则
\(rT\asymp\sqrt X\)。在内弧用该弧的中心，\(rT\ll\sqrt X\)。下面将证明对任何不相交区间族，
\[
 \tag{33}
 \int_0^1\sum_{m\sim M,I}
 \left|P(\alpha)Q_I(m\alpha)-1_{\mathcal A}P_0 Q_{m,I,0}\right|^2d\alpha
 \ll_\epsilon X^{1+\epsilon}Y(M+\sqrt X).
\]
首先用 (31) 乘 \(|P|^2\) 积分，\(\int|P|^2\ll X\log^2 X\)，得到所需的 \(P(Q-Q_0)\) 部分。

用 \(|c_r(m)|\le(r,m)\) 和
\(\sum_{m\sim M}(r,m)^2\le\sum_{d\mid r}d^2\lfloor2M/d\rfloor\ll_\epsilon M r X^\epsilon\)。
每个积分 \(\int_I e(mt\beta)dt/\log t\) 的绝对值为 \(O(Y/T)\)，跟 \(I\) 的长度上界相乘后对 \(I\) 求和，故
\[
 \tag{34}
 \sum_{m\sim M,I}|Q_{m,I,0}|^2
  \ll_\epsilon X^\epsilon\frac{M Y^2}{rT}.
\]
在弧外由 \(rT\gg\sqrt X\)，右端至多 \(O_\epsilon(X^\epsilon Y\sqrt X)\)。再乘 \(|P|^2\) 积分即得弧外部分。

在内弧，对固定 \(r,\beta\)，
\[
 \sum_{a\bmod r}^{*}|P(a/r+\beta)-P_0|^2
   \ll_\epsilon r X^{1+\epsilon} T .
\]
证明同 (30) 后的两次正交，先分成 \(O(T)\) 个长度至多 \(X/T\) 的区间，在每个区间乘 \(e(t\beta)\) 仍有一致有界变差。对区间之和用 Cauchy 付出 \(O(T)\)。非单位素数以及积分在 \([0,1]\) 的部分可直接计入误差。式 (34) 与分子 \(a\) 无关，因为 \((a,r)=1\)。于是内弧的 \((P-P_0)Q_0\) 平方积分不超过
\[
 \ll_\epsilon X^\epsilon\sum_{r\le U}
       X M Y^2\frac{U}{rX}
 \ll_\epsilon X^\epsilon M Y^2\sqrt X .
\]
上式和下文均允许重新选择任意小的 \(\epsilon\) 吸收对数。这完成了 (33)。

### 2.4 区间极大及主项还原

对 (33) 先用 Bessel 不等式取所有整数频率 \(N\) 的系数。要允许 \(I\) 随 \(m,N\) 变化，在 \([y,Y]\) 按二等分组成树，直到最小长度小于 1。每层用一次 (33)。任意区间可拆为每层至多两个完整节点以及至多两个最细格的部分区间。完整节点用 Cauchy 后共损失 \(O(\log^2(2X))\)。对剩余小区间，在**卷积系数**中最多一个素数 \(q\)，贡献 \(O(\log X)\)。在**内弧主项的系数**中也可以直接处理小段，下文给出对所有单一区间一致的主项误差，无需把这一误差加到每个树节点。等价地，先只处理最细格组成的区间的系数差，再在原始的 \(E_{m,I}\) 上补端点，端点最多造成 \(O_\epsilon(X^\epsilon)\) 误差，因为 \(\mathfrak S(N),\sigma_m(N)\ll_\epsilon X^\epsilon\)。

互素时，内弧主项的系数是
\[
 \sum_{r\le U}\frac{\mu(r)c_r(m)c_r(N)}{\phi(r)^2}
 \int_{|\beta|\le U/(rX)}
 \left(\int_0^X e(t\beta)dt\right)
 \left(\int_I e(mv\beta)\frac{dv}{\log v}\right)e(-N\beta)d\beta.
\]
同一 \(r\) 的各个弧宽相同，故可先求和 \(a\) 得到 \(c_r(N)\)。两个积分因子分别为 \(O(X/T)\)、\(O(Y/T)\)。延拓至整条实线，每个 \(r\) 的积分误差为 \(O(Yr/U)\)。傅里叶反演后全线积分等于 \(\int_{I\cap [y,N/m]}dt/\log t\)，因为 \(0<N\le X\)。利用 \((m,N)=1\) 和
\[
 |c_r(m)c_r(N)|\le(r,mN),\quad
 \sum_{r\le U}\frac{r(r,mN)}{\phi(r)^2}\ll_\epsilon X^\epsilon,\quad
 \sum_{r>U}\frac{(r,mN)}{\phi(r)^2}\ll_\epsilon X^\epsilon/U
\]
可把积分延拓和级数截断的合计误差控制在 \(O_\epsilon(Y X^\epsilon/U)\)。后两式由 \((r,mN)=\sum_{d\mid(r,mN)}\phi(d)\) 直接求和。全级数的局部因子为 \(1-c_\ell(m)c_\ell(N)/(\ell-1)^2\)，相乘得到 \(\sigma_m(N)\)。

当 \((m,N)>1\) 时，若有贡献，则 \(N-mq\) 为被 \((m,N)\) 整除的素数，只能等于 \((m,N)\)，至多一个 \(q\)。此时直接使用 \(O(\log X)\) 即可，无需延拓主项。以上由主项及端点带来的平方误差总计
\(O_\epsilon(X^{1+\epsilon}M(1+Y^2/U^2))\)，被 (28) 的右边吸收。证毕。

## 3. 完整步长的对照

用全体 \(z\le m\le X/y\) 而不限制素因子，并把截点一律改为 \(y\)。定义
\[
 D(N)=\frac{L^2}{N^2}\sum_{z\le m\le X/y}m|E_{m,[y,\infty)}(N)|^2 .
\]
这个未作局部归一化的对照条件 \(D(N)\le0.16\) 也足够。标出一个大素因子，允许标出任何一个，令 \(\lambda_m\) 在下列三类上分别等于 \(1/2,1/3,1/4\)。
* \(m\) 为素数，且不小于 \(z\)。
* \(m\) 为两个不同的大素数之积，各不小于 \(y\)。
* \(m\) 为一个在 \([z,y)\) 的素数和一个不小于 \(y\) 的素数之积。

其他情况令 \(\lambda_m=0\)。这样每个无平方乘积的所有标法权重和恰为所需的权。未排除 \(q\mid m\) 时只会多算，所多算的整数质量 \(O(X/y)\)。同 (26) 可得主项，素数定理误差按 \(m\le X/y\) 累加为 \(O(X(\log X)^5/\sqrt y)\)。由素数倒数和，
\[
 \sum_m\lambda_m^2/m
 \le \tfrac14\log 10+\tfrac1{18}(\log 10)^2+o(1)<0.9.
\]
若 \(D\le0.16\)，总误差不超过 \(\sqrt{0.9\cdot0.16}N/L<0.38N/L\)，且 \(\mathfrak S(N)\ge1\)，故同 (27) 可得 \(0.06\) 的下界。由 (28) 逐段乘 \(2M\)，有
\(\sum_N D(N)\ll_\epsilon X^{0.77+\epsilon}\)。这一对照条件在可计算的小范围内很差，详见计算说明。不能用 (29) 或这个对照均值替代对每个充分大中心的证明。

## 4. 真整数分解和影子的界限

(27) 使用了对**每个整数**的无权素因子分解，特别是对 \(n\) 按最大素因子唯一分组，以及把筛余中仅含一个素因子的数还原为全体真素数。完全积性扭曲保持的是另一套带权等式。若仍用整数 \(n\) 的普通粗糙性和普通筛权，却仅允许一个删减后的素数集合充当因子，那么已删掉的素数本身以及含这些因子的整数就可能未被计入。若把普通整数也一起乘上扭曲权，则筛余下界及乘积主项必须重证。带符号的合数改动会使舍掉负项、用正权表示各类并回推出配对的逐项比较失去依据。

因此，单独针对两个真素数的 \(J\) 并不保证会随一个完全外加的合数权变化。这里没有把它宣称成能单独排除所有改权模型的性质。正面内容是对真实算术对象的下界 (27) 和不假设配对存在的定理 (28)。在没有去掉例外前，不主张达到了原任务书的终局要求。
