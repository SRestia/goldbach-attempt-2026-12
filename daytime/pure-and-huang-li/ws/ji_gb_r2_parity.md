# 第二轮推导　偶数中心的刘维尔符号分拆

这里采用任务书允许的 Dirichlet L 函数 GRH 作为假设，包括黎曼 ζ 函数对应的情形。以下是独立推导，没有查阅外部文献。本文不主张结果在文献中首次出现。

## 命题

令 $\lambda(n)=(-1)^{\Omega(n)}$，$\Omega$ 计重数，$\lambda(1)=1$。对每个固定的 $\varepsilon>0$，对所有充分大的偶数 $N$ 及任意 $s,t\in\{1,-1\}$，有

\[
 \#\{1\le a<N:\lambda(a)=s,\ \lambda(N-a)=t\}
 \gg_\varepsilon N/(\log N)^{2+\varepsilon}.
\]

常数与 $N$ 的因子分解无关。计有序分拆，端点允许为偶数、合数，也没有施加互素条件。命题没有给出双素数的下界。

## 1. 假设某一种反射符号几乎占满

固定 $\sigma=\pm1$，记
\[
 E=1+\#\{1\le x<N:\lambda(N-x)\ne\sigma\lambda(x)\}.
\]
只要 $v\mid N$，把 $x$ 换成 $(N/v)y$ 就可见，在 $1\le y<v$ 中，反射 $y\mapsto v-y$ 的同一符号关系至多有 $E$ 个例外。这里用了完全积性。

任取 $2m\mid N$，以 $1,\ldots,m$ 为代表元，设 $f_m$ 是 $\lambda$ 在这些点上的取值的 $m$ 周期延拓。复合 $m$ 与 $2m$ 两个反射给出
\[
 \lambda(m+x)=\lambda(x)\quad(1\le x<m)
\]
至多有 $2E$ 个例外。因而在 $1\le y\le2m$ 中
\[
 f_m(y)=\lambda(y),\qquad f_m(-y)=\sigma\lambda(y)
\]
总共只有 $O(E)$ 个例外。后式还用到模 $m$ 的反射关系。端点由 $E$ 中的 1 吸收。

## 2. 固定小乘数的传递

对任意固定正整数 $j$，不要求 $(j,m)=1$，有
\[
 \#\{x\bmod m:f_m(jx)\ne\lambda(j)f_m(x)\}\ll_j E. \tag{1}
\]
按 $j$ 归纳。$j=1,2$ 已由定义和上节得到。复合数由两个更小因子依次作用即可，因为乘以固定整数 $b$ 的每个纤维至多有 $b$ 个元素。

对奇素数 $p$，在周长为 $m$ 的圆上看 $0,x,\ldots,((p-1)/2)x$，存在 $1\le j\le(p-1)/2$ 使
\[
 jx\equiv\pm r\bmod m,\qquad 0\le r\le2m/(p+1).
\]
$r=0$ 的例外共 $O_p(1)$ 个。对其余点有 $pr\le2m$，所以除去 $O_p(E)$ 个点，
$f_m(pjx)=\lambda(p) f_m(jx)$。确实，对每种固定的 $j$ 和符号，只需检查 $r,pr$ 在上节的例外，以及从 $r$ 回到 $x$ 的至多 $j$ 重原像。再把 (1) 对较小的 $j$ 用在 $x$ 与 $px$ 上，约去 $\lambda(j)$ 即可。

## 3. 处理模数含有小素因子的情形

给定 $\eta>0$ 与固定整数 $k>2+\eta$，令
\[
 Y=(\log N)^{2+\eta}.
\]
取前 $k$ 个素数组成集合 $S$，最大者记为 $B$。从 $m=N/2,d=1$ 开始，只要 $d<Y$ 且某个 $p\in S$ 整除 $m$，就把 $m$ 除以 $p$，把 $d$ 乘以 $p$。最后
\[
 2dm=N,\qquad d\le BY.
\]
若 $d<Y$ 则 $S$ 全是模 $m$ 的单位。

在整段 $1\le n\le N$，最终的 $f=f_m$ 满足
\[
 \mathcal B=\{n:f(n)\ne\lambda(n)\},\qquad |\mathcal B|\ll_k dE. \tag{2}
\]
证明时，每一步从当前模数 $l$ 降至 $l/p$，由 (1) 得 $f_l(x)=\lambda(p)f_l(px)$ 除去 $O_k(E)$ 个点。右边有周期 $l/p$，比较 $x$ 与它在 $1,\ldots,l/p$ 内的代表元，得 $f_l$ 与 $f_{l/p}$ 在整个 $l$ 周期内至多相差 $O_k(E)$ 个点。在全段上乘以 $N/l$，再沿几何增长的 $N/l$ 求和即可。重要的是每个尺度的 (1) 都从原来的反射关系重新得到，误差不用连乘。

## 4. GRH 给出短素数平均的谱间隙

设 $w_p=(1-p/Y)\log p$，仅取 $p\le Y,\ p\nmid m$。令 $W=\sum w_p$。则
\[
 W=(1/2+o(1))Y,\qquad
 \max_{\substack{\chi\bmod m\\ \chi\ne\chi_0}}
 \left|\sum w_p\chi(p)\right|=o(Y). \tag{3}
\]

为说明所用的 GRH 推论，取固定 $\delta>0$ 满足 $(2+\eta)(1/2-\delta)>1$。对非主特征，在 $\Re s\ge1/2+\delta$ 到 $\Re s=2$ 的带内，GRH 给出
$|L'/L(s,\chi)|\ll_\delta \log(2m(2+|\Im s|))$。
细节如下。以 $2+i\tau$ 为圆心，半径 $3/2-\delta/2$ 的圆盘无零，且部分求和与周期特征和界 $m$ 给出 $|L(s,\chi)|\ll_\delta m(2+|\tau|)$。在圆心用欧拉乘积选取有界的对数分支。实部上界及圆盘上的 Borel–Carathéodory 不等式在稍小圆盘内控制整个对数，再用 Cauchy 导数估计。对 ζ 函数同样处理 $(s-1)\zeta(s)$，另计 $s=1$ 的极点。

将 $-L'/L$ 乘以 $Y^s/(s(s+1))$ 沿 $\Re s=2$ 积分。逐项积分的权重为 $(1-n/Y)_+$。移到 $\Re s=1/2+\delta$ 后误差为 $O_\delta(Y^{1/2+\delta}\log(2m))=o(Y)$。ζ 函数的极点贡献 $Y/2$。素数幂中指数至少为 2 的总贡献为 $O(\sqrt Y\log^2(2Y))$。从主项中去掉 $p\mid m$ 的代价至多 $\log m$。这证明了 (3)，包括非本原特征。

令 $D_p=\#\{x\bmod m:f(px)\ne -f(x)\}$。在整个 $\mathbb Z/m\mathbb Z$ 上取均匀内积。模 $m$ 的单位群以乘法作用为交换的酉算子，故能同时对角化，各共同特征值为群特征。由 (3)，加权平均算子在平凡特征上等于 1，在其余特征上的模均为 $o(1)$。由 $|f|=1$ 得
\[
 -1+2\frac{\sum w_p D_p}{mW}
 =\frac1W\sum w_p\langle f,f(p\,\cdot)\rangle
 \ge-o(1). \tag{4}
\]
这里不需要把 $x$ 限制在单位群内。

## 5. 从短区间把乘法关系送到整个周期

令 $u=\min(m,\lfloor N/Y\rfloor)$，故 $u\gg_k N/Y$。记 $U_p$ 为 $D_p$ 对应的坏点在 $1\le x\le u$ 中的个数。此处 $px\le N$，且 $f(x)=\lambda(x)$，故只有 $px\in\mathcal B$ 才会出错。有
\[
 \sum w_p U_p \le \sum_{n\in\mathcal B}A(n),\quad
 A(n)=\sum_{\substack{p\mid n\\p\le Y}}\log p .
\]
按素数展开并数倍数，
\[
 \sum_{n\le N}\exp(A(n)/\log Y)
 \le N\prod_{p\le Y}\left(1+\frac{p^{1/\log Y}-1}{p}\right)
 \ll N Y^{e-1}.
\]
此处用到调和和上界。对 $A(n)>20\log^2Y$ 的尾部，用 $z\ll e^{z/2}$ 取 $z=A(n)/\log Y$，可得尾部的 $A(n)$ 总和为 $O(NY^{-4})$。由 (2) 与 (3) 得
\[
 \frac{\sum w_p U_p}{uW}\ll_k \frac{d E\log^2Y}{N}+o(1). \tag{5}
\]
若 $u=m$，已经可以和 (4) 比较。

否则 $d<Y$，$S$ 中的固定素数均可逆。取
\[
 L=\lceil Y^{1/k}\log\log N\rceil,\qquad
 \mathcal Q=\{\prod_{p\in S}p^{j_p}:0\le j_p<L\},\quad M=L^k.
\]
$Q_{\max}=\max\mathcal Q=N^{o(1)}$。反复应用 (1)，每个 $q\in\mathcal Q$ 在一个周期内满足
$f(qx)=\lambda(q)f(x)$，例外至多 $O_k(LE)$ 个，因为每一步都是置换。

写 $\alpha=u/m$，记 $H(x)$ 为使 $qx$ 的代表元落在 $[1,u]$ 的 $q\in\mathcal Q$ 个数。其均值为 $M\alpha$，方差满足
\[
 \operatorname{Var}H\ll_k M\alpha+M^2 Q_{\max}/m.
\]
证明如下。对两个乘数 $q,r$，先在连续圆上均匀取点，把二者同时除以最大公因子得 $q',r'$。在给定 $q'$ 倍点的位置后，$r'$ 倍点等概率落在 $q'$ 个等间距点上，故联合命中概率与 $\alpha^2$ 的差至多 $\alpha/q'$。交换两者得上界 $\alpha/\max(q',r')$。离散化到 $m$ 等分点，因联合指示函数只有 $O(q+r)$ 个跳跃，增加 $O(Q_{\max}/m)$。对固定的 $q$，有 $\max(q',r')\ge 2^{\sum_p|j_p(q)-j_p(r)|/2}$，故对 $r$ 求和是有界的几何级数。

于是 $H(x)<M\alpha/2$ 的比例为 $o(1)$，因为 $M\alpha\to\infty$ 且 $Q_{\max}/(m\alpha^2)=o(1)$。若 $x$ 是 $D_p$ 中的坏点，则每个命中的 $q$ 要么使 $qx$ 成为 $U_p$ 中的坏点，要么在 $x$ 或 $px$ 上破坏 $q$ 的乘法关系。按 $q$ 计数得到
\[
 D_p/m\le o(1)+2(U_p+O_k(LE))/u.
\]
结合 (4) 和 (5) 得
\[
 E\gg_k \frac{N}{Y(\log^2Y+L)}.
\]
先取 $\eta$ 足够小，再取固定的 $k$ 足够大，使 $(2+\eta)(1+1/k)<2+\varepsilon$ 即可。

## 6. 区分奇奇和偶偶

$\sigma=-1$ 给出同号下界，$\sigma=1$ 给出异号下界。异号的两种顺序由交换端点等量。正正与负负的数量之差恰为 $\sum_{n<N}\lambda(n)$。GRH 下这个和对每个固定 $A$ 都是 $o(N/\log^A N)$。

为核对最后一步，使用 $\sum\lambda(n)n^{-s}=\zeta(2s)/\zeta(s)$。上节的圆盘对数估计也给出此商在 $3/4\le\Re s\le2$ 的某个固定多项式增长界；$s=1$ 处是零点。用光滑权代替 $1_{n<N}$，取过渡宽度 $N/\log^{A+2} N$。缩放至 $n/N$ 后，第 $j$ 阶导数为 $O_j(\log^{(A+2)j}N)$。Mellin 变换分部积分足够多次，移线到 $3/4$，加权和为 $O_A(N^{3/4}\log^{C_A}N)$，去权代价 $O(N/\log^{A+2} N+1)$。因此两种同号各自也有命题中的下界。

## 限制

本证明把反射关系传递到除数中心，必须用到 $x\mapsto (N/v)x$。若只在素数或粗糙整数上假设反射关系，这一步失效。因而不能将命题中的 $\lambda=-1$ 直接替换为“是素数”。

## 7. 加强　比较两个素数倍，去掉固定对数幂损失

上面第 1 至 6 节的结论还可加强为
\[
 \boxed{\#\{1\le a<N:\lambda(a)=s,\lambda(N-a)=t\}
 \gg_\varepsilon N/(\log N)^\varepsilon}
 \tag{6}
\]
对任意固定 $\varepsilon>0$ 及四种符号成立。下面保留前面较弱证明以便比较改动。本节独立使用前面第 1、2、4 节和第 5 节中的短区间命中方差计算，不依赖较弱下界。

写 $L=\log N$，$Y=L^4$，$P=\exp((\log L)^{1/3})$，$m_0=N/2$，$E$ 和 $\sigma$ 如第 1 节。$L^{o(1)}$ 对固定参数一致。令
\[
 E(d)=1+\#\{1\le x<N:d\mid x,\ \lambda(N-x)\ne\sigma\lambda(x)\}
 \quad(d\mid m_0).
\]

### 7.1 两个统一估计

第一，若 $m=m_0/d$，则第 1 节可把误差 $E$ 全部换为 $E(d)$。确实，缩放回去的两个反射错误均发生在 $d$ 的倍数上。第 2 节 (1) 对所有 $j\le P$ 可统一写成
\[
 \#\{x\bmod m:f_m(jx)\ne\lambda(j)f_m(x)\}
 \le L^{o(1)} E(d). \tag{7}
\]
为了核查一致性，记到乘数 $b$ 为止所需的最大常数为 $K(b)$，至少为 1。对合数 $b$ 取两个不超过 $b/2$ 的因子，原像重数至多 $b$。对奇素数 $b$ 用第 2 节的圆周法，枚举 $j\le(b-1)/2$、两个符号以及每个 $j$ 的至多 $j$ 个原像；再从 $bx$ 回到 $x$ 至多损失 $b$。故可取 $K(b)\le C b^4 K(\lceil b/2\rceil)$，从而 $K(P)\le\exp(O(\log^2(2P)))=L^{o(1)}$。

第二，对任意 $\mathcal D\subseteq[1,N]$ 有
\[
 \sum_{y\in\mathcal D}\sum_{\substack{p\le Y\\p\mid y}}\log p
 \ll |\mathcal D|(\log Y)^2+N Y^{-4}. \tag{8}
\]
这是第 5 节的指数矩估计，集合可依赖于 $N$ 及所有已选的乘数。

### 7.2 情形一　有足够多的小单位

固定 $k>4$。假设至少有 $k$ 个不超过 $P$ 的素数不整除 $m=m_0$，任取这些素数中的 $k$ 个。取
$K=\lceil Y^{1/k}\log\log N\rceil$，令 $\mathcal Q$ 为这些素数的幂指数均从 0 到 $K-1$ 的乘积集合，$M=K^k$。现在生成元随 $N$ 改变，但 $Q_{\max}\le P^{kK}=N^{o(1)}$，且
$\max(q',r')\ge 2^{\sum|j_p(q)-j_p(r)|/2}$ 的估计仍一致。由第 5 节的方差计算，若 $u=\lfloor m/Y\rfloor$，除 $o(m)$ 个 $x$ 外至少有 $Mu/(2m)$ 个 $q$ 使 $qx$ 的模 $m$ 代表元落在 $[1,u]$。写 $f=f_m$。每个 $q\in\mathcal Q$ 的例外集
\[
 \mathcal D_q=\{x\bmod m:f(qx)\ne\lambda(q)f(x)\}
\]
由 (7) 与乘法置换可知大小至多 $K L^{o(1)}E$。

用第 4 节的权重，在 $p,p'\le Y$、$p,p'\nmid m$ 中独立加权选取。若 $n$ 是 $qx$ 的代表元且 $1\le n\le u$，则
\[
 f(pqx)=\lambda(pn)=-\lambda(n)=\lambda(p'n)=f(p'qx)
\]
严格成立，因为 $pn,p'n\le m$。若 $f(px)\ne f(p'x)$，则对每个命中的 $q$ 都有 $px\in\mathcal D_q$ 或 $p'x\in\mathcal D_q$（模 $m$）。

关键是先对素数平均，再计坏点。固定 $q$，令 $\mathcal D'_q$ 为 $q\mathcal D_q$ 在 $1,\ldots,m$ 的代表元集合。对每个命中，$px\in\mathcal D_q$ 等价于 $pn\in\mathcal D'_q$，因为 $q$ 是单位且 $pn\le m$。因此这类命中的加权总数至多为
$\sum_{y\in\mathcal D'_q}\sum_{p\le Y,p\mid y}\log p$。式 (8) 同时处理 $p,p'$。除以每个好点的命中次数下界，再除以 $m$ 和 $W$，给出
\[
 \underset{p,p'}{\mathbb E}\frac{\#\{x:f(px)\ne f(p'x)\}}m
 \ll_k o(1)+K L^{o(1)} E/N. \tag{9}
\]
这里 $uW\asymp N$；没有逐个乘数付出 $Y$ 的代价。

另一方面，令 $T=\mathbb E_p[f(\,\cdot\,)\mapsto f(p\,\cdot\,)]$ 表示上述平均算子。式 (9) 左端恰为 $(1-\|Tf\|_2^2)/2$，内积取均匀概率。由 (3)，除平凡特征子空间外算子范数为 $o(1)$。平凡子空间是在各个最大公因数类上为常数的函数，$f$ 在此空间上的投影也为 $o(1)$。

最后一项可如下验证。第 6 节的 Mellin 论证把过渡宽度改为 $x^{1-\rho}$，其中固定 $\rho>0$ 取得充分小。因商只有固定阶的多项式增长，可得 $\sum_{n\le x}\lambda(n)\ll x^{1-\rho}$，必要时减小 $\rho$。再按 $j$ 的除数容斥，
\[
 \left|\sum_{\substack{n\le j\\(n,j)=1}}\lambda(n)\right|
 \ll j^{1-\rho}\tau(j).
\]
故投影范数平方至多
$m^{-1}\sum_{j\mid m}O(j^{2-2\rho}\tau(j)^2/\phi(j))=o(1)$。此处 $\phi(j)\ge j/\tau(j)$ 且 $\tau(j)\ll_\nu j^\nu$ 对任意固定 $\nu>0$ 成立。所以式 (9) 左端为 $1/2+o(1)$，得 $E\gg_k N L^{-4/k-o(1)}$。

### 7.3 情形二　小素数几乎全部整除模数

若不满足上一情形，区间 $[P/2,P]$ 中除至多 $k-1$ 个素数外都整除 $m_0$。由 GRH 下的素数计数估计，其中至少有 $\gg P/\log P$ 个可用素数。取
$r=\lceil\log Y/\log(P/2)\rceil$，无放回、等概率地依次选出 $r$ 个不同的可用素数，令 $d_j$ 为前 $j$ 个的积，$d_0=1$。则
\[
 Y\le d_r\le P^r=Y L^{o(1)}.
\]
对每个 $j\le r$，有
\[
 \mathbb E\,d_j E(d_j)\ \le\ L^{o(1)} E+O(NL^{-9}). \tag{10}
\]
证明时，对 $\omega(x)\le100\log L$ 的任一原始例外，前 $j$ 个所选素数全整除它的概率至多
$(C\log L\log P/P)^j$。乘以 $P^j$ 后，因 $r=O((\log L)^{2/3})$，结果是 $L^{o(1)}$。其余整数由 $\sum_{n\le N}2^{\omega(n)}\le\sum_{n\le N}\tau(n)\ll NL$ 可知数量 $O(N L^{1-100\log2})$，即使乘 $P^r$ 也足够小。$E(d_j)$ 里的常数 1 同样可以吸收。

按期望选取一条使所有 $d_j E(d_j)$ 之和不超过相应期望的链。逐步把周期 $m_0/d_j$ 缩为 $m_0/d_{j+1}$。与第 3 节相同，在原周期中两种周期延拓的不同点至多 $O(P L^{o(1)}E(d_j))$，多出的 $P$ 只用于更短代表元的重复次数。放回 $1,\ldots,N$ 再乘 $2d_j$。由 (10) 及 $r=L^{o(1)}$ 得最终周期 $m=m_0/d_r$ 满足
\[
 |\mathcal B|=\#\{n\le N:f_m(n)\ne\lambda(n)\}
 \le L^{o(1)} E+O(N L^{-8}).
\]
现在 $pm\le N$ 对每个 $p\le Y$ 成立。在 $x=1,\ldots,m$ 上若 $f_m(px)\ne-f_m(x)$，则 $px\in\mathcal B$。式 (8) 给出
\[
 \frac{\sum w_p D_p}{mW}
 \ll L^{o(1)} E/N+o(1),
\]
因为 $mW\gg N L^{-o(1)}$。与 (4) 比较得到 $E\ge N L^{-o(1)}$ 的量级。

最后对任意给定 $\varepsilon>0$，固定 $k>8/\varepsilon+4$。两个情形合并，对 $\sigma=1,-1$ 均有反射例外数 $\gg_\varepsilon N/L^\varepsilon$。再如第 6 节区分四类即可得到 (6)。

本节改进不消除第 6 节指出的支撑问题。素数倍的精确恒等式依赖于所有 $pn$ 处都能使用完全积性，不能只保留素数位置。
