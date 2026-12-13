# 由矩形均值和多条素数线性式控制任意短窗子集

下面采用任务书允许的 GRH。证明在每个长度略大于 \((\log N)^4\) 的窗口内，几乎所有偶数都有足够多的真素数配对。证明不假设任何中心已经有配对，也不使用前两份报告的结论。仍缺少窗口起点本身的保证。没有查阅外部文献。

## 1. 陈述

令 \(L=\log N\)，其中 \(N\) 遍历充分大偶数。令 \(J=J(N)\) 为正整数，满足
\[
             J/L^4\longrightarrow\infty,\qquad J\le L^8 .        \tag{1}
\]
对任意固定 \(0<\varepsilon<1/4\)，记
\[
 I=[\varepsilon N/8,\varepsilon N/4]\cap\mathbb Z,\quad
 Y=|I|,\qquad D=[-2J,2J]\cap\mathbb Z,\quad H=|D|=4J+1 .
\]
定义真素数对数权 \(P(n)=\mathbf1_{\mathbb P}(n)\log n\)，以及
\[
 C_2=\prod_{\ell>2}\big(1-(\ell-1)^{-2}\big),\qquad
 \mathfrak S(m)=
 \begin{cases}
 2C_2\prod_{\ell\mid m,\ \ell>2}(\ell-1)/(\ell-2),&2\mid m,\\
 0,&2\nmid m .
 \end{cases}
\]
所有以 \(\ell\) 为指标的乘积取素数。以下 \(\mathbb E\) 表示在指定有限集上均匀平均，多个下标表示独立抽取。

**定理。** 在 GRH 下，
\[
 \mathbb E_{h,k\in D}\left|
   \mathbb E_{x\in I} P(x+h)P(N-x+k)-\mathfrak S(N+h+k)
                      \right|=o(1).                               \tag{2}
\]
这里的 \(o(1)\) 对每条满足 (1) 的序列都成立。故除去 \(o(J)\) 个 \(j\) 外，\(1\le j\le J\) 的每个 \(M_j=N+2j\) 都有 \(\gg_\varepsilon N/L^2\) 个不同素数配对，其小端小于 \(\varepsilon N/2\)。例如可以取 \(J=\lceil L^{9/2}\rceil\) 或 \(J=\lceil L^4\log L\rceil\)。

确实，\(h+k=2j\) 在 \(D^2\) 中有 \(H-2j\ge H/2\) 种取法。若对某个这样的 \((h,k)\)，式 (2) 内的绝对值小于 \(C_2\)，则对应的加权和至少为 \(C_2Y\)。每个配对的权至多 \(\log^2(2N)\)，且小端 \(x+h\) 随 \(x\) 单射变化。故每个未获上述保证的 \(j\) 至少贡献 \(H/2\) 个偏差不小于 \(C_2\) 的位置，由 (2) 得所述例外数。

证明分成两步。先由 GRH 对任意两个移位子集的笛卡尔积控制平均误差。再用任意固定条数的线性式筛上界，证明素数权不能把矩形平均都很小的有界矩阵变成显著的相关。第二步中抽样的条数在 \(N\) 趋于无穷前固定。

## 2. GRH 下的均方输入

记 \(e(u)=\exp(2\pi i u)\)，\(\|u\|\) 为到最近整数的距离。用 \(\Lambda\) 表示素数幂处取 \(\log p\) 的冯·曼戈尔特函数。对任意固定 \(0<c<C\)，任意 \(q\le L^5\) 的狄利克雷特征 \(\chi\)，及任意整数 \(1\le u\le L^9\)，将证明
\[
 \sum_{cN\le y\le CN}
 \left|\sum_{y<n\le y+u}\chi(n)\Lambda(n)-\delta_\chi u\right|^2
 \ll_{c,C} N\big(uL^2+L^4\big).                                   \tag{3}
\]
起点 \(y\) 只取整数，\(\delta_\chi\) 为主特征指示量。误差对模数、特征和长度一致。下面直接说明显式公式的使用，尤其是短分块处的截断损失。

### 2.1 局部对数导数与零点数

对非主特征，\(A(v)=\sum_{n\le v}\chi(n)\) 是有界周期函数，令 \(a\) 为其周期均值，\(B(v)=\int_1^v(A(s)-a)\,ds\)，有 \(B(v)=O(q^2)\)。两次分部求和给出半平面 \(\Re s>-1\) 上的延拓
\[
 L(s,\chi)=a+s(s+1)\int_1^\infty B(v)v^{-s-2}\,dv .
\]
对主特征用 \(\zeta(s)\prod_{\ell\mid q}(1-\ell^{-s})\)，其中
\[
 \zeta(s)=\frac{s}{s-1}-\frac12-
 s(s+1)\int_1^\infty
         \left(\int_1^v(\{r\}-1/2)\,dr\right)v^{-s-2}\,dv .
\]
欧拉乘积在 \(\Re s>1\) 不为零。在直线 \(\Re s=1\) 上，应用 \(3+4\cos v+\cos(2v)\ge0\) 于欧拉乘积的对数，得
\(\zeta(\sigma)^3|L(\sigma+it,\chi)|^4|L(\sigma+2it,\chi^2)|\ge1\) 对 \(\sigma>1\) 成立。令 \(\sigma\downarrow1\)，排除中项在 \(1+it\) 为零而末项无极点的情况。剩下的实非主特征若 \(L(1,\chi)=0\)，则 \(\zeta(s)L(s,\chi)\) 在 \(\Re s>0\) 全纯。其级数系数 \(\sum_{d\mid n}\chi(d)\) 非负，平方数处至少为一。在 \(s=2\) 展开泰勒级数并取 \(s=1/2\)，由非负性交换求和，推出级数在 \(1/2\) 收敛，与平方项矛盾。因此下文实部为正的零点在 GRH 下全为 \(\rho=1/2+i\gamma\)。

以 \(2+it\) 为圆心对 \(f(s)=(s-1)L(s,\chi)\) 用 Jensen 公式。在半径 \(2.6\) 的圆上，以上延拓式给出 \(\log^+|f|\ll\log(q(2+|t|))\)，而圆心模有欧拉乘积给出的绝对正常数下界。半径 \(2.4\) 内的零点按重数共 \(O(\log(q(2+|t|)))\) 个。特别地，每个单位高度内的非平凡零点数也有此界。

在半径 \(2\) 内，\(f'/f\) 等于半径 \(2.4\) 内所有零点的 \(1/(s-\rho)\) 之和加 \(O(\log(q(2+|t|)))\)。为见此点，把内圆零点的线性因子全部从 \(f\) 中除去，所得函数 \(g\) 在外圆上每个被除因子的模至少为 \(0.2\)。由最大模原理和中心值下界，半径 \(2.4\) 内的对数 \(b=\log(g/g(2+it))\) 取中心为零的分支，满足 \(\Re b\le A\ll\log(q(2+|t|))\)，取 \(A>0\)。对 \(b/(2A-b)\) 用 Schwarz 引理，再用 Cauchy 导数估计即得。转回 \(L'/L\) 时另减 \(1/(s-1)\)。

### 2.2 差分显式公式

逐个特征取 \(U\in[N,N+1]\) 使 \(\pm U\) 与非平凡零点的纵坐标相距至少 \(c_0/L\)，其中 \(c_0>0\) 为足够小的绝对常数。这由单位高度零点数上界得到。令 \(b=1+1/L,\ \sigma_0=1/L\)。对实数 \(y\asymp N\)，截断竖线反演给出
\[
 \psi_\chi(y)=\sum_{n\le y}\chi(n)\Lambda(n)
 =\frac1{2\pi i}\int_{b-iU}^{b+iU}
        -\frac{L'}L(s,\chi)\frac{y^s}{s}\,ds+O(L^2).
\]
核的截断误差为 \(O(v^b\min(1,1/(U|\log v|)))\)，在 \(v=1\) 取 \(O(1)\)。这是把无限竖线核由留数算出后在尾部作分部积分得到的，\(|\log v|\le1/U\) 时直接合并正负高度并用 \(|\sin(t\log v)|\le|t\log v|\)。代入 \(v=y/n\)，在 \([y/2,2y]\) 内误差由 \(O(L)\sum_{n\asymp N}(1+|n-y|)^{-1}\) 控制，区间外由 \(O(y^b/U)\sum_n(\log n)n^{-b}\) 控制。

将积分移到 \(\sigma_0\)。两个水平边的对数导数为 \(O(L^2)\)，故贡献 \(O(L^2)\)。实部非正的零点到左边相距至少 \(1/L\)，非平凡零点亦如此。在左边的每个单位高度段上，
\[
 \int_{r}^{r+1}|(L'/L)(\sigma_0+it,\chi)|\,dt\ll L\log(2L)
 \qquad(|r|\le U).
\]
事实上，局部展开中出现的全部零点可由常数个稍作平移的圆覆盖，数目为 \(O(L)\)。每个倒数项的绝对积分为 \(O(\log(2L))\)。

先对左边积分作长度 \(u\) 的差分。核 \(((y+u)^s-y^s)/s\) 在该边上为 \(O(\min(u/N,1/|t|))\)。所以上述段积分之和为 \(O(L\log(2L)\log(2u))=O(L^2)\)。由留数定理，
\[
 \psi_\chi(y+u)-\psi_\chi(y)
 =\delta_\chi u-\sum_{|\gamma|<U}\frac{(y+u)^\rho-y^\rho}{\rho}
                  +O(L^2).                                      \tag{4}
\]
保留这个差分次序能使 (1) 中的 \(J/L^4\) 任意慢地趋于无穷。对未差分的竖线公式，直接以 \(O(L^2)\) 控制左边对数导数，误差为 \(O(L^3)\)。特别地，\(q=1\) 时由零点绝对和得到 \(\psi(y)=y+O(\sqrt N L^2)\)，从而 \(\sum_{n\le y}\Lambda(n)^2\ll NL\)。

### 2.3 均方

在任意固定比例区间上有
\[
 \int_{c'N}^{C'N}
      \left|\sum_\gamma a_\gamma z^{i\gamma}\right|^2\frac{dz}{z}
 \ll L\sum_\gamma |a_\gamma|^2
\]
对截断范围内任意部分的零点成立。令 \(v=\log(z/N)\)，取固定光滑紧支撑非负函数覆盖该积分区间。展开后两次分部积分给出核 \(O((1+|\gamma-\gamma'|)^{-2})\)，每行绝对和为 \(O(L)\)。由 \(2|ab|\le|a|^2+|b|^2\) 得结论。

在 (4) 中对 \(|\gamma|\le V=N/u\) 用差分的积分形式 \(\int_y^{y+u} z^{-1/2+i\gamma}\,dz\)。柯西不等式与上式给出按 \(dy\) 的平方积分为 \(O(u^2 V L^2)\)。对 \(W<|\gamma|\le\min(2W,U)\) 分别处理两端，上式给出 \(O(N^2L^2/W)\)。从 \(W=V\) 起逐次加倍，将各段二范数作几何级数求和，计入 \(O(NL^4)\) 的截断误差即得 (3) 的积分版。整数 \(u\) 下，左侧差分在各 \([y,y+1)\) 内恒定，外扩固定比例区间即可得到离散版。

## 3. 任意移位矩形上的平均

令
\[
 U_h(x)=P(x+h),\quad V_k(x)=P(N-x+k),\qquad
 A(h,k)=\mathbb E_x U_h(x)V_k(x),\qquad B(h,k)=\mathfrak S(N+h+k).
\]
先证明对任意复数系数 \(|a_h|,|b_k|\le1\) 一致有
\[
 \mathbb E_{h,k}a_h b_k(A(h,k)-B(h,k))=o(1).                     \tag{5}
\]

### 3.1 加性频率与模型

取固定比例区间 \(I_0=[\varepsilon N/16,2N]\)，覆盖所有 \(x+h\) 和 \(N-x+k\)。置
\[
 S(\theta)=\sum_{n\in I_0}\Lambda(n)e(n\theta),\quad
 K(\theta)=\sum_{n\in I_0}e(n\theta),\qquad Q=\lfloor\sqrt H\rfloor .
\]
对任意频率 \(\alpha\)，由抽屉原理取既约 \(a/q\)，使 \(q\le Q,\ |\beta|\le1/(qQ)\)，其中 \(\beta=\alpha-a/q\) 取圆周代表。设 \(v=\lfloor qQ/8\rfloor\)，则 \(v\asymp qQ,\ v\le H/8,\ |\beta|v\le1/8\)。在可逆类上将 \(e(an/q)\) 展开为 \(\sum_\chi c_\chi\chi(n)\)，有
\(\sum_\chi|c_\chi|^2=1,\ c_{\chi_0}=\mu(q)/\varphi(q)=:\kappa\)。
令 \(d_n=\mathbf1_{I_0}(n)(\Lambda(n)e(an/q)-\kappa)\)。由 (3) 和特征方向的柯西不等式，对 \(1\le u\le v\) 有
\[
 \sum_{y\in\mathbb Z}\left|\sum_{y<n\le y+u}d_n\right|^2
 \ll_\varepsilon qN(uL^2+L^4).
\]
只在完整的内部区间用 (3)。另有 \(O(H)\) 个跨端点的分块，每块 \(O(HL)\)。不与 \(q\) 互素且 \(\Lambda(n)\ne0\) 的项只能是整除 \(q\) 的素数的幂，至多 \(O(L^2)\) 个，每项影响至多 \(H\) 个起点。这些多项式对数误差都可吸收。

分部求和加入相位 \(e(\beta n)\) 后，长度 \(v\) 的和在 \(y\) 上的二范数至多为各前缀统一上界乘 \(1+2\pi|\beta|v\)。对起点平移用 Parseval，又因在 \(\|s\|\le1/H\) 上 \(|\sum_{m=1}^v e(ms)|\gg v\)，得到
\[
\begin{aligned}
 \int_{\|\theta-\alpha\|\le1/H}
        |S(\theta)-\kappa K(\theta-a/q)|^2\,d\theta
 &\ll_\varepsilon
   \frac1{v^2}\int_0^1\left|\sum_n d_n e((\beta+s)n)\right|^2
                     \left|\sum_{m=1}^v e(ms)\right|^2ds\\
 &\ll_\varepsilon N(L^2/\sqrt H+L^4/H).
\end{aligned}                                                     \tag{6}
\]

对固定整数 \(R\ge1\) 取周期模型
\[
 M_R(n)=\sum_{q\le R}\frac{\mu(q)}{\varphi(q)}
                   \sum_{a\bmod q,\ (a,q)=1}e(an/q).
\]
包括 \(q=1\)。设 \(D_R(\theta)=\sum_{n\in I_0}(P(n)-M_R(n))e(n\theta)\)。对任意长度 \(1/H\) 的小弧 \(\mathcal I\)，
\[
 \frac1N\int_{\mathcal I}|D_R(\theta)|^2d\theta
 \ll_\varepsilon L^2/\sqrt H+L^4/H+R^{-3/2}+o_R(1).                 \tag{7}
\]
这里是先固定 \(R\) 再取 \(N\to\infty\)。核对主项裁剪如下。

* 用 \(P\) 替代 \(\Lambda\) 的全圆平方积分误差为 \(O(\sqrt N L^3)\)，来自真素数幂。
* 若 \(\mathcal I\) 的中点到某个分母不超过 \(R\) 的既约分数距离至多 \(1/(2H)\)，则该小弧包含在其半径 \(1/H\) 的弧内，直接以该分数为 \(\alpha\) 用 (6)。更一般地，中点距离至多 \(2/H\) 时，也可取该分数为近似，直接令 \(\alpha\) 为中点。对固定 \(R\)，有 \(2/H\le1/(qQ)\) 且 \(|\beta|v\le1/4\)，(6) 仍成立。模型中其他分数项在此弧上一致为 \(O_R(1)\)。
* 若中点离全部这些分数都超过 \(2/H\)，取中点的抽屉近似。每个分母不超过 \(R\) 的几何和在小弧上为 \(O(H)\)，平方积分合计 \(O_R(H)\)。近似分数的分母若也不超过 \(R\)，它的主项可直接抵消。若大于 \(R\)，由 \(\varphi(q)\gg q^{3/4}\)，其全圆主项平方积分至多 \(O(NR^{-3/2})\)。所用欧拉函数下界由大素数处 \(1-1/\ell\ge\ell^{-1/4}\) 即得。

模型的傅里叶和写成 \(\sum \kappa K(\theta-a/q)\) 时用了可逆类在取负下不变。以上各项证明 (7)。

### 3.2 从小弧到矩形

对 \(P_a(\theta)=\sum_{h\in D}a_he(h\theta)\)，在圆周的 \(H\) 等分上有
\[
 \sum_{\mathcal I}\sup_\mathcal I |P_a|^2
 \le H\int|P_a|^2+2\int|P_a P_a'|\ll H^2 .
\]
对 \(x\) 平移用 Parseval，先把起点扩至全体整数（被移位的函数限制在 \(I_0\)），再用 (7)。由 \(Y\asymp_\varepsilon N\) 和 (1)，有
\[
 \limsup_{N\to\infty}\ \sup_{|a_h|\le1}
 \mathbb E_x\left|\mathbb E_h a_h\big(U_h(x)-M_R(x+h)\big)\right|^2
 \ll_\varepsilon R^{-3/2}.                                      \tag{8}
\]
同样的估计适用于 \(V_k(x)\)。取 \(R=1\) 可知所有这些真值平均的二范数一致有界，因 \(M_1=1\)。再由三角不等式，在先取 \(N\to\infty\) 的意义下，各模型平均的二范数界也独立于 \(R\)。因此用模型替换 (5) 中的两个真值因子，由柯西不等式得到的总误差的上极限为 \(O_\varepsilon(R^{-3/4})\)。

对固定 \(R\)，在 \(x\in I\) 上平均 \(M_R(x+h)M_R(N-x+k)\)。频率不相等的项总贡献为 \(O_R(1/Y)\)，相等的项恰给
\[
 \mathfrak S_R(N+h+k),\qquad
 \mathfrak S_R(m)=\sum_{q\le R}\frac{\mu(q)^2}{\varphi(q)^2}c_q(m),\qquad
 c_q(m)=\sum_{a\bmod q,\ (a,q)=1}e(am/q).
\]
由容斥 \(c_q(m)=\sum_{d\mid(q,m)}d\mu(q/d)\)，无限级数在固定正整数 \(m\) 处绝对收敛，其欧拉乘积等于 \(\mathfrak S(m)\)，包括奇数时的零因子。对固定 \(h\)，满足 \(d\mid N+h+k\) 的 \(k\) 至多 \(H/d+1\) 个。将无平方因子 \(q=dl\) 的欧拉函数拆开，得
\[
\begin{aligned}
 \mathbb E_{h,k}|B(h,k)-\mathfrak S_R(N+h+k)|
 &\le\sum_{dl>R}\frac{1}{\varphi(d)^2\varphi(l)^2}
   +\frac1H\sum_{d\le2N}\frac{d}{\varphi(d)^2}
                 \sum_{l\ge1}\frac{1}{\varphi(l)^2}\\
 &\ll R^{-1/2}+L/H .
\end{aligned}                                                     \tag{9}
\]
用到的 \(\sum_d\sqrt d/\varphi(d)^2<\infty\) 和 \(\sum_{d\le X}d/\varphi(d)^2\ll\log(2X)\) 由展开欧拉因子得到。先让 \(N\) 再让 \(R\) 趋于无穷，即得 (5)。

还需要两个行平均的集中性。定义 \(a(x)=\mathbb E_h U_h(x)\)，\(b(x)=\mathbb E_k V_k(x)\)。固定 \(R\) 时模型在连续 \(H\) 个移位上的平均为 \(1+O_R(1/H)\)，故由 (8) 再令 \(R\to\infty\)，
\[
 \mathbb E_x\big(|a(x)-1|^2+|b(x)-1|^2\big)=o(1).                 \tag{10}
\]

## 4. 抽取多条移位的代价

以下固定正整数 \(r\)，记 \(m=2r\)。取 \(h_1,\ldots,h_r\in D\) 两两不同，\(k_1,\ldots,k_r\in D\) 两两不同，允许跨组相同。写
\[
 \mathbf z=(-h_1,\ldots,-h_r,N+k_1,\ldots,N+k_r).
\]
所有 \(m\) 个根均不同，因为 \(H=o(N)\)。令 \(\nu_\ell\) 为这些根模 \(\ell\) 的不同余类数，并记
\[
 \mathcal S(\mathbf z)=\prod_\ell
                  (1-\nu_\ell/\ell)(1-1/\ell)^{-m}.
\]
该乘积对固定根组收敛，可能为零。令 \(\mathcal D\) 表示上述组内不重复事件。将 \(\mathcal S\) 在 \(\mathcal D\) 外定义为零。我们需要两条对任意固定 \(r\) 有效、并可核对常数随 \(r\) 增长速度的估计。

### 4.1 逐组的上界筛

在 \(\mathcal D\) 上，一致地有
\[
 \mathbb E_x \prod_{i=1}^r U_{h_i}(x)\prod_{j=1}^r V_{k_j}(x)
 \le 2\cdot 8^m m!\,\mathcal S(\mathbf z)+o_{m,\varepsilon}(1).
                                                                    \tag{11}
\]
若某个 \(\nu_\ell=\ell\)，则 \(\ell\le m\)，所有线性式的值都大于 \(m\)，故左端为零。其余情形取 \(z=N^{1/4}\)，这也小于所有待检测素数。对无平方因子 \(d\) 置
\[
 g(d)=\prod_{\ell\mid d}\frac{\nu_\ell}{\ell},\qquad
 f(d)=\prod_{\ell\mid d}\frac{\nu_\ell}{\ell-\nu_\ell},\qquad
 G(z)=\sum_{d\le z,\ d\ {\rm squarefree}} f(d).
\]
在乘积 \(\prod_{i=1}^m (x-z_i)\) 上用平方权
\((\sum_{d\mid \prod_i(x-z_i)}\lambda_d)^2\)，其中指标均无平方因子且不超过 \(z\)。令
\[
 \sum_{\substack{d\le z,\ s\mid d\\d\ {\rm squarefree}}}\lambda_d g(d)
 =\frac{\mu(s) f(s)}{G(z)}
 \quad(s\le z,\ s\ {\rm squarefree}).
\]
由倍数反演，\(\lambda_1=1\)，且
\[
 |\lambda_d|=
 \prod_{\ell\mid d}(1+f(\ell))\,
 \sum_{\substack{u\le z/d,\ (u,d)=1\\u\ {\rm squarefree}}} f(u)/G(z)
 \le1.
\]
最后一步由展开后各项在 \(G(z)\) 中互不重复得到。展开平方，用
\(g([d,e])=g(d)g(e)\sum_{s\mid(d,e)}1/f(s)\)，主项恰为 \(Y/G(z)\)。每对指标的计数误差至多为模 \([d,e]\) 的禁类总数。因为 \(m^{\omega(d)}\le\tau_m(d)\)，总误差为
\[
 O\!\left(\left(\sum_{d\le z}\tau_m(d)\right)^2\right)
 \ll z^2(1+\log z)^{2m-2}.
\]
这里 \(\tau_m\) 数有序 \(m\) 因子分解，末式可直接将前 \(m-1\) 个因子按调和和估计。

为使下界对根组一致，先用参考局部数 \(\nu_\ell^0=\min(m,\ell-1)\)，对应 \(G_0,\mathcal S_0,f_0\)。有
\[
 G_0(z)\sim\frac{(\log z)^m}{m!\mathcal S_0}.
\]
事实上，参考的无平方因子权与 \(\tau_m(d)/d\) 的狄利克雷卷积商有局部式 \((1+f_0(\ell)t)(1-t/\ell)^m\)。当 \(\ell>2m\) 时非常数项系数都是 \(O_m(\ell^{-2})\)，故其系数绝对可和，在 \(t=1\) 的乘积为 \(1/\mathcal S_0\)。由反复调和求和 \(\sum_{d\le z}\tau_m(d)/d\sim(\log z)^m/m!\)，应用支配收敛即得。

逐一将局部数从 \(\nu_\ell^0\) 改为实际的 \(\nu_\ell\)。每次 \(G=A+f(\ell)B\)，其中 \(0\le B\le A\)。因 \(f\) 只会减少，新旧比至少为
\((1+f_{\rm new}(\ell))/(1+f_{\rm old}(\ell))\)。相乘给出
\(G(z)\ge G_0(z)\mathcal S_0/\mathcal S(\mathbf z)\)，因为只有有限多个不同的局部因子。充分大 \(N\) 时可在 \(G_0\) 渐近式中取下界因子 \(1/2\)。最后每个真素数权不超过 \(2L\)，故上界主项乘 \((2L)^m/Y\) 后即为 (11) 右端的第一项，误差为 \(o_{m,\varepsilon}(1)\)。阈值可依赖 \(m\)，主项中没有未列明的依赖 \(m\) 的常数。

### 4.2 奇异乘积的二阶矩

以 \(2r\) 个移位独立均匀抽取，记其概率为 \(\Pr_0\)。有绝对常数 \(C_0\) 使
\[
 \limsup_{N\to\infty}\mathbb E_0\,\mathcal S(\mathbf z)^2
 \le \exp(C_0m\log(2m)).                                         \tag{12}
\]
对 \(\ell\le m^4\)，只用 \((1-1/\ell)^{-2m}\) 作上界，取对数并用调和和估计即为 \(O(m\log(2m))\)。对 \(\ell>m^4\)，
\[
 2\log\big((1-\nu_\ell/\ell)(1-1/\ell)^{-m}\big)
 \le \frac{2(m-\nu_\ell)}{\ell}+O(m/\ell^2).
\]
其中 \(m-\nu_\ell\) 至多为模 \(\ell\) 冲突的无序根对数。对 \(\binom m2=s\) 个根对用 Hölder，只需对每个差 \(d=z_i-z_j\ne0\) 控制
\[
 \mathbb E_0\,\mathbf1_{d\ne0}
 \prod_{\ell>m^4,\ \ell\mid d}\exp(2s/\ell).
\]
对 \(\ell>H\) 的部分，因 \(0<|d|\le2N\)，对数至多 \(2s\log(2N)/(H\log H)=o_m(1)\)。对 \(m^4<\ell\le H\)，因子至多 \(1+C m^2/\ell\)，\(C\) 为绝对常数。展开乘积，固定根对中的一个移位，另一个移位在长度 \(H\) 的区间均匀取值，故任一模数 \(a\) 整除差的概率至多 \(1/a+1/H\)。得到上界
\[
 (1+o_m(1))\left[
 \prod_{\ell>m^4}(1+C m^2/\ell^2)+
 \frac1H\prod_{\ell\le H}(1+C m^2/\ell)\right].
\]
第一项由绝对常数控制。第二项对固定的 \(m\) 趋零，因为 \(\sum_{\ell\le H}1/\ell\le e\log\zeta(1+1/\log H)\le e\log(1+\log H)\)。Hölder 的 \(s\) 个因子各带 \(1/s\) 次幂，因此 (12) 成立。这里切分 \(\ell>H\) 是必要的，直接把第二个乘积取到 \(2N\) 会使估计失效。

结合 (11)、(12) 和柯西不等式，对于移位组的任意事件 \(\mathcal E\)，一致有
\[
 \mathbb E_x\mathbb E_0
  \mathbf1_{\mathcal D\cap\mathcal E}
  \prod_i U_{h_i}(x)\prod_j V_{k_j}(x)
 \le \exp(C_1r\log(2r))\,\Pr_0(\mathcal E)^{1/2}+o_{r,\varepsilon}(1)
                                                                    \tag{13}
\]
其中 \(C_1\) 为绝对常数。

## 5. 小割范数矩阵对两种权的贡献

实矩阵 \(G:D^2\to\mathbb R\) 的割范数定义为
\[
 \|G\|_\square=\max_{S,T\subset D}
            |\mathbb E_{h,k}\mathbf1_S(h)\mathbf1_T(k)G(h,k)|.
\]
用分层积分可知，两项指示函数可换成任意两个取值于 \([0,1]\) 的函数。换成模不超过一的复函数，至多损失绝对常数因子。

**关键断言。** 给定任意固定 \(0<\tau<1\)，可取 \(\delta>0\)，使所有 \(|G|\le2,\ \|G\|_\square\le\delta\) 同时满足
\[
 |\mathbb E_{h,k}G(h,k)A(h,k)|\le\tau,\qquad
 |\mathbb E_{h,k}G(h,k)B(h,k)|\le\tau                             \tag{14}
\]
对充分大 \(N\) 成立。矩阵可随 \(N\) 改变。

### 5.1 均匀抽样

对任意固定 \(0<\eta<1\) 考虑事件
\[
 \mathcal E=\left\{\frac1{r^2}\sum_{i,j=1}^r G(h_i,k_j)\ge\eta\right\}.
\]
在均匀独立抽样下，各条边并不独立。下面用割范数控制共享端点的影响。取 \(s=\eta/16\)，则对 \(|g|\le2\) 有
\(e^{sg}\le1+sg+4s^2\)，而右端非负且至多 \(2\)。将 \(r^2\) 个右端因子的乘积逐个改成常数 \(1+4s^2\)。在替换边 \((i,j)\) 时，固定所有其他顶点变量。其余因子分解为只依赖 \(h_i\) 的函数、只依赖 \(k_j\) 的函数和常数。它们的模上界之积至多 \(2^{r^2}\)。故期望的变化至多为 \(s2^{r^2}\delta\)。由指数型 Markov 不等式，
\[
 \Pr_0(\mathcal E)
 \le\exp(-c\eta^2 r^2)+r^2 2^{r^2}\delta,                         \tag{15}
\]
其中可取 \(c=1/32\)。这一步不要求抽到的移位互异。

### 5.2 按真素数权抽样

若第一个 (14) 失败，必要时换成 \(-G\)，令 \(\mathbb E GA>\tau\)。记
\(X_0=\{x:a(x),b(x)\in[1/2,2]\}\)。由 (10)，其补集的概率趋零，且 \(\mathbb E_x\mathbf1_{x\notin X_0} a(x)b(x)=o(1)\)，后者可由柯西不等式和 \(\mathbb E|a-1|^2+\mathbb E|b-1|^2=o(1)\) 得到。故在 \(X_0\) 上的未归一化平均至少为 \(\tau/2\)。

给定 \(x\in X_0\)，按
\[
 \pi_x(h)=U_h(x)/(Ha(x)),\qquad \nu_x(k)=V_k(x)/(Hb(x))
\]
各自独立抽取 \(r\) 个移位。记 \(g(x)=\mathbb E_{\pi_x\times\nu_x}G\)。由
\(\mathbb E_x\mathbf1_{X_0}a(x)b(x)g(x)\ge\tau/2\)，以及 \(a b\le4,\ |g|\le2\)，满足 \(g(x)\ge\tau/16\) 的好起点比例至少为 \(\tau/32\)。对这些起点，样本的 \(r^2\) 边平均的期望即为 \(g(x)\)。取 \(\eta=\tau/32\)，由上界 \(2\) 可知 \(\mathcal E\) 在这种抽样下的概率至少为 \(\tau/64\)。

每个移位被抽到的概率至多 \(4L/H\)，故组内重复的总概率为 \(O(r^2 L/H)=o_r(1)\)。于是
\[
 \mathbb E_x\mathbf1_{X_0}
      \Pr_{\pi_x^r\times\nu_x^r}(\mathcal D\cap\mathcal E)
 \ge \tau^2/4096
\]
对充分大 \(N\) 成立。另一方面，展开这两个抽样分布，与独立均匀抽样相比只多出 \((a(x)b(x))^{-r}\le4^r\) 及 (13) 左边的素数权。故由 (13)、(15)，该概率平均至多为
\[
 \exp(C_2' r\log(2r))
 \left(\exp(-c\eta^2r^2)+r^2 2^{r^2}\delta\right)^{1/2}
 +o_{r,\varepsilon}(1)
\]
其中 \(C_2'\) 为绝对常数。先取依赖 \(\tau\) 的充分大而固定的 \(r\)，使第一项中来自指数衰减的贡献小于 \(\tau^2/16384\)。再固定足够小的 \(\delta\)，使来自割范数的贡献也小于此值。最后取 \(N\) 充分大，得到矛盾。这证明了第一个 (14)。

### 5.3 奇异级数权

由 (9)，用 \(\mathfrak S_R(N+h+k)\) 替换 \(B\) 的损失至多 \(O(R^{-1/2}+L/H)\)。截断和由分离变量的复指数相乘组成，系数绝对值之和至多 \(\sum_{q\le R}1/\varphi(q)\ll\log(2R)\)。故
\[
 |\mathbb E GB|\ll R^{-1/2}+L/H+\delta\log(2R).
\]
先固定足够大的 \(R\)，再按需要减小 \(\delta\)，可得第二个 (14)。

## 6. 从矩形扩展到绝对误差

令 \(F(h,k)=\operatorname{sgn}(A(h,k)-B(h,k))\)。给定 (14) 的 \(\delta\)，将 \(D\) 的行、列分别划分为至多 \(K_\delta=2^{\lceil\delta^{-2}\rceil+1}\) 个部分，使 \(F_0\) 为每个矩形块上 \(F\) 的均值，且
\[
 |F_0|\le1,\qquad |F-F_0|\le2,\qquad
 \|F-F_0\|_\square\le\delta .
\]
为证明此划分存在，从行列各一块开始。若最后一式失败，用见证它的两个子集分别细分行列。新旧块均值之差与对应矩形指示函数的内积绝对值大于 \(\delta\)，故其二范数大于 \(\delta\)。块均值是正交投影，每一步平方范数至少增加 \(\delta^2\)，且始终不超过一。每次行列块数各至多翻倍，即得上述界。

令 \(G=F-F_0\)。由 (5)，对 \(F_0\) 的贡献至多 \(K_\delta^2 o(1)\)。由 (14)，对 \(G\) 的贡献至多 \(2\tau\)。因此
\[
 \mathbb E_{h,k}|A-B|
 =\mathbb E F(A-B)\le K_\delta^2 o(1)+2\tau .
\]
这里先给定 \(\tau\)，再依次固定抽样条数、割范数精度和划分大小。式 (5) 对矩形一致，故可在这些参数固定后让 \(N\to\infty\)，最后让 \(\tau\downarrow0\)。这就证明了 (2)。

## 7. 对起点所需假设的影响

如在 [r2_window.md](r2_window.md) 中定义
\[
 f(n)=\sum_{p\mid n}(p/n)^2,\quad k_M=\lceil4\log M\rceil,\quad
 T(M)=\left(\frac1M
 \sum_{\substack{3\le n\le M-3\\n\ {\rm odd}}}
 (n/M)^{2k_M}\big[f(n)f(M-n)\big]^{k_M}\right)^{1/(2k_M)}
\]
（\(p\) 只取素数），则第 1 节的配对数保证除 \(o(J)\) 个中心外，均有
\[
 T(M_j)\ge(1-\varepsilon/2)(c_\varepsilon/L^2)^{1/(2k_{M_j})}
 >1-\varepsilon .
\]
这里只需每个固定 \(\varepsilon>0\) 的结论。若另假定
\[
 \liminf_{\substack{N\to\infty\\2\mid N}}
 \frac1J\#\{1\le j\le J:T(N+2j)-T(N)\le0.60\}>0,                  \tag{16}
\]
则取 \(\varepsilon=0.01\) 得每个充分大起点 \(T(N)\ge0.39\)。任一奇合数的 \(f\) 至多为 \(1/9+1/25\)，故无配对时 \(T(N)\le\sqrt{34}/15<0.389\)。这给出条件下的逐点结论。

没有证明 (16)。若每个充分大偶数有配对，则 \(T(N)\ge e^{-1/8}/2>0.44\)，(16) 自动成立。对全体素数，加入 GRH 后两者等价。第 4 节的抽样可以舍去组内重复，且 (2) 允许少数低值中心，这两点都不能据以消除单个例外。

## 8. 固定对数幂余量下的定量版本

在 (1) 之外，若还满足 \(J\ge L^{4+\sigma}\)，其中 \(\sigma>0\) 固定，令 \(t=\log L\)，则第 1 节未获配对数保证的中心比例至多
\[
                  O_{\sigma,\varepsilon}\big(t^{-1/4}\sqrt{\log t}\big).
                                                                    \tag{17}
\]
以下不把第 4 节里先固定 \(r\) 的误差用于随 \(N\) 增长的 \(r\)。我们直接给出该范围内的筛常数，并用逆奇异级数代替第 6 节的分区。

### 8.1 矩形误差和一个有界检验矩阵

在 (7) 到 (9) 中取 \(R=\lfloor L\rfloor\)，记 \(a_0=\min(\sigma/4,1/2)\)。式 (7) 的裁剪仍适用。分母不超过 \(R\) 的分数间距至少 \(1/R^2\)，远大于 \(1/H\)。近弧时 \(2/H\le 1/(qQ)\)，其余模型项的总模至多 \(O(R^3)\)。远弧时全部模型项的总模至多 \(O(RH)\)。这里使用了所有被截断分数的系数绝对值之和不超过 \(R\)。这些误差的平方积分除以 \(N\) 后均比任意固定对数负幂小。模型乘积对 \(x\) 平均时，不同频率的相位和除以 \(Y\) 后为 \(O(R^2/Y)\)，总误差为 \(O(R^4/Y)\)。单个模型在连续 \(H\) 个移位上的平均为 \(1+O(R^2/H)\)，因为非零频率到整数的距离至少为 \(1/R\)。

故 (8) 左侧的有限 \(N\) 均方为 \(O_\varepsilon(L^{-2a_0})\)，而 (9) 仍成立。先取所有系数为一，得到 \(a(x)-1,b(x)-1\) 的二范数均为 \(O_\varepsilon(L^{-a_0})\)。再由 \(U,V\) 非负得任意模不超过一的系数对应的两个真值平均的二范数一致有界，模型亦然。因此
\[
 \sup_{|a_h|,|b_k|\le1}
 |\mathbb E_{h,k}a_hb_k(A-B)|\ll_\varepsilon L^{-a_0}.              \tag{18}
\]

若 \(N+h+k\) 为奇数，则 \(A=B=0\)。若为偶数，式 (11) 取固定 \(r=1\)，此时两根的奇异乘积恰为 \(B\)。所以 \(A\le C B\)，其中绝对常数 \(C\ge1\) 取得足够大，使用了 \(B\ge2C_2\)。定义 \(G=0\) 于奇数和处，并在偶数和处定义
\[
                  G(h,k)=\frac{A(h,k)-B(h,k)}{C B(h,k)} .
\]
于是 \(|G|\le1\)。为估计其割范数，取
\[
 W_R(m)=\frac{\mathbf1_{2\mid m}}{2C_2}
         \prod_{\substack{2<\ell\le R\\\ell\mid m}}
                   \left(1-\frac1{\ell-1}\right).
\]
将奇数处的逆奇异级数定义为零。其与 \(W_R(m)\) 之差的绝对值至多常数倍的 \(\sum_{\ell>R,\ \ell\mid m}1/\ell\)，且差值一致有界。由与 (9) 相同的计数，其在 \(m=N+h+k\) 上的平方均值为 \(O(1/R+\log L/H)\)。由 (12) 的固定 \(r=1\) 情形，\(\mathbb E_{h,k}B^2\ll1\)，所以替换 \(G\) 中的逆权只造成 \(O(L^{-1/2})\) 的平均绝对误差。

把 \(W_R\) 展成整除指示量，再把每个整除指示量用有限傅里叶和表示，系数绝对值之和至多
\[
 (2C_2)^{-1}\prod_{2<\ell\le R}(1+1/(\ell-1))\ll (1+\log R)^3 .
\]
最后一步由第 4.2 节的素数倒数和界得到。用 (18) 逐项控制，得 \(\|G\|_\square\le L^{-a_0/2}\) 对充分大 \(N\) 成立。由第 5.3 节的估计，还得到 \(|\mathbb E GB|\ll_\varepsilon L^{-a_0/3}\)。

### 8.2 对增长的抽样条数给出直接筛上界

令 \(r=\lfloor c_\sigma\sqrt t\rfloor\)，其中 \(0<c_\sigma<1\) 稍后选定，\(m=2r\)。在组内不同的事件 \(\mathcal D\) 上，我们将证明对全部移位组一致成立的上界
\[
 \mathbb E_x\prod_i U_{h_i}(x)\prod_j V_{k_j}(x)
                    \le\exp(C_3 m\log(2t)).                       \tag{19}
\]
若有局部阻碍则左端为零。否则沿用第 4.1 节的平方筛，令 \(z=N^{1/4},\, y=N^{1/(32m)}\)。其计数误差乘上 \((2L)^m/Y\) 后为
\[
 O_\varepsilon\big(N^{-1/2}\exp(O(m\log L))\big)=o(1).
\]
此处 \(\sum_{d\le z}\tau_m(d)\le z(1+\log z)^{m-1}\) 的常数为一。

独立地以概率 \(\nu_\ell/\ell\) 选入每个 \(\ell\le y\)，令 \(d\) 为选入素数之积。由素数定理和分部求和，
\(\mathbb E\log d\le m\sum_{\ell\le y}(\log\ell)/\ell\le2m\log y=L/16\)。
因此 \(\Pr(d\le z)\ge3/4\)。把这个概率按 \(d\) 展开就得到
\[
 G(z)\ge\frac34\prod_{\ell\le y}(1-\nu_\ell/\ell)^{-1}.
\]
设 \(\Delta=\prod_{i<j}|z_i-z_j|\)，则 \(0\le\log\Delta\ll m^2 L\)。若 \(\ell\nmid\Delta\)，则 \(\nu_\ell=m\)，故
\[
 (1-\nu_\ell/\ell)^{-1}\ge(1-1/\ell)^{-m}.
\]
若 \(\ell\mid\Delta\)，只用下界一。因为
\[
 \sum_{\ell\mid\Delta}\frac1\ell
 \le\sum_{\ell\le L^2}\frac1\ell+
               \frac{\log\Delta}{L^2\log2}
 \ll\log(2t)
\]
且 \(\prod_{\ell\le y}(1-1/\ell)^{-1}\ge\sum_{n\le y}1/n\ge\log y\)，
得到 \(G(z)\gg(\log y)^m\exp(-O(m\log(2t)))\)。最后上界主项为 \((2L)^m/G(z)\)，而 \(2L/\log y=64m\)。这证明 (19)，其中 \(C_3\) 为绝对常数。

### 8.3 定量抽样

取 \(\delta=L^{-a_0/2}\)，并令
\[
 \tau=K_\sigma\,t^{-1/4}\sqrt{\log t},\qquad \eta=\tau/32 .
\]
这里 \(c_\sigma\) 先固定到使 \(c_\sigma^2\log2<a_0/4\)。再取足够大的固定 \(K_\sigma\)。若 \(|\mathbb E GA|>\tau\)，第 5.2 节在必要时换号后仍给出抽样概率下界 \(\tau^2/4096\)。确实，由第 8.1 节的二范数界，舍去 \(x\notin X_0\) 的损失为 \(O_\varepsilon(L^{-a_0})=o(\tau)\)，而重复概率为 \(O(r^2L/H)=o(\tau)\)。

用 (19) 直接代替 (13)，不再需要取均匀概率的平方根。连同归一化损失 \(4^r\)，由 (15) 得到概率上界
\[
 \exp(C_4 r\log(2t))
 \left[\exp(-c\eta^2r^2)+r^2 2^{r^2} L^{-a_0/2}\right].
\]
方括号中的第二项为 \(O(\exp(-a_0t/5))\)。第一项指数的绝对值至少为常数倍的 \(K_\sigma^2 c_\sigma^2\sqrt t\log t\)，可使它超过 \(2C_4r\log(2t)\)。于是上界为 \(o(\tau^2)\)，矛盾。因此 \(\mathbb E G(A-B)\ll_{\sigma,\varepsilon}\tau\)。

在偶数和处 \(G(A-B)=(A-B)^2/(CB)\) 非负。若 \(A<C_2\)，因 \(B\ge2C_2\)，这个量至少为 \(C_2/(2C)\)。奇数和处它恒为零。由第 1 节的移位计数，未获配对数保证的中心比例为 \(O_{\sigma,\varepsilon}(\tau)\)，即 (17)。同样，若将 (16) 中不超过 \(0.60\) 的上跳及下降比例除以 \(t^{-1/4}\sqrt{\log t}\) 后趋于无穷，也足以得到逐点结论。这个额外条件仍未证明。

## 9. 长度略大于对数平方时的正比例保证

本节把 (1) 改为 \(J/L^2\to\infty,\ J\le L^8\)。只用 GRH，可得对每个固定 \(0<\varepsilon<1/4\)，
\[
 \#\{1\le j\le J:T(N+2j)>1-\varepsilon\}\ge(1/8-o(1))J.           \tag{20}
\]
这里不声称好中心比例趋于一。

取 \(K=\lfloor L\sqrt J\rfloor,\ H_1=2J-K\)。则 \(K/L^2\to\infty\)，\(K=o(J)\)。令 \(h,k\) 分别均匀取自 \([1,H_1]\) 和 \([1,K]\) 的整数，\(x\in I\) 仍按第 1 节取值。固定 \(w_0>2\)，令 \(q=2\prod_{2<\ell\le w_0}\ell\)。对每个模 \(q\) 的可逆类 \(b,c\)，置
\[
 U_b(x)=\mathbb E_h P(x+h)\mathbf1_{x+h\equiv b\bmod q},\qquad
 V_c(x)=\mathbb E_k P(N-x+k)\mathbf1_{N-x+k\equiv c\bmod q}.
\]
由固定模数的特征正交性和 (3)，这两个函数在 \(x\) 的均方意义下均趋于 \(1/\varphi(q)\)。具体地，长度 \(u=H_1,K\) 的归一化均方误差为 \(O_q(L^2/u+L^4/u^2)+o(1)\)。其中去掉真素数幂的均方损失可用 Jensen 不等式直接控制为 \(O_\varepsilon(N^{-1/2}L^3)\)。

对偶剩余类 \(a\bmod q\)，令
\[
 \sigma_a=\frac{q\,\#\{b,c\bmod q:(bc,q)=1,\ b+c\equiv a\bmod q\}}
                   {\varphi(q)^2}
 =2\prod_{2<\ell\le w_0}(1-(\ell-1)^{-2})
   \prod_{\substack{\ell\mid q,\ \ell\mid a\\\ell>2}}\frac{\ell-1}{\ell-2}.
\]
按 \(b+c\equiv a\bmod q\) 对 \(\mathbb E_x U_b V_c\) 求和，得到
\[
 \mathbb E_{h,k,x}P(x+h)P(N-x+k)\mathbf1_{N+h+k\equiv a\bmod q}
 =\sigma_a/q+o_{q,\varepsilon}(1).
\]
令 \(I'=[\varepsilon N/8,\varepsilon N/4+2J]\cap\mathbb Z\)，\(R_j\) 为 \(p\in I'\) 且 \(p,M_j-p\) 均素的个数。记 \(\mathcal J_a=\{1\le j\le J:M_j\equiv a\bmod q\}\)，则 \(J_a=|\mathcal J_a|=2J/q+O(1)\)。每个移位和 \(h+k=2j\) 的概率至多 \(1/H_1\)，对固定 \(h,k\) 的配对总权至多 \(R_j\log^2(2N)\)。由于 \(H_1\sim2J\)，得
\[
 \sum_{j\in\mathcal J_a}R_j
 \ge(\sigma_a-o_{q,\varepsilon}(1))Y J_a/L^2 .                    \tag{21}
\]

第 4.1 节的二线性式筛用于区间 \(I'\) 上的 \(p,M_j-p\)，改取筛参数 \(z=\sqrt N/L^3\)。此时误差 \(O(z^2(1+\log z)^2)=o(Y/L^2)\)，主项用
\(G(z)\ge(1-o(1))(\log z)^2/(2\mathfrak S(M_j))\)，且 \(|I'|\sim Y\)。故
\[
 R_j\le(8+o_\varepsilon(1))\mathfrak S(M_j)Y/L^2 .
\]
在组 \(\mathcal J_a\) 内，
\[
 \mathbb E_{\mathcal J_a}\mathfrak S(M_j)=\sigma_a+o_q(1),\qquad
 \mathbb E_{\mathcal J_a}\mathfrak S(M_j)^2
 =\sigma_a^2\prod_{\ell>w_0}(1+(\ell-1)^{-3})+o_q(1).
\]
为验证，取出模 \(q\) 所有局部因子。对剩余的 \(\ell>w_0\)，把一阶或二阶中的
\(((\ell-1)/(\ell-2))^i\) 写成 \(1+b_\ell\)，其中 \(i=1,2\) 且 \(b_\ell=i/\ell+O(1/\ell^2)\)。先只展开 \(\ell\le J\) 的乘积。与 \(q\) 互素的 \(d\) 的倍数占比为 \(1/d+O(1/J_a)\)，故误差至多 \(O_q(J^{-1}\prod_{\ell\le J,\ \ell>w_0}(1+b_\ell))=o_q(1)\)，由第 4.2 节的素数倒数和界即得。余下所有 \(\ell>J\) 整除 \(M_j\) 的因子一致贡献 \(1+o(1)\)，因为其对数和为 \(O(L/(J\log J))\)。将主项与固定欧拉因子相乘，逐个核对 \(i=1\) 时局部结果为一，\(i=2\) 时为 \(1+(\ell-1)^{-3}\)。

令 \(\delta_a\) 为组内 \(R_j\ge Y/L^3\) 的比例。由 (21) 和筛上界，这部分在组内贡献的奇异级数均值至少为 \(\sigma_a/8-o_{q,\varepsilon}(1)\)。用组内方差和柯西不等式，得
\[
 1/8\le\delta_a+
 \sqrt{\prod_{\ell>w_0}(1+(\ell-1)^{-3})-1}+o_{q,\varepsilon}(1).
\]
固定 \(w_0\) 后对各组求和，先令 \(N\) 再令 \(w_0\) 趋于无穷。合格中心的大端占比至少为 \(1-\varepsilon/2\)，而 \(Y/L^3\) 个配对在各自的 \(2k_{M_j}\) 次根下仍给出 \(T(M_j)>1-\varepsilon\)。这就证明 (20)。
