# 中心窄带的绝对一阶矩与反射素数权

本文按任务约定采用 GRH。只需要素数定理及基本的筛上界。素数定理可直接用同目录 r2_cut.md 第 2 节在模 1 下的推导，所用筛上界在下文说明。没有查阅外部文献。

## 1　结论与量词

令 \(N\) 为充分大偶数，\(L=\log N\)，固定 \(0<\delta\le1/2\)，固定 \(f\in C_c^\infty([-1,1])\)，置
\[
 W(n)=\delta\sum_{d\mid n}\mu(d)
 f\!\left(\frac{\log(n/d^2)}{\delta L}\right).
\]
奇函数可以使用，下面无需奇性。记 \(\mathfrak S(N)\) 为 r2_progressions.md 中的二元奇异级数，\(a=3/2-\sqrt2>0\)。则
\[
\begin{aligned}
 \limsup_{N\to\infty}\frac L N\sum_{1\le n\le N}|W(n)|
   &\ll_f \delta^a,\\
 \limsup_{N\to\infty}\frac L{N\mathfrak S(N)}
       \sum_{1\le n<N}|W(n)|\Lambda(N-n)
   &\ll_f \delta^a.                                             \tag{1}
\end{aligned}
\]
任一式左边允许把各项再乘以 \(\mu^2(n)\) 或取子区间。常数只用 \(f\) 的有限个半范数。先固定 \(\delta\) 再令 \(N\) 趋于无穷。没有声称对任意随 \(N\) 缩小的 \(\delta\) 都有同一估计。反射素数权的尺度保留局部因子。

第 2 节把原问题转移到两种带有 \(1/m\) 的除数和。第 3 节在每个傅里叶频带分别选取正乘法权，证明所需估计。主要的幂节省来自第 4 节的一次分部积分。

## 2　抽出一个素因子

约定 \(P(v)=1_{v\ \rm prime}\log v\) 在非正整数处为零，\(\Lambda\) 也作相同的零延拓。写
\[
 \xi(m)=\prod_{\ell\mid m,\ \ell>2}(1+1/(\ell-2)),\qquad
 D(m)=1+1_{m>N^{1/4}}(L/\log P^+(m))^2
\]
其中 \(\ell\) 为素数，\(P^+(m)\) 为最大素因子，第二项在 \(m\le N^{1/4}\) 时直接取零。定义
\[
\begin{aligned}
 A(m)&=\sum_{d\mid m}\mu(d)
       f\!\left(\frac{1-2\log d/L}{\delta}\right),\\
 B(m)&=\sum_{d\mid m}\mu(d)
       f\!\left(\frac{-1+2\log(m/d)/L}{\delta}\right).
\end{aligned}
\]
将证明 (1) 两个归一化和的上界都可取为
\[
 C\delta\sum_{m\le N}\frac{D(m)\xi(m)}{m}
       \big(|A(m)|+|B(m)|\big)+o_{\delta,f}(1).                  \tag{2}
\]

### 2.1　绝对乘积的粗估计

采用 \(f(x)=\int_{\mathbb R}\widehat f(u)e^{iux}\,du\) 的归一化。写
\[
 \theta_\ell=\frac{\log\ell}{\delta L},\qquad
 G_u(n)=\prod_{\ell\mid n}\min(2,2|u|\theta_\ell).
\]
由莫比乌斯展开，\(|W(n)|\le\delta\int|\widehat f(u)|G_u(n)\,du\)。下文 \(\omega(n)\) 计不同的素因子。对固定非负整数 \(k\) 及固定 \(b\ge0\)，有绝对常数 \(C_{k,b}\) 使
\[
 \sum_{n\le N}\frac{G_u(n)}n (1+\omega(n))^k \xi(n)^b
 \ll_{k,b} \big(2+(1+|u|)/\delta\big)^{C_{k,b}}.                  \tag{3}
\]
将多项式以 \(O_k(2^{\omega(n)})\) 控制，再用欧拉乘积。所需的基本估计是
\[
 \sum_{\ell\le N}\frac{\min(1,R\log\ell/L)}\ell\le \log R+O(1)
 \qquad(R\ge1).                                                 \tag{4}
\]
对 \(\ell\le N^{1/R}\) 用 \(\sum_{\ell\le x}(\log\ell)/\ell\ll\log x\)。其余用 \(\sum_{\ell\le x}1/\ell=\log\log x+c_0+o(1)\)。若 \(N^{1/R}<2\)，直接用全和，仍有此界。两条素数和估计都由素数定理及其 GRH 余项分部求和得到。

还要用到下列稍强的版本，\(R\ge1\)，\(v\) 为乘法函数，在所有素数幂上取
\[
 v(\ell^j)=\alpha\min(1,R\log\ell/L),\quad j\ge1,\qquad
 \alpha=\sqrt2 .
\]
则
\[
       \sum_{m\le N}v(m)\xi(m)^2D(m)^2/m\ll R^\alpha .           \tag{5}
\]
不含 \(D\) 时这由 (4) 直接得到，因局部的二次及更高项和 \(\xi\) 的改动在乘积对数中共为 \(O(1)\)。对 \(m>N^{1/4}\) 按
\(\eta/2<\log P^+(m)/L\le\eta\)，\(\eta=1,1/2,1/4,\ldots\) 分组。非空组有 \(\eta L\ge\log 2\)，\(D(m)^2\ll\eta^{-4}\)。将求和放宽到所有素因子不超过 \(N^\eta\) 的整数，并乘上界 \(1\le m^\sigma e^{-1/(16\eta)}\)，其中 \(\sigma=1/(4\eta L)\)。欧拉乘积至多增加常数倍。事实上 \(2(1-\sigma)\ge 2-1/(2\log2)>1\)，且
\[
 \sum_{\ell\le N^\eta}\frac{\ell^\sigma-1}{\ell}
 \ll \sigma\sum_{\ell\le N^\eta}\frac{\log\ell}{\ell}\ll1 .
\]
对 \(\eta^{-4}e^{-1/(16\eta)}\) 求和即得 (5)。同一证明允许将 \(v\) 的常数 \(\alpha\) 换成任意固定正数，故 (3) 中再带 \(D(n)^2\) 仍有频率的多项式上界。

### 2.2　高次幂及端点

删去 \(n\le Ne^{-\sqrt L}\) 只造成 (1) 中的 \(o(1)\)，由 \(|W(n)|\ll_f\tau(n)\)、\(\sum_{n\le x}\tau(n)\ll x\log(2x)\) 和 \(\Lambda\le L\) 得到。反射的高次素数幂共有 \(O(\sqrt N L)\) 个，每处 \(\tau(n)=N^{o(1)}\)，可将 \(\Lambda\) 换成 \(P\)。若 \(q=N-n\) 为整除 \(N\) 的素数，至多另有 \(\omega(N)\) 个位置，也可删去。

对余下的 \(n\)，置
\[
 C(n)=L^2\left(\sum_{p^j\parallel n}j^2\log^2 p\right)^{-1}
 \le 4\omega(n).
\]
最后一步由 \(\log n\ge L/2\) 和柯西得到。给每项插入
\(1=L^{-2}C(n)\sum_{p^j\parallel n}j^2\log^2p\)。在两个归一化和中，\(j\ge2\) 的部分均为 \(o_{\delta,f}(1)\)。确实，用 \(\Lambda\le L,\ \mathfrak S(N)\ge1\) 和 \(1/N\le1/n\)，只需说明对每个固定 \(\delta,u\)
\[
 \sum_{n\le N}\frac{G_u(n)(1+\omega(n))}{n}
    \sum_{p^j\parallel n,\ j\ge2}j^2\log^2p=o_{\delta,u}(1).
\]
抽出 \(p^j\) 后，剩余部分由 (3) 控制，抽出的和至多为
\(\sum_{p,j\ge2}j^2(\log p)^2\min(2,2|u|\theta_p)/p^j\)。
去掉最小值因子后的级数收敛，固定 \(p\) 时该因子趋零。故结论成立，并可由 (3) 与 \(\widehat f\) 的快速衰减对 \(u\) 作支配收敛。

现在 \(j=1,\ n=mp,\ p\nmid m\)。此时 \(C(n)\le 4D(m)\)。对于 \(m\le N^{1/4}\) 用 \(p\ge N^{1/2}\)，其余用 \(P^+(m)\mid n\)。精确的两项展开与替换后的误差为
\[
\begin{aligned}
 W(mp)&=\delta\sum_{d\mid m}\mu(d)
 \left[f\!\left(\frac{\log n-2\log d}{\delta L}\right)
 -f\!\left(\frac{-\log n+2\log(m/d)}{\delta L}\right)\right],\\
 |W(mp)-\delta(A(m)-B(m))|
 &\le\frac{2}{\sqrt L}\int |u\widehat f(u)|G_u(m)\,du .
\end{aligned}                                                    \tag{6}
\]
此处先对 \(d\) 作傅里叶乘积再估相位变动，用了 \(|\log n-L|\le\sqrt L\)。若用 \(\tau(m)\) 估计变动会引入不必要的损失。

### 2.3　素数求和

不带反射权时 \(\sum_{p\le M}\log^2p\ll ML\)，其中 \(M=N/m\)。带反射权时，由前面删去 \(q\mid N\) 可限于 \((m,N)=1\)。有
\[
 \sum_{p\le M}(\log p)^2P(N-mp)
       \ll ML\,\mathfrak S(Nm)
       \le ML\,\mathfrak S(N)\xi(m)\cdot O(1).                   \tag{7}
\]
说明其中的一致性。仅需 \(M\ge2\)。对 \(p,N-mp\) 两个素数同时大于 \(M^{1/4}\) 的位置，取整数变量 \(t\le M\)，筛 \(t(N-mt)\)。模 \(\ell\) 的禁类数在 \(\ell\mid Nm\) 时为 1，否则为 2。因 \(N\) 偶，模 2 一定为 1。这就是 r2_cut.md 第 4.1 节取两条式时的平方筛，主项至多为 \(M/G_0(M^{1/4})\) 乘实际奇异乘积与参考乘积的比值。这里参考禁类数为 \(1,2,2,\ldots\)，\(G_0(z)\asymp\log^2 z\)，实际奇异乘积为 \(\mathfrak S(Nm)\)。该节逐因子比较只用到禁类数的大小，不要求式子首项系数相同。余项为 \(O(M^{1/2}\log^2(2M))\)，不依赖 \(N,m\)。两端任一素数不超过 \(M^{1/4}\) 时，由每个小值至多对应一个整数 \(t\)，再计 \(O(M^{1/4})\) 即可。故计数为 \(O(M\mathfrak S(Nm)/\log^2(2M))\)。乘上 \(\log^2 M\) 和 \(L\) 即得 (7)，有界的 \(M\) 可直接扩大常数。

对固定 \(m\) 放宽 \(p\) 的范围后，用 (6)、(7) 或无反射权的界。归一化后，(6) 的误差由带 \(D\) 的 (3) 给出 \(O_{\delta,f}(L^{-1/2})\)。主项得到 (2)。

## 3　逐频带的带权柯西不等式

取光滑二进单位分割，写 \(\widehat f=\sum_H h_H\)，\(H=1,2,4,\ldots\)。令 \(h_1\) 支撑于 \(|u|\le1\)，其余支撑于 \(H/4\le |u|\le H\)。例如用在 \([-1/2,1/2]\) 上为一、在 \([-1,1]\) 外为零的光滑函数 \(\psi\)，取 \(\psi(u)\) 及 \(\psi(u/H)-\psi(2u/H)\) 作乘子。对任意 \(A_0>0\) 有
\[
 \|h_H\|_\infty+\|h_H'\|_\infty\ll_{f,A_0} H^{-A_0}.
\]
记 \(A_H,B_H\) 为使用该频带的两项。以下固定 \(H,\delta\)，取
\[
 w(\ell^j)=\alpha\min(1,H\theta_\ell),\qquad j\ge1.
\]
由 (5) 和柯西，(2) 右侧该带的贡献至多为
\[
 C\delta (H/\delta)^{\alpha/2}
 \left(\left[\sum_{m\le N}\frac{|A_H(m)|^2}{m w(m)}\right]^{1/2}
      +\left[\sum_{m\le N}\frac{|B_H(m)|^2}{m w(m)}\right]^{1/2}\right). \tag{8}
\]
我们将证明两种方括号各自的上极限至多为
\[
 C H^{C}(\|h_H\|_\infty+\|h'_H\|_\infty)^2
                         \delta^{1-2/\alpha}.                  \tag{9}
\]
只需对固定 \(H\) 证明 (9)。确实，固定 \(\delta\) 时，(2) 中频率尾部可直接在取绝对值前用 \(G_u(m)\)，由带 \(D\) 的 (3) 得一个对 \(N\) 一致、随频率截断趋于零的上界。这避免在无限频带间交换不一致的渐近误差。代入 (9) 后，有限频带和的上界可以由快速衰减求和，常数独立于截断及 \(\delta\)。此时 \(\delta\) 的幂次为
\[
 1-\frac{\alpha}2+\frac12-\frac1\alpha=\frac32-\sqrt2 .
\]

## 4　欧拉乘积及相位分部

记 \(\lambda=1/\alpha\)，故 \(0<\lambda<1\)。对 \(A_H\) 与 \(B_H\)，分别引入乘法函数
\[
 z_u(\ell^j)=1-e^{-2iu\theta_\ell}
 \quad\text{或}\quad
 z_u(\ell^j)=e^{2i(j-1)u\theta_\ell}(e^{2iu\theta_\ell}-1).
\]
两者的频率表达式都是
\(\int h_H(u)e^{\pm iu/\delta}z_u(m)\,du\)，其中上号对应 \(A_H\)。把 (8) 中非负的平方和放宽到所有素因子不超过 \(N\) 的正整数。所得和等于
\[
 \iint h_H(u)\overline{h_H(v)}e^{\pm i(u-v)/\delta}
 K_N(u,v)\,du\,dv,\quad
 K_N=\prod_{\ell\le N}
 \left(1+\sum_{j\ge1}
   \frac{z_u(\ell^j)\overline{z_v(\ell^j)}}{\ell^j w(\ell^j)}\right). \tag{10}
\]
对固定 \(N\) 及紧频率区间，有限多个局部级数及其一阶导数绝对一致收敛，因而上述展开合法。

### 4.1　先固定参数取极限

在 \(|u|,|v|\le H\) 上，\(K_N\) 和 \(\partial_u K_N\) 一致收敛到 \(K\) 及其相应导数，其中
\[
 K(u,v)=\exp\!\left\{\lambda\int_0^{1/\delta}
 \frac{(1-e^{\sigma 2iut})(1-e^{-\sigma 2ivt})}{\min(1,Ht)}
                         \frac{dt}{t}\right\}.                 \tag{11}
\]
这里 \(\sigma=-1\) 用于 \(A_H\)，\(\sigma=1\) 用于 \(B_H\)。说明细节。对 \(j\ge1\) 有 \(|z_u|\le2\min(1,H\theta_\ell)\)、\(|\partial_u z_u|\ll j\theta_\ell\)。所以 \(j\ge2\) 的局部项及其导数在所有素数上由 \(O_\delta(\sum_\ell \ell^{-2})\) 控制，固定 \(\ell\) 时趋于零，合计 \(o_{\delta,H}(1)\)。令局部括号为 \(1+b_\ell\)，则 \(\sup_\ell|b_\ell|\to0\)，且 \(\sum_\ell (|b_\ell|^2+|b_\ell\partial_u b_\ell|)\to0\)，因为各项由 \(O_\delta(\ell^{-2})\) 控制并逐项趋于零。故可将乘积对数及导数换成 \(j=1\) 项的和及导数。

在 \(t=\log\ell/(\delta L)\) 下，素数倒数和在每个远离 0 的固定区间上趋于 \(dt/t\)。由于分子含两个差，除以 \(\min(1,Ht)\) 后，函数及其 \(u\) 导数在 \(t\downarrow0\) 都为 \(O_H(t)\)。对 \(t\le b\) 的贡献由 \(\sum_{\ell\le N^{\delta b}}(\log\ell)/\ell\ll\delta bL\) 控制在 \(O_H(b)\)。在余下紧区间上用一致连续性作有限网格逼近，给出 (11) 及一致收敛。这里没有要求在取极限前获得同时对所有 \(\delta,H\) 有效的素数定理余项。

### 4.2　对极限核的一致界

对 \(|u|,|v|\le H\)，式 (11) 指数在 \(0<t<1/H\) 上的绝对贡献为 \(O(1)\)，因为分子至多 \(4H^2 t^2\)。在 \(1/H\le t\le1\) 上为 \(O(1+\log H)\)。对 \(1\le t\le1/\delta\)，取实部并展开，得到 \(\lambda\) 乘
\[
 \int_1^{1/\delta}
 \big(1-\cos(2ut)-\cos(2vt)+\cos(2(u-v)t)\big)\frac{dt}{t}.
\]
对任意实 \(x\)，该区间上 \(\cos(2xt)\) 的 \(dt/t\) 积分介于 \(-C\) 和 \(C+\log^+(1/(\delta+|x|))\) 之间。可在 \(1/|x|\) 处分割，低频部分以 \(1+O(x^2t^2)\) 代替，高频部分分部一次。故
\[
 |K(u,v)|\ll H^C\delta^{-\lambda}(\delta+|u-v|)^{-\lambda}.        \tag{12}
\]
若 \(\delta+|u-v|>1\)，右式已用 \(H^C\) 吸收至多 \(O(H^\lambda)\) 的因子。

再对 (11) 指数关于 \(u\) 求导。小于 1 的部分一致为 \(O(1)\)，在 \(t<1/H\) 仍保留了第二个差。大于 1 的部分仅含常数倍的 \(\int_1^{1/\delta}e^{\sigma 2ixt}\,dt\)，其中 \(x=u\) 或 \(u-v\)。直接积分及区间长度界给出
\[
 |\partial_u K|\ll |K|
   \big(1+(\delta+|u|)^{-1}+(\delta+|u-v|)^{-1}\big).            \tag{13}
\]

### 4.3　保留相位的一次分部

在 (10) 取极限后，利用 \(e^{\pm i(u-v)/\delta}\) 对 \(u\) 分部一次，因 \(h_H\) 光滑紧支撑，无边界项。令 \(B_H^*=\|h_H\|_\infty+\|h'_H\|_\infty\)。由 (12)、(13)，该极限的绝对值至多
\[
 C H^C (B_H^*)^2\delta^{1-\lambda}
 \int_{-H}^H\int_{-H}^H
  \frac{1+(\delta+|u|)^{-1}+(\delta+|u-v|)^{-1}}
       {(\delta+|u-v|)^\lambda}\,dv\,du .
\]
由于 \(\lambda<1\)，前两项的积分至多 \(O(H^C(1+\log(H/\delta)))\)，最后一项至多 \(O(H\delta^{-\lambda})\)。故合计至多 \(O(H^C\delta^{-\lambda})\)。这正给出 (9)，于是 (1) 成立。

本估计只控制窄带平滑权的绝对一阶矩及其与反射素数权的乘积。它没有给出单个中心的真素数配对下界。
