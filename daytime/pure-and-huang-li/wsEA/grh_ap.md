# 附录　从任务书给定的 Dirichlet GRH 推出本次使用的等差数列界

以下推导使用通常的初等复分析、傅里叶级数和有限群角色运算。数论输入只有任务书给定的 Dirichlet GRH（含 ζ）。没有调用带未注明常数的素数分布定理。

记 \(X=N>4\cdot10^{18}\)，\(L=\log X>42.8\)，\(w(u)=u(1-u)\) 于 \(0\le u\le1\)，区间外取零。对任意 \(1\le q\le X\) 和 \((a,q)=1\)，有

\[
\left|\sum_{\substack{p<X,\ p\ {\rm prime}\\p\equiv a\pmod q\\
                  (p,X)=1,\ X-p>1}}(\log p)w(p/X)
          -\frac{X}{6\varphi(q)}\right|\le L\sqrt X. \tag{AP}
\]

这里 \(X\) 是整数。下文中解析部分的 \(O_f\) 只用于证明某些边界积分趋零，不用于数值估计。

## 1　原始角色和完成函数

对模 \(q\) 的角色，可取它在单位群上能经由其分解的最小约数 \(f\mid q\)，得到原始角色 \(\chi\bmod f\)。单位群向约数模的投影满射，这可逐素幂验证。原角色与该角色的区别只可能涉及 \(q\) 的素因子。以下先处理原始角色，记 \(a_0\in\{0,1\}\) 满足 \(\chi(-1)=(-1)^{a_0}\)，\(\delta={\bf1}_{f=1}\)。模 1 的角色恒为 1。写

\[
 C(s,\chi)=(f/\pi)^{(s+a_0)/2}\Gamma((s+a_0)/2)L(s,\chi),\qquad
 \xi(s,\chi)=[s(s-1)]^\delta C(s,\chi).
\]

给出所需延拓和增长的推导。置
\(\theta_\chi(t)=\sum_{n\in\mathbb Z}\chi(n)n^{a_0}e^{-\pi n^2t/f}\)，零项按 \(\delta\) 计。对 \(g(x)=x^{a_0}e^{-\pi tx^2/f}\) 作周期 \(f\) 的周期化，其傅里叶系数是 \(\widehat g(k/f)/f\)，其中由高斯积分和微分有
\(\widehat g(y)=\sqrt{f/t}(-ify/t)^{a_0}e^{-\pi f y^2/t}\)，变换核为 \(e^{-2\pi ixy}\)。级数绝对收敛。有限和
\(\sum_{r\bmod f}\chi(r)e^{2\pi i kr/f}=\overline{\chi(k)}\tau\)，其中 \(\tau\) 是 \(k=1\) 的值。对单位 \(k\) 可换元。对非单位 \(k\)，原始性保证存在单位 \(v\equiv1\bmod f/(f,k)\) 且 \(\chi(v)\ne1\)，换元 \(r\mapsto vr\) 迫使和为零。对 \(k\) 求平方模和并用有限正交性给出 \(|\tau|=\sqrt f\)。于是

\[
\theta_\chi(t)=\epsilon_\chi t^{-1/2-a_0}\theta_{\bar\chi}(1/t),
\qquad \epsilon_\chi=\tau/(i^{a_0}\sqrt f),\qquad
\epsilon_\chi\epsilon_{\bar\chi}=1 .
\]

在实部大于 1 的半平面对 \(\theta_\chi-\delta\) 作 Mellin 积分，在 1 处分开，得到

\[
C(s,\chi)=\frac{\delta}{s(s-1)}+\frac12\int_1^\infty
\left[(\theta_\chi(t)-\delta)t^{(s+a_0)/2}
+\epsilon_\chi(\theta_{\bar\chi}(t)-\delta)t^{(1-s+a_0)/2}\right]\frac{dt}{t}.
\]

这给出整函数 \(\xi\) 及等式 \(\xi(s,\chi)=\epsilon_\chi\xi(1-s,\bar\chi)\)。在 \(|s-2|\le R\) 有 \(\log\max|\xi|=O_f(R\log R)\)，因为积分中去掉常数后的 theta 级数为 \(O_f(e^{-\pi t/f})\)，可取 \(t^{O(R)}e^{-\pi t/(2f)}\) 的最大值。

用到的 Gamma 性质也可直接验证。对 \(\Re z>0\)，
\(\int_0^m t^{z-1}(1-t/m)^m dt=m^z m!/[z(z+1)\cdots(z+m)]\)
在紧集上一致趋于 \(\Gamma(z)\)。取倒数整理得
\(1/\Gamma(z)=z e^{\gamma_E z}\prod_{j\ge1}(1+z/j)e^{-z/j}\)，其中
\(\gamma_E=\lim(\sum_{j=1}^m1/j-\log m)\)。乘积尾项在紧集上一致为 \(1+O(j^{-2})\) 的各因子之积，故倒数仅在非正整数有简单零点。取对数导数，记 \(D=\Gamma'/\Gamma\)，有
\[
 D(z)=\lim_{m\to\infty}\left(\log m-\sum_{j=0}^{m-1}(z+j)^{-1}\right),
\quad |D(z)-\log z|\le1/\Re z,\quad D(x)\le\log x\ (x>0).
\]
误差来自逐段比较和与积分，绝对值至多 \(\int_0^\infty(\Re z+t)^{-2}dt\)。递推为 \(D(z+1)=D(z)+1/z\)。

## 2　完成函数的零点

由唯一分解的 Euler 乘积，实部大于 1 时无零点。为兼容只陈述开条带的 GRH，补证边界。对 \(\sigma>1\)，
\[
 \zeta(\sigma)^3 |L(\sigma+it,\chi)|^4
      |L(\sigma+2it,\chi^2)|\ge1 .
\]
对 \(p\nmid f\) 逐素幂取对数即用到 \(3+4\cos u+\cos 2u=2(1+\cos u)^2\ge0\)，对 \(p\mid f\) 只剩 \(\zeta^3\) 的正贡献。非原始的 \(\chi^2\) 只增加有限 Euler 修正因子。若 \(1+it\) 是零点，令 \(\sigma\downarrow1\)，除非 \(t=0\) 且 \(\chi\) 为实角色，左边趋零。对于非主实角色，若 \(L(1,\chi)=0\)，则 \(\zeta(s)L(s,\chi)\) 为整函数。其级数系数 \(b_n=\sum_{d\mid n}\chi(d)\ge0\) 且 \(b_{m^2}\ge1\)，可逐素幂检验。在 2 处展开 Taylor 级数并代入 \(1/2\)，逐阶导数由绝对收敛级数给出，所有项同号，换序后得到有限值 \(\sum b_n n^{-1/2}\ge\sum_m1/m\)，矛盾。

函数方程处理左侧边界和外部，模 1 在 0 和 1 处由积分公式知 \(\xi\) 不为零。因而由题给 GRH，\(\xi\) 的零点全是 \(\rho=1/2+i\gamma\)。非主偶原始角色的 \(L\) 在 0 有一个简单平凡零点。

## 3　零点和与移线的合法性

写 \(F=\xi'/\xi\)。先说明足够好的方形轮廓存在，避免把未显式的零点计数常数带进最终不等式。取 \(R\) 大，置 \(z=s-2,\ b_\rho=\rho-2\)，选避开零点模长的 \(r\in[6R,7R]\)。在 \(|z|\le r\) 将 \(\xi(2+z)\) 除以全部盘内零点对应的因子
\[
B_b(z)=r(z-b)/(r^2-\bar b z)
\]
得无零函数 \(H\)，边界上模长不变。在同心半径 \(r'\in[2r,3r]\) 且边界避开零点的盘作同样处理，中心对数模长为 \(\log|\xi(2)|+\sum_{|b|<r'}\log(r'/|b|)\)，上界为 \(O_f(R\log R)\)。每个 \(|b|<r\) 贡献至少 \(\log2\)，故它们的数目为 \(O_f(R\log R)\)。

回到半径 \(r\) 的盘，取 \(A=O_f(R\log R)\) 为 \(\log|H|\) 的上界。正调和函数 \(A-\log|H|\) 的 Poisson 积分式在 \(|z|\le r/2\) 求导，核的梯度为 \(O(1/r)\)，边界平均为 \(A-\log|H(0)|\le A-\log|\xi(2)|\)。因此 \(|H'/H|=O_f(\log R)\)。每个 \(B_b'/B_b\) 中除 \(1/(z-b)\) 外的一项为 \(O(1/r)\)，得到
\[
F(s)=\sum_{|b_\rho|<r}\frac1{s-\rho}+O_f(\log R)
\qquad (|s-2|\le r/2).
\]
在 \([R,2R]\) 剔除距这些 \(|\gamma|\) 小于 \(R^{-2}\) 的区间，余长至少 \(R/2\)。每个 \(1/|T-|\gamma||\) 在余集上的积分为 \(O(\log R)\)，故可取 \(T\) 使其和为 \(O_f(\log^2R)\)。中心 \(1/2\)、两方向半边长均为 \(T\) 的方形在上述半径 \(r/2\) 的盘中（取 \(R\) 充分大）。水平边由所选 \(T\) 控制，竖直边每项至多 \(1/T\)，所以边界上 \(F=O_f(\log^2 R)\)。

在该方形上积 \(F(s)[(s-2)^{-1}-(s+1)^{-1}]\)，积分趋零，因为括号为 \(O(T^{-2})\)。由函数方程和共轭性，两个核极点的留数和为 \(2\Re F(2)\)。每个零点按重数贡献 \(-3/(9/4+\gamma^2)\)。因此对 \(K(s)=1/[(s+1)(s+2)]\) 有
\[
\sum_\rho |K(\rho)|\le\sum_\rho\frac1{9/4+\gamma^2}
=\frac23\Re F(2)\le\frac13\log f+1 .
\]
第一步用 \(|\rho+2|\ge|\rho+1|\)。末步在 2 取完成函数的对数导数，Gamma 项满足 \(D(1+a_0/2)\le\log(3/2)<\log\pi\)。模 1 的两项有理函数给 \(3/2\)，且 \(\zeta'/\zeta(2)<0\)。其他情形 \(|L'/L(2)|\le\sum_{n\ge2}(\log n)n^{-2}<1.03\)，取首项再积分即得。

## 4　带权素数和

由留数或直接 Mellin 反演，\((2\pi i)^{-1}\int_{(2)}u^{-s}K(s)ds=w(u)\)。将
\[
\frac1{2\pi i}\int_{(2)}-\frac{L'}{L}(s,\chi)X^s K(s)\,ds
=\sum_{n\le X}\Lambda(n)\chi(n)w(n/X)
\]
移至实部 \(-1/2\)。这里 \(\Lambda(p^j)=\log p\)，其余为零，展开来自 Euler 乘积。水平边取上节高度，Gamma 项由递推和第 1 节界为 \(O(\log T)\)，故水平积分消失。留数依次给 \(\delta X/6\)、\(-\sum_\rho X^\rho K(\rho)\)，另在非主偶角色时有 \(-1/2\)。

在左边 \(s=-1/2+it\)，函数方程给
\[
\frac{L'}{L}(s,\chi)=-\frac{L'}{L}(1-s,\bar\chi)-\log(f/\pi)
-\tfrac12[D((s+a_0)/2)+D((1-s+a_0)/2)] .
\]
首项的模长至多 \(\sum_{n\ge2}(\log n)n^{-3/2}<5\)，取首项再积分。Gamma 参数实部若为 \(-1/4\)，用递推上移一次，代价至多 4。其余参数的实部至少 \(1/4\)。第 1 节的界给每个 \(D\) 的模长至多 \(\log(2+|t|)+9\)，故全式至多 \(\log f+16+\log(2+|t|)\)。又 \(|K|\le(1/4+t^2)^{-1}\)，后者除以 \(2\pi\) 后在实轴积分为 1。用 \(\log(2+|t|)\le\log3+\max(0,\log|t|)\) 积分，额外项小于 2。左边积分因而至多 \((\log f+18)/\sqrt X\)。

恢复模 \(q\) 时，遗漏的每个 \(p\mid q\) 各次幂总权至多 \(L/4\)，合计至多 \(L^2/(4\log2)\)。在单位群取角色正交平均，只有主角色贡献主项，其余误差按绝对值平均。删去高次素幂的代价至多 \(L\sqrt X/4\)，因为底数至多 \(\sqrt X\)，每个底数至多贡献 \(L/4\)。再删去 \(p\mid X\) 和 \(p=X-1\) 的代价至多 \(L/2\)。合计误差至多
\[
 \sqrt X(L/3+1)+\tfrac12+(L+18)/\sqrt X
 +L^2/(4\log2)+L\sqrt X/4+L/2
 < L\sqrt X.
\]
最后一式除以 \(L\sqrt X\) 后，除常数外各项在 \(L\ge42.8\) 递减，代入左端点即可。这样得到 (AP)，包括 \(q=1\)。
