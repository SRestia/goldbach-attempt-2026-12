# 平方根附近的除数和在补数素数权下的绝对一阶矩

## 结论

采用任务书给定的 GRH。这里只需要它对普通素数计数的推论

$$
\vartheta(x)=\sum_{p\le x}\log p=x+O(\sqrt x\log^2(2x)).
$$

该推论亦见本目录 [r2_window.md](./r2_window.md) 第 4 节取模数一并剥离真素数幂。本稿没有查阅外部文献。

设 $X$ 为充分大的偶数，$L=\log X$，$L_2=\log L$，并令

$$
\eta=\frac{3-2\sqrt2}{2}>0,\qquad L^{-1}\le\delta\le\tfrac12.
$$

令 $f$ 是定义在实线上的连续函数，支撑在 $[-1,1]$，其分布二阶导数为有限符号测度。则

$$
\boxed{\displaystyle
\sum_{X/2\le n<X}\Lambda(X-n)
\left|\sum_{d\mid n}\mu(d)\,\delta
 f\!\left(\frac{1-2\log d/\log n}{\delta}\right)\right|
\ll_f \frac{X}{L}\,\delta^\eta L_2^6.}\tag{1}
$$

取 $\delta=L^{-1/4}$，右边为 $o(X/L)$。固定 $\delta$ 时保留 $L_2^6$ 损失。绝对值放在整个除数和之外。

**折角核。** 令 $t_+=\max(t,0)$，$\psi$ 为支撑在 $[-1,1]$ 的光滑函数，在 $[-1/2,1/2]$ 恒等于一。则 $f(t)=t_+\psi(t)$ 满足上面的条件。其分布二阶导数为

$$
f''=\delta_0+\mathbf1_{t>0}(2\psi'(t)+t\psi''(t))\,dt,
$$

其中 $\delta_0$ 是零点处的单位点质量。证明中保留这个点质量，不要求 $f$ 在零点有经典导数。特别地，取 $x=1-2\log d/\log n$ 时，

$$
\log n\cdot\delta f(x/\delta)=\big(\log(n/d^2)\big)_+\,\psi(x/\delta).
$$

所以由 (1)，平方根硬截断中带这个局部权的整段除数和，乘补数的 $\Lambda$ 后取绝对一阶矩，至多为 $O_f(X\delta^\eta L_2^6)$。

## 1. 连续单纯形估计

对 $r\ge1$，记 $\Delta_r=\{a_i>0,\ \sum_{i=1}^r a_i=1\}$。积分中的 $da$ 是 $da_1\cdots da_{r-1}$，最后一个坐标由和为一确定。$r=1$ 按单点质量一计算。记 $\epsilon_i(S)=1-2\mathbf1_{i\in S}$。对

$$
4/5\le b\le1,\qquad |c|\le 1/5,\qquad 0<\delta\le1/2
$$

定义

$$
A_r(a;b,c)=\delta\sum_{S\subseteq [r]}(-1)^{|S|}
 f\!\left(\frac{c+b\sum_i\epsilon_i(S)a_i}{\delta}\right).
$$

将证明一致估计

$$
\sum_{r\ge1}\frac1{r!}\int_{\Delta_r}|A_r(a;b,c)|
\frac{da}{\prod_i a_i}\ll_f\delta^\eta .\tag{2}
$$

偏移 $c$ 是为了容纳离散问题中的全部小素因子。没有奇偶性限制。

### 1.1 径向扩张和折角的傅里叶处理

令 $\rho=\delta/b$，$h(y)=f(y+c/\delta)$。于是 $\rho\asymp\delta$，且 $h(y)\,dy$ 与 $h''$ 的支撑都在 $|\rho y|\le7/8$ 内，两测度的全变差只依赖 $f$。由分布二阶导为有限测度，$f$ 的一阶弱导数可取为有界变差函数，故 $f$ 是 Lipschitz 的。例如将 $f''$ 从负无穷累积得到的有界函数正是 $f'$ 的一个代表，常数由左侧支撑外的零值确定。

取 $x_i=s a_i$，$1\le s=\sum_i x_i\le2$，则

$$
\prod_i\frac{dx_i}{x_i}=\frac{ds}{s}\frac{da}{\prod_i a_i}.
$$

因此 (2) 中每个单纯形积分都等于对这个厚壳上 $|A_r(x/s;b,c)|$ 的乘积测度积分除以 $\log 2$。

使用 $\widehat h(u)=\int h(y)e^{-iuy}\,dy$。由

$$
\widehat h(u)=-u^{-2}\int e^{-iuy}\,dh''(y)\qquad(u\ne0)
$$

和 $h$ 可积，$\widehat h$ 绝对可积。傅里叶反演在每一点成立，包括折角。换元 $u=st$ 得

$$
A_r(x/s;b,c)=\frac{\delta}{2\pi}\int_{\mathbb R}
s\widehat h(st)\prod_{i=1}^r 2i\sin(t x_i/\rho)\,dt .
$$

分为低频 $|t|\le1$ 和 $T<|t|\le2T$，其中 $T=1,2,4,\ldots$。高频带上用

$$
s\widehat h(st)=-s^{-1}t^{-2}\int e^{-isty}\,dh''(y).
$$

低频用 $s\int e^{-isty}h(y)\,dy$。每一带中，$s$ 或 $s^{-1}$ 可在该带的 $t$ 积分外取绝对值，均至多为二。相位 $e^{-isty}$ 仍须保留。因 $s=\sum_i x_i$，它精确分解为 $\prod_i e^{-ityx_i}$。

对 $y$ 应用积分三角不等式后，只需对各带一致估计

$$
H_r(x)=\int_{\mathcal I_T} B(t)
\prod_{i=1}^r\left(2i\sin(t x_i/\rho)\,e^{-ityx_i}\right)\,dt,
$$

其中高频 $B(t)=t^{-2}$，低频取 $T=1,\ B(t)=1$。故总有 $|t|\le2T$ 且 $|B(t)|\le T^{-2}$。这一写法已经把折角处的点质量包含在对 $y$ 的积分内。

### 1.2 微小因子及平方和

把非负的 $|H_r|$ 积分从厚壳扩大至 $(0,2]^r$，并允许添上 $r=0$ 的项。取

$$
w(x)=\min(1,Tx/\rho),\qquad z>1/2 .
$$

对所有 $r,x$ 一起使用柯西不等式，得到

$$
\begin{aligned}
\sum_{r\ge0}\frac1{r!}\int_{(0,2]^r}|H_r(x)|\prod_i\frac{dx_i}{x_i}
&\le (J_1 J_2)^{1/2},\\
J_1&=\exp\left(z^{-1}\int_0^2w(x)\frac{dx}{x}\right)
=\exp\left(z^{-1}(1+\log(2T/\rho))\right),\\
J_2&=\sum_{r\ge0}\frac{z^r}{r!}\int_{(0,2]^r}
|H_r(x)|^2\prod_i\frac{dx_i}{x_iw(x_i)} .
\end{aligned}
$$

展开平方，先对 $x_i$ 积分再求和，有

$$
J_2=\int_{\mathcal I_T}\int_{\mathcal I_T}
B(t)\overline{B(u)}\,\exp(z K(t,u))\,dt\,du,
$$

$$
K(t,u)=\int_0^2
4\sin(tx/\rho)\sin(ux/\rho)e^{-i(t-u)yx}\frac{dx}{xw(x)}.
$$

在 $0<x\le\rho/T$ 上，即使先取绝对值也有

$$
\int_0^{\rho/T}16(Tx/\rho)^2\frac{dx}{x(Tx/\rho)}=16 .
$$

余下部分的绝对积分为 $O(\log(2T/\rho))$。因此对固定 $T,\rho$ 一切换序皆由绝对收敛保证。这说明每一频带使用自己的 $w$ 可以控制任意多个微小因子。

### 1.3 保留符号得到频率差的节省

在 $x\ge\rho/T$ 的部分，$\Re K$ 的被积因子除去 $dx/x$ 后为

$$
\sum_{\pm}\cos\big((t-u)(1/\rho\pm y)x\big)
-\sum_{\pm}\cos\big(((t+u)/\rho\pm(t-u)y)x\big).
$$

对任意实数 $v$ 有一致公式

$$
\int_{\rho/T}^2\cos(vx)\frac{dx}{x}
=\log^+\!\left(\frac T\rho\min(2,1/|v|)\right)+O(1),
$$

其中 $v=0$ 时取最小值为二。对 $|v|x\le1$ 用 $\cos(vx)=1+O(v^2x^2)$，余下部分分部积分一次即可。故带负号的两项对上界只需付出常数。带正号的两项频率绝对值至少为 $|t-u|/(8\rho)$，这是使用 $|\rho y|\le7/8$ 的位置。合并得

$$
\Re K(t,u)\le2\log\left(\frac{C T}{\rho+|t-u|}\right)+O(1).
$$

这里先求和再估计 $\Re K$，没有对 $K$ 中的每一项取绝对值。于是

$$
J_2\ll_z T^{-4}\int_{|t|,|u|\le2T}
\left(\frac{T}{\rho+|t-u|}\right)^{2z}dt\,du
\ll_z T^{-3+2z}\rho^{1-2z}.
$$

恢复外面的 $\delta$ 及测度全变差后，每带贡献至多

$$
\ll_{f,z}\delta\,(T/\rho)^{1/(2z)}
T^{(-3+2z)/2}\rho^{(1-2z)/2}.
$$

取 $z=1/\sqrt2$，此式为 $O_f((\delta/T)^\eta)$。二进频带之和收敛，证明 (2)。

## 2. 离散化前的例外项

令

$$
W=\exp(L_2^2),\qquad Z=X^{1/L_2},\qquad \Delta=L^{-10}.
$$

写 $q=q(n)=\prod_{p\le W}p^{v_p(n)}$。先剥离以下整数。

- $q>X^{1/10}$。
- $n$ 的全部素因子都不超过 $Z$。
- 存在 $p>W$ 使 $p^2\mid n$。
- $X-n\le X^{1/4}$，或 $X-n$ 是指数至少为二的素数幂，或是整除 $X$ 的素数。

它们合计的个数对任意固定 $A>0$ 均为 $O_A(XL^{-A})$。后两类由 $O(X/W)$ 和 $O(X^{1/4}+\sqrt X L+L)$ 直接得到。前两类用

$$
\sum_{\substack{d>X^\gamma\\p\mid d\Rightarrow p\le V}}\frac1d
\le X^{-\gamma\lambda}\prod_{p\le V}(1-p^{-1+\lambda})^{-1}.
$$

第一类取 $d=q$，以 $X/d$ 控制倍数个数，取 $\gamma=1/10,\ V=W,\ \lambda=1/\log W$。第二类取 $d=n$，因 $n\ge X/2>X^{1/2}$，可取 $\gamma=1/2,\ V=Z,\ \lambda=(\log L_2)/(2\log Z)$。两次 Euler 积的对数均为 $O(L_2+\sqrt{L_2}\log L_2)$。这由

$$
p^\lambda-1\le \lambda e^{\lambda\log V}\log p,\quad
\sum_{p\le V}\frac1p\ll\log\log(3V),\quad
\sum_{p\le V}\frac{\log p}{p}\ll\log(2V)
$$

可见，后二式由素数计数分部求和得到。两个负指数分别为 $-L/(10L_2^2)$ 和 $-L_2\log L_2/4$，因此确实节省任意固定对数幂。

每个整数的除数和绝对值至多 $\|f\|_\infty 2^{\omega(n)}$。由 $\Lambda\le L$、$2^{\omega(n)}\le\tau(n)$、$\sum_{n\le X}\tau(n)^2\ll XL^3$ 和柯西不等式，例外项的总贡献可以取为 $O_f(XL^{-8})$。这里 $\tau(n)^2\le\tau_4(n)$，$\tau_4$ 数有序四因子分解，其总和可用三次调和求和估计。

余下有贡献的整数可写成

$$
n=q p_1\cdots p_r,\qquad p_i>W\text{ 为不同素数},\qquad
\max_i p_i>Z,\qquad q\le X^{1/10}.
$$

此时 $X-n$ 是大于 $X^{1/4}$ 且不整除 $X$ 的素数，所以 $(n,X)=1$。大素因子的每一种顺序均计入，随后除以 $r!$。

## 3. 对数小格中的素数测度

把 $v=\log p>\log W$ 按宽度 $\Delta$ 分成左开右闭的格子 $J=(\log P,\log P+\Delta]$。只考虑与 $p\le X$ 相交的格子。对每格都由 $\vartheta$ 的估计及分部求和得到

$$
\sum_{\log p\in J}\frac1p
=\int_J\frac{dv}{v}+O(P^{-1/2}\log P)
\le (1+O(L^{-3}))\int_J\frac{dv}{v}.\tag{3}
$$

相对误差成立是因为 $P\ge\exp(L_2^2)$，而 $\int_J dv/v\asymp\Delta/\log P$。必须在普通格中保留趋于一的乘数，固定的大于一的常数不能对所有 $r$ 个坐标重复使用。

选一个指定格满足 $P\ge Ze^{-\Delta}$。对固定整数 $1\le m\le X,\ (m,X)=1$，有

$$
\sum_{\substack{\log p\in J\\ p,\ X-mp\ {\rm prime}\\ X-mp>X^{1/4}}}
\frac{\log(X-mp)}p
\ll L_2^2\int_J\frac{dv}{v}.\tag{4}
$$

以下说明筛上界及其一致性。设区间长度 $H=P(e^\Delta-1)$，筛限 $z=P^{1/5}$，对区间中的整数 $a$ 筛 $a(X-ma)$。目标的两个素数都大于 $z$。模素数 $\ell$ 的禁类数 $\nu_\ell$ 在 $\ell\mid mX$ 时等于一，其余等于二。特别地 $\nu_2=1$。对平方自由 $d$ 令

$$
g(d)=\prod_{\ell\mid d}\nu_\ell/\ell,\qquad
h(d)=\prod_{\ell\mid d}\frac{\nu_\ell}{\ell-\nu_\ell},
\qquad G(z)=\sum_{d\le z}^{\rm sf}h(d).
$$

上标 $\rm sf$ 表示只取平方自由数。在目标计数的上界中使用
$\sum_a(\sum_{d\mid a(X-ma),\ d\le z}^{\rm sf}\lambda_d)^2$。选择

$$
\lambda_d=\frac{\mu(d)}{G(z)}
\prod_{\ell\mid d}(1+h(\ell))
\sum_{\substack{s\le z/d\\(s,d)=1}}^{\rm sf}h(s).
$$

可见 $\lambda_1=1,\ |\lambda_d|\le1$，因为分子绝对值展开后每项都是 $G(z)$ 的不同项。由有限反演，$\sum_{d\le z,\ r\mid d}^{\rm sf}\lambda_d g(d)=\mu(r)h(r)/G(z)$。故主项为

$$
H\sum_{d,e}\lambda_d\lambda_e g([d,e])
=H\sum_r h(r)^{-1}\left(\sum_{r\mid d}\lambda_dg(d)\right)^2
=H/G(z).
$$

同余类计数总误差 $\ll\sum_{d,e\le z}2^{\omega([d,e])}\ll z^2\log^2(2z)$。

以 $\nu_2=1$、其余 $\nu_\ell=2$ 为参考局部参数。参考和 $G_0(z)\asymp\log^2 z$，因为相应 $\mu^2 h$ 是 $\tau(n)/n$ 与一个绝对可和积性函数的卷积。卷积商的局部生成函数是 $(1+h(\ell)t)(1-t/\ell)^2$，各非常数项系数对 $\ell>2$ 为 $O(\ell^{-2})$，在 $t=1$ 的总乘积严格为正。配合 $\sum_{n\le u}\tau(n)/n=\tfrac12\log^2u+O(\log(2u))$ 即得。若将一个奇素数处的禁类数从二降为一，把截断和写成 $A+h(\ell)B$，其中 $0\le B\le A$，可知新旧和之比至少是 $(\ell-2)/(\ell-1)$。从而

$$
G(z)\gg \frac{\log^2 z}{\prod_{\ell\mid mX,\ \ell>2}(\ell-1)/(\ell-2)}
\gg \frac{\log^2 P}{L_2}.
$$

最后一步将素因子在 $L^2$ 处分开。较小者的乘积至多为常数倍 $\prod_{\ell\le L^2}(1-1/\ell)^{-1}\ll L_2$。这个上界由 $\sum_{\ell\le t}1/\ell=\log\log t+O(1)$ 得到，后式可由 $\vartheta$ 的给定估计分部求和。较大者用 $\sum_{\ell\mid mX}\log\ell\le2L$ 即可。

这里 $z^2\log^2(2z)\ll P^{2/5}L^2=o(H/\log^2 P)$，因为 $P\ge Ze^{-\Delta}$。目标计数因此 $\ll H L_2/\log^2 P$。乘上每项的上界 $L/P$，再用 $L/\log P\le 2L_2$，即得 (4)。补数 $\Lambda$ 的对数正是在此处被双线性筛的第二个对数吸收。

## 4. 将格子合成薄壳

对固定 $q$ 和 $d_0\mid q$，记 $v_i=\log p_i$，

$$
F_{q,d_0}(\mathbf v)=\delta\sum_{S\subseteq[r]}(-1)^{|S|}
f\!\left(\frac{\log q-2\log d_0+\sum_i\epsilon_i(S)v_i}
                 {\delta(\log q+\sum_i v_i)}\right).
$$

原除数和精确等于 $\sum_{d_0\mid q}\mu(d_0)F_{q,d_0}(\mathbf v)$。理由是 $p_i$ 不同且均不整除 $q$。这里只对小因子端 $d_0$ 使用三角不等式，大素因子端仍保留全部交替符号。

一个乘积格 $\mathcal J=J_1\times\cdots\times J_r$ 称为相关格，当且仅当其中存在一组上述未剥离的有序素因子，具有指定的 $q$ 和 $X/2\le n<X$。在这种格子上

$$
L-1\le\log q+\sum_i v_i\le L+1,
$$

因为 $r\le L/\log W$ 且 $r\Delta=o(1)$。固定 $S$ 时，分式除去 $\delta$ 的部分是线性式与正线性式之比，分子的绝对值不超过分母。其每个坐标偏导数绝对值至多 $2/(L-1)$。利用 $x\mapsto\delta f(x/\delta)$ 的一致 Lipschitz 常数，格内有

$$
\left|F_{q,d_0}(\mathbf v)\right|
\le \inf_{\mathcal J}|F_{q,d_0}|+O_f(2^r\Delta).
$$

把误差乘 $|\mu(d_0)|$ 求和，再对真实的 $n$ 求和，总损失至多

$$
\ll_f \Delta L\sum_{n\le X}2^{\omega(n)}
\ll_f X L^2\Delta .
$$

对每个相关格，选下端点最大的坐标为指定坐标，并列时选下标最小者。此选择只依赖整个格子，不依赖格内的素数取值，也不需要把所有可能的指定坐标再相加。所选格满足 $P\ge Ze^{-\Delta}$。用 $1\le X/n=X/(q\prod p_i)$，先固定其他素数，令 $m=q\prod_{i\ne j}p_i$，只需考虑 $m\le X$ 且 $(m,X)=1$ 的情形。在指定坐标用 (4) 后，其他坐标的剩余限制均可去掉，再逐坐标用 (3)。由 $(1+O(L^{-3}))^{r-1}=O(1)$，该格全体有序素数组的补数权之和至多

$$
\ll \frac{X L_2^2}{q}\prod_i\int_{J_i}\frac{dv_i}{v_i}.
$$

将这个上界乘以 $\inf_{\mathcal J}|F_{q,d_0}|$，再用格上的相应积分压住。固定 $r$ 的不同有序乘积格互不重叠，故合计后可把区域扩大至整个薄壳

$$
\mathcal A_{q,r}=\left\{\mathbf v>0:L-1\le\log q+\sum_i v_i\le L+1\right\}.
$$

至此 (1) 的左边除去 $O_f(XL^{-8})$ 的误差，至多为常数倍

$$
X L_2^2\sum_{\substack{q\le X^{1/10}\\p\mid q\Rightarrow p\le W}}
\frac1q\sum_{d_0\mid q}|\mu(d_0)|
\sum_{r\ge1}\frac1{r!}\int_{\mathcal A_{q,r}}
|F_{q,d_0}(\mathbf v)|\prod_i\frac{dv_i}{v_i}.
$$

**这里保留一个完整的 $1/\log X$。** 令 $s=\sum_i v_i$，$a_i=v_i/s$。则

$$
\prod_i\frac{dv_i}{v_i}=\frac{ds}{s}\frac{da}{\prod_i a_i},
\quad b=\frac{s}{\log q+s},\quad c=\frac{\log q-2\log d_0}{\log q+s}.
$$

薄壳中 $s\in[L-1-\log q,L+1-\log q]$，故 $s\asymp L$，$b\ge4/5$，$|c|\le1/5$。固定 $q,d_0,s$ 时，$b,c$ 与 $r$ 无关，且 $F_{q,d_0}=A_r(a;b,c)$。先按 (2) 在单纯形上完成全部 $r$ 的求和，再积 $s$，得

$$
\sum_{r\ge1}\frac1{r!}\int_{\mathcal A_{q,r}}
|F_{q,d_0}|\prod_i\frac{dv_i}{v_i}
\ll_f \delta^\eta
\int_{L-1-\log q}^{L+1-\log q}\frac{ds}{s}
\ll_f \frac{\delta^\eta}{L}.
$$

小因子端的剩余和至多为

$$
\sum_{q:\ p\mid q\Rightarrow p\le W}\frac{2^{\omega(q)}}q
=\prod_{p\le W}\left(1+\frac{2}{p-1}\right)
\ll (\log W)^2=L_2^4.
$$

合并为 $O_f(X\delta^\eta L_2^6/L)$，两处 $O_f(XL^{-8})$ 误差在 $\delta\ge L^{-1}$ 下均可吸收，(1) 得证。

## 5. 使用范围

证明也可对 $X^{1/2}\le M\le X$ 把求和范围换成 $M/2\le n<M$，右端的 $X$ 换成 $M$，仍取 $L=\log X$。此时在第 2 至第 4 节中用 $\log M$ 确定格宽、光滑数门槛和壳半径，$1\le X/n$ 改为 $1\le M/n$。补数为真素数幂的例外在短块中应另算。对 $M\le X/2$，平方数在 $[X-M,X]$ 中有 $O(1+M/\sqrt X)$ 个，三次及更高幂总共 $O(X^{1/3}L)$ 个。对 $M>X/2$ 仍有 $O(\sqrt X L)$ 个，故所有这些例外均可吸收。筛上界中仍有 $\log X/\log P\ll L_2$，且 $(m,X)=1$ 的处理不变。由二进分块及 $n<X^{1/2}$ 的平凡估计，(1) 也成立于 $2\le n<X$。这只处理截断附近的绝对误差，不估计其余除数范围中的带符号配对主项。

## 6. 固定带宽后再取极限

记

$$
C_2=\prod_{\ell>2,\ \ell\ {\rm prime}}\left(1-\frac1{(\ell-1)^2}\right),
\qquad
\mathfrak S(X)=2C_2\prod_{\substack{\ell\mid X\\\ell>2,\ \ell\ {\rm prime}}}
\frac{\ell-1}{\ell-2}.
$$

仍取 $L^{-1}\le\delta\le1/2$。对 (1) 的左端，即使将求和区间扩大到 $2\le n<X$，也有另一上界

$$
\boxed{\displaystyle
\ll_f \frac{X\mathfrak S(X)}{L}
\left(\delta^\eta\log(2/\delta)+L^{-\eta}L_2^{6+2\eta}\right).}\tag{5}
$$

因此对任意固定 $0<\epsilon<\eta$，也可写成 $O_{f,\epsilon}(X\mathfrak S(X)\delta^{\eta-\epsilon}/L)$。这个估计适合先固定 $\delta$，再令 $X\to\infty$，最后令 $\delta\downarrow0$。

### 6.1 两个连续估计

若在 (2) 的和中每项再乘 $r$，所得上界为

$$
\ll_f\delta^\eta\log(2/\delta).\tag{6}
$$

事实上，把 $r$ 放到柯西的第一因子，令 $\lambda=z^{-1}(1+\log(2T/\rho))$，此时 $J_1$ 从 $e^\lambda$ 变为 $(\lambda^2+\lambda)e^\lambda$。每带只多出 $O(1+\log(T/\delta))$，按二进频带求和即得 (6)。

另一个估计是，对于 $c,c'\in[-1/5,1/5]$，

$$
\sum_{r\ge1}\frac1{r!}\int_{\Delta_r}
 |A_r(a;b,c)-A_r(a;b,c')|\frac{da}{\prod_i a_i}
\ll_f \min(\delta,|c-c'|)^\eta .\tag{7}
$$

为证明它，在第 1.1 节的傅里叶表示中，把两个平移写作共同的 $\widehat f(st)$ 乘以

$$
e^{istc/\delta}-e^{istc'/\delta}
=\frac{ist(c-c')}{\delta}
 \int_0^1 e^{ist(c'+v(c-c'))/\delta}\,dv .
$$

每个中间平移仍在规定范围内，故第 1.3 节的估计一致有效。$s\le2$，额外的 $t$ 使 $B(t)$ 增至至多 $2T$ 倍。与直接对两项分别估计取较小值，得到每一带的贡献

$$
\ll_f (\delta/T)^\eta \min(1,T|c-c'|/\delta).
$$

利用 $0<\eta<1$，在 $T=\delta/|c-c'|$ 两侧分开求和，得 (7)。若 $c=c'$，结论直接成立。整个过程使用同一个 $f''$，允许其中有零点处的原子。

### 6.2 对小素因子保留一次消去

对 $q>1$，指定一个 $p\mid q$。原先对 $d_0\mid q$ 的除数和可写为

$$
\sum_{\substack{d_0\mid q\\p\nmid d_0}}\mu(d_0)
\big(F_{q,d_0}(\mathbf v)-F_{q,pd_0}(\mathbf v)\big).
$$

即便 $p^2\mid q$ 该式仍正确，因为含 $p^2$ 的指标系数为零。在第 4 节中对这个差的绝对值取格内下确界，Lipschitz 误差只多一个常数。径向还原后，两个偏移之差为

$$
\frac{2\log p}{\log q+s}\ll \frac{L_2^2}{L}.
$$

故原有的 $q>1$ 部分用 (7) 后至多

$$
\ll_f \frac{X}{L} L_2^6 (L_2^2/L)^\eta .
$$

### 6.3 没有小素因子时改进指定格的代价

若 $q=1$，第 3 节中的 $m$ 只含大于 $W$ 的素因子，故

$$
\prod_{\ell\mid mX,\ \ell>2,\ \ell\ {\rm prime}}
\frac{\ell-1}{\ell-2}\ll\mathfrak S(X)\exp(O(r/W))
\ll \mathfrak S(X).
$$

指定最大格的下端点满足 $\log P\ge (L-\log 2)/r-\Delta$，所以 $L/\log P\ll r$。由 (4) 的证明，指定格支付的因子由 $O(L_2^2)$ 改为 $O(r\mathfrak S(X))$。在第 4 节最后一步使用 (6)，$q=1$ 的贡献至多

$$
\ll_f \frac{X\mathfrak S(X)}{L}\delta^\eta\log(2/\delta).
$$

二进分块时仍有 $\log M\asymp L$，所有常数一致。配合 $\mathfrak S(X)\ge 2C_2>0$ 就得到 (5)。

### 6.4 对硬截断的直接含义

取本文开头的 $f(t)=t_+\psi(t)$，设

$$
\begin{aligned}
W_1(n)&=\sum_{d\mid n}\mu(d)\big(\log(n/d^2)\big)_+,\\
W_{1,\delta}(n)&=\sum_{d\mid n}\mu(d)\big(\log(n/d^2)\big)_+
\left(1-\psi\!\left(\frac{1-2\log d/\log n}{\delta}\right)\right).
\end{aligned}
$$

$W_{1,\delta}$ 只用 $d<n^{1/2-\delta/4}$ 的项。由 (5) 和 $\log n\le L$，

$$
\limsup_{\substack{X\to\infty\\X\ {\rm even}}}
\frac{\sum_{2\le n<X}\Lambda(X-n)|W_1(n)-W_{1,\delta}(n)|}
     {X\mathfrak S(X)}
\ll_\psi \delta^\eta\log(2/\delta).\tag{8}
$$

分子内还可以任意限制 $n$，或给绝对值内的差乘上模不超过一的系数。因此要使该归一化误差小于预先给定的正数，只需选择一次固定的 $\delta>0$ 并取充分大偶数 $X$。这里保留了光滑过渡，未声称可以把过渡函数再换成带跳跃的不连续指示。

## 7. 整个硬截断的最小素因子限制

对整数 $n\ge2$ 记 $P^-(n)$ 为最小素因子。还有以下单独的推论。在 $L^{-1}\le\kappa\le1/4$ 时，

$$
\sum_{\substack{2\le n<X\\P^-(n)\le X^\kappa}}
\Lambda(X-n)|W_1(n)|
\ll X\mathfrak S(X)\left(\kappa^\eta\log(2/\kappa)
                         +L^{-\eta}L_2^{6+2\eta}\right).\tag{9}
$$

这里的 $W_1$ 包括整个平方根以下的硬截断。为证明 (9)，取固定光滑 $\chi$ 支撑于 $[-2,2]$，在 $[-1,1]$ 恒等于一，令 $f_0(t)=t_+\chi(t)$，使用 $\delta=1$。原始除数参数总在 $[-1,1]$ 内，故此核给出 $W_1(n)/\log n$。

需要先验证第 1 节在扩大支撑后适用。现有 $1\le\rho=1/b\le5/4$，正余弦项可能在 $1\pm\rho y=0$ 处退化。第 1.3 节的余弦积分公式直接给出

$$
\Re K(t,u)
\le 2\log\frac{C T}{1+|t-u|}
+\sum_{\pm}\log^+\frac{1}{|1\pm\rho y|}+O(1).
$$

所以取平方根后的附加因子至多为

$$
\prod_\pm\max(1,|1\pm\rho y|^{-z/2}).
$$

在 $z=1/\sqrt2$ 时，两处奇性均可积。$f_0$ 及 $f_0''$ 的绝对连续部分有界且紧支撑，平移后全都在固定紧区间内。唯一的点质量平移到 $y=-c$，满足 $|\rho c|\le1/4$，不在退化点附近。因此对 $y$ 积分后，每一频带仍有 $O(T^{-\eta})$ 的代价，(7) 的平移差证明也同样有效。由此可沿用第 6.2 节处理所有 $q>1$ 的项。

对于 $q=1$，只保留有样本满足 $P^-(n)\le X^\kappa$ 的相关格。放大到整个格后，$\min_i v_i\le\kappa L+\Delta$。在 $M/2\le n<M$ 且 $M\ge X^{1/2}$ 的分块内，$\sum_i v_i\ge L/2-1$，故单纯形中 $\min_i a_i\le3\kappa$。做第 1.1 节的径向扩张后，仍有 $\min_i x_i\le6\kappa$。在柯西不等式中把这个限制与第 6.3 节的 $r$ 因子一起放进 $J_1$。记

$$
\lambda=z^{-1}\int_0^2 w(x)\frac{dx}{x},\qquad
\lambda_0=z^{-1}\int_0^{\min(2,6\kappa)}w(x)\frac{dx}{x}\ll \kappa T .
$$

若不加最小因子限制，含 $r^2$ 的指数和为 $(\lambda^2+\lambda)e^\lambda$。若对可能较小的坐标作并集上界，所得指数和至多为 $\lambda_0(\lambda^2+3\lambda+1)e^\lambda$，因为可以指定一个小坐标再对其余坐标求和。取较小值后，每带的贡献是

$$
\ll T^{-\eta}(1+\log T)\min(1,\sqrt{\kappa T}).
$$

在 $T=1/\kappa$ 两侧求和得 $O(\kappa^\eta\log(2/\kappa))$，这里用了 $\eta<1/2$。最后按第 4 至第 6 节离散化、二进分块并乘回 $\log n$ 即得 (9)。推论只控制带有较小素因子的部分，并未给出粗糙数部分的带符号估计。

## 8. 硬截断本身的统一上界和阈值移动

为避免与本稿既有的 $W_1$ 记号混淆，记

$$
H_\varepsilon(n)=\sum_{d\mid n}\mu(d)
\big(\log(n/d^2)-\varepsilon\log n\big)_+,\qquad 0\le\varepsilon\le1/2.
$$

于是 $H_0=W_1$，$H_\varepsilon$ 的非零项只用 $d<n^{(1-\varepsilon)/2}$。下式对全部这些 $\varepsilon$ 一致成立，

$$
\boxed{\displaystyle
\sum_{2\le n<X}\Lambda(X-n)|H_\varepsilon(n)|
\ll \mathfrak S(X)X.}\tag{10}
$$

特别地，$\sum_{2\le n<X}\Lambda(X-n)|W_1(n)|\ll\mathfrak S(X)X$。对两阈值 $\varepsilon,\varepsilon'\in[0,1/2]$，令 $h=|\varepsilon-\varepsilon'|>0$，还有

$$
\frac{1}{X\mathfrak S(X)}
\sum_{2\le n<X}\Lambda(X-n)|H_\varepsilon(n)-H_{\varepsilon'}(n)|
\ll h^\eta\log(2/h)+L^{-\eta}L_2^{6+2\eta}.\tag{11}
$$

证明时仍取第 7 节的 $f_0$ 和 $\delta=1$。由于 $-1\le 1-2\log d/\log n\le1$，在这个区间内 $f_0(t-\varepsilon)=(t-\varepsilon)_+$。只需将第 7 节中的偏移 $c$ 改成 $c-\varepsilon$。所有中间偏移也在 $[-7/10,1/5]$。相应的点质量距两处退化点均有固定余量，因为

$$
\rho|c-\varepsilon|\le(5/4)(7/10)=7/8.
$$

绝对连续部分则仍由第 7 节的可积因子控制。故第 6.2 节的小素因子消去对 $H_\varepsilon$ 一致有效，每个阈值的 $q>1$ 部分在归一化后都至多为 $O(L^{-\eta}L_2^{6+2\eta})$。$q=1$ 部分的每带代价含第 6.3 节的 $r$，合计为 $O(\sum_T T^{-\eta}(1+\log T))=O(1)$，这就证明 (10)。

对两阈值的差，$q>1$ 部分用上述逐阈值估计相加。在 $q=1$ 部分对平移差用第 6.1 节的相位恒等式，连同 $r$ 的代价，每带至多为

$$
O\left(T^{-\eta}(1+\log T)\min(1,Th)\right).
$$

在 $T=1/h$ 两侧求和，得 $O(h^\eta\log(2/h))$。在进入连续积分前，按第 4 节对两个平移的差取格内下确界，误差仍由一致的 Lipschitz 界给出。二进分块后乘回 $\log n\le L$，证明 (11)。

取 $\varepsilon'=0$，对任意固定 $0<\varepsilon\le1/2$ 有

$$
\boxed{\displaystyle
\limsup_{\substack{X\to\infty\\X\ {\rm even}}}
\frac{\sum_{2\le n<X}\Lambda(X-n)|W_1(n)-H_\varepsilon(n)|}
     {X\mathfrak S(X)}
\ll \varepsilon^\eta\log(2/\varepsilon).}\tag{12}
$$

这给出直接移动硬截断阈值的估计，并保留两个截断之间的三角形权差。移动时同时改变了阈值以内各项的线性权。只将原权在较小阈值处直接截断会引入跳跃，不能直接套用 (12)。

还有一个一致的平方自由化推论。若 $n$ 不是平方自由数，则在每个二进块上，或存在 $p>W$ 使 $p^2\mid n$，或有小素因子部分 $q>1$。前者属于第 2 节的例外项，后者已由第 6.2 节的差分估计控制。两处估计对本节的平移核一致成立，故

$$
\sup_{0\le\varepsilon\le1/2}
\sum_{\substack{2\le n<X\\\mu(n)=0}}\Lambda(X-n)|H_\varepsilon(n)|
\ll X L^{-\eta}L_2^{6+2\eta}=o(X).
$$
