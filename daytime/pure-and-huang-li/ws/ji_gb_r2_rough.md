# 第二轮延伸　把中心相关限制到固定个数的素因子

本文件延续 ji_gb_r2_central.md 的记号和 GRH 假设。以下为独立推导，仍需外部复核。

## 1. 待证界与用途

令 $P^-(n)$ 为最小素因子，$P^-(1)=+\infty$。设 $\gamma=(3-2\sqrt2)/2$。以下推导对每个固定 $0<\delta<1/10$ 有
\[
 \limsup_{\substack{X\to\infty\\2\mid X}}
 \frac{\sum_{a+b=X,\ P^-(ab)\le X^\delta}|U(a)U(b)|}{X\mathfrak S(X)}
 \ll \delta^\gamma. \tag{1}
\]
隐常数与 $\delta$ 无关。$C$ 在每个整数上等于 $U$ 或 0，故该界也适用于 $C$。

于是对每个固定 $\delta$，
\[
 [\Lambda,\Lambda]_X=
 \sum_{\substack{a+b=X\\P^-(ab)>X^\delta\\
                 a,b\text{ 平方自由}\\\omega(a),\omega(b)\text{ 为正偶数}}}
 U(a)U(b)
 + O(\delta^\gamma X\mathfrak S(X))+o_\delta(X\mathfrak S(X)). \tag{2}
\]
这里舍去有大平方因子的整数代价为 $o_\delta(X)$，因为这部分只有 $O(X^{1-\delta})$ 个整数且 $\tau(n)=O_\epsilon(n^\epsilon)$。固定 $\delta$ 后每端至多 $\lfloor1/\delta\rfloor$ 个素因子。这是一个有限种素因子个数的充分目标，尚未得到右端有符号和的正下界。

## 2. 分解尺度，保留绝对常数

记 $L=\log X$。去掉 $a,b<X/L^{1000}$ 的任一情形、任一 $r(n)=n/\operatorname{rad}(n)>L^{1000}$、任一端有大于 $X^{1/1000}$ 的素数幂 $p^j\mid n$ 且 $j\ge2$ 的情形。与前一文件 2.1 节同法，这些部分总计 $o(X)$。再去掉对 $z_*=\exp(L/(\log L)^2)$ 有 $h_{z_*}(n)>X^{1/100}$ 的任一情形，其中 $h_y(n)$ 是 $n$ 的 $y$-光滑部分。由前一文件 3 节的 Rankin 估计，这部分对数幂任意节省。以下分拆均在保留集内。

取足够大的绝对常数 $J_0$。检查两端的 $y$-光滑部分。从 $y=\exp(L/J_0)$ 往下降，若已有 $h_y(a),h_y(b)\le X^{1/100}$，取该 $y$。否则在使较大者最后越过 $X^{1/100}$ 的那个素数 $p$ 处取 $y=p$，包括该素数。由于每次跳跃的因子不超过 $X^{1/1000}$，两端的光滑部分都至多 $X^{11/1000}$，至少一端大于 $X^{1/100}$。越界时 $p>z_*$。

把 $y$ 按 $z\le y\le z^2$ 分组，其中 $z=\exp Z$、$Z=L/J$，$J=2^i J_0$，$i\ge0$。每个分拆只选一个组，$J\le 2(\log L)^2$。对某一组，两端都可写成
$n=h R_0$，其中 $h=h_y(n)\le X^{11/1000}$，$h$ 的素因子至多 $z^2$，$R_0$ 的素因子大于 $z$。求上界时不用枚举 $y$，只枚举 $h$，把 $R_0$ 的要求放宽到 $z$-粗糙。原分解中 $h$ 与 $R_0$ 互素。放宽只在取绝对值后进行。若 $J>J_0$，可指定一端有 $h>X^{1/100}$，按两种可能分别估计。

把 $x_+$ 在 $-L\le x\le L$ 上分成二进尺度函数 $\psi_w(x)$，$w=1,2,4,\ldots,\le 2L$。$w=1$ 是 $x_+$ 在原点附近的紧支撑截断，其余为 $w\psi(x/w)$，固定的 $\psi$ 光滑，支撑在 $[1/2,2]$。可以取一函数 $\theta$，在 $(-\infty,1]$ 取 1，在 $[2,\infty)$ 取 0，用 $x_+\theta(x)$ 及 $x(\theta(x/w)-\theta(2x/w))$ 望远镜相加。要求 $\psi$ 的 Fourier 变换有 $O(\exp(-b\sqrt{|\tau|}))$ 界。取 $\theta$ 为在 $(1,2)$ 上密度正比于 $\exp(-1/(x-1)-1/(2-x))$ 的尾积分即可。对该密度在半径为到端点距离的固定小倍数的圆盘上用 Cauchy 导数界，得第 $j$ 阶导数为 $O(C^{j+1}(j!)^2)$，分部积分 $j\asymp\sqrt{|\tau|}$ 次可得上述界。

定义
\[
 U_w(n)=\sum_{d\mid n}\mu(d)\psi_w(R(n)-2\log d).
\]
对 $w=1$ 用上述原点截断；若使用从 $w=2$ 开始的倍增序列，则这些函数之和为 $U$。在当前的 $J$ 组内令
\[
 T_w(n)=\prod_{\substack{p\mid n\\p\le z}}t_w(p),\qquad
 t_w(p)=
 \begin{cases}
 (w/\log p)^{1/4},&\log p\le w,\\
 1/c,&\log p>w,\qquad c=\sqrt2 .
 \end{cases}
\]
这是为两端分别选取的 Cauchy 权重。$w,v$ 两个尺度对应的乘积和，用下式和交换两端后的相应式的几何平均估计
\[
 \sum_{a+b=X} U_w(a)^2 T_w(a)/T_v(b). \tag{3}
\]
这里与下文的求和均可带当前筛选条件。若有一端 $h>X^{1/100}$，只在它作为平方端的那个式子中使用此条件。最小素因子限制也作同样处理。

## 3. 光滑部分的能量界

写 $a=hR_0$，把 $d$ 写成 $sr$，$s\mid h,\ r\mid R_0$。令
\[
 H_{w,h}(u)=\sum_{s\mid h}\mu(s)\psi_w(u-2\log s).
\]
对整数指标 $j\ge0$，令 $B_h(j)$ 为 $|H_{w,h}(u)|$ 在
$[L-2j-2000\log L-2,L-2j]$ 内的上确界。这里省略了 $w$ 下标。则
\[
 |U_w(a)|\le\sum_{r\mid R_0,\ r\le\sqrt X} B_h(\lfloor\log r\rfloor).
\]
记
$V_h=\int_\mathbb R (|H_{w,h}|^2+w^2|H'_{w,h}|^2)\,du$。
长度为 $w$ 的区间上用一维微积分基本定理即得
\[
 \sum_j B_h(j)^2\ll(1+\log L/w)V_h,\qquad
 B_h(0)^2\ll V_h/w. \tag{4}
\]
后一式可用整个实线上的不等式。若 $B_h(0)\ne0$，由 $h\le X^{11/1000}$ 和核的支撑必有 $w\gg L$。

置
\[
 Q_v(h)=\prod_{p\mid h}(1+C_0/p)
 \prod_{\substack{p\mid(h,X)\\ w_v<p\le z}}c,\qquad w_v=\exp v ,
\]
其中 $C_0$ 是足够大的绝对常数。以下用 $D_*$ 表示一项允许的损失。当 $\min(w,v)\ge(\log L)^2$ 时可取 $D_*=1$，否则可取 $D_*=(1+\log L)^{O(1)}$。有
\[
 \sum_{\substack{h\ge1\\P^+(h)\le z^2}}
 \frac{Q_v(h)T_w(h)}{h}\, h^{1/Z} V_h
 \ll D_* w^3 (1+Z/w)^{2/c}. \tag{5}
\]
若另要求 $h$ 有素因子 $\le e^r$ 且 $1\le r\le \min(w,Z)$，式 (5) 可再乘 $(r/w)^{7/4}$。

下面证明 (5)。对 $w>1$，由 Parseval 及 $\tau=w\xi$ 换元，$V_h$ 是常数倍的
\[
 w^3\int(1+\tau^2)|\widehat\psi(\tau)|^2
 \prod_{p\mid h}|1-\exp(2i\tau\log p/w)|^2\,d\tau .
\]
$w=1$ 时使用相应的核，其 Fourier 变换为 $O((1+|\tau|)^{-2})$。对 $h$ 求和，欧拉因子的增量是
\[
 \frac{Q_v(p)T_w(p)}{p^{1-1/Z}-1}
 \left|1-\exp(2i\tau\log p/w)\right|^2
\]
（对 $z<p\le z^2$ 用 $T_w(p)=1$）。在 $\log p\le\min(w,Z)$ 的部分，其和为 $O((1+|\tau|)^{1/4})$，由
$\min(4,4|\tau|^2\log^2p/w^2)$ 在 $\log p=w/(1+|\tau|)$ 处分开求和即可。若要标记一个 $\log p\le r$ 的素因子，提取一个增量的代价至多 $O(|\tau|^2(r/w)^{7/4})$，由同一估计得到。$w=1$ 时所要求的加强属于平凡情形，可不提取。$Z<\log p\le2Z$ 的部分代价 $O(1)$。

当 $w<\log p\le Z$ 时，先忽略 $Q_v(p)$ 与 $p^{1/Z}$ 的修正。乘积的对数上界为
\[
 (2/c)\log(Z/w)+O(1)
 -(2/c)\sum_{e^w<p\le z}\frac{\cos(2\tau\log p/w)}p .
\]
余弦和下界为 $-O(1+\log\log(3+|\tau|))$。为见此，分开 $\log p\le C\log(3+|\tau|)$ 的部分，用素数调和和；其余部分用 GRH 的素数计数误差 $O(x^{1/2}\log^5(2x))$ 作部分求和，取 $C$ 足够大后误差有界，主项是 $\int\cos(tu)\,du/u$ 在正区间上的积分，其下界为绝对常数。$p^{1/Z}$ 的修正由 $\sum_{p\le z}\log p/p=O(Z)$ 给出常数损失。$Q_v(p)$ 中 $1+C_0/p$ 的修正也只给常数；额外的 $c$ 仅涉及 $p\mid X,\ p>e^v$，在 $v\ge(\log L)^2$ 时总损失有界，其他情形为 $(1+\log L)^{O(1)}$。上述估计足够与 Fourier 衰减一起积分，给出 (5)。

## 4. 带权粗糙变量筛

在一个长度尺度为 $M\ge X^{1/5}$ 的区间内，$x$ 为 $z$-粗糙数，$b=X-Ax>0$，$A=h$ 乘以若干 $z$-粗糙数，且 $h_z(b)\le X^{11/1000}$。则
\[
 \sum_x \frac1{T_v(b)}
 \ll \frac{M}{Z^2}(1+Z/v)^c\,\mathfrak S(X) Q_v(h). \tag{6}
\]
这里保留了 $\mathfrak S(X)$，不把它放宽为对数损失。

先说明本节用的初等上界筛。对每个 $3<p\le z$ 排除 $\nu(p)\le2$ 个剩余类。长度 $M'$ 的区间内未被排除点的数量至多
$O(M'\prod(1-\nu(p)/p)+z^{6A_0})$，其中 $A_0$ 是足够大的固定常数。略过 $\nu(p)=0$ 的素数。对由这些素数组成的平方自由数取积性 $g(p)=\nu(p)/p$ 与 $l(p)=g(p)/(1-g(p))$。令 $D_0=z^{A_0}$。对各点取命中模数 $d\le D_0$ 的系数 $\theta_d$ 之和的平方，取 $\theta_1=1$，得到未排除点的上界。主项二次型为
\[
 \sum_{d,e}\theta_d\theta_e g([d,e])
 =\sum_{r\le D_0} \frac1{l(r)}
    \left(\sum_{r\mid d,\ d\le D_0}\theta_d g(d)\right)^2 .
\]
令括号为 $\mu(r)l(r)/\sum_{s\le D_0}l(s)$，由倍数反演得到 $\theta_1=1$、$|\theta_d|\le1/g(d)\le d$，二次型为 $1/\sum_{s\le D_0}l(s)$。在 $l$ 的全乘积中 $\log s$ 的加权均值为 $\sum g(p)\log p\ll Z$，故 $A_0$ 充分大时截断保留至少一半。每组模数的剩余类误差至多 $[d,e]$，总误差 $O(D_0^6)$。这证明上界。另对任意尺度 $M'\ge z/\exp(1)$ 的单个粗糙变量，只筛至 $z^{1/(20A_0)}$ 即给 $O(M'/Z)$ 的上界。取 $J_0$ 足够大，使 (6) 中最长变量在下述进程上都能支付上述筛余项。

为证 (6)，记 $\beta_p=1/t_v(p)$。若 $p\mid A$ 且 $p\le z$，则 $p\mid h$。这些位置至多付出 $\prod_{p\mid(h,X),\,p>\exp v,\,p\le z}c$。对 $p\nmid A$ 且 $p\mid X$，$p$ 不可能整除 $b$。对其他素数，若 $\beta_p\le1$，除了必须排除 $x=0\bmod p$，还独立地以概率 $1-\beta_p$ 排除 $x=X/A\bmod p$。在上界筛中取期望，普通局部因子因而变为 $1-(2-\beta_p)/p$。

若 $\beta_p>1$，展开 $\prod_{p\mid b,\ \beta_p>1}(1+(\beta_p-1))$，得到模数 $e\le X^{11/1000}$ 的非负和。先在 $x=X/A\bmod e$ 上计数再施加其余筛。$p\mid e$ 时不用筛掉 0，付出相应的 $1/(1-1/p)$ 因子。把主项中的 $e$ 和放宽到全部平方自由子集，局部因子变为
$(1-1/p)(1+(\beta_p-1)/(p-1))=1-(2-\beta_p)/p$。余项按 $O(X^{11/1000}z^{6A_0})$ 支付。$p=2,3$ 可直接放弃，至多影响常数。$p\mid X$ 时少筛一个剩余类，额外乘积至多为常数倍的 $\prod_{p\mid X}(1-1/p)^{-1}\ll\mathfrak S(X)$，因为各素数的二阶差异可和。$p\mid h$ 时对应代价吸收到 $Q_v(h)$。

最后
$\sum_{p\le z}\beta_p/p\le c\log^+(Z/v)+O(1)$，这是把 $\log p\le v$ 的部分按 $\log p$ 的二进区间求和得到的。故普通局部乘积至多为 $O(Z^{-2}(1+Z/v)^c)$。这证明 (6)。

## 5. 合并尺度与最小素因子

对 (3) 展开两份粗糙除数，记作 $gu,gu'$，$a=hguu'k$，四变量均粗糙。用前一文件 3.4 节的单位对数分格。由于 $a\ge X/L^{1000}$ 且 $h\le X^{11/1000}$，至少一个非 1 变量的尺度超过 $X^{1/5}$。对它用 (6)，其余非 1 变量用普通粗糙数上界。若非 1 变量个数为 $b_0$，固定格子的代价至多
\[
 \ll (X/h)e^{-s} Z^{-b_0-1}(1+Z/v)^c
       \mathfrak S(X) Q_v(h),\qquad s=\lfloor\log(X/a)\rfloor .
\]
这里 $s$ 与格子约束相容，计数时可放宽长度到整个格子。

四、三个非 1 变量时，分别付出 $O(L^2)$、$O(L)$ 乘以式 (4) 的平方和。两个非 1 变量时，除前一文件已处理的两种外，可能有一个原始除数为 1。此时 $B_h(0)\sum B_h(j)\ll V_h$，因为若非零则 $w\gg L$，再用 (4)。若仅一个非 1 变量，它只能是 $k$，两个原始除数都是 1，此时 $B_h(0)^2\ll V_h/L$。故对 $s$ 作几何求和后，各种情况均可用
\[
 \ll \frac{X}{h}\mathfrak S(X)\, Q_v(h)
       J^{O(1)} L^{-3}(1+Z/v)^c (1+\log L/w) V_h
\]
控制。乘以 $T_w(h)$ 后对 $h$ 求和。式 (5) 的 $h^{1/Z}$ 使得当这端有 $h>X^{1/100}$ 时可多得 $\exp(-J/100)$。将 (3) 与交换后的配对式取几何平均，若 $J>J_0$ 就有 $\exp(-J/200)$，因此对 $J$ 的求和可吸收所有固定次的 $J$。

写 $\eta=7/8$，$r=\delta L$。若要求 $a$ 有素因子 $\le\exp r$，且 $r\le\min(w,Z)$，它必然进入 $h$，式 (5) 在取几何平均后给出 $(r/w)^\eta$。若 $Z<r<w$，可用 $1\le J^\eta(r/w)^\eta$，多余的 $J$ 幂仍可吸收。用 $w,v\le2L$ 及 $Z\le L$ 得
\[
 \sum_{\substack{a+b=X\\P^-(a)\le e^r}} |U_w(a)U_v(b)|
 \ll X\mathfrak S(X) D_*
     (w/L)^\gamma(v/L)^\gamma
     \min(1,(r/w)^\eta)
\]
对保留分拆成立。指数由 $(3-2/c-c)/2=\gamma$ 得到。$\min(w,v)<(\log L)^2$ 的所有项，即便计入 $D_*$，总计也为 $o(X\mathfrak S(X))$。其余项的 $D_*=1$。由于 $\gamma>0$ 且 $\eta>\gamma$，两次二进求和的结果为 $O(\delta^\gamma)$。交换端点再加上原先舍去的例外集即得 (1)。

## 6. 仍未解决的点

(2) 中所有被保留的整数都为两个或更多个不同大素数之积。两端均恰好有两个素因子时权重为正，不能把四个及以上素因子的交叉项删去。$\delta\to0$ 的误差控制也不能用于把 $\delta$ 直接增大至 $1/4$。本文没有证明这些正负项合并后仍有统一正下界。

## 7. 加强为带有素因子个数权重的估计

令 $g=\exp(1/1000)$，$\gamma_g=(3-c-2g^2/c)/2>0$。对 $2\le s,t\le3$，以上证明还给出
\[
 \sum_{a+b=X}g^{\omega(a)+\omega(b)}|U_s(a)U_t(b)|
 \ll X\mathfrak S(X), \tag{9}
\]
以及当 $L^{-1/2}\le\delta<1/10$ 时，在同一和中加条件 $P^-(ab)\le X^\delta$ 后，
\[
 \ll X\mathfrak S(X)(\delta^{\gamma_g}+L^{-\gamma_g+o(1)}). \tag{10}
\]

这里列出修改细节。$U_s$ 是前一文件第 5 节的 $U_s$，故本文件中的 $U$ 即 $U_2$。
* 在核中把 $R(n)-2\log d$ 的系数 2 改为 $s$ 或 $t$，在 $H_{w,h}$、$B_h(j)$ 和 Fourier 核中作对应改变。参数在紧区间内，仍有原支撑上界 $d\le\sqrt X$。小频率与大频率的所有常数可以一致选取。
* 例外集上用 $g^{\omega(n)}\le\tau(n)$。单端权重至多 $O(L\tau(n)^2)$，四次方平均为 $O(L^{259})$，平方满因子和短端点的例外估计依然有余量。
* 在 (3) 的平方端再乘 $g^{2\omega(a)}$，交换后的另一式乘 $g^{2\omega(b)}$。由 $\omega(R_0)\le J$，平方端损失至多 $g^{2J}g^{2\omega(h)}$。第一项在 $J>J_0$ 的组中由 $\exp(-J/200)$ 吸收，因为 $2\log g<1/200$。第二项只把 (5) 的指数 $2/c$ 改成 $2g^2/c$。小频率部分和标记一个小素因子的部分仍然只改变常数。
* 以 $\gamma_g$ 替代 $\gamma$ 完成二进求和。小尺度的 $D_*$ 至多额外贡献 $L^{-\gamma_g+o(1)}$。不作任何素因子标记即为 (9)。标记一个 $\log p\le\delta L$ 的素因子即为 (10)，这里的 $\delta$ 也可以依赖于 $X$。

因此把两侧不同素因子数之和限制到 $K$ 以下的绝对误差至多
$O(g^{-K}X\mathfrak S(X))$。这也适用于 $C_s,C_t$，因为 $U_s$ 在素数幂处恰等于 $\Lambda$，其余地方 $C_s=U_s$。

## 8. 每个充分大的偶数的一个正下界

取 $s=2+\Delta$，其中 $0<\Delta\le1$。前一文件 (8) 和 (9)、(10) 给出
\[
\begin{split}
 &\sum_{\substack{a+b=X,\ P^-(ab)> X^\delta\\
                   a,b\text{ 平方自由合数}\\
                   \omega(a)\text{ 偶},\ \omega(a)+\omega(b)\le K}}
 C_2(a)C_{2+\Delta}(b)\\
 &\qquad\ge \mathfrak S(X)X\left(\Delta-
 O\left(\delta^{\gamma_g}+g^{-K}+L^{-\gamma_g+o(1)}\right)\right).
 \tag{11}
\end{split}
\]
当 $\delta\ge L^{-1/2}$ 时，去掉平方因子的代价仍可忽略。确实，保留的 $\delta$-粗糙整数若含平方因子，则有某个 $p>X^\delta$ 满足 $p^2\mid n$，其数目为 $O(X^{1-\delta})$。此处不用逐点 $X^\epsilon$ 界，用约数矩与 Cauchy 不等式，代价为 $O(X^{1-\delta/2} L^{O(1)})$。

固定 $\Delta>0$，先取充分小的固定 $\delta$，再取充分大的固定 $K$，即可让右端至少为 $\Delta\mathfrak S(X)X/2$。每个配对的绝对权重至多 $2^K L^2$。故对所有充分大偶数，正权重的这类有序合数配对至少有
\[
 \gg_\Delta \mathfrak S(X) X/L^2 .
\]
此处第一端是偶数种大素数的平方自由积，第二端至少两种大素数，总个数有一个绝对上限（固定 $\Delta$ 后）。结论没有要求第二端为偶数种。

另有一个随 $X$ 靠近临界点的版本。任给 $0<\epsilon<1$，取 $\alpha>0$ 小到
$2\alpha/\gamma_g<1/2$ 且
$\alpha(1+2\log2/\log g)<\epsilon$。取
\[
 \Delta=L^{-\alpha},\qquad
 \delta=L^{-2\alpha/\gamma_g},\qquad
 K=\lceil(2\alpha/\log g)\log L\rceil .
\]
则 (11) 右侧至少为 $\Delta \mathfrak S(X)X/2$，从而正权重配对数为
$\gg_\epsilon \mathfrak S(X) X/L^{2+\epsilon}$。$\Delta$ 趋于零，但 (11) 的已知正主项也趋于零。因而这个估计仍不能在 $\Delta=0$ 时使用。
