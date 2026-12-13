# 只查大整数乘数的两素数相关

本稿以 r2_quadratic.md 的 (2) 为起点。使用任务书给定的 GRH，没有查阅外部资料。目的在于把未证输入改为一条不筛乘数、允许超额坏点、也不取任何固定小斜率的估计。给出该估计的算术平均起点及数值检验，未给出逐个中心的证明。

## 1　量与定理

令 \(P(q)=1_{q\ \mathrm{prime}}\log q\)，在非正整数处定义为零。记 \(L=\log N\)，
\[
 \mathfrak S(v)=\prod_{\ell\mid v}(1-1/\ell)^{-1}
 \prod_{\ell\nmid v}(1-1/(\ell-1)^2),\quad
 s_N(m)=1_{(m,N)=1}\mathfrak S(Nm),\qquad T=N\mathfrak S(N)/2.
\]
乘积按素数取。对每个整数 \(m\ge\sqrt N\)，定义
\[
 Y_m=\frac{N}{2m},\qquad
 C_m(N)=\sum_{Y_m\le p<2Y_m,\ p\ {\rm prime}}
                      (\log p)P(N-mp).
\]
这里和以下 \(N\) 均为充分大的偶数。\(C_m\) 只数两条一次式 \(p,N-mp\) 的素数值，\(m\) 遍历全部整数。它不含 \(m=1\)。其中 \(N-mp\) 一定不是目标配对的端点，但因子 \(p\) 可能恰好是另一对的小端。两个素数本身从不相加成 \(N\)。

记 \(0<\kappa<1/3\) 固定，量
\[
 E_\kappa(N)=\frac1T
       \sum_{\sqrt N\le m\le N^{1-\kappa}}
        (C_m(N)-\tfrac76 Y_m s_N(m))_+ .                           \tag{1}
\]
以下两件事在给定的 GRH 下可证，\(X\to\infty\)，\(I_X=(X/2,X]\cap2\mathbb Z\)。

* 对每个充分大 \(N\)，无序配对数满足
\[
 \boxed{\displaystyle
 r(N)\ge \frac{T}{L^2}
       \left(0.04846-4 E_\kappa(N)
                       -O(\kappa^\eta\log(2/\kappa))-o_\kappa(1)\right),}
             \qquad \eta=3/2-\sqrt2 .                              \tag{2}
\]
* 大整数乘数的超额满足
\[
           \boxed{\displaystyle
  \sum_{N\in I_X} E_\kappa(N)\ \ll_\kappa X^{1-\kappa+o(1)}.}        \tag{3}
\]
后者是普通整数乘数的总均方估计的推论，还能控制从不筛去负偏差的均方量，见第 4 节。

**未证条件。** 一种完全明确的选择是
\[
 \lim_{\kappa\downarrow0}\limsup_{\substack{N\to\infty\\2\mid N}}
                          E_\kappa(N)\le 1/100 .                   \tag{4}
\]
每行是非负项的和，对 \(\kappa\) 单调，故外极限存在于扩充实数中。由 (2)，先固定 \(\kappa\) 令 \(N\) 趋大，再令 \(\kappa\downarrow0\)，(4) 给出
\[
       r(N)\ge (0.00846-o(1))\,\frac{N\mathfrak S(N)}{2\log^2 N}
                      \quad\text{对全部充分大偶数}.                \tag{5}
\]
也可以只要求对某个充分小的固定 \(\kappa\) 成立，牺牲任意预定的小余量。没有证明 (4)。虽然这些检验没有在算式里筛选 \(m\) 的素因子个数，(4) 与 (2) 合用仍强于配对存在性。

## 2　为什么两个合数层都能用同一批乘数

沿用 r2_quadratic.md 中 \(\Delta_i,v_i,U_i\) 的记号。对
\(n=p_1\cdots p_i,\ p_1<\cdots<p_i,\ i=2,3\)，取 \(p=p_1,\ m=n/p\)。令 \(a_l=\log p_l/\log n\)。则
\[
  (\log n)v_i(\mathbf a)=(\log p)w_i(\mathbf a),\qquad
  0\le w_i=v_i/a_1\le4.
\]
二因子时 \(w_2=4a_2\)，三因子时 \(w_3\le8a_2\le4\)。
按该文式 (9) 的证明，所有 \(p\le N^\kappa\) 项的总量除以 \(T\) 为
\(O(\kappa^\eta\log(2/\kappa))+o(1)\)。余下 \(m\le N^{1-\kappa}\)。
为完整使用 \(Y_m\le p<2Y_m\)，进一步只保留
\[
    \sqrt N\le m\le N^{1-\kappa},\qquad P^-(m)>N/m.               \tag{6}
\]
损失为 \(o_\kappa(T)\)。说明如下。若 \(m<\sqrt N\)，则三因子情形不可能，二因子时两素数的对数坐标差为 \(O(1/L)\)。若 \(P^-(m)\le N/m\)，则 \(p_1<p_2\le2p_1\)，也给出 \(a_2-a_1\ll1/L\)。用 r2_quadratic.md 式 (7) 在固定粗糙区域中先给一条固定宽度条带的上界，取连续分段线性上包络，再令带宽趋零。因为粗糙区域内 \(d\nu_i\) 有界且超平面零测，得到所述损失。

在 (6) 中，二因子只取 \(m\) 为素数，三因子只取 \(m\) 为不同两素数之积，故两种乘数不重叠。用 \(\log N\) 代替 \(\log n\)，用 \(\log(N/m)\) 代替 \(\log p\)，就给出只依赖 \(m,N\) 的 \(w_i^*(m)\in[0,4]\)，在整个区间内与 \(w_i\) 相差 \(O_\kappa(1/L)\)。这里可把 \(p\ge N^\kappa\) 的限制在扩展后的区间退至 \(N^{\kappa/2}\)，因为 \(Y_m\ge N^\kappa/2\)。故所有 \(C_m\) 在实际所取的两类乘数上的总量为 \(O_\kappa(T)\)，用该文式 (7) 取常数权即可。于是
\[
 U_2+U_3\ \le\ \tfrac76 T^{-1}
         \sum_{m\ \mathrm{如上}}w_i^*(m)Y_m s_N(m)
       +4E_\kappa(N)+O(\kappa^\eta\log(2/\kappa))+o_\kappa(1).
                                                                    \tag{7}
\]
关键是取正部后可将乘数放大到全部整数，且两层总计只付一次代价。

因 \(m\) 只含至多两个大于 \(N^\kappa\) 的素因子，\(s_N(m)\le(1+o_\kappa(1))\mathfrak S(N)\)。故第一个和除以 \(T\) 至多为
\[
 \sum_{m\ \mathrm{如上}}\frac{w_i^*(m)}m+o_\kappa(1)
 \ \le\ \sum_{i=2,3}\int_{\Delta_i}v_i\,d\nu_i+o_\kappa(1)
                  =2+4\log2-\pi^2/6+o_\kappa(1).
\]
中间的不等式可将 \(p_2,\ldots,p_i\) 按 \(\log p_l/L\) 分成固定小格，用
\(\sum_{N^u<p\le N^v}1/p\to\log(v/u)\)。剩下 \(a_1=1-\sum_{l\ge2}a_l\)。
排序域上测度为 \(\prod_{l\ge2}da_l/a_l\)，被积量 \(v_i/a_1\) 恰好补全分母。去掉排序后用 \(1/i!\)，扩大到完整单纯形只增加非负积分。固定 \(\kappa\) 时各边界为零测，重复素数也无影响。由 r2_quadratic.md 式 (2) 和该文末的有理数常数即得 (2)。

## 3　完整整数乘数的区间均方

下式对任意固定 \(\delta>0\)，
\(X^{1/2}/3\le M\le X^{1-\delta},\ Y=X/M\) 成立。对每个 \(m\in(M,2M]\) 以及 \(N\in I_X\)，令 \(\mathcal J\) 取遍 \([Y/8,Y]\) 内的区间，允许任意端点，求和时要求 \(mp<N\)。先为记号清楚，把上确界只限于区间内所有实数 \(t\) 均满足 \(mt<N\) 的情形。记
\[
 D_{m,N}(\mathcal J)=
     \sum_{\substack{p\in\mathcal J\\p\ {\rm prime}}}
        (\log p) P(N-mp)-|\mathcal J|\,s_N(m),
 \qquad Q=\left\lfloor\frac{\min(Y,X^{1/3})}{32}\right\rfloor .
\]
其中 \(|\mathcal J|\) 是实长度。则
\[
 \boxed{\displaystyle
 \sum_{N\in I_X}\sum_{M<m\le2M}\sup_{\mathcal J}
               |D_{m,N}(\mathcal J)|^2
       \ll_\delta X^{2+o(1)}\,Y/Q .}                              \tag{8}
\]
当 \(Y\le X^{1/3}\) 时右端为 \(X^{2+o(1)}\)。对任意 \(m,N\)，\(Y_m\ge Y/8,\ 2Y_m\le Y\)，所需的半开区间适用。

### 3.1　频率估计

用 r2_progressions.md 的 \(B_Q(n)=\sum_{q\le Q}\mu(q)c_q(n)/\varphi(q)\)，设 \(R(n)=P(n)-B_Q(n)\) 限在 \([1,X]\) 外取零。用
\(e(t)=\exp(2\pi i t)\)，\(\widehat R(\alpha)=\sum_n R(n)e(n\alpha)\)。
有
\[
      \int_0^1|\widehat R|^2\ll X^{1+o(1)}.                       \tag{9}
\]
这由 \(B_Q(n)\ll X^{o(1)}\) 及 Parseval 得到。
对既约 \(a/q,\ q\le Q,\ \alpha=a/q+\beta,\ |q\beta|\le2Q/X\)，记
\(D=q(1+X|\beta|)\le3Q\)。则
\[
                 |\widehat R(\alpha)|\ll \sqrt{XD}X^{o(1)}.        \tag{10}
\]
由 r2_progressions.md 第 2 节的 GRH 指数和公式，\(P\) 的主频率与 \(B_Q\) 中对应项抵消，余项至多
\(\sqrt{XD}X^{o(1)}\)。其他分母 \(d\le Q\) 的频率距此至少 \(1/(2qd)\)，因为 \(2Q^2/X=o(1)\)。按各分母的几何和计，总共 \(O(qQ X^{o(1)})\)。因 \(qQ^2\le Q^3\le X\)，该项也在 (10) 内。

将 \([Y/8,Y]\) 的整数分为普通二进段，可以用更大一个二次幂长的区间补零。固定其中一级，段集合记为 \(\mathcal B\)。记
\[
 F(\alpha)=\sum_{M<m\le2M}\sum_{J\in\mathcal B}
      \left|\sum_{p\in J}(\log p)e(mp\alpha)\right|^2 .
\]
当 \(|\alpha-b/d|\le1/d^2,\ (b,d)=1\)，有
\[
          F(\alpha)\ll (1+M/d)(Y+d)Y X^{o(1)}.                   \tag{11}
\]
事实上，把 \(m\) 划成长度至多 \(d/2\) 的段，每段内 \(m\alpha\) 圆周距离至少 \(1/(2d)\)。\(d=1,2\) 用单点段。对每个 \(J\) 的多项式在这些点上作采样。围绕各点取半径 \(1/(8d)\) 的不交区间，用该区间内平方模的平均加上平方模导数的绝对积分控制点值。求和及柯西、Parseval 给出上界
\(O((d+Y)\sum_{p\in J}\log^2 p)\)，对不交的 \(J\) 相加得 (11)。

在 (10) 的弧外，由抽屉原理取 \(d\le\lfloor X/Q\rfloor\) 且 \(\|d\alpha\|\le1/\lfloor X/Q\rfloor\)，约分后仍有 \(d>Q\)，且满足 (11) 的精度。于是
\(F\ll X^{1+o(1)}Y/Q\)，因为 (11) 除以 \(XY\) 后的四项为 \(1/M, d/X,1/d,1/Y\) 的量级。因此 (9) 给出弧外 \(\int|\widehat R|^2F\ll X^{2+o(1)}Y/Q\)。

弧内有 \(F\ll X^{1+o(1)}Y/D\)。若 \(X|\beta|\le1\)，用 \(d=q\) 即可。否则再由抽屉原理取既约 \(b/d\)，分母
\(d\le\lfloor 4/(q|\beta|)\rfloor\)，且
\(|d\alpha-b|\le1/\lfloor4/(q|\beta|)\rfloor\le q|\beta|/3\)。
它不能为 \(a/q\)。故
\[
             1\le |da-bq|\le dq|\beta|+q^2|\beta|/3 .
\]
末项为 \(o(1)\)，所以 \(d\asymp1/(q|\beta|)\asymp X/D\)，且满足 (11) 的精度。用 \(D\le3Q,\ D^2\ll X,\ D\ll M,Y\) 即得所需上界。配合 (10)，弧内被积函数至多 \(X^{2+o(1)}Y\)。总弧长 \(O(Q^2/X)\ll1/Q\)。综上
\[
                       \int|\widehat R|^2 F\ll X^{2+o(1)}Y/Q.
\]
对每个段用 Parseval，\(N\) 求和先扩大至所有整数。每个可变区间都由各级至多两个段拼成，用柯西添 \(O(\log^2 X)\) 后，(8) 中把 \(D_{m,N}\) 换成 \(\sum_{p\in\mathcal J}(\log p)R(N-mp)\) 的式子得证。

### 3.2　主频率的平均误差

现在把 \(B_Q\) 的部分还原为 \(s_N(m)\)。取 \(J=[Y/8,Y]\)，先对固定 \(|u|\le X^5\) 加上乘法扭曲，令 \(t_J=\sum_{n\in J\cap\mathbb Z} n^{-iu}\)。对 \(d\le Q\) 平方自由，\(g=(d,m),\ h=d/g\)，有
\[
 \sum_{a\bmod d}^{*}
 \left|\sum_{p\in J}(\log p)p^{-iu}e(-amp/d)-
             t_J\mu(h)/\varphi(h)\right|^2
                  \ll d\,Y X^{o(1)}.                              \tag{12}
\]
星号为单位群。事实上每个 \(p>Q\)，故为单位。先按模 \(h\) 的可逆类统计 \((\log p)p^{-iu}\) 的和，减去每类 \(t_J/\varphi(h)\)。其平方和由乘法特征正交及每个特征的 GRH 扭曲区间误差 \(\sqrt Y X^{o(1)}\) 控制在 \(Y X^{o(1)}\) 内。\(h=1\) 同样成立。加性变换后对全部频率的平方和乘 \(h\)，只取单位频率时不增加。每个被取的频率在模 \(d\) 至多重复 \(\varphi(g)\) 次，得 (12)。

这里非主特征直接用 r2_progressions.md 式 (13)。对主特征需要
\(\sum_{p\in J}(\log p)p^{-iu}=t_J+O(\sqrt Y X^{o(1)})\)。
在该文移线证明中改用
\(-\zeta'(s+iu)/\zeta(s+iu)-\zeta(s+iu)\)，其极点留数相消。对 \((s-1)\zeta(s)/(s+1)\) 取解析对数，和该文一样用三圆定理及内点导数估计，得到在 \(1/2+\epsilon\le\Re s\le2\) 上该差为 \((2+|\Im s+u|)^{o_\epsilon(1)}\)。靠近被消去极点的固定小圆内用最大模。截断 Perron 及扣除素数幂即得所需估计。

把对应的中心化频率系数乘 \(\mu(d)/\varphi(d)\)，由 (12) 对全部既约频率的平方和至多
\(Y X^{o(1)}\sum_{d\le Q}d/\varphi(d)^2\ll Y X^{o(1)}\)。
对 \(\sum_{d,a} b_{d,a}e(aN/d)\) 在 \(N\in[1,X]\) 取平方和，至多再乘 \(O(X+Q^2\log(2Q))\)。这是因为不同既约频率的最小间距为 \(Q^{-2}\)，展开平方后，对每一频率把它与其他频率的几何和绝对值相加至多为上述量，用 \(2|ab|\le|a|^2+|b|^2\) 即可。

为还原可变区间，在 \(J\) 的两个前缀上用实部 \(1/\log X\)、高度 \(X^5\) 的截断 Perron，按整数端点把阈值移到半整数。为此 (12) 中 \(n^{-iu}\) 及 \(p^{-iu}\) 再乘 \(n^{-1/\log X}\)、\(p^{-1/\log X}\)，分部求和后上界不变。单整数截断误差 \(O(X^{-4})\)，即使按整数及全部频率绝对相加也可忽略。反演时端点因子模至多常数，故取区间上确界后可用积分三角不等式，再对 \(N\) 求二范数。核绝对积分 \(O(\log X)\)，总计
\[
 \sum_{N\in I_X}\sup_{\mathcal J}
 \left|\sum_{p\in\mathcal J}(\log p) B_Q(N-mp)
       -|\mathcal J|\sum_{d\le Q}\frac{\mu(d)c_d(N)}{\varphi(d)}
                          \frac{\mu(d/(d,m))}{\varphi(d/(d,m))}
 \right|^2\ll X^{1+o(1)}Y.                                       \tag{13}
\]
在指数展开中将 \(B_Q\) 视作全部整数上的有限周期式，因而截断前缀无需限制 \(N-mp>0\)。最后的区间上才需要此限制。整数个数与实长度差 \(O(1)\)，下文局部乘积的绝对和为 \(X^{o(1)}\)，因而也包含在 (13) 内。

主系数的局部非平凡项为
\[
 a_\ell=\begin{cases}
      -1/(\ell-1)^2,&\ell\nmid mN,\\
       1/(\ell-1),&\ell\text{ 恰整除 }m,N\text{ 中的一个},\\
       -1,&\ell\mid(m,N).
 \end{cases}
\]
完整和 \(\prod_\ell(1+a_\ell)=s_N(m)\)。如 r2_progressions.md 第 4.2 节，尾的绝对值对每一行至多 \(X^{o(1)}\)，也至多
\(Q^{-1+\epsilon}X^{o(1)}\sum_{d\mid(m,N)}d^{1-\epsilon}\)，其中 \(\epsilon>0\) 任意固定。两个界相乘后对 \(N\le X\) 求和，利用
\(\sum_{N\le X}\sum_{d\mid(m,N)}d^{1-\epsilon}\ll X\tau(m)\)
得尾的平方和至多 \(X^{1+o(1)}/Q\)。因此所有 \(m\) 的 (13) 加上尾的平方误差至多
\(X^{1+o(1)}M(Y+Y^2/Q)\ll X^{2+o(1)}Y/Q\)。结合第 3.1 节，(8) 得证。

## 4　从均方到所需的超额

定义完整偏差
\[
 V_\kappa(N)=\frac1{N^2}
   \sum_{\sqrt N\le m\le N^{1-\kappa}}m
                |C_m(N)-Y_m s_N(m)|^2.
\]
由 (8) 按 \(m\) 二进分块，每块对 \(N\in I_X\) 求和的贡献至多
\(X^{o(1)} M Y/Q=X^{1+o(1)}/Q\)。可只用 \(M\ge\sqrt X/3\)，且 \(Y\ge X^\kappa\)，所以
\[
            \sum_{N\in I_X}V_\kappa(N)\ll_\kappa X^{1-\kappa+o(1)} .
\]
若 \((m,N)=1\)，则 \(s_N(m)\ge\mathfrak S(N)\ge1\)。由
\((z-a)_+\le z^2/(4a)\) 取 \(z=C_m-Y_m s_N(m),\ a=Y_m s_N(m)/6\)，得
\[
 E_\kappa(N)\le\frac{6 V_\kappa(N)}{\mathfrak S(N)^2}
                         +O(N^{-1+o(1)}).
\]
非互素的项若有贡献，\(N-mp\) 必为整除 \(N\) 的素数 \(q\)，总共只涉及
\(\sum_{q\mid N,\ q\ {\rm prime}}\tau(N-q)\le N^{o(1)}\) 个分解。此即 (3)。

若对任意小的固定 \(\kappa>0\) 和某个 \(p>1/\kappa\) 有相对矩估计
\[
 \frac1{|I_X|}\sum_{N\in I_X}E_\kappa(N)^p
 \ll_\kappa X^\xi \left(\frac1{|I_X|}\sum_{N\in I_X} E_\kappa(N)\right)^p,
 \quad \xi<\kappa p-1 ,
\]
则 \(E_\kappa(N)=o_\kappa(1)\) 对全部充分大 \(N\) 成立。这是足以推出 (4) 的另一项未证集中条件，非必要条件。也可直接检验各行的 (1)，而不将尖峰与小均值作比较。

## 5　影子与信息来源

固定 \(N\)，删除全部配对大端，赋 0 后作完全积性延拓。对充分大 \(N\)，式 (1) 中的 \(p\le\sqrt N\)，且 \(N-mp\le N/2\) 不能是任何真配对端点。因此所有 \(C_m\) 保持原值，连 (1) 的实数值都不变。条件没有通过某个 \(m=1\) 的项预设配对。在 (7) 中恢复合数层使用的是未加权的整数因子，r2_quadratic.md 第 2 节式 (5) 还将真素数处的 \(d=1\) 项保留为 \(\log n\)。若要从上界转移到影子的大端权，就无法维持该步骤。在带符号合数交换影子上，分离真素数与合数层的逐点等式失败，见该文第 5 节。若只删除小端，(8) 使用的原始进程主项与 (5) 中的补数端都需另作检验。既无从 (3) 逐点控制 (1)，也没有利用平方后的上界来替代最后的带符号合并。
