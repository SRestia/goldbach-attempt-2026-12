# M41　独审 signed 57B

按 [signed 57B](../signed/57B_函数方程与全中心二矩.md) 与 [57A](../signed/57A_短窗校正与平方根外的正交.md) 的记号。**核验结论**为，引用 57A (57.7) 后，57B §§2–6 通过。本文核对的是 (57.7) 到 (57.10) 的过程，未将 (57.10) 左侧的加权二矩上界作为已得结论。

## 1　函数方程与导数

按 [M1.1](./01_反射式复核与精确二阶阈值.md) 所引 NIST DLMF [§25.15(i)](https://dlmf.nist.gov/25.15.i) 的原始特征函数方程及诱导公式，两种奇偶均有
\[
     \Xi(s,\chi^*)=(d/\pi)^{(s+\kappa)/2}
               \Gamma((s+\kappa)/2)L(s,\chi^*)
       =\epsilon_{\chi^*}\overline{\Xi(1-\bar s,\chi^*)}.
\]
在 \(s=1/2-it/L\) 时移去完备项得到
\[
      \epsilon_{\chi^*} e^{it\log(d/\pi)/L}
       \frac{\Gamma(b_\kappa+it/(2L))}
            {\Gamma(b_\kappa-it/(2L))}.
\]
把 \(L\) 换成模 \(N\) 时应乘 \(\prod(1-z_p)/(1-\bar z_p)\)，其相位导数是
\[
           -\frac2L\sum_{p\mid N,\ p\nmid d}
                        \log p\,\Re\frac{z_p}{1-z_p}.
\]
在 (57.12) 的 \(T_\chi\) 中遂为正号。局部上界用
\(-2\Re(z_p/(1-z_p))\le 2/(1+\sqrt p)<1\)，故 \(u_\chi(t)\) 的上界由 \(\log d+\sum\log p\le\log N\) 给出。再求一次导数后有
\[
    |u_\chi'(t)|\ll L^{-2}
       \left(1+\sum_{p\mid N}\frac{\log^2 p}{\sqrt p}\right)
                        \ll L^{-3/2}\log L .
\]
小端 \(p\le L\) 用 \(\sum_{p\le x}\log p\ll x\) 分部求和，大端用 \((\log p)/\sqrt p\ll(\log L)/\sqrt L\)。Gamma 项的 \(\psi'\) 在 \(\Re s\ge1/4\) 一致有界，亦可由级数 \(\sum_{m\ge0}(s+m)^{-2}\) 取绝对值得出。

## 2　辅助非偶窗与零点

对 57B §3 的辅助函数 \(g\)，分子 \(|e^{1-iat}-1|\ge e-1\)，故 \(\widehat g\) 无实零点，其绝对值的上下界与 \((1+|t|)^{-k}\) 同阶。相位导数绝对值至多 \((1+e/(e-1))ka<3ka\)。非偶不影响 (57.13)，因 \(\mathscr L_\chi(t)\) 本身的指数为 \(+it\log_N n\)。

令 \(G=\widehat g\mathscr L_\chi\)。有 \(G=\Psi\bar G\)，从而
\[
 G'\bar G-G\bar G'=(\Psi'/\Psi)|G|^2 .
\]
此式没有除以 \(G\)，在任意重零点都成立。反演式 (57.13) 中符号为 \(-itx\)，所以 \(G'(t)\) 对应 \(ix A_{\chi,x}\)，Parseval 给出 57B §3 中一阶矩的正号。由周期部分和，\(\mathscr L_\chi\) 和其对 \(t\) 的一次导数均为 \(O(N(1+|t|))\)。连同 \(\widehat g,\widehat g'\) 的衰减，足以保证全部积分和 Parseval 所需的平方可积。域外 \(|t|>N^\delta\) 的一阶矩右侧绝对费用
\[
         \ll_\delta N^2\int_{N^\delta}^\infty
                       (1+t)^{2-2k}\log(2+t)\,dt\ll N^{-100}.
\]
域内 \(u_\chi+2(\arg\widehat g)'\le1+2\delta\) 对大 \(N\) 成立，因 \(6ka=.06\delta\) 且 \(\log(2+N^\delta)/L\le\delta+o(1)\)。用 \(A_{\chi,x}=0\) 于 \(x<-\delta\)，得到
\[
   (1/2+4\delta)\int_{1/2+3\delta}^\infty|A_{\chi,x}|^2dx
            \le (1/2+2\delta)\mathcal U_\chi + O(N^{-100}),
\]
可严格吸收，得 (57.14)。57A (57.7) 对实 \(C^1\) 函数成立，不要求偶性，故可用该 \(g\)。其中的 \(x\) 上端确为 \(1/2+3\delta\)。

## 3　中央线及导子尾

对非主特征，Dirichlet GRH 保证右半平面 \(\Re s>1/2\) 有解析对数。中心 \(2+iy\) 的三圆估计只在该开半平面内使用，得到
\[
   \log L(1/2+\epsilon+iy,\chi)
                  \ll_\epsilon (\log(N(2+|y|)))^{1-c_\epsilon}.
\]
再用原始函数方程到 \(1/2-\epsilon\) 上，Gamma 商只损失 \((d(2+|y|))^\epsilon\) 量级，所删的 Euler 因子绝对值乘积至多 \(2^{\omega(N)}\)。以 \(\exp((s-1/2-iy)^2)\) 截远处，两条垂线之间可直接对 \(L\) 本身用最大模原理。这个步骤允许中央线上有零点，也不使用中央线上的解析对数。令 \(\epsilon\) 任意小，可得 \(\mathcal U_\chi\le N^{o(1)}\)。

对 \(M=N/e\)，提升后的 \(C_\chi\) 在原来与 \(N\) 互素的支撑上取值。按模 \(M\) 余类合并，每类至多 \(1+N^\beta/M\) 个整数。因此大 \(e\) 在 (57.16) 中每项费用
\[
 \ll \frac{\varphi(M)}{\varphi(N)}
             (2+N^\beta/M)C_2 N^{o(1)}
        \ll (e^{-1}+N^{\beta-1})N^{o(1)} .
\]
总约数个数 \(N^{o(1)}\)。小 \(e\) 的提升可直接用 (57.15)，并乘 \(\varphi(M)/\varphi(N)\le c_N^{-1}/e\)。因 \(\sum_{e\mid N}(1+\log^2 e)/e\ll(\log L)^3\) 且 \(c_N^{-1}\ll\log L\)，确得 (57.17)。主特征始终将 \(\mathcal U_{\chi_0}\) 定为零，无须对它使用无极点的估计。

## 4　反射边界与局部扭转

对实偶 \(f\)，\(\widehat f\) 取实值。在
\[
 A_{\chi,x}(f)=\Phi_\chi(0)
          \overline{A_{\chi,\rho_\chi-x}(f)}
                +\text{误差}
\]
中，反射项的相位正是 \(e^{it\rho_\chi} e^{-itx}\)。以 (57.12) 的导数界作一次 Taylor 展开，误差的平方积分不超过
\[
             O_f(L^{-3}\log^2 L)\mathcal U_\chi ,
\]
因 \(|t^2\widehat f(t)|\ll_f|\widehat g(t)|\)。同一衰减性质配合 Cauchy 控制 \(A_{\chi,x}(f),\partial_x A_{\chi,x}(f)\) 的一致范数。反射右半轴积分后，上端 \(1/2-T_\chi/L\)，故一阶边界项确为
\(-T_\chi|A_{\chi,1/2}|^2/L\)。误差项用 (57.17) 合计 \(O_f(L^{1/2}(\log L)^5)=o(SL)\)。

在 (57.20) 中分别估算如下。

* 奇偶常数项只用 \(\chi(1)\)、\(\chi(-1)\) 两项，按 (57.7) 合计 \(O_f(SL)\)。
* 对数导子项按 \(\log(N/d)=\sum_{e\mid N/d}\Lambda(e)\) 展开，大 \(e\) 用 (57.16)，小 \(e\) 转模 \(N/e\) 使用 (57.7)，总量 \(O_f(SL(\log L)^2)\)。
* 局部 Euler 项在 \(p\nmid d,\ p\mid N\) 时必须剥掉 \(e=p^{v_p(N)}\) 的整块。若 \(e\le N^\delta\)，则 \(p\nmid M=N/e\)，在这个提升族中有 \(\chi^*(p^j)=\chi_M(p^j)\)。取 \(p^j\le N^\delta\) 正好在 (57.7) 的允许范围，且 \(r=p^j>1\) 使主项为零。其余 \(j\) 的几何尾 \(O(N^{-\delta/2})\) 在 (57.15)、(57.18) 后可求和。若 \(e>N^\delta\)，用 (57.16) 和 (57.18) 即可。

这些应用中 \(\chi\) 均以模 \(N\) 计算原多项式，只有扭转特征取模 \(M\)。57A (57.7) 第二式为删去主特征后仍按全族大小归一的版本，与这里完全相容。故 (57.20) 及 (57.10) 得证。全程没有采用零点简单性或零点相关的假设。
