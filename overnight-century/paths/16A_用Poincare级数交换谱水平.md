# 16A　用 Poincaré 级数交换谱水平

2026-12-12 UTC，作者稿。这里处理一族带公共因子的水平 \(L A\)。若同一序列的支撑长度为 \(X\)，可把这些水平上低谱参数的 Maass 尖形式二矩归到水平 \(L r\)，其中 \(r\ll X/(L A_0),\ A\asymp A_0\)。交换后包括全纯及连续谱，且连续谱的常数级贡献须单独估计。这一步不需 GRH。

## 1　谱量和结果

按 [15A §2](./15A_双尖点估计中的Hecke四次矩.md) 的 (V2) 归一化。依据 A. Pascadi，[Forum of Mathematics, Pi 14 (2026), e8, §§3.2–3.4](https://doi.org/10.1017/fmp.2026.10025) 的 [原刊第 14–18 页](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DC9B30CB4824955671C7B018C473863A/S2050508626100250a.pdf/large-sieve-inequalities-for-exceptional-maass-forms-and-the-greatest-prime-factor-of-dollarn21dollar.pdf#page=14)，具体用 (3.13)、(3.15)–(3.16)、Theorem 3.3、Proposition 3.5 及 Lemmas 3.8–3.9。用 \(\Gamma_0(q)\) 的平凡特征，取无穷尖点。在 \(H\ge1\) 上设
\[
  \mathcal M_q(H;a)=\sum_{|\kappa_f|\le H}
        \frac1{\cosh(\pi\kappa_f)}
             \left|\sum_n a_n\rho_f(n)\right|^2 .
\]
这里取 Maass 尖形式正交归一基，含例外谱 \(0<i\kappa_f\le7/64\)，实谱参数可设非负。内积使用 \(dx\,dy/y^2\)，Fourier 展开为
\[
       f(x+iy)=\sqrt y\sum_{n\ne0}
               \rho_f(n)K_{i\kappa_f}(2\pi |n|y)e(nx).
\]
以 \(\mathcal B_q(H;a)\) 表 \(\mathcal M_q\) 加上 (V2) 的全纯与连续谱二矩，两者分别取权 \(k\le H\)、参数 \(|t|\le H\)。对 \(a_n\) 取复共轭不影响这些量，Maass 与全纯分别用 \(f(z)\mapsto\overline{f(-\bar z)}\) 变换正交基，连续谱用反射换尖点及 \(t\mapsto-t\)。

设 \(a=(a_n)\) 为复序列，正整数 \(n\asymp X\)，\(X,A_0\ge1,\ L\ge1\) 为正参数，\(L\) 是整数。记 \(a^{(u)}_n=a_n(n/X)^{iu}\)。令
\[
            Y_0=\frac{X}{L A_0},\qquad Y_r=\frac{Y_0}r .
\]
所有外部尺度及其倒数至多为 \(N\) 的固定次幂。固定 \(C\ge2\)，设对 \(1\le r\le C_0Y_0\)、一切 \(H\ge1,\ u\in\mathbb R\) 有
\[
  \mathcal B_{L r}(H;a^{(u)})
    \le (1+H+|u|)^C E_r + H^{3/2}(1+|u|)^C G_r.             \tag{W1}
\]
其中 \(C_0\) 是只依赖各支撑固定倍数的充分大常数。则对 \(T_0\ge1\)，
\[
 \boxed{\quad
 \sum_{A\asymp A_0}\mathcal M_{L A}(T_0;a)
   \ll_C T_0^{O_C(1)}
      \left(A_0\|a\|_2^2+
        \sum_{r\le C_0Y_0}\{(1+Y_r)^C E_r+G_r\}\right).
 \quad}                                                       \tag{W2}
\]
左边的 \(A\) 跑全体正整数。若最终希望只加总某个子集，可用正性放宽。要求同一 \(a\) 在 \(A\) 变化时保持不变。这里并未断言对任意序列都有优于常规大筛的结果。

## 2　正性和小谱窗

在水平 \(q\) 上令 \(\Gamma=\Gamma_0(q),\ \Gamma_\infty\) 为无穷尖点稳定子群。对正半轴上的光滑紧支撑 \(g\)，置
\[
   F(x+iy)=\sqrt y\sum_n\overline{a_n}\,g(n y)e(nx),\qquad
   P_{q,g}(z)=\sum_{\gamma\in\Gamma_\infty\backslash\Gamma}
                         F(\gamma z).
\]
在平移商上 \(F\) 的支撑紧，故级数局部有限并在模曲线上具有紧支撑。展开一次积分得到
\[
 \langle P_{q,g},f\rangle=
    \overline{\sum_n a_n\rho_f(n)}
           \int_0^\infty g(y) K_{i\kappa_f}(2\pi y)\,\frac{dy}y .
\]
所需的实谱和纯虚谱参数下 \(K_{i\kappa_f}\) 均实值。

存在 \(O(T_0+1)\) 个 \(g\)，共同支撑在固定正紧集上，满足 \(g^{(j)}\ll_j T_0^j\)，且对每个允许参数 \(\kappa,\ |\kappa|\le T_0\)，至少一个 \(g\) 使积分模长
\[
                \gg \big(T_0\cosh(\pi\kappa)\big)^{-1/2}.
\]
确因有界参数时 \(K_{i\kappa}(2\pi y)\) 在 \(1<y<2\) 不恒零，由连续性和紧性取有限个测试即可。非恒零性也由 Bessel 方程与 [DLMF 10.32.9](https://dlmf.nist.gov/10.32.E9) 直接得到，后者的积分在 \(y\) 充分大时由 \(t=0\) 附近的正部分主导。对于大实 \(\kappa\)，由 [DLMF 10.27.4](https://dlmf.nist.gov/10.27.E4)、[10.25.2](https://dlmf.nist.gov/10.25.E2) 和 [5.5.3](https://dlmf.nist.gov/5.5.E3)，在 \(1\le y\le2\) 一致有
\[
 K_{i\kappa}(2\pi y)=
      \Re\{\Gamma(i\kappa)(\pi y)^{-i\kappa}\}
        +O(|\Gamma(i\kappa)|/\kappa),\qquad
 |\Gamma(i\kappa)|^2=\frac{\pi}{\kappa\sinh(\pi\kappa)}.
\]
级数余项由 \(|1+i\kappa|\ge\kappa\) 和 \(|j+i\kappa|\ge j\) 即得。取 \(g(y)=g_0(y)(\pi y)^{i t_0}\)，\(g_0\) 是非负、非零、支撑在 \((1,2)\) 内的光滑函数。只要 \(|t_0-\kappa|\) 充分小，第一支振幅的积分远离零，另一支由一次分部积分小于常数倍 \(\kappa^{-1}\)。用固定小间距覆盖即得所述测试。正交投影的 Bessel 不等式于是给
\[
        \mathcal M_q(T_0;a)\ll T_0\sum_g\|P_{q,g}\|_2^2 .
                                                                  \tag{W3}
\]

## 3　显式展开几何项

在 \(\|P_{q,g}\|_2^2\) 中展开一侧，另一侧对代表元求和。恒等元给 \(\|a\|_2^2\int |g(y)|^2dy/y\)。其余令底行为 \((D,d)\)，其中 \(D>0,\ q\mid D,\ (d,D)=1\)。将 \(d\) 写成模 \(D\) 的单位代表加上 \(D\) 的倍数，配合 \(x\) 的单位区间得到实轴变量 \(x'=x+d/D\)。此时
\[
      \gamma z\equiv\frac{\bar d}{D}
           -\frac1{D^2(x'+iy)}\pmod 1 .
\]
令变换侧指标为 \(n\)，另一侧为 \(m\)，则剩余的模 \(D\) 相位给 \(S(n,m;D)\)。取
\[
      x_*=\frac{4\pi\sqrt{m n}}D,\qquad
      t=m y,\qquad u=D\sqrt{m/n}\,x',\qquad
      v=u^2+(4\pi t/x_*)^2.
\]
于是 \(n\Im(\gamma z)=t/v\)，两个平方根因子连同面积元给 \(du\,dt/(D t\sqrt v)\)。剩余振荡是 \(\exp(-i x_*(u+u/v)/2)\)。故非恒等元的贡献恰为
\[
   \sum_{m,n}a_m\overline{a_n}
       \sum_{q\mid D}\frac{S(n,m;D)}D
               \mathcal F_g\left(\frac{4\pi\sqrt{m n}}D\right),
                                                                \tag{W4}
\]
\[
 \mathcal F_g(x)=\int_0^\infty\int_{\mathbb R}
       \overline{g(t)}g(t/v)
       \exp\left(-\frac{ix}2(u+u/v)\right)
             \frac{du}{\sqrt v}\frac{dt}t,\qquad
                  v=u^2+(4\pi t/x)^2 .
\]
支撑上 \(t,v\asymp1\)，所以 \(x\gg1\)，(W4) 中 \(D\ll X\)。这还直接给出展开后的绝对可积性。

## 4　交换水平并用同号振荡核

在 (W3) 前取 \(q=L A\)，用固定非负光滑权 \(W(A/A_0)\) 包住所需的 \(A\) 区间，\(W\) 在正半轴紧支撑。恒等元加总后符合 (W2)。在 (W4) 的和中写 \(D=L A r\)，改为先固定 \(r\le C_0Y_0\)，此时 \(D\) 跑 \(L r\) 的全部正倍数，权为
\[
       W\left(\frac D{A_0 L r}\right)
         =W\left(\frac{\sqrt{m n}}X\frac{4\pi Y_r}{x_*}\right).
\]
可先乘一个在所需范围等于 1 的固定光滑截断 \(W_1(x_*/Y_r)\)。对前式用 Mellin 反演，出现 \(a_m^{(s/2)}\)、\(\overline{a_n^{(-s/2)}}\)，以及几何测试
\[
      \Phi_s(x)=W_1(x/Y_r)(4\pi Y_r/x)^{is}\mathcal F_g(x).
\]
反演系数对 \(s\) 快速下降。

这里 \(Y_r\gg1\)。在有界 \(Y_r\) 上，\(\Phi_s\) 是普通光滑测试。\(Y_r\) 充分大时，\(u\) 在支撑上离开零，因 \(v\asymp1\)。把 \(u/v=1/u+O(x^{-2})\) 的差留在振幅内。乘 \(x\) 后，这个差及其对 \(u,t,x/Y_r\) 任意固定阶的导数均为 \(O(1/x)\)。对正负 \(u\) 分开，负者令 \(u\) 变号，再对 \(t\) 积分，余下的两个相位正是
\[
             \exp\{\pm i x (u+1/u)/2\}\qquad (u>0).
\]
所以可用 [signed 22 §2 (22.3)](../signed/22_双泊松后的振荡谱核.md)。其证明以 Bessel 方程分部积分，在有界 \(Y_r\) 的普通测试上也直接适用。具体地，对 \(H\ge2\) 的任一二进谱窗（参数模在 \(H/2\) 与 \(H\) 间）及任一固定大整数 \(B_1\)，三类谱变换均满足
\[
       \ll_{B_1}
        (T_0+|s|)^{O_{B_1}(1)}
          (1+Y_r)^{-1}(1+H^2/(1+Y_r))^{-B_1}.
\]
参数模 \(\le1\) 的谱窗取 \(H=1\)，其中包含例外谱。全纯权 \(k\) 与 \(k-1\) 只差固定倍数。

用 Pascadi 的 Proposition 3.5，两尖点均为 \(\infty\)，几何和按 (3.13) 正是 (W4) 中的 \(L r\mid D\) 条件。各谱窗对两端用 Cauchy 后可用 (W1)，两侧扭转参数分别为 \(s/2,-s/2\)。取 \(B_1>C+3\) 后，\(H^C\) 项的二进求和至多损失 \((1+Y_r)^C\)，\(H^{3/2}\) 项的二进和乘 \((1+Y_r)^{-1}\) 有界。再对 \(s\) 以快速下降系数积分，(W3) 只有 \(O(T_0)\) 种测试。合并即得 (W2)。

**更精确的幂次。** 若 (W1) 右边换为固定有限项之和
\[
  N^{o(1)} (1+|u|)^C\sum_{\alpha} H^{\alpha+o(1)} E_{r,\alpha},
               \qquad 0<\alpha\le C ,
\]
则 (W2) 中的 \((1+Y_r)^C E_r+G_r\) 可相应换为
\[
       N^{o(1)}\sum_\alpha
                (1+Y_r)^{\alpha/2-1} E_{r,\alpha}.             \tag{W5}
\]
只需在 \(H\asymp\sqrt{1+Y_r}\) 分开求和。较小 \(H\) 的二进和由末项控制，较大 \(H\) 用上面的快速下降。此处 \(o(1)\) 隐含任意小的正幂，常数可依赖于所取的正幂。\(Y_r\) 至多为 \(N\) 的固定幂，故合并后仍可写作 \(N^{o(1)}\)。
