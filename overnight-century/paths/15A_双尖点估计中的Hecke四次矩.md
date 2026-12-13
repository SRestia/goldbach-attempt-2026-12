# 15A　双尖点估计中的 Hecke 四次矩

2026-12-12 UTC，作者稿。承接 [12B §1](./12B_双泊松后的双尖点界.md) 的 (P11)。先用两次 Selberg 恒等式，将一组乘数中与水平互素的部分移到第一个指数。随后只在无穷尖点使用 Hecke 关系，对两个乘数分别用固定指数的二矩和短序列的四次矩。无需 GRH。本文仅处理普通光滑测试。

## 1　结论

取正整数 \(p,r,m,\ (p,r)=1,\ Q=p r,\ (m,Q)=1\)。\(p,r\) 均可为合数。记 \(S(a,b;D)=\sum_{x\bmod D}^* e_D(a\bar x+b x)\)。设 \(n\asymp X,\ j\asymp J\) 为正整数，\((z_n),(y_j)\) 为复权，\(|y_j|\le1\)。设 \(\Phi\) 光滑，支撑在 \(x\asymp Z\)，\(\Phi^{(i)}(x)\ll_i Z^{-i}\)，所有正参数及其倒数至多为 \(N\) 的固定次幂。记 \(\theta=7/64,\ \mathcal L=1+Z+Z^{-2\theta}\)。则
\[
\begin{split}
 \mathcal K&=\sum_{n,j}z_n y_j
     \sum_{\substack{r\mid D\\(D,p)=1}}
      \frac{S(m n\bar p,\pm j;D)}D
        \Phi\left(\frac{4\pi\sqrt{m n j}}{D\sqrt p}\right),\\
 |\mathcal K|&\ll N^{o(1)}
   \sqrt p\,\mathcal L\ m^{\theta/2}
    \left(1+\frac{\sqrt m}Q\right)^{1/4}
    \left(1+\frac{J^2}Q\right)^{1/4}
    \left(1+\frac XQ\right)^{1/2}
    \|z\|_2\sqrt J .
\end{split}                                                    \tag{V1}
\]
与 (P11) 一样，不限制 \(n,j\) 与 \(Q,m\) 或彼此的公因子。若测试的所需固定阶导数有 \(N^{O(\epsilon)}\) 损失，右边相应乘 \(N^{O(\epsilon)}\)。在 \(Q\asymp X\asymp J^2,\ \sqrt m\le Q\) 时，(P11) 中两大筛因子的总尺度为 \(\sqrt J\)，(V1) 中相应部分可取 \(m^{\theta/2}\)。若 \(J>m^\theta\) 留固定余量即有改进。

## 2　无穷尖点的归一化与发表输入

沿用 12B §1、[mirror 11 §3](../mirror/11_两尖点和四个游离变量.md) 已核对的 A. Pascadi，[Forum Math. Pi 14 (2026), e8, §§3.2–3.4](https://doi.org/10.1017/fmp.2026.10025)，具体使用 [原刊第 13–18 页](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DC9B30CB4824955671C7B018C473863A/S2050508626100250a.pdf/large-sieve-inequalities-for-exceptional-maass-forms-and-the-greatest-prime-factor-of-dollarn21dollar.pdf#page=13) 的 (3.9)、广义 Kloosterman 和、Theorem 3.3、Lemma 3.4、Proposition 3.5、Lemmas 3.8–3.9。对任意水平 \(q\) 的 \(\Gamma_0(q)\)、平凡特征，取尖点 \(\infty\) 和 \(1/s\)，其中 \(q=p s,\ (p,s)=1\)。两尖点的 \(\mu\) 均为 \(1/q\)，广义模数 \(D\sqrt p\) 跑 \(s\mid D,\ (p,D)=1\)，广义和为 \(S(a\bar p,\pm b;D)\)。故以 \(1/D\) 作系数的几何侧比 Kuznetsov 的 \(1/(D\sqrt p)\) 多出 \(\sqrt p\)。

在本文中按该文 Lemma 3.9 的归一化以 \(\rho_{f,\mathfrak a}(u)\) 统写三种系数，分别是全纯形式的 \(u^{-(k-1)/2}\psi_{f,\mathfrak a}(u)\)、Maass 尖形式的 \(\rho_{f,\mathfrak a}(u)\)、连续谱的 \(|u|^{it}\varphi_{f,\mathfrak a}(u;1/2+it)\)。全纯形式只需正频。用 \(\mathbb E_D\) 记其中任一类的正测度谱和，在此记号下 \(D\ge1\) 仅指谱参数的上界，分别取 \(k\le D,\ |\kappa_f|\le D,\ |t|\le D\)，权依次为 \((k-1)!/(4\pi)^{k-1}\)、\(1/\cosh(\pi\kappa_f)\)、\(dt\) 及连续谱基的求和。Maass 低段包括例外谱。于是 Lemmas 3.8–3.9 在这两个尖点给出
\[
 \begin{split}
 \mathbb E_D|\rho_{f,\mathfrak a}(l)|^2
        &\ll (N D)^{o(1)}
                       \left(D^2+\frac{\sqrt l}q\right)
                       \quad(l\ge1,\ (l,q)=1),\\
 \mathbb E_D\left|\sum_{u\asymp U}\gamma_u
                         \rho_{f,\mathfrak a}(\pm u)\right|^2
        &\ll (N D)^{o(1)}
                      (D^2+U/q)\|\gamma\|_2^2 .
 \end{split}                                                   \tag{V2}
\]
可用反射取 Maass 和连续谱的负频，或同样以对应符号的系数使用该结论。反射将 \(1/s\) 换为 \(-1/s\)，仍有 \(\mu=1/q\)，尺度矩阵的变化只给单位相位。

**附加的 Hecke 输入。** 下文的 \(\rho_f\) 无尖点下标时只指 \(\infty\)。可以取正交基使 \((u v,q)=1\) 时
\[
 \begin{gathered}
 \rho_f(u)=\rho_f(1)\lambda_f(u),\qquad
 \lambda_f(u)\lambda_f(v)=\sum_{d\mid(u,v)}\lambda_f(uv/d^2),\\
                 |\lambda_f(u)|\le\tau(u)u^\theta .           \tag{V3}
 \end{gathered}
\]
只对正整数 \(u,v\) 使用。具体说明如下。

* 离散谱的出处为 R. Zacharias，[Ann. Inst. Fourier 69 (2019), §§2.1–2.3, pp. 1465–1467](https://aif.centre-mersenne.org/article/AIF_2019__69_4_1459_0.pdf#page=7) 的 (2.2)、(2.4)、(2.5)、(2.10)。这里只用其中一般整数水平的尖形式部分。平凡特征、偶权全纯或零权 Maass 均符合。全纯有 Deligne 界，Maass 用 Kim–Sarnak 界。旧形式也只用与水平互素的 Hecke 算子。归一化关系可直接从 \(T_u\) 算出。对零权函数和写成 \(y^{k/2}f(z)\) 的全纯形式，使用 \(u^{-1/2}\sum_{ad=u}\sum_{b\bmod d} f((az+b)/d)\) 这一作用式。取频率 1 时 \(b\) 和先强迫原频率为 \(d\) 的倍数，再由 \(a=1,d=u\) 得到原频率 \(u\) 的归一化系数。零权的 \(y^{1/2}\) 与全纯的 \(y^{k/2}\) 正好分别给上述两种归一化。允许 \(\rho_f(1)=0\)，全程不除它。
* 连续谱使用 M. P. Young，[Explicit calculations with Eisenstein series, J. Number Theory 199 (2019)](https://doi.org/10.1016/j.jnt.2018.11.007)，[作者版 Proposition 4.1、(4.2)](https://arxiv.org/pdf/1710.03624#page=5) 和 [§8 的 (8.3)、Proposition 8.2](https://arxiv.org/pdf/1710.03624#page=19)。这些部分对任意水平适用，不调用 §10.2 的平方自由水平结果。对每个实参数 \(t\)，连续谱空间正交分成各本原特征对的旧形式空间，每块由 \(E_{\chi_1,\chi_2}(Bz,1/2+it)\) 张成，\(B\mid q/(q_1q_2)\)，\(q_i\) 为相应导子。每块内取正交归一基。原尖点 Eisenstein 基的范数相同，故在相同范数归一后变换为酉变换。先在 Kuznetsov 谱侧对两个尖点用 Cauchy，再分别作该酉变换。这样两侧的二范数及 (V2) 均不变，也无须区分异号连续谱公式是用双线性还是半双线性记法。在 \((u,q)=1\) 时只有 \(B=1\) 项可贡献频率 \(u\) 或频率 1，故该块内任一线性组合都有同一系数比关系。由 (4.2)，平凡特征时这个比是两互逆完全乘性单位相位的约数卷积，具体为一原始特征及其共轭分别乘实参数的相反幂。因而模长至多 \(\tau(u)\)，并按每个非分歧素数的等比和有 (V3) 的乘法公式。这里用的比指乘法等式，无须系数非零。Pascadi 的 \(|u|^{it}\varphi_{f,\infty}(u;1/2+it)\) 与 \(y^{1/2}K_{it}(2\pi|u|y)e(ux)\) 之前的系数只差依赖 \(t\) 的公因子。这由 (3.16) 的 Eisenstein 级数先在绝对收敛区展开，计算 \(\int_\mathbb R (x^2+y^2)^{-s}e(-u x)\,dx\) 得出。用 Gamma 积分插入 \(e^{-v(x^2+y^2)}v^{s-1}/\Gamma(s)\)，高斯变换再令 \(v=\pi|u|w/y\)，乘原有的 \(y^s\) 后剩 \(y^{1/2}|u|^{s-1/2}K_{s-1/2}(2\pi|u|y)\) 乘只依赖 \(s\) 的因子，随后解析延拓即可。参数孤立例外值不影响积分。

这样既无须把 \(1/s\) 尖点的 Fourier 系数看作乘性，也无须对水平素因子处的 Hecke 算子作假设。

## 3　第一尖点的乘积序列

仍取 (V2) 的水平 \(q\)。设 \(l\ge1,\ (l,q)=1\)，\(|\beta_j|\le1\) 支撑在 \(j\asymp J_0,\ (j,q)=1\)。下证
\[
 \left(\mathbb E_D\left|
       \sum_j\beta_j\rho_f(lj)\right|^2\right)^{1/2}
   \ll (N D)^{o(1)}
       l^{\theta/2}
       \left(D^2+\frac{\sqrt l}q\right)^{1/4}
       \left(D^2+\frac{J_0^2}q\right)^{1/4}
       \sqrt{J_0}.                                            \tag{V4}
\]
(V3) 反演给
\[
    \sum_j\beta_j\rho_f(lj)=\rho_f(1)
       \sum_{d\mid l}\mu(d)\lambda_f(l/d)
                        \sum_i\beta_{di}\lambda_f(i).
\]
反演可直接展开，合并为每个 \(b\mid(l,j)\) 的 \(\sum_{d\mid b}\mu(d)\)。逐个 \(d\) 处理，置 \(L=l/d,\ I=J_0/d\)。在正测度 \(|\rho_f(1)|^2\mathbb E_D\) 上用 Cauchy，第一因子的四次矩为
\[
     \mathbb E_D|\rho_f(1)|^2|\lambda_f(L)|^4
       \ll (N D)^{o(1)}L^{2\theta}
                    (D^2+\sqrt L/q).
\]
这是先取出两份 (V3) 的点态界，再对 \(|\rho_f(L)|^2\) 用 (V2)。

第二因子将 \((\sum_i\beta_{di}\lambda_f(i))^2\) 用乘法公式展开。固定 \(b\mid i_1,i_2\)，将 \(i_1=b i'_1,\ i_2=b i'_2\) 代入，得到
\[
   \rho_f(1)\left(\sum_i\beta_{di}\lambda_f(i)\right)^2
       =\sum_{b\ll I}\ \sum_{u\asymp I^2/b^2}
          \rho_f(u)\sum_{i'_1i'_2=u}
                      \beta_{d b i'_1}\beta_{d b i'_2}.
\]
每个内层卷积的二范数至多 \(N^{o(1)}I/b\)，因每个乘积只有约数个分解。逐 \(b\) 用 (V2)，按二范数三角不等式和调和和，有
\[
   \left(\mathbb E_D |\rho_f(1)|^2
                \left|\sum_i\beta_{di}\lambda_f(i)\right|^4
    \right)^{1/2}
      \ll (N D)^{o(1)} I\,(D^2+I^2/q)^{1/2}.
\]
两四次矩各开四次根相乘，再用 \(d\mid l\) 只有 \(N^{o(1)}\) 种，即得 (V4)。

现将 (V4) 与另一尖点的 (V2) 大筛相乘。Kuznetsov 和 Bessel 变换给如下直接推论。若 \(q=p s,\ (p,s)=1\)，\(\beta_j\) 和 \(l\) 满足 (V4) 的支撑和互素条件，\(\gamma_u\) 支撑在 \(u\asymp U\)，则
\[
 \begin{split}
 &\left|\sum_{j,u}\beta_j\gamma_u
         \sum_{\substack{s\mid D\\(D,p)=1}}
         \frac{S(l j\bar p,\pm u;D)}D
            \Phi\left(\frac{4\pi\sqrt{l j u}}{D\sqrt p}\right)\right|\\
 &\quad\ll N^{o(1)}\sqrt p\,\mathcal L\ l^{\theta/2}
   \left(1+\frac{\sqrt l}q\right)^{1/4}
   \left(1+\frac{J_0^2}q\right)^{1/4}
   \left(1+\frac Uq\right)^{1/2}
      \sqrt{J_0}\,\|\gamma\|_2 .                              \tag{V5}
 \end{split}
\]
这里 \(D\) 恢复模数意义。具体按 [mirror 11 §3](../mirror/11_两尖点和四个游离变量.md) 的 (4) 证明作谱分段，在谱参数上界 \(D_0\ge1\) 处，(V4) 的两个四分之一次幂合计至多多花 \(D_0\)，另一端 (V2) 开方也至多多花 \(D_0\)。因此与 (P10) 的 \(D_0^2\) 完全相同。低段的例外谱用 \(Z^{-2\theta}\) 项，普通段用 \(1+Z\) 项，负号对全纯项无贡献。这一步使用的测试在谱变换后对两个指数均已无额外依赖。

## 4　两次 Selberg 恒等式

对原始几何和，第一次如 12B §1，
\[
 S(m n\bar p,\pm j;D)=
   \sum_{a\mid(m,n,D)}\mu(a)a
    \sum_{v\mid(n/a,j,D/a)}v
       S\left((m/a)\bar p,\,
              \pm\frac n{a v}\frac jv;\frac D{a v}\right).
                                                                \tag{V6}
\]
写 \(j/v=w j_1\)，\(w=(j/v,Q^\infty),\ (j_1,Q)=1\)。这里 \(Q=p r\) 为原始水平。令
\[
            M_1=m/a,\quad n_1=w n/(a v),\quad D_1=D/(a v).
\]
利用 \(S(x,y;d)=S(y,x;d)\)，再对第二参数的乘积 \(n_1j_1\) 用同一恒等式，有
\[
 S(M_1\bar p,\pm n_1 j_1;D_1)
   =\sum_{b\mid(n_1,j_1,D_1)}\mu(b)b
     \sum_{u\mid(j_1/b,M_1,D_1/b)}u
        S\left(\frac{M_1}{u}\frac{j_1}{bu}\bar p,\,
                \pm\frac{n_1}b;\frac{D_1}{b u}\right).
                                                                \tag{V7}
\]
\(\bar p\) 是任一模数下的单位，除 \(u\) 前可写 \(M_1\bar p=u(M_1/u)\bar p\)，故不会改变条件。负号可始终放在 \(n_1\) 上。因为 \(b\mid j_1\)，有 \((b,Q)=1\) 及 \(b\mid n/(a v)\)。

固定 \(a,v,w,b,u\) 后，设
\[
 \begin{gathered}
      D_2=D/(a v b u),\qquad d_v=(r,v),\quad
       s=r/d_v,\qquad q=Q/d_v,\\
      l=m/(a u),\qquad j_2=j/(v w b u),\qquad
      n_2=w n/(a v b).
 \end{gathered}
\]
仅需考虑 \((v,p)=1\)。此时 \(D_2\) 跑 \(s\) 的所有与 \(p\) 互素的倍数。确因 \(a u\mid m,\ (m,Q)=1,\ (b,Q)=1\)，原要求 \(r\mid D\) 等价于 \(s\mid D_2\)。同时 \((l j_2,Q)=1\)。两次变换中的 \(a v b u\) 系数恰将 \(1/D\) 改为 \(1/D_2\)，余下两枚 Möbius 系数。且
\[
      \frac{\sqrt{l j_2 n_2}}{D_2\sqrt p}
          =\frac{\sqrt{m n j}}{D\sqrt p}.
\]
因而现在是 (V5) 的情形，尺度及权为
\[
      J_0=J/(v w b u),\qquad U=X w/(a v b),\qquad
      \beta_{j_2}=y_{v w b u j_2}1_{(j_2,Q)=1},
      \quad \|\gamma\|_2=\|z_{a v b\mid}\|_2 .
\]
下标 \(a v b\mid\) 表示只保留原 \(a v b\mid n\) 的项。映射 \(n\mapsto n_2\) 单射，不会引入额外重数。上述换元也给逆向恢复，因为 \(u\mid m/a\) 是原水平单位，\(w\) 的所有素因子均在 \(Q\) 中，且 \(b u j_2\) 与 \(Q\) 互素。

## 5　全部除数求和

将 (V5) 右侧的各因子与 (V1) 相比。有
\[
    \frac{\sqrt l}{q}\le d_v\frac{\sqrt m}Q,\qquad
    \frac{J_0^2}q\le\frac{J^2}Q,\qquad
    \frac Uq\le w\frac XQ .
\]
最后一个不等式可能多出 \(\sqrt w\)，由 \(\sqrt{J_0}\) 中的 \(w^{-1/2}\) 恰好抵消。剩余的费用至多
\[
        \sum_{a u\mid m}\sum_{v,b}\sum_{w\mid Q^\infty,\ w\ll J}
             \frac{(r,v)^{1/4}}{\sqrt{v b}}\,
                         \|z_{a v b\mid}\|_2 .                \tag{V8}
\]
\(w\) 的选项只有 \(N^{o(1)}\) 个。对任意固定 \(\delta>0\)，Rankin 界给
\[
     \#\{w\ll J:w\mid Q^\infty\}
        \ll J^\delta\prod_{\ell\mid Q,\ \ell\ {\rm prime}}
                                      (1-\ell^{-\delta})^{-1}
        \le J^\delta N^{o(1)}
\]
因 \(\omega(Q)=o(\log N)\)，最后让 \(\delta\) 任意小。\(a,u\) 也只有约数次幂个。对 \(v,b\ll J\) 用 Cauchy，所需两式为
\[
    \sum_{v,b}\|z_{a v b\mid}\|_2^2\ll N^{o(1)}\|z\|_2^2,\qquad
    \sum_{v,b\ll J}\frac{(r,v)^{1/2}}{v b}
            \ll (1+\log(2J))^2 \sum_{d\mid r} d^{-1/2}
            \ll N^{o(1)} .
\]
第一式按每个 \(n\) 计 \(v b\mid n\) 的表示数即得。故 (V8) 至多 \(N^{o(1)}\|z\|_2\)，证毕。

