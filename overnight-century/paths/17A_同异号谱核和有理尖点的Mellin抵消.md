# 17A　同异号谱核和有理尖点的 Mellin 抵消

2026-12-12 UTC，作者稿。若对 \(R>0,R<0\) 先分别估计小参数的 Kuznetsov 核，会损失 \(|R|^{-\theta}\)。下面在对 \(R\) 侧作 Voronoi 变换时保留两个符号。变换后的长度只取决于整个实权的尺度，对靠近零的 \(R\) 不必再分段。本稿不需 GRH。

## 1　两种符号的归一化

用 S. Drappeau，[Proc. London Math. Soc. 114 (2017), 684–732](https://doi.org/10.1112/plms.12022)，[作者版第 12–14 页，Lemma 4.5 及 (4.7)–(4.19)](https://drappeau.perso.math.cnrs.fr/documents/divtm-siegel.pdf#page=12)。取任意整数水平的 \(\Gamma_0(q)\)、平凡特征，故文中 \(\kappa=0\)。任意两尖点都奇异，可取各自的尺度矩阵，两个频率参数为正整数，第二个带正负两种符号。测试用正半轴内光滑紧支撑函数，符合 (4.8)。这里两种符号的相对常数均按同一篇论文的 (4.10)、(4.11)、(4.17)、(4.19) 取。只在估计绝对值时才忽略共同的常数。

记
\[
 \mathcal J_+(z,r)=\frac{2\pi i}{\sinh\pi r}
                          (J_{2ir}(z)-J_{-2ir}(z)),\qquad
 \mathcal J_-(z,r)=8\cosh(\pi r)K_{2ir}(z).                    \tag{M1}
\]
零参数取极限。按 [15A §2](./15A_双尖点估计中的Hecke四次矩.md)，Maass 形式的系数 \(\rho_{f,\mathfrak a}(n)\) 指 \(\sqrt y K_{ir}(2\pi |n| y)e(nx)\) 前的系数。Drappeau 文中归一化以 \(W_{0,ir}(4\pi|n|y)\) 的系数为准，故其 \(\sqrt{|n|}\rho_{f\mathfrak a}(n)\) 为本文 \(\rho_{f,\mathfrak a}(n)/2\)，两个符号一致。此换元也见 [Young §4.1 Proposition 4.1 的零权特例](https://arxiv.org/html/1710.03624#S4.SS1)，发表版 [J. Number Theory 199 (2019)](https://doi.org/10.1016/j.jnt.2018.11.007)。因此两种 Maass 项在相同的谱权 \((4\cosh\pi r)^{-1}\) 下分别用 \(\mathcal J_+\) 和 \(\mathcal J_-\)，异号的第二尖点 Fourier 系数取负频。不得将两种核分别改乘两个无关常数后再相加。

由 [DLMF 10.27.4](https://dlmf.nist.gov/10.27.E4)，有
\[
          \mathcal J_-(z,r)=
           \frac{2\pi i}{\sinh\pi r}(I_{2ir}(z)-I_{-2ir}(z)).
\]
由 [DLMF 10.2.2](https://dlmf.nist.gov/10.2.E2) 与 [10.25.2](https://dlmf.nist.gov/10.25.E2)，在 \(z=\alpha\sqrt t\) 时，展开成 \(t^{\pm i r+l}\) 的两支，\(l\) 为非负整数。正号核中对应项的系数等于负号核中的系数乘 \((-1)^l\)。这包括 \(l=0\) 的主项，也包括所有高阶项。

## 2　尖点变换

取正整数 \(q=p c,\ (p,c)=1\)。设 \(a\) 是模 \(c\) 的单位，选整数 \(b,d\) 满足 \(p a d-b c=1\)，故 \(d\equiv\overline{p a}\bmod c\)。允许 \(c=1,\ a=d=0,\ b=-1\)。令
\[
    U_a=p^{-1/2}\begin{pmatrix}p a&b\\ p c&p d\end{pmatrix},
       \qquad \mathcal Q=p c^2=q c .
\]
取水平 \(q\) 上平凡特征的零权 Maass 尖形式 \(f\)，谱参数为 \(r\)，允许实数及 \(r\in i[-\theta,\theta],\ \theta=7/64\)。记 \(f^*(z)=f(U_a z)\)。此函数与 \(a,b,d\) 的选择无关，因为 \(U_a U_{a'}^{-1}\in\Gamma_0(q)\)。这由矩阵直接相乘即得。按 [16D §2](./16D_移动相位在各水平的Hecke四矩.md)，\(f\mapsto f^*\) 保持谱参数及正交性，且与所有 \((l,q)=1\) 的 Hecke 算子交换。反射 \(z\mapsto-\bar z\) 也与此变换交换，因为将矩阵的两个非对角元变号后再乘 \(U_a^{-1}\)，所得矩阵仍在 \(\Gamma_0(q)\)。故原函数若有反射奇偶性，变换后仍相同。以下没有尖点下标的系数均指无穷尖点。

记 \(j=0,1\)，
\[
 \begin{split}
   \gamma_j(s,r)&=\Gamma_{\mathbb R}(s+j+ir)
                        \Gamma_{\mathbb R}(s+j-ir),\qquad
          \Gamma_{\mathbb R}(s)=\pi^{-s/2}\Gamma(s/2),\\
   D_j(s,f,\alpha_0)&=\sum_{n\ne0}
         (\operatorname{sgn}n)^j\rho_f(n)e(n\alpha_0)|n|^{-s}.
 \end{split}
\]
则 \(\gamma_j(s,r)D_j(s,f,a/c)\) 为整函数，且
\[
 D_j(s,f,a/c)
   =(-1)^j\mathcal Q^{1/2-s}
       \frac{\gamma_j(1-s,r)}{\gamma_j(s,r)}
                     D_j(1-s,f^*,-d/c).                     \tag{M2}
\]
证明同 [16B2 §3](./16B2_保留互素分母的加法扭转.md)，这里写出关键的变元。因
\[
             U_a z=\frac ac-\frac1{\mathcal Q(z+d/c)},
\]
在 \(z=-d/c+i y'\) 处，\(U_a z=a/c+i y,\ y y'=1/\mathcal Q\)。取 \(f_0=f,\ f_1=y\partial_x f\)，相应取 \(f^*_0,f^*_1\)，则 \(f_j(a/c+i y)=(-1)^j f_j^*(-d/c+i y')\)。其 Mellin 积分 \(\int_0^\infty f_j(a/c+i y)y^{s-1/2}dy/y\) 因两端指数下降而为整函数。用 [16B §2](./16B_换水平后尖形式的短分母相位.md) 末的 \(K\) 积分，等于 \(i^j 2^{j-2}\pi^j\gamma_j(s,r)D_j(s,f,a/c)\)。换元 \(y=1/(\mathcal Q y')\) 得 (M2)。最初取绝对收敛半平面即可，因为对固定 \(f\) 取 \(y=c_0/|n|\) 便有 \(|\rho_f(n)|\ll_f\sqrt{|n|}\)，选 \(K_{ir}(2\pi c_0)\ne0\)。此证明不要求 \(f\) 为新形式，也不除以任一首系数。

## 3　有符号测试

设 \(F\) 是整个实轴上的光滑紧支撑函数，允许 \(F(0)\ne0\)，\(\alpha>0\)。对 \(t>0\) 置
\[
     H_j(t)=\frac12\left[
             F(t)\mathcal J_+(\alpha\sqrt t,r)+
           (-1)^jF(-t)\mathcal J_-(\alpha\sqrt t,r)\right],
       \qquad
     \widehat H_j(s)=\int_0^\infty H_j(t)t^s\,\frac{dt}t .
                                                                  \tag{M3}
\]
积分先取 \(\Re s>\theta\)。则
\[
        \widehat H_j(s)/\gamma_j(s,r)\quad\text{为整函数}.       \tag{M4}
\]
确因设 \(F\) 的第 \(h\) 个 Taylor 系数为 \(F_h\)。按 §1，在 \(H_j\) 中 \(t^{\pm i r+l+h}\) 的系数含
\[
                  F_h\big((-1)^l+(-1)^{j+h}\big).
\]
所以非零项均满足 \(l+h\equiv j\bmod2\)。在零点减去任意固定阶的渐近展开并以固定光滑截断延拓 Mellin 积分，可能的极点仅为
\[
                s=\pm ir-j-2b_1,\qquad b_1=0,1,2,\ldots .
\]
这些正是 \(\gamma_j(s,r)\) 的极点。当 \(r\ne0\) 时它们是单极点，因 \(|\Im r|\le7/64\)。当 \(r=0\) 时两支合并至多产生一次 \(\log t\)，相应的二阶极点仍由两个 Gamma 因子抵消。这证明 (M4)。

对任意 \(Y>0\)，有精确恒等式
\[
\begin{split}
  &\sum_{n\ne0}\rho_f(n)e_c(a n)\,
           F(n/Y)\mathcal J_{\operatorname{sgn}n}
                                   (\alpha\sqrt{|n|/Y},r)\\
  &=\frac{Y}{\sqrt{\mathcal Q}}
       \sum_{j=0,1}\sum_{m\ne0}
        (\operatorname{sgn}m)^j\rho_{f^*}(m)e_c(-d m)
              \widetilde H_j(|m|Y/\mathcal Q),\\
    \widetilde H_j(u)&=
       \frac{(-1)^j}{2\pi i}\int_{(-A-1/2)}
         \widehat H_j(s)\frac{\gamma_j(1-s,r)}{\gamma_j(s,r)}
                                            u^{s-1}\,ds ,
              \qquad A\ge2\text{ 为整数}.
\end{split}                                                    \tag{M5}
\]
用 \(\sum_{j=0,1}(\operatorname{sgn}n)^j H_j(|n|/Y)\) 恢复左边的测试，在 \(\Re s=2\) 上作 Mellin 反演。因 (M4) 及 §2 的整性，\(\widehat H_j(s)D_j(s,f,a/c)\) 整延拓。移线到 \(-A-1/2\)，用 (M2) 再展开绝对收敛级数，系数即 \(Y/\sqrt{\mathcal Q}\) 乘 \((|m|Y/\mathcal Q)^{s-1}\)。移线可先乘 \(e^{\delta s^2},\ \delta>0\)，因 §2 的整 Mellin 积分在有界竖条有界，倒 Gamma 因子仅指数增长。两条直线由下述快速下降及 (M2) 控制，再令 \(\delta\downarrow0\) 即得 (M5)。

## 4　一致的变换界

设 \(N\ge2,\ \epsilon>0,\ |r|,\alpha\le N^{C\epsilon}\)，且 \(\alpha^{-1}\) 至多为 \(N\) 的固定幂，\(F\) 支撑在固定实紧集上。各固定阶导数至多 \(N^{O_i(\epsilon)}\)。则对任意固定非负整数 \(l\)，任意固定 \(A\ge2,\ 0<\eta<1/10\)，
\[
   \left|(u\partial_u)^l \widetilde H_j(u)\right|
     \ll_{\eta,l,A}
       N^{O_{\eta,l,A}(\epsilon)+o(1)}
          (1+\alpha^{-2\theta})
                   \min(u^{-\theta-\eta},\, u^{-A}).
                                                                  \tag{M6}
\]
对 \(F\) 中额外光滑参数的有限阶偏导数及对 \(\alpha\partial_\alpha\) 的有限次作用，也有同一类型的界。后者可把 \(\alpha\) 看成参数的函数，只须其对数的所需归一化导数满足相同的小损失。

给出均匀性的细节。在 \(\Re s=-A-1/2\) 及 \(\Re s=1-\theta-\eta\) 两线，按 [Stirling 公式](https://dlmf.nist.gov/5.11.E1)，(M5) 的 Gamma 比值至多是 \(1+|r|+|\Im s|\) 的固定次幂。实 \(r\) 时，分母分子的两个虚部绝对值集合相同。纯虚 \(r\) 时实部偏移不超过 \(\theta\)，分子远离极点。在两线之间由 (M4) 知 Mellin 变换乘 Gamma 比值无极点，分子的第一个可能极点实部至少 \(1-\theta\)。

两线上 \(\widehat H_j\) 均对 \(|\Im s|\) 任意次幂快速下降，常数至多为 \(N^{O_{A,l}(\epsilon)+o(1)}(1+\alpha^{-2\theta})\)，所需下降阶数固定。具体取 \(t_0\asymp(1+\alpha)^{-2}\) 小到 \(\alpha\sqrt{2t_0}\le1\)。在 \(t\ge t_0\) 的支撑上，由 [16E §3](./16E_真素数移动标记的联合谱估计.md) 的点值界，两种核均为 \(O(N^{O(\epsilon)+o(1)}(1+\alpha^{-2\theta}))\)。对数导数也满足同类界，因为 Bessel 方程控制二阶对数导数，以稍长固定对数区间上函数的上确界及二阶导数界控制一阶导数，再递推即可。此段由分部积分。

在 \(t\le2t_0\) 用 §1 的级数和 \(F\) 的 Taylor 展开，截断到总次数 \(h+l'\le A+2\)。可按要求再提升截断阶数。连同任意有限阶对数导数，余项在截断到次数 \(b_2\) 后为
\[
      O\big(N^{O(\epsilon)+o(1)}
             (1+\alpha^{-2\theta})\, t^{b_2+1-\theta}
                                      (1+|\log t|)\big).
\]
确因实 \(|r|\ge1\) 时，级数系数中的 \(1/\sinh\pi r\) 抵消 \(1/\Gamma(1\pm2ir)\) 的指数增长，后续因子由 \(|b_3\pm2ir|\ge b_3,\ b_3\ge1\) 控制。有界参数时 \(|b_3\pm2ir|\ge b_3-2\theta\)，两支在 \(r=0\) 以差商合并，按参数作一次微分只多花 \(\log(2+\alpha+\alpha^{-1})+|\log t|\) 和级数指标的多项式因子。允许的 \(N^{O(\epsilon)}\) 包含固定次幂的 \(1+\alpha\)。余项对 Mellin 积分可反复分部。减出的各项乘固定形状的截断 \(\chi(t/t_0)\)，\(\chi\) 在零点邻域为 1。单项的 Mellin 积分为
\[
  -\frac{1}{s+\lambda}
         \int_0^\infty \chi'(t/t_0)t^{s+\lambda}\,\frac{dt}{t_0},
                  \quad \lambda=\pm ir+l'+h .
\]
分子紧支撑且远离零，分母在选定两条直线上离开零，故亦有相同的快速下降。参数近零时仍可取差商，\(\log t\) 项由微分得到。整个操作同样适用于固定阶参数导数。

于是 (M5) 左线给 \(u\ge1\) 的快速下降，移到 \(1-\theta-\eta\) 给 \(0<u\le1\) 的界，得 (M6)。以上对数求导均可在积分内进行。若主式中使用的是共轭 Fourier 系数，可对 \(\overline{f(-\bar z)}\) 使用完全相同的等式。
