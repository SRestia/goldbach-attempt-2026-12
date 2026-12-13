# 18　短关系平移及比值 Kloosterman 矩阵的区间估计

2026-12-13 新加坡。接 [inert/17](../inert/17_比值Kloosterman矩阵的六分之一临界与四重迹.md) 及 [audit03/27](../audit03/27_完整混合迹的平方根界.md)。设 \(p\) 为大素数，\(U_p=(\mathbb Z/p)^\times\)，以下矩阵在 \(\mathbb C^{U_p}\) 上，\(c\in U_p\)。令
\[
 T(m,n)=p^{-1} S(m,c\bar n;p)+p^{-1},\quad
 S(a,b;p)=\sum_{x\in U_p} e_p(a x+b\bar x),\quad
 M_a(m,m)=e_p(a m).
\]
\(T\) 酉，且与全部同时伸缩交换，证明见 inert/17 §1。本文只需如下几何输入 G。以下推导先明确按 G 为条件，待一般碰撞的几何证明复核。

**G。** 对固定 \(k\ge256\)，在两份循环下标 \((a_1,\ldots,a_k)\) 和 \((b_1,\ldots,b_k)\) 内，各自任取不超过 \(2\sqrt k\) 个不同下标的非空子集，若所有这些子集和都模 \(p\) 非零，则
\[
 \left|\operatorname{tr}\prod_{i=1}^k M_{a_i} T M_{b_i}T^*\right|
       \ll_k 1 .                                                \tag{18.1}
\]
这里 \(a,b\) 不需要是小整数。只要几何上已证下列异常条件便足够：有单字母为零，或存在 \(m\ge2\) 条不同跳边，其 \(b\) 和为零，且在按环序排列后至少 \(m-1\) 个相邻间隔内相应的 \(a\) 连段和为零。确因 \(m>2\sqrt k\) 时，最短这样的间隔长度至多 \(k/(m-1)<2\sqrt k\)。[inert/19](../inert/19_分式差图的无穷远与一次连段碰撞.md) 与 audit03/27 各自原文仅给部分碰撞情形。

## 1　结论

对固定 \(0<\epsilon<1\)，假设 G 对足够大的固定 \(k\) 都成立，则有 \(\kappa=\kappa(\epsilon)>0\)，使任意支撑于
\(0<|m|,|n|\le p^{1-\epsilon}\) 的复系数满足
\[
 \boxed{\quad
 \left|\sum_{m,n} \alpha_m\beta_n S(m,c\bar n;p)\right|
           \ll_\epsilon p^{1-\kappa}\|\alpha\|_2\|\beta\|_2.
 \quad}                                                         \tag{18.2}
\]
左边的第二个指标含逆元。[Pascadi，GAFA 36 (2026)，§1](https://doi.org/10.1007/s00039-026-00746-0) 的两个原区间版本不能直接代入此处。以下由平移后的高矩加伸缩得到 (18.2)。

## 2　对所有平移区间先取正迹

记 \(P_I\) 为某个模 \(p\) 循环区间 \(I\) 在单位上的坐标投影，\(Q_J=T P_J T^*\)。区间可不含 0，以下统一限制 \(|I|,|J|\le H\)，不限制中心。定义
\[
 Z_k=\sup_{I,J}\operatorname{tr}(P_I Q_J P_I)^k .
\]
有 \(0\le Z_{k+1}\le Z_k\le p\)，且 \(\|P_I Q_J\|_{2k}^{2k}\le Z_k\)，下标是 Schatten 范数。下面证明递推式
\[
 \boxed{\quad
   Z_k\ll_k (\log(2p))^{2k}
                +\frac Hp\, Z_{\lfloor\sqrt k/16\rfloor},
                 \qquad k\ge256 .
 \quad}                                                         \tag{18.3}
\]
将迹按幂的循环性写成 \(\operatorname{tr}(P_I Q_J)^k\)。用
\[
 P_I=\sum_{a\bmod p}\widehat{1_I}(a)M_a,\qquad
 \widehat{1_I}(a)=p^{-1}\sum_{y\in I}e_p(-a y).
\]
注意右端求和以完整循环区间为准，包括可能出现的 0，左端再限于单位空间。由等比级数，系数绝对质量为 \(O(\log(2p))\)。\(P_J\) 同样展开。对满足 G 中不碰撞条件的项，用 (18.1)，总费即第一项。

其余项为有限个线性事件的并。对它们精确容斥，每项指定若干个非空子集和为零，至少指定一条。每个条件用
\[
    1_{\sum_{i\in L} a_i=0}=
         \frac1p\sum_{u\bmod p}e_p\left(u\sum_{i\in L}a_i\right)
\]
或 \(b_i\) 版本。即使关系线性相关也照此逐条展开。此时对原来的 \(a,b\) 分别求和，重新得到
\[
         \operatorname{tr}\prod_{i=1}^k P_{I_i} Q_{J_i} ,
                                                               \tag{18.4}
\]
其中各区间均为原区间平移。任选一条指定关系，固定其余关系的平移参数。若选的是 \(a\) 关系，只有相应的 \(P\) 在平移，个数 \(1\le l\le2\sqrt k\)，平移参数同为 \(-u\)。若选的是 \(b\) 关系，交换两类投影后循环移位，完全相同。记移动类为 \(X_i\)，另一类为 \(Y_i\)。每个移动投影均有
\[
     \mathbb E_{u} X_i(u)\ \le\ (H/p)\,\mathrm{Id}.
\]

在 \(k\) 个 \(X\) 位置中，相邻两移动位置之间最长的未移动段长度 \(h\ge(k-l)/l\ge \sqrt k/2-1\)。只一个移动位置时，取同一位置两次作端点。按循环性重新编号，(18.4) 的形式为
\[
 \operatorname{tr}\bigl(X_0(u)\,C\,D\,X_{h+1}(u)\,B(u)\bigr),
\]
其中 \(B(u)\) 为收缩，\(a=\lfloor h/2\rfloor\)，
\[
 C=Y_0 X_1 Y_1\cdots X_a Y_a,\qquad
 D=Y_a X_{a+1}Y_{a+1}\cdots X_hY_h .
\]
此处用 \(Y_a^2=Y_a\)，单移动位置情形再用 \(X_0^2=X_0,\ B=\mathrm{Id}\)。由 Hilbert–Schmidt 不等式再对 \(u\) 用 Cauchy，
\[
 \begin{split}
 \mathbb E_u|\operatorname{tr}(X_0 C D X_{h+1} B)|
 &\le \big(\mathbb E_u\|X_0(u) C\|_2^2\big)^{1/2}
                  \big(\mathbb E_u\|D X_{h+1}(u)\|_2^2\big)^{1/2}\\
 &\le (H/p)\|C\|_2\|D\|_2 .
 \end{split}
\]
对 \(C\) 的 \(a\) 对 \(Y_{i-1}X_i\) 用 Schatten Hölder，最后的 \(Y_a\) 用算子范数 1，得 \(\|C\|_2\le Z_a^{1/2}\)。同理 \(\|D\|_2\le Z_{h-a}^{1/2}\)。该 Hölder 也可将平方展开后直接用 [paths/19A](../paths/19A_互异素数标签的仿射回路.md) (Y3)，把首末正交投影的收缩先去掉。两下标均至少 \(\lfloor\sqrt k/16\rfloor\)。固定 \(k\) 时容斥项数是常数，得 (18.3)。

若 \(H\le p^{1-\delta}\)，取固定整数 \(m>1/\delta\)，再取 \(k\) 足够大，使将 \(k\mapsto\lfloor\sqrt k/16\rfloor\) 迭代 \(m\) 次前每次均可用 (18.3)。末端用 \(Z_j\le p\)，得
\[
             Z_k\ll_{\delta,k}(\log(2p))^{2k}.                 \tag{18.5}
\]
此法 \(k\) 很大，尚未优化。

## 3　小整数伸缩

取 \(H=\lfloor p^{1-\epsilon/2}\rfloor\)，\(L=\lfloor p^{\epsilon/3}\rfloor\)，取 \(k\) 满足 (18.5)。设 \(f\) 是单位向量，支撑于 \(0<|n|\le p^{1-\epsilon}\)。记 \(\lambda\) 为 \(Tf\) 限于同一中心区间的二范数。对 \(1\le s\le L\) 记 \(f_s(x)=f(x/s)\)。设 \(P\) 投影到中心区间 \(|n|\le\lfloor H/3\rfloor\)。当 \(p\) 充分大时 \(P f_s=f_s\)，且 \(\|P T f_s\|_2\ge\lambda\)，因 \(T\) 与伸缩交换。置 \(A=P T^* P T P\)。函数 \(t\mapsto t^k\) 的凸性给
\[
                   \langle f_s,A^k f_s\rangle\ge\lambda^{2k}.
\]
这些向量具有统一的近正交性
\[
       \left\|\sum_{s\le L}z_s f_s\right\|_2^2
                 \le p^{o(1)}\sum_s |z_s|^2 .
\]
确因 \(s n\) 全部落在 \((-p/2,p/2)\)，模 \(p\) 碰撞已是整数碰撞，每个非零积的表示数至多其约数个。由 Cauchy 即得。因此 \(\|\sum_s f_s f_s^*\|_{\rm op}\le p^{o(1)}\)，于是
\[
          L\lambda^{2k}\le p^{o(1)}\operatorname{tr}A^k
                           \le p^{o(1)}Z_k .
\]
最后一步用两矩阵 \(P T P\) 与其伴随的奇异值相同。由 (18.5) 可取 \(\lambda\ll p^{-\epsilon/(7k)}\)。删去 \(T\) 中的 \(1/p\) 项在原中心区间仅费 \(O(p^{-\epsilon})\) 的算子范数，得到 (18.2)。


