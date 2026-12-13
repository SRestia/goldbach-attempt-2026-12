# 在原短窗中把高值中心的比例提高到 \(1-o(1)\)

这是对同目录 [r2_window.md](r2_window.md) 第 9 节的改进。唯一未在本文重写的解析输入是该文从 GRH 推出的式 (8) 及素数计数估计。下文列明它们的使用范围。没有查阅外部文献。本文没有证明每个起点的稳定性。

## 1. 结论和量词

全文取自然对数。记 \(N\) 为充分大偶数，
\[
 L=\log N,\qquad t=\log L,\qquad w=\log t,\qquad
 L^6/w^2\le J\le L^6,\qquad J\in\mathbb N.
\]
窗口含 \(M_j=N+2j,\ 1\le j\le J\)。原窗口 \(J=\lceil L^6/4096\rceil\) 对充分大 \(N\) 在此范围内。对奇数 \(m\ge3\) 和偶数 \(M\ge6\)，定义
\[
 F(m)=\sum_{p\mid m,\ p\ {\rm prime}}(p/m)^2,\qquad
 k_M=\lceil4\log M\rceil,
\]
\[
 T(M)=\left(\frac1M\sum_{\substack{3\le n\le M-3\\n\ {\rm odd}}}
 (n/M)^{2k_M}[F(n)F(M-n)]^{k_M}\right)^{1/(2k_M)}.
\]

**定理。** 在 GRH 下，对每个固定 \(0<\varepsilon<1/4\)，一致地有
\[
 \#\{j\le J:T(M_j)<1-\varepsilon\}
       \ll_\varepsilon \frac{L^3\sqrt J}{w}.                       \tag{1}
\]
更具体地，除至多上述数量的中心外，每个 \(M_j\) 都有 \(\gg_\varepsilon N/L^2\) 个配对，其小端落在 \([\varepsilon N/4,\varepsilon N/2]\)。

所以原窗口内的例外比例为 \(O_\varepsilon(1/w)\)。若取 \(J=\lceil L^6/w\rceil\)，例外比例仍为 \(O_\varepsilon(w^{-1/2})\)。在原窗口内，考虑额外条件
\[
 \frac{w}{J}\#\{1\le j\le J:T(M_j)-T(N)\le0.60\}
      \longrightarrow\infty .                                    \tag{2}
\]
由 (1) 取 \(\varepsilon=0.01\)，满足 (2) 的起点有 \(T(N)\ge0.39\)。无配对时却有 \(T(N)\le\sqrt{34}/15<0.389\)，因为任一奇合数的 \(F\) 至多为 \(1/3^2+1/5^2\)，见 r2_window.md 第 2 节。反向若每个充分大偶数都有配对，较大端的一项给 \(T(N)\ge e^{-1/8}/2>0.44\)，又 \(T(M)\le1\)，于是 (2) 自动成立。条件 (2) 在 GRH 下与目标等价，本文仅把所需的局部稳定性减弱到上述形式。

## 2. 需要联合控制的频率

记 \(e(u)=\exp(2\pi i u)\)，\(\|u\|\) 为到最近整数的距离。积分取圆周上的标准化 Lebesgue 测度。下文 \(I\) 是 \([cN,CN]\) 内的区间，\(0<c<C\) 固定。设 \(Q=\lfloor\sqrt J\rfloor\)，写
\[
\begin{aligned}
 S_I(\alpha)&=\sum_{n\in I}\Lambda(n)e(n\alpha),&
 K_I(\alpha)&=\sum_{n\in I}e(n\alpha),\\
 B_I(\alpha)&=\sum_{q\le Q}\ \sum_{\substack{a\bmod q\\(a,q)=1}}
 \frac{\mu(q)}{\varphi(q)}K_I(\alpha-a/q)
          \mathbf1_{\{\|\alpha-a/q\|\le1/(4J)\}},&
 R_I&=S_I-B_I .
\end{aligned}
\]
包含 \(q=1\) 项。不同既约分数的距离至少为 \(1/Q^2\ge1/J\)，所以主弧支撑不交。由 Parseval 和素数计数，
\[
 \int|S_I|^2\ll NL,\qquad
 \int|B_I|^2\ll N\sum_{q\le Q}1/\varphi(q)\ll Nt,\qquad
 \int|R_I|^2\ll NL.                                               \tag{3}
\]
这里及下文的常数可依赖 \(c,C\)。第二个估计可将 \(q/\varphi(q)=\prod_{\ell\mid q}(1+1/(\ell-1))\) 展开求和。

取素数集
\[
 \mathcal P=\{p:\exp(t^{1/3})\le p\le \exp(t^{1/2}),\quad
                        p\ {\rm prime}\}.
\]
下面使用的 \(m\) 取 \(1\)、\(\mathcal P\) 中单个素数、或其中两异素数之积。因而 \(m\le\exp(2\sqrt t)=L^{o(1)}\)，\(m/\varphi(m)\ll1\)。记
\[
 U=\frac{NL^2}{\sqrt J}.
\]

**联合局部估计。** 一致地对任意频率 \(\alpha\) 有
\[
 \sum_{b\bmod m}
   \int_{\|\theta-\alpha-b/m\|\le1/J}
     |R_I(\theta)|^2\,d\theta
 \ll \sqrt m\,U.                                                 \tag{4}
\]
逐弧估计只给 \(O(mU)\)。这里的 \(\sqrt m\) 对后面的筛至关重要。

### 2.1 共同模数及特征正交性

由 r2_window.md 第 9.1 节式 (8)，在那里取参数上限 \((\log N)^8\)，对所有 \(q\le L^4\)、模 \(q\) 的任意狄利克雷特征 \(\chi\)、整数 \(1\le u\le L^8\)，有
\[
 \sum_{c'N\le x\le C'N}
 \left|\sum_{x<n\le x+u}\chi(n)\Lambda(n)-\delta_\chi u\right|^2
 \ll N\big(uL^2+L^4\log^2(2L)\big).                              \tag{5}
\]
其中 \(x\) 取整数，\(0<c'<c<C<C'\) 固定，\(\delta_\chi\) 为主特征指示量。该推导以 GRH 保证非平凡零点的实部为 \(1/2\)，每单位高度零点数为 \(O(\log(q(2+|v|)))\)，截断至高度约 \(N\) 时每个特征的显式公式余项一致为 \(O(L^2\log(2L))\)。式 (5) 的最后一项保留了这个余项的平方。还使用该文式 (5) 的 \(q=1\) 情形给出的 \(\pi(x)\sim x/\log x\)。

令 \(Q_0=\lfloor\sqrt{J/m}\rfloor\)。用抽屉原理取 \(d\le Q_0\) 和整数 \(a\)，使
\[
 |m\alpha-a/d|\le1/(dQ_0).
\]
令 \(q=md,\ \beta=\alpha-a/q,\ v=\lfloor qQ_0/8\rfloor\)。于是
\[
 q\le\sqrt{mJ}<L^4,\quad
 |\beta|\le1/(qQ_0),\quad
 L^{3-o(1)}\le v\le J/8,\quad |\beta|v\le1/8 .
\]
所有 \(\alpha+b/m\) 用共同的 \(q\) 近似。写 \(r_b=(a+bd)/q\)，其约分后分母为 \(q_b\)。在模 \(q\) 的可逆类上展开
\[
 e(r_b n)=\sum_{\chi\bmod q} c_{b,\chi}\chi(n),\qquad
 c_{b,\chi_0}=\mu(q_b)/\varphi(q_b)=:\kappa_b .
\]
主特征系数由可逆类投影到模 \(q_b\) 的均匀性和容斥得到。矩阵 \(C=(c_{b,\chi})\) 的行 Gram 矩阵为
\[
 (CC^\ast)_{b,b'}=\frac1{\varphi(m)}
           \sum_{u\bmod m,\ (u,m)=1}e((b-b')u/m).
\]
因为 \(m\mid q\)，从模 \(q\) 的可逆类到模 \(m\) 的投影也是均匀的。由有限傅里叶正交性，此矩阵的算子范数为 \(m/\varphi(m)\ll1\)。

令 \(a_{b,n}=\mathbf1_I(n)(\Lambda(n)e(r_b n)-\kappa_b)\)。把 (5) 中所有特征的误差看成向量，先乘 \(C\)，再对 \(x\) 求平方和，得
\[
 \sum_b\sum_{x\in\mathbb Z}
 \left|\sum_{x<n\le x+u}a_{b,n}\right|^2
 \ll qN\big(uL^2+L^4\log^2(2L)\big) \quad(1\le u\le v).
\]
这里三类边界均可直接核对。只对整块包含于 \(I\) 的 \(x\) 使用 (5)。与两个端点相交的块共 \(O(J)\) 个，每块绝对值为 \(O(JL)\)。与模数不互素且 \(\Lambda(n)\ne0\) 的漏项均为整除 \(q\) 的素数的幂，至多 \(O(L^2)\) 个，每项影响至多 \(J\) 个起点。即使在这两类误差中乘上 \(m\)，也只是多项式对数大小，可以吸收。

分部求和加入相位 \(e(\beta n)\)，关于 \((b,x)\) 的二范数至多为上述各前缀的统一上界乘 \(1+2\pi|\beta|v\)。因 \(L^4\log^2(2L)=o(vL^2)\)，得到
\[
 \sum_{b,x}\left|\sum_{x<n\le x+v}a_{b,n}e(\beta n)\right|^2
 \ll qNvL^2.
\]
对起点 \(x\) 用 Parseval，左侧为
\[
 \sum_b \int_0^1
 \left|\sum_n a_{b,n} e((\beta+s)n)\right|^2
 \left|\sum_{l=1}^v e(ls)\right|^2 ds .
\]
在 \(\|s\|\le1/J\) 上，第二个绝对值 \(\gg v\)。故 (4) 中若用 \(S_I(\theta)-\kappa_b K_I(\theta-r_b)\) 替换 \(R_I(\theta)\)，则左侧
\[
 \ll qNL^2/v\ll NL^2/Q_0\ll\sqrt m\, U.                           \tag{6}
\]

### 2.2 从共同近似回到主弧

在 \(r_b\) 的 \(1/(4J)\) 邻域外，\(|K_I(\theta-r_b)|\ll J\)，对长 \(2/J\) 的积分弧只贡献 \(O(J)\) 的平方积分。若 \(q_b>Q\)，则整个对应主项的平方积分也至多
\(O(N/\varphi(q_b)^2)=O(N/Q_0^{3/2})\)。这里使用 \(\varphi(h)\gg h^{3/4}\)，由对充分大素数 \(\ell\) 使用 \(1-1/\ell\ge\ell^{-1/4}\) 即得。

积分弧还能遇到常数条其他主弧。若其中一条中心 \(a'/q'\ne r_b\bmod1\)，则
\[
 1/(qq')\le\|a'/q'-r_b\|\le 1/(qQ_0)+2/J,\qquad qQ_0\le J,
\]
所以 \(q'\gg Q_0\)，这条主弧的平方积分也是 \(O(N/Q_0^{3/2})\)。若 \(q_b\le Q\)，自身支撑内的主项与 \(B_I\) 完全相同。所有替换误差合计
\[
 O\big(mJ+mN/Q_0^{3/2}\big)=o(NL^2/Q_0),
\]
其中用到 \(m=L^{o(1)}\) 和 \(Q_0\ge L^{3-o(1)}\)。这就证明了 (4)。

## 3. 高能量频带和有理平移

将圆周等分成 \(J\) 个半开小弧。令 \(E\) 为满足 \(\int_{\mathcal I}|R_I|^2>U/w\) 的小弧 \(\mathcal I\) 之并，弧数记为 \(M\)。由 (3)、(4) 有
\[
 M\ll w\sqrt J/L\le w L^2,\qquad
 \sup_\alpha\#\{b\bmod m:\alpha+b/m\in E\}\ll w\sqrt m .           \tag{7}
\]
第二式因为每个入选点的 \(1/J\) 邻域包含它所在的整个小弧。

下文的算子作用在 \(L^2(E)\) 上，函数在 \(E\) 外补零。记 \(\tau_y f(x)=f(x+y)\)，定义
\[
 U_d=\mathbf1_E\sum_{a\bmod d,\ (a,d)=1}\tau_{a/d}\mathbf1_E,
 \qquad V_d=\sum_{l\mid d}U_l
 =\mathbf1_E\sum_{a\bmod d}\tau_{a/d}\mathbf1_E .
\]
这里 \(U_1\) 是恒等算子，与第 2 节无下标的标量 \(U\) 区别开。各算子自伴且保持非负函数。\(V_d\) 还半正定，因为全圆上的 \(d\) 个平移之和是正交投影的 \(d\) 倍。由 (7) 的行和界及对称性，
\[
 \|V_m\|\ll w\sqrt m \quad(m=1,p,pq;\ p,q\in\mathcal P,\ p\ne q). \tag{8}
\]

**平移估计。** 对上面的 \(E\)，
\[
 \left\|\sum_{p\in\mathcal P}\frac{U_p}{p}\right\|
 +\left\|\sum_{\substack{p,q\in\mathcal P\\p\ne q}}
                        \frac{U_{pq}}{pq}\right\|=o(1).             \tag{9}
\]
算子范数均取 \(L^2(E)\to L^2(E)\)。以下给出证明。

### 3.1 路径计数的通用估计

令 \(\mathcal P_P\) 为 \(\mathcal P\) 在二进区间 \([P,2P)\) 内的部分，\(Q'\) 表示另一个二进尺度。可令 \(P,Q'\) 取 \(2\) 的整数幂，两组要么不交要么相同。下表列出将要估计的三类算子 \(X\)。

| \(X\) | 每步变化的素数标签 | \(R\) |
|---|---|---|
| \(\sum_{p\in\mathcal P_P}U_p\) | \(p\) | \(2P\) |
| \(\sum_{q\in\mathcal P_{Q'},\,q\ne p}U_{pq}\)，\(p\) 固定 | \(q\) | \(2Q'\) |
| \(\sum_{p\in\mathcal P_P,\,q\in\mathcal P_{Q'},\,p\ne q}U_{pq}\) | \(p,q\) | \(4PQ'\) |

第三行按有序对取和。令
\[
 k=\left\lfloor\frac{2.8t}{\log R}\right\rfloor,\qquad x=\|X\|.
\]
所有这些尺度上一致有 \(k\to\infty,\ \log k=O(\log t)\)，且 \(R^k\le L^{2.8}\)。展开 \(X^k\)，每项相当于连续平移 \(k\) 次，每一步都要留在 \(E\)。

先看所有变化标签两两不同的路径。总平移是有理数，分母至多 \(R^k\)，第二行至多 \(pR^k\)。因为 \(p\le\exp(\sqrt t)=L^{o(1)}\)，不同总平移之间的圆周距离至少 \(L^{-5.6-o(1)}>1/J\)。从任何给定起点出发，终点属于 \(E\)，故至多有 \(M\) 种不同总平移。

每个变化标签都是素数，只在一步的分母中出现，分子与之互素，所以约分后必留在总分母中。给定总平移后即知道所有变化标签。把这些标签派给各步至多有 \((2k)!\) 种方法。对每个变化素数 \(r\)，将总平移乘以 \(r\)，在模 \(r\) 下将所有与 \(r\) 互素的分母求逆，就能恢复该步分子模 \(r\) 的值。由中国剩余定理，第一行和第三行的各步平移随之确定。第二行的固定素数 \(p\) 还可能使每步多出至多 \(p\) 个选择。

因此这些路径的行和、列和均不超过
\[
 B_k=M(2k)! \quad\text{或第二行的}\quad M(2k)!\,p^k .
\]
这里列和可用反向路径来数。对每行用柯西，再换元积分用列和界，此部分的算子范数至多 \(B_k\)。

对每个变化标签 \(r\)，合并 \(X\) 中包含它的项为 \(X_r\)，将其中每个 \(U_m\) 换为 \(V_m\) 得 \(Y_r\)。记 \(D=\max_r\|Y_r\|\)。因为 \(|X_rf|\le Y_r|f|\) 且 \(Y_r\) 半正定，
\[
 \sum_r\|X_rf\|_2^2
 \le\sum_r\|Y_r|f|\|_2^2
 \le D\left\|\sum_rY_r\right\|\|f\|_2^2 .
\]
若第 \(i\) 和第 \(j\) 步共享某标签，\(i<j\)，对应路径在非负函数上由
\[
 X^{i-1}\left(\sum_rX_r X^{j-i-1}X_r\right)X^{k-j}
\]
支配。对括号内的自伴算子估计二次型，得整个乘积的范数至多 \(x^{k-2}D\|\sum Y_r\|\)。所有路径的系数非负，可以对重复标签的位置对求并集上界。又因 \(X\) 自伴，\(\|X^k\|=x^k\)。故
\[
 x^k\le B_k+k^2 x^{k-2}D\,\Big\|\sum_rY_r\Big\| .
\]
特别地，若 \(\|\sum Y_r\|\ll x+A_0\)，分别考虑右端哪一项至少为左端的一半，可得
\[
 x\ll B_k^{1/k}+k^2D+k\sqrt{D A_0}.                              \tag{10}
\]

### 3.2 三次应用路径估计

由 \(M\ll wL^2\) 和 \(k\) 的选取，
\[
 \big(M(2k)!\big)^{1/k}\le R^{2/2.8+o(1)} .
\]
误差对所有尺度一致，因为 \(\log R\gg t^{1/3}\)，\(\log R\ll\sqrt t\)。\(w,k\) 的任意固定次幂均可吸收进 \(\min(P,Q')^{o(1)}\)。

1. 第一行中 \(D\ll w\sqrt P\)，\(\sum Y_r=X+|\mathcal P_P|U_1\)，故 \(A_0\ll P\)。由 (10)，\(x\le P^{3/4+o(1)}\le P^{0.8}\)。
2. 第二行中 \(D\ll w\sqrt{pQ'}\)，且
   \[
   \sum_r Y_r=X+\sum_{q\ne p} U_q+\#\{q\ne p\}\,V_p ,
   \]
   这里 \(q\) 只取指定组中的素数。由第一行、(8) 及非负支配，可取 \(A_0\ll w Q'\sqrt p\)。由 (10)，\(x\le p (Q')^{0.8}\)。这里固定 \(p\) 的大小不必与 \(Q'\) 同阶。
3. 第三行令 \(P_\ast=\min(P,Q')\)。固定某个标签 \(p\) 后，包含它的 \(V_{pq}\) 之和正是第二行中的 \(\sum Y_r\)，若两组重合则至多多一个因子 \(2\)。交换两组也一样。由第二行的估计，
   \[
   D\ll PQ' P_\ast^{-0.16}.
   \]
   每个有序对出现于两个 \(Y_r\)，而 \(V_{pq}=U_{pq}+U_p+U_q+U_1\)。用第一行估计单标签之和，再乘另一组的大小，得 \(\|\sum Y_r\|\ll x+PQ'\)。于是 (10) 给
   \[
   x\ll PQ' P_\ast^{-0.06}.
   \]

若将非负平移的各个系数减小，其算子范数不会增加，因为可先对输入函数取绝对值。故把第一行和第三行的界分别除以 \(P\) 和 \(PQ'\) 即控制 (9) 的相应二进块。有 \(O(\sqrt t)\) 组，最小尺度至少为 \(\tfrac12\exp(t^{1/3})\)，求和仍为 \(o(1)\)。这证明了 (9)。

## 4. 在逆傅里叶系数上筛掉小素因子

设 \(f\in L^2(E)\)，用 \(\widehat f(n)=\int f(\theta)e(-n\theta)\,d\theta\)。Parseval 给出
\[
 \sum_{\substack{n\in\mathbb Z\\d\mid n}}|\widehat f(n)|^2=\frac1d\langle f,V_df\rangle,
\]
其中 \(d\) 为任意正整数。令
\[
 Z(n)=\#\{p\in\mathcal P:p\mid n\},\qquad
 \lambda=\sum_{p\in\mathcal P}1/p\sim w/6 .
\]
最后的渐近式由素数定理分部求和得到。对这个二阶矩作精确展开，有
\[
\begin{aligned}
 \sum_n |\widehat f(n)|^2 (Z(n)-\lambda)^2
 &=\left(\lambda-\sum_{p\in\mathcal P}p^{-2}\right)\|f\|_2^2\\
 &\quad+\left\langle f,
  \left(\sum_p(1/p-2/p^2)U_p+\sum_{p\ne q}\frac{U_{pq}}{pq}\right)f
  \right\rangle .
\end{aligned}
\]
最后两和在 \(\mathcal P\) 上取，双和按有序对取。由 (9)，第二行绝对值为 \(o(\|f\|_2^2)\)，一致于 \(f\)。对任意 \(|n|\asymp N\) 的素数或负素数，\(Z(n)=0\)。因此
\[
 \sum_{\substack{|n|\asymp N\\ |n|\ {\rm prime}}}
           |\widehat f(n)|^2\ll\frac{\|f\|_2^2}{w}.                \tag{11}
\]
这里用到真实整数的整除关系，特别是素数不会被 \(\mathcal P\) 中的素数整除。该步本身也适用于大素数的任意子集。

## 5. 卷积误差和主项

取 \(I_1=[\varepsilon N/4,\varepsilon N/2]\)，\(I_2=[N/2,2N]\)，记 \(Y=\varepsilon N/4\)。用下标 \(1,2\) 代表相应区间，\(E\) 取自 \(R_1\)。给定复数 \(c_j\)，写
\[
 P(\theta)=\sum_{j=1}^J c_j e(-2j\theta).
\]
对第 3 节的等分小弧，
\[
 \sum_\mathcal I\sup_\mathcal I |P|^2
 \le J\int|P|^2+2\int |PP'|\ll J\sum_j|c_j|^2.
\]
由 (4) 取 \(m=1\)，对 \(i=1,2\) 有 \(\int|R_iP|^2\ll UJ\sum|c_j|^2\)。在 \(E\) 外，由定义还可将 \(R_1\) 这一界除以 \(w\)。

用恒等式
\[
 S_1 S_2-B_1 B_2=R_1 S_2+B_1 R_2.
\]
对乘上 \(P(\theta)e(-N\theta)\) 后的积分，第二项用 (3) 得平方上界 \(O(Nt\,UJ\sum|c_j|^2)\)。第一项在 \(E\) 外的积分平方至多 \(O(NL\,UJ\sum|c_j|^2/w)\)。在 \(E\) 上取
\[
 f=\mathbf1_E R_1P e(-N\theta).
\]
则第一项在 \(E\) 上的积分为 \(\sum_{n\in I_2}\Lambda(n)\widehat f(-n)\)。对素数项用 (11) 和 \(\sum_{n\in I_2}\Lambda(n)^2\ll NL\)，对真素数幂用 \(\sum_{p^a\in I_2,a\ge2}\log^2 p\ll\sqrt N L^3\) 及 Parseval。故积分平方
\[
 \ll (NL/w+\sqrt N L^3)\|f\|_2^2
 \ll (NL/w)\,UJ\sum|c_j|^2 .
\]
合并三项，因 \(t=o(L/w)\)，再对 \(c_j\) 作有限维对偶，得
\[
 \sum_{j\le J}\left|\int (S_1S_2-B_1B_2)e(-M_j\theta)\,d\theta\right|^2
 \ll N^2 L^3\sqrt J/w.                                           \tag{12}
\]

最后核对主项。设 \(C_2=\prod_{\ell>2}(1-(\ell-1)^{-2})\)，其中 \(\ell\) 遍历素数，记
\[
 \mathfrak S(M)=2C_2\prod_{\substack{\ell\mid M\\\ell>2}}
                     \frac{\ell-1}{\ell-2},\quad
 \mathfrak S_Q(M)=\sum_{q\le Q}\frac{\mu(q)^2}{\varphi(q)^2}
                       \sum_{a\bmod q,\ (a,q)=1}e(-Ma/q).
\]
由于支撑不交，\(B_1B_2\) 的 \(M_j\) 次系数为
\[
 (Y+O(1))\mathfrak S_Q(M_j)+O(J\log(2Q)).
\]
确切地说，\(M_j-I_1\subset I_2\)，故几何和 \(K_1K_2\) 的系数为 \(Y+O(1)\)。把每条平移回原点的主弧补到全圆，未加权的积分误差由 \(|K_i(\theta)|\ll1/\|\theta\|\) 得 \(O(J)\)。再用 \(\sum_{q\le Q}1/\varphi(q)\ll\log(2Q)\)。

内层的 Ramanujan 和为 \(\sum_{d\mid(q,M)}d\mu(q/d)\)。无限级数对固定 \(M\) 绝对收敛，偶数处的欧拉乘积为 \(\mathfrak S(M)\)。利用 \(d\mid M_j\) 的次数至多 \(2J/d+1\)，在无平方因子 \(q=dk\) 上拆开欧拉函数，得
\[
 \frac1J\sum_{j\le J}|\mathfrak S(M_j)-\mathfrak S_Q(M_j)|
 \le 2\sum_{dk>Q}\frac{1}{\varphi(d)^2\varphi(k)^2}
   +\frac1J\sum_{d\le2N}\frac{d}{\varphi(d)^2}
              \sum_{k\ge1}\frac{1}{\varphi(k)^2}
 \ll Q^{-1/2}+L/J .
\]
使用了 \(\sum_d\sqrt d/\varphi(d)^2<\infty\) 以及 \(\sum_{d\le x}d/\varphi(d)^2\ll\log(2x)\)，两式都由展开欧拉因子得到。故尾部超过 \(C_2/2\) 的中心数为 \(O(J^{3/4}+L)=o(L^3\sqrt J/w)\)。由 (12)，卷积误差超过 \(C_2 Y/4\) 的中心数为 \(O_\varepsilon(L^3\sqrt J/w)\)。

其余中心的 \(\Lambda\) 加权配对数至少为 \(C_2Y\)，因为 \(\mathfrak S(M_j)\ge2C_2\) 且 \(J\log(2Q)=o(Y)\)。逐中心剔除真素数幂至多损失 \(O(\sqrt N L^3)\)。从而至少有常数倍 \(N/L^2\) 个不同配对，其大端占比至少 \(1-\varepsilon/2\)。保留这些项，按中心各自的 \(k_{M_j}\) 开根，
\[
 T(M_j)\ge (1-\varepsilon/2)(c_\varepsilon/L^2)^{1/(2k_{M_j})}
          >1-\varepsilon
\]
对充分大 \(N\) 一致成立。定理得证。

## 6. 起点与窗口的区别

即使删去 \(N\) 的全部配对大端点，r2_window.md 第 9.6 节的三条线性式筛仍保证每个 \(j>0\) 上只损失 \(o(N/L^2)\) 个上述配对。该估计对这里的窗口依然成立，因为只用到了 \(j>0\) 和 \(J=o(N)\)。取 \(\varepsilon=0.01\)，这些中心仍能保留足够多的配对给出 \(T_A(M_j)>0.99\)，而删除后的 \(T_A(N)<0.389\)。所以不超过 \(0.60\) 的上跳及下降只有 \(O(J/w)\) 个。沿 \(N_i=1000^i\) 同时删除各批次，可按该文第 8 节构成一个固定的相对密度 \(1\) 的集合，在无穷多个中心违反 (2)。

由此，窗口密度的提高并未给出起点本身的下界。要得到所有充分大偶数的结论，仍需独立证明 (2) 或给出其他逐点输入。
