# 同时比较两个乘子的逐点奇偶下界

采用题设 GRH。本文证明对每个固定 \(\epsilon>0\)，所有充分大整数 \(N\) 及任意 \(a,b\in\{1,-1\}\)，有
\[
 \boxed{\quad
 \#\{1\le x<N:\lambda(x)=a,\ \lambda(N-x)=b\}
 \gg_\epsilon \frac N{(\log\log N)^{1+\epsilon}} .
 \quad} \tag{9}
\]
这里 \(\Omega\) 按重数计，\(\lambda=(-1)^\Omega\)。保留 (9) 编号以便对照本轮其它稿。此结论允许偶因子、平方因子和多因子，不给出哥德巴赫结论。没有检索外部文献，不主张文献优先权。

记 \(L=\log N,\ \ell=\log L\)。对每个模数 \(M\)，令 \(f_M\) 在 \(\mathbb Z/M\mathbb Z\) 上取最小正代表的刘维尔函数值，零点取零。写 \(f=f_N\)，给定 \(\tau=\pm1\)，记
\[
 E=\#\{x:f(-x)\ne\tau f(x)\},\qquad
 E_b=\#\{x:f(bx)\ne\lambda(b)f(x)\}.
\]
只需反证没有一列趋向无穷的 \(N\) 使 \(E/N\le\ell^{-1-\epsilon}\)，可取 \(0<\epsilon<1\)。本证明只使用 jiu1_r2_reflection.md 第 3 节初等不等式和 jiu1_r2.md 第 2 节的固定幂损失特征和界，无需更精细的零点估计。

## 1. 取样的两种构造

取 \(0<\delta<\epsilon/8\)，\(H\to\infty,\ H\le L^{20}\)，\(N/L\le M\le N\)。令 \(B=C_\delta\log H\)，其中常数充分大。以下以 \(x\) 表示模 \(M\) 的元素。构造一族等权置换 \(T\)，用 \(u=T x\) 表示其在 \([0,M)\) 的代表。对任一整数 \(2\le A\le H\)，除了 \(O(M H^{-10})\) 个 \(x\)，有
\[
 \Pr_T(0<T x<M/A)\ge 1/(4A). \tag{1}
\]
各 \(A\) 可以有不同例外集。取样族固定，不依赖 \(A\)。

若 \(D=\prod_{r\le B,\ r\mid M,\ r\ {\rm prime}}r\ge H^{30}\)，则用 \(T x=x+h\)，\(h\) 遍历 \(M/D\) 的全部倍数模 \(M\)。这时 (1) 无例外。若 \(M=N\)，每个这样的 \(h\) 都满足
\[
 \#\{x:f(x+h)\ne f(x)\}\le 2\sum_{r\le B,\ r\mid N}E_r ,
 \tag{2}
\]
其中及下文 \(r\) 仅取素数。这是因为 \(f(rx)\) 在任一 \(N/r\) 的倍数平移下不变，再用中国剩余定理表示 \(h\)。

其余情形取 \(T x=kx\)，\(k\in\mathcal K\)，由不整除 \(M\) 的 \(r\le B\) 作乘积，令 \(\Omega(k)\ll_\delta (\log H)^{1+\delta}\)。若 \(M=N\)，由每个 \(r\) 可逆，
\[
 E_k\le\Omega(k)\max_{r\le B,\ r\nmid N}E_r. \tag{3}
\]
具体地，因 \(\log D<30\log H\)，由素数定理在 \([B/2,B]\) 中可选出
\(m=\lceil100\delta^{-1}\log H/\log\log H\rceil\) 个不整除 \(M\) 的素数。每个指数独立取 0 到 \(\lfloor(\log H)^\delta\rfloor\)，得到至少 \(H^{90}\) 个不同乘积，均小于 \(M^{1/10}\)。贪心选出至少 \(H^{30}\) 个，要求不同者不存在 \(i k=j k'\) 且 \(1\le i,j\le H^{20}\)。每选一次至多排除 \(H^{40}\) 个。大小限制也排除了相同范围的模 \(M\) 同余，包括异号的情形。

取周期 1 的三角帽函数 \(w\)，在 \([0,1/A]\) 外为零，端点为零，中点为 1，两边线性。其常数系数为 \(1/(2A)\)，其它系数模长 \(\ll\min(1/A,A/j^2)\)。截到 \(|j|\le H^{20}\) 时一致误差 \(O(H^{-19})\)。因非零频率 \(jk\bmod M\) 全部互异，正交性给
\[
 \frac1M\sum_x\left|\mathbb E_k w(kx/M)-\frac1{2A}\right|^2
 \ll|\mathcal K|^{-1}+H^{-38}.
\]
这证明 (1)。若乘子统一除以一个模 \(M\) 单位，频率分离完全不变。

## 2. 从反射得到中间尺度的有效取样

当 \(M=N\) 时，令 \(\eta\) 为 (2) 或 (3) 的右侧除以 \(N\) 后的统一上界。对每个 \(p\le H\) 的素数，由 (1) 得
\[
 E_p/N\ll H^{-10}+p(1+(p,N))\eta . \tag{4}
\]
确实，\(0<u<N/p\) 时 \(f(pu)=-f(u)\)。在乘法情形，只要 \(f(kx)=\lambda(k)f(x)\) 且 \(f(kpx)=\lambda(k)f(px)\)，就有 \(f(px)=-f(x)\)。失败点至多 \(E_k+(p,N)E_k\)。平移时，改用 \(x\) 处平移 \(h\) 与 \(px\) 处平移 \(ph\)，由 (2) 亦可。每个 (1) 例外集之外的坏点计入至少 \(1/(4p)\) 的取样份额。

取 \(H_2=\lceil\ell^\nu\rceil\)，其中 \(0<\nu<1\) 稍后选定。由 reflection 稿第 3 节 (5)，
\[
 \max_{r\le C_\delta\log H_2}E_r/N
 \ll_\delta H_2^{C'_\delta}(E+1)/N.
\]
这里用 \(\log D(v)\ll v\) 及 \(\pi(v)\le v\)。为了使 (4) 的首项足够小，只在 \(H_2\) 取样时提高精度。平移本无例外。乘法时保持 \(B=C_\delta\log H_2\) 与 \(m\) 不变，把指数上界换成 \(\lfloor(\log\ell)^{10/\nu}\rfloor\)。此时能造至少 \(\ell^{90}\) 个不同乘积，仍小于 \(N^{1/10}\)。按 \(\ell^{20}\) 作频率分离，取至少 \(\ell^{30}\) 个，首项遂改为 \(O(\ell^{-10})\)，且 \(\Omega(k)=\ell^{o(1)}\)。因此
\[
 \max_{r\le H_2}E_r/N
 \ll\ell^{-10}+\ell^{\nu(C'_\delta+2)+o(1)}\ell^{-1-\epsilon}.
\]
取 \(\nu(C'_\delta+2)<\epsilon/8\)，得上式 \(O(\ell^{-1-3\epsilon/4})\)。

设 \(H_0=L^{20},\ H_1=\lceil C_*\log H_0\rceil\)，其中 \(C_*\) 为依赖 \(\delta\) 的充分大常数。因 \(C_\delta\log H_1<H_2\)，在 \(H_1\) 用通常的第 1 节取样，(2)、(3) 只再损失 \(\ell^{o(1)}\)，故
\[
 \eta_1\ll\ell^{-1-2\epsilon/3}. \tag{5}
\]

## 3. 同时比较两个乘子

下面对模 \(M\) 及满足 (1) 的取样族作一般估计。设 \(2\le A\le H\)，\(\mathcal P\) 为 \([A/2,A)\) 中的一批素数，\(|\mathcal P|\gg A/\log A\)。若用平移族，只要求 \(p\in\mathcal P\) 均与平移子群阶 \(D\) 互素。令 \(p,p'\) 在 \(\mathcal P\) 中独立均匀选取，记
\[
 d(p,p')=\Pr_x(f_M(px)\ne f_M(p'x)).
\]
在乘法情形允许每个置换附上固定符号 \(s_T\in\{\pm1\}\)，平移族取 1。设
\[
 b(v)=\Pr_T(f_M(v)\ne s_T f_M(T^{-1}v)),\qquad
 M^{-1}\sum_v b(v)\le\eta.
\]
若 \(0<u=T x<M/A\)，严格有
\(f_M(pu)=-f_M(u)=f_M(p'u)\)。
给定 \(u\) 时 \(T\) 仍然均匀，因为每个置换都保持均匀分布。乘法时 \(px=T^{-1}(pu)\)。平移时 \(px=pu-ph\)，而 \(ph\) 仍均匀分布在同一平移子群。因此比较 \(f_M(px)\) 和 \(s_T f_M(pu)\) 失败的条件概率都是 \(b(pu)\)，此函数与 \(p,A\) 无关。

以 (1) 从下估计短区间内的不同号事件，以两次失败从上估计，得
\[
 \frac1{4A}\left(\mathbb E_{p,p'}d(p,p')-O(H^{-10})\right)
 \le\frac2{M|\mathcal P|}\sum_{p\in\mathcal P}\sum_{0<u<M/A} b(pu).
\]
因 \(pu<M\)，重数最多为整数 \(v=pu\) 的素因子数 \(\omega_\mathcal P(v)=\sum_{p\in\mathcal P}1_{p\mid v}\)。即使 \(p\mid M\) 也没有原像损失。于是
\[
 \mathbb E_{p,p'}d(p,p')\ll H^{-10}
 +\frac{\log A}M\sum_{0<v<M}b(v)\omega_\mathcal P(v). \tag{6}
\]

在 \(M=N,\ A=H=H_1\) 取第 2 节的取样族，乘法时 \(s_T=\lambda(k)\)。选择区间中数目较多的一类素数，两类分别为整除 \(N\) 的及不整除的。即便是整除 \(N\) 的，也因平移子群阶只含 \(\le C_\delta\log H_1<A/2\) 的素数而可用 (6)。每个固定整数 \(j\) 有 \(N^{-1}\sum_{0<v<N}\omega_\mathcal P(v)^j\ll_j1\)，由展开后按重复素数分组及 \(\sum_{p\in\mathcal P}1/p\ll1\) 即得。用 Hölder、(5) 及足够大的 \(j\)，
\[
 \mathbb E_{p,p'}d(p,p')\ll_j A^{-10}+(\log A)\eta_1^{1-1/j}
 \ll\ell^{-1-\epsilon/2}.
\]
所以可取 \(p_0\in\mathcal P\)，使至少 \(|\mathcal P|/2-1\) 个其它 \(p\) 满足
\(d(p,p_0)\ll\ell^{-1-\epsilon/2}\)。以下仅用这些好素数。

## 4. 构造最后的取样族

若好素数均为单位，令 \(M=N\)。乘 \(p/p_0\bmod N\) 使 \(f\) 变化的比例正好是 \(d(p,p_0)\)。从好素数中选出第 1 节中 \(H=H_0\) 时所需的 \(m\) 个，只需事先将 \(C_*\) 取得足够大。照同样指数上界造乘积 \(k\)，再按 \(\Omega(k)\) 取数量最多的一档，记共同值 \(s\)。只损失 \(O((\log H_0)^{1+\delta})\) 倍，仍有足够多的数作频率分离。取
\(T x=k p_0^{-s}x\bmod M\)。
所有乘子共用分母，(1) 仍然成立。逐个因子叠加，得到
\[
 \Pr_x(f_M(Tx)\ne f_M(x))\ll s\ell^{-1-\epsilon/2}=o(1).
\]

若好素数均整除 \(N\)，令 \(M=N/p_0\)。精确有 \(f(p_0x)=-f_M(x\bmod M)\)。而 \(f(px)\) 在 \(x\) 平移 \(N/p\) 的任何倍数时不变。故在模 \(M\) 上，平移 \(p_0 M/p\) 的任何倍数使 \(f_M\) 变化的比例至多 \(2d(p,p_0)\)。因 \(p\ne p_0\)，这些平移生成全部 \(M/p\) 的倍数。令 \(D'\) 为好素数乘积，\(D'\mid M\)，\(\log D'\gg H_1\)，取 \(C_*\) 足够大便有 \(D'\ge H_0^{30}\)。取全部 \(M/D'\) 的倍数平移，由中国剩余定理及三角不等式，每个平移的误差比例
\(\ll H_1\ell^{-1-\epsilon/2}=o(1)\)。
这正是 (1) 的平移情形。这里没有假设 \(E^{(\tau)}(M)\) 小。

## 5. 最后尺度与特征和

两种情形都有 \(M\ge N/H_1,\ \log M\sim L\)，取 \(H=H_0\)，第 3 节中 \(s_T=1,\ \eta=o(1)\)。现在考虑全部二进整数 \(L^{10}\le A\le L^{18}\)。令 \(\mathcal P_A\) 为 \([A/2,A)\) 中不整除 \(M\) 的素数，个数 \(\asymp A/\log A\)，去掉的至多 \(O(L)\) 个。记 \(d_A=\mathbb E_{p,p'\in\mathcal P_A}d(p,p')\)。有 \(\asymp\ell\) 个区间，且 \(\log A\asymp\ell\)，全部区间内的素数倒数和为 \(O(1)\)。于是
\[
 \frac1M\sum_{0<v<M}\left(\sum_A\omega_{\mathcal P_A}(v)\right)^2=O(1)
\]
由展开后分别计 \(p\mid v,\ pp'\mid v\) 可知。(6) 中 \(b\) 与 \(A\) 无关，对 \(A\) 取平均并用 Cauchy 不等式，得到
\[
 \mathbb E_A d_A\ll H_0^{-10}+\eta^{1/2}=o(1). \tag{7}
\]

反过来，令 \(V_A(x)=|\mathcal P_A|^{-1}\sum_{p\in\mathcal P_A} f_M(px)\)。对任意非主特征 \(\chi\) 模 \(q\mid M\)，由 jiu1_proof.md 第 2 节的 GRH 推论，
\[
 \left|\frac1{|\mathcal P_A|}\sum_{p\in\mathcal P_A}\chi(p)\right|
 \ll\frac{\sqrt A\log^4(2AN)+L}{A/\log A}
 =o(1).
\]
这是对全部 \(q,A,\chi\) 的一致估计。把非零 \(x\) 按 \(g=(x,M)\) 分成模 \(q=M/g\) 的单位群，\(f_M(gn)=\lambda(g)\lambda(n)\)。每个群中非主特征的平方能量由上式衰减到 \(o(1)\) 倍。主特征总能量为
\[
 \sum_{q\mid M,\ q>1}\frac1{\varphi(q)}
    \left|\sum_{\substack{1\le n<q\\(n,q)=1}}\lambda(n)\right|^2
 \ll_\xi\sum_{q\mid M} q^{2\xi}(1+\log q)
 =o(M).
\]
这里用 jiu1_r2.md 的 (7) 取固定 \(\xi=1/10\)，并用 \(q/\varphi(q)\le\zeta(2)(1+\log q)\) 及 \(\tau(M)\le2\sqrt M\)。所以 \(\sum_x V_A(x)^2=o(M)\)。因 \(p\) 是单位，\(x\ne0\) 时值总为 \(\pm1\)，故
\[
 d_A=\frac{M-1}{2M}-\frac1{2M}\sum_x V_A(x)^2
 =\frac12+o(1) \tag{8}
\]
对每个 \(A\) 成立，和 (7) 矛盾。反设得以排除。异号两类由 \(x\leftrightarrow N-x\) 等势，同号两类的差为 \(\sum_{n<N}\lambda(n)\ll N^{0.6}\)。分别取 \(\tau=1,-1\) 即证 (9)。



## 6. 同时限制因子数量、平方部分与公因数

对固定 \(0<\epsilon<1\)，(9) 还可同时施加下列各条件（写 \(y=N-x\)）。
\[
 x,y>N/\ell^3,\quad
 |\Omega(x)-\ell|,|\Omega(y)-\ell|\le 10\sqrt{\ell\log\ell},
 \quad (x,y)\le\exp(4\ell\log\ell),
 \quad d^2\mid x\text{ 或 }d^2\mid y\Longrightarrow d\le\ell^3 .
 \tag{11}
\]
端段和大平方因子直接计数为 \(O(N/\ell^3)\)。对 \(t\in[3/4,5/4]\)，一致有
\[
 \sum_{n\le N}t^{\Omega(n)}\ll N(\log N)^{t-1}.
\]
事实上 \(\sum_{n\le N}t^{\Omega(n)}/n\ll L^t\) 由欧拉积及素数倒数和得到，用以处理 \(n\le\sqrt N\)。给其余项乘 \(\log n\ge L/2\)，把 \(\log n\) 写成 \(\sum_{p^a\mid n}\log p\)，利用
\(\sum_{p^a\le v}t^a\log p\ll v\) 即得。后式中一次幂用素数上界，\(a\ge2\) 用 \(v^{1/2}(5/4)^{\log_2 v}\log v\ll v\)。现在取 \(t=1\pm4\sqrt{(\log\ell)/\ell}\) 作指数尾界，\(\Omega\) 条件的例外也为 \(O(N/\ell^3)\)。

对 \((x,N)\) 取 \(a=1/\ell\)。展开恒等式 \(g^a=1+\sum_{d\mid g,d>1}\prod_{p^v\parallel d}(p^{av}-p^{a(v-1)})\)，得
\[
 \frac1N\sum_{1\le x<N}(x,N)^a
 \le\prod_{p\mid N}\left(1+\frac{p^a-1}{p(1-p^{a-1})}\right)\ll1 .
\]
因为 \(p\le L\) 的对数贡献 \(\ll\ell^{-1}\sum_{p\le L}\log p/p\ll1\)，其余 \(p\mid N\) 的个数至多 \(L/\log L\)，每个贡献 \(O(1/L)\)。所需例外 \(O(N/\ell^4)\)。由 (9) 扣除这些小量得到 (11)。这说明不能把 (9) 的下界解释成少因子下界，光是典型因子层已经足以承载全部已证数量。

## 7. 自造影子和数值检查

在模 \(10007\) 的单位上以二次特征代替 \(\lambda\)，取零点为 0，则反射处处变号。第 4 节非主特征上的素数乘子仍有混合，但第 3 节的 \(f(pu)=f(p'u)\) 直接失效。若只删真素数行而保持 \(\lambda\)，整个 (9) 及 (11) 仍然成立。合数交换只改权，也同样不会影响这个无权计数。

jiu1_r2_reflection.py 用卷积扫描 \(2^{10}\le N<2^{21}\) 的偶数，取整后以直接计数检查各段最小值。总同号占 \(N\) 的最小值约为 0.42075665，在 \(N=1956\)。最后一段双负占 \(N\) 的最小值约为 0.24881560，在 \(N=1252112\)。要求 \(x,y\) 都是奇数且平方自由后，最后一段双负比例最小为 0.07977467，在 \(N=1183684\)。原双负最小值和加条件后的最小值未必出现在同一中心。\(N=2^{20}\) 时同号 522937，双负 261635，奇平方自由双负 84240，真素数对 8478，均为有序计数。数值没有给出 (9) 的有效起点。



