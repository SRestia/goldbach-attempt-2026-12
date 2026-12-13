# 第二轮附录：标记素因子、反射位移与两个方向的抵消

## 0. 结论与范围

**未闭合。** 本附录证明两个逐 \(N\)、保留逐模绝对值的结果。首先，若 \(d=(N-n)/q\) 在指定区间有一个素因子，则第一轮断点 (B) 中 \(\mu(n)=+1\) 的整个部分可消去到任意预定对数精度。其次，若 \(n\) 自身有这样的素因子，可以在全部 \(q\le N^{0.5001}\) 上消去 \(d\) 的一类大素因子贡献。这两个结论的使用次序有区别，见第 5 节。

全篇令 \(N\) 为充分大偶数，\(L=\log N\)。记 \(x\sim X\) 表示 \(X<x\le 2X\)，\(e(x)=\exp(2\pi i x)\)，\(\tau\) 为约数个数，\(\omega_{\mathcal P}(v)=\#\{p\in\mathcal P:p\mid v\}\)。\([r,s]\) 表示最小公倍数。固定的对数精度指数可任取，相关常数允许依赖于这个指数。以下保留所有 \(N\)，无例外集。

## 1. 证明输入

**引用。** Bettin–Chandee，[Trilinear forms with Kloosterman fractions，定理 1，第 2 页](https://arxiv.org/pdf/1502.00769#page=2)，[作者页的期刊书目](https://arxiv.org/abs/1502.00769) 为 Advances in Mathematics 328 (2018), 1234–1262。实际核对了作者版 PDF 和书目页，出版商全文未能打开。取其第三个变量只支撑在整数 1。对任意 \(U,V\ge1\)、支撑在 \(x\sim U,y\sim V\) 的复系数及非零整数 \(\theta\)，有
\[
 \left|\sum_{(x,y)=1} c_x d_y e(\theta\bar y/x)\right|
 \ll_\epsilon \|c\|_2\|d\|_2
 (1+|\theta|/(UV))^{1/2}
 \left((UV)^{7/20+\epsilon}(U+V)^{1/4}
 +(UV)^{3/8+\epsilon}(U+V)^{1/8}\right).
\]
这里 \(\bar y\) 是模 \(x\) 的逆元。原文使用上端点参数，故可分别取 \(2U,2V\)，较短子区间用零扩展。下面 \(\theta\) 包含整个 \(N\)，不能略去上式的位移因子。

**已证，使用题设 GRH。** 沿用第一轮报告第 1.1、5.1 节，特别是 \(M(x)=\sum_{j\le x}\mu(j)\ll_\epsilon x^{1/2+\epsilon}\)。对 \(g\le L^K\)，\((a,g)=1\)，\(I\subset(P,2P]\) 为区间，\(P\le N\)，还用到
\[
 \#\{p\in I:p\equiv a\bmod g\}
 =\frac1{\varphi(g)}\#\{p\in I:(p,g)=1\}
 +O_K(P^{1/2}L^{O(1)}).
\]
这由 [Ernvall-Hytönen–Palojärvi，定理 3，第 2–3 页](https://arxiv.org/pdf/2003.01925#page=2) 对 \(x\ge2,g\ge3\) 及模 \(g\) 与其约数的 GRH 下的显式 \(\psi(x;g,a)\) 界，删去真素数幂并分部求和得到。\(g=1,2\) 的上述差恒为零。

以下计数反复使用 \(\sum_{v\le x}\tau(v)^C\ll_C x(\log(2x))^{2^{\lceil C\rceil}-1}\)，证明见第一轮第 3.1 节。固定个数的 \(\tau(n),\tau(N-n)\) 及其固定次幂的乘积，求和代价至多 \(NL^{O(1)}\)。在基数 \(\le NL^{-B}\) 的集合上，Cauchy 给出 \(NL^{-B/2+O(1)}\)。

方法受到 [Fouvry–Radziwiłł，Level of distribution of unbalanced convolutions，第 7–8 页](https://arxiv.org/pdf/1811.08672#page=7) 启发。其定理 1.1 直接要求 \(|a|\le MP/3\)，不在本文按 \(a=N\) 所需的范围，故下面另证反射位移的特例。

## 2. 极短素数因子与反射位移的分散估计

**引理 1（已证）。** 固定 \(C_0,C_1,A>0\)。设
\[
 NL^{-C_0}\le MP\le4N,\qquad L^{C_2}\le P\le N^{0.01},
 \qquad R\le N^{0.501},
\]
其中 \(C_2\) 可依赖 \(C_0,C_1,A\) 并取充分大。令 \(p\) 取 \((P,2P]\) 内任意一个子区间的素数，排除 \(p\mid N\)。设 \(|a_m|\le\tau(m)^{C_1}, |b_r|\le\tau(r)^{C_1}\)。令 \(r\sim R,(r,N)=1\)，并要求任意两个在系数支持上的 \(r_1,r_2\) 满足
\[
 (r_1,r_2/(r_1,r_2))=1.
\]
这包含所有平方自由 \(r\)，也包含固定 \(b\) 下的 \(r=[v,b^2]\)，其中 \(v\) 平方自由。则
\[
\left|\sum_{m\sim M} a_m \sum_p\sum_r b_r
 \left(1_{mp\equiv N\bmod r}-\frac{1_{(mp,r)=1}}{\varphi(r)}\right)\right|
 \ll MP L^{-A}. \tag{D}
\]

**证明。** 取固定非负 \(C^\infty\) 函数 \(\Psi\)，支撑在 \([1/2,3]\) 且在 \([1,2]\) 上恒为一。对 \(m\) 作 Cauchy，故只需对任意预定的 \(B\) 证明
\[
 \sum_m\Psi(m/M)\left|\sum_{p,r} b_r
 \left(1_{mp\equiv N\bmod r}-\frac{1_{(mp,r)=1}}{\varphi(r)}\right)\right|^2
 \ll M P^2 L^{-B}. \tag{D1}
\]
各处 \(C_2\) 取到足以支付 \(B\) 及固定的除数矩损失。

**2.1 同一素数。** 对角 \(p_1=p_2=p\) 的贡献 \(\ll NL^{O_{C_1}(1)}\)。因为 \(p\nmid N\) 使 \(mp=N\) 不可能，原始项的模至多 \(\tau(|N-mp|)^{C_1+1}\)，中心项模至多 \(\sum_r |b_r|/\varphi(r)\ll L^{O_{C_1}(1)}\)。固定 \(mp=v\) 时重数至多 \(\tau(v)\)，故由除数矩即可。这个步骤也处理了大位移下可能出现的零差值问题。

**2.2 不同素数的零频。** 令 \(p_1\ne p_2\)，\(g=(r_1,r_2)\)，\(r_i=g s_i\)，\(D_*=[r_1,r_2]\)。先限 \((p_i,r_i)=1\)，其余项自动为零。把括号乘积展开，双同余项存在当且仅当 \(p_1\equiv p_2\bmod g\)，此时为模 \(D_*\) 的一个类。对它用 Poisson。其余混合项与双中心项对单位条件作容斥，逐类使用光滑权和等于长度主项加 \(O(1)\)。单个混合项的主项系数是
\[
 \frac1{r_1\varphi(r_2)}
 \prod_{\substack{l\mid r_2,\,l\nmid r_1\\ l\ {\rm prime}}}(1-1/l)
 =\frac1{D_*\varphi(g)}.
\]
双中心项的系数也是这个值。因此零频与中心项的合计为
\[
 \frac{M\widehat\Psi(0)}{D_*}
 \left(1_{p_1\equiv p_2\bmod g}-\frac1{\varphi(g)}\right).
\]
混合项与双中心项的容斥误差合计 \(\ll P^2 R L^{O_{C_1}(1)}\)，远小于 (D1)。

对 \(g\le L^K\)，由第 1 节的素数分布，括号对素数对的和为 \(O(P^{3/2} L^{O(1)})\)，排除 \(p_i\mid Nr_i\) 及相等素数只增加 \(O(PL)\)。这里取 \(P>L^K\)。对 \(g>L^K\)，不同整数同余的对数至多 \(O(P^2/g)\)，\(g>2P\) 时同余项消失，中心项至多 \(O(P^2L/g)\)。再用
\[
 \sum_{(r_1,r_2)=g}\frac{|b_{r_1}b_{r_2}|}{D_*}
 \ll \frac{\tau(g)^{2C_1}}{g}L^{O_{C_1}(1)}.
\]
先选 \(K\) 足够大，再选 \(C_2>K\) 足够大，即得 (D1) 所需的零频界。

**2.3 不同素数的非零频。** 固定 \(p_1,p_2,g\)，其中 \(g\mid p_1-p_2\)，故 \(g\le2P\)。由支持条件 \((r_1,s_2)=1\)，联合同余等于模 \(r_1,s_2\) 的两条同余。令
\[
 x=p_2r_1,\qquad y=p_1s_2.
\]
\((x,y)=1\) 等价于相关的互素条件，具体说 \(p_1\ne p_2,\ p_i\nmid r_i,\ (r_1,s_2)=1\)，并已知 \(p_2\nmid g\)。在 \(g\) 固定时也可反过来对所有 \(r_i\) 先限 \(g\mid r_i\)，再以 \((x,y)=1\) 精确实施最大公因子等于 \(g\) 的条件。由逆元互反公式，Poisson 的第 \(h\ne0\) 频率相位为
\[
 e\!\left(hN\left(\frac{\overline{p_1s_2}}{r_1}
                 +\frac{\overline{p_2r_1}}{s_2}\right)\right)
 =e\!\left(hN(p_2-p_1)\frac{\bar y}{x}
          +\frac{hNp_1}{xy}\right). \tag{D2}
\]
平滑因子为 \(M\widehat\Psi(hM/D_*)/D_*\)。取 \(\epsilon=10^{-5}\)，用快速衰减将频率截在
\[
 1\le |h|\le 4N^\epsilon R^2/(gM).
\]
丢弃部分对任何预定的幂次均可忽略。若该区间非空，则 \(Mg/R^2\le4N^\epsilon\)。设 \(U=p_2R,\ V=p_1R/g\)，于是 \(U,V\ll N^{0.511}\) 且
\[
 \frac{|hN(p_2-p_1)|}{UV}
 +\frac{|h|Np_1}{UV}\ll N^\epsilon L^{C_0}.
\]
由二元分部求和，平滑因子与 (D2) 中第二个相位的代价至多 \(O(N^{5\epsilon}L^{2C_0})\)。这是因为对 \(r_i\) 各作至多一次对数导数，平滑因子仍为 \(O(Mg/R^2)\)；下文保留这一前因子，分部求和的损失也可写为 \(O((Mg/R^2)N^{5\epsilon}L^{2C_0})\)，第二相位每次微分至多多出 \(O(1+N^\epsilon L^{C_0})\)。子矩形的系数由零扩展处理。

对第一个相位应用第 1 节的定理，\(\theta=hN(p_2-p_1)\ne0\)。系数分别稀疏地放在 \(p_2r_1,p_1s_2\) 上，二范数之积至多 \(R L^{O_{C_1}(1)}\)。其余两项的最大指数为
\[
 0.511(2\cdot 7/20+1/4)=0.48545,
 \qquad 0.511(2\cdot 3/8+1/8)=0.447125.
\]
因此每个 \(p_1,p_2,g,h\) 的总贡献 \(\ll (Mg/R^2)N^{0.987}\)。对 \(h\) 的求和抵消前因子 \(Mg/R^2\)，只另损失 \(O(N^\epsilon)\)。每对不同素数对应的 \(g\) 都整除 \(p_1-p_2\)，故至多 \(N^{o(1)}\) 个。全部非零频贡献 \(\ll P^2 N^{0.988}\)。由 \(M\ge N^{0.99}L^{-C_0}\) 完成 (D1)，从而完成引理。原位移 \(N\) 全程保留。

## 3. 消去 \(d\) 有标记、\(n\) 有偶数个素因子的部分

**参数。** 固定 \(\delta=10^{-5}\)，\(Q=N^{0.5001}\)，\(D=N^{1/2-\delta}\)。取 \(J=\lceil C\log L/\log\log L\rceil\)、\(z=N^{\delta/(4J)}\)，\(C\) 为依目标对数精度足够大的固定常数。记 \(E=z^{2J}=N^{\delta/2}\)，\(Y=z^{10J}=N^{5\delta/2}\)。令
\[
 H_D(n)=\sum_{a\mid n,\ a\le D}\mu(a),\quad
 R_z(n)=1_{P^-(n)>z},\quad
 \mathcal P=\{p\text{ 素数}:L^K<p\le z,\ p\nmid N\},
 \quad M_{\mathcal P}(u)=1_{\omega_{\mathcal P}(u)>0}.
\]
\(R_z(1)=1\)。这里 \(K\) 是取得足够大的固定常数。令 \(\mathcal C\) 为第一轮 (B) 的集合，即 \(N/L^{400}<n<N\) 的平方自由合数，\(P^-(n)>z\)，\(P^+(n)\le N/D\)。第一轮中第 3.1 节的筛误差对这个固定 \(\delta\) 与增大 \(C\) 同样成立。第一轮针对 \(n\le N/L^{400}\) 的删项只需原有 \(O(NL^{-10})\) 误差；下文任意预定对数精度仅针对保留同一下端点的 (B) 所作的进一步处理。令 \(k=N-n\)，每当 \(q\mid k\) 则令 \(d=k/q\)。

**定理 2（已证）。** 对任意固定 \(A>0\)，取上述 \(C,K\) 充分大。这里标记下界的 \(K\) 与引理 1 证明中拆分 \(g\) 的辅助指数各自选取。有
\[
 \sum_{\substack{q\le Q\\(q,N)=1}}\log q
 \left|\sum_{\substack{n\in\mathcal C,\ q\mid k\\ \mu(n)=1}}
 H_D(n)\log n\,\mu(k)\, M_{\mathcal P}(d)\right|
 \ll_A NL^{-A}. \tag{E}
\]
该界允许任意模数子集。因此 (B) 在此支中的半素数以及其余偶数个素因子的合数合起来满足所需消去；没有由此推出半素数独立成和的相同估计。在 (E) 中还可把 \((L^K,z]\) 改为 \((L^K,N^{0.01}]\) 的任一子区间，以下证明不变。

**3.1 对称切口。** 对平方自由合数 \(n\)，由互补除数及 \(\sum_{a\mid n}\mu(a)=0\)，
\[
 H_{<n/D}(n)=-\mu(n)H_D(n),\qquad
 H_{<u}(n)=\sum_{a\mid n,\ a<u}\mu(a).
\]
因此在 \(n>N/L^{400}>D^2\) 上，
\[
 1_{\mu(n)=1} H_D(n)
 =-\frac12\sum_{\substack{a\mid n\\D<a<n/D}}\mu(a). \tag{S}
\]
素数时右端也为零。若 \(p\mid n\) 且 \(p>N/D\)，合数 \(n\) 满足 \(n/p<D\) 及 \(p>D\)，故 \(H_D(n)=0\)。可在右端直接使用 \(R_z(n)\)，再删掉平方自由限制，因 \(p^2\mid n,\ p>z\) 的整数至多 \(O(N/z)\) 个。若 \((n,N)>1\)，则有 \(p\mid N,\ p>z,\ p\mid n\)，至多 \(O(NL/z)\) 个，也可忽略。这里 \(z\) 最终大于任何固定对数幂。

**3.2 容斥与提取标记。** 第一轮第 3.1 节对每组 \(z^{2^{-j-1}}<p\le z^{2^{-j}}\) 截至 \(J\) 个不同素因子的容斥，给出
\[
 \widetilde R_z(n)=\sum_{e\in\mathcal E,\ e\mid n}\mu(e),\qquad e\le E,
\]
其中 \(\mathcal E\) 中只含平方自由数。对 \(1\le x\le N\)，截错集合在 \([1,x]\) 中至多 \(x L^{-C+o(1)}\) 个，因为每组的素数倒数和有绝对常数上界。用 \(\widetilde R_z\) 替代 \(R_z\) 的代价可取 \(\ll NL^{-A}\)。

把外层绝对值对偶化为任意 \(|\alpha_q|\le L\) 的系数。对每个有标记的 \(d\)，把 1 写为 \(\sum_{p\mid d,\ p\in\mathcal P}1/\omega_{\mathcal P}(d)\)。令 \(k=mp\) 并先限 \(m\) 与 \(p\) 互素，可把 \(m\) 的系数写成
\[
 a_m=-1_{(m,N)=1}\mu(m)
 \sum_{\substack{q\mid m\\q\le Q}}\frac{\alpha_q}{1+\omega_{\mathcal P}(m/q)}.
\]
撤去 \(p\nmid m\) 的代价由 \(p^2\mid k,\ p>L^K\) 的稀疏性控制。可取 \(\alpha_q=0\) 于所有不合格 \(q\)。因 \((mp,N)=1\)，只需 \((ae,N)=1\)。式 (S) 导致模数 \(r=[a,e]\)，其平方自由且
\[
 r\le (N/D)E=N^{1/2+1.5\delta}<N^{0.501}.
\]
固定 \(r\) 的 \((a,e)\) 重数至多 \(\tau(r)^2\)。删去 \(mp\le NL^{-C_3}\) 的贡献可任意小，\(C_3\) 依 \(A\) 充分大。

**3.3 尖截断。** 现在对这些模数应用引理 1，把 \(1_{mp\equiv N\bmod r}\) 替换为 \(1_{(mp,r)=1}/\varphi(r)\)，总误差为 \(O_A(NL^{-A})\)。具体地，先将 \(m,p,r\) 二进分段，再将 \(m,p\) 各细分成端点比不超过 \(1+\lambda\) 的小区间，\(\lambda=L^{-C_4}\)，\(C_4\) 充分大。每个小矩形取 \(mp\) 的代表值，固定 \(N-mp\) 的范围、\(\log(N-mp)\) 和上界 \(a<(N-mp)/D\)。系数上界只额外损失固定个对数幂，矩形数也是固定对数幂，可由引理 1 的精度支付。所有非空相关矩形有 \(MP\gg NL^{-C_3}\)，\(P\gg L^K\)。

在两个固定端点附近，真实和或中心项的误差均由 \(O(1+\lambda N)\) 个可能的 \(mp\) 控制。对变动的 \(a\) 上界，真实和的变动要求 \(a\mid n\) 及 \(|n-Da|\ll\lambda N\)，这些 \(n\) 的总数至多
\[
 \sum_{a\le 2N/D} O(1+\lambda N/a)\ll N/D+\lambda NL.
\]
每个 \(n\) 的总重数由 \(\tau(n),\tau(N-n)\) 的固定次幂及固定对数幂控制，Cauchy 即可。中心项对固定 \(a,e\) 的变动由长 \(O(\lambda N)\) 的 \(mp\) 区间控制，按 \(mp\) 的除数矩有 \(O((\lambda+1/N)^{1/2}NL^{O(1)})\) 的界，再用 \(\sum_{a,e}1/\varphi([a,e])\ll L^{O(1)}\)。该和只涉及 \(a\le2N/D,\ e\le E\)，按最小公倍数分组即可。对数权的变动是 \(O(\lambda L^{400})\)。这些估计也允许在应用引理后重新放回原截断和权。

**3.4 中心项消失。** 对固定 \(k=mp\) 及 \((e,kN)=1\)，需估计
\[
 \sum_{\substack{D<a<n/D\\(a,kN)=1}}\frac{\mu(a)}{\varphi([a,e])}.
\]
写 \(a=g a'\)，\(g\mid e,\ (a',e)=1\)。此时 \([a,e]=e a'\)。对 \(w\le N^{O(1)}\) 有
\[
 \sum_{j>V,(j,w)=1}\frac{\mu(j)}{\varphi(j)}
 \ll_\epsilon N^\epsilon V^{-1/2+\epsilon}\quad (V\ge1).
\]
证明是把系数的 Dirichlet 级数乘以 \(\zeta(1+s)\)。对 \(p\nmid w\) 局部商为 \((1-p^{-s}/(p-1))/(1-p^{-1-s})\)，其非常数项在 \(\Re s=-1/2\) 的绝对和为 \(O(p^{-3/2})\)。对 \(p\mid w\) 只留下 \((1-p^{-1-s})^{-1}\)，这些因子乘积的绝对级数在同一直线为 \(N^{o(1)}\)。于是用 \(\mu(j)/j\) 的 RH 尾界卷积即可。故所需中心项的内和至多
\[
 \ll_\epsilon \frac{\tau(e)}{\varphi(e)}N^\epsilon (D/E)^{-1/2+\epsilon}.
\]
对 \(e\le E\) 再求和仍有固定幂次节省，完成 (E)。这项消去使用了长壳上的 \(\mu(a)\)，无须假定加标记后的 \(\mu(d)\) 自身平均值很小。

## 4. 另一个方向的消去：当 \(n\) 有短素因子时，排除 \(t\) 中的大素因子

这一节使用另一组标记
\[
 \mathcal P'=\{p\text{ 素数}:z<p\le N^{0.01},\ p\nmid N\}.
\]
对 \(\varepsilon\in\{+1,-1\}\) 记
\[
 F_\varepsilon(n)=1_{n\in\mathcal C,\ \mu(n)=\varepsilon}H_D(n)\log n,\qquad
 F_{\varepsilon,1}(n)=M_{\mathcal P'}(n) F_\varepsilon(n),\qquad
 F_{\varepsilon,0}=F_\varepsilon-F_{\varepsilon,1}.
\]
令 \(c=\mu*\mu\) 为 Dirichlet 卷积，平方自由 \(r\) 上 \(c(r)=(-2)^{\omega(r)}\)。设
\[
 W_1=N^{0.5008},\qquad W_0=\sqrt N/Y^4,\qquad
 V_{i,h}(t)=\min(W_i/h,\sqrt t).
\]

**定理 3（已证）。** 令 \(i=1\) 或 \(0\)。对任意固定 \(A>0\)，取 \(C\) 充分大，则
\[
 \sum_{\substack{h\le\min(QY,W_i/Y)\\(h,N)=1,\ \mu^2(h)=1}}
 L\tau(h)
 \left|\sum_{\substack{t>Y^2\\ht<N}}
 F_{\varepsilon,i}(N-ht)\mu^2(ht)R_z(t)
 \sum_{\substack{r\mid t\\r\le V_{i,h}(t)}}c(r)\right|
 \ll_A NL^{-A}. \tag{G}
\]
对 \(i=1\) 还可把这里的 \(W_1\) 换成 \(W_0\)，这一点将在 \(i=0\) 的证明中用到。\(V_{i,h}(t)\) 的第二个上界对于 \(W_i>\sqrt N\) 及较小的 \(h\) 尤其重要。

### 4.1 预处理与局部级数（已证）

对偶化后 \(h\) 的系数记为 \(\gamma_h\)，\(|\gamma_h|\le L\tau(h)\)。因 \(\mu^2(ht)R_z(t)\) 的限制，可先要求 \(r\) 平方自由、\((r,h)=1,\ P^-(r)>z\)。按第 3.2 节将 \(R_z(t)\) 换成 \(\widetilde R_z(t)\) 并令 \(e\mid t,\ e\in\mathcal E\)。截错集合的倒数和为 \(\ll L^{1-C+o(1)}\)，由第 3.2 节逐点计数及分部求和得到。故涉及这些 \(t\) 的 \(ht\le N\) 总数至多 \(NL^{1-C+o(1)}\)，额外权重可由除数矩吸收。仍可先令 \((e,h)=1\)，且 \((e,r)=1\) 自动成立。

再展开 \(\mu^2(ht)=\sum_{b^2\mid ht}\mu(b)\) 至 \(B_0=L^{C_5}\)，\(C_5\) 为充分大的固定常数，\(B_0<z\)。尾部只在至多 \(O(N/B_0)\) 个 \(k=ht\) 出现，使用除数矩。得到模数
\[
 v=[h e r,b^2]=v_0r,\qquad v_0=[h e,b^2],\qquad (v_0,r)=1,\qquad
 v\le W_i E B_0^2.
\]
同余条件为 \(n\equiv N\bmod v\)。另外 \(r\le\sqrt{t}\) 成为 \(n\le N-hr^2\)，\(t>Y^2\) 成为 \(n<N-hY^2\)。固定 \(b\) 时，任一 \(v\) 对应的 \(h,e,r\) 组合数至多 \(\tau(v)^3\)，且这些 \(v\) 之间满足引理 1 的支持条件。\(F_{\varepsilon,i}(n)\) 的非零项均有 \(P^-(n)>z\)，故 \((n,N)>1\) 的项可用第 3.1 节的计数删去，即可限 \((v,N)=1\)。这一步的代价由所有涉及的固定除数矩控制。

下面列出所需的主项估计。令 \(\ell_2=\log L,\ \ell_3=\log\ell_2,\ \sigma=\ell_3/(2\log z)\)。设乘性权 \(w\) 在 \(p\le z\) 或指定的例外素数上为零，例外素数均整除某个 \(\le N^{O(1)}\) 的整数；在其余素数上 \(w(p)=1/p\) 或 \(1/(p-1)\)。则一致地对 \(V\ge Y\) 有
\[
 \left|\sum_{r\le V}\mu^2(r)c(r)w(r)\right|
 \ll L^{-5C+O(1)}. \tag{Z}
\]
事实上
\[
 \sum_{r\ge1}\mu^2(r)c(r)w(r)r^{-s}
 =\frac{\sum_j g(j)j^{-s}}{\zeta(1+s)^2},\qquad
 \sum_j|g(j)|j^\sigma\ll L^{O(1)} .
\]
一般素数的比值为 \((1-2w(p)p^{-s})(1-p^{-1-s})^{-2}\)，非常数项在 \(\Re s=-\sigma\) 的绝对和为 \(O(p^{-2+2\sigma})\)。零权项的损失由 \(\sum_{p\le z}p^{-1+\sigma}\ll\ell_2\) 及指定例外素数中 \(p>z\) 的倒数和控制。前者可由
\[
 \sum_{p\le z}\frac{p^\sigma-1}{p}
 \le \frac{z^\sigma-1}{\log z}\sum_{p\le z}\frac{\log p}p
 \ll \sqrt{\ell_2}
\]
得到。

为证明尾估计，按双曲线拆分和 RH 得
\[
 \sum_{r\le x}c(r)
 =2\sum_{j\le\sqrt x}\mu(j)M(x/j)-M(\sqrt x)^2
 \ll x^{3/4+1/16}.
\]
故 \(\sum c(r)/r=0\)，且其尾 \(O(x^{-3/16})\)。与 \(g\) 卷积即得左侧 \(\ll V^{-\sigma}\sum_j|g(j)|j^\sigma\)，因为 \(\sigma<3/16\)。最后 \(Y^{-\sigma}=e^{-5J\ell_3}\le L^{-5C}\)。所有 \(O(1)\) 指数与 \(C\) 无关。

### 4.2 证明 \(i=1\)（已证）

抽取 \(n\) 的一个标记 \(p\in\mathcal P'\)，写 \(n=mp\)。对平方自由 \(n\)，按是否含 \(p\) 配对可得
\[
 H_D(n)=\sum_{\substack{a\mid m\\ D/p<a\le D}}\mu(a).
\]
这里任一 \(p\mid n\) 都适用，无需它是最小素因子。可去掉 \(P^+(n)\le N/D\) 的条件（越界的合数 \(H_D(n)=0\)），因为 \(p\le N^{0.01}\) 且 \(n>N/L^{400}\)，有 \(m>1\)。因此标记展开的系数除 \(\log(mp)\) 外为
\[
 \frac{1_{\mu(m)=-\varepsilon}R_z(m)1_{(m,N)=1}}
      {1+\omega_{\mathcal P'}(m)}
 \sum_{\substack{a\mid m\\ D/p<a\le D}}\mu(a).
\]
先限 \(p\nmid m\)，再以 \(p^2\mid n,\ p>z\) 的稀疏性去除该限制。

对每个固定 \(b\) 及二进段 \(p,m,v\)，应用引理 1。因为 \(v\le W_1 E B_0^2<N^{0.501}\) 且 \(p\le N^{0.01}\)，所有参数满足要求。将 \(m,p\) 细分至相对宽度 \(\lambda=L^{-C_4}\)，冻结各矩形内的截断、对数及 \(D/p\)，使 \(m\) 与 \(v\) 两系数各自独立。分散引理的对数精度可覆盖所有分段和 \(b\le B_0\) 的代价。

这里补充变动端点核算。用 \(|n-n_0|\ll\lambda N\) 表示矩形内 \(mp\) 与代表值的差。\(ap>D\) 的变化要求某个 \(l=ap\mid n\) 满足 \(l=D(1+O(\lambda))\)，这样的 \(n\) 至多 \(O(\lambda N+N/D)\) 个。两个 \(h,r\) 相关端点的变化分别要求 \(hr\mid k,\ |k-hr^2|\ll\lambda N\)，或 \(hr\mid k,\ |k-hY^2|\ll\lambda N\)，其 \(k\) 总数均至多
\[
 \ll\sum_{hr\le W_i}(1+\lambda N/(hr))
 \ll W_i L+\lambda N L^2.
\]
实际项的总权由固定除数矩控制。若边界矩形越过 \(n=N\)，则用 \(\tau(|N-mp|)\) 处理负差；\(p\nmid N\) 排除了零差。中心项中由 \(h,r\) 端点变动的 \(n\) 不再要求满足同余，但对每个 \(h,r,e,b\) 只需处理 \(O(1+\lambda N)\) 个 \(n\)，再用 \(\sum_{h,r,e,b} L\tau(h)|c(r)|/\varphi(v)\ll L^{O(1)}\)。由 \(ap\) 引起的变动仍有 \(l\mid n\)，同样可处理。取 \(C_4\) 足够大后，所有冻结和恢复的代价都可忽略。

因此只剩下中心项。对每个固定 \(n,h,e,b\)，其中 \(t=(N-n)/h\) 在中心项可理解为实数，令 \(V=\min(W_i/h,\sqrt{(N-n)/h})\)。只在 \(V\ge Y\) 时需要求和。模数权成为 \(1_{(nN,v)=1}/\varphi(v)\)，故 \(r\) 的和由 (Z) 控制，其中 \(p>z,\ p\nmid h nN\) 时 \(w(p)=1/(p-1)\)，其他素数上为零。其余系数以 \(L\tau(h)/\varphi(v_0)\) 控制，求和只损失固定对数幂。于是得到 \(i=1\) 的 (G)，对两个 \(W_i\) 都成立。

### 4.3 证明 \(i=0\)（已证）

先用 \(W=W_0\) 证明 (G) 中的 \(F_{\varepsilon,i}\) 可换为 \(F_\varepsilon\)，再减去上节 \(W_0\) 的有标记部分。对 \((n,N)=1\)，在可忽略的平方因子及真素数幂误差外，有
\[
 F_\varepsilon(n)=
 1_{N/L^{400}<n<N}
 \left\{\frac{R_z(n)\log n}{2}
   \big(H_D(n)-\varepsilon H_{<n/D}(n)\big)
   -\frac{1-\varepsilon}{2}\Lambda(n)\right\}.
\]
在素数 \(n\) 上 \(H_D=H_{<n/D}=1\)，最后一项恰好删去素数。这里仍限 \((v,N)=1\)，而 \(n\) 的单位条件可在展开前删去，因为 \(R_z(n)\) 与 \(\Lambda(n)\) 的非单位项已经可忽略。把 \(R_z(n)\) 换为 \(\widetilde R_z(n)\)，两个除数和展开的总模数 \(a\) 是平方自由数，\(a\le (N/D)E=N^{1/2+1.5\delta}\)。变动端点 \(a'<n/D\) 中的原除数 \(a'\mid a\) 只形成区间限制，与其他端点取交即可。

对 \(\Lambda(n)\) 项按模 \(v\) 用 GRH 的普通素数分布，每个模数误差 \(O_\epsilon(N^{1/2+\epsilon})\)。对除数项用 \(a\mid n,\ n\equiv N\bmod v\) 的 CRT 计数再分部求和，误差 \(O(L)\)。因
\[
 v\le W_0 E B_0^2=N^{1/2-9.5\delta+o(1)},\qquad
 av\le N^{1-8\delta+o(1)},
\]
误差总和有幂次节省。这里 \(Y=N^{5\delta/2}\)，各系数重数至多 \(N^{o(1)}\)。

主项对 \(\Lambda(n)\) 为 \(1/\varphi(v)\)；对除数项为 \(1_{(a,v)\mid N}/[a,v]\)。因为此前已经限 \((v,N)=1\)，后者非零时 \((a,v)=1\)，故为 \(1/(a v)\)。固定积分变量 \(n\) 后，所有 \(r\) 的上界仍为 \(V=\min(W_0/h,\sqrt{(N-n)/h})\ge Y\)。前者用 (Z) 的 \(1/(p-1)\) 版本，后者用 \(1/p\) 版本，分别排除整除 \(hN\) 与 \(hNa\) 的素数。其余 \(1/\varphi(v_0)\)、\(1/(a v_0)\) 加固定除数权都只损失固定对数幂。因此完成 (G) 的证明。

## 5. 两种抵消的合并与剩余断点

**推论 4（已证，归约）。** 对 \(\varepsilon=+1\)，令 \(\mathcal S_\varepsilon\) 是所有素因子至多 \(L^K\) 的正整数；对 \(\varepsilon=-1\)，改为所有素因子至多 \(z\)。两类都含 1。对原模数 \(q\)，取 \(s\le Y,\ s\in\mathcal S_\varepsilon\)，令 \(h=qs,\ n=N-ht\)。始终限制 \(h\) 平方自由且 \((h,N)=1\)。定义
\[
 G_{i,h}(t)=
 \mu(t)+1_{h\le W_i/Y}
 \sum_{\substack{r\mid t\\r\le\min(W_i/h,\sqrt t)}}c(r),
\]
\[
 B'_q=\sum_{\varepsilon=\pm1}\sum_{i=0,1}
 \sum_{\substack{s\in\mathcal S_\varepsilon,\ s\le Y\\h=qs,\ (h,N)=1,\ \mu^2(h)=1}}
 \mu(h)
 \sum_{\substack{Y^2<t<N/h}}
 F_{\varepsilon,i}(N-ht)\,\mu^2(ht) R_z(t)\,G_{i,h}(t).
\]
记 \(B_q\) 为第一轮 (B) 绝对值内部的和。则
\[
 \sum_{\substack{2\le q\le Q\\(q,N)=1}}\log q\, |B_q-B'_q|
 \ll_A NL^{-A}. \tag{R}
\]
这是在每个 \(q\) 的原式内替换后对误差取绝对值求和。剩余目标还需证明 \(\sum_q\log q\,|B'_q|=o(N)\)。这里没有把 \(B'_q\) 的四个分量分别取绝对值作为必要条件。

**证明。** 对正号部分先用 (E) 去除含 \((L^K,z]\) 标记的 \(d\)。忽略 \((n,N)>1\) 的可控项后，\(d\) 与 \(N\) 互素。故其余 \(d\) 唯一分解成 \(s t\)，其中 \(s\in\mathcal S_+\)，\(R_z(t)=1\)。负号部分不作这次删除，直接按 \(z\) 分解，\(s\in\mathcal S_-\)。若 \(s>Y\)，则 \(k=N-n\) 的所有不超过 \(z\) 的素因子所组成的光滑部分也大于 \(Y\)。对 \(\sigma=\ell_3/(2\log z)\) 用 Rankin 界，该集合基数至多
\[
 N Y^{-\sigma}\prod_{p\le z}(1-p^{-1+\sigma})^{-1}
 \ll NL^{-5C+O(1)}.
\]
\(t\le Y^2\) 时 \(k\le QY^3\) 也可忽略。用 \(\mu(k)=\mu(h)\mu^2(ht)\mu(t)\) 后，应用 (G)。任一固定 \(h\) 最多对应 \(\tau(h)\) 个 \(q\)，所以总误差即为 (R)。

**明确的支撑收缩。** 非零项中 \(t\) 平方自由。若 \(h\le W_i/Y\) 且某素数 \(p\mid t\) 满足
\[
 p>\max(\sqrt t,ht/W_i),
\]
则 \(u=t/p\) 满足 \(u\le V_{i,h}(t)<p\)。于是
\[
 \sum_{\substack{r\mid t\\r\le V_{i,h}(t)}} c(r)
 =\sum_{r\mid u}c(r)=\mu(u)=-\mu(t).
\]
因此该项精确为零，使用的是 Möbius 符号。由此得到两个分支。

1. 若 \(n\) 有 \((z,N^{0.01}]\) 的标记，则 \(h\le QY<W_1/Y\)，故
   \[
    P^+(t)\le\max(\sqrt t,ht/W_1)
    \le\max(\sqrt{N/h},N^{0.4992}).
   \]
   此分支的 \(t\) 不可能是素数。若 \(h\le N^{0.0016}\)，则 \(W_1/h\ge\sqrt{N/h}\)，所以 \(P^+(t)\le\sqrt t\)，由平方自由性也排除了所有半素数 \(t\)。若 \(h\) 较大，不能把这一更强排除无条件外推。
2. 若 \(n\) 没有上述标记，则 \(n\) 的每个素因子都大于 \(N^{0.01}\)（去掉 \((n,N)>1\) 的可控项），故 \(\omega(n)\le99\)。当 \(h\le W_0/Y\)，有 \(P^+(t)\le N/W_0\)。当 \(h>W_0/Y\)，自动 \(t<NY/W_0\)。两者合并给出 \(P^+(t)\le \sqrt N Y^5\)。

此外，两分支均有 \(P^-(t)>z\) 与 \(P^-(n)>z\)，从而 \(n,t\) 各自的素因子个数均为 \(O_\delta(J)\)。正号分支还排除了原 \(d\) 中全部介于 \(L^K\) 与 \(z\) 之间的素因子。所有支撑描述都配合原权重及新权 \(G_{i,h}\) 使用，不能把剩余权直接还原成单独的 \(\mu(t)\)。真正未证的是这些双侧限制下、带 \(G_{i,h}(t)\) 的相关和在逐模绝对值后仍有足够抵消。
