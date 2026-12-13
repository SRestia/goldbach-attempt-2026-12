# 由短窗内大幅上跳的稀疏性推出二元哥德巴赫

这是一个条件定理。以下采用任务书允许的 GRH。还需要假设 H，目前没有证明 H。文中给出 H 如何导出严格下界，也说明 H 与原命题之间的逻辑关系。没有查阅外部文献。下文从复分析和初等数论的基本结果推导所用的短区间均方与筛上界。

## 1. 量、假设和结论

全文的 \(\log\) 为自然对数。给定任意奇素数子集 \(A\)，对奇数 \(m\ge3\) 记

\[
 F_A(m)=\sum_{\substack{p\mid m\\p\in A}}(p/m)^2 .
\]

每个素因子只计一次。若 \(A\) 为全体奇素数，省去下标 \(A\)。对偶数 \(N\ge6\) 令

\[
\begin{aligned}
k_N&=\lceil 4\log N\rceil,\qquad
H_N=\left\lceil\frac{(\log N)^6}{4096}\right\rceil,\\
T_A(N)&=\left\{
 \frac1N\sum_{\substack{3\le n\le N-3\\n\ {\rm odd}}}
 (n/N)^{2k_N}\big[F_A(n)F_A(N-n)\big]^{k_N}
 \right\}^{1/(2k_N)} .
\end{aligned}
\]

令 \(G_A\) 表示每个充分大的偶数都能写成 \(A\) 中两个素数之和，允许相同素数。

**假设 \(H_A\)** 要求对每个充分大的偶数 \(N\) 有

\[
 \frac{1}{H_N}
 \#\{1\le j\le H_N:T_A(N+2j)-T_A(N)>0.56\}
 \le 0.01 .
\]

每个 \(T_A(M)\) 使用自己的 \(M,k_M\)。窗口从 \(N+2\) 到 \(N+2H_N\)，分母是窗内偶数的个数。

**条件定理。** 对全体奇素数，在 GRH 和 H 下，对所有充分大偶数 \(N\) 一致地有

\[
 T(N)\ge 0.40-o(1)>\frac{\sqrt{34}}{15}.
\]

因此至少有一个无序素数配对。这不保证配对数与 \(N/\log^2 N\) 成正比。

**逻辑范围。** 对每个 \(A\) 都有 \(G_A\Rightarrow H_A\)。存在相对正密度的 \(A\) 满足 \(H_A\) 而不满足 \(G_A\)。对全体素数，在使用 GRH 及下文证明的估计后，H 与 G 等价。因而不能宣称在同一组已知定理下，H 逻辑上严格弱于 G。可区分两者的地方在于 H 单独允许很低的 \(T_A\)，也允许稀疏的大幅上跳。反推依赖全体素数在每个窗口中提供正比例的高值中心。

## 2. 点态界与子集检验

素数 \(m\in A\) 满足 \(F_A(m)=1\)，被删去的素数满足 \(F_A(m)=0\)。任一奇合数 \(m\) 满足

\[
 F_A(m)\le F(m)\le \frac1{3^2}+\frac1{5^2}=\frac{34}{225}.
\]

对素数幂 \(p^a,\ a\ge2\) 有 \(F(p^a)\le 1/9\)。对两异素数之积直接相加即可。继续乘一个奇素数 \(r\) 时，旧项除以 \(r^2\)，新项至多 \(1/m^2\le F(m)/9\)，故上述界保持。

因此 \(0\le T_A(N)\le1\)。若没有 \(A\) 中的配对，每个被加项的两个因子至少有一个不大于 \(34/225\)，故

\[
 T_A(N)\le\sqrt{34}/15<0.389 .                                      \tag{1}
\]

若存在配对，则取较大的端点为 \(n\)，保留对应一项得

\[
 T_A(N)\ge\tfrac12 N^{-1/(2k_N)}
 \ge\tfrac12 e^{-1/8}>0.44 .
\]

于是 \(G_A\) 使所有充分大中心的上跳都严格小于 \(0.56\)。

取 \(A=\{p:p\equiv1\pmod{211}\}\)。它在素数中的相对密度为 \(1/210\)，见第 4 节。所有配对之和都模 \(211\) 余 \(2\)，故 \(G_A\) 不成立。由 (1) 和 \(T_A(N)\ge0\)，上跳超过 \(0.56\) 的 \(j\) 必有 \(N+2j\equiv2\bmod211\)。这样的 \(j\) 至多 \(H_N/211+1\) 个，故 \(H_A\) 成立。

## 3. 正面证明的数值余量

以下记 \(L=\log N,\ H=H_N,\ M_j=N+2j\)，取

\[
 I=[0.02N,0.04N],\qquad Y=0.02N,\qquad
 R_j=\#\{p\in I:p,\ M_j-p\text{ 均为素数}\}.
\]

记

\[
 C_2=\prod_{\ell>2}\left(1-\frac1{(\ell-1)^2}\right),\qquad
 \mathfrak S(M)=2C_2\prod_{\substack{\ell\mid M\\\ell>2}}
 \frac{\ell-1}{\ell-2},
\]

其中 \(\ell\) 为素数。下三节分别证明

\[
\begin{aligned}
 \sum_{j=1}^{H}R_j&\ge(2-o(1))YH/L^2,                              \tag{2}\\
 R_j&\le(8+o(1))\mathfrak S(M_j)Y/L^2,                            \tag{3}\\
 \sum_{j=1}^{H}\mathfrak S(M_j)^2&\le(4.68+o(1))H .                 \tag{4}
\end{aligned}
\]

误差对所有充分大偶数 \(N\) 一致，(3) 还对整个窗口一致。令 \(E=\{j:R_j\ge0.01Y/L^2\}\)。由 (2)，\(E\) 上的总量至少为 \((1.99-o(1))YH/L^2\)。只对这些已保留配对的中心计数用柯西不等式，再由 (3)、(4) 得

\[
 \frac{|E|}{H}\ge\frac{1.99^2}{64\cdot4.68}-o(1)>0.013
\]

对充分大 \(N\) 成立。每个 \(j\in E\) 的 \(R_j\) 个配对给出不同的 \(n=M_j-p\)，且 \(n/M_j\ge0.96\)。保留这些项得

\[
 T(M_j)\ge0.96\left(\frac{0.01Y}{M_jL^2}\right)^{1/(2k_{M_j})}
 =0.96-o(1).
\]

这里正比例的中心和每个中心足够多的配对各有作用。若只知道一个配对，开 \(2k_{M_j}\) 次根时还会损失固定因子。由 H 至少一个 \(j\in E\) 满足 \(T(M_j)-T(N)\le0.56\)。于是 \(T(N)\ge0.40-o(1)\)，与无配对时的 (1) 不相容，条件定理得证。

## 4. 从 GRH 导出短区间均方与 (2)

这里只需黎曼 \(\zeta\) 函数的 RH 来证明 (2)。为同时验证第 2 节的相对密度及文末的固定模数增强，本节给出任意固定模数的版本。令 \(\chi\) 为固定模数 \(q\) 的狄利克雷特征，含 \(q=1\) 的情形，\(\delta_\chi\) 为主特征指示量，\(\Lambda\) 取通常的未加权冯·曼戈尔特函数。写

\[
 \psi_\chi(x)=\sum_{n\le x}\chi(n)\Lambda(n).
\]

### 4.1 局部零点数与截断显式公式

先说明所用解析事实。对非主特征，\(A(u)=\sum_{n\le u}\chi(n)\) 有界且周期，记其周期均值为 \(a\)，\(B(u)=\int_1^u(A(v)-a)\,dv\) 有界。分部积分给出

\[
 L(s,\chi)=a+s(s+1)\int_1^\infty B(u)u^{-s-2}\,du
 \qquad(\Re s>-1).
\]

同理，对 \(B_0(u)=\int_1^u(\{v\}-1/2)\,dv\) 有

\[
 \zeta(s)=\frac{s}{s-1}-\frac12-
 s(s+1)\int_1^\infty B_0(u)u^{-s-2}\,du .
\]

主特征的函数为 \(\zeta(s)\prod_{\ell\mid q}(1-\ell^{-s})\)。这些式子先在 \(\Re s>1\) 由级数成立，再给出所示范围的延拓。

在 \(\Re s>1\) 欧拉乘积不为零。边界 \(\Re s=1\) 的无零性也可直接处理。由 \(3+4\cos v+\cos(2v)\ge0\) 用在欧拉乘积的对数上，对 \(\sigma>1\) 有

\[
 \zeta(\sigma)^3|L(\sigma+it,\chi)|^4
 |L(\sigma+2it,\chi^2)|\ge1 .
\]

若中项在 \(1+it\) 有零点而末项在 \(1+2it\) 无极点，令 \(\sigma\downarrow1\) 即得矛盾。剩下的是 \(t=0\) 的实非主特征。若 \(L(1,\chi)=0\)，则 \(\zeta(s)L(s,\chi)\) 在 \(\Re s>0\) 全纯。其狄利克雷系数 \(a_n=\sum_{d\mid n}\chi(d)\) 逐个非负，且 \(a_{m^2}\ge1\)，由素数幂处检查即可。在 \(s=2\) 展开泰勒级数，取 \(s=1/2\)，由非负性交换求和将得到 \(\sum a_n n^{-1/2}<\infty\)，与平方项矛盾。故 GRH 在下文保证所有实部为正的零点都在 \(\Re s=1/2\)。

令 \(f(w)=L(2+it+w,\chi)\)，\(|t|\ge5\)。上面延拓式在 \(|w|\le2.6\) 给出 \(|f(w)|\ll_q (2+|t|)^2\)，欧拉乘积给出 \(|f(0)|\ge1/\zeta(2)\)。由 Jensen 公式，\(|w|\le2.4\) 的零点数按重数为 \(O_q(\log(2+|t|))\)。这特别控制了 \(|\gamma-t|\le1\) 的非平凡零点 \(\rho=1/2+i\gamma\)。

将 \(f\) 除以此圆内所有零点的线性因子，得 \(g\)。在 \(|w|=2.6\) 上，每个被除的因子模至少 \(0.2\)，故由最大模原理和中心值下界，\(\Re\log(g(w)/g(0))\le A\ll_q\log(2+|t|)\) 在 \(|w|<2.4\) 成立，取中心为零的对数分支及正的 \(A\)。若记此对数为 \(b\)，对 \(b/(2A-b)\) 用 Schwarz 引理，再用 Cauchy 导数估计，得 \(|b'(w)|\ll_q\log(2+|t|)\) 于 \(|w|\le2\)。因此在该内圆中

\[
 \frac{f'(w)}{f(w)}=\sum_{|\alpha|\le2.4}\frac1{w-\alpha}
   +O_q(\log(2+|t|)),
\]

其中 \(\alpha\) 遍历前述零点。

取 \(c=1+1/L,\ \sigma_0=1/L\)。由局部零点数，可选 \(U\in[N,N+1]\)，使 \(\pm U\) 到所有非平凡零点纵坐标的距离至少为 \(c_q/L\)，其中 \(c_q>0\) 足够小。固定模数下也可同时对所有特征作此选择。实部非正的零点到 \(\sigma\ge\sigma_0\) 的距离至少为 \(1/L\)。于是上述对数导数在从 \(c\pm iU\) 到 \(\sigma_0\pm iU\) 的水平边上及左边 \(\sigma_0+it,\ |t|\le U\) 上均为 \(O_q(L^2)\)。对左边的有界高度部分，利用紧集内亚纯函数仅有有限个极点和同样的距离界即可。

对 \(x\asymp N\) 有

\[
 \psi_\chi(x)=\frac{1}{2\pi i}\int_{c-iU}^{c+iU}
 -\frac{L'}{L}(s,\chi)\frac{x^s}{s}\,ds+O_q(L^2).
\]

为核对截断误差，展开欧拉乘积的对数导数。单项核 \(\int_{c-iU}^{c+iU} y^s\,ds/(2\pi i s)\) 与 \(\mathbf1_{y>1}\) 的差为 \(O(y^c\min(1,1/(U|\log y|)))\)，在 \(y=1\) 取 \(O(1)\)。这由竖线反演的留数计算及两端尾积分分部积分得到。当 \(|\log y|\le1/U\) 时，直接把正负高度合并，用 \(|\sin(t\log y)|\le |t\log y|\) 得同一界。在 \(x/2\le n\le2x\) 上代入 \(y=x/n\)，误差至多常数倍的 \(\log N\sum_{n\asymp N}1/(1+|n-x|)=O(L^2)\)。余下项由 \((x^c/U)\sum_n(\log n)n^{-c}=O(L^2)\) 控制。

把积分移至 \(\sigma_0\)，水平边为 \(O_q(L^2)\)，左边为 \(O_q(L^3)\)。由极点和零点的留数，得一致的截断式

\[
 \psi_\chi(x)=\delta_\chi x-\sum_{|\gamma|<U}\frac{x^\rho}{\rho}
                  +O_q(L^3).                                      \tag{5}
\]

这里零点按重数计算，且每个单位高度区间有 \(O_q(L)\) 个零点。特别地，直接求绝对值得
\(\psi_\chi(x)=\delta_\chi x+O_q(\sqrt N L^2)\)。由有限特征正交性，删去素数幂后分部求和，固定可逆类的素数计数为 \((1+o(1))x/(\varphi(q)\log x)\)。这也证明了第 2 节的相对密度。

### 4.2 短区间均方

取整数 \(h=2H\)。对任意一组 \(|\gamma|<U\) 的零点和任意复系数 \(b_\gamma\)，有

\[
 \int_{N/2}^{3N}\left|\sum_\gamma b_\gamma x^{i\gamma}\right|^2\frac{dx}{x}
 \ll_q L\sum_\gamma |b_\gamma|^2 .
\]

事实上，令 \(u=\log(x/N)\)，用固定光滑紧支撑非负函数从上覆盖积分区间的指示函数。展开后由两次分部积分，核的模为 \(O((1+|\gamma-\gamma'|)^{-2})\)。每行绝对和为 \(O_q(L)\)，再用 \(2|ab|\le |a|^2+|b|^2\) 即可。

令 \(V=N/h\)。在 (5) 的差分中，对 \(|\gamma|\le V\) 使用
\[
 \frac{(x+h)^\rho-x^\rho}{\rho}=\int_x^{x+h} t^{-1/2+i\gamma}\,dt .
\]
柯西不等式、交换积分及上式给出这部分在 \([N/2,2N]\) 上按 \(dx\) 的平方积分
\[
 \ll h^2\int_{N/2}^{3N}\left|\sum_{|\gamma|\le V}t^{i\gamma}\right|^2
                \frac{dt}{t}
 \ll_q h^2 V L^2.
\]
对 \(W<|\gamma|\le\min(2W,U)\)，从 \(W=V\) 起逐次加倍，对 \(x\) 和 \(x+h\) 两端分别用均方界，平方积分
\[
 \ll_q N^2 L \sum_{W<|\gamma|\le2W}|\rho|^{-2}
 \ll_q N^2L^2/W .
\]
将各段的平方根作几何级数求和，再计入显式公式误差，得

\[
 \int_{N/2}^{2N}|\psi_\chi(x+h)-\psi_\chi(x)-\delta_\chi h|^2\,dx
 \ll_q NhL^2+NL^6\ll_q NhL^2 .                                   \tag{6}
\]

最后一步使用 \(h\asymp L^6\)。由于 \(h\) 为整数，差分在每个 \([m,m+1)\) 上恒定，故 (6) 也控制该范围内的整数起点。

### 4.3 窗口一阶矩

取 \(q=1\)，对每个素数 \(p\in I\) 用起点 \(x=N-p\)，它们互不相同。区间内素数个数为 \((1+o(1))Y/L\)。由 (6) 和柯西不等式

\[
 \sum_{p\in I}\big(\psi(N-p+h)-\psi(N-p)\big)
 = (1+o(1))hY/L + O\!\left(\sqrt{(N/L)NhL^2}\right)
 = (1+o(1))hY/L .
\]

这里和式的 \(p\) 只取素数。末个误差相对主项为 \(O(L^{3/2}/\sqrt h)=o(1)\)。在 \(2N\) 内的真素数幂 \(r^a,\ a\ge2\) 共 \(O(\sqrt N L)\) 个，每个最多落入 \(h\) 个上述区间，删去它们损失 \(O(h\sqrt N L^2)=o(hY/L)\)。余下都是奇素数 \(M_j-p\)，其对数不超过 \(\log(2N)\)。除以这个上界，得到 (2)。

## 5. 逐中心的筛上界 (3)

固定 \(M=M_j\)，在区间 \(I\) 对整数 \(n\) 筛 \(n(M-n)\)。取 \(z=\sqrt N/L^3\)，这比要保留的两端素数都小。模素数 \(\ell\) 的禁类数 \(\nu_\ell\) 在 \(\ell\mid M\) 时为 \(1\)，其余时为 \(2\)。对无平方因子整数 \(d\) 定义

\[
 g(d)=\prod_{\ell\mid d}\frac{\nu_\ell}{\ell},\qquad
 a(d)=\prod_{\ell\mid d}\frac{\nu_\ell}{\ell-\nu_\ell},\qquad
 G_M(z)=\sum_{\substack{d\le z\\d\ {\rm squarefree}}}a(d).
\]

以下筛权指标均无平方因子，且不超过 \(z\)。取 \(\lambda_1=1\)，则

\[
 R_j\le \sum_{n\in I}\left(\sum_{d\mid n(M-n)}\lambda_d\right)^2 .
\]

按同余类计数，主项为
\[
 Y\sum_{d,e}\lambda_d\lambda_e g([d,e])
 =Y\sum_r\frac1{a(r)}
             \left(\sum_{r\mid d}\lambda_d g(d)\right)^2.
\]
等式来自 \(1/g((d,e))=\sum_{r\mid(d,e)}1/a(r)\)。令内和为 \(\mu(r)a(r)/G_M(z)\)。反演给出
\[
 \lambda_d=\frac{\mu(d)}{G_M(z)}\prod_{\ell\mid d}(1+a(\ell))
 \sum_{\substack{s\le z/d\\(s,d)=1\\s\ {\rm squarefree}}}a(s).
\]
故 \(\lambda_1=1\) 且 \(|\lambda_d|\le1\)，因为展开后的正项在 \(G_M(z)\) 中互不重复。主项为 \(Y/G_M(z)\)。每对指标的计数误差至多为禁类总数，故总误差
\[
 \ll\sum_{d,e\le z}2^{\omega([d,e])}
 \le\left(\sum_{d\le z}\tau(d)\right)^2
 \ll z^2\log^2z=o(Y/L^2).
\]

为使常数对 \(M\) 一致，先取 \(M=2\) 的局部密度。此时函数 \(\mu^2 a\) 等于 \(\tau(n)/n\) 与乘性函数 \(b\) 的狄利克雷卷积，其中
\[
 \sum_{k\ge0}b(\ell^k)t^k=(1+a(\ell)t)(1-t/\ell)^2 .
\]
对奇素数 \(\ell\)，非常数项系数皆为 \(O(\ell^{-2})\)。故 \(\sum|b(n)|<\infty\)，且 \(\sum b(n)=1/(2C_2)\)。由
\(\sum_{n\le u}\tau(n)/n=(\log u)^2/2+O(\log(2u))\) 及支配收敛，有
\[
 G_2(z)\sim(\log z)^2/(4C_2).
\]
这里的除数和式可由 \(\sum_{ab\le u}1/(ab)\) 先对 \(b\) 求和再作积分比较得到。

逐一更换 \(\ell\mid M,\ \ell>2\) 的局部因子。写 \(G=A+a(\ell)B\)，其中 \(0\le B\le A\)，因为 \(B\) 的不含 \(\ell\) 的和只取到 \(z/\ell\)。每次更换使新旧之比至少为
\[
 \frac{1+1/(\ell-1)}{1+2/(\ell-2)}=\frac{\ell-2}{\ell-1}.
\]
所以 \(G_M(z)\ge(1-o(1))(\log z)^2/(2\mathfrak S(M))\)。使用 \(\log z\sim L/2\) 和 \(\mathfrak S(M)\ge2C_2>0\)，即得 (3)。

## 6. 短窗内奇异级数的二阶和 (4)

令
\[
 b_\ell=\left(\frac{\ell-1}{\ell-2}\right)^2-1
        =\frac{2\ell-3}{(\ell-2)^2},\qquad \ell>2 .
\]
展开 \(\mathfrak S^2\) 的有限乘积。每个奇数 \(d\) 整除 \(N+2j\) 的次数至多 \(H/d+1\)，故

\[
 \sum_{j\le H}\mathfrak S(M_j)^2
 \le4C_2^2\left[
 H\prod_{\ell>2}(1+b_\ell/\ell)+
 \prod_{2<\ell\le2N}(1+b_\ell)
 \right].
\]

主项的局部乘积满足
\[
 \left(1-\frac1{(\ell-1)^2}\right)^2(1+b_\ell/\ell)
 =1+\frac1{(\ell-1)^3}.
\]
因此 \(H\) 的系数至多 \(4\exp(\zeta(3)/8)\le4\exp(1.25/8)<4.68\)。用到的 \(\zeta(3)\) 上界由保留前两项后取积分上界即可。尾项中 \(b_\ell=2/\ell+O(\ell^{-2})\)，而
\[
 \sum_{\ell\le x}\frac1\ell
 \le e\log\zeta(1+1/\log x)\le e\log(1+\log x).
\]
所以第二个乘积为 \(O(L^{2e})=o(H)\)。这证明 (4)。

## 7. 可选增强与未解决的一步

若只使用上面的三个估计，\(1\%\) 已有余量。对固定模数分层，还可将 H 中允许的比例换成任一固定 \(\eta<1/8\)，适用于全体素数。

固定 \(w>2\)，令 \(W=\prod_{2<\ell\le w}\ell\)。把 \(j\) 按模 \(W\) 的剩余类 \(a\) 分组，组大小 \(H_a=H/W+O(1)\)。令
\[
 \sigma_a=2\prod_{2<\ell\le w}\left(1-\frac1{(\ell-1)^2}\right)
  \prod_{\substack{\ell\mid W\\\ell\mid N+2a}}\frac{\ell-1}{\ell-2}.
\]
对 \(p\in I\) 属于模 \(W\) 的可逆类 \(b\)，还要求 \(N+2a-b\) 可逆。对每个这样的 \(b\)，在 (6) 中用特征正交性只保留 \(M_j-p\equiv N+2a-b\bmod W\) 的项。区间主项从 \(h\) 变为 \(h/\varphi(W)\)，而 \(p\) 的个数为 \((1+o(1))Y/(\varphi(W)L)\)。可用的 \(b\) 在 \(\ell\mid N+2a\) 时有 \(\ell-1\) 种局部选择，其余时有 \(\ell-2\) 种。将 \(h=2H\) 代入，得到组内的 (2) 为
\[
 \sum_{j\equiv a\bmod W} R_j
 \ge (\sigma_a-o(1))YH_a/L^2 ,
\]
此处及以下仅对 \(1\le j\le H\) 求和。与第 6 节相同地展开剩下的素因子，因为它们与 \(W\) 互素，组内 \(\mathfrak S\) 的均值为 \(\sigma_a+o(1)\)，方差至多
\[
 \sigma_a^2\left(\prod_{\ell>w}(1+(\ell-1)^{-3})-1\right)+o(1).
\]
其中一次矩使用 \((1-(\ell-1)^{-2})(1+1/(\ell(\ell-2)))=1\)，只需将除子和截到 \(2N\) 并用绝对收敛；计数误差仍为 \(o(H_a)\)。

把合格阈值换成 \(R_j\ge Y/L^3\)。若组内合格比例为 \(\delta_a\)，则由 (3) 和上述均值、方差，对合格部分作柯西估计得
\[
 1/8-o(1)\le \delta_a+
 \sqrt{\prod_{\ell>w}(1+(\ell-1)^{-3})-1}.
\]
先固定足够大的 \(w\)，再取充分大的 \(N\)，各组合格比例均大于 \(\eta\)。每个合格中心仍有 \(T(M_j)\ge0.96-o(1)\)，故主证明照用。

**仍缺少 H 的逐中心证明。** 窗口估计给出许多高值中心，并不控制起点是否低。任何仅对几乎所有起点成立的上跳估计都会留下例外。若影子改动补数端的合数权，则第 2 节的界要求逐点使用真实的素因子集合，不能把任意改权后的函数代入。若影子仅改其附加权重而保留这些真实函数，则本证明中的 \(T\) 根本不随该权重改变，所判定的仍是真实配对。下一节单独检验删除素数的影子。

## 8. 删除大端点后，窗口估计仍在，起点的上跳条件失效

对固定的充分大偶数 \(N\)，删去
\[
 D_N=\{q\ge N/2:q,\ N-q\text{ 都是素数}\},\qquad d_N=|D_N|.
\]
对角配对也删去。记余下的奇素数集为 \(A^{(N)}\)。将素数上的保留指示函数完全积性延拓到整数上，即得相应的删除影子。以下窗口长度仍沿用第 4 节的记号 \(h=2H\)。

先估计删去的点数。将第 5 节的筛区间改为 \([z,N-z]\)，两端可能漏计的点数至多 \(2z+2\)，仍得
\[
 d_N\ll\mathfrak S(N)N/L^2=o(N/L).
\]
末个等式可直接验证。奇异级数的对数至多为 \(\sum_{\ell\mid N}1/\ell+O(1)\)。对 \(\ell\le L\) 用第 6 节的初等估计，较大的素因子至多 \(L/\log2\) 个，故 \(\mathfrak S(N)\ll(1+\log L)^e=o(L)\)。

小端 \(p\in I\) 不可能被删，故窗口里损失的配对只能以被删的 \(q=M_j-p\) 为大端。只需考虑 \(q\in D_N\) 且 \(x_q=N-q\in[0.02N-2H,0.04N]\)。所有这些 \(x_q\) 互异，落在 \([0.01N,0.05N]\)。式 (6) 的积分区间可换成任意固定的 \([cN,CN]\)，其中 \(0<c<C\)。证明中仅需将光滑覆盖的支撑和应用 (5) 的区间按固定比例扩大，常数依赖 \(c,C\)。因此损失的总配对数至多为
\[
\begin{aligned}
 \sum_q\sum_{1\le j\le H}\mathbf1_{\mathbb P}(x_q+2j)
 &\le\frac{1}{\log(0.01N)}
       \sum_q \big(\psi(x_q+h)-\psi(x_q)\big)\\
 &\ll \frac{h d_N+\sqrt{d_NNhL^2}}{L}
 =o(YH/L^2).
\end{aligned}
\]
两项除以 \(YH/L^2\) 后，分别为 \(O(\mathfrak S(N)/L)\) 和 \(O(L\sqrt{\mathfrak S(N)/H})\)，均趋于零。这里的和只取上述可能造成损失的 \(q\)。

这证明 (2) 在本次删除后主项不变。(3) 逐项向下保持，(4) 不依赖删除。由第 3 节，同一窗口中仍有超过 \(1.3\%\) 的 \(j\) 满足 \(T_{A^{(N)}}(M_j)\ge0.96-o(1)\)。但中心 \(N\) 已无配对，故 \(T_{A^{(N)}}(N)\le\sqrt{34}/15\)，上述所有上跳都超过 \(0.56\)。由此可明确指出，这个删除影子在 \(N\) 处违反 H 所要求的局部不等式。若全体素数在 \(N\) 本就没有配对，则 \(D_N\) 为空，结论直接适用于全体素数。

还需区分单个中心和最终成立的量词。对固定集合只发现一次局部失败，并不能否定 \(H_A\)。取 \(N_i=1000^i\)，一次性删去 \(\bigcup_i D_{N_i}\)，得到一个固定集合 \(A\)。对 \(N_i\) 的上述窗口，先前删去的素数都小于 \(0.001N_i\)，以后删去的都大于 \(N_i+2H_{N_i}\)（充分大 \(i\)）。故同样的局部失败发生在无穷多个中心。又因 \(d_{N_i}=o(N_i/\log N_i)\)，由几何增长可得 \(\sum_{k\le i} d_{N_k}=o(N_i/\log N_i)\)。当 \(N_i/2\le x<N_{i+1}/2\) 时，至多删去前 \(i\) 批。由素数计数渐近式可知 \(A\) 在素数中的相对密度为 \(1\)，但 \(H_A\) 仍失败。

## 9. 略长窗口内高值中心占比趋于 1

本节仍只用 GRH 来估计窗口。对起点的结论另需一条假设。令 \(L=\log N\)，固定 \(B>6\)，令整数 \(J\) 满足 \(L^6\le J\le L^B\)。对每个固定 \(\varepsilon\in(0,1/4)\)，以下将证明

\[
 \#\{1\le j\le J:T(N+2j)<1-\varepsilon\}
 \ll_{\varepsilon,B} L^3\sqrt J .                                 \tag{7}
\]

这给出 \(J/L^6\to\infty\) 时的密度 \(1-o(1)\)。若 \(J=\lceil L^7/4096\rceil\)，低值比例为 \(O_\varepsilon(L^{-1/2})\)。若 \(J=\lceil L^8/4096\rceil\)，低值比例为 \(O_\varepsilon(L^{-1})\)。对第 1 节的原窗口，(7) 在其临界尺度上没有给出趋零比例，应保留第 3 节的证明。

**假设 \(\mathrm H^\ast\)** 取 \(J=\lceil L^8/4096\rceil\)，仅要求沿全体偶数 \(N\to\infty\) 有

\[
 \frac{L}{J}\#\{1\le j\le J:T(N+2j)-T(N)\le0.60\}
 \longrightarrow\infty .
\]

它允许不超过 \(0.60\) 的上跳及下降合计只占趋零比例，例如 \(1/\sqrt L\)。对每个固定的 \(\varepsilon\)，由 (7)，满足该上跳限制的中心中有至少一个满足 \(T(N+2j)\ge1-\varepsilon\)。因此 \(T(N)\ge0.40-\varepsilon\) 对所有充分大偶数成立。取 \(\varepsilon=0.01\) 已有 \(0.39>\sqrt{34}/15\)，得到配对。由第 2 节，对任何素数子集均有 \(G_A\Rightarrow\mathrm H^\ast_A\)。模 \(211\) 余 \(1\) 的例子同样满足 \(\mathrm H^\ast_A\) 却不满足 \(G_A\)。在全体素数上，\(\mathrm H^\ast\) 尚未证明，加入 GRH 后它与 G 等价。

下面给出 (7) 的证明。所有弧长均在 \(\mathbb R/\mathbb Z\) 上量取，写 \(e(u)=\exp(2\pi i u)\)，\(\|u\|\) 表示到最近整数的距离。常数可依赖固定的 \(B,\varepsilon\) 和所选定的固定比例区间。

### 9.1 模数一致的短区间均方

取 \(Q=\lfloor\sqrt J\rfloor\)。对 \(q\le Q\) 的每个特征，(5) 的余项可一致地取到 \(O_B(L^2\log(2L))\)。说明这一点能避免在短分块时丢失一个对数幂。第 4 节的延拓式中，非主特征的周期原函数 \(B(u)\) 是 \(O(q^2)\)。主特征的额外有限乘积在 \(\Re s\ge-0.6\) 上至多为 \(q^{O(1)}\)。将局部圆盘中的函数改为 \((s-1)L(s,\chi)\)，则对所有 \(|t|\le 2N\) 均可沿用半径 \(2.6,2.4\) 的论证。圆心模有绝对正常数下界，外圆模的对数至多 \(O(\log(q(2+|t|)))=O_B(L)\)。故每单位高度的零点数和局部对数导数展开中的余项都是 \(O_B(L)\)，包括有界高度。展开换回 \(L'/L\) 时另有 \(-1/(s-1)\)。

截断高度 \(U\) 可逐个特征选取，保持 \(N\le U\le N+1\)，水平边误差一致为 \(O_B(L^2)\)。左边取 \(\sigma_0=1/L\)。对每段 \(m\le |t|\le m+1\)，\(m\ge1\)，在局部对数导数展开中会出现的零点总数为 \(O_B(L)\)，并且每个零点 \(\rho\) 到竖线的水平距离至少 \(1/L\)，这里用了 GRH。故每项 \(1/|\sigma_0+it-\rho|\) 在该段上积分为 \(O(\log(2L))\)。乘上 \(1/|s|\) 后，所有这些段合计
\[
 \ll_B \sum_{m\le U}\frac{L\log(2L)}m \ll_B L^2\log(2L).
\]
在 \(|t|\le1\) 直接用对数导数的 \(O_B(L^2)\) 点态界，并积分 \(1/|s|\)，仍是同阶。截断核的估计与 \(q\) 无关。这就给出所称一致余项。

重做第 4.2 节的低、高零点拆分，对任意固定 \(0<c<C\) 及任意整数 \(1\le u\le J\) 得

\[
 \sum_{cN\le x\le CN}
 \left|\sum_{x<n\le x+u}\chi(n)\Lambda(n)-\delta_\chi u\right|^2
 \ll_B N\big(uL^2+L^4\log^2(2L)\big).                             \tag{8}
\]

这里 \(x\) 只取整数。固定区间端点可外扩以容纳所有分块。

### 9.2 对任意小弧的局部能量估计

取固定比例区间 \(I\subset[cN,CN]\) 并写
\[
 S_I(t)=\sum_{n\in I}\Lambda(n)e(nt),\qquad K_I(t)=\sum_{n\in I}e(nt).
\]
下标 \(I\) 的取值在第 9.4 节指定。定义

\[
 B_I(t)=\sum_{q\le Q}\ \sum_{\substack{a\bmod q\\(a,q)=1}}
 \frac{\mu(q)}{\varphi(q)}K_I(t-a/q)
 \mathbf1_{\{\|t-a/q\|\le1/(4J)\}} .
\]

模 \(1\) 的唯一类计入 \(q=1\)。不同既约分数的圆周距离至少 \(1/Q^2\ge1/J\)，所以支撑弧不交。我们要证明，对任意长度为 \(1/J\) 的弧 \(\mathcal I\)，

\[
 \int_{\mathcal I}|S_I(t)-B_I(t)|^2\,dt
 \ll_B \frac{NL^2}{\sqrt J}.                                     \tag{9}
\]

先固定 \((a,q)=1,\ q\le Q\)。在模 \(q\) 的可逆类上作特征展开
\[
 e(an/q)=\sum_{\chi\bmod q}c_\chi\chi(n),\qquad
 \sum_\chi |c_\chi|^2=1,\qquad c_{\chi_0}=\mu(q)/\varphi(q).
\]
末式可由 \(\mathbf1_{(n,q)=1}=\sum_{d\mid(n,q)}\mu(d)\) 得到。设
\[
 b_n=\mathbf1_I(n)\big(\Lambda(n)e(an/q)-\mu(q)/\varphi(q)\big).
\]
由柯西不等式和 (8)，对 \(1\le u\le J\) 有
\[
 \sum_{x\in\mathbb Z}\left|\sum_{x<n\le x+u} b_n\right|^2
 \ll_B qN\big(uL^2+L^4\log^2(2L)\big).                              \tag{10}
\]
具体地，先对完全包含于 \(I\) 的分块使用 (8)，对全部特征求和只多一个 \(\varphi(q)\) 因子。不与 \(q\) 互素且 \(\Lambda(n)\ne0\) 的漏项都是整除 \(q\) 的素数的幂，在 \(I\) 内至多 \(O_B(L^2)\) 个。每项至多影响 \(J\) 个起点，直接估计只产生多项式对数误差。另有 \(O(J)\) 个跨端点的分块，各块绝对值 \(O(JL)\)，也可吸收。

给定频率 \(\alpha\)，由抽屉原理选既约 \(a/q\) 使 \(q\le Q,\ |\beta|\le1/(qQ)\)，其中 \(\beta=\alpha-a/q\) 取圆周上的代表。令 \(v=\lfloor qQ/8\rfloor\)，则 \(v\asymp qQ\)，\(v\le J/8\)，\(|\beta|v\le1/8\)。把 (10) 的内和改为 \(\sum_{x<n\le x+v}b_ne(\beta n)\)。分部求和与三角不等式表明其关于 \(x\) 的二范数至多是各 \(u\le v\) 的原二范数上界乘 \(1+2\pi|\beta|v\)。因为 \(v\gg L^3\)，\(L^4\log^2(2L)=o(vL^2)\)，所以平方和为 \(O_B(qNvL^2)\)。

将此平方和对整数起点 \(x\) 用 Parseval 展开，即
\[
 \int_0^1\left|\sum_n b_ne((\beta+t)n)\right|^2
              \left|\sum_{m=1}^v e(mt)\right|^2\,dt
 \ll_B qNvL^2 .
\]
在 \(\|t\|\le1/J\) 上，第二个绝对值至少为常数倍的 \(v\)。故
\[
 \int_{\|t-\alpha\|\le1/J}
 \left|S_I(t)-\frac{\mu(q)}{\varphi(q)}K_I(t-a/q)\right|^2dt
 \ll_B qNL^2/v \ll_B NL^2/\sqrt J .                               \tag{11}
\]

在 \(\mathcal I\) 与各支撑弧的交集上，直接取 \(\alpha=a/q\)，此时 \(\beta=0\)，可用 (11)。这样的支撑弧只有常数条。在 \(\mathcal I\) 的其余部分，以 \(\mathcal I\) 中心为 \(\alpha\) 用上述抽屉近似。这里 \(\|t-a/q\|\ge1/(4J)\)，几何级数给出 \(|K_I(t-a/q)|\ll J\)，其平方积分 \(O(J)\) 可吸收。于是 (9) 得证。

### 9.3 从局部能量到短窗卷积误差

令 \(I_1,I_2\) 为两个固定比例区间，用下标 \(1,2\) 表示相应的和。由 Parseval 及素数计数上界，\(\int_0^1|S_i|^2\ll NL\)。由 (9) 在 \(J\) 个小弧上求和可得一个界，但这里需要更精确的 \(\int_0^1|B_i|^2\)。利用支撑不交直接得
\[
 \int_0^1|B_i(t)|^2\,dt
 \ll N\sum_{q\le Q}\frac1{\varphi(q)}\ll N\log(2Q)\ll_B NL.
\]
第二个不等式来自 \(q/\varphi(q)=\prod_{\ell\mid q}(1+1/(\ell-1))\)，将乘积展开并用 \(\sum_\ell 1/(\ell(\ell-1))<\infty\)。

对任意 \(P(t)=\sum_{j=1}^J c_j e(-2jt)\)，在圆周的 \(J\) 等分上有
\[
 \sum_{\mathcal I}\sup_{\mathcal I}|P|^2
 \le J\int_0^1|P|^2+2\int_0^1 |P P'|
 \ll J\sum_j|c_j|^2 .
\]
故 \(\int_0^1 |S_i-B_i|^2|P|^2\ll_B NL^2\sqrt J\sum_j|c_j|^2\)。用
\[
 S_1S_2-B_1B_2=(S_1-B_1)S_2+B_1(S_2-B_2)
\]
保留两端的交叉项。分别对乘上 \(P(t)e(-Nt)\) 的积分作柯西估计，再对 \(c_j\) 作有限维对偶，得到

\[
 \sum_{j=1}^J
 \left|\int_0^1(S_1S_2-B_1B_2)e(-(N+2j)t)\,dt\right|^2
 \ll_B N^2 L^3\sqrt J.                                           \tag{12}
\]

### 9.4 主项及奇异级数尾部

现在取 \(I_1=[\varepsilon N/4,\varepsilon N/2]\)，\(I_2=[N/2,2N]\)，记 \(Y=\varepsilon N/4\)。对窗口中每个 \(M=N+2j\)，有 \(M-I_1\subset I_2\)。利用支撑弧不交，将每条弧的积分平移回原点，得

\[
 \int_0^1 B_1(t)B_2(t)e(-Mt)\,dt
 =(Y+O(1))\mathfrak S_Q(M)+O_B(J\log(2Q)),
\]
\[
 \mathfrak S_Q(M)=\sum_{q\le Q}\frac{\mu(q)^2}{\varphi(q)^2}
        c_q(M),\qquad
 c_q(M)=\sum_{a\bmod q,\ (a,q)=1}e(-Ma/q).
\]

这里 \(\int_0^1 K_1 K_2 e(-Mt)=Y+O(1)\)。把原点弧扩展至全圆，每个分数处的未乘权误差为 \(O(J)\)，因为 \(|K_i(t)|\ll1/\|t\|\)。再乘系数并求和即可。

由容斥 \(c_q(M)=\sum_{d\mid(q,M)}d\mu(q/d)\)。无限级数对每个固定 \(M\) 绝对收敛，欧拉乘积在偶数 \(M\) 等于第 3 节的 \(\mathfrak S(M)\)。为保证短窗内的控制，利用 \(d\mid N+2j\) 的次数至多 \(2J/d+1\)，并在无平方因子 \(q=dk\) 时拆开欧拉函数，得

\[
\begin{aligned}
 \frac1J\sum_{j=1}^J|\mathfrak S(M_j)-\mathfrak S_Q(M_j)|
 &\le 2\sum_{dk>Q}\frac{1}{\varphi(d)^2\varphi(k)^2}
   +\frac1J\sum_{d\le2N}\frac{d}{\varphi(d)^2}
              \sum_{k\ge1}\frac{1}{\varphi(k)^2}\\
 &\ll Q^{-1/2}+L/J .
\end{aligned}                                                     \tag{13}
\]

第一项用 \(\sum_{d\ge1}\sqrt d/\varphi(d)^2<\infty\)，由欧拉乘积即见。第二项用
\(d/\varphi(d)^2=d^{-1}\prod_{\ell\mid d}(1+O(1/\ell))\)，取正上界后展开，调和和只损失一个 \(\log(2N)\)。这里不要求奇异级数在每个中心等速截断。

### 9.5 得到高值密度

由 (12)，卷积误差超过 \(C_2Y/4\) 的中心至多 \(O_{\varepsilon,B}(L^3\sqrt J)\) 个。由 (13)，奇异级数尾部超过 \(C_2/2\) 的中心至多 \(O(J^{3/4}+L)\) 个。为了覆盖所有固定 \(B>6\)，可将 (13) 的 \(Q^{-1/2}\) 换成 \(Q^{-1+\delta}\)，其中 \(\delta=\min(1/2,4/B)\)，只需改用收敛级数 \(\sum d^{1-\delta}/\varphi(d)^2\)。于是尾部例外数为
\[
 O_B(J^{1/2+\delta/2}+L)\ll_B L^3\sqrt J .
\]

其余中心满足 \(\mathfrak S(M_j)\ge2C_2\)，故 \(\Lambda\) 加权的卷积真值至少为 \(C_2Y\)，其中 \(J\log(2Q)=o(Y)\)，且 \(|\mathfrak S_Q|\ll\log(2Q)\)。逐中心删去至少有一端为真素数幂的项，至多损失 \(O(\sqrt N L^3)\)。每个余下项的权重至多 \(\log^2(2N)\)，因此有 \(\gg_\varepsilon N/L^2\) 个不同的配对，大端 \(n/M_j\ge1-\varepsilon/2\)。以各自的 \(k_{M_j}\) 开根，得到
\[
 T(M_j)\ge(1-\varepsilon/2)\big(c_\varepsilon/L^2\big)^{1/(2k_{M_j})}
 >1-\varepsilon
\]
对充分大 \(N\) 一致成立，某个常数 \(c_\varepsilon>0\) 即够。这就证明了 (7)。

### 9.6 在删除影子上检验增强版

第 8 节的损失估计对上述固定 \(I_1\) 和窗口 \(J=\lceil L^8/4096\rceil\) 仍成立。令 \(\varepsilon=0.01\)。在原来已有 \(\gg_\varepsilon N/L^2\) 个配对的中心中，若删除造成一半以上的损失，该中心至少贡献常数倍 \(N/L^2\) 的损失。故这样的中心占比至多
\[
 O_\varepsilon\left(\frac{\mathfrak S(N)}L+
               \frac{L\sqrt{\mathfrak S(N)}}{\sqrt J}\right).
\]
这个上界只保证趋零，未必是 \(O(1/L)\)。为获得与 \(\mathrm H^\ast\) 匹配的检验，下面对每个 \(j\ge1\) 直接用三条线性式的筛上界。

若大端 \(q=N+2j-p\) 被删，则
\[
 p,\qquad p-2j=N-q,\qquad N+2j-p=q
\]
三者都是素数。在 \(p\in I_1\) 上它们均大于 \(z=N^{1/4}\)，因为 \(2J=o(N)\)。筛这三个数的乘积，模 \(\ell\) 的禁类数为 \(\nu_\ell=|\{0,2j,N+2j\}\bmod\ell|\)。若某 \(\nu_\ell=\ell\)，三个素数不能同时出现。其余情形 \(\nu_2=1,\ 1\le\nu_3\le2\)，且对 \(\ell\ge5\)，除非 \(\ell\mid\Delta=2jN(N+2j)\)，均有 \(\nu_\ell=3\)。这里 \(j>0\) 确保 \(\Delta\ne0\)。

照第 5 节的平方筛和反演，主项至多 \(Y/G(z)\)，误差至多常数倍
\[
 \left(\sum_{d\le z}\tau_3(d)\right)^2
 \ll z^2\log^4(2z),
\]
其中 \(\tau_3\) 数有序三因子分解，且 \(3^{\omega(d)}\le\tau_3(d)\)。用参考局部数 \(1,2,3,3,\ldots\) 分别对应 \(2,3,5,7,\ldots\)。参考的 \(G_0(z)\asymp(\log z)^3\)，因为把第 5 节的卷积主函数改成 \(\tau_3(n)/n\) 后，卷积商的局部式为 \((1+a(\ell)t)(1-t/\ell)^3\)，非常数项系数皆为 \(O(\ell^{-2})\)（\(\ell\ge5\)）。其在 \(t=1\) 的欧拉乘积收敛到正数，而 \(\sum_{d\le z}\tau_3(d)/d\sim(\log z)^3/6\) 由三次调和求和得到。与第 5 节同样，改变各个局部数给出
\[
 G(z)\gg G_0(z)\prod_{\substack{\ell\ge5\\\ell\mid\Delta}}
       \frac{1-3/\ell}{1-1/\ell}
 \gg \frac{L^3}{(1+\log L)^{2e}} .
\]
最后一步是对 \(\Delta\le(2N)^3\) 用第 8 节的素因子倒数和估计。故每个 \(j\) 的配对损失一致为
\[
 O\!\left(\frac{N(1+\log L)^{2e}}{L^3}+\sqrt N L^4\right)
 =o(N/L^2).
\]
因此在 (7) 的证明中，所有原本由配对数下界认证的中心都还能保留常数倍 \(N/L^2\) 个配对。删除后至多 \(O(J/L)\) 个中心未获 \(T_{A^{(N)}}(M_j)>0.99\) 的保证。由 (1)，其余中心上跳都超过 \(0.60\)。对第 8 节的 \(N_i=1000^i\)，其他批次删去的点都不在 \([0.0025N_i,N_i+2J]\) 中，故该固定集合也违反 \(\mathrm H^\ast_A\)。
