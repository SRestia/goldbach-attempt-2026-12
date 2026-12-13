# 第二轮补证　最终余项逐项取模的确切对数指数

## 1. 结论（已证，使用 GRH）

沿用联合补证 §§1–3，特别取 \(\beta=0.5001,\ \delta=10^{-5}\)，\(L=\log N\)，\(X=N^{\xi/\log\log\log N}\)。记带系统的素数并集为 \(\mathcal P\)，分带为 \(\mathcal P_j\)，带数 \(m\asymp\log L\)，
\[
 \sum_{p\in\mathcal P_j}1/p=\log b+o(1),\qquad
 \sum_{p\in\mathcal P}1/p=c_0\log L+O(1),\qquad c_0<1/2.
\]
这里 \(b>1\) 为固定带宽，所有带素数都不整除 \(N\)，下限至少为 \(f=e^{L^\sigma}\)，上限至多为 \(e^{L^\theta}\)，\(\sigma>0,\theta<1/2\)。令 \(K\) 为联合补证所用的固定命中带数，\(U(d)=1\) 表示命中带数小于 \(K\)。

对 (J4) 左侧待估的相关和，具体说，对其右侧含 \(C_q\) 的量，将**最内层每个整数 \(t\) 的项分别取模**，记所得为
\[
 \mathcal A_C=
 \sum_{\substack{q\in\mathcal Q\\q>X}}\log q
 \sum_{\varepsilon=\pm}\sum_{i=0,1}
 \sum_{\substack{s\le Y,\ s\in\mathcal S_\varepsilon\\
                 h=qs,\ (h,N)=1,\ \mu^2(h)=1}}
 \sum_{\substack{Y^2<t<N/h\\P^-(t)>z}}
 |F_{\varepsilon,i}(N-ht)|\,\mu^2(ht)\,|G_{i,h}(t)|.
\]
这里在取模前**已完成** \(H_D\) 内的除数配对以及 \(G\) 中的卷积修正。则对每个充分大偶数 \(N\) 都有
\[
 N L^{2-c_0}(\log L)^{K-1}\frac{\varphi(N)}{N}
 \ \ll\ \mathcal A_C\ \le\ N L^{2-c_0+o(1)} .                           \tag{A1}
\]
因 \(N/\varphi(N)\ll\log L\)，这确定了对数指数 \(2-c_0\)。下界只需负号分支 \(i=0\) 的一小部分。类似地，对素数权定义
\[
 \mathcal A_\Lambda=
 \sum_{\substack{q\in\mathcal Q\\q>X}}\log q
 \sum_{\substack{1\le n<N\\q\mid N-n}}
 \Lambda(n)\mu^2(N-n)U((N-n)/q).
\]
则
\[
 N L^{2-c_0}(\log L)^{K-1}\frac{\varphi(N)}N
 \ \ll\ \mathcal A_\Lambda\ \ll\ N L^{2-c_0}(\log L)^{K-1}.              \tag{A2}
\]
这些下界都不适用于逐模取绝对值的原和。

## 2. 下界所用的真实合数和模数

只看
\[
 N^{0.49989}<q\le N^{0.49993},\quad(q,N)=1,\quad\mu^2(q)=1.              \tag{A3}
\]
在 (A1) 中取 \(N/4<n\le N/2\)，且 \(n=p_1p_2p_3\)，三个不同的素数依次在
\[
 (N^{0.26},N^{0.27}],\qquad (N^{0.30},N^{0.31}],\qquad
 (N^{0.40},N^{0.45}]
\]
内。称此集为 \(\mathcal V\)。它有唯一的这种有序分解，属于 \(\mathcal C\)。各素因子小于 \(D\)，两两乘积大于 \(D\)。故 \(\mu(n)=-1,\ H_D(n)=1-3=-2\)，且没有 \((z,N^{0.01}]\) 的素因子，必处于 \(i=0\)。

对于 \(q\mid k=N-n\) 令 \(d=k/q\)，要求 \(\mu^2(k)=1\) 以及 \(U(d)=1\)。当 \((n,N)=1\) 且 \(d\) 的 \(z\)-光滑部分 \(s\le Y\) 时，这是 (A1) 内合法的项。确实 \(s\in\mathcal S_-\)，\(t=d/s>Y^2\)，
\[
 h=qs\ge q>N^{0.499875}=W_0/Y.
\]
因此 \(G_{0,h}(t)=\mu(t)\)，模恰为一。每个这样的 \((q,n)\) 对应一项，贡献 \(2(\log q)\log n\)。

对 \((n,N)>1\) 的删除，由上面三个素因子均超过 \(N^{0.26}\)，至多涉及 \(O(N^{0.74}L)\) 个 \(n\)。每个 \(k\) 的 \(q\) 重数 \(\le\tau(k)\)。若 \(s>Y\)，则 \(k\) 的 \(z\)-光滑部分超过 \(Y\)，色散补证第 5 节的 Rankin 计数和固定阶除数矩给全部代价 \(O(NL^{-10})\)。这些都是内变量的删除，没有排除任何 \(N\)。

在 (A2) 中可用 \(N/4<n\le N/2\) 的素数代替 \(\mathcal V\)，其余只需要 (A3)、平方自由条件与 \(U(d)=1\)。

## 3. 两种源权的等差数列计数

令 \(A(n)\) 为 \(\mathcal V\) 的指示乘 \(\log n\)，或 \(N/4<n\le N/2\) 内素数的指示乘 \(\log n\)。记 \(M_A=\sum A(n)\)，则 \(M_A\asymp N\)。对三素数情形，固定 \(p_1,p_2\)，\(p_3\) 在
\((N/(4p_1p_2),N/(2p_1p_2)]\)
内自动落在指定范围，故由素数定理及前两个素数区间各有正常数倒数质量即得。

对每个 \(l\le N,\ (l,N)=1\)，有
\[
 \sum_{n\equiv N\bmod l} A(n)=
 \frac{M_A}{\varphi(l)}
 +O\left(\frac{N^{0.75}}{\varphi(l)}+N^{1/2+o(1)}\right).              \tag{A4}
\]
对素数这是第一轮 §5.1。对三素数，主特征漏掉的项须有一个 \(p_j\mid l\)，代价 \(O(N^{0.74}L^2)\)。非主特征下分成 \(O(L^3)\) 个二进长方体，保留可能与目标区间相交的那些。若三边量级分别为 \(P_1,P_2,P_3\)，则 \(P_1P_2P_3\asymp N\)。对每个端点用半整数 Perron，实部 \(1/L\)，高度 \(N^{10}\)，分离 \(p_1p_2p_3\) 的大小条件。把 \(\log n\) 拆为三个对数之和。对任意非主 \(\chi\bmod l\)，每个素数多项式满足
\[
 \left|\sum_{p\asymp P_j}\chi(p)p^{-1/L-it}(\log p)^a\right|
 \ll_\epsilon P_j^{1/2+\epsilon} L^2,\qquad |t|\le N^{10},\quad a=0,1,
\]
允许区间截短。由第一轮 §5.1 将 \(-L'/L(w+it,\chi)\) 的 Perron 线移至 \(1/2+\epsilon\)，无极点，删真素数幂并分部求和即可。三个界相乘和 Perron 积分给 \(N^{1/2+o(1)}\)。对特征作正交平均得到 (A4)。

若 \((l,N)>1\)，只要 \(n\equiv N\bmod l\) 就有 \((n,N)>1\)。下节展开的这类项直接用前述稀疏性以及每个 \(k\) 的除数重数界删除。

## 4. 各带占用模式的主项

固定一个禁带并集 \(\mathcal B\subseteq\mathcal P\)。对 (A3) 中某个 \(q\)，计算
\[
 \sum_{q\mid k} A(N-k)\mu^2(k)
 1_{(k/q,\prod_{p\in\mathcal B}p)=1}.
\]
这里及以下 \(1\le k<N\)。展开禁带时，在 \(\mu^2(k)\) 存在的情况下只需使用 \((\rho,q)=1\) 的平方自由禁带乘积 \(\rho\)，因为 \(q\mid k,\ \mu^2(k)=1\) 蕴含 \((k/q,q)=1\)。权为 \(\mu(\rho)\)，条件为 \(q\rho\mid k\)。再展开 \(\mu^2(k)=\sum_{d_0^2\mid k}\mu(d_0)\)。

给出统一的截断误差，以下误差均可对 (A3) 以 \(\log q\) 加权求和。取 \(B_0=N^{0.00001}\)，限制 \(\rho,d_0\le B_0\)。遗漏 \(d_0\) 的 \(k\) 至多 \(O(N/B_0)\) 个。若 \(k\) 有被漏掉的 \(\rho\mid k\)，行列式补证 (17) 对 \(Z=e^{L^{3/4}}\) 给出
\(O(NL^{O(1)}\exp(-0.00001 L^{1/4}))\)
个这样的 \(k\)。各 \(k\) 的重数及权至多为固定阶除数权乘 \(L^{O(1)}\)，故 Cauchy 和除数矩可得任意对数精度。对 (A4) 的模数 \(l=[q\rho,d_0^2]\)，只保留 \((d_0,N)=1\)，其余用第 3 节的末段处理。由 (A4) 的误差第二项，总和至多
\[
 N^{0.49993}B_0^2 N^{1/2+o(1)}=N^{0.99995+o(1)}.
\]
第一项误差可以按全主项的绝对系数之和估计。对 \(v=q\rho\)，有
\[
 \sum_{d_0\ge1}\frac{\mu^2(d_0)}{\varphi([v,d_0^2])}
 \ll \frac1{\varphi(v)}\prod_{p\mid v}(1+1/p)
 \ll \frac{L^{O(1)}}{v}\qquad(v\le NB_0\text{ 或 }v=q\rho\text{ 且 }\rho\text{ 为带乘积}).
\]
这里 \(v\) 平方自由，\(p\nmid v\) 的欧拉因子是 \(1+1/(p(p-1))\)，而 \(p\mid v\) 的因子是 \(1+1/p\)。对任意带乘积，上式用 \(\sum_{p\mid q\rho}1/p=O(\log L)\)。因 \(\sum_\rho 1/\rho\le\prod_{p\in\mathcal P}(1+1/p)\ll L^{O(1)}\)，(A4) 第一项总误差 \(\ll N^{0.75}L^{O(1)}\)。

主项延拓 \(\rho>B_0\) 的代价由同一估计与 (17) 得任意对数精度。对 \(\rho\le B_0\) 的 \(d_0>B_0\) 尾，按 \((v,d_0^2)\) 的约数求和，如第一轮 §5.3，使用
\[
 \sum_{v\le N}\frac{\tau(v)}{\varphi([v,d_0^2])}
 \ll_\epsilon (Nd_0)^\epsilon\frac{\tau(d_0^2)\log(2N)}{d_0^2}.
\]
选 \(\epsilon\) 足够小也有幂次节省。因而禁带条件的主项可以使用无限和，并精确化为
\[
 \begin{split}
 &M_A\sum_{\substack{\rho\mid\prod_{p\in\mathcal B}p\\(\rho,q)=1}}
 \mu(\rho)\sum_{(d_0,N)=1}
 \frac{\mu(d_0)}{\varphi([q\rho,d_0^2])}\\
 &\qquad =
 \frac{M_A}{q}\prod_{p\nmid qN}c_p
 \prod_{\substack{p\in\mathcal B\\p\nmid q}}\left(1-\frac1{pc_p}\right),
 \qquad c_p=1-\frac1{p(p-1)} .                                         \tag{A5}
 \end{split}
\]
这用到 \(p\mid q\rho\) 处 \(1/(p-1)-1/(p(p-1))=1/p\)。因 \(2\mid N\)，首个乘积有正常数下界。

置
\[
 v_j(q)=\prod_{\substack{p\in\mathcal P_j\\p\nmid q}}(1-1/(pc_p)).
\]
一致地 \(v_j(q)=b^{-1}+o(1)\)，\(\prod_j v_j(q)\asymp L^{-c_0}\)，因被 \(q\) 占去的素数的倒数和至多 \(O(L/f)\)。指定恰好 \(K-1\) 个非空带 \(I\)，用 (A5) 对这些带作容斥，所得主项为
\[
 \frac{M_A}{q}\prod_{p\nmid qN}c_p\prod_j v_j(q)
                     \prod_{i\in I}\big(v_i(q)^{-1}-1\big).
\]
各因子为正。对所有 \(\binom m{K-1}\) 个互斥模式求和，得到至少
\(\gg (N/q)L^{-c_0}(\log L)^{K-1}\)
的主项。误差合计仍有任意对数精度，因为只用 \(O_K((\log L)^{K-1})\) 次禁带估计。最后按第一轮 §7.2 的平方自由互素计数，
\[
 \sum_{q\ {\rm 满足}\ (A3)}\frac{\log q}q\gg L^2\,\frac{\varphi(N)}N.
\]
这同时证明 (A1) 和 (A2) 的下界。

## 5. 上界与含义

对 (A2)，行列式补证第 9 节只需选出恰好 \(K-1\) 个允许带，较少的实际命中带可任意补足。选择数 \(O_K((\log L)^{K-1})\)，禁带倒数质量仍为 \(c_0\log L+O_K(1)\)。保留原指数 \(c_0\) 和这个选择数，再求和，即得上界。

对 (A1)，一个 \(q,n\) 至多有一种合法的 \(s,t\) 分解，且 \(U(d)=1\) 在两分支都成立。因 \(t,n\) 都是 \(z\)-粗糙的平方自由数，
\[
 |H_D(n)|\le 2^{L/\log z}=L^{o(1)},\qquad
 |G_{i,h}(t)|\le1+3^{L/\log z}=L^{o(1)}.
\]
对第一个不等式直接数除数，对第二个用 \(c(r)=(-2)^{\omega(r)}\) 于平方自由 \(r\)。故固定 \(q\) 只需数满足 \(P^-(N-qd)>z,\ U(d)=1\) 的 \(d<N/q\)。按联合补证 (J6) 的双重禁类筛，第一类在 \(p\le z,\ p\nmid q\) 时排除 \(N-qd\equiv0\bmod p\)，第二类在所有禁带素数上排除 \(d\equiv0\bmod p\)，两类同时出现时不重合。取 \(a=1\)，求和所有允许带的选择，该计数
\[
 \ll_K\frac{N}{\varphi(q)\log z}\,L^{-c_0}(\log L)^{K-1}.
\]
乘回 \(\log n\le L\)，用 \(L/\log z=O(\log L)\)、\(\sum_{q\le Q}\log q/\varphi(q)\ll L^2\)，得 (A1) 的上界。

结论是，对任何这一类固定带的参数，第二轮新余项本身若逐项取模，就在每个大偶数 \(N\) 上仍有 \(N L^{2-c_0+o(1)}\) 的质量。这里的三素数下界已经在 \(W_0/Y<q<\sqrt N\) 内，完全避开小模数。故仅证更多带外计数上界、忽略真实的符号抵消，无法使该归约闭合。这一结论没有排除通过进一步有符号恒等式或者直接的相关估计来缩小余项。

## 6. 全范围未标记质量的渐近式与所需的相对精度（已证）

这里加强 (A2)。令
\[
 c_p=1-\frac1{p(p-1)},\quad
 \mathcal L_N=\frac{\varphi(N)}N\prod_{p\nmid N}(1-2/p^2),\quad
 \mathcal V_N=\prod_{p\in\mathcal P}(1+1/(pc_p))^{-1}
               \frac{((b-1)m)^{K-1}}{(K-1)!}.
\]
则 \(\mathcal V_N\asymp L^{-c_0}(\log L)^{K-1}\)，并有
\[
 \boxed{\quad
 \mathcal A_\Lambda\sim \frac{\beta^2}{2}\,N L^2\,\mathcal L_N\mathcal V_N .
 \quad}                                                               \tag{A6}
\]
去掉 \(q>X\) 的要求也成立。本节只用 \(1/2<\beta<1\) 固定，\(X=N^{\xi/\log\log\log N}\) 或 1。未对 \(N\) 作平均。

### 6.1 为何可以贴近平方根

置 \(R_-=\sqrt N\exp(-L^{9/10}),\ R_+=\sqrt N\exp(L^{9/10})\)，\(B_1=\exp(L^{4/5})\)。过渡区间 \(R_-<q\le R_+\) 按第 5 节所用的逐模上界筛贡献
\[
 \ll N L^{1+9/10-c_0}(\log L)^{K-1}+N^{1/2+o(1)},
\]
因为每个二进段 \(\sum 1/\varphi(q)\ll1\)。这比 (A6) 主项小 \(o(1)\) 倍，因 \(N/\varphi(N)\ll\log L\)。同一理由 \(q\le\exp(L^{9/10})\) 的贡献可忽略。设 \(X_0=\max(X,\exp(L^{9/10}))\)。

对 \(X_0<q\le R_-\)，用 §4 的 (A5)，源权改为全区间 \(\Lambda(n)\)，将 \(B_0\) 换成 \(B_1\)。此处仅对素数侧用 GRH，取误差 \(O(\sqrt N L^4)\)，由 Fourier 补证 §2.1 对 \(-L'/L\) 的证明以及主特征的极点项得到。故全部分布误差至多
\[
 \ll R_- B_1^2 \sqrt N L^{O(1)}\ll_A NL^{-A}.
\]
这里已支付任意固定次 \(\log L\) 的模式开销。带乘积 \(\rho>B_1\) 的倒数尾用 (17)，上界为
\(L^{O(1)}e^{-L^{1/20}}\)，相应的整数项误差用除数矩即可。平方因子尾也用固定阶除数矩。为使主项的平方因子延拓不依赖笼统的 \(N^{o(1)}\)，对 \(d_0>B_1\) 明写
\[
 \sum_{v\le N}\frac{\tau(v)}{\varphi([v,d_0^2])}
 \ll\frac{\log(2Nd_0)L^2}{d_0^2}
       \sum_{l\mid d_0^2}\tau(l).
\]
这是因为 \([v,d_0^2]^{-1}=(v,d_0^2)/(vd_0^2)\)，将分子上界为 \(\sum_{l\mid v,l\mid d_0^2}l\)，再用 \(\tau(lj)\le\tau(l)\tau(j)\)。\(d_0\) 尾合计 \(\ll L^{O(1)}B_1^{-1/2}\)，可用 \(\sum_{l\mid d_0^2}\tau(l)\le\tau(d_0)^4\)。这些估计也允许在行列式补证 §11 的 (23) 中把 \(N^\alpha\) 换成 \(R_+\)，\(A_1\) 换成 \(B_1\)。当时 \(v\le N/R_+=R_-\)，GRH 误差至多 \(R_-B_1\sqrt N L^{O(1)}\)。所有截断误差都是任意对数精度。

### 6.2 两段的同一主因子

下段 (A5) 中，固定 \(q\) 的主因子为
\[
 \frac Nq C_N\prod_{p\mid q}c_p^{-1},\qquad
 C_N=\prod_{p\nmid N}c_p .
\]
要求占用少于 \(K\) 个带时，另乘
\[
 \prod_j v_j(q)
 \sum_{j=0}^{K-1}\ \sum_{|I|=j}\prod_{i\in I}(v_i(q)^{-1}-1)
  =(1+o(1))\mathcal V_N
\]
且一致于 \(q\)。因为 \(v_i(q)^{-1}=b+o(1)\)，最高次数 \(K-1\) 主导。同时
\[
 \prod_j v_j(q)=
 (1+O(L/f))\prod_{p\in\mathcal P}(1+1/(pc_p))^{-1}
\]
由 \(\sum_{p\in\mathcal P}1/p^2\ll1/f\) 和 \(\sum_{p\mid q,\ p\in\mathcal P}1/p\ll L/f\) 得到。

用行列式补证 §11 的 \(g_+\) 卷积证明，取禁带集为空，对 \(X_0\le t\le R_-\) 有
\[
 C_N\sum_{q\le t,\ (q,N)=1}\mu^2(q)\prod_{p\mid q}c_p^{-1}
 = t\mathcal L_N+ O_A(t L^{-A}).
\]
该证明只需 \(t^{-L^{-\theta}/2}\) 吸收任意对数幂，在这里由 \(t\ge\exp(L^{9/10})\) 成立。对 \(\log q/q\) 分部求和，得到下段主项
\[
 (1+o(1))\frac{N\mathcal L_N\mathcal V_N}{2}
             \big((\log R_-)^2-(\log X_0)^2\big).
\]
上段由已核实端点的行列式补证 §11 得
\[
 (1+o(1))\frac{N\mathcal L_N\mathcal V_N}{2}
                  \big(\beta^2L^2-(\log R_+)^2\big).
\]
因 \(\log X_0=o(L)\)，两段相加即得 (A6)。这里端点附近的 \(o(1)\) 是相对误差，未将其当作 \(o(N)\) 的绝对误差。

### 6.3 精确断点的概率表述

将行列式补证 §11 的 \(P_q^\pm\) 定义扩展至全部 \(X<q\le Q\)。令
\[
 \pi_q=\frac{(\log q)(P_q^++P_q^-)}{\mathcal A_\Lambda},
 \qquad \delta_q=\frac{P_q^+-P_q^-}{P_q^++P_q^-}
\]
只取平方自由且与 \(N\) 互素的模数，分母为零时规定 \(\delta_q=0\)。由 (A6)、有标记项消去及第一轮 (IX)，原估计等价于
\[
 \boxed{\displaystyle
 \sum_q \pi_q|\delta_q|=
 o\left(\frac N{\varphi(N)}
          \frac{L^{c_0-2}}{(\log L)^{K-1}}\right).
 }                                                                     \tag{A7}
\]
这是真实 \(\Lambda\) 上没有减去均值的逐模正负失衡。已证的直接上界为 1，对固定大模数指数区间去掉 \(\delta_q\) 外层绝对值后有任意对数精度。式 (A7) 显示了从后者到目标所缺少的精度。
