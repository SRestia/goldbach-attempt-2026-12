# 第二轮补证　双侧粗糙的必要条件

## 1. 结论与意义（已证，使用 GRH）

取联合补证的参数
\[
 \beta=0.5001,\quad \delta=10^{-5},\quad H=N^\delta,\quad
 Q=N^\beta,\quad z=N^{\delta/(4J_s)},\quad Y=z^{10J_s}.
\]
以下 \(h\le H\) 只取平方自由、与 \(N\) 互素者。记
\[
 G_h=\sum_{n+hp=N,\ n\ge1,\ p\ {\rm prime}}\Lambda(n)\log p,\qquad
 E_h=G_h-\frac N h\,\mathfrak S(Nh),
\]
\[
 \mathfrak S(M)=2\prod_{p>2}(1-(p-1)^{-2})
                       \prod_{\substack{p\mid M\\p>2}}\frac{p-1}{p-2}.
\]
令 \(R_z(v)=1_{P^-(v)>z}\)，含 \(R_z(1)=1\)。对 \(j=0,1\)，定义
\[
 D_{h,j}(F)=
 \sum_{\substack{q\le Q,\ h\mid q\\(q,N)=1}}
 \mu(q)\log^j(q/h)\!
 \sum_{\substack{n<N,\ k=N-n\\q\mid k}}
 F(n)\mu(k)R_z(k/h),
\]
其中 \(\log^0=1\)。则
\[
 \sum_h |D_{h,j}(\Lambda)-j E_h|
 +\sum_h |D_{h,j}(F_B)+j E_h|\ll NL^{-10},                            \tag{D1}
\]
\(F_B=1_{\mathcal C}H_D\log\) 为第一轮合数权，\(C_s\) 固定且充分大。由 \(k/h=(q/h)d\) 可见两个变量都要 \(z\)-粗糙。对 \(h=1,\ j=1\)，结合第一轮 (VIII)，这证明
\[
 \sum_{\substack{q\le Q\\(q,N)=1}}\mu(q)\log q
 \sum_{\substack{q\mid k\\1\le n<N}}F(n)\mu(k)(1-R_z(k))
 \ll NL^{-10},\qquad F=\Lambda,\ F_B.                                 \tag{D2}
\]
这里保留 \(q\) 之间的符号抵消。即使 \(z\) 远大于行列式补证的所有带上端，(D2) 仍成立。此处特殊符号不可替换成任意对偶符号。

第一轮 §5.5 还给出 \(T=o(N)\) 的必要条件
\[
 \sum_h w_h |E_h|=o(N),\quad
 w_h\ge0,\qquad
 \sup_{\substack{q\le Q\\\mu^2(q)=1}}\sum_{h\mid q,\ h\le H}w_h\le1.
\]
因而 (D1) 允许将这里的 \(E_h\) 换为 \(D_{h,1}(F_B)\)，包括单独的 \(h=1\)。没有从这些特殊测试恢复全部列的绝对值。

## 2. 全部除数和及大尾

令 \(k=N-n\)。以下可忽略 \((k,N)>1,\ \Lambda(n)>0\) 的项，因为 \(n\) 必为 \(N\) 的一个素因子幂，总共 \(O(L^2)\) 个，所有除数权重数合计 \(N^{o(1)}\)。对 \(h\mid k\)，
\[
 \mu(k)\sum_{h\mid q\mid k}\mu(q)\log^j(q/h)
 =\mu^2(k)
 \begin{cases}1_{k=h}&j=0,\\ \Lambda(k/h)&j=1.\end{cases}
\]
换 \(d=k/q\) 即得。于是乘上 \(R_z(k/h)\) 后，全部除数的和对 \(j=1\) 给出 \(G_h\) 加上去掉 \(p\le z\) 及 \(p\mid h\) 的误差，合计 \(\ll H(z+L)L^2\)。真素数幂被平方自由条件排除。\(j=0\) 的全和合计至多 \(HL\)。

剩余须算 \(q>Q\) 的贡献，为
\[
 \sum_{1\le n<N}\Lambda(n)\mu^2(k)R_z(k/h)
 \sum_{\substack{hd\mid k\\d<k/Q}}\mu(d)\log^j\big(k/(hd)\big),           \tag{D3}
\]
仅在 \(h\mid k\) 时取项。可先令 \((d,hN)=1,\ R_z(d)=1\)。把 \(R_z(k/h)\) 展开为 \(\sum_{\ell\mid k/h,\ P^+(\ell)\le z}\mu(\ell)\)，可先加 \((\ell,h d N)=1\)，因 \(\mu^2(k)\) 仍在且 \(d\) 粗糙。把 \(\ell\) 截到 \(Y=N^{5\delta/2}\)，用色散补证第 5 节的 Rankin 界，截错时整个 \(k\) 的光滑部分超过 \(Y\)，将 \(C_s\) 取大后，除数矩吸收所有重数，合计 \(O(NL^{-12})\)。再把 \(\mu^2(k)=\sum_{b^2\mid k}\mu(b)\) 截至 \(b\le N^\delta\)，由平方因子尾得到 \(O(N^{1-\delta+o(1)})\)。非互素项同前。

对模 \([hd\ell,b^2]\)，应用第一轮 §5.1 的 GRH 及分部求和，始终保留 \(n<N-Qd\)。所有 \(h\) 的误差绝对值合计
\[
 \ll H(N/Q)YN^\delta N^{1/2+o(1)}=N^{0.999945+o(1)}.
\]
主项先对 \(b\) 延拓，用第一轮 §5.3 对 \(v=hd\ell\) 的 \([v,b^2]\) 估计及 \(\tau(v)^2\) 的重数，有幂次节省。此时固定 \(h,d,\ell\) 的绝对主项系数至多 \(1/(hd\ell)\)，因为对 \(b\) 已完成有符号求和，每个 \(p\mid hd\ell\) 给 \(1/p\) 而其余局部因子不超过 1。故对 \(\ell\) 的延拓也由同一个光滑尾界控制。

## 3. 欧拉因子及移动端点

记 \(c_p=1-1/(p(p-1))\)。固定 \(h\) 的尾主项变成
\[
 \int_Q^N\sum_{d<x/Q}a_{d,h}\log^j(x/(hd))\,dx,
\]
\[
 a_{d,h}=\frac{\mu(d)R_z(d)1_{(d,hN)=1}}{hd}
 \prod_{\substack{p\le z\\p\nmid hN}}\left(1-\frac1{p-1}\right)
 \prod_{\substack{p>z\\p\nmid hNd}} c_p .
\]
因为对 \(p\le z,\ p\nmid hN\)，在 \(b\) 上求和之后，\(\ell\) 的两种选择给 \(c_p-1/p=1-1/(p-1)\)。于是
\[
 \sum_d a_{d,h}d^{-s}=\frac{G_{h,z}(s)}{h\,\zeta(1+s)}.
\]
\(G_{h,z}\) 的局部因子按 \(p\mid hN\)、\(p\nmid hN,\ p\le z\) 和其余三种情形依次为
\[
 (1-p^{-1-s})^{-1},\qquad
 \frac{1-1/(p-1)}{1-p^{-1-s}},\qquad
 1-\frac{1}{p(p-1)(1-p^{-1-s})}.
\]
在 \(s=0\) 时，后两个值相同，均为 \(1-1/(p-1)^2\)。故 \(G_{h,z}(0)=\mathfrak S(Nh)\)。

取 \(\sigma_*=(\log\log L)/(2\log z)\)。若 \(G_{h,z}=\sum_l g(l)l^{-s}\)，则
\(\sum_l|g(l)|l^{\sigma_*}\ll L^{O(1)}\)。
对 \(p\le z\) 用色散补证 (Z) 中 \(\sum_{p\le z}p^{-1+\sigma_*}\ll\log L\)，对 \(p\mid hN,\ p>z\) 用至多 \(O(L)\) 个因子的平凡界，其余绝对收敛。卷积 \(\mu(v)/v\) 和第一轮 §1.1 的 RH 尾界，得
\[
 \left|\sum_{d\ge T}a_{d,h}\log^i d\right|
 \ll h^{-1}L^{O(1)}T^{-\sigma_*/2},\qquad i=0,1,\quad T\ge1 .
\]
具体地，内尾对 \(v\ge T/l\) 可用 \(O((T/l)^{-\sigma_*/2})\)，对 \(\log l\) 用 \(O(\sigma_*^{-1}l^{\sigma_*/2})\)。因此 \(s=0\) 的值和导数给出
\[
 \sum_d a_{d,h}=0,\qquad \sum_d a_{d,h}\log d=-\mathfrak S(Nh)/h.
\]
在积分中把 \(d\) 延到无穷的总误差
\(\ll NL^{O(1)}(N/Q)^{-\sigma_*/2}\)
由 \(J_s\) 的选取小于 \(NL^{-12}\)。补足长度 \(Q\) 的代价为 \(N^{\beta+o(1)}\)。故 (D3) 的主项为 \(j N\mathfrak S(Nh)/h\)，按 \(h\) 的误差绝对值和可控。由全和减去大尾，证明 (D1) 的 \(\Lambda\) 部分。

## 4. 回到 B 与所需精度

对 \(D_{h,j}(\Lambda+F_B)\) 先取任意 \(h\) 的对偶符号。第一轮 (III)–(IV) 的例外仍可逐项删除，额外的 \(h\) 计数使 \(k\) 的重数至多 \(\tau(k)^2\)，按矩阵补证 §2 的 \(L^{130}\sqrt{N|E|}\) 界足够。用 \(R_z H_D\log\) 代替该和后，仍可略去 \((k,N)>1\) 的内变量，因为此时 \(n\) 被 \(N\) 的某个 \(>z\) 的素因子整除。将 \(R_z(k/h)\) 如 §2 截至 \(\ell\le Y\)，先限 \((\ell,N)=1\)。再在 \(n\) 上截断 \(R_z(n)\)，模数成为 \([q,h\ell]\le QY\)，与 \(N\) 互素。每个新模数的表示数至多固定阶除数函数，短除数权支持不超过 \(N^{1/2-\delta/2}\)。应用第一轮 (I) 得幂次节省。于是 \(D_{h,j}(F_B)\) 取相反符号，证明 (D1)。用第一轮 (VIII) 以及 \(\|S+B\|\) 即得 (D2)。

这个特殊方向的绝对数量尺度也有区别。例如对 \(h=1\)，
\[
 \sum_{\substack{q\le Q\\(q,N)=1}}\mu^2(q)\log q
 \sum_{q\mid k}\Lambda(n)\mu^2(k)R_z(k)
 \ll N\,\frac N{\varphi(N)}\left(\frac L{\log z}\right)^2
 \ll N(\log L)^3 .                                                     \tag{D4}
\]
对固定 \(z\)-粗糙 \(q\)，如行列式补证第 9 节，在 \(d<N/q\) 上筛 \(N-qd\) 为大于 \((N/q)^{1/64}\) 的素数及 \(P^-(d)>z\)。有 \(z<(N/q)^{1/64}\)；当 \(p\le z,\ p\mid N\) 时两个禁类重合，总代价至多 \(N/\varphi(N)\)。故加上素数的对数权后，计数上界为
\(O(N^2/(\varphi(N)\varphi(q)\log z))\)，较小素数与筛误差可吸收，真素数幂统一删除。最后
\(\sum_{q\le Q,\ P^-(q)>z}\mu^2(q)/\varphi(q)\le\prod_{z<p\le Q}(1+1/(p-1))\ll L/\log z\)。
这只说明双粗糙版本所需的额外抵消比全逐项绝对值的对数代价小得多。它仍未给出 \(o(N)\)，也没有改变全体模数的任意符号目标。
