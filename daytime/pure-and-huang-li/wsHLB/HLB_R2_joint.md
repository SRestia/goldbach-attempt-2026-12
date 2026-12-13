# 第二轮合并引理与数量界

## 1. 记号与前提

这里把行列式补证的有标记估计和色散补证的 (E)、(G) 用在同一个和上。特别说明两个删除条件重叠时怎样处理。使用题设 GRH。取
\[
 \beta=0.5001,\quad Q=N^\beta,\quad L=\log N,\quad
 \delta=10^{-5},\quad D=N^{1/2-\delta},\quad
 J_s=\left\lceil C_s\frac{\log L}{\log\log L}\right\rceil,\quad
 z=N^{\delta/(4J_s)},\quad Y=z^{10J_s}=N^{5\delta/2}.
\]
第一轮取过 \(C_s=1000\)。下面可在开始时取充分大的固定 \(C_s\)，使第一轮和色散补证的误差都达到 \(NL^{-10}\)。这仍是第一轮 (B) 的同一归约。若原先已固定了另一组合法 \(D,z\)，则由两次有符号归约，新旧 \(B_q\) 之差的带权绝对值和也是 \(O(NL^{-10})\)。这并不保证两组参数的所有分支能分别互换。

令 \(k=N-n=qd,\ \mathcal Q=\{2\le q\le Q:\mu^2(q)=1,\ (q,N)=1\}\)，并设
\[
 \begin{split}
 \mathcal C&=\{N/L^{400}<n<N:\ n\text{ 为平方自由合数},\
                    z<P^-(n)\le P^+(n)\le N/D\},\\
 H_D(n)&=\sum_{a\mid n,\ a\le D}\mu(a),\\
 F_\pm(n)&=1_{n\in\mathcal C,\ \mu(n)=\pm1}\,H_D(n)\log n,\\
 B_q^\pm[\chi]&=\sum_{q\mid k,\ 1\le k<N} F_\pm(N-k)\mu(k)\chi(k/q),\\
 B_q&=B_q^+[1]+B_q^-[1],\qquad
 \|A\|=\sum_{q\in\mathcal Q}(\log q)|A_q|.
 \end{split}
\]
记 \(M(d)\) 为命中至少 \(K\) 个行列式补证中的素数带，\(U=1-M\)。另记 \(P(d)\) 为至少命中一枚 \(L^{K_0}<p\le z,\ p\nmid N\) 的素数，\(V=1-P\)。这里 \(K,K_0\) 是两个不同的充分大固定整数。因 \(e^{L^\sigma}>L^{K_0}\) 且 \(e^{L^\theta}<z\)，有 \(M\le P\)。

## 2. 同时去除两类有标记项（已证）

有
\[
 \|B^+[P]\|+\|B^+[M]\|+\|B^-[M]\|\ll NL^{-10}.                    \tag{J1}
\]
第一项就是色散补证 (E)。第二项须另证，仅用第一项的集合包含不能推出它。给 \(d\) 指定命中的第一个带 \(i\)，抽出其中一枚 \(p\)，写 \(k=mp\)。对平方自由 \(k\)，有 \(q\mid m\)，而 \(m/q\) 在 \(i\) 之前不能命中，在 \(i\) 之后至少命中 \(K-1\) 个带。令 \(\eta_i(v)\) 表示这两个条件。因 \(p\nmid m\)，在第 \(i\) 带内的选择数为 \(1+\omega_i(m/q)\)。故在 (E) 的证明中，对每个固定 \(i\) 将素数区间换为该带，将 \(m\) 的系数换为
\[
 -1_{(m,N)=1}\mu(m)
 \sum_{\substack{q\mid m\\q\in\mathcal Q}}
 \frac{\alpha_q\eta_i(m/q)}{1+\omega_i(m/q)},\qquad |\alpha_q|\le L.
\]
这仍是与 \(p\) 无关、模至多 \(L\tau(m)\) 的系数。撤去 \(p\nmid m\) 的代价只涉及 \(p^2\mid k,\ p\ge e^{L^\sigma}\)，由固定阶除数矩吸收。其余每一步与 (E) 相同，带数 \(O(\log L)\) 的损失由提高色散精度支付。于是第二项成立。行列式补证给 \(\|B^+[M]+B^-[M]\|\ll NL^{-10}\)，相减得第三项。

因此令
\[
 B^{\rm rem}_q=B_q^+[V]+B_q^-[U],
 \qquad \|B-B^{\rm rem}\|\ll NL^{-10}.                               \tag{J2}
\]
在 (J2) 中保留了余下两个内和之间的抵消。尤其不能把它们分别满足小 \(o\) 当作必要条件。

## 3. 进一步收缩支撑（已证）

以下用色散补证 (G)。去掉 \((n,N)>1\) 的可忽略集合后，将 \(d=s t\)，其中 \(s\) 是全部不超过 \(z\) 的素因子部分，\(P^-(t)>z\)。置
\[
 \mathcal S_+=\{s:P^+(s)\le L^{K_0}\},\qquad
 \mathcal S_-=\{s:P^+(s)\le z,\ U(s)=1\}
\]
（均含 1）。在正号分支，\(V(d)=1\) 当且仅当 \(s\in\mathcal S_+\)，负号分支 \(U(d)=U(s)\)。色散补证推论 4 的 \(s>Y\) 与 \(t\le Y^2\) 截断均可直接使用。令
\[
 W_1=N^{0.5008},\qquad W_0=\sqrt N/Y^4 .
\]
按 \(n\) 是否有一枚 \((z,N^{0.01}]\) 内不整除 \(N\) 的素因子分为 \(i=1,0\)，在 \(F_\varepsilon\) 中加入此指示得到 \(F_{\varepsilon,i}\)。置 \(h=qs\)，并定义
\[
 G_{i,h}(t)=\mu(t)+1_{h\le W_i/Y}
 \sum_{\substack{r\mid t\\r\le\min(W_i/h,\sqrt t)}}(\mu*\mu)(r).
\]
定义新的内和
\[
 C_q=\sum_{\varepsilon\in\{+,-\}}\sum_{i=0,1}
 \sum_{\substack{s\le Y,\ s\in\mathcal S_\varepsilon\\
                 h=qs,\ (h,N)=1,\ \mu^2(h)=1}}\mu(h)
 \sum_{\substack{Y^2<t<N/h\\P^-(t)>z}}
 F_{\varepsilon,i}(N-ht)\,\mu^2(ht)\,G_{i,h}(t).
\]
则
\[
 \|B^{\rm rem}-C\|\ll NL^{-10}.                                       \tag{J3}
\]
理由是 \(\mu(ht)=\mu(h)\mu^2(ht)\mu(t)\)，且附加的 \(U(s)\) 只改变 (G) 中 \(h\) 的系数，其模仍至多 \(L\tau(h)\)。因此 (G) 的任意 \(h\) 权界直接适用。

非零项必须在下表的范围内，另有 \(P^-(t)>z\)。

| 分支 | 必要限制 |
|---|---|
| \(i=1\) | \(P^+(t)\le\max(\sqrt t,ht/W_1)\)，故 \(t\) 是合数。若 \(h\le N^{0.0016}\)，还排除半素数 |
| \(i=0\) | 忽略 \((n,N)>1\) 后，\(\omega(n)\le99\)，且 \(P^+(t)\le\sqrt N\,Y^5\) |

例如 \(i=1\) 时 \(h\le QY<W_1/Y\)。若 \(p\mid t\) 大于表中上界，写 \(t=pu\)，则截断和恰为 \(\sum_{r\mid u}(\mu*\mu)(r)=\mu(u)=-\mu(t)\)，于是 \(G_{i,h}=0\)。这个代数消去使用了改写后的权。不能把被排除的素数 \(t\) 的原始单独贡献宣称为小量。

由第一轮 (IX)、有符号的 (IV)、(J2) 和 (J3)，对足够小的固定 \(\xi>0\) 与 \(X=N^{\xi/\log\log\log N}\)，得到
\[
 \boxed{\quad T=o(N)\quad\Longleftrightarrow\quad
 \sum_{\substack{q\in\mathcal Q\\q>X}}\log q\,|C_q|=o(N).\quad}         \tag{J4}
\]
这里针对选定的 \(\beta=0.5001\)。右侧仍是断点。若只使用 (J2)，也可在 (J4) 中将 \(C_q\) 换为更简单的 \(B_q^{\rm rem}\)。

## 4. 偶数个素因子部分的总量（已证）

(J1) 之外还有一个更小的数量界。记 \(\ell=\log L\)，对任意 \(\mathcal D\subseteq\mathcal Q\)，
\[
 \sum_{q\in\mathcal D}|B^+_q[1]|
 \ll \frac{N\ell^6}{L}\sum_{q\in\mathcal D}\frac1q+NL^{-10},
 \qquad
 \|B^+[1]\|\ll NL\ell^6.                                              \tag{J5}
\]
第一式中 (J1) 的误差可以由 \(\log q\ge\log2\) 转成无权形式。只在已经删掉有标记项之后，才对 \(B^+[V]\) 的内部使用绝对值。

**证明。** 对 \(n<N\) 平方自由，有
\[
 \tau(n)\ll\sum_{\substack{a\mid n\\a\le N^{0.4}}}2^{\omega(a)}.
\]
事实上，设 \(j=\omega(n),\ l=\lfloor j/3\rfloor\)。在均匀选取的 \(l\) 个素因子乘积中，对数期望至多 \(L/3\)，故至少 \(1/6\) 的乘积不超过 \(N^{0.4}\)。且
\(2^l\binom{j}l\gg 2^j\)，例如由 \(\log j!=j\log j-j+O(\log(2j))\) 得左边的指数增长率为 \(\log3-(\log 2)/3>\log2\)。\(j=0\) 直接成立。

固定 \(q\in\mathcal Q\)，求和中每个 \(a\) 满足 \(P^-(a)>z,\ (a,q)=1\)，后者因 \(q\) 与 \(N\) 互素。由 \(a\mid n=N-qd\)，\(d<N/q\) 处于模 \(a\) 的单个类内，长度参数 \(T_0=N/(qa)\ge N^{0.0999}\)。在每个 \(p\le z\) 处禁用 \(p\mid N-qd\)，并在 \(L^{K_0}<p\le z,\ p\nmid N\) 处再禁用 \(p\mid d\)。这些条件在上述类中给出 \(\nu_p\le2\) 个禁用余数，\(\nu_2\le1\)。所需 \(d\) 的数量至多
\[
 \ll T_0\prod_{p\le z}(1-\nu_p/p)
 \ll T_0\,\frac{\log(L^{K_0})}{(\log z)^2}\frac{Nq}{\varphi(Nq)}
 \ll T_0\,\frac{\ell^2}{(\log z)^2}.                                  \tag{J6}
\]
中间一步在 \(p\nmid Nq\) 时用 \(1-2/p\le (1-1/p)^2\)，在 \(p\mid Nq\) 时至多损失一份 \((1-1/p)^{-1}\)。最后一步按 \(p\le L\) 和 \(p>L\) 分开，后者倒数和 \(O(1)\)，前者用第一轮由 GRH 推出的素数定理及分部求和。

为说明 (J6) 的第一个不等式，按第一轮的 \(z^{2^{-j-1}}<p\le z^{2^{-j}}\) 分组。每组取不小于 \(J_s\) 的最小偶数 \(J'\) 作容斥上界，每组截断在整数上非负，因此各组上界可以相乘。每组内 \(\sum\nu_p/p\ll1\)，完整乘积有正常数下界。对独立余数的平均，截断与完整乘积的偏差至多 \(O(1)^{J'+1}/(J'+1)!\)，乘上 \(O(\log L)\) 组后相对误差 \(o(1)\)。实际计数由 CRT 给出同样的长度主项，整数端点总误差至多
\(\sum_{e\le z^{2J'}}2^{\omega(e)}\le N^{\delta/2+o(1)}\)，由 \(T_0\) 的下界吸收。

最后
\[
 \sum_{\substack{a\le N^{0.4},\ \mu^2(a)=1\\P^-(a)>z}}\frac{2^{\omega(a)}}a
 \le\prod_{z<p\le N}(1+2/p)\ll (L/\log z)^2\ll\ell^2.
\]
用 \(|H_D(n)|\le\tau(n)\) 并乘 \(\log n\le L\)，即得
\(|B^+_q[V]|\ll N\ell^6/(qL)\)。求和并用 (J1) 即证 (J5)。

特别地在 \(q\) 的任一二进段中，若对模数再要求 \(P^-(q)>z\)，则偶数分支满足逐模绝对值的 \(o(N)\)。确实，\(q\ge z\) 时，取筛限 \(z_1=\min(z,\exp((\log q)^{1/2}))\) 的初等容斥上界就给出段内倒数和 \(\ll1/\log z_1\)。也可直接在段上端 \(R\ge z\) 使用 \(z_1=\exp(\sqrt{\log R})\)，若它超过 \(z\) 就改为 \(z\)。截断至不小于 \((\log R)^{1/4}\) 的最小偶数，端点代价 \(R^{o(1)}\)，平均误差远小于 \(1/\log z_1\)。故 (J5) 乘 \(\log q\) 的损失之后仍为 \(o(N)\)。

## 5. 在平方根附近也有合格的模数子族（已证）

这次对整个 \(S_q=S_q(\Lambda)\) 与 \(B_q\) 都成立。行列式补证 (1) 蕴含，对于任意固定 \(0<c<1/2\)，若
\[
 \sum_{q\in\mathcal D}\frac{\log q}{\varphi(q)}=o(L^c),
\]
则该族的逐模绝对值和为 \(o(N)\)。可对 (1) 用逐层求和，也可在所有上界中将 \(CNL^{-c}/\varphi(q)\) 扣除，再把正部的总和控制为 \(NL^{-10}\)，因此允许加权。

更具体地，取固定 \(0<\rho<1\) 满足
\[
 \rho(1-\log\rho)<1/2.
\]
例子是 \(\rho=0.18\)。任一二进段 \(R<q\le2R\le 2N^\beta\) 内限 \(q\le N^\beta,\ \omega(q)\le\rho\log L\)，即有某固定 \(\eta>0\) 的界
\[
 \sum_q\log q\,\big(|S_q|+|B_q|\big)\ll N L^{-\eta}.                   \tag{J7}
\]
这里和上述充分条件中都只取合格模数，\(\beta\) 可以是任意固定 \(1/2<\beta<1\)。为证 (J7)，对 \(q\) 的每个素因子 \(p\) 分配 \(\log p\)，写 \(q=pm\)。固定 \(m\) 时
\(\sum_{R/m<p\le2R/m}\log p/(p-1)\ll1\)，由素数定理即可。对 \(m\) 使用正系数 Euler 积，
\[
 \sum_{\substack{m\le N^\beta\\\mu^2(m)=1,\ \omega(m)\le\rho\log L}}
 \frac1{\varphi(m)}
 \le \rho^{-\rho\log L}\prod_{p\le N^\beta}(1+\rho/(p-1))
 \ll L^{\rho(1-\log\rho)}.
\]
选 \(c\) 严格介于此指数和 \(1/2\) 之间，得 (J7)。此结论包括平方根两侧任一固定倍数段上的全部素数模数与固定阶几乎素数模数。它没有覆盖所有模数，也没有把 \(O(L)\) 个二进段的代价消掉。
