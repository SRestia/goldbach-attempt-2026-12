# 短窗口内逐边相对比较和定量均方

本文沿用 r2_cut.md 的记号和第 2、3、4、8 节的基本估计。在任务书给定的 GRH 下，进一步改进其第 8 节的定量结论。没有使用外部资料。

## 1　结论

记 \(L=\log N,\ L^4=o(J),\ J\le L^8\)，
\[
 D=[-2J,2J]\cap\mathbb Z,\quad H=4J+1,\quad
 \rho=\min(H/L^4,L),\quad t=\log\rho .
\]
固定 \(0<\varepsilon<1/4\)。取 \(I=[\varepsilon N/8,\varepsilon N/4]\cap\mathbb Z\)，\(P(n)=1_{n\ \mathrm{prime}}\log n\)。定义
\[
 U_h(x)=P(x+h),\quad V_k(x)=P(N-x+k),\quad
 A(h,k)=\mathbb E_{x\in I}U_h(x)V_k(x),\quad B(h,k)=\mathfrak S(N+h+k).
\]
所有平均均为有限集上的均匀平均。\(h,k\) 取遍 \(D\)。这里 \(\mathfrak S\) 在奇数上为零。充分大时 \(B=0\) 也有 \(A=0\)，下式商按零计。则
\[
 \boxed{\displaystyle \mathbb E_{h,k}\frac{(A-B)^2}{B}
       \ll_\varepsilon\frac{\log(2t)}t.}                          \tag{1}
\]
由此，对每个充分大偶数 \(N\)，在 \(M=N+2j,\ 1\le j\le J\) 中，除至多
\[
 O_\varepsilon\!\left(J\frac{\log(2t)}t\right)
\]
个中心外，都有 \(\gg_\varepsilon N/L^2\) 个配对且小端小于 \(\varepsilon N/2\)。确实，每个 \(2j\) 有至少 \(H/2\) 个 \((h,k)\) 满足 \(h+k=2j\)。只要有一个位置 \(A\ge C_2\) 就有上述配对数保证。否则该中心每个位置都有 \(B\ge2C_2,\ (A-B)^2/B\ge C_2/2\)。

当 \(J\ge L^{4+\sigma}\) 且 \(\sigma>0\) 固定时，例外比例为 \(O_{\sigma,\varepsilon}(\log\log L/\log L)\)。当 \(J/L^4\) 任意慢地趋于无穷时，(1) 同样给出趋零比例。

## 2　矩形估计的使用范围

记 \(a(x)=\mathbb E_h U_h(x)\)、\(b(x)=\mathbb E_k V_k(x)\)。取一个足够大的绝对常数 \(C\) 使 \(A\le C B\)，这由 r2_cut.md (11) 在两条线性式时得到，误差可吸收到 \(B\ge 2C_2\) 中。令
\[
 G=(A-B)/(CB) \quad(B>0),\qquad G=0\quad(B=0).
\]
因此 \(|G|\le1\)。记 \(\|G\|_\square\) 为所有行、列子集所成的矩形上 \(|\mathbb E_{h,k}1_S(h)1_T(k)G(h,k)|\) 的最大值。需要
\[
 \|a-1\|_2+\|b-1\|_2+
 \|G\|_\square+|\mathbb E_{h,k}GB|
 \ll_\varepsilon \rho^{-1/10}=:\delta .                         \tag{2}
\]
这里 \(\delta\) 可包含足够大的固定常数。

核对 (2)。用 r2_cut.md (7) 的局部能量估计，取模型截断 \(R=\lfloor L\rfloor\) 如该文 8.1 节。在任意 \(1/H\) 小弧上，已除以 \(N\) 的平方积分
\[
 \ll_\varepsilon L^2/\sqrt H+L^4/H+L^{-3/2}+O_\varepsilon(L^{-10})
 \ll_\varepsilon \rho^{-1/2}.
\]
截断的分数最小间距 \(L^{-2}\) 远大于 \(1/H\)，近弧和远弧中多出的几何和至多 \(O(R^3+RH)\)，所以除以 \(N\) 后的误差满足上述精度。对所有模至多一的移位系数，真值平均与模型平均的二范数差为 \(O_\varepsilon(\rho^{-1/4})\)。先用全一系数得 \(a-1,b-1\) 的二范数界，再对任意系数用 \(U,V\) 非负。模型平均的异频项为 \(O(R^4/|I|)\)，奇异级数平均尾界 \(O(R^{-1/2}+L/H)\)。因此 \(A-B\) 对所有分离变量、各因子模不超过一的检验均有 \(O_\varepsilon(\rho^{-1/4})\) 的误差。

为在 \(\rho\) 增长很慢时仍能除以 \(B\)，在逆权中取 \(R'=\lfloor\rho\rfloor\)，即用
\[
 \frac{1_{2\mid m}}{2C_2}\prod_{\substack{2<\ell\le R'\\\ell\mid m}}
                       (1-1/(\ell-1)),\qquad m=N+h+k.
\]
它与逆权之差的平方均值为 \(O(1/R'+\log L/H)\)。由于 \(\mathbb E B^2\ll1\) 且 \(|A-B|\le (C+1)B\)，置换只造成 \(O(\rho^{-1/2})\) 的平均绝对误差。展开后的分离变量系数绝对值之和为 \(O((1+\log R')^3)\)。由此得 \(\|G\|_\square\ll_\varepsilon \rho^{-1/4}(1+\log\rho)^3\)。最后 \(\mathbb E GB=\mathbb E(A-B)/C\)，这证明 (2)。

## 3　随 \(r\) 增长的抽样上界

设 \(2\le r\le\log L,\ m=2r\)，均匀独立抽取 \(r\) 个 \(h_i\) 和 \(r\) 个 \(k_j\)，记为 \(\mathbb E_0\)。记 \(\mathcal D\) 为两组内部各自无重复的事件。下式对移位组的任意非负函数 \(F\) 一致成立。
\[
 \mathbb E_x\mathbb E_0\,1_{\mathcal D}F
       \prod_i U_{h_i}(x)\prod_j V_{k_j}(x)
 \ \le\ \exp(O(r\log(2r)))\,(\mathbb E_0 F^2)^{1/2}.              \tag{3}
\]
证明分两段。写 \(T=\log L\)。若 \(r\ge T^{1/4}\)，r2_cut.md 8.2 节的直接筛给出逐组上界 \(\exp(O(m\log(2T)))\)。证明对 \(m\le2T\) 一致，因筛余项仍为 \(O_\varepsilon(N^{-1/2}\exp(O(m\log L)))=o(1)\)，且判别式的对数仍至多为 \(O(m^2 L)\)。此时 \(\log(2T)=O(\log(2r))\)，再用柯西即得。

若 \(r<T^{1/4}\)，要保留根组的奇异乘积 \(\mathcal S(\mathbf z)\)。同样取平方筛界 \(z=N^{1/4}\)，小素数界 \(y=N^{1/(32m)}\)。按概率 \(\nu_\ell/\ell\) 独立选入 \(\ell\le y\)。由 \(\mathbb E\log d\le L/16\)，得到
\[
 G_{\rm sieve}(z)\ge\tfrac34\prod_{\ell\le y}(1-\nu_\ell/\ell)^{-1}
 \ \gg\ (\log y)^m/\mathcal S(\mathbf z).
\]
这里若有局部障碍则直接把抽样权计为零。最后一步因 \(\prod_{\ell\le y}(1-1/\ell)^{-1}\ge\log y\)，且 \(\ell>y\) 时局部奇异因子至少为 \((1-m/\ell)(1-1/\ell)^{-m}\)，尾积下界为 \(\exp(-O(m^2/y))\)。所以逐组筛上界为 \(\exp(O(m\log(2m)))\,\mathcal S(\mathbf z)+o(1)\)，余项如前一致。

此时 r2_cut.md 第 4.2 节的二阶矩证明也对 \(m\le 2T^{1/4}\) 一致。具体地，\(\ell\le m^4\) 贡献 \(\exp(O(m\log(2m)))\)，\(\ell>H\) 对单对差的 Hölder 幂的对数至多 \(O(m^2 L/(H\log H))=o(1)\)。中间素数的整除展开额外项为
\[
 H^{-1}\prod_{\ell\le H}(1+C' m^2/\ell)
 \le \exp(-\log H+O(m^2\log\log H))=o(1)
\]
因为 \(\log H\asymp T\)。主项 \(\prod_{\ell>m^4}(1+C'm^2/\ell^2)\) 绝对有界。因此 \(\mathbb E_0 1_\mathcal D\mathcal S^2\le\exp(O(m\log(2m)))\)，由柯西得 (3)。整个证明没有让固定维度的筛渐近常数随意依赖 \(r\)。

## 4　每条边只付与之相邻的因子

固定 \(s=1/4\)，记 \(W=1+sG\)，有 \(3/4\le W\le5/4\)。对二部图 \(K_{r,r}\) 的任意边集合 \(E\)，记 \(Z_E=\mathbb E_0\prod_{ij\in E}W(h_i,k_j)\)。移除其中一条边 \(ij\)，固定其余顶点变量。与这条边无关的乘积记为 \(C_0\ge0\)，其余因子分为仅依赖 \(h_i\) 和仅依赖 \(k_j\) 的两组，共至多 \(2r-2\) 个。故由割范数的分层积分形式，
\[
 |Z_E-Z_{E\setminus\{ij\}}|
 \le s\delta(5/4)^{2r}\mathbb E_0 C_0,\qquad
 Z_{E\setminus\{ij\}}\ge(3/4)^{2r}\mathbb E_0 C_0 .
\]
逐边取相对上界得到
\[
 Z_{K_{r,r}}\le\exp\{s r^2\delta(5/3)^{2r}\}.                    \tag{4}
\]
取 \(r=\lfloor t/100\rfloor\)，则 \(2\le r\le\log L\) 对充分大 \(N\) 成立，且 (4) 的指数趋于零。这一步保留所有不相邻边的共同因子。

## 5　用对数和凸性得到均方

记 \(X_0=\{x:a(x),b(x)\in[1/2,2]\}\)。在 \(X_0\) 中按各自的概率 \(U_h/(Ha),V_k/(Hb)\) 各独立抽 \(r\) 个移位。记在均匀 \(x\) 下只保留 \(X_0\) 和 \(\mathcal D\) 的这个测度为 \(\nu\)，总质量 \(m_0\)。由 (2) 和移位的最大概率至多 \(4L/H\)，有 \(1-m_0=O_\varepsilon(\delta^2+r^2L/H)=o(1)\)。取
\[
 F=\prod_{i,j}W(h_i,k_j)^{1/2}.
\]
由 (3)、(4) 和归一化损失至多 \(4^r\)，
\[
 \int F\,d\nu\le\exp(O(r\log(2r))).
\]
对 \(\nu/m_0\) 用 Jensen 不等式，得 \(\int\log F\,d\nu\ll r\log(2r)\)。

另一方面，\(\log W\) 一致有界。补回重复移位在每条边上代价 \(O(r^2L/H)\)。在 \(X_0\) 上将归一化平均改为未归一化平均，每条边代价至多常数乘 \(\mathbb E_x |ab-1|=O_\varepsilon(\delta)\)。补回 \(X_0\) 外未归一化平均也只需 \(O_\varepsilon(\delta)\)，因为 \(\mathbb E_x1_{x\notin X_0}ab\le\Pr(x\notin X_0)+\mathbb E_x|ab-1|\)。故
\[
 \frac{2}{r^2}\int\log F\,d\nu
 = \mathbb E_{h,k}A\log(1+sG)+O_\varepsilon(\delta+r^2L/H).
\]
记 \(\mathcal E=\mathbb E G(A-B)=C\,\mathbb E BG^2\ge0\)。由于 \(\mathbb E AG^2\le\mathcal E\)，且 \(\log(1+sG)\ge sG-s^2G^2\)，由 (2) 得
\[
 \mathbb E A\log(1+sG)\ge(s-s^2)\mathcal E-O_\varepsilon(\delta).
\]
合并可得 \(\mathcal E\ll_\varepsilon(\log(2r))/r+\delta+r^2L/H\)。将 \(\mathcal E\) 乘 \(C\) 就是 (1) 左侧，得证。

## 6　逐点条件

使用 r2_window.md 定义的 \(T\)，(1) 保证除 \(O_\varepsilon(J\log(2t)/t)\) 个例外外，所有邻居都有 \(T(N+2j)>1-\varepsilon\)。故以下附加条件足以推出逐点配对。
\[
 \frac{t}{J\log(2t)}\#\{1\le j\le J:T(N+2j)-T(N)\le 0.60\}
 \longrightarrow\infty .
\]
取 \(\varepsilon=0.01\) 即得 \(T(N)\ge0.39>\sqrt{34}/15\)。此条件尚未证明。若有配对则较大端一项给 \(T(N)\ge e^{-1/8}/2\)，所有邻居都通过上跳限制。只保留模 211 余 1 的素数时，大部分邻居不可能有配对，故同样通过上跳比例要求。反之，删除 \(N\) 的全部配对大端的影子，按 r2_window.md 第 9.6 节，每个 \(j>0\) 只损失 \(o(N/L^2)\) 个配对，起点却低于 0.389。因此该删除影子违反上跳要求。短窗口结果本身仍允许少量孤立例外。
