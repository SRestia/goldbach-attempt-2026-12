# 第三轮补证　大模数上的分组绝对值与逐模抵消

本稿逐个固定充分大偶数 \(N\)，只用题设 Dirichlet GRH 及工作目录中第一、二轮已给推导的工具。没有在 \(N\) 上取平均。这里不需要预印本的结论。全文对原始 \(\Lambda\) 和 \(\mu\) 作估计。

## 1. 损失账与目标

取固定 \(1/2<\beta<1,\ L=\log N\)。用第二轮行列式补证的固定素数带，\(0<\sigma<\theta<1/2\)，所有带均在 \(e^{L^\sigma}<p\le e^{L^\theta}\) 内，避开 \(p\mid N\)，倒数质量合计 \(c_0\log L+O(1)\)。固定 \(K\)，令 \(U(d)\) 表示 \(d\) 在少于 \(K\) 个带内有因子。以下证明还允许 \(U(d)\equiv1\)。令
\[
 V(q)=1_{(q,N)=1}\log q
   \sum_{1\le d<N/q} U(d)\mu(d)\mu^2(qd)\Lambda(N-qd).
\]
在第二轮记号下，\(V(q)=(\log q)(P_q^+-P_q^-)\)，也等于原始有 \(U\) 限制的加权内和乘 \(\mu(q)\)。因此取绝对值后得到任务要求的量，所有非平方自由模数自动为零。

对任意固定 \(1/2<\alpha<\beta\)，在 \(N^\alpha<q\le N^\beta\) 内有如下账目。

| 步骤 | 代价或收益 | 原因 |
|---|---:|---|
| \(\log q\) | \(L\) | 每个模数上的权在这个区间均与 \(L\) 同阶 |
| \(\Lambda\) 的 \(\log n\) | 净代价 \(1\) | 素数密度抵消了这个权。真素数幂另计可忽略 |
| 模数范围 | \(L\) | 各二进段 \(\sum 1/q\asymp 1\)，有 \(\asymp L\) 段 |
| 回避 \(K\) 个带的条件 | \(L^{-c_0}(\log L)^{K-1}\) | 允许至多 \(K-1\) 个占用带的真实倒数密度 |
| 与 \(N\) 互素及平方自由 | \(\asymp\varphi(N)/N\) | 第二轮行列式补证 (22) 的局部因子 |
| 从合并的带符号和改成逐模绝对值 | 未知 | 正负总质量不能决定每个模数的失衡 |

前五项相乘再乘 \(N\)，第二轮行列式补证 (22) 已给出了相符的正质量渐近式。因而若把每个 \(d\) 的项先取模，上述前五项的量级没有多余的整次对数幂。真正可以收回的记账损失出现在更细分组下的误差合并中，见第 2–4 节。单一分组 \(B=1\) 时，第二轮得到的带符号消去可在这里恢复。

## 2. 分组绝对值（已证）

设 \(\sqrt N\le Q\le N^\beta\)，取整数 \(1\le r\le N\)。给各 \(b\bmod r\) 选择任意一批两两不交的实区间 \(I_{b,j}\subset(Q,2Q]\)，允许不同 \(b\) 选不同区间，允许空批。端点采用左开右闭。记 \(B\) 为全部区间总数，定义
\[
 \mathcal J=\sum_{b\bmod r}\sum_j
 \left|\sum_{\substack{q\in I_{b,j}\\q\equiv b\bmod r}} V(q)\right|.
\]
以下不要求 \((b,r)=1\) 或 \((r,N)=1\)。对 \(1\le W\le N^{1/10}\)，有
\[
 \boxed{\displaystyle
 \mathcal J
 \ll_{\beta,A} NL^{-A}
       +NL^5 W^{-1/2}
       +L^{12}W\,\frac NQ\sqrt{NB}.
 }                                                                     \tag{L1}
\]
其中 \(A>0\) 任意固定，常数可依赖固定的带参数。取 \(W=L^{2A+14}\)，即得
\[
 B\le \frac{Q^2}{N}L^{-6A-60}
 \quad\Longrightarrow\quad
 \mathcal J\ll_{\beta,A} NL^{-A}.                                      \tag{L2}
\]
例如 \(Q=N^{1/2+\eta}\) 且 \(\eta>0\) 固定时，可以对 \(N^{2\eta-\varepsilon}\) 个区间或同余类分组各自取绝对值。对 \(r=1\)，等长分组的平均长度可小至 \((N/Q)L^{6A+60}\)。本结论也允许在各组内再乘模和总变差都不超过一的权，因每组可以独立选择子区间再作分部求和。

若逐个区间逐个余数直接用普通 GRH 单类误差，会在最后一项付出 \(B\)；这里仅付 \(\sqrt B\)。这项改进依靠不同余数的字符正交和不同区间的二次变差估计。

## 3. GRH 在单个模数上的区间二次变差（已证）

对整数 \(m\le N^4\)、既约类 \(a\bmod m\) 和任意区间 \(J\subseteq[0,N]\)，写
\[
 E_{m,a}(J)=\sum_{n\in J,\ n\equiv a\bmod m}\Lambda(n)
       -\frac{|J|}{\varphi(m)}.
\]
各类 \(a\) 独立选择任意有限个两两不交的区间 \(J_{a,j}\)，端点开闭只需在各类内保持不交。有
\[
 \sum_{a\bmod m}^{*}\sum_j |E_{m,a}(J_{a,j})|^2
 \ll N L^{15}.                                                       \tag{L3}
\]
同一模数上的全部类共用右端的 \(N\)。区间位置无需与模数或余数独立。

### 3.1 每个特征的变差

对任意 \(\chi\bmod m\) 考虑 \([1/2,N+1/2]\) 上的复测度
\[
 \nu_\chi=\sum_{1\le n\le N}\Lambda(n)\chi(n)\delta_n
      -1_{\chi=\chi_0}\,dx ,
\]
其中 \(\delta_n\) 为在 \(n\) 处的点质量。GRH 给出
\[
 \left|\int x^{it}\,d\nu_\chi(x)\right|\ll\sqrt N L^4
                 \quad (|t|\le N^{10}).                               \tag{L4}
\]
证明同第二轮 Fourier 补证 §2.1。对 \(-L'/L(s-it,\chi)\) 用半整数 \(N+1/2\) 的 Perron 公式，高度 \(N^{20}\)，移到 \(\Re s=1/2+1/L\)。第一轮 §1.1 的圆盘论证，先用 Borel–Carathéodory 留出 \(1/(4L)\) 的内外半径差，再作 Cauchy 导数估计，给去极点后的对数导数 \(O(L^3)\)。即主特征在 \(s-it=1\) 的极点先扣除，非主特征没有该极点。纵向积分再损失 \(O(L)\)，水平边及截断误差可略。主特征残数 \((N+1/2)^{1+it}/(1+it)\) 与连续部分只差模至多一的下端点项。这证明 (L4)，包括模一和非本原特征。

取任意不交的半整数端点区间 \(J_i=[u_i,v_i]\subseteq[1/2,N+1/2]\)，允许相邻者只共端点。要求 \(v_i-u_i\ge1\)。若 \(\sum_i|z_i|^2\le1\)，置
\[
 F(y)=\sum_i z_i1_{[\log u_i,\log v_i]}(y),\qquad
 \widehat F(t)=\int_{\mathbb R}F(y)e^{-ity}\,dy.
\]
则
\[
 \int_{|t|\le N^{10}}|\widehat F(t)|\,dt\ll L^2.                      \tag{L5}
\]
先按对数区间长度 \(w_i=\log(v_i/u_i)\) 分成 \(w\le w_i<2w\)，共 \(O(L)\) 组，因为 \(w_i\gg 1/N\)。令每组系数二范数为 \(Z_w\)。在 \(|t|\le1/w\) 用 Plancherel、Cauchy 得组贡献 \(O(Z_w)\)。在 \(T\le |t|\le 2T,\ T\ge1/w\) 上展开区间 Fourier 变换，两个端点分别为 \(1/(it)\) 乘以指数和。每组左端点 \(\log u_i\) 相互间距至少 \(w\)，右端点同样。故
\[
 \int_T^{2T}\left|\sum_{i:w_i\asymp w}z_i e^{-it\log u_i}\right|^2dt
 \ll(T+L/w)Z_w^2.
\]
展开平方，非对角积分模为 \(O(1/|\log u_i-\log u_j|)\)，按距离排序用 \(2|z_i z_j|\le|z_i|^2+|z_j|^2\) 得到这个界。对负频率及右端点照用。Cauchy 给每个频段的 \(L^1\) 贡献 \(O(L^{1/2}Z_w)\)。先求 \(O(L)\) 个频段，再用 \(\sum_w Z_w\ll\sqrt L\)，即为 (L5)。

在 \(F(\log x)\) 的 Fourier 反演中截到 \(|t|\le N^{10}\)。由 \(\int_T^\infty e^{itv}\,dt/t\) 分部积分及阶跃反演公式，每一端点在 \(x\) 处误差为
\(O(\min(1,1/(N^{10}|\log(x/u_i)|)))\)，右端同理。对整数原子有 \(|\log(x/u_i)|\gg1/N\)，对 \(dx\) 积分有每端点 \(O(N^{-9}L)\) 的界（用 \(|\log(x/u_i)|\gg |x-u_i|/N\)）。端点至多 \(2N\)，故总误差可略。于是由 (L4)、(L5) 及二范数对偶，
\[
 \sum_i|\nu_\chi(J_i)|^2\ll NL^{12}.                                \tag{L6}
\]

### 3.2 转到余数各自选取的区间

先把各区间改成具有相同整数集合的半整数端点区间，空集则取空区间。对非空者，长度变化至多 1，每类至多 \(N\) 个。对原来没有整数的区间，长度平方总和至多 \(N\)。故此步在 (L3) 中的平方误差至多 \(O(N/\varphi(m))\)。

对于任何各类公用的不交半整数区间族，特征 Parseval 正交把相应的 (L3) 左边化为 (L6) 左边对所有 \(\chi\bmod m\) 的平均，故有 \(O(NL^{12})\) 的界。现在把各类选定的区间按整数集合拆成至多 \(O(L)\) 个标准二进块，格点从整数 1 起算，块端点再改成半整数。每层的全部块构成公用族，每个块对每个类最多使用一次。Cauchy 合并每个区间损失 \(O(L)\)，再求 \(O(L)\) 层得 (L3)，其中右端还留一对数幂余量。

## 4. 证明 (L1)

### 4.1 平方自由条件与分布误差

因 \(k=qd,\ \Lambda(N-k)>0\) 且 \((k,N)>1\) 蕴含 \(N-k\) 是 \(N\) 的某个素因子幂，全部此类 \(k\) 至多 \(O(L^2)\) 个。每个 \(k\) 的重数至多固定次除数函数。因此可先限 \((d,N)=1\) 并撤去 \((q,N)=1\)，代价 \(N^{o(1)}\)。只需平方自由 \(d\le D=N/Q\)。展开
\[
 \mu^2(qd)=\sum_{w^2\mid qd}\mu(w)
\]
至 \(w\le W\)，因所有分组不相交，截断总误差至多
\[
 \ll L^2\sum_{w>W}\sum_{j<N/w^2}\tau(w^2 j)
 \ll NL^3\sum_{w>W}\frac{\tau(w^2)}{w^2}
 \ll NL^3 W^{-1/2}.
\]
最后一步由 \(\tau(w^2)\le\tau(w)^2\) 及固定阶除数矩。可限 \((w,N)=1\)，否则同为上述 \(N^{o(1)}\) 代价。

固定 \(d,w\)，在 \(n=N-qd\) 上的同余条件为
\[
 n\equiv N-bd\bmod dr,\qquad n\equiv N\bmod w^2 .
\]
两者兼容当且仅当 \((dr,w^2)\mid bd\)。此时得到唯一的模 \(m=[dr,w^2]\) 剩余类，且不同 \(b\bmod r\) 得到不同的类。如果 \((N-bd,r)>1\)，只可能出现 \(m\) 的某个素因子幂 \(n\)，所有这种 \(n\) 在固定 \(d,w\) 时合计至多 \(O(L^2)\) 个，每个 \(n\) 只有一个 \(q\)。其余类都是既约类。

映射 \(x\mapsto N-dx\) 将同一 \(b\) 的不交区间变到不交区间，取与 \(0<n<N\) 的交集。对既约类由 (L3)，先对 \(B\) 个格用 Cauchy，得总分布误差 \(O(\sqrt{NB}L^8)\)。再用
\(\log q=\log Q+\int_Q^{2Q}1_{q>u}\,du/u\)
处理对数权，分组的子区间仍不交。因此求和所有 \(d,w\) 后总分布误差
\[
 \ll DW\left(\sqrt{NB}L^9+L^4\right),
\]
其中第二项为非单位类。\(B=0\) 时命题平凡，以下可设 \(B\ge1\)。

### 4.2 完整欧拉积

将主项的 \(w\) 延至无穷。固定 \(d,w\)，所有有效 \(b\bmod r\) 对应模 \([dr,w^2]\) 的不同单位类，且在模 \([d,w^2]\) 下都为 \(N\)。因此对 \(b\) 求和的局部主项密度至多 \(1/\varphi([d,w^2])\)，由两个单位群的满射和纤维计数得到。固定 \(b\) 的区间长度总和不超过 \(Q\)，从 \(n\) 换回 \(q\) 积分再乘 \(d\)。总延拓代价至多
\[
 Q L\sum_{w>W}\sum_{d\le D}\frac{d}{\varphi([d,w^2])}
 \ll Q L D\sum_{w>W}\frac{\log(2Nw)\tau(w^2)}{w^2}
 \ll NL^3 W^{-1/2}.
\]
这里 \([d,w^2]^{-1}=(d,w^2)/(dw^2)\)，并用
\(\sum_{d\le D}(d,w^2)\le D\tau(w^2)\) 与 \(m/\varphi(m)\ll\log(2m)\)。

固定 \(b,d\)，令 \(c_p=1-1/(p(p-1))\)，\(C_{r,N}=\prod_{p\nmid rN}c_p\)，三个变量的括号表示它们的共同最大公因子。则
\[
 \begin{split}
 A_{d,b,r}
 &=d\,1_{(N-bd,r)=1}
 \sum_{\substack{(w,N)=1\\(dr,w^2)\mid bd}}\frac{\mu(w)}{\varphi([dr,w^2])}\\
 &=\frac{C_{r,N}\,\kappa_r(b)}{\varphi(r)}
 1_{(N-bd,r)=1}1_{(b,r,d)=1}\prod_{\substack{p\mid d\\p\nmid r}}c_p^{-1},    \tag{L7}
 \end{split}
\]
其中 \(\kappa_r(b)=0\) 若 \((b,r,N)>1\) 或存在 \(p^2\mid(b,r)\)，其余情形
\(\kappa_r(b)=\prod_{p\parallel r,\ p\mid b}(1-1/p)\)。
逐个素数检查如下。

- 若 \(p\nmid rN\) 且 \(p\nmid d\)，局部因子为 \(c_p\)；若 \(p\mid d\)，平方自由性给 \(p/(p-1)\) 乘 \(1-1/p\)，积为 1。
- 若 \(p^e\parallel r,\ p\nmid N,\ p\nmid d\)，与 \(w=1\) 对比，\(e=1\) 且 \(p\mid b\) 时增加因子 \(1-1/p\)，\(e\ge2\) 且 \(p^2\mid b\) 时因子为零，其余情形为一。
- 若 \(p\mid r,\ p\mid d\)，\(p\mid b\) 时因子为零，否则只有 \(p\nmid w\) 且 \(d\) 引入的 \(p\) 被 \(\varphi(dr)/\varphi(r)\) 完全消掉。\(p\mid N\) 时 \(p\nmid wd\)，在 \(p\mid r\) 时要求 \(p\nmid b\)。

由此可见即使 \(r\) 含平方、或 \(b\) 是非单位类，主项也保留可用的乘法结构。

### 4.3 主项中 \(\mu(d)\) 的消去

固定 \(Q<x\le2Q,\ X=N/x\)。只需对每个 \(b\bmod r\) 一致证明
\[
 \left|\sum_{\substack{d<X\\(d,N)=1}}U(d)\mu(d) A_{d,b,r}\right|
 \ll_{\beta,F}\frac{X}{\varphi(r)} L^{-F}                                 \tag{L8}
\]
对每个固定 \(F>0\) 成立。事实上，分组主项就是先取上式内和再对 \(x\in I_{b,j}\) 乘 \(\log x\) 积分。因长度相加至多 \(rQ\)，用 \(r/\varphi(r)\ll L\) 即可。

以下只看 \(\kappa_r(b)\ne0\)。展开
\[
 1_{(N-bd,r)=1}=\sum_{g\mid r}\mu(g)1_{bd\equiv N\bmod g}.
\]
对 \((d,N)=1\) 的有效项有 \((g,bN)=1\)。若 \(p\mid(b,g)\)，则 \(p\mid N\)，与 \(\kappa_r(b)\ne0\) 相悖。若 \(p\mid(N,g)\)，则必须 \(p\mid b\)，也相悖。因此 \(d\) 在模 \(g\) 的一个既约类中。

将 \(U(d)\) 按恰好占用 \(j<K\) 个指定带，再容斥其非空性，写成 \(O_K((1+\log L)^K)\) 个禁带条件的有符号和。令 \(\mathcal P\) 为其中任一禁带并集，定义乘性函数
\[
 f(d)=\mu(d)1_{(d,N(b,r))=1}1_{\forall p\in\mathcal P,\ p\nmid d}
            \prod_{\substack{p\mid d\\p\nmid rN}}c_p^{-1}.
\]
此处 \(N(b,r)\) 表示 \(N\) 乘以 \((b,r)\)。对 \(\delta_1=L^{-\theta}\)，可写
\[
 f=\mu*h,\qquad
 \sum_{l\ge1}\frac{|h(l)|}{l^{1-\delta_1}}\ll L^{O(1)} .
\]
被排除的素数处局部幂级数为 \((1-u)^{-1}\)，其余素数为 \(1\) 或 \((1-c_p^{-1}u)/(1-u)\)。后者因 \(c_p^{-1}=1+O(p^{-2})\) 绝对收敛。排除的素数至 \(e^{L^\theta}\) 满足 \(p^{\delta_1}\le e\)，用素数倒数和即可；更大的至多 \(O(L)\) 个，因其整除 \(N(b,r)\)。同样有 \(|f(d)|\ll1\)。

对于任意单个模 \(g\le N\) 的既约类，先按特征正交，再在 \(l=\sqrt X\) 截卷积。小 \(l\) 时用第一轮 §1.1 的 GRH 界 \(O_\varepsilon(\sqrt{X/l}\,N^\varepsilon)\)，大 \(l\) 时用平凡界 \(X/l\)，合计
\[
 \ll L^{O(1)}(X^{3/4}N^\varepsilon + X^{1-\delta_1/2})
 \ll X\exp(-c_\beta L^{1-\theta})
\]
其中 \(X\ge N^{1-\beta}/2\)。此式可直接对 \(g\le G=\exp((\log L)^3)\) 求和。更大的 \(g\mid r\) 先用平凡界 \(O(X/g+1)\)。写 \(\xi_0=1/\log L\)，则
\[
 \sum_{\substack{g\mid r\\g>G}}\frac{\mu^2(g)}g
 \le G^{-\xi_0}\prod_{p\mid r}(1+p^{-1+\xi_0})
 \ll e^{-(\log L)^2}(\log L)^{O(1)} .
\]
在 \(p\le L\) 处用 \(p^{\xi_0}\le e\)，在 \(p>L\) 处用至多 \(O(L)\) 个因子。取整损失至多 \(\tau(r)=N^{o(1)}\)，可由 \(X\) 的幂次下界吸收。这证明 (L8)，从而完成 (L1)。

## 5. 可以保留的对偶符号与剩余高频（已证）

### 5.1 周期和连续相位

在 (L2) 中取每个余数同一长度的一个区间，立即得到对偶测试
\[
 \sup_{|a(b)|\le1}
 \left|\sum_{Q<q\le Q'}a(q\bmod r)V(q)\right|\ll_A NL^{-A},
 \quad Q'\le2Q,\quad r\le (Q^2/N)L^{-6A-60}.
\]
特别包括任意 Dirichlet 特征、任意合成模数上的任意非乘性余数表以及所有既约类的独立符号。若 \(f(q)\) 为模至多一、总变差 \(\mathcal V\) 的公共权，则只要
\[
 r(2+\mathcal V)\le (Q^2/N)L^{-6A-60},                               \tag{L9}
\]
就可以再乘 \(f(q)\)。这是把总变差拆到至多 \(2+\mathcal V\) 个各自变差不超过一的子区间后应用 (L2)。相邻的巨大跳跃放在不同区间的边界上即可。也允许每个余数有各自满足该变差上界的权。

写 \(e(x)=\exp(2\pi ix)\)。对 \(q^{it}\) 可用 \(\mathcal V\le |t|\log 2\)，对 \(e(\xi q)\) 先将 \(e(aq/r)\) 吸入余数表，再用 \(\mathcal V\le2\pi Q|\xi-a/r|\)。因此若
\[
 2r+2\pi Q|r\xi-a|\le (Q^2/N)L^{-6A-60},
\]
则该频率的 Fourier 和为 \(O_A(NL^{-A})\)。按抽屉原理，取 \(1\le r\le\lceil\sqrt Q\rceil\)，可使 \(|r\xi-a|\le1/\sqrt Q\)。对 \(Q\ge N^{2/3}L^{4A+42}\) 因而有**所有实频率**的统一界
\[
 \sup_{\xi\in\mathbb R}\left|\sum_{Q<q\le Q'}e(\xi q)V(q)\right|
 \ll_A NL^{-A}.                                                       \tag{L10}
\]
此处的频率属于模数变量 \(q\)，与第二轮 Fourier 补证处理 \(n+k=N\) 的频率不同。即便 (L10) 覆盖整个频率轴，任意模数权的归一化 Fourier 系数一范数仍可达 \(\sqrt Q\) 的量级，不能付出这项代价。对仅略大于 \(\sqrt N\) 的尺度，也未宣称覆盖全部频率。

### 5.2 无排带时的幂次界

若 \(U\equiv1\)，则 (L8) 可把 \(X L^{-F}\) 改为 \(N^{o(1)}\sqrt X\)。不用分出大 \(g\)。此时 \(f=\mu*h\) 满足 \(\sum|h(l)|/\sqrt l\le N^{o(1)}\)，因为只排除整除 \(N(b,r)\) 的素数，其余 Euler 因子绝对收敛。每个既约类调用第一轮 §1.1 的平方根界，再乘 \(\tau(r)=N^{o(1)}\) 即可。第 4.1 和 4.2 节的平方因子尾也可将 \(W^{-1/2}\) 换为 \(W^{-1}N^{o(1)}\)，用 \(\tau(w^2)\ll_\epsilon w^\epsilon\)。此时允许 \(W\le N^{1/4}\)，(L3) 仍满足模数范围。若 \(1\le B\le Q^2/N\)，平衡 \(W=(Q^2/(NB))^{1/4}\)，得到
\[
 \mathcal J\ll N^{1+o(1)}
          \left((Q/N)^{1/2}+(NB/Q^2)^{1/4}\right).                    \tag{L11}
\]
例如对固定 \(2/3<\gamma<1,\ Q=N^\gamma\)，(L10) 的原始素数权版本可加强为
\[
 N^{1+o(1)}
 \left(N^{-(1-\gamma)/2}+N^{-(3\gamma-2)/8}\right).
\]
这仍是带对偶测试的和。

### 5.3 逐模绝对值的等价局部差分

取一组 (L2) 所容许的分组，覆盖所需区间内全部整数，去掉空组。每组的整数集称为 \(C\)，令 \(\bar V_C=|C|^{-1}\sum_{q\in C}V(q)\)。则
\[
 \sum_C |C|\,|\bar V_C|\ll_A NL^{-A},\qquad
 \sum_{q}|V(q)|=\sum_C\sum_{q\in C}|V(q)-\bar V_C|+O_A(NL^{-A}).
\]
第二式由反三角不等式。进一步记
\[
 \mathcal H=\sum_C\frac1{|C|}\sum_{q,q'\in C}|V(q)-V(q')|.
\]
Jensen 和三角不等式给
\[
 \sum_q|V(q)|-O_A(NL^{-A})\le \mathcal H\le2\sum_q|V(q)|.             \tag{L12}
\]
因此对固定 \(\alpha>1/2\) 的区间 \(N^\alpha<q\le N^\beta\)，将各二进段按 \(r=1\) 的 \(B=\lfloor(Q^2/N)L^{-6A-60}\rfloor\) 个相邻等长区间划分，最后残段截短，取 \(A\ge3\)。大模数目标等价于这些段的 \(\sum \mathcal H=o(N)\)，其中只涉及 \(|q'-q|\ll(N/Q)L^{6A+60}\) 的差。取 \(r>1\) 且保持组数预算，改为同余类内差分亦可。若某一段有大量失衡，则在任何这样的分组内部都必须存在同量级的绝对起伏，否则分组消去已能控制它。特别地，若各余数列中非零项的同号连续段总数不超过 (L2) 的预算，取这些段本身作分组，就已获得该段的逐模绝对消去。对真实最优符号没有建立同号段数上界。

把组数增加到逐模的 \(B\asymp Q\) 需要在 (L2) 上额外容纳约 \(N/Q\) 倍的组数。现在最后一项含 \(\sqrt{N/Q}\) 的多项式损失，压缩固定对数幂不能延伸到单点。下面给出绕开同号段假设的二次矩推进。

## 6. 逐模二次矩中的完整局部主项消去（已证）

这一部分不受 \(\sqrt N\) 限制。设 \(2\le Q_*\le N^\beta\)，\(\mathcal I\subseteq [2,Q_*]\) 为任一实区间，\(\mathcal D\) 表示平方自由且与 \(N\) 互素的正整数。写
\[
 w(x)=x\log x,\qquad
 \mathcal I_{d,e}=\{x\in\mathcal I: xd<N,\ xe<N\}.
\]
对 \(d,e\in\mathcal D,\ d\ne e\)，定义明确的数
\[
 \begin{split}
 \mathfrak R_{N,\mathcal I}(d,e)={}&
 \sum_{\substack{q\in\mathcal I_{d,e}\cap\mathbb Z\\ (q,deN)=1}}
  \mu^2(q)\,w(q)\,\Lambda(N-qd)\Lambda(N-qe)\\
 &-\mathfrak S_N(d,e)\int_{\mathcal I_{d,e}}w(x)\,dx ,\\
 \mathfrak S_N(d,e)={}&
 \frac N{\varphi(N)}
 \prod_{p\nmid N}\frac{1-2/p-1/p^2+
                   p^{-1}1_{p\mid d-e}+p^{-2}1_{p\mid de}}
                         {(1-1/p)^2}.
 \end{split}                                                         \tag{L13}
\]
这是定义，不假设每一对 \(d,e\) 有任何素数对渐近公式。局部因子是模 \(p^2\) 的可用 \(q\) 比例除以 \((1-1/p)^2\)。当 \(p\mid N\) 时，恰需 \(p\nmid q\)；若 \(p\nmid Nde\)，排除两根 \(N\bar d,N\bar e\bmod p\) 及 \(0\bmod p^2\)，两根当 \(p\mid d-e\) 时重合。若 \(p\nmid N\) 整除 \(de\)，先排除 \(0\bmod p\)，再按 \(p\) 是否同时整除 \(d,e\) 排除零个或一个非零根。因此 (L13) 的积在 \(d\ne e\) 时绝对收敛且正，因为 \(N\) 为偶数。

令
\[
 \mathcal R(\mathcal I)=
 \sum_{\substack{d,e\in\mathcal D,\ d,e<N\\d\ne e}}
  \mu(d)\mu(e)U(d)U(e)\,\mathfrak R_{N,\mathcal I}(d,e).
\]
则对每个固定 \(F>0\)，
\[
 \boxed{\displaystyle
 \sum_{q\in\mathcal I\cap\mathbb Z}\frac q{\log q}V(q)^2
  =\mathcal R(\mathcal I)+O_{\beta,F}(N^2 L^{-F}).
 }                                                                    \tag{L14}
\]
同样适用于 \(U=1\)。关键结论是对非对角的完整局部乘积作双 Möbius 平均后，其贡献能以任意对数精度删去。对角项也可以直接删除。

### 6.1 对角与非对角局部乘积

先排除 \(d\notin\mathcal D\) 的内变量。非平方自由的系数已为零，若 \((d,N)>1\) 并有 \(\Lambda(N-qd)>0\)，则同第 4 节，只影响 \(N^{o(1)}\) 个 \((q,d)\)。用 \(|V(q)|\le NL^2/q\)，它们在 (L14) 左边的改变量是 \(N^{1+o(1)}\)。展开平方，对角项至多
\[
 \sum_{q\le Q_*} q L \sum_{d<N/q} L^2\ll NQ_*L^3,
\]
有幂次节省。非对角精确给出 (L13) 的实和。下面只需证明，对 \(X=N/x,\ 2\le x\le Q_*\)，
\[
 \sum_{\substack{d,e<X,\ d,e\in\mathcal D\\d\ne e}}
  \mu(d)\mu(e)U(d)U(e)\mathfrak S_N(d,e)
  \ll_{\beta,F} X^2 L^{-F}.                                           \tag{L15}
\]
然后对 \(x\in\mathcal I\) 用 \(x\log x\) 积分，损失 \(O(L^2)\)，可预先提高 \(F\)。

### 6.2 展开局部因子并截断

对 \(p\nmid N\) 令 \(a_p=1-2/p-1/p^2,\ A(p)=1/(p a_p),\ B_0(p)=1/(p^2 a_p)\)，在平方自由数上乘性延拓，在其余整数和 \(p\mid N\) 的倍数上取零。由于 \(p\ge3\)，有 \(a_p\ge2/9\)。把
\((N/\varphi(N))\prod_{p\nmid N}a_p/(1-1/p)^2\ll L\)
提出后，剩余乘积精确为
\[
 \sum_{\substack{r\mid d-e,\ s\mid de\\(r,s)=1}} A(r)B_0(s).            \tag{L16}
\]
各项均非负。取 \(Z=X^{1/8}\)。有
\[
 \sum_{r\le X} A(r)\ll L^{O(1)},\qquad
 \sum_r A(r)r^{-1/2}+\sum_s B_0(s)s^{1/2}\ll1.
\]
前者用完整有限欧拉积和素数倒数和，后者绝对收敛，因为局部额外项 \(O(p^{-3/2})\)。对于 \(r>Z\)，固定 \(r\) 的 \(d\ne e,\ r\mid d-e\) 对数为 \(O(X^2/r)\)，而 \(\sum B_0(s)\ll1\)。故该尾合计 \(\ll X^2 Z^{-1/2}\)。对于 \(s>Z\)，同样先对所有 \(r\) 求和，得 \(\ll X^2 Z^{-1/2}\)。两个尾都足以支付任意固定对数幂。保留 \(r,s\le Z\) 后，可以补上 \(d=e\) 并在 (L16) 中用截断积，其代价至多 \(XL^{O(1)}\)。

### 6.3 在 \(\mu(d)\) 上消去

按平方自由 \(s\) 展开
\[
 1_{s\mid de}=\sum_{s_1s_2s_3=s}
 \mu(s_3)1_{s_1s_3\mid d}1_{s_2s_3\mid e}.
\]
固定 \(r,s,s_1,s_2,s_3\) 和 \(e\in\mathcal D\)，设 \(u=s_1s_3,\ g=(r,e)\)。因 \((r,s)=1\)，有 \((r,u)=1\)。由 \(d\equiv e\bmod r,\ u\mid d\)，写 \(d=ug t\)，则 \(t<X/(ug)=X'\)，且 \(t\) 在模 \(r/g\) 的一个既约类中。确实 \(r\) 平方自由，\((e/g,r/g)=1\)，并有
\(ut\equiv e/g\bmod r/g\)。
加入 \((t,Nug)=1\) 后，\(\mu(d)=\mu(ug)\mu(t)\)。不可行的固定参数给零。

由同一禁带指示展开，\(U(ug t)\) 仍是 \(O_K((1+\log L)^K)\) 个仅要求 \(t\) 避开若干带的有符号和，已被 \(ug\) 命中的指定带只影响常数。因 \(X'\ge X^{3/4}\ge N^{3(1-\beta)/4}\)，第 4.3 节单个既约类的卷积证明给出相应 \(t\) 和
\[
 \ll X'\exp(-c_\beta' L^{1-\theta}).
\]
这里只须把需互素的整数换成 \(Nug\)，把所有额外 \(c_p^{-1}\) 换成 1。对 \(e\) 直接计数至多 \(X\) 个，对 \(r,s\) 求和使用
\(\sum_{r\le X}A(r)\ll L^{O(1)}\) 和
\(\sum_s B_0(s)3^{\omega(s)}\ll1\)。
这就证明 (L15) 和 (L14)。

### 6.4 逐模绝对值的充分断点

由 Cauchy，
\[
 \left(\sum_{q\in\mathcal I\cap\mathbb Z}|V(q)|\right)^2
 \le\left(\sum_{q\in\mathcal I\cap\mathbb Z}\frac{\log q}q\right)
       \left(\mathcal R(\mathcal I)+O_F(N^2 L^{-F})\right).
\]
在固定正指数区间或全范围，前括号为 \(O(L^2)\)。因此仅需
\[
 \boxed{\displaystyle \mathcal R(\mathcal I)=o(N^2/L^2).}               \tag{L17}
\]
当 \(U=1,\ \mathcal I=[2,N^\beta]\) 时这已经足以推出整个任务目标。在未标记的 \(U\) 下还要并入第二轮行列式补证的有标记项。(L17) 是较强的充分条件，没有从原命题逆推它。这里对两条素数线性式未引用也未假定任何渐近猜想。

对固定 \(U\)，第二轮行列式补证 §9 的上界筛及真素数幂的稀疏性给
\[
 |\mathcal R(\mathcal I)|
 \ll N^2 L^{2-2c_0}(\log L)^{2K-2}+N^{1+\beta+o(1)}.
\]
对普通素数部分用
\(|V(q)|\ll N(\log q)L^{-c_0}(\log L)^{K-1}/\varphi(q)\)，再用
\(\sum_{q\le N} q(\log q)/\varphi(q)^2\ll L^2\)，后者由展开 \((q/\varphi(q))^2=\prod_{p\mid q}(1+O(1/p))\) 后的绝对欧拉积得到。真素数幂总重数 \(N^{1/2+o(1)}\)，用 \(|V(q)|\le NL^2/q\) 估计其平方改变量 \(N^{3/2+o(1)}\)，已被第二项吸收。由 (L14) 也有 \(\mathcal R(\mathcal I)\ge-O_F(N^2L^{-F})\)。因此尚需改善约 \(4-2c_0\) 个二次矩的对数幂，\(c_0\) 趋近 \(1/2\) 时趋近 3 个幂。已消去完整局部主项仍不直接给出这个估计。
