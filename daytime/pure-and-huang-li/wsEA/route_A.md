# Ji-Lab　路线 A 的断点与覆盖全区间的四素因子结论

**状态为未闭合。** 设 \(B=4\cdot10^{18}\)。在任务书给定的 Dirichlet GRH 下，下面证明每个偶数 \(N>B\) 满足

\[
 \#\{p\text{ 素数}:\ (p,N)=1,\ m=N-p>1,\ \Omega(m)\le4\}
 >\frac{N}{20000(\log N)^2}. \tag{1}
\]

\(\Omega\) 按重数计素因子。目标要求至少一个 \(\Omega(m)=1\) 的例子，或 \(N/2\) 为素数。本文没有证明这个目标。所有对数均为自然对数。

计算另行无条件覆盖了 \(B<N\le B+10^{10}\) 的全部偶数。核验方法和最小性检验模型见 [minimality.md](minimality.md)，可运行 [verify_interval.py](verify_interval.py)。式 (1) 的解析引理在 [grh_ap.md](grh_ap.md)，各段常数由 [verify_bounds.py](verify_bounds.py) 核验。更大范围的三素因子推导见 [large_p3.md](large_p3.md)。

## 一　最小性用在何处

**题给输入。** \(4\le M\le B\) 的每个偶数有表示，按任务书直接采用，未查阅原论文。假定有反例并取 \(N>B\) 最小。记 \(r(M)\) 为奇素数有序对之和等于 \(M\) 的对数。则每个偶数 \(6\le M<N\) 都有 \(r(M)>0\)，因为 2 作为加数只能给出偶数 4。

**已证。** 每个先前的表示 \(M=p+q\)，平移 \(p\) 得到 \(p+(N-M)=N-q\)，平移 \(q\) 得到 \(N-p\)。在反例下两者均为合数。最小性允许在每个 \(M\) 上均匀选一对。把提升第一项的成功概率对 \(M\) 求和，可精确重排为

\[
 \mathcal T(N)=\sum_{\substack{6\le M<N\\2\mid M}}
  \frac{\sum_{p+q=M}{\bf1}_{\mathbb P}(p+N-M)}{r(M)}
  =\sum_{u+q=N}\ \sum_{\substack{3\le p<u\\p\ {\rm prime}}}
    \frac{1}{r(p+q)} . \tag{2}
\]

外层表示均为奇素数表示。固定 \(q\) 时，所有平移只检验同一个 \(u=N-q\)，而 \(M<N\) 正好给 \(p<u\)。若 \(N\) 有表示，可取 \(u>3\) 并用内层 \(p=3\)，故 \(\mathcal T(N)>0\) 当且仅当 \(N\) 有表示。

**第一个断点。** 在所有 \(r(M)>0\) 的前提下，对真实素数证明 \(\mathcal T(N)>0\)。在 (2) 中，最小性只保证分母合法，没有提供成功试验的正下界。不能将同一 \(q\) 上的多个机会当作独立事件。

### 再试一次　用同余条件选择较小偶数

**已证。** 最小性还能同时筛掉两个平移数的小因子。令 \(W_y=\prod_{\ell\le y,\ \ell\text{ 素}}\ell\)，给每个奇素数 \(s\le y\) 分配互不相同的素数 \(r_s>y\)。记 \(R=\max r_s,\ D=W_y\prod_s r_s\)。指定
\[
 M\equiv N\bmod W_y,\qquad M\equiv s\bmod r_s\quad(s\le y,\ s\text{ 奇素数}).
\]
这些条件按中国剩余定理给出模 \(D\) 的一个类。对其中每个 \(y+R<M\le N-2\)，最小性给出 \(M=p+q\)。两个加数都大于 \(y\)，因为若某个是 \(s\le y\)，另一项 \(M-s>R\) 且被 \(r_s\) 整除。于是 \(N-p\equiv q,\ N-q\equiv p\bmod W_y\)，两者的最小素因子都大于 \(y\)。

取 \(y=19\)，按顺序配 \(23,29,31,37,41,43,47\)，有 \(D=614889782588491410\)。区间中至少有 \(\lfloor(N-68)/D\rfloor\ge6\) 个这样的 \(M\)，因为连续 \(D\) 个整数恰含一个目标余类。反例会迫使这些反射数全是最小素因子大于 19 的合数。

**这一修正的限制。** 若要靠排尽所有可能的小因子直接确证素性，取 \(y=\sqrt N\) 时已不存在这样的 \(M<N\)。事实上写 \(n=\lfloor y\rfloor\)，中心二项式至少为 \(2^n/(n+1)\)，每个素幂在阶乘取整之差中贡献至多 1，高次幂总权至多 \(\sqrt y\log y\)。故
\[
 \log W_y\ge n\log2-\log(n+1)-\sqrt y\log y>2\log y=\log N .
\]
最后一界用 \(y\ge2\cdot10^9\)，除以 \(y\) 并以 \(n\ge y-1,\ n+1\le y+1\) 放宽即见。因此 \(M\equiv N\bmod W_y\) 无正的较小解。这只否定了把同一构造直接推至平方根的办法。下文依任务书转入自由选路，证明 (1) 时不再用最小性。

## 二　统一的计数框架

**已证，所用分布界见 grh_ap.md。** 写 \(L=\log N>42.8\)。考虑 \((p,N)=1\) 且 \(m=N-p>1\) 的素数 \(p\)，记权
\[
 a_p=(\log p)(p/N)(1-p/N),\qquad 0\le a_p\le L/4.
\]
对任意 \((q,N)=1,\ q\le N\)，附录 (AP) 给出
\[
 \left|\sum_{q\mid m} a_p-N/(6\varphi(q))\right|\le L\sqrt N. \tag{3}
\]
因 \(q\mid m\) 即 \(p\equiv N\bmod q\)，可用这个互素剩余类。\(1/6\) 是 \(\int_0^1 u(1-u)du\)。

引入计算主项用的独立随机变量，对每个素数 \(r\nmid N\) 令
\[
 \Pr(v_r\ge j)=1/\varphi(r^j)=1/[(r-1)r^{j-1}]\quad (j\ge1).
\]
只会涉及奇素数，因为 \(2\mid N\)。以 \(v_r\ge j\) 代替 \(r^j\mid m\)，记期望为 \(E\)。同一素数的交叉条件取指数的最大值，不作独立相乘。由欧拉函数的乘性，任意一组整除条件在这个模型里的概率恰为其最小公倍数 \(q\) 的 \(1/\varphi(q)\)。**只对 (3) 里的主项用此规则。**

取 \(T=\delta L,\ Y=e^T,\ K=\sqrt N\)，各段 \(15<T<L/2\)。令
\[
 D(m)=\sum_{\substack{r\le Y,\ r\nmid N\\r\ {\rm prime}}}
       (1-\log r/T)\sum_{\substack{j\ge1\\r^j\le K}}{\bf1}_{r^j\mid m}.
\]
令 \(D_\infty\) 去掉 \(r^j\le K\) 的限制。恒有
\[
 \Omega(m)\le L/T+D_\infty(m). \tag{4}
\]
逐因子把 1 写成 \(\log r/T+(1-\log r/T)\)，第一项的总和是 \(\log m/T\le L/T\)，第二项舍去负值只会增大。因 \((m,N)=1\) 不会漏掉 \(r\mid N\)。

设非负筛权 \(W(m)=\sum_d c_d{\bf1}_{d\mid m}\)，所有涉及的 \(d\) 与 \(N\) 互素且 \(d\le\sqrt N\)。置 \(C\ge\sum_d|c_d|,\ Q=EW>0\)。下文给出两种权。对 \(W(m)(5-L/T-D(m))\) 展开，每个模数至多 \(\sqrt N K=N\)。于是

\[
\begin{aligned}
 \frac{\sum_p a_p W(m)(5-\Omega(m))}{NQ/6}
 &\ge 5-\frac LT-\frac{E(WD_\infty)}{Q}-E_1-E_2,\\
 E_1&=\frac{6LC}{Q\sqrt N}\left(3+\frac{4Y}{T^2}+3N^{1/4}\right),\\
 E_2&=\frac{6LC}{Q}N^{-1/4}. \tag{5}
\end{aligned}
\]

说明误差方向和常数。

* 先用 (4)，再把真实 \(D_\infty\) 截到 \(D\) 并扣除尾项代价。对截断式用 (3) 逐项取绝对误差。主项中 \(E(WD)\le E(WD_\infty)\) 因 \(W\ge0\)，在减号后用右边给下界。
* \(0<5-L/T<3\) 对所列参数成立。对一次素因子，\(r\le\sqrt Y\) 至多有 \(\sqrt Y\) 项。较大者用 \(1\le2\log r/T\) 得
\[
\sum_{r\le Y}(1-\log r/T)\le
\sqrt Y+\frac{2}{T^2}\int_1^Y\theta(t)\frac{dt}{t}
\le4Y/T^2 .
\]
这里 \(\theta(x)=\sum_{r\le x}\log r\le2x\log2\)，证明见第三节。\(T^2 e^{-T/2}+4\log2<4\) 于 \(T\ge15\) 递减。
* 二次以上素幂 \(r^j\le K\) 对数不超过 \(K^{1/2}+LK^{1/3}\le3N^{1/4}\)，因为 \(j\le L/(2\log2)<L\) 且 \(Le^{-L/12}<2\)。这给出 \(E_1\)。
* 对每个 \(r\le\sqrt K\)，超过 \(K\) 的幂的倒数和至多 \(2/K\)，因首项小于 \(1/K\)，公比至多 \(1/2\)。对 \(r>\sqrt K\) 从二次幂起，连同所有整数底数的倒数和至多 \(\sum_{n>\sqrt K}1/(n(n-1))=1/\lfloor\sqrt K\rfloor\le2/\sqrt K\)。故总尾和至多 \(4/\sqrt K\)。真实的倍数数目至多 \(N/r^j\)，又 \(W\le C,\ a_p\le L/4\)。这就给出 \(E_2\)。

## 三　三个初等素数和估计

**已证，有限算术用 verify_bounds.py 复核。** 下列求和变量 \(r\) 均为奇素数。记 \(b_r=r/(r-1)^2\)，它等于模型中 \(Ev_r\)。对 \(t\ge0\) 有
\[
\begin{aligned}
 t-1.70&\le A(t)=\sum_{r\le e^t} b_r\log r\le t+0.30,\\
 H(t)&=\sum_{r\le e^t}\frac{\log r}{r-2}\le t+0.65,\\
 F(T)&=\sum_{r\le e^T} b_r(1-\log r/T)\le \log T-0.47
 \qquad(T\ge\log 10^5). \tag{6}
\end{aligned}
\]

写 \(\psi(x)=\sum_{p^k\le x}\log p\)，此处含 2。对整数 \(n\ge1\) 有 \(\psi(n)\le2(n-1)\log2\)。归纳时，\(n=2m\) 的 \(\psi(2m)-\psi(m)\le\log{2m\choose m}\le2m\log2\)。\(n=2m+1\) 的 \(\psi(2m+1)-\psi(m+1)\le\log{2m+1\choose m}\le2m\log2\)，最后一步因为有两个相等的中央项。两式中区间内每个素幂在阶乘取整之差中贡献 1，其余取整之差非负。因此 \(\theta(x)\le\psi(x)\le2x\log2\)。

置 \(x=e^t,\ n=\lfloor x\rfloor,\ J(x)=\sum_{p^k\le x}(\log p)/p^k\)。用 \(\log n!=\sum_{p^k\le n}\lfloor n/p^k\rfloor\log p\) 和 \(\int_1^n\log u\,du\le\log n!\le\int_1^n\log u\,du+\log n\) 得
\[
 t-1\le J(x)\le t-1+2\log2+(1+t)/n .
\]
下界还用了 \(\log x-\log n\le1/n\)，上界的取整误差至多 \(\psi(n)/n\)。扣去 2 的全部贡献至多 \(\log2\)，再把其余底数补齐各次幂只会增大，故 \(\sum_{3\le r\le x}\log r/(r-1)\ge t-1-\log2\)。这就证明 \(A\) 的下界。

当 \(x\ge10^5\)，2 的贡献至少 \(\log2-2/x\)。补齐奇素数各次幂的误差，按底数 \(\le\sqrt x\) 和 \(>\sqrt x\) 分开，至多
\[
 2\theta(\sqrt x)/x+\sum_{n>\sqrt x}\frac{\log n}{n(n-1)}
 \le \frac{4\log2}{\sqrt x}+\frac{2(1+\log\sqrt x)}{\sqrt x-1}.
\]
后一项用 \(1/(n(n-1))\le2/n^2\) 及从 \(\lfloor\sqrt x\rfloor\) 起积分。再用 \(n\ge x-1\) 将前面的 \((1+t)/n\) 放宽为 \((1+\log x)/(x-1)\)。于是
\(\sum_{3\le r\le x}\log r/(r-1)\le t-0.25\)，右侧各误差项在起点已足够小并随 \(x\) 递减。到 \(A,H\) 的增量分别至多
\[
 \sum_{r\ge3}\frac{\log r}{(r-1)^2}<0.54,\qquad
 \sum_{r\ge3}\frac{\log r}{(r-1)(r-2)}<0.87 .
\]
两和算到 \(10^5\)，尾部均用 \(2\int_{10^5}^\infty(\log u)/u^2\,du\)。对 \(x\le10^5\) 的 \(A-t,H-t\) 在跳点及 0 检查最大值，分别不超过 0 和 0.078364。最后 \(F'(t)=A(t)/t^2\) 于非跳点成立，且 \(F\) 连续。令 \(t_0=\log10^5\)，计算 \(F(t_0)-\log t_0+0.30/t_0<-0.47\)，积分即得 (6)。

## 四　有限的四段

**已证。** 取前 \(k\) 个奇素数的集合 \(S\)，令
\[
 W(m)=\prod_{\substack{r\in S\\r\nmid N}}(1-{\bf1}_{r\mid m}),
 \qquad V=\prod_{r\in S}\frac{r-2}{r-1}.
\]
它是 0/1 权，\(C=2^k\) 可用，\(Q\ge V\)，因为去掉因子只使乘积增大。每段都检查了 \(\prod_{r\in S}r\le\sqrt N\)。在模型中条件 \(W=1\) 去掉这些素因子的全部幂，未涉及的素因子保持原分布。由 (6)，
\[
 \frac LT+\frac{E(WD_\infty)}Q
 \le \frac1\delta+\log T-0.47-\sum_{r\in S}b_r(1-\log r/T).
 \tag{7}
\]
即使 \(r\mid N\)，其贡献原本就是零，从全体奇素数之和中一样可扣除。右侧随 \(T\) 增大，因为每段起点 \(T>\sum_{r\in S} b_r\log r\)。故主项取右端点，(5) 的两项误差取左端点（指数衰减，或对每项求导验证）。

## 五　无上界的一段

**已证。** 对 \(L\ge260\) 用 \(T=0.33L,\ Z=0.07L,\ z=e^Z\)。本节中带 \(h(d),h(b)\) 的求和都限于与 \(N\) 互素的无平方因子正整数。置
\[
 g_r=\frac1{r-1},\quad h_r=\frac{g_r}{1-g_r}=\frac1{r-2},\quad
 h(d)=\prod_{r\mid d}h_r,\quad U_d=(Z-\log d)_+,\quad
 G=\sum_{d\le z}h(d),\quad J_i=\sum_{d\le z}h(d)U_d^i\ (i=1,2).
\]
选择
\[
 W(m)=\left(\frac1{J_1}\sum_{d\le z}h(d)U_d
                 \prod_{r\mid d}(1-{\bf1}_{r\mid m}/g_r)\right)^2. \tag{8}
\]
内层按整除指标展开后，\({\bf1}_{a\mid m}\) 的系数 \(\lambda_a\) 的绝对值是
\[
 \frac1{J_1}\prod_{r\mid a}(1+h_r)
     \sum_{\substack{b\le z/a\\(b,a)=1}}h(b)U_{ab}\le1.
\]
展开乘积为 \(\sum_{c\mid a}h(c)\)，每个 \(bc\) 唯一且 \(U_{ab}\le U_{bc}\)，故分子不超过 \(J_1\)。平方后模数至多 \(z^2=N^{0.14}\)，可取 \(C=z^2\)。

在主项模型中，各单素数因子 \(1-{\bf1}_{r\mid m}/g_r\) 均值 0，二阶矩 \(1/h_r\)。展开平方时不同 \(d\) 间交叉项为零，故
\[
 Q=J_2/J_1^2\ge1/G,\qquad G\le4.5Z.
\]
第一界是带权 Cauchy 不等式。第二界来自 \(\log G\le\sum_{3\le r\le z}h_r\le1+\log(Z/\log3)+0.65/\log3\)，后者将 (6) 的 \(H\) 对 \(1/t\) 分部求和。

若给定 \(v_r\ge j\)，在 (8) 中把不含 \(r\) 的 \(d\) 与 \(rd\) 配对，\(h_r(1-1/g_r)=-1\)。故 \(U_d\) 变为 \(U_d-U_{rd}=\min(U_d,\log r)\)。其余素数独立，条件二阶矩为
\[
 E(W\mid v_r\ge j)=J_1^{-2}
 \sum_{\substack{d\le z\\r\nmid d}} h(d)\min(U_d,\log r)^2.
\]
对 \(j\) 加权求和得到 \(b_r\)。去掉 \(r\nmid d,\ r\nmid N\) 限制只会增大正和。因此
\[
\frac{E(WD_\infty)}Q\le
\frac1{J_2}\sum_{d\le z}h(d)\int_0^T
\frac{\min(U_d,t)^2}{t}(1-t/T)\,dA(t). \tag{9}
\]

对 \(0<U\le Z<T/2\)，积分核从零增到 \(U(1-U/T)\)，再减到零。把 \(dA(t)\) 换成 \(dt\)，分部积分后由 \(-1.70\le A(t)-t\le0.30\) 知上界所需补偿至多 \(2U\)，取宽为 \(2.05U\)。在 \(U\) 两侧直接积分得
\[
 \int_0^T\frac{\min(U,t)^2}t(1-t/T)\,dA(t)
 \le U^2\left(\log(T/U)-\tfrac12+\frac{2U}{3T}\right)+2.05U.
\]
\(U=0\) 时按 0 计。为控制小 \(U\)，注意
\[
\begin{aligned}
 ZJ_1-J_2&=\sum_{d\le z}h(d)U_d\log d\\
 &\le\sum_{b\le z}h(b)\sum_{3\le r\le e^{U_b}}h_r(\log r)(U_b-\log r)\\
 &\le J_2/2+0.65J_1 .
\end{aligned}
\]
第一界将 \(d=br,\ r\mid d\) 展开后放宽互素限制，第二界是 \(\int_0^{U_b} H(t)dt\le U_b^2/2+0.65 U_b\)。故 \(J_1/J_2\le c=1.5/(Z-0.65)\)。在 (9) 里按 \(h(d)U_d^2/J_2\) 加权，对 \(\log(T/U_d)\) 用对数凹性，其平均至多 \(\log(TJ_1/J_2)\)。由此
\[
 \frac LT+\frac{E(WD_\infty)}Q
 \le\frac1{0.33}+\log(cT)-\tfrac12+\frac{2Z}{3T}+2.05c . \tag{10}
\]
此式随 \(L\) 递减。将 \(C/Q\le4.5Z e^{2Z}\) 代入 (5)，各项也是递减的，最慢的指数为 \(e^{-0.03L}\)，乘的多项式次数至多 2。

## 六　全部范围和结算

**已证。** 表中三列界均向上取整，总和另行向上取整。前四行用 (7)，末行用 (10)。

| \(L\) 区间 | \(k\) | \(\delta\) | 主项代价 | \(E_1\) | \(E_2\) | 总代价上界 |
|---|---:|---:|---:|---:|---:|---:|
| [42.8,70] | 2 | .37 | 4.475678 | .352756 | .061756 | 4.890189 |
| [70,120] | 6 | .38 | 4.510244 | .149755 | .002793 | 4.662790 |
| [120,190] | 10 | .40 | 4.698367 | .038722 | .000001 | 4.737089 |
| [190,260] | 17 | .40 | 4.852432 | .003327 | .000001 | 4.855759 |
| [260,∞) | — | .33 | 4.839362 | .028445 | .000001 | 4.867806 |

脚本 verify_bounds.py 用整数筛和有理区间，计算对数先约化到 \([1,2]\)，对 \(\log x=2\operatorname{atanh}((x-1)/(x+1))\) 取 19 项并加几何余项。正指数在分母中用 240 次 Taylor 多项式下界。没有用浮点近似决定不等号。

由 (5) 每段都给
\[
 \sum_p a_p W(N-p)(5-\Omega(N-p))>0.1\,NQ/6,\qquad Q\ge 1/L.
\]
前四段 \(Q\ge V>0.17\)，末段 \(Q\ge1/(4.5Z)\)，所以最后的统一下界成立。只有 \(\Omega(m)\le4\) 才可能贡献正值。此时无平方因子约数至多 \(2^4\) 个，由 \(|\lambda_a|\le1\) 得 \(W\le 256\)，也涵盖 0/1 权。又 \(5-\Omega(m)\le4,\ a_p\le L/4\)，每个正项至多 \(256L\)。故正项个数大于 \(N/(15360L^2)\)，特别有 (1)。

## 七　距离原命题的差距

**断点。** 若 \(N/2\) 为素数则已成。否则任一素数表示自动满足 \((p,N)=1\)，因为 \(p\mid N\) 将迫使它整除另一素数，继而两者相等。记 \(C_j\) 为 (1) 左边按 \(\Omega(m)=j\) 分类的计数。确切目标是
\[
 C_2+C_3+C_4 < C_1+C_2+C_3+C_4.
\]
式 (1) 只给右边下界，反例仍允许三个合数类别吃掉全部。即使压到 \(\Omega\le2\)，也仍须区分素数和两个素因子的乘积。对数、素幂多重性和真实 0/1 素性在 (3) 与 (4) 中均已使用，(3) 没有给出这种反射联合符号的控制。

一个具体检验方向是令 \(\lambda_{\rm L}(m)=(-1)^{\Omega(m)}\)，在同一组真实 \(p\) 上只对 \(1\le\Omega(N-p)\le4\) 求和。若能直接从算术结构给出
\[
 -\sum\lambda_{\rm L}(N-p)>2C_3-\sum 1 ,
\]
就有 \(C_1>0\)。左边加上总数正好等于 \(2(C_1+C_3)\)。这只是精确标识需要分辨的奇偶项，未作为任何已证输入。可尝试把三因子项按最小因子拆出，并在仍保留条件 \(p+abc=N\) 时与上述带符号和一起估计。分别估计单个等差数列的绝对误差没有完成此步。
