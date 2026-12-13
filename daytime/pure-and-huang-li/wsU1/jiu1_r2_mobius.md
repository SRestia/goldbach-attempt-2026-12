# 莫比乌斯双和的中央区间与长仿射相关归约

这里把 GRH 作为任务书给定的假设。本文没有证明最后的仿射相关假设。去掉它以后仍有第 1 节的等式，全部误差逐个偶数一致。用到的 GRH 输入来自已读的 [第二轮正面推导](jiu1_r2.md) 第 2 节。以下单独论证所需的倒数指数和，没有查阅其他论文或数据库。

## 1. 结论

令 \(X\le N\le 2X\)，\(N\) 为偶数，\(X\) 趋于无穷。所有对数均为自然对数。设
\[
 D=X^{0.498},\qquad Z=X^{1.003},\qquad
 G(N)=\sum_{n=1}^{N-1}\Lambda(n)\Lambda(N-n).
\]
这里 \(\Lambda\) 是冯·曼戈尔特函数，\(\mu\) 是莫比乌斯函数，\(R(N)\) 是有序素数配对数。记
\[
 \mathfrak S(N)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
 \prod_{\substack{p>2\\p\mid N}}\frac{p-1}{p-2}.
\]
第一乘积遍历奇素数。由 \(\prod_{k\ge2}(1-1/k^2)=1/2\)，有 \(\mathfrak S(N)\ge1\)。

对整数 \(r,s\ge2\)，设
\[
 \mathcal I_{r,s}=\{(d,e)\in\mathbb N^2:rd+se=N,\ d,e>D,\ de>Z\},
 \quad H_{r,s}=|\mathcal I_{r,s}|,
 \quad C_{r,s}=\sum_{(d,e)\in\mathcal I_{r,s}}\mu(d)\mu(e).
\]

**定理。** 仅假设题面的 GRH，对任意固定 \(\epsilon>0\)，有
\[
 \boxed{G(N)=\mathfrak S(N)N+
 \sum_{\substack{r,s\ge2,\ rs<4X^{0.997}\\H_{r,s}\ge X^{0.001}}}
 (\log r)(\log s)C_{r,s}
 +O_\epsilon(X^{0.999+\epsilon}).}                         \tag{1}
\]
这是带符号的双向公式。剩余和的两端 \(rd,se\) 均为合数。中央区间 \(d,e>D,\ de\le Z\) 的全部贡献已包含在幂次误差内。

**附加假设 H。** 设 \(H\) 是充分大的正整数，\(a,b,c,f\) 是绝对值不超过 \(H^{1001}\) 的整数，\(a,c>0\)，\(af+bc\ne0\)，且 \(at+b,-ct+f\) 在 \(1\le t\le H\) 上都为正。设一致地有
\[
 \left|\sum_{t=1}^{H}\mu(at+b)\mu(-ct+f)\right|
       \ll \frac{H}{(\log H)^{10}}.                           \tag{2}
\]
这里只需要相反斜率的两条非比例一次式。隐常数必须与系数无关。没有要求两条一次式各自本原。

**条件推论。** 加上 (2) 后，对每个充分大的偶数，
\[
 G(N)=\mathfrak S(N)N+O(N/\log^5 N),\qquad
 R(N)\ge\frac{\mathfrak S(N)N}{\log^2 N}-O(N/\log^7 N)>0.   \tag{3}
\]
假设 (2) 不提素数计数、素数对或固定中心的主项。下面用到它时，\(r,s\) 至少为 2，两个被测试的整数 \(d,e\) 是合数 \(rd,se\) 的真因子。等式 (1) 仅需某个汇总后的单侧估计就足以推出正性，(2) 却逐条控制大量相关和的绝对值。因此这是一项额外的强消去假设。没有依据称它在逻辑上比哥德巴赫猜想更弱，也没有依据把它列为 GRH 的现成推论。

## 2. 短除数项

下文的 \(O_\epsilon\) 可吸收固定次幂的对数及固定阶除数函数。对固定 \(j\)，\(\tau_j(m)\ll_{j,\epsilon}m^\epsilon\) 可由素数幂上的系数 \(\binom{\nu+j-1}{j-1}\) 直接得到，充分大的素数用 \(p^{\epsilon\nu}\) 控制，有限个小素数另给常数。多处使用时先把各处的 \(\epsilon\) 取得更小。

由 [第二轮正面推导](jiu1_r2.md) 第 2 节式 (7) 的证明，在模数和长度均不超过 \(X\) 的固定次幂时，
\[
 \sum_{m\le T}\mu(m)\chi(m)\ll_\epsilon T^{1/2}X^\epsilon,
 \quad
 \sum_{\substack{m\le T\\m\equiv b\bmod q}}\Lambda(m)
 =\frac T{\varphi(q)}+O_\epsilon(X^{1/2+\epsilon})
 \quad ((b,q)=1,\ T\le2X).                                   \tag{4}
\]
第一式把原来的 \(L(2s,\chi^2)/L(s,\chi)\) 换成 \(1/L(s,\chi)\)，再在二进区间上求和即可。第二式由特征正交、同一节的非主特征素数和以及主特征素数计数得到，删去整除模数的素数幂代价至多 \(O(\log^2 X)\)。取模数 1 时，第一式也可直接写成 \(O_\epsilon(T^{1/2+\epsilon})\)。

对 \(1\le n<N\)，令
\[
 U(n)=\sum_{\substack{d\mid n\\d\le D}}\mu(d)\log(n/d),
 \qquad V(n)=-\sum_{\substack{d\mid n\\d>D}}\mu(d)\log(n/d).
\]
真实的未加权恒等式 \(\Lambda(n)=U(n)-V(n)\) 来自整数分解及 \(\sum_{d\mid n}\Lambda(d)=\log n\)。特别地，若把素数 \(p\) 的左端值置零，右端的 \(d=1\) 项仍是 \(\log p\)。即使把 \(\mu\) 乘上一个完全积性的 \(h\) 而保留未加权的 \(\log\)，这一等式在该素数处仍会失败。若改变合数端的权，也必须重新验证同一个逐点等式。

用 \((F\star B)(N)=\sum_{n=1}^{N-1}F(n)B(N-n)\) 表示加法卷积。代数展开给出
\[
 G=2U\star\Lambda-U\star U+V\star V.                           \tag{5}
\]
为求前两项，定义
\[
 \begin{aligned}
 A_1(x)&=\sum_{\substack{d\le D\\(d,N)=1}}
          \frac{\mu(d)}{\varphi(d)}\log(x/d),\\
 A_2(x,y)&=\sum_{\substack{d,e\le D\\(d,e)\mid N}}
      \frac{\mu(d)\mu(e)}{[d,e]}\log(x/d)\log(y/e),
 \end{aligned}
\]
其中 \([d,e]\) 为最小公倍数。由 (4) 及分部求和，
\[
 (U\star\Lambda)(N)=\int_1^{N-1} A_1(x)\,dx
                +O_\epsilon(DX^{1/2+\epsilon}).
\]
若 \((d,N)>1\)，则 \(N-n\) 只可能为某个整除该公因子的素数的幂才有贡献，每个 \(d\) 的损失至多为对数的固定次幂。再由中国剩余定理，
\[
 (U\star U)(N)=\int_1^{N-1} A_2(x,N-x)\,dx+O(D^2\log^2 X).
\]
事实上相容时每个 \((d,e)\) 对应模 \([d,e]\) 的一个类，任意区间的计数误差为 \(O(1)\)，两个对数乘积在 \([1,N-1]\) 上的上确界及总变差均为 \(O(\log^2 X)\)。

以下证明在 \(1\le x,y\le 2X\) 一致有
\[
 A_i=\mathfrak S(N)+O_\epsilon(D^{-1/4}X^\epsilon).           \tag{6}
\]
先忽略对数与截断，对系数乘以 \(d^{-u}\) 或 \(d^{-u}e^{-v}\)，得到的狄利克雷级数分别为
\[
 \frac{B_1(u)}{\zeta(1+u)},\qquad
 \frac{B_2(u,v)}{\zeta(1+u)\zeta(1+v)} .
\]
在实部为正时逐素数比较，\(B_1\) 的因子为
\[
 \frac{1-1_{p\nmid N}\, p^{-u}/(p-1)}{1-p^{-1-u}},
\]
\(B_2\) 的因子为
\[
 \frac{1-p^{-1-u}-p^{-1-v}+1_{p\mid N}p^{-1-u-v}}
      {(1-p^{-1-u})(1-p^{-1-v})}.
\]
二者在零点的乘积都为 \(\mathfrak S(N)\)。若系数分别为 \(b_1(k),b_2(k,l)\)，则
\[
 \sum_k |b_1(k)|k^{1/4}+\sum_{k,l}|b_2(k,l)|(kl)^{1/4}
 \ll_\epsilon X^\epsilon.
\]
例如 \(B_2\) 的局部非恒定部分为
\((p\,1_{p\mid N}-1)\sum_{a,b\ge1}p^{-a(1+u)-b(1+v)}\)。
因此加权绝对值的局部增量在 \(p\nmid N\) 时为 \(O(p^{-3/2})\)，在 \(p\mid N\) 时为 \(O(p^{-1/2})\)。后一类有限乘积为 \(O_\epsilon(X^\epsilon)\)，只须对充分大的 \(p\) 用 \(1+Cp^{-1/2}\le p^\epsilon\)。\(B_1\) 同理。

另一方面，令
\[
 W_k(x)=\sum_{j\le D/k}\frac{\mu(j)}j\log\frac{x}{kj}.
\]
由 (4) 分部求和，\(\sum\mu(j)/j=0\)，\(-\sum\mu(j)\log(j)/j=1\)，这两个值也可由 \(1/\zeta(s)\) 在 \(s=1\) 的零点和导数读出。这里 \(\zeta(s)=1/(s-1)+O(1)\) 的解析余项由级数与积分逐项比较即得。故在 \(k\le D\) 时
\[
 W_k(x)=1+O_\epsilon\bigl((k/D)^{1/4}X^\epsilon\bigr).
\]
在 \(k>D\) 时左侧为零，同一误差界仍成立。此外所有 \(W_k\) 均为 \(O(\log^2 X)\)。把 \(A_1,A_2\) 分别写作 \(\sum b_1(k)W_k(x)\)、\(\sum b_2(k,l)W_k(x)W_l(y)\)，即证 (6)。

由此
\[
 G(N)=\mathfrak S(N)N+(V\star V)(N)+O_\epsilon(X^{0.998+\epsilon}).
                                                                    \tag{7}
\]

## 3. 倒数相位的初等估计

记 \(\mathrm e(t)=\exp(2\pi i t)\)。若 \((x,q)=1\)，以 \(\bar x\) 表示模 \(q\) 的逆。以下只用 \(q\ge2\)。

### 3.1. 完整和及区间和

若 \((b,q)=1\)，则对任意 \(a\)
\[
 K(a,b;q)=\sum_{x\bmod q}^{*}\mathrm e((ax+b\bar x)/q)
          \ll_\epsilon q^{3/4+\epsilon},                        \tag{8}
\]
星号表示单位类。对 \(a,b\bmod q\) 求四次绝对矩，正交后所得为 \(q^2\) 乘以
\[
 x+y=z+w,\qquad \bar x+\bar y=\bar z+\bar w\pmod q
\]
的单位解数。消去 \(w\)，必有 \(q\mid (x+y)(z-x)(y-z)\)。从 \((x,y,z)\) 到这三个因子的线性映射每个像至多有两个原像，因为 \(2x=(x+y)-(z-x)-(y-z)\)。模 \(q\) 满足 \(q\mid ABC\) 的三元组至多 \(q^2\tau_3(q)\) 个，逐素数幂将所需指数分配给三个坐标即可。四次绝对矩因而至多 \(2q^4\tau_3(q)\)。作单位缩放 \(x\mapsto ux\)，当 \(b\) 可逆时给出 \(\varphi(q)\) 个不同且等值的频率对。利用 \(q/\varphi(q)\le\tau(q)\) 得 (8)。

长度至多 \(T\) 的任意整数区间上，单位条件下的倒数相位和于是至多
\[
 O_\epsilon((1+T/q)q^{3/4+\epsilon}).                          \tag{9}
\]
整段按周期拆开，最后不满一个周期的区间用有限傅里叶展开，其归一化系数绝对值和为 \(O(\log(2q))\)，由等比和公式即得。如改为要求 \((x,E)=1\)，其中 \(q\mid E\le X\)，对 \(E\) 中不整除 \(q\) 的素因子用莫比乌斯容斥，再令 \(x=hz\)。此时 \((h,q)=1\)，倒数频率仍可逆，代价至多多一个 \(O_\epsilon(X^\epsilon)\) 因子。

### 3.2. 倒数集合的四次能量

设 \(X^{0.09}\ll U\ll X^{0.415}\)，\(X^{0.491}\le q\le X^{0.505}\)。在 \([1,C U]\) 中取任意单位子集，\(C\) 为固定常数，令 \(R_\sigma\) 为 \(\bar x+\bar y\equiv\sigma\pmod q\) 的有序解数。则
\[
 E_2(U)=\sum_{\sigma\bmod q}R_\sigma^2
       \ll_\epsilon (U^2+U^{7/2}/\sqrt q)X^\epsilon.             \tag{10}
\]
对每个 \(\sigma\)，将 \(j\sigma\bmod q\) 的点在圆周上作鸽巢分割，取
\[
 1\le a\le\sqrt{qU},\qquad b\equiv a\sigma\pmod q,\qquad
 |b|\ll \sqrt{q/U}.
\]
若 \(b\ne0\)，有 \(bxy-a(x+y)=kq\)，其中 \(|k|\ll U^{3/2}/\sqrt q\)。对固定的 \(k\)，
\[
 (bx-a)(by-a)=a^2+bkq.
\]
右端非零，否则 \(q\mid a^2\) 给出 \((a,q)\ge\sqrt q\)，而 \((a,q)\mid b\)，这与 \(0<|b|\ll\sqrt{q/U}\) 矛盾。由有符号整数因子分解，每个 \(k\) 只有 \(O_\epsilon(X^\epsilon)\) 个解。乘上 \(\sum R_\sigma\ll U^2\) 得到这部分的界。

若 \(b=0\)，则 \(h=(\sigma,q)\ge\sqrt{q/U}\)。对于每个这样的 \(h\mid q\)，所有满足 \(h\mid \sigma\) 的解都满足 \(h\mid x+y\)。正整数 \(x+y\le2CU\) 有 \(O(U/h)\) 个可选倍数，每个给出 \(O(U)\) 对，故 \(\sum_{\sigma:h\mid\sigma}R_\sigma\ll U^2/h\)。又因 \(CU<q\)，固定 \(x,\sigma\) 至多有一个 \(y\)，故 \(R_\sigma\ll U\)。对这些 \(h\) 求和即得 (10)。这一步包括复合模数和 \(\sigma=0\)。

### 3.3. 莫比乌斯倒数和

设
\[
 \tfrac12 X^{0.497}\le A\le X^{0.505},\qquad
 X^{0.491}\le q\le X^{0.505},\quad q\mid E\le X,\quad (b,q)=1.
\]
对任意区间 \(I\subset[A,2A]\)，一致地有
\[
 \sum_{\substack{u\in I\\(u,E)=1}}\mu(u)\mathrm e(b\bar u/q)
       \ll_\epsilon A X^{-0.015+\epsilon}.                      \tag{11}
\]
去掉 \(\mu\) 时同样成立，直接用 (9)。

证明用一个有限卷积恒等式。设 \(M_0(s)=\sum_{j\le (2A)^{1/4}}\mu(j)j^{-s}\)。在 \(u\le2A\) 处，\(1/\zeta(s)\) 与
\[
 M_0(s)\sum_{j=0}^3(1-\zeta(s)M_0(s))^j
\]
的系数相同，因为余下的 \((1-\zeta M_0)^4/\zeta\) 在这些位置的系数全为零。展开后仅有至多四个长度受限的 \(\mu\) 变量和至多三个无权变量。全部分成二进区间，只保留乘积区间与 \(I\) 相交的盒子。所有变量须与 \(E\) 互素。

若一个无权变量所在二进区间的下端 \(T\ge X^{0.4}\)，先固定其余变量。乘积限制在此变量上给出一个区间，应用 (9)。相对平凡的长度 \(T\) 界节省到
\[
 O_\epsilon\bigl((q^{3/4}/T+q^{-1/4})X^\epsilon\bigr)
       \ll_\epsilon X^{-0.021+\epsilon}.
\]
其余情形，把各变量分成两组，其下端乘积记为 \(U,V\)，满足 \(UV\asymp A\)，且 \(U,V\gg X^{0.09}\)。若某个下端至少为 \(X^{0.09}\)，可单独成组，因为其下端小于 \(X^{0.4}\)。否则逐个相乘直到刚刚达到 \(X^{0.09}\)，也满足要求。因此 \(U,V\ll X^{0.415}\)。

乘积的区间限制可拆成两个独立权，代价为 \(O(\log X)\)。为看清这一点，只须处理 \(uv\le B\)。将可能的 \(u\) 和所有 \(B/v\) 合并排序，相等时 \(u\) 排在前面，以两个秩的差判断不等式。在模数超过两倍总秩数的循环群上，对非正差值的区间指示作有限傅里叶展开即可。每个频率分成一个只依赖 \(u\) 和一个只依赖 \(v\) 的单位模权，总系数绝对值和为 \(O(\log X)\)。

合并每组内相同的乘积，所得系数由固定阶除数函数控制。故只需估计
\[
 B_*=\sum_{u,v}\alpha_u\beta_v\,\mathrm e(b\bar u\bar v/q)
\]
其中两组分别在 \([1,CU],[1,CV]\) 的单位类内，系数可先除以 \(O_\epsilon(X^\epsilon)\) 使其模长至多为 1。对 \(u\) 用 Cauchy 不等式，再将 \(\bar v_1-\bar v_2\) 相同的项合并为 \(\gamma_\sigma\)，则
\[
 |B_*|^2\ll U\sum_\sigma |\gamma_\sigma|
        \left|\sum_{u}\mathrm e(b\bar u\sigma/q)\right|,
 \qquad
 \sum|\gamma_\sigma|\ll V^2,\quad \sum|\gamma_\sigma|^2\le E_2(V).
\]
差的能量与和的能量相同。对右侧用 Hölder，指数 \(2,4,4\)，将 \(|\gamma_\sigma|\) 拆成两个平方根，并用加法正交，得到
\[
 |B_*|^8\ll (UV)^4 q E_2(U) E_2(V).
\]
除以 \((UV)^8\) 后，由 (10) 得上界
\[
 \ll_\epsilon X^\epsilon\frac{q}{(UV)^2}
 (1+U^{3/2}/\sqrt q)(1+V^{3/2}/\sqrt q).
\]
括号相乘的四项分别至多为常数乘
\(X^{0.505-2\cdot0.497}\)、
\(X^{(0.505-0.497)/2-1.5\cdot0.09}\)（两项）和
\(X^{-0.497/2}\)。最差指数为 \(-0.131\)。开八次方后仍足以给出 (11)，含全部盒子及固定阶除数函数的损失。

## 4. 中央区间

下面证明
\[
 \sum_{\substack{rd+se=N\\d,e>D,\ de\le Z}}
 \mu(d)\mu(e)\log r\log s\ll_\epsilon X^{0.999+\epsilon}.       \tag{12}
\]
若 \((e,N)>X^{0.001}\)，取 \(h=(e,N)\)。有 \(h\mid N\) 且 \(h\mid se\)。对 \(1\le se<N\) 先选这个倍数，再对 \(se,N-se\) 作因子分解，即知这些项绝对值之和为
\(O_\epsilon(X^\epsilon\sum_{h\mid N,\ h>X^{0.001}} X/h)
=O_\epsilon(X^{0.999+\epsilon})\)。

以下固定余下的平方自由 \(e\)。置 \(g=(d,e)\mid(e,N)\)，\(d=gu,\ e=gv,\ M=N/g\)。非零项要求 \((u,e)=1\)，且 \(\mu(d)=\mu(g)\mu(u)\)。反之，固定 \(g\mid(e,N)\) 后，这个互素条件保证 \((d,e)=g\)。分块 \(u\in[A,2A)\)，此时
\[
 X^{0.497}\le u\le X^{0.505},\qquad v\ge X^{0.497},
 \qquad \frac{M}{Av}=\frac{N}{Ae}\ll X^{0.005}.
\]
在各块内保留原有的上下截断。用
\[
 \log r\log s=\int_1^{2X}\int_1^{2X}
 1_{\xi<r,\ \eta\le s}\,\frac{d\xi}{\xi}\frac{d\eta}{\eta}
\]
分离两个权。此处 \(1\le r,s\le2X\)。固定 \(\xi,\eta\) 后，需数
\[
 r\equiv M\bar u\pmod v,\qquad \xi<r\le (M-v\eta)/u.
\]
上端不超过 \(\xi\) 的 \(u\) 项直接删掉，这只会再给一个区间限制。记 \(\psi(t)=\{t\}-1/2\)。精确计数等于
\[
 \frac{(M-v\eta)/u-\xi}{v}
 +\psi\!\left(\frac{\xi-M\bar u}{v}\right)
 -\psi\!\left(\frac{(M-v\eta)/u-M\bar u}{v}\right).            \tag{13}
\]
第一项是单调的非负函数，至多 \(M/(Av)\)。对 \(\mu(u)1_{(u,e)=1}\) 用 (4) 及分部求和，这一项在块内给出 \(O_\epsilon(X^{0.005+\epsilon}A^{1/2})\)。

对两个锯齿项均取 \(K\) 为不超过 \(X^{0.005}\) 的最大 2 的整数次幂。为明确截断误差，设
\[
 F_k(t)=k^{-1}\left|\sum_{j=0}^{k-1}\mathrm e(jt)\right|^2 .
\]
将 \(\psi\) 与 \(F_K\) 在模 1 意义下卷积。所得三角多项式常数项为零，非零频率 \(0<|h|<K\) 的系数为 \(O(1/|h|)\)。逐点误差被
\[
 C\min(1,(K\|t\|)^{-1})
 \ \le\ \frac{C'}K\sum_{\substack{k\le K\\k=2^j,\ j\ge0}}F_k(t)
                                                                    \tag{14}
\]
控制，\(\|t\|\) 表示到最近整数的距离。第一界由核的偶性及
\(F_K(y)\ll\min(K,1/(K\|y\|^2))\) 得到，因为没有跨过跳跃点时线性部分成对抵消。第二界取不超过 \(\min(K,1/(2\|t\|))\) 的最大 2 的整数次幂，利用 \(\|t\|\le1/(2k)\) 时 \(F_k(t)\gg k\)。整数处直接取 \(k=K\)。

对任一非零频率 \(h\)，倒数部分约分后的模数为
\[
 q=\frac v{(v,hM)}\ge \frac e{|h|(e,N)}\ge X^{0.492},
 \qquad q\mid e,\qquad q\le X^{0.505}.
\]
相位分子与这个模数互素。上端附加的普通相位
\(\mathrm e(h(M-v\eta)/(uv))\) 在本区间的总变差为
\(O(|h| M/(Av))=O(X^{0.010})\)，下端附加的相位是常数。由 (11) 及分部求和，每个非零频率的块和为
\(O_\epsilon(A X^{-0.005+\epsilon})\)。对卷积多项式用带 \(\mu\) 的 (11)，对 (14) 先取原系数绝对值并上界为 \(1_{(u,e)=1}\)，再对正的主控多项式使用无 \(\mu\) 的版本。两种多项式的系数绝对值和均为 \(O(\log X)\)，(14) 的常数项贡献 \(O(A\log X/K)\)。故 (13) 的块和总计
\[
 O_\epsilon(A X^{-0.005+\epsilon}).
\]
二重积分至多损失两个对数。对固定的 \(e,g\)，各块的 \(A\) 之和为 \(O(Z/(ge))\)。利用
\(\sum_{e\le X^{0.505}}e^{-1}\sum_{g\mid(e,N)}g^{-1}\ll_\epsilon X^\epsilon\)，得到这部分的总界 \(O_\epsilon(X^{0.998+\epsilon})\)。加回最初的大公因子部分，即证 (12)。

## 5. 剩余的仿射相关

展开 (7) 中的 \(V\star V\)，用 (12) 删去中央区间。余下有 \(de>Z\)，因而 \(rs<4X^{0.997}\)，而 \(r=1\) 或 \(s=1\) 的权为零。这样的 \((r,s)\) 至多 \(O(X^{0.997}\log X)\) 个，故 \(H_{r,s}<X^{0.001}\) 的行按绝对值计总共至多 \(O(X^{0.998}\log^3 X)\)。这证明了 (1)。

现在才引入附加假设。对 (1) 中非空的行，置 \(g=(r,s)\mid N,\ u=r/g,\ v=s/g\)。正整数解沿方向 \((v,-u)\) 排列。约束 \(d,e>D\) 给出一个区间，\(de>Z\) 也给出一个区间，因为乘积沿该方向为开口向下的二次函数。所以解对应连续的 \(H=H_{r,s}\) 个整数。把第一项写成 \((d_1,e_1)\)，两条一次式为
\[
 d=vt+d_1-v,\qquad e=-ut+e_1+u,\qquad 1\le t\le H .
\]
行列式的绝对值为 \(v e_1+u d_1=N/g>0\)。四个系数的绝对值至多 \(4X\)，当 \(H\ge X^{0.001}\) 且 \(X\) 充分大时，这不超过 \(H^{1001}\)。故 (2) 给出
\[
 |C_{r,s}|\ll H_{r,s}/(\log X)^{10}.
\]
又因步长为 \(v\)，
\[
 H_{r,s}\le 1+\frac{N}{rv}
      =1+\frac{N g}{rs}\ll \frac{Xg}{rs}.
\]
按 \(g\mid N\) 分类并去掉 \((u,v)=1\) 限制，得到
\[
 \sum H_{r,s}\ll X\sum_{g\mid N}\frac1g
      \left(\sum_{j\le 2X}\frac1j\right)^2
 \ll X\log^3 X .
\]
再计入 \((\log r)(\log s)\ll\log^2 X\)，可知 (1) 的长行总贡献为 \(O(X/\log^5 X)\)。

在 \(n\le2X\) 内，指数至少为 2 的素数幂有 \(O(\sqrt X\log X)\) 个，由逐指数计数可见。凡至少一端为这种数的项，总权至多 \(O(\sqrt X\log^3 X)\)。真素数对的单项权至多为 \(\log^2 N\)，因此 (3) 成立。

最后，若不用 (2)，也可将 (1) 左侧直接换成
\(\sum_{p+q=N}(\log p)(\log q)\)，误差阶不变。当前未解决的工作是给长行带符号和建立足够的下界。本文所证的中央区间幂省并未覆盖所有长行。

## 6. 可以用行间均方代替逐行假设

以下仍只用题设 GRH 推平均界。取二进块 \(r\sim P,\ s\sim Q\)，即 \(P\le r<2P,\ Q\le s<2Q\)，保留 \(r,s\ge2\)。只须考虑 \(PQ\le4X^{0.997}\)。令
\[
 E_{P,Q}(N)=\sum_{\substack{r\sim P,\ s\sim Q\\ H_{r,s}\ge X^{0.001}}}|C_{r,s}|^2.
\]
对任意固定 \(\epsilon>0\)，有
\[
 \sum_{X\le N\le2X} E_{P,Q}(N)
 \ll_\epsilon X^{2+\epsilon}\left(1+\frac{\sqrt X}{\max(P,Q)}\right). \tag{15}
\]
这里左侧也可包括奇数 \(N\)，只需按第 1 节的整数方程定义各行。

为证 (15)，去掉行长限制扩大左端。设 \(P\ge Q\)。条件 \(de>Z\) 用截断 Perron 反演分离，将阈值改为 \(\lfloor Z\rfloor+1/2\)。实部 \(1/\log X\)，虚部高度 \(X^{12}\)，因 \(d,e\le2X\) 且到半整数截点的距离至少 \(1/2\)，单项误差 \(O(X^{-10})\)。两组变量上的权为 \(d^{1/\log X+it}, e^{1/\log X+it}\)，积分绝对质量 \(O(\log X)\)。把 \(d>D,e>D\) 分二进区间，尺度分别为 \(U,V\)，只用 \(PU,QV\le2X\) 的块。各块内 \(rd,se\) 的其它截断由抽取 \(N\) 的系数自动实现。

对第一组指数和 \(F_r(\xi)=\sum_{d\sim U,d>D}\mu(d)d^{1/\log X+it}\mathrm e(rd\xi)\)，由 jiu1_r2.md 第 3 节采样证明的倒数第二个估计，有
\[
 \sum_{r\sim P}|F_r(\xi)|^2\ll_\epsilon U(\sqrt X+P)X^\epsilon .
\]
具体地，将那里的 \(qH+P\) 保留，不要求 \(P\le\sqrt X\)。按 \(k=(d,q)\) 分组时用
\(\mu(kn)=\mu(k)\mu(n)1_{(k,n)=1}\)。特征模数可扩为原模数与 \(k\) 的最小公倍数，加入主特征的互素限制；第 2 节 \(1/L\) 的 Perron 论证允许多项式高度的虚部。实部的小幂用分部求和或吸收入光滑截断。第二组 \(G_s(\xi)\) 类似定义，直接用正交得 \(\int_0^1\sum_{s\sim Q}|G_s|^2\ll QV\)。于是对 \(N\) 求平方和并对 \(r,s\) 求和，至多
\[
 \int_0^1\left(\sum_{r\sim P}|F_r|^2\right)
 \left(\sum_{s\sim Q}|G_s|^2\right)d\xi
 \ll_\epsilon X^{2+\epsilon}(1+\sqrt X/P).
\]
各块及 Perron 积分用 \(L^2\) 三角不等式，吸收对数，即得 (15)。

**可替代 (2) 的额外条件。** 对某个固定 \(\delta>0\)，每个充分大的 \(X\) 与每个所需的块，都有
\[
 \max_{\substack{X\le N\le2X\\N\ {\rm even}}}E_{P,Q}(N)
 \le X^{0.0015-\delta}\cdot\frac1X\sum_{X\le M\le2X}E_{P,Q}(M).
 \tag{16}
\]
也可直接假设 (15) 除以 \(X\) 后的右端再乘 \(X^{0.0015-\delta}\) 作为每个中心的统一上界。两种版本只约束块内平方总量，都允许个别长行完全不消去。没有证据能把它们称为哥德巴赫的必然推论。

事实上 Cauchy 不等式给出块内绝对值和的平方上界 \(PQ\,E_{P,Q}\)，而
\[
 PQ\left(1+\sqrt X/\max(P,Q)\right)
 \le4X^{0.997}+2X^{0.9985}.
\]
结合 (15)、(16)，每个块上的绝对值总和为 \(O_\epsilon(X^{1-\delta/2+\epsilon})\)。加回两个对数权并对二进块求和，由 (1) 得逐个偶数的主项加幂次误差，故也有 (3)。这里平方上界控制的是真实长行上的双符号和，并未把 \(\mu(d)\) 和 \(\mu(e)\) 两端先分别取绝对值。
