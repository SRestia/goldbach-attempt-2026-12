# 第二轮主路线：只在整数乘积上测试两个刘维尔符号

本稿与 jiu1_r2.md 共用其中第 2 节的 GRH 推论 (7) 及第 3 节的采样不等式 (8)。均有推导。这里的附加条件没有素数列、素数幂列、待求配对数或依赖于这些数据的权。该条件仍未在每个中心证明。不能仅凭其形式就说它在逻辑上比哥德巴赫弱。

## 1. 声明

令 \(\lambda(n)=(-1)^{\Omega(n)}\)。对实数 \(1\le r,s\le N\)，取全部正整数解
\[
 dm+en=N,\qquad (dmen,30)=1,\qquad d\le r<m,\quad e\le s<n.
\]
对这些解分别求和
\[
 U_N(r,s)=\sum\lambda(m)\lambda(n),\qquad
 V_N(r,s)=\sum\lambda(m)\lambda(e).
\]
记
\[
 J(N)=\frac14\int_1^N\int_1^N
 (|U_N(r,s)|+2|V_N(r,s)|)\frac{dr}{r}\frac{ds}{s}.
\]
这里先对同一组矩形内的所有解作带符号求和，再取绝对值。定义 \(\mathfrak S(N)\) 同 jiu1_r2.md，\(R(N)\) 计有序素数配对。

**结论。** 对所有充分大的偶数，在题设 GRH 下，
\[
 \boxed{(\log N)^2 R(N)\ \ge\
             0.47\,\mathfrak S(N)N-J(N).} \tag{1}
\]
对每个 \(\epsilon>0\) 另有
\[
 \sum_{X\le N\le2X}J(N)^2\ll_\epsilon X^{5/2+\epsilon}. \tag{2}
\]
所以一个足够的额外假设是，对每个充分大偶数有
\[
 J(N)\le 3N/8. \tag{H}
\]
更强且更容易表述的充分条件是两个矩形和都一致不超过 \(N/(2\log^2 N)\) 的绝对值。由 \(\mathfrak S(N)>1.32\)，(H) 给出逐点下界
\[
 \boxed{R(N)\ge0.24\,N/\log^2 N.}
\]
相比于在每个矩形上设上界，(H) 允许部分矩形有任意大的偏差。由 (2)，(H) 在任意二进区间最多只可能有 \(O_\epsilon(X^{1/2+\epsilon})\) 个例外。这个幂次上界没有消去最后的例外。

## 2. 未加权真值及精确分解

令 \(\log^+x=\max(0,\log x)\)，并定义
\[
 F(x)=1_{(x,30)=1}\sum_{d\mid x}\lambda(d)\log^+\frac{\sqrt x}{d},
 \quad G(x)=\lambda(x)F(x),\qquad B(x)=F(x)-G(x).
\]
以下用 \([A,C]_N=\sum_{1\le x<N}A(x)C(N-x)\)。因
\(\lambda(x)\lambda(d)=\lambda(x/d)\) 当 \(d\mid x\)，且
\[
 \log^+(\sqrt{dm}/d)=\frac12\int_1^N1_{d\le r<m}\frac{dr}{r}
 \qquad(dm<N),
\]
有
\[
 [B,B]_N=[F,F]_N+[G,G]_N-2[G,F]_N\ \ge\ [F,F]_N-J(N). \tag{3}
\]

记 \(\Lambda_{\rm odd}(p^j)=\log p\) 当 \(j\) 为正奇数，余处为 0。关键恒等式为
\[
 B(x)=1_{(x,30)=1}\sum_{h^2\mid x}\Lambda_{\rm odd}(x/h^2). \tag{4}
\]
证明时把 \(d\) 与 \(x/d\) 配对，未截断的和为
\(\sum_{d\mid x}\lambda(d)(\log\sqrt x-\log d)\)。暂去掉互素指示，令 \(A(s)=\zeta(2s)/\zeta(s)\) 为 \(\lambda\) 的 Dirichlet 级数。上式的级数在 \(\Re s>1\) 等于
\[
 \tfrac12(A'(s)\zeta(s)-A(s)\zeta'(s))
 =\zeta(2s)\big(\zeta'(2s)/\zeta(2s)-\zeta'(s)/\zeta(s)\big).
\]
括号内正好只留奇指数素幂。恢复互素指示即得 (4)。因此 \(0\le B(x)\le\log x\)。若 \((x,30)=1\) 且 \(x\) 只有一个素因子 \(p\) 的指数为奇数 \(j\)，右侧为 \((j+1)\log p/2\)，其余情况为零。

这里的 \(\lambda(d)\)、每个真约数的系数 1、\(\log d\) 和整数分解都取真实值。删掉的素数 \(p>5\) 在 (4) 仍有 \(B(p)=\log p\)。这是完全积性重标无法保留的所需逐点赋值。带符号合数影子也不能把 (4) 右侧改为任意合数权，后面扣除的每个污染项必须来自指定的 \(h^2p^j\)，系数固定且非负。

## 3. 估计无交叉符号的主项

设
\[
 \rho=\#\{b\bmod30:(b(N-b),30)=1\}
      =\prod_{\ell\mid30}(\ell-2+1_{\ell\mid N}).
\]
展开 \([F,F]_N\)。对 \((de,30)=1\)，记
\[
 W_{d,e}(x)=\log^+(\sqrt x/d)\log^+(\sqrt{N-x}/e).
\]
当 \((d,e)\nmid N\) 时无解。否则满足两条整除条件及互素条件的 \(x\) 分布在模 \(30[d,e]\) 的 \(\rho\) 个类中。\(W_{d,e}\) 在正支撑上单峰，因为两个正因子的对数均为凹函数。用每个水平集为区间这一事实逐层积分，一条同余类加权和与密度积分之差不超过 \(\max W_{d,e}\)。因此总误差不超过
\[
 \rho\left(\sum_{\substack{d\le\sqrt N\\(d,30)=1}}
                    \log(\sqrt N/d)\right)^2
 =\rho(8/30)^2 N+o(N).
\]
因 \(\rho/\mathfrak S(N)\le3/1.32\)，该项不超过 \(0.162\,\mathfrak S(N)N+o(N)\)。这里 \(\mathfrak S(N)\ge2\prod_{\ell>2}(1-1/(\ell-1)^2)>1.32\)，有限积后的尾部可用全体整数的望远镜积下界核验。

令
\[
 W(t)=\sum_{(m,30)=1}\frac{\lambda(m)}m\log^+(t/m),
 \qquad C=\zeta(2)\prod_{\ell\mid30}(1+1/\ell).
\]
由 (7) 分部求和，\(W(t)=C+O(t^{-1/4})\)，对 \(t<1\) 也成立。具体地，受限级数 \(A(s)\prod_{\ell\mid30}(1+\ell^{-s})\) 在 1 处为 0、导数为 \(C\)，截断的两个尾和用 \(O(t^{1/2+\epsilon})\) 的前缀和控制。

写 \(h=(d,e)\)，再用 \(\mu(k)\) 去掉约去 \(h\) 后的互素条件，\(\lambda(h)^2=\lambda(k)^2=1\)。密度积分的被积函数为
\[
 \frac{\rho}{30}
 \sum_{\substack{h\mid N\\(h,30)=1}}\frac1h
 \sum_{(k,30)=1}\frac{\mu(k)}{k^2}
 W\left(\frac{\sqrt x}{hk}\right)
 W\left(\frac{\sqrt{N-x}}{hk}\right).
\]
把两个 \(W\) 都替为 \(C\)，利用 \(W\) 一致有界，积分误差为 \(O_\epsilon(N^{7/8+\epsilon})\)。主常数是
\[
 \frac{\rho}{30}C^2\prod_{\ell\ge7}(1-\ell^{-2})
       \sum_{\substack{h\mid N\\(h,30)=1}}\frac1h
 =\mathfrak S(N)(1+\beta_N).
\]
把 \(\mathfrak S\) 的局部因子写为 \(S_\ell(t)\)，其中 \(t=v_\ell(N)\)，则
\[
 S_\ell(0)=\frac{\ell(\ell-2)}{(\ell-1)^2},\qquad
 S_\ell(t)=\frac{\ell}{\ell-1}\ (t\ge1).
\]
对 \(\ell=2\) 只用 \(t\ge1\)。逐素数相除，\(\ell\mid30\) 时比值为 1，而 \(\ell\ge7\) 时比值为
\[
 D_\ell(t)=
 \begin{cases}
 1+2/((\ell+1)(\ell-2)),&t=0,\\
 \dfrac{\ell}{\ell+1}\sum_{j=0}^t\ell^{-j},&t\ge1 .
 \end{cases} \tag{5}
\]
因此 \(1+\beta_N=\prod_{\ell\ge7}D_\ell(v_\ell(N))\)，且
\[
 0\le\beta_N\le\prod_{\ell\ge7}D_\ell(0)-1<0.122. \tag{6}
\]
尾部可用 \(\sum_{m>B}2/((m+1)(m-2))\le 2/(B-2)\) 控制其对数。

## 4. 平方及素数幂的污染上界

由 (4)，若某一端含 \(x=j^2p^u,\ u\ge3\) 奇，则按 \(j\) 求和计位置数至多 \(O(\sqrt N\sum_p\sum_{u\ge3}p^{-u/2})=O(\sqrt N)\)，总权 \(o(N)\)。若 \(j>\log^4 N\)，按 \(j^2\mid x\) 计位置数至多 \(O(N/\log^4 N)\)，总权也为 \(o(N)\)。两端相同处理。只剩
\[
 j^2p+k^2q=N,\qquad (jk,30)=1,\quad j,k\le\log^4 N.
\]
放宽 \(p,q\) 的互素条件只会增大上界。\(j=k=1\) 留作真素数配对。写 \(h=(j,k)\)，须有 \(h^2\mid N\)，并置
\[
 A=(j/h)^2,\quad B_0=(k/h)^2,\quad M=N/h^2.
\]
则 \((A,B_0)=1\)。若 \((AB_0,M)>1\)，某素数必强制等于 \(p\) 或 \(q\)，每个 \(j,k\) 至多 \(O(\log N)\) 种可能，求和可忽略。

其余情形有如下上界，对这些对数幂大小的参数一致成立，
\[
 \sum_{Ap+B_0q=M}\log p\log q
 \le (4+o(1))\frac{M}{AB_0}\mathfrak S(AB_0M)+O(N/\log^{20}N).
 \tag{7}
\]
这里常数 4 也可先替换为任意固定的 \(4+\eta\)，最后令 \(\eta\downarrow0\)。证明如下。以 \(p\le M/A,\ Ap\equiv M\bmod B_0\) 的素数为样本，取 \(\log p\) 权，筛 \(q=(M-Ap)/B_0\)。跳过整除 \(2AM\) 的素数。对其它素数 \(\ell\)，若 \(\ell\mid B_0\) 则筛密度 \(g(\ell)=1/\ell\)，否则为 \(1/(\ell-1)\)。每个平方自由筛模 \(d\) 的和是模 \(B_0d\) 的一个可逆类，主质量 \(M/(A\varphi(B_0))\) 乘 \(g(d)\)，GRH 误差 \(O(\sqrt N\log^4 N)\)。

取 \(Z=N^{1/4-\epsilon_0}\)，用第一轮 jiu1_proof.md 第 2 节的平方权推导，改用 \(b(d)=\prod_{\ell\mid d}g(\ell)/(1-g(\ell))\)，\(G=\sum_{d\le Z}b(d)\)（只取允许的平方自由 \(d\)）。其中倍数反演系数还满足
\[
 |c_d|\le b(d)/g(d)\le\tau(d).
\]
这是因为反演时所有 \(d\) 的倍数的 \(b\) 之和至多 \(b(d)G\)。故展开平方后的累计误差 \(O(\sqrt N\,Z^2\log^{O(1)}N)\) 足够小。另补上 \(q\le Z\) 的至多 \(Z\) 个例外。

若对所有奇素数先取 \(b_0(\ell)=1/(\ell-2)\)，则
\[
 G_0(Z)\sim\frac{\log Z}{2\prod_{\ell>2}(1-1/(\ell-1)^2)}.
\]
直接把平方自由支撑上的 \(b_0\) 写成 \(n\mapsto1/n\) 与一个绝对可和函数的卷积。后者的局部多项式为 \((1+z/(\ell-2))(1-z/\ell)\)，在 2 处为 \(1-z/2\)，在 \(z=1\) 的乘积就是上式系数。逐个降低局部 \(b_0(\ell)\) 到实际 \(b(\ell)\)（跳过时取 0），每次 \(G\) 的比值至少为 \((1+b(\ell))/(1+b_0(\ell))\)，因为除去该素数后的两个和满足 \(G'(Z/\ell)\le G'(Z)\)。于是
\[
 G\ge(1-o(1))\,\frac{B_0}{\varphi(B_0)}
             \frac{\log Z}{\mathfrak S(AB_0M)}.
\]
最后乘上 \(\log q\le\log N\)，即得 (7) 的任意 \(4+\eta\) 版本。

现在求和 (7) 的主项，暂时包含 \(j=k=1\)，并把正项扩充至所有与 30 互素的 \(j,k\)。除以 \(N\mathfrak S(N)\) 并去掉 \(4+\eta\)，局部因子恰为 (5)。具体地，令 \(c=v_\ell(h),\,t=v_\ell(N)\)，\(2c\le t\)。若 \(2c<t\)，则 \(\ell\nmid AB_0\)，贡献 \(\ell^{-2c}\)。若 \(2c=t\)，可让 \(A\) 或 \(B_0\) 有任意正偶指数，合计贡献
\[
 \ell^{-2c}\frac{S_\ell(0)}{S_\ell(t)}
 \left(1+\frac{2}{(\ell+1)(\ell-2)}\right).
\]
对 \(c\) 求和，按 \(t=0\)、正奇数、正偶数分别化简即得 \(D_\ell(t)\)。去掉 \(j=k=1\) 后平方污染上界为 \((4+\eta)\beta_N\mathfrak S(N)N+o(N)\)。

由 (3)、(6)，扣除污染后
\[
 R(N)\log^2 N\ge
 (1-0.162-(3+\eta)\,0.122)\mathfrak S(N)N-J(N)-o(N).
\]
取充分小的固定 \(\eta\)，即可得到 (1)。

## 5. 无需附加假设的均方估计

固定 \(r,s\) 和二进区间 \(X\le N\le2X\)，在计数中两对变量分别取至多 \(2X\)，并令 \(d,e\le\sqrt{2X}\)。对第一对变量可按 \(d\sim D,m\sim M,DM\le2X\) 分块，只用满足矩形区间的变量，各自区间可以独立截短。由于 \(d\le r<m\)，所有有效项的 \(d\) 都不超过 \(\sqrt{2X}\)。不妨把每对变量中 \(dm>2X\) 的项也保留在这些盒中，它们不能贡献所需的系数。

由 jiu1_r2.md 的 (8) 及 Cauchy 不等式，每个这样的块满足
\[
 \sup_\xi\left|\sum_{\substack{d\sim D,m\sim M\\d\le r<m,\ (dm,30)=1}}
           \lambda(m)e(\xi dm)\right|
 \ll_\epsilon (DM\sqrt X)^{1/2}X^\epsilon\ll_\epsilon X^{3/4+\epsilon}.
\]
其中 \(m\) 的互素条件用 30 的有限个约数容斥，(8) 中的特征和可在任意子区间使用。第二对变量无论把符号放在哪一端，按 \(en\) 合并系数后每项不超过约数函数，故指数和的 \(L^2\) 范数平方至多 \(O_\epsilon(X^{1+\epsilon})\)。对卷积系数用 Parseval，吸收二进块数，一致地得到
\[
 \sum_{X\le N\le2X}(|U_N(r,s)|^2+|V_N(r,s)|^2)
 \ll_\epsilon X^{5/2+\epsilon}.
\]
将积分上界扩大到 \(2X\)，乘积测度全量为 \(\log^2(2X)\)，用积分形式的三角不等式即得 (2)。

## 6. 限度

逻辑上 (H) 加上题设 GRH 给出定量下界，不能称为已证或严格由原猜想推出。其可独立检验之处是只计矩形内的整数解，不对任何变量作素数筛选，甚至不需要知道 \(R(N)\)。对所有 \(N\) 的均方已控制，缺口是少数大值。假设若改成只控制两个因子各自的平方和，(3) 中就没有相应的交叉项估计。证明没有作这种替换。

## 7. 只保留不利符号

实际代回 (3) 时，\(U_N>0\) 与 \(V_N<0\) 的矩形都在提高下界。令 \(w_+=\max(w,0)\)，定义
\[
 J_-(N)=\tfrac14\int_1^N\int_1^N
 \big((-U_N(r,s))_+ +2(V_N(r,s))_+\big)\frac{dr}{r}\frac{ds}{s}.
\]
在 (1) 及 (2) 中都可将 \(J\) 换成 \(J_-\)，因 (3) 的差额是有符号积分，且 \(0\le J_-\le J\)。一个更宽的充分条件是
\[
 J_-(N)\le0.40\,\mathfrak S(N)N. \tag{H-}
\]
于是 \(R(N)\ge0.07\,\mathfrak S(N)N/\log^2N\)。这仍然是条件命题。特别要避免把“只保留不利符号”理解为消去了真正的配对相关。

### 有限检查

运行 jiu1_r2_liouville.py。程序独立地按全部整数四元组更新每个 \([d,m)\times[e,n)\) 的常数贡献，再沿全部断点扫描，取对数面积。矩形计数及符号用整数，面积用双精度。另以约数分解直接计算 \(F,G\)，以平方乘奇素数幂直接计算 \(B\)，重算三个卷积，逐一比对有符号积分。程序还用有理数及尾部界验证两项欧拉积常数。

首批 12 个偶数中，逐矩形的强条件全部未通过，原条件 (H) 有 3 个通过。观察首批结果后单列条件 (H-)，并加入另一批 12 个偶数。两批均通过 (H-)，\(J_-/(\mathfrak S(N)N)\) 用 \(1.32\) 代替奇异级数的基础常数所给上估值，首批最大约为 0.105643，后批最大约为 0.013309。样本刻意覆盖了多种整除情形，不是随机统计推断。有限失败不否定只要求充分大 \(N\) 的假设，有限成功也不能证明它。
