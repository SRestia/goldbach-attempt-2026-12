# 第二轮对偶构造　压缩超界模数与去掉小乘子

设 $X$ 是充分大的偶数，$L=\log X$，$\mathfrak S(X)$ 如中心截断文件。下面以任务书允许的 GRH 为假设。此处的 $R_0(X)$ 为不带权的有序素数配对数，$R_\Lambda(X)=\sum_{a+b=X}\Lambda(a)\Lambda(b)$。

## 1. 第一轮对偶问题的解析逼近

记 $B_X=\{X-p:p<X,\ p\text{ 为素数}\}$，$P(b)=1_{\mathbb P}(b)$，$A_{d,b}=1_{d\mid b}$。采用第一轮的界 $0\le w_b\le2$，$Aw=A\mathbf1$。令 $M_D(X)=\min\sum P(b)w_b$。对任意固定
\[
 0<\alpha<\tfrac12,\quad \alpha<\beta<1-\alpha,\quad
 V=L^\alpha,\quad W=L^\beta,\quad D=X/V
\]
构造如下系数 $y_d$，其支撑为整数 $d\le D$。记 $Y(b)=\sum_{d\mid b}y_d$。下面证明
\[
 \boxed{\sum_{b\in B_X}|P(b)-Y(b)|
 \ll_{\alpha,\beta}
 \frac{\mathfrak S(X) X}{L^2\sqrt{\log L}}.} \tag{1}
\]
因此合数端的正部总和也满足同一上界，而且
\[
 0\le R_0(X)-M_D(X)
 \ll_{\alpha,\beta}\frac{\mathfrak S(X) X}{L^2\sqrt{\log L}} .
\]
最后一步也可直接由 $|1-w_b|\le1$ 和 $\sum_b Y(b)(1-w_b)=0$ 得到。没有假设 $R_0(X)$ 的大小。

### 1.1 构造

定义
\[
 f(r)=\frac{\log^+(W/r)-\log^+(V/r)}{\log(W/V)},\qquad
 K(n)=\sum_{r\mid n}\mu(r) f(r)
\]
其中 $\log^+u=\max(\log u,0)$。则 $K(1)=1$，$K(k)=0$ 对每个 $2\le k\le V$ 精确成立。

先考虑不受行范围限制的函数
\[
 Y_*(b)=K(b)\left(1-\frac1L\sum_{\substack{q\mid b\\q\le D}}\Lambda(q)\right).
\]
若某个素数 $q>D$ 整除 $b$，则 $b=kq$，$k<V$，$q>W$，$K(b)=K(k)$。所以在这些位置 $Y_*(b)=P(b)$。没有这种素因子、也没有超过 $D$ 的非平凡素数幂作除数时，
\[
 Y_*(b)=K(b)\log(X/b)/L.
\]
这里用的是普通整数的真实等式 $\sum_{q\mid b}\Lambda(q)=\log b$。

现在指定 $y$。
1. 在 $r\le W$ 的行上累加 $\mu(r)f(r)$。
2. 对每个 $q\le D/W$ 的素数幂、每个 $r\le W$，在最小公倍数 $[q,r]$ 的行上累加 $-\Lambda(q)\mu(r)f(r)/L$。该行不超过 $D$。
3. 对 $D/W<q\le D$ 的每个素数，计算
\[
 I_q=\{k\ge1:kq<X,\ X-kq\text{ 为素数}\}.
\]
若 $I_q=\{k\}$ 只有一个元素，在第 $q$ 行累加 $-(\log q)K(k)/L$。若没有元素或有多个元素，则不累加。这个步骤使用了真实素数补数集合，且无需把一个模数 $q$ 的系数分配到多条超界行。

第三步在 $|I_q|\le1$ 时完全正确，因为 $q>W$，故 $K(kq)=K(k)$。需估计多个元素的情形及非平凡素数幂。

### 1.2 对数误差与小素数

利用 $q=p^j$、$j\ge2$ 的稀疏性，$b\le X$ 具有超过 $D/W$ 的此类除数的位置只有 $X^{1/2+o(1)}$ 个。例如只需把 $O(\sqrt X L)$ 个幂的各自至多 $VW$ 个倍数相加。这些位置可以整体舍去，因为 $K,Y_*,Y$ 的绝对值均为 $X^{o(1)}$。

在 $b\le D$ 的小素数端，需付出
$O(\mathfrak S(X)D/L^2)$。这可用两个线性式 $b,X-b$ 的初等上界筛，筛到 $X^\eta$，$\eta$ 取充分小的正绝对常数。筛积在 $p\mid X$ 的修正至多为 $\ll\mathfrak S(X)$。所用平方上界筛的证明见粗糙截断文件第 4 节，输入长度 $D=X^{1-o(1)}$；小于筛限的素数贡献可直接计入。

其余需要估计的对数误差用 Cauchy 不等式。先有
\[
 \sum_{b\in B_X}\log^2(X/b)\ll X/L .
\]
在 $b\ge\sqrt X$ 以二进区间分开，区间长度 $H\ge\sqrt X/2$ 上的素数个数为 $O(H/L)$，可同样用单线性式上界筛；更小的 $b$ 平凡处理。

再证明
\[
 \sum_{b\in B_X} K(b)^2\ll_{\alpha,\beta}
 \frac{X}{L}\frac{\mathfrak S(X)^2}{\log L}.
\]
展开平方后，模数不超过 $W^2$，按素数等差数列定理求和即可。这里用 GRH 下 $O(\sqrt X L^5)$ 的逐模数宽松误差；与 $X$ 不互素的模数只涉及整除 $X$ 的素数。剩下的二次型为
\[
 Q=\sum_{\substack{r,s\le W\\(rs,X)=1}}
       \frac{\mu(r)f(r)\mu(s)f(s)}{\phi([r,s])}
 =\sum_{\substack{k\le W\\(k,X)=1}}\mu^2(k)
       \prod_{p\mid k}(p-2)
       \left(\sum_{\substack{k\mid r\\(r,X)=1}}
                    \frac{\mu(r)f(r)}{\phi(r)}\right)^2 .
\]
这里 $2\mid X$。对内和令
$H_B(t)=\sum_{(j,B)=1}\mu(j)\log^+(t/j)/\phi(j)$，则其绝对值至多
\[
 \frac{|H_{kX}(W/k)|+|H_{kX}(V/k)|}
 {\phi(k)\log(W/V)}.
\]
有 $H_B(t)\ll B/\phi(B)$，关于 $t$ 一致。证明如下。由
$\sum_{j\le t}\mu(j)\lfloor t/j\rfloor=1$ 可知 $\sum_{j\le t}\mu(j)/j=O(1)$。再由
$\sum_{j\le t}\mu(j)H_{\lfloor t/j\rfloor}^{\rm harm}/j=1$
和调和和展开，得 $\sum_j\mu(j)\log^+(t/j)/j=O(1)$。从 $\mu(j)/j$ 变到 $1_{(j,B)=1}\mu(j)/\phi(j)$ 的卷积修正，其局部形式为
$(1-1_{p\nmid B}z/(p-1))/(1-z/p)$。系数绝对值之和的乘积 $\ll B/\phi(B)$，即得所求。

最后 $X/\phi(X)\ll\mathfrak S(X)$，
\[
 \sum_{k\le W}\mu^2(k)\frac{\prod_{p\mid k}(p-2)}{\phi(k)^2}
                 (k/\phi(k))^2\ll\log W
\]
由局部增量 $1/p+O(1/p^2)$ 得到。故 $Q\ll_{\alpha,\beta}\mathfrak S(X)^2/\log L$。把这些估计代入 Cauchy 不等式即可控制 $\sum|K(b)|\log(X/b)/L$。

### 1.3 单点行的例外

对 $q\asymp X/T$ 的二进区间，$V/2\le T\le 2VW$。若一个 $q$ 有两个不同乘子 $k,j\ll T$，则 $q,X-kq,X-jq$ 同时为素数。对固定 $k\ne j$，筛 $q$ 变量。忽略 $p\mid 6Xkj(k-j)$ 的局部限制，其余素数恰好要筛三条剩余类。用粗糙截断文件第 4 节同一个平方上界筛，允许每个 $p>3$ 有至多三个剩余类即可（$\sum\nu(p)\log p/p\ll\log z$ 不变）。取筛限 $X^\eta$，$\eta$ 充分小，得到
\[
 \#\{q\asymp X/T:q,X-kq,X-jq\text{ 都为素数}\}
 \ll (X/T)L^{-3+o(1)} .
\]
局部损失 $\prod_{p\mid 6Xkj(k-j)}(1+O(1/p))$ 为 $(\log L)^{O(1)}$，小于筛限的三个素数位置平凡处理。每个出现多个乘子的 $q$ 可用有序不同乘子对覆盖它的每一个原始位置。$|K(k)|\le\tau(k)\le L^{o(1)}$，故总误差至多
\[
 X L^{-3+o(1)}\sum_T T \ll X L^{-3+\alpha+\beta+o(1)}
 =o\bigl(X/(L^2\sqrt{\log L})\bigr).
\]
由此完成 (1)。这个构造没有和第一轮的局部分拆交换冲突。计算的是实际补数集上的总绝对误差，允许少数位置完全失败，而且观察范围 $X/L^\alpha$ 超过任意固定的 $X^\theta$，$\theta<1$，同时使用了真实补数行的稀疏性。

### 1.4 剩余的带符号求和问题

行和 $\sum_{b\in B_X}Y(b)=\sum_d y_d\,\#\{p<X:d\mid X-p\}$ 若能单独得到 $\gg\mathfrak S(X)X/L^2$ 的下界，则 (1) 已足够。上述论证没有为这个行和给出这样的下界。特别是允许根据真实补数行构造 $y$ 并不等于拥有这些行的统一解析估计。

## 2. 另一组参数下的带符号求和

此处重新选参，不能把本节的截断尺度代入第 1 节的单点行结论。固定
\[
 0<v<w\le b_0,\qquad b_0+w<1/2,\qquad
 V=X^v,\quad W=X^w,\quad B=X^{b_0}.
\]
仍用相同的 $f,K$。记
\[
 \mathcal T=\sum_{\substack{k>V,\ q>B\\kq<X}}K(k)\Lambda(q)\Lambda(X-kq).
\]
则在 GRH 下，对某个只依赖于参数的 $\eta>0$，
\[
 \boxed{R_\Lambda(X)+\mathcal T=\mathfrak S(X)X+O(X^{1-\eta}).}\tag{2}
\]
这个和中每个乘子 $k$ 和因子 $q$ 都大于 $X$ 的固定正幂。要取得终局结果，只需在某一组上述参数下证明
$\mathcal T\le (1-c_0)\mathfrak S(X)X$
对某个 $c_0>0$ 一致成立。还可把 $c_0$ 降至一个足够小的负幂 $X^{-\eta'}$，$0<\eta'<\min(\eta,1/2)$。

### 2.1 真实对数执行端点提取

考虑
\[
 A=\sum_{a+n=X}\Lambda(a)K(n)
   \left(\log n-\sum_{\substack{q\mid n\\q\le B}}\Lambda(q)\right).
\]
括号等于 $\sum_{q\mid n,q>B}\Lambda(q)$。若 $q$ 为大于 $B$ 的素数，则 $K(kq)=K(k)$。超过 $B$ 的非平凡素数幂的全部倍数，按出现次数计至多
$X\sum_{p^j>B,j\ge2}p^{-j}\ll X B^{-1/2}\log(2B)$，由分段计数素数幂即可。再用 $|K|\le \tau$，这些项可以统一吸收到幂次误差。$k=1$ 时得到目标和（少掉 $q\le B$ 的代价 $O(B L^2)$），$2\le k\le V$ 的系数严格为零。因此 $A=R_\Lambda+\mathcal T+O(X^{1-\eta})$。

### 2.2 用小模数求出主项

令 $a_r=\mu(r)f(r)1_{(r,X)=1}/\phi(r)$，$D_X(B)=\sum_{q\le B,(q,X)=1}\Lambda(q)/\phi(q)$。展开 $K$，所有出现的模数 $r,[r,q]$ 均不超过 $WB$。逐项用 GRH，误差 $O(WB\sqrt X L^7)=O(X^{1-\eta})$。非互素项也可同样舍去。因为 $\int_1^X \log t\,dt=X(L-1)+1$，得到
\[
 \frac AX=(L-1-D_X(B))\sum_r a_r
     -\sum_r a_r\sum_{p\mid r}\log p\,(p-2)
                  \sum_{p^j\le B}\frac1{\phi(p^j)}
     +O(X^{-\eta}).
\]
这里 $p-2$ 来自 $p\mid r$ 时 $1/\phi([r,p^j])$ 与 $1/(\phi(r)\phi(p^j))$ 的差异。

内层素数幂和可以延至无穷。逐素数的尾部乘 $p-2$ 后为 $O(p/B)$。按 $r$ 的 $1/\phi(r)$ 权求平均后，误差 $\ll L^{O(1)} W/B$。若 $w=b_0$，改用以下更精细的估计。对 $p>\sqrt B$，尾部从 $p^2$ 开始，乘 $p-2$ 后为 $O(1/p)$；对 $p\le\sqrt B$ 用 $O(p/B)$。因此两段均幂次节省。于是内部因子可换为
\[
 H(r)=\log r-\sum_{p\mid r}\frac{\log p}{(p-1)^2}
\]
（$r$ 平方自由）。

令
\[
 F_X(s)=\sum_{(r,X)=1}\frac{\mu(r)}{\phi(r)r^s}
       =\prod_{p\nmid X}\left(1-\frac{p^{-s}}{p-1}\right).
\]
由中心截断文件 2.3 的同一欧拉乘积与逆 ζ 估计，$F_X(0)=0$，$F_X'(0)=\mathfrak S(X)$。$H$ 加权的级数为
\[
 G_X(s)=-F_X'(s)+F_X(s)
     \sum_{p\nmid X}\frac{\log p}{(p-1)^2((p-1)p^s-1)} .
\]
因 $2\mid X$，修正级数在原点附近固定竖带绝对收敛，$G_X(0)=-\mathfrak S(X)$。把两个级数分别乘
$(W^s-V^s)/(s^2\log(W/V))$
作 Mellin 积分。此核在零点只有一个简单极点，留数为 1。与中心截断文件相同地移至实部为固定小负数的竖线，$F_X'$ 可由稍大竖带上的 Cauchy 估计控制；$V=X^v$ 给出固定幂次节省。得到
\[
 \sum a_r=O(X^{-\eta}),\qquad
 \sum a_r H(r)=-\mathfrak S(X)+O(X^{-\eta}).
\]
由于 $D_X(B)\ll L^{O(1)}$，合并并在必要时减小 $\eta$ 即为 (2)。

### 2.3 为什么这一步还没给出正下界

$K(k)$ 具有正负两种符号。式 (2) 已去掉所有小乘子，且没有在 $k>V$ 的和里嵌入原始的 $k=1$ 配对。可是对 $\mathcal T$ 直接取绝对值仍会丢掉相消。不同参数所得 $\mathcal T$ 的差也只剩幂次误差。因此，证明许多组参数的尾和相互接近，不足以证明任一组的绝对上界严格小于主项。

## 3. 改进对偶误差及分离行和中的背景项

回到第 1 节的全部参数范围 $0<\alpha<1/2,\ \alpha<\beta<1-\alpha$。下面把 (1) 右端改进为
\[
 \boxed{\sum_{b\in B_X}|P(b)-Y(b)|\ll_{\alpha,\beta}
       \mathfrak S(X)X/(L^2\log L).} \tag{3}
\]
行系数构造照旧，只更换 $K$。为区分实际素数配对和已知的正贡献，还将给出一族非负行得分的例子。

### 3.1 一个同时有均值界和小整数零点的截断

记 $I_p(n)=1_{p\mid n}$。引入独立随机变量模型 $\mathbb E_0$，使各个 $I_p$ 独立，取 1 的概率
\[
 h_p=\frac{1_{p\nmid X}}{p-1}.
\]
这里只用它书写有限多项式的线性主项。实际求和由 GRH 过渡到该主项，不对真实整数作独立性假设。

取固定充分大的整数 $A_0$，例如 100。令 $Z=L^\xi$，$0<\xi\le\alpha$ 且 $A_0\xi\le\beta-\alpha$。对每个 $d\le V$ 且所有素因子在 $(Z,V]$ 的平方自由数（包括 1），令 $H_d=W/d$。构造 $F_d(n)$ 作为 $\prod_{p\le Z}(1-I_p(n))$ 的上界。

递归使用
\[
 \prod_{p<y}(1-I_p)=1-\sum_{p<y} I_p\prod_{r<p}(1-I_r)
\]
（根处包含 $Z$）。每个结点是一个递减素数串 $Z\ge p_1>\cdots>p_j$，记 $a_j=p_1\cdots p_j$。当 $j$ 为奇数且
\[
 a_j p_j^{A_0}>H_d
\]
时，删除整个负分支 $-I_{a_j}\prod_{p<p_j}(1-I_p)$，其中 $I_e=1_{e\mid n}$。否则展开该结点。这给出 $F_d$ 的所有系数。保留的奇数结点满足 $a_j p_j^{A_0}\le H_d$，其下一层的乘积也不超过 $H_d$。故 $F_d$ 支撑在 $a\le H_d$ 的平方自由整除行，系数绝对值至多 1。

它逐点非负，且删掉的项都要求 $a_j>H_d/Z^{A_0}\ge V/d$。因此若 $d\mid k,\ k\le V$，每个被删项在 $k$ 上都为零，$F_d(k)$ 就是真实的小素数排除乘积。

令 $P_Z=\prod_{p\le Z}(1-h_p)$。一致地有
\[
 P_Z\le\mathbb E_0 F_d\ll P_Z.
\]
证明上界时，考察被删结点的首个奇数越界处 $j$。置 $\rho=1-2/A_0$。若 $j=1$，由 $H_d\ge Z^{A_0}$ 得 $\log p_1\ge \rho\log Z$。若 $j\ge3$，由上一个保留的奇数结点可知
$p_{j-1}p_j^{A_0+1}>p_{j-2}^{A_0}$，所以 $\log p_j>\rho\log p_{j-2}$。注意沿路径更早的奇数结点未越界，仍需从最后一个结点向前控制整条路径。具体地，
\[
 A_0\log Z< \sum_{i=1}^j\log p_i+A_0\log p_j,\qquad
 A_0\log p_i<\sum_{k=i+1}^j\log p_k +A_0\log p_j
\]
对每个更早的奇数 $i$ 成立。按相邻两项一组，利用 $\log p_{i+1}\le\log p_i$ 可从末尾反推
\[
 \log p_j\ge \rho^{(j+1)/2}\log Z .
\]
更明确地，令 $S_i=A_0\log p_j+\sum_{k=i+1}^j\log p_k$。则 $S_{i-2}\le(1+2/(A_0-1))S_i$ 对奇数 $i\ge3$ 成立，因为
$(A_0-1)\log p_{i-2}< S_i+\log p_i$，而 $\log p_i\le S_i/A_0$。再用 $A_0\log Z<S_1+\log p_1\le(1+1/A_0)S_1$ 与 $(A_0+1)/(A_0-1)<1/\rho$ 即得结论。

于是所有选中素数都在 $\log p\ge\rho^{(j+1)/2}\log Z$ 的段内。该段的 $\sum h_p$ 至多 $C+(j+1)\log(1/\rho)/2$，而 $\prod_{p<p_j}(1-h_p)/P_Z\ll \rho^{-(j+1)/2}$，由素数调和和估计及 $\sum h_p^2=O(1)$ 得到。故全部删除项的均值除以 $P_Z$ 至多为
\[
 \ll\sum_{\substack{j\ge1\\j\ {\rm odd}}}
 \rho^{-(j+1)/2}\frac{(C+(j+1)\log(1/\rho)/2)^j}{j!}\ll1 .
\]
这证明了均值上界。

最后令
\[
 K(n)=\sum_d\mu(d) I_d(n) F_d(n),\qquad
 K^+(n)=\sum_d I_d(n) F_d(n).
\]
这里 $d$ 遍历上述较大素数的平方自由积。两个多项式都仅用 $r\le W$ 的行，系数绝对值至多 1，因为 $r$ 的大小素因子分解唯一。$K(1)=1$，对 $2\le k\le V$，小素数排除精确，较大素数部分的容斥也精确，故 $K(k)=0$。此外
\[
 |K|\le K^+,\qquad
 \mathbb E_0 K^+\ll P_Z\prod_{Z<p\le V}(1+h_p)\ll_{\alpha,\beta} P_Z
 \asymp_{\alpha,\beta} \mathfrak S(X)/\log L.
\]
最后的比较由 $1-1/(p-1)=(1-1/p)(1-1/(p-1)^2)$ 得到。$p\mid X,\ p>Z$ 的修正乘积只介于两个依赖 $\xi$ 的正常数之间，把素数在 $L^2$ 处分开即可。

### 3.2 转回真实补数与行和

对任一上述多项式 $F=K,K^+$，在每条 $r\le W$ 的整除行上用 GRH 及部分求和，得
\[
 \sum_{b\in B_X} F(b)\log(X/b)/L
 =J_X\,\mathbb E_0 F+O(\sqrt X L^{O(1)}),\qquad
 J_X=\int_2^{X-1}\frac{\log(X/(X-t))}{L\log t}\,dt
 =(1+o(1))X/L^2 .
\]
最后一式用 $t/X$ 换元，在 $t\le\sqrt X$ 的区间平凡估计，在其余区间用可积控制函数 $2\log(1/(1-t/X))$。$K^+$ 给出 (3) 所需的对数误差，其他误差仍由 1.2、1.3 节估计。特别地，第 3 步单点行的构造仍是用 $K(k)$，没有使用补数的素性作为标签。

逐点展开还给出
\[
 \sum_{b\in B_X}Y(b)
 =\sum_{\substack{b\in B_X\\b>D,\ b\ {\rm prime}}}
        \frac{\log b}{L}
    +J_X\mathbb E_0 K
    +O(X L^{-3+\alpha+\beta+o(1)}) . \tag{4}
\]
确切地说，忽略第 1 节已估过的碰撞和高次幂，$Y(b)=K(b)\log(X/b)/L$，只有含有 $q>D$ 的素因子时还要加 $K(b)\log q/L$。$k=b/q$ 在 $2\le k<V$ 时 $K(b)=0$，故额外项恰好如 (4)。

特别取足够小的固定 $\alpha>0$，使得 $\xi=\alpha$ 可行。此时只有 $d=1$，$K=F_1\ge0$，实际构造 $Y$ 也非负，因为它在每个补数上仅从 1 中扣去部分 $\Lambda(q)/L$ 后乘 $K(b)$。于是对每个充分大的偶数，
\[
 \sum_{b\in B_X}Y(b)\gg \mathfrak S(X)X/(L^2\log L).
\]
这给出真实的正行和。然而，令 $H_X=J_X\mathbb E_0 K\asymp \mathfrak S(X)X/(L^2\log L)$，则
\[
 \sum_{b\in B_X,\ P(b)=0}Y(b)=H_X+o(H_X).
\]
因为小素数配对数 $\ll \mathfrak S(X)X/(V L^2)$，大素数配对上的背景权重至多 $(\log V)/L$，再用双线性式上界筛即得。$P(b)=0$ 包括 $b=1$。在素数端 $0\le Y(b)\le1$（$K$ 在素数上为 0 或 1）。故对偶下界
\[
 \sum_{b\in B_X}Y(b)-2\sum_{b\in B_X}(Y(b)-P(b))_+
 =R_0(X)-H_X+o(H_X).
\]
这准确算出了该族正行和里即使没有配对也会出现的一项。没有另行控制 (4) 的第一项，就不能把总行和的正下界用作对偶净值的正下界。
