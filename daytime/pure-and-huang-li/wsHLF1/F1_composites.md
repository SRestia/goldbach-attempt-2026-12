# F1 补充推导　把剩余相关限制到合数

**未闭合。** 本文给出两种不同的缩减。第一种保留逐模数绝对值及独立截点，将原始扭曲问题缩到一侧的平方自由合数。第二种直接研究哥德巴赫的加权计数，将误差写为两侧都是合数的相关，再排除含极小素因子的部分。第二种的粗糙数限制只对带符号的端点组合成立。

使用题准 Dirichlet GRH，包括 ζ 的情形。解析输入见同目录 [F1_proof.md](./F1_proof.md) 第 2 节、式 (6)–(7)。第一种缩减还使用 [F1_TypeII.md](./F1_TypeII.md) 中对 F2 式 (4) 的独立证明。第二种不需要 F2 式 (4)。

## 1　两个短约数和与两个余项

取充分大的偶数 $N$，记 $L=\log N$，$0<\eta<1/20$ 固定，
\[
 a=\tfrac12-2\eta,\qquad b=\tfrac12-\eta,\qquad D=N^b,\qquad t_d=\frac{\log d}{L}.
\]
取实值光滑紧支撑函数 $g$，在非负半轴上满足 $0\le g\le1$，在 $[0,a]$ 上恒为 1，在 $[b,\infty)$ 上恒为 0。第 3 节给出所需正则性的具体构造。记
\[
 \begin{aligned}
 P(n)&=\mu^2(n)\Lambda(n),\\
 A_0(n)&=\mu^2(n)\log n\sum_{d\mid n}\mu(d)g(t_d),\\
 A_1(n)&=\mu^2(n)\sum_{d\mid n}\mu(d)g(t_d)\log(n/d),\\
 B_i(n)&=P(n)-A_i(n)\quad(i=0,1).
 \end{aligned}
\tag{C1}
\]
$P$ 是以 $\log p$ 加权的真实素数指示函数。四个约数权及余项在 $1\le n\le N$ 均为 $O(L\tau(n))$，且仅支撑于平方自由数。以下逐点性质会用到 $g$ 在两端的精确取值。

1. $B_1(p)=0$ 对所有素数成立，$B_0(p)=\log p\,g(t_p)$，故 $B_0$ 的素数支撑只可能在 $p<N^b$。下文先丢去 $n<N^{1-\eta}$，然后才说两者排除了全部素数。
2. 对合数 $n=pr$，其中 $p=P^+(n)>N^{1/2+2\eta}$，若 $n$ 平方自由则 $1<r<N^a$。含 $p$ 的约数上 $g=0$，其余约数上 $g=1$。于是
\[
 A_0(n)=0,\qquad A_1(n)=\sum_{d\mid r}\mu(d)(\log n-\log d)=\Lambda(r).
\]
故 $B_0(n)=0$，而 $B_1(n)=-\Lambda(r)$。特别地，$B_1$ 在此范围仍保留 $r$ 是素数的非平衡半素数，不能整段删去。
3. 若 $n=pr\ge N^{1-\eta}$ 是两个不同素数的积，$p,r$ 至多一个小于 $N^b$，因为 $2b=1-2\eta$。所以
\[
 \begin{aligned}
 B_0(n)&=-\log n\,(1-g(t_p)-g(t_r))\le0,\\
 B_1(n)&=-\log n+g(t_p)\log r+g(t_r)\log p\le0.
 \end{aligned}
\tag{C2}
\]
这将允许在哥德巴赫下界中丢弃两侧都是半素数的项。

## 2　保留完整截点的单侧缩减

对任意源权 $f$ 定义
\[
 \mathcal U_H(f)=\sum_{\substack{q\le H\\(q,N)=1}}\max_{0\le y<N}
 \left|\sum_{\substack{1\le n\le y\\q\mid N-n}}f(n)\mu(N-n)\right|.
\]
这里 $q=1$ 保留。固定 $0<\vartheta<1$，$H=N^\vartheta$。同目录主稿式 (2) 表明，对所有对数精度的族，原对角中心化估计等价于 $\mathcal U_H(\Lambda)\ll_A NL^{-A}$。

用的短约数估计是对任意 $D',H\le N$ 和 $|c_d|\le1$，
\[
 \mathcal U_H\left(n\mapsto\sum_{\substack{d\mid n\\d\le D'}}c_d\right)
 \ll_\epsilon N^{1/2+\epsilon}(D'+\sqrt H).
\tag{C3}
\]
令
\[
 E=\{N^{1-\eta}\le n<N,\ (n,N)=1,\ \mu^2(n)=1,\ n\text{ 为合数},\
              P^+(n)\le N^{1/2+2\eta}\}.
\]
则存在 $c=c(\eta,\vartheta)>0$ 使得
\[
 \boxed{\mathcal U_H(\Lambda-1_E B_0)\ll_{\eta,\vartheta,g} N^{1-c}.}
\tag{C4}
\]
由三角不等式，这允许在任何固定对数精度下将源权换成 $1_E B_0$。

证明时先用
\[
 \mathcal U_H(f)\le \sum_{n<N}|f(n)|\,\tau(N-n).
\tag{C5}
\]
将 $\Lambda$ 换成 $1_{(n,N)=1}P(n)$ 的损失为 $O(N^{1/2+o(1)})$，来自高次素数幂及整除 $N$ 的素数。在 $1_{(n,N)=1}A_0(n)$ 中展开
\[
 1_{(n,N)=1}\mu^2(n)=
 \sum_{\substack{u\mid N\\u\mid n}}\mu(u)\sum_{v^2\mid n}\mu(v).
\]
取 $Z=N^{\eta/8}$，将 $u,v$ 均截在 $Z$。用 (C5) 和约数界，两尾的代价合计
\[
 \ll_\epsilon N^\epsilon\left(\sum_{\substack{u\mid N\\u>Z}}\frac N u+
                         \sum_{v>Z}\frac N{v^2}\right)
 \ll_\epsilon N^{1-\eta/8+\epsilon}.
\]
其余为 $\log n$ 乘短约数和，约数为 $k=[u,v^2,d]\le DZ^3=N^{1/2-5\eta/8}$。每个 $k$ 的系数绝对值至多 $\tau(k)^3\ll_\epsilon N^\epsilon$，$\log n$ 由分部求和付出 $O(L)$。式 (C3) 因此给
\[
 \mathcal U_H(1_{(n,N)=1}A_0)\ll_\epsilon
 N^{1-\eta/8+\epsilon}+N^{(1+\vartheta)/2+\epsilon}.
\]
去掉 $n<N^{1-\eta}$ 的 $B_0$ 项用 (C5)，其余限制由第 1 节自动满足。证得 (C4)。

## 3　保留完整截点时能去掉多少素因子

本节只对第 2 节的余项作绝对值估计。给定 $A>0$ 和 $0<\beta<1$，取整数
\[
 K=\left\lceil(2A+10)\frac{\log L}{\log\log L}\right\rceil,\qquad
 k>\frac{A+4}{1-\beta}.
\]
将 $E$ 再限制为
\[
 E_A=\{n\in E:\ \omega(n)\le K,\ 
          \#\{p\mid n:p\le \exp(L^\beta)\}<k\}.
\]
其中 $\omega$ 数不同素因子，$\Omega$ 按重数计，二者在平方自由数上相等。对下述一个固定的 $g$ 有
\[
 \boxed{\mathcal U_H(\Lambda-1_{E_A}B_0)\ll_{A,\beta,\eta,\vartheta,g} NL^{-A}.}
\tag{C6}
\]
$E_A$ 随所求精度变化。本式未将因子个数限制为与 $N$ 无关的常数，也未在完整绝对值和中剔除所有含小素因子的数。

### 3.1　光滑函数和傅里叶截断

取 $\psi(x)=\exp(-1/x-1/(1-x))$ 于 $0<x<1$，区间外取 0。恒等式
\[
 \Psi(x)=\frac{\int_{-\infty}^x\psi(u)\,du}{\int_0^1\psi(u)\,du},\qquad
 g(x)=\Psi(x+2)\Psi((b-x)/(b-a))
\]
给出第 1 节的函数。记 $s=\min(x,1-x)$。在 $|z-x|\le s/2$ 上 $\Re(1/z+1/(1-z))\gg1/s$，Cauchy 估计给
\[
 |\psi^{(j)}(x)|\le j!(2/s)^j e^{-c/s}\le C^{j+1}(j!)^2.
\]
这也说明各阶导数在端点趋于零。积分、仿射替换和 Leibniz 公式给 $\|g^{(j)}\|_\infty\le C_\eta^{j+1}(j!)^2$。对 $\widehat g(t)=\int_\mathbb R g(x)e^{-itx}dx$ 分部积分 $j$ 次，取 $j=\lfloor c_\eta\sqrt{|t|}\rfloor$，其中 $c_\eta$ 足够小，得
$|\widehat g(t)|\ll_\eta\exp(-c'_\eta\sqrt{|t|})$。这就是此处使用的 Gevrey 二阶正则性。

对平方自由合数 $n$，
\[
 B_0(n)=-\frac{\log n}{2\pi}\int_\mathbb R \widehat g(t)
                   \prod_{p\mid n}(1-p^{it/L})\,dt.
\tag{C7}
\]
对 $T\ge1$，定义非负乘性权在平方自由数上为
\[
 g_T(n)=\prod_{p\mid n}\min(2,T\log p/L),\qquad g_T(1)=1.
\]
取 $T=(\log L)^3$，则对任意固定 $M>0$，
\[
 |B_0(n)|\ll_g Lg_T(n)+O_{g,M}(L^{-M}\tau(n)).
\tag{C8}
\]
这里低频用 $|1-e^{ix}|\le\min(2,|x|)$，高频用 $\int_{|t|>T}|\widehat g(t)|dt\ll_{M,g}L^{-M-1}$。

### 3.2　因子个数尾部

由 $\sum_{p\le x}\log p/p\ll\log(2x)$ 和 $\sum_{p\le x}1/p=\log\log x+O(1)$，将素数在 $e^{L/T}$ 处分开，得 $\sum_{p\le N}g_T(p)^2/p\ll\log(2T)$。相应初等推导见主稿第 4.1 节。于是
\[
 \sum_{\substack{n<N\\\mu^2(n)=1\\\omega(n)>K}} g_T(n)^2
 \le N\sum_{r>K}\frac{(C\log(2T))^r}{r!}
 \le N L^{-(2A+10)+o(1)}.
\]
最后一步用 $r!\ge(r/e)^r$，因为 $\log(K/(C e\log(2T)))=(1+o(1))\log\log L$。又 $\sum_{j<N}\tau(j)^2\ll NL^3$，可由逐素数幂的 $\tau^2\le\tau_4$ 及三次调和求和得到。将 (C8) 代入 (C5) 并用 Cauchy，低频部分 $\ll N L^{1+3/2-(2A+10)/2+o(1)}$，高频部分 $\ll_{M,g} NL^{3-M}$。

若 $n$ 有至少 $k$ 个不同素因子不超过 $\exp(L^\beta)$，只对这 $k$ 个在 (C7) 中用 $|1-p^{it/L}|\le |t|L^{\beta-1}$，其余用 2，即得
\[
 |B_0(n)|\ll_{g,k} L^{1-k(1-\beta)}\tau(n).
\]
由 (C5) 和上段的约数平方和，全部此类项 $\ll NL^{4-k(1-\beta)}$，从而 (C6) 成立。

## 4　哥德巴赫误差的双侧合数表示

记
\[
 \langle f,h\rangle_N=\sum_{\substack{n+m=N\\ n,m\ge1\\(n,N)=1}}f(n)h(m),
 \qquad G(N)=\sum_{n+m=N}\Lambda(n)\Lambda(m),\qquad S=\mathfrak S(N).
\]
这里 $(n,N)=(m,N)=(n,m)$。因此求和中 $\mu^2(n)\mu^2(m)=\mu^2(nm)$。$G(N)$ 与 $\langle P,P\rangle_N$ 相差 $O(N^{1/2+o(1)})$，非互素表示的源素数只能整除 $N$。下文断言
\[
 \boxed{G(N)=SN+\langle B_0,B_1\rangle_N+O_{\eta,g}(N^{1-c_\eta})}
\tag{C9}
\]
对某个 $c_\eta>0$ 成立。

### 4.1　两个不同的普通素数主项

对 $\langle A_i,P\rangle_N$ 可先把 $P$ 换成 $\Lambda$ 并解除 $(n,N)=1$ 的限制，代价为 $O(N^{1/2+o(1)})$。确实高次素数幂至多 $N^{1/2+o(1)}$ 个，底数整除 $N$ 的素数幂又仅有 $O(L^2)$ 个，每个项至多 $N^{o(1)}$。对 $x\ge0$ 记 $\ell(x)=\log(\max(1,x))$。在主稿 (6) 中分别取
\[
 V_x(d)=g(t_d)\ell(x),\qquad
 V_x(d)=g(t_d)(\ell(x)-\log d).
\]
两者在 $x\in[0,N]$ 的模及总变差均为 $O(L)$。主稿 (7) 中的系数 $a_N(d)$ 满足
\[
 \sum_d a_N(d)g(t_d)=O_\epsilon(N^{-a/2+\epsilon}),\quad
 \sum_d a_N(d)(-\log d)g(t_d)=H_N(0)+O_\epsilon(N^{-a/2+\epsilon}).
\]
这是因为 $g=1$ 至 $N^a$，其后分部求和仅损失固定总变差。用 $C_N H_N(0)=S$ 便有
\[
 \langle A_0,P\rangle_N=O(N^{1-c_\eta}),\qquad
 \langle A_1,P\rangle_N=SN+O(N^{1-c_\eta}).
\tag{C10}
\]
常数可能依赖于固定的 $\eta,g$。两侧主项之差来自权中未加权的 $\log d$，是取两个不同余项的理由。

### 4.2　双侧 CRT 项

证明 $\langle A_0,A_1\rangle_N=O(N^{1-c_\eta})$。两侧平方自由展开分别用 $u^2\mid n,\ v^2\mid m$，将 $u,v$ 截在 $Z=N^{\eta/8}$，尾部总计 $\ll_\epsilon N^{1-\eta/8+\epsilon}$。这个尾界只用 $\sum_{u>Z}N/u^2$ 与其余约数权绝对值 $\ll_\epsilon N^\epsilon$。两边短除数分别记为 $d,e\le D$，模数为
\[
 h=[u^2,d],\qquad k=[v^2,e].
\]
非零项必须满足 $(hk,N)=1$ 和 $(h,k)=1$，因 $h\mid n,\ k\mid m$ 且 $(n,m)=1$。在这两个互素条件下，无权整数 CRT 给
\[
 \sum_{\substack{1\le n<N\\h\mid n,\ k\mid N-n\\(n,N)=1}}
 \ell(n)(\ell(N-n)-\log e)
 =
 \frac{\varphi(N)}{Nhk} I_e + O(\tau(N)L^2),
\quad
 I_e=\int_0^N \ell(x)(\ell(N-x)-\log e)\,dx.
\]
事实上用 $\sum_{r\mid N,r\mid n}\mu(r)$ 展开互素，逐个 $r$ 的相容模数为 $rhk$，计数误差 $O(1)$，再用权的总变差 $O(L^2)$。总误差 $\ll_\epsilon D^2Z^2N^\epsilon=N^{1-7\eta/4+\epsilon}$。

在主项中固定 $u,v,e$，先要求 $(uk,N)=1,\ (u,k)=1$，其余为零。将平方自由 $d$ 写成 $d=tj$，$t\mid \operatorname{rad}(u)$，$(j,u)=1$，于是 $h=u^2j$，并且 $(j,ukN)=1$。主项的 $d$ 和等于
\[
 \frac{1}{u^2}
 \sum_{t\mid\operatorname{rad}(u)}\mu(t)
 \sum_{(j,ukN)=1}\frac{\mu(j)}j\,g\left(\frac{\log(tj)}L\right).
\tag{C11}
\]
对任意 $M\le N^{O(1)}$，GRH 给 $\sum_{j\le x,(j,M)=1}\mu(j)\ll_\epsilon x^{1/2+\epsilon}M^\epsilon$，由主稿第 2 节取主特征，尺度可取 $\max(x,M)$ 并相应缩小 $\epsilon$。其除以 $j$ 的全和为 0，可由 $1/L(s,\chi_{0,M})$ 在 $s=1$ 的零点及分部求和得到。由于 $g$ 在 $j\le N^a/t$ 为 1，(C11) 的内和为 $O_\epsilon(N^\epsilon\sqrt{t/N^a})$。又 $t\le Z$，$|I_e|\ll NL^2$，
\[
 \sum_{v\le Z,e\le D}\frac1{[v^2,e]}
 \le (1+\log D)\sum_{v\le Z}\frac{\tau(v^2)}{v^2}\ll L.
\]
故主项 $\ll_\epsilon N^{1-a/2+\eta/16+\epsilon}$，有固定幂次节省。将结果与 (C10) 代入
$\langle B_0,B_1\rangle_N=\langle P,P\rangle_N-\langle A_0,P\rangle_N-\langle P,A_1\rangle_N+\langle A_0,A_1\rangle_N$
即得 (C9)。例如可将 $c_\eta$ 统一取为 $\eta/32$。

## 5　双侧粗糙化

接下来对 (C9) 的余项控制含小素因子的部分。这里的估计直接使用两侧的约数权，不能带回第 2 节的任意模数符号。

### 5.1　双侧非负乘性权估计

沿用 $g_T$，记 $P^-(r)$ 为最小素因子，规定 $P^-(1)=+\infty$。对任意固定 $J\ge1$、$T\ge1$，有
\[
 \sum_{\substack{n+m=N\\(n,N)=1\\\mu^2(nm)=1}}J^{\omega(nm)}g_T(nm)
 \ll_J \frac{SN}{L^2}(1+T)^{4J}.
\tag{C12}
\]
若再限 $P^-(nm)\le N^\rho$，$0<\rho<1/20$，则右边可换成
\[
 \ll_J \rho\,\frac{SN}{L^2}(1+T)^{4J+1}.
\tag{C13}
\]

**证明。** 令 $\delta=1/20$。按升序取出 $nm$ 中不超过 $N^\delta$ 的素因子，直到所取的积第一次超过 $N^\delta$，或已无可取的素因子。记所取的积为 $de$，其中 $d\mid n,e\mid m$。有 $de\le N^{2\delta}$ 且 $(de,N)=1$，$de$ 平方自由。若越过阈值，记最后一个被取的素数为 $z$，否则令 $z=N^\delta$。于是未取的素因子均至少为 $z$。取二的幂 $v$ 满足
\[
 v\le L/\log z<2v,\qquad Y=N^{1/v},\quad Z_0=N^{1/(2v)} .
\]
所取的素因子都不超过 $Y$，剩余因子都至少为 $Z_0$，至多有 $4v$ 个。对剩余权平凡估为 $(2J)^{4v}$。在没有越过阈值的情形只有一个固定的 $v$。

固定 $d,e,v$ 时，两整除条件将 $n$ 限于模 $de$ 一个类，记 $n=n_0+de\,u$。要求 $n/d,m/e$ 均没有小于 $Z_0$ 的素因子。在素数 $p$ 上，两条线性式所禁的类数为 $2-1_{p\mid Nde}$。若 $p\mid de$，其中一式恒非零，另一式排除一个类。若 $p\mid N$，两根重合。其余素数排除两类。取筛截点 $z_0=\min(Z_0/2,N^{1/20})$。当 $Z_0$ 足够大时，应用主稿第 4.1 节的同一筛平方证明，得到个数界
\[
 \ll \frac{N}{de}\frac{Nde}{\varphi(Nde)}\frac1{\log^2 z_0}
       +O_\epsilon(z_0^{2+\epsilon})
 \ll \frac{SNv^2}{L^2}\frac1{de}\frac{de}{\varphi(de)}.
\tag{C14}
\]
这里 $\log z_0\gg L/v$，$N/de\ge N^{9/10}$，故误差已被吸收。当 $Z_0$ 有界时 $v\gg L$，直接计数也给 (C14)。筛后允许放大集合，不再额外要求余数平方自由。

若 $de>N^\delta$，乘以 $(de/N^\delta)^{C v/L}\ge1$，其中常数 $C=C(J)>0$ 取到 $C\delta>4\log(2J)+1$。这给出因子 $e^{-C\delta v}$，压住上面的 $(2J)^{4v}$。没有越过阈值时可只乘 $(de)^{C v/L}\ge1$，此时 $v$ 固定。由于每个所取的素数可分配给 $d$ 或 $e$，再对 (C14) 的 $d,e$ 加权，剩余欧拉积至多
\[
 \prod_{p\le Y}\left(1+\frac{2Jg_T(p)p^{Cv/L}}{p-1}\right)
 \ll_J(1+T)^{4J}.
\]
事实上 $p^{Cv/L}-1\ll_C(v/L)\log p$ 对 $p\le Y$ 成立，因此这部分对乘积对数的影响为 $O_J(1)$。其余部分用 $\sum_{p\le N}g_T(p)/p\le2\log(1+T)+O(1)$，在 $p=e^{L/T}$ 处分段即可。若 $P^-(nm)\le N^\rho$，最小素数必已被选入 $de$，故可在欧拉积中标记一个此类素数，多出上界因子
\[
 \sum_{p\le\min(Y,N^\rho)}\frac{2Jg_T(p)e^C}{p-1}
 \ll_J \frac{T}{L}\sum_{p\le N^\rho}\frac{\log p}{p}\ll_J \rho T .
\]
当 $N^\rho<2$ 时该和为空。对 $v$ 求和，越过阈值的部分 $\sum_v v^2e^{-v}$ 收敛，故得 (C12) 和 (C13)。

### 5.2　还原双侧权

先丢去 $\min(n,m)<N^{1-\eta}$，损失 $O_\epsilon(N^{1-\eta+\epsilon})$。其余有贡献的 $n,m$ 均为平方自由合数。用 (C7) 处理 $B_0$，对 $B_1$ 写成
\[
 B_1(m)=-\log m\sum_{e\mid m}\mu(e)g(t_e)+
                 L\sum_{e\mid m}\mu(e)t_e g(t_e).
\]
令 $g_1(x)=xg(x)$，$F(t)=|\widehat g(t)|+|\widehat g_1(t)|$。两个函数都光滑紧支撑，$F$ 比任意负幂衰减得快。因此
\[
 |B_0(n)B_1(m)|
 \ll L^2\int_{\mathbb R^2} F(t)F(s)\,g_{1+|t|+|s|}(nm)\,dt\,ds.
\tag{C15}
\]
使用了 $(n,m)=1$。由 (C13) 取 $J=1$，含 $P^-(nm)\le N^\rho$ 的部分总绝对值 $\ll_g\rho SN$，隐含常数与 $\rho$ 无关。由 (C12)，对任意固定 $J>1$，含 $\Omega(nm)\ge K_0$ 的部分总绝对值 $\ll_{J,g} J^{-K_0}SN$，常数与 $K_0$ 无关。

令 $\mathcal E_{\rho,K_0}$ 为满足以下条件的有序对 $(n,m)$。

- $n+m=N$，$(n,N)=1$，$n,m\ge N^{1-\eta}$。
- $n,m$ 均为平方自由合数，$P^-(nm)>N^\rho$，$\Omega(nm)<K_0$。
- $P^+(n)\le N^{1/2+2\eta}$，且 $P^+(m)\le N^{1/2+2\eta}$ 或 $\Omega(m)=2$。

合并第 1 节与 (C9)–(C15)，得到
\[
 \boxed{\displaystyle
 G(N)=SN+\sum_{(n,m)\in\mathcal E_{\rho,K_0}} B_0(n)B_1(m)
       + O_g(\rho SN)+O_{J,g}(J^{-K_0}SN)+O_{\eta,g}(N^{1-c_\eta}).}
\tag{C16}
\]
这里的 $g$ 固定后与 $\rho,K_0$ 无关。若不需要显式的因子个数尾界，也可以只用 $P^-(nm)>N^\rho$ 导出的 $\Omega(nm)<2/\rho$。

## 6　尚未证明的估计

对完整扭曲问题，(C6) 将每个固定 $A$ 的问题化为估计 $\mathcal U_{N^\vartheta}(1_{E_A}B_0)$。没有得到该量的任意对数节省。

对只求哥德巴赫的方案，可以先固定 $J=2$，取 $\rho>0$ 充分小、正整数 $K_0$ 充分大，使 (C16) 中两项相对误差合计小于 $1/4$。由 (C2) 两侧都是半素数的项非负。如下一个单侧界便足够
\[
 \sum_{\substack{(n,m)\in\mathcal E_{\rho,K_0}\\
                   \max(\Omega(n),\Omega(m))\ge3}}
 B_0(n)B_1(m)\ge-\tfrac12 SN .
\tag{C17}
\]
此时 $G(N)\gg SN$，去掉高次素数幂仍有真正的素数表示。现有 (C12)、(C15) 仅给总绝对值 $O_g(SN)$，未将负部常数压到足够小。尤其 $n$ 为三素数乘积、三个素因子都不超过 $N^a$ 时，$n\ge N^{1-\eta}$ 保证每对因子的积都大于 $N^b$，故 $B_0(n)=2\log n>0$。若 $m$ 是有一个大于 $N^{1/2+2\eta}$ 的素因子的半素数，$B_1(m)$ 恰为另一个素因子的对数的负值。该类项在 (C17) 中不能仅由逐项正性删去。

本稿没有计算可用的 $\rho,K_0$ 或有效起点，没有将 (C17) 视为已证。上述两条路线均使用了真实素数幂的支撑、无权对数恒等式或无权 CRT 计数。未引用额外猜想，也未将未打开的外部文献作为证明输入。

