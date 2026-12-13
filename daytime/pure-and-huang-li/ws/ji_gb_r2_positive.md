# 第二轮的正下界　奇数种素因子的合数与指定若干素因子的补数

采用题目允许的 Dirichlet L 函数 GRH 假设。这里给出独立的解析推导。所有计数为有序配对，$X$ 是充分大的偶数，$L=\log X$，$\mathfrak S(X)$ 沿用中心截断文件的定义。以下结论没有给出双素数配对。

## 1. 命题与参数

固定整数 $r\ge2$，固定
\[
 0<u<v,\qquad rv<\alpha<\beta<1/2 .
\]
取光滑非增函数 $f$，在 $[0,\alpha]$ 为 1，在 $[\beta,\infty)$ 为 0，介于 0 和 1 之间。令
\[
 K(n)=\sum_{d\mid n}\mu(d) f(\log d/L),\quad
 Y(n)=K(n)1_{2\nmid\omega(n)},\quad
 C(n)=Y(n)1_{\omega(n)\ge3}.
\]
令 $G(b)$ 为 $b$ 的不同素因子中落在 $(X^u,X^v]$ 且不整除 $X$ 的素数所构成的 $r$ 元子集数目。$G$ 是非负整除行之和，且 $G(b)\le2^{1/u}$。

存在固定 $0<\delta<u$，使得对所有充分大的偶数有
\[
 \boxed{-\sum_{\substack{a+b=X\\P^-(ab)>X^\delta\\
    a,b\ {\rm 平方自由合数},\ (a,b)=1}} C(a)G(b)
       \gg_{r,u,v,\alpha,\beta,f}\mathfrak S(X)X/L^2.} \tag{1}
\]
更准确地，下面的证明给出一个 $\mathfrak S(X)X/(\delta L^2)$ 量级的下界，其中固定 $\delta$ 在最后选取。由于 $|C(a)|\le 2^{1/\delta}$，至少有 $\gg\mathfrak S(X)X/L^2$ 个配对满足 $K(a)<0,\ \omega(a)\ge3$ 为奇数，且 $G(b)\ge1$。另可要求 $b>X^{rv}$，因为较小的 $b$ 只影响 $o(X/L^2)$ 个位置。于是 $\omega(b)\ge r+1$。两端的素因子数均不超过 $\lfloor1/\delta\rfloor$。

特别地，对每个充分小的固定 $\eta>0$，可取
\[
 \tfrac12-\eta<ru<rv<\alpha<\beta<\tfrac12 .
\]
两端的素因子此时全部在 $(X^\delta,X^{1/2+\eta}]$ 中。对于 $b$，除指定的 $r$ 个因子以外的乘积至多为 $X^{1-ru}$。对于 $a$，若有素因子 $q>X^{1-\alpha}$，则 $a=kq$ 且 $2\le k<X^\alpha$，所以 $K(a)=K(k)=0$。这与被计入的 $K(a)<0$ 矛盾。

取 $r=2$ 时还可以要求 $X^u,X^v$ 的两个指数任意接近 $1/4$ 的左侧。这个下界保留第一端的奇偶条件和权重符号，第二端的奇偶性没有被指定。

## 2. 逼近同时排除小素数的条件

记 $Z=X^\delta$，$R(n)=1_{P^-(n)>Z}$。先选足够小的固定 $\rho>0$，只依赖 $u,v,\alpha,\beta$ 和下文移线用的固定带宽。再取充分大的固定整数 $k$，并取 $\delta=\rho/(10(k+2))$。下文 $k$ 越大，误差常数越小；$X$ 最后趋于无穷。将 $p\le Z$ 按
\[
 2^{-i-1}\log Z<\log p\le 2^{-i}\log Z,\qquad i\ge0
\]
分块。各块素数倒数和至多为绝对常数。令 $h_i(n)$ 为第 $i$ 块中整除 $n$ 的素数个数，$m_i=2(k+i)$，取
\[
 U_i(n)=\sum_{j=0}^{m_i}(-1)^j\binom{h_i(n)}j,\quad
 B_i(n)=\binom{h_i(n)}{m_i},\qquad Q(n)=\prod_i U_i(n).
\]
只对非空块取积。令 $R_i=1_{h_i=0}$。有 $0\le R_i\le U_i$，$U_i-R_i\le B_i$，且 $1\le h_i\le m_i$ 时 $U_i=0$。$Q$ 的整除行系数绝对值至多 1，支撑至多为
$Z^{\sum_i 2(k+i)2^{-i}}=Z^{4k+4}\le X^\rho$。把任意一块的 $U_i$ 换成 $B_i$ 也有相同的支撑。

用 $\mathbb E$ 记逐素数独立、$a$ 在模 $p$ 的各个类中均匀，$b=X-a$ 的有限模型。它只用来计算中国剩余定理给出的主项。对每个块，$a$ 或 $b$ 被击中的素数个数 $H_i$ 是独立 Bernoulli 变量之和，期望绝对有界。任意固定 $A\ge1$ 满足
\[
 \mathbb E(A^{H_i}1_{H_i\ge m_i})
 \le\sum_{j\ge m_i}\frac{(C A)^j}{j!}.
\]
这是因为 $\Pr(H_i=j)\le\mathbb E\binom{H_i}j$。该块没有任何命中的概率有一致的正常数下界，因 $X$ 偶，$p=2$ 只排除一个类。同一论证适用于只看 $b$，或令 $b$ 的命中概率为 $1_{p\nmid X}/(p-1)$ 的模型。

下文用 $\epsilon_k=O(\exp(-c k\log k))$ 表示这些误差的总量，$c>0$ 是绝对常数，必要时可减小。逐块有 $U_i,B_i\le2^{h_i}$。故在同时观察 $a,b$ 时，$Q(a)^2 Q(b)$ 的模型均值等于
\[
 (1+O(\epsilon_k))\,\mathcal P,\qquad
 \mathcal P=\prod_{p\le Z}(1-(2-1_{p\mid X})/p)
 \asymp\frac{\mathfrak S(X)}{(\delta L)^2}.
\]
理由是每个局部均值与该块没有命中的概率之差由上述尾界控制，且这些相对误差之和为 $O(\epsilon_k)$。对应的实际求和误差由 CRT 至多为 $O(X^{3\rho})$。同时
\[
 0\le Q(a)Q(b)-R(a)R(b)
 \le\sum_{i,\ {\rm 两端}} B_i\,\prod_{\rm 其余各块、各端} U_j .
\]
右边的模型均值为 $O(\epsilon_k\mathcal P)$，由同一尾界得到，转回实际求和至多损失 $O(X^{2\rho}\log L)$。这里所有有限展开都可逐项求和，无须认为真实的素数或补数独立。因此
\[
 \sum_{\substack{a+b=X\\R(a)R(b)=0}} Q(a)^2 Q(b)
 \ll \epsilon_k\frac{\mathfrak S(X) X}{(\delta L)^2}
       +O(X^{3\rho}\log L). \tag{2}
\]
这里用了 $R(a)R(b)=1$ 时 $Q(a)=Q(b)=1$。

## 3. 控制替换误差所需的平方均值

有
\[
 \sum_{a+b=X}K(a)^2 Q(b)\ll_f \frac{\mathfrak S(X)X}{\delta L^2} . \tag{3}
\]
确实，CRT 余项为 $O(X^{2\beta+\rho})$，取 $\rho<1-2\beta$。为估计模型均值，对 $p\le Z$ 先给定 $p\mid b$ 的全部信息。对 $p\le X^\beta$ 记 $s_p$ 为此时 $p\mid a$ 的条件概率。没有给定信息时它为 $1/p$。已给定时有以下四种可能。

* $p\mid X$ 时它等于 $1_{p\mid b}$。
* $p\nmid X,\ p\mid b$ 时为 0。
* $p\nmid X,\ p\nmid b$ 时为 $1/(p-1)$。

把 $f$ 在负半轴光滑延伸为紧支撑函数，Fourier 反演给出
\[
 K(a)=\frac1{2\pi}\int\widehat f(t)
   \prod_{p\mid a,\ p\le X^\beta}(1-p^{it/L})\,dt .
\]
在模型中使用此式只需把 $p\mid a$ 看作命中指标。乘积的条件平方均值为
$\prod_{p\le X^\beta}(1-s_p+s_p|1-p^{it/L}|^2)$。逐因子与 $1-1/p$ 比较，得到上界
\[
 \ll\frac{\mathfrak S(X)}{L}(1+|t|)^{C}
      8^{\sum_i h_i(b)}.
\]
具体地，$p\mid X$ 的代价由 $\prod_{p\mid X}(1-1/p)^{-1}\ll\mathfrak S(X)$ 支付，额外的 4 仅在 $p\mid b$ 时需要。其他 $p\mid b$ 的条件损失至多为 2。其余的对数损失由
\[
 \sum_{p\le X^\beta}\frac{\min(4,t^2(\log p)^2/L^2)}p
 \ll 1+\log(1+|t|)
\]
给出，在 $\log p=L/(1+|t|)$ 处分开即可。对 Fourier 积分用三角不等式及快速衰减。由第 2 节单端尾界，$\mathbb E(Q(b)8^{\sum h_i(b)})\ll1/(\delta L)$，因为只在某块达到 $m_i$ 个命中后才可能出现非零的额外贡献。这就证明 (3)。

由 $|Y|\le |K|$，$G$ 的绝对上界，以及 (2)、(3) 和 Cauchy 不等式，
\[
 \left|\sum_{a+b=X}Y(a)G(b)(Q(a)Q(b)-R(a)R(b))\right|
 \ll_{u,f}\sqrt{\epsilon_k}\frac{\mathfrak S(X)X}{\delta^{3/2}L^2}
    +o_{k,\rho}(X/L^2). \tag{4}
\]
这个平方估计只用于替换筛条件。下一节的主项将保留原配对和符号。

## 4. 第一端奇数投影的有符号主项为零

对 $n>1$ 令 $A_n=\log\operatorname{rad}(n)$。由平方自由除数的补映射，精确地有
\[
 2Y(n)=\sum_{d\mid n}\mu(d)
 \left(f(\log d/L)+1-f((A_n-\log d)/L)\right). \tag{5}
\]
第二个核保留了真实素因子分解的奇偶信息。下面证对某固定 $\nu>0$，
\[
 \sum_{a+b=X}Y(a)G(b)Q(a)Q(b)=O(X^{1-\nu}). \tag{6}
\]

先舍去 $a<X^{1-\rho}$，以及 $a$ 有平方满除数大于 $X^\rho$ 的位置。位置数为 $O(X^{1-\rho/2})$。所有权重及下文截断权重均为 $X^{o(1)}$，由固定次约数函数界可见。用中心截断文件 2.1 节的平方满掩码，把 $A_a$ 的修正写成 $l\mid a$，$l\le X^\rho$，$j\mid l$ 的和，每项把 $A_a$ 换成 $\log(a/r(j))$，$r(j)=j/\operatorname{rad}(j)$，系数为 $\mu(l/j)$。这里的 $r(j)$ 是整数函数，不是本命题中的固定因子个数。

展开 $Q(a),Q(b)$ 的整除行 $m,s\le X^\rho$。$G$ 的每一项为 $\ell\mid b$，$\ell$ 是 $r$ 个指定素数之积，$\ell\le X^{rv}$。$s$ 的素因子都不超过 $Z$，与 $\ell$ 互素。对 $d$ 求和只需 $d\le X^{1-\alpha}$。权重关于实变量 $a$ 的总变差有界。CRT 余项按每组参数 $O(1)$ 计，总误差至多 $O(X^{1-\alpha+rv+4\rho})$，取 $4\rho<\alpha-rv$ 即可。

对固定实端点 $x\ge X^{1-\rho}$，密度对应的 Dirichlet 级数为
\[
 \sum_{d\ge1}
 \frac{\mu(d)1_{([d,l,m],s\ell)\mid X}}
      {[d,l,m,s\ell]d^\xi}.
\]
抽出 $1/\zeta(1+\xi)$。若 $p\mid\ell$，则 $p\nmid X$，故 $p\mid [l,m]$ 时密度为零，其余情形强制 $p\nmid d$，提供 $1/p$ 乘因子 $(1-p^{-1-\xi})^{-1}$。这些素数的总贡献为 $O_r(1/\ell)$。其余非普通素数都整除 $lms$，在 $|\Re\xi|\le\sigma$ 的固定小带内只损失 $X^{O(\rho)}$，每个局部因子可粗界为固定常数乘 $p^\sigma$。而 $\sum_\ell 1/\ell\ll_{r,u}1$。

两个核关于 $d$ 的 Mellin 变换在原点仅有一阶极点，因为它们对于足够小的 $d$ 都等于 1。$1/\zeta(1+\xi)$ 的零点将极点消去。移线至 $-\sigma$ 后，两核分别提供 $X^{-\alpha\sigma}$ 和 $X^{-(1-\beta-2\rho)\sigma}$ 的节省。第二个界来自过渡段 $d\ge(x/r(j))X^{-\beta}$。对数变量中先分部积分一次把导数限制在过渡段，再多次分部积分即可给出可积的竖直衰减。逆 ζ 界见中心截断文件 2.3 节。选择固定充分小的 $\sigma>0$，再把 $\rho$ 取小到所有 $X^{O(\rho)}$ 的损失及 $l,j,m,s$ 的枚举都能被这两个节省吸收，即得 (6)。

## 5. 取出素数端的正量

对 $a$ 为素数时的配对，直接计算
\[
 \sum_{a+b=X}P(a)R(b)G(b)
 =(1+O(\epsilon_k)+o(1))\,\operatorname{Li}(X)
  \sum_\ell\frac1{\phi(\ell)}
  \prod_{p\le Z}\left(1-\frac{1_{p\nmid X}}{p-1}\right). \tag{7}
\]
这里 $\operatorname{Li}(X)=\int_2^X dt/\log t$。用第 2 节的单端 $Q$ 和误差上包络，模数为 $s\ell$，逐行用 GRH。误差 $O(X^{1/2+rv+\rho}L^{O(1)})$，取 $\rho<1/2-rv$。非互素行只涉及整除 $X$ 的素数，亦可计入同一误差。主项中 $s$ 的素数命中概率为 $1_{p\nmid X}/(p-1)$，可直接使用前述块估计。

由素数计数的部分求和，
$\sum_\ell 1/\phi(\ell)\to(\log(v/u))^r/r!$。去掉 $p\mid X$ 不影响极限，因这些大素数至多有 $1/u$ 个。局部乘积与 $\mathfrak S(X)/(\delta L)$ 可按绝对常数上下比较。$a$ 为不超过 $X^\beta$ 的素数、非平凡素数幂及 $b\le X^{rv}$ 的位置均为幂次误差。要求 $R(a)=1$ 对大素数没有附加代价。

由 (4)、(6)，在两端粗糙的和中 $Y(a)G(b)$ 的总贡献至多为 (7) 主量的 $O_{r,u,v,f}(\sqrt{\epsilon_k/\delta})+o(1)$ 倍。先固定 $\rho$，再取充分大的固定 $k$，因 $\delta=\rho/(10(k+2))$，该相对误差可以小于 $1/2$。在 $Y$ 中扣掉素数及素数幂，就得到 (1)。两端都排除 $p\le Z$ 后，非平方自由的例外位置只有 $O(X/Z)$，不互素的位置只有 $O(X L/Z)$。每个权重在粗糙条件下有固定上界，故这些限制不会影响结论。

## 6. 这个正量为何没有回到双素数

这里第二端用的是 $G$，它要求至少两个指定素因子，且所展开的模数的指数至多为 $rv<\alpha$。第一端奇数投影中的反射核涉及 $d$ 直到 $X^{1-\alpha}$，两个指数之和严格小于 1，所以 (6) 能用整数 CRT 计算。若第二端改为素数，GRH 的逐模数估计只能直接支付约 $X^{1/2}$ 个模数，(6) 中的反射核越界。这一步不能直接延续。

本文件给出的正下界能按要求逐项检验。它没有把任何整数多素因子的分解变成双素数分解。

## 7. 用目标归约里的原始奇数层权重取得渐近式

上述主结果有固定正指数 $\delta$ 的优点。本节改用一个趋于零的粗糙指数，换取同 ji_gb_r2_even.md (13) 完全相同的第一端权重 $O_1=O_{\rm odd}$ 和更精确的主项。这次固定 $r\ge2$ 及 $0<u<v,\ rv<1/2$ 即可。保留本文件的 $G$。记
\[
 J_0=C_0\frac{\log L}{\log\log L},\quad
 Z_1=\exp(L/J_0),\quad
 \mathcal D_X=
 \sum_{\ell}\frac1{\phi(\ell)}
          \prod_{p\le Z_1}\left(1-\frac{1_{p\nmid X}}{p-1}\right).
\]
这里 $\ell$ 仍取 $r$ 个指定素数的积。$C_0$ 为依赖 $r,v$ 的充分大固定常数。则
\[
 \boxed{-\sum_{\substack{a+b=X\\P^-(ab)>Z_1}}
     O_1(a)G(b)=\operatorname{Li}(X)\mathcal D_X+O(X L^{-10}),
 \quad \operatorname{Li}(X)\mathcal D_X\asymp_{r,u,v}
            \mathfrak S(X)X J_0/L^2 .} \tag{8}
\]

证明时，先取 $0<\xi<(1/2-rv)/10$。在两端排除小素数的容斥中把模数截至 $X^\xi$。若有差别，某个端点的 $Z_1$ 光滑部分 $b_1(n)$ 必定大于 $X^\xi$。取
$s=(\log J_0)/(2\log Z_1)$，则
\[
 \sum_{n\le X} b_1(n)^s
 \le X\prod_{p\le Z_1}(1-p^{-1+s})^{-1}
 \le X\exp(O(\log L+\sqrt{J_0}\log J_0)).
\]
后一界由 $\sum p^{-1}\ll\log L$ 及 $p^s-1\le s\sqrt{J_0}\log p$ 直接得到。$X^{-\xi s}=\exp(-\xi J_0\log J_0/2)$，所以取充分大的 $C_0$ 即可让例外集比例小于 $L^{-2000}$。在素数端的主项中，延长截断容斥的倒数权重时也只需把 $1/p$ 换成 $1/(p-1)$，同样的估计成立。固定次约数矩足够支付截断后的损失。

在两端实际粗糙的分拆上，可忽略非平方自由、非互素位置和 $a\le W^2$，其中 $V,W$ 是 ji_gb_r2_balanced.md 的尺度。这些集合的贡献为 $O(X L^{-10})$。在其余位置上，
\[
 (P+O_1)(a)=\frac12\sum_{d\mid a}\mu(d)
       \big(f_0(d)+1-f_0(a/d)\big),
\]
其中 $f_0(d)=(\log^+(W/d)-\log^+(V/d))/\log(W/V)$。先作这一步精确替换，再展开粗糙条件，对所有整数都使用右边作为延拓。因而不必在容斥展开后重新假设平方自由。

两端掩码 $m,s'\le X^\xi$，$d\le X/V$。CRT 逐组累计余项不超过 $O(X^{1/2+rv+2\xi+o(1)})$。主项用第 4 节的相同积分和欧拉乘积，两个核在原点的极点都被逆 $\zeta$ 消掉，$\ell$ 仍提供 $O_r(1/\ell)$。固定带宽后，在一开始把 $\xi$ 取到足够小即可吸收 $X^{O(\xi)}$ 的损失。由此 $(P+O_1)(a)G(b)$ 的粗糙和为 $O(XL^{-10})$。再对素数端用逐行 GRH，误差 $O(X^{1/2+rv+\xi} L^{O(1)})$，得到 (8)。

每个正项的权重至多为 $2^{J_0+1/u}=L^{o(1)}$。故对任意固定 $\epsilon>0$，正项对应的有序配对个数至少为 $\gg_\epsilon \mathfrak S(X)X/L^{2+\epsilon}$。可要求 $b>X^{rv}$，并去掉非平方自由和非互素的位置。即使选择 $ru$ 任意接近 $1/2$，此处仍然固定 $rv<1/2$，误差没有对 $rv\uparrow 1/2$ 作一致保证。用真实素数代替 $G$ 的困难仍是第 6 节的反射核超出 GRH 可逐行支付的范围。
