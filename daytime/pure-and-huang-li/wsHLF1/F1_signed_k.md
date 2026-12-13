# F1 第二轮　有符号端点中 $k$ 含指定因子时的平衡块

结论只需 Dirichlet GRH，适用于每个充分大的固定偶数 $N$。这里 $k$ 是 $N-n=kq$ 中带 Möbius 权或任意有界权的变量，$q$ 无权或带 $\log q$。在原逐 $q$ 取绝对值时，$q$ 会携带任意对偶权，本稿不处理这种权。本稿不由此宣称已证哥德巴赫或原扭曲分布。

## 1　范围和结论

取任意固定 $0<b<a<1$，例如 $b=0.09,\ a=0.10$。记 $L=\log N$，$W=\exp(L^a)$，$B=\exp(L^b)$，$x\sim X$ 表示 $X<x\le 2X$。后续证明中局部使用的 $a,b$ 表示整数，尺度始终由 $W,B$ 记出。任意固定 $C>0$ 下，$B^CL^C=W^{o(1)}$，而 $N^{o(1)}$ 不能一律写成 $W^{o(1)}$。下文严格区分两者。令
\[
 \sqrt N B^{-C}\le D,P,K\le\sqrt N B^C,\qquad
 \mathcal K=\{k\sim K:(k,N)=1,\ \exists\,r\mid k,\ W\le r\le N^{0.002}\}.
\]
$r$ 可为合数。对 $d$ 用 $\alpha_d^0=\mu(d)1_{(d,M_0)=1}1_{d\in I}$，其中 $1\le M_0\le N^C$ 为固定整数，$I$ 为任意固定区间，允许 $M_0=1$ 和全区间。对 $s\sim P$ 用任意 $|\beta_s^0|\le 1$。则
\[
 \boxed{\displaystyle
 \sum_{k\in\mathcal K}
 \max_{J\ {\rm 区间}}\left|
 \sum_{\substack{d\sim D,\ s\sim P,\ q\in J\cap\mathbb Z_{>0}\\
                       ds+kq=N}}
       \alpha_d^0\beta_s^0
 \right|
 \ \ll_C N W^{-1/4+o(1)} .}
 \tag{K1}
\]
每个 $k$ 有自己的 $J$。同一结论允许再乘任意依赖 $k$ 的 $q$ 权，只要在 $[1,N]$ 的上确界及总变差为 $W^{o(1)}$，这由分部求和即得。$\log q$ 符合条件。$\beta_s^0$ 同样允许 $W^{o(1)}$ 的放大。

应用时，直接展开 $\Lambda(m)=\sum_{kq=m}\mu(k)\log q$，或看第 6 节的平方自由版本。在 $jd\ell+kq=N$ 中先固定 $1\le j\le B^C$，令 $s=j\ell$，$\beta_s^0=1_{j\mid s}\Lambda(s/j)$，以 $P$ 表示 $j$ 乘 $\ell$ 的二进尺度，放大固定的 $C$ 即可。允许 $\ell$ 上独立附加任意限集。$j$ 的求和损失亦为 $W^{o(1)}$。此时 $d\ell$ 可达 $N^{1-o(1)}$，而 $d$ 本身无需含标记因子。这里对 $q$ 取区间的自由只随 $k$ 变化。

## 2　截点分离、约数矩和用到的外部界

对每个 $k$ 对偶化外侧绝对值，把 $q$ 在 $J$ 内改写为 $ds$ 属于随 $k$ 变化的区间，且 $ds<N$。以两个前缀之差表示，零前缀忽略。对半整数前缀端点 $x_k$ 用截断 Perron
\[
 1_{ds<x_k}=\frac{1}{2\pi i}\int_{\lambda-iN^{10}}^{\lambda+iN^{10}}
     \left(\frac{x_k}{ds}\right)^z\frac{dz}{z}+O(N^{-8}),
 \qquad \lambda=1/\log(2N).
\]
因 $ds$ 为整数，$\left|\log(x_k/(ds))\right|\gg 1/N$，积分绝对核总损 $O(L)$。每个 $k$ 只选一种符合条件的 $k=ur$，二进切成 $u\sim U,\ r\sim R$。对固定 $z$，令 $\alpha_d=\alpha_d^0d^{-z}$，$\beta_s=\beta_s^0s^{-z}$。$x_k^z$、外部权、分解的选择均吸入 $c_{u,r}$，归一化后 $|c_{u,r}|\le1$ 且支撑于 $(ur,N)=1$。只须估计
\[
 \mathcal A=\sum_{u\sim U,r\sim R}c_{u,r}
             \sum_{d\sim D,s\sim P}\alpha_d\beta_s\,1_{ds\equiv N\bmod ur}.
 \tag{K2}
\]
这里 $UR\asymp K,\ W/2\le R\le N^{0.002}$，故
\[
 U/D,\ U/P\ll W^{-1+o(1)},\qquad
 UR^2/D\gg W^{1-o(1)},\qquad
 U^{7/2}R^6\ll N^{1.755+o(1)}.
 \tag{K3}
\]
以后所有 $W^{o(1)}$ 对上述固定 $C$ 一致。

对正整数 $b$，$\tau$ 为约数个数函数，
\[
 \sum_{n\le X}\tau(n)^b\ll_b X(1+\log X)^{2^b-1}.
 \tag{K4}
\]
事实上 $\tau(n)^b\le\tau_{2^b}(n)$，在 $p^e$ 处把 $b$ 个选取的指数 $a_i\in[0,e]$ 送到 $e$ 个层 $1\le t\le e$ 中集合 $\{i:a_i\ge t\}$ 各取值的出现次数，得到单射。对 $\tau_{2^b}$ 作调和求和即可。

使用 [F1_TypeII.md](./F1_TypeII.md) 式 (T2) 的乘法大筛与 (T3) 的 GRH 界，均按其中的推导。特别是对模数为 $N^{O(1)}$ 的任意特征 $\xi$ 及 $a\le N^{O(1)}$，
\[
  \sum_{d\sim D,(d,a)=1}\alpha_d\xi(d)\ll_\epsilon D^{1/2}N^\epsilon .
 \tag{K5}
\]
附加互素可并入主特征，$d^{-\lambda}$ 可用分部求和。完全 Kloosterman 和界采用 [J. Maynard，Primes in arithmetic progressions to large moduli III，牛津库全文第 26 页引理 10.4](https://ora.ox.ac.uk/objects/uuid%3Ada3b7279-d413-4ab1-962e-afa5d67507c2/files/s6w924c97m#page=26)，已核对该引理，未另打开其引用的书。两次 Cauchy 布局参见 [F1_dispersion.md](./F1_dispersion.md)，下文说明如何避免在靠近平衡处损失不可吸收的约数界。

## 3　第一次 Cauchy 与首个对角部分

令 $\psi(x)=e^{4-x^2}$，故 $\psi\ge1$ 于 $[1,2]$。在 $u,s$ 上 Cauchy 并放大 $s$ 区间，得到
\[
 |\mathcal A|^2\ll UP E,\quad E_0=D^2P/U,\qquad
 E=\sum_{u\sim U}\sum_{s\in\mathbb Z}\psi(s/P)
     \left|\sum_{r\sim R,d\sim D}c_{u,r}\alpha_d
              1_{ds\equiv N\bmod ur}\right|^2 .
\]
展开后写 $r_1=ha,\ r_2=hb,\ (a,b)=1,\ h=(r_1,r_2)$，必要条件为 $d_1\equiv d_2\bmod uh$。若 $h>2D/U$，则 $d_1=d_2=d$。这部分只需估计绝对值。可先截 $|s|\le PL$，高斯尾总计 $O(N^{-100})$。若 $ds=N$，总计 $\ll UR^2\tau(N)$，相对 $E_0$ 为 $N^{-1/2+o(1)}$。$s=0$ 因 $(ur_i,N)=1$ 和 $ur_i>1$ 无项。其余 $u,r_1,r_2$ 都整除 $|N-ds|$，故总计
\[
 \ll \sum_{1\le |v|\le 4DPL,\ v\ne N}\tau(|v|)\tau(|N-v|)^3
 \ll DP W^{o(1)}
 \ll E_0 W^{-1+o(1)}
\]
由 Cauchy、(K4) 及 (K3) 得出。此处 $v=ds$，且 $N/(DP)=W^{o(1)}$。

对余下 $h\le2D/U$，置 $A=R/h\ge1/2$，$a,b\sim A$。当 $(d_1,uha)=(d_2,uhb)=1$ 且 $d_1\equiv d_2\bmod uh$ 时，两条件按 CRT 给 $s$ 一个剩余类 $z_0\bmod uhab$，分别为 $N\overline d_1\bmod uha$ 与 $N\overline d_2\bmod uhb$。令 $e_c(x)=\exp(2\pi i x/c)$。Poisson 给
\[
 \sum_{s\equiv z_0\bmod uhab}\psi(s/P)
 =\frac{P}{uhab}\sum_{\nu\in\mathbb Z}
    \widehat\psi\left(\frac{\nu P}{uhab}\right)e_{uhab}(\nu z_0).
\]
可截到 $|\nu|\le H=L^2UhA^2/P$，高斯 Fourier 尾总计 $O(N^{-100})$。这里即使 $H<1$ 也只需保留零频。

## 4　零频的平均估计

令
\[
 V(m,a)=\frac1{\varphi(m)}\sum_{\chi\bmod m}
       \left|\sum_{d\sim D,(d,a)=1}\alpha_d\chi(d)\right|^2.
\]
按 $h\sim Y$ 分段，$Y$ 可从 $1/2$ 开始，令 $M=UY,\ A_*=R/Y$。由模 $uh$ 的特征正交、两和乘积取平方平均，再对 $a,b$ 之一平凡求和，该段零频绝对值至多
\[
 \ll\frac{P}{M A_*}
       \sum_{A_*/2<a\le 2A_*}\sum_{M<m\le4M}\tau(m)V(m,a).
 \tag{K6}
\]
这里 $m=uh$ 的重数至多 $\tau(m)$，且 $A_*\gg1$。互素要求已由特征及 $(d,a)=1$ 加入。

先证未加约数权的平均界
\[
 \sum_{M<m\le4M}V(m,a)\ll MD L^{O(1)} .
 \tag{K7}
\]
在这里 $N^{0.498-o(1)}\ll M\ll D$。把特征按本原导子 $f$ 分组，$m=vf$。因 $m/\varphi(m)=\sum_{t\mid m}\mu^2(t)/\varphi(t)\ll L$（将此和放大至 $t\le4M$，或用 $\sum_{t\le X}1/\varphi(t)\ll1+\log X$），可用 $O(L/M)$ 代替 $1/\varphi(m)$。后一个调和界由把 $t/\varphi(t)$ 同样展开、再用 $\sum_{r\ge1}\mu^2(r)/(r\varphi(r))<\infty$ 得到。

若 $f\le N^{0.01}$，由 (K5) 每一项平方 $\ll DN^{o(1)}$，特征的出现次数至多 $\sum_{f\le N^{0.01}}O((M/f)f)\ll MN^{0.01}$，对此部分足够。对其余 $f\sim F$，固定 $v\le4M/F$。诱导特征带来的额外限制为 $(d,v)=1$，故系数 $\alpha_d1_{(d,av)=1}$ 与导子 $f$ 无关。用 (T2) 并放大本原特征的范围，这个导子段的贡献至多
\[
 \ll \frac{L}{M}\frac{M}{F}(D+F^2)D
 \ll LD(D/F+F)\ll LDM .
\]
最后一步用 $F\gg N^{0.01}$、$D/M\ll N^{0.002+o(1)}$ 及 $F\ll M$。对 $F$ 求和得 (K7)。这里无需为附加互素展开所有约数。

在 (K6) 中，$\tau(m)\le W^{1/2}$ 的部分用 (K7)，贡献
\[
 \ll PD W^{1/2+o(1)}\ll E_0 W^{-1/2+o(1)} .
\]
其余 $m$ 用正交直接数同余对，$V(m,a)\ll D+D^2/M\ll D^2/M$。又由 (K4)
\[
 \sum_{M<m\le4M,\ \tau(m)>W^{1/2}}\tau(m)
 \ll M W^{-1/2+o(1)}.
\]
故此部分 $\ll (PD^2/M)W^{-1/2+o(1)}\ll E_0 W^{-1/2+o(1)}$。$Y$ 的二进段数为 $W^{o(1)}$。这一步的平均是保留短因子 $r$ 带来节省的关键。若直接每项用 (K5) 并以最坏约数界计数，$N^{o(1)}$ 会超过从 $R$ 得到的节省。

## 5　非零频与第二次 Cauchy

固定 $h$ 并设 $H\ge1$。抽出 $P/(UhA^2)$，将非零频和记作 $Z_h$。除 $\alpha_{d_1}\overline{\alpha_{d_2}}$、互素条件、$d_1\equiv d_2\bmod uh$ 及相位外，各权只依赖于 $u,a,b,\nu$，模长 $O(1)$。

将相关素数独立等概率染两色，限制 $a$ 的素因子全为第一色、$b$ 的素因子全为第二色，乘 $2^{\omega(a)+\omega(b)}$。对互素的 $a,b$ 取期望正好恢复原和，对不互素者则为零。固定染色后，两组 $(a,b)$、$(a',b')$ 自动满足 $(aa',bb')=1$。下述界对染色统一。对 $u,d_1,d_2$ 使用 Cauchy，保留 $d_1\equiv d_2\bmod uh$，把平方和中的 $d_i$ 放大到高斯权 $\psi(d_i/D)$。因 $h\le2D/U$，第一因子计数 $\ll D^2/h$，故
\[
 |Z_h|^2\ll(D^2/h)Z_{2,h},
\]
其中 $Z_{2,h}$ 取固定染色下平方展开后各 $(u,a,b,a',b',\nu,\nu')$ 的平滑 $d$ 核绝对值加权总和的上界，权含染色因子。

置 $\Delta=\nu a'b'-\nu'ab$。若 $\Delta=0$，令 $t=|\nu|a'b'=|\nu'|ab\le 4HA^2$。每个 $t$ 的元组数 $\le 2\tau(t)^4$，两组染色权乘积 $\le\tau(t)^4$，由 (K4) 得
\[
 Z_{2,h}^{=}\ll \frac{D^2}{h}\,HA^2 L^{O(1)}.
\]
这里对每个 $u$ 只用了平滑同余对计数 $O(D^2/(Uh))$，可按 $d_1$ 固定后高斯权等差和 $\ll1+D/(Uh)$ 得到。对角不能用逐点 $N^{o(1)}$ 替代对数矩。

若 $\Delta\ne0$，此处可用 $N^{o(1)}$ 损失。令
\[
 P_1=uh aa',\qquad P_2=uh bb',\qquad T=uh aa'bb'.
\]
因 $(P_1,P_2)=uh$，两个相容的单位类 $d_i\bmod P_i$ 等价于单个单位类 $d\bmod T$，原两相位之商等于 $e_T(N\Delta\bar d)$。不要求 $(a,a')=1$ 或 $(b,b')=1$。分别补全 $d_1,d_2$ 后，频率 $f_1,f_2$ 对应完全和
\[
 S(N\Delta,f_1bb'+f_2aa';T)
 =\sum_{d\bmod T}^{*}e_T(N\Delta\bar d+(f_1bb'+f_2aa')d).
\]
归一化 Fourier 权绝对和 $\ll J^2$，其中
\[
 J=1+\frac{D}{UhA^2}=1+\frac{Dh}{UR^2}\ll h.
\]
由第 2 节所引 Weil 界 $|S(m,n;T)|\ll\tau(T)T^{1/2}(m,n,T)^{1/2}$，以及 $(N,T)=1$，核绝对值
\[
 \ll N^{o(1)} J^2 U^{1/2} h A^2 (\Delta,u aa'bb')^{1/2}.
\]
这里有一个简化估计，直接用 $(\Delta,aa'bb')^{1/2}\ll A^2$。再用 $\sum_{u\sim U}(\Delta,u)\ll U\tau(|\Delta|)$，对两组 $a,b$ 及频率平凡求和，吸收染色权，得
\[
 Z_{2,h}^{\ne}\ll N^{o(1)}J^2 U^{3/2}h A^8 H^2.
\]
因此
\[
 \begin{aligned}
 \frac{|Z_h|^2}{D^4 A^4}
 &\ll \frac{L^{O(1)}H}{h^2 A^2}
       + N^{o(1)}\frac{J^2U^{3/2}A^4H^2}{D^2} \\
 &\ll \frac{L^{O(1)}U}{hP}
       +N^{o(1)}\frac{U^{7/2} R^8 J^2}{h^6(DP)^2}
 \ll W^{-1+o(1)}+N^{-0.241+o(1)} .
 \end{aligned}
\]
最后一步用 $U^{7/2}R^8=(UR)^{7/2}R^{9/2}\ll N^{1.759+o(1)}$。乘回 $P/(UhA^2)$，非零频总计 $\ll E_0 W^{-1/2+o(1)}\sum_{h\le2R}1/h$。合并前两节得到 $E\ll E_0 W^{-1/2+o(1)}$，进而
\[
 |\mathcal A|\ll DP W^{-1/4+o(1)} .
\]
第 2 节的截断与二进损失均已允许，证得 (K1)。

## 6　附录　保留 $\mu^2(q)$ 和互素

对 (K1) 内和再乘 $\mu^2(q)1_{(q,kN)=1}$，仍有
\[
 \sum_{k\in\mathcal K}\max_J
 \left|\sum_{\substack{d\sim D,\ s\sim P,\ q\in J\cap\mathbb Z_{>0}\\ds+kq=N}}
  \alpha_d^0\beta_s^0\mu^2(q)1_{(q,kN)=1}\right|
 \ll N B^{-1/2} L^{O(1)} .
 \tag{K8}
\]
这可配合 $\mu(q)\mu(kq)=\mu(k)\mu^2(q)1_{(q,k)=1}$ 与 $\log q$ 使用。因 $(k,N)=1$，条件 $(q,N)=1$ 等价于 $(ds,N)=1$，将 $(d,N)=1$ 并入 $M_0$ 的互素限制，将 $(s,N)=1$ 并入 $\beta_s^0$。这样不需要为 $N$ 的任意素因子付出约数损失。

展开
\[
 \mu^2(q)1_{(q,k)=1}
 =\sum_{t^2\mid q}\mu(t)\sum_{a\mid(q,k)}\mu(a).
\]
仅保留 $a,t\le B$。若任一越界，$m=kq=N-ds$ 含一个 $v^2\mid m,\ v>B$，此类 $m<N$ 至多 $O(N/B)$ 个。每个 $m$ 的全体 $k,q,a,t,d,s$ 选择数至多 $\tau(m)^3\tau(N-m)$，故由 Cauchy 两次和 (K4) 可将尾部总计为 $O(N B^{-1/2} L^{O(1)})$。其余固定 $a,t$ 后要求 $a\mid k$，只须考察 $(t,N)=1$。令 $b_0=[t^2,a]$。以 $k'=b_0k,\ q'=q/b_0$ 代换，则 $k'\sim b_0K$ 仍含原来的 $r$ 且 $(k',N)=1$。原 $k$ 到 $k'$ 为单射，$q'$ 的区间仍可依赖 $k'$。因 $b_0\le B^3$ 且新互素模数 $[M_0,N]\le N^{C+1}$，在 (K1) 中将固定的 $C$ 换为 $C+3$ 即可。对 $a,t$ 最多损 $B^2=W^{o(1)}$，主部分小于所列尾界。这证明 (K8)。

若对 $\log q$ 作分部求和及对 $j\le B^C$ 求和，(K8) 可先把这里的截点 $B$ 改为 $B^{2C+4}$，再固定放宽 (K1) 的尺度常数。相同证明仍有任意次对数节省。截点改变不会影响 $r$ 的下限 $W$。

## 7　非平衡尺度与小 $k$ 的无标记估计

设 $D,P,K\ge1/2$，$DP<N$，$K\le N$。若 $DP\ge N$，则 (K1) 的内和为空。下文 $\mathcal B(\mathcal K')$ 表示 (K1) 左边，$\mathcal K'$ 为所取的 $k\sim K,\ (k,N)=1$ 的集合，其余权、区间同 (K1)。

### 7.1　无需标记的部分

对任意 $\mathcal K'$ 有
\[
 \boxed{\displaystyle
 \mathcal B(\mathcal K')
 \ll DP L^{O(1)}
   \left(\frac{K}{\sqrt{DP}}+\frac1{\sqrt P}
           +D^{-1/4}N^{o(1)}\right).}
 \tag{K9}
\]
特别是当 $D,P\ge N^\delta$，$\delta>0$ 固定，且 $K\le\sqrt{DP}/W^{1/4}$ 时，(K1) 界成立，不要求 $k$ 含任何标记，也不限制 $K/D,K/P$ 的下界。

证明时先按第 2 节分离区间。由 $(k,N)=1$，条件 $ds\equiv N\bmod k$ 对两个单位类用乘法特征正交即可。对特征项取绝对值，将 $k=vf$ 按导子 $f\sim F$ 分组，$v\le 2K/F$。小导子段 $F\le D^{1/4}$ 的代价由 (K5)、$s$ 和的平凡界及 $1/\varphi(k)\ll L/K$ 给出，至多
\[
 \ll \frac{L}{K}\frac{K}{F}\,F^2\sqrt D\,P N^{o(1)}
 \ll DP D^{-1/4}N^{o(1)}.
\]
其余段固定 $v$，附加 $(d,v)=(s,v)=1$，两向量都不依赖导子。用 Cauchy 和两次 (T2)，代价为
\[
 \ll \frac{L}{F}\sqrt{D(D+F^2)P(P+F^2)}
 \ll DP L\left(\frac1F+\frac1{\sqrt D}+\frac1{\sqrt P}
                         +\frac F{\sqrt{DP}}\right).
\]
求和各段并付出 Perron 损失即得 (K9)。这一步使用了 $q$ 本身没有任意符号。

### 7.2　有标记的非平衡部分

设 $D,P\ge N^\delta$，$\delta>0$ 固定。每个 $k\in\mathcal K'$ 有一个 $k=ur,\ u\sim U,\ r\sim R$ 的分解。只要求
\[
 \begin{aligned}
 U&\le\min(D,P)W^{-1+o(1)},\\
 \frac{U^2 R^2}{D^2P}
 +\frac{U^{7/2}R^6}{(DP)^2}
 +\frac{U^{3/2}R^2}{P^2}&\ll N^{-\delta}.
 \end{aligned}
 \tag{K10}
\]
则有
\[
 \boxed{\mathcal B(\mathcal K')\ll DP W^{-1/4+o(1)}.}
 \tag{K11}
\]
若所选分解分布在多个二进 $U,R$ 上，逐段一致满足 (K10) 时仍可合并。(K10) 不要求 $UR^2$ 大于 $D$，也不需要 $D,P$ 同阶。下述修正给出证明。

**第一处计数。** 在第 3 节 $ds=N$ 的贡献与 $E_0$ 之比至多 $N^{o(1)}U^2R^2/(D^2P)$。$ds\ne N$ 时为避免 $DP$ 比 $N$ 小的损失，在长度 $O(X)$ 的区间上用局部版 (K4)，其中 $X=DPL\gg N^\delta$。具体地，对 $1\le n\le N^2$ 将素因子按重数分组，大于 $\sqrt X$ 者至多 $O_\delta(1)$ 个，其余从左至右依次相乘，每组乘积刚超过 $\sqrt X$ 即停止，最后可有一组未超过。每组乘积 $\le X$，组数 $O_\delta(1)$。由 $\tau$ 的次乘性，对任一固定正整数 $b_1$，有
\[
 \tau(n)^{b_1}\ll_{\delta,b_1}\sum_{e\mid n,\ e\le X}\tau(e)^{C_1}
\]
其中 $C_1=C_1(\delta,b_1)$ 取足够大的整数，右边只取 $\tau$ 最大的一组即足够。于是区间和至多 $\ll\sum_{e\le X}\tau(e)^{C_1}(X/e+1)\ll X L^{O_\delta(1)}$，最后一步用 (K4) 和分部求和，固定 $b_1$。对 $|N-ds|$ 应用此界，仍得 $DP W^{o(1)}$。

**零频。** (K6) 中若 $M\ge D^{1/2}N^{\delta/8}$，将 (K7) 的导子分界改成 $M N^{-\delta/8}$。小导子由 (K5) 给出总计 $\ll DM N^{-\delta/8+o(1)}$，大导子因 $F\gg M N^{-\delta/8}$ 仍有 $D/F\ll M$。由此 (K7) 及其后的好坏模数估计不变。若 $M<D^{1/2}N^{\delta/8}$，则 $U\le2M\ll DN^{-3\delta/8}$，(K6) 直接用 (K5) 及 $\sum_{m\le4M}\tau(m)\ll ML$，代价 $\ll PD N^{o(1)}$，相对 $E_0$ 已有固定幂省。

**非对角。** 将第 5 节 $\Delta\ne0$ 时 $(\Delta,aa'bb')^{1/2}\ll A^2$ 的粗估改为公因子平均。记 $\Gamma=(ab,a'b')$，则
\[
 (\Delta,aa'bb')^{1/2}\le \Gamma\cdot(\nu,ab)\cdot(\nu',a'b').
\]
这是因为 $(\Delta,ab)\le\Gamma\cdot(\nu,ab)$ 及交换两组后的同式。对 $0<|\nu|\le H$ 求和有 $\sum(\nu,ab)\ll H\tau(ab)$。又 $\sum_{a,b,a',b'\sim A}\Gamma\ll A^4 N^{o(1)}$，将两乘积看作 $\le4A^2$ 的整数，用约数界控制重数，再按共同约数计数即得。因此
\[
 Z_{2,h}^{\ne}\ll N^{o(1)}J^2U^{3/2}h A^6H^2.
\]
保留 $J=1+Dh/(UR^2)$，该项在 $|Z_h|^2/(D^4A^4)$ 内的代价至多
\[
 \ll N^{o(1)}\frac{U^{7/2}R^6 J^2}{h^4(DP)^2}
 \ll N^{o(1)}
    \left(\frac{U^{7/2}R^6}{(DP)^2}
       +\frac{U^{3/2}R^2}{P^2}\right).
\]
由 (K10) 足够。第 5 节对角项仍由 $U/P\le W^{-1+o(1)}$ 控制。因此 (K11) 成立。

例如，取 $D=N^{0.56},\ P=N^{0.44}/4,\ K=N^{0.505}$，若 $k$ 有约 $N^{0.08}$ 的因子，则 $U\asymp N^{0.425}$，(K10) 三个比值的指数依次为 $-0.55,-0.0325,-0.0825$。另取 $D=P=\sqrt N/2,\ K=N^{0.541}$，要求 $k$ 有约 $N^{0.041}W^2$ 的因子，则 $U\asymp N^{0.5}/W^2$，三指数依次为 $-0.418,-0.004,-0.168$，另带 $N^{o(1)}$ 因子。两例均对标记子集给出任意对数节省，没有对所有 $k$ 作此断言。

## 8　范围说明

在中心窗口，(K1) 只控制含给定因子的 $k$，(K9) 处理更小的全部 $k$，(K11) 处理另外一些有分解的 $k$。本文未单独估计中心窗口内缺标记的全部余项，也未为原问题中的外变量 $q$ 提供逐个独立的对偶符号。$d,\ell,k$ 的窗口 $\sqrt N\exp(O((\log N)^b))$ 不意味着自动覆盖 $N^{1/2\pm\delta}$ 的任一固定正宽度。式 (K1) 在此窗口容许任意 $k$ 权和每个 $k$ 的独立区间，未限制 $q$ 还必须靠近 $\sqrt N$。

## 9　两条自由变量的有符号估计

这一节给出比标记法更宽的固定指数区域，另有一个条件，即 $j$ 在 $d\ell j+kq=N$ 中可自由遍历。所得结果不再要求 $k$ 含任何标记，仍允许每个 $k$ 独立选取 $q$ 区间和符号。第 9.4 节解释在什么组合下能保留 $\ell$ 的大素数权。

### 9.1　定理

设 $0<\xi<1/100$ 固定，$D\ge N^\xi$，$M=N^u,\ K=N^\kappa$，其中 $0\le u\le1,\ 0\le\kappa\le1-\xi$。设
\[
 \boxed{\begin{aligned}
 0.70(u+\kappa)+0.25\max(u,\kappa)&\le0.85-\xi,\\
 u+\kappa-1&\le \min(u,\kappa)/8-\xi.
 \end{aligned}}
 \tag{K12}
\]
设 $I_D,I_M$ 为任意固定区间，$|c_\ell|\le N^{o(1)}$，$M_0\le N^{O(1)}$ 正整数，$e=0$ 或 $1$。$b_k(q)$ 为依赖 $k$ 的权，在 $[1,N]$ 的上确界及总变差均至多 $N^{o(1)}$，可取 $\log q$ 或 $\log(q/\sqrt N)$。令 $\zeta(k,q)=1$ 或 $\mu^2(q)1_{(q,kN)=1}$。在上述条件下，
\[
 \boxed{\displaystyle
 \sum_{\substack{k\sim K\\ (k,N)=1}}\max_{J\ {\rm 区间}}
 \left|\sum_{\substack{d\sim D,\ d\in I_D,\ (d,M_0)=1\\
     d\ell\sim M,\ d\ell\in I_M,\ d\ell j+kq=N\\
     q\in J,\ \ell,j,q\ge1}}
  \mu(d)c_\ell(\log j)^e b_k(q)\zeta(k,q)\right|
   \ll N^{1-\xi/3000}.}
 \tag{K13}
\]
$e=0$ 时 $(\log j)^e$ 恒为 1。若使用 $\zeta=1$，可取更好的指数 $1-\xi/200$。这里 $\ell$ 可为任意正整数，$c_\ell$ 可自行截断，不要求它本身就是 Vaughan 恒等式中较大的素数幂变量。下证也允许 $k\sim K$ 时包含左端点，即 $K\le k\le2K$，因而 $K=1$ 时可计入 $k=1$。

### 9.2　无平方自由限制的证明

先由分部求和去掉 $b_k$，取定各个 $k$ 的区间与对偶相位。记 $m=d\ell$。$q$ 为正整数且在所给区间，等价于 $mj\equiv N\bmod k$ 和 $x=mj/N$ 在 $[1/N,1-1/N]$ 的某个子区间 $I_k$ 中。特别地 $(m,k)=1$。$e=1$ 时写
\[
 \log j=\log x+\log(N/m).
\]
合并 $m$ 上的权得到若干列
\[
 a_m=1_{m\in I_M}(\log(N/m))^{e_1}
       \sum_{\substack{d\ell=m,\ d\sim D\\d\in I_D,\ (d,M_0)=1}}\mu(d)c_\ell,
 \qquad e_1=0\ \text{或}\ 1.
\]
于是 $|a_m|\le N^{o(1)}$。并且对每个 $k$，
\[
 \left|\sum_{\substack{m\sim M\\ (m,k)=1}}\frac{a_m}m\right|
 \ll D^{-1/2} N^{o(1)} .
 \tag{K14}
\]
事实上固定 $\ell$ 且 $(\ell,k)=1$，$d$ 的范围仍为一个区间，$(d,kM_0)=1$ 由主特征加入。由 (K5) 同样的 GRH 界及分部求和，$d$ 的倒数加权和至多 $D^{-1/2}N^{o(1)}$，再求 $\sum |c_\ell|/\ell$ 即得。

**平滑化。** 取 $\lambda=\xi/100,\ \Delta=N^{-\lambda}$。固定非负 $g\in C^\infty_c([-1,1])$ 满足 $\sum_{i\in\mathbb Z}g(t-i)=1$，例如把在开区间为正的光滑截断除以其周期平移和。对每个 $k$ 保留所有支撑区间 $[(i-1)\Delta,(i+1)\Delta]$ 完全落在 $I_k\cap[\Delta,1-\Delta]$ 内的项 $g(x/\Delta-i)$。端点区间的开闭按原条件处理。误差只在有界个总长度 $O(\Delta)$ 的小区间上。按 $n=mj\equiv N\bmod k$ 计数，每个 $n$ 仅有 $N^{o(1)}$ 个可能分解，故总误差
\[
 \ll N^{o(1)}\sum_{k\sim K}(N\Delta/k+1)
 \ll N^{1-\lambda+o(1)} .
\]
这已包含 $q$ 小或 $j$ 小造成的边界。对固定 $i$，把该项是否保留的指示并入对偶权 $\gamma_k$，$|\gamma_k|\le1$。相应的测试函数为
\[
 w(x)=g(x/\Delta-i)(\log x)^{e_2},\qquad e_2=0\ \text{或}\ 1,
\]
在正区间外延拓为零，支撑于 $[\Delta,1-\Delta]$，各阶导数 $\ll_j L\Delta^{-j}$。全体 $i$ 至多 $O(N^\lambda)$ 个。

**Poisson。** 对每个 $(m,k)=1$，
\[
 \sum_{j\equiv N\bar m\bmod k} w(mj/N)
  =\frac{N}{mk}\sum_{h\in\mathbb Z}
    \widehat w\left(\frac{hN}{mk}\right)e_k(Nh\bar m).
\]
零频乘回 $a_m\gamma_k$，对每个 $i$ 合计 $\ll N D^{-1/2}N^{o(1)}$，由 (K14) 得到。用任意阶分部积分可截取
\[
 0<|h|\le H=N^{2\lambda}MK/N
\]
处理非零频，尾误差可以小于 $N^{-100}$。若 $H<1$ 则没有该部分。其余按符号和 $|h|\sim T$ 切分，$1/2\le T\le H$，末段可截短。

使用 [S. Bettin、V. Chandee，Trilinear forms with Kloosterman fractions，作者稿第 2 页定理 1](https://arxiv.org/pdf/1502.00769#page=2)，已核对该版原式 (1.2)，未另打开期刊版。对 $m\sim M,\ k\sim K,\ t\sim T$ 和三列复系数，该定理给
\[
 \begin{aligned}
 \left|\sum_{(m,k)=1,\ t} A_m B_k C_t\, e_k(\vartheta t\bar m)\right|
 &\ll_\varepsilon \|A\|_2\|B\|_2\|C\|_2
     \left(1+\frac{|\vartheta|T}{MK}\right)^{1/2} \\
 &\qquad{}\times\left\{(TMK)^{7/20+\varepsilon}(M+K)^{1/4}
         +(TMK)^{3/8+\varepsilon}(TM+TK)^{1/8}\right\}
 \end{aligned}
\]
其中 $\vartheta\ne0$ 为整数，本处取 $\pm N$。原文使用的区间尺度与这里相差常数 2，不改变估计。若 $k=1$ 单独加入，则由 (K12) 第二行 $H<1$，不需要该定理。

提出 $N/(MK)$ 后，余下光滑权为
\[
 \frac1{xy}\widehat w\left(\frac{\pm TNz}{MKxy}\right),
 \qquad (x,y,z)=(m/M,k/K,|h|/T).
\]
对 $[1,2]^3$ 中这三个变量各至多求一次导的所有混合偏导数均 $\ll L N^{6\lambda}$，因为 $TN/(MK)\le N^{2\lambda}$，且 $\widehat w$ 前三阶导数由 $\int |w|$ 的常数倍控制。逐变量分部求和，故在该代价内可转化为三列分离系数的和，区间截断直接加入各列。三列二范数乘积 $\ll N^{o(1)}(MKT)^{1/2}$，定理中的平方根因子 $\ll N^\lambda$。

对 $i$、符号及 $T$ 求和后，取 $T\le N^{2\lambda}MK/N$，两个非零频上界除以 $N$ 后分别为
\[
 \ll N^{10\lambda+o(1)}
   N^{0.70(u+\kappa)+0.25\max(u,\kappa)-0.85},
 \qquad
 \ll N^{10\lambda+o(1)}
   N^{u+\kappa-1-\min(u,\kappa)/8}.
\]
这里的 $10\lambda$ 包含 $i$ 的 $\lambda$、三次分部求和的 $6\lambda$、平方根的 $\lambda$ 及频率上限带来的至多 $2\lambda$，定理中 $\varepsilon$ 可任意小。由 (K12) 有固定余量。零频经 $i$ 求和亦为 $O(N^{1-\xi/2+\lambda+o(1)})$。最大误差来自平滑化，因此无平方自由限制的结论成立。

### 9.3　附加平方自由与互素

令 $\rho=\xi/2000$。如第 6 节展开 $t^2\mid q$ 和 $z\mid(q,k)$，截 $z,t\le N^\rho$。当 $\zeta\ne1$ 时还要求 $(q,N)=1$，因 $(k,N)=1$，这等价于 $(d\ell j,N)=1$。前两变量可分别限制互素，而 $1_{(j,N)=1}$ 用 $\sum_{v\mid(j,N)}\mu(v)$ 展开，亦截 $v\le N^\rho$。若 $t,z$ 越界，则 $N-n=kq$ 含大于 $N^{2\rho}$ 的平方因子，其中 $n=d\ell j$。若 $v$ 越界，则 $v\mid N,\ v\mid n$。故所有尾部按固定次约数界累计
\[
 \ll N^{o(1)}\left(N\sum_{r>N^\rho}\frac1{r^2}
                   +\sum_{v\mid N,\ v>N^\rho}\frac Nv\right)
 \ll N^{1-\rho+o(1)}.
\]
这里每个 $1\le n<N$ 的原分解和展开重数都只收取 $N^{o(1)}$，另有 $O(L)$ 的对数权可吸收。

固定 $z,t,v$，只需考虑 $z\mid k$、$(t,N)=1$，因为可先删除 $p\mid N$ 的平方自由筛因子，即在展开前在 $(q,N)=1$ 上将 $\mu^2(q)$ 写成 $\sum_{t^2\mid q,(t,N)=1}\mu(t)$。令 $b_0=[z,t^2]$，
\[
 k'=b_0k,\quad q'=q/b_0,\quad \ell'=v\ell,\quad j'=j/v .
\]
则 $d\ell'j'+k'q'=N$，$k'$ 与 $N$ 互素。原 $q$ 区间对应每 $k'$ 的 $q'$ 区间，$k\mapsto k'$ 为单射。原 $(\ell,N)=1$、$\ell'$ 是 $v$ 的倍数等均吸入新 $\ell'$ 权。原 $(d,N)=1$ 并入 $M_0$，且 $d\ell'\sim vM,\ d\ell'\in vI_M$。$\log j=\log j'+\log v$，无额外约束。若 $vM\ge N$ 则无项，否则新两尺度对数指数分别增加至多 $\rho,3\rho$，所以满足将 $\xi$ 换为 $\xi/2$ 后的 (K12) 与尺度要求。调用第 9.2 节得 $O(N^{1-\xi/400})$，$t,z$ 的求和损 $N^{2\rho}$，$v\mid N$ 只损 $N^{o(1)}$。与尾界合并得 (K13)。

### 9.4　对真正 Vaughan 余项的整体推论

若 $s=\ell j$ 且 $\ell>V$ 是仅有的 $\ell$ 限制，$j$ 自由遍历，则
\[
 \sum_{\ell\mid s,\ \ell>V}\Lambda(\ell)
     =\log s-\sum_{\ell\mid s,\ \ell\le V}\Lambda(\ell).
\]
第一项取 (K13) 中的 $c_\ell=1_{\ell=1},\ e=1$，把 $s$ 视为该式的 $j$。第二项取 $c_\ell=\Lambda(\ell)1_{\ell\le V},\ e=0$。因此只要所有 $d\ell$ 小项和 $d$ 本身的尺度与 $k$ 的尺度均满足 (K12)，就可控制整个合并的长 $\ell$ 余项。具体例子为 $V=N^{0.005}$，
\[
 \boxed{\displaystyle
 \sum_{\substack{k\le N^{0.515}\\(k,N)=1}}\max_{J\ {\rm 区间}}
 \left|\sum_{\substack{d\ell j+kq=N,\ q\in J\\
 N^{0.2}<d\le N^{0.510},\ \ell>V,\ j,q\ge1}}
       \mu(d)\Lambda(\ell)b_k(q)\zeta(k,q)\right|
 \ll N^{1-c}}
 \tag{K15}
\]
其中 $c>0$ 固定。可再给 $d$ 加任意固定区间限制。核验时只需切分 $D,M,K$ 为二进区间，$u,\kappa\le0.515$，(K12) 两个左边移去右边常数后的最大值分别为 $-0.00025$ 和 $-0.034375$，可取 $\xi=0.0001$。$O(L^3)$ 个块的损失可由 $c=\xi/6000$ 吸收。第一项整段 $\log s$ 的处理也适用于直接以两次 $\Lambda=\mu*\log$ 展开时的 $d,k$，此时可将 $d$ 上界提高到 $N^{0.515}$。

(K15) 的长 $\ell$ 组合没有 $d\ell$ 上限。它包括 $d,\ell$ 都在 $\sqrt N$ 附近的贡献，但没有把 $\ell$ 的这一部分单独取出。若改成 $\ell$ 在给定的窄区间或固定 $j=1$，以上约数和恒等式便不能直接移用。此时需使用前几节的有标记结论或其他估计。即使 $j$ 自由，(K15) 也未保留外变量 $q$ 的逐项任意对偶符号。

## 附录　(R6) 的向量权、多对数秩与受限的移动截点

本附录独立于上文 (K1)–(K15)。以下结论以 [F1_moments.md](./F1_moments.md) (2) 及其第 9.1 节的任意标记权版本为前提，承接 [F1_frontier.md](./F1_frontier.md) 第 6 节。有限矩证明是本轮研究稿。这里只核对第 4 节与标记权的兼容性，把向量权归约到标量权，未把研究稿作为外部已经发表的定理。

### A.1　任意标记权所需的条件

沿用 F1_moments.md 的带、$K$、$W$ 和标记积 $a$，此处 $W$ 数占据的带数，和前文的指数尺度无关。第 9.1 节允许任意 $|\xi(a)|\le1$ 的依据如下。

- 在该稿 (9) 的边核上乘 $\xi(a)\overline{\xi(b)}$，从端点 $F$ 去掉 $\overline{\xi(P_G)}$。仍有 $P_G=D'b,\ P_{G'}=D'a$，故恢复 (5) 的权恰好正确，公共列表归一化不变。
- 第 4.2 节把列表提升到有序列表并固定公共前 $J$ 个位置后，$a$ 只由输入列决定，$b$ 只由输出行决定。新增因子是范数至多 1 的左右对角乘子。第 4.3 节非空部分和去除相等标记的步骤只用了绝对值。第 6 节的路径固定后，新边权不随实根参数与剩余类改变。
- 第 3.1 节主要用 $|c_b|\le1$，升幂后的乘积相等只数分解重数，不要求 $c_b$ 逐素数分离。这就允许在 (2) 中取任意有界的 $\xi(a)$。该论证本身不允许 $\xi$ 同时任意依赖 $a,h$。

### A.2　向量权的标量化

对有限复矩阵 $C=(C_{a,t})$，记
\[
 \gamma_2(C)=\inf_{C_{a,t}=\langle u_a,v_t\rangle}
      \left(\sup_a\|u_a\|_2\right)\left(\sup_t\|v_t\|_2\right)
\]
为经 Hilbert 空间的因子分解范数，内积取第一变量线性。只需考虑有限维，因为可限制到所有向量的线性张成空间。若只给出部分矩阵条目，下文条件指有一个全矩阵延拓达到所述范数界。

若行列数至多 $N^{O(1)}$，任何具有估计 $\gamma_2(C)\le L^B$ 的矩阵都能化成有界行列权乘积的线性组合，组合系数绝对值之和 $\ll L^{B+1}$。证明时可先按上确界把两列向量归一到范数至多 1，提出至多 $2L^B$ 的总系数。在一组正交归一坐标上取独立等概率随机符号 $\varepsilon_j=\pm1$，则
\[
 \langle u_a,v_t\rangle
   =\mathbb E\left[\left(\sum_j\varepsilon_j u_{a,j}\right)
                 \overline{\left(\sum_j\varepsilon_j v_{t,j}\right)}\right].
\]
对任意固定单位球内向量 $u$，用 $\cosh x\le e^{x^2/2}$ 控制实部和虚部的指数矩，给
$\Pr(|\sum_j\varepsilon_j u_j|>z)\le4 e^{-z^2/4}$。
对至多 $N^{O(1)}$ 个向量用并界，积分得最大模的平方期望为 $O(L)$。两个最大模乘积的期望亦为 $O(L)$，由 Cauchy 即得。这就证明所述分解，损失不随向量维数增加。随机符号空间有限，所以在任意有限和中可交换期望与求和。

特别地，若原 (2) 的 $\xi(a)g(h)$ 改为 $C_{a,h}g(h)$，其中 $\gamma_2(C)\le L^B,\ |g(h)|\le\tau(h)$，则提高原估计精度 $B+2$ 即可。甚至列指标可用 $t=(v,k)$、$vk=h$，允许
\[
 \sum_{vk=h} C_{a,(v,k)}g_0(v,k),\qquad |g_0(v,k)|\le1,
\]
因每个分离乘积的列权与 $g_0$ 合并后对 $vk=h$ 求和，仍至多 $\tau(h)$。

若所有条目模长至多 1 且通常的矩阵秩 $r\le L^B$，另有直接证明。$r=0$ 时平凡。取一个绝对行列式最大的 $r$ 阶子矩阵，以所选 $r$ 行表示其余各行。解系数时只需所选 $r$ 列，由 Cramer 法则各系数模长至多 1。因此恰有 $r$ 个有界的分离乘积即可。这也说明低秩是充分条件。一般的 $\gamma_2$ 情形包括任意大小的单位矩阵，其秩不必小。

### A.3　在 (R6) 中的结论

仍取固定 $0<\sigma<1$，$q$ 限在 $\mathcal J\subset[1,N^\sigma]$ 的一个区间内，$(q,N)=1$，$|\lambda(q)|\le1$。对每个 $q$ 选 $0\le y_q<N$。给定任意固定 $B$ 和 $A>0$，可按它们预选标记带数阈值 $K$。对每组 $K$ 个被选的带 $\mathcal T$，$a$ 在这些带各取一个素数相乘，写 $q=av$，$h=vk$。用 $k=(N-n)/q$。若矩阵
\[
 C^{\mathcal T}_{a,(v,k)}
    =\lambda(av)\,1_{av\in\mathcal J}
       1_{\,k\ge (N-y_{av})/(av)}
 \tag{V1}
\]
有 $\gamma_2(C^{\mathcal T})\ll L^B$ 的延拓，便有
\[
 \boxed{\left|
   \sum_{\substack{q\in\mathcal J\\(q,N)=1}}\lambda(q)
   \sum_{\substack{n\le y_q,\ q\mid N-n\\
      \max(W(q),W((N-n)/q))\ge K}}
     \Lambda(n)\mu(N-n)\right|\ll_A N L^{-A}.}
 \tag{V2}
\]
(V1) 在 $av\notin\mathcal J$ 时记为零，无需定义该处的 $y_{av}$。条件可只要求在会使用的条目上准确，即 $1\le a,v,k\le N,\ ah<N,\ (v,N)=1,\ W(k)<K$、$\rho_{\mathcal T}(v)\ne0$ 且 $ah$ 不含任何标记素数的平方。$v,k$ 不依赖于行的限制可一律当作列权。所要求的 $B$ 是与选带数 $K$ 无关的固定常数，不能把依赖 $K$ 的多对数损失无条件交由 (2) 的精度吸收。

证明 (V2) 时，先按 (R2) 删去 $W(k)\ge K$。再在 $W(q)\ge K,\ W(k)<K$ 上使用 Vaughan，前三项仍按 F1_frontier.md 第 2–3 节处理。第四项在 $q$ 的前 $K$ 个占据带中选标记积 $a$，权 $\rho_{\mathcal T}(v)$ 与 (R6) 同。删去带素数平方整除 $N-n$ 的例外，此时 $\mu(avk)=(-1)^K\mu(vk)$。固定 $\mathcal T$，剩下的系数正是
\[
 \sum_{vk=h} C^{\mathcal T}_{a,(v,k)}
       (-1)^K\mu(h)\rho_{\mathcal T}(v)
         1_{(v,N)=1}1_{W(k)<K}.
\]
按 A.2 节分离即可套用 (2)。在延拓后加回带素数平方例外时，每个条目模长 $\ll L^B$，其余重数仍由固定次约数矩吸收。固定 $K$ 后，选带组合 $O_K((1+\log L)^K)$ 可被一个额外的 $L$ 吸收。故只需预先提高所需精度一个仅依赖 $B$ 的固定量。

**允许的移动截点。** 一个便于核验的充分条件是，先要求不带截点的矩阵 $\lambda(av)$ 在所需处有 $\gamma_2\ll L^{B_1}$ 的延拓。再令 $z_q=(N-y_q)/q$。若 $z_q$ 关于 $q$ 单调，则对每个列 $(v,k)$，(V1) 的两个指示函数合起来只限制 $a$ 在一个区间。更一般地，若每列允许至多 $L^{B_2}$ 个区间也可以。例如所有 $y_q$ 非降时，$z_q$ 非增。

事实上把 $1\le a\le N$ 上各列的区间并指示按模 $2N+1$ 作离散 Fourier 展开。按几何和，固定频率 $\nu$ 时，列系数的上确界在零频至多 1，其余至多 $O(L^{B_2}/\min(\nu,2N+1-\nu))$。行相位模长为 1。即掩码可写成总系数绝对值 $O(L^{B_2+1})$ 的有界分离乘积之和，逐项乘以 $\lambda(av)$ 的向量因子即可，因而 (V1) 成立，取固定 $B>B_1+B_2+1$ 即够。乘性 $\lambda$ 在所需的 $(a,v)=1$ 上本来就有秩一延拓。特别地，这使 (R6) 允许上述受限移动截点和更一般的权。

若 $\mathcal J\subset[Q,2Q)$ 且 $Q\ge N^\delta$、$\delta>0$ 固定，按 (R4) 和 (R6) 后的无标记 $q$ 倒数和估计，把 (V2) 的标记条件去掉，得到 $O_{\delta,\epsilon}(NL^{-1+\epsilon})$。此处仍要求原 $\lambda$ 模长至多 1。以上没有给任意对偶系数 $\lambda(q)$ 与任意独立 $y_q$ 提供一致的 $\gamma_2$ 界，因而没有推出原始逐模绝对和的这一精度。

