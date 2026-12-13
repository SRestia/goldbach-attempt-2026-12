# I17　比值 Kloosterman 矩阵的六分之一临界与四重迹

2026-12-13 新加坡。接 [I16](./16_齐次混合迹的短盒与整数权分层.md) 与 [I15](./15_齐次函数的薄层剪切和平方根长盒.md)。本篇给出**归约**。§5 的短盒估计仍以 §2 的几何命题为条件。本稿两种矩阵迹分别写为 $\operatorname{tr}$ 与 $\operatorname{Tr}$，前者作用于有限域单位上的向量，后者作用于这些向量的矩阵空间。

## 1　完整迹

用 $k=\mathbf F_P$，$P=p^\nu$，$\psi$ 非平凡加性特征，$c\in k^\times$。写
\[
 K(z)=P^{-1/2}\sum_{v\in k^\times}\psi(v+z/v),
 \qquad U(x,y)=P^{-1/2}K(c x/y)+1/P
                  \quad (x,y\in k^\times).
\]
$U$ 酉且保持常向量。事实上延拓到 $k$ 用 $\bar0=0$，其矩阵为
$P^{-1}\sum_{v\in k}\psi(xv+c\bar v\bar y)$，即归一 Fourier、倒数置换、归一 Fourier 与带伸缩的倒数置换的乘积。第 0 个基向量单独固定，所以在单位空间上也酉。以下**不保留**这一维。$M_s$ 是 $\psi(s x)$ 乘法。定义
\[
 Z_j(s,t)=\operatorname{tr}\prod_{i=1}^j
                  M_{s_i} U M_{t_i}U^*,\qquad F_j=|Z_j|^2 .
\]
二者在 $(s,t)$ 同时乘一个非零标量时不变。固定 $j$ 和素域的 $c,\psi$，在扩域上通过迹延伸加性特征。由写出的有限和、[I16 §2](./16_齐次混合迹的短盒与整数权分层.md) SFFK 6.8、6.21、6.40 及 Artin–Schreier 层知，$F_j$ 为有界复杂度整数权混合迹；实际用 $U$ 的完全和公式，只需整数 Tate 扭。

对 $j\ge2$ 有
\[
              P^{-2j}\sum_{s,t}F_j(s,t)=1+O_j(P^{1-j}).       \tag{I77}
\]
展开平方，对 $s,t$ 逐个正交，左边为 $\operatorname{tr}((D D^*)^j)$，其中 $D_{x,y}=|U(x,y)|^2$ 是单位群上的卷积矩阵。其常值特征值为 1，非主乘法特征值为 $O(P^{-1/2})$。确实 $\sum_{z\ne0}K(z)\chi(z)=P^{-1/2}\tau(\chi)^2$。又对非主 $\chi$，
\[
  \sum_{z\ne0}|K(z)|^2\chi(z)
     =P^{-1}\tau(\chi)^2
       \sum_{w\ne0,1}\bar\chi((w-1)(1-w)/w),
\]
这是将展开的两数记为 $v,vw$。最后一和除常相位外是 $J(\chi,\bar\chi^2)$。若 $\chi^2$ 非主，Gauss 和乘积按两变量之和分组给模 $\sqrt P$，否则模为 1。用 $|\tau(\chi)|^2=P$ 即得 (I77)。

## 2　所需的大值条件

以下只取 $j=4,n=8$。尚需证明如下几何命题 **G**。在每个充分大的素域上，固定非平凡加性特征及单位 $c$，存在次数及分支数一致有界、定在素域上的齐次闭集 $E_1,E_2$，余维分别至少 3、5，使所有扩域上
\[
           |F_4(s,t)|\ll 1+P\,1_{E_1}(s,t)+P^2\,1_{E_2}(s,t). \tag{I78}
\]
可以把 $E_2$ 并入 $E_1$。若 (I78) 成立，则 (I77) 在删掉这两个集后平均仍为 $1+O(P^{-2})$。在短盒中，第一类例外相对代价 $O(P^{1-3/2})$，第二类为 $O(P^{2-5/2})$，故这里的余维比按完全平均稀疏得多。

## 3　两个素模同用 I16

取 $r$ 为素数，或为两个不同素数之积，后一种情形每个素数至少 $r^{.49}$。对各 $p\mid r$ 允许不同的 $c_p$ 与非平凡素域加性特征。设 (I78) 成立。以 $X=\sqrt r$，有某个固定 $\epsilon>0$，对 $W$ 如 (I75)，
\[
  X^{-8}\sum_{x\in\mathbb Z^8}
       W(x/X)\prod_{p\mid r} F_{4,p}(x)
                     =\int W+O(r^{-\epsilon}).                 \tag{I79}
\]
素模时由 I16 及 (I78) 直接推出。双素模时，若某一个素模发生 $E_i$，取发生的最大 $i=1,2$，全部因子乘积 $\ll r^i$。该素模上的坏点在整数盒中比例 $\ll r^{-.49(2i+1)}$，按 I15 网格引理及每坐标分成模长的段即可。故代价有固定幂省。删去这两类例外后，按 I16 §5 逐个素模写成常数项与有界个几何单纯非恒定迹。在有界次数真闭集外成立，除负权误差 $O(r^{-.245})$；在额外删去的闭集上各延零项都有界。常数是 $1+O(p^{-1/2})$，这是由完整平均及最高次消失所得。

对含有非恒定迹的每项，I15 的剪切可同时在所有活跃素模上进行。取 $K=\lfloor r^\kappa\rfloor$，删去任一素模的坏 $v$，并取 $w$ 同时避开两套有限条件。短整网格严格小于每个素模，故删去与选取证明不变，坏差仍仅有界个。每个素模从一个指定形式开始，剪切 $n-1$ 次后全部满秩。末端取 $A=\lfloor r^{1/8}\rfloor,\ B=\lfloor r^{1/4}\rfloor$，$a\le A$ 自动为模 $r$ 的单位。若两个素模都活跃，(I71) 中完全矩对固定 $\mathbf b$ 的相关和按 CRT 相乘，非例外至多 $\ll r^{n/2}$，任一素模例外在 $[1,B]^{nR}$ 中比例 $\ll B^{-8n}$，仍得 (I71)。重数等式因 $A X=o(r)$ 不变。若只活跃一个素模 $p$，可直接在模 $p$ 分组。此时 $X\ge p^{1-.03}$，宜用更简单的平移平均代替 $x/a$。取 $a=1$，在模 $p$ 的完整矩仍有
\[
       \sum_{u\bmod p}
             \left|B^{-n}\sum_b g_1(u+b)\right|^R
                    \ll p^{n/2}+p^n B^{-8n}.
\]
每个 $u$ 对应 $O((1+X/p)^n)$ 个 $x$，Hölder 即省固定幂。平移实权仍可移回。因而两种情形都能沿 (I74) 逆推；缩小共同的 $\epsilon$ 得 (I79)。

## 4　差很小的矩阵

在 $\mathcal H=\mathbb C^{(\mathbb Z/r)^\times}$ 上取 $U=\bigotimes_{p\mid r}U_p$。以 $\langle G,H\rangle=\operatorname{tr}(G^*H)$ 为矩阵内积，范数记 $\|\ \|_2$。令 $M_s$ 为 $e_r(sx)$ 乘法，$\mathcal U G=U G U^*$。取充分小的固定 $\eta>0$，
\[
 L=\lfloor r^{1/2-2\eta}\rfloor,\quad
 \mu(s)=L^{-1}(1-|s|/L)_+,\quad
 \mathcal A G=\sum_{s\in\mathbb Z}\mu(s) M_s G M_s^*,
       \qquad \mathcal B=\mathcal U\mathcal A\mathcal U^*.
\]
$\mathcal A$ 在 $(x,y)$ 元上乘 $|L^{-1}\sum_{a=1}^L e_r(a(x-y))|^2$，故 $\mathcal A,\mathcal B$ 都是正半定收缩。CRT 中 $e_r$ 的伸缩可吸收到各局部加性特征或同时伸缩 $s,t$。由于共轭算子的迹是原矩阵迹的模方，有
\[
 \operatorname{Tr}\big((\mathcal A^{1/2}\mathcal B\mathcal A^{1/2})^4\big)
    =\sum_{s,t\in\mathbb Z^4}\prod_{i=1}^4\mu(s_i)\mu(t_i)
                                 \prod_{p\mid r} F_{4,p}(s,t)
    =1+O(r^{-\epsilon/2}).                                     \tag{I80}
\]
末式用 (I79)，$W$ 取八个三角函数之积，Lipschitz 常数 $O(X/L)$，再乘 $(X/L)^8$，只需 $20\eta<\epsilon/2$。单位矩阵已经给出特征值 1。因此
$\mathcal A^{1/2}\mathcal U\mathcal A^{1/2}$ 在无迹子空间上的范数 $\ll r^{-\epsilon/16}$。

当 $G,H$ 仅支撑于 $|x-y|_r\le r^{1/2+\eta}$（最小绝对剩余）时，$\mathcal A$ 在此处的乘子 $\ge1/2$。故可先对两者作用 $\mathcal A^{-1/2}$，范数仅增固定倍，迹不变。得
\[
    \left|\langle G,\mathcal U H\rangle-
         \frac{\overline{\operatorname{tr}G}\operatorname{tr}H}{\varphi(r)}
    \right|\ll r^{-\epsilon/16}\|G\|_2\|H\|_2 .                 \tag{I81}
\]

## 5　比值矩阵

设 $B$ 与 $r$ 互素，$B=r^{1/2+O_1(\zeta)}$，$O_1$ 的隐常数为 1，$\zeta$ 充分小且固定。令 $x,y$ 各在一个长至多 $r^{1+\zeta}$ 的整区间内，并与 $r$ 互素。$\alpha_x,\beta_y$ 模长至多 1，$a_{ij}$ 为模 $B$ 两个剩余类的任意联合权，模长至多 1。在 (I78) 下，存在 $c_0>0$ 使
\[
 \boxed{\quad
 \left|\sum_{x,y}\alpha_x\beta_y a_{x\bmod B,y\bmod B}
                      \prod_{p\mid r} K_p(c_p x/y)\right|
                   \ll r^{7/4-c_0} .
 \quad}                                                        \tag{I82}
\]

证明。按模 $B$ 的类 $i$ 合并到列向量 $f_i$，其第 $u$ 个分量为所有满足 $x\equiv i\bmod B,\ \bar B x\equiv u\bmod r$ 的 $\overline{\alpha_x}$ 之和。对 $y$ 同样定义 $g_j$，用 $\beta_y$。单个分量至多一个原整数，且同列下标限于模 $r$ 的一段相邻区间，长度 $\ll r^{1/2+2\zeta}$。每个下标出现在至多 $O(r^\zeta)$ 列。令 $G=\sum_i f_i f_i^*, H=\sum_j g_j g_j^*$，两矩阵迹 $\ll r^{1+\zeta}$，各行绝对和 $\ll r^{1/2+3\zeta}$，故平方范数 $\|G\|_2^2,\|H\|_2^2\ll r^{3/2+4\zeta}$。取 $3\zeta<\eta$，由 (I81)
\[
       \sum_{i,j}|f_i^* U g_j|^2
          \ll r^{1+2\zeta}+r^{3/2+4\zeta-\epsilon/16}.
\]

为换回 $K_p$，令 $\Pi_p$ 是模 $p$ 单位群上的常数投影，在其他因子上取恒等。所需矩阵除以 $\sqrt r$ 是
\[
             U \prod_{p\mid r}(1-(1-1/p)\Pi_p).
\]
各 $U_p$ 保持常向量。每列的相邻区间内固定模 $r/p$ 的类至多有 $O(1+r^{1/2+2\zeta}p/r)$ 个位置，故
\[
   \sum_i\|\Pi_p f_i\|^2
       \ll (1/p+r^{-1/2+2\zeta})\operatorname{tr}G.
\]
用 $H$ 的算子范数控制任何含 $\Pi_p$ 的项的对应平方和，至多 $\ll r^{1.01+6\zeta}$。最后对 $i,j$ 作 Cauchy，乘回 $B\sqrt r$，先定 $\epsilon,\eta$，再取足够小的 $\zeta$，得 (I82)。这里 $\bar B$ 同乘 $x,y$ 不改比值。特别 $r\asymp Q^2,B\asymp Q,\ Q=N^{1/6}$ 时，所需的 $Q^{7/2}$ 临界被严格越过，前提仍是 (I78)。

