# I8　两块真因子与游离商上的长 Jacobi 符号

2026-12-13，作者稿。延续 [I5](./05_内部分裂符号的联合均匀.md) 的 (I20)。将另一侧从一个真素数改为两个带任意系数的因子，商放开。符号的分母允许用到模数 $d$ 本身，大小可接近 $N^{2/5}$。证明不用 GRH。**没有估计两侧同时限制为真素数乘积的和。**

## 1　结论

固定 $0<\delta<1/10$。$N$ 是充分大的偶数，$m\sim M,\ \ell\sim T$ 指左闭右开的倍区间，$M,T\le N$。整数 $d$ 与 $N$ 互素，$a\mid d$ 平方自由。设
\[
    a\ge N^\delta,\qquad \min(M,T)\ge dN^\delta,\qquad
                 MT\ge d^2\sqrt a\,N^\delta.                     \tag{I33}
\]
记 $\chi_a(q)=(q/a)$ 为 Jacobi 符号，非单位处取零。任取 $|\alpha_m|,|\beta_\ell|\le1$ 和实区间 $I$，则
\[
 \boxed{\quad
  \left|\sum_{\substack{m\sim M,\ \ell\sim T\\m\ell+dq=N,\ q\in I\cap\mathbb Z}}
           \alpha_m\beta_\ell\chi_a(q)\right|
       \ll_\delta \frac{MT}d N^{-\delta/40}.
 \quad}                                                         \tag{I34}
\]
允许 $I,\alpha,\beta$ 都依赖 $a,d$。若 $M,T\asymp N^{1/2}$，可取 $a=d$，$N^\delta\le d\le N^{2/5-\delta}$ 为任意平方自由数且 $(d,N)=1$。若 $a$ 是全分裂数，$\chi_a(q)$ 可读成 $\prod_{r\mid a}(q(a/r)/r)$，正是 (I20) 的内部乘积。即使 $a$ 含惯性素数，也只差一个由 $a$ 决定的固定符号。

## 2　完整和

唯一外部输入为 L. Mérai、I. E. Shparlinski、A. Winterhof，[Character sums over sparse elements of finite fields](https://doi.org/10.1112/blms.13008)，Bull. London Math. Soc. 56 (2024), 1488–1510，核对了[作者文稿 §3.1 引理 3.1](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1112/blms.13008#page=8)。只用其第一种条件。在有限域 $\mathbb F_p$ 上，设 $\chi$ 是非主的 $r$ 阶乘法特征，$g_1$ 在代数闭包有理函数域内不是 $r$ 次幂，$\psi$ 是任意加法特征。本稿只取 $g_1,g_2$ 为次数 $D_1,D_2$ 的多项式，则
\[
          \left|\sum_{x\in\mathbb F_p}\chi(g_1(x))\psi(g_2(x))\right|
                          \le 2(D_1+D_2)\sqrt p.
\]
这里 $r=2,\ D_1=4,\ g_2(x)=x$，常数为 10。加法特征可以平凡。

以下以 $e_b(t)=\exp(2\pi i t/b)$ 记加法相位。对非零整数 $h,k$，若 $m\ell\equiv N\bmod d$，令 $q=(N-m\ell)/d$，写
\[
    B_{h,k}(m,\ell)=
    \chi_a\big(q(q-h\ell)(q-km)(q-h\ell-km)\big).
\]
其他点置零。该函数两坐标的周期均为 $da$。有
\[
 \left|\sum_{m,\ell\bmod da} B_{h,k}(m,\ell)e_{da}(um+v\ell)\right|
 \le 20^{\omega(a)}\,d\sqrt a\,(u,v,a)\,(hk,a)^{1/2}.            \tag{I35}
\]

**证明。** 按中国剩余定理分解。对 $p^j\Vert d,\ p\nmid a$，只取 $m\ell\equiv N\bmod p^j$ 的单位对，绝对和不超过 $p^j$。对 $p^j\Vert d,\ p\mid a$，局部模数为 $p^{j+1}$。写 $d_0=d/p^j$，固定模 $p^j$ 的一对解 $m_0,\ell_0$，用 $m=m_0+p^j i,\ell=\ell_0+p^j s$ 提升。模 $p$ 有
\[
           q\equiv d_0^{-1}\big((N-m_0\ell_0)/p^j-\ell_0 i-m_0 s\big).
\]
这个公式说明各个局部符号确实独立分开。加法相位在提升部分给 $e_p(c(ui+vs))$，$c$ 是单位。在 $q$ 固定的一条直线上求和，除非
\[
                 u m_0\equiv v\ell_0\bmod p
\]
否则为零。若 $p$ 不同时整除 $u,v$，当中有一个被整除时无解，均不被整除时由 $u m_0^2\equiv vN$ 至多两种 $m_0\bmod p$。故保留的模 $p^j$ 解数至多 $2p^{j-1}(u,v,p)$。

每个保留解在提升上给 $p$ 倍一个关于 $q\bmod p$ 的和，另有单位相位。乘法特征的四根是 $0,H,K,H+K$，其中 $H=h\ell_0,\ K=km_0\bmod p$。若 $p\nmid hk$，$H,K$ 都非零。除 $H=\pm K$ 外四根互异，等号情形仍有两个单根，因为 $p$ 为奇数。故都不是平方，且剩余相位为 $q$ 的加法特征。上引界给局部总量 $\le20 p^{j+1/2}(u,v,p)$。若 $p\mid hk$，直接用 $p$ 代替 $10\sqrt p$。连乘即为 (I35)，这里没有要求 $d$ 平方自由。

对任一边长 $\ll M,T$ 的轴平行整数矩形 $\mathcal B$，由 (I35) 得
\[
 \left|\sum_{(m,\ell)\in\mathcal B} B_{h,k}(m,\ell)\right|
 \ll_\epsilon N^\epsilon(hk,a)^{1/2}
     \left(\frac{MT}{d\sqrt a}
                 +\frac{M+T}{\sqrt a}+d\sqrt a\right).           \tag{I36}
\]
为核实所有非本原频率，令 $w=da$，$\widehat J(u)=\sum_{m\in J}e_w(-um)$。对于 $r\mid a$，几何级数给
$\sum_{u\bmod w,\ r\mid u}|\widehat J(u)|\ll |J|+(w/r)\log(2w)$。用 $(u,v,a)\le\sum_{r\mid a,\ r\mid u,\ r\mid v}r$，再将 (I35) 乘两区间的变换并除以 $w^2$，需要的和由
\[
             \sum_{r\mid a} r(M+w/r)(T+w/r)
                    \le\tau(a)(aMT+w(M+T)+w^2)
\]
控制，额外的对数与 $20^{\omega(a)}\tau(a)$ 并入 $N^\epsilon$。最后一点由逐个素数在充分大时 $40\le p^{\epsilon/2}$ 可得。

## 3　短平移形成的矩阵

先不限制 $q$。$\alpha,\beta$ 在原区间外补零。令 $J=\lfloor N^{\delta/8}\rfloor$。对 $0\le i,j<J$，将 $m,\ell$ 分别平移 $i d,jd$，仍有原同余，新的商模 $a$ 为 $q-i\ell-jm$。于是原和准确等于
\[
       J^{-2}\sum_{(m,\ell)\in\mathcal R}
           \sum_{0\le i,j<J}
              \alpha_{m+id}\beta_{\ell+jd}\,K_{ij},\qquad
                  K_{ij}=\chi_a(q-i\ell-jm),
\]
其中 $\mathcal R$ 在 $[M-Jd,2M)\times[T-Jd,2T)$ 内取所有满足 $m\ell\equiv N\bmod d$ 的点。由 (I33)，$\#\mathcal R\ll MT/d=:U$。每个点的内和模长至多 $J \operatorname{tr}((K K^*)^2)^{1/4}$。Hölder 后原和至多
\[
       \ll J^{-1} U^{3/4}
                   \left(\sum_{\mathcal R}\operatorname{tr}((K K^*)^2)\right)^{1/4}.
\]
将迹展开为 $(i,i',j,j')$。$i=i'$ 或 $j=j'$ 的总量 $\ll J^3 U$。其余令 $h=i'-i,\ k=j'-j$，把基点平移到 $(m+id,\ell+jd)$，因 $a\mid d$，恰得 (I36) 左侧的和，矩形只依赖这次平移。由 (I33)，(I36) 括号的三项合计 $\ll U N^{-\delta/2}$，且 $(hk,a)^{1/2}\le J$。取 $\epsilon=\delta/8$，每组非对角的贡献皆 $\ll_\delta U N^{-\delta/4}$。因此不限制 $q$ 时原和 $\ll_\delta U N^{-\delta/32}$。

原区间内有 $1\le m\ell\le4N^2$。限制 $q\in I$ 相当于要求 $m\ell$ 落在一整数区间，空集时直接结束。将端点放在相邻的外侧半整数，在 $\log(m\ell)$ 上作区间 Fourier 反演，频率截到 $N^{10}$，绝对质量 $\ll\log N$。每个整数乘积至对数端点距离 $\gg N^{-2}$，对尾积分一次分部积分给逐点 $O(N^{-8})$ 误差。每个虚幂仅将 $\alpha_m,\beta_\ell$ 分别乘单位相位。吸收对数即得 (I34)。

## 4　真因子应用与缺口

(I34) 可直接取 $m,\ell$ 为真素数，或各为固定若干个大素数的乘积。固定区间的有序计数由固定阶乘控制。若要再给 $q$ 一枚短整除标记 $u\mid q$，其中 $(u,aN)=1$，可将 $d$ 换成 $du$，扭曲多出 $\chi_a(u)$，只须为 (I33) 的间隔预留这部分。对于 $a=d$ 且 $d$ 为全分裂数，所取的是 $(q/d)$ 整个符号，不要求 $q$ 有中小素因子。于是可处理一批依赖长模数真实剩余类的标签。

矩阵平移时商也变为 $q-i\ell-jm-ijd$。若 $q$ 再被要求是素数，矩阵含这一平移后的素数指标，(I36) 并未估计它。另一侧若只有一个真素数，也没有 (I33) 所需的两个长因子。这两点均未解决。
