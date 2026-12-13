# I12　真素数补数在立方根附近的 Jacobi 抵消

2026-12-13，作者稿。用 [I9](./09_长Jacobi符号逼近平方根.md) 和 [I11](./11_三因子临界区与整值提升.md)。这里不需要 GRH。可把 [I10](./10_真素数补数的长二次符号逐模下界.md) 在一段范围的下界加强为符号等分。此段的上端只比立方根多一个随 $N$ 增长的次幂因子，未到 I10 的固定 $2/5$ 范围。

## 1　结论

固定 $0<\lambda<1$，$N$ 为充分大的偶数。写
\[
            L=\log N,\qquad l=\log L,\qquad \epsilon=10^{-12}/l.
\]
令 $p$ 为不整除 $N$ 的素数，$N^\epsilon\le p\le N^{1/3+\epsilon}$，$J$ 为 $[\lambda N,N]$ 内任意实区间。任意整数 $b$ 均有
\[
 \boxed{\quad
 \sum_{\substack{n\in J\\n\equiv N\bmod p}}
   \Lambda(n)\chi_p\!\left(\frac{N-n}p+b\right)
      \ll_\lambda \frac Np \exp\left(-\frac{10^{-31}L}{l^2}\right).
 \quad}                                                         \tag{I51}
\]
$\Lambda$ 是 von Mangoldt 函数，$\chi_p$ 是勒让德符号。$n$ 为高次素数幂的项只费 $O(\sqrt N L^2)$，故也可只取真素数。按部分和去对数还可得无权真素数式。若在 Dirichlet GRH 下取 $J$ 的长度为 $N$ 的固定正比例，则由 [paths 04 (24)](../paths/04_真实端点的零相位反例.md) 上述进程内的真素数上，$((N-n)/p+b\mid p)$ 的两种非零符号各占 $1/2+o(1)$。零符号只占一个模 $p^2$ 的类，按整数绝对数可略。

## 2　两项准备

**I9 的变参数版本。** 若 $M,T\le N,\ MT\asymp_\lambda N,\ \min(M,T)\ge p N^{\epsilon/2}$，则对 $|\alpha_m|,|\beta_h|\le1$ 有
\[
  \sum_{\substack{m\sim M,\ h\sim T\\
                 mh\in J,\ mh\equiv N\bmod p}}
        \alpha_m\beta_h\chi_p\!\left(\frac{N-mh}p+b\right)
        \ll_\lambda \frac Np N^{-\epsilon^2/10000}.              \tag{I52}
\]
这里要核对 I9 中随矩阶变化的常数，不能只在固定参数估计中作替换。取 $d=a=p,\ \delta=\epsilon/2,\ r=\lceil100/\delta\rceil$。I9 §4 的 $W_0=\lfloor N^{\delta/4}\rfloor,\ H=\lfloor N^{\delta/32}\rfloor$ 仍满足 $H^6/W_0=o(1),\ 2W_0^2<p,\ H^{r-1}>N$。偶次游走的总数至多 $(2r)^{2r}H^{r+1}$，按 $2r$ 个顶点位置上的等价关系计数即可。其他项的完整和由 (I39) 和删偶次线的代价可取绝对常数乘 $(2r+3)^4p$。这里仅有一个模素数，无须承担复合模数的连乘。把 $q$ 换成 $q+b$ 只将 I9 §5 的 $x$ 换成 $-(q+b)\bar m$，固定 $m$ 后的步长仍为 1。于是同一非负矩按 $U H^{2r}$ 归一，至多
\[
       O\left(((2r)^{2r}+(2r+3)^4)N^{-\delta}\right),
                         \qquad U=MT/p .
\]
取 $2r$ 次根及恢复区间 $J$ 的 Fourier 代价合计 $O(rL)$ 乘 $N^{-\delta/(2r)}$，有 $\delta/(2r)\ge\epsilon^2/808$，故得 (I52)。

**约数矩。** 对固定正整数 $K$，
\[
             \sum_{\substack{n\le N\\n\equiv N\bmod p}}
                 \tau_2(n)^K\ll_K \frac Np L^{O_K(1)}.         \tag{I53}
\]
将每个 $n$ 的素因子按重数列出，大于 $N^{1/10}$ 的至多十个。其余依次相乘，在即将超过 $N^{1/10}$ 时改开下一组。相邻两组积大于 $N^{1/10}$，故至多二十一组。由 $\tau_2(uv)\le\tau_2(u)\tau_2(v)$，取其中约数数目最大的组，可得
\[
          \tau_2(n)^K\le 2^{10K}
                \sum_{\substack{s\mid n\\s\le N^{1/10}}}\tau_2(s)^{21K}.
\]
没有小素因子时用 $s=1$。每个有贡献的 $s$ 与 $p$ 互素，故 $\#\{n\le N:n\equiv N\bmod p,\ s\mid n\}\le 2N/(ps)$。最后用 $\tau_2(s)^{21K}\le\tau_{2^{21K}}(s)$ 和调和和即可，逐素数幂证明见 [paths 07C §2](../paths/07C_带标记命题A.md)。

## 3　分解和两个长块

置 $Z=\mu\,1_{n\le N^{1/10}}$，$\delta_1$ 是狄利克雷卷积单位，$\mathbf1$ 为常数 1。因 $\delta_1-Z*\mathbf1$ 在 $n\le N^{1/10}$ 恒为零，其十次卷积在 $n\le N$ 恒为零。与 $\Lambda$ 卷积并展开，再用 $\mathbf1*\Lambda=\log$，给出
\[
   \Lambda=\sum_{j=1}^{10}(-1)^{j-1}\binom{10}j
                  Z^{*j}*\mathbf1^{*(j-1)}*(\log)
                                   \qquad(n\le N).
\]
把各因子分倍区间，共 $O(L^{20})$ 个盒。记下端为 $N^{x_1},\ldots,N^{x_k}$，按 $x_i$ 从大到小排序，$t=\sum x_i$。有效盒满足 $1-O_\lambda(1/L)\le t\le1$。取
\[
        s=\begin{cases}
                1/3-\epsilon/2,&p\le N^{1/3-\epsilon},\\
                1/3+2\epsilon,&p>N^{1/3-\epsilon}.
           \end{cases}
\]

若某一子集之和在 $[s,t-s]$，将这一组乘成 $m$，另一组乘成 $h$。各自在固定个以 $N^{\sum x_i}$ 为起点的倍区间内，其下端至少 $N^s\ge p N^{\epsilon/2}$。两组的系数分别只依赖 $m,h$，绝对值 $\le L\tau_{20}(\cdot)\le L\tau_2(\cdot)^{19}$，末个不等式由有序二十因子分配中前十九个都是约数即可得到。将系数超过 $K_0=N^{\epsilon^2/100000}$ 的整项删去。若有项被删，则 $L\tau_2(n)^{19}\ge K_0$，每个 $n$ 所有因子分解及权的绝对和也至多 $L\tau_2(n)^{19}$。故 (I53) 给删项总费用 $\ll(N/p)L^{O(1)}K_0^{-1}$。保留项用 (I52) 乘 $K_0^2$ 即够。这里 $L^{O(1)}$ 的次数可能很大，但均为固定数。

若没有上述子集，而 $x_1>t-s$，则首因子是游离整数，因为 $Z$ 的上端只有 $N^{1/10}$。其余乘积 $u\ll N^s$，不与 $p$ 互素时无项。固定它们，首因子在模 $p$ 的单类中走，商 $(N-n)/p+b$ 在模 $p$ 上的步长为 $-u$。由 [I10 §2](./10_真素数补数的长二次符号逐模下界.md) 的几何和证明及分部求和，每组至多 $O(\sqrt p L^2)$，包括可能的对数权。总计 $O(N^s\sqrt p L^{O(1)})$，相对于 $N/p$ 有固定幂节省。

## 4　三游离整数

若两类都没有，则 $x_1<s$，且 $x_3>t-2s$。确实，至少三个因子才有 $x_1<s$。若 $x_3\le t-2s$，从第一因子开始，略去第二个，再依次累加各 $x_i$ 到首次不小于 $s$。因 $t-x_2>s$ 一定可停；每步增量至多 $t-2s$，故首次停下的和仍不超过 $t-s$，矛盾。当 $s=1/3-\epsilon/2$ 时 $t-2s>s$，这种情形根本不出现。余下只有
\[
             N^{1/3-\epsilon}<p\le N^{1/3+\epsilon},
                  \qquad t-2s<x_3\le x_2\le x_1<s=1/3+2\epsilon .
\]
三个长因子都是游离整数，其余积 $u\ll_\lambda N^{6s-2}=N^{12\epsilon}$。把可能带对数的长因子定为第三个，其他两个都无权。若对数在短因子上，照样可任指定第三个。

为处理乘积区间 $J$，在原倍区间中将三个长因子各按公比 $1+\Delta,\ \Delta=N^{-\epsilon}$ 再分区间。固定 $u$ 后只保留全部乘积落入 $J$ 的盒。部分相交的盒只在 $J$ 两端宽度 $O(N\Delta)$ 内产生贡献，所有 $u$ 合起来的逐整数绝对值仍为 $L\tau_2(n)^{19}$ 以内。这些 $n\equiv N\bmod p$ 至多 $O(N\Delta/p+1)$ 个，故由 Cauchy 和 (I53)，删去部分相交盒至多损 $O((N/p)\sqrt\Delta L^{O(1)})$。

固定一个保留盒及全部短因子，记三个长因子为 $X',Y',Z'$。取 $N'$ 使 $uN'\equiv N+pb\bmod p^2$，则原同余与符号分别为
\[
      X'Y'Z'\equiv N'\bmod p,\qquad
             \chi_p(u)\chi_p((N'-X'Y'Z')/p).
\]
每个长因子的区间按模 $p$ 的整段拆开，有至多 $O(N^{3\epsilon})$ 段，因上端至多 $2N^s$。模 $p$ 零类无项。各段的平移号不超过 $2N^{3\epsilon}<p^{1/100}$，符合 I11 的平移范围。第三因子的对数可除以 $L$ 并入 $\gamma$。按 (I47)，短分解数、三个再分区间数和三个整段数合计后，整个原盒至多
\[
      \ll_\lambda L^{O(1)}
          N^{12\epsilon+3\epsilon+9\epsilon}
                  p^2\exp\left(-\frac{10^{-8}\log p}{\log\log p}\right).
\]
相对于 $N/p$ 再多至多 $N^{3\epsilon}$。而 $\log p/\log\log p\ge0.3 L/l$，故该项远小于 (I51)。§3 的最慢衰减为固定对数幂乘 $N^{-\epsilon^2/100000}$，仍可吸收所有固定对数幂后达到 (I51)。证明完毕。

**未到达的结论。** 这里控制一个真素数的同余补商的平移勒让德符号。即使对每个 $b$ 一致，也没有给补商再施加素数条件；结论不含真素数对正性。

