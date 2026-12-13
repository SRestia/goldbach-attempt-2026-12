# 在每个中心固定小因子之后的二因子下界

本文件给出独立推导，采用任务书允许的 Dirichlet GRH。这里只把“素数加至多两个素因子的数”用作进一步逐点下界的一步。以下所有渐近式都对指定的 $N,r$ 一致。

## 1. 命题

$N$ 为充分大的偶数，$L=\log N$，$1\le r\le N^{1/10000}$ 且 $(r,N)=1$。置
$$\alpha=1/10,\quad \beta=61/200,\quad \sigma=999/2000,\quad
 Z=N^\alpha,\quad Y=N^\beta,\quad D=N^{\sigma/2}.$$
令 $A_r$ 为
$$A_r=\frac{\operatorname{li}_2(N)}r
\prod_{\ell< Z,\ \ell\nmid Nr}\left(1-\frac1{\ell-1}\right),\qquad
\operatorname{li}_2(N)=\int_2^N\frac{du}{\log u},$$
$\ell$ 为素数。对每个这样的 $N,r$，
$$\boxed{\#\left\{p\text{ 为素数},\ p\nmid N,\ N-p=rm,\quad
m\ge N^{0.9},\quad \ell\mid m\Rightarrow\ell\ge Z,\quad
1\le\Omega(m)\le2\right\}>0.003 A_r.}\tag{1}$$
此外，不限 $\Omega(m)$ 的相同筛余个数至多 $1.12 A_r$。$A_r\gg N/(rL^2)$。这里 $r$ 可以随 $N$ 改变。$r=1$ 时仍有半素数，(1) 本身不推出二元哥德巴赫。

## 2. 两次一维筛

用 jlgb_shape.md 第 3、4 节的上界筛和按最小坏素因子相减的方法。总体取 $p<N,\ p\nmid N,\ r\mid N-p$。记 $S_r(Z)$ 为其中 $m=(N-p)/r$ 没有小于 $Z$ 的素因子的个数，暂时允许 1。局部密度在 $\ell\mid N$ 为 0，在 $\ell\mid r$ 为 $1/\ell$，其余为 $1/(\ell-1)$。所以 $\operatorname{li}_2(N)/\varphi(r)$ 乘这些筛余比例正好是 $A_r$。在上界筛中的 $F_1(v)$ 是该文件由独立素数积概率构造的连续分布函数。记 $c_*\in(0.5614,0.5615)$ 为其在 1 处的值。$F_1(v)=c_*v$ 于 $[0,1]$，$F_1(v)=c_*(2v-1-v\log v)$ 于 $[1,2]$。

取 $s=\sigma/\alpha=4.995$。按上述方法，
$$S_r(Z)/A_r\ge 1-\frac2s\int_{(s-1)/2}^\infty
(1/F_1(v)-1)\,dv-o(1)>0.979.\tag{2}$$
每个小素数 $j$ 的上界筛截断是 $(N^\sigma/j)^{1/2}$，余项合计 $O(N^{\sigma+1/2}L^4(1+\log L))=o(A_r)$。允许整除 $r$ 的素数参与局部密度改变，和原证明中处理整除 $N$ 的素数一样，属于极限分布的允许例外。上界用 $D$，因为 $F_1(s/2)\ge F_1(2)>0.9$，有 $S_r(Z)<1.12 A_r$。

对 $Z\le\ell<Y,\ \ell\nmid N$，$S_{r\ell}(Z)$ 的主比例为 $A_r/(\ell-1)$，因为 $\ell$ 还不在已筛范围。以 $(N^\sigma/\ell)^{1/2}$ 为截断用同一个上界筛，可得
$$\frac1{A_r}\sum_{\ell}S_{r\ell}(Z)\le
 U+o(1),\qquad U=\int_{\alpha}^{\beta}\frac{da}{a F_1((\sigma-a)/(2\alpha))}<1.437.\tag{3}$$
这里 $\ell\mid N$ 的项本来就是零。余项仍与上段同阶，常数主项用素数倒数和求极限。下文也可以直接把 (3) 的右端取为 $1.437$。

## 3. 只剩两种三素数乘积

先从 $S_r(Z)$ 扣除 (3) 左侧未归一的和的一半。对每个 $m$，所余的权等于 $1-\tfrac12\#\{\ell\mid m:\ Z\le\ell<Y\}$。$m$ 有平方因子的点至多
$$\sum_{j\ge Z}N/(rj^2)\ll N/(rZ)=o(A_r),$$
故可舍去。$m<N^{0.9}$ 也只影响 $o(A_r)$。

对无平方因子、$\Omega(m)\ge3$ 的剩余项，如果有两个及以上的因子小于 $Y$ 则权非正。若恰有一个因子小于 $Y$，其余至少为 $Y$，由于 $\alpha+3\beta>1$，总计只能有三个素因子。若全部至少为 $Y$，因 $4\beta>1$ 也只能有三个。因此只须上界下列两类，分别乘 $1/2,1$ 从前面所得下界中扣掉。
* 第一类为 $m=q_1q_2q_3,\ Z\le q_1<Y,\ Y\le q_2<q_3$。
* 第二类为 $m=q_1q_2q_3,\ Y\le q_1<q_2<q_3$。

记符合 $p=N-rm$ 为素数且 $p\nmid N$ 的个数为 $T_1,T_0$。下证
$$\frac{T_1/2+T_0}{A_r}\le\frac{\alpha (I_1+2I_0)}{\sigma c_*}+o(1)<0.2572,\tag{4}$$
其中
$$I_1=\int_\alpha^\beta\frac{\log((1-\beta-a)/\beta)}{a(1-a)}\,da,\qquad
 I_0=\int_\beta^{1/3}\frac{\log((1-2a)/a)}{a(1-a)}\,da.$$

## 4. 在三因子序列上筛 $N-rm$

在各给定区间内独立枚举有序的三个素数，要求乘积 $m\le X=(N-2)/r$。第一类用权 $1/2$，第二类用权 $1/6$，上界中允许重复。这些权只用于消除次序，第一类在扣除时另有一次 $1/2$。记各自未筛前总量为 $B_i$，有
$$B_i\le (I_i+o(1))\,N/(rL),\qquad i=1,0.\tag{5}$$
说明积分。先按大小排序，重复至多 $O((N/(rZ)) L^2)$。对最小两个因子 $q_1,q_2$，用素数计数上界数 $q_3\le X/(q_1q_2)$，其上限至少为 $Y$。写 $a=\log q_1/L,\ b=\log q_2/L,\ v=\log X/L$。素数定理和倒数和给主积分 $X/L$ 乘
$$\int\frac{da}a\int_{b_0}^{(v-a)/2}\frac{db}{b(v-a-b)}
=\int\frac{\log((v-a-b_0)/b_0)}{a(v-a)}\,da,$$
空区间视作零。第一类 $b_0=\beta,\ a\in[\alpha,\beta]$，第二类 $b_0=a,\ a\in[\beta,v/3]$。在非空区间，该表达式的被积函数随 $v$ 递增，因为 $1\le(v-a-b_0)/b_0\le(1-\alpha-\beta)/\beta<2$。用 $v\le1$ 即得 (5)。积分界面依赖 $v$ 的一致性可由紧区间上小矩形上下逼近得到。

对 $d\le D^2,\ (d,Nr)=1$，要求 $d\mid N-rm$，即 $m\equiv N/r\bmod d$。其三素数总质量为
$$\frac{B_i}{\varphi(d)}
+O\left(N^{1/2}L^{20}+\frac{N L^3}{Z\varphi(d)}\right).\tag{6}$$
证明如下。主特征须扣除有因子整除 $d$ 的三元组。这样的每个素因子至少为 $Z$，按另外两个数的倍数和，损失至多 $O(NL^3/Z)$，再除以 $\varphi(d)$。

对非主特征 $\chi\bmod d$ 和 $|t|\le N^5$，从 jlgb_theorem.md 第 2 节及 jlgb_critical.md 第 2 节的移线法得到
$$\sum_{p\le w}\chi(p)p^{-it}\ll\sqrt w L^4,\qquad 4\le w\le N.$$
具体地，在 Perron 公式中用 $-L'(s+it,\chi)/L(s+it,\chi)$，高度 $N^3$，移动实部到 $1/2+1/L$。所有虚部的对数均为 $O(L)$，非主特征无留数，截断绝对误差与 $t=0$ 相同，扣除高次幂再作分部求和。再作一次分部求和即有任意上述区间上的 $\sum\chi(q)q^{-1/2-it}\ll L^5$。

对三个有限和的乘积在 $\Re s=1/2$ 用高度 $N^5$ 的 Perron 公式截取 $q_1q_2q_3\le X$，每个素数上限先截至 $N$。使用半整数端点 $\lfloor X\rfloor+1/2$。误差用 $\min(1,1/(N^5|\log((\lfloor X\rfloor+1/2)/m)|))\ll N^{-4}$，即使把每个有限和的绝对值和估成 $O(\sqrt N)$ 也可忽略。积分主界为 $O(\sqrt N L^{16})$。特征正交以后误差不增加，得到 (6)。

对 $\ell<D,\ell\nmid Nr$，在这个序列上筛去 $\ell\mid N-rm$，局部密度为 $1/(\ell-1)$。取截断 $D$。公式 (6) 的总误差按上界筛系数求绝对值至多
$$O\left(D^2 N^{1/2}L^{20}+\frac{NL^3}{Z}
\sum_{d\le D^2}\frac{3^{\omega(d)}\mu_{\rm Mob}^2(d)}{\varphi(d)}\right)=o(A_r).$$
此处 $[d_1,d_2]=d$ 的平方自由对至多 $3^{\omega(d)}$ 个，乘积上界给调和和 $O(L^3)$。$p<D$ 的例外按每个 $p$ 唯一确定 $m$ 并至多有 6 个次序，另加 $O(D)$。$F_1(1)=c_*$，所以
$$T_i\le \frac{B_i}{c_*+o(1)}
 \prod_{\ell<D,\ \ell\nmid Nr}(1-1/(\ell-1))+o(A_r).$$
上述乘积与 $A_r$ 中乘积之比为 $(2\alpha/\sigma)+o(1)$，由 $Z<\ell<D$ 上的素数倒数和得到。代入 (5) 即为 (4)。

## 5. 严格常数与结论

jlgb_switch_constants.py 调用 jlgb_shape_constants.py 的有理数对数界。对 (2) 的尾积分仍用均值 1 和 $F_1(2)$，$[(s-1)/2,2]$ 只用左端点。对 (3) 的 2,000 个小区间，分别用 $a$ 的左端点及 $(\sigma-a)/(2\alpha)$ 的下端点给分母下界。对 (4) 两个被积函数都用左端点取上界。验证的下界或上界（小数仅显示近似值）为
$$0.9793566384,\quad 1.4362722891,\quad I_1\le 0.688148,\quad I_0\le0.016352,\quad
\text{扣减比例}\le0.257062.$$
保守取 $0.979-1.437/2-0.2572=0.0033$，可吸收所有 $o(1)$ 后仍超过 $0.003$，即 (1)。这里的结果是带指定小系数的二因子下界，它没有断言去掉二因子项后仍有主项。
