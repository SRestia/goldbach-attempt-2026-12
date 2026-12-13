# 每一个短窗口内的两个合数层

使用任务书的 GRH，沿用 r2_quadratic.md 的 \(U_2,U_3\)。本稿给出这些条件的局部起点。重点是短区间均方只需对素数证明，不需要预设合数层自身的短区间渐近。没有查阅外部资料。

## 1　结果

令 \(N\) 为充分大偶数，\(L=\log N\)，\(1\le J\le L^8\)，\(M_j=N+2j\)，
\[
       b_2=2,\qquad b_3=4\log2-\pi^2/6,\qquad U=U_2+U_3.
\]
对 \(i=2,3\) 分别有
\[
 \begin{array}{ll}
  J/L^2\to\infty &\displaystyle\Longrightarrow\quad
       \frac1J\sum_{1\le j\le J}U_i(M_j)=b_i+o(1),\\[4pt]
  J/L^4\to\infty &\displaystyle\Longrightarrow\quad
       \frac1J\sum_{1\le j\le J}|U_i(M_j)-b_i|^2=o(1).
 \end{array}                                                       \tag{1}
\]
均对任意这样的窗口序列成立。第一式在只取 \(j\) 属于任意一个固定模数的固定余类时仍成立，平均分母改成实际项数。

因此，若有以下未证的局部上界，则 r2_quadratic.md 的条件 (3) 成立。
\[
 U(N)\le\left(\frac76+o(1)\right)\frac1J\sum_{j=1}^J U(M_j)
                   \quad(J=\lceil L^3\rceil).                      \tag{2}
\]
另一种充分条件是
\[
 \liminf_N\frac1J\#\{1\le j\le J:U(M_j)\ge(6/7)U(N)\}>0
                   \quad(J=\lceil L^5\rceil).                      \tag{3}
\]
两种条件都只比较合数层与邻居，不用奇异级数之外的理论均值作阈值。因为 (1)，在已给 GRH 下 (2) 与固定上界其实等价，(3) 也直接要求高值能在窗口内保持，均没有证明弱于存在性。下文仅证明 (1)。

## 2　先处理一般固定形状

固定 \(1/2\le a<b<1,\ c>0\)，令 \(I=[aN,bN]\cap\mathbb Z,\ Y=|I|\)。用 \(V(n)\) 表示一项一般非负权而非二次截断全和。要求在 \(I\) 的 \(4J\) 邻域内满足

* \(0\le V(n)\le C L\)，且 \(P^-(n)>N^c\) 以外为零。
* 存在固定 \(v>0\)，对每个固定 \(d\) 和 \((r,d)=1\)，有
\[
      \mathbb E_{n\in I}V(n)1_{n\equiv r\bmod d}
                           =v/\varphi(d)+o_d(1).
\]

典型例子是 \(n\) 为 \(i\) 个不同素数的乘积、最小因子超过 \(N^c\) 时，取
\(V(n)=(\log n)v_i(\mathbf a)\)，其他地方取零。由 r2_half.md 第 9 节的格上乘法特征展开和径向积分，条件满足，
\[
                    v=\int_{\Delta_i,\ a_l>c}v_i\,d\nu_i.
\]
在本稿用 \(i=2,3\)。也可直接令 \(V=P\)，此时 \(v=1\)。

令 \(D=[-2J,2J]\cap\mathbb Z,\ H=|D|\)，
\[
 A(h,k)=\mathbb E_{x\in I} V(x+h)P(N-x+k),\quad
 A_m=Y^{-1}\sum_{n\in I} V(n)P(m-n).
\]
有
\[
 A(h,k)=A_{N+h+k}+O_C(JL^2/Y),\qquad
 0\le A(h,k),A_{N+h+k}\ll_{a,b,c,C}\mathfrak S(N+h+k).
                                                                    \tag{4}
\]
第二式是因为两条线性式均通过到 \(N^{\min(c,1/4)}\) 的筛。确切地，在 r2_cut.md 第 4 节的平方筛中将筛小素数的界降到 \(N^{\min(c/2,1/(100m))}\)，其中 \(m\) 为线性式个数，平方筛的除数限仍取 \(N^{1/4}\)。调和乘积只多出常数 \(O((1+1/c)^m)\)，对应奇异乘积仍为原来的乘积。若 \(N+h+k\) 为奇数，两项严格为零。对于两条同向的不同平移，上界中相应使用 \(\mathfrak S(|h-k|)\)。因为 \(I\) 离两端有固定正比例距离，所有真素数都足够大。

每个长度 \(\asymp J\) 的平移区间，甚至固定进程上的平移平均
\[
                a(x)=\mathbb E_{h} V(x+h)
\]
都有 \(\mathbb E_x a(x)^2=O_{a,b,c,C,d}(1)\)。对角项为 \(O_d(L/J)\)，非对角用上面的同向上界及 \(\sum_{m\le t}\mathfrak S(m)\ll t\)。该和式由展开奇素数局部修正，利用 \(\sum_{d\ {\rm sf},\ 2\nmid d}\prod_{\ell\mid d}1/(\ell(\ell-2))<\infty\) 即得。这里平移区间若长度是 \(\delta J\)，常数可依赖先固定的 \(\delta>0\)。

## 3　对数平方以上的第一矩

先固定 \(d,r\)，令 \(J_r=\{1\le j\le J:j\equiv r\bmod d\}\)，\(q=2d\)。则
\[
 \mathbb E_{j\in J_r} A_{M_j}
    =v\,\mathfrak S_{[q]}(N+2r)+o_q(1),                           \tag{5}
\]
\[
 \mathfrak S_{[q]}(m)=\frac q{\varphi(q)^2}
       \#\{t\bmod q:(t(m-t),q)=1\}.
\]
这是 \(\mathfrak S(m)\) 只保留整除 \(q\) 的素数局部因子后的乘积。

证明取固定 \(0<\delta<1/4\)，平均 \(0<h\le\delta J,\ h\equiv0\bmod q\) 及 \(j\in J_r\) 上的 \(A(h,2j)\)。由 (4)，相对于原平均仅在进程两个端点改变 \(O_d(\delta J+1)\) 项和 \(o(1)\) 的移位误差。端点代价为 \(O_d(\sqrt\delta)+o_d(1)\)。这里用
\[
                   \sum_{|u|\le5J}\mathfrak S(N+u)^2\ll J          \tag{6}
\]
及柯西。证明 (6) 时可按 r2_cut.md 第 4.2 节先限于 \(\ell\le J\)，其余局部因子的乘积为 \(1+o(1)\)，因为 \(\sum_{\ell\mid M,\ \ell>J}1/\ell\ll L/(J\log J)\)。前段展开局部幂乘积，主项受 \(\prod_\ell(1+O(1/\ell^2))\) 控制，每个同余余项合计 \(O((1+\log J)^{O(1)})\)。同样可换成任一固定正整数次幂。

对新的双重平均，先固定 \(x\)。由 r2_cut.md 式 (3) 的短区间均方和固定模数的特征正交，
\[
 \mathbb E_{j\in J_r}P(N-x+2j)
 =\frac q{\varphi(q)}1_{(N-x+2r,q)=1}+o_{L^2(x)}(1).
\]
右端误差的意思是对 \(x\in I\) 取归一化均方根趋零。主项来自区间长度与 \(J_r\) 项数之比。具体地，按 \(x\bmod q\) 分组后可对每个固定余类使用长度 \(2J\) 的均方，误差平方为 \(O_q(L^2/J+L^4/J^2)+o(1)\)。这里 \(N-x\asymp N\)。真素数幂可按该文第 2 节剥离。乘上 \(\mathbb E_h V(x+h)\) 后，用第 2 节二阶界及柯西，误差仍趋零。由于 \(q\mid h\)，剩余权平均由固定进程首项给出 (5) 的右端。先令 \(N\to\infty\)，再令 \(\delta\downarrow0\)，即得 (5)。

现在令 \(q\) 依次包含所有不超过固定 \(R\) 的素因子，也包含要保留的进程模数的两倍。按 \(j\bmod(q/2)\) 分组，用 (5) 除以相应的 \(\mathfrak S_{[q]}\)，得到 \(A_{M_j}/\mathfrak S_{[q]}(M_j)\) 的均值为 \(v+o_q(1)\)。将 \(\mathfrak S_{[q]}\) 换成完整奇异级数时，逆权在偶数上有界，差的均方根在 \(R\to\infty\) 后趋零。事实上遗漏的逆权乘积中，不整除 \(M_j\) 的局部尾总误差为 \(O(1/R)\)，整除的代价为
\(\ll \sum_{\ell\mid M_j,\ \ell>R}1/\ell\)，其均值
\(\ll1/R+(\log J)/J+L/(J\log J)\)，用 \(\ell\le J\) 与 \(\ell>J\) 分开即可。逆权有界便也给出均方收敛。由 (4)、(6) 配合柯西，
\[
             \mathbb E_{j\in J_r}A_{M_j}/\mathfrak S(M_j)=v+o(1).
                                                                    \tag{7}
\]

## 4　对数四次方以上的局部均方

现取 \(J/L^4\to\infty\)，记 \(B(h,k)=v\mathfrak S(N+h+k)\)。有
\[
 \sup_{|s_h|,|t_k|\le1}
   |\mathbb E_{h,k}s_ht_k(A-B)(h,k)|=o(1).                        \tag{8}
\]
证明时只替换 \(P\) 的移位平均。由 r2_cut.md 第 2、3 节的局部能量估计，对于固定 \(R\)，令 \(M_R(n)=\sum_{l\le R}\mu(l)c_l(n)/\varphi(l)\)，则
\[
 \lim_{R\to\infty}\limsup_N\sup_{|t_k|\le1}
 \left\|\mathbb E_k t_k(P-M_R)(N-x+k)\right\|_{L^2(x)}=0.
\]
该结果适用于任何固定比例且离端点有正比例距离的区间。与第 2 节 \(\mathbb E_h V(x+h)\) 的均方界配合，得到矩形检验中的替换。对每个固定分母 \(l\) 的项，由 \(V\) 的固定进程均值及 \(O(JL/Y)\) 的平移端点误差，可把 \(x+h\) 视为质量 \(v\) 的均匀单位剩余类。因此 \(A\) 的模型为
\(v\sum_{l\le R}\mu(l)^2 c_l(N+h+k)/\varphi(l)^2\)。
它与 \(B\) 的平均绝对差趋零，由 r2_cut.md 的奇异级数截尾估计，得 (8)。

把分母为零的位置规定为零。取足够大的固定 \(C_1\ge1\) 使 \(A\le C_1B\)，令
\(G=(A-B)/(C_1B)\)。有 \(|G|\le1\)，矩形范数 \(\|G\|_\square=o(1)\)，且 \(\mathbb E BG=o(1)\)。后两式由 (8) 和第 3 节逆权截尾得到，截断的有限周期逆权是有限个矩形组合。双移位下 \(h+k\) 的每个点质量至多为 \(1/H\)，故相同的尾界仍然适用。

证明
\[
                         \mathbb E BG^2=o(1) .                    \tag{9}
\]
与 r2_relative.md 的抽样论证不同，这里没有假定 \(a(x)=\mathbb E_h V(x+h)\) 收敛到常数。记 \(b(x)=\mathbb E_k P(N-x+k)\)，则 \(\mathbb E a^2+\mathbb E b^2=O(1)\)。固定整数 \(m\ge2\)，设 \(W=1+G/4\)，固定 \(0<\xi<1\)。只保留 \(a,b\ge\xi\) 的 \(x\)，将 \(x\) 的均匀测度乘上 \(a(x)b(x)\)。各抽 \(m\) 个独立移位，概率分别为 \(V(x+h)/(Ha(x))\)、\(P(N-x+k)/(Hb(x))\)，只保留两组内部各自无重复的事件，记所得有限测度为 \(\nu\)。总质量有一致上界。记 \(F=\prod_{i,j}W(h_i,k_j)^{1/2}\)。对均匀独立移位，逐边使用 \(\|G\|_\square=o(1)\) 得 \(\mathbb E_0 F^2=1+o_m(1)\)，因为每次固定非相邻变量后只剩一个矩形检验。

抽样测度中把 \(a^{1-m}b^{1-m}\) 控制为 \(\xi^{2-2m}\)。按 r2_relative.md 式 (3) 的多线性筛估计，在所有 \(2m\) 个根互异时，所需上界仍为
\(\exp(O_{a,b,c,C}(m\log(2m)))\cdot(\mathbb E_0 F^2)^{1/2}+o_{m}(1)\)。
这里的常数下标 \(a,b\) 指第 2 节的区间端点。适配理由为只需每条线性式通过 \(N^{\min(c/2,1/(64m))}\) 的筛，权至多常数乘 \(L\)，每条损失 \(O_{c,C}(m)\)。对固定 \(m\)，奇异乘积二阶矩的大小为 \(\exp(O(m\log(2m)))\)。同向根差至多 \(4J\)，反向根差 \(N+h_i+k_j\) 始终非零。得到
\[
                  \int F\,d\nu\le \xi^{2-2m}
                         \exp(O_{a,b,c,C}(m\log(2m)))+o_m(1).
\]
对有限测度用 Jensen 得
\(\int\log F\,d\nu\ll m\log(2m/\xi)+o_{m,\xi}(1)\)，总质量趋零也成立，利用 \(-t\log t\le1/e\)。

另一方面，移位重复概率 \(O_C(m^2 L/(\xi H))\)，坏 \(x\) 处损失
\(\mathbb E_{a<\xi\ {\rm or}\ b<\xi}^\ast ab\le\xi\mathbb E(a+b)=O(\xi)\)，星号表示不归一化的限制。于是均匀有
\[
     \tfrac2{m^2}\int\log F\,d\nu=
                   \mathbb E A\log W+O(\xi)+o_{m,\xi}(1).
\]
权 \(ab\) 使逐边的归一化精确消掉。用
\(\log(1+G/4)\ge G/4-G^2/16,\ A\le C_1B,\ \mathbb E BG=o(1)\)
得到左边至少为
\((3C_1/16)\mathbb E BG^2-O(\xi)-o_{m,\xi}(1)\)。
先令 \(N\to\infty\)，再令 \(m\to\infty\)，最后令 \(\xi\downarrow0\)，得 (9)。因每个 \(2j\) 可由至少 \(H/2\) 个 \(h+k\) 给出，且 \(B\) 在偶数上有正下界，(4)、(9) 推出
\[
          \frac1J\sum_{j=1}^J
              |A_{M_j}/\mathfrak S(M_j)-v|^2=o(1).               \tag{10}
\]

## 5　回到两项权

依次取 \(I=[N/2,(1-\eta)N]\) 和第 2 节的两项合数权，先固定足够小的 \(c,\eta>0\)。在 \(M_j\) 的表达式中改成此区间，下端移动 \(O(J)\) 代价一致为 \(o(1)\)。保留的权一旦归一化，(7)、(10) 右边的 \(v\) 均要乘上 \(2Y/M_j=1-2\eta+o(1)\)。上端剩余 \((1-\eta)N<n<M_j\) 的归一化贡献一致至多为 \(O_{i,c}(\eta)+o(1)\)。在 r2_quadratic.md 式 (7) 的证明中直接沿用此区间，径向积分的长度因子从 \(N/2\) 改成 \(\eta N+O(J)\)，其余误差不变。少掉的 \(P^-(n)\le N^c\) 用该文式 (9) 一致控制。先令 \(N\) 大，再令 \(\eta\downarrow0\)，最后令 \(c\downarrow0\)，由固定层绝对可积性得 (1)。

对只在合数处加符号的影子，(1) 中两项仍按真实分解计算。若把其权强加到 \(V\)，第 2 节的非负性及固定进程主项都须重新核对。只删某个中心的配对大端则该中心的 \(U\) 不变，导致 r2_quadratic.md 第 5 节所指出的分解失效。本稿不把 (1) 当作排除所有零配对影子的步骤。
