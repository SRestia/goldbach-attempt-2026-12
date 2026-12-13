# 16D　移动相位在各水平的 Hecke 四矩

2026-12-12 UTC，作者稿。用 [16A](./16A_用Poincare级数交换谱水平.md)、[16B](./16B_换水平后尖形式的短分母相位.md)、[16B2](./16B2_保留互素分母的加法扭转.md)、[16C](./16C_换水平后连续谱的短分母相位.md) 处理 [signed 32](../signed/32_移动进程的Hecke四矩.md) 中移动权的四次矩。无需 GRH。

## 1　结论

设 \(K,V\ge N^\sigma,\ K^2\le V N^{-\sigma}\)，\(\sigma>0\) 固定。取 \(\epsilon>0\) 充分小。\(B=s s'\)，其中 \(s,s'\asymp V\) 是不同的素数。设 \(A\) 在一族整数 \(\mathcal A\) 中变化，各 \(A=v v'\)，其中 \(v,v'\asymp V\) 是不同的素数且 \((A,B)=1\)。取正整数 \(d,d_0\le N^\epsilon\)，\(m\) 为正整数且 \((m,dAB)=1\) 对每个 \(A\in\mathcal A\) 成立。所有尺度及其倒数至多为 \(N\) 的固定幂。

置 \(p=d A,\ q=pB\)。取与 \(A\) 无关的同一个序列 \(\beta_j\)，如 16B (W6)，具体为
\[
 \beta_j=G(j/J)\sum_{\substack{1\le|\ell|\le C_1 K\\(\ell,B)=1}}
              \gamma_\ell e_B(-j d_0\bar\ell),
     \qquad 1\le J\le N^\epsilon B K,\quad |\gamma_\ell|\le1 .
\]
\(\mathbb E_{q,T}\) 只对水平 \(q\) 的 Maass 尖谱取 [15A §2 (V2)](./15A_双尖点估计中的Hecke四次矩.md) 所用的正权和，谱参数模 \(\le T,\ T\ge1\)。取平凡特征的正交 Hecke 基，\(\rho_{f,\mathfrak a}\) 为 Fourier 系数，尖点 \(\mathfrak a=\infty\) 或 \(1/B\)，后者用 Pascadi (3.9) 的尺度矩阵。设
\[
   \theta=7/64,\qquad
   \Delta=1+K V^{-1/4},\qquad
   \mathcal Y= \sqrt B K \left(\frac J{B K}\right)^{1/4}.
\]
则
\[
\boxed{\quad
 \left(\frac1B\sum_{A\in\mathcal A}\mathbb E_{q,T}
     \left|\lambda_f(m)
             \sum_{j>0}\beta_j\rho_{f,\mathfrak a}(\pm j)\right|^2
                \right)^{1/2}
  \ll_\diamond
       m^{\theta/2}\left(1+\frac{\sqrt m}{B^2}\right)^{1/4}
                                   \mathcal Y\,\Delta .
\quad}                                                         \tag{W17}
\]
其中 \(\ll_\diamond\) 省略 \(T^{O(1)}N^{O(\epsilon)+o(1)}\)，常数与 \(\epsilon\) 无关的固定阶导数界按 (W6) 取。除数级重数允许计入 \(N^{o(1)}\)。分母 \(B\asymp V^2\) 是 \(A\) 的长度尺度，未除以标记实际个数。若 \(K^4\le V\)，则 \(\Delta\le2\)。直接用 (V2) 估计四次矩时，对 \(J\asymp B K\) 会有 \(K^{1/2}\) 的代价。

## 2　尖点与固定指数

先化至正频及无穷尖点。设 \(p x+B y=1\)，\(x,y\) 取 Pascadi (3.9) 规定的代表。尖点 \(1/B\) 的尺度矩阵为
\[
       W=p^{-1/2}\begin{pmatrix}p&-y\\ p B&p x\end{pmatrix}.
\]
它共轭保持整矩阵集合 \(\mathcal D_n=\{M:\det M=n,\ q\mid M_{21}\}\)。确因 \(W,W^{-1}\) 都形如 \(p^{-1/2}\left(\begin{smallmatrix}p a&b\\p B c&p d'\end{smallmatrix}\right)\)，两侧夹任一 \(\left(\begin{smallmatrix}u&v\\p B h&l\end{smallmatrix}\right)\) 后得到的四元均为整数，左下元仍被 \(p B\) 整除。取 \(n=1\) 得 \(W\) 正规化 \(\Gamma_0(q)\)。当 \((n,q)=1\)，\(\Gamma_0(q)\backslash\mathcal D_n\) 的代表为 \(\left(\begin{smallmatrix}a&b\\0&d'\end{smallmatrix}\right),\,a d'=n,\ a,d'>0,\ 0\le b<d'\)。这是对第一列作整数行消去，因其上元与 \(q\) 互素，所需底行左元仍是 \(q\) 的倍数。代表的唯一性由上三角平移直接检查。因此 \(f(z)\mapsto f(W z)\) 为与 \(T_n\) 交换的 Maass 尖空间酉变换。反射 \(f(z)\mapsto f(-\bar z)\) 同样酉且与 \(T_n\) 交换，可在变换到 \(\infty\) 后再作。故左边化为同类 Hecke 基的无穷尖点正频。

固定 \(q\)。分出 \(w=(j,q^\infty)\)，写 \(j=w i,\ (i,q)=1\)，则 \(\rho_f(j)=\rho_f(w)\lambda_f(i)\)，由 (W11)。用带测度 \(|\rho_f(w)|^2\mathbb E_{q,T}\) 的 Cauchy。第一项由 (W11)、Kim–Sarnak 及 [Pascadi 引理 3.8](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DC9B30CB4824955671C7B018C473863A/S2050508626100250a.pdf/large-sieve-inequalities-for-exceptional-maass-forms-and-the-greatest-prime-factor-of-dollarn21dollar.pdf#page=18) 得
\[
 \begin{split}
  \mathbb E_{q,T}|\rho_f(w)|^2|\lambda_f(m)|^4
    &\ll_\diamond m^{2\theta}\mathbb E_{q,T}|\rho_f(wm)|^2\\
    &\ll_\diamond m^{2\theta}
              \left(1+\frac{w\sqrt m}{q}\right)
      \ll_\diamond m^{2\theta} w
                       \left(1+\frac{\sqrt m}{B^2}\right).
 \end{split}                                                  \tag{W18}
\]
这里明确保留了原固定频率界中的 \((q,wm)^{1/2}\)，以 \((q,wm)\le w\) 放宽。

第二项记为
\[
    \mathcal S_{A,w}
       =\mathbb E_{q,T}|\rho_f(w)|^2
                  \left|\sum_{(i,q)=1}\beta_{w i}\lambda_f(i)\right|^4 .
\]
由 Hecke 关系有
\[
 \rho_f(w)\left(\sum_{(i,q)=1}\beta_{w i}\lambda_f(i)\right)^2
    =\sum_{\substack{t\ll J/w\\(t,q)=1}}
       \sum_{(ab,q)=1}\beta_{wt a}\beta_{wt b}
                                 \rho_f(w a b).              \tag{W19}
\]
这里 \(a,b\asymp I=J/(wt)\)，\(w a b\asymp X=w I^2\)。下标 \(l\mid\) 表示只保留 \(l\mid j\) 的项。这个卷积作为 \(n=w a b\) 的系数序列，二范数至多 \(N^{o(1)}\|\beta_{wt\mid}\|_2^2\)，因同一 \(ab\) 至多约数个分解。还有
\[
       \sum_{t\ll J/w}\|\beta_{wt\mid}\|_2^2
                       \le N^{o(1)}\|\beta_{w\mid}\|_2^2.      \tag{W20}
\]

## 3　无需换水平的项

取 \(V_1\asymp V\)，使各标记素数都 \(\ge V_1\)。当 \(w\ge V_1\)，有 \(X/q\ll N^{2\epsilon}K^2/V\ll1\)。逐 \(t\) 对 (W19) 用 (V2) 与二范数三角不等式，再用 (W20)，得
\[
    w^{1/4}\mathcal S_{A,w}^{1/4}
        \ll_\diamond w^{1/4}\|\beta_{w\mid}\|_2
        \ll_\diamond K\sqrt J\,w^{-1/4}
        \ll_\diamond\mathcal Y .
\]
最后一步因 \(K^2\le V\) 且 \(J\le N^\epsilon B K\)。此处每个 \(A\) 只有 \(N^{o(1)}\) 个 \(w\)，按 15A §5 的 Rankin 界，所以与 (W18) 合并后已符合 (W17)。

当 \(w<V_1\)，必 \(w\mid d^\infty\)，故所有 \(A\) 现在共用 \(N^{o(1)}\) 个 \(w\)。因 \((w d_0,B)=1\)，在 \(j=w i\) 上，对一个周期 \(B\) 取正交和。各 \(\ell\) 在模 \(B\) 上互异，因 \(K\ll\sqrt V\)。得到
\[
  \|\beta_{w\mid}\|_2^2
       \ll_\diamond
        \min\!\left(\frac{K^2 J}{w},
                                   K\left(\frac Jw+B\right)\right),
   \qquad
             w^{1/4}\|\beta_{w\mid}\|_2\ll_\diamond\mathcal Y .
                                                                  \tag{W21}
\]
第二式中 \(KJ/w\) 项直接比较，常数 \(K B\) 项与 \(K^2J/w\) 取几何平均。因而 (W19) 中只要 \(X\le d B^2\)，仍可直接用 (V2) 和 (W20)。

## 4　换水平所需的输入

以下固定 \(w<V_1,\ t\) 且 \(X>d B^2\)。从而
\[
    Y_0=\frac{X}{d B^2}>1,\quad
    Y_0\le N^{2\epsilon}\frac{K^2}{w t^2},
      \qquad 1\le r\le C_0 Y_0\ \Longrightarrow\ d r<V_1 .
\]
故每个 \(r\) 都满足 \((B,d r)=1\)。先去掉 (W19) 内层的 \((ab,A)=1\) 限制，使所得系数正是 (W7) 的 \(z_n\)，独立于 \(A\)。外层 \((t,A)=1\) 可以保留，并在取该项平方后放宽。删去限制的差额作为 \(n=w a b\) 的序列，其二范数平方至多 \(O_\diamond(K^4 I^2/V)\)。确因每个 \(A\) 只有两枚标记素数，若 \(p_1\mid A,\ p_1\mid a\)，则对应的 \(a\) 至多 \(O(I/p_1)\) 个，\(b\) 同理，再用约数重数。以 (V2) 乘 \(1+X/q\ll_\diamond K^2\) 后，该差额在每个 \(A\) 的谱二范数平方至多为
\[
                      \ll_\diamond K^6 I^2/\sqrt B .        \tag{W22}
\]

对同一 \(z\) 在 (W2) 与 (W5) 中取 \(L=dB,\ A_0=B\)。以下 \(q'=dBr,\ Y_r=Y_0/r\)，\(r\le C_0Y_0\)。在交换后的水平，用 (Wb7) 在尖形式部分得到的总代价为
\[
 \begin{split}
   &\ll_\diamond K^3 I^2\sqrt B
                \sum_{r\le C_0Y_0}\sqrt r
                 \left(Y_r^{1/2}+\frac{K}{tr}Y_r^{-1/2}\right)\\
   &\ll_\diamond K^3 I^2\sqrt B
               \left(Y_0^{3/2}+\frac Kt Y_0^{1/2}\right)
     \ll_\diamond K^6 I^2\sqrt B .
 \end{split}                                                  \tag{W23}
\]
这里 \(1+Y_r\asymp Y_r\) 因 \(Y_r\ge1/C_0\)。连续谱由 (W12') 给
\[
\begin{split}
    &\ll_\diamond \frac w B
       \sum_{r\le C_0Y_0}
           \left(\frac{I^4}{r}Y_r^{-1/2}
                          +K^8 I^2 r\,Y_r^{3/2}\right)\\
    &\ll_\diamond \frac w B
               \left(I^4+ K^8 I^2 Y_0^2\right)
      \ll_\diamond \frac{w I^4}{B}+K^6 I^2\sqrt B.
\end{split}                                                   \tag{W24}
\]
最后一步用 \(wY_0^2\le N^{4\epsilon} K^4\) 及 \(K^4\le B\)。这里是对任意正权和的上界，未令连续谱为零。

## 5　合并四矩

由 (W2) 的恒等元和 (W22)–(W24)，对每个 \(t\) 的内层和，先取谱二范数平方再对 \(A\) 加总并除以 \(B\)，其结果至多
\[
       \ll_\diamond
          \|\beta_{wt\mid}\|_2^4+
                  \frac{K^6 I^2}{\sqrt B}+
                             \frac{w I^4}{B^2} .
\]
此结论也包括 §3 的 \(X\le d B^2\) 情形。对平方根作三角不等式，按 \(t\) 求和并用 (W20)，得到
\[
 \left(\frac1B\sum_{A\in\mathcal A}\mathcal S_{A,w}\right)^{1/2}
   \ll_\diamond
       \|\beta_{w\mid}\|_2^2+
                  \frac{K^3 J}{w B^{1/4}}+
                             \frac{J^2}{w^{3/2}B}.
\]
再开方乘 \(w^{1/4}\)，由 (W21) 及 \(J\le N^\epsilon B K\)，有
\[
\begin{split}
  w^{1/4}\left(\frac1B\sum_A\mathcal S_{A,w}\right)^{1/4}
    &\ll_\diamond
       \mathcal Y+\frac{K^{3/2}\sqrt J}{w^{1/4} B^{1/8}}
                         +\frac J{\sqrt{w B}}\\
    &\ll_\diamond \mathcal Y(1+K/B^{1/8})
     \ll_\diamond \mathcal Y\,\Delta .
\end{split}                                                   \tag{W25}
\]
在 \(A\) 与谱共同的正测度上，对每个固定 \(w<V_1\) 用 (W18)、(W25) 的四次根作 Cauchy，因 \(\#\mathcal A\ll B\)，固定指数一侧不变。对所有这类 \(w\) 用二范数三角不等式，补上 §3 的大 \(w\)，得 (W17)。

**较弱版本。** 仅用 16B 的 (W8)，(W23) 中 \(K^6\) 换为 \(K^9\)，则 (W17) 可取 \(1+(K^7/V)^{1/4}\) 代替 \(\Delta\)。用 (W8') 可取 \(1+(K^6/V)^{1/4}\)，用 (Wb1) 可取 \(1+(K^{9/2}/V)^{1/4}\)。其余各项不变。这些版本便于分开核查各段证明的贡献。
