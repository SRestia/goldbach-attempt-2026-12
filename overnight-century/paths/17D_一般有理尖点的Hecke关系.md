# 17D　一般有理尖点的 Hecke 关系

2026-12-12 UTC，作者稿。将 [17A](./17A_同异号谱核和有理尖点的Mellin抵消.md) 的有符号变换和 [17B](./17B_差变量变换后的两端四矩.md) 的 (M9) 推广到分母为任意水平因子的尖点。这里不要求变换后的函数仍在原水平的尖形式空间中。证明直接用 Hecke 陪集。

## 1　尺度矩阵

取水平 \(q\)，平凡特征，令 \(C\mid q\)，置
\[
          R=q/C,\qquad g=(C,R),\qquad W=R/g,\qquad
       \sigma_d=\begin{pmatrix}a&b\\ C&d\end{pmatrix}
             \begin{pmatrix}\sqrt W&0\\0&1/\sqrt W\end{pmatrix},
            \qquad a d-b C=1.                               \tag{M23}
\]
这里 \(a,b,d\) 是整数，允许 \(C=1,\ a=d=0,\ b=-1\)。这给 \(a/C\) 的尺度矩阵，因 \(\left(\begin{smallmatrix}a&b\\ C&d\end{smallmatrix}\right)\) 共轭整数平移 \(n(t)\) 后左下元为 \(-C^2 t\)，故最小正周期为 \(q/(C^2,q)=W\)。若 \(d\equiv d'\bmod R\)，则 \(\sigma_{d'}\sigma_d^{-1}\in\Gamma_0(q)\)，因为其左下元是 \(C(d-d')\)。故 \(f(\sigma_d z)\) 只由 \(d\bmod R\) 决定。合格的类是 \((d,g)=1\)，对每个此类都可选一个与 \(C\) 互素的代表，随后补上 \(a,b\)。记 \(\rho_d(l)=\rho_{f,d}(l)\) 为 \(f(\sigma_d z)\) 的 Fourier 系数。

因
\[
          \sigma_d z=\frac a C-\frac{1}{C^2 W(z+d/(C W))},
\]
(M2) 及 (M5) 在这里仍成立，取
\[
     \mathcal Q=C^2 W=\frac{q C}g,\qquad
     a/c\longmapsto a/C,\qquad
     -d/c\longmapsto-d/(C W),\qquad f^*(z)=f(\sigma_d z).
                                                                  \tag{M24}
\]
确因 (M2) 的积分只要求在两个尖点都有 Fourier 展开与指数下降，核的 Mellin 抵消仅使用谱参数。因此 (M6) 也不变。此时不假设 \(f^*\) 有确定的反射奇偶性，(M5) 已分别保留其正负频率。

## 2　Hecke 作用产生一个尖点置换

设 \(f\) 是零权 Maass 尖形式，\(n>0,\ (n,q)=1\)，\(T_n f=\lambda_f(n)f\)。对 \(l\ne0\) 有
\[
\boxed{\quad
   \lambda_f(n)\rho_d(l)=
       \sum_{u\mid(n,l)}
         \rho_{u^2\bar n d}\left(\frac{n l}{u^2}\right).
\quad}                                                        \tag{M25}
\]
下标在模 \(R\) 下取，\(\bar n\) 指 \(n\) 的逆元。特别地，若 \((n,l)=1\)，则
\[
      \lambda_f(n)\rho_d(l)=\rho_{\bar n d}(n l),
                   \qquad
      \rho_d(n l)=\lambda_f(n)\rho_{n d}(l).                 \tag{M26}
\]

证明如下。取 [16D §2](./16D_移动相位在各水平的Hecke四矩.md) 的 \(\mathcal D_n\)，即整矩阵中行列式为 \(n\)、左下元被 \(q\) 整除者。其 \(\Gamma_0(q)\) 左陪集数为 \(\sum_{uv=n}v\)，对应常规上三角代表。固定 \(d\)。对每对 \(uv=n\)，令
\[
       d'\equiv u\bar v d\bmod R .
\]
用合格整数代表补出 (M23) 的 \(\sigma_{d'}\)。则
\[
       M_{u,v,h}=\sigma_{d'}\begin{pmatrix}u&h\\0&v\end{pmatrix}
                     \sigma_d^{-1},
             \qquad 0\le h<v
\]
正好也是一套左陪集代表。首先中间两个对角缩放将 \(h\) 改成 \(hW\)，故矩阵为整数，左下元为
\[
                  C(u d-v d'-C h W).
\]
因 \(R\mid C W\)，此元被 \(q\) 整除。其次若两个矩阵 \(M_1 M_2^{-1}\) 在 \(\Gamma_0(q)\)，将两侧行列式为 1 的整矩阵除去后，中间的上三角矩阵也为整数，其对角是 \(u_1/u_2,v_1/v_2\)。由 \(u_1v_1=u_2v_2\) 得 \(u_1=u_2,\ v_1=v_2\)。又上右元为 \(W(h_1-h_2)/v\)，由 \((W,v)=1\) 迫使 \(h_1=h_2\)。代表数已足。

故按归一化 Hecke 算子定义
\[
      \lambda_f(n) f(\sigma_d z)=
           n^{-1/2}\sum_{uv=n}\sum_{h\bmod v}
                        f\left(\sigma_{d'}\frac{u z+h}{v}\right).
\]
取频率 \(l\) 时对 \(h\) 的和先强迫原频率为 \(v\) 的倍数，继而要求 \(u\mid l\)，其原频率为 \(v l/u\)。归一化因子 \(n^{-1/2}v\sqrt{u/v}=1\)。于是得到 (M25)，负频同样适用。这一式在 \(R=1\) 或 \(d\equiv0\bmod R\) 时退化为 (W11)。

## 3　有限个尖点上的四次矩

设 \(D_s=R/(d,R)\)。在 (M26) 中的下标仅依赖于 \(n\bmod D_s\)。此外 \(g\mid D_s\)，因 \((d,C)=1\)。若 \(D_s\le N^{O(\epsilon)}\) 且 \(q\) 至多为 \(N\) 的固定幂，则在 (M9) 两个尖点上都允许这样的 (M23)，只需增加 \(N^{O(\epsilon)}\) 的损失。具体地，对于各自给定 \((C_i,d_i)\) 的两个尖点，仍有
\[
\begin{split}
 &\mathbb E_{q,T}\left[
  |\lambda_f(m)|\prod_{i=1}^2
       \left|\sum_j\beta^{(i)}_j \rho_{f,d_i}(\pm j)\right|\right]\\
 &\qquad\ll N^{O(\epsilon)}(q m J_1 J_2 T)^{o(1)}T^{O(1)}
           \left(1+\frac{\sqrt m}q\right)^{1/2}
                          \prod_{i=1}^2\mathcal X(\beta^{(i)},J_i).
\end{split}                                                    \tag{M27}
\]
此处假设 \((m,q)=1\)，\(\mathcal X\) 如 17B §2，\(\beta^{(i)}\) 支撑在 \(j\asymp J_i>0\)，每端可以另取共轭。

证明仅需核对 (M9) 中两处系数变换。首先 [A. Pascadi，Forum Math. Pi 14 (2026), e8](https://doi.org/10.1017/fmp.2026.10025)，[正文第 12–13、17–18 页，(3.5)–(3.8)、Lemmas 3.8–3.9](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DC9B30CB4824955671C7B018C473863A/S2050508626100250a.pdf/large-sieve-inequalities-for-exceptional-maass-forms-and-the-greatest-prime-factor-of-dollarn21dollar.pdf#page=12) 在分母为 \(C\) 的尖点给
\[
             \mu(\mathfrak a)=(C,q/C)/q=g/q .
\]
即便 \(a\) 不在该文代表区间内，对应的尖点分母仍为 \(C\)，因为 \((C,q)\) 是 \(\Gamma_0(q)\) 作用下约分分母与 \(q\) 的最大公因子不变量。改变尺度矩阵只乘序列一个线性单位相位，故不改变这两条估计。相应的 Maass 尖形式界为
\[
\begin{split}
  \mathbb E_{q,T}|\rho_d(l)|^2
    &\ll (q |l| T)^{o(1)}
              \left(T^2+\frac gq\sqrt{(q,l)|l|}\right),\\
  \mathbb E_{q,T}
     \left|\sum_{l\asymp J}\beta_l\rho_d(\pm l)\right|^2
    &\ll (q J T)^{o(1)}
              \left(T^2+\frac gq J\right)\|\beta\|_2^2.
\end{split}                                                    \tag{M28}
\]
负频用反射 \(z\mapsto-\bar z\) 把尖点换成相反数，分母不变。两式都包含例外谱。

固定一端，分 \(j=w i,\ w\mid q^\infty,\ (i,q)=1\)，再固定 \(i\equiv b\bmod D_s\)。用 (M26)，该层为
\[
      \rho_{b d}(\pm w)\sum_{\substack{(i,q)=1\\i\equiv b\bmod D_s}}
                                  \beta_{w i}\lambda_f(i).
\]
单独的 \(\lambda_f(m)\rho_{b d}(\pm w)=
\rho_{\bar m b d}(\pm wm)\) 用 (M28) 第一式。短序列四次矩按 (W19) 展开成二次矩。每一项带
\(\rho_{b d}(\pm w)\lambda_f(i_1 i_2/t^2)\)，其中 \(t\mid(i_1,i_2)\)，故 \((t,q)=1\)。固定 \(t\) 后，\(i_1 i_2/t^2\bmod D_s\) 固定，(M26) 将这项变成固定尖点、频率 \(\pm w i_1i_2/t^2\) 的 Fourier 系数。可逐 \(t\) 用 (M28) 第二式并作二范数三角不等式。余下二范数求和与 17B §2 相同，分余类只多花 \(N^{O(\epsilon)}\)。故 (M27) 成立。

## 4　一个适用于合数周期的频率界

若 \(|G_j|,|\delta_l|\le1,\ \#\mathcal E\ll E,\ E\ge1\)，\(b_l\) 在模 \(C_1\) 上互异，置 \(\beta_j=G_j\sum_{l\in\mathcal E}\delta_l e_{C_1}(j b_l)\)，支撑于 \(j\asymp J\)。不对 \(q,C_1\) 施加互素或粗糙性条件。有
\[
     \mathcal X(\beta,J)\ll(qJ)^{o(1)}
       \left(E\sqrt J+
              \frac{\sqrt E}{q^{1/4}}(J+\sqrt{J C_1})\right).
                                                                  \tag{M29}
\]
确因对于每个 \(w\)，平凡界为 \(\|\beta_{w\mid}\|_2\ll E\sqrt{J/w}\)。另令 \(g_1=(w,C_1)\)，序列在 \(j=w i\) 上去掉 \(G_j\) 后的周期为 \(C_1/g_1\) 的约数。每个新频率的重数至多 \(g_1\)，故按周期正交有
\[
     \|\beta_{w\mid}\|_2^2
       \ll E g_1\left(J/w+C_1/g_1\right)\le E(J+C_1)
\]
乘绝对常数。对 \(\mathcal X\) 定义中的 \(w^{1/4}\) 项使用第一界，对 \(J^{1/2}/q^{1/4}\) 项使用第二界，最后由 Rankin 界对 \(w\) 求和即得。如果初始频率允许 \(N^{O(\epsilon)}\) 的最大重数，则同样的估计至多再损失 \(N^{O(\epsilon)}\)。
