# Century signed 46　两步固定向量与小模 Jacobi 非对角

2026-12-13 新加坡。动机是 [paths 19I](../paths/19I_固定点的纯余矩阵元.md) 的单个大模与 [45](./45_短移位与随机特征提升.md) 的固定向量。这里仅在 \(h\) 上用一次 Cauchy。固定长端输入，两步有理路径中不属于整数路径的部分恰可精确减去。可在与一枚短标签同量级的素数模上作变换，末项没有起点数或模数个数的损失。**尚须证明对数精度的有符号上界。**

## 1　有理返回的精确减法

设 \(X,Y\in[N^\eta,N^{1/3}]\)，\(\eta>0\) 固定，\(T=N/X,\ H=N/Y,\ L=\log N\)。令 \(\mathcal X,\mathcal Y\) 分别为 \([X,2X),[Y,2Y)\) 内各一个实子区间中的全部不整除 \(N\) 的素数。两组可重叠。不要求 \(X\ge Y\)。写 \(M=|\mathcal X|,\ B=|\mathcal Y|\)。对 \(1\le s\le T,\ (s,N)=1\) 上的任意复向量 \(f\)，定义
\[
 \begin{split}
 c_f(n)&=\sum_{\substack{m\in\mathcal X\\ms=n}}f(s),\\
 (K f)(h)&=\sum_{a\in\mathcal Y}c_f(N-ah),\qquad h\in\mathbb Z.
 \end{split}
\]
允许负 \(h\)。非零支撑在 \(0<|h|\le H,\ (h,N)=1\)，确因 \(0<ms<2N,\ m\nmid N\)。有
\[
   \sum_n |c_f(n)|^2\ll_\eta M\|f\|_2^2,\qquad
   \mathcal D(f):=\sum_{a\in\mathcal Y,h\in\mathbb Z}
                     |c_f(N-ah)|^2\ll_\eta M\|f\|_2^2 .        \tag{46.1}
\]
先用 \(n\) 含有 \(O_\eta(1)\) 个 \(m\)，再用 \(N-n\ne0\) 含有 \(O_\eta(1)\) 个 \(a\)。

取任意素数 \(q>4Y,\ q\nmid N,\ q\notin\mathcal X\)。在 \(\mathbb C^{\mathbb F_q}\) 上定义酉矩阵
\[
  D_v{\bf e}_u={\bf e}_{vu},\quad J{\bf e}_u={\bf e}_{N-u}
                      \qquad(v\in\mathbb F_q^\times).
\]
对模 \(N\) 的乘法特征 \(\chi\)，置
\[
 \begin{split}
 V_\chi f(u)&=\sum_{s\equiv u\bmod q}\chi(s)f(s),\\
 C_\chi&=\sum_{m\in\mathcal X}\chi(m)D_m,\qquad
 A_\chi=\sum_{a\in\mathcal Y}\overline{\chi(a)}D_a^{-1},\\
 G_{\chi,q}&=C_\chi V_\chi f,\qquad
 G_{\chi,q}(u)=\sum_{n\equiv u\bmod q} c_f(n)\chi(n).
 \end{split}
\]
模 \(N\) 的特征均匀平均记为 \(\mathbb E_\chi\)。有无条件恒等式
\[
 \boxed{\quad
  \|K f\|_2^2=\mathcal D(f)+
        \mathbb E_\chi\left[
             \|A_\chi J G_{\chi,q}\|_2^2-B\|G_{\chi,q}\|_2^2\right].
 \quad}                                                        \tag{46.2}
\]

证明。展开第一范数平方，取 \(a,b\in\mathcal Y,\ n,n'\) 对应两项。输出坐标相同要求
\[
             b(N-n)\equiv a(N-n')\pmod q .
\]
特征平均要求 \(b n\equiv a n'\bmod N\)。两者的联合模数为 \(Nq\)，而
\(\left|b(N-n)-a(N-n')\right|<4YN<Nq\)。
故恰得到整数等式
\[
                           b(N-n)=a(N-n').                    \tag{46.3}
\]
当 \(a\ne b\) 时，两枚素数互素，故 \(h=(N-n)/a=(N-n')/b\) 是整数，正好计入 \(\|Kf\|^2\) 的非对角。当 \(a=b\)，则 \(n=n'\)，不再要求 \(a\mid N-n\)。这部分恰为 \(B\sum_n |c_f(n)|^2\)，又
\[
             \mathbb E_\chi\|G_{\chi,q}\|_2^2
                      =\sum_n |c_f(n)|^2 ,                   \tag{46.4}
\]
因为 \(n,n'\) 同余模 \(Nq\) 时必相等。减去这部分再补回 \(\mathcal D(f)\) 即得 (46.2)。这里不对四枚标签分色，不需要 \(m\) 与另一条边的短标签互素。

## 2　压掉主特征与零坐标

从这里起取 Dirichlet GRH。以下估计对所有满足
\[
                            \sum_s f(s)=0                     \tag{46.5}
\]
的 \(f\) 一致。选 \([8Y,16Y]\) 或 \([64Y,128Y]\) 中一个与 \([X,2X)\) 不交的区间，取里面不整除 \(N\) 的全部素数 \(q\) 作均匀平均 \(\mathbb E_q\)。总有一种选择，且素数个数 \(\gg_\eta Y/L\)。写
\[
     \Theta_{\chi,q}=J^*(A_\chi^* A_\chi-B I)J.
\]
对 \(\chi\ne\chi_0\) 一致有
\[
                     \|\Theta_{\chi,q}\|\le Y N^{o(1)}.       \tag{46.6}
\]
在非零坐标上以模 \(q\) 的乘法特征 \(\psi\) 对角化 \(A_\chi\)，特征值的模是
\(|\sum_{a\in\mathcal Y}\chi(a)\psi(a)|\)。因 \((q,N)=1\)，有效特征非主。零坐标上直接用 \(\chi\) 的同样估计。所需 GRH 素数和界见 [43 §5](./43_任意周期和低分母频率的秩一项.md)。

先删 \(\chi=\chi_0\) 项。由 (46.5) 和加法正交，
\[
 \begin{split}
   \mathbb E_q \|V_{\chi_0} f\|_2^2
     &=\mathbb E_q \frac1q\sum_{1\le v<q}
                           \left|\sum_s f(s)e_q(vs)\right|^2\\
     &\ll N^{o(1)}(1+T/Y^2)\|f\|_2^2 .
 \end{split}
\]
确因相异 \(v/q\) 的间距 \(\gg Y^{-2}\)，用 43 §2 的初等大筛及其对偶。故此项在 (46.2) 中绝对值至多
\[
  N^{o(1)}\frac{X^2Y^2}N(1+T/Y^2)\|f\|_2^2
                              \ll X N^{o(1)}\|f\|_2^2,         \tag{46.7}
\]
用到 \(XY^2\le N\)。这里保留了 \(1/\varphi(N)\) 的平均权重。

令 \(P_q\) 为到 \(\mathbb F_q^\times\) 上非主乘法特征的张成空间的正交投影，在零坐标为零。有
\[
       \mathbb E_q\mathbb E_\chi
             \|(I-P_q)G_{\chi,q}\|_2^2
                         \ll (X/Y)N^{o(1)}\|f\|_2^2 .          \tag{46.8}
\]
零坐标部分用
\(\mathbb E_\chi|G_{\chi,q}(0)|^2=\sum_{q\mid n}|c_f(n)|^2\)，
再用每个 \(n\) 仅有 \(O_\eta(1)\) 枚这样的 \(q\)。常向量部分用
\[
 \frac1{q-1}\mathbb E_\chi
            \left|\sum_{q\nmid n} c_f(n)\chi(n)\right|^2
       \le \frac2{q-1}\sum_n|c_f(n)|^2,
\]
这里 \(n<2N\)，同一模 \(N\) 剩余类最多两个元素。于是由 (46.4)、(46.6)、(46.8) 和 Cauchy，若记
\(\mathbb E_\chi' F=\varphi(N)^{-1}\sum_{\chi\ne\chi_0}F(\chi)\)，则
\[
 \|Kf\|_2^2 =
 \mathbb E_q\mathbb E_\chi'
        \langle P_q G_{\chi,q},\Theta_{\chi,q}P_q G_{\chi,q}\rangle
            +O\left(X\sqrt Y N^{o(1)}\|f\|_2^2\right).         \tag{46.9}
\]
此处 \(\langle u,v\rangle=\sum\bar u_i v_i\)。特别 (46.8) 并不要求原向量在这个投影的补空间上逐个 \(q\) 很小。

## 3　完全删去 Jacobi 式中的同特征项

乘法特征在零处均取值为 0。写
\[
 \begin{split}
 X_{\chi,\rho}&=\sum_{m\in\mathcal X}\chi(m)\rho(m),\qquad
 F_{\chi,\rho}=\sum_s f(s)\chi(s)\rho(s),\\
 C_{\chi,\rho}&=X_{\chi,\rho} F_{\chi,\rho},\qquad
 Y_{\chi,\rho}=\sum_{a\in\mathcal Y}\chi(a)\rho(a),\\
 \mathfrak J_q(\rho,\rho')&=\sum_{u\in\mathbb F_q}\rho(u)\rho'(1-u).
 \end{split}
\]
其中 \(\rho,\rho'\) 为模 \(q\) 的特征。对非主特征对，定义
\[
   D_{\chi}(\rho,\rho')=
       \sum_{\substack{a,b\in\mathcal Y\\a\ne b}}\chi(b/a)
              \bar\rho\left(\frac{b-a}b\right)
                 \rho'\left(\frac{a-b}a\right) .
\]
此式中的 \(\chi\) 仍在模 \(N\) 的单位上取值。设
\[
\boxed{\begin{split}
 \mathcal J(f)=\mathbb E_q\mathbb E_\chi'
    \frac1{(q-1)^2}
       \sum_{\substack{\rho,\rho'\bmod q\\
             \rho,\rho'\ne1,\ \rho\ne\rho'}}
         &C_{\chi,\rho}\overline{C_{\chi,\rho'}}
             \bar\rho(N)\rho'(N)\\
         {}\cdot&\mathfrak J_q(\bar\rho,\rho')D_{\chi}(\rho,\rho').
\end{split}}                                                   \tag{46.10}
\]
则
\[
 \boxed{\qquad
  \|K f\|_2^2=\mathcal J(f)
                  +O\left(X\sqrt Y\,N^{o(1)}\|f\|_2^2\right).
 \qquad}                                                       \tag{46.11}
\]

证明。由乘法 Fourier 反演，
\[
          V(u):=(P_q G_{\chi,q})(u)
              =\frac1{q-1}\sum_{\rho\ne1} C_{\chi,\rho}\bar\rho(u).
\]
(46.9) 中的二次型等于
\[
     \sum_{a\ne b}\chi(b/a)
                 \sum_{t\bmod q} V(N-a t)\overline{V(N-b t)} .
\]
在 \(a\ne b\) 时，令
\[
        N-a t=\frac{N(b-a)}b\,u,\qquad
        N-b t=\frac{N(a-b)}a\,(1-u).
\]
这是 \(\mathbb F_q\) 中的双射。代入即得 (46.10) 暂未删去 \(\rho=\rho'\) 的版本。对 \(\rho\ne1\)，
\(\mathfrak J_q(\bar\rho,\rho)=-\rho(-1)\)，因为 \(u\ne0\) 时 \((1-u)/u\) 遍历除 \(-1\) 外的全部元素。故同特征时
\[
  \mathfrak J_q(\bar\rho,\rho)\, D_\chi(\rho,\rho)
                         =B-|Y_{\chi,\rho}|^2 .
\]
由 GRH 这至多为 \(Y N^{o(1)}\) 的量级。再用
\(\sum_{\rho\ne1}|C_{\chi,\rho}|^2=(q-1)\|P_qG_{\chi,q}\|^2\)
和 (46.4)，同特征项总共至多 \(O(X N^{o(1)}\|f\|^2)\)，证毕。特别 (46.10) 为实数，因为它所余的每个共轭项也在式中。

## 4　同一量的另一种写法

若另取模 \(q\) 特征 \(\psi\ne1\)，写
\[
       H_{\chi,\psi}=\frac1{q-1}
            \sum_{\rho\ne1}
               \bar\rho(N)\mathfrak J_q(\bar\rho,\psi)
                            C_{\chi,\rho}.
\]
则还可以写成
\[
 \mathcal J(f)=
   \mathbb E_q\mathbb E_\chi'\frac1{q-1}
      \sum_{\psi\ne1}(|Y_{\chi,\psi}|^2-B)
                                 |H_{\chi,\psi}|^2
      +O\left(X\sqrt Y N^{o(1)}\|f\|_2^2\right).               \tag{46.12}
\]
确因 \(J P_qG_{\chi,q}\) 的第 \(\psi\) 个乘法 Fourier 系数为
\(\psi(N) H_{\chi,\psi}\)。在该向量上再删零坐标与主特征，只需重做 (46.8)，对 \(J G_{\chi,q}\) 的零坐标用 \(q\mid N-n\)，对常向量同样用一个模 \(N\) 类至多两个元素。\(N-n\ne0\) 在这里是必要的。先删和后删的交换误差由 \(J\) 酉及 (46.8) 吸收。在剩下频率上 \(A_\chi^*A_\chi-BI\) 对角化。亦可直接从 (46.2) 删去 \(J G_{\chi,q}\) 的上述两个分量，再在 \(G_{\chi,q}\) 上删一次。

在 (46.12) 的平方内再去掉 \(\rho=\psi\) 也只改动同量级误差。确因该项的模为 \(|C_{\chi,\psi}|/(q-1)\)，平方均值由 (46.4) 仅为 \(O(X\|f\|^2/Y^2)\)。这里的减项 \(B\) 仍须保留。

## 5　与双短真素数的接口

取 41 §6 的中心化长端指标 \(f\)，支撑在正整数 \(s\le T\) 中。若不恰满足 (46.5)，可在所有 \(s\le T,\ (s,N)=1\) 上减去一个常数以令和为零。该常数为 \(O_A(L^{-A})\) 对任意固定 \(A>0\) 成立，因为原均值有此界，而
\(\sum_{s\le T,(s,N)=1}1=T\varphi(N)/N+O(\tau(N))\gg T/L^2\)。
\(K\) 的绝对行列和至多 \(O_\eta(Y),O_\eta(X)\)，故该调整与另一端模长有界的任意向量配对时只花 \(O_A(N L^{-A})\)。

对这组 \(f\) 有 \(\|f\|^2\ll T/L\)。另一条长端取 41 的真标签 \(g\)，则 \(\|g\|^2\ll H/L\)。由 (46.11) 只须
\[
                     \mathcal J(f)=o(T X Y/L^7)                \tag{46.13}
\]
即有 \(|\langle g,K f\rangle|=o(N/L^4)\)。这一步允许 \(K\) 在负 \(h\) 上的输出非零，\(g\) 在那里置零。若要只保留原来的正 \(h\)，可按 \(m,s\) 的积的实截口另行局部分盒；(46.13) 作为充分条件无须这个处理。

**断点。** (46.6)、(46.4) 给出 \(|\mathcal J(f)|\ll XY N^{o(1)}\|f\|^2\)。进一步用带显式对数的 GRH 素数和界 \(\ll\sqrt Y L^2\)，此处的 \(N^{o(1)}\) 可换成 \(O(L^4)\)，误差仍有固定幂次节省。故所欠精度为对数幂。这里尚不能对 (46.10) 的明显非对角或 (46.12) 的中心平方作所需估计。


## 6　有限恒等式检查

[脚本](./46_小模恒等式检查.py) 在六个 \(N=2p\) 的小盒中列出全部特征，对随机复值零均值输入检查 (46.2)、(46.4)、乘法 Fourier 分解、(46.10) 补回同特征项及 (46.12) 中 \(H_{\chi,\psi}\) 的变换。取的 \(q>4Y\) 不一定在 §2 的平均范围内。输出见 [记录](./46_小模恒等式检查.log)。所有逐特征复数恒等式在双精度下的最大差均低于 \(10^{-7}\)。这只检查有限恒等式，不检验 (46.13)。

