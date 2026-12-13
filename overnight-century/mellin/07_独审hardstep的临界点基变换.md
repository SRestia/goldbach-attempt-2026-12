# M7　独审 hardstep 04 的无穷远与奇维临界点

2026-12-12 19:55 UTC。核验对象为 [hardstep 04](../hardstep/04_八次迹与十三除二十四.md) §§2–5，SHA256 前 16 位 5D7428AE4EA2269E。**通过。** 以下给出 §2 的独立证明，尤其把开嵌入上的普通直像和真映射上的基变换分开。用逐坐标不变部分和参数伸缩替代原稿末段的 Künneth 及惯性群计算。§§3–5 另核参数维数、重复及正号。本文没有核查其 §6 引用的全部色散链。

## 1　已发表输入与系数

**M7.1　核准的输入。** 下文 \(k=\overline{\mathbf F}_p\)，\(p\) 奇，特征层取几何 Frobenius 迹为 \(\psi\) 的规范化。使用下列已发表结果。

1. SGA 4，Lecture Notes in Mathematics 305，1973，[XII 定理 5.1(iii)](https://www.normalesup.org/~forgogozo/SGA4/12/12.pdf#page=6) 与 [XVI 推论 1.2](https://www.normalesup.org/~forgogozo/SGA4/16/16.pdf#page=1)。对卡氏方块，若直像映射真、系数为扭阿贝尔层，则任意基变换与每个 \(R^q f_*\) 交换。若直像映射拟紧拟分离、基变换光滑，层的扭阶在底上可逆，则同样成立。本文全部对象为域上有限型分离概形，后一个条件用于普通直像，包含不真的开嵌入。对有下界复形可按截断和上同调层逐次使用。
2. 同卷 [XIV 定理 3.1 及推论 3.2](https://www.normalesup.org/~forgogozo/SGA4/14/14.pdf#page=9)。可分闭域上 \(d\) 维仿射有限型概形的 étale 上同调维数至多 \(d\)。[XVII 定理 5.3.6](https://www.normalesup.org/~forgogozo/SGA4/17/17.pdf#page=66) 说明可紧化有限表示态射的 \(Rf_!\) 保持可构造上同调，系数为左 Noether 扭环。本文用有限环，因而全局紧支撑群为有限群。[XVII 定理 5.2.6](https://www.normalesup.org/~forgogozo/SGA4/17/17.pdf#page=63) 给带紧支撑直像的基变换，本文还可直接用紧化定义。
3. Deligne，[La conjecture de Weil II](https://www.numdam.org/item/PMIHES_1980__52__137_0/)，Publ. Math. IHÉS **52** (1980), 137–252。[§1.1](https://publications.ias.edu/sites/default/files/Number40.pdf#page=10) 的 \(\ell\)-进系数约定、[式 (1.4.5.1)](https://publications.ias.edu/sites/default/files/Number40.pdf#page=27) 与 [推论 (3.3.4)](https://publications.ias.edu/sites/default/files/Number40.pdf#page=70)。有限域上有限型概形及其 \(\ell\)-进层的 Frobenius 迹和等于几何紧支撑上同调的交错迹（取 (1.4.5.1) 的一次项）。若层混合且权至多 0，则 \(H_c^i\) 的每个 Frobenius 特征值的复绝对值至多 \(p^{i/2}\)。这里的 Artin–Schreier 层有有限单值群，闭点特征值为单位根，权为 0。
4. Katz，[Sums of Betti numbers in arbitrary characteristic](https://doi.org/10.1006/ffta.2000.0303)，Finite Fields Appl. **7** (2001)，[定理 12，第 42 页](https://www.sciencedirect.com/science/article/pii/S1071579700903034/pdf#page=14)。只用其中无乘法特征的情形。在 \(\mathbf F_p\) 上 \(\mathbf A^D\) 内用 \(r\) 个次数 \(\le d_i\) 的多项式截出闭子概形，对次数 \(\le\delta\) 的相位及非平凡加法特征，其几何紧支撑 Betti 数之和至多
\[
           3(1+\max(\delta,\max_i(1+d_i)))^{D+r}.
\]
取可把 \(\mathbb Q(\zeta_p,\zeta_{p-1})\) 嵌入 \(\mathbb Q_\ell\) 的系数素数。这个定理可直接应用于本题的带系数上同调，亦可按原稿先用紧支撑沿缩放变量积分再用该文定理 1。

取 \(M=p(p-1)\)，可选素数 \(\ell\equiv1\bmod M\)。例如取 \(\Phi_M(M)\) 的一个素因子，\(\Phi_M\) 为分圆多项式。此值模 \(M\) 为 1 且大于 1，故 \(\ell\nmid M\)，模 \(\ell\) 的 \(X^M-1\) 可分，因而 \(M\bmod\ell\) 的乘法阶恰为 \(M\)。单位根按非零导数逐次提升，得到所需嵌入。可先选 \(R=\mathbf Z/\ell^a\) 作几何消失证明，每个 \(a\ge1\) 相同。非平凡 \(p\) 次单位根减 1 及 2 在 \(R\) 内都是单位。最后只对有限的全局紧支撑群取逆极限再反演 \(\ell\)，没有在局部茎上交换逆极限的需要。

## 2　延零与平移

**M7.2　已证。** 在 \(\mathbf A^n\) 中记 \(V=\{\mathbf w\in\mathbf G_m^n:\sum_i c_i/w_i=0\}\)，\(c_i\) 两两线性无关。倒数换元后为余维 2 的线性空间与环面的交。去掉任意一列仍秩 2，故该空间不含于任何坐标超平面，\(V\) 光滑且维数 \(d=n-2\)。令 \(j:V\to\mathbf A^n,\ i:\mathbf A^n\to\mathbf P^n\)，\(\mathcal F=j_!\mathcal L_\psi(f),\ f=\sum_i w_i\)。这里 \(j_!\) 可分解成先在环面内作闭嵌入直像，再对环面的开嵌入作延零。它与拉回交换，开延零从几何茎即可看出，闭嵌入用真基变换。

以下判据用于两种参数。令 \(l:X^0\to X\) 为开嵌入，\(x\in X-X^0\) 为待查几何点。参数空间 \(H\) 为 \(\mathbf A^1\) 或 \(\mathbf G_m\)。在含有 \(H\times\{x\}\) 的开邻域 \(W\subset H\times X\) 上设有光滑映射 \(a:W\to X\)，且 \(a(c,x)=x\)。投影记 \(b:W\to X,\ h:W\to H\)。若 \(a^{-1}X^0=b^{-1}X^0\)，且在该开集有
\[
        a^*\mathcal E\simeq b^*\mathcal E\otimes h^*\mathcal T,
\]
其中 \(\mathcal T\) 为非平凡 Artin–Schreier 层或二次 Kummer 层，则 \((Rl_*\mathcal E)_x=0\)。确由两次光滑基变换，限制到 \(H\times\{x\}\) 后，任一茎上同调模的常值层都同构于它张量 \(\mathcal T\)。张量在直像外可先按 étale 拓扑平凡化再验证。两种覆盖 \(u^p-u=c,\ u^2=c\) 在各自参数域上几何连通，均有某个单值作用减 1 可逆，故前述常值层只能为零。加法情形的张量律来自两个 Artin–Schreier 方程的解相加，乘法情形来自两个平方根相乘。

在原稿 \(w_b=1\) 图内，\(t\ne0\) 部分的支撑条件与 \(t\) 无关，层的相位为 \(f/t\)。若 \(f\) 可用作独立坐标，取 \(f\mapsto f+ct\)。若 \(f\) 为单位，置 \(t'=t/f\)，取 \(t'\mapsto t'/(1+ct')\)。这两个变换在整个参数线乘所查点的邻域中均满足判据，第二个变换只须去掉 \(1+ct'=0\)。若坐标仅在 étale 局部可用，则先比较到标准坐标模型的拉回，按光滑基变换将标准模型茎的消失转回去，无须在原概形上整体提升整条参数线的换元。

**M7.3　已证。** 图内令 \(S=\{i:w_i\ne0\}\)，\(R_0\) 记补集。\(1\le|R_0|\le2\) 时，按相应独立列解方程会使这些 \(1/w_i\) 为其余非零坐标的正则函数，等价于 \(w_i\) 乘该正则函数恒为 1，故所查点不在支撑闭包。若 \(|R_0|\ge3\)，选 \(r,l\in R_0\)，写
\(\sum_{i\in S} c_i/w_i=c_r B+c_l C\)。取 \(w_r'=w_r/(1+B w_r),\ w_l'=w_l/(1+C w_l)\)。逆变换把加号改为减号，支撑在局部只要求所有 \(R_0\) 坐标非零并满足 \(\sum_{i\in R_0}c_i/w_i'=0\)。这是在开集上的等式，延零条件也保留。若 \(f=0\)，则 \(|S|\ge2\)，固定全部 \(R_0\) 新坐标时，对 \(i\in S-\{b\}\) 的导数在该点恰为 1，因为逆变换里 \(B,C\) 的导数乘 \((w_r')^2,(w_l')^2\)。因此 \(f\) 可在 étale 局部替换此坐标，且 \(R_0\) 的方程继续独立。应用 M7.2 即得消失。

当 \(R_0\) 为空时，图内支撑是光滑截面 \(U=\{w_b=1\}\cap V\) 与 \(t\ne0\) 的乘积。普通直像可先在 \(U\times\mathbf A^1_t\) 内求，再作闭嵌入直像，因为两种复合态射相同，闭嵌入直像正合。此处在所有其余坐标皆非零的邻域内工作。单位点及简单零点已由 M7.2 处理。临界零点处 \(\dim U=m=n-3\)。若 Hessian 非退化，因 \(p\ne2\) 可在 étale 邻域写成 \(f=\sum z_i^2\)。具体取局部参数 \(y\)，由 \(f\in\mathfrak m^2\) 写成对称二次式 \(y^\top B(y)y\)，\(B(0)\) 可逆。先作常矩阵基变换令原点各顺序主子式非零，再对称消元并取对角单位的平方根。所得参数雅可比在原点可逆，故可比较到下一节的标准模型。

## 3　奇维二次型

**M7.4　已证。** 置 \(Q=\sum_{i=1}^m z_i^2\)，并记
\[
\begin{array}{ccc}
\mathbf A^m_z\times\mathbf G_{m,t}&\xrightarrow{\ k_0\ }&
\mathbf P^m_z\times\mathbf A^1_t\\
\pi\downarrow&&\downarrow q\\
\mathbf G_{m,t}&\xrightarrow{\ \iota\ }&\mathbf A^1_t .
\end{array}
\]
这个方块只须交换。左上角的层为 \(E=\mathcal L_\psi(Q/t)\)。在 \(z\) 的有限图内，\(Rk_{0*}E\) 的原点茎正是 M7.3 所需的标准茎，因为限制到开集与普通直像交换。还原到整个 \(\mathbf P^m\) 后，\(t=0\) 上其余有限点茎都为零，非原点处 \(Q\) 的微分不为零。无穷远图中相位为 \(u/(t w^2),\ u=1+\sum v_i^2\)，并须保持 \(w\ne0,\ t\ne0\)。若 \(u=0\) 则 \(du\ne0\)，用 \(u\mapsto u+ctw^2\)。若 \(u\) 为单位，取 \(t'=t/u\)，用 \(t'\mapsto t'/(1+ct'w^2)\)。两者均由 M7.2 得消失。

于是 \(t=0\) 整个纤维上的限制复形仅支撑于原点。经闭点嵌入推回其茎即为该复形，可在上同调层的几何茎上逐一检验。因此有
\[
\begin{split}
(Rk_{0*}E)_{(0,0)}
&\simeq R\Gamma(\mathbf P^m,(Rk_{0*}E)|_{t=0})\\
&\simeq (Rq_*Rk_{0*}E)_0
\simeq (R\iota_*R\pi_*E)_0 .
\end{split}
\]
第二步仅对真映射 \(q\) 用真基变换，第三步用复合态射相同。\(k_0,\pi\) 都无需为真映射。

**M7.5　已证。** 取有限 étale 覆盖 \(t=s^2\)。光滑基变换后换元 \(z=s z'\)，再对 \(\mathbf G_{m,s}\to\operatorname{Spec} k\) 作光滑基变换，表明每个 \(R^a\pi_*E\) 在覆盖上是常值层，模为
\[
       M_a=H^a(\mathbf A^m,\mathcal L_\psi(Q)).
\]
覆盖对合在此模上为 \(z'\mapsto-z'\)。下面证明每个单坐标反射的作用都是 \(-1\)。

把 \(z'_i\) 换成 \(u=(z'_i)^2\)，得有限映射 \(\rho\)。有限纤维无正次上同调，故真基变换给 \(R^{>0}\rho_*=0\)。\(E'=\mathcal L_\psi(Q)\) 来自底上层 \(E''=\mathcal L_\psi(u+\sum_{j\ne i}(z'_j)^2)\)。\(\rho_* E'\) 的反射不变部分为 \(E''\)，可按纤维的一个或两个几何点验证自然映射，其中也包含 \(u=0\)。幂等投影 \((1+\tau_i)/2\) 在系数环上存在，它在上同调上取同一投影，故
\[
   M_a^{\tau_i}= H^a(\mathbf A^{m-1}\times\mathbf A^1_u,E'')=0.
\]
末步先对 \(u\) 作多项式平移，再对向 \(\mathbf A^{m-1}\) 的投影用光滑基变换，归结到 \(H^b(\mathbf A^1,\mathcal L_\psi(u))=0\)。

为核准这一普通上同调消失，取几何连通的有限 étale 覆盖 \(v^p-v=u\)，其中 \(p\) 在 \(R\) 中可逆。所求为 \(H^b(\mathbf A^1_v,R)\) 的非平凡特征部分。零次群为平凡表示。一次群可用 Kummer 序列 \(1\to\mu_{\ell^a}\to\mathbf G_m\xrightarrow{\ell^a}\mathbf G_m\to1\)，此处指数 \(a\) 指系数环的精度。几何上 \(\mu_{\ell^a}\cong R\)，\(k^\times\) 上幂映射满，\(k[v]\) 为主理想整环故 \(\operatorname{Pic}(\mathbf A^1)=0\)。序列的正合性由对单位取根是 étale 覆盖直接得到，\(\mathbf G_m\) 的一次群按过渡函数与线丛对应。可参照 [Stacks Project，§59.28 引理 59.28.1 及注 59.28.2 后的正合列](https://stacks.math.columbia.edu/tag/03PK)。更高次由仿射消失。

这证明每个 \(\tau_i\) 在 \(M_a\) 上为 \(-1\)，故总对合为 \((-1)^m=-1\)。按覆盖下降，各 \(R^a\pi_*E\) 是常值模张量二次 Kummer 层，无须假设模自由。对 \(\iota\) 用 M7.2 的乘法版本 \(t\mapsto ct,\ c\in\mathbf G_m\)，得所有 \(R^b\iota_*(R^a\pi_*E)\) 在零点的茎皆消失。复合的 Leray 谱序列与 M7.4 便给出所求的原点茎消失。

**M7.6　已证。** 所有无穷远几何茎已消失，故 \(i_!\mathcal F\to Ri_*\mathcal F\) 同构。只查无穷远闭点已足够。事实上，限制到无穷远超平面后，每个有限型 étale 测试对象上截面的零茎集为开集，若补集非空就有闭点，且该点落在超平面闭点上。由此
\[
     H_c^r(V,\mathcal L_\psi(f))\simeq H^r(\mathbf A^n,\mathcal F)=0
         \qquad(r>d).
\]
右端可在维数 \(d\) 的仿射支撑闭包上算，由 M7.1 消失。有限系数的全局紧支撑群满足 Mittag–Leffler 条件，故对精度取逆极限并张量 \(\mathbf Q_\ell\) 后消失仍成立。另在 \(\mathbf A^{2n}\) 以上述 \(w_i\) 与逆元 \(z_i\) 作坐标，方程 \(w_i z_i=1,\ \sum_i c_i z_i=0\) 共 \(n+2\) 个，次数至多 2，相位为一次。M7.1 的 Katz 定理 12 直接给 Betti 数之和至多 \(3\cdot4^{3n+2}\)。按正交式、迹公式及权的界，
\[
       |T(\mathbf c)|\le 3\cdot4^{3n+2}\,p^{-n/2+d/2}
                  =3\cdot4^{3n+2}/p .
\]

## 4　参数与重复

**M7.7　已核。** 再查原稿 §§3–5，以下记录容易混淆的条件。

* 锥上的受限 Hessian 取整体相反数也有同一根空间。令 \(D=\operatorname{diag}(w_j)\)，则 \(DM^\top\) 单射并把 \(\ker(MDM^\top)\) 同构到受限 Hessian 的根空间，因为切空间为 \(\ker M\)，其正交补为 \(\operatorname{im} M^\top\)。缩放向量 \(w=DM^\top(A,B)^\top\) 始终在内，故截面退化恰等于二阶方阵 \(MDM^\top\) 为零。
* \(A=0\) 时，\(Y_i\) 互异保证含 \(X_i\) 的线性式所有系数非零。线性式 \(L\) 至少三项，若 \(LL'\) 无交叉项，则对应系数比值两两相反，在奇特征下只能全部为零。故非零对角二次式确会再降一维。\(B=0\) 对称。
* \(AB\ne0\) 时吸收 \(A,B\) 后只需恢复一个射影参数。二次式限制到 \(\sum w_i=0\) 后秩为 \(n-2\)，至少 4，故不可约。样例算得 \(D_i=0,3,-9\) 及补列时再加 0，\(U=3/10,W=3/2,h=-5\)，式 (8) 左端 \(117/40\)。补列后虽有 \(X_4=X_1\)，样例仅用于未截开集的不可约簇上确认非恒等，仍足够。\(U=C=0\) 时梯度相关给每个 \(w_j\) 的非零多项式 \(s(-1)^{j-1}w_j^5+rw_j^4+tw_j^2+u\)，系数射影空间维数 3，故相关处维数至多 3。上述次数固定，加入逆元后可按 Bézout 及线性投影界定闭包次数。
* 一维估计用 Fouvry–Kowalski–Michel，[A study in sums of products](https://doi.org/10.1098/rsta.2014.0309)，[作者版推论 3.3](https://people.math.ethz.ch/~kowalski/sums-of-products.pdf#page=18) 中 \(r=2,\ h=0\)。排除 \(b=0\) 及 \(O_n(1)\) 条射线后，所有系数皆非零，且不同向量对应不同的伸缩变换。一个向量出现奇数次正给推论要求的奇重数。每条好射线有 \(O_n(\sqrt p)\) 界，坏射线及改用全平面的误差归一后为 \(O_n(p^{-1})\)。
* 六次迹的例外至多 \(O(H^5)\)，全偶重数者 \(O(H^4)\)。八次迹行列各自互异时，比例式中的两个行指标及两个列指标分别不同，否则有另一个重复。因 \(p>4H^2\)，得整数乘积相等，按约数界有 \(O(H^{6+o(1)})\) 种。单一指定重复条件下应先求完整迹子和再取上界。对 \(R=KK^*\) 用正半定平方根和 Cauchy 得 \(((R^2)_{xx})^2\le R_{xx}(R^3)_{xx}\)，且 \(R_{xx}\ll N^{o(1)}gH\)。列重复取 \(K^*K\)，三次迹相同。容斥中按不重复的无序指标对列条件，任意两个不同条件独立，故多重交至多 \(O(H^6)\)，其中全偶重数者至多 \(O(H^5)\)。余者以一维界及 \(p>4H^2\) 即够。原稿 (2) 的两式由此成立。
