# Ji-Lab · HLB 第二轮报告

## 结论

**未闭合。** 使用任务书允许的 Dirichlet GRH（含 RH），本轮得到的全模数上界是，对每个固定 \(1/2<\beta<1,\ \varepsilon>0\)，每个充分大偶数 \(N\)，记 \(L=\log N\)，有
\[
 \sum_{\substack{2\le q\le N^\beta\\(q,N)=1}}
 \log q\ \max_{0\le y<N}
 \left|\sum_{\substack{1\le n\le y\\q\mid N-n}}\Lambda(n)\mu(N-n)\right|
 \ll_{\beta,\varepsilon} N L^{3/2+\varepsilon}.                         \tag{R2}
\]
第一轮的直接上界为 \(O_\beta(NL^2)\)。改进来自在**逐模绝对值内**使用真实符号。不能将 (R2) 的对数收益视为达到了 \(o(N)\)。本轮也给出对第一轮 (B) 的更窄等价断点，以及在该断点内部逐项取模的双边估计。所有断点均保留在同一个 \(N\) 上。

以下各项的“已证”表示附有推导，含明确标出的 GRH 输入。本报告是一份研究证明稿。两份 2026 年预印本用于方法启发，未把其未经发表的定理或额外假设当作已证输入。各补证按文件名和公式号定位。

## 1. 从第一轮到本轮的证明链

### 1.1 已证，第一轮归约

写 \(Q=N^\beta,\ k=N-n=qd\)，只需平方自由且与 \(N\) 互素的 \(q\)。记
\[
 S_q=\sum_{q\mid k}\Lambda(n)\mu(k),\quad
 H_D(n)=\sum_{a\mid n,\ a\le D}\mu(a),\quad
 B_q=\sum_{q\mid k,\ n\in\mathcal C}H_D(n)\log n\,\mu(k),
 \quad \|A\|=\sum_{2\le q\le Q,(q,N)=1}\log q\,|A_q|.
\]
内变量均为 \(1\le n<N\)。取 \(D=N^{1/2-\delta}\)，
\(J_s=\lceil C_s\log L/\log\log L\rceil,\ z=N^{\delta/(4J_s)}\)，其中 \(C_s\) 固定且足够大。
\(\mathcal C\) 限 \(N/L^{400}<n<N\) 的平方自由合数，所有素因子在 \((z,N/D]\)。第一轮由短除数估计 (I) 和 (III)–(IV) 的带符号证明得到
\[
 \|S+B\|\ll NL^{-10}.
\]
固定 \(p=P^-(n)\) 后，\(H_D(n)=\sum_{ab=n/p,\ a\le D<pa}\mu(a)\)。故目标确为第一轮 (B) 的均衡相关和。第一轮 (IX) 还允许只估 \(X<q\le Q,\ X=N^{\xi/\log\log\log N}\)，\(\xi>0\) 充分小。只对完整端点使用这次反演。

### 1.2 已证，标记余因子的消去

详见 HLB_R2_determinant.md §§1–10 和 HLB_R2_max.md。固定 \(0<c<1/2\)，取 \(0<\sigma<\theta<1/2\) 与固定 \(b\ge2\)，使
\[
 c_0=(\theta-\sigma)\log b/\log(8b)>c.
\]
取 \(w_1=L^\sigma,\ w_{j+1}=8b w_j\)，保留 \(b w_j\le L^\theta\) 的带。每带为
\(\mathcal P_j=\{e^{w_j}<p\le e^{bw_j}:p\text{ 素},\ p\nmid N\}\)。
称 \(M(d)=1\) 当且仅当 \(d\) 至少在 \(K\) 个不同带有素因子，\(K\) 充分大且固定。设 \(U=1-M\)。给 \(S_q,B_q\) 加方括号表示插入括号内的 \(d\) 权。则
\[
 \|S[M]\|+\|B[M]\|\ll NL^{-10}.
\]
对 \(S\) 可任取对数精度并相应增大 \(K\)。证明要点如下。

1. 粗糙限制和 Vaughan 恒等式留下 \(mn+ah=N\)。\(a\) 是从 \(d\) 命中的 \(K\) 个带各抽出一枚素数之积。因 \(\mu(ah)=(-1)^K\mu(h)\) 于 \((a,h)=1\)，全部模数对偶符号进入同一个 \(W(h)\)，模不超过 \(\tau(h)\)。不互素的误差由带素数平方整除的稀疏性控制。
2. 行列式补证 (3) 给出上述双线性和的任意对数精度。对 \(h\) 作 Cauchy 后的等式为 \(b'mn-ars=N(b'-a)\)。比较核用模 \(Nk'\) 的特征正交、短多项式高矩和粗糙 \(\mu\) 的 GRH 界，\(k'\) 是比较核小弧的分母。差核用模 \(N\) 的循环直线格、短素数列表对称化与张量矩。该文 (10) 对大小为 \(N\) 的位移直接证明原始根分布，(12)–(15) 逐条路径转移矩界。小维数只在各直线类内使用。参数满足 \(2\theta+3\kappa<1\)，保证所需路径复杂度为 \(N^{o(1)}\)。
3. 未命中部分在 \(d\) 上回避倒数质量 \(c_0\log L+O_K(1)\) 的素数。用两个禁类的上界筛并求和，得到对任意模数子集 \(\mathcal D\) 的强形式
\[
 \sum_{q\in\mathcal D}|S_q|
 \ll_{A,\beta,c}NL^{-c}\sum_{q\in\mathcal D}\frac1{\varphi(q)}+NL^{-A}.   \tag{1}
\]
\(B_q\) 也满足此式，固定截断时可取 \(A\le10\)。独立端点由 \(ah\ge N-y_q\) 的半整数 Perron 分离处理。对 \(d\) 还允许统一乘 \(\chi(d)d^{it}\)，其模数和高度为 \(N\) 的固定次幂以内。取 \(c\) 逼近 \(1/2\)，即得 (R2)。

### 1.3 引用及已证，按 \(n\) 的素因子个数分支

以下取 \(\beta=0.5001,\ \delta=10^{-5}\)。详见 HLB_R2_dispersion.md 和 HLB_R2_joint.md。令 \(F_\pm(n)=1_{n\in\mathcal C,\ \mu(n)=\pm1}H_D(n)\log n\)，相应的和记 \(B_q^\pm\)。平方自由时
\[
 1_{\mu(n)=1}H_D(n)=-\tfrac12\sum_{a\mid n,\ D<a<n/D}\mu(a)
 \qquad(n\in\mathcal C).
\]
令 \(P(d)\) 表示 \(d\) 有一个 \(L^{K_0}<p\le z,\ p\nmid N\) 的素因子，\(K_0\) 固定且充分大。\(V=1-P\)。抽出这枚 \(p\)，用反射位移色散估计，证明
\[
 \|B^+[P]\|+\|B^+[M]\|+\|B^-[M]\|\ll NL^{-10}.                        \tag{2}
\]
这里交集另证，不能从子集关系推断有符号和小。单独的第一项可把 \(z\) 提高到 \(N^{0.01}\)。双禁类筛给出整个偶数分支
\(\|B^+[1]\|\ll NL(\log L)^6\)。

非零频率引用 Bettin–Chandee 已发表的定理 1，精确特例及参数检查在色散补证 §1、§2.3。素数 \(p\le N^{0.01}\)，模数 \(r\le N^{0.501}\)，位移相位含 \(hN(p_2-p_1)\)。保留定理中的位移损失后，非零频总计 \(O(P_0^2 N^{0.988})\)，小于所需的 \(M_0P_0^2 L^{-A}\)，其中 \(M_0P_0\ge NL^{-C}\)，\(P_0\le N^{0.01}\) 是短素数的尺度。零频由小模素数分布和长除数壳的 \(\mu(a)\) 尾界消去。

### 1.4 已证，进一步收缩

由 (2)，可将 \(B_q\) 换成 \(B_q^{\rm rem}=B_q^+[V]+B_q^-[U]\)，带权误差 \(O(NL^{-10})\)。联合补证 (J3) 再将 \(d=s t\)，其中 \(s\) 是全部不超过 \(z\) 的素因子的乘积（含重数），令 \(h=qs,\ Y=N^{5\delta/2}\)，仅保留 \(s\le Y,\ t>Y^2\)。按照 \(n\) 是否有一个在 \((z,N^{0.01}]\) 中不整除 \(N\) 的素因子分为 \(i=1,0\)。令 \(W_1=N^{0.5008},\ W_0=\sqrt N/Y^4\)，把 \(\mu(k)\) 换成
\[
 \mu(h)\mu^2(ht)\left(\mu(t)+1_{h\le W_i/Y}
  \sum_{r\mid t,\ r\le\min(W_i/h,\sqrt t)}(\mu*\mu)(r)\right).
\]
这一替换是在求和后成立，由色散补证 (G) 控制误差。若 \(h\le W_i/Y\) 而 \(p\mid t\) 满足 \(p>\max(\sqrt t,ht/W_i)\)，括号变成 \(\mu(t)+\mu(t/p)=0\)。在 \(i=1\) 支排除全部素数 \(t\)，若 \(h\le N^{0.0016}\) 还排除半素数。在 \(i=0\) 支，除可忽略的非互素项外 \(\omega(n)\le99\)，且 \(P^+(t)\le\sqrt N\,Y^5\)。替换后的精确和为联合补证的 \(C_q\)，仍有 \(\|B-C\|\ll NL^{-10}\)。

## 2. 第一个断点及距离

**断点。** 令 \(m(d)\) 为 \(d\) 命中的带数。对上述固定参数及每个充分大偶数，需要
\[
 \boxed{\displaystyle
 \sum_{\substack{X<q\le Q\\(q,N)=1}}
 \log q\left|
 \sum_{\substack{n\in\mathcal C\\q\mid N-n}}
 H_D(n)\log n\,\mu(N-n)
 \left(1_{\mu(n)=1}V(d)+1_{\mu(n)=-1}1_{m(d)<K}\right)
 \right|=o(N).
 }                                                                     \tag{3}
\]
等价地用 §1.4 的 \(C_q\) 作内和。这是对所选 \(\beta=0.5001\) 的等价条件。只做第 1.2 步时，对任意固定 \(\beta\in(1/2,1)\) 可统用 \(U(d)\) 作内层限制，仍为等价条件。各分支之间还允许相消。

目前只得 \(O_\varepsilon(N L^{3/2+\varepsilon})\)。对固定带系统，HLB_R2_residual.md (A1)–(A2) 证明，将 §1.4 的 \(C_q\) 中每个 \(t\) 的项取模后总量恰为
\(N L^{2-c_0+o(1)}\)。下界在 \(N^{0.49989}<q\le N^{0.49993}\) 内已实现，使用 \(n=p_1p_2p_3\) 三个大素因子，\(H_D=-2,\ i=0,\ h>W_0/Y\)。这说明只用剩余支撑的稀疏性达不到目标。

另一方面，行列式补证 §11 在任意固定 \(1/2<\alpha<\beta<1\) 上给出了素数侧 \(U(d)=1\) 的逐项绝对质量的渐近式。在 \(N^\alpha<q\le N^\beta\) 去掉 \(\mu(q)\) 后，\(\mu(d)=\pm1\) 两种质量的**总差**是 \(O_A(NL^{-A})\)，两边各占总量的 \(1/2+o(1)\)。这只在保留模数间抵消时成立。第一轮 (VIII) 还说明，原目标要求逐偶数加权 Goldbach 渐近式的绝对误差 \(o(N)\)。

进一步，HLB_R2_residual.md §6 (A6)–(A7) 给出未标记素数侧全范围的质量渐近式。若用各模数正负质量之和乘 \(\log q\) 归一化得到概率 \(\pi_q\)，令 \(\delta_q\) 为该模数上正负质量的差除以和，则精确缺口是
\[
 \sum_q\pi_q|\delta_q|=o\!\left(\frac N{\varphi(N)}
               \frac{L^{c_0-2}}{(\log L)^{K-1}}\right).
\]

## 3. 其余独立成果

1. **已证，模数子族。** HLB_R2_joint.md (J7) 给出每个二进段内 \(\omega(q)\le \rho\log L\) 的全部模数的带权逐模绝对值和 \(\ll NL^{-\eta}\)，其中 \(\rho(1-\log\rho)<1/2,\ 0<\rho<1\)，例如 \(\rho=0.18\)，\(\eta>0\)。由 (Y1) 也允许逐模最大端点。没有把所有二进段的代价消掉。
2. **已证，模数的符号。** HLB_R2_rank.md (R1)–(R5) 在 \(q=ar\) 上给出切割范数估计，\(a\) 来自 \(K\) 个带。若对偶符号在相应矩阵上有模至多一且秩至多 \(L^C\) 的延拓，有标记 \(q\) 的和达到充分精度。此类符号全和 \(\ll_\varepsilon NL^{1+\varepsilon}\)。任意逐模最优符号没有已知的这种延拓。
3. **已证，频率。** HLB_R2_Fourier.md (1)、(13) 在 (B) 的 Fourier 积分中消去了全部 \(r\le\sqrt N/L^H\)、半径 \(2/(r\sqrt N)\) 的既约有理弧，并可并入任意固定 \(C_0>0\) 的所有 \(r\le N^{C_0}\)、半径 \(1/(r^2L^{4H})\) 的弧。误差为任意对数精度，\(H\) 随精度选择。余下频率有逼近分母 \(\sqrt N/L^H<r\le\sqrt N\)。原弧并的测度趋于零，补集仍占几乎全圆。这里对原 (B) 独立分解，没有在 (3) 已换权后再套用该结论。
4. **已证，工具的局限。** HLB_R2_model.md (M1)–(M6) 在 \(N=2^j\) 构造保留真实 \(\mu(k)\) 的对照权。非负粗筛模型通过分离变量和有标记检验，逐模总量仍可 \(\gg NL^{3/2}\)。用短除数多项式逼近标签后，扰动在所有等差数列的每个前缀上为 \(O_\varepsilon(N^{1/2+\varepsilon})\)。加到 \(\Lambda\) 上的版本保留普通素数分布的平方根误差，但权可为负。没有将模型当作真实素数结果，也没有否定原目标。

5. **已证，双侧粗糙的必要条件。** HLB_R2_dual.md (D1)–(D4) 将第一轮 §5.5 的必要条件进一步收缩。对 \(h\le N^{10^{-5}}\)，在 \(h\mid q\) 的 \(\mu(q)\log(q/h)\) 方向可要求 \(q/h\) 和 \(d\) 同时无 \(\le z\) 的素因子，仍以 \(h\) 上的总误差 \(O(NL^{-10})\) 给出 \(G_h-N\mathfrak S(Nh)/h\)。对于 \(h=1\) 的这个方向，收缩后在素数权上逐项取绝对值只需 \(O(N(\log L)^3)\)。这里依赖 \(\mu(q)\) 的特殊符号，不能给出任意逐模符号的同一归约。

## 4. 文献核对

- [Bettin–Chandee，Trilinear forms with Kloosterman fractions，定理 1](https://arxiv.org/pdf/1502.00769#page=2) 的公开论文版已打开。[书目信息](https://colab.ws/articles/10.1016%2Fj.aim.2018.01.026) 已打开，刊于 Advances in Mathematics 328 (2018), 1234–1262。未打开出版商全文。色散补证给出所引用的完整特例及范围。
- [Ernvall-Hytönen–Palojärvi，定理 3](https://arxiv.org/pdf/2003.01925#page=2) 用于 GRH 下普通等差数列分布。亦可自证，见第一轮 §§1.1、5.1。把该处圆盘缩进量取为 \(1/L\)，用 Cauchy 导数界即得色散补证所需的固定对数幂损失，详见 Fourier 补证 §2.1。
- [Hughes，Two-point Chowla and multiplicative functions at shifted primes](https://arxiv.org/pdf/2612.15815#page=23) 与 [Aquila，Möbius and Liouville on prime complements in arithmetic progressions](https://hexagonmath.org/pdf/2612.00985v1#page=1) 的有关章节已打开。Hughes 的固定仿射形式不能直接覆盖本题的变动反射位移。Aquila 定理 A (J) 所列的附加条件也没有直接使用。行列式补证独立给出适配本题所需的证明，标明了方法来源，不作首创性声明。
- [Fouvry–Radziwiłł，Level of distribution of unbalanced convolutions](https://arxiv.org/pdf/1811.08672#page=7) 用于方法比较，未套用其有位移限制的定理。Huang–Li 与 Moya 不作为本轮输入。第一轮已注明 Moya 只打开记录页，未取得附件全文。

## 5. 有限核验与文件索引

使用内存中的 Python 程序核对除数配对、全除数与尾项、卷积消去、带选择重数、色散相位互反、格基坐标，依次通过 50011、108500、41019、4566、91658、107400 次等式检查。前四组使用不超过 2500 的整数，全除数检查用素因子之和代替对数以精确测试可加性。有限检查只用于排错。未保存程序或数据文件。

第一轮 HLB_report.md 保持原样。第二轮主报告 HLB_R2_report.md，补证为 HLB_R2_determinant.md、HLB_R2_max.md、HLB_R2_dispersion.md、HLB_R2_joint.md、HLB_R2_residual.md、HLB_R2_rank.md、HLB_R2_Fourier.md、HLB_R2_model.md、HLB_R2_dual.md。建议先读主报告第 2 节与联合补证，再核行列式补证 (3) 和色散补证 (D)。
