### 前置诊断：为何“线性局部化”与“黑箱三元”必是平均冒充逐点

记素数指数和 $S(\alpha)=\sum_{m<N/2} w(m)e(\alpha m)$，粗补数 Möbius 指数和 $M_z(\alpha)=\sum_{N/2<r<N}\mu(r)R_z(r)e(\alpha r)$（其中 $R_z(r)=\mathbf{1}_{P^-(r)>z}$，$z=\exp(0.35 L^{4/5})$），以及合并块对应的 $M_{H,z}(\alpha)=\sum_{N/2<r<N}\mu(r)R_z(r)H(r)e(\alpha r)$。对任意偶数 $n$，定义
$$B_{0,z}(n):=\frac12\sum_{m<N/2}w(m)\mu(n-m)R_z(n-m)=\frac12\int_0^1 S(\alpha)M_z(\alpha)e(-n\alpha)\,d\alpha,$$
类似定义分块 $B_{j,z}(n)$ 与合并和 $B_z(n)=\sum_j B_{j,z}(n)$。再定义素数卷积算子 $(Tf)(n):=\sum_{p<n}w(p)f(n-p)$，则经典三元哥德巴赫为 $(T^2 w)(M)$，粗补数三元关联为 $(T^2\mu_z)(M)$（$\mu_z=\mu R_z$），而我们的逐点目标为 $|B_{0,z}(N)|$ 或 $|B_z(N)|$。

在构造有效方案前，先锚定三条**精确障碍**，以界定“真局部化”与“平均冒充逐点”的边界：

1. **黑箱三元不变性**：在 GRH 下，令 $\sigma=1-a/\log z$（$a=\frac{1}{10}\log L$），由 $F_z(s,\chi)=L(s,\chi)^{-1}\prod_{p\le z}(1-\chi(p)p^{-s})^{-1}$ 及 Littlewood 界 $|\log L(\sigma+it,\chi)|\ll L^{2-2\sigma}/\log L=O(1)$，配合合数粗数均有因子 $\in(z,N^{1/2}]$ 的 Type II 劣弧界，可得**全域（主弧+劣弧）超对数上界**
   $$\sup_{\alpha\in\mathbb{R}/\mathbb{Z}}|M_z(\alpha,\psi)|\ll N\exp(-c L^{1/5}\log L)\qquad\bigl(q\le \exp(c_1 L^{1/5}\log L)\bigr).\tag{A}$$
   由此立得，只要模型权满足 $\|S_{\mathrm{mod}}\|_2^2\ll NL^{O(1)}$，便自动有 $|(T_{\mathrm{mod}}^2\mu_z)(M)|\le \|M_z\|_\infty \|S_{\mathrm{mod}}\|_2^2\ll N^2\exp(-c'L^{1/5}\log L)$。事实上，**U 模型、筛化 $1+\lambda$、反射权、HA2 全部满足经典三元哥德巴赫 $R_3(M)\sim \mathfrak{S}_3(M)M^2/2$ 与粗数三元相消 $(T_{\mathrm{mod}}^2\mu_z)(M)\ll N^2\exp(-c'L^{1/5}\log L)$**。因此任何把三元哥德巴赫当“黑箱”用的论证均无法区分真素数与上述试金石。
2. **线性核局部化的傅里叶不确定性**：若试图用线性核 $K(\alpha)=\sum_h c_h e(\alpha h)$ 局部化三元平均，写成 $\sum_h c_h B_{0,z}(N+h)=\frac12\int_0^1 S(\alpha)M_z(\alpha)K(\alpha)e(-N\alpha)\,d\alpha$，则 $c_0=\int_{\mathfrak{M}}K+\int_{\mathfrak{m}}K$。要借劣弧压制得到节省，必迫使 $K$ 把绝大部分 $L^1$ 质量集中于测度 $o(1)$ 的主弧 $\mathfrak{M}$；此时物理空间中 $h\neq 0$ 的非对角和必然精确抵消 $c_0 B_{0,z}(N)$——而且在 U 与 HA2 上同样成立（例如 HA2 在 $n=N$ 处有峰 $cN/\sqrt{L}$，而 $|M_z|^2$ 在 $\mathfrak{M}$ 上几乎为零，恰迫使非对角移位关联抵消该峰）。此外，$\int_0^1|S(\alpha)M_z(\alpha)|\,d\alpha\asymp N L^{1/10}=M L^{11/10}\gg M$，封死了对二元积分内部直接取绝对值的路。
3. **为何非负高阶矩局部化不是“平均冒充逐点”**：对 $R_2(N)$ 本身，目标是证**正主项的下界**，且 $\mathbb{E}[R_2(n)^2]\asymp M^2$，对邻域或同余类求和只会把量级放大 $H$ 倍，无法回推单点。但在粗补数归约中，$B_{0,z}(n)$ 与 $B_z(n)$ 是**零均值符号涨落**，我们要证的是**上界** $|B_{j,z}(N)|\le \varepsilon_j M$。典型 $n$ 的均方仅
   $$\mathbb{E}[|B_{0,z}(n)|^2]=\frac{1}{4N}\|S\|_2^2\|M_z\|_2^2\asymp N L^{1/5}\ll M^2\asymp N^2 L^{-2},$$
   存在高达 **$N/L^{11/5}$ 的稀疏盈余**！借助平方/四次方的**非负性丢项**，把三元/均方外层平均局部化到含 $N$ 的稀疏集（或直接取全域四阶矩），所得上界对固定 $N$ 具有**严格单向的逐点逻辑蕴含**，并且会把 U、$1+\lambda$、反射权、双端着色、星形模型与 HA2 在 $n=N$ 处的奇异峰完整暴露出来。

下面给出两个紧密互补的方案（均不涉及“标记+未标记取绝对值”）。

---

### 想法 1：粗补数零均值盈余下的素数模 $q\sim Q$ 二阶矩局部化与 Jacobi-特征扭曲输入

#### 1. 一句话
利用粗补数符号和的 $N/L^{11/5}$ 稀疏盈余，以“第三个素数”作为模数 $q\sim Q\asymp L^{11/5+\delta}\ll z$ 构造非负同余二阶矩上界，把固定 $N$ 的逐点估计严格归约为 Jacobi 和加权的 Dirichlet 特征扭曲四变量相关 $I_q(\chi,\psi)$，并借 $q\le z$ 的自动互素性、GRH 对角湮灭与真 $\Lambda$ 的全域 Vaughan 分解提取奇偶性相消。

#### 2. 入场表五项

- **打哪个缺口（与 $D_z\le M/2$ 的蕴含方向）**：
  对合并和 $B_z(n)=\sum_j B_{j,z}(n)$（以及首块 $B_{0,z}(n)$ 和各分块 $B_{j,z}(n)$），由非负性有严格逐点蕴含
  $$|B_{j,z}(N)|^2\le \mathcal{M}_{Q,j}(N):=\frac{1}{\pi^*(Q)}\sum_{\substack{q\sim Q,\,q\text{ 素}\\ q\nmid N}}\sum_{\substack{n\le 2N\\ n\equiv N\pmod q}}|B_{j,z}(n)|^2\qquad\Bigl(\pi^*(Q)=\sum_{\substack{q\sim Q\\ q\nmid N}}1\Bigr).\tag{1}$$
  - 对合并和：$\mathcal{M}_Q(N)\le M^2/4\implies \bigl|\sum_j B_{j,z}(N)\bigr|\le M/2$（直接打目标 (2)）；
  - 对分块和：若对每个 $j$（共 $J\ll L$ 块）取 $Q=L^{4+\delta}$ 证 $\sum_j \mathcal{M}_{Q,j}(N)^{1/2}\le M/2$，则直接蕴含 $D_z=\sum_j |B_{j,z}(N)|\le M/2$。

- **奇偶性信息从哪来（具体数学对象，及为何不被 HA2 保留）**：
  - **具体对象**：当 $q\sim Q\ll z=\exp(0.35 L^{4/5})$ 时，所有粗补数 $r$（$P^-(r)>z$）及分块因子 $d,b$ **自动满足 $(r,q)=(d,q)=(b,q)=1$（零例外项）**。将同余 $n\equiv N\pmod q$ 做加性-乘性特征展开（对 $B_{0,z}$ 写出，分块 $B_{j,z}$ 只需把 $M_z$ 换为 $M_{j,z}$）：
    $$\sum_{\substack{n\le 2N\\ n\equiv N\pmod q}}|B_{0,z}(n)|^2=\frac{1}{4q}\int_0^1 |S(\alpha)|^2|M_z(\alpha)|^2\,d\alpha+\frac{1}{4q\phi(q)^2}\sum_{\chi,\psi\bmod q} c_q(\chi,\psi;N)\, I_q(\chi,\psi),\tag{2}$$
    其中 $c_q(\chi,\psi;N):=\tau(\chi)\tau(\psi)\tau(\bar\chi\bar\psi)(\chi\psi)(-N)$（当 $\chi,\psi,\chi\psi\neq\chi_0$ 时为模长 $q^{3/2}$ 的归一化 Jacobi 和乘 $(\chi\psi)(-N)$），而核心对象为特征扭曲四变量相关
    $$I_q(\chi,\psi):=\int_0^1 S(\alpha)\overline{S(\alpha,\chi)}M_z(\alpha)\overline{M_z(\alpha,\psi)}\,d\alpha=\sum_{p_1+r_1=p_2+r_2}w(p_1)w(p_2)\overline{\chi(p_2)}\mu_z(r_1)\mu_z(r_2)\overline{\psi(r_2)}.\tag{3}$$
    奇偶性输入来自三者的协同：（i）GRH 对 $L(s,\chi),L(s,\psi)$ 给出 $I_q(\chi,\psi)$ 对角项 $p_1=p_2,r_1=r_2$ 的彻底湮灭与全域界 (A)；（ii）真 $\Lambda=\mu*\log$ 的全域 Vaughan 分解下 $\chi(ab)=\chi(a)\chi(b)$ 的完全积性；（iii）真 $\mu_z$ 上 $\psi(db)=\psi(d)\psi(b)$ 的积性及 $q\sim Q$ 外层平均下的 Jacobi 相位非相干性。
  - **为何不被 HA2 保留**：HA2 的等效素数端权 $\tilde w_{\mathrm{HA2}}(m)=V(z)^{-1}R_z(m)(1+\mu_z(N-m))$ 显式依赖固定点 $N-m$，既破坏了 $m$ 上独立的 Vaughan 全局分解，又在傅里叶空间携带锁相回声 $\Delta_{\mathrm{HA2}}(\alpha)\approx\mathfrak{S}(N)\overline{M_z(\alpha)}e(N\alpha)$。在 (2) 中，该回声使 $I_q^{\mathrm{HA2}}(\chi,\psi)$ 在每对 $(\chi,\psi)$ 上都产生与 $c_q(\chi,\psi;N)$ 精确共轭的项 $\overline{c_q(\chi,\psi;N)}\cdot cN^2/L$，导致 (2) 的非对角和相干累加至 $\asymp N^2/L\gg M^2$。

- **在六个试金石上各在哪一步失效**（对应下文骨架步骤）：
  1. **U 模型**：第 5 步失效（$2\mathbf{1}_U\log$ 无 $\Lambda=\mu*\log$ 的全域 Vaughan 分解）；且缺失的 Goldbach 素数对 $u+p'=N$ 在第 6 步产生与 $c_q(\chi,\psi;N)$ 共轭的相干项 $\overline{c_q}\cdot cM^2$，迫使 $\mathcal{M}_Q^{(U)}(N)\ge |B_{0,z}^{(U)}(N)|^2\asymp M^2/4$。
  2. **Selberg 假素数 $1+\lambda$**：施加于补数权 $w(N-r)(1+\lambda(r))$ 时，$(1+\lambda(r))\mu_z(r)=\mu_z(r)+\mu^2(r)R_z(r)$，在第 3 步即刻失效（$M_z(0)\asymp N/\log z$，主弧超对数消失 (A) 崩溃，且 $\mathcal{M}_Q(N)\ge |B_{0,z}(N)|^2\asymp M^2 L^{2/5}$）。
  3. **反射权 $1-\lambda(m)\lambda(N-m)$**：把 $m$ 与 $N-m$ 直接耦合，在第 5 步破坏 $S(\alpha,\chi)$ 关于独立变量 $m$ 的 Vaughan 分解，并在第 6 步因 $e(N\alpha)$ 锁相造成 Jacobi 特征和相干叠加而失效。
  4. **双端着色影子**：$\nu_c=\mu^2-(1+\chi_U)(\mu^2-\mu)$ 同时在第 3 步失效（$\chi_U$ 并非小导子 Dirichlet 特征，GRH 不控制 $L(s,\chi_U\psi)$ 的零点与 (A)）和第 5 步失效（素数端为 $U$，无 Vaughan 分解），第 6 步被迫 $\ge (3M/4)^2$。
  5. **星形加权模型**：沿 $p+kq=N$ 偏置素数权，使 $w_{\mathrm{star}}(m)$ 显式依赖 $N-m$ 的因子分解。对**分块版** $\sum_j\mathcal{M}_{Q,j}(N)^{1/2}\le M/2$，它在第 5 步破坏了 $w$ 的独立 Vaughan 分解，并在第 6 步于受偏置块 $j$ 上产生 $n=N$ 相干峰而失效。（注：对合并和 $|\sum_j B_{j,z}(N)|$，星形模型本身只改变配对数 $O(L^2)$，并不使合并和失效，这与该模型性质自洽。）
  6. **HA2**：在第 5 步失效（$a_{N-m}$ 无 $m$ 上独立 Vaughan 分解），并在第 6 步因回声 $\Delta_{\mathrm{HA2}}(\alpha)$ 与所有 Jacobi 系数相干共振，迫使 $\mathcal{M}_Q^{\mathrm{HA2}}(N)\asymp N^2/L\gg M^2$。

- **阳性对照**：
  - 取 $Q=1$（不局部化）时，第 3 步的 GRH 界 (A) 与 Hardy–Littlewood 劣弧界 $\sup_{\mathfrak{m}}|S(\alpha)|\ll N^{3/4}L^2$ 立即重现粗补数上的三元相消 $(T^2\mu_z)(M)\ll N^2\exp(-c'L^{1/5}\log L)$ 以及均方界 $\sum_{n\le 2N}|B_{0,z}(n)|^2\ll N^{5/2}L^{16/5}$，由此推得“几乎所有偶数满足 $|B_{0,z}(n)|\le M/2$”，例外集 $\ll N^{1/2}L^{26/5}$（重现 GRH 下 Hardy–Littlewood 1924 / Montgomery–Vaughan 1975 级别的二元哥德巴赫例外集界）。

- **首个可检验目标（成功与失败信号，对照值）**：
  - **数值预检（已在 $N=10^5, 1.5\cdot 10^5$ 完成，并用 $N=400, z=13, q=11$ 核验恒等式 (2) 两端相等至 $10^{-8}$）**：在 $N=10^5$（$3\nmid N, L=11.513, z=11, M=7645.6, Q\in[613,661]$）上实测 $\mathcal{M}_Q(N)^{1/2}/M$ 与对照 $\mathrm{RMS}/M$：

    | 模型 | $\|B_{0,z}(N)\|/M$ | 典型 $\mathrm{RMS}/M$ | $\mathcal{M}_Q(N)^{1/2}/M$ | 短窗 $\mathrm{SW2}^{1/2}/M$ |
    |---|---:|---:|---:|---:|
    | 真素数 | $0.0029$ | $0.0623$ | **$0.4882$** | **$0.2735$** |
    | U 模型 | $0.6077$ | $0.0641$ | $0.7882$ | $0.6783$ |
    | Selberg $1+\lambda$ | $1.1948$ | $0.0633$ | $1.3103$ | $1.2360$ |
    | HA2（同 $z$） | $1.1733$ | **$0.0504$** | **$1.2577$** | **$1.2010$** |

    注意 HA2 的典型 $\mathrm{RMS}/M=0.0504$ **反而低于真素数**（印证未局部化均值对 HA2 完全失明），而 $\mathcal{M}_Q(N)^{1/2}/M$ 已在 $N=10^5$ 将真素数压入 $<0.5$ 并与 U/HA2 拉开 $1.6$–$2.6$ 倍差距（在 $N=1.5\cdot 10^5$ 真素数进一步降至 $0.236$，U 为 $0.744$，HA2 为 $1.234$）。
  - **首个理论可检验目标**：（a）在 GRH 下先攻破 $a=0$ 项的混杂四阶均方锐界 $\int_0^1|S(\alpha)|^2|M_z(\alpha)|^2 d\alpha\ll N^2 L^{O(1)}$（从 $N^{5/2}$ 降至 $N^2$）；（b）对固定 $q\sim L^3$，检验非对角 Jacobi 和 $\mathcal{J}_q(N):=\frac{1}{4q\phi(q)^2}\sum_{\chi,\psi}^* c_q(\chi,\psi;N)I_q(\chi,\psi)$ 在 $N\in[10^5,10^7]$ 上是否按 $|\mathcal{J}_q(N)|/M^2\ll L^{-2/5}$（成功信号：真素数趋零，U/HA2 保持 $\ge 0.25$ / $\ge 1.0$）；理论失败信号：若对 $I_q^{\mathrm{II}}(\chi,\psi)$ 施加 Vaughan+Cauchy 后在 $q$-平均下仍无法消去 $n_1=n_2=N$ 项所退化的固定 $N$ 移位乘积 Chowla 关联。

#### 3. 论证骨架（6 步）

1. **[已知，初等正性]** 由 $|B_{0,z}(n)|^2\ge 0$ 建立 (1)，并注记对任意 $Q\gg L^{11/5+\delta}$（保守对合并和 $B_z$ 取 $Q\gg L^{14/5+\delta}$，因 $\sum_{r\le N}R_z(r)H(r)^2\le\sum R_z(r)\tau(r)^2\asymp N L^{-1/5}$），$n\neq N$ 的期望总贡献为 $O(N^2 L^{1/5}/Q)=o(M^2)$。
2. **[已知，有限群特征正交性；本任务已数值精确核验]** 对 $q\sim Q\ll z$，所有粗补数自动与 $q$ 互素，用 $e(ax/q)=\phi(q)^{-1}\sum_{\chi\bmod q}\tau(\chi)\bar\chi(a)\bar\chi(x)$ 及 $\sum_{a=1}^{q-1}e(-aN/q)\overline{(\chi\psi)(a)}=(\chi\psi)(-N)\tau(\bar\chi\bar\psi)$（$q\nmid N$），精确导出 (2)–(3)（$p=q$ 的单项贡献 $O((\log q)^2)=O(L^2)$ 可忽略）。
3. **[已知，GRH + Littlewood/Titchmarsh + 粗数 Type II 指数和]** 在 GRH 下对所有 $q\le\exp(c_1 L^{1/5}\log L)$ 与特征 $\psi\bmod q$ 证全域界 (A)；对 $I_q(\chi,\psi)$（$\chi,\psi\neq\chi_0$），其对角项 $p_1=p_2,r_1=r_2$ 为 $\bigl(\sum_p(\log p)^2\bar\chi(p)\bigr)\bigl(\sum_r\mu^2(r)R_z(r)\bar\psi(r)\bigr)$，在 GRH 下被压至 $O(N^{3/2}\exp(-cL^{1/5}\log L))$。
4. **[新，需证 —— 次脆弱步（与 $Q$ 存在权衡）]** 控制 $a=0$ 项 $\frac{1}{4Q}\int_0^1|S(\alpha)|^2|M_z(\alpha)|^2\,d\alpha\le M^2/8$。
   - 若取小模数 $Q\asymp L^{11/5+\delta}\ll z$，需将混杂均方从当前 GRH 界 $N^{5/2}L^{16/5}$ 改进至 $N^2 L^{1/5+\delta/2}$；
   - 若改取大模数 $Q\asymp N^{1/2}L^6$（此时 $q\mid r$ 例外集占比仅 $1/q\ll N^{-1/2}$），则当前 GRH 界已直接给出 $a=0$ 项 $\ll N^2 L^{-14/5}=o(M^2)$，彻底绕开本步，但代价是把压力全部转入第 6 步的 $Q$ 长度。
5. **[已知，Vaughan 1977]** 在 $I_q(\chi,\psi)$ 中对 $S(\alpha)$ 和 $\overline{S(\alpha,\chi)}$ 施加全域 Vaughan 分解 $\Lambda=\Lambda_{\mathrm{I}}+\Lambda_{\mathrm{II}}$（截断 $U,V$）。Type I 部分在傅里叶空间局部化于分母 $\le UV$ 的主弧，结合第 3 步的 (A)，其贡献被压至 $O(N^2\exp(-c'L^{1/5}\log L))$。
6. **[猜测 / 新，需证 —— 最脆弱的一步]** 对 Type II 部分 $I_q^{\mathrm{II}}(\chi,\psi)$，在 Jacobi 权重 $c_q(\chi,\psi;N)$ 与 $q\sim Q$ 外层平均下证明非平凡相消：
   $$\frac{1}{\pi^*(Q)}\sum_{\substack{q\sim Q\\ q\nmid N}}\frac{1}{4q\phi(q)^2}\sum_{\chi,\psi\bmod q}^* c_q(\chi,\psi;N)\,I_q^{\mathrm{II}}(\chi,\psi)\le \frac{M^2}{8}.\tag{4}$$
   *脆弱性剖析*：若在 $I_q(\chi,\psi)$ 内部取绝对值，$\int_0^1|S(\alpha)S(\alpha,\chi)M_z(\alpha)M_z(\alpha,\psi)|\,d\alpha\asymp N^2 L^{1/5}$；再对 $(\chi,\psi)$ 逐项取绝对值（共 $\sim q^2$ 对，每项权重 $|c_q|/(q\phi(q)^2)\asymp q^{-3/2}$），总和高达 $Q^{1/2}N^2 L^{1/5}$，比目标 $M^2\asymp N^2/L^2$ 大 $Q^{1/2}L^{11/5}$ 倍。此外，若仅在 $m_1=ab$ 上做 Vaughan+Cauchy 而不解耦另一端 $B_{0,z}(n)$，展开平方后的 $n_1=n_2=N$ 项会退化为固定 $N$ 上的移位乘积 Chowla 问题 $\sum_{a}\mu_z(N-ab_1)\mu_z(N-ab_2)$。故必须保持 $(\chi,\psi,q)$ 的外层相位，利用 $\chi(ab)=\chi(a)\chi(b)$ 与 $\psi(db)=\psi(d)\psi(b)$ 的双端积性实现 Jacobi 权重下的 $q$-平均相消。

#### 4. 离目标多远（参数刻画）

存在一条清晰的 **$Q$-权衡曲线**：
- **小模数端（$Q=L^{11/5+\delta}\ll z$）**：
  - 缺口 A（$a=0$ 混杂四阶均方）：当前 GRH 界 $N^{5/2}L^{16/5}$ vs 目标 $N^2 L^{1/5+\delta/2}$，差 **$N^{1/2}L^3$**（整半次幂）；
  - 缺口 B（Jacobi 特征和 (4)）：逐项绝对值界 $Q^{1/2}N^2 L^{1/5}$ vs 目标 $N^2 L^{-2}$，只需 **$Q^{1/2}L^{11/5}=L^{33/10+\delta/2}$ 的纯对数次幂相消**！
- **大模数端（$Q=N^{1/2}L^6$）**：
  - 缺口 A：**已闭合（0 缺口）**；
  - 缺口 B：逐项绝对值界 $N^{9/4}L^{16/5}$ vs 目标 $N^2 L^{-2}$，需 **$N^{1/4}L^{26/5}$ 的幂次相消**。

*(注：若把素数模同余 $n\equiv N\pmod q$ 替换为连续短窗 $|n-N|\le H=N/L^3$，即 $\sum_h W_H(h)|B_{0,z}(N+h)|^2=\frac14\int_{|\theta|\lesssim L^3/N}\widehat{W}_H(\theta)e(-N\theta)J_0(\theta)\,d\theta$，则 $a=0$ 与 $a\neq 0$ 对应 $|\theta|\le 1/N$ 与 $1/N<|\theta|\le L^3/N$，所需相消参数同量级；但素数模版本额外换得了乘性特征 $\chi,\psi$ 与 GRH 对角湮灭。)*

---

### 想法 2：全域四阶矩无窗口自局部化与相敏卷积 $(SM_z)*(SM_z)$ 的回声排除

#### 1. 一句话
把三元/均方的全域平均从二阶升至四阶，利用 $|B_{0,z}(N)|^4\le \sum_{n\le 2N}|B_{0,z}(n)|^4$ 彻底免去窗口 $H$ 与模数 $q$ 的显式局部化（在真素数上释放整幂余量 $N/L^{22/5}$），将固定 $N$ 的二元奇偶性问题转化为对卷积 $(SM_z)*(SM_z)$ 超越 Hausdorff–Young 界仅 $L^{22/5}$ 的相敏估计。

#### 2. 入场表五项

- **打哪个缺口（与 $D_z\le M/2$ 的蕴含方向）**：
  对合并和 $B_z(n)$（或每个分块 $B_{j,z}(n)$），由非负性有完全不依赖任何局部化参数的逐点蕴含
  $$|B_{0,z}(N)|^4\le \mathcal{M}_4:=\sum_{n\le 2N}|B_{0,z}(n)|^4=\frac{1}{16}\int_0^1 \bigl|((SM_z)*(SM_z))(\gamma)\bigr|^2\,d\gamma.\tag{5}$$
  只要证 $\mathcal{M}_4\le M^4/16$（对合并和 $B_z$），即一次性对**所有** $N\in[N_0,2N_0]$ 同时推出 $|B_z(N)|\le M/2$；分块版证 $\sum_j \mathcal{M}_{4,j}^{1/4}\le M/2$ 即直接蕴含 $D_z\le M/2$。

- **奇偶性信息从哪来（具体数学对象，及为何不被 HA2 保留）**：
  - **具体对象**：记 $F(\alpha):=S(\alpha)M_z(\alpha)$，其圆周自卷积 $(F*F)(\gamma)=\int_0^1 S(\alpha)M_z(\alpha)S(\gamma-\alpha)M_z(\gamma-\alpha)\,d\alpha$ 在物理空间对应八变量四重加性能量
    $$\mathcal{M}_4=\frac{1}{16}\sum_{p_1+r_1=p_2+r_2=p_3+r_3=p_4+r_4}\Bigl(\prod_{i=1}^4 w(p_i)\mu_z(r_i)\Bigr).\tag{6}$$
    若丢弃相位，Hausdorff–Young 不等式给出 $\|F*F\|_2^2\le \|F\|_{4/3}^4\asymp N^4 L^{2/5}$，仅比目标 $M^4\asymp N^4 L^{-4}$ 大一个对数因子 $L^{22/5}$；而真素数上 $\mathcal{M}_4\asymp N\cdot (N L^{1/5})^2=N^3 L^{2/5}$，比目标**整整小一个幂次 $N/L^{22/5}$**。超越 $\|F\|_{4/3}^4$ 所需的奇偶性信息正是 $F=SM_z$ 的**非相位对齐（anti-echo）结构**：真 $\Lambda$ 的全域 Vaughan 分解与真 $\mu_z$ 的全域积性排除了 $S(\alpha)$ 中存在形如 $\overline{M_z(\alpha)}e(N\alpha)$ 的反共轭锁相回声。
  - **为何不被 HA2 保留**：HA2 虽然有 $\|F_{\mathrm{HA2}}\|_{4/3}^4\lesssim N^4 L^{2/5}$（甚至不大于真素数），但因单个点 $n=N$ 处存在锁相回声峰，其卷积 $(F_{\mathrm{HA2}}*F_{\mathrm{HA2}})(\gamma)$ 在所有 $\gamma$ 上携带相干分量 $c (N^2/L) e(N\gamma)$，迫使 $\mathcal{M}_4^{\mathrm{HA2}}\ge c' N^4/L^2\gg M^4$，比真素数高出 $N/L^{12/5}$ 倍。

- **在六个试金石上各在哪一步失效**：
  - **U 模型**：单点 $n=N$ 处 $|B_{0,z}^{(U)}(N)|^4\ge c M^4$，故在第 3 步（排除 $F*F$ 中的锁相回声、超越 $\|F\|_{4/3}^4$）失效，且 $w_U$ 不具备第 4 步所需的 Vaughan 全局八变量分解。
  - **Selberg $1+\lambda$**：在第 2 步（主弧由 (A) 压制）即刻失效（$M_z(0)\asymp N/\log z$），且 $\mathcal{M}_4\ge |B_{0,z}(N)|^4\asymp M^4 L^{4/5}$。
  - **反射权 $1-\lambda(m)\lambda(N-m)$**：在 $n=N$ 处制造锁相峰使 $\mathcal{M}_4\gg M^4$，破坏第 4 步的独立 Vaughan 分解与第 3 步的非相干性。
  - **双端着色影子**：破坏第 2 步的 GRH 主弧界 (A) 及第 4 步的 Vaughan 分解，且 $\mathcal{M}_4\ge (3M/4)^4$ 使第 3 步失效。
  - **星形加权模型**：对分块版 $\sum_j \mathcal{M}_{4,j}^{1/4}\le M/2$，在受偏置块 $j$ 的 $n=N$ 处制造峰值 $\gg M^4$，在第 4 步（独立 Vaughan 分解）与第 3 步失效。
  - **HA2**：尽管典型 $n\neq N$ 的四次方均值小于真素数，但 $n=N$ 单点已迫使 $\mathcal{M}_4^{\mathrm{HA2}}\ge c N^4/L^2\gg M^4$，在第 3–4 步失效。

- **阳性对照**：
  - 当把 $M_z$ 替换为光滑指示（或把 $SM_z$ 替换为 $S$ 并在限制估计上应用 Bourgain 1989 / Green 2005 的 $L^p$ 限制定理 $\int_0^1|S(\alpha)|^p d\alpha\ll_p N^{p-1}$，$p>2$），(5) 的圆周框架重现素数四重加性能量的经典主弧理论与三元哥德巴赫的 $L^p$ 转移框架。

- **首个可检验目标（成功与失败信号，对照值）**：
  - **数值标定**：真素数上 $\mathcal{M}_4^{1/4}/M\asymp N^{-1/4}L^{11/10}\to 0$。在 $N=5\cdot 10^4$（$3\nmid N$）因 $N^{1/4}$ 尚小，估计 $\mathcal{M}_4^{1/4}/M\approx 1.15$；在 $N=1.5\cdot 10^5$（$3\mid N$）已降至真素数 $0.532$ vs U 模型 $0.779$ vs HA2 $1.222$；预测在 $N=10^7$（$L\approx 16.1$）真素数降至 $<0.35$，而 U 与 HA2 恒保持 $>0.55$ 与 $>1.0$。
  - **首个理论可检验目标**：对 $F=SM_z$ 证任何超越 Young 界 $\|F\|_2^2\|F\|_1^2$ 的**幂次改进**（即把 GRH 平凡界 $N^{9/2}L^{17/5}$ 推进至 $N^{4+\theta}$ 甚至 $N^{4-\delta}$），或在 $S$ 被替换为短 Vaughan Type II 乘积时对 (6) 给出 $o(N^4/L^4)$ 上界。
  - **失败信号**：任何仅依赖 $\|F\|_p$ 范数（如 Hausdorff–Young / 限制定理）而不展开 $F*F$ 内部相位的估计，都无法越过 $\|F\|_{4/3}^4\asymp N^4 L^{2/5}$，必然在 HA2 与 U 上失效。

#### 3. 论证骨架（5 步）

1. **[已知，初等正性 + Parseval]** 建立全域四阶矩不等式 (5) 与八变量恒等式 (6)；指出真素数的期望阶为 $N^3 L^{2/5}$，较目标 $M^4/16\asymp N^4 L^{-4}$ 具有整幂余量 $N/L^{22/5}$。
2. **[已知，GRH + (A)]** 用 (A) 将 $M_z(\alpha)$ 的主弧贡献压至超对数小，从而 (5) 中的卷积完全由劣弧上的振荡相位主导，且不存在主弧截断不连续性。
3. **[猜测 / 新，需证 —— 最脆弱的一步]** 证明 $F(\alpha)=S(\alpha)M_z(\alpha)$ 的自卷积 $(F*F)(\gamma)$ 在 $L^2(\mathbb{R}/\mathbb{Z})$ 中相对于 Hausdorff–Young 界 $\|F\|_{4/3}^4\asymp N^4 L^{2/5}$ 至少有 $L^{22/5+\delta}$ 的相敏节省，即 $\|F*F\|_2^2\le M^4$。
4. **[新，需证]** 为支撑第 3 步，把 (6) 中的四个 $w(p_i)$ 全部用 Vaughan 恒等式展开（排斥 U、HA2、反射权、星形模型），并将八变量方程 $p_1+r_1=\dots=p_4+r_4$ 按差变量 $h_k=p_k-p_4=r_4-r_k$（$k=1,2,3$）重排，要求证明三移位素数关联与三移位粗 Möbius 关联在 $(h_1,h_2,h_3)$ 上的四次乘积不存在由单点 $n=N$ 诱导的相干锁定。
5. **[猜测]** 利用粗补数 $\Omega(r)\le L^{1/5}/0.35$ 的少量大因子分解（对 $r_i=q_{i,1}\cdots q_{i,k_i}$ 分层），排除 $F(\alpha)$ 含低复杂度结构化回声分量 $\Delta(\alpha)\propto \overline{M_z(\alpha)}e(N\alpha)$，从而在反向结构（类似 $U^3$/Gowers 反定理或大筛法谱分解）意义下闭合第 3 步。

#### 4. 离目标多远（参数刻画）

- **距 Hausdorff–Young 范数障碍**：$\|F\|_{4/3}^4\asymp N^4 L^{2/5}$ vs 目标 $M^4\asymp N^4 L^{-4}$，仅差 **$L^{22/5}$ 的纯对数节省**（但该界本质丢弃了相位，属于“质变门槛”而非量变）。
- **距当前 GRH 可证上界**：由 Young 不等式 $\|F*F\|_2^2\le \|F\|_2^2\|F\|_1^2\le (\int |S|^2|M_z|^2)(\|S\|_2^2\|M_z\|_2^2)\ll (N^{5/2}L^{16/5})(N^2 L^{1/5})=N^{9/2}L^{17/5}$，距目标 $N^4 L^{-4}$ 差 **$N^{1/2}L^{37/5}$**（其中 $N^{1/2}$ 正来自想法 1 缺口 A 中同一个混杂四阶积分 $\int|S|^2|M_z|^2$，剩余 $L^{22/5}$ 来自卷积内部相敏相消）。

---

### 覆盖说明

- **本任务内已核验内容**：
  - 任务书给出的平方自由恒等式 $1_{\mathcal{P}}(r)=(1-\mu(r))H(r)+G(r)$、粗补数参数 $z=\exp(0.35 L^{4/5})$、六类试金石定义与阴性检查规则。
  - 本文自行推导并经 Python（沙箱 `neon_math.py`）数值精确核验的内容：素数模同余二阶矩的 Jacobi-Dirichlet 特征精确恒等式 (2)（在 $N=400, z=13, q=11$ 上两端吻合至 $10^{-8}$）；以及 $N\in\{2\cdot 10^4, 5\cdot 10^4, 10^5, 1.5\cdot 10^5\}$ 上真素数、U 模型、Selberg $1+\lambda$ 与 HA2 的 $|B_{0,z}(N)|/M$、$\mathrm{RMS}/M$、$\mathcal{M}_Q(N)^{1/2}/M$、短窗 $\mathrm{SW2}^{1/2}/M$ 和 $\mathcal{M}_4^{1/4}/M$ 实测对照值。
- **凭文献记忆引用（未在本次对话中查阅原文）**：
  - Hardy–Littlewood (1923, 1924) GRH 下三元哥德巴赫与劣弧界 $S(\alpha)\ll N^{3/4}L^2$ 及二元例外集界；
  - Vinogradov (1937)、Helfgott (2013) 无条件三元哥德巴赫定理；
  - Littlewood (1925) / Titchmarsh 关于 GRH 下 $\log L(\sigma+it,\chi)$ 的界；
  - Selberg (1943)、Kátai (1967)、Montgomery–Vaughan (1975)、Languasco–Perelli–Zaccagnini (2010) 关于 RH/GRH 下短区间二元哥德巴赫与例外集；
  - Vaughan (1977) 恒等式、Vaughan (1988) $L^1$ 下界、Bourgain (1989) / Green (2005) 素数指数和 $L^p$ 限制定理、Matomäki–Radziwiłł–Tao (2015) 平均 Chowla 猜想。
