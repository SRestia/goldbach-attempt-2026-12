以下从**自守表示论 / 量子遍历性**与**量子散射理论 / 张量网络重整化**两个独立的跨学科视角切入，交付 **2 个**严格落成可检验数论命题的方案（均不使用任何“标记一部分 + 对未标记集取绝对值”机制，不凑第三个弱方案）。

---

## 想法一：$\mathrm{GL}_2(\mathbb{Z})$ Hecke 轨道上的 $m$-端奇偶性转移与四元双振荡移位卷积

### 1. 一句话
把 $m$-端真素数权 $\Lambda(m)$ 施以精确 $K=2$ Heath-Brown 恒等式，使粗补数方程 $m+db=N$ 转化为 $\mathrm{GL}_2(\mathbb{Z})$ 行列式曲面 $\det\!\begin{pmatrix}u & -d \\ b & v\end{pmatrix}=N$ 上的 Hecke 轨道和，再以光滑外层 $(u,d)$ 做 Cauchy–Schwarz 将奇偶性相消转移到行列式曲面 $\det\!\begin{pmatrix}v_1 & v_2 \\ b_1 & b_2\end{pmatrix}=kN$ 上的四元双振荡自守移位卷积和。

### 2. 入场表五项
* **打哪个缺口**：直接控制每个尺度块 $B_{j,z}$（尤其首块 $j=0, d=1$ 最干净），从而直接蕴含 $D_z = \sum_j |B_{j,z}| \le M/2$（对合并和 $|\sum_j B_{j,z}|$ 同样适用）。
* **奇偶性信息从哪来**：
  * 核心数学对象是 **$m$-端真 $\Lambda(m)$ 的全域精确 $K=2$ Heath-Brown 恒等式**（对 $m<N$ 精确无误差）：
    $$\Lambda(m) = 2\sum_{\substack{m_1 n_1 = m \\ m_1 \le N^{1/2}}} \mu(m_1)\log n_1 - \sum_{\substack{m_1 m_2 n_1 n_2 = m \\ m_1, m_2 \le N^{1/2}}} \mu(m_1)\mu(m_2)\log n_1,$$
    叠加 **$r$-端粗 Möbius $\mu(b)R_z(b)$ 的真符号保留**（Cauchy–Schwarz 时把 $\mu(b)R_z(b)$ 与普通整数上的 $\mu(m_1)$ 共同留在内层，避免补数端 Cauchy 退化为非负双素数对 $w(N-ak)w(N-a'k)$），以及 **GRH 对粗 Möbius 的等差数列界**（压制 Type I）。
  * **为何不被 HA2 保留**：HA2 的测度 $a_r = b_r(1+\mu(r)R_z(r))$ 显式耦合了补数端的 $\mu(r)R_z(r)$，在 $m=N-r$ 变量中不是 $\Lambda(m)$，**完全不满足 $m$-端的全域 $K=2$ Heath-Brown 恒等式**（强行展开将在左右两边差出整个首块主项 $\sim e^{-\gamma}\mathfrak{S}(N)N/(2\sqrt{L})$）。
* **六大试金石失效点**：
  1. **U 模型**（权 $2\cdot 1_U(m)\log m$）：在**第 1 步**失效。$2\cdot 1_U$ 是依赖 $N$ 的成对剔除子集，不满足 $-\zeta'/\zeta$ 的全局卷积恒等式（无法表示为有限项 $m$-端 Heath-Brown 展开）。
  2. **Selberg 假素数 $1+\lambda(m)$**：若取代补数端 $1_P(r)$，在进入 $B_j$ 之前的精确恒等式 $1_P=(1-\mu)H+G$ 即失效；若取代 $m$-端权 $w(m)$，则在**第 1 步**失效——$1+\lambda$ 的 Dirichlet 级数 $\zeta(s)+\zeta(2s)/\zeta(s)$ 在 $s=1/2$ 有极点且不满足 $\Lambda$ 的 $K=2$ 恒等式。
  3. **反射权 $1-\lambda(m)\lambda(N-m)$**：在**第 1 步**失效（不可分解为纯 $m$-端单变量函数）；即便强行对 $\lambda(m)$ 展开，残留的 $\lambda(N-m)$ 与补数端 $\mu(b)$ 相乘得 $\lambda(b)\mu(b)=\mu^2(b)\ge 0$，导致**第 5 步**非对角项彻底丧失粗端符号振荡。
  4. **双端着色影子**（$\chi=2\cdot 1_U-1$，$\nu_c=\mu^2-c(\mu^2-\mu)$）：$m$-端用 $2\cdot 1_U$ 在**第 1 步**失效；补数端将 $\mu$ 换为含 $\mu\chi$ 的 $\nu_c$ 后，在**第 2 步**（$\mu\chi$ 无 $1/L(s,\chi_q)$ 解析延拓与 GRH 界）及**第 5 步**（$\nu_c(b_1)\nu_c(b_2)$ 与 $U$ 端锁相，破坏行列式曲面上的双振荡相消）同时失效。
  5. **星形加权模型**（沿 $p+kq=N$ 按积性符号偏置素数权）：在**第 1 步**失效。沿 $p+kq=N$ 偏置后的素数权携带着对 $N-m$ 除数 $k$ 的隐蔽依赖，破坏了纯 $m$-端的全域 $K=2$ Heath-Brown 恒等式。
  6. **零素数影子 HA2**：在**第 1 步**失效。$a_{N-m}$ 不满足 $m$-端 $K=2$ Heath-Brown 恒等式，其偏差项 $b_r\mu(r)R_z(r)$ 不可展开为不含 $r$-端奇偶性的纯 $m$-端双线性型。
* **阳性对照**：
  * 当 $m$-端退化为光滑除数函数 $\tau_2(m)$（即 $K=2$ 展开中的纯双光滑项 $n_1 n_2$）且 $d \ge N^{1/3+\varepsilon}$ 时，重现经典 **Selberg–Hooley–Fouvry–Iwaniec** 的 $\tau_2(m)$ 模 $b \le N^{2/3-\varepsilon}$ 幂次节省定理；
  * 当 $m$-端为 Type I（$m_1 \le (N/d)^{1/2-o(1)}$）时，配合想法二中的 GRH 粗 Möbius 界，重现粗 Möbius 在等差数列上的超多项式对数节省；
  * 当第 5 步的四元行列式和有一侧变量光滑化时，退化为 **Deshouillers–Iwaniec (1982) / Bettin–Chandee (2018)** 的三线性移位卷积 / Kloosterman 谱幂次节省定理。
* **首个可检验目标**：
  在首块 $j=0$（$d=1$）、平衡尺度 $U\sim V\sim N^{1/2}$ 处，检验四元双振荡非对角和：
  $$\mathcal{D}_{\mathrm{off}}^{(0)}(N; U, V) := \sum_{0 < |k| \le N/U} \sum_{\substack{u \sim U,\, v \sim V \\ N/2 < N-uv < N}} \mu(v)\mu(v-k)\, \mu(N-uv)R_z(N-uv)\, \mu(N-u(v-k))R_z(N-u(v-k)),$$
  记其平庸绝对值质量 $M_{\mathrm{triv}} := \sum_{k,u,v} |\mu(v)\mu(v-k)| R_z(N-uv)R_z(N-u(v-k)) \asymp \frac{N^2}{U(\log z)^2}$。
  * **成功信号**：比率 $|\mathcal{D}_{\mathrm{off}}^{(0)}| / M_{\mathrm{triv}}$ 随 $N$ 呈明显超多对数或幂次衰减（进入 $B_{0,z}$ 需至少 $\ll L^{-10}$ 以消化 $K=2$ 展开的 $\tau_3$ 均方膨胀），且各 $k$ 贡献无系统性同号偏置。
  * **失败信号**：$|\mathcal{D}_{\mathrm{off}}^{(0)}| / M_{\mathrm{triv}}$ 停留在常数或衰减慢于 $L^{-2}$。
  * **对照值**：独立 Rademacher 随机符号模型下比率 $\approx M_{\mathrm{triv}}^{-1/2} \asymp N^{-3/4}L^{4/5}$；反射权锁相模型下比率 $\asymp 1$。

### 3. 论证骨架（6 步）
1. **[已知，Heath-Brown 1982]** 在 $B_{j,z}$ 中将 $w(m)=\Lambda(m)$（误差为素数幂 $O(N^{1/2})$）施以精确 $K=2$ 恒等式，拆成两项：Type I 项（$m=m_1 n_1$，$m_1\le N^{1/2}$）与四变量项（$m=m_1 m_2 n_1 n_2$，$m_1,m_2\le N^{1/2}$）。关键性质：**$K=2$ 不存在“无普通 $\mu$ 因子且最大光滑因子 $<N^{1/2}$”的 Type II 盲区**——若 $m_1, m_2 \le N^{\delta_0}$，则 $n_1 n_2$ 由 Dirichlet 双曲线法归入模 $\le N^{1/2}$ 的除数和 $\tau_2$。
2. **[新，需证（可由想法二引理推出）]** 处理 $m$-端 Type I 部分（$m_1 \le (N/d)^{1/2}\exp(-2C L^{1/5}\log L)$）：利用 GRH 下粗 Möbius 对一切非主特征的近平方根界（见想法二第 2 步）与主特征的超多项式对数界 $\exp(-c_0 L^{1/5}\log L)$，对每个 $m_1$ 及 $d$ 求和，压至 $O(N\exp(-c' L^{1/5}\log L)) \ll M$。
3. **[已知 / 局部新，Selberg–Hooley–Fouvry–Iwaniec + 交界带需证]** 处理纯双光滑项（$m_1,m_2 \le N^{\delta_0}$，$n_1 n_2 + db = N$）：当 $d \ge N^{1/3+\varepsilon}$ 时，$b \sim N/d \le N^{2/3-\varepsilon}$，直接对内层 $\sum_{d\sim D}\tau_2(N-db)$ 使用 $\tau_2$ 模 $b$ 的 $2/3$ 分布水平拿到幂次节省；$d < N^{1/3+\varepsilon}$ 且 $n_1 \in [(N/d)^{1/2}, N^{1/2}]$ 的窄交界带需利用 $n_1, n_2$ 双光滑性做三线性移位卷积处理。
4. **[新，已现场推演核验]** 处理核心 Type II 项（至少有一个普通 $\mu$ 因子 $v=m_1 \in [N^\eta, N^{1/2}]$，记 $u = m_2 n_1 n_2 \sim U$，$\alpha_u = (\mu_{\le N^{1/2}} * 1 * \log)(u)$）：将方程写成 $\mathrm{GL}_2(\mathbb{Z})$ 行列式 $\det\!\begin{pmatrix}u & -d \\ b & v\end{pmatrix} = uv+db = N$。把 **$(u, d)$ 放入外层**（抹去 $\alpha_u \mu^2(d)R_z(d)$）做 Cauchy–Schwarz：
   $$|B_{j,z}^{\mathrm{II}}|^2 \le \left(\sum_{u\sim U,\, d\sim D} |\alpha_u|^2 R_z(d)\right) \cdot \big(\mathcal{D}_{\mathrm{diag}} + \mathcal{D}_{\mathrm{off}}\big).$$
   因为 $U \le N^{1/2}$（或 $v\le N^{1/2}$ 对称地取较短的 $u$，若 $v \in [N^\eta, N^{1/2}]$ 则取 $v$ 为内层，当 $U \le N^{1/2}$ 且 $D \le N^{1/2-h}$ 时有 $UD \le N^{1-h}$；当 $U > N^{1/2}$ 时把 $m_1 m_2$ 或 $n_i$ 重组使 $U \le N^{1/2+h/2}$），**对角项**满足
   $$\left(\frac{UD L^8}{\log z} \cdot \frac{N L}{\log z}\right)^{1/2} \ll N^{1 - h/2 + \varepsilon} \ll M,$$
   直接获得幂次节省 $N^{-h/2}$（在 $j=0$ 时为 $N^{-1/4}$），彻底消化 $\alpha_u$ 的 $\tau_3$ 均方膨胀。
5. **[猜测 —— 最脆弱的一步]** 对非对角项经 Cramer 消元（由 $uv_1+db_1=uv_2+db_2=N$ 设 $v_1-v_2=kd$, $b_2-b_1=ku$, $0<|k|\le K:=\frac{N}{UD}$），精确改写为 $\mathrm{GL}_2(\mathbb{Z})$ 行列式曲面上的四元双振荡和：
   $$\mathcal{D}_{\mathrm{off}} = \sum_{0<|k|\le K} \sum_{\substack{v_1\equiv v_2 \pmod k \\ b_1\equiv b_2 \pmod k \\ v_1 b_2 - v_2 b_1 = kN}} \mu(v_1)\mu(v_2)\, \mu(b_1)R_z(b_1)\mu(b_2)R_z(b_2)\, \Phi\!\left(\frac{b_2-b_1}{kU}\right)\Psi\!\left(\frac{v_1-v_2}{kD}\right),$$
   等价于双线性指数和能量谱 $|F_{k;r_1,r_2}(\alpha)|^2$ 在频移 $kN$ 上的 Fourier 系数之和（$F_{k;r_1,r_2}(\alpha)=\sum_{v\equiv r_1, b\equiv r_2(k)}\mu(v)\mu(b)R_z(b)e(\alpha vb)$）。猜测该四元行列式和在 $\mathrm{SL}_2(\mathbb{Z})$ 自守谱展开下存在超多对数（乃至幂次 $N^{-\delta}$）相消：
   $$|\mathcal{D}_{\mathrm{off}}| \ll \frac{N^2}{UD(\log z)^2} \cdot L^{-13}.$$
   **脆弱性说明**：现有 $\mathrm{SL}_2(\mathbb{Z})$ Kuznetsov 谱方法（Deshouillers–Iwaniec, Bettin–Chandee）均要求至少一个变量光滑以便做 Poisson 求和引出 Kloosterman 和；此处 $(v_1,v_2,b_1,b_2)$ 全带非光滑 $\mu$ 权，如何建立“全非光滑四元行列式和”的自守谱投影或次指数相消目前完全开放。
6. **[已知，直接求和]** 汇总 $O(L)$ 个 $j$ 块与有限个尺度区间，得 $D_z \le M/2$。

### 4. 离目标多远（用参数说）
* **已闭合部分**：对角项已有真幂次余量 $N^{-h/2}$；$j=0$ 首块的 Type I 在 GRH 下已闭合至 $U \le N^{1/2}\exp(-2CL^{1/5}\log L)$。
* **待闭合参数缺口**：
  1. 交界带：$d < N^{1/3+\varepsilon}$ 且模数落在 $[(N/d)^{1/2}, N^{1/2}]$ 的半光滑/纯光滑区间尚需三线性移位卷积补齐；
  2. 核心瓶颈 $\mathcal{D}_{\mathrm{off}}$：由于 $K=2$ 展开使外层 $\sum_{u\sim U}|\alpha_u|^2 \asymp U L^8$ 膨胀了 $L^8$，要求 $\mathcal{D}_{\mathrm{off}}$ 相对其平庸界 $\frac{N^2}{UD(\log z)^2}$ 拿到至少 **$L^{-10.4}$**（对单块）或 **$L^{-12.4}$**（对 $O(L)$ 个 $j$ 块逐一控制）的节省；因此不能指望弱对数节省，必须拿到高次对数或幂次节省 $N^{-\delta}$。

---

## 想法二：GRH 粗 Möbius 非主特征近平方根定理与可分解模 Jacobi 散射张量正交性

### 1. 一句话
先严格证明一个被忽略的 GRH 关键引理——粗 Möbius 对一切非主特征均满足近平方根界 $X^{1/2}\exp(C L^{1/5}\log L)$——从而在 DFI $\delta$-方法中把双特征展开从爆掉的 $N^{5/4}$ 拉回临界线 $N\exp(C L^{1/5}\log L)$，并将剩余的奇偶性相消归结为合数模 $q=q_1 q_2$ 下无纠缠张量核 $U_{q_1,N}\otimes U_{q_2,N}$ 的双侧零点谱散射正交性。

### 2. 入场表五项
* **打哪个缺口**：直接控制首块 $B_{0,z}$ 及一般块 $B_{j,z}$（亦直接作用于合并和 $\sum_j B_{j,z}$），蕴含 $D_z \le M/2$（或 $|\sum_j B_{j,z}| \le M/2$）。
* **奇偶性信息从哪来**：
  * 来自两个必须同时依赖 **GRH** 且均不被 HA2 保留的全局解析结构：
    1. **粗 Möbius 非主特征近平方根定理（新证明）**：对 $z=\exp(0.35 L^{4/5})$ 与**一切非主特征 $\chi\neq\chi_0 \pmod q$**（含非本原特征），粗 Möbius 的 Dirichlet 级数 $F_z(s,\chi)=\prod_{p>z}(1-\chi(p)p^{-s}) = L(s,\chi)^{-1} E_z(s,\chi)^{-1}$ 在对数合并时**精确消去全部 $\le z$ 素数项**（避免有限欧拉乘积 $E_z^{-1}$ 在 $\operatorname{Re}s=1/2$ 处双指数爆炸！），只剩尾巴 $-\sum_{p>z}\chi(p)p^{-s}$，经 GRH 显式公式压制得
       $$\left|F_z\!\left(\frac12 + \frac{3\log L}{\log z} + it,\, \chi\right)\right| \ll 1 \implies \sum_{b \le X} \mu(b)R_z(b)\chi(b) \ll X^{1/2}\exp\!\left(C L^{1/5}\log L\right),$$
       而主特征 $\chi_0$ 给出 $X\exp(-c_0 L^{1/5}\log L)$ 且其高斯和满足 $|\tau(\chi_0)|=\mu^2(q)\le 1$。
    2. **双侧临界线零点谱的 Jacobi 散射张量正交性**：在 DFI $\delta$-方法（水平 $Q=N^{1/2}$）中，主特征贡献被直接压至 $N\exp(-c_0 L^{1/5}\log L)\ll M$，全非主特征项化为群 $G_q = \widehat{(\mathbb{Z}/q\mathbb{Z})^\times}$ 上两个零点编码向量 $v_w^{(q)}(\chi)=S_w(\chi)$ 与 $v_z^{(q)}(\chi)=S_{j,z}(\chi)$ 经有限域 Jacobi 散射酉算子 $U_{q,N}$ 耦合的内积平均 $\frac{1}{Q^2}\sum_{q\le Q}\langle v_w^{(q)}, U_{q,N} v_z^{(q)}\rangle$，其中对合数模 $q=q_1 q_2$（$(q_1,q_2)=1$）有精确的**无纠缠张量积分解** $U_{q_1 q_2, N} = U_{q_1, N} \otimes U_{q_2, N}$。
  * **为何不被 HA2 保留**：HA2 的 $a_r=b_r(1+\mu(r)R_z(r))$ 在 $m=N-r$ 端没有 $-L'/L(s,\chi)$ 的 Dirichlet 级数与 GRH 临界线零点谱；相反，其偏差项 $b_r\mu(r)R_z(r)$ 在特征基下直接硬编码了 $U_{q,N} v_z^{(q)}$ 的方向，导致大模 $q$ 下的余弦对齐度爆升至 $\asymp L^{-0.6}$。
* **六大试金石失效点**：
  1. **U 模型**：在**第 3 步**（$m$-端特征和 $S_w(\chi)$ 的 GRH 显式零点表示）与**第 5 步**（跨模散射余弦正交性）失效——$2\cdot 1_U$ 无 $L$-函数解析延拓，且其在大模 $q\sim N^{1/2}$ 上的非主特征相位被 $m+r=N$ 强行锁死在 $U_{q,N} v_z^{(q)}$ 上，迫使平均对齐度达到 $|\bar{\rho}_U|\ge c L^{-1.1}$。
  2. **Selberg 假素数 $1+\lambda(m)$**：替代 $1_P(r)$ 时在 $1_P=(1-\mu)H+G$ 即失效；替代 $m$-端权时在**第 3 步**失效——$\lambda$ 对应的 $L(2s,\chi^2)/L(s,\chi)$ 在一切二次特征 $\chi^2=\chi_0$ 的 $s=1/2$ 处有极点偏置，破坏真 $\Lambda$ 的零点谱结构。
  3. **反射权 $1-\lambda(m)\lambda(N-m)$**：在**第 1 步**（$\delta$-方法将双变量耦合解耦为单侧特征向量内积 $\langle v_w^{(q)}, U_{q,N} v_z^{(q)}\rangle$）即失效——反射权不可分离为 $f(m)g(r)$。
  4. **双端着色影子**：在**第 2 步**（GRH 粗 Möbius 非主特征近平方根引理）彻底失效——$\nu_c$ 含完全积性函数 $\chi_U=2\cdot 1_U-1$，其 Dirichlet 级数 $\prod_{p>z}(1-\chi_U(p)\chi_q(p)p^{-s})$ 无延拓至 $\operatorname{Re}s=1/2$ 的解析性质与 GRH 零点公式，既无主特征超对数界，亦无非主特征近平方根界。
  5. **星形加权模型**：在**第 3 步**（真 $\Lambda$ 的零点谱表示）与**第 5 步**失效——沿 $p+kq=N$ 的偏置破坏了 $w(m)$ 的 $L$-函数显式公式，并在 $k \mid q$ 的模分量上人为制造 $v_w^{(q)}$ 与 $U_{q,N} v_{j,z}^{(q)}$ 的锁相峰。
  6. **零素数影子 HA2**：在**第 3 步**与**第 5 步**失效——$a_{N-m}$ 不具 $-L'/L$ 显式零点表示，且其偏差项精准对齐 $U_{q,N} v_z^{(q)}$，使大模平均余弦对齐度反常高达 $\asymp L^{-0.6}$。
* **阳性对照**：
  * 第 2 步新引理直接给出**粗 Möbius 单模等差数列 GRH 定理**（水平至 $q \le X^{1/2}\exp(-2CL^{1/5}\log L)$），精准平行于 GRH 下的素数等差数列定理；
  * 在主弧 $q \le \exp(c_1 L^{1/5}\log L)$ 上直接给出 $B_{j,z}$ 主弧部分的超多项式对数上界 $O(N\exp(-c_2 L^{1/5}\log L))$；
  * 将二元耦合换成三元和（$\mathrm{GL}_1^3$ 散射）时，直接重现粗补数版本的 **Vinogradov 三素数定理**。
* **首个可检验目标**：
  针对首块 $B_{0,z}$，定义模 $q$ 上的归一化 Jacobi 散射余弦对齐度（等价于 $\frac{\operatorname{Re}\langle v_w^{(q)}, U_{q,N} v_z^{(q)}\rangle}{\|v_w^{(q)}\|_2 \|v_z^{(q)}\|_2}$）：
  $$\rho_q(N) := \frac{\operatorname{Re}\!\left(\sum_{(a,q)=1} S_w(a/q)\, S_{0,z}(a/q)\, e(-aN/q)\right)}{\left(\sum_{(a,q)=1}|S_w(a/q)|^2\right)^{1/2}\left(\sum_{(a,q)=1}|S_{0,z}(a/q)|^2\right)^{1/2}},$$
  及跨模加权平均 $\bar{\rho}(N) := \frac{\sum_{q\le Q} W_q \rho_q(N)}{\sum_{q\le Q} W_q}$（$Q=N^{1/2}$），同时直接检验核心 GRH 引理比值 $R_q := \max_{\chi\neq\chi_0\pmod q}|S_{0,z}(\chi)| / N^{1/2}$。
  * **成功信号**：在 $N\in[10^5, 10^7]$ 上，真素数的 $|\bar{\rho}(N)|$ 明显低于 Parseval 临界线 $\frac12 L^{-1.1}$（趋向 $O(L^{-3/2})$ 或更小），合数模 $q=q_1 q_2$ 呈现明显的张量去相关衰减，且 $R_q$ 增长远温和于 $\exp(C L^{1/5}\log L)$。
  * **失败信号**：真素数的 $|\bar{\rho}(N)|$ 仅按 $\ge c L^{-1.1}$ 衰减，或在中等/大模 $q\in[N^{1/4}, N^{1/2}]$ 上与 U 模型、HA2 影子无法显著分离。
  * **对照值**：目标临界阈值 $|\bar{\rho}| \le \frac12 L^{-1.1}$；独立随机相位模型 $|\bar{\rho}| \approx Q^{-1}\approx N^{-1/2}$；U 模型 $|\bar{\rho}_U| \ge c L^{-1.1}$；HA2 影子 $|\bar{\rho}_{\mathrm{HA2}}| \asymp L^{-0.6}$。

### 3. 论证骨架（6 步）
1. **[已知，Duke–Friedlander–Iwaniec 1993]** 用光滑 $\delta$-方法（水平 $Q=N^{1/2}$）将 $B_{j,z}$（先看 $j=0$ 首块，一般 $j$ 块类似）写成
   $$B_{0,z} = \frac{1}{Q^2}\sum_{q\le Q} \sum_{(a,q)=1} \int_{\mathbb{R}} S_w\!\left(\frac{a}{q}+\beta\right) S_{0,z}\!\left(\frac{a}{q}+\beta\right) e\!\left(-\frac{aN}{q}-N\beta\right) \hat{h}\!\left(\frac{q}{Q}, Q^2\beta\right) d\beta.$$
   对 $(b,q)=1$（因为 $P^-(b)>z$，剔除 $p\mid q$ 且 $p>z$ 的至多 $3L^{1/5}$ 个素因子损失为 $O(z^{-1})$），利用高斯和展开将内层模 $q$ 和改写为群 $G_q = \widehat{(\mathbb{Z}/q\mathbb{Z})^\times}$ 上的 Jacobi 散射双线性型：
   $$\sum_{(a,q)=1} S_w(a/q)S_{0,z}(a/q)e(-aN/q) = \frac{1}{\varphi(q)^2}\sum_{\chi_1,\chi_2\pmod q} \tau(\overline{\chi_1})\tau(\overline{\chi_2})\tau(\chi_1\chi_2)\overline{\chi_1\chi_2}(-N)\, S_w(\chi_1) S_{0,z}(\chi_2).$$
2. **[新，已现场严密证明（仅需 GRH）]** 证明**粗 Möbius 非主特征近平方根定理**：
   * 对任意非主特征 $\chi\neq\chi_0 \pmod q$（含非本原特征，由本原 $\chi^* \pmod{q^*}$ 诱导；扣除 $p>z, p\mid q$ 的乘积因子仅给 $(1+O(z^{-1/2}))^{3L^{1/5}}=1+o(1)$），在 $\sigma > 1/2$ 上合并 $-\log L(s,\chi)$ 与 $-\log E_z(s,\chi)$：
     $$\log F_z(s,\chi) = -\sum_{p>z} \frac{\chi(p)}{p^s} + O(z^{1-2\sigma}) = -\sum_{n>z} \frac{\Lambda(n)\chi(n)}{(\log n)\, n^s} + O(1),$$
     （注：$p\le z < p^2$ 的交叉素数平方项绝对值 $\le \frac12\sum_{z^{1/2}<p\le z} p^{-1} = \frac12\log 2 + o(1) = O(1)$）。
   * 对 $\sum_{n>z}\Lambda(n)\chi(n) n^{-s}$ 使用 Perron 显式公式（截断高度 $T=z$）并应用 **GRH**（所有 $\operatorname{Re}\rho_\chi = 1/2$，且无 $s=1$ 极点！）：
     $$\sum_{n>z} \frac{\Lambda(n)\chi(n)}{n^{\sigma+it}} = \sum_{|\gamma-t|\le z} \frac{z^{\rho-\sigma-it}}{\rho-\sigma-it} + O\!\left(z^{-\sigma}(\log(qz))^2\right).$$
     取 $\sigma_0 = \frac12 + \frac{3\log L}{\log z}$，则 $z^{\frac12-\sigma_0}=L^{-3}$，对 $\sigma\in[\sigma_0,\infty)$ 积分得 $|F_z(\sigma_0+it,\chi)| = \exp(O(1)) \ll 1$（对一切 $|t|\le X^2$ 均匀成立）。再由 Perron 公式（$T=X^{1/2}$）即得：
     $$S_{0,z}(\chi) \ll X^{1/2}\exp\!\left(\frac{3 L \log L}{0.35 L^{4/5}}\right) = X^{1/2}\exp\!\left(C L^{1/5}\log L\right) \qquad (\chi\neq\chi_0).$$
   * 对主特征 $\chi_0 \pmod q$，因存在 $s=1$ 极点，只能移至 $\sigma = 1 - \frac{\frac15\log L - \log\log L}{\log z}$，得超多项式对数界 $|S_{0,z}(\chi_0)| \ll X \exp(-c_0 L^{1/5}\log L)$。
3. **[已知，GRH 显式公式 + Parseval]** 在 GRH 下，对非主特征有 $|S_w(\chi)| \ll N^{1/2}L^2$，且 $S_w(\chi)$ 由临界线零点精确编码为 $-\sum_{\rho_\chi} N^{\rho_\chi}/\rho_\chi + O(\dots)$。利用 $|\tau(\chi_0)|=\mu^2(q)\le 1$ 及非主特征 $|\tau(\bar{\chi})|^2\le q$，对 $a\pmod q^*$ 施以 Parseval 恒等式：
   $$\sum_{(a,q)=1} |S_w(a/q)|^2 \ll \frac{N^2}{q} + q N L^4, \qquad \sum_{(a,q)=1} |S_{0,z}(a/q)|^2 \ll \frac{N^2}{q} e^{-2c_0 L^{1/5}\log L} + q N e^{2C L^{1/5}\log L}.$$
4. **[新，已现场核验]** 立即消去全部主特征项与幂次亏损：将第 3 步代入第 1 步并对 $a\pmod q^*$ 用 Cauchy–Schwarz（对 $\beta$ 平均用 Gallagher 引理消去分部求和因子），得：
   * 所有含主特征 $\chi_1=\chi_0$ 或 $\chi_2=\chi_0$ 的项总贡献 $\ll N L \exp(-c_0 L^{1/5}\log L) \ll M$；
   * 全非主特征项 $\mathcal{J}(N) := \frac{1}{Q^2}\sum_{q\le Q}\langle v_w^{(q)}, U_{q,N} v_z^{(q)}\rangle$ 的绝对上界直接从平庸双特征界 $N^{5/4}$ 降到临界线 **$N \exp(C L^{1/5}\log L)$**（彻底消灭幂次差距 $N^\delta$）。
5. **[猜测 —— 最脆弱的一步]** 利用合数模 $q=q_1 q_2$（$(q_1,q_2)=1$）的精确无纠缠张量积分解 $U_{q_1 q_2, N} = U_{q_1, N} \otimes U_{q_2, N}$（可改用 Munshi 风格的可分解模 $\delta$-方法强制 $q=q_1 q_2$），并结合 $v_w^{(q)}$ 与 $v_z^{(q)}$ 各自仅由同族 $L(s,\chi)$ 临界线零点生成的算术刚性，猜测跨模 Jacobi 散射和存在超越 Parseval 天花板 $N L^{1/10}$ 的系统性相位相消：
   $$\left|\frac{1}{Q^2}\sum_{q\le Q} \langle v_w^{(q)}, U_{q,N} v_z^{(q)}\rangle\right| \ll \frac{N}{L^{1+\delta_1}} \qquad (\delta_1 > 0).$$
   **脆弱性说明**：对单个 $q$ 在 $a\pmod q^*$ 上取 Cauchy–Schwarz 有不可逾越的 Parseval 下界 $\ge N L^{1/10}$（因为 $\frac{1}{\varphi(q)}\sum_\chi |S_w(\chi)|^2 \ge NL$ 且 $\frac{1}{\varphi(q)}\sum_\chi |S_{0,z}(\chi)|^2 \ge N/\log z$）。因此跨过 $N L^{1/10} \to N/L$ 必须依赖**不取绝对值的跨特征/跨模相位相消**；而仅凭 GRH（不引入跨特征 $L$-函数零点统计独立性等更强零点假设）目前尚无严格工具能证明 $\langle v_w^{(q)}, U_{q,N} v_z^{(q)}\rangle$ 的余弦对齐度严格低于 $L^{-1.1}$。
6. **[已知，直接合成]** 合并主特征界与第 5 步非主特征界，得 $|B_{0,z}| \le M/2$（对一般 $B_{j,z}$ 需多压一个 $L$ 因子以对 $O(L)$ 个 $j$ 块求和，或直接应用于总和 $B_z = \sum_j B_{j,z}$ 避免对 $j$ 取绝对值）。

### 4. 离目标多远（用参数说）
* **已闭合部分（仅用 GRH）**：
  1. 严格证明粗 Möbius 非主特征近平方根界 $X^{1/2}\exp(C L^{1/5}\log L)$；
  2. 将全部主特征贡献压至 $N\exp(-c_0 L^{1/5}\log L) \ll M$；
  3. 将双特征展开的总误差从 $N^{5/4}$ 拉回临界线 $N\exp(C L^{1/5}\log L)$，**消除了一切幂次差距 $N^\delta$**。
* **剩余参数缺口**：
  * 从当前的 $N\exp(C L^{1/5}\log L)$ 到目标 $M \asymp N/L$，总计需节省 $\exp(C L^{1/5}\log L)\cdot L$；
  * 其中 $\exp(C L^{1/5}\log L)$ 项仅源于对每个 $\chi$ 单独用点态 Perron 界，若改用 $L^2$ 均方（大筛/Parseval），该项可立即压缩至 $L^{1/10}$（即圆法 Parseval 天花板 $N L^{1/10}$）；
  * 真正本质的**相位相消缺口**是跨过 Parseval 天花板的 **$L^{1.1}$**（对首块或合并和 $B_z$），或 **$L^{2.1}$**（若要逐块控制 $D_z = \sum_j |B_{j,z}|$）。

---

## 覆盖说明

* **第一性原理现场核验（已核）**：
  * $K=2$ Heath-Brown 恒等式的精确系数与素数/半素数逐点核验；
  * $(u,d)$ 外层 Cauchy–Schwarz 后的对角项幂次节省 $N^{-h/2}$、$\tau_3$ 均方膨胀 $L^8$ 以及 Cramer 消元得到 $\det\begin{pmatrix}v_1 & v_2 \\ b_1 & b_2\end{pmatrix}=kN$ 的精确代数推导；
  * 粗 Möbius 非主特征近平方根定理（$-\log L$ 与 $-\log E_z$ 合并消去 $\le z$ 素数项、$p\le z<p^2$ 交叉项 $O(1)$ 界、非本原特征诱导因子 $1+o(1)$、GRH 显式公式在 $\sigma_0=\frac12+\frac{3\log L}{\log z}$ 的一致有界性及 Perron 逆变换）的完整推导；
  * DFI $\delta$-方法下主/非主特征高斯和的 Parseval 核算及 $N L^{1/10}$ 天花板推导；
  * 合并和 $B_z = \sum_j B_{j,z}$ 中 $P^+(r)>r^{1/2+h}$ 且 $\Omega(r)\ge 3$ 时 $H(r)\equiv 0$ 的逐点消失核验（说明奇偶性障碍集中于素数 $k=1$ 与半素数 $k=2$ 的互换，以及为何粗光滑化不能单独绕开 HA2）。
* **凭记忆引用的标准文献（未现场查阅原文）**：
  * Heath-Brown (1982), *Prime numbers in short intervals and a generalized Vaughan identity*；
  * Deshouillers–Iwaniec (1982), *Kloosterman sums and Fourier coefficients of cusp forms*；
  * Duke–Friedlander–Iwaniec (1993), *Bounds for automorphic $L$-functions*（光滑 $\delta$-方法）；
  * Selberg / Hooley / Fouvry–Iwaniec 关于除数函数 $\tau_2$ 在等差数列中分布水平达 $N^{2/3-\varepsilon}$ 的经典结果；
  * Bettin–Chandee (2018), *Trilinear forms with Kloosterman fractions*（三线性移位卷积谱界）；
  * Iwaniec–Kowalski *Analytic Number Theory*（非本原特征高斯和界 $|\tau(\bar{\chi})|^2 \le q^*$ 与 Gallagher 引理）；
  * Munshi 风格的可分解模 $\delta$-方法思路；
  * 任务书自身给出的 Lü–Wang–Wu (arXiv 2610.20242)、Lichtman (2611.28392)、Aquila (2612.00985) 及六大试金石背景。

---

*（注：由于您以 `/plan` 启动本次任务，以上未执行任何本地代码或文件改动。如果您希望推进下一步，请确认是否要在工作区编写一个 ≤30 分钟的 Python 数值检验脚本，在 $N \approx 10^5$–$10^6$ 上实测**想法一**的 $|\mathcal{D}_{\mathrm{off}}^{(0)}|/M_{\mathrm{triv}}$ 与**想法二**的 $\rho_q(N)$、$R_q$，并与 U 模型及 HA2 影子做直接对照。）*
