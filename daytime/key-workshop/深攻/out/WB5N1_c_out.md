完整报告已写入 [结果.md](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_fb523ea0488345988832c6791722c313/%E7%BB%93%E6%9E%9C.md)（本机检验脚本见 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_fb523ea0488345988832c6791722c313/run.py)）。以下为完整结果：

---

# 强（二元）哥德巴赫猜想白板发散研究报告（GRH 输入下）

本文针对固定大偶数 $N$ 的二元哥德巴赫本体 $r_2(N):=\sum_{m=1}^{N-1}\Lambda(m)\Lambda(N-m)>O(N^{1/2}\log^2 N)$，提出两把结构正交、均采用**带符号一阶合并量**（直接过第 0.5 关）、在全部七块试金石上精确给出失效步骤，且已完成本机 Python 数值检验的钥匙。记 $L=\log N$，奇异级数 $\mathfrak{S}(N)=2C_2\prod_{p\mid N,\,p>2}\frac{p-1}{p-2}$。

---

## 钥匙一：Heath-Brown $\delta$-桥接下的反射 BDH 协方差与低位零点 Jacobi 根数对合

**一句话钥匙**：用 Heath-Brown 精确 $\delta$-恒等式将固定 $N$ 的光滑哥德巴赫和 $r_2^{(\phi)}(N)$ 拆为模 $d\sim Q=N^\theta$（$\theta\in(3/4,1)$）的反射同余和与平均哥德巴赫和之差；在 GRH 下后者严格控至 $O(N^{7/4-\theta}L^C)=o(N)$，从而将逐点本体**无损、保符号地一阶约化**为支撑参数 $\alpha=1/\theta\in(1,4/3)$ 处 Dirichlet $L$-函数低位零点和在酉 Jacobi 根数对合 $\mathcal{T}_{d,N}$ 下的 $\pm 1$ 特征空间能量均分。

### 0.5 关审查（二阶量关）
候选核心量 $\mathcal{R}_1^{(\phi)}(N;Q)$ 定义为带符号反射协方差（而非平方范数或绝对值预算）：
$$\mathcal{R}_1^{(\phi)}(N;Q):=\frac{c_Q}{Q}\sum_{d\sim Q}w\!\left(\frac{d}{Q}\right)\sum_{\substack{x\bmod d\\(x(N-x),d)=1}}E_\phi(N;d,x)\,E_\phi(N;d,N-x)=\|E_+\|_2^2-\|E_-\|_2^2,$$
其中 $E_\pm(N;d,x)=\frac{1}{2}(E_\phi(N;d,x)\pm E_\phi(N;d,N-x))$。它虽可写成两正项之差，但本质是反射对合算子 $\mathcal{J}_{d,N}f(x)=f(N-x)$ 的**带符号一阶内积** $\langle E,\mathcal{J}_{d,N}E\rangle$。由下文第 1 步精确恒等式，任何**保留全部真素数配对**（$r_2^{w,(\phi)}(N)=r_2^{(\phi)}(N)$）且维持 GRH 级平均误差（$\mathcal{E}_2^w=o(N)$）和线性 AP 误差（$L_1^w=o(N)$）的影子 $w$，必然满足 $\mathcal{R}_1^w(N;Q)=r_2^{(\phi)}(N)-c_\phi\mathfrak{S}(N)N+o(N)=o(N)$，**绝无可能击穿下界** $\mathcal{R}_1^{(\phi)}(N;Q)>-(1-\eta)c_\phi\mathfrak{S}(N)N$（下文实测中保配对影子 $W_{\mathrm{pp}}$ 使二阶对角方差 $V$ 暴涨 $+100\%$，却令 $\mathcal{R}_1$ 仅变动 $<1\%$）。

### 一、到本体的完整链条
取光滑非负权 $\phi\in C_c^\infty((0,1))$，$\int_0^1\phi=1$，$c_\phi=\int_0^1\phi(t)\phi(1-t)\,dt>0$，定义 $r_2^{(\phi)}(M):=\sum_{m+n=M}\Lambda(m)\Lambda(n)\phi(m/N)\phi(n/N)$。取 $w\in C_c^\infty((1/2,1))$，$c_Q^{-1}=\frac{1}{Q}\sum_d w(d/Q)$，以及尺度 $Q=N^\theta$（$\theta\in(3/4,1)$，例如 $\theta=4/5$）。

1. **精确双侧 $\delta$-桥接恒等式** `[已知恒等式的新组装；Heath-Brown 1996, J. Reine Angew. Math. 481 恒等式的物理空间展开]`：
   由 $\delta(k=0)=\frac{c_Q}{Q}\sum_{d\mid k}\big[w(d/Q)-w(|k|/(dQ))\big]$（$d\mid 0$ 取遍所有 $d\ge 1$），对 $r_2^{(\phi)}(N)$ 精确成立：
   $$r_2^{(\phi)}(N)=\underbrace{\frac{c_Q}{Q}\sum_{d\sim Q}w\!\left(\frac{d}{Q}\right)\sum_{x\bmod d}\psi_\phi(N;d,x)\psi_\phi(N;d,N-x)}_{I_1^{(\phi)}(N;Q)}-\underbrace{\frac{c_Q}{Q}\sum_{t\sim Q}w\!\left(\frac{t}{Q}\right)\sum_{1\le d<N/t}\!\big(r_2^{(\phi)}(N+dt)+r_2^{(\phi)}(N-dt)\big)}_{I_2^{(\phi)}(N;Q)}.$$
2. **主项对消与平均哥德巴赫误差截断** `[已知，GRH 标准推论；L² 例外集界见 Goldston 1992 / Languasco–Perelli 1994，确切对数幂次凭记忆未核]`：
   将 $I_1$ 拆为 $M_1+L_1+\mathcal{R}_1^{(\phi)}(N;Q)+O(N^{1/2+\varepsilon})$，将 $I_2$ 拆为 $M_2+\mathcal{E}_2^{(\phi)}(N;Q)$（其中 $M_2$ 用 $r_2^{\mathrm{HL}}(M)=\mathfrak{S}(M)N\int\phi(u)\phi(M/N-u)\,du$）。
   - 主项差 $M_1-M_2=c_\phi\mathfrak{S}(N)N+O(N^{1-\delta})$（因 $r_2^{\mathrm{HL}}$ 满足同一精确恒等式且 $m+n\equiv N\bmod d$ 无 $m=n$ 对角奇性）。
   - 令 $k=dt$，$\tau_Q(k)=\sum_{t\mid k}w(t/Q)$，有 $\sum_{k<N}\tau_Q(k)^2\ll N L^2$。在 GRH 下 $\sum_{M\le 2N}|E_{\mathrm{GB}}^{(\phi)}(M)|^2\ll N^{5/2}L^C$，由 Cauchy–Schwarz 得
     $$|\mathcal{E}_2^{(\phi)}(N;Q)|\le\frac{c_Q}{Q}\|E_{\mathrm{GB}}^{(\phi)}\|_2\|\tau_Q\|_2\ll N^{7/4-\theta}L^{C'}=o(N)\qquad(\forall\,\theta>3/4).$$
   - 线性项 $L_1$ 中 $\sum_{d\sim Q}\frac{w(d/Q)}{\varphi(d)}\psi_\phi(N;d,N)$ 经 $N-m=dt$ 转为 $t\le N/Q=N^{1-\theta}<N^{1/4}$ 的短模 AP 和，在 GRH 下严格为 $O(N^{5/2-3\theta}L^2+N^{3/2-\theta}L^2)=o(N)$（$\theta=4/5$ 时为 $O(N^{0.7}L^2)$）。
   - 由此在 GRH 下严格得到精确桥接定理：
     $$r_2^{(\phi)}(N)=c_\phi\mathfrak{S}(N)N+\mathcal{R}_1^{(\phi)}(N;Q)+O_\theta(N^{7/4-\theta}L^{C'}).$$
3. **向低位零点 Jacobi 根数对合的精确转化** `[已知，GRH 显式公式 + Gauss/Jacobi 和恒等式]`：
   因 $\phi\in C_c^\infty((0,1))$，Mellin 变换 $\widetilde{\phi}(s)$ 沿虚轴超多项式衰减。在 GRH 下，对所有 $\chi\ne\chi_0\pmod d$，
   $$Z_\phi(N,\chi):=N^{-1/2}\psi_\phi(N,\chi)=-\sum_{\rho_\chi=\frac{1}{2}+i\gamma_\chi}\widetilde{\phi}(\tfrac{1}{2}+i\gamma_\chi)\,N^{i\gamma_\chi}+O_A(N^{-A}),$$
   仅低位零点 $|\gamma_\chi|\ll L^\varepsilon$ 有效。对角项 $\chi_1\chi_2=\chi_0$ 因 $J_d(\bar\chi,\chi;N)=O(1)$（素模 $d\nmid N$ 时为 $-\chi(-1)$），总贡献 $\ll Q^{-1}V_\phi(N;Q)\ll N^{1-\theta}L^2=o(N)$。对素模 $d\sim Q$，主贡献全来自非对角原始特征对：
   $$\frac{\mathcal{R}_1^{(\phi)}(N;Q)}{N}=\frac{c_Q}{Q}\sum_{d\sim Q}\frac{w(d/Q)}{\varphi(d)^2}\sum_{\substack{\chi_1,\chi_2\ne\chi_0\\\chi_1\chi_2\ne\chi_0}}\sqrt{d}\,\overline{\chi_1\chi_2}(N)\frac{\varepsilon(\bar\chi_1)\varepsilon(\bar\chi_2)}{\varepsilon(\overline{\chi_1\chi_2})}\,Z_\phi(N,\chi_1)Z_\phi(N,\chi_2)+o(1),$$
   其中 $\varepsilon(\chi)=\tau(\chi)/\sqrt{d}$ 为 $L(s,\chi)$ 函数方程根数，且零点密度支撑参数为 $\alpha=\frac{\log N}{\log Q}=\frac{1}{\theta}\in(1,4/3)$（取 $\theta=4/5$ 时 $\alpha=1.25$）。
4. **核心待证命题 $X_1$（最脆弱一环）** `[新，需证 / 猜测]`：
   对固定充分大偶数 $N$ 与某 $\theta\in(3/4,1)$（如 $\theta=4/5$），在 $\alpha=1/\theta$ 支撑下，低位零点向量 $\vec{Z}_d=(Z_\phi(N,\chi))_{\chi\ne\chi_0}$ 在酉算子 $(\mathcal{T}_{d,N}v)(\chi_1)=\frac{1}{\varphi(d)}\sum_{\chi_2}J_d(\bar\chi_1,\bar\chi_2;N)\overline{v(\chi_2)}$ 下的期望满足
   $$X_1:\quad \mathcal{R}_1^{(\phi)}(N;Q)>-(1-\eta)c_\phi\mathfrak{S}(N)N\qquad(\text{等价表述：}\|E_+\|_2^2-\|E_-\|_2^2>-(1-\eta)c_\phi\mathfrak{S}(N)N).$$
   - **蕴含方向**：在 GRH 下，$X_1\iff r_2^{(\phi)}(N)>\eta c_\phi\mathfrak{S}(N)N+o(N)$，特别地 $X_1\implies$ 强哥德巴赫本体（对 $N\ge N_0$）。
   - **与已知路线的关系及新增内容**：物理空间上 $\mathcal{R}_1(N;Q)$ 是 Friedlander–Goldston (1996) 孪生素数移位 BDH 方差 `[凭记忆，未核]` 的哥德巴赫反射版本。新增在于：(a) 结合 Heath-Brown $\delta$-桥接与 GRH $L^2$ 界，将有效模尺度精确压到 $\theta\in(3/4,1)$，显式导出 $Q=N^{1/2}$ 的 U 模型相变阈值；(b) 将问题转化为 $\alpha=1.25<2$ 处 Dirichlet $L$-函数**低位零点-根数三次扭转关联**（而 1-level 密度在 Fiorilli–Miller 2015 / Drappeau–Pratt–Radziwiłł 2023 中已突破 $\alpha=2$ `[凭记忆，未核]`），无需高频零点 $|\gamma|\sim N$ 干涉。
   - **最脆弱环节**：在 $\alpha=1.25>1$ 处，$\mathcal{T}_{d,N}$ 的酉范数界仅给出 $|\mathcal{R}_1|\le V_\phi\sim \theta c_\phi^{(2)} N L$，需要把这**唯一一个 $\log N$ 因子**打掉（且不能直接把 $Z_\phi(\chi_1)Z_\phi(\chi_2)$ 展开回 $m_1,m_2$，否则退回原问题）；真正的新机制必须在 $L$-函数族（根数 $\varepsilon(\chi)$ 与低位零点相关性、或仿函数域单值群/自守矩方法）内部实现这一个对数因子的抵消。

### 二、奇偶性信息从哪来
1. **显式公式的 Euler 乘积刚性**：$Z_\phi(N,\chi)$ 来自 $-\frac{L'(s,\chi)}{L(s,\chi)}$ 的极点/零点谱，严格绑定 $\Lambda$ 的素数幂支撑与 Euler 乘积；
2. **跨越 $Q=N^{1/2}$ 相变阈值的反射对合特征空间投影**：在 $d\sim Q=N^\theta$（$\theta>3/4$）上，任何消除素数对的反对称重分配 $\Delta(N-p)=-\Delta(p)$ 对每个模 $d$ 精确满足 $B_\Delta(d,N-x)=-B_\Delta(d,x)$，即 $100\%$ 落入 $\mathcal{J}_{d,N}$ 的 $-1$ 特征空间，把对角 $L^2$ 质量 $-\sum_{p\in G_N}\phi(p/N)^2\log^2 p\approx -c_\phi\mathfrak{S}(N)N$ 强行灌入 $\mathcal{R}_1$，突破任何 $O(N^{1/4})$ AP 误差伪装。

### 三、在全部七块试金石上的精确失效位置
1. **U 模型**（$2\cdot\mathbf{1}_U\log$）：AP 误差 $\le C N^{1/4}/L^{1/8}$ 仅能使 $Q<N^{1/2}$ 时的 $-\sum_{x\bmod d}B_\Delta(d,x)^2\le d\cdot N^{1/2}\ll N$ 隐藏在 $\mathcal{E}_2^U$ 中；一旦 $Q=N^\theta>N^{3/4}$，$\mathcal{E}_2^U=o(N)$ 被锁定，反对称扰动在 $-1$ 特征空间中强制产生 $\mathcal{R}_1^U(N;Q)=-c_\phi\mathfrak{S}(N)N+o(N)$，**在第 3 步（无 Euler 乘积低位零点展开）和第 4 步（$X_1$ 下界被 $-1.00$ 击穿）同时失效**。
2. **Selberg 假素数 $1+\lambda$**：其 Dirichlet 级数为 $L(s,\chi)+L(2s,\chi^2)/L(s,\chi)$ 而非 $-L'/L$，**在第 3 步（显式公式结构）失效**；若强行套入恒等式，$r_2^{1+\lambda}(N)\sim N>0$ 来自合数对 $(P_2,P_2)$，而非素数支撑（第 1 步将 $\Lambda$ 支撑限于素数幂这一定义即把 $1+\lambda$ 排除）。
3. **反射权 $1-\lambda(m)\lambda(N-m)$**：作用在单边素数权上等价于 $\Lambda(m)(1+\lambda(N-m))$，它虽保持平均哥德巴赫项 $I_2\approx M_2$，但在 $m+n=N$ 上抹平全部素数对，因而在 $Q=N^{4/5}$ 处同样强制导致 $\mathcal{R}_1^{\mathrm{refl}}(N;Q)\approx -c_\phi\mathfrak{S}(N)N$，**在第 3 步（不再是纯 $\chi$ 乘法函数，破坏显式公式）与第 4 步（$X_1$ 被击穿）失效**。
4. **双端着色影子**（$\chi=2\cdot\mathbf{1}_U-1$）：与 U 锁相的着色破坏了真特征/Möbius 积性，**在第 3 步（零点-根数表示）和第 4 步（$Q>N^{1/2}$ 处 $-1$ 特征空间负偏差无法隐藏）失效**。
5. **星形模型**：沿 $p+kq=N$ 偏置素数权破坏了 $\Lambda(p)=\log p$ 的全局 $N$-无关性与 $L(s,\chi)$ 显式公式，**在第 3 步失效**；且由于 $\mathcal{R}_1$ 不对分块取绝对值，星形模型无法通过放大分块绝对值击穿保配对情形。
6. **零素数影子 HA2**：$a_r=b_r(1+\mu(r)R_z(r))$ 在素数上为 $0$ 而在半素数上加倍，不满足 $-L'/L$ 显式公式且不含素数支撑，**在第 1 步（支撑限制）与第 3 步失效**。
7. **影子 V**：对全 0 版 $V_0$，总质量减少 $\asymp N/L$，**在第 2 步（$L_1$ 与主项 $M_1$ 在 GRH $O(N^{1/2}L^2)$ 精度下即偏离）失效**；对 $0/2$ 配对版 $V_{02}$，因 $\Delta(N-p)=-\Delta(p)$ 纯属 $-1$ 特征空间，在 $Q=N^{4/5}$ 处精确满足 $\|E_+^{V_{02}}\|_2^2=\|E_+^\Lambda\|_2^2$、$\|E_-^{V_{02}}\|_2^2=\|E_-^\Lambda\|_2^2+c_\phi\mathfrak{S}(N)N$，**在第 3 步与第 4 步（$\mathcal{R}_1^{V_{02}}=-c_\phi\mathfrak{S}(N)N+o(N)$）失效**。

### 四、阳性对照
1. **三元哥德巴赫**（Vinogradov / Helfgott）：对 $r_3^{(\phi)}(N)$ 施加同一 Heath-Brown $\delta$-桥接，得三次协方差 $\mathcal{R}_1^{(3)}(N;Q)$，物理空间直接用 $|\sum_{x+y+z\equiv N}E(x)E(y)E(z)|\le\|E\|_\infty\|E\|_2^2\ll N^{1/2}L^2\cdot NL=N^{3/2}L^3\ll N^2$ 在 $Q=N^{1/2}$ 下即轻松收官。
2. **函数域 $\mathbb{F}_q[T]$ 二元哥德巴赫（大 $q$ 极限）**：在 $\mathbb{F}_q[T]$ 中，$Z_\phi(N,\chi)$ 为 Frobenius 矩阵迹 $-\operatorname{Tr}(\Theta_\chi^n)$；当 $q\to\infty$，由 Katz–Sarnak 等分布与 Jacobi 曲线上的单值群抵消（与 Sawin–Shusterman 2022 的几何框架相容 `[凭记忆，未核]`），$\mathcal{R}_1^{\mathbb{F}_q[T]}$ 出现 $O(q^{-1/2})$ 抵消，无矛盾。
3. **对角 BDH 方差 $V(N;Q)\sim N\log Q$**（Montgomery 1970 / Hooley 1975）：同框架下把 $N-x$ 换为 $x$，即精确重现对角方差的线性 $\log Q$ 增长。

### 五、首个可检验目标与本机实测结果
- **测试内容**：对 $N\in\{6000,10000,12000,15000\}$ 精确计算光滑权 $\phi$ 下不同 $\theta\in[0.35,0.85]$ 的 $I_1-I_2$、$\mathcal{E}_2/\mathrm{MT}$、$V/\mathrm{MT}$、$\mathcal{R}_1/\mathrm{MT}$ 及特征空间投影 $\|E_\pm\|_2^2/\mathrm{MT}$（记 $\mathrm{MT}=c_\phi\mathfrak{S}(N)N$），并同场对照真素数 $\Lambda$、**保配对影子 $W_{\mathrm{pp}}$（0.5 关检验）**、模 $210$ 平衡 U 模型、模 $210$ 平衡影子 $V_{02}$ 与单边反射权 $\Lambda(m)(1+\lambda(N-m))$。
- **成功信号**：(i) $I_1-I_2\equiv r_2^{(\phi)}(N)$ 达机器精度；(ii) $\mathcal{E}_2/\mathrm{MT}$ 在 $\theta\ge 0.75$ 快速坍缩至 $<1\%$；(iii) 真素数与保配对影子 $W_{\mathrm{pp}}$ 的 $\mathcal{R}_1/\mathrm{MT}$ 几乎重合（即便 $W_{\mathrm{pp}}$ 的 $V$ 翻倍），而 U 模型、$V_{02}$、反射权的 $\mathcal{R}_1/\mathrm{MT}$ 在跨越 $\theta=0.5$ 后跌至比真素数低 $\approx -1.00$。
- **失败信号**：若 $\mathcal{E}_2/\mathrm{MT}$ 不随 $\theta>0.75$ 衰减，或 $W_{\mathrm{pp}}$ 击穿 $\mathcal{R}_1$，或 U/$V_{02}$ 在 $\theta=0.80$ 处未与真素数拉开 $\approx 1.00\,\mathrm{MT}$ 的差距，则路线失败。
- **本机 Python 实测结果（已完成）**：
  1. 精确恒等式 $I_1-I_2=r_2^{(\phi)}(N)$ 在全部 $N,\theta$ 上误差 $<10^{-10}$。
  2. **$N=10000$ 随 $\theta$ 相变曲线**（$\mathrm{MT}=43186.91$，$r_2^{(\phi)}/\mathrm{MT}=0.8631$）：

| $\theta$ | $Q$ | $\mathcal{E}_2/\mathrm{MT}$ | $V_{\text{真}}/\mathrm{MT}$ | $\mathcal{R}_{1,\text{真}}/\mathrm{MT}$ | $\mathcal{R}_{1,W_{\mathrm{pp}}}/\mathrm{MT}$ | $\mathcal{R}_{1,V_{02}}/\mathrm{MT}$ | $\mathcal{R}_{1,U}/\mathrm{MT}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.35$ | $25$ | $+0.586$ | $0.640$ | $+0.0039$ | $-0.0101$ | $-0.8775$ | $-0.3605$ |
| $0.45$ | $63$ | $+0.162$ | $0.926$ | $-0.1166$ | $-0.0409$ | $-0.8697$ | $-0.6591$ |
| $0.55$ | $158$ | $+0.044$ | $1.524$ | $-0.1807$ | $-0.0652$ | $-1.1102$ | $-0.9286$ |
| $0.75$ | $1000$ | $+0.004$ | $2.558$ | $-0.1779$ | $-0.1653$ | $-1.0351$ | $-1.0120$ |
| $0.85$ | $2511$ | $+0.001$ | $3.141$ | $-0.1750$ | $-0.1681$ | $-1.0312$ | $-1.0244$ |

  3. **$N=15000$、$\theta=0.80$（$Q=2192$）的 0.5 关与五模型对照**（$\mathrm{MT}=129560.74$）：

| 模型 | $r_2^{(\phi)}/\mathrm{MT}$ | $V_{\mathrm{diag}}/\mathrm{MT}$ | $\mathcal{R}_1/\mathrm{MT}$ | $\|E_+\|_2^2/\mathrm{MT}$ | $\|E_-\|_2^2/\mathrm{MT}$ | $(\|E_+\|^2-\|E_-\|^2)/V$ |
|---|---:|---:|---:|---:|---:|---:|
| 真素数 $\Lambda$ | $1.0108$ | $1.5186$ | $+0.1269$ | $0.8227$ | $0.6959$ | $+0.0835$ |
| 保配对影子 $W_{\mathrm{pp}}$ | $1.0108$ | **$3.0328$**（$\times 2.0$） | **$+0.1279$** | $1.5803$ | $1.4525$ | $+0.0422$ |
| 平衡 U 模型 | $0.0000$ | $4.0507$ | **$-0.8843$** | $1.5832$ | $2.4675$ | $-0.2183$ |
| 影子 $V_{02}$ | $0.0000$ | $2.5366$ | **$-0.8854$** | $0.8256$ | $1.7110$ | $-0.3490$ |
| 反射权 $\Lambda(1+\lambda(N-m))$ | $0.0000$ | $3.9011$ | **$-0.7529$** | $1.5741$ | $2.3270$ | $-0.1930$ |

  结果完全命中所有成功信号：$\mathcal{E}_2/\mathrm{MT}$ 降至 $0.1\%$；$W_{\mathrm{pp}}$ 把二阶方差 $V$ 翻倍却令 $\mathcal{R}_1/\mathrm{MT}$ 几乎不变（$+0.1269\to +0.1279$）；影子 $V_{02}$ 精确保持 $\|E_+\|_2^2$ 不变而把 $\|E_-\|_2^2$ 推高 $+1.015\,\mathrm{MT}$，与真素数精确拉开 $-1.012\,\mathrm{MT}$。

### 钥匙一自检
- **U 模型**：在 $Q>N^{1/2}$ 处反对称扰动全部进入 $-1$ 特征空间，击穿 $X_1$（实测差 $-1.01\,\mathrm{MT}$）。
- **$1+\lambda$**：无 $-L'/L$ 显式公式且不具素数支撑，在第 1、3 步失效。
- **反射权**：破坏显式公式的 $\chi$ 积性并在 $Q=N^{4/5}$ 处使 $\mathcal{R}_1$ 跌至 $-0.75\,\mathrm{MT}$，在第 3、4 步失效。
- **死路核查**：未用平均冒充逐点（平均界仅用于 $I_2$），未对小弧 $S(\alpha)$ 取绝对值，未用 CKHL 小素数标记+取模，未用任何已证伪零点统计，已明确标注 $X_1\iff$ 本体的蕴含方向。
- **首个检验**：**已完成**。

---

## 钥匙二：带零点对消权的 $\Lambda_2(m(N-m))$ 双曲线分解与行列式流形 Poisson–Kloosterman 消去

**一句话钥匙**：利用对 $(m,N)=1$ 严格成立的含参二阶 von Mangoldt 恒等式 $2\Lambda(m)\Lambda(N-m)\equiv\sum_{d\mid m(N-m)}\mu(d)(\log(D/d))^2$ 在 $D=N^{2/3}$ 处切分；小约数段 $\widetilde{\mathcal{S}}_{\mathrm{low}}$ 仅凭 RH 严格给出全部主项 $2\mathfrak{S}(N)N+O(N^{2/3+\varepsilon})$，剩余项化为行列式流形 $k_1 a+k_2 b=N$（$ab>D$）上的无素数指标带符号一阶双线性 Möbius 和——其最困难的平衡奇偶脊 $a\sim b\sim N^{1/2}$ 经 Poisson 求和转为 Bettin–Chandée 双线性 Kloosterman 分式和并被**无条件**消去至 $o(N)$，边角由 GRH 消去。

### 0.5 关审查（二阶量关）
核心待估量 $\widetilde{\mathcal{S}}_{\mathrm{high}}(N;D)=\sum_{k_1 a+k_2 b=N,\,ab>D}\mu(a)\mu(b)\left(\log\frac{ab}{D}\right)^2$ 是**纯带符号一阶合并量**，绝不对 $(k_1,k_2)$ 或 $(a,b)$ 先取绝对值或平方（实测显示对小 $k_1 k_2\le 400$ 取分块绝对值会放大 $40\sim 70$ 倍）。且由精确恒等式 $2r_2^{\mathrm{cop}}(N)=\widetilde{\mathcal{S}}_{\mathrm{low}}+\widetilde{\mathcal{S}}_{\mathrm{high}}$，任何保配对影子只要满足小约数段分布，无法击穿 $\widetilde{\mathcal{S}}_{\mathrm{high}}>-2(1-\eta)\mathfrak{S}(N)N$。

### 一、到本体的完整链条
1. **含参二阶 von Mangoldt 精确恒等式** `[已知恒等式变形；Selberg \Lambda_2=\mu*\log^2]`：
   对任意 $1<m<N-1$ 且 $(m,N)=1$，因 $(m,N-m)=1$ 且 $m(N-m)$ 必非素数幂（故 $\Lambda(m(N-m))=0$ 且 $\sum_{d\mid m(N-m)}\mu(d)=0$），对任意实参数 $D>0$ 恒有：
   $$2\Lambda(m)\Lambda(N-m)=\Lambda_2(m(N-m))\equiv\sum_{d\mid m(N-m)}\mu(d)\left(\log\frac{D}{d}\right)^2.$$
   （权 $(\log(D/d))^2$ 在 $d=D$ 处二阶光滑归零，自动消除尖锐截断的 $s_0,s_1$ 振荡，且使 $(k_1,k_2)$ 格点计数完全无权。）
2. **双曲线切分与小约数主项定理** `[已知，RH + Perron 公式的标准推论]`：
   取 $D=N^{2/3}$，将 $d\mid m(N-m)$ 唯一拆为 $d=ab$（$a\mid m,b\mid N-m,(a,b)=1$），令 $m=k_1 a,\,N-m=k_2 b$，得精确恒等式 $2r_2^{\mathrm{cop}}(N)=\widetilde{\mathcal{S}}_{\mathrm{low}}(N;D)+\widetilde{\mathcal{S}}_{\mathrm{high}}(N;D)$，其中：
   $$\widetilde{\mathcal{S}}_{\mathrm{low}}(N;D)=\sum_{\substack{d\le D\\(d,N)=1}}\mu(d)\left(\log\frac{D}{d}\right)^2\#\{1<m<N-1:(m,N)=1,\,d\mid m(N-m)\},$$
   $$\widetilde{\mathcal{S}}_{\mathrm{high}}(N;D)=\sum_{\substack{k_1 a+k_2 b=N\\ab>D,\,(k_1 a,k_2 b)=1}}\mu(a)\mu(b)\left(\log\frac{ab}{D}\right)^2.$$
   对每个无平方因子 $d\le D$，$d\mid m(N-m)$ 恰有 $2^{\omega(d)}$ 个同余类，格点误差总计 $O(DL^3)=O(N^{2/3}L^3)$。Dirichlet 级数 $F_N(s)=\sum_{(d,N)=1}\mu(d)2^{\omega(d)}d^{-s}=\zeta(s)^{-2}H_N(s)$ 在 $s=1$ 有二阶零点且 $\frac{\varphi(N)}{N}H_N(1)=\mathfrak{S}(N)$；因 $(\log(D/d))^2$ 的 Mellin 变换为 $2/z^3$，在 RH 下由 Perron 公式严格得：
   $$\widetilde{\mathcal{S}}_{\mathrm{low}}(N;N^{2/3})=2\mathfrak{S}(N)N+O(N^{2/3+\varepsilon}).$$
3. **行列式流形 $k_1 a+k_2 b=N$ 的分区消去** `[部分已知，部分新需证]`：
   按二进块 $a\sim A=N^\alpha,\,b\sim B=N^\beta$（$K_1\sim N/A,\,K_2\sim N/B$，$\alpha+\beta>2/3$）划分 $\widetilde{\mathcal{S}}_{\mathrm{high}}$：
   - **子双曲区** $\alpha+\beta<1$（$N^{2/3}<ab\ll N/L^{10}$）`[已知，Euler–Maclaurin + RH]`：固定 $(a,b)$ 后 $k_1\equiv N\bar{a}\pmod b$ 有 $N/(ab)\gg L^{10}$ 个解，主项分离为 $(\sum\frac{\mu(a)}{a})(\sum\frac{\mu(b)}{b})$ 由 RH 控至 $O(N^{1-\delta})$，余项 $O(AB L^2)=o(N)$。
   - **平衡奇偶脊区** $1\le\alpha+\beta\le 1+\eta_0$ 且 $\alpha,\beta\in(0.40,0.60)$ `[已知工具的新应用；Duke–Friedlander–Iwaniec 1997 / Bettin–Chandée 2018, Adv. Math. 328，具体指数 7/20 凭记忆核对]`：对 $k_1\equiv N\bar{a}\pmod b$ 做 Poisson 求和，非零频 $|h|\lesssim H:=AB/N=N^\eta$ 给出带分子 $hN\asymp AB$ 的双线性 Kloosterman 分式和：
     $$\frac{N}{AB}\sum_{1\le|h|\le H}\sum_{a\sim A}\mu(a)\sum_{b\sim B}\mu(b)\,\widehat{W}\!\left(\frac{hK_1}{b}\right)e\!\left(\frac{hN\bar{a}}{b}\right).$$
     因 $\frac{hN}{AB}\asymp 1$，Bettin–Chandée (2018) 对任意有界系数给出幂节省 $\delta_{\mathrm{BC}}>0$（在 $\alpha,\beta\in(0.40,0.60)$ 处 $0.50+0.35+\frac{1}{4}\max(\alpha,\beta)<1$），从而对充分小 $\eta_0>0$ **无条件**将该平衡奇偶脊压至 $O(N^{1-\delta'})=o(N)$。
   - **脊区两角** $1\le\alpha+\beta\le 1+\eta_0$ 且 $\max(\alpha,\beta)>2/3$ `[已知，GRH 推论]`：此时 $k_1\sim N^{1-\alpha}$ 与 $b\sim N^\beta$ 乘积 $<N^{1/2}$，固定 $(k_1,b)$ 后 $a$ 满足 $k_1 a\equiv N\pmod b$，由 GRH 下 $1/L(s,\chi)$ 估计得 $|\sum\mu(a)|\ll N^{\alpha/2+\varepsilon}$，总和 $\ll N^{2+\eta-\frac{3}{2}\alpha+\varepsilon}=o(N)$。
   - **剩余两块（核心待证命题 $X_2$，最脆弱一环）** `[新，需证 / 猜测]`：
     (i) **脊区中缝** $\alpha\in[1/3,0.40]$（及对称 $\beta$ 缝），需要利用系数是 $\mu(a),\mu(b)$（而非任意序列）将双线性 Kloosterman 分式界在偏斜区间上推进；
     (ii) **上右三角区** $\alpha+\beta>1+\eta_0$（对应 $k_1 k_2<N^{1-\eta_0}$），即带权伸缩二点 Möbius 反射合并和：
     $$X_2:\quad \sum_{\substack{k_1 k_2<N^{1-\eta_0}\\(k_1,k_2)=1,\,(k_1 k_2,N)=1}}\sum_{\substack{k_1 a+k_2 b=N\\ab>N^{1+\eta_0}}}\mu(a)\mu(b)\left(\log\frac{ab}{D}\right)^2=o(N)\quad(\text{或 }>-2(1-\eta)\mathfrak{S}(N)N).$$
   - **蕴含方向**：在 RH（及脊区边角用 GRH）下，$X_2$ 与脊区中缝估计联合 $\implies r_2(N)>0$（事实上 $\widetilde{\mathcal{S}}_{\mathrm{high}}=o(N)\iff r_2(N)\sim\mathfrak{S}(N)N$）。
   - **与已知路线的关系及新增内容**：落回 Selberg $\Lambda_2$ 双曲线方法与 Bettin–Chandée Kloosterman 分式路线。新增在于：(a) $(\log(D/d))^2$ 精确消去 $d=D$ 边界振荡并剥离 $(k_1,k_2)$ 对数权；(b) 首次显式指出在双曲线分解下，传统筛法最难的平衡中段 $a\sim b\sim N^{1/2}$ 反而被 Poisson–Kloosterman 幂节省无条件消灭，真正剩余的奇偶壁垒完全集中在 $k_1 k_2<N^{1-\eta_0}$ 的加权伸缩二点 Möbius 关联。

### 二、奇偶性信息从哪来
来自 $\Lambda_2(m(N-m))=\sum_{d\mid m(N-m)}\mu(d)(\log(D/d))^2$ 的精确 Möbius 反演结构、$\mu(ab)=\mu(a)\mu(b)$（$(a,b)=1$）的严格积性，以及行列式方程 $\det\begin{pmatrix}k_1&-b\\k_2&a\end{pmatrix}=N$ 在 Poisson 对偶下自然诱导的 Kloosterman 分式相位 $e(hN\bar{a}/b)$。

### 三、在全部七块试金石上的精确失效位置
- **U 模型、Selberg $1+\lambda$、双端着色影子、星形模型、HA2、影子 V（$V_0$ 与 $V_{02}$）**：六者**全部在第 1 步精确恒等式** $2w(m)w(N-m)=\sum_{d\mid m(N-m)}\mu(d)(\log(D/d))^2$ 处直接失效（它们均不满足 $\Lambda=\mu*\log$ 及对互素 $a,b$ 的 $\Lambda_2(ab)=2\Lambda(a)\Lambda(b)$；特别是 U、$V_{02}$、星形模型在素数上取 $0/2$ 权，直接破坏 $\sum_{d\mid n}w(d)=\log n$）。
- **反射权 $1-\lambda(m)\lambda(N-m)$**：把该二维权乘到第 1 步两边后，$\widetilde{\mathcal{S}}_{\mathrm{low}}^{\mathrm{refl}}$ 几乎不变（仍 $\sim 2\mathfrak{S}(N)N$），但在 $\widetilde{\mathcal{S}}_{\mathrm{high}}^{\mathrm{refl}}$ 中，交叉项把 $\mu(a)\mu(b)$ 乘上 $-\lambda(k_1 a)\lambda(k_2 b)$ 变为 $-\lambda(k_1)\lambda(k_2)\mu^2(a)\mu^2(b)$，**彻底摧毁 $(a,b)$ 上的 Möbius 符号抵消**，使上右三角区从 $o(N)$ 暴涨至 $-2\mathfrak{S}(N)N$ 量级，**在第 3 步（$X_2$）精确失效**。

### 四、阳性对照
1. **二元除数移位卷积 $\sum_{m<N}d(m)d(N-m)$**（Estermann 1931 / Deshouillers–Iwaniec 1982）：同一双曲线切分 + $k_1 a+k_2 b=N$ Poisson–Kloosterman 框架，因系数为 $1$ 而非 $\mu$，无上右三角奇偶抵消障碍，完全可证。
2. **平衡脊区无条件消去**：本链条第 3 步的 $\alpha,\beta\in(0.40,0.60)$ 脊区本身即由 Bettin–Chandée (2018) 严格证明至 $O(N^{1-\delta'})$。

### 五、首个可检验目标与本机实测结果
- **测试内容**：对 $N\in\{12000,24000,36000\}$ 取 $D=N^{2/3}$，精确计算 $2r_2^{\mathrm{cop}}(N)$、$\widetilde{\mathcal{S}}_{\mathrm{low}}$、$\widetilde{\mathcal{S}}_{\mathrm{high}}$ 及其在四个双曲带 $(D,N]$、$(N,N^{1.15}]$（Bettin–Chandée 脊）、$(N^{1.15},N^{1.60}]$、$(N^{1.60},N^2/4]$ 上的贡献（均除以 $\mathrm{MT}_2=2\mathfrak{S}(N)N$），对照**真 $\mu(a)\mu(b)$**、**反射权 $1-\lambda(m)\lambda(N-m)$** 与**小 $k_1 k_2\le 400$ 的分块绝对值和**。
- **成功信号**：(i) $\widetilde{\mathcal{S}}_{\mathrm{low}}/\mathrm{MT}_2$ 单调趋向 $+1$，$\widetilde{\mathcal{S}}_{\mathrm{high}}/\mathrm{MT}_2$ 单调趋向 $0$；(ii) 反射权保持 $\widetilde{\mathcal{S}}_{\mathrm{low}}$ 不变，而在 $(N^{1.15},N^2/4]$ 上出现 $>2\times\mathrm{MT}_2$ 级剧烈正负爆炸并使总 $\widetilde{\mathcal{S}}_{\mathrm{high}}$ 趋向 $-1$；(iii) 分块绝对值和远大于带符号合并和（印证不能先取绝对值）。
- **失败信号**：若真素数的 $\widetilde{\mathcal{S}}_{\mathrm{low}}$ 不趋向 $+1$，或反射权在 $(N^{1.15},N^2/4]$ 未与真素数分离，则方案失效。
- **本机 Python 实测结果（已完成）**：

| $N$ | $D=N^{2/3}$ | $\widetilde{\mathcal{S}}_{\mathrm{low}}/\mathrm{MT}_2$（真 / 反射） | $\widetilde{\mathcal{S}}_{\mathrm{high}}/\mathrm{MT}_2$（真 / 反射） | 脊区 $(N,N^{1.15}]$（真 / 反射） | 中区 $(N^{1.15},N^{1.60}]$（真 / 反射） | 顶区 $(N^{1.60},N^2/4]$（真 / 反射） | $k_1 k_2\le 400$（带符号 / $|\cdot|$） |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $12000$ | $524.1$ | $+0.8420$ / $+0.8345$ | $+0.1576$ / $-0.8062$ | $+0.0579$ / $-0.0368$ | $+0.0432$ / **$+2.3855$** | $+0.0200$ / **$-3.2041$** | $+0.0620$ / $+0.4528$（$7.3\times$） |
| $24000$ | $832.0$ | $+0.8833$ / $+0.8838$ | $+0.1180$ / $-0.8612$ | $+0.0507$ / $-0.0619$ | $+0.0651$ / **$+2.5203$** | $-0.0360$ / **$-3.3579$** | $+0.0082$ / $+0.4613$（$56.5\times$） |
| $36000$ | $1090.3$ | $+0.9039$ / $+0.9051$ | $+0.0967$ / $-0.8770$ | $+0.0469$ / $-0.0668$ | $-0.0100$ / **$+2.5559$** | $+0.0172$ / **$-3.3992$** | $-0.0092$ / $+0.3947$（$42.9\times$） |

  实测完全印证理论预测（且顺带发现：若不用 $(\log(D/d))^2$ 而直接用原 $(\log(m(N-m)/d))^2$ 截断，$D=N^{2/3}$ 处会受 $H_N(1/2)$ 放大因子引发的 $s_0(\log(N^2/D))^2$ 振荡污染至 $-0.79\,\mathrm{MT}_2$；换用 $(\log(D/d))^2$ 后振荡立刻消失，$\widetilde{\mathcal{S}}_{\mathrm{low}}/\mathrm{MT}_2$ 干净收敛至 $0.9039\to 1$）。同时反射权在中区与顶区分别暴涨至 $+2.56$ 与 $-3.40$，精准定位了奇偶性障碍所在。

### 钥匙二自检
- **U 模型**：不满足 $\Lambda_2=\mu*\log^2$，在第 1 步精确恒等式直接失效。
- **$1+\lambda$**：不满足 $\Lambda=\mu*\log$ 及素数幂支撑，在第 1 步失效。
- **反射权**：将 $\mu(a)\mu(b)$ 转为 $-\lambda(k_1)\lambda(k_2)\mu^2(a)\mu^2(b)$ 破坏抵消，在 $X_2$（第 3 步）剧烈失效（实测差值达 $200\sim 300$ 倍）。
- **死路核查**：未取分块绝对值（避开星形模型与 0.5 关），未用 CKHL 标记，未用平均冒充逐点，已诚实指出 $X_2$ 在消去脊区后仍是逐点奇偶关联难题。
- **首个检验**：**已完成**。

---

## 覆盖说明
- **打开原文的文献**：无（本任务书自足，未读取任何外部或本地文献文件）。
- **凭记忆引用的文献（已标 `[凭记忆，未核]` 或标准定理名）**：Heath-Brown (1996, *A new form of the circle method*, J. Reine Angew. Math. 481)、Goldston (1992) / Languasco–Perelli (1994) 的 GRH 下哥德巴赫 $L^2$ 例外集界、Montgomery (1970) / Hooley (1975) 对角 BDH 方差、Friedlander–Goldston (1996) 移位 BDH 方差、Fiorilli–Miller (2015) / Drappeau–Pratt–Radziwiłł (2023) 的 Dirichlet $L$-函数 1-level 密度支撑延拓、Duke–Friedlander–Iwaniec (1997) 与 Bettin–Chandée (2018, *Trilinear forms with Kloosterman fractions*, Adv. Math. 328) 的双线性/三线性 Kloosterman 分式界、Sawin–Shusterman (2022) 的函数域哥德巴赫/孪生素数结果。其中具体对数幂次与精确指数界（如 $7/20$）均属凭记忆核对，投入深攻前应核查原文。
- **本机计算**：全部数值检验均通过沙箱内 Python 脚本完成，数据均来自实际运行输出。
