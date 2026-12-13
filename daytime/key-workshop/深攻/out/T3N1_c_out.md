直接切入**信息论 / 熵**问题：在粗补数 $\mathcal{R}_z := \{r \in (N/2, N) : P^-(r) > z,\, \mu^2(r)=1\}$（$z = \exp(0.35 L^{4/5})$，$L = \log N$）上，单纯看边缘符号熵 $H_a(\mu(r) \mid r \in \mathcal{R}_z)$（HA2 为 $0$，真素数预期为 $\log 2$）与哥德巴赫猜想等价，属于循环刻画。要得到**可计算且非循环**的熵/复杂度差异并转化为带符号和式上界，必须在**固定单个偶数 $N$**下度量"补数端全局积性结构与素数端权函数之间的耦合信息量"。

下面给出 **2 个**严格绕开"标记 + 未标记取绝对值"阴性检查、在全部 6 个试金石上显式失效、且经过小规模数值检验的方案。

---

## 想法 1：合数移项后的"大素因子纤维信道广义相对熵（Csiszár $I$-散度）"

### 1. 一句话
先把首块 $B_{0,z}$ 中的素数项移项消去（零素数未命中集），再以合数最小素因子 $q = P^-(r) \in (z, N^{1/2-\eta}]$ 做无遗漏纤维翻转 $\mu(qm) = -\mu(m)$，将带符号误差 $|\sum_j B_{j,z} + \tfrac{1}{2}P - \tfrac{1}{2}M|$ 严格界定为纯非负"素数纤维测度"的**广义相对熵（$I$-散度）** $D_{\mathrm{I}}(F_H(\cdot; a) \| \bar{F}_H)$ 之加权和——HA2 在全尺度上满足 $D_{\mathrm{I}}/\bar{Z}_H \ge 2\log 2 - 1 \approx 0.386$，真素数预期为 $o(L^{-1})$。

### 2. 入场表五项
* **打哪个缺口（蕴含方向）**：打合并和形式 $B_z := \sum_{j \ge 0} B_{j,z}$ 的上界（任务书已指明只需控制 $|\sum_j B_{j,z}|$，弱于 $D_z$）。由精确恒等式 $P = O + C - B_z + o(M)$ 与 $B_z = -\tfrac{1}{2}P + B_z^{\mathrm{comp}}$ 移项得
  $$\frac{1}{2} P = O + C - B_z^{\mathrm{comp}} + o(M) = \frac{1}{2} M + \sum_{H} \mathcal{R}_H(a) + O\big((h^{3/2-\sqrt{2}} + \eta) M\big),$$
  故只需 $\sum_H |\mathcal{R}_H(a)| \le \frac{1}{4} M$ 即可直接推出 $P > 0$（等价于控制补数端符号偏差，且完全不要求分离逐块 $|B_{j,z}|$）。
* **奇偶性信息来源及为何不被 HA2 保留**：
  * **数学对象**：对二进尺度 $H \in [z, N^{1/2-\eta}]$（$\mathcal{Q}_H := \mathbb{P} \cap (H, 2H]$）和粗余因子 $m \in \mathcal{M}_H := \{m \in [N/(4H), N/H] : P^-(m) > 2H,\, \mu^2(m)=1\}$，定义非负**素数纤维测度**及其光滑参考测度：
    $$F_H(m; a) := \sum_{\substack{q \in \mathcal{Q}_H \\ N/2 < qm < N}} a_{qm}, \qquad \bar{F}_H(m) := \mathfrak{S}(N) \sum_{\substack{q \in \mathcal{Q}_H \\ N/2 < qm < N}} 1, \qquad \bar{Z}_H := \sum_{m \in \mathcal{M}_H} \bar{F}_H(m),$$
    以及 **Csiszár 广义相对熵（$I$-散度）** 与 **纤维-符号互信息**：
    $$D_{\mathrm{I}}(F_H(\cdot; a) \| \bar{F}_H) := \sum_{m \in \mathcal{M}_H} \left(F_H(m; a)\log\frac{F_H(m; a)}{\bar{F}_H(m)} - F_H(m; a) + \bar{F}_H(m)\right), \qquad I\big(\mu(\mathbf{m});\, F_H(\mathbf{m}; a)\big).$$
  * **为何不被 HA2 保留**：当 $z > z_0 = \exp(\sqrt{L})$ 时，对任意 $m \in \mathcal{M}_H, q \in \mathcal{Q}_H$ 有 $R_{z_0}(qm) = 1$ 与 $\mu(qm) = -\mu(m)$，故 $a_{qm}^{\mathrm{HA2}} = b_{qm}(1 - \mu(m))$。这导致：(i) 在**多因子区** $H \le N^{1/3}$（$\mathcal{M}_H$ 同时含 $\mu(m)=\pm 1$），$\mu(m)=+1$ 时 $F_H(m; a^{\mathrm{HA2}}) \equiv 0$，$\mu(m)=-1$ 时 $F_H(m; a^{\mathrm{HA2}}) \approx 2\bar{F}_H(m)$，互信息坍缩到最大值 $\log 2 - o(1)$，且 $D_{\mathrm{I}}/\bar{Z}_H \to \log 2 \approx 0.693$；(ii) 在**半素数区** $H \in (N^{1/3}, N^{1/2-\eta}]$（此时 $m$ 必为素数，$\mu(m) \equiv -1$），$F_H(m; a^{\mathrm{HA2}}) \approx 2\bar{F}_H(m)$ 整体翻倍，故 $D_{\mathrm{I}}/\bar{Z}_H \to 2\log 2 - 1 \approx 0.386$。普通除数统计之所以检测不到 HA2，是因为 $q$ 跑遍整数时 $\mu(q)R_{z_0}(q)$ 正负相消；而一旦沿素数纤维 $q \in \mathcal{Q}_H$（$\mu(q) \equiv -1$）切片，HA2 的全域符号锁定立刻以 $O(1)$ 量级的 $I$-散度暴露无遗。
* **在 6 个试金石上各自在哪一步失效**：
  1. **U 模型**：若将两端素数均替换为 $U$（无 $u+u'=N$），则 $1_U(r)$ 不满足第 1 步精确恒等式 $1_{\mathbb{P}}(r) = (1-\mu(r))H(r)+G(r)$（第 1 步失效）；若仅素数端换为 $w_U = 2\mathbf{1}_U \log$ 而补数端保留真 $\mu$，因 $U$ 保持所有等差数列误差 $\le C N^{1/4}$ 故 $O(w_U) \sim M$，若强行构造 $w_U$ 压低 $P(w_U, \mathbb{P})$ 则必然通过合数纤维偏置迫使 $D_{\mathrm{I}}(F_H(\cdot; w_U)\|\bar{F}_H)$ 增大（第 5 步失效）。
  2. **Selberg 假素数 $1+\lambda(m)$**：补数端替换后在素数上为 $0$，不满足第 1 步恒等式；素数端取 $a_r = 1+\lambda(N-r)$ 时，缺少素数密度 $1/L$，第 2 步平衡半素数尾巴质量放大为 $\eta M L \gg M$（无法被 Selberg 上界筛压到 $O(\eta M)$），且第 5 步纤维 $I$-散度依赖 $\lambda$ 移位卷积而非素数双线性浓度（第 2、5 步失效）。
  3. **反射权 $1-\lambda(m)\lambda(N-m)$**：在素数端退化为 $w(m)(1+\lambda(N-m))$；粗补数上 $\lambda(qm) = -\mu(m)$，使 $F_H(m; a^{\mathrm{ref}}) = (1-\mu(m))F_H(m; w)$，与 HA2 一样在全尺度上 $D_{\mathrm{I}}/\bar{Z}_H \ge 2\log 2 - 1$（第 5 步失效）。
  4. **双端着色影子**（$\nu_c = \mu^2 - c(\mu^2-\mu)$）：$c = 1+\chi$ 破坏了全域积性，$\nu_c(qm) \neq -\nu_c(m)$，导致第 2 步最小素因子纤维符号翻转恒等式直接失效。
  5. **星形加权模型**：沿 $p + mq = N$ 按 $\mu(m)$ 偏置素数权，等价于直接将纤维和 $F_H(m; a^{\mathrm{star}})$ 沿 $\mu(m)$ 极化，导致 $I(\mu(\mathbf{m}); F_H) \ge c > 0$ 与 $D_{\mathrm{I}}/\bar{Z}_H \ge c' > 0$（第 5 步直接失效）。
  6. **HA2 影子**：全尺度 $D_{\mathrm{I}}/\bar{Z}_H \ge 2\log 2 - 1 \approx 0.386$（第 5 步失效），且因 $b_r$ 支撑密度为 $V(z_0) \asymp L^{-1/2}$ 而非 $L^{-1}$，第 2 步平衡半素数尾巴膨胀为 $\eta M \sqrt{L} \gg M$（第 2 步亦失效）。
* **阳性对照**：
  1. 对偶数 $N \in [X, 2X]$ 取平均时，由圆法/大筛法可得平均纤维 $\chi^2$/$I$-散度 $\ll L^{-A}$，重现**几乎所有偶数满足哥德巴赫猜想**（Estermann / Montgomery–Vaughan）。
  2. 对单个固定 $N$ 及小尺度 $H \in [z, N^{o(1)}]$，由基本筛法 + Bombieri–Vinogradov（或 GRH）可无条件重现纤维一阶均值渐近 $\sum_{m \in \mathcal{M}_H} F_H(m; w) = (1 + O(L^{-A}))\bar{Z}_H$。
* **首个可检验目标（含小规模数值对照）**：
  * **理论首个目标**：在固定 $N$ 与小尺度带 $H \in [z, \exp(L^{9/10})]$ 上，证明真素数纤维二阶矩上界 $\sum_{m \in \mathcal{M}_H} F_H(m; w)^2 / \bar{F}_H(m) \le (1 + o(L^{-2/5-\delta})) \bar{Z}_H$（注意一阶矩在此带已知，故只需纯上界即可得 $D_{\mathrm{I}} \le D_{\chi^2} = o(L^{-2/5-\delta})\bar{Z}_H$）。
  * **数值对照（已在本地 `run.py` 实测，$N = 10^6, z_0 = 7$ 渐近区模拟）**：
    * 多因子区 $H \in (7, 95]$（$H < N^{1/3}$）：真素数 $\mathbb{E}[F/\bar{F} \mid \mu=+1] = 1.151$, $\mathbb{E}[F/\bar{F} \mid \mu=-1] = 1.004$，$D_{\mathrm{I}}/\bar{Z} = 0.323$（纯由 $|Q|=20$ 的泊松散粒噪声 $O(L/|Q|)$ 主导）；HA2 呈现精确两极分化 $\mu=+1 \to 0.0000$, $\mu=-1 \to 2.0740$，$D_{\mathrm{I}}/\bar{Z} = 0.493$。
    * 半素数区 $H \in (100, 400]$（$H > N^{1/3}, |Q|=53$）：真素数 $\mathbb{E}[F/\bar{F}] = 0.9875$，$D_{\mathrm{I}}/\bar{Z}$ 降至 **$0.133$**；HA2 钉死在 $\mathbb{E}[F/\bar{F}] = 2.0732$，$D_{\mathrm{I}}/\bar{Z} = \mathbf{0.451} > 2\log 2 - 1$。
    * **成功/失败信号**：随 $N$ 增大（$\lambda_H \asymp H/(L\log H) \to \infty$），成功信号为真素数全尺度 $D_{\mathrm{I}}/\bar{Z}_H \ll L^{-1/2}$ 而 HA2 恒 $\ge 0.386$；失败信号为真素数在任一尺度带出现非散粒噪声的 $O(1)$ 方差平台。

### 3. 论证骨架
1. **[已知，任务书给定恒等式 + 初等移项]** 在平方自由 $r > 1$ 上由 $1_{\mathbb{P}}(r) = (1-\mu(r))H(r)+G(r)$ 及 $H(p')=\tfrac{1}{2}, \mu(p')=-1$（对素数 $p'$），将 $B_z = \sum_{r \in \mathcal{R}_z} w(N-r)\mu(r)H(r)$ 拆出素数项 $-\tfrac{1}{2}P$ 并移项，得精确恒等式
   $$\frac{1}{2} P = O + C - B_z^{\mathrm{comp}} + O(M \log z / L), \qquad B_z^{\mathrm{comp}} := \sum_{\substack{r \in \mathcal{R}_z \\ r\text{ 合数}}} w(N-r)\mu(r)H(r).$$
   *（实测 $N=2\cdot 10^5$ 恒等式误差为 `0.000000`；此步把素数 $r$ 移出待控和式，彻底规避阴性检查。）*
2. **[已知，Selberg 上界筛 + 唯一最小素因子分解]** 每个合数 $r \in \mathcal{R}_z$ 唯一表为 $r = qm$，$q = P^-(r) \in (z, \sqrt{N}]$，$P^-(m) > q$，且 $\mu(qm) = -\mu(m)$（非平方自由贡献 $O(N/z)$）。对最右端平衡半素数尾巴 $q \in (N^{1/2-\eta}, \sqrt{N}]$（取固定 $\eta \in (0, h)$），$m$ 必为素数且 $H(qm)=\tfrac{1}{2}$，由二维 Selberg 上界筛（对固定 $q$ 筛 $m$ 与 $N-qm$ 同为素数）无条件得该尾巴绝对质量 $\le C \eta M \le M/20$。其余全部合数无遗漏地落入二进带 $H \in [z, N^{1/2-\eta}]$。
3. **[新，需证（但初等常规）]** 由 $H(qm) = \sum_{d \mid m}\mu(d)\big[f(\frac{\log d}{\log(qm)}) - f(\frac{\log(qd)}{\log(qm)})\big]$ 与 $\|f'\|_\infty = O(1/h)$，在 $q \in (H, 2H]$ 内将 $\log q$ 替换为 $\log H$，记作与 $q$ 无关的 $\Delta_H H(m)$，泰勒误差至多 $O(\frac{\tau(m)}{h L})$，对全部粗补数求和贡献 $O(\frac{T_z}{hL}) = O(M h^{-1} L^{-3/5}) = o(M)$。故
   $$B_z^{\mathrm{comp}} = -\sum_{H} \sum_{m \in \mathcal{M}_H} \mu(m) \Delta_H H(m) F_H(m; w) + O(\eta M) + o(M).$$
4. **[已知，由恒等式在常密度 $\mathfrak{S}(N)$ 上的求值 + 素数定理]** 将 $F_H(m; w) = \bar{F}_H(m) + (F_H(m; w) - \bar{F}_H(m))$ 拆分。由同一恒等式 $1_{\mathbb{P}} = (1-\mu)H+G$ 在常密度 $\mathfrak{S}(N)$ 上求和（仅需素数定理 $\sum_{d \le Y}\frac{\mu(d)}{d}\log d = -1+o(1)$），主项自动给出精确抵消：
   $$\sum_H \sum_{m \in \mathcal{M}_H} \mu(m) \Delta_H H(m) \bar{F}_H(m) = -B_{z,\mathrm{const}}^{\mathrm{comp}} + O(\eta M) = -\frac{1}{2} M + O\big((h^{3/2-\sqrt{2}}+\eta)M\big).$$
   代入第 1 步即得精确偏差公式：
   $$P = M + 2\sum_H \mathcal{R}_H(w) + O\big((h^{3/2-\sqrt{2}} + \eta)M\big), \qquad \mathcal{R}_H(w) := \sum_{m \in \mathcal{M}_H} \mu(m)\Delta_H H(m)\big(F_H(m; w) - \bar{F}_H(m)\big).$$
5. **[已知，Csiszár $I$-散度 / 变分不等式]** 对所有 $x \ge 0$ 成立精确初等不等式 $(x-1)^2 \le 2(x\log x - x + 1)\cdot \frac{x+2}{3}$（仅在 $x=1$ 取等），由 Cauchy–Schwarz 立得带符号和式向非负 $I$-散度的严格转化：
   $$|\mathcal{R}_H(w)| \le \sqrt{2\, D_{\mathrm{I}}\big(F_H(\cdot; w) \,\|\, \bar{F}_H\big) \cdot \sum_{m \in \mathcal{M}_H} \Delta_H H(m)^2 \left(\frac{1}{3} F_H(m; w) + \frac{2}{3} \bar{F}_H(m)\right)}.$$
6. **[猜测 / 最脆弱的一步]** 证明真素数纤维测度在全尺度 $H \in [z, N^{1/2-\eta}]$ 上满足相对熵收敛界
   $$D_{\mathrm{I}}\big(F_H(\cdot; w) \,\|\, \bar{F}_H\big) \ll \bar{Z}_H \cdot L^{-2/5 - 2c - \delta}$$
   （其中 $\big(\mathbb{E}_{\bar{F}_H}[\Delta_H H(\mathbf{m})^2]\big)^{1/2} \lesssim (\log(N/H)/\log H)^c$，见下方参数核算）。由于 $\sum_H \bar{Z}_H \asymp M \int_{0.35 L^{-1/5}}^{1/2} t^{-2}\,dt \asymp M L^{1/5}$，对 $H$ 求和即得 $\sum_H |\mathcal{R}_H(w)| = o(M)$，推出 $P \sim M$。

**最脆弱的一步**：第 6 步。利用 $D_{\mathrm{I}} \le D_{\chi^2}$，它归结为控制 3-自由度双线性素数对二阶矩 $\sum_{q_1, q_2 \in \mathcal{Q}_H} \sum_{m \in \mathcal{M}_H} w(N-q_1 m)w(N-q_2 m)$ 的渐近上界（在小尺度 $H \le N^{o(1)}$ 上一阶矩已由 GRH/B-V 给出，只需二阶矩上界；在大尺度 $H = N^c$ 上一阶矩本身对应 $p + qm = N$ 渐近式，亦超出当前已知技术）。

### 4. 离目标多远（参数核算）
* **总质量压缩**：因未拆开 $H(r)$ 内部的 $\mu(d)$ 抵消，参考测度总质量从 $T_z \asymp M L^{2/5}$ 直接降为 $\sum_H \bar{Z}_H \asymp M L^{1/5}$；设 $\sigma_H := \big(\mathbb{E}_{\bar{F}_H}[\Delta_H H^2]\big)^{1/2}$（由粗数因子个数集中在 $\log(1/t)$ 及 $H(r)$ 均方随机游走行为，预期 $\sigma_H \ll t^{-\beta}$ 且 $\beta \le 1/2$，实测 $N=2\cdot 10^5$ 处 rms $H = 0.3885$）。
* **所需 $I$-散度精度**：需要 $D_{\mathrm{I}}/\bar{Z}_H \ll L^{-2(1/5 + \beta/5) - \delta}$（若 $\beta \approx 0$ 则仅需 $L^{-2/5 - \delta}$，若 $\beta = 1/2$ 则需 $L^{-3/5 - \delta}$）。
* **当前已知 vs 目标**：
  * 散粒噪声下限为 $\frac{1}{\lambda_H} \asymp \frac{L\log H}{H} \le L^2 \exp(-0.35 L^{4/5})$，比目标小指数级，不构成障碍。
  * 当前对固定 $N$ 已知的纤维二阶矩仅在 $q$ 跑遍整数（非素数）且 $m < N^{1/2-\varepsilon}$ 时有 GRH/Barban–Davenport–Halberstam 型结果；对 $q \in \mathcal{Q}_H$ 跑遍素数，甚至 $D_{\mathrm{I}}/\bar{Z}_H = o(1)$（即压到小于 HA2 的 $0.386$）都尚未被证明，离目标差"固定 $N$ 下 3-自由度方程 $q_2 p_1 - q_1 p_2 = N(q_2-q_1)$ 的渐近二阶矩上界"以及大尺度 $H = N^c$ 上 $p+qm=N$ 的渐近一阶矩。

---

## 想法 2：双线性施密特压缩复杂度（Vaughan 有效秩）与粗补数反射核矩阵的 Rényi-2 谱熵 $H_2(M)$

### 1. 一句话
先用真 $\Lambda = \mu * \log$ 的 Vaughan 分解配 **GRH 幂次消灭全部 Type I 项（到 $UV = N^{1/2-2\varepsilon}$）**，再对剩余 Type II 项中的纯补数反射核矩阵 $M_{u,v} = \mu_z(N-uv)H(N-uv)$ 应用 **Rényi-2 谱熵–算子范数不等式**；真素数的双线性有效秩仅 $O(L^2)$，而任何能像 HA2 那样与 $M$ 锁相的影子其有效秩必然 $\ge \exp(\tfrac{1}{2}H_2(M))$（理论高达 $N^{1/4-o(1)}$，获胜只需 $H_2(M) \ge (2.8 + 4c')\log L$）。

### 2. 入场表五项
* **打哪个缺口（蕴含方向）**：直接打合并和 $|B_z| = |\sum_j B_{j,z}| \le M/2$（同样适用于单个 $|B_{j,z}| \ll M/L$ 从而蕴含 $D_z \le M/2$）。只要对每个 Type II 双线性块 $(U_1, V_1)$ 证明 $H_2(M) \ge (2.8 + 4c' + \delta)\log L$，即可直接推出 $|B_z| = o(M)$。
* **奇偶性信息来源及为何不被 HA2 保留**：
  * **数学对象**：
    1. **真 $\Lambda = \mu * \log$ 的 $N$-独立低秩双线性分解**（Vaughan 恒等式，参数 $U = V = N^{1/4-\varepsilon}$）+ **GRH 下粗 Möbius 的 Dirichlet 级数**
       $$M_z(s, \chi) = \sum_{r=1}^\infty \frac{\mu_z(r)\chi(r)}{r^s} = \frac{1}{L(s, \chi)} \prod_{p \le z}\left(1 - \frac{\chi(p)}{p^s}\right)^{-1}$$
       在 $\operatorname{Re} s \ge \tfrac{1}{2}+\varepsilon$ 上的全纯性与 Lindelöf 上界（利用 $z = \exp(0.35 L^{4/5}) = N^{o(1)}$ 使欧拉尾乘积 $\ll_\varepsilon N^\varepsilon$）。
    2. **纯补数反射核矩阵** $M_{u,v} := \mu_z(N - uv) H(N - uv)$（$u \sim U_1, v \sim V_1, N/2 < uv < N$）的**Rényi-2 谱熵**（设归一化奇异值平方分布 $p_i := \sigma_i(M)^2 / \|M\|_F^2$）：
       $$H_2(M) := -\log\left(\sum_i p_i^2\right) = -\log\frac{\operatorname{Tr}\big((M^\top M)^2\big)}{\|M\|_F^4}.$$
  * **为何不被 HA2 保留**：一方面，真素数权 $w(m) = \Lambda(m)$ 经 GRH 滤除 Type I 后具有 $O(L^2)$ 阶的**双线性施密特有效秩**（分解为 $O(L^2)$ 个外积 $\alpha \otimes \beta$）；另一方面，HA2 影子 $a_r^{\mathrm{HA2}} = b_r + b_r \mu_{z_0}(r)$ 在 $(u,v) \mapsto r = N-uv$ 下的干扰项显式包含 $\mu_{z_0}(N-uv)$，**不具备** $N$-独立的 Vaughan 低秩分解。若把 $A_{u,v} := a_{N-uv} \mathbf{1}_{N-uv \in \mathcal{R}_z}$ 视为矩阵，则 HA2 与 $M$ 的锁相等价于把核矩阵 $M$ 变为非负矩阵 $|M|$，使其 Rényi-2 谱熵从 $\approx \log\min(U_1, V_1)$ 坍缩至 $H_2(|M|) = O(1)$（有效秩坍缩到 $\approx 1$）；等价地，任何试图用双线性外积 $\sum_{k=1}^R \alpha^{(k)} \otimes \beta^{(k)}$ 以 $o(M)$ 误差重构 HA2 干扰项的编码，其施密特秩 $R$ 必然 $\ge \exp(\tfrac{1}{2}H_2(M))$，与真素数的 $O(L^2)$ 存在**指数级复杂度鸿沟**。
* **在 6 个试金石上各自在哪一步失效**：
  1. **U 模型**：$w_U(m) = 2\mathbf{1}_U(m)\log m$ 由依赖 $N$ 的反对称配对构造，不满足全局 $\Lambda = \mu * \log$ 的 Vaughan 恒等式（第 1 步失效）。
  2. **Selberg 假素数 $1+\lambda(m)$**：其 Dirichlet 级数为 $\zeta(s) + \zeta(2s)/\zeta(s)$，没有把模截断在 $UV = N^{1/2-2\varepsilon}$ 的 Vaughan Type I/II 分解（第 1 步失效）。
  3. **反射权 $1-\lambda(m)\lambda(N-m)$**：显式耦合 $N-m$，不能展开为仅关于 $m = uv$ 的 Vaughan 双线性形式（第 1 步失效；若强行并入核矩阵，则核退化为非负 $|M|$，第 4 步谱熵坍缩至 $O(1)$）。
  4. **双端着色影子**（$\nu_c = \mu^2 - c(\mu^2-\mu)$）：$\nu_c$ 破坏了 $1/L(s,\chi)$ 在 $\operatorname{Re} s > 1/2$ 的解析延拓与 Lindelöf 界，导致第 2 步 GRH 消灭全部 Type I 项失效；同时破坏了 $\mu_z$ 核矩阵 $M$ 的高谱熵（第 4 步失效）。
  5. **星形加权模型**：沿 $p+kq=N$ 偏置素数权，使 $w(m)$ 显式依赖于 $N$ 与 $N-m$ 的因子分解，破坏了全局 $N$-独立的 Vaughan 分解（第 1 步失效）。
  6. **HA2 影子**：$a_r^{\mathrm{HA2}} = b_r(1+\mu(r)R_{z_0}(r))$ 缺乏全域 Vaughan 恒等式（第 1 步失效），且其有效双线性编码秩被高谱熵矩阵 $M$ 强制顶高至 $\exp(\tfrac{1}{2}H_2(M)) \gg L^2$。
* **阳性对照**：
  1. 第 2 步直接重现并加强了 **GRH 下粗 Möbius $\mu_z$ 在等差数列中直到 $N^{1/2-2\varepsilon}$ 水平的平方根相消**（覆盖全部 Type I 项）。
  2. 若将核矩阵中的固定 $N$ 对 $N \in [X, 2X]$ 取平均（或替换为独立随机 $\pm 1$ 符号模型），直接由 4 阶迹公式算出 $H_2(M) = \log\min(U_1, V_1) - \log 2 + o(1)$，立即给出幂次级上界 $|B_z| \ll N^{15/16+\varepsilon} \ll M$，重现**几乎所有偶数 $N$ 满足 $D_z \ll N^{1-\delta}$** 以及**独立抽半随机模型上的幂次级相消**。
* **首个可检验目标（含小规模数值对照）**：
  * **理论首个目标**：固定单个 $N$ 与平衡尺度 $U_1 \asymp V_1 \asymp N^{1/2}$，在核矩阵 $M_{u,v} = \mu_z(N - uv)$ 的 4 阶迹展开
    $$\operatorname{Tr}\big((M^\top M)^2\big) = \sum_{u_1, u_2 \sim U_1} \left(\sum_{v \sim V_1} \mu_z(N - u_1 v)\mu_z(N - u_2 v)\right)^2$$
    中，证明非对角均方比平凡界 $N^2 / (\log z)^4$ 仅节省任意缓慢的多对数因子 $L^{-\kappa}$（$\kappa > 3 + 4c'$），即 $H_2(M) \ge (3 + 4c')\log L$。
  * **数值对照（已在本地 `run.py` 实测，$M_{u,v} = \mu_z(N-uv)$ vs 锁相基线 $|M|$）**：
    * $N = 1.2 \times 10^5$（$z=12$，$109 \times 109$ 矩阵，$\max H = 4.691$）：
      * 真粗 $\mu_z$ 矩阵 $M$：$H_2(M) = \mathbf{2.692}$（有效秩 $14.76$），$\sigma_1(M) = 8.52 \ll \|M\|_F = 26.15$，对角占比 `diag / Tr(G^2) = 0.5117`；
      * HA2 锁相基线 $|M|$：$H_2(|M|) = \mathbf{0.388}$（有效秩 $1.47$），$\sigma_1(|M|) = 23.71 \approx 0.91 \|M\|_F$。
    * $N = 4.0 \times 10^5$（$z=14$，$200 \times 200$ 矩阵，$\max H = 5.298$）：
      * 真粗 $\mu_z$ 矩阵 $M$：$H_2(M)$ 升至 **$\mathbf{3.639}$**（有效秩 $38.06$，达 $\max H$ 的 $68.7\%$），$\sigma_1(M) = 13.74 \ll \|M\|_F = 61.10$，对角占比 **`0.4972`**（几乎精准命中独立零均值随机矩阵的 Marchenko–Pastur 理论值 $0.5000$！）；
      * HA2 锁相基线 $|M|$：$H_2(|M|) = \mathbf{0.890}$（有效秩 $2.44$），$\sigma_1(|M|) = 48.50 \approx 0.79 \|M\|_F$。
    * **成功/失败信号**：成功信号为随 $N$ 增长 $H_2(M)$ 至少以 $(3+4c')\log L$ 速度发散（实测甚至呈 $\approx \frac{1}{2}\log N$ 线性增长），而 $|M|$ 保持 $O(1)$；失败信号为存在隐含的乘性共振使 $\operatorname{Tr}((M^\top M)^2) \gg N^2 L^{-6}$。

### 3. 论证骨架
1. **[已知，Vaughan 1977 / Heath-Brown 1982]** 在 $B_{j,z} = \sum_{d \sim 2^j} \mu_z^2(d) \sum_b \mu_z(b) \Lambda(N-db) f(x_d)$（素数幂误差 $O(N^{1/2}L)$）中，对 $\Lambda(m)$ 施以参数 $U = V = N^{1/4-\varepsilon}$ 的 Vaughan 恒等式，拆为模至多 $UV = N^{1/2-2\varepsilon}$ 的 Type I 项，以及 $O(L^2)$ 个二进尺度 $U_1, V_1 \in [N^{1/4-\varepsilon}, N^{3/4+\varepsilon}]$（$U_1 V_1 \asymp N$）的 Type II 项 $\sum_{u \sim U_1, v \sim V_1} \alpha_u \beta_v \mu_z(N-uv) H_j(N-uv)$，其中 $\|\alpha\|_2 \|\beta\|_2 \ll \sqrt{N} L^{1/2 + c'}$（标准 Vaughan $c' \le 3/2$；若用光滑/Heath-Brown 分解可压低 $c'$）。
2. **[新，需证（GRH 直接推论，基本常规）]** 对全部 Type I 项（$N - db = u v,\ u \le UV = N^{1/2-2\varepsilon}$），用 Dirichlet 特征正交性与 Mellin 分离 $f(x_d)$ 改写为
   $$\sum_{u \le N^{1/2-2\varepsilon}} \frac{c_u}{\varphi(u)} \sum_{\chi \pmod u} \bar{\chi}(N) \left(\sum_{d \sim 2^j} \mu_z^2(d)\chi(d) d^{it}\right)\left(\sum_{b \sim N/2^j} \mu_z(b)\chi(b) b^{it}\right).$$
   因 $z = \exp(0.35 L^{4/5}) = N^{o(1)}$，在 **GRH** 下，对 $\sigma = \frac{1}{2}+\varepsilon$ 既知 $|1/L(\sigma+it, \chi)| \ll_\varepsilon (u(|t|+2))^\varepsilon$（Titchmarsh / Soundararajan 推论），又有 $\big|\prod_{p \le z}(1-\chi(p)p^{-\sigma-it})^{-1}\big| \le \exp(O(z^{1/2}/\log z)) \ll_\varepsilon N^\varepsilon$。故 Perron 积分给出：对所有非主特征，两内层和分别 $\ll_\varepsilon D^{1/2+\varepsilon}$ 与 $B^{1/2+\varepsilon}$，乘积为 $N^{1/2+2\varepsilon}$，对 $u \le N^{1/2-2\varepsilon}$ 求和总贡献 $\ll_\varepsilon N^{1-\varepsilon}$；对主特征 $\chi_0$，$b$ 端仍有 $B^{1/2+\varepsilon}$ 相消，总贡献 $\ll (\log N) D^{1/2} N^{1/2+\varepsilon} \ll N^{3/4 - h/2 + \varepsilon}$。**全部 Type I 项被 GRH 幂次消灭。**
3. **[已知，线性代数 / Rényi 谱熵不等式]** 对合并后的每个 Type II 块 $(U_1, V_1)$，记 $M_{u,v} := \mu_z(N-uv)H(N-uv)$（$u \sim U_1, v \sim V_1$）。由奇异值分布 $p_i = \sigma_i^2/\|M\|_F^2$ 的单调性 $\max_i p_i \le (\sum_i p_i^2)^{1/2} = e^{-H_2(M)/2}$，精确成立
   $$\left|\alpha^\top M \beta\right| \le \|\alpha\|_2 \|\beta\|_2 \|M\|_{\mathrm{op}} \le \|\alpha\|_2 \|\beta\|_2 \|M\|_F \cdot e^{-\frac{1}{4} H_2(M)} = \|\alpha\|_2 \|\beta\|_2 \Big(\operatorname{Tr}\big((M^\top M)^2\big)\Big)^{1/4}.$$
   *（更一般地，对任意整数 $k \ge 2$ 可用 $k$-阶 Rényi 谱熵 $\|M\|_{\mathrm{op}} \le \|M\|_F \exp(-\frac{k-1}{2k}H_k(M))$。）*
4. **[已知（对角部分）+ 猜测（非对角部分）/ 最脆弱的一步]** 展开 4 阶迹（以首块 $H=1/2$ 为例，合并 $H$ 仅差 $\mathbb{E}[H^2]$ 因子）：
   $$\operatorname{Tr}\big((M^\top M)^2\big) = \sum_{u_1, u_2 \sim U_1} \sum_{v_1, v_2 \sim V_1} \prod_{a, b \in \{1,2\}} \mu_z(N - u_a v_b) H(N - u_a v_b).$$
   * **对角共振（已核）**：$u_1 = u_2$ 贡献 $\ll \frac{N V_1}{(\log z)^2} (\log N)^{O(1)}$，$v_1 = v_2$ 贡献 $\ll \frac{N U_1}{(\log z)^2} (\log N)^{O(1)}$。在最坏端点 $V_1 = N^{3/4+\varepsilon}$ 代入第 3 步，仍得 $N^{3/4} V_1^{1/4} L^{O(1)} = N^{15/16 + \varepsilon/4} \ll M$（高达 $N^{1/16}$ 的幂次余量）。
   * **非对角部分（最脆弱的一步，[猜测]）**：需证明对 $u_1 \neq u_2$ 的二元线性型相关和 $C_H(u_1, u_2) := \sum_{v \sim V_1} \mu_z(N-u_1 v)H(N-u_1 v)\mu_z(N-u_2 v)H(N-u_2 v)$，其均方满足
     $$\sum_{\substack{u_1, u_2 \sim U_1 \\ u_1 \neq u_2}} C_H(u_1, u_2)^2 \ll \frac{N^2}{L^{6 + 4c' + \delta}} \quad \Big(\text{等价于 } H_2(M) \ge (2.8 + 4c' + \delta)\log L\Big).$$
   * 一旦成立，对 $O(L^2)$ 个 Type II 块求和立得 $|B_z| = o(M)$，由 $P = O + C - B_z + o(M)$ 推出 $P \sim M$。

**最脆弱的一步**：第 4 步非对角 4-点粗 Möbius 相关性 $\operatorname{Tr}((M^\top M)^2)$ 的对数级节省。注意此处虽已彻底消去素数权 $w(m)$ 且无需任何标记切分，但内层 $C_H(u_1, u_2)$ 仍是二元线性型 $\mu_z(N-u_1 v)\mu_z(N-u_2 v)$ 的平均 Chowla 问题；虽然它在 $(u_1, u_2) \in [U_1, 2U_1]^2$ 上带二维平均且只需微弱的多对数节省（远弱于幂次节省），目前尚无无条件或 GRH 下的证明能打破固定平移 $N$ 上二元粗 Möbius 相关和的均方平凡界（不过此纯补数四点结构允许直接与乘性群 Mellin/Dirichlet 特征以及 Tao 型熵递减对接，且不存在"标记未命中素数"的硬壁垒）。

### 4. 离目标多远（参数核算）
* **核矩阵尺寸与谱熵门槛**：在平衡块 $U_1 \asymp V_1 \asymp N^{1/2}$ 上，最大可能谱熵为 $\frac{1}{2} L$，实测真粗 $\mu_z$ 矩阵达到 $\approx 0.69 \times \frac{1}{2} L$（幂次级有效秩）；而打穿哥德巴赫目标 $M = N/L$ 仅需 **对数级谱熵** $H_2(M) \ge (2.8 + 4c' + \delta)\log L$（如取光滑 Heath-Brown 压到 $c' \le 1/2$，仅需 $H_2(M) \ge 5\log L$，即从 4 阶迹平凡界 $N^2 L^{-3.2}$ 仅节省 $L^{-5}$ 左右，相对每个 $C_H(u_1, u_2)$ 仅需平均节省 $L^{-2.5}$）。
* **对角安全边际**：在 GRH 压平全部 Type I 至 $UV = N^{1/2-2\varepsilon}$ 后，Type II 的区间端点 $N^{1/4-\varepsilon}, N^{3/4+\varepsilon}$ 仍有 $N^{1/16}$ 的幂次安全余量，**对角项与 Type I 项均无任何瓶颈**。
* **唯一剩余距离**：在于证明粗补数 4-点矩形相关性 $\sum_{u_1 \neq u_2} C_H(u_1, u_2)^2$ 相对平凡界 $N^2 / (\log z)^4$ 具有 $L^{-(3 + 4c' + \delta)}$ 的对数级相消（当前已知即使在 GRH 下仍是 $O(1)$ 零节省，唯一已知的同类突破是 Tao 2016 在**对数平均 + 无粗截断 + 仅平移 $n, n+h$** 情形下借助熵递减得到的 $o(1)$ 软节省）。

---

## 覆盖说明
* **本轮核验过的内容**：
  * 任务书自身给出的全部恒等式、参数关系（$z = \exp(0.35 L^{4/5})$，$T_z \asymp M L^{2/5}$，HA2 定义、6 个试金石及阴性检查），以及任务书所引文献信息（Lü–Wang–Wu arXiv 2610.20242、Lichtman 2611.28392、Aquila 2612.00985）。
  * 通过本地 `run.py` 数值核验了：合数移项恒等式 $B_z - B_z^{\mathrm{comp}} + \frac{1}{2}P = 0$（$N = 2\cdot 10^5$）；初等 $I$-散度不等式 $(x-1)^2 \le 2(x\log x - x + 1)\frac{x+2}{3}$；多因子区与半素数区 True vs HA2 的 $D_{\mathrm{I}}/\bar{Z}$ 对照（$N = 10^6$）；粗补数核矩阵 $M_{u,v} = \mu_z(N-uv)$ 与锁相基线 $|M|$ 的 Rényi-2 谱熵 $H_2$、最大奇异值 $\sigma_1$ 及对角占比（$N = 1.2\cdot 10^5,\, 4\cdot 10^5$）。
* **凭记忆引用的经典文献/定理（未在本次任务中查验原文）**：
  * Vaughan (1977) 双线性恒等式与 Heath-Brown (1982) 广义恒等式；
  * GRH 下 $1/L(s, \chi)$ 在 $\operatorname{Re} s \ge 1/2+\varepsilon$ 上的 Lindelöf 型逐点上界（Titchmarsh *Theory of the Riemann Zeta-Function* / Soundararajan 关于 GRH 推论的标准结果）；
  * Selberg 二维上界筛与基本筛法引理（Fundamental Lemma of Sieve Theory）、Bombieri–Vinogradov 定理；
  * Csiszár (1967, 1975) 广义 $I$-散度与变分界；
  * Tao (2016) *The logarithmically averaged Chowla and Elliott conjectures for two-point correlations* 的熵递减机制；Estermann / Montgomery–Vaughan 关于几乎所有偶数满足哥德巴赫猜想的经典结果。
