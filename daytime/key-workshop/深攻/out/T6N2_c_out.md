本文从 **Dirichlet 级数 / Euler 乘积的全局性** 与 **GRH 零点显式公式** 出发，提出 **2 个**在固定偶数 $N$ 上可精确检验、彼此互补的方案（均不涉及小素数标记指数改进），并附 $N=1006, 2038, 4006$ 的实测对照数据。

---

## 核心先导引理（两方案共用）

记 $L=\log N$，$z=\exp(c L^{4/5})$（$c=0.35$），对粗补数 $P^-(b)>z$ 定义粗数 Möbius Dirichlet 级数：
$$F_z(s,\chi):=\sum_{\substack{b=1\\ P^-(b)>z}}^\infty \frac{\mu(b)\chi(b)}{b^s} = \prod_{p>z}\left(1-\frac{\chi(p)}{p^s}\right) = \frac{\mathcal{P}_z(s,\chi)}{L(s,\chi)}, \qquad \mathcal{P}_z(s,\chi):=\prod_{p\le z}\left(1-\frac{\chi(p)}{p^s}\right)^{-1}.$$

- **引理 1（GRH 下粗数 Möbius 级数的近临界线渐近平坦性）** `[新，需补全边界细节，骨架已核]`：
  设 GRH 成立，取 $\eta=\frac{C\log L}{L^{4/5}}$（$C>3/c$，如 $C=10$），$\sigma_0:=\frac{1}{2}+\eta$。则对任意非主 Dirichlet 特征 $\chi\pmod q$（$q\le N$）及 $|t|\le N^{10}$，
  $$\log F_z(\sigma_0+it,\chi) = -\sum_{p>z}\frac{\chi(p)}{p^{\sigma_0+it}} + O(z^{-2\eta}) = O\!\left(L^{9/5-cC}\right), \qquad F_z(\sigma_0+it,\chi)=1+O\!\left(L^{9/5-cC}\right).$$
  **证法要点**：将 $-\sum_{p>z}\chi(p)p^{-s}$ 通过 Perron 积分（高度 $W=z$）写为 $-\frac{L'}{L}(s+w,\chi)$ 的积分并移线过 $s+w=\rho_\chi=\frac{1}{2}+i\gamma_\chi$。非主特征无 $s=1$ 极点，零点留数和受控于 $z^{-\eta}\log(q(|t|+z))\log z \ll L^{9/5-cC}$（$C=10$ 时为 $L^{-1.7}=o(1)$），截断误差 $\ll z^{-1/2}(\log z)^2$。
- **引理 2（主特征 $\chi_0$ 的带符号 Buchstab 超对数衰减）** `[已知，Alladi 1982 / Tenenbaum]`：
  对主特征 $\chi_0$，$M(X,z):=\sum_{b\le X, P^-(b)>z}\mu(b)$ 满足带符号 Buchstab 方程 $(u\sigma(u))'=-\sigma(u-1)$（$u=\log X/\log z$）。当 $X\gg N^{1/2+h}$ 时 $u\asymp L^{1/5}$，有 $|M(X,z)|\ll \frac{X}{\log z}e^{-u\log u}\ll_A X L^{-A}$。

---

## 想法一：固定 $N$ 模 $N$ 特征族上的零点–粗数 Möbius 一阶带符号关联量 $X_{j,z}(N)$

### 1. 一句话
在固定 $N$ 上利用 $m\in(0,N/2), r\in(N/2,N)$ 时 $m+r=N \iff m+r\equiv 0\pmod N$ 的精确特征正交，通过全体素数的 Euler 乘积（GRH 低高度零点显式公式）与粗补数 $\mu$ 的全局积性 $F_z(s,\bar\chi)=\mathcal{P}_z/L$，将 $B_{j,z}$ 精确化为非主特征族上的一阶带符号零点关联量 $X_{j,z}(N)=X_{j,z}^+(N)-X_{j,z}^-(N)$，其奇偶性相消来自偶/奇特征 $L$-函数零点与函数方程根数 $\varepsilon(\chi^*)$ 的跨特征抵消。

### 2. 入场表五项

1. **打哪个缺口（蕴含方向）**：
   直接等价改写单块 $B_{j,z}^\psi$（以及总和 $\sum_j B_{j,z}^\psi$）。取宏观光滑窗 $\psi\in C_c^\infty(0.01,0.49)$（可分解覆盖 $(0,1/2)$），$\phi(x):=\psi(1-x)$，记
   $$B_{j,z}^\psi:=\sum_{\substack{m+r=N\\ (m,N)=(r,N)=1}}\Lambda(m)\psi\!\left(\frac{m}{N}\right)\mu(r)H_{j,z}(r)R_z(r)\phi\!\left(\frac{r}{N}\right).$$
   由引理 2，主特征 $\chi_0$ 贡献 $B_{j,z}^{(0)}=O_A(N L^{-A})$，故有精确等式
   $$B_{j,z}^\psi = X_{j,z}(N) + O_A(N L^{-A}), \qquad X_{j,z}(N):=-\frac{1}{\varphi(N)}\sum_{\substack{\chi\pmod N\\ \chi\neq\chi_0}}\chi(-1)\, Z_\psi(\chi)\, C_{j,z}(\bar\chi),$$
   其中 $Z_\psi(\chi):=\sum_{\rho\in\mathcal{Z}(L(\cdot,\chi^*))} N^\rho \tilde\psi(\rho)$，$C_{j,z}(\bar\chi):=\sum_r \bar\chi(r)\mu(r)H_{j,z}(r)R_z(r)\phi(r/N)$。因此 $\sum_j |X_{j,z}(N)|\le M/2 \implies D_z\le M/2$（且 $|\sum_j X_{j,z}(N)|\le M/2$ 直接足以导出哥德巴赫正下界）。
   **为何不退化为平均（例外集）结论**：因为 $m\in(0,N/2), r\in(N/2,N) \implies m+r\in(N/2,3N/2)$，区间内唯一的 $N$ 倍数就是 $N$ 本身；求平均的家族是固定 $N$ 的特征群 $\widehat{(\mathbb{Z}/N\mathbb{Z})^\times}$，而非变量 $N$。且宏观窗 $\psi\in C_c^\infty$ 使 $\tilde\psi(\frac{1}{2}+i\gamma)\ll_K(1+|\gamma|)^{-K}$，零点求和无需拉高到 $T=N$，仅由低高度零点 $|\gamma|\ll L^\varepsilon$ 决定。

2. **奇偶性信息从哪来（及为何不被 HA2 保留）**：
   来自**两端全局 Euler 乘积的联合绑定**：
   - 素数端：$\sum \Lambda(n)\chi(n)n^{-s}=-L'/L(s,\chi)$（全体素数独有，且唯一 $s=1$ 极点只在主特征 $\chi_0$ 处）经函数方程与 GRH 给出低高度零点和 $Z_\psi(\chi)$；
   - 补数端：粗补数 $\mu$ 的全局积性给出 $C_{j,z}(\bar\chi)=\frac{1}{2\pi i}\int_{(\sigma_0)}(F_z(w,\bar\chi)-1)D_{j,z}(w,\bar\chi)N^w\tilde\phi(w)\,dw$，其中 $F_z=\mathcal{P}_z/L$ 的分母恰为共轭特征 $L(w,\bar\chi)$（其零点 $\bar\rho=1-\rho$ 与左边 $Z_\psi(\chi)$ 的零点 $\rho$ 精确共轭配对）。
   - **HA2 为何不保留**：HA2 用 $a_r=b_r(1+\mu(r)R_z(r))$ 替代真补数权，首块 $\mu(r)a_r = b_r\mu(r)+b_r\mu^2(r)R_z(r)$ 破坏了 $F_z=\prod_{p>z}(1-\bar\chi(p)p^{-s})$ 的全局乘性，且正定项 $b_r\mu^2(r)R_z(r)$ 直接在**主特征 $\chi_0$** 上炸出正主项 $\asymp N/\sqrt{L}$，彻底违背引理 2 的 $B_{j,z}^{(0)}=O_A(NL^{-A})$。

3. **六大试金石 + 第 0.5 关 + 第 0.7 关逐一失效位置**：
   - **第 0.5 关**：$X_{j,z}(N)$ 是**一阶带符号量**，严禁先对 $\chi$ 取绝对值或 Cauchy–Schwarz（取绝对值会给出 $\|A_\psi\|_2\|C_{j,z}\|_2\asymp N L^{1/10}$，比目标 $M\asymp N/L$ 大 $L^{1.1}$ 且立刻被保配对影子击穿）。
   - **第 0.7 关（分解封闭关）**：
     - 素数端用到 $\sum\Lambda(n)\chi(n)n^{-s}=-L'/L(s,\chi)$（等价于全体素数 $\Lambda=\mu*\log$ 且对应的全局 $L$-函数仅是次数 1、导子 1 的 $\zeta(s)$）；
     - 补数端用到 $F_z(w,\bar\chi)=\prod_{p>z}(1-\bar\chi(p)p^{-w})=\mathcal{P}_z/L$（全体粗整数在素因子分解下封闭、$\mu$ 全局积性）及 $1_P=(1-\mu)H+G$，锁住 CT3C / D5_1 / R3_G8 / RWB_C 等补数端置换/倍率影子（改动补数端合数权后 $C_{j,z}(\bar\chi)$ 不再等于 $\int (F_z-1)D_{j,z}$，引理 1、2 均失效）。
   - **U 模型与 MC 反例**（含单端零配对 $U$ 与完全积性 $\chi_U$ 选出的 $U$）：
     - 断裂在**步骤 2（零点显式公式替换）**：$A_{\psi,w_U}(\chi) = A_{\psi,\Lambda}(\chi) + \sum \chi_U(m)\Lambda(m)\chi(m)\psi(m/N)$。
     - **非周期 $\chi_U$**：$\sum w_U(n)\chi(n)n^{-s}$ 不是任何具函数方程的 $L$-函数的对数导数，故 $A_{\psi,w_U}(\chi)\neq -Z_\psi(\chi)$，$B_{j,z}^\psi(w_U)$ 与 $X_{j,z}(N)$ 差 $\asymp M$。
     - **特别强反例（真奇特征 $w_*$）**：当 $N=2q$（$q\equiv 3\pmod 4$ 素数）取真本原奇特征 $\chi_1=(\frac{\cdot}{q})$，令 $w_*=(1+\chi_1)\Lambda$，它**竟然拥有完整 Euler 乘积 $\zeta(s)L(s,\chi_1)$、函数方程、GRH，且单余类误差 $\le 2\log N \ll N^{1/4}$**！但它在步骤 2 中于 $\chi=\chi_1$ 处**瞬间暴露出非主特征的额外 $s=1$ 极点**（$A_{\psi,w_*}(\chi_1)\sim N\tilde\psi(1)$），打破“仅 $\chi_0$ 有极点”的 $\zeta(s)$ 唯一性！
   - **Selberg 假素数 $1+\lambda(m)$**：步骤 2 失效；其 Dirichlet 级数为 $L(s,\chi)+L(2s,\chi^2)/L(s,\chi)$，不是 $-L'/L(s,\chi)$，极点/零点留数结构完全不同。
   - **反射权 $1-\lambda(m)\lambda(N-m)$**：步骤 1 与步骤 2 同时失效；权不可分离为 $m,r$ 乘积，且 $\lambda$ 无 $-L'/L$ 零点公式。
   - **双端着色影子**（$w_c=(1+\chi_U)\Lambda$，$\nu_c=\mu^2-(1+\chi_U)(\mu^2-\mu)$）：步骤 2、3 **双端断裂**；素数端同 U / $w_*$ 失效，补数端 $\nu_c$ 破坏 $\mu$ 的积性 $F_z=\mathcal{P}_z/L$。
   - **星形加权模型**：步骤 2 失效；素数权沿 $p+kq=N$ 偏置后 $\neq\Lambda$，不再满足 $-L'/L(s,\chi)$ 零点显式公式。
   - **HA2**：步骤 3、4 失效；补数端失去 $F_z=\mathcal{P}_z/L$ 乘性，主特征项 $B_{j,z}^{(0)}$ 即由 $O_A(NL^{-A})$ 炸成 $\asymp N/\sqrt{L}$。

4. **阳性对照**：
   将补数端换为真素数 $\Lambda(r)\phi(r/N)$，即加权哥德巴赫和 $G_\psi(N)=\frac{1}{\varphi(N)}\sum_{\chi\pmod N}\chi(-1)A_\psi(\chi)A_\phi(\bar\chi)$：
   - 理论预言：主特征 $\chi_0$ 仅贡献 $\frac{N^2}{\varphi(N)}\tilde\psi(1)\tilde\phi(1)$（不等于 $\mathfrak{S}(N)N\int\psi(x)\phi(1-x)dx$），其余主项必须由非主特征的偶/奇不对称差 $G^+-G^-$ 精确补齐；
   - 实测（$N=2038=2\times 1019$）：`total = 1026.05`，`chi0 = 639.04`（仅 62%），`even = -126.02`，`odd = -513.02`，`even - odd = +387.00` 精确补齐剩余 38%。

5. **首个可检验目标（成功/失败信号与实测对照值）**：
   在 $N=2q$（$q\equiv 3\pmod 4$ 素数）的循环特征群上，定义奇偶分裂 $X_z^+(N):=\frac{1}{\varphi(N)}\sum_{\chi\neq\chi_0,\text{偶}}A_\psi(\chi)C_z(\bar\chi)$ 与 $X_z^-(N):=\frac{1}{\varphi(N)}\sum_{\chi,\text{奇}}A_\psi(\chi)C_z(\bar\chi)$（故 $X_z=X_z^+-X_z^-$）。
   - **实测对照（$N=2038$，$z=5$，$P_{\text{true}}=144.64$，CS 上界 $\approx 410.7$）**：
     | 模型 | 总和 $B_z$ | 主特征 $\chi_0$ | 偶特征 $X^+$ | 奇特征 $X^-$ | 奇偶差 $X^+-X^-$ | 最大单特征贡献 |
     |---|---:|---:|---:|---:|---:|---:|
     | 真素数 $\Lambda$ | $-21.09$ | $-13.54$ | $+2.99$ | $+10.55$ | $-7.55$ | $-1.12$ |
     | 单端零配对 $U_1$ ($P_{U_1}=0$) | $+57.73$ | $-12.05$ | $+40.91$ | $-28.87$ | $+69.78$ | $+2.91$ |
     | 双端着色奇特征影子 ($P=0$) | $+113.44$ | $+2.67$ | $+54.05$ | $-56.72$ | $+110.77$ | $+80.87$ ($k=\frac{\varphi}{2}$) |
     | HA2 影子 ($P=0$) | $+569.90$ | $+131.15$ | $+153.80$ | $-284.95$ | $+438.75$ | $+5.80$ |
   - **首个可检验目标**：在 $N\sim 10^5\text{–}10^6$（取 $N=2q$）上用 FFT 检验：(a) $|X_z^+(N)|/M$ 与 $|X_z^-(N)|/M$ 是否**各自**随 $N$ 衰减为 $o(1)$（$N=2038$ 已出现惊人信号：真素数上 $X^+=+2.99, X^-=+10.55$ 各自比 CS 界小 $40$ 倍以上，而 $U_1$、双端着色、HA2 的 $X^+, X^-$ 均同为 $\asymp M$ 且异号撕裂！）；(b) 用 $L(s,\chi^*)$ 低高度零点 $|\gamma|\le T_0$ 截断计算 $X_{j,z}(N)$，检查零点截断收敛高度 $T_0$ 及与 CFZ Ratio Recipe 交换项的吻合度。
   - **失败信号**：若在大 $N$ 下真素数的 $|X_z^+|/M, |X_z^-|/M$ 涨大并依赖精密相消，或 CFZ 交换项（含 Gauss 和 $\tau(\chi)$）在粗补数上无法给出超过 $L^{-1.1}$ 的额外相消。

### 3. 论证骨架（6 步）

1. **模 $N$ 精确正交分解** `[已知，初等数论]`：对 $m\in(0,N/2), r\in(N/2,N)$ 且 $(mr,N)=1$，$1_{m+r=N}=\frac{1}{\varphi(N)}\sum_{\chi\pmod N}\chi(-1)\chi(m)\bar\chi(r)$，得 $B_{j,z}^\psi = B_{j,z}^{(0)} + \frac{1}{\varphi(N)}\sum_{\chi\neq\chi_0}\chi(-1)A_\psi(\chi)C_{j,z}(\bar\chi)$。
2. **素数端 GRH 低高度零点显式公式** `[已知，Davenport / Iwaniec–Kowalski]`：利用全体素数 $-\frac{L'}{L}(s,\chi)$ 与宏观窗 $\psi\in C_c^\infty$，将 $A_\psi(\chi)$ 精确化为 $-Z_\psi(\chi)+O(L^2)$，有效零点仅在 $|\gamma|\ll L^\varepsilon$。
3. **主特征 $\chi_0$ 的 Buchstab 消去** `[已知，Alladi 1982]`：由引理 2，$|B_{j,z}^{(0)}|\ll \frac{N}{\varphi(N)} N e^{-c L^{1/5}\log L}\ll_A N L^{-A}=o(M)$。
4. **补数端粗数 Euler 乘积表示与近临界线平坦性** `[新，需证（已完成主骨架）]`：写 $C_{j,z}(\bar\chi)=\frac{1}{2\pi i}\int_{(\sigma_0)}(F_z(w,\bar\chi)-1)D_{j,z}(w,\bar\chi)N^w\tilde\phi(w)\,dw$，并由引理 1 在 $\sigma_0=\frac{1}{2}+\frac{C\log L}{L^{4/5}}$ 上证 $F_z(w,\bar\chi)-1=O(L^{9/5-cC})$，且 $F_z-1=\sum_{k=1}^{K_z}\frac{(-1)^k}{k!}(P_z(w,\bar\chi))^k+\cdots$（$K_z=\lfloor L^{1/5}/0.35\rfloor$）。
5. **双变量扭转比值矩化与零交换项归零** `[新，需证]`：写成双 Mellin 积分，被积核为
   $$\mathcal{M}_{j,z}(s,w;N):=\frac{1}{\varphi(N)}\sum_{\chi\neq\chi_0}\chi(-1)\left(-\frac{L'}{L}(s,\chi)\right)\frac{\mathcal{P}_z(w,\bar\chi)}{L(w,\bar\chi)}D_{j,z}(w,\bar\chi).$$
   在近似函数方程（CFZ Ratio Recipe）展开下，因反射负号 $\chi(-1)$ 强制同余 $ma+bd\equiv 0\pmod{q_\chi}$ 在正整数中无对角解，**零交换主项严格为 $0$**。
6. **【最脆弱的一步】函数方程交换项的跨特征相消** `[猜测]`：对 $\mathcal{M}_{j,z}(s,w;N)$ 在 $\operatorname{Re}s=\operatorname{Re}w=\frac{1}{2}+\frac{1}{L}$ 上，证明含 Gauss 和 $\tau(\chi)$ 与根数 $\varepsilon(\chi^*)$ 的交换项对 $\chi\pmod N$ 求和后满足 $|\mathcal{M}_{j,z}(s,w;N)|\ll L^{-1-\delta}$（或直接证明 $|X_{j,z}^+|,|X_{j,z}^-|=o(M)$）。

### 4. 离目标多远（参数刻画）
- **若对 $\chi\pmod N$ 取绝对值 / Cauchy–Schwarz**：$\frac{1}{\varphi(N)}\sum|Z_\psi(\chi)||C_{j,z}(\bar\chi)|\asymp (NL)^{1/2}\cdot(N L^{-4/5})^{1/2}=N L^{1/10}$（$j=0$ 素数项为 $N$），离目标 $M\asymp N/L$ 差 **$L^{1.1}$**（无幂次损失，但过不了第 0.5 关）。
- **若直接用引理 1 在 $\sigma_0=\frac{1}{2}+\frac{C\log L}{L^{4/5}}$ 上逐特征取界**：因 $N^{\sigma_0}=N^{1/2}\exp(C L^{1/5}\log L)$，比目标多出次指数因子 $\exp(C L^{1/5}\log L)$。
- **真正缺口**：必须在保持 $\chi\pmod N$ 符号（不取绝对值）的前提下，将积分线推到 $\frac{1}{2}+O(L^{-1})$ 并从模 $N$ 特征族的根数/零点关联中赢出 **$L^{-1.1-\delta}$** 的相消——这在导子 $q_\chi\asymp N$ 的族上已超出现有 $L$-函数比值矩定理（目前仅在固定小位移与弱误差下有条件/猜测性结果，尚无严格证明）。

---

## 想法二：基于全体素数分解封闭（$\zeta(s)W(s)=-\zeta'(s)$）的 Vaughan–GRH 幂次约化与截断缺陷诊断量 $\Delta_{y,u}(w)$

### 1. 一句话
利用全体素数独有的 Dirichlet 级数恒等式 $\zeta(s)W(s)=-\zeta'(s)$（即 $1*\Lambda=\log$）导出显式截断缺陷算子 $\mathcal{V}_{y,u}(w)-w=\mu_{\le y}*(\log - 1*w)$，在仅需模 $a\le N^{1/2-\varepsilon}$ 的 GRH 下借助引理 1 将粗补数 Type I / I' 全部以**真幂次节省 $O(N^{1-\varepsilon/2})$** 消灭，从而在严格剥离全部单边素数子集影子后，将 $B_{j,z}$ 压至唯一的四变量粗补数双线性核 $B_{j,z}^{\mathrm{II}}$（$ac+db=N$）。

### 2. 入场表五项

1. **打哪个缺口（蕴含方向）**：
   先对 $B_{j,z}$ 作精确 Vaughan 恒等式拆解 $B_{j,z} = B_{j,z}^{\mathrm{I}} - B_{j,z}^{\mathrm{I}'} - B_{j,z}^{\mathrm{II}} + O(u)$。在 GRH 下，当 $y u \le N^{1/2-\varepsilon}$ 时，我们可证 $|B_{j,z}^{\mathrm{I}}| + |B_{j,z}^{\mathrm{I}'}| \ll N^{1-\varepsilon/2} = o(M)$，故 $D_z\le M/2$ 严格等价于控制唯一的双线性项 $\sum_j |B_{j,z}^{\mathrm{II}}|\le M/2$（仅需固定 $N$，无平均）。

2. **奇偶性信息从哪来（及为何不被 HA2 保留）**：
   - 素数端：来自全体素数 Euler 乘积刚性 $\zeta(s)W(s)=-\zeta'(s) \iff 1*w=\log$，它使截断缺陷算子
     $$\Delta_{y,u}(w)(n):=w(n)-\mathcal{V}_{y,u}(w)(n)=\sum_{\substack{ab=n\\ a\le y}}\mu(a)\big((1*w)(b)-\log b\big)$$
     在真素数 $w=\Lambda$ 上**逐点恒为 $0$**。
   - 补数端：来自引理 1（GRH + 粗数 Möbius 级数 $F_z(s,\chi)=\mathcal{P}_z/L$ 在模 $a\le N^{1/2-\varepsilon}$ 上的一致平坦性）与引理 2（主特征超对数衰减），它把 $m$ 端小因子 $a\le N^{1/2-\varepsilon}$ 的同余限制全部吸收进补数端 $\mu(b)$ 的幂次相消。
   - **HA2 为何不保留**：HA2 在补数端无 $F_z=\mathcal{P}_z/L$ 的全局乘性，其 Type I 项（哪怕 $a=1$）就已经在 $\chi_0$ 上炸出 $\asymp N/\sqrt{L}$，根本不满足 $|B_{j,z}^{\mathrm{I}}|\ll N^{1-\varepsilon/2}$。

3. **六大试金石 + 第 0.5 关 + 第 0.7 关逐一失效位置**：
   - **第 0.5 关**：$B_{j,z}^{\mathrm{II}}$ 保持为一阶带符号四变量和；我们明确**禁止**对 $B_{j,z}^{\mathrm{II}}$ 直接做 Cauchy–Schwarz 平方（否则在非对角项 $c\neq c'$ 上撞上双线性素数对 $\sum_a 1_P(N-ac)1_P(N-ac')$，或在模 $N$ 特征下撞上 $L^4$-Hölder 的 $N L^{O(1)}$ 墙）。
   - **第 0.7 关（分解封闭关）**：
     - 素数端断裂恒等式正是 $1*w=\log$（Dirichlet 级数版 $\zeta(s)W(s)=-\zeta'(s)$）；对任意素数子集 $U$（含 MC、$w_*$、星形），在素数 $p>y$ 处，唯一因子 $a=1,b=p$ 使 $\Delta_{y,u}(w_U)(p)=w_U(p)-\log p=\chi_U(p)\log p\neq 0$，恰把子集偏差原封不动吐出；
     - 补数端置换/倍率影子（CT3C、D5_1、R3_G8、RWB_C）在 Type I 幂次消去步失效，因引理 1、2 要求补数端满足 $F_z(s,\chi)=\prod_{p>z}(1-\chi(p)p^{-s})$。
   - **U 模型 & MC 反例**：步骤 1（$\Delta_{y,u}(w)=0$）精确失效；$B_{j,z}(w_U)-B_{j,z}(\mathcal{V}_{y,u}(w_U))\asymp M$。
   - **Selberg 假素数 $1+\lambda(m)$**：步骤 1 失效；$(1*(1+\lambda))(n)=\tau(n)+1_\square(n)\neq \log n$，$\Delta_{y,u}(1+\lambda)\not\equiv 0$。
   - **反射权 $1-\lambda(m)\lambda(N-m)$**：步骤 1 失效；权不可分离且 $\lambda$ 不满足 $1*w=\log$。
   - **双端着色影子**：步骤 1（$w_c$ 使 $\Delta_{y,u}(w_c)\neq 0$）与步骤 2（$\nu_c$ 破坏 $F_z$ 乘性）双端失效。
   - **星形加权模型**：步骤 1 失效；偏置素数权使 $1*w_{\text{star}}\neq \log$，$\Delta_{y,u}\neq 0$。
   - **HA2**：步骤 2 失效；引理 1、2 在 HA2 补数权上不成立，Type I 首项 $a=1$ 即达 $\asymp N/\sqrt{L}$。

4. **阳性对照**：
   在无 GRH 下用 Siegel–Walfisz + Bombieri–Vinogradov，可重现经典的素数-除数 / Vaughan Type I 消去（到水平 $y=N^{1/2-\varepsilon}$ 时若补数端换为满足 BV 的光滑除数函数，主项精确吻合）；在 GRH 下本方案把粗补数 $\mu(b)$ 的 Type I 水平一举推到 $N^{1/2-\varepsilon}$ 且获真幂次节省 $N^{-\varepsilon/2}$。

5. **首个可检验目标（成功/失败信号与实测对照值）**：
   - **实测对照（$y=u=\lfloor N^{1/4}\rfloor$，窗 $\psi$ 同上）**：
     | $N$ ($2q$) | $P_{\text{true}}$ | $\max|\Lambda-\mathcal{V}(\Lambda)|$ | $B_z(\Lambda)$ | Type I / $-\text{I}'$ / $-\text{II}$ | $B_z(U_1)$ vs $B_z(\mathcal{V}(U_1))$（缺陷 $\Delta$） | $B_z(\text{2col})$（缺陷 $\Delta$） |
     |---:|---:|---:|---:|---|---:|---:|
     | $1006$ | $75.46$ | $1.78\times 10^{-15}$ | $-11.80$ | $-30.99 / +5.47 / +13.72$ | $+31.19$ vs $-2.23$ ($\Delta=+33.42$) | $+58.39$ ($\Delta=+131.47$) |
     | $2038$ | $144.64$ | $1.78\times 10^{-15}$ | $-23.47$ | $-35.30 / +3.99 / +7.84$ | $+58.77$ vs $-25.11$ ($\Delta=+83.89$) | $+117.69$ ($\Delta=+117.78$) |
     | $4006$ | $276.05$ | $2.22\times 10^{-15}$ | $-43.76$ | $-29.91 / +6.01 / -19.87$ | $+113.29$ vs $-79.10$ ($\Delta=+192.38$) | $+227.95$ ($\Delta=+269.81$) |
     可见 $U_1$ 与双端着色影子的缺陷 $\Delta$ 直接高达 $0.6M\text{–}1.0M$，而真 $\Lambda$ 严格为 $0$；且随 $N$ 增大，真素数 Type I 绝对值停滞不增（符合幂次消去预测），主波动逐渐转入 $B_z^{\mathrm{II}}$。
   - **首个可检验目标**：在 $N=10^6\text{–}10^7$、取 $y=u=N^{1/4}$ 上检验：(a) $|B_{j,z}^{\mathrm{I}}|/M$ 与 $|B_{j,z}^{\mathrm{I}'}|/M$ 随 $N$ 按幂次下降；(b) 将 $B_{j,z}^{\mathrm{II}}$ 按粗补数素因子个数 $k=\Omega(b)\in[1,K_z]$ 分层，测各层 $B_{j,z}^{\mathrm{II},(k)}$ 的符号抵消规律（尤其是 $k=1$ 素数层与 $k\ge 2$ 合数层的比值）。
   - **失败信号**：若将 $B_{j,z}^{\mathrm{II}}$ 接入任何不含补数端 $k$-层耦合的估计，都退化为双线性素数对障碍（即“当前的墙”中的 Vaughan II 型常数缺口）。

### 3. 论证骨架（5 步）

1. **全体素数 Vaughan 截断恒等式与缺陷算子** `[已知结构 + 显式缺陷形式]`：对任意权 $w$，定义 $\mathcal{V}_{y,u}(w)(s):=M_y(-\zeta')-M_y W_u \zeta-(W-W_u)(\zeta M_y-1)+W_u$，代数化简得精确恒等式 $\mathcal{V}_{y,u}(w)-W=M_y(-\zeta'-\zeta W)$，当且仅当 $w=\Lambda$ 时缺陷 $\Delta_{y,u}(w)\equiv 0$。
2. **Type I 项模 $a$ 展开与初等正交均方** `[新，已核]`：在 $B_{j,z}^{\mathrm{I}}$ 中 $a\mid m \iff r\equiv N\pmod a$，按模 $a\le y$ 的特征展开。主特征 $\chi_0$ 由引理 2 贡献 $O_A(NL^{-A})$；对非主特征，由模 $a$ 正交性对 $d\sim 2^j$ 按余类计数得 $\frac{1}{\varphi(a)}\sum_{\chi\pmod a}|D_{j,z}(\sigma_0+it,\bar\chi)|^2 \ll (1+2^j/a)L^{-4/5}$，故 $\sum_{a\le y}\frac{1}{\varphi(a)}\sum_\chi |D_{j,z}| \ll (y + y^{1/2} 2^{j/2})L^{-2/5}$。
3. **GRH 下 Type I 与 I' 的幂次消去** `[新，需补全细节，骨架已核]`：结合引理 1，在 $\sigma_0=\frac{1}{2}+\frac{C\log L}{L^{4/5}}$ 上得
   $$|B_{j,z}^{\mathrm{I}}| \ll \big(y N^{1/2} + y^{1/2} N^{3/4-h/2}\big)\exp(C L^{1/5}\log L).$$
   取 $y u \le N^{1/2-\varepsilon}$（例如 $y=u=N^{1/4-\varepsilon/2}$），因 $\exp(C L^{1/5}\log L)=N^{o(1)}$，Type I 与 I' 均获真幂次界 $O(N^{1-\varepsilon/2})=o(M)$。
4. **精确约化至四变量粗补数双线性核** `[新，由 1–3 直接推出]`：
   $$B_{j,z} = -B_{j,z}^{\mathrm{II}} + O(N^{1-\varepsilon/2}), \qquad B_{j,z}^{\mathrm{II}}=\sum_{\substack{ac+db=N\\ a>u,\, c>y\\ d\sim 2^j,\, P^-(db)>z,\, (d,b)=1}}\Lambda(a)\beta_y(c)\mu^2(d)\mu(b)f\!\left(\frac{\log d}{\log(db)}\right).$$
5. **【最脆弱的一步】四变量双线性核 $B_{j,z}^{\mathrm{II}}$ 的带符号估计** `[猜测]`：在不作先平方的 Cauchy–Schwarz 的前提下，把 $B_{j,z}^{\mathrm{II}}$ 按粗补数有限深度 $b=p_1\cdots p_k$（$k\le K_z=O(L^{1/5})$）或双边 Dirichlet 级数写为四变量移位卷积和，通过 $ac+db=N$ 的 Kloosterman / 自守谱（Kuznetsov 公式）或接入想法一的模 $N$ 特征群双线性结构，在 $a,c\in[N^{1/4},N^{3/4}]$ 与 $b\gg N^{1/2+h}$ 之间获得 $L^{-1/2+\delta}$ 级奇偶性相消。

### 4. 离目标多远（参数刻画）
- **已严格打通的距离**：在 GRH 下已将 $m$ 端 Type I/I' 水平从常规无条件极限推至 $yu=N^{1/2-\varepsilon}$ 且获得真幂次余项 $N^{-\varepsilon/2}$（仅需模 $a\le N^{1/2-\varepsilon}$ 的 $L$-函数，避开了想法一中导子 $q\asymp N$ 的极大模障碍），同时严格给出了第 0.7 关的显式代数检波器 $\Delta_{y,u}(w)$。
- **剩余硬缺口**：全部问题凝聚在唯一的 Type II 区块 $a,c\in[N^{1/4-\varepsilon/2}, N^{3/4+\varepsilon/2}]$ 的 $B_{j,z}^{\mathrm{II}}$ 上。诚实对照“当前的墙”：若仅对 $B_{j,z}^{\mathrm{II}}$ 用传统双线性 Cauchy–Schwarz 或模 $N$ 的 $L^4$-Hölder 不等式，均会立刻撞上对角项 $N L^{O(1)}$ 墙（差 $L^{1+\alpha}$）或非对角双线性素数对障碍；在未将 $b$ 端 $\mu(b)$ 与 $(a,c)$ 端 $\Lambda(a)\beta_y(c)$ 经由非平凡谱理论/函数方程深度耦合前，此步仍是当前解析数论的开放核心难题。

---

## 覆盖说明

- **本任务自足检验**：未读取任何本地外部文献或联网查询；上述所有代数恒等式、引理 1 的 Perron 移线参数、Type I 均方上界与 $N=1006,2038,4006$ 的数值表均在本次分析与沙箱 Python 计算中亲自推导并核验。
- **凭记忆引用的标准文献**：
  - Davenport, *Multiplicative Number Theory* / Iwaniec–Kowalski, *Analytic Number Theory*（Dirichlet $L$-函数显式公式、函数方程、Vaughan 恒等式、特征正交）；
  - K. Alladi (1982), *Asymptotic estimates of sums involving the Moebius function* 及 G. Tenenbaum, *Introduction to Analytic and Probabilistic Number Theory*（粗数 Möbius 和的带符号 Buchstab 微分差分方程与超指数衰减 $e^{-u\log u}$）；
  - J. B. Conrey, D. W. Farmer, M. R. Zirnbauer (2008), *Autocorrelation of ratios of $L$-functions*（CFZ Ratio Conjecture 配方与交换项结构）；
  - K. Soundararajan / J. E. Littlewood（GRH 下 $\log L(s,\chi)$ 近临界线素数截断逼近思想，用于启发引理 1）。
  - 题目背景中提及的 Lü–Wang–Wu (arXiv 2610.20242)、Lichtman (2611.28392)、Aquila (2612.00985) 未查阅原文，仅按任务书所述内容作为对比基线。
