以下紧扣**源端分解封闭**（$\Lambda=\mu*\log$ 与 $\log=1*\Lambda$ 同时留在反射线 $m+r=N$ 上）给出 **2 个层层递进的扎实方案**，并附 $N=2\cdot 10^5$ 下的精确数值对照与诚实的障碍定位。

先固定记号：令 $L=\log N$，$z=\exp(0.35 L^{4/5})$，$1_z(n):=\mathbf{1}_{P^-(n)>z}$，$\mu_z:=\mu\cdot 1_z$，$\Lambda_z:=\Lambda\cdot 1_z$。粗补数长因子符号权记为
$$F_z(r) := 1_z(r)\,\mu(r)\,H(r) \quad (r\in(N/2,N)), \qquad B_z := \sum_j B_{j,z} = \sum_{m+r=N} \Lambda(m) F_z(r),$$
（$\Lambda(m)$ 与 $w(m)=1_P(m)\log m$ 仅差素数幂 $O(N^{1/2}L)=o(M)$；若取单 dyadic 块 $F_{j,z}(r)=1_z(r)\mu(r)H_j(r)$ 则对应 $B_{j,z}$）。

对**素数子集 $U$**，记完全积性函数 $\chi:\mathbb{N}\to\{-1,+1\}$，$\Lambda_U(m):=(1+\chi(m))\Lambda(m)$（与 $2\cdot 1_U(m)\log m$ 差 $O(N^{1/2}L)$），并定义**一阶分解闭合差**
$$\Delta_\chi(b) := (1 * \Lambda_U)(b) - \log b = (1 * (\chi\Lambda))(b) = \sum_{p^j \mid b} \chi(p)^j \log p.$$

---

## 想法一：Barban–Vehov / Graham 光滑截断下的一阶源端分解封闭转移恒等式

### 1. 一句话
把源端 $\Lambda=\mu*\log$ 按 Barban–Vehov / Graham 光滑权 $\lambda_{\mathrm{G}}$（支集 $a\le A_2=N^{1/2}L^{-C}$）切分为“低支集保留光滑 $\log$ + 高支集保留 $\log=1*\Lambda$ 分解”，借助粗补数 $F_z$ 的小模 BV 消零，把大素数反射偏差 $B_z$ 精确等价转移为**源端素数支撑与主和几乎不相交**的短素数缩放双线性和 $R_{\mathrm{G}}(\Lambda;F_z)$。

### 2. 核心恒等式、对 $w_U$ 的精确失败项与非改写证明

取截断尺度 $1 \le A_1 < A_2 \le N^{1/2}L^{-C}$（例如 $A_1 = N^{1/2-2\eta}$，$A_2 = N^{1/2-\eta}L^{-C}$，$\eta\in(0,1/8)$ 固定；或 $A_1=N^{1/4}, A_2=N^{1/2}L^{-C}$）。定义 Graham 光滑 Möbius 权与对应的高支集筛权：
$$\lambda_{\mathrm{G}}(a) := \begin{cases} \mu(a), & 1\le a\le A_1, \\ \mu(a)\dfrac{\log(A_2/a)}{\log(A_2/A_1)}, & A_1 < a \le A_2, \\ 0, & a > A_2, \end{cases} \qquad \nu_{\mathrm{G}}(k) := \delta_1(k) - \sum_{a\mid k}\lambda_{\mathrm{G}}(a) = \sum_{a\mid k}(\mu(a)-\lambda_{\mathrm{G}}(a)).$$
显然对一切 $1\le k\le A_1$ 有 $\nu_{\mathrm{G}}(k)=0$。对任意源权 $w$ 与补数权 $F$ 定义：
$$S(w;F) := \sum_{m+r=N} w(m)F(r),\qquad R_{\mathrm{G}}(w;F) := \sum_{\substack{dk+r=N \\ k>A_1}} w(d)\nu_{\mathrm{G}}(k)F(r), \qquad L_{\mathrm{G}}(F) := \sum_{a\le A_2}\lambda_{\mathrm{G}}(a)\sum_{ab+r=N}(\log b)F(r).$$

- **真素数恒等式**（逐 $N$ 精确）：利用 $\mu*1=\delta_1$ 及 $1*\Lambda=\log$，写成 $\Lambda = (\lambda_{\mathrm{G}}*1)*\Lambda + ((\mu-\lambda_{\mathrm{G}})*1)*\Lambda = \lambda_{\mathrm{G}}*\log + \nu_{\mathrm{G}}*\Lambda$，在 $m+r=N$ 上配对得
  $$S(\Lambda; F) - R_{\mathrm{G}}(\Lambda; F) = L_{\mathrm{G}}(F). \tag{1.1}$$
- **对 $w_U=\Lambda_U=(1+\chi)\Lambda$ 的精确失败项**：将 $\Lambda_U$ 代入 (1.1) 左边并减去不含源权的 $L_{\mathrm{G}}(F)$，因 $1*\Lambda_U = \log + \Delta_\chi$，精确闭合差为
  $$\mathcal{E}_{\mathrm{G}}(\chi; F) := \big(S(\Lambda_U;F)-R_{\mathrm{G}}(\Lambda_U;F)\big) - L_{\mathrm{G}}(F) = \sum_{a\le A_2}\lambda_{\mathrm{G}}(a)\sum_{ab+r=N}\Delta_\chi(b)\,F(r) \tag{1.2}$$
  $$= \sum_{m+r=N}\chi(m)\Lambda(m)F(r) - \sum_{\substack{dk+r=N \\ k>A_1}}\chi(d)\Lambda(d)\nu_{\mathrm{G}}(k)F(r). \tag{1.2'}$$
- **在 $m+r=N$ 上导出的带符号约束**：取 $F=F_z$。因 $A_2\le N^{1/2}L^{-C}$ 处于 $F_z$ 的 Bombieri–Vinogradov 水平以内（详见论证骨架步 2），有 $L_{\mathrm{G}}(F_z)=O_K(NL^{-K})=o(M)$。再把 $d\le N^\eta$（此时 $da\le N^\eta A_2\le N^{1/2}L^{-C}$）并入 Type I 消去，导出纯带符号的跨尺度约束：
  $$B_z = \sum_{m+r=N}\Lambda(m)F_z(r) = \sum_{N^\eta < d < N/(2A_1)} \Lambda(d) \sum_{\substack{k>A_1 \\ dk+r=N}} \nu_{\mathrm{G}}(k) F_z(r) + O_K(N L^{-K}). \tag{1.3}$$
- **为何 (1.3) 不是配对计数的改写**：
  1. **源端素数支撑几乎完全不交**：取 $A_1=N^{1/2-2\eta}$（或 $A_1=N^{1/2}L^{-2C}$）。左边 $B_z$ 的 $1-O(N^{-1/2+3\eta})$ 质量全部支撑在**大素数** $m\in(N^{1/2+2\eta}, N/2)$ 上，而右边 $R_{\mathrm{G}}$ 的全部源端素数支撑在**严格更短的素数** $d\in(N^\eta, \frac{1}{2}N^{1/2+2\eta})$ 上。
  2. **反事实检验**：若固定补数端 $F_z$，仅在大素数 $p>\frac{1}{2}N^{1/2+2\eta}$ 上构造使 $R_U(N)=0$ 的 $U$ 模型（保持 $d\le \frac{1}{2}N^{1/2+2\eta}$ 不变），则 $R_{\mathrm{G}}(\Lambda_U;F_z)\equiv R_{\mathrm{G}}(\Lambda;F_z)$ 与 $L_{\mathrm{G}}(F_z)$ **逐点不变**，唯独 $S(\Lambda_U;F_z)$ 跳变 $\asymp M$，于是 (1.1) 被 $\mathcal{E}_{\mathrm{G}}(\chi;F_z)\approx M$ 破坏。这证明 (1.3) 并非原计数 $P$ 的代数重排，而是全体素数分解封闭 $1*\Lambda=\log$ 强加在大素数与短素数缩放族之间的刚性跨尺度锁定。

### 3. 入场表五项

1. **打哪个缺口及蕴含方向**：直接针对合并和 $|B_z|=|\sum_j B_{j,z}| \le M/2$（即任务书指出的比 $D_z\le M/2$ 更弱但已足够推出强哥德巴赫的充分条件；对单个 dyadic 块 $F_{j,z}$ 同样逐块成立，若每块能控至 $\ll M L^{-1-\delta}$ 则蕴含 $D_z\le M/2$）。只要证明 $|R_{\mathrm{G}}(\Lambda;F_z)|\le M/2 - o(M)$，由 (1.3) 即得 $|B_z|\le M/2$。
2. **奇偶性信息从哪来及为何不被 HA2 保留**：
   - 源端奇偶性信息来自全体素数分解封闭 $1*\Lambda=\log$ 与 Möbius 反演 $\mu*1=\delta_1$ 在截断边界 $A_1\sim A_2$ 处的耦合恒等式 (1.1)；补数端奇偶性信息来自粗数封闭子环 $\mathcal{R}_z=\{n:P^-(n)>z\}$ 上的 $\mu_z\cdot\log = -\Lambda_z - (\mu_z)_{>z}*\Lambda_z$（保证 $L_{\mathrm{G}}(F_z)=o(M)$ 及后续非对角相消）。
   - **HA2 不保留它**：HA2 的有效源权 $w_{\mathrm{HA2}}(m)=V(z_{\mathrm{HA}})^{-1}R_{z_{\mathrm{HA}}}(m)(1+\mu(N-m)R_{z_{\mathrm{HA}}}(N-m))$ 既不是单变量函数（含补数耦合 $\mu(N-m)$），其底权 $V(z_{\mathrm{HA}})^{-1}R_{z_{\mathrm{HA}}}$ 卷积 $1$ 得到的是粗约数函数而非 $\log$，根本不满足 $1*w=\log$；实测（见下）在 (1.1) 上直接爆出 $\mathrm{Fail}/M = +0.857$。
3. **试金石与第 0.5 / 0.7 关逐项失效定位**：
   - **$U$ 模型与 MC 多中心影子**：无论单边零配对 $U_1$（$\chi(p)=-1$ 对 $p+q=N$，$p<N/2$）或双边零配对 $U_2$（$\chi(p)=-\chi(N-p)$），均死在**步 1（恒等式 (1.1) 本身）**：$1*\Lambda_U = \log+\Delta_\chi\ne\log$，失败项 $\mathcal{E}_{\mathrm{G}}(\chi;F_z)\asymp M$（而 $R_{\mathrm{G}}(\Lambda_U;F_z)$ 几乎不变）。
   - **Selberg 假素数 $1+\lambda$**：若作源权 $w=1+\lambda$，死在**步 1**：$1*(1+\lambda)=\tau+\mathbf{1}_\square \ne \log$（不仅差平方指示 $\mathbf{1}_\square$，且 $\tau(b)$ 方差 $\asymp (\log b)^3$，闭合差 $\mathcal{E}_{\mathrm{G}}^{\mathrm{Sel}}(F)=\sum_{a\le A_2}\lambda_{\mathrm{G}}(a)\sum_{ab+r=N}(\tau(b)+\mathbf{1}_\square(b)-\log b)F(r)\ne 0$）；若作补数端假素数替换，死在**步 2**（破坏补数端恒等式 $1_P=(1-\mu)H+G$ 与 $L_{\mathrm{G}}(F)=o(M)$）。
   - **反射权 $1-\lambda(m)\lambda(N-m)$**：乘在源端构成 $w_{\mathrm{ref}}(m)=(1-\lambda(m)\lambda(N-m))\Lambda(m)$，一方面耦合了 $N-m$ 破坏源端可分离性，死在**步 1**（$1*w_{\mathrm{ref}}\ne \log$）；另一方面若将 $-\lambda(N-m)$ 吸收到补数端，则 $\lambda(r)F_z(r)=1_z(r)\mu^2(r)H(r)$ 将振荡 $\mu_z$ 翻正，直接击穿**步 2**的 $L_{\mathrm{G}}=o(M)$（爆出 $+M$ 主项）。
   - **双端着色影子**（$\nu_c=\mu^2-(1+\chi)(\mu^2-\mu)$，$w_U=(1+\chi)\Lambda$）：死在**步 1**。把 $F_c(r)=1_z(r)\nu_c(r)H(r)$ 代入，$L_{\mathrm{G}}(F_c)$ 与 $R_{\mathrm{G}}(\Lambda_U;F_c)$ 均小，全部零配对偏差 $+M$ 精确转化为源端闭合差 $\mathcal{E}_{\mathrm{G}}(\chi;F_c)\approx +1.05 M$。
   - **星形加权模型**：因修改了素数权 $w_*=(1+\chi_*)\Lambda$，死在**步 1**（闭合差 $\mathcal{E}_{\mathrm{G}}(\chi_*;F_z)\ne 0$）；且因偏置沿 $p+kq=N$ 分布，在单块 $F_{j,z}$ 上直接违背 $S(w_*;F_{j,z})-R_{\mathrm{G}}(w_*;F_{j,z})=L_{\mathrm{G}}(F_{j,z})$。
   - **HA2 零素数影子**：死在**步 1**（原始 $w_{\mathrm{HA2}}$ 违背 $1*w=\log$，闭合差 $\approx +0.86 M$）；若强行保留真 $\Lambda$ 而将 $(1+\mu(r)R_z(r))$ 吸收到补数端 $F_{\mathrm{HA2}}$，则死在**步 2**（$L_{\mathrm{G}}(F_{\mathrm{HA2}})\approx +0.80 M$，不再消零）。
   - **第 0.5 关与第 0.7 关补充**：
     - 对 (1.3) 右边按 dyadic 块 $d\sim D_1 < N/(2A_1)$ 将 $d$ 放外做 Cauchy–Schwarz：
       $$|R_{\mathrm{G}}(D_1)|^2 \le \Big(\sum_{d\sim D_1}\Lambda(d)^2\Big)\sum_{d\sim D_1}\Big|\sum_{k\sim K_1}\nu_{\mathrm{G}}(k)F_z(N-dk)\Big|^2. \tag{1.4}$$
       *所有改源端的保配对影子（$U$、MC、星形）击不穿 (1.4)*：右端完全不依赖 $\Lambda(d)$ 的符号，且由 Graham 界 $\sum_{k\sim K_1}\nu_{\mathrm{G}}(k)^2 \sim K_1/\log(A_2/A_1) \asymp K_1/L$，对角项（$k_1=k_2$）乘 $\sum\Lambda^2\asymp D_1 L$ 恰好把 $L$ 抵消，贡献仅为 $\sqrt{N D_1}\cdot L^{O(1)} \le N^{3/4+\eta} \ll M$！
     - *保留真 $\Lambda$、改补数端合数权的第二类保配对影子（CT3C、D5\_1 等）*：若其保持 $a\le A_2$ 的小模分布不变（$L_{\mathrm{G}}=o(M)$），则由 (1.1) 必迫使 $|R_{\mathrm{G}}|\approx |B_z|\asymp M$，从而击穿 (1.4) 的**非对角项**。因此，锁死第二类影子的必须是**补数端粗数封闭恒等式** $\mu_z\cdot\log = -\Lambda_z - (\mu_z)_{>z}*\Lambda_z$（及 $\mu_z$ 的积性），用于步 4 控制非对角项。
4. **阳性对照**：
   - 将 $F_z(r)$ 换为相加特征 $e(\alpha r)$，(1.1) 立即重现经典的 **Vaughan / Graham 圆法 Type I–II 分解**，可推出 Vinogradov 三素数定理与二元哥德巴赫几乎所有偶数定理（例外集 $\ll N L^{-A}$）。
   - 取 $A_1=N^{1/4}, A_2=N^{1/2}L^{-C}$，仅用步 1–3 与 Graham $L^2$ 界，可直接重现 $\sum_{k\le K}\nu_{\mathrm{G}}(k)^2\sim K/\log(A_2/A_1)$（Graham 1978）。
5. **首个可检验目标（附 $N=2\cdot 10^5$ 精确数值对照）**：
   - **目标**：在 $N\in[10^6, 3\cdot 10^7]$ 上检验 (1.1) 与 (1.4) 的非对角项比率 $\rho_{\mathrm{off}}(D_1):=\frac{D_1 L^{3}}{N^2}\sum_{d\sim D_1}|\sum_{k\sim K_1}\nu_{\mathrm{G}}(k)F_z(N-dk)|^2$ 随 $N$ 的衰减率。
   - **成功信号**：真素数下 $\mathrm{Fail}/M \equiv 0$、$|R_{\mathrm{G}}|/M \to 0$ 且 $\rho_{\mathrm{off}}(D_1) \ll L^{-\delta}$（说明非对角和确有超越平庸界的系统相消）；所有 $U_1$、$U_2$、HA2、反射权模型下 $|\mathrm{Fail}|/M \gtrsim 0.5\text{–}1.0$。
   - **失败信号**：若真 $F_z$ 的 $\rho_{\mathrm{off}}(D_1)$ 停留在 $\Omega(1)$，则 (1.4) 的 Cauchy–Schwarz 放缩过松，无法从二阶矩得到 $|R_{\mathrm{G}}|\le M/2$。
   - **已在 $N=2\cdot 10^5$（$z=13, h=0.05, A_1=21, A_2=447, M=14422.6$）实测的对照值**：

   | 模型 | $S/M$ | $R_{\mathrm{G}}/M$ | $L_{\mathrm{G}}/M$ | $\mathrm{Fail}/M$ |
   | :--- | ---: | ---: | ---: | ---: |
   | 真素数 $\Lambda + F_z$ | $-0.0980$ | $-0.0050$ | $-0.0930$ | $0.0000$ |
   | 单边零配对 $U_1 + F_z$（$P_{U_1}=0$） | $+0.4765$ | $+0.0035$ | $-0.0930$ | **$+0.5660$** |
   | 双端着色影子 $U_2 + F_c$（$P_{U_2}=0$） | $+0.9327$ | $-0.0316$ | $-0.0906$ | **$+1.0550$** |
   | 反射权 $(1-\lambda(m)\lambda(N-m))\Lambda$ | $+0.8285$ | $+0.0010$ | $-0.0930$ | **$+0.9205$** |
   | 星形偏置源（保 $p+q=N$ 配对） | $+0.1122$ | $-0.0044$ | $-0.0930$ | **$+0.2096$** |
   | 原始 HA2 有效源权 $w_{\mathrm{HA2}}$ | $+0.7554$ | $-0.0088$ | $-0.0930$ | **$+0.8571$** |
   | 随机半集 $\Lambda_{\mathrm{rand}} + F_z$ | $-0.0550$ | $-0.0041$ | $-0.0930$ | $+0.0421$ |

   （注：有限 $N=2\cdot 10^5$ 时 $L^{1/5}=1.65$ 很小，故 $L_{\mathrm{G}}/M=-0.093$ 为粗数 $\mu_z$ 的有限 $N$ 均值偏移，它与 $S/M=-0.098$ 几乎完全抵消，留下的真双线性残差 $R_{\mathrm{G}}/M$ 仅为 $-0.0050$；所有零配对影子的偏差几乎全部炸在 $\mathrm{Fail}/M$ 上。）

### 4. 论证骨架（5 步）

- **步 1（源端分解封闭恒等式）** `[已知代数变形，本轮已核]`：由 $\mu*1=\delta_1$、$1*\Lambda=\log$ 及 Graham 权 $\lambda_{\mathrm{G}}$，推出 (1.1) 与 (1.2)。
- **步 2（粗补数 $F_z$ 的 BV 消零）** `[已知工具组合，需补全技术细节，本轮已核框架]`：
  - 对主项：由 $\sum_{P^-(b)>z}\mu(b)\chi(b)b^{-s} = L(s,\chi)^{-1}\prod_{p\le z}(1-\chi(p)p^{-s})^{-1}$，在 GRH（甚至经典无零点区）下将围道移至 $\sigma = 1 - c/\log z = 1 - c' L^{-4/5}$，给出超多项式级 Siegel–Walfisz 抵消 $\ll \exp(-c'' L^{1/5})$。
  - 对模平均 $a\le A_2=N^{1/2}L^{-C}$：对 $F_z(r)$ 中 $d'>1$ 的块，$d'>z=\exp(0.35 L^{4/5})\gg L^C$ 且 $b'>N^{1/2+h}$，本身已是平衡 Type II 卷积，大筛法直接给出完整 BV 水平 $N^{1/2}L^{-C}$；对 $d'=1$ 块，利用粗数封闭恒等式 $\mu_z\cdot\log = -\Lambda_z - (\mu_z)_{>z}*\Lambda_z$（自动把合数拆成 $>z$ 的双线性乘积），同样达到完整 BV 水平 $N^{1/2}L^{-C}$。由此得 $L_{\mathrm{G}}(F_z)=O_K(NL^{-K})$，并将 $d\le N^\eta$ 并入 Type I，得 (1.3)。
- **步 3（对 $R_{\mathrm{G}}$ 按 $d\sim D_1$ 做 Cauchy 与对角项消除）** `[已知，Graham 1978]`：应用 (1.4) 及 $\sum_{k\sim K_1}\nu_{\mathrm{G}}(k)^2 \sim K_1/\log(A_2/A_1)$，对角项严格为 $O(\sqrt{N D_1}\,L^{O(1)})\ll N^{3/4+\eta}\ll M$。
- **步 4（控制非对角加权二元粗补数相关和）** `[新，需证 —— 最脆弱的一步]`：需证明对一切 $D_1\in(N^\eta, N/(2A_1))$，$K_1\asymp N/D_1$，
  $$\mathcal{C}_{\mathrm{off}}(D_1,K_1) := \sum_{\substack{k_1\ne k_2\sim K_1}} \nu_{\mathrm{G}}(k_1)\nu_{\mathrm{G}}(k_2) \sum_{d\sim D_1} F_z(N-dk_1)F_z(N-dk_2) \ll \frac{N^2}{D_1 L^{3+\delta}}. \tag{1.5}$$
  这里必须利用补数端粗数积性 $\mu_z(r)$ 与 $\Omega(r)\le L^{1/5}/0.35$，避免把 $F_z$ 视作黑盒。
- **步 5（汇总）** `[已知]`：对 $O(L)$ 个 dyadic 块求和，若 (1.5) 成立（$\delta>2$，若不按块平方和则对合并需 $\delta>0$ 后再乘 $L$ 块数，故精确阈值需 $L^{-(3+2\delta)}$ 以吸收 $O(L)$ 个 dyadic 块），得 $|R_{\mathrm{G}}(\Lambda;F_z)|=o(M)$，由 (1.3) 得 $|B_z|=o(M)\le M/2$。

### 5. 离目标多远（用参数说）
- **绝对目标与相对节省**：在 (1.5) 中，对 $k_1,k_2,d$ 取绝对值的平庸上界（计入 $\sum_{k\sim K_1}|\nu_{\mathrm{G}}(k)|\ll K_1 L^{-1/2}$ 与 $|F_z|$ 均值 $L^{-3/5}$）为
  $$\mathcal{C}_{\mathrm{off}}^{\mathrm{triv}} \asymp (K_1 L^{-1/2})^2 \cdot D_1 \cdot (L^{-3/5})^2 = \frac{N^2}{D_1} L^{-11/5}.$$
  而步 4–5 吸收 $O(L)$ 个 dyadic 块（即单块需 $|R_{\mathrm{G}}(D_1)|\ll M L^{-1-\delta}=N L^{-2-\delta}$，故平方和需 $\ll \frac{N^2}{D_1 L^{5+2\delta}}$）要求相对 $\mathcal{C}_{\mathrm{off}}^{\mathrm{triv}}$ 拿到 **$L^{-14/5-2\delta}$ 的二阶相消**（等价于对内层平均二元相关和在均方根意义下拿到 $L^{-7/5-\delta}$ 的相消）。
- **核心障碍定位**：步 4 的 (1.5) 是一个带 $\nu_{\mathrm{G}}$ 权重的缩放二元 Chowla 型平均和。即使有 $k_1,k_2$ 双重平均和 GRH 输入，目前对固定 $N$ 的此类线性型 $(N-dk_1, N-dk_2)$ 尚无现成定理能无条件或仅凭 GRH 拿到 $L^{-14/5}$ 级别节省；但与未截断的硬 Vaughan 相比，Graham 权已经把二阶平庸界直接压低了 $L^4$ 以上，且彻底绕开了所有改源端保配对影子。

---

## 想法二：截断 Selberg 二阶分解封闭恒等式 + 粗补数极端半素数自动消隐

### 1. 一句话
把 $\Lambda=\mu*\log$、$\log=1*\Lambda$ 与对数加性 $\log(ab)=\log a+\log b$ 同时留在反射线上构成截断 Selberg 二阶恒等式，借助**粗补数质量压缩 $T_z=M L^{2/5}$** 使极端不平衡半素数（$\min(p_1,p_2)\le \exp(L^{1/2})$）**平庸消失**，将 $L\cdot B_z$ 锚定到无复杂筛权的**纯平衡大素数乘积和** $Q_2^{>z_0}(F_z)$ 与短变量项 $R_{\mathrm{G}}^{(2)}$ 上。

### 2. 核心恒等式、对 $w_U$ 的精确失败项与非改写证明

对任意算术函数 $A$ 记二阶 Selberg 组合 $T_2(A):=A\cdot\log + A*A$。对真素数 $A=\Lambda$，由 Dirichlet 级数恒等式 $\zeta(-\mathcal{L}'+\mathcal{L}^2)=\zeta''$ 得二阶分解封闭：
$$1 * (\Lambda\cdot\log + \Lambda*\Lambda) = \log^2.$$
沿用想法一的 Graham 光滑权 $\lambda_{\mathrm{G}}$（支集 $a\le A_2=N^{1/2}L^{-C}$）与 $\nu_{\mathrm{G}}=\delta_1 - \lambda_{\mathrm{G}}*1$（$1\le k\le A_1$ 消零），由 $T_2(\Lambda) = (\lambda_{\mathrm{G}}*1)*T_2(\Lambda) + \nu_{\mathrm{G}}*T_2(\Lambda) = \lambda_{\mathrm{G}}*\log^2 + \nu_{\mathrm{G}}*T_2(\Lambda)$，在 $m+r=N$ 上配对 $F(r)$ 得**逐 $N$ 精确恒等式**：
$$\sum_{m+r=N}\Lambda(m)(\log m)F(r) + \sum_{m+r=N}(\Lambda*\Lambda)(m)F(r) - \sum_{\substack{dk+r=N \\ k>A_1}} T_2(\Lambda)(d)\,\nu_{\mathrm{G}}(k)F(r) = \sum_{a\le A_2}\lambda_{\mathrm{G}}(a)\sum_{ab+r=N}(\log b)^2 F(r). \tag{2.1}$$

- **对 $w_U=\Lambda_U=(1+\chi)\Lambda$ 的精确失败项**：因 $\chi$ 完全积性，$(\chi\Lambda)*(\chi\Lambda)=\chi\cdot(\Lambda*\Lambda)$。在 Dirichlet 级数上 $-\mathcal{L}_U'+\mathcal{L}_U^2 = \frac{\zeta''}{\zeta} + 2\frac{\zeta'}{\zeta}\frac{L_\chi'}{L_\chi} + \frac{L_\chi''}{L_\chi}$，两边乘 $\zeta$ 得二阶分解闭合差（可用 $\Delta_\chi=1*(\chi\Lambda)$ 写成纯卷积）：
  $$\Delta_\chi^{(2)} := 1 * T_2(\Lambda_U) - \log^2 = 2(\log * \chi\Lambda) + 1*\big(\chi\Lambda\cdot\log + (\chi\Lambda)*(\chi\Lambda)\big) = \Delta_\chi\cdot\log + \Delta_\chi*\Lambda + \Delta_\chi*(\chi\Lambda). \tag{2.2}$$
  将 $\Lambda_U$ 代入 (2.1) 左边减去右边 $L_{\mathrm{G}}^{(2)}(F)$，精确失败项为
  $$\mathcal{E}_{\mathrm{G}}^{(2)}(\chi;F) = \sum_{a\le A_2}\lambda_{\mathrm{G}}(a)\sum_{ab+r=N}\Delta_\chi^{(2)}(b)\,F(r). \tag{2.3}$$
  相比一阶失败项 (1.2)，$\Delta_\chi^{(2)}$ 显式包含**关于 $\chi$ 的二次卷积项 $(\chi\Lambda)*(\chi\Lambda)$ 与交叉项 $2(\log*\chi\Lambda)$**，强制耦合了单素数 $p+r=N$ 与半素数 $p_1p_2+r=N$ 上的符号偏差。

- **在 $m+r=N$ 上导出的带符号约束（粗补数独有的自动消隐机制）**：
  取 $F=F_z$：
  1. 右边 $L_{\mathrm{G}}^{(2)}(F_z)=O_K(NL^{-K})=o(ML)$（同想法一，由 $F_z$ 的 BV 水平 $N^{1/2}L^{-C}$ 消零）。
  2. 左边第一项：$\sum_{m+r=N}\Lambda(m)(\log m)F_z(r) = L\cdot B_z - \sum_{m+r=N}\Lambda(m)\log(N/m)F_z(r)$，而误差项绝对界 $\ll \sum_{m<N/2}\Lambda(m)\log(N/m)\cdot L^{-3/5} \asymp N L^{-3/5} = M L^{2/5} = o(ML)$！
  3. **左边第二项（核心亮点）**：记 $Q_2(F_z):=\sum_{p_1p_2+r=N}(\log p_1)(\log p_2)F_z(r)$（素数幂贡献 $O(N^{1/2}L^2)$）。取阈值 $z_0:=\exp(L^{1/2})$（最高可取至 $\exp(c L^{3/5})$）。对**极端不平衡半素数**（$\min(p_1,p_2)\le z_0$），直接取绝对值，利用粗补数质量 $T_z=M L^{2/5}$：
     $$\Big|Q_2^{\le z_0}(F_z)\Big| \le 2\sum_{p_1\le z_0}(\log p_1)\sum_{p_2<N/(2p_1)}(\log p_2)|F_z(N-p_1p_2)| \ll (\log z_0)\,T_z = M L^{9/10} = o(M L) ! \tag{2.4}$$
     （注意：若不粗化，非粗补数总质量为 $M L^2$，乘 $\log z_0$ 远超 $M L$，无法消隐；**正是粗补数的 $L^{2/5}$ 质量使小素因子半素数自动平庸消失**！）
  4. 由此在 $m+r=N$ 上导出带符号约束：
     $$L\cdot B_z = -\underbrace{\sum_{\substack{p_1,p_2 > z_0 \\ p_1 p_2 + r = N}}(\log p_1)(\log p_2) F_z(r)}_{=: \, Q_2^{>z_0}(F_z)} + \underbrace{\sum_{\substack{dk+r=N \\ k>A_1}} T_2(\Lambda)(d)\,\nu_{\mathrm{G}}(k)F_z(r)}_{=: \, R_{\mathrm{G}}^{(2)}(\Lambda;F_z)} + O(M L^{9/10}). \tag{2.5}$$

- **为何 (2.5) 不是配对计数的改写**：
  1. $B_z$ 支撑在单素数 $p+r=N$（$p>N^{1/2}$），而右边拆成了两个**与单素数支撑完全不交**的对象：① 仅支撑在**平衡半素数** $m=p_1p_2$（$p_1,p_2>\exp(L^{1/2})$）上的纯双线性和 $Q_2^{>z_0}(F_z)$；② 仅支撑在短数 $d<N/(2A_1)$ 上的 $R_{\mathrm{G}}^{(2)}(\Lambda;F_z)$。
  2. 任取只篡改大素数 $p>N/z_0$ 的 $U$ 模型，右边两项几乎完全不受影响，唯独左边 $L\cdot B_z(\Lambda_U)$ 跳变 $\asymp M L$，由 $\mathcal{E}_{\mathrm{G}}^{(2)}(\chi;F_z)$ 直接暴露。
  3. 更进一步，将 (2.5) 与 $L\times(1.3)$ 相减消去 $L\cdot B_z$，得到一条**不含 $B_z$ 本身**的半素数-短变量刚性守恒式 $Q_2^{>z_0}(F_z) = R_{\mathrm{G}}^{(2)}(\Lambda;F_z) - L\cdot R_{\mathrm{G}}(\Lambda;F_z) + O(ML^{9/10})$。

### 3. 入场表五项

1. **打哪个缺口及蕴含方向**：直接打 $|B_z|\le M/2$（等价于 $|L\cdot B_z|\le \frac{1}{2}ML$）。只需将 $Q_2^{>z_0}(F_z)$ 与 $R_{\mathrm{G}}^{(2)}(\Lambda;F_z)$ 各自控至 $\le \frac{1}{4}ML - o(ML)$（相对各自绝对质量只需省 $L^{-2/5}$ 与 $L^{-7/5}$），即蕴含强哥德巴赫。
2. **奇偶性信息从哪来及为何不被 HA2 保留**：
   - 来自源端**二阶分解封闭** $1*(\Lambda\cdot\log+\Lambda*\Lambda)=\log^2$（同时编码素数与半素数的全局算术守恒）+ 粗补数 $F_z$ 的低模 BV 消零与质量压缩 $T_z=M L^{2/5}$。
   - **HA2 不保留它**：HA2 既没有素数-半素数卷积闭合 $1*T_2(w)=\log^2$（其有效权满足的卷积与 $\log^2$ 相差 $\asymp M L$），又因补数耦合 $\mu(r)R_z(r)$ 破坏低模 BV 消零。
3. **试金石与第 0.5 / 0.7 关逐项失效定位**：
   - **$U$ 模型 / MC 多中心影子**：死在**步 1（恒等式 (2.1)）**，精确失败项为 (2.3) 的 $\mathcal{E}_{\mathrm{G}}^{(2)}(\chi;F_z)$（主项来自 $\chi(p)(\log p)^2 F_z(N-p) \asymp M L$，而平衡半素数 $Q_2^{>z_0}$ 与短变量 $R_{\mathrm{G}}^{(2)}$ 几乎不变）。
   - **Selberg 假素数 $1+\lambda$**：死在**步 1**。对 $w=1+\lambda$，$(w*w)(n)=\sum_{de=n}(1+\lambda(d))(1+\lambda(e))=\tau(n)+2\sum_{d|n}\lambda(d)+\lambda(n)\tau(n)$，与 $1*T_2(w)=\log^2$ 彻底偏离；补数端替换则死在**步 2**（$L_{\mathrm{G}}^{(2)}$ 不再消零）。
   - **反射权 $(1-\lambda(m)\lambda(N-m))\Lambda(m)$**：死在**步 1**（不可分离且破坏二阶封闭；实测 $N=2\cdot 10^5$ 下 $\mathrm{Fail}/(ML) = +0.7705$）与**步 2**（吸收到补数端后翻正 $\mu_z$）。
   - **双端着色影子**：死在**步 1**，$\mathcal{E}_{\mathrm{G}}^{(2)}(\chi;F_c)\asymp +ML$。
   - **星形模型**：死在**步 1**（实测 $N=2\cdot 10^5$ 下 $\mathrm{Fail}/(ML) = +0.1636$；沿 $p+kq=N$ 的偏置直接打破 $T_2(w_*)$ 的二阶闭合）。
   - **HA2**：死在**步 1**（源端无二阶分解封闭）与**步 2**（补数端 $L_{\mathrm{G}}^{(2)}(F_{\mathrm{HA2}})\asymp ML$）。
   - **第 0.5 / 0.7 关**：
     - 对 $Q_2^{>z_0}(F_z)$ 按 $p_1\sim P_1\in[z_0, N^{1/2}]$、$p_2\sim P_2=N/P_1\in[N^{1/2}, N/z_0]$ 做 dyadic 分块，并将 $p_2$ 放外作 Cauchy–Schwarz：
       $$|Q_2(P_1)|^2 \le \Big(\sum_{p_2\sim P_2}(\log p_2)^2\Big)\sum_{n\sim P_2}\Big|\sum_{p_1\sim P_1}(\log p_1) F_z(N-p_1 n)\Big|^2. \tag{2.6}$$
       *改源端影子击不穿 (2.6)*：其对角项（$p_1=p_1'$）仅为 $\sqrt{(P_2 L)\cdot(P_1 L)\cdot P_2 \cdot L^{O(1)}} = \frac{N}{\sqrt{P_1}}L^{O(1)} \le N\exp(-\frac{1}{2}L^{1/2})L^{O(1)} \ll_A N L^{-A}$！
       *第二类补数端保配对影子*会击穿 (2.6) 的非对角项 $\sum_{p_1\ne p_1'\sim P_1}(\log p_1)(\log p_1')\sum_{n\sim P_2} F_z(N-p_1 n)F_z(N-p_1' n)$，故同样必须动用补数端粗数封闭恒等式 $\mu_z\cdot\log = -\Lambda_z - (\mu_z)_{>z}*\Lambda_z$ 来锁死。
4. **阳性对照**：
   - 将 $F_z$ 换成常数权 $1$，(2.1) 在无截断时即经典的 **Selberg 素数定理初等证明核心恒等式**（Selberg 1949）；截断版重现 Bombieri (1975) 与 Goldston–Yıldırım 型的双线性素数-半素数分解。
   - 在粗补数上，(2.4) 无条件重现了“小素因子 $\le \exp(L^{1/2})$ 对粗补数半素数和的绝对贡献为 $o(ML)$”这一粗化压缩效应。
5. **首个可检验目标（附 $N=2\cdot 10^5$ 数值对照）**：
   - **目标**：检验 $Q_2^{>z_0}(F_z)/(ML)$、$|Q_2^{\le z_0}(F_z)|/(ML)$ 及 (2.6) 非对角项在 $N\in[10^6, 3\cdot 10^7]$ 随 $L$ 的标度。
   - **成功信号**：$|Q_2^{\le z_0}|_{\mathrm{abs}}/(ML)$ 按 $O(L^{-1/10})$ 单调下降；真素数 $\mathrm{Fail}/(ML)\equiv 0$ 且 $|Q_2^{>z_0}|/(ML), |R_{\mathrm{G}}^{(2)}|/(ML)\ll L^{-\delta}$；所有改源端零配对影子 $|\mathrm{Fail}|/(ML)\gtrsim 0.5\text{–}1.0$。
   - **失败信号**：(2.6) 非对角项在 $P_1\sim N^{1/2}$ 附近不具备相对于平庸界至少 $L^{-14/5}$ 的二阶相消。
   - **$N=2\cdot 10^5$（$z_0=32$）实测对照值**（均除以 $ML$）：
     - 真素数：$S_2=-0.1579$，$R_{\mathrm{G}}^{(2)}=-0.0004$，$L_{\mathrm{G}}^{(2)}=-0.1576$，$\mathrm{Fail}=0.0000$；其中单素数主项 $-0.0859$，半素数项 $-0.0720$（$Q_2^{\le 32}$ 带符号值 $-0.0410$、绝对值和 $0.3355$；$Q_2^{>32}$ 带符号值 $-0.0227$、绝对值和 $0.2391$）。
     - 反射权 $(1-\lambda(m)\lambda(N-m))\Lambda$：$S_2=+0.6185$，$R_{\mathrm{G}}^{(2)}=+0.0056$，**$\mathrm{Fail}=+0.7705$**。
     - 星形偏置源：$S_2=+0.0065$，$R_{\mathrm{G}}^{(2)}=+0.0004$，**$\mathrm{Fail}=+0.1636$**。

### 4. 论证骨架（6 步）

- **步 1（截断 Selberg 二阶恒等式）** `[已知，Selberg 1949 + Graham 截断，本轮已核]`：推出 (2.1) 与对 $\Lambda_U$ 的精确闭合差 (2.2)–(2.3)。
- **步 2（低支集光滑项 BV 消零）** `[已知工具组合，本轮已核框架]`：同想法一步 2，得 $L_{\mathrm{G}}^{(2)}(F_z)=O_K(NL^{-K})$，并将 $\sum\Lambda(m)(\log m)F_z(r)$ 化为 $L\cdot B_z + O(ML^{2/5})$。
- **步 3（粗补数极端半素数平庸消隐）** `[新，已证]`：取 $z_0=\exp(L^{1/2})$，由 $T_z=ML^{2/5}$ 直接证得 $|Q_2^{\le z_0}(F_z)|\ll M L^{9/10}=o(ML)$，得 (2.5)。
- **步 4（平衡半素数 $Q_2^{>z_0}(F_z)$ 的非对角控制）** `[新，需证 —— 最脆弱的一步 A]`：对 (2.6) 的非对角素数步长双点相关和
  $$\sum_{\substack{p_1\ne p_1'\sim P_1}}(\log p_1)(\log p_1')\sum_{n\sim P_2} F_z(N-p_1 n)F_z(N-p_1' n) \ll \frac{N^2}{P_2 L^{3+2\delta}} \quad (z_0 < P_1 \le N^{1/2})$$
  给出相消界（注意这里步长是纯素数 $p_1,p_1'$，不再混杂截断 Möbius 权 $\nu_{\mathrm{G}}$，且当 $P_1$ 靠近 $z_0$ 时求和长度 $P_2\approx N\exp(-L^{1/2})$ 极长）。
- **步 5（短变量二阶残差 $R_{\mathrm{G}}^{(2)}(\Lambda;F_z)$ 的控制）** `[新，需证 —— 最脆弱的一步 B]`：同想法一步 4，需对 $T_2(\Lambda)(d)$（$d<N/(2A_1)$）配对的 $\nu_{\mathrm{G}}(k)F_z(N-dk)$ 控制非对角项。
- **步 6（汇总）** `[已知]`：步 4 与步 5 均做到 $o(ML)$ 后，由 (2.5) 得 $|B_z|=o(M)\le M/2$。

### 5. 离目标多远（用参数说）
- **相对自身质量的节省要求**：
  - $Q_2^{>z_0}(F_z)$ 的总绝对质量为 $\asymp M L^{7/5}$（目标 $\le \frac{1}{4}ML$），相对自身质量只需 **$L^{-2/5}$ 的一阶相消**（比 $B_z$ 自身质量所需节省完全相同，但对象换成了**天然双线性平衡半素数** $p_1,p_2>\exp(L^{1/2})$！）。
  - 若经 (2.6) 转成二阶非对角和，单块 $P_1$ 需相对平庸界 $P_1^2 P_2 L^{-6/5}=N P_1 L^{-6/5}$ 拿到 **$L^{-9/5-2\delta}$** 的二阶相消（对 $O(L)$ 个 dyadic 块求和后给出 $|Q_2^{>z_0}|=o(ML)$），**比想法一步 4 少要整整一个 $L$ 因子**，且完全消去了内层筛权 $\nu_{\mathrm{G}}$。
- **与已知技术的真实距离**：
  - 步 4 的“纯素数步长双点粗补数相关”在 $P_1\in[z_0, N^{1/2}]$ 上，虽比固定平移 Chowla 多了 $p_1,p_1'$ 平均，但仍是固定反射中心 $N$ 下的双点 $(N-p_1 n, N-p_1' n)$ 粗数 Möbius 相关性。如何利用粗补数 $\Omega(r)\le L^{1/5}/0.35$ 和 GRH（例如把 $F_z$ 拆为有限个 $k\le 3L^{1/5}$ 重粗素数卷积，并借助 $p_1 n + r_1 = N$ 与 $p_1' n + r_2 = N$ 的交叉消元 $p_1' r_1 - p_1 r_2 = N(p_1'-p_1)$），是从“精准挡住全部改源端影子”走向真正闭环的唯一剩余主墙。

---

## 覆盖说明

1. **本轮严格推演与核验过的内容**：
   - 恒等式 (1.1)、(2.1)，以及素数子集 $\Lambda_U=(1+\chi)\Lambda$ 的精确失败项 (1.2)/(1.2') 与二阶闭合差 (2.2)/(2.3) 均逐行代数推导并无误核验。
   - 粗补数 $F_z$ 的 BV 水平 $N^{1/2}L^{-C}$ 推导框架（$d'>z$ 的自动双线性保护、$d'=1$ 块的粗数封闭恒等式 $\mu_z\cdot\log = -\Lambda_z - (\mu_z)_{>z}*\Lambda_z$，以及 $\sigma=1-c/\log z$ 处的超对数 Siegel–Walfisz 界 $\ll\exp(-c' L^{1/5})$）。
   - 粗补数极端半素数平庸消隐界 (2.4)（$z_0=\exp(L^{1/2})$ 时 $\ll M L^{9/10}=o(ML)$）。
   - 所有上述恒等式、失败项及 6 类试金石模型的对照值，均通过本地沙箱脚本 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_330ba1eb498b4936bb984b3e1d669d00/run.py) 在 $N=2\cdot 10^5$ 上精确数值检验。
2. **凭记忆引用的外部文献结果（未在本轮查原文）**：
   - Barban–Vehov (1968) 与 S. Graham (1978, *J. Number Theory* 10, 83–94) 关于光滑截断权 $\lambda_{\mathrm{G}}$ 的精确二阶矩渐近 $\sum_{k\le K}\nu_{\mathrm{G}}(k)^2 \sim K/\log(A_2/A_1)$。
   - A. Selberg (1949) 二阶对数恒等式 $\Lambda\cdot\log+\Lambda*\Lambda = \mu*\log^2$。
   - Iwaniec–Kowalski (*Analytic Number Theory*, Ch. 5 & Ch. 17) 关于 GRH 下 $\log L(\sigma+it,\chi)$ 的界及 Type II 双线性卷积的 Bombieri–Vinogradov 误差公式。
   - 任务书提及的 Lü–Wang–Wu (arXiv 2610.20242)、Lichtman (2611.28392)、Aquila (2612.00985) 仅依任务书摘要引用，未另行核对原文。
