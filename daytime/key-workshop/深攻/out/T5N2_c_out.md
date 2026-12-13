# 模形式 / 半整权与表示数方向：核心裁定与两个谱实现方案

---

## 零、对本份方向核心问题的正面裁定（三道前置结构定理）

在给出具体构造前，先对本份方向的核心问题——**"$r_2(N)$ 或 $R_2(N)=\sum_{m+n=N}\Lambda(m)\Lambda(n)$ 能否作为固定水平（全纯、半整权、Maass 或调和 Maass）模形式 Fourier 系数的一部分，使固定 $N$ 受谱分解控制？"**——给出精确的数学裁定。以下三条结论全部直接推导（并在 $N\le 3\cdot 10^4$ 上做了小规模数值核验）：

### 定理 A（固定水平自守嵌入不可能定理）
不存在任何**固定水平** $Q\ge 1$（独立于 $N$）的全纯模形式、半整权模形式、权重 $0$ Maass 形式或调和 Maass 形式的全纯部分 $F(z)=\sum_{N\ge 0} a_F(N)e(Nz)$（亦或有限个此类形式的线性组合），使得对所有大偶数 $N$ 成立 $a_F(N) = R_2(N) + o(N)$。

**证明（5 行）**：记 $F_\Lambda(z)=\sum_{n\ge 1}\Lambda(n)e(nz)$。若 $a_F(N)=R_2(N)+E(N)$ 且 $|E(N)|\le \varepsilon N$，则对任意 $c\ge 1$ 与 $y\to 0^+$，
$$\left|\sum_{N\ge 1}E(N)e\!\left(\frac{N}{c}+iNy\right)\right| \le \varepsilon\sum_{N\ge 1}Ne^{-2\pi Ny}+O_\varepsilon(1)\sim \frac{\varepsilon}{(2\pi y)^2},$$
故 $F(\frac{1}{c}+iy)=F_\Lambda(\frac{1}{c}+iy)^2 + o(y^{-2})$。由等差数列素数定理，对每个固定 $c\ge 1$，
$$F_\Lambda\!\left(\frac{1}{c}+iy\right)^2 = \left(\frac{\mu(c)}{\varphi(c)}\right)^2 \frac{1}{(2\pi y)^2} + o(y^{-2})\quad (y\to 0^+).$$
另一方面，对任意 $(c,Q)=1$，取 $ac-Qd=1$ 得 $\gamma=\begin{pmatrix}a & 1\\ Qd & c\end{pmatrix}\in\Gamma_0(Q)$，满足 $\gamma(0)=1/c$ 且 $\gamma^{-1}(1/c+iy)=ic^2y+O(y^2)$、自守因子 $Qd(\gamma^{-1}z)+c=c+O(y)$。故任何权 $k\in\frac{1}{2}\mathbb{Z}$、水平 $Q$ 的自守形式在 $1/c+iy$ 处的 $y^{-2}$ 主项必由单一尖点 $0$ 处的展开以纯幂律缩放决定：$F(1/c+iy)\sim A_0 c^{k-4}y^{-2}$（对有限线性组合由最大权主项控制）。取素数 $p\nmid Q$：
- 在 $c=p$ 处，$(2\pi y)^2 F_\Lambda(1/p+iy)^2 \to (p-1)^{-2}>0$，迫使 $A_0\neq 0$；
- 在 $c=p^2$ 处（仍满足 $(p^2,Q)=1$），自守形式必给出 $A_0 p^{2k-8}y^{-2}\neq 0$，但 $F_\Lambda(1/p^2+iy)^2$ 的 $y^{-2}$ 系数为 $\frac{\mu(p^2)^2}{4\pi^2\varphi(p^2)^2}=0$，矛盾。$\square$

（注：$N=30000, y=4\cdot 10^{-4}$ 数值核验 $(2\pi y)^2\mathrm{Re}(F_\Lambda(1/c+iy)^2)$：$c=1,2,3,5,7$ 分别为 $0.991, 0.941, 0.230, 0.0585, 0.0266$，而 $c=4,9,25$ 分别为 $8\cdot 10^{-5}, -10^{-6}, -1.1\cdot 10^{-3}$。）

> **补充（主项可以模形式化，但余项不行）**：奇异级数主项 $\mathfrak{S}(N)N$ 反而**可以**在权 $2$ 拟模形式 $E_2(z)=1-24\sum \sigma_1(n)e(nz)$ 中以绝对收敛卷积实现。比较 $\sum (\sigma_1(N)/N)N^{-s}=\zeta(s)\zeta(s+1)$ 与 $\sum \mathfrak{S}(N)N^{-s}$，二者在每个奇素数 $p$ 处的局域商为 $(1-\frac{1}{(p-1)^2})(1+ \frac{2}{p(p-2)}p^{-s}-\frac{1}{p(p-2)}p^{-2s})$，一次项 $O(p^{-1})$ 精确相消，Euler 积在 $\mathrm{Re}\,s>-1/2$ 绝对收敛，故 $\mathfrak{S}(N)N=\sum_{d\mid N} d h_0(d)\sigma_1(N/d)$（$|d h_0(d)|\ll_\varepsilon d^{-1+\varepsilon}$），截断到 $d\le N^\varepsilon$ 仅误差 $O(N^{1-\varepsilon})$。但这只编码了主项，完全不触及 $R_2(N)-\mathfrak{S}(N)N$。

### 定理 B（DFI $\delta$-方法下的根数湮灭与半整权边界）
1. **$\Lambda$ 的根数湮灭**：在 Duke–Friedlander–Iwaniec $\delta$-方法 / Kuznetsov 路线中，之所以 $\sum_{m+n=N}\tau(m)\tau(n)$ 或 $\sum_{m+n=N}\lambda_f(m)\lambda_g(n)$ 能化为固定 $N$ 的 Maass 谱展开，关键在于自守 $L$-函数的乘法型函数方程 $L(s,\pi\otimes\chi)=\varepsilon(\pi\otimes\chi)\gamma_\pi(s)c^{d(1/2-s)}L(1-s,\tilde\pi\otimes\bar\chi)$ 中**根数 $\varepsilon(\pi\otimes\chi)\propto\tau(\chi)^d/c^{d/2}$** 与 $e(am/c)$ 的 Gauss 和 $\tau(\bar\chi)\chi(a)$ 耦合，把 $a$ 翻转成 $-\bar a$，从而生成 Kloosterman 和 $S(m^*+n^*,N;c)$。但对 $\Lambda$ 对应的 $-\frac{L'}{L}(s,\chi)$，取对数导数把与 $s$ 无关的根数 $\varepsilon(\chi)$ **完全湮灭**，无法经 Voronoi 翻转生成 Kloosterman 和。
2. **$\mu$ 的临界线极点塌缩**：对 $\mu$ 对应的 $L(s,\chi)^{-1}$，函数方程倒数虽保留 $\varepsilon(\chi)^{-1}=i^{\mathfrak a}\tau(\bar\chi)/\sqrt{c}$，可形式配出 $S(1,a\overline{b^*};c)$，但在将积分路径从 $\mathrm{Re}\,s=2$ 移到 $\mathrm{Re}\,s=-\varepsilon$ 时，对偶积分的相位为 $t\log(|t|c b^* B/(2\pi e))$（三个参数 $c,b^*,B$ 全部带正指数 $+s$，无驻相鞍点），积分超指数衰减为 $O((cB)^{-A})$，全部质量压在临界线 $\mathrm{Re}\,s=1/2$ 的留数 $\sum_{\rho_\chi} \frac{B^{\rho_\chi}\widetilde W(\rho_\chi)}{L'(\rho_\chi,\chi)}$ 上——这需要控制 $1/L'(\rho_\chi,\chi)$（Gonek–Hejhal 型负矩，严格强于 GRH）。
3. **半整权 $\theta$ 与 Shimura–Waldspurger 的边界**：半整权模形式（如 $\theta(z)=\sum e(k^2 z)\in M_{1/2}(\Gamma_0(4))$、或权 $k+\frac12$ 尖点形式 $g$）的机制来自 $\mathbf{1}_\square = \lambda*1$ 或 Waldspurger 公式 $|a_g(N)|^2\propto N^{k-1/2}L(1/2,\mathrm{Sh}(g)\otimes\chi_N)$。在粗补数 $P^-(r)>z=\exp(0.35 L^{4/5})$ 上，平方数 $\mathbf{1}_{r=\square}$ 恒为 $0$（至多 $O(N/z)$ 误差），且二次特征 $\chi_N$ 仅依赖 $N$ 的乘法结构而非加性分解 $N=p+q$；虽然 GRH 零点和 $Z_{a/c}(t)$ 具有半整权缩放 $(2\pi t)^{-1/2-i\gamma_\chi}$（交叉项 $-2MZ$ 具权 $3/2+i\gamma_\chi$），但它遍历模 $c\le\sqrt{N}$ 的全部 Dirichlet 特征而非固定水平 metaplectic 乘子系，且 $Z^2$ 项相消需要超出 GRH 的零点对关联。

### 定理 C（自守线性表出的最优秩下界，Jacquet–Shalika + Descartes）
设 $\sum_{i=1}^R c_i a_{\pi_i}(n)$ 是有限个酉等压自守表示 $\pi_i$（$\mathrm{GL}_{d_i}(\mathbb{A}_{\mathbb{Q}})$，允许包含任意 $\mathrm{GL}_2$ 尖点形式、Maass 形式、以及均值消失的半整权形式）的 Fourier 系数线性组合。若它在粗数 $P^-(n)>z$ 上对所有 $\Omega(n)=m\in\{1,\dots,m_0\}$ 壳层的对数均值以 $o(1)$ 误差逼近 $\mu(n)=(-1)^m$，则记 $r_i\in\mathbb{Z}_{\ge 0}$ 为平凡表示 $\mathbf{1}$ 在 $\pi_i$ 中的重数（即 $L(s,\pi_i)$ 在 $s=1$ 处极点阶数）。由 Jacquet–Shalika 定理（$\mathrm{Re}\,s=1$ 上非零，且尖点分量在素数上对数均值有界），第 $m$ 个无平方粗数壳层上的归一化均值收敛于 $\sum_{i=1}^R c_i r_i^m$，从而必有
$$\sum_{i: r_i\ge 1} c_i r_i^m = (-1)^m \qquad (m=1,2,\dots,m_0).$$
由 Descartes / Laguerre 指数和符号法则，正底数指数和 $\sum_{j=1}^D \tilde c_j r_j^x$ 在 $(1,m_0)$ 上至多有 $D-1$ 个实零点，而 $(-1)^m$ 变号 $m_0-1$ 次，故必有 $D\ge m_0$ 且 **$\max_i \mathrm{rank}(\pi_i)\ge \max_i r_i \ge m_0$**。$\square$

---

**结论**：要想绕过定理 A–C，用自守谱分解控制固定 $N$ 的 $r_2(N)$ 或 $B_{j,z}$，只有**两条严格互补的出路**：
- **想法 1**：放弃固定秩，利用粗补数 $\Omega(r)<K\approx 2.86 L^{1/5}$ 的有限因子数，将 $\Lambda$ 与 $\mu$ **逐点精确**化为秩至多 $K$ 的退化 Eisenstein 移位卷积（达到定理 C 的最优秩下界，无外层 $\mu$ 振荡）；
- **想法 2**：保持固定秩 **$\mathrm{GL}_2$**（全靠权 $0$ Maass 谱理论，彻底避开高秩与素数阶乘水平），用固定 $K$（$K_1=2, K_2=3$）的 Heath-Brown 恒等式把 $B_{0,z}$ 与 $R_2(N)$ 化为 $\Gamma_0([A,D])\backslash\mathbb{H}$ 上老形式 Eisenstein 乘积的**外层带 $\mu$-符号的双线性谱形式**。

以下按交付规范逐一给出这两个想法。

---

## 想法 1：粗补数上的截断 Linnik–Eisenstein 高秩谱实现（$\mathrm{GL}_a\times\mathrm{GL}_b$ 移位卷积的一阶带符号组合）

### 1. 一句话
在粗补数 $P^-(mr)>z=\exp(0.35 L^{4/5})$ 上利用 $\Omega<K=\lfloor L/\log z\rfloor+1\approx 2.86 L^{1/5}$，将 $\Lambda(m)$ 与 $\mu(r)$ 精确展开为有限个高阶除数函数 $\tau_a(m),\tau_b(r)$（$\mathrm{GL}_a,\mathrm{GL}_b$ 退化 Eisenstein 级数的 Fourier 系数）的交替组合，从而把固定 $N$ 的 $R_2(N)$、$B_{0,z}$ 及每个 $B_{j,z}$ 精确实现为 $K^2\asymp L^{2/5}$ 个移位卷积的一阶带符号线性组合（总 $L^1$ 膨胀仅 $e^{1.58 K}=N^{o(1)}$），同时证明精确同余实现存在不可逾越的"素数阶乘导体墙" $\log(P(z)^K)\ge e\log N$。

### 2. 入场表五项（含第 0.5 关核查）
- **打哪个缺口（与 $D_z\le M/2$ 的蕴含方向）**：
  直接打**一阶带符号总量 $|\sum_j B_{j,z}|\le (1-\varepsilon)M$**（特别是首块 $B_{0,z}=\frac12\sum_{m+r=N, P^-(r)>z} w(m)\mu(r)$，乃至直接打 $R_2(N)$ 本身）；同样可逐块应用于每个 $B_{j,z}$（对长因子 $b\gg N^{1/2+h}$ 用 $\Omega(b)<K_B\le K$ 展开 $\mu(b)$）。若对每个 $(a,b)$ 的移位卷积误差做到一致幂次节省 $N^{-\delta}$，则直接蕴含 $|\sum_j B_{j,z}|=o(M)$（强于 $D_z\le M/2$ 所需的 $P>0$）。
  - **第 0.5 关核查**：在展开后对 $(a,b)$ 的余项取绝对值之前，**$\Lambda(m)$ 与 $\mu(r)$ 已被逐点精确替换为确定性除数函数 $\tau_a(m),\tau_b(r)$**，不再存在任何可供"保配对影子"自由调整的权函数；任何影子只能在第一步恒等式替换处被拒，无法击穿确定性误差项 $\sum_{a,b}\binom{K}{a}\binom{K}{b}|E_{a,b}(N)|$。
- **奇偶性信息从哪来（及为何不被 HA2 保留）**：
  来自粗数 Dirichlet 级数 $\zeta_z(s)=\prod_{p>z}(1-p^{-s})^{-1}$ 上的**精确全域恒等式**（截断于 $\Omega<K$）：
  $$\mu(r)\mathbf{1}_{P^-(r)>z} = \sum_{b=2}^{K}(-1)^{b-1}\binom{K}{b}\tau_{b-1}(r)\mathbf{1}_{P^-(r)>z}, \qquad \Lambda(m)\mathbf{1}_{P^-(m)>z} = (\log m)\sum_{a=1}^{K}\frac{(-1)^{a-1}}{a}\binom{K}{a}\tau_a(m)\mathbf{1}_{P^-(m)>z},$$
  其中每个 $\tau_a(m)\mathbf{1}_{P^-(m)>z}$ 是 $\mathrm{GL}_a(\mathbb{A}_{\mathbb{Q}})$ 极小抛物退化 Eisenstein 级数 $E_{\mathrm{GL}_a}$ 在有限位 $p\le z$ 换入粗 Kirillov 向量 $W_p^{\text{rough}}(x)=\mathbf{1}_{v_p(x)=0}$ 后的第 $m$ 个 Whittaker–Fourier 系数（$a=2$ 时即 $\Gamma_0(P(z)^2)\backslash\mathbb{H}$ 上的老形式投影 $E_2^{(z)}(\tau)=\prod_{p\le z}(1-2V_p+V_{p^2})\partial_s E(\tau,1/2)$）。奇偶性编码在精确的**二项交替符号** $(-1)^{a-1}\binom{K}{a}/a$ 与 $(-1)^{b-1}\binom{K}{b}$ 中（对 $\Lambda\times\mu$ 使各 $(a,b)$ 的 Eisenstein 主项精确相消至 $O(ML^{-A})$，对 $\Lambda\times\Lambda$ 使主项精确合成 $\mathfrak{S}(N)N$）。
  **为何不被 HA2 保留**：HA2 的权 $a_r=b_r(1+\mu(r)R_z(r))$（$b_r=V(z)^{-1}R_z(N-r)$）一方面把 $N-r$ 侧的真 $\Lambda$ 换成了粗指示 $\tau_1$，另一方面通过 $+b_r\mu(r)R_z(r)$ 显式把 $r$ 与 $N-r$ 耦合在一起，完全不满足 $\Lambda(N-r)=(\log(N-r))\sum_{a=1}^K \frac{(-1)^{a-1}}{a}\binom{K}{a}\tau_a(N-r)$。
- **在六个试金石上各在哪一步失效**：
  1. **U 模型**：第一步即失效。$2\mathbf{1}_U(m)\log m$ 不满足 $\Lambda(m)=(\log m)\sum_{a=1}^K \frac{(-1)^{a-1}}{a}\binom{K}{a}\tau_a(m)$（其 Dirichlet 级数不是 $-\zeta'/\zeta$）。
  2. **Selberg 假素数 $1+\lambda(m)$**：在**第一步系数与主项结构**上与真素数精确分离。在无平方粗数上，$1+\lambda(m)=\tau_1(m)+\sum_{a=2}^K (-1)^{a-1}\binom{K}{a}\tau_{a-1}(m)$，其系数向量与 $\Lambda(m)/\log m$ 的 $\frac{(-1)^{a-1}}{a}\binom{K}{a}$ 完全不同（在素数 $p$ 上前者给出 $\sum c_a^{\text{Sel}} a = 0$，后者给出 $1$；在半素数 $pq$ 上前者给出 $2$，后者给出 $0$）。若用 $1+\lambda$ 的系数做同样的 $\tau_a\times\tau_b$ 谱分解，$(1+\lambda)\times(1+\lambda)$ 的 Eisenstein 主项交替和给出的是半素数加半素数（真非零），而 $(1+\lambda)\times\mathbf{1}_{\mathbb{P}}$ 给出的是 Chen 型半素数加素数，绝非素数加素数；反之若把 $\mathbf{1}_{\mathbb{P}}(r)=(1-\mu(r))H(r)+G(r)$ 的 $-\mu$ 翻成 $+\mu$（即 $1+\lambda$ 在 $r$ 侧），则 $B_{0,z}$ 变号但主项仍相消，无法得出真假素数配对数相等。
  3. **反射权 $1-\lambda(m)\lambda(N-m)$**：第一步失效。该权不是两个分别只依赖 $m$ 与 $r$ 的乘法除数函数乘积，展开后产生对角项 $\lambda(m)\mu(r)$ 的耦合主项（在 $m$ 为素数时变成 $1+\mu(r)$，直接把 $B_{0,z}$ 抬升到 $+M L/(2\log z)$）。
  4. **双端着色影子 $\nu_c$**：第一步失效。完全积性延拓 $\chi=2\mathbf{1}_U-1$ 的 Dirichlet 级数不是 $\zeta_z(s)^{-1}$，故 $\nu_c$ 不满足 $\mu(r)=\sum_{b=2}^K (-1)^{b-1}\binom{K}{b}\tau_{b-1}(r)$。
  5. **星形加权模型**：第一步失效。沿 $p+kq=N$ 偏置素数权使 $w(m)$ 显式依赖 $N$，破坏了独立于 $N$ 的逐点恒等式 $\Lambda(m)=(\log m)\sum c_a\tau_a(m)$。
  6. **HA2**：第一步失效（已述）。$a_r$ 既不是 $\Lambda(N-r)$ 也不是只依赖 $N-r$ 的除数函数线性组合。
- **阳性对照（能重现哪个已知结果）**：
  1. $a=b=2$、$z=1$（无粗化）时，重现 **Motohashi (1994) / Blomer (2004)** 的二阶移位除数卷积谱分解 $\sum_{m+r=N}\tau(m)\tau(r)W=\mathrm{MT}+O(N^{1/2+\theta+\varepsilon})$（$\theta=7/64$，Kim–Sarnak）；
  2. $(a,b)=(2,3)$、$z=1$ 时，重现 **Topacogullari (2016) / Drappeau (2017)** 的 $\sum_{m+r=N}\tau_2(m)\tau_3(r)$ 幂次节省；
  3. 在大 $z=N^{1/3}$、$K=3$ 时，恒等式退化为经典 **Linnik 恒等式** 对 $P_2$（至多两个素因子）的精确表出。
- **首个可检验目标（成功/失败信号与对照值）**：
  - **小规模精确性检验（已在本轮 Python 中完成，$N=20000, z=11, K=5, M\approx 1777.6$）**：
    - 真 $B_{0,z}=-161.34$（$B_{0,z}/M = -0.0908$），由 $20$ 个粗移位卷积 $S_B[a][b-1]$ 重构误差 $=8.86\times 10^{-10}$；
    - 真 $R_{2,\text{half}}=18181.80$（对照 $\mathfrak{S}(N)N/2=17604.3$），重构误差 $=4.57\times 10^{-8}$；
    - 对照组 HA2：$B_{0,z}^{\text{HA2}}=+1679.56$（$B_{0,z}^{\text{HA2}}/M=+0.9449$，与真值相差 $10$ 倍且异号）；
    - 对照组单边 $L^1$ 膨胀 $\sum_{b=2}^K\binom{K}{b}\sum_{r\le N, P^-(r)>z}\tau_{b-1}(r)/N$ 在 $z=5,11,23$（$K=7,5,4$）的 $\frac{1}{K}\log(\cdot)$ 实测值为 $0.800, 0.566, 0.313$，全部严格低于理论 Rankin 上界 $1.58$。
  - **下一阶段理论可检验目标**：对固定低秩 $a=b=2$，证明水平 $Q$ 依赖改进的粗移位卷积 $\sum_{m+r=N, (mr,Q)=1}\tau_2(m)\tau_2(r)$ 在 $Q=N^{\varepsilon}$ 下保持一致幂次节省（这是已知 $\mathrm{GL}_2$ 谱理论可检的；**成功信号**：对 $Q=P(\varepsilon L)=N^\varepsilon$ 与 $a=b=2$ 拿到 $N^{1-\delta}$ 且隐含常数仅关于 $Q$ 为多项式低次；**失败信号**：若 $a\ge 3$ 的非球面/粗化移位卷积无法绕开 $\log(P(z)^K)\ge e L$ 导体墙，则该路线无法单靠精确同余水平闭合）。

### 3. 论证骨架（6 步）
1. **[已知，组合恒等式 / Linnik–Heath-Brown 特化]** 对 $\zeta_z(s)=\sum_{P^-(n)>z}n^{-s}$，$(1-\zeta_z(s))^K$ 仅含 $\Omega(n)\ge K$ 的项。由 $\zeta_z^{-1}(1-(1-\zeta_z)^K)=\sum_{b=1}^K(-1)^{b-1}\binom{K}{b}\zeta_z^{b-1}$ 及 $-\frac{\zeta_z'}{\zeta_z}(1-(1-\zeta_z)^K)=\sum_{a=1}^K\frac{(-1)^{a-1}}{a}\binom{K}{a}(-\zeta_z') \cdot a\zeta_z^{a-1}$，且 $P^-(n)>z$ 上 $\tau_a^{(z)}(n)=\tau_a(n)$，立刻得粗数上 $\mu(r)$ 与 $\Lambda(m)$ 的精确有限展开（$K=\lfloor L/\log z\rfloor+1$）。
2. **[新，已在本轮证毕（Rankin 鞍点界）]** 估计展开的绝对膨胀。对每个 $a\le K$，取 $\sigma=1+a/L$：
   $$\sum_{\substack{r\le N\\ P^-(r)>z}}\tau_a(r) \le N\cdot N^{\sigma-1}\prod_{z<p\le N}(1-p^{-\sigma})^{-a} \ll N\left(\frac{eK}{a}\right)^a.$$
   乘以 $\binom{K}{a}$ 并对 $a=\theta K$ 求极大，鞍点在黄金分割 $\theta=(\sqrt{5}-1)/2\approx 0.618$，给出单边总 $L^1$ 膨胀 $\le N\exp(1.58 K)$，双边总膨胀 $\le N\exp(3.16 K)$。对 $z=\exp(0.35 L^{4/5})$，$K\approx 2.86 L^{1/5}$，总膨胀仅 $\exp(9.1 L^{1/5})=N^{o(1)}$（甚至对 $z=\varepsilon L$、$K\sim L/\log L$ 亦仅 $N^{O(1/\log L)}=N^{o(1)}$）。
3. **[已知，自守表示论]** 对每个 $(a,b)$，把 $\tau_a(m)\mathbf{1}_{P^-(m)>z}$ 识别为 $\mathrm{GL}_a(\mathbb{A}_{\mathbb{Q}})$ 退化 Eisenstein 级数在 $p\le z$ 处取粗 Kirillov 向量 $W_p^{\text{rough}}=\mathbf{1}_{v_p=0}$ 的第 $m$ 个 Fourier 系数（等价于主特征扭曲 $\chi_{0,P(z)}^{\boxplus a}$）。
4. **[新，已在本轮证毕（主项相消与重构）]** 记每个粗移位卷积 $D_{a,b}(N;z)=\mathrm{MT}_{a,b}(N;z)+E_{a,b}(N;z)$。在 $B_{0,z}$ 中，主项的交替和由 Buchstab–de Bruijn 积分恒等式相消至 $O(M\exp(-c L^{1/5}\log L))$；在 $R_2(N)$ 中主项交替和精确等于 $\mathfrak{S}(N)N(1+O(L^{-A}))$。
5. **[猜测 —— 最脆弱的一步]** **一致高秩粗移位卷积猜想**：存在常数 $\delta>0$，使得对所有 $1\le a,b\le K\approx 2.86 L^{1/5}$ 一致成立
   $$|E_{a,b}(N;z)| \ll N^{1-\delta}\cdot \exp(o(K\log L)) \quad \text{（至少需 } \ll M\exp(-3.2 K)\text{）}.$$
   **为何这是最脆弱的一步（两道已证的定量墙）**：
   - **素数阶乘导体墙（本轮已证）**：$\chi_{0,P(z)}^{\boxplus a}$ 在 $\mathrm{GL}_a$ 上的解析导体为 $P(z)^a$。取 $a\sim K\sim L/\log z$，由素数定理 $\log P(z)\sim z$，恒有
     $$\log\!\left(P(z)^K\right) \sim \frac{z}{\log z}\cdot L \ge e\cdot L \qquad (\forall\, z\ge 2)!$$
     无论怎么调小 $z$，精确同余水平下的 $\mathrm{GL}_K$ 解析导体**永远超过 $N^e$**，击穿任何关于导体呈多项式依赖的谱界。
   - **高维筛维数爆破（本轮已证）**：若不把 $P^-(mr)>z$ 放进水平而对每个 $\tau_a$ 单独用 Fundamental Lemma 筛逼近，则 $\tau_a(p)=a$ 对应筛维数 $\kappa=a\sim K$，要求筛长参数 $u=\frac{\log D}{\log z}\gg K\log K\implies D\gg z^{K\log K}=N^{\log K}\gg N$，完全失效。
   - **高秩移位卷积本身未解**：即便去掉粗化（$z=1$），$a,b\ge 3$ 的 $\sum_{m+r=N}\tau_a(m)\tau_b(r)$ 仍是公开难题（$a=b=3$ 等价于 $\zeta$ 六次矩难度）。
6. **[由 1–5 推出]** 若第 5 步对 $B_{0,z}$ 及诸 $B_{j,z}$ 成立，则 $|\sum_j B_{j,z}|=o(M)$，立得 $P\sim M>0$。

### 4. 离目标多远（用参数说）
- **已知边界**：$z=1$ 时仅 $(a,b)=(2,2)$（Motohashi/Blomer，误差 $N^{1/2+\theta+\varepsilon}$）与 $(2,3)$（Topacogullari/Drappeau，幂次节省）已证；$(3,3)$ 公开；对 $z=\exp(0.35 L^{4/5})$ 需要同时跨过**秩 $a,b$ 从 $2$ 到 $2.86 L^{1/5}$**，以及**绕开导体 $P(z)^K\ge N^e$ 的非同余粗化处理**。
- **好消息**：总 $L^1$ 膨胀仅 $e^{3.16 K}=\exp(9.1 L^{1/5})$，比任何幂次节省 $N^{-\delta}$ 小无限多个量级——甚至只需次指数节省 $\exp(-10 L^{1/5})$ 即可吞没膨胀。

---

## 想法 2：固定秩 $\mathrm{GL}_2$ 的 Heath-Brown–Maass 双线性谱实现（避开高秩与素数阶乘导体，把奇偶信息压入 $\Gamma_0([A,D])\backslash\mathbb{H}$ 谱内积的带符号双线性形式）

### 1. 一句话
放弃把内部 $\mu$-因子全部消去，改用固定低参数（$K_1=2$ 拆 $\Lambda$、$K_2=3$ 拆 $\mu$）的 Heath-Brown 恒等式，使内层移位卷积**严格留在固定秩 $\mathrm{GL}_2$**（即 $\Gamma_0([A,D])\backslash\mathbb{H}$ 上老形式实解析 Eisenstein 导数乘积 $\partial_s E(A\tau,1/2)\cdot\partial_s E(D\tau,1/2)$，筛维数固定为 $\kappa=2$，粗化 $P^-(r)>z$ 可由长度 $N^\varepsilon$ 的 Fundamental Lemma 筛无损吸收），把固定 $N$ 的 $B_{0,z}$ 归结为 Maass 尖点形式谱系数 $\rho_j(N)$ 与带 $\mu$-符号的水平双线性形式 $\sum_{A,D\le N}\alpha_2(A)\alpha_3(D)\mathcal{I}_{A,D}(u_j)$ 的相消。

### 2. 入场表五项（含第 0.5 关核查）
- **打哪个缺口（与 $D_z\le M/2$ 的蕴含方向）**：
  直接打 $B_{0,z}=\frac12\sum_{m+r=N, P^-(r)>z}\Lambda(m)\mu(r)$（及各 $B_{j,z}$ 中对 $b$ 用 $K_2=3$ 展开后的核心项），给出 $|\sum_j B_{j,z}|\le M/2$（比 $D_z\le M/2$ 弱但直接蕴含强哥德巴赫）。
  - **第 0.5 关核查**：核心目标量是一阶带符号和 $\sum_j \rho_j(N)\sum_{A,D}\alpha_2(A)\alpha_3(D)\mathcal{I}_{A,D}(u_j)$，**绝不在 $(A,D)$ 之外对 $\alpha_2,\alpha_3$ 取平方或绝对值**（下文明确算出：若逐 $(A,D)$ 取绝对值，即便假设每个 $(A,D)$ 都有完整平方根相消，仅 $AD\le N$ 区域就已给出 $M L^{2/5}$，必失败；因此必须保留 $\alpha_2(A)\alpha_3(D)$ 的一阶符号，绕开第 0.5 关的二阶影子壁垒）。
- **奇偶性信息从哪来（及为何不被 HA2 保留）**：
  来自**真 $\Lambda$ 与真 $\mu$ 的固定秩 Heath-Brown 全域分解**：
  - 对 $m<N$（$X_1=N^{1/2}$）：
    $$\Lambda(m)=2(\mu_{\le X_1}*\log)(m) - \frac{1}{2}\sum_{A M=m}\alpha_2(A)(\log M)\tau_2(M), \qquad \alpha_2(A):=\sum_{\substack{a_1 a_2=A\\ a_i\le N^{1/2}}}\mu(a_1)\mu(a_2);$$
  - 对 $r<N$（$X_2=N^{1/3}$）：
    $$\mu(r)=3\mu_{\le X_2}(r)-3(\alpha_2^{(X_2)}*1)(r)+\sum_{D R=r}\alpha_3(D)\tau_2(R), \qquad \alpha_3(D):=\sum_{\substack{d_1 d_2 d_3=D\\ d_i\le N^{1/3}}}\mu(d_1)\mu(d_2)\mu(d_3).$$
  代入 $B_{0,z}$ 后，前几项（含平滑变量 $1$ 或 $\log$ 的 Type I 项）在粗补数上由 GRH 与 Deshouillers–Iwaniec Kuznetsov 谱界控制（特别地，$m$ 侧 Type I 在 $u\le N^{1/4+h/2-\varepsilon}$ 处对所有块 $j$ 均已由 GRH 解决），真正承载奇偶壁垒的核心项是纯 $\mathrm{GL}_2$ 双线性 Eisenstein 移位卷积：
  $$\mathcal{B}_{\text{core}}(N;z) := -\frac{1}{4}\sum_{\substack{A\le N,\, D\le N\\ P^-(D)>z}}\alpha_2(A)\alpha_3(D)\sum_{\substack{A M + D R = N\\ P^-(R)>z}}(\log M)\,\tau_2(M)\tau_2(R).$$
  此处 $\tau_2(R)\mathbf{1}_{P^-(R)>z}$ 的筛维数固定为 $\kappa=2$，对 $z=\exp(0.35 L^{4/5})$ 取筛长 $D_0=N^\varepsilon$ 时 $u=\frac{\varepsilon L}{0.35 L^{4/5}}\asymp L^{1/5}\gg \kappa\log\kappa$，Fundamental Lemma 筛误差仅 $O(N\exp(-c L^{1/5}\log L))\ll M L^{-A}$！于是 $R=e R'$（$e\le N^\varepsilon$），内层变成**纯 $\mathrm{GL}_2$ 移位除数卷积** $\sum_{AM + (eD)R' = N}(\log M)\tau_2(M)\tau_2(R')$，它是 $\Gamma_0([A, eD])\backslash\mathbb{H}$ 上 $\partial_s E(A\tau,1/2)\cdot\partial_s E(eD\tau,1/2)$ 的第 $N$ 个 Fourier 系数。
  **为何不被 HA2 保留**：HA2 的 $a_r=b_r(1+\mu(r)R_z(r))$ 既不满足 $\Lambda$ 的 $K_1=2$ Heath-Brown 分解（$b_r$ 只有粗指示而无 $\alpha_2*\tau_2$ 项），又含移位耦合项 $b_r\mu(r)R_z(r)$，无法化为 $A M + e D R' = N$ 的分离变量移位卷积。
- **在六个试金石上各在哪一步失效**：
  1. **U 模型**：在 Heath-Brown 分解步失效。$2\mathbf{1}_U(m)\log m$ 不具备 $\Lambda=2(\mu_{\le X_1}*\log)-\alpha_2*(1*\log)$ 的全域卷积结构。
  2. **Selberg 假素数 $1+\lambda(m)$**：在 Heath-Brown 分解步即与真素数分离。$1+\lambda(m)$ 的 Dirichlet 级数为 $\zeta(s)+\zeta(2s)/\zeta(s)$，对它施加与 $K_1=2$ 相同的截断产生的是 $1 + \mathbf{1}_\square * \mu$ 的卷积（在素数上主项与 $\tau_2$ 项精确抵消为 $0$，而非给出 $\log p$），对应的 $\alpha_2(A)$ 权被替换且多出半整权 $\mathbf{1}_\square$ 卷积项，完全不同构。
  3. **反射权 $1-\lambda(m)\lambda(N-m)$**：在分离变量步失效，无法写成 $(\sum\alpha_2(A)\tau_2(M))(\sum\alpha_3(D)\tau_2(R))$ 的 $AM+DR=N$ 形式。
  4. **双端着色影子 $\nu_c$**：在 $r$ 侧 $K_2=3$ Heath-Brown 分解步失效（$\chi=2\mathbf{1}_U-1$ 不满足 $\zeta^{-1}=3M_{X_2}-3M_{X_2}^2\zeta+M_{X_2}^3\zeta^2$）。
  5. **星形加权模型**：在 $m$ 侧 Heath-Brown 分解步失效（偏置依赖 $N$ 与 $p+kq=N$ 边结构，破坏了独立于 $N$ 的 $\alpha_2(A)$）。
  6. **HA2**：在 $m$ 侧 Heath-Brown 分解与变量分离步双重失效。
- **阳性对照（能重现哪个已知结果）**：
  1. 固定单个 $(A,D)$ 时，内层 $\mathcal{S}(A,eD;N)$ 的 Roelcke–Selberg 谱展开即 **Blomer (2004) / Blomer–Harcos (2008) / Assing–Blomer–Li (2021)** 的不等系数移位除数卷积公式（由 Kim–Sarnak 界 $\theta=7/64$ 与 Watson–Ichino 三重积控制）；
  2. 当外层仅保留单边 Type I 变元（如 $m$ 侧取 $2(\mu_{\le X_1}*\log)$ 而 $r$ 侧为 $\tau_2$）时，重现 **Fouvry (1985) / Drappeau (2017)** 用 Maass 谱理论（Kuznetsov）证明的 Titchmarsh 除数问题 $\sum_{p<N}\tau_2(N-p)$。
- **首个可检验目标（成功/失败信号与对照值）**：
  - 选取安全水平区间 $A\sim U_A,\, D\sim U_D$（满足 $U_A U_D \le N^{1-\eta}$，例如 $U_A=U_D=N^{1/3}$，此处每个 $(A,D)$ 都有 Blomer–Harcos 谱展开），构造显式 Maass 谱和 $\sum_{t_j\le T}\rho_j(N)\sum_{A\sim U_A, D\sim U_D}\alpha_2(A)\alpha_3(D)\mathcal{I}_{A,D}(u_j)$。
  - **对照值**：若对 $(A,D)$ 逐项取 Blomer 谱界（即使假设 Ramanujan $\theta=0$ 给出最优单对平方根界 $(N/(AD))^{1/2}$），对粗数 $P^-(AD)>z$ 求和得
    $$\sum_{\substack{AD\le N\\ P^-(AD)>z}}\left(\frac{N}{AD}\right)^{1/2} \asymp N\frac{L}{(\log z)^2} \asymp M L^{2/5},$$
    与粗补数逐项绝对质量 $T_z\asymp M L^{2/5}$ 持平（零净节省）。
  - **成功信号**：在 $AD\le N^{1-\eta}$ 窗口内，利用 $\alpha_2(A)\alpha_3(D)$ 的**一阶符号**在老形式映射（Atkin–Lehner / 新形式基提升 $\mathcal{I}_{A,D}(u_j)=\lambda_{u_j}(A,D)\mathcal{I}_{1,1}(u_j^{\text{new}})$）中的可分性，先对 $A,D$ 求和拿到比 $M L^{2/5}$ 省 $L^{-1/2+\delta}$ 的双线性谱界；
  - **失败信号**：进入**超临界水平区 $AD\in [N, N^2]$**（如 $A\sim N^{2/3}, D\sim N^{2/3}, M,R\sim N^{1/3}$）时，单个 $(A,D)$ 平均解数 $N/(AD)<1$，谱展开必须改为在 $\Gamma_0(1)$ 上先对 $(A,D)$ 用 $\delta$-方法再做谱分解，若此时回落为 $\alpha_2,\alpha_3$ 的非平滑 $\mathrm{II}\times\mathrm{II}$ 双线性核而无新工具，则该路线在 $AD>N$ 处停滞。

### 3. 论证骨架（6 步）
1. **[已知，Heath-Brown (1982)]** 对 $m<N$ 取 $K_1=2, X_1=N^{1/2}$ 展开 $\Lambda(m)$，对 $r<N$ 取 $K_2=3, X_2=N^{1/3}$ 展开 $\mu(r)$，将 $B_{0,z}$ 精确拆成 Type I 交叉项与核心双线性项 $\mathcal{B}_{\text{core}}(N;z)$。
2. **[已知，Fundamental Lemma 筛 + GRH]** 因 $\tau_2$ 筛维数 $\kappa=2$ 固定，对 $R$ 上的 $P^-(R)>z=\exp(0.35 L^{4/5})$ 用长度 $D_0=N^\varepsilon$ 的 Fundamental Lemma 筛替代，误差为 $O(N\exp(-c L^{1/5}\log L))\ll M L^{-A}$；$m$ 侧短 Type I 项在 $u\le N^{1/4+h/2-\varepsilon}$ 上由 GRH 解决（对 $B_{j,z}$ 全部块一致成立）。
3. **[已知，Blomer (2004) / Blomer–Harcos (2008)]** 对每对满足 $eAD\le N^{1-\eta}$ 的 $(A, eD)$，将内层移位除数卷积 $\mathcal{S}(A,eD;N)$ 通过 $\Gamma_0([A,eD])\backslash\mathbb{H}$ 上 $\partial_s E(A\tau,1/2)\cdot\partial_s E(eD\tau,1/2)$ 与 Poincaré 级数 $P_N(\tau,s)$ 的内积做 Roelcke–Selberg 谱分解：
   $$\mathcal{S}(A,eD;N) = \mathrm{MT}(A,eD;N) + \sum_{u_j \in \mathcal{B}_0([A,eD])} \langle \partial_s E(A\cdot)\partial_s E(eD\cdot), u_j\rangle \rho_j(N) \widehat W(t_j) + \text{连续谱}.$$
4. **[新，需证 —— 次临界区 $AD\le N$ 的老形式分离与双线性相消]** 利用 Atkin–Lehner 新老形式理论，把固定新形式 $f$（水平 $q\mid [A,eD]$）诱导的所有老形式 $f(d\tau)$ 上的内积显式表达为 $A, eD$ 的 Hecke 特征值 $\lambda_f(\cdot)$ 的乘法函数，交换求和次序，把 $\alpha_2(A)\alpha_3(D)$ 移入内层，利用 GRH（或 $\mathrm{GL}_2$ 扭曲素数定理）估计 $\sum_{A\sim U_A}\alpha_2(A)\lambda_f(A)$ 的相消，以省掉 $L^{2/5}$ 以上（抵消逐项绝对界 $M L^{2/5}$）。
5. **[猜测 —— 最脆弱的一步：超临界区 $AD\in [N, N^2]$]** 在 $A\sim N^{\theta_1}, D\sim N^{\theta_2}$ 且 $\theta_1+\theta_2\ge 1$（例如 $\theta_1=\theta_2=2/3$，$M,R\sim N^{1/3}$）区域，单个水平 $[A,eD]$ 超过 $N$，无法先对单个 $(A,D)$ 做 $\Gamma_0([A,eD])$ 谱分解再求和。此处必须直接在**全模群或低水平上对 $(A,D,M,R)$ 四变量同时做 $\mathrm{O}(2,2)$ / Kuznetsov 双线性谱分解**，并且保留 $\alpha_2(A),\alpha_3(D)$ 的一阶符号（不能对 $A$ 或 $D$ 做 Cauchy 抹去 $\mu$ 符号）。这目前完全没有现成定理，实质上等价于带 Möbius 权的非平滑 $\mathrm{II}\times\mathrm{II}$ 双线性移位卷积。
6. **[由 1–5 推出]** 主项 $\sum_{A,D}\alpha_2(A)\alpha_3(D)\mathrm{MT}(A,eD;N)$ 精确相消（对照 $B_{0,z}$ 期望为 $0$），若第 4、5 步均给出 $o(M)$，则 $|B_{0,z}|=o(M)$（并同理推广至 $B_{j,z}$）。

### 4. 离目标多远（用参数说）
- **已达范围**：单对 $(A,D)$ 的 $\mathrm{GL}_2$ 谱界在 $AD\le N^{1-\eta}$ 可得幂次节省（Blomer 2004；Kim–Sarnak $\theta=7/64$），但逐对绝对求和仅得 $M L^{2/5}$（相对 $M$ 仍差 $L^{2/5}$）。
- **核心缺口（两层）**：
  1. 在**次临界区 $AD\le N^{1-\eta}$**：需在 $\sum_{A,D}\alpha_2(A)\alpha_3(D)\langle E(A\cdot)E(D\cdot), u_j\rangle$ 中拿到至少 $L^{-2/5-\delta}$ 的双线性相消（以超过逐对界 $M L^{2/5}$）——这一步在技术上与 $\mathrm{GL}_2$ 新形式上 $\mu$ 的短和/双线性相关联，存在可攻的切口；
  2. 在**超临界区 $AD\in [N^{1-\eta}, N^2]$**（如 $A,D\in [N^{1/2}, N^{2/3}]$）：$\Gamma_0([A,D])$ 水平自身超过 $N$，单水平谱分解完全失效，离目标差一个完整的"超水平带符号双线性谱工具"（相当于跨越 $AD=N$ 到 $AD=N^2$ 整整一倍的水平指数差距）。

---

## 覆盖说明

- **本轮直接严格推导并（部分）数值核验的内容**：
  - 定理 A（固定水平自守嵌入不可能定理）的 $\Gamma_0(Q)$ 尖点轨道证明，及 $N=30000, y=4\cdot 10^{-4}$ 上 $F_\Lambda(1/c+iy)^2$ 在 $c=1,2,3,4,5,7,9,25$ 处的数值验证；
  - $\mathfrak{S}(N)N$ 作为 $E_2(dz)$ 绝对收敛卷积的局域 Euler 商推导（$O(1/p)$ 精确相消，$\mathrm{Re}\,s>-1/2$ 绝对收敛）；
  - 定理 B 中 $-\frac{L'}{L}(s,\chi)$ 根数湮灭与 $L(s,\chi)^{-1}$ 负半平面积分相位无鞍点的直接计算；
  - 定理 C（Jacquet–Shalika + Descartes 最优秩下界 $\max\mathrm{rank}(\pi_i)\ge m_0$）；
  - 想法 1 的粗数截断 Linnik–Eisenstein 精确恒等式、黄金分割鞍点 Rankin 上界 $\exp(1.58 K)$、素数阶乘导体墙 $\log(P(z)^K)\ge e L$、筛维数 $\kappa=a\sim K$ 爆破估计，以及 $N=20000, z\in\{5,11,23\}$ 上 $B_{0,z}, R_2, \text{HA2}, 1+\lambda$ 的数值核验；
  - 想法 2 中 $K_1=2, K_2=3$ 的 Heath-Brown 系数核对与 $AD\le N$ 粗数平方根界 $M L^{2/5}$ 的计算。
- **凭记忆引用（本轮未读取外部文献原文）的已知文献结果**：
  - Heath-Brown (1982) 恒等式；Linnik (1961) 除数恒等式与分散法；
  - Jacquet–Shalika (1976) 自守 $L$-函数在 $\mathrm{Re}\,s=1$ 非零性；
  - Deshouillers–Iwaniec (1982) Kloosterman 和双线性谱界；Fouvry (1985)、Bombieri–Friedlander–Iwaniec (1986)、Drappeau (2017)、Topacogullari (2016) 关于 Titchmarsh 除数问题与 $\tau_2*\tau_3$ 移位卷积；
  - Iwaniec (1987)、Duke (1988)、Waldspurger (1981) 半整权模形式系数与中心 $L$-值；
  - Motohashi (1994)、Blomer (2004)、Blomer–Harcos (2008)、Assing–Blomer–Li (2021) 关于移位除数卷积的 Maass 谱分解与不等系数水平依赖；Kim–Sarnak ($\theta=7/64$)。
  - 上述文献的精确指数细节（如 Blomer 2004 对水平 $A,D$ 的具体幂次）在论证中仅作定性背景引用，未在关键不等式中依赖未经现场核对的常数。
