从**加性组合 / 数的几何**视角切入，先给出一个决定后续构造的结构性前置诊断（也是所有标记法失效的几何根源）：

在合并量 $\mathcal{B}_z := \sum_j B_{j,z} = \sum_{r \in \mathcal{R}_z} w(N-r)\mu(r)H(r)$（以及首块 $B_{0,z} = \frac{1}{2}\sum_{r \in \mathcal{R}_z} w(N-r)\mu(r)$）中，真素数 $r=p \in \mathcal{R}_z$ 本身贡献 $-\frac{1}{2}P_z \approx -\frac{1}{2}M$，而粗合数 $\mathcal{R}_z \setminus \mathbb{P}$ 贡献 $+\frac{1}{2}M$，二者相消才使 $|\mathcal{B}_z| \ll M$；在零配对影子（如双端着色、HA2）上，$r=p$ 贡献 $0$，粗合数贡献 $+M$。因此**任何隔离素数 $r=p$ 并对残余取绝对值的机制在逻辑上均无法低于 $M$**。同时，要跨过**第 0.5 关（保配对影子）**与**星形加权模型**，目标对象应当直接锁在一阶带符号合并量 $\mathcal{B}_z = \sum_j B_{j,z}$ 上（$|\mathcal{B}_z| \le (1-\varepsilon)M$ 即足以推出 $P > 0$，无需更强的分块绝对值和 $D_z = \sum_j |B_{j,z}|$）。

下面交付 **2 个彼此衔接、正交且经小规模数值初检的扎实想法**：想法 1 用**双粗数半群精确 Heath-Brown 提升 + $2\times 2$ 行列式格点对偶**打通超自对偶光滑区，将整个缺口无损压至纯振荡次自对偶核心；想法 2 在该核心上建立**双曲缩放-反射联合格点与 CRT/GRH 熵递减框架**。

---

## 想法 1：双粗数半群精确 Heath-Brown 提升与 $2\times 2$ 双曲行列式格点流形 $uv+(ae)c'=N$ 的一阶泊松–互反相消

### 1. 一句话
把左端真素数源 $w(m)$ 与右端粗补数 $\mu(b)$ **同时**在粗数半群 $\mathcal{N}_z = \{n : P^-(n) > z\}$ 上做零未标记余项的精确 Heath-Brown 乘性分解，利用 $z = \exp(0.35 L^{4/5})$ 独有的 $D_{\text{sieve}} = N^{o(1)}$ 筛权压缩，将一阶合并量 $\mathcal{B}_z$ 整体提升为双曲行列式格点流形 $\det\begin{pmatrix} u & -ae \\ c' & v \end{pmatrix} = N$ 上的带符号格点计数，并在超自对偶区 $ua \le N^{1+\theta_0}$ 上以一阶泊松–模互反律实现主项合并相消。

### 2. 入场表五项

- **打哪个缺口（及蕴含方向）**：
  直接攻一阶带符号合并量 $|\mathcal{B}_z| = \left|\sum_j B_{j,z}\right| \le M/2$（比 $D_z \le M/2$ 弱，但由 $P_z = O_z + C_z - \mathcal{B}_z$ 与 $O_z \sim M$、$|C_z| \ll M h^{3/2-\sqrt{2}}$ 仍直接蕴含 $P_z \ge (1/2 - o(1))M > 0$）。对超自对偶双曲区 $\Omega_{\mathrm{I}}: ua \le N^{1+\theta_0}$ 给出幂次节省 $O(N^{1-\delta})$ 并使各块解析主项带符号精确抵消，从而将整个粗补数缺口严格归约至次自对偶纯振荡核心 $\Omega_{\mathrm{II}}: ua > N^{1+\theta_0}$。
- **奇偶性信息从哪来（为何不被 HA2 保留）**：
  来自**双边粗数半群上的精确 Dirichlet 逆恒等式**（完全不隔离素数 $r=p$）：记 $Z_z(s) = \sum_{n \in \mathcal{N}_z} n^{-s}$、$F_z(s) = Z_z(s)^{-1} = \sum_{n \in \mathcal{N}_z}\mu(n)n^{-s}$、$M_{Y,z}(s) = \sum_{n \le Y, n \in \mathcal{N}_z}\mu(n)n^{-s}$。因 $m > z$ 的素数自动满足 $P^-(m)>z$，故在双粗数对 $(m,r) \in \mathcal{N}_z^2$ 上精确有
  $$-\frac{Z_z'(s)}{Z_z(s)} = \sum_{m \in \mathcal{N}_z} \frac{\Lambda(m)}{m^s}, \qquad F_z(s) Z_z(s) = 1.$$
  取 $K \ge 2$ 及 $Y = \lfloor N^{1/K}\rfloor + 1$，则对一切 $m \in (z, N/2) \cap \mathcal{N}_z$ 与 $r \in (N/2, N) \cap \mathcal{N}_z$ 逐点无余项成立：
  $$\Lambda(m)\mathbf{1}_{\mathcal{N}_z}(m) = \sum_{s=1}^{K} (-1)^{s-1}\binom{K}{s} (M_{Y,z}^s * Z_z^{s-1} * \log_z)(m),$$
  $$\mu(r)\mathbf{1}_{\mathcal{N}_z}(r) = \sum_{t=1}^{K} (-1)^{t-1}\binom{K}{t} (M_{Y,z}^t * Z_z^{t-1})(r)$$
  （特别当 $K=2$、$r \in (N/2, N)$ 时 $M_{Y_2,z}(r)=0$，右端退化为单一项 $\mu(r) = -\sum_{ac=r,\, a,c \in \mathcal{N}_z} c_{2,z}(a)$，其中 $c_{2,z}(a) := \sum_{a_1 a_2 = a,\, a_i \le Y_2} \mu(a_1)\mu(a_2)$）。
  **HA2 为何不保留**：HA2 权 $a_r = V(z)^{-1} R_z(N-r)(1 + \mu(r)R_z(r))$ 显式耦合了右端补数的 $\mu(r)R_z(r)$，它不是左变量 $m=N-r$ 的纯算术函数，根本不满足左端的粗数半群恒等式 $-\frac{Z_z'}{Z_z}$。
- **在六个试金石及第 0.5 关上各在哪一步失效**：
  1. **$U$ 模型**（权 $w_U = 2\mathbf{1}_U \log = (1+\chi)\Lambda$，其中 $\chi = 2\mathbf{1}_U - 1$ 延拓为完全积性函数）：在**步骤 2（双粗数恒等式展开）**失效。$w_U$ 的粗数展开必在光滑坐标 $v$ 上残留未知振荡因子 $\chi(v)$，使**步骤 4（沿仿射格点直线 $uv+(ae)c'=N$ 对 $(v,c')$ 做一维泊松求和提取光滑主项）**彻底崩溃。
  2. **Selberg 假素数 $1+\lambda$**：若左端用 $1+\lambda$（Dirichlet 级数 $\zeta(s)+\zeta(2s)/\zeta(s)$），在**步骤 2**失效——它无 $\mu*\log$ 结构，光滑坐标上残留 $\lambda(v)$ 振荡且多出 $s=1/2$ 处 $\zeta(2s)$ 极点；若右端用 $1+\lambda(r)$ 翻转奇偶性（$\mu \mapsto -\mu$ 构造零素数），则 $F_z Z_z = 1$ 的主项抵消号反转，**步骤 5（主项合并相消）**直接给出 $+M$ 而不是 $0$。
  3. **反射权 $1-\lambda(m)\lambda(N-m)$**：在**步骤 1–2（变量分离提升至双曲格点流形）**失效。耦合因子 $\lambda(m)\lambda(N-m)$ 无法拆成左端 $m=uv$ 与右端 $r=ac$ 的独立乘积展开。
  4. **双端着色影子**（$w_U$ 与 $\nu_c = \mu^2 - c(\mu^2-\mu)$）：在**步骤 2 与步骤 4**同时失效——左端光滑坐标带 $\chi(v)$、右端 $\nu_c$ 不满足粗数半群恒等式 $F_z Z_z = 1$（实测 $N=4.8\cdot 10^5$ 时 $B_{0,z}/M = +1.0074$，而真素数为 $-0.0192$）。
  5. **星形加权模型**：沿 $p+kq=N$ 按积性符号偏置的素数权破坏了左端 $\Lambda(m)$ 的全域 Heath-Brown 恒等式（**步骤 2 失效**）；更重要的是，本方案目标为一阶合并量 $|\mathcal{B}_z|$ 而非分块绝对值和 $D_z$，星形模型因保配对（配对数只改 $O(L^2)$）本就无法击穿 $|\mathcal{B}_z|$。
  6. **HA2**：在**步骤 1–2**失效——$a_r$ 内嵌 $\mu(r)R_z(r)$，无法写成左端 $\Lambda\mathbf{1}_{\mathcal{N}_z}$ 的半群展开（实测 $N=4.8\cdot 10^5$ 时 $B_{0,z}/M = +1.2342$）。
  7. **第 0.5 关（保配对影子检验）**：本方案全程在一阶带符号合并量 $\mathcal{B}_z = \sum_{s,t} (-1)^{s+t}\binom{K}{s}\binom{K}{t} \mathcal{S}_{s,t}$ 上操作，**不先对块 $j$ 取绝对值，也不对 $h$ 或 $\alpha$ 取平方/二阶范数**；所有 $(s,t)$ 块的超自对偶主项在保持符号的情况下合并相消，因此保配对影子无法通过抬高二阶范数或块间绝对值来击穿。
- **阳性对照**：
  当把右端 $\mu(r)$ 替换为普通光滑除数函数 $\tau_k(r)$ 或取只含单边长光滑变量 $V C \gg N^{1-\theta_0}$ 的双线性移位卷积和 $\sum_{uv+ac=N} \alpha_u \gamma_a \psi_1(v)\psi_2(c)$ 时，本框架的格点泊松–模互反步骤精确重现 **Estermann (1931) / Deshouillers–Iwaniec (1982) / Bettin–Chandee (2018)** 的双线性 Kloosterman 幂次节省主项公式（且在 $K=2$ 截断于 $\Omega_{\mathrm{I}}$ 时重现全区超自对偶解析主项）。
- **首个可检验目标（含数值对照值）**：
  在 $N \in [10^5, 10^7]$ 上检验双粗数 $K=2$ 展开（并扩展至 $K=3$ 及一般 $H(r)$）按双曲曲线 $ua \le N^{1+\theta}$ 切分后的 $\mathcal{B}_{z,\mathrm{I}}(\theta)$（超自对偶区）与 $\mathcal{B}_{z,\mathrm{II}}(\theta)$（次自对偶区）之比与 $L^1$ 质量随 $N$ 的增长率。
  - **已完成的初检基准值**（本工作区 `run.py` 实测，首块 $2B_{0,z}/M$，双粗数 $K=2$ 恒等式误差 $\le 3.4\times 10^{-14}$）：
    - $N = 1.2\times 10^5$（$z=12$）：真素数 $2B_{0,z}/M = -0.0893$；在 $\theta=0.05$（Bettin–Chandee 已知窗口内），区域 I 贡献 $-0.0898$，区域 II 净值仅 $+0.0005$（区域 II 的 $L^1$ 绝对质量为 $0.4521 M$）；
    - $N = 4.8\times 10^5$（$z=15$）：真素数 $2B_{0,z}/M = -0.0385$（对照：Dual-$U$ 为 $+2.0148$，HA2 为 $+2.4684$）；在 $\theta=0.05$ 时区域 I 贡献 $-0.0782$，区域 II 净值 $+0.0397$（$L^1$ 绝对质量 $0.7303 M$）；在 $\theta=0.20$ 时区域 II 的 $L^1$ 质量降至 $0.3245 M$。
  - **成功/失败信号**：
    - 成功信号：对 $K=3,4$ 构造优化平滑截断后，$\Omega_{\mathrm{I}}$ 的解析主项理论值与真值之差在 $N \le 10^7$ 上按 $N^{-\delta}$ 衰减，且通过调整 $K$ 使 $\Omega_{\mathrm{II}}$ 的带符号值和在 $L \to \infty$ 时仍保持 $o(M)$（无主项泄漏）；
    - 失败信号：若在更大 $N$（$L/\log z$ 增大）下，$\Omega_{\mathrm{I}}$ 在任意固定 $\theta_0 > 0$ 的边界处截断出 $\asymp M$ 的无法被 $\Omega_{\mathrm{II}}$ 独立抵消的边界主项，则说明双曲硬切分必须替换为按 $ua/N$ 的 Mellin 光滑配分。

### 3. 论证骨架（6 步）

1. **双粗数无损压紧 `[已知，初等]`**：
   因为 $m > z$ 的素数自动满足 $P^-(m)>z$，故 $w(m) = \Lambda(m)\mathbf{1}_{\mathcal{N}_z}(m) + O(\mathbf{1}_{m \le z}\log m + \mathbf{1}_{m=p^k,\, k\ge 2}\log p)$。将 $\mathcal{B}_z$ 限制到双粗数对 $(m, r) \in \mathcal{N}_z \times \mathcal{N}_z$ 上，总误差仅 $O((z + N^{1/2})L) = o(M)$；同时，由于 $\mathcal{N}_z$ 中非平方自由数密度 $\ll \sum_{p>z} p^{-2} \ll z^{-1} = \exp(-0.35 L^{4/5})$，权重中的 $\mu^2(d)$ 可无损替换为 $1$（误差 $O(N L z^{-1})$）。此步将传统 Heath-Brown 展开在左端合数上引入的 $L^3$ 级 $L^1$ 膨胀压降至粗数平均除数级 $\mathbb{E}_{\mathcal{N}_z}[\tau_k] \asymp (L/\log z)^{k-1} = L^{(k-1)/5}$。
2. **双粗数半群精确 Heath-Brown 提升 `[新，已核]`**：
   在粗数半群 $\mathcal{N}_z$ 上对左端 $\Lambda(m)\mathbf{1}_{\mathcal{N}_z}(m)$ 与右端长因子 $\mu(b)\mathbf{1}_{\mathcal{N}_z}(b)$ 同时套用截断在 $Y = \lfloor N^{1/K}\rfloor + 1$ 的 $K$ 阶 Heath-Brown 恒等式（利用 $F_z Z_z = 1$，零未标记余项，素数 $r=p$ 完整嵌入 $a=1$ 项），将合并量写成双曲格点流形上的多线性有号和：
   $$\mathcal{B}_z = \sum_{s,t=1}^{K} (-1)^{s+t} \binom{K}{s}\binom{K}{t} \sum_{\substack{uv + dac = N \\ u,v,d,a,c \in \mathcal{N}_z}} \alpha_s(u)\,\gamma_t(a)\, \Psi_s(v)\, \Phi_t(d, c; N) + O(N L z^{-1}),$$
   其中 $u = \prod_{i=1}^s u_i$、$a = \prod_{i=1}^t a_i$ 承载全部 $\mu$ 符号，$v = \prod_{j=1}^s v_j$（带 $\log v_1$）与 $(d, c)$（带 $f(\log d/\log(dac))$）均为无振荡符号的粗数光滑变量。
3. **粗数基本筛法的 $N^{o(1)}$ 压缩 `[已知，筛法基本引理；此处组合为新]`**：
   因为 $z = \exp(0.35 L^{4/5})$，对任意固定 $A > 0$，取基本引理（Fundamental Lemma，如 Friedlander–Iwaniec *Opera de Cribro*）筛法参数 $s_0 \asymp A \frac{\log L}{\log\log L}$，截断水平仅为
   $$D_{\text{sieve}} = z^{s_0} = \exp\!\left(O\!\left(L^{4/5}\frac{\log L}{\log\log L}\right)\right) = N^{o(1)},$$
   即可用长度 $\le D_{\text{sieve}}$ 的筛权 $\sum_{e \mid n,\, e \le D_{\text{sieve}}} \lambda_e^{\pm}$ 以相对误差 $O(L^{-A})$ 逼近光滑坐标 $v, d, c$ 上的粗数指示 $\mathbf{1}_{\mathcal{N}_z}$。从而每个 $(s,t)$ 块化为 $2\times 2$ 行列式格点簇
   $$\det \begin{pmatrix} u e_1 & -a e_2 \\ c' & v' \end{pmatrix} = (u e_1) v' + (a e_2) c' = N \qquad (e_1, e_2 \le N^{o(1)})$$
   上的光滑格点计数（吸收 $d$ 到光滑或短模坐标中）。
4. **双曲剖分与超自对偶区 $\Omega_{\mathrm{I}}$ 的格点泊松–模互反相消 `[已知，Deshouillers–Iwaniec 1982 / Bettin–Chandee 2018；在粗数压缩下需核验细节]`**：
   对 $(u, a)$ 按光滑双曲配分切分为 $\Omega_{\mathrm{I}}: ua \le N^{1+\theta_0}$ 与 $\Omega_{\mathrm{II}}: ua > N^{1+\theta_0}$。在 $\Omega_{\mathrm{I}}$ 中，固定 $(u e_1, a e_2)$ 后沿一维仿射格点直线 $(u e_1)v' + (a e_2)c' = N$ 对 $(v', c')$ 做泊松求和，对偶频率长 $H \sim \frac{ua e_1 e_2}{N} \le N^{\theta_0+o(1)}$；利用模互反律
   $$\frac{\overline{u e_1}}{a e_2} + \frac{\overline{a e_2}}{u e_1} \equiv \frac{1}{u a e_1 e_2} \pmod{1}$$
   及 Bettin–Chandee 的双线性 Kloosterman 和（或三线性谱理论）界，对任意系数 $\alpha_s(u), \gamma_t(a)$ 均可在 $\theta_0 = 1/20 - \varepsilon$ 范围内以幂次节省 $O(N^{1-\delta})$ 剥离出各块的精确解析主项（因 $e_1, e_2 = N^{o(1)}$ 不损失任何幂次指数！）。
5. **超自对偶主项的一阶合并抵消 `[新，需证]`**：
   在 $\Omega_{\mathrm{I}}$ 的光滑配分边界取与 $(s,t)$ 兼容的 Mellin 权，使所有 $(s,t)$ 块的解析主项按 $(-1)^{s+t}\binom{K}{s}\binom{K}{t}$ 合并后，因粗数半群上 $\sum_{n \in \mathcal{N}_z} \mu(n)/n \cdot (\cdots)$ 的 GRH/Buchstab 超对数衰减 $\exp(-c L^{1/5}\log L)$ 而精确抵消至 $o(M)$（此步需用 GRH 处理粗数截断因子的余项界，验证 $K$ 阶边界项无 $O(M)$ 净泄漏）。
6. **【最脆弱的一步】次自对偶纯振荡核心 $\Omega_{\mathrm{II}}: ua > N^{1+\theta_0}$ 的控制 `[猜测 / 开放缺口]`**：
   当 $ua > N^{1+\theta_0}$（即光滑乘积 $vc < N^{1-\theta_0}$）时，仿射格点直线上的对偶频率 $H \sim ua/N > N^{\theta_0}$ 超出已知双线性 Kloosterman 谱理论窗口。要使 $|\mathcal{B}_{z,\mathrm{II}}| \le M/3$，必须在 $\Omega_{\mathrm{II}}$ 的双曲纯振荡核（$K=2$ 时典型项为 $v(u_1 u_2) + c(a_1 a_2) = N$，$u_i, a_i \in \mathcal{N}_z \cap [1, N^{1/2}]$）中获得相对于其 $L^1$ 质量 $\mathcal{M}_{\mathrm{II}}(\theta_0) \asymp M \cdot L^{\gamma(\theta_0)}$（对 $K=2$ 有 $\gamma(\theta_0) \in (0, 7/5]$）的多项式对数节省 $L^{-\gamma(\theta_0)-\varepsilon}$，或将超自对偶指数 $\theta_0$ 一路推进至覆盖几乎全部 $(u,a)$ 支撑。

### 4. 离目标多远（用参数说）
- **目前已知**：Bettin–Chandee (2018) 对一般双线性系数的双线性 Kloosterman 超自对偶窗口为 $\theta_0 \approx \frac{1}{20}$（若利用 $u = u_1\cdots u_s$、$a = a_1\cdots a_t$ 的进一步多线性分解与谱大筛法，有望推进至 $\theta_0 \approx \frac{1}{6}$–$\frac{1}{4}$）。
- **目标所需**：
  - 若走纯推进 $\theta_0$ 路线：在 $K=2$ 下，由于 $v > z$（因 $v=1$ 时 $\log v = 0$），$u a$ 最大可达 $N^2/(2z)$，需将 $\theta_0$ 从 $1/20$ 推至 $1 - o(1)$（即跨越近乎整整一个 $N$ 的幂次，已知 Kloosterman 理论尚远不可及）；
  - 若固定 $\theta_0 \in (0, 1/4)$ 而转攻剩余核心 $\Omega_{\mathrm{II}}$：在双粗数压紧下，$\Omega_{\mathrm{II}}$ 的 $L^1$ 质量已从普通展开的 $M L^{17/5}$ 压降至 $M L^{\gamma(\theta_0)}$（$K=2$ 时至多 $M L^{7/5}$，实测小 $N$ 仅 $0.3 M$–$0.7 M$），但仍需对四元双曲方程 $v u_1 u_2 + c a_1 a_2 = N$ 获得 $L^{-\gamma(\theta_0)-\varepsilon}$ 级别的带符号相消——这引出想法 2。

---

## 想法 2：次自对偶核心 $v u_1 u_2 + c a_1 a_2 = N$ 上的“双曲缩放–反射格点与 CRT/GRH 熵递减”

### 1. 一句话
把想法 1 留下的次自对偶纯振荡核心 $v(u_1 u_2) + c(a_1 a_2) = N$（$v c < N^{1-\theta_0}$）反转为固定 $(v, c)$ 上以 $(v u_1, c a_1)$ 为动态斜率的仿射格点直线族，利用粗数对数单形上可用的 $\asymp \log L$ 层大素数尺度 $(z, N^{1/2}]$ 与 GRH 下的 CRT 乘性特征相消，将单点 $N$ 的反射锁相转化为“双曲缩放–反射联合图”上的仿射群非对易障碍（Tao 熵递减法的固定 $N$ 双线性粗数版本）。

### 2. 入场表五项

- **打哪个缺口（及蕴含方向）**：
  专门攻想法 1 步骤 6 留下的次自对偶纯振荡核心 $|\mathcal{B}_{z,\mathrm{II}}| \le M/3$（与想法 1 联立直接推出 $|\mathcal{B}_z| \le M/2 \implies P > 0$）；也可独立作用于粗补数 $r = p_1\cdots p_k \in \mathcal{R}_z$ 上 $k \ge 2$ 的长因子双线性项。
- **奇偶性信息从哪来（为何不被 HA2 保留）**：
  来自**两层联动对象**：
  1. 方程 $v(u_1 u_2) + c(a_1 a_2) = N$ 中四个因子 $(u_1, u_2, a_1, a_2) \in \mathcal{N}_z^4$ 同时携带真 Möbius 符号 $\mu(u_1)\mu(u_2)\mu(a_1)\mu(a_2)$，构成关于固定平移 $N$ 的**双线性缩放平均粗数二元 Chowla 和**：对固定 $(v, c)$ 令 $A = v u_1$、$B = c a_1$（通过排序 $u_1 \le u_2,\, a_1 \le a_2$，核心区 $vc \ll N^{1-\theta_0}$ 内有大块满足 $AB \ll N^{1-\eta}$），于是 $(u_2, a_2)$ 落在步长为 $(B, -A)$、长度 $T \asymp \frac{N}{AB}$ 的仿射格点直线 $(x_0 + t B, y_0 - t A)$ 上；
  2. 对模 $q$（取自粗数大素数层 $p \in (z, N^{1/2}]$ 的乘积及模 $u_1, a_1$ 的 CRT 结构），固定反射 $\tau_N(x) = N - x$ 与粗数内的乘性比率缩放 $M_{p_1/p_2}$（把 $(u_1, u_2)$ 变为 $(p_1 u_1', p_2 u_2')$）生成非交换的仿射作用 $(\tau_N \circ M_p \circ \tau_N)(x) = p x + (1-p)N$，结合 **GRH 给出的模 $q$ 粗数特征相消**（$\sum_{x \le X, x \in \mathcal{N}_z} \mu(x)\chi(x) \ll X \exp(-c L^{1/5}\log L)$）迫使四重符号在 $(A,B)$ 联合平均下无法与固定 $N$ 锁相。
  **HA2 为何不保留**：HA2 不存在左端双粗数分解 $m = v u_1 u_2$（因其权含 $\mu(N-m)R_z(N-m)$），根本无法把首块 $B_{0,z}$ 转化为 $(u_1, u_2, a_1, a_2)$ 的独立四重积性符号关联。
- **在六个试金石及第 0.5 关上各在哪一步失效**：
  1. **$U$ 模型**（权 $(1+\chi)\Lambda$）：在**步骤 1（提升至四重真 $\mu$ 核）**与**步骤 4（GRH 特征正交输入）**双重失效——左端多出非 Dirichlet 特征的完全积性着色 $\chi$，对任意模 $q$ 的 CRT 投影，$L(s, \chi\psi)$ 无 GRH 解析延拓与零点控制，且 $\chi$ 专门针对 $N$ 做了反相锁相。
  2. **Selberg 假素数 $1+\lambda$**：在**步骤 1**失效——$1+\lambda$ 破坏左端 $\Lambda = \mu * \log$ 到 $\mu(u_1)\mu(u_2)$ 的精确分解；若强行将 $\mu$ 替换为 $1+\lambda$ 的偶数奇偶性，则在**步骤 4**失去 $\sum_{x \in \mathcal{N}_z} \mu(x)\chi(x)$ 的主特征相消（变为正密度 $1/\log z$ 主项）。
  3. **反射权 $1-\lambda(m)\lambda(N-m)$**：在**步骤 1（乘性变量分离）**失效；即使形式上写成 $-\lambda(v u_1 u_2)\lambda(c a_1 a_2) = -\lambda(vc)\lambda(u_1)\lambda(u_2)\lambda(a_1)\lambda(a_2)$，其与右端 $\mu(r)$ 乘积消掉了 $\mu(a_1)\mu(a_2)$ 的振荡（$\lambda(a_i)\mu(a_i) = \mu^2(a_i) = 1$），使**步骤 3（右端粗数缩放反号/正交性）**直接崩塌为正权。
  4. **双端着色影子**：在**步骤 1 与步骤 4**同时失效（与 $U$ 模型相同，且右端 $\nu_c$ 破坏粗数 $\mu$ 的积性因子分解 $\mu(a_1 a_2) = \mu(a_1)\mu(a_2)$）。
  5. **星形加权模型**：沿 $p+kq=N$ 偏置破坏左端 $\Lambda$ 的全域恒等式（**步骤 1 失效**）；且本方案直接估计一阶合并量的次自对偶块 $\mathcal{B}_{z,\mathrm{II}}$，不估计分块绝对值和 $D_z$。
  6. **HA2**：在**步骤 1**失效（左端无法脱离 $\mu(r)$ 分解为 $v u_1 u_2$）。
  7. **第 0.5 关（保配对影子检验）**：本方案对 $\mathcal{B}_{z,\mathrm{II}}$ 的控制通过**外层 $(u_1, a_1)$ 的带符号双曲缩放平均**与**反证法（结构–随机二分）**完成，不将原和 $B_{j,z}$ 先取平方/绝对值作为充分条件。注意在步骤 3 若使用信息论熵递减（涉及联合分布的互信息 $I(\cdot;\cdot)$），那是作用在**反证假设“一阶合并量 $|\mathcal{B}_{z,\mathrm{II}}| \ge c M$”**的推导下游，而非用二阶能量作为充分上界；并且星形模型等保配对影子在步骤 1 已被真 $\Lambda$ 的双粗数展开拦截。
- **阳性对照**：
  1. 当把固定 $N$ 换成对平移 $h$ 的对数平均（或把斜率 $(A, B)$ 的平均替换为乘性平移 $p \in [P, 2P]$），本方案的步骤 2–4 精确重现 **Tao (2016)** 的对数平均二元 Chowla 猜想（$\frac{1}{\log X}\sum_{n \le X} \frac{\lambda(n)\lambda(n+h)}{n} = o(1)$）与 **Matomäki–Radziwiłł–Tao (2015, 2019)** 的平均二元相关性结果；
  2. 当用大素数 $p \in (z, z^{1+\varepsilon}]$ 做单边平均并放宽误差至 $o(T_z)$ 时，在 GRH 下可重现粗数上关于短平移平均的 Möbius 符号正交性。
- **首个可检验目标（含成功/失败信号与对照值）**：
  在 $N \in [10^5, 10^7]$ 上，对次自对偶核心 $\Omega_{\mathrm{II}}$（例如 $K=2$，$ua > N^{1.05}$），按粗数素因子对数坐标把 $(u_1, a_1)$ 划分为粗数二进环带 $p \in [P_k, 2P_k] \subset (z, N^{1/2}]$，实测：
  - 固定 $(v, c)$ 下，斜率平均二元粗数关联 $\mathcal{T}(v,c;N) = \sum_{v u_1 u_2 + c a_1 a_2 = N} \mu(u_1)\mu(u_2)\mu(a_1)\mu(a_2)$ 相对于其 $L^1$ 质量的归一化相消比 $\rho_{\mathrm{II}}(N) := |\mathcal{B}_{z,\mathrm{II}}| / \mathcal{M}_{\mathrm{II}}$；
  - 以及双变量 $(u_2, a_2)$ 沿不同粗素数层 $P_k$ 时的局部 CRT 互信息 / 联合相关矩阵的谱衰减率。
  - **参考对照值**：由 `run.py` 在 $N=1.2\cdot 10^5$ 与 $4.8\cdot 10^5$（$\theta = 0.05$）测得 $\rho_{\mathrm{II}} \approx 0.0011$ 与 $0.0544$（远小于 $1$），而按粗数随机化符号对 $(u_1, a_1)$ 独立抽签时，预期相消比 $\sim \mathcal{M}_{\mathrm{II}}^{-1/2} \ll L^{-5}$；若人为引入与 $N$ 锁相的双端着色 $\chi$，相关矩阵将在 $N$ 的反射纤维上出现 $O(1)$ 特征值。
  - **成功/失败信号**：
    - 成功信号：随着 $N$ 增大，相邻粗素数层 $P_k, P_{k+1} \in (z, N^{1/2}]$ 之间的交叉相关矩阵呈现随层数 $k$ 指数衰减（而非仅 $1/k$ 衰减），验证 GRH 可把每层粗数缩放的误差从 $O(1/\log P_k)$ 压到多项式对数级；
    - 失败信号：若交叉相关衰减慢于 $(\log L)^{-1}$，则说明 $\frac{1}{5}\log L$ 层可用粗素数带不足以支撑 $L^{-\gamma}$ 级相消。

### 3. 论证骨架（6 步）

1. **次自对偶核心的几何反转 `[已知，初等代数重排]`**：
   在想法 1 留下的次自对偶核心 $\Omega_{\mathrm{II}}$（$K=2$ 时为 $v u_1 u_2 + c a_1 a_2 = N$，满足 $v c < N^{1-\theta_0}$、$u_i, a_i \in \mathcal{N}_z \cap (z, N^{1/2}]$）中，利用对称性固定排序 $u_1 \le u_2$ 与 $a_1 \le a_2$，将短光滑变量 $(v, c)$ 留在最外层，把 $(A, B) := (v u_1, c a_1)$ 视为仿射格点直线 $A x + B y = N$ 的斜率向量。当 $A B \le N^{1-\eta}$ 时，直线在粗数盒内有 $T \asymp \frac{N}{AB} \ge N^{\eta}$ 个格点 $(x, y) = (u_2, a_2)$（剩余 $AB > N^{1-\eta}$ 的极端均衡角点 $u_1 \approx u_2 \approx (N/v)^{1/2}, a_1 \approx a_2 \approx (N/c)^{1/2}$ 仅当 $vc$ 极小且因子极窄时出现，其测度随 $\eta$ 收缩）。
2. **粗数对数单形的 $\asymp \log L$ 层大素数尺度剖分 `[新，初等]`**：
   虽然粗补数没有 $\le z$ 的素因子，但在 $(z, N^{1/2}]$ 区间内，由于 $\frac{\log(N^{1/2})}{\log z} = \frac{L^{1/5}}{0.7}$，仍存在 $J \asymp \log\!\left(\frac{L}{\log z}\right) \approx \frac{1}{5}\log L$ 个几何分离的大素数尺度带 $\mathcal{P}_k = \mathbb{P} \cap (z^{2^k}, z^{2^{k+1}}]$（$0 \le k < J$）。对 $u_1, a_1$ 按其所含 $\mathcal{P}_k$ 素因子分层，将每条仿射直线 $A x + B y = N$ 嵌入“粗数乘性比率图”：用 $p \in \mathcal{P}_k$ 与 $q \in \mathcal{P}_k$ 替换 $u_1$ 或 $a_1$ 中的素因子，形成保持 $(v,c,N)$ 不变的格点斜率扰动。
3. **固定 $N$ 下的双曲缩放–反射联合分布与反证设定 `[新，需证]`**：
   反设 $|\mathcal{B}_{z,\mathrm{II}}| \ge c M$。将仿射格点方程 $v u_1 u_2 + c a_1 a_2 = N$ 模 $p_1 p_2$（$p_1 \in \mathcal{P}_{k_1}, p_2 \in \mathcal{P}_{k_2}$）投影到 CRT 环 $\mathbb{Z}/(p_1 p_2)\mathbb{Z}$，注意到因 $p_1, p_2 > z$ 且通常 $p_i \nmid N$，反射 $\tau_N(x) = N-x$ 与乘性缩放 $u_1 \mapsto p u_1'$ 满足非对易关系 $(\tau_N \circ M_p \circ \tau_N)(x) = p x + (1-p)N \pmod{p_1 p_2}$。仿照 Tao (2016) 的熵递减论证（但把对 $n$ 的对数平均替换为外层 $(u_1, a_1)$ 在粗数单形上的双曲缩放平均），由反证假设推导出：必然存在某尺度层 $k$，使得 $(u_2, a_2)$ 沿直线 $A x + B y = N$ 的 Möbius 符号必须与模 $p \in \mathcal{P}_k$ 的仿射反射结构呈现超阈值互信息（锁相）。
4. **GRH 驱动的 CRT 乘性特征正交输入 `[已知（GRH 粗数单边界），耦合进双线性熵递减为新]`**：
   对任意模 $q$（由 $\mathcal{P}_k$ 素数构成）和非主 Dirichlet 特征 $\chi \bmod q$，在 GRH 下，粗数截断的 Perron 围道移至 $\sigma = 1 - \frac{c_0 \log L}{L^{4/5}}$ 可得一致超对数相消：
   $$\sum_{\substack{x \le X,\, x \in \mathcal{N}_z}} \mu(x)\chi(x) \ll X \exp\!\left(-c_1 L^{1/5}\log L\right) \qquad \left(q \le \exp(c_2 L^{1/5}\log L)\right).$$
   在更长的模 $q \in \mathcal{P}_k$（$q > z = \exp(0.35 L^{4/5})$）上，通过把特征对 $(\chi_1, \chi_2)$ 经 Jacobi 和 $\mathcal{J}_q(\chi_1, \chi_2; N)$（$|\mathcal{J}_q| = \sqrt{q}$）与外层 $(u_1, a_1)$ 耦合，限制单边乘性特征在粗数 Bohr 集上的集中度。
5. **【最脆弱的一步】从 $(\log L)^{-c}$ 熵递减跨向 $L^{-\gamma(\theta_0)-\varepsilon}$ 定量相消 `[猜测 / 开放缺口]`**：
   标准信息论熵递减（Tao 2016；Matomäki–Radziwiłł–Tao 2019）通过逐层消耗香农熵（总熵 $O(\log\log)$ 或按每层 $O(1)$ 消耗）只能给出与可用独立素数尺度层数 $J$ 的倒数幂成正比的节省 $O(J^{-c})$。在粗补数上，$J \approx \frac{1}{5}\log L$，因此纯熵递减**最多**给出 $(\log L)^{-c}$ 级节省，**远远小于**打穿 $\Omega_{\mathrm{II}}$ 所需的 $L^{-\gamma(\theta_0)-\varepsilon}$（甚至小于相对 $T_z$ 所需的 $L^{-1/2+\delta}$）。要跨越此关，必须用 **GRH 下的定量谱隙 / 非阿贝尔仿射展开（Bourgain–Gamburd 型）**取代信息论的鸽巢原理，把每一层大素数尺度的衰减从“加性消耗熵 $O(1)$”升级为“乘性收缩因子 $1 - c_0$”（从而 $J \asymp \log L$ 层叠乘给出 $(1-c_0)^{\frac{1}{5}\log L} = L^{-c'}$ 的多项式对数节省！）。
6. **边界角点 $AB > N^{1-\eta}$ 的吸收 `[新，需证]`**：
   对 $u_1 \approx u_2 \approx (N/v)^{1/2}$ 且 $a_1 \approx a_2 \approx (N/c)^{1/2}$ 的极端均衡角点（其中直线长度 $T = N/(AB)$ 退化为 $O(1)$），需配合想法 1 提升 $K$（如 $K=3,4$）使每个振荡因子进一步受限在 $N^{1/K}$ 以下，从而把均衡角点的维数体积压到 $o(M)$（此步与步骤 5 的 $L^{-c'}$ 指数耦合，需确保提升 $K$ 带来的 $\mathbb{E}_{\mathcal{N}_z}[\tau_k] \asymp L^{(k-1)/5}$ 增长不抵消收缩指数 $c'$）。

### 4. 离目标多远（用参数说）
- **可用尺度层数**：粗数阈值 $z = \exp(0.35 L^{4/5})$ 留下的大素数对数跨度为 $\frac{L}{2\log z} \asymp L^{1/5}$，几何独立的素数尺度层数仅 $J \asymp \log(L/\log z) \approx \frac{1}{5}\log L$ 层。
- **已知方法节省 vs 目标所需**：
  - 已知纯熵递减法（Tao 2016，且尚需对平移做对数平均）：在 $J$ 层上仅产出 $\ll J^{-c} \asymp (\log L)^{-c}$ 的节省；
  - 本问题所需：需要把每层从“加性熵消耗”变为“乘性收缩 $(1 - \kappa)$”，且要求收缩常数满足 $\frac{1}{5}\log\frac{1}{1-\kappa} > \gamma(\theta_0)$（在 $K=2$ 最佳情形下 $\gamma(\theta_0) \in (0, 7/5]$，故单层乘性收缩若能达到常数量级甚至 $\kappa \asymp 1$，则 $J \approx \frac{1}{5}\log L$ 层恰好处于产出 $L^{-c'}$ 的**临界尺度**上！）；
  - 另一重尚未解决的参数障碍：步骤 4 中 GRH 粗数单边相消在单特征上受限于截断 Euler 乘积 $\prod_{p \le z}(1-\chi(p)p^{-s})^{-1}$，其一致范围是 $q \le \exp(c L^{1/5}\log L)$，而大素数尺度层 $p \in \mathcal{P}_k$ 满足 $p > z = \exp(0.35 L^{4/5}) \gg \exp(c L^{1/5}\log L)$，因此直接把单个 $p \in \mathcal{P}_k$ 塞进 GRH 单特征界会超界，必须对 $p \in \mathcal{P}_k$ 使用**平均大筛法 + GRH 零点密度/双线性特征和**来弥补 $L^{1/5}\log L$ 到 $L^{4/5}$ 的指数鸿沟。

---

## 覆盖说明

1. **已核验的内容（经本任务内严格推导或本地沙箱 Python 精确数值计算核验）**：
   - 双粗数无损压紧（误差 $O((z+N^{1/2})L)$）与非平方自由误差 $O(N L z^{-1})$；
   - 粗数半群 $\mathcal{N}_z$ 上 $F_z Z_z = 1$、$-\frac{Z_z'}{Z_z} = \Lambda\mathbf{1}_{\mathcal{N}_z}$ 及 $K=2$ 精确 Heath-Brown 恒等式（已在 `run.py` 中对 $N \in \{6\cdot 10^4, 1.2\cdot 10^5, 2.4\cdot 10^5, 4.8\cdot 10^5\}$ 逐点核验，左端最大误差 $\le 3.4\times 10^{-14}$，右端最大误差 $0.0$）；
   - 双粗数 $K=2$ 沿双曲阈值 $ua \le N^{1+\theta}$ 的 4-way/双曲切分数值表现及真素数、双端着色 $U$ 影子、Selberg $1+\lambda$、反射权、HA2 在首块 $B_{0,z}/M$ 上的实测对照组值；
   - 粗数截断 Euler 乘积在 $\sigma = 1 - \frac{c\log L}{L^{4/5}}$ 上的 GRH 围道界与基本筛法截断水平 $D_{\text{sieve}} = z^{O(\log L/\log\log L)} = N^{o(1)}$ 的渐近阶估算。
2. **凭记忆引用的外部文献（未在本次会话外部检索核对页码与常数细节）**：
   - **Estermann (1931)**：移位除数和与 Kloosterman 互反律的经典起源；
   - **Deshouillers–Iwaniec (1982)**（*Kloosterman sums and Fourier coefficients of cusp forms*, Invent. Math.）：双线性 Kloosterman 和的谱理论界；
   - **Bettin–Chandee (2018)**（*Trilinear forms with Kloosterman fractions*, Adv. Math.）：超越自对偶线 $UA = N$ 的双线性/三线性 Kloosterman 分数和界（文中引用的 $\theta_0 \approx 1/20$ 为凭记忆的量级估计，具体最优指数依赖于变量比例条件）；
   - **Heath-Brown (1982)**：$\Lambda$ 与 $\mu$ 的经典 $K$ 阶组合恒等式；
   - **Friedlander–Iwaniec**（*Opera de Cribro*）：筛法基本引理误差 $e^{-s\log s}$；
   - **Tao (2016)**（*The logarithmically averaged Chowla and Elliott conjectures for two-point correlations*, Forum Math. Pi）与 **Matomäki–Radziwiłł–Tao (2015, 2019)**：熵递减法与二元乘性相关性；
   - **Bourgain–Gamburd (2008)**：仿射/线性群作用下的谱隙与乘性–加性展开直觉。
3. **范围遵守**：完全未提出任何“改进小素数标记带指数 $\alpha, \beta$”类方案；所有方案均基于粗补数自身结构与 GRH（不使用强于 GRH 的零点统计）。
