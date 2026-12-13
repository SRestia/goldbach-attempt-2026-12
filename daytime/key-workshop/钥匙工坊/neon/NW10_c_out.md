本文提出**两把结构迥异、已在本机完成初步数值检验的钥匙**：第一把基于**带符号 Buchstab 流的 Wronskian 守恒律**（动力学/延迟微分视角），第二把基于**跨过 $\theta=1/2$ 奇偶相变点的超临界 Selberg–Graham 鸽笼不等式与补约数对偶**（凸序/极值转移视角）。两把钥匙均保留固定偶数 $n$ 的逐点结构，不滑向对 $n$ 平均，也不对小弧取模方。

---

## 钥匙一：带符号 Buchstab 流的 Wronskian 守恒律（$z \in [1, n^{1/3}]$ 截断）

**一句话钥匙**：以 RH 将双筛 Liouville 和 $\Phi_n(z)=\sum_{m<n,\, P^-(m)>z,\, P^-(n-m)>z}\lambda(m)$ 在 $z=1$ 处锚定于 $O(n^{1/2+\varepsilon})$，利用带符号与无符号 Buchstab 函数的精确 Wronskian 守恒律，把强哥德巴赫猜想归约为只含素数 $p \le n^{1/3}$ 的单边正性不等式（理论盈余 $+52\%$）。

### 1. 到本体的完整链条

约定 $P^-(1)=+\infty$，$\lambda(1)=+1$，令 $z_3=\lfloor n^{1/3}\rfloor$，$z_2=\lfloor n^{1/2}\rfloor$，定义
$$\Phi_n(z):=\sum_{\substack{1\le m<n \\ P^-(m)>z,\; P^-(n-m)>z}}\lambda(m).$$

1. **终点分解 `[已知，初等恒等式]`**：若 $1<m<n$ 且 $P^-(m)>z_3$，则 $\Omega(m)\in\{1,2\}$。记 $N_{i,j}(n;z_3)$ 为满足 $P^-(m),P^-(n-m)>z_3$ 且 $(\Omega(m),\Omega(n-m))=(i,j)$ 的 $m$ 个数。因对称性 $N_{1,2}=N_{2,1}$，$(1,2)$ 与 $(2,1)$ 项精确抵消，故
   $$-\Phi_n(z_3)=N_{1,1}(n;z_3)-N_{2,2}(n;z_3)-\varepsilon_1(n),\qquad |\varepsilon_1(n)|\le 2$$
   （$\varepsilon_1(n)$ 仅来自 $m\in\{1,n-1\}$）。由于 $N_{2,2}\ge 0$，立刻得到单边蕴含：
   $$-\Phi_n(z_3) > 2 \;\Longrightarrow\; N_{1,1}(n;z_3) \ge 1 \;\Longrightarrow\; G(n)\ge 1.$$
2. **精确流展开 `[新，初等严格证明]`**：当 $z$ 逐素数递增经过 $p\le z_3$ 时，被筛除的是 $\min(P^-(m),P^-(n-m))=p$ 的项。利用 $\lambda(pk)=-\lambda(k)$ 及 $m\leftrightarrow n-m$ 对称性，精确求和得：
   $$-\Phi_n(z_3)=-\Phi_n(1)+\sum_{\substack{p\le z_3\\ p\nmid n}} D_n(p)-\sum_{\substack{p\le z_3\\ p\mid n}}\Phi_{n/p}(p^-),$$
   其中
   $$D_n(p):=\sum_{\substack{1\le k<n/p \\ P^-(k)\ge p,\; P^-(n-pk)>p}}\big(\lambda(n-pk)-\lambda(k)\big),\qquad \Phi_{n/p}(p^-):=\sum_{\substack{1\le k<n/p \\ P^-(k)\ge p,\; P^-(n/p-k)\ge p}}\lambda(k).$$
3. **起点锚定与整除边界 `[已知，GRH 标准推论]`**：在 RH 下，$|\Phi_n(1)|=\big|\sum_{m<n}\lambda(m)\big|\ll n^{1/2+\varepsilon}$（由 $\sum \lambda(m)m^{-s}=\zeta(2s)/\zeta(s)$ 与 Perron 公式 `[凭记忆，未核]`，标准推论）。对 $p\mid n$ 项：当 $p\le \frac{1}{10}\log n$ 时，条件 $P^-(k),P^-(n/p-k)\ge p$ 化为模 $Q=\prod_{r<p}r\le n^{1/5}$ 的同余类，在 GRH 下贡献 $\ll Q\cdot (n/p)^{1/2+\varepsilon}\ll n^{0.7+\varepsilon}$；对 $p>(\log n)^2$ 且 $p\mid n$（至多 $O(\log n/\log\log n)$ 个），由 Selberg 上界筛 $|\Phi_{n/p}(p^-)|\ll \frac{n}{p(\log p)^2}$，总和 $o(n/(\log n)^2)$；对中等 $p\mid n$（$p\in[\frac{1}{10}\log n,(\log n)^2]$），实测与启发式均显示 $\Phi_{n/p}(p^-)$ 极小或为负（反而帮助 $-\Phi_n(z_3)$），但严格排除极端高合成 $n$ 需对中等 $p\mid n$ 给出显式界（归入下步）。
4. **Wronskian 守恒律（启发式预测主项） `[新，已严格推导出连续模型]`**：定义带符号 Buchstab 函数 $\omega_\lambda(u)$ 满足 $u\omega_\lambda(u)=-1$（$1\le u\le 2$）与 $(u\omega_\lambda(u))'=-\omega_\lambda(u-1)$（$u>2$），与经典无符号 Buchstab 函数 $(u\omega(u))'=\omega(u-1)$ 配对。直接求导得精确 Wronskian 恒等式：
   $$\frac{d}{du}\Big(u^2\omega(u)\omega_\lambda(u)\Big)=u\Big(\omega(u-1)\omega_\lambda(u)-\omega_\lambda(u-1)\omega(u)\Big).$$
   因 $\omega_\lambda(u)$ 超指数衰减至 $0$，积分得：
   $$\int_3^\infty u\Big(\omega(u-1)\omega_\lambda(u)-\omega_\lambda(u-1)\omega(u)\Big)\,du = 0 - 9\omega(3)\omega_\lambda(3) = 1-(\ln 2)^2 \approx 0.519547.$$
   因此 $\sum_{p\le z_3,\, p\nmid n} D_n(p)$ 的主项预期为 $(1-(\ln 2)^2)\mathfrak{S}(n)\frac{n}{(\log n)^2}$，且 $99.7\%$ 以上集中在窗口 $p\in[n^{1/6},n^{1/3}]$（因 $6^2\omega(6)|\omega_\lambda(6)|\approx 0.0012$）。
5. **关键桥梁（最脆弱的一环） `[猜测 / 新，需证]`**：记命题 $X_1$ 为：存在绝对常数 $c_0>0$ 与显式阈值 $n_0$，使对所有偶数 $n\ge n_0$，
   $$\sum_{\substack{p\le n^{1/3}\\ p\nmid n}} D_n(p) - \sum_{\substack{\frac{1}{10}\log n < p \le n^{1/3}\\ p\mid n}}\Phi_{n/p}(p^-) \ge c_0\,\mathfrak{S}(n)\frac{n}{(\log n)^2}.$$
   **蕴含方向**：$X_1 + \text{GRH} \Longrightarrow -\Phi_n(z_3) > 2 \Longrightarrow G(n)\ge 1$（比本体强，因实为证 $N_{1,1}(n;z_3)>N_{2,2}(n;z_3)$；配合 $n\le 4\cdot 10^{18}$ 有限段，只要把 $X_1$ 与 RH 的显式误差常数做到 $n_0\le 4\cdot 10^{18}$ 即闭环）。

**与已知路线的区别**：经典 Buchstab/Chen 筛追踪无符号 $\omega(u)\to e^{-\gamma}>0$，无法在 $z=1$ 锚定为零，也无法脱离奇偶障碍；本路线用带符号流 $\Phi_n(z)$ 把素数尺度从 $n$ 压至 $n^{1/3}$，并把 $D_n(p)$ 拆成 $-\sum\lambda(k)$ 与 $+\sum\lambda(n-pk)$ 两项——由 $\omega_\lambda$ 的超指数衰减，非移位项 $-\sum\lambda(k)$ 比移位项大 $3$–$10$ 倍。但**最脆弱的一环**在于证明 $X_1$：仍需在 $p\in[n^{1/6},n^{1/3}]$ 上证明 $\lambda(k)$（及 $\lambda(n-pk)$）与粗糙数条件 $P^-(n-pk)>p$ 在对 $p$ 平均后的双线性解耦（弱于逐点二元 Chowla，因只需对 $p$ 平均后的单边正下界且有 $52\%$ 盈余，但超越现有 BFI 分布水平）。

### 2. 奇偶性信息从哪来

来自三个具体数学对象的联合刚性：
1. **Liouville 函数的完全积性翻转** $\lambda(pk)=-\lambda(k)$（产生延迟微分方程 $(u\omega_\lambda)'=-\omega_\lambda(u-1)$ 的负号与 Wronskian 正积分 $1-(\ln 2)^2$）；
2. **RH 边界锚定** $\Phi_n(1)=\sum_{m<n}\lambda(m)=O(n^{1/2+\varepsilon})$（等价于 $\zeta(s)$ 在 $\operatorname{Re}s>1/2$ 无零点，排除单变量 $1+\lambda$）；
3. **$\Omega(m)$ 在 $z_3=n^{1/3}$ 处的截断** $\Omega(m)\le 2$ 与对称抵消 $N_{1,2}=N_{2,1}$。

### 3. 在 $U$ 模型与 $1+\lambda$ 上的精确失效步骤

- **在 $U$ 模型（记 $W_U(m)=2\mathbf{1}_U(m)+\mathbf{1}_{\text{comp}}(m)=1+\delta_U(m)$）上**：
  1. 若 $U$ 为每对哥德巴赫素数选一个的 $U_1$ 型（满足 $\delta_U(p)=-\delta_U(n-p)$），**第 3 步的 RH 起点锚定不等式 $|\Phi_n(1)|\ll n^{1/2+\varepsilon}$ 直接失效**！因为
     $$\Phi_n^{(U_1)}(1)=\sum_{m<n}\lambda(m)(1+\delta_U(m))(1+\delta_U(n-m))=\Phi_n(1)-\sum_{p+q=n}\delta_U(p)\delta_U(q)+O(n^{1/4})\approx +N_{1,1}(n)\gg n^{1/2+\varepsilon}.$$
     结果终点变成 $-\Phi_n^{(U_1)}(z_3)=-N_{2,2}<0$（反号）。
  2. 若 $U$ 改为抛弃全部哥德巴赫素数并在合数补点补偿的 $U_0$ 型，则在流展开第 2/5 步中 $D_n^{(U_0)}(p)$ 失去与真素数的一致性，使第 5 步不等式 $X_1$ 失效。
- **在 Selberg 假素数 $1+\lambda$ 上**：将 $W$ 换为 $W(m)(1+\lambda(m))$ 后，支持集仅含 $\Omega(m)$ 偶数项，$\lambda(m)\equiv +1$，**第 3 步起点锚定失效**（$\Phi_n^{(1+\lambda)}(1)\sim n$ 而非 $O(n^{1/2+\varepsilon})$），且终点 $-\Phi_n^{(1+\lambda)}(z_3)=-4N_{2,2}<0$，**第 5 步正性不等式 $X_1$ 亦反号失效**。

### 4. 阳性对照

- **单变量退化（重现素数定理并区分 $1+\lambda$）**：去掉 $n-m$ 条件，令 $\Psi_\lambda(x,z)=\sum_{m\le x,\,P^-(m)>z}\lambda(m)$。同法从 $z=1$（RH 给 $O(x^{1/2+\varepsilon})$）流至 $z=x^{1/2}$（$-\Psi_\lambda(x,x^{1/2})=\pi(x)+O(\sqrt{x})$），得恒等式 $\pi(x)=-\Psi_\lambda(x,1)+\sum_{p\le\sqrt{x}}\Psi_\lambda(x/p,p)$，对应 $\int_2^\infty (u\omega_\lambda(u))'\,du=0-(-1)=+1$，在 RH 下可严格重现 $\pi(x)\sim x/\log x$，同时在 $1+\lambda$ 上因 $\Psi_\lambda^{(1+\lambda)}(x,1)\sim x$ 立即失效。
- **三元哥德巴赫**：对三变量 $m_1+m_2+m_3=N$ 施加相同带符号流，因三变量圆法在 GRH 下可解耦 $D_N(p)$，与已知定理完全兼容。

### 5. 首个可检验目标（已在本机完成）

**检验内容**：在 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_c7351fd2110140c484eb588629ba44f5/run.py) 中，（A）数值积分检验 Wronskian 恒等式；（B）对 $n\in\{20000,50000,100000,100006,120000,200000\}$ 精确计算 $-\Phi_n(z_3)$、$D(z_3)=\sum_{p\le z_3,p\nmid n}D_n(p)$、$E_{\text{div}}=\sum_{p\le z_3,p\mid n}\Phi_{n/p}(p^-)$ 及逐素数剖面 $D_n(p)$，并与 $U_1$（确定性交替选点，区间误差 $O(1)$）、$1+\lambda$、反射权 $1-\lambda(m)\lambda(n-m)$ 对照。

- **成功信号**：恒等式 $-\Phi_n(z_3)=-\Phi_n(1)+D(z_3)-E_{\text{div}}$ 逐整数精确成立；$-\Phi_n(z_3)/N_{1,1}\to 1-(\ln 2)^2\approx 0.520$ 且 $D_n(p)$ 在 $u\in[3,6]$ 稳定为正，同时非移位项 $-\sum\lambda(k)$ 占主导；三类假模型均显着失败（$U_1$ 的 $\Phi(1)\approx +N_{1,1}$ 且 $-\Phi(z_3)<0$；$1+\lambda$ 严格 $<0$；反射权恒 $=0$）。
- **失败信号**：若 $D_n(p)$ 在 $u\in[3,6]$ 出现剧烈负振荡、$E_{\text{div}}$ 压倒 $D(z_3)$，或 $U_1$ 未破坏起点锚定，则方案失败。
- **本机实测结果**：
  1. Wronskian 积分 $\int_3^{10} u(\omega(u-1)\omega_\lambda(u)-\omega_\lambda(u-1)\omega(u))\,du = 0.519547$，与理论 $1-(\ln 2)^2=0.519547$ 六位全同；$u=6$ 时尾部 $|u^2\omega\omega_\lambda|=0.001195$。
  2. 全部 6 个 $n$ 恒等式均 `exact=True`。例如 $n=200000$（$z_3=58$）：$N_{1,1}=2834$，$N_{2,2}=742$，$-\Phi(z_3)=2092$（比值 $0.7382$，随 $n$ 增大从 $0.8035$ 稳步趋向 $0.520$），$\Phi(1)=-293$，$D(z_3)=+1282$，$E_{\text{div}}=-517$。
  3. 对照结果（$n=200000$）：$U_1$ 得 $\Phi^{(U_1)}(1)=+2705$（违背 RH 达 $9.2\times$）、$-\Phi^{(U_1)}(z_3)=-742<0$；$1+\lambda$ 得 $-\Phi^{(1+\lambda)}(z_3)=-2968<0$；反射权精确得 $0$。
  4. 逐素数剖面（$n=200000$）：$p\in[7,53]$ 每一个素数均有 $D_n(p)>0$（从 $+30$ 至 $+172$），且 $-\sum\lambda(k)\in[+131,+215]$ 压倒性大于 $+\sum\lambda(n-pk)\in[-152,-23]$。

**自检（钥匙一）**：
- $U$ 模型：$U_1$ 在第 3 步破坏 $\Phi_n(1)=O(n^{1/2+\varepsilon})$，且 $-\Phi_n^{(U_1)}(z_3)=-N_{2,2}<0$；$U_0$ 破坏第 5 步 $D_n(p)$ 正性。
- $1+\lambda$：起点 $\Phi_n^{(1+\lambda)}(1)\sim n$ 破坏第 3 步，且终点 $-\Phi_n^{(1+\lambda)}(z_3)=-4N_{2,2}<0$。
- 反射权 $1-\lambda(m)\lambda(n-m)$：使 $\Phi_n^{(\text{refl})}(z)\equiv 0$ 与 $D_n^{(\text{refl})}(p)\equiv 0$ 恒为零，直接击中第 5 步。
- 死路核查：未对 $n$ 平均；未用圆法取 $|S|^2$；未使用任何已知假界或零点统计假设；未偷含结论（已显式标出最脆弱环 $X_1$）。
- 首个检验：已在本机完成并全部符合预期（下一步可在 $n\sim 10^7$ 测高合成数 $n$ 的 $E_{\text{div}}$ 行为）。

---

## 钥匙二：超临界 Selberg–Graham 鸽笼不等式与补约数对偶（$\theta=\tfrac{1}{2}+\delta$）

**一句话钥匙**：不构造下界筛，而是将上界 Selberg–Graham 优函数 $\nu_\theta(m)\ge\mathbf{1}_{\mathbb{P}}(m)$ 推过精确奇偶相变阈值 $\theta=\frac{1}{2}$，用逐点鸽笼不等式 $G(n)\ge 2I_1(\theta;n)-I_2(\theta;n)$（理论捕获率 $\frac{2\theta-1}{\theta^2}>0$）把哥德巴赫猜想归约为将两个不含双素数乘积的移位和 $I_1,I_2$ 从 $\theta<\frac{1}{2}$ 外推至任意 $\theta=\frac{1}{2}+\delta$，并用补约数对偶把超界约数 $d>n^\theta$ 翻转为短约数 $e<n^{1-\theta}<n^{1/2}$。

### 1. 到本体的完整链条

固定 $\theta\in(\frac{1}{2},1)$，令 $R=\lfloor n^\theta\rfloor$，定义 Graham–Selberg 权
$$\Lambda_R(m):=\sum_{\substack{d\mid m\\ d\le R}}\mu(d)\log\!\left(\frac{R}{d}\right),\qquad \nu_\theta(m):=\left(\frac{\Lambda_R(m)}{\log R}\right)^2\ge 0.$$

1. **逐点鸽笼下界 `[已知，初等严格证明]`**：对任意 $m\in(R,n-R)$，若 $m$ 为素数，则其不超过 $R$ 的唯一约数为 $d=1$，故 $\nu_\theta(m)=1=\mathbf{1}_{\mathbb{P}}(m)$；若 $m$ 为合数，$\nu_\theta(m)\ge 0=\mathbf{1}_{\mathbb{P}}(m)$。因此对所有 $m\in(R,n-R)$ 逐点成立 $0\le\mathbf{1}_{\mathbb{P}}(m)\le\nu_\theta(m)$ 与 $0\le\mathbf{1}_{\mathbb{P}}(n-m)\le\nu_\theta(n-m)$，从而
   $$\big(\nu_\theta(m)-\mathbf{1}_{\mathbb{P}}(m)\big)\big(\nu_\theta(n-m)-\mathbf{1}_{\mathbb{P}}(n-m)\big)\ge 0.$$
   展开并对 $m\in(R,n-R)$ 求和，得精确无误差不等式：
   $$G(n)\ge G_{(R,n-R)}(n)\ge 2I_1(\theta;n)-I_2(\theta;n),$$
   其中
   $$I_1(\theta;n):=\sum_{R<m<n-R}\mathbf{1}_{\mathbb{P}}(m)\,\nu_\theta(n-m),\qquad I_2(\theta;n):=\sum_{R<m<n-R}\nu_\theta(m)\,\nu_\theta(n-m).$$
2. **单变量超临界质量下降 `[已知，Graham 1978, J. Number Theory，凭记忆，未核]`**：在整段 $0<\theta\le 1$（不仅 $\theta\le 1/2$）上均有
   $$\sum_{m<n}\Lambda_R(m)^2 \sim n\log R \;\Longrightarrow\; \sum_{m<n}\nu_\theta(m)\sim \frac{1}{\theta}\frac{n}{\log n}.$$
   故当且仅当 $\theta>\frac{1}{2}$ 时，素数在 $\nu_\theta$ 中的相对密度 $c(\theta)^{-1}=\theta$ 严格超过 $\frac{1}{2}$！预期主项为
   $$I_1(\theta;n)\sim\frac{1}{\theta}\mathfrak{S}(n)\frac{n}{(\log n)^2},\qquad I_2(\theta;n)\sim\frac{1}{\theta^2}\mathfrak{S}(n)\frac{n}{(\log n)^2},$$
   从而
   $$2I_1(\theta;n)-I_2(\theta;n)\sim \frac{2\theta-1}{\theta^2}\,\mathfrak{S}(n)\frac{n}{(\log n)^2}>0 \qquad (\forall\,\theta\in(\tfrac{1}{2},1)).$$
   **$\theta=\frac{1}{2}$ 是精确相变点**：$\theta\le\frac{1}{2}$ 时右端主项 $\le 0$，$\theta$ 只要越过 $\frac{1}{2}$ 任意小量 $\delta>0$，捕获率 $\frac{2\theta-1}{\theta^2}$ 立刻严格为正。
3. **补约数对偶恒等式 `[新，初等严格证明]`**：对任意 $k\in(R,n)$，由 $\sum_{d\mid k}\mu(d)\log(R/d)=\Lambda(k)$ 移项并令 $e=k/d$，得精确对偶：
   $$\Lambda_R(k)=\Lambda(k)+\sum_{\substack{e\mid k\\ e<k/R}}\mu\!\left(\frac{k}{e}\right)\log\!\left(\frac{k}{eR}\right).$$
   注意在超临界区 $\theta>\frac{1}{2}$ 中，$e<k/R<n^{1-\theta}<n^{1/2}$ 是**短约数**（例如 $\theta=0.6$ 时 $e<n^{0.4}$）；而在原展开 $\nu_\theta(k)=(\log R)^{-2}\sum_{d_1,d_2\le R}\mu(d_1)\mu(d_2)\log(R/d_1)\log(R/d_2)\mathbf{1}_{[d_1,d_2]\mid k}$ 中，$[d_1,d_2]\le n^{1/2-\varepsilon}$ 部分对 $I_1$ 已由 **GRH** 严格控制（误差 $\ll n^{1/2+\varepsilon}$ 乘模数和），对 $I_2$ 当 $\theta$ 充分小时可由 $GL_2$ 移位除数和谱理论控制 `[凭记忆，未核：Goldston–Graham / Motohashi / BFI 路线]`。
4. **关键桥梁（最脆弱的一环） `[猜测 / 新，需证]`**：记命题 $X_2(\theta)$（存在某个 $\theta\in(\frac{1}{2},1)$）为：在 GRH 下，存在显式阈值 $n_0$ 与误差 $o\big(\frac{2\theta-1}{\theta^2}\mathfrak{S}(n)\frac{n}{(\log n)^2}\big)$，使得对所有偶数 $n\ge n_0$，
   $$2I_1(\theta;n)-I_2(\theta;n)\ge \left(\frac{2\theta-1}{\theta^2}-\varepsilon\right)\mathfrak{S}(n)\frac{n}{(\log n)^2}.$$
   具体需攻克的是**跨过 $R^2=n$ 的超界区间** $[d_1,d_2]\in(n^{1/2-\varepsilon},n)$：在 $I_1$ 中是三/四线性素数同余和 $p+gabr=n$，在 $I_2$ 中是无素数移位 Selberg 卷积（利用上述补约数对偶把 $d_1,d_2$ 截断于 $R=n^\theta$ 带来的耦合转写为 $e<n^{1-\theta}$ 的 $\mu(k/e)$ 振荡和）。
   **蕴含方向**：$X_2(\theta)\;(\exists\,\theta>\tfrac{1}{2}) \Longrightarrow G(n)\ge 1$（同样略强于本体，因给出比例 $\frac{2\theta-1}{\theta^2}$ 的下界；只需**任意**一个 $\theta=\frac{1}{2}+\delta$ 即可，不必推进到 $\theta=1$，且因 $n\le 4\cdot 10^{18}$ 已验，实测显示有限 $n$ 下由于低阶修正 $\log R+1.33$，甚至 $\theta=0.55$ 就已捕获 $75\%$ 以上哥德巴赫对，有利于降低显式阈值 $n_0$）。

**与已知路线的区别**：接近 Green–Tao 转移原理的优函数思路及 Graham (1978) 权，但二元哥德巴赫不能用 $U^2$ 转移原理（双项方程复杂度无限）。本钥匙把转移替换成**逐点二次鸽笼不等式**，把“求下界筛”转化为“把上界优函数推过 $\theta=1/2$ 任意 $\delta$”，并用精确补约数对偶把超临界越界转成短变量 $e<n^{1-\theta}$。**最脆弱的一环**是在 $\theta=\frac{1}{2}+\delta$ 处同时控制 $I_1$ 与 $I_2$ 的超界区间（注意：若直接把对偶式代入 $I_1,I_2$ 并拆开 $\Lambda(n-p)^2$，会循环回到 $G(n)$ 本身，因此不能把 $\Lambda^2$ 孤立抽离，而必须在原展开的 $[d_1,d_2]\in(n^{1/2},n)$ 处通过双线性色散/谱分解利用 $\mu(d_1)\mu(d_2)$ 抵消，或只对“差值 $2I_1-I_2$”联合估计以抵消部分超界误差）。

### 2. 奇偶性信息从哪来

来自两项精确数学性质的耦合：
1. **$L^\infty$ 逐点有界性（幂等刚性）** $0\le\mathbf{1}_{\mathbb{P}}(m)\le\nu_\theta(m)$（具体表现为 $(\nu_\theta-\mathbf{1}_{\mathbb{P}})(m)(\nu_\theta-\mathbf{1}_{\mathbb{P}})(n-m)\ge 0$，这是所有取值达 $2$ 的 $U$ 模型与影子权 $f^*$ 都不满足的）；
2. **Graham 超临界质量跃迁** $c(\theta)=\frac{1}{\theta}<2$（$\theta>\frac{1}{2}$），其根源是 $\nu_\theta$ 在 $R>n^{1/2}$ 时开始看到一切合数 $m<n$ 的至少一个素因子，令 $\Omega(m)=1$ 的质量占比严格超过 $\frac{1}{2}$，直接打破 $1+\lambda$ 的 $50/50$ 奇偶对称；同时 $R^2=n^{2\theta}>n$ 令移位约数和发生跨越 $n$ 的截断耦合，打破 $1-\lambda(m)\lambda(n-m)$ 的 Type I 伪装。

### 3. 在 $U$ 模型与 $1+\lambda$ 上的精确失效步骤

- **在 $U$ 模型（及只改哥德巴赫对的影子权 $f^*$）上**：
  1. **第 1 步逐点不等式 $(\nu_\theta-f)(m)(\nu_\theta-f)(n-m)\ge 0$ 直接失效**！对 $f=2\mathbf{1}_{U_1}$ 或 $f^*$，在每一对哥德巴赫素数 $\{p,n-p\}$ 上，一端取 $2>\nu_\theta(p)=1$、另一端取 $0<\nu_\theta(n-p)=1$，乘积精确等于 $(-1)(+1)=-1<0$，使下界链条在第 1 步即崩塌（尽管 $2I_1^{(U_1)}-I_2$ 仍为正，但它不再是 $G_{U_1}(n)=0$ 的下界）。
  2. 对抛弃全部哥德巴赫素数的 $U_0$ 模型（满足 $f_{U_0}(p)=0$ 于所有哥德巴赫对、在合数补点处补足密度）：虽在哥德巴赫对上不违背第 1 步，但因 $\theta>1/2$ 时合数补点上 $\nu_\theta$ 的平均权 $c(\theta)-1<1$，故 $I_1^{(U_0)}$ 比真素数严格减少 $(2-c(\theta))G(n)>0$，导致 **第 4 步估计 $X_2(\theta)$ 在 $U_0$ 上必然失效**（实测 $2I_1^{(U_0)}-I_2$ 变为大幅负数，这也证明计算 $I_1(\theta;n)$ 在 $\theta>1/2$ 时不能仅用等差数列计数误差）。
- **在 Selberg 假素数 $1+\lambda$ 上**：取合法竞争者 $f(m)=\frac{1+\lambda(m)}{2}\nu_\theta(m)$（满足 $0\le f\le\nu_\theta$，第 1 步完全成立）。但在 $\theta>\frac{1}{2}$ 时，偶 $\Omega$ 质量为 $c(\theta)-1<\frac{1}{2}c(\theta)$，故
  $$2I_1^{(1+\lambda)}(\theta;n)-I_2(\theta;n)\sim c(\theta)(c(\theta)-2)\mathfrak{S}(n)\frac{n}{(\log n)^2}=-\frac{2\theta-1}{\theta^2}\mathfrak{S}(n)\frac{n}{(\log n)^2}<0,$$
  **第 4 步正性断言 $X_2(\theta)$ 精确反号失效**！

### 4. 阳性对照

- **Graham (1978) 单变量定理 `[凭记忆，未核]`**：在单变量情形，对任意 $\theta>\frac{1}{2}$ 有 $\sum_{m<n}\nu_\theta(m)\sim\frac{1}{\theta}\frac{n}{\log n}<2\pi(n)$，直接严格分离 $\mathbf{1}_{\mathbb{P}}$ 与 $\frac{1+\lambda}{2}\nu_\theta$（后者质量 $(1/\theta-1)\frac{n}{\log n}<\pi(n)$）。
- **GRH 下的例外集界**：对 $n\le X$ 平均 $I_1(\theta;n)$ 与 $I_2(\theta;n)$，因实测与理论均显示 $\sum_{m<n}\nu_\theta(m)^2\asymp n/\log n$（与 $\pi(n)$ 同阶，远小于 $\Lambda^2$ 的 $n\log n$），圆法平均立即给出几乎所有偶数满足 $2I_1-I_2>0$，与已知例外集界完全兼容。
- **亚临界区 $\theta\le 1/2$**：公式 $\frac{2\theta-1}{\theta^2}\le 0$ 精确再现经典筛法在 $\theta=1/2$ 处撞墙的奇偶障碍，与已知不可达性完全一致。

### 5. 首个可检验目标（已在本机完成）

**检验内容**：在 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_c7351fd2110140c484eb588629ba44f5/run.py) 中，（A）对 $n\in\{50000,200000,500000\}$ 与 $\theta\in[0.40,1.00]$ 检验 Graham 渐近 $c(\theta)\to 1/\theta$ 与 $L^2$ 范数 $\sum\nu_\theta^2/\pi(n)$；（B）对 $n=100000$ 与 $n=100006$（$=2\cdot 50003$，无小奇素因子）在 $\theta\in\{0.40,0.50,0.55,0.60,0.65,0.70,0.75,0.85\}$ 上直接计算 $L_{\text{true}}=2I_1-I_2$、捕获率 $L_{\text{true}}/G_{(R,n-R)}$，并同步测试 $U_1$（记录第 1 步违背点数）、$U_0$、$1+\lambda$ 与反射权 $1-\lambda(m)\lambda(n-m)$。

- **成功信号**：$c(\theta)$ 随 $n$ 稳定逼近 $1/\theta$；$\theta>\frac{1}{2}$ 时 $L_{\text{true}}>0$ 且捕获率迅速攀升（$\theta\ge 0.65$ 超 $90\%$），$L_{U_0}<0$、$L_{1+\lambda}<0$、$L_{\text{refl}}\le 0$，且 $U_1$ 在数千点上违背第 1 步不等式；$\sum\nu_\theta^2/\pi(n)=O(1)$。
- **失败信号**：若 $\theta>0.55$ 时 $L_{\text{true}}$ 波动转负、或 $L_{1+\lambda},L_{\text{refl}}$ 出现正值、或 $\sum\nu_\theta^2/\pi(n)$ 随 $n$ 发散，则方案失效。
- **本机实测结果**：
  1. Graham 渐近：在 $n=500000$，$\frac{1}{n\log n}\sum\Lambda_R(m)^2$ 对 $\theta=0.50,0.55,0.60,0.75,0.85$ 分别为 $0.4541,0.5039,0.5539,0.7044,0.8062$，与 $\theta-O(1/\log n)$ 高度吻合，验证 $c(\theta)\to 1/\theta$；且 $\sum\nu_\theta^2/\pi(n)$ 在 $\theta\ge 0.55$ 时仅为 $1.001$–$1.149$（极优的 $L^2$ 集中性）。
  2. 对 $n=100000$（$G_{(R,n-R)}\approx 1532$–$1600$）与 $n=100006$（无小奇素因子，$G\approx 1154$–$1244$）：
     - $\theta=0.55$（$n=100000$）：$L_{\text{true}}=+1246.6$（捕获率 $78.3\%$），$L_{U_0}=-1624.5$，$L_{1+\lambda}=-1463.6$，$L_{\text{refl}}=-128.5$，$U_1$ 第 1 步违背点数 $=8270$；
     - $\theta=0.65$（$n=100006$）：$L_{\text{true}}=+1091.1$（捕获率 $91.4\%$），$L_{U_0}=-1185.6$，$L_{1+\lambda}=-1294.0$，$L_{\text{refl}}=-73.3$，$U_1$ 违背点数 $=8172$；
     - $\theta=0.75$（$n=100006$）：$L_{\text{true}}=+1066.6$（捕获率 $98.0\%$），$L_{U_0}=-1057.4$，$L_{1+\lambda}=-1187.2$，$L_{\text{refl}}=-18.8$。
     全区间四个对照与理论预测**无一例外完全吻合**。

**自检（钥匙二）**：
- $U$ 模型：$U_1$ 与影子权 $f^*$ 在第 1 步逐点不等式 $(\nu_\theta-f)(m)(\nu_\theta-f)(n-m)\ge 0$ 上直接失效；$U_0$ 使 $I_1$ 严格下跌导致第 4 步 $2I_1-I_2$ 变为大幅负数。
- $1+\lambda$：在 $\theta>\frac{1}{2}$ 时，因 $c(\theta)<2$，合法竞争者 $\frac{1+\lambda}{2}\nu_\theta$ 使 $2I_1-I_2$ 精确反号为 $-\frac{2\theta-1}{\theta^2}\mathfrak{S}(n)\frac{n}{(\log n)^2}<0$。
- 反射权 $1-\lambda(m)\lambda(n-m)$：代数恒等式给出 $2I_1^{(\text{refl})}-I_2^{(\text{refl})}=-4\sum_{\Omega(m)\ge 3\text{ 奇},\,\Omega(k)\text{ 偶}}\nu_\theta(m)\nu_\theta(k)\le 0$（实测全负），且其在 $\theta>1/2$ 超越 $R^2=n$ 的约数截断耦合中暴露。
- 死路核查：逐点针对单个 $n$，未对 $n$ 平均；未对小弧取 $|S|^2$；未用假界或零点统计律；未循环论证（明确禁止通过补约数对偶直接抽离 $\Lambda^2$，并指出 $X_2(\theta)$ 在 $[d_1,d_2]\in(n^{1/2},n)$ 处的核心难度）。
- 首个检验：已在本机完成并验证通过（下一步可将 $\Lambda_R$ 换为多项式光滑权 $P(\frac{\log(R/d)}{\log R})$，检验在 $\theta=0.52$ 附近 $I_1,I_2$ 的超界区间 $[d_1,d_2]>n^{1/2}$ 贡献大小及其对 $P$ 的敏感性）。

---

## 覆盖说明

- **打开原文的文献**：无（本次任务不读取本地文件，也不访问外部网络）。
- **凭记忆引用（未核对原文编号与细节）**：Graham (1978, *J. Number Theory*) 关于 $R>\sqrt{x}$ 时 Selberg 权平方和渐近 $\sum_{m\le x}\Lambda_R(m)^2\sim x\log R$ 的定理；Bombieri–Friedlander–Iwaniec (1986) / Motohashi / Goldston–Graham 关于移位除数和与分布指数超过 $1/2$ 的结果；GRH 下 $\sum_{m<n}\lambda(m)\ll n^{1/2+\varepsilon}$ 及等差数列素数分布误差标准推论。
- **本机实算验证**：所有数值结果均由本机沙箱内运行自编脚本 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_c7351fd2110140c484eb588629ba44f5/run.py) 实时算得。
