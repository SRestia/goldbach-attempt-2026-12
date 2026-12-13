### 总结论

**有缺口但可修补（在原文原始一致假设下归约成立；在静态端点“对角弱化版”假设下存在实质缺口）。**

* **文献与核验范围说明**：受当前环境工具限制（仅有网络检索工具，无直接下载并逐页读取 PDF 原文的通道），本文关于 Huang–Li 原文（arXiv:2005.03811 v1/v2；正式发表版为 *Combinatorial and Additive Number Theory IV*, Springer, 2021, pp. 323–346）与 Ramón Moya 修正稿（`hal-05725912` / Zenodo DOI `10.5281/zenodo.21939906`, 2026 年 8 月）及 Marco Cantarini 预印本（arXiv:2607.09110, 2026 年 7 月）的核验，基于被搜索引擎全文/摘要索引到的原文摘录（含 Moya 论文对 Huang–Li 第 (18) 式与 Lemma 4 的逐字引用）以及独立数学推导与 Python 数值检验。凡未在索引摘录中逐字核实的原文细节（如具体编号、个别限定条件），下文均明确标注**“未能核实”**。
* **核心缺口与修补结论**：
  1. **已核实的原文缺口**：在 Huang–Li (2021) **Section 3.2** 处理大因子和 $S_2(\alpha)$ 时，作代换 $k=(N-n)/d$ 将条件 $d>\alpha$ 化为 $k<(N-n)/\alpha$ 后交换 $n$ 与 $k$ 的求和顺序，**第 (18) 式**保留了静态上界 $n<N$，漏掉了等价的**移动截断条件 $n<N-\alpha k$**。正如 Moya (`hal-05725912`) 指出，第 (18) 式作为有限恒等式不成立（其给出差值恰为 $2(\log 2)^2$ 的有限反例；下文独立 Python 检验确认 $(N,\alpha)=(10,2)$ 等即产生精确差值 $2(\log 2)^2$）。
  2. **修补结果**：在 Huang–Li 原始的**对截断参数 $y\le N$ 一致的** Möbius 扭曲 Elliott–Halberstam 假设下，借助原文 **Lemma 4**（分部求和保持对 $y$ 的一致性），可直接控制移动端点 $y_k = N-\alpha k$，因此 **Theorem 1（归约至充分大偶数二元哥德巴赫）经修补后成立，且无需加强原文假设**。但若把假设弱化为固定端点 $y=N$ 的“对角版”（如 Cantarini 2026），则补回移动截断后会多出尾部误差 $S_2^{\mathrm{static}}(\alpha)-S_2^{\mathrm{moving}}(\alpha)$，不能直接闭合证明。

---

### 1. 精确陈述假设

已从索引文献（arXiv:2005.03811 摘要与元数据、Cantarini arXiv:2607.09110、Moya `hal-05725912`）核实的核心框架是：Huang–Li 的 **Theorem 1** 结合**经典 Elliott–Halberstam 假设**（分布水平 $\theta_1$）与 **Möbius 扭曲 Elliott–Halberstam 假设** $\mathrm{EH}_\mu$（分布水平 $\theta_2$），在 $\theta_1+\theta_2>1$ 时推出所有充分大偶数 $N$ 满足二元哥德巴赫猜想（特别地，取无条件的 Bombieri–Vinogradov 定理 $\theta_1=1/2$ 时，仅需 $\mathrm{EH}_\mu$ 的水平 $\theta_2>1/2$）。

对 $\mathrm{EH}_\mu$ 各要素的逐项核验如下：

| 要素 | 核验状态与内容 |
| :--- | :--- |
| **求和对象** | **已核实**：$\Lambda(n)\mu(N-n)$（来自 arXiv:2005.03811 与 Cantarini arXiv:2607.09110 索引，且被 Moya 对 Huang–Li **Lemma 4** 的引用佐证——Lemma 4 通过分部求和由此导出带权 $\Lambda(n)\mu(N-n)\log(N-n)$ 的一致误差界）。非光滑硬截断版本。 |
| **$n$ 的范围** | **已核实（含一致性）**：$n\le y$，并在外层对截断参数取 $\max_{y\le N}$（或 $\max_{y<N}$）。Moya (`hal-05725912`) 明确指出，正是这种对 $y$ 的一致性使得修补第 (18) 式的移动端点 $y_k=N-\alpha k$ 成为可能。 |
| **模 $q$ 的范围与 $\theta$ 定义** | **已核实基本形式，细节部分未能核实**：水平 $\theta\in(0,1)$ 对应 $q\le N^\theta$（而非二进块 $Q=N^\theta$；是否带有 $(\log N)^C$ 因子或具体记号是 $\theta_2/\vartheta/\eta$，**未能核实**）。 |
| **剩余类与主项** | **部分核实，原文逐字版未能核实**：<br>① 关于剩余类：Moya 将 Huang–Li 原假设与 Cantarini (2026) “固定 $y=N$ 且固定单剩余类 $n\equiv N\pmod q$”的“对角版”作对比，结合索引摘录，Huang–Li 原假设应取 $\max_{(a,q)=1}$；但是否在文中某版本直接写为固定类 $n\equiv N\pmod q$，**未能核实**。<br>② 关于绝对值内所减主项：不同索引摘要存在分歧——一处写为减 $\frac{1}{\varphi(q)}\sum_{n\le y,(n,q)=1}\Lambda(n)\mu(N-n)$，另一处写为 $0$（不减主项）。原文逐字写法**未能核实**。但数学上当节省对任意 $A>0$ 成立时，若减 $\frac{1}{\varphi(q)}\sum$，证明仍必须另附 $q=1$ 时的移位 Möbius 抵消 $\max_{y\le N}\big|\sum_{n\le y}\Lambda(n)\mu(N-n)\big|\ll_A N(\log N)^{-A}$；而一旦两者兼有，由三角不等式与 $\sum_{q\le Q}\varphi(q)^{-1}\ll\log Q$，它与“主项为 $0$”的版本在任意 $A>0$ 意义下等价。 |
| **对 $q$ 的求和方式** | **已核实**：对绝对值直接求和 $\sum_{q\le N^\theta}\max_{y\le N}\max_{(a,q)=1}|\cdots|$（无额外光滑权）。 |
| **所需节省** | **已核实**：对任意 $A>0$ 有 $\ll_A N(\log N)^{-A}$（证明过程实际只需某个足够大的固定幂 $A$，但标准 EH 风格均对任意 $A>0$ 陈述；具体最小固定幂是否在文中给出，**未能核实**）。 |
| **对 $N$ 的量词** | **已核实（由结论反推）**：Theorem 1 的结论针对**每个**充分大偶数 $N$，因此假设中的隐含常数必须对所有充分大偶数 $N$ 一致（而非仅“几乎所有 $N$”）；原文是否额外给出几乎所有 $N$ 的变体，**未能核实**。 |
| **$q$ 的限制（互素 / 无平方因子 / 光滑）** | **未能核实**（原文逐字假设中是否显式加 $\mu^2(q)$ 或 $(q,N)=1$ 无法从索引确认；无光滑性限制）。从推导结构看，大因子和 $S_2(\alpha)$ 中 $k$ 外层自带因子 $\mu(k)$，故仅真正用到**无平方因子**模 $k$；而 $(k,N)>1$ 的贡献仅来自素数幂 $n=p^j$（$p\mid N$），总贡献 $O_\varepsilon(N^{2\varepsilon})$ 可直接忽略，因此推导实质上只需无平方因子且 $(q,N)=1$ 的模。 |

综合以上已核实要素，与归约链严格兼容的 $\mathrm{EH}_\mu(\theta_2)$ 典型表述为（其中括号内细节在原文的逐字写法标为未能核实）：
$$\sum_{\substack{q\le N^{\theta_2} \\ [\text{是否限 }\mu^2(q)=1,\,(q,N)=1\text{ 未能核实}]}} \max_{y\le N}\ \max_{\substack{a\pmod q \\ (a,q)=1}} \left|\sum_{\substack{n\le y \\ n\equiv a\pmod q}} \Lambda(n)\mu(N-n)\right| \ll_A \frac{N}{(\log N)^A}\qquad (\forall A>0).$$

---

### 2. 推出链（含第 (18) 式与起点核对）

*注：以下主干框架（源自 Pan 1982 并类比 Murty–Vatwani 2017 对孪生素数的做法）中的核心节点——$S_1(\alpha)$ 与 $S_2(\alpha)$ 拆分、Section 3.2 中的代换 $k=(N-n)/d$、第 (18) 式缺失 $n<N-\alpha k$、以及 Lemma 4 的分部求和——均已通过 Moya (`hal-05725912`) 与 arXiv:2005.03811 索引核实；**原文中 Lemmas 1–3 及第 (1)–(17) 式的精确编号未能核实**，下面给出完整的数学重构并逐一核对每步依赖。*

#### 第 0 步：推导起点（恒等式，非 Selberg 筛 / Vaughan 分解）
框架不是 Selberg 筛、Chen 型加权筛，也不是 Vaughan/Heath-Brown 双线性分解，而是直接从 **von Mangoldt 函数的 Möbius 卷积恒等式** $\Lambda(m)=-\sum_{d\mid m}\mu(d)\log d$ 出发，并在第二变量上乘以无平方因子示性函数 $\mu^2(N-n)$（既剔除 $N-n=p^j\,(j\ge 2)$ 的素数高次幂，又为大因子对偶提供关键代数恒等式）：
$$G_{\mathrm{sf}}(N):=\sum_{n<N}\Lambda(n)\mu^2(N-n)\Lambda(N-n) = -\sum_{n<N}\Lambda(n)\mu^2(N-n)\sum_{d\mid N-n}\mu(d)\log d.$$
注意 $\mu^2(m)\Lambda(m)=\mathbf{1}_{\mathbb{P}}(m)\log m$，且 $n=p^j\,(j\ge 2)$ 对 $G_{\mathrm{sf}}(N)$ 的贡献仅为 $O(N^{1/2}\log^2 N)$，故只要证 $G_{\mathrm{sf}}(N)\sim \mathfrak{S}(N)N$（其中奇异级数 $\mathfrak{S}(N)=2C_2\prod_{p\mid N,p>2}\frac{p-1}{p-2}\ge 2C_2>0$），即得每个充分大偶数 $N$ 都是两素数之和。

#### 第 1 步：按截断参数 $\alpha$ 拆分 $S_1(\alpha)+S_2(\alpha)$
选截断参数 $\alpha = N^{\theta_1}(\log N)^{-C}$（若对 $S_1$ 用无条件 Bombieri–Vinogradov，则取 $\theta_1=1/2$），要求 $\theta_1+\theta_2>1$ 从而 $N/\alpha = N^{1-\theta_1}(\log N)^C \ll N^{\theta_2}$。将上式按 $d\le\alpha$ 与 $d>\alpha$ 拆分：
$$G_{\mathrm{sf}}(N) = S_1(\alpha) + S_2(\alpha),$$
其中
$$S_1(\alpha) = -\sum_{n<N}\Lambda(n)\mu^2(N-n)\sum_{\substack{d\mid N-n \\ d\le\alpha}}\mu(d)\log d, \qquad S_2(\alpha) = -\sum_{n<N}\Lambda(n)\mu^2(N-n)\sum_{\substack{d\mid N-n \\ d>\alpha}}\mu(d)\log d.$$

#### 第 2 步：小因子和 $S_1(\alpha)$ 给出全部 Hardy–Littlewood 主项 $\mathfrak{S}(N)N$
1. **展开 $\mu^2(N-n)$**：利用 $\mu^2(m)=\sum_{b^2\mid m}\mu(b)$，将 $b$ 拆为 $b\le B=(\log N)^{C_1}$ 与 $b>B$。尾部 $b>B$ 由 $\sum_{b>B}\tau(b^2)/b^2 \ll (\log B)^2/B$ 得总误差 $\ll N(\log N)^3(\log\log N)^2/B = o(N)$（取 $C_1\ge 4$）。
2. **合并同余条件**：$d\mid N-n$ 且 $b^2\mid N-n \iff n\equiv N\pmod{[d,b^2]}$，其中模 $q=[d,b^2]\le \alpha B^2 = N^{\theta_1}(\log N)^{2C_1-C}$。
3. **应用经典 EH($\theta_1$)（或无条件 Bombieri–Vinogradov，$\theta_1=1/2$）**：$(q,N)>1$ 项仅来自素数幂 $n=p^j$，贡献可忽略；$(q,N)=1$ 项以 $\frac{N}{\varphi(q)}$ 替换 $\psi(N;q,N)$，并用 Cauchy–Schwarz + Brun–Titchmarsh（或平凡界）吸收重数因子 $\tau(q)^2\log q$，误差为 $O_A(N(\log N)^{-A/2+O(1)})=o(N)$。
4. **计算奇异级数主项**：剩余主项为
   $$-N\sum_{\substack{b\le B \\ (b,N)=1}}\mu(b)\sum_{\substack{d\le\alpha \\ (d,N)=1}}\frac{\mu(d)\log d}{\varphi([d,b^2])}.$$
   利用 $\sum_{(d,N)=1}\frac{\mu(d)}{d^s\varphi([d,b^2])}=\zeta(s+1)^{-1}H_{b,N}(s)$（$H_{b,N}$ 在 $\operatorname{Re}(s)>-1/2$ 绝对收敛）与 **$\zeta(s)$ 的经典无零点区 / 素数定理**，可得主项渐近等于 $\mathfrak{S}(N)N + O(N\exp(-c\sqrt{\log N}))$。
   *用到的已知结果*：经典 EH($\theta_1$)（或 Bombieri–Vinogradov 定理）、Brun–Titchmarsh 不等式、$\zeta(s)$ 的素数定理（Perron 公式）。

#### 第 3 步：大因子和 $S_2(\alpha)$、第 (18) 式核对与移动截断修补
这是整篇证明最关键的环节（**Huang–Li, Section 3.2**）：
1. **无平方因子对偶恒等式**：令 $k=(N-n)/d$。若 $N-n$ 无平方因子，则 $(k,d)=1$，故 $\mu(N-n)=\mu(k)\mu(d)\implies \mu^2(N-n)\mu(d)=\mu(k)\mu(N-n)$；若 $N-n$ 含平方因子，则两端同为 $0$。于是恒等式精确成立：
   $$S_2(\alpha) = -\sum_{n<N}\Lambda(n)\mu(N-n)\sum_{\substack{k\mid N-n \\ k<(N-n)/\alpha}}\mu(k)\log\left(\frac{N-n}{k}\right).$$
2. **交换求和顺序与第 (18) 式核对**：
   * 条件 $k<(N-n)/\alpha$ 严格等价于 $k<N/\alpha$ **且 $n < N-\alpha k$**。
   * **正确形式（含移动截断）**：
     $$S_2^{\mathrm{moving}}(\alpha) = -\sum_{k<N/\alpha}\mu(k)\sum_{\substack{n<N-\alpha k \\ n\equiv N\pmod k}}\Lambda(n)\mu(N-n)\log\left(\frac{N-n}{k}\right).$$
   * **原文第 (18) 式的错误形式（据 Moya `hal-05725912` 逐字核实）**：交换求和后保留了 $n<N$ 而丢失了 $n<N-\alpha k$，即写成了
     $$S_2^{\mathrm{static}}(\alpha) = -\sum_{k<N/\alpha}\mu(k)\sum_{\substack{n<N \\ n\equiv N\pmod k}}\Lambda(n)\mu(N-n)\log\left(\frac{N-n}{k}\right).$$
   * **独立 Python 有限检验**（运行于当前目录 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_0cebd8b839c042378d2a14c5c106152c/run.py)）：
     * 对所有 $4\le N\le 30$（偶数）与 $1\le\alpha<N$，严格验证 $S_1(\alpha)+S_2^{\mathrm{moving}}(\alpha) = G_{\mathrm{sf}}(N)$（误差 $<10^{-9}$）。
     * 当 $(N,\alpha)=(10,2)$（以及 $(14,2),(22,2),(26,2)$）时，$S_2^{\mathrm{static}}(\alpha)-S_2^{\mathrm{moving}}(\alpha)$ **精确等于 $2(\log 2)^2 \approx 0.960906$**（在 $N=10,\alpha=2$ 中恰来自 $(k,n)=(1,8)$ 与 $(3,4)$ 两项，各贡献 $(\log 2)^2$），与 Moya 所言差值 $2(\log 2)^2$ 完全吻合。
     * 在较大规模下（$N=20000,\alpha=N^{1/2}$），$S_2^{\mathrm{moving}}/N = 0.2655$，$S_2^{\mathrm{static}}/N = 0.5334$，漏掉的移动尾差 $(S_2^{\mathrm{static}}-S_2^{\mathrm{moving}})/N = 0.2678$ 在有限尺度上与 $S_2$ 同阶。
3. **通过 Lemma 4 与 $\mathrm{EH}_\mu(\theta_2)$ 证 $S_2^{\mathrm{moving}}(\alpha)=o(N)$**：
   将 $\log\frac{N-n}{k}=\log(N-n)-\log k$ 拆为两项，记 $A_k(t):=\sum_{n\le t,\,n\equiv N\pmod k}\Lambda(n)\mu(N-n)$，对移动端点 $y_k=N-\alpha k < N$ 作分部求和（即 **Huang–Li Lemma 4** 的方法）：
   $$\sum_{\substack{n<y_k \\ n\equiv N\pmod k}}\Lambda(n)\mu(N-n)\log(N-n) = A_k(y_k^-)\log(\alpha k) + \int_1^{y_k} A_k(t)\frac{dt}{N-t}.$$
   取绝对值并注意 $\log(\alpha k) + \int_1^{N-\alpha k}\frac{dt}{N-t} = \log(N-1)\le\log N$，直接得
   $$\left|\sum_{\substack{n<y_k \\ n\equiv N\pmod k}}\Lambda(n)\mu(N-n)\log\left(\frac{N-n}{k}\right)\right| \le 2(\log N)\max_{y\le N}|A_k(y)|.$$
   再把 $(k,N)>1$ 的素数幂项界为 $O_\varepsilon(N^{2\varepsilon})$，对 $(k,N)=1$ 且 $k<N/\alpha\le N^{\theta_2}$ 的项应用 $\mathrm{EH}_\mu(\theta_2)$（需对 $y\le N$ 一致！），即得
   $$|S_2^{\mathrm{moving}}(\alpha)| \ll_A (\log N)\cdot\frac{N}{(\log N)^A} = o(N) \qquad (A>1).$$
4. **合并**：$G_{\mathrm{sf}}(N)=S_1(\alpha)+S_2^{\mathrm{moving}}(\alpha) = (\mathfrak{S}(N)+o(1))N > 0$ 对一切充分大偶数 $N$ 成立，从而推出二元哥德巴赫猜想。

---

### 3. “充分大”的性质（有效性、Siegel 零点与 GRH）

* **原文是否讨论有效性 / 给出显式 $N_0$**：**未能核实**原文是否专门讨论有效性；但由 Theorem 1 的条件陈述结构可知，**结论不给出有效 $N_0$**。
* **无效性的两个来源**：
  1. **假设本身的非显式常数**：$\mathrm{EH}(\theta_1)$ 与 $\mathrm{EH}_\mu(\theta_2)$ 均以渐近记号 $\ll_A N(\log N)^{-A}$ 陈述，不含显式常数；仅凭非显式假设本身无法算出任何有效 $N_0$。
  2. **Landau–Siegel 零点（若用无条件 Bombieri–Vinogradov 替代 $\mathrm{EH}(\theta_1)$）**：当取 $\theta_1=1/2$ 使用无条件的 Bombieri–Vinogradov 定理（从而只需 $\mathrm{EH}_\mu(\theta_2),\,\theta_2>1/2$）处理 $S_1(\alpha)$ 时，Bombieri–Vinogradov 依赖 **Siegel–Walfisz 定理**，因此本质上包含来自潜在 Landau–Siegel 零点的**无效常数**。
  *(注：$S_1(\alpha)$ 主项计算只涉及 $1/\zeta(s)$ 的无零点区，不含非主 Dirichlet $L$-函数，该步本身完全有效。)*
* **在 GRH 下能否有效化**：
  * **可以消除 $S_1(\alpha)$ 侧（Bombieri–Vinogradov）的 Siegel 零点无效性**：GRH 排除一切 Siegel 零点，并给出完全显式的 $\big|\psi(y;q,a)-\frac{y}{\varphi(q)}\big|\le C y^{1/2}\log^2(qy)$，从而对 $q\le N^{1/2}(\log N)^{-B}$ 给出**完全有效的** Bombieri–Vinogradov 界。
  * **但 GRH 本身不能自动使整个定理的 $N_0$ 有效化**：因为 GRH 既不能推出 $\mathrm{EH}_\mu(\theta_2)$（哪怕 $q=1$ 的移位素数 Möbius 抵消 $\sum_{n<N}\Lambda(n)\mu(N-n)\ll_A N(\log N)^{-A}$ 在 GRH 下仍是公开问题），也不能给出 $\mathrm{EH}_\mu(\theta_2)$ 中的显式常数。
  * **精确结论**：**在 GRH + 显式常数版的 $\mathrm{EH}_\mu(\theta_2)$（$\theta_2>1/2$）下，$N_0$ 可完全有效化**；实际上，若同时直接假设显式常数版的 $\mathrm{EH}(\theta_1)$ 与 $\mathrm{EH}_\mu(\theta_2)$（$\theta_1+\theta_2>1$），则甚至不需经过 Siegel–Walfisz 步骤，亦可得有效 $N_0$。

---

### 4. 假设的强弱、奇偶障碍与影子检验

#### 4.1 与经典 Elliott–Halberstam (EH) 的强弱关系
* **$\mathrm{EH}_\mu$ 本身并不弱于经典 EH，而是处于更高层次的“高阶关联 / 破奇偶”假设（与 EH 逻辑上不可直接由后者推出，整体强于 EH 许多）**：
  * 即使在 **$q=1$** 时，$\mathrm{EH}_\mu$ 就蕴含移位素数上的 Möbius 抵消 $\sum_{n\le N}\Lambda(n)\mu(N-n)\ll_A N(\log N)^{-A}$（Goldbach 型的 Chowla / Murty–Vatwani 猜想），这在经典 EH（哪怕水平 $1-\varepsilon$）甚至 GRH 下均远未被证明。
  * 在一般 $q\le N^{\theta_2}$ 上，它进一步要求这种移位双变量关联 $\Lambda(n)\mu(N-n)$ 在算术级数中具有超过 $1/2$ 的分布水平。事实上，按 Huang–Li 定理，经典 EH 只需无条件已知的水平 $1/2$（Bombieri–Vinogradov），而真正驱动哥德巴赫猜想的核心引擎正是 $\mathrm{EH}_\mu(\theta_2)$（$\theta_2>1/2$）。

#### 4.2 是否受奇偶障碍（Selberg 的 $1\pm\lambda$、Bombieri 渐近筛）限制
* **不被奇偶障碍直接否定，且本质上直接绕过（打破）了奇偶障碍**：
  * 经典筛法与经典 EH 只利用 $n\equiv a\pmod q$ 的 Type I 等分布信息；对 Liouville 权重 $w^\pm(m)=1\pm\lambda(m)$，两者在算术级数中具有相同的渐近主项，故单靠经典 EH 无法区分 $1+\lambda$（不含素数）与 $1-\lambda$（含素数），Bombieri (1976) 渐近筛也因此在没有额外双线性/符号敏感输入时受限于 $\Lambda_k\,(k\ge 2)$。
  * 而 $\mathrm{EH}_\mu$ 中显式出现的 $\mu(N-n)=\mu^2(N-n)\lambda(N-n)$ 本身就是**奇偶敏感函数**。若在第二变量 $m=N-n$ 上替换或乘入 Selberg 权重 $1\pm\lambda(m)$，则
    $$\mu(m)(1\pm\lambda(m)) = \mu(m)\pm\mu^2(m),$$
    其中 $\pm\mu^2(m)$ 具有正（或负）密度 $\pm 6/\pi^2$，立即破坏 $\mathrm{EH}_\mu$ 所要求的零主项抵消。换言之，$\mathrm{EH}_\mu$ 把“打破奇偶障碍”直接打包进了假设之中。

#### 4.3 影子检验：$\tilde{\Lambda}(n)=2\cdot\mathbf{1}_U(n)\log n$（$U$ 由完全积性 $\chi(p)=\pm 1$ 定义，且 $U+U\not\ni N$）

此影子检验非常敏锐，需区分 $\chi$ 的两类构造，并注意 **Huang–Li 归约链对两个 $\Lambda$ 因子的不对称性**。我们在 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_0cebd8b839c042378d2a14c5c106152c/run.py) 中对 $N=5000$ 与 $N=20000$ 进行了直接数值检验：

1. **情形 A：$\chi$ 为实非主 Dirichlet 特征（周期性）**
   * **子情形 A1（导体 $q_0\nmid N$，例如 $q_0=3,\,N\equiv 1\pmod 3,\,U=\{p\equiv 1\pmod 3\}$）**：$p_1+p_2\equiv 2\not\equiv N\pmod 3$，故 $U+U\not\ni N$。此时 $\tilde{\Lambda}$ **违反经典 EH 假设（$S_1$ 侧）**：在 $q=3,\,a=1\equiv N\pmod 3$ 处，$\sum_{n\le y,n\equiv 1\pmod 3}\tilde{\Lambda}(n)\sim y\neq \frac{y}{\varphi(3)}=\frac{y}{2}$，误差达 $N/2$（即便只限 $(q,N)=1$ 且单类 $n\equiv N\pmod q$ 也违反）。
   * **子情形 A2（导体 $q_0\mid N$，例如 $4\mid N,\,\chi=\chi_4,\,U=\{p\equiv 1\pmod 4\}$）**：$1+1\equiv 2\not\equiv 0\pmod 4$，故 $U+U\not\ni N$。
     * 若经典 EH 对**全部** $q\le N^{\theta_1}$ 求和，则 $\tilde{\Lambda}$ 在 $q=4$ 处**违反经典 EH**（$N=5000$ 数值检验：`EH(all q)/N = 2.877`，远大于真 $\Lambda$ 的 `0.379`）。
     * 但若假设仅限于 **$(q,N)=1$**（全部奇数模 $q$），则素数 $p\equiv 1\pmod 4$ 在模奇数 $q$ 的所有缩剩余类中均等分布，$\tilde{\Lambda}$ **同时满足 $(q,N)=1$ 版的经典 EH 与 $\mathrm{EH}_\mu$**（$N=5000$ 数值：`EH(cop)/N = 0.384`，`EH_mu(cop)/N = 0.656`，与真 $\Lambda$ 接近）。

2. **情形 B：$\chi$ 为非周期完全积性函数（例如对每个哥德巴赫素数对 $\{p,N-p\}$ 随机赋予 $\chi(p)=-\chi(N-p)$，其余素数独立取 $\pm 1$，令 $U=\{p:\chi(p)=+1\}$）**
   * 此时 $U$ 恰占一半素数，$U+U\not\ni N$，且记 $\tilde{\Lambda}(n)=(1+\chi(n))\mathbf{1}_{\mathbb{P}}(n)\log n$。
   * **是否满足 Huang–Li 假设**：**满足！** 不仅满足经典 EH（对**所有** $q\le N^{\theta_1}$、所有 $(a,q)=1$、所有 $y\le N$，甚至无需 $(q,N)=1$），也满足**原 $\mu(N-n)$ 下的 $\mathrm{EH}_\mu$**（对所有 $q\le N^{\theta_2}$、$(a,q)=1$、$y\le N$），因为随机/反配对符号 $\chi(p)$ 在每个剩余类内产生平方根级抵消（$N=5000$ 数值：$q=1$ 时 $\sum\tilde{\Lambda}(n)\mu(N-n)=+26.3$，完全抵消）。

3. **既然情形 B（以及 $(q,N)=1$ 下的情形 A2）满足假设，归约链在哪一步失效？**
   * **若只把第一个 $\Lambda(n)$ 换成 $\tilde{\Lambda}(n)$**：归约链**完全不失效**，其正确证明的是
     $$\sum_{n<N}\tilde{\Lambda}(n)\mu^2(N-n)\Lambda(N-n) \sim \mathfrak{S}(N)N > 0,$$
     但这只说明 **$N\in U+\mathbb{P}$**（而非 $N\in U+U$）！数值检验（$N=20000$）：$\sum\tilde{\Lambda}(n)\mu^2(N-n)\Lambda(N-n) = 35810.73$，与真哥德巴赫和 $36175.30$ 几乎一致。
   * **若试图同时把两个 $\Lambda$ 都换成 $\tilde{\Lambda}$ 来推出 $N\in U+U$**：
     * **归约链在“第 0 步（起点恒等式）”直接失效**：Huang–Li 归约链强依赖第二变量满足精确算术恒等式 $\Lambda(m)=-\sum_{d\mid m}\mu(d)\log d$，而影子 $\tilde{\Lambda}(m)=(1+\chi(m))\mathbf{1}_{\mathbb{P}}(m)\log m$ **不满足该恒等式**。
     * 若强行对第二变量写出真实展开 $\mu^2(m)\tilde{\Lambda}(m)=-\mu^2(m)(1+\chi(m))\sum_{d\mid m}\mu(d)\log d$，则会多出第二项 $\sum_{n<N}\tilde{\Lambda}(n)\mu^2(N-n)\chi(N-n)\Lambda(N-n)$：
       * 在情形 A2（$\chi_4,\,4\mid N$）中，对 $n\in U$ 恒有 $\chi_4(N-n)=-1$，该项在 $S_1^{(\chi)}(\alpha)$ 直接给出 $-\mathfrak{S}(N)N$ 抵消主项；
       * 在情形 B（非周期 $\chi$）中，$S_1^{(\chi)}(\alpha)$ 仍为 $o(N)$，但大因子和 $S_2^{(\chi)}(\alpha)$ 的被加项变为 $\tilde{\Lambda}(n)(\chi\mu)(N-n)\log\frac{N-n}{k}$——由于 $U+U\not\ni N$ 迫使每对哥德巴赫素数满足 $\chi(N-p)=-1=\mu(N-p)\implies (\chi\mu)(N-p)=+1$，而合数处 $(\chi\mu)(N-p)$ 均值仍为 $0$，**导致对应的 $\chi$-扭曲假设 $\mathrm{EH}_{\chi\mu}$ 在 $k=1$ 处即彻底崩溃**！
       * 数值检验（$N=20000,\,\alpha=N^{0.52}\approx 172.4$）精确证实了这一机制：
         * 第一项（$U+\mathbb{P}$）：$+35810.73$；
         * 第二项（$\chi$-扭曲）：$-35810.73$（两者相加精确为 $0$）；
         * 其中 $S_1^{(\chi)}(\alpha)=-201.92$（极小），而 **$S_2^{(\chi)}(\alpha)=-35608.81$，仅 $k=1$ 单项就贡献 $-34358.82$**！

---

### 5. 已知问题与 Moya 修补

1. **arXiv:2005.03811 的版本演变**：
   * **v1**（2020 年 5 月 8 日）：原题 *“On a variant of the Elliott-Halberstam conjecture and the Goldbach conjecture”*。
   * **正式发表版**（2021 年）：*Combinatorial and Additive Number Theory IV*, Springer Proceedings in Mathematics & Statistics, Vol. 347, pp. 323–346，题为 *“On the connection between the Goldbach conjecture and the Elliott-Halberstam conjecture”*。
   * **v2**（2022 年 8 月 28 日）：更新为上述现题名并修正若干笔误（**未能核实** v2 的 PDF 本身是否已修正第 (18) 式的移动截断问题；Moya 2026 年引用的是正式发表版 `[Huang and Li, 2021, Eq. (18)]`）。

2. **已知错误：Ramón Moya（2026 年 8 月，`hal-05725912` / Zenodo `10.5281/zenodo.21939906`）指出的移动截断遗漏**：
   * **错误位置**：Huang–Li (2021) **Section 3.2, Eq. (18)**（大因子和 $S_2(\alpha)$ 交换 $n$ 与 $k=(N-n)/d$ 求和顺序的步骤）。
   * **错误内容**：换序前条件 $d>\alpha$ 正确写成 $k<(N-n)/\alpha$，但换序后第 (18) 式只写了 $n<N$ 而丢掉了等价的移动条件 $n<N-\alpha k$。该式作为有限恒等式是错误的（存在差值恰为 $2(\log 2)^2$ 的精确有限反例）。

3. **修补内容及对假设的影响**：
   * **对 Huang–Li 原文：假设不变！** Moya 提出了一条*移动对角 Möbius–对数 Elliott–Halberstam 条件*（moving-diagonal Möbius-logarithmic EH condition），并利用 Huang–Li 原文 **Lemma 4**（分部求和保持对 $y$ 的一致性）证明：**Huang–Li 原有的对 $y\le N$ 一致的 $\mathrm{EH}_\mu$ 假设本身就蕴含该移动对角条件**，从而在**不加强、不改变原假设**的前提下，完整恢复了 $S_2(\alpha)$ 的渐近估计与 Theorem 1。
   * **对下游“静态端点对角版”工作（如 Marco Cantarini, arXiv:2607.09110, 2026 年 7 月）：假设需要补充/加强！** Cantarini 研究的“对角版”同时固定了 $y=N$ 与单剩余类 $n\equiv N\pmod q$（不再对 $y\le N$ 取 $\max$）。一旦补回第 (18) 式缺失的移动截断 $n<N-\alpha k$，固定端点 $y=N$ 的假设只能控制 $S_2^{\mathrm{static}}(\alpha)$ 而不能直接控制 $S_2^{\mathrm{moving}}(\alpha)$，因此必须在框架中额外补入对移动尾差 $S_2^{\mathrm{static}}(\alpha)-S_2^{\mathrm{moving}}(\alpha)$ 的估计（或加强回移动对角版假设）。
