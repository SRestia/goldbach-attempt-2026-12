### 总体结论：**有缺口（核心归约链条数学上成立，但稿 A 存在 1 处重大隐含坍缩、若干论证细节缺口，以及多项无法打开原文 PDF 逐字核实的文献引用）**

> **原文核对声明**：本环境无法直接打开 `arXiv:2005.03811`（Huang–Li）、`hal-05725912` / `zenodo.21939906`（Moya）、`arXiv:2607.09110`（Cantarini）及 Goldston–Yıldırım 原文 PDF。仅通过公开检索核实了论文标题与概要（包括 Huang–Li 确有 $EH(N^\theta(\log N)^{2A+8})$ 与 $EH_\mu(N^{1-\theta})$、Moya 指出 $S_2(\alpha)$ 换序漏掉移动截断 $n<N-\alpha k$）。凡涉及**原文具体页码、式号、逐字措辞**（如 HL 第 5 页第二段、第 14–15 页式 (16)、第 16 页式 (18)、Moya Prop 4.2 / Def 5.1 / §8、Cantarini v2 第 2 页），均标明**未能核实**。下文所有数学判断均基于独立推导与本地 Python 数值复核（脚本见 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_2a6dd4e407de47a597e6079e0fb9fbc4/run.py)）。

---

### 一、逐节核验：第三节（假设提取与水平要求）

1. **原文忠实度（未能核实项）**
   - HL 第 4 页 $EH_\mu(N^\beta)$ 的中心项究竟写 $T_N(y)/\varphi(q)$ 还是 $0$、模数是否包含平方模数、以及**第 5 页第二段是否明确声明允许固定剩余类 $n\equiv N\pmod q$**：**未能核实**。
   - 仅从数学结构反推：后续式 (22) 保留 $N-T_N(N-1)$ 且第六节专门用 $\mathcal A(N)$ 与 $A=2+\varepsilon/2$ 压制 $|T_N(N-1)|$，与"中心项写 $T_N(y)/\varphi(q)$"高度自洽；而全篇推导（$S_1$ 与 $S_2$）实际**只用到固定剩余类 $n\equiv N\pmod q$ 且 $(q,N)=1$**（$S_2$ 进一步因 $\mu(k)$ 只用到无平方因子 $k$）。

2. **重大隐藏漏洞（埋雷发现）："包含平方模数" + 中心项 $T_N(y)/\varphi(q)$ 暗中直接蕴含 Goldbach 型 Chowla，使 (TEH)/(D) 与稿 B 的零中心项版数学等价！**
   - 稿 A 在 3.2 表格刻意强调"模数：所有正整数 $q\le N^\beta$，包含平方模数"与"中心项：完整的 $T_N(y)/\varphi(q)$"，并在 3.3 的 (D)（以及 5.1 的 (M)）中均保留了全部 $(q,N)=1$（含平方模数）。
   - 取最小不整除 $N$ 的素数 $\ell$。由 Chebyshev 估计 $\ell\ll L=\log N$，故对充分大 $N$ 有 $q=\ell^2\ll L^2\le N^\beta$ 且 $(q,N)=1$，从而剩余类 $a\equiv N\pmod{\ell^2}$ 满足 $(a,q)=1$。
   - 但对一切 $n\equiv N\pmod{\ell^2}$，必有 $\ell^2\mid(N-n)$，于是 **$\mu(N-n)=0$ 恒成立**，即
     $$\sum_{\substack{n\le y\\n\equiv N\pmod{\ell^2}}}\Lambda(n)\mu(N-n)\equiv 0\qquad(\forall\,y<N).$$
   - 代入 (TEH) 或 (D) 中仅 $q=\ell^2$ 这一非负项，立即得
     $$\max_{y<N}\frac{|T_N(y)|}{\varphi(\ell^2)}\le \mathcal D_N(N^\beta)\ll_D NL^{-D}\implies \max_{y<N}|T_N(y)|\ll_D \ell(\ell-1)NL^{-D}\ll_D NL^{2-D}\quad(\forall\,D>0).$$
   - 再由 $\sum_{q\le N^\beta}\frac{1}{\varphi(q)}\ll L$ 和三角不等式，从 (TEH) 删去中心项 $T_N(y)/\varphi(q)$ 只差 $O_D(NL^{3-D})$。因此，**只要允许平方模数 $q$，稿 A 的 (TEH)/(D) 与稿 B 的零中心项版本在数学上完全等价**（仅 $y<N$ 与 $y\le N$ 的边界差异），两者都直接蕴含 Goldbach 型 Chowla（B 靠 $q=1$，A 靠 $q=\ell^2$）！同时，这会使第六节整个 $\mathcal A(N)$ 论证及 $A=2+\varepsilon/2$、$L^{12+\varepsilon}$ 沦为冗余（任何 $A>0$ 都直接给出 $G(N)=\mathfrak S(N)N+O(NL^{-A})$）。
   - **修补方向**：只有把 (D) 与 (M) 显式限制到**无平方因子模数** $\mu^2(q)=1$（这本来就是 $S_2$ 因 $\mu(k)$ 唯一用到的模数集合），$T_N(y)/\varphi(q)$ 才不会因 $q=\ell^2$ 坍缩为 Chowla，第六节才真正必要。（已用 Python 对 $N=100,1000,2010,10000$ 验证 $q=\ell^2$ 处左端精确为 $0$，而 $T_N(N-1)/\varphi(q)\neq 0$。）

3. **其他细节核验**
   - **3.2"中心项无 $(n,q)=1$"**：即使加上 $(n,q)=1$，差值对单个 $q$ 至多 $\omega(q)L$，对 $q\le N^\beta$ 求和 $\sum_{q\le N^\beta}\frac{\omega(q)L}{\varphi(q)}\ll L^3\ll_D NL^{-D}$，对误差阶毫无实质影响。
   - **3.3 非互素模数处理（小缺口）**：单个非互素模数 $(q,N)>1$ 确由 $p\mid(q,N)\Rightarrow n=p^j$ 给出 $\le L$（带 $\log$ 权 $\le L^2$）；但稿 A 未写明**对所有非互素 $q\le Q$ 求和**为何可吸收。这依赖于 $Q\ll N^{1-\eta}$（$S_1$ 中 $N^\theta L^{2A+8}$，$S_2$ 中 $N^{1-\theta}$，均要求 $0<\theta<1$ 固定），或更优地先对 $n=p^j$（$p\mid N$）求和得 $O_\varepsilon(N^\varepsilon)$。
   - **3.4 水平要求**：核验**完全成立**。
     - $A=2+\varepsilon/2\Rightarrow 2A+8=12+\varepsilon$ 准确；
     - $\sigma+\beta>1$ 时任取 $\theta\in(1-\beta,\sigma)$ 即可同时覆盖 $N^\theta L^{2A+8}\le N^\sigma$ 与 $N^{1-\theta}<N^\beta$；
     - Bombieri–Vinogradov 仅给到 $N^{1/2}L^{-B(D)}$，故 $\beta=1/2$ 确有对数缺口不能直接闭合，而任意固定 $\beta>1/2$ 取 $\theta=1-\beta<1/2$ 即可闭合。
     - 小注：3.1/3.2 的 $\ll_D$ 隐含常数对 $N$ 一致（3.2 表格已明写），但 3.1/3.4 隐含常数亦依赖 $\theta,C$。

---

### 二、逐节核验：第四节（4.1–4.4 推出链）

1. **4.1 Möbius 反演与平方自由限制**：**成立**。
   - $\Lambda(m)=\sum_{d\mid m}\mu(d)\log(1/d)$ 对所有 $m\ge 1$ 成立（含端点 $m=1$，两端均为 $0$）。
   - 插入 $\mu^2(N-n)$ 丢弃的 $N-n=p^j\ (j\ge 2)$ 项实际总和为 $O(\sqrt NL)$，故 $O(\sqrt NL^3)$ 成立（略宽松）。

2. **4.2 小约数项 $S_1$ 的核验**：**核心成立，但稿 A 存在 1 处论证遗漏与 2 处小疏漏**。
   - **参数与大 $b$ 尾项**：$H=L^{A+4}$，$z=[b^2,d]\le\alpha H^2=N^\theta L^{2A+8}$ 精确；展开 $\sum_{b>H}\sum_{d\le\alpha}\frac{1}{[b^2,d]}\ll L\sum_{b>H}\frac{\tau(b)}{b^2}\ll L\frac{\log(2H)}{H}$，乘以 $NL^2$ 得 $\ll NL^3\frac{\log(2H)}{H}\ll_A NL^{-A}$，完全精确。
   - **【稿 A 新缺口】合并 $z=[b^2,d]$ 时的重数（multiplicity）未处理**：对无平方因子 $b,d$，同一个 $z=[b^2,d]$ 对应的 $(b,d)$ 对数为 $M(z)=2^{\omega(b)}=\tau(b)$（当 $p^2\mid z$ 时 $v_p(d)\in\{0,1\}$ 均可），并非 $1$！稿 A 4.2 完全未提此重数。**可修补**：因 $b\le H=L^{A+4}$，有平凡界 $M(z)=\tau(b)\le H=L^{A+4}$（或 Cauchy–Schwarz 仅损 $L^{O(1)}$），普通 EH 取 $D=2A+5$ 即可完全吸收 $L\cdot M(z)\le L^{A+5}$。
   - **稿 A 声称"HL 第 14–15 页普通 EH 误差和漏掉 $(z,N)=1$"**：
     - 原文是否确有漏印：**未能核实**。
     - **数学上确实是实质性遗漏且可修补**：对偶数 $N$，若不排除 $(z,N)>1$，仅 $z=2$ 一项就有 $|\sum_{n<N,2\mid N-n}\Lambda(n)-N/\varphi(2)|=N-O(L)$，破坏 $O_D(NL^{-D})$。只要在展开后全程保留 $(bd,N)=1\iff(z,N)=1$，并将 $(bd,N)>1$ 单独用 $p\mid(bd,N)\Rightarrow n=p^j$ 界为 $O(N^\theta L^{A+6})$（或 $O_\varepsilon(N^\varepsilon)$），即可完全修补。
   - **Goldston–Yıldırım 独立主项复核**：**代数与渐近均成立**，但有 2 处细节未明写：
     - 独立校验 $\varphi([b^2,d])=b\varphi(b)\varphi(e)$ 与 $\log(1/d)=\log(\frac{\alpha/t}{e})-\log\alpha$，以及 Dirichlet 级数 $F_M(s)=\sum_{(e,M)=1}\frac{\mu(e)}{\varphi(e)e^s}=\zeta(s+1)^{-1}H_M(s)$ 在 $s=0$ 处留数确为 $H_M(0)=\mathfrak S(M)$（偶数 $M$）；因 $\mathfrak S(bN)$ 与 $t$ 无关，$\sum_{t\mid b}\mu(t)=\mathbf 1_{b=1}$ 确消去全部 $b>1$ 仅留 $\mathfrak S(N)$（并用 Python 对 $N=30000$ 数值验证了 GY 两式与 $S_{1,\mathrm{main}}/N\to\mathfrak S(N)$）。
     - 小疏漏：(i) $\log(bN)\ll_\theta\log(\alpha/t)$ 的隐含常数依赖 $\theta$（导致式 (13) 误差应记 $O_{A,\theta}(NL^{-A})$）；(ii) (GY) 第二式在主项中要乘以 $\log\alpha\le L$ 再对 $b\le H,t\mid b$ 求和，因 $\sum_{b\le H}\frac{\tau(b)}{b\varphi(b)}Le^{-c\sqrt{\theta L}}\ll_{A,\theta}L^{-A}$ 仍可吸收（且 $M/\varphi(M)\ll\log L$ 亦可并入指数常数 $c$）。此外 $\mathfrak S(N)\ll L$ 成立（实为 $\ll\log\log N$）。

3. **4.3–4.4 第 (18) 式错误与有限反例**：**完全成立**。
   - 由 $k=(N-n)/d$ 与 $d>\alpha$ 确得 $n<N-\alpha k$ 及 $k<(N-1)/\alpha$，且 $k\mid m\Rightarrow \mu^2(m)\mu(m/k)=\mu(m)\mu(k)$ 恒成立，故 (18*) 精确。
   - Python 独立复算确认：$N=10,\alpha=2$ 时 $\mathrm{RHS}_{\rm uncut}-S_2(2)=2(\log 2)^2\approx 0.9609060278364028$（非零额外项确为 $(k,n)=(1,8)$ 与 $(3,4)$）；对偶数 $4\le N\le 100$ 及半整数 $\alpha\in[1.5,N-0.5]$ 共 2,499 组全检，(18*) 最大浮点误差 $1.14\times 10^{-13}$。

---

### 三、逐节核验：第五节（Moya 修补能否闭合）

1. **5.1 移动截断所需的分布估计**：**逻辑严格成立**，有 2 处小缺口/备注。
   - $n<y_k\iff n\le \lceil N-\alpha k\rceil-1$ 对整数与非整数 $y_k$ 均精确，且 $1\le k<K_0=(N-1)/\alpha<N^{1-\theta}$ 保证 $1\le \lceil y_k\rceil-1<N$。
   - 分部求和核验：因 $\log(N-n)$ 在 $1\le n\le M\le N-1$ 上非负单调递减，精确得 $|\Delta_1(k,y)|\le \log(N-1)\max_{u<N}|\Delta_0(k,u)|$，无隐含常数隐患。
   - **小缺口**：(i) 第五节未显式写出 $S_2$ 中 $(k,N)>1$ 部分的误差界（实际 $\le N^{1-\theta}L^2\ll_{A,\theta}NL^{-A}$ 或 $O_\varepsilon(N^\varepsilon)$）；(ii) 式 (M) 未加 $\mu^2(k)$，仍不必要地卷入了 $k=\ell^2$（同第三节问题）。

2. **5.2 合并主项与再次换序**：**完全严格闭合**。
   - 换序区域 $\{1\le k<K_0,\ 1\le n<N-\alpha k\}=\{1\le n<N-\alpha,\ 1\le k<(N-n)/\alpha\}$ 精确；
   - $\log\frac{k}{N-n}=-(\log(R/k)+\log\alpha)$ 符号精确；
   - 分界 $W=\alpha N^\delta=N^{(1+\theta)/2}$（$\delta=(1-\theta)/2>0$）：
     - 长区间 $N-n\ge W$：$R\ge N^\delta$，$\log N\le\frac{2}{1-\theta}\log R$ 满足 (GY)；若 $R\in\mathbb Z$，$k<R$ 与 $k\le R$ 的第一项差为 $\log(R/R)=0$，第二项差 $\le\frac{\log\alpha}{\varphi(R)}\ll\frac{L\log L}{N^\delta}\ll_{A,\theta}L^{-A-1}$；再对 $n\le N-W$ 求和误差 $O_{A,\theta}(NL^{-A-1}\cdot L)=O_{A,\theta}(NL^{-A})$（用 Chebyshev 甚至 $O_{A,\theta}(NL^{-A-1})$）；
     - 短区间 $\alpha<N-n<W$：$|J_N(R)|\ll L^2$，总贡献 $O(WL^3)=O_{A,\theta}(NL^{-A})$；补全 $T_N(N-1)$ 产生 $O(\mathfrak S(N)WL)\ll WL^2=O_{A,\theta}(NL^{-A})$。
   - 由此严格恢复式 (17)：$S_2=-\mathfrak S(N)T_N(N-1)+O_{A,\theta}(NL^{-A})$。

3. **【附：对固定 $y=N$ 对角版（Cantarini / Moya §8）的深层核验】**
   - 稿 A 5.2 末尾与稿 B 均指出：若只有固定端点 $y=N$ 的扭曲假设，则直接套用 $S_2$ 时缺少移动尾差控制。这一点在**仅用 $S_2$ 侧假设**或**仅给定无 $\log$ 权的 $\Delta_0(k,N)$**（无 $\max_{y<N}$ 无法分部求和得 $\Delta_1(k,N)$）时确实成立。
   - **但两份稿件都忽略了一个关键代数事实**：令尾差 $\Delta_{\rm tail}:=\mathrm{RHS}_{\rm uncut}-S_2(\alpha)$，作回代 $d=(N-n)/k$ 可得精确恒等式（已在 2,499 组数据上验证至 $1.21\times 10^{-13}$）：
     $$\Delta_{\rm tail}=\sum_{d\le\alpha}\mu(d)\log(1/d)\sum_{\substack{N-dK_0<n<N\\d\mid N-n}}\Lambda(n)\mu^2(N-n).$$
     此式只涉及**小约数 $d\le\alpha$**！展开 $\mu^2(N-n)=\sum_{b^2\mid N-n}\mu(b)$ 后，其误差由**普通 $EH(N^\theta L^{2A+8})$（本身就带 $\max_{y\le N}$，且 $\theta<1/2$ 时由 BV 无条件成立！）**控制，而主项中 $\sum_{(e,bN)=1,\,e\le\alpha/t}\frac{\mu(e)e}{\varphi(e)}(\log\frac{\alpha/t}{e}-\log\alpha)$ 对应的 Dirichlet 级数在 $s=1$ 处**无极点**（$\zeta(s)^{-1}$ 在 $s=1$ 为零点），由 Perron 公式得 $\ll_\theta \frac{\alpha}{t}Le^{-c\sqrt{\theta L}}$，故 $\Delta_{\rm tail}=O_{A,\theta}(NL^{-A})$ 实际**可由普通 $EH(N^\theta L^{2A+8})$ 单独证明**（Python 对 $M=30000$ 验证 $\frac{1}{R}\sum_{e\le R,(e,M)=1}\frac{\mu(e)e}{\varphi(e)}(-\log e)$ 从 $R=50$ 的 $0.788$ 单调衰减至 $R=50000$ 的 $0.0278$）。
   - 因此，对角版（如 Cantarini `arXiv:2607.09110`）不能闭合的真正阻碍，并非"$\Delta_{\rm tail}$ 不可控"，而是：(a) 若无 $\max_{y<N}$ 且未单独假设 $\Delta_1(k,N)$，连 $\mathrm{RHS}_{\rm uncut}$ 的 $\log(N-n)$ 权都无法通过分部求和得到；(b) Cantarini 证明的是带权/带符号平均而非模上绝对值之和（原文细节未能核实）。

---

### 四、逐节核验：第六节（推出每个充分大偶数）

- **推导链严格成立**（并已用 Python 核验 $N\in\{1000,5000,10000,20000\}$ 时 $\frac{1}{N}\sum_{n<N}\Lambda(n)\mu^2(N-n)\approx \mathcal A(N)\approx 0.787$ 及 $1-\mathcal A(N)\ge\frac{1}{\ell(\ell-1)}$）：
  - $|T_N(N-1)|\le\sum_{n<N}\Lambda(n)\mu^2(N-n)$ 精确；
  - 展开 $\mu^2(N-n)=\sum_{b^2\mid N-n}\mu(b)$，切在 $H_1=L^{A+2}$：$b>H_1$ 尾项 $\ll NL/H_1\ll NL^{-A-1}$，$b\le H_1$ 且 $(b,N)=1$ 的模 $b^2\le L^{2A+4}$ 由**无条件 Bombieri–Vinogradov** 给出主项 $N\mathcal A(N)$（因 $2\mid N$，欧拉积确为 $\prod_{p>2,p\nmid N}(1-\frac{1}{p(p-1)})$）；
  - 最小不整除 $N$ 的素数 $\ell\ge 3$ 满足 $\vartheta(\ell-1)\le L\Rightarrow \ell\ll L$，故 $1-\mathcal A(N)\ge\frac{1}{\ell(\ell-1)}\gg L^{-2}$；
  - 结合 $\mathfrak S(N)\ge 2C_2>1.32$ 与 $\mathfrak S(N)\ll L$，取 $A=2+\varepsilon/2$ 得 $G(N)\gg N/L^2$；
  - 扣除高次素数幂贡献 $O(\sqrt NL)\le O(\sqrt NL^3)=o(N/L^2)$，确对**所有充分大偶数 $N\ge N_0$**（无例外集合）推出 $N=p+q$。
- **小瑕疵与补充**：
  - 式 (22) 漏写误差对 $\theta$ 的依赖（应为 $O_{A,\theta}(NL^{-A})$）；
  - **$N_0$ 是无效的（ineffective）**：不仅因为 $EH,EH_\mu$ 的 $\ll_D$ 常数未有效化，而且第六节评估 $\mathcal A(N)$ 及 Corollary 1 取代普通 EH 所用的 Bombieri–Vinogradov 定理均因 Siegel 零点而无效。

---

### 五、稿 A 与稿 B 不一致之处逐条裁定

| 分歧点 | 稿 A 立场 | 稿 B 立场 | 核验裁定 |
|---|---|---|---|
| **$EH_\mu$ 中心项写法与 Chowla 蕴含关系** | 中心项 $T_N(y)/\varphi(q)$；明确**包含平方模数** $q$；未提蕴含 Chowla | 中心项 $0$（自承未核实主项与模限制）；指出 $q=1$ 项即 Goldbach 型 Chowla | **各对一半、均漏关键**：原文逐字未能核实，但 A 的中心项 $T_N(y)/\varphi(q)$ 与式 (22)/§6 结构自洽（A 胜）；然而 A 坚持包含平方模数，由 $q=\ell^2$ 推出 A 版与 B 版**数学等价**且同样蕴含 Chowla！唯一合理且不退化为 Chowla 的写法是 **A 的中心项 + B 指出的无平方因子限制 $\mu^2(q)=1$**。 |
| **截断上界 $y<N$ vs $y\le N$** | $\max_{y<N}$ | $\max_{y\le N}$ | **A 更严谨**。$n=N$ 时 $N-n=0$，$\mu(0)$ 未定义或置 $0$；用 $y<N$ 避免边界歧义。 |
| **剩余类条件与 HL 第 5 页** | 定义用 $\max_{(a,q)=1}$，声称第 5 页允许固定 $n\equiv N\pmod q$ | 定义用 $\max_{(a,q)=1}$，指出推导实际只用 $n\equiv N\pmod k$、$k$ 无平方因子、$(k,N)=1$ | **数学实质一致**；HL 第 5 页原文措辞**未能核实**；B 额外准确指出了推导仅需无平方因子 $k$（A 忽略了这一关键点）。 |
| **对数节省指数记号** | 用 $D$ 表分布假设节省，用 $A$ 表最终精度 | 分布假设亦记 $\ll_A N/L^A$ | **A 更清晰**（避免符号重载，因 $S_1$ 中 $M(z)\le L^{A+4}$ 及 $S_2$ 中 $\log$ 权均要求 $D>A$）。 |
| **式 (18) 错误与 $(10,2)$ 反例** | 成立，差 $2(\log 2)^2$ | 成立，差 $2(\log 2)^2$ | **一致且均正确**（已独立验证）。 |
| **Moya 修补依赖的工具** | 统一 $y<N$ + Def 5.1 + 合并主项换序 + (GY) | 对 $y$ 一致 + Lemma 4，假设不变 | **数学上实质一致**（HL/Moya 编号对应关系未能核实），修补均严格闭合。 |
| **固定 $y=N$ 对角版（Cantarini）** | 沿用原 $d>\alpha$ 分拆且只假设 $n<N$ 端点则缺移动尾区间控制 | 补回移动截断后多出尾差，不能直接闭合 | **仅在 $S_2$ 侧（或无 $\Delta_1$ 时）两者均对，但两者均漏掉更强事实**：$\Delta_{\rm tail}$ 实际可转回小约数 $d\le\alpha$ 并仅用普通 $EH(N^\theta L^{2A+8})$ 证为 $O_{A,\theta}(NL^{-A})$；真正卡死固定 $y=N$ 版的是无 $\Delta_1(k,N)$ 时无法分部求和（以及 Cantarini 仅证带权/带符号平均而非 $\ell^1$ 绝对值和，原文细节未能核实）。 |
| **$N_0$ 有效性 vs 无例外集合** | 对每个充分大偶数成立，不容许无界例外集合（未谈有效性） | $N_0$ 无效 | **均正确，互不矛盾**：无例外集合成立，且阈值 $N_0$ 确为无效常数。 |

---

### 六、缺口清单汇总（供修订）

1. **【关键结构缺口】** 第三节 (TEH)/(D) 与第五节 (M) 未将模数限制为无平方因子 $\mu^2(q)=1$，导致单个模数 $q=\ell^2$ 直接迫使 $\max_{y<N}|T_N(y)|\ll_D NL^{2-D}$，使稿 A 版本退化为与稿 B 等价的 Chowla 型假设并使第六节 $\mathcal A(N)$ 论证冗余。
2. **【推导缺口】** 第四节 4.2 将 $(b,d)$ 合并为 $z=[b^2,d]$ 时遗漏重数 $M(z)=\tau(b)\le H=L^{A+4}$（可借普通 EH 任意次对数节省 $D=2A+5$ 修补）。
3. **【小缺口】** 3.3 与 5.1 未给出非互素模数对 $q\le Q$（或 $k<K_0$）求和后的总体误差界；4.2 与 6 漏写若干隐含常数对 $\theta$ 的依赖（$O_{A,\theta}$）；4.2 的 (GY) 复核未显式写出 $\log\alpha$ 乘子与 $\sum_{b\le H}\frac{\tau(b)}{b\varphi(b)}$ 的误差聚合；第六节未指出 $N_0$ 的无效性。
4. **【原文未核实】** 稿 A 引用的 HL 第 4、5、11–12、14–15、16、19 页、Moya 第 6–11 页及 §8、Cantarini v2 第 2 页的逐字陈述与编号均未能打开 PDF 原文核实。
