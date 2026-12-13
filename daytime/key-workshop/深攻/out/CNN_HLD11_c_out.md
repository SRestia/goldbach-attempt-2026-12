# 非作者核验报告：完整 Type II 余项的低频部分（第 11 步 / 续稿 8.1）

## 总体结论：**有缺口（核心数学结论成立，存在非致命的论证省略与跨步接口缺口，均已列出并给出补全）**

在 GRH（本步实际**仅需 $\zeta(s)$ 的 RH**）下，完整 Type II 余项 (D)/(25) 在保留移动截点 $\max_{0\le y<N}$ 后的低频部分 $|a|\le K N^{-0.02}$（以及 $K<N^{0.02}$ 的整个原和）确实有 $N^{0.99+o(1)}$ 的上界；$\max_y$ 未发生非法交换，Cauchy–Schwarz 两侧均方与指数逐项吻合，未出现平均冒充逐点。

但按严格核验标准，原稿存在**三类缺口**：
1. **A 侧均方引理在文内非自足**（黑盒引用未附的“第一稿 (15)”，省略了非本原主特征欧拉因子的 $N^{o(1)}$ 估计与 Mellin 反演交换积分前的 $t$-截断，均可严格补证）；
2. **第 11 步摘要本身的规范省略**（漏写 $w$ 支撑范围、漏写小 $K<N^{0.02}$ 的整体处理、未明写 $k\sim K$ 的半开约定 $[K,2K)$ 及 $a\in(-P/2,P/2]$、Parseval 从 $\sum_h\sum_\lambda$ 形式直接跳步）；
3. **第 12 步原文未在任务书摘录中给出**，无法对高频定义作逐字比对，但已发现若干潜在的高低频拼接风险点（见第 3 节接口核对清单）。

---

## 1. 核验重点一：A 侧的 GRH 均方估计

原稿定义（$P=4K$，$w\in C_c^\infty((1/2,3))$ 在 $[1,2]$ 恒为 $1$）：
$$A_{q,K}(a) = \sum_{u\ge 1}\mu(u)\mathbf 1_{(u,qN)=1} w\!\left(\frac uK\right)e\!\left(-\frac{au}{P}\right),$$
并声称对 $0\le T\le P/2$ 有
$$\sum_{|a|\le T}|A_{q,K}(a)|^2 \ll N^{o(1)} K(1+T).$$

### 1.1 精确性质与独立补证（成立，且仅需 RH）
- **它对应什么**：设 $F(z) = \sum_{u\ge 1}\mu(u)\mathbf 1_{(u,qN)=1} w(u/K)e(zu/K)$，则 $A_{q,K}(a)=F(-a/4)$。这不是直接对单个短区间取界（RH 下短区间逐点界只有 $K^{1/2+\epsilon}$），而是通过 Mellin 反演与 Plancherel 得到的**加性频率低频均方**（等价于 $\mu(u)\mathbf 1_{(u,qN)=1}$ 在长度 $K/(1+T)$ 短区间上的均方能量）。
- **局部采样（1D Sobolev）**：对每个采样点 $z_0=-a/4$ 取互不相交区间 $[z_0-1/8, z_0+1/8]$（长度 $1/4$），由微积分基本定理
  $$|F(z_0)|^2 \ll \int_{z_0-1/8}^{z_0+1/8}\bigl(|F(z)|^2 + |F'(z)|^2\bigr)\,dz.$$
  求和得 $\sum_{|a|\le T}|A_{q,K}(a)|^2 \ll \int_{-Z}^Z(|F(z)|^2+|F'(z)|^2)\,dz$，其中 $Z=T/4+1/8\asymp 1+T$。由于 $F'(z)$ 仅把 $w(x)$ 替换为 $\tilde w(x)=2\pi i x w(x)\in C_c^\infty((1/2,3))$，光滑性与紧支撑不变，无额外因子损失。
- **非本原主特征 $\chi_0\pmod{qN}$ 与 $q$ 的依赖（原稿省略的关键点）**：
  系数 $\mu(u)\mathbf 1_{(u,qN)=1}$ 的 Dirichlet 级数是
  $$D(s) = \frac{1}{L(s,\chi_0)} = \frac{1}{\zeta(s)}\prod_{p\mid qN}(1-p^{-s})^{-1}.$$
  1. 在 RH 下，对任意固定 $\epsilon>0$ 和 $\sigma=\tfrac12+\epsilon$，有 $|1/\zeta(\sigma+it)|\ll_\epsilon (1+|t|)^\epsilon$，且 $1/\zeta(s)$ 在 $\operatorname{Re}(s)>1/2$ **无极点**（在 $s=1$ 为零点），**完全不涉及 $q$ 的解析导子或非主特征 GRH**。
  2. 对非本原主特征多出的欧拉因子：因 $q\le N^{0.51}$ 故 $qN\le N^{1.51}$，不同素因子个数 $\omega(qN)\le (1+o(1))\frac{\log(qN)}{\log\log(qN)}$，最坏情形（前 $\omega(qN)$ 个素数乘积）满足
     $$\left|\prod_{p\mid qN}(1-p^{-1/2-\epsilon-it})^{-1}\right| \le \exp\!\left(O_\epsilon\!\left(\frac{(\log N)^{1/2-\epsilon}}{\log\log N}\right)\right) = N^{o_\epsilon(1)},$$
     **一致于所有 $q\le N^{0.51}$ 与 $t\in\mathbb R$**。
  - **关键警示**：该界中的 $N^{o(1)}$ **不可替换为 $K^{o(1)}$**。当 $qN$ 含大量小素因子（primorial）且 $K$ 很小时（如 $K\le (\log N)^2$），与 $qN$ 互素的 $u\sim K$ 几乎全为素数，$\mu(u)$ 全为 $-1$，导致 $|A_{q,K}(0)|^2\asymp K^2/(\log K)^2\gg K^{1+o(1)}$；正因为原稿因子是 $N^{o(1)}$，此情形仍被严格吸收（下文第 4 节数值实验也直观复现了这一偏倚）。
- **Mellin 反演、$t$-截断与双 Plancherel（原稿省略的换序条件）**：
  将 $F(z) = \frac{1}{2\pi i}\int_{(1/2+\epsilon)} D(s)K^s \widetilde{\psi_z}(s)\,ds$（其中 $\widetilde{\psi_z}(s)=\int_{1/2}^3 w(x)x^{s-1}e(zx)\,dx$）按 $T_0=100(1+Z)$ 拆分：
  - **$|t|>T_0$ 尾部**：相位 $\phi(x)=zx+\frac{t}{2\pi}\log x$ 在 $x\in[1/2,3]$ 上满足 $|\phi'(x)|\gg |t|$ 且 $|\phi^{(j)}(x)|\ll_j |t|$，反复分部积分（因 $w\in C_c^\infty((1/2,3))$ 无边界项）得 $|\widetilde{\psi_z}(\tfrac12+\epsilon+it)|\ll_A |t|^{-A}$，故尾部平方积分 $\ll_\epsilon N^{o(1)}K^{1+2\epsilon}$。
  - **$|t|\le T_0$ 主部**：有限区间上 Fubini 换序合法，令 $c(t)=\frac{1}{2\pi}D(\tfrac12+\epsilon+it)K^{1/2+\epsilon+it}$ 及 $G(x)=w(x)x^{-1/2+\epsilon}\int_{-T_0}^{T_0} c(t)x^{it}\,dt$，则 $F_{\le T_0}(z)=\widehat G(-z)$。先用 $z$-变量 Fourier Plancherel 放大至 $\int_{-\infty}^\infty|\widehat G(-z)|^2\,dz=\int_{1/2}^3|G(x)|^2\,dx$，再换元 $x=e^u$ 用 $u$-变量 Plancherel 得
    $$\int_{-Z}^Z |F_{\le T_0}(z)|^2\,dz \ll \int_{-T_0}^{T_0}|c(t)|^2\,dt \ll_\epsilon N^{o_\epsilon(1)} K^{1+2\epsilon} (1+Z)^{1+2\epsilon} \ll_\epsilon N^{5\epsilon} K(1+T).$$
- **$T$ 的范围与端点**：推导对所有 $0\le T\le P/2=2K$ 均成立。$T=0$ 时给出 $|A_{q,K}(0)|^2\ll N^{o(1)}K$（符合 RH 平方根抵消）；$T=P/2$ 时给出 $N^{o(1)}K^2$（弱于平凡的有限 Parseval 界 $O(K^2)$，即使 $a=\pm P/2$ 重复计入一次也不影响上界）。

---

## 2. 核验重点二：恒等式、$\max_y$ 位置、B 侧 Parseval 与指数核对

### 2.1 代数展开与第 11 步 / 8.1 节的一致性
- **互素化简**：外层求和有 $(q,N)=1$，且 $n=N-qk$，故 $(n,N)=(N-qk,N)=(k,N)$，从而 $\mu(qk)\mathbf 1_{(n,N)=1}=\mu(q)\mu(k)\mathbf 1_{(k,qN)=1}$。
- **第 11 步与 8.1 节两个 $B_{q,K,y}(a)$ 精确相等**：给定 $(q,N)=1$ 与 $1\le N-qk\le y<N$，若 $h\mid N-qk$ 则自动有 $h<N$ 且 $(h,q)=1$（否则 $p\mid(h,q)\implies p\mid N$，矛盾）。因此第 11 步中的 $(h,qN)=1$ 与 8.1 节的 $(h,N)=1$ 在 $h\mid N-qk$ 下等价，且 $\frac1h\sum_{\lambda\bmod h}e(\lambda(N\bar q-k)/h)=\mathbf 1_{h\mid N-qk}$，两处 $B_{q,K,y}(a)$ **逐点恒等**。
- **无循环混叠与半开区间约定**：8.1 节取 $w\in C_c^\infty((1/2,3))$、$P=4K$，若明确规定 $k\sim K$ 为半开区间 $[K,2K)$（$K=2^m, m\ge 0$），则 $u\in(K/2,3K)$、$k\in[K,2K)\implies u-k\in(-3K/2,2K)\subset(-4K,4K)$，故 $u\equiv k\pmod P\iff u=k$ 且 $w(k/K)=1$，有限 Fourier 正交精确还原 (D)/(25) 的内和。
  - **文本瑕疵**：第 11 步漏写了 $w$ 的支撑 $(1/2,3)$；两处均未明写 $k\sim K$ 取 $[K,2K)$（若误取 $(K,2K]$ 会漏掉 $k=1$）。

### 2.2 $\max_{0\le y<N}$ 的位置是否合法（无非法交换）
固定 $q\le N^{0.51}$（$(q,N)=1$）与 $y\in[0,N)$，记内和为 $S(q,y)=\sum_{K<N^\eta}S_{q,K}(y) + \sum_{N^\eta\le K<N/q}(S_{q,K}^{\mathrm{low}}(y)+S_{q,K}^{\mathrm{high}}(y))$。
1. **对固定 $y$ 应用三角不等式与 Cauchy–Schwarz**：
   $$|S_{q,K}^{\mathrm{low}}(y)| \le \frac{1}{P}\left(\sum_{|a|\le T}|A_{q,K}(a)|^2\right)^{1/2}\left(\sum_{a\bmod P}|B_{q,K,y}(a)|^2\right)^{1/2}.$$
2. **B 侧 Parseval 的逐点一致性**：还原为 $B_{q,K,y}(a)=\sum_{k\in[K,2K)} c_{q,K,y}(k)e(ak/P)$，因区间 $[K,2K)$ 长度 $K<P=4K$，各 $k$ 模 $P$ 互不同余，Parseval 精确给出
   $$\sum_{a\bmod P}|B_{q,K,y}(a)|^2 = P\sum_{k\in[K,2K)} |c_{q,K,y}(k)|^2.$$
   对每个满足 $1\le N-qk\le y<N$ 的 $k$，因 $|b_h|\le \log h\le \log N$ 且 $N-qk\ge 1$（不会出现 $0$），有**逐点一致界**
   $$|c_{q,K,y}(k)| \le \sum_{h\mid N-qk}|b_h| \le \tau(N-qk)\log N \ll_\epsilon N^\epsilon,$$
   不依赖 $y,q,K,k$（且 $\sum_{a\bmod P}|B_{q,K,y}(a)|^2$ 关于 $y$ 单调非减）。故对所有 $y\in[0,N)$ 一致有 $\sum_{a\bmod P}|B_{q,K,y}(a)|^2\ll_\epsilon PK N^{2\epsilon}$。
   （注：第 11 步直接从 $\sum_h\sum_\lambda$ 形式声称 Parseval 有跳步，需先塌缩回 8.1 节的 $c_{q,K,y}(k)$ 形式。）
3. **取 $\max_y$ 完全合法**：由于上述上界完全与 $y$ 无关，对固定的 $(q,K)$ 取 $\max_{0\le y<N}$ 后上界不变；再用 $\max_y|\sum_K\cdots|\le \sum_K\max_y|\cdots|$ 放大至各 $K$ 块之和，最后对 $q$ 求和，全过程无任何非法换序。

### 2.3 Cauchy–Schwarz 长度乘积与 $N^{0.99}$ 指数逐项核对
取 $0<\eta<0.3$（第 11 步取 $\eta=0.02$），因 $q\le N^{0.51}\implies N/q\ge N^{0.49}>N^\eta$：
- **大 $K\in[N^\eta, N/q)$**：此时 $T=KN^{-\eta}\in[1, 2K)$，故 $1+T\asymp KN^{-\eta}$。
  - A 侧均方：$\ll N^{o(1)} K(1+T) \ll N^{o(1)} K^2 N^{-\eta}$；
  - B 侧均方：$\ll N^{o(1)} PK = 4 N^{o(1)} K^2$；
  - 乘积开方并除以 $P=4K$：
    $$\max_{0\le y<N}|S_{q,K}^{\mathrm{low}}(y)| \ll \frac{1}{4K}\bigl(N^{o(1)}K^2 N^{-\eta}\bigr)^{1/2}\bigl(4N^{o(1)}K^2\bigr)^{1/2} = N^{o(1)} K N^{-\eta/2}.$$
  - 对二进 $K=2^m<N/q$ 等比求和：$\ll \frac{N}{q} N^{-\eta/2+o(1)}$；
  - 对 $q\le N^{0.51}$ 求和（$\sum_{q\le N^{0.51}} q^{-1}\ll \log N$）：
    $$\ll N^{1-\eta/2+o(1)}.$$
  - 代入 $\eta=0.02$：$1 - 0.02/2 = 0.99$，得 **$N^{0.99+o(1)}$**，精确吻合。
- **小 $K<N^\eta$**：
  - 按 8.1 节对**整个原和**（含所有频率）逐点用 $|c_{q,K,y}(k)|\ll N^{o(1)}$ 估计：单个 $q$ 一致于 $y$ 至多 $\sum_{k<2N^\eta} N^{o(1)} = N^{\eta+o(1)}$，对 $q\le N^{0.51}$ 求和得 $N^{0.51+\eta+o(1)}$。
  - 检查 $0.51+\eta \le 1-\eta/2 \iff \eta \le 0.49/1.5 \approx 0.3267$，故 8.1 节的 $\eta<0.3$ 充分；$\eta=0.02$ 时为 $N^{0.53+o(1)}\ll N^{0.99+o(1)}$。
  - 若仅按第 11 步字面只算 $K<N^{0.02}$ 的低频 $|a|\le KN^{-0.02}$（仅 $a=0$），直接代入 $1+T\asymp 1$ 得 $K^{1/2}N^{o(1)}$，求和为 $N^{0.51+\eta/2+o(1)}=N^{0.52+o(1)}\ll N^{0.99+o(1)}$。

---

## 3. 核验重点三：低频 / 高频分界 $KN^{-0.02}$ 与第 12 步的一致性

**说明**：任务书附带原稿仅到第 11 步与续稿 8.1 节，**未包含第 12 步（高频部分）的原文**，故无法直接核对第 12 步的字面公式。基于第 11 步与 8.1 节内部比对，已发现以下**四个必须与第 12 步对齐的接口缺口/风险点**：

1. **小 $K<N^{0.02}$ 归属不一致（留缝风险）**：
   - 8.1 节把 $K<N^{0.02}$ 的**整个原和**（包括非零频率）一次性按除数重数吸收进 $N^{0.53+o(1)}$；
   - 第 11 步摘要却只说“所有 $|a|\le KN^{-0.02}$ 的频率合计贡献至多 $N^{0.99+o(1)}$”，漏提了 $K<N^{0.02}$ 的非零频率部分。
   - **要求**：若第 12 步高频只处理 $K\ge N^{0.02}$，须明确以 8.1 节的口径为准（先整体消去 $K<N^{0.02}$），否则 $K<N^{0.02}, |a|\ge 1$ 处会留缝。
2. **平衡剩余系端点 $a=\pm P/2 = \pm 2K$（重算风险）**：
   - 因 $P=4K$ 为偶数，$a=-2K$ 与 $a=+2K$ 是同一模 $P$ 同余类。低频 $|a|\le KN^{-0.02}<2K$ 不涉及此端点，但第 12 步高频必须限定在半开区间 $a\in(-2K,2K]$ 且 $|a|>KN^{-0.02}$（若写成 $KN^{-0.02}<|a|\le 2K$ 则会重复计算 $a\equiv 2K\pmod{4K}$）。
3. **分界点严格不等号与截断方式（硬截断 vs 光滑截断）**：
   - 第 11 步 / 8.1 节对低频使用**闭区间硬截断** $|a|\le KN^{-0.02}$，故第 12 步高频必须对应**严格不等号** $|a|>KN^{-0.02}$（避免在 $KN^{-0.02}\in\mathbb Z$ 处重算或漏点）。
   - 若第 12 步在实际分析中对频率 $a$ 引入了**光滑截断** $\psi(a/T)$，则不能直接拼接第 11 步的硬截断，须把第 11 步的低频改为互补光滑权 $1-\psi(a/T)$（其支撑在 $|a|\le 2T$ 且幅值 $\le 1$，第 11 步的 Cauchy–Schwarz 证明同样成立）。
4. **共同参数的逐字统一**：第 12 步必须与第 11 步/8.1 节共用完全相同的 $k\sim K \iff k\in[K,2K)$、$P=4K$、$w\in C_c^\infty((1/2,3))$ 以及 $A_{q,K}(a), B_{q,K,y}(a)$ 定义，才能保证 $S_{q,K}^{\mathrm{low}}+S_{q,K}^{\mathrm{high}}$ 精确还原 $S_{q,K}(y)$。

---

## 4. 小规模数值交叉检验（[run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_22510850f6a440fa9436547970edf14a/run.py)）

在沙箱内运行了秒级数值检验，验证了以下三点：
1. **精确恒等式与 Parseval**（$N=180$，$q\in\{1,7,11,13\}$，$y\in\{10,85,179\}$，任意非平凡权 $b_h$ 与谓词 $\mathcal B(q,k,h)$）：
   - 原和与 8.1 节 Fourier 展开的最大误差：$\max |S_{8.1}-S_{\mathrm{orig}}| = 7.46\times 10^{-14}$；
   - 第 11 步显式 $\sum_h\sum_\lambda$ 形式与 8.1 节 $B_{q,K,y}(a)$ 的最大误差：$1.25\times 10^{-11}$；
   - Parseval 恒等式 $\sum_a |B_{q,K,y}(a)|^2 = P\sum_{k\in[K,2K)}|c_{q,K,y}(k)|^2$ 最大误差：$3.20\times 10^{-10}$；
   - 若把 $k\sim K$ 误写成 $(K,2K]$，测试样本中有 4 组 $(q,y)$ 确实漏掉了非零的 $k=1$ 项。
2. **A 侧均方比值** $R(qN,K,T)=\frac{\sum_{|a|\le T}|A_{q,K}(a)|^2}{K(1+T)}$（$K\in\{64,256,1024\}$）：
   - $qN=1$：$T=0$ 处 $R\approx 0.0039\text{--}0.0236$，$T$ 增大后稳定在 $1.7\text{--}2.2$；
   - $qN=30$：$T=0$ 处 $R\approx 2.42\text{--}4.60$，$T$ 增大后回落至 $0.68\text{--}0.91$；
   - $qN=2310=2\cdot3\cdot5\cdot7\cdot11$：$T=0$ 处 $R$ 升至 $7.96\text{--}12.64$，$T\ge 16$ 后回落至 $0.62\text{--}1.82$。这与解析推导中非本原主特征欧拉因子 $\prod_{p\mid qN}(1-p^{-1/2-\epsilon})^{-1}$ 在 $qN$ 含多小素因子时产生 $N^{o(1)}$ 级（而非 $K^{o(1)}$ 级）放大的机制完全一致。

---

## 5. 缺口汇总与修补建议

| 编号 | 类别 | 具体问题 | 严重度与修补方式 |
| :--- | :--- | :--- | :--- |
| 1 | 论证非自足 | 8.1 节黑盒引用“第一稿 (15)”，未写出非本原主特征 $\chi_0\pmod{qN}$ 欧拉因子在 $\sigma=\tfrac12+\epsilon$ 上的 $N^{o(1)}$ 上界，也未写出 Mellin 换序前的 $t$-截断。 | **可补全（非致命）**：补入第 1.1 节的欧拉因子界与 $|t|>100(1+Z)$ 分部积分截断即可使 A 侧引理完全自足（且仅依赖 RH）。 |
| 2 | 文本规范 | 第 11 步漏写 $w\in C_c^\infty((1/2,3))$、漏写小 $K<N^{0.02}$ 整体吸收、Parseval 跳步；两处均未明写 $k\in[K,2K)$ 与 $a\in(-P/2,P/2]$。 | **易修补（表述缺口）**：在第 11 步补齐上述规范，与 8.1 节完全统一。 |
| 3 | 跨步衔接 | 摘录缺第 12 步原文，需逐项核对第 12 步是否满足：$K\ge N^{0.02}$、$a\in(-2K,2K]$、$|a|>KN^{-0.02}$、截断方式（硬/光滑）与第 11 步互补、且 $P,w,[K,2K)$ 完全一致。 | **待与第 12 步联核**：按第 3 节清单逐项核对即可消除留缝或重算风险。 |
