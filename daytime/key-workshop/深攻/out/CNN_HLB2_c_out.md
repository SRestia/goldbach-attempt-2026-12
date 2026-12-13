### 非作者核验报告：Möbius 扭曲和对全部模数的全局上界（$N L^{3/2+\varepsilon}$）

**总结论：有缺口**（顶层“标记消去 + 未标记正性筛”的拆分架构与模数求和换算逻辑自洽，但**最核心的第 2 节双线性消去定理完全黑箱化且存在关键参数未定义与隐含条件缺失**，在自足原稿内无法闭合验证主结论成立）。

---

### 一、省下的半个对数从哪里来？

#### 1. 平凡界 $N L^2$ 的逐项分解
目标和为
$$T_{\max}(N) = \sum_{\substack{2\le q\le N^\beta\\(q,N)=1}} \log q \max_{0\le y < N} |T_q(y)|,\qquad T_q(y)=\sum_{\substack{n\le y\\n\equiv N\pmod q}}\Lambda(n)\mu(N-n),$$
其中 $1/2<\beta<1$ 固定，$L=\log N$。丢弃 $\mu(N-n)$ 的符号（仅用 $|\mu|\le 1$）得到正性平凡上界：
- **$|T_q(y)|$ 的平凡界（贡献 $0$ 个 $\log$）**：对固定 $1/2<\beta<1$ 与 $q\le N^\beta$，由 Brun–Titchmarsh 定理，
  $$\max_{0\le y<N}|T_q(y)| \le \sum_{\substack{n<N\\n\equiv N\pmod q}}\Lambda(n) \ll_\beta \frac{N}{\varphi(q)}.$$
  这里 $\Lambda(n)$ 的素数权重 $\log p\asymp L$ 与素数密度 $1/L$ 恰好抵消，故内和正性平凡界贡献 **$L^0$**。
- **外层权重 $\log q$（贡献 $1$ 个 $\log$）**：$\log q \le \beta \log N \asymp L$，贡献 **$L^1$**。
- **对 $q$ 求和的调和和（贡献 $1$ 个 $\log$）**：$\sum_{2\le q\le N^\beta}\frac{1}{\varphi(q)} \asymp \beta L$，贡献 **$L^1$**。
- **总平凡界**：
  $$\sum_{\substack{2\le q\le N^\beta\\(q,N)=1}} \log q \max_{0\le y<N}|T_q(y)| \ll_\beta N \sum_{q\le N^\beta}\frac{\log q}{\varphi(q)} \asymp N L^0 \cdot L^1 \cdot L^1 = N L^2.$$

#### 2. 省下的 $L^{1/2-\varepsilon}$ 由哪一步给出？是否是符号抵消？
记 $d=(N-n)/q$，令素数带 $\mathcal P_i=\{e^{w_i}<p\le e^{bw_i}:p\nmid N\}$（$w_1=L^\sigma$，$w_{i+1}=8bw_i$，$bw_i\le L^\theta$，$0<\sigma<\theta<1/2$），带数 $I=\frac{\theta-\sigma}{\log(8b)}\log L+O(1)$，总素数倒数质量为
$$\sum_{i=1}^I \sum_{p\in\mathcal P_i}\frac{1}{p} = c_0\log L + O(1),\qquad c_0=(\theta-\sigma)\frac{\log b}{\log(8b)} < \theta < \frac{1}{2}.$$
将余因子按 $1 = M(d) + U(d)$ 拆分后，省下的半个对数是**两步配合的结果，但最终暴露在全局上界中的 $L^{-1/2+\varepsilon}$ 因子来源于未标记部分的支撑密度，而非未标记部分的符号抵消**：

1. **未标记部分 $U(d)=1$（仅用正性上界筛，省的是支撑密度）**：
   $U(d)=1$ 意味着除至多 $K-1$ 个允许带外，$d$ 必须回避其余全部禁带 $\mathcal P'$ 中的素因子。由于最大禁带素数 $P_{\max}\le \exp(L^\theta)=N^{o(1)}$ 远小于 $N/q\ge N^{1-\beta}$，对每个固定 $q$ 直接丢弃 $\mu(N-n)$ 的符号并放大 $y_q<N$，用二维正性上界筛同时筛除 $N-qd$ 的小素因子（至 $(N/q)^{\eta}$）与 $d$ 的禁带素因子 $\mathcal P'$（对 $p\in\mathcal P',p\nmid q$ 排除 $2$ 个剩余类，$p\mid q$ 排除 $1$ 个剩余类；对 $p>e^{L^\sigma}$，$(1-2/p)/(1-1/p)=(1-1/p)(1+O(p^{-2}))$）：
   $$|S_q(y_q)[U]| \le \sum_{\substack{d<N/q\\U(d)=1}}\Lambda(N-qd) \ll_{\beta,K,b} \frac{N}{\varphi(q)} \binom{I}{\le K-1} b^{K-1} \prod_{p\in\mathcal P}\left(1-\frac{1}{p}\right) \ll_{\beta,K,b} \frac{N}{\varphi(q)} (\log L)^{K-1} L^{-c_0}.$$
   取任意 $c<c_0$ 吸收 $(\log L)^{K-1}$，即得 $|S_q(y_q)[U]|\ll_{\beta,c,K}\frac{N}{\varphi(q)}L^{-c}$。**此处完全没有利用 $\mu$ 的符号抵消，省出的是禁带回避事件在整数上的稀疏支撑密度 $L^{-c_0}$。**
2. **标记部分 $M(d)=1$（第 2 节宣称的符号消去，起“清场”作用并决定 $1/2$ 天花板）**：
   $M(d)=1$ 占据了 $1-O(L^{-c_0}(\log L)^{K-1})$ 的主体密度；只有先靠第 2 节把 $\|S[M]\|$ 通过双线性符号消去打到 $O(N L^{-A})$，未标记部分的稀疏密度 $L^{-c_0}$ 才能成为全局主导界。
3. **为什么上限卡在 $1/2$**：
   **并非**源于上界筛本身的筛维数或密度指数 $\gamma\to 1/2$（禁带素数满足 $P_{\max}=N^{o(1)}$，上界筛本身不卡在 $\theta=1/2$），而是受限于第 2 节标记消去所要求的参数约束 $\theta < 1/2$（原稿给出的 $2\theta+3\kappa<1$），它把素数带的最大对数尺度封顶在 $L^{1/2}$，从而使 Mertens 倒数质量 $c_0<\theta<1/2$，正性筛最多只能抠出 $L^{-1/2+\varepsilon}$ 的支撑密度。

---

### 二、量词核验（逐 $N$、逐模 $\max_y$、有无对 $N$ 平均）

1. **逐 $N$ 成立，无对 $N$ 平均**：
   整个论证链路（第 1 节归约、第 2 节 Cauchy 后的方程 $b'mn-ars=N(b'-a)$ 及“位移等于 $N$”的专门处理、第 3 节逐模上界筛与 Perron 分离）均在**单个固定充分大偶数 $N$** 下进行，不存在对 $N$ 的平均冒充逐点。
2. **逐模绝对值与独立移动端点 $\max_{0\le y<N}$**：
   - 对未标记部分 $S_q(y_q)[U]$：因采用正性上界筛，直接放缩 $n\le y_q < N$，自动对任意逐模独立端点 $y_q$ 成立。
   - 对标记部分 $S_q(y_q)[M]$：取半整数 $Y_q = N - y_q - 1/2 \ge 1/2$（对整数 $y_q\in\{0,\dots,N-1\}$），条件 $n\le y_q$ 等价于 $ah > Y_q$。由定量 Perron 公式（取 $c=1/L$，截断高度 $T=N^3$），由于 $|ah-Y_q|\ge 1/2$，离散误差 $|\log(ah/Y_q)|^{-1}T^{-1}\ll N/T=N^{-2}$，求和后总误差 $\ll N^{-1}$；主积分将 $(ah/Y_q)^{c+it}$ 拆为 $a^{c+it}$（并入 $|\xi(a)|\le 1$）与 $h^{c+it}Y_q^{-c-it}$（因 $q\mid h$，完全吸收进 $W_t(h)$），积分核 $\int_{-T}^T \frac{dt}{|c+it|}\ll L$ 仅多损失一个 $L$。故在 Type II 层面，保留逐模绝对值与逐模独立 $y_q$ 的机制本身成立。
3. **量词与衔接隐患**：
   - 第 1 节的归约 $\sum_q \log q|S_q+B_q|\ll NL^{-10}$ 仅针对**完整端点 $n<N$**，不适用于移动端点；因此主结论（对 $S_q(y_q)$）必须直接绕过 $B_q$ 对原始 $\Lambda$ 权执行第 2 节，但原稿未明确切断第 1 节归约与移动端点主定理的依赖，且第 3 节关于 $B_q$（$A\le 10$）与移动端点的适用边界表述容易混淆。
   - 式 (2) 的隐含常数 $\ll_{\beta,c,A}$ 中，$K$ 需随 $A$ 增大，进而使未标记筛中的组合因子 $\binom{I}{\le K-1}b^{K-1}$ 随 $K(A)$ 增长，虽对固定 $c<c_0$ 可吸收进 $\ll_{\beta,c,A}$，但原稿未显式交代这一常数依赖。

---

### 三、第 2 节“多带标记余因子的逐模消去”的关键步骤与缺口核验

本节是全稿最脆弱的部分，存在以下 **5 项实质性缺口/疏漏**：

#### 缺口 1（严重，核心黑箱）：步骤 5–6 的双线性估计与比较核/差核在自足文本中完全未证
原稿将核心双线性估计
$$\left|\sum_h W(h)\sum_{\substack{a\in\mathcal A\\mn+ah=N}}\xi(a)\alpha_m\gamma_n\right|\ll_E N L^{-E}$$
及其核心机制（对 $h$ 做 Cauchy 后得 $b'mn-ars=N(b'-a)$；比较核采用模 $Nk'$ 特征正交、短多项式高矩与 GRH；差核采用模 $N$ 直线格、对称化、张量分解、原始格点根分布与张量矩向整数状态转移）全部外链至未附带的 `HLB_R2_determinant.md` 第 1–10 节。
- 当 $a,b'\sim A\le \exp(KL^\theta)=N^{o(1)}$ 时，对角项 $a=b'$ 经 dyadic 分解 $a\sim A$ 后由 Cauchy 给出的贡献约为 $\sum_A (N^2 L^{O(1)}/A)^{1/2}\ll N L^{O(1)}\exp(-\frac{K}{2}L^\sigma)$，确实可压死；
- 但**非对角项** $b'mn-ars=N(b'-a)$（附带整除条件 $a\mid N-mn$）在模 $N$ 同余下对应约 $2A$ 条平行直线，如何把单条直线 $t=b'-a$ 从模 $N$ 同余中精确分离、同时维持双线性张量结构与高矩收敛（尤其是 $(a,b')>1$ 的公共因子退化情形），属于极高难度的非标准论证，仅靠步骤 6 的名词提纲完全无法核验。

#### 缺口 2（严重，直接危及 $1/2$ 指数）：参数 $\kappa$ 完全未定义
步骤 6 末尾给出约束
$$2\theta + 3\kappa < 1$$
声称用于保证路径展开涉及的离散数据总量为 $N^{o(1)}$，并称其为“只能逼近半个对数幂的技术原因”。
- 原稿第 1–3 节**从未定义 $\kappa$**。
- 为得到主结论 $N L^{3/2+\varepsilon}$（对任意小 $\varepsilon>0$），必须能取 $\theta$ 任意接近 $1/2$，这强制要求 **$\kappa>0$ 可任意小**。若 $\kappa$ 与粗糙数下界、短变量尺度 $\exp(L^\kappa)$ 或特征和消去速率绑定并存在正下界（或者 $\kappa\to 0$ 会导致短多项式高矩阶数 $k\approx L^{1-\kappa}$ 反向撑爆路径/格点展开），则 $\theta$ 无法逼近 $1/2$，最终省出的就不是半个对数。自足文本无法验证 $\kappa$ 能否任意小。

#### 缺口 3（严重，GRH 适用域与粗糙数 Vaughan 主特征和陷阱）：步骤 1 与步骤 5 的隐含前提缺失
1. **符号消去必须来自 $\alpha_m,\gamma_n$ 的主特征和条件**：因为步骤 4–5 允许任意 $|W(h)|\le \tau(h)$ 和任意 $|\xi(a)|\le 1$（可取全正 $W\equiv 1,\xi\equiv 1$），若 $\alpha_m,\gamma_n$ 没有**包含主特征在内的特征和消去**，双线性估计对正系数显然为假。正文仅称“特征和条件详见补证第 1 节”，未陈述该条件。
2. **粗糙数 Vaughan 恒等式的主特征消去条件**：若用粗糙数版本 Vaughan 恒等式（对 $P^-(n)>z_2$ 截断，参数 $U,V$），Type II 系数为 $\alpha_m = -\sum_{d\mid m,d\le U}\mu(d)$（$m>U, P^-(m)>z_2$）。其主特征和在 $s=1$ 留数涉及 $\sum_{d\le U,P^-(d)>z_2}\mu(d)/d \ll (\log z_2)^{O(1)}\exp(-c\frac{\log U}{\log z_2})$，**必须满足 $\frac{\log U}{\log z_2}\gg \log L$**。若 $z_2$ 与 $U$ 接近（更不可能取第 1 节的 $z=N^{\delta/(4J_s)}$），则在 $U<m<z_2^2$ 上所有粗糙数必为素数，导致 $\alpha_m\equiv -1$ **完全没有主特征消去**（见第五节数值检验）。
3. **模 $Nk'\ge N$ 下的 GRH 尺度限制**：在 GRH 下对单个模 $Q_0=Nk'\ge N$ 的特征，$L(1/2+it,\chi)$ 的上界至多为 $\exp(C\frac{L}{\log L})$，因此对极短变量 $M=\exp(L^\kappa)\ll \exp(C L/\log L)$，**GRH 无法给出单个特征的逐点消去**，必须依赖短多项式 $2k$ 次高矩（$k\approx L^{1-\kappa}$）与另一长变量 $N_1\approx N/M$ 上的逐点 GRH 界（如 $\psi(x,\chi)\ll x^{1/2}L^2$）配合。如果长变量也施加了粗糙限制 $P^-(n)>z_2$，其 Euler 因子在 $\operatorname{Re}(s)=1/2$ 处贡献 $O(z_2^{1/2})$，同样对 $z_2$ 形成严格限制。
4. **Type I 短除数项消去完全略去**：步骤 1 未给出短除数截断 $UV$，也未论证在粗糙限制 $P^-(\ell)>z_2$、标记条件 $M(d)$ 以及移动端点引入的 $d^{it}$（$|t|\le N^C$）同时存在时，如何用 GRH 消去短除数项（在 $\operatorname{Re}(s)=1-cL^{-\theta}$ 上虽有望得到 $(N/q)\exp(-c(1-\beta)L^{1-\theta})$，但需先对 $P^-(\ell)>z_2$ 做基本引理截断并控制模数 $d r \ll \exp(c'L^{1-\theta})$ 与 $|t|\le N^C$ 平移零点带，原稿全未交代）。

#### 缺口 4（中等，可修复但原稿缺失/不精确）：步骤 2–4 的解耦权重与 $|W(h)|$ 界
1. **重复计数与 $(a,d')$ 解耦缺失**：当 $d$ 命中多于 $K$ 个带，或在单个 $\mathcal P_i$ 中有 $\ge 2$ 个不同素因子（因 $b$ 需很大以使 $c_0\to 1/2$，同带多素因子概率趋近于 $1$，绝非稀疏）时，直接写“各抽出一枚素数”会导致重复计数或耦合 $a$ 与 $d'$。虽可利用 $\mu(qd)\neq 0$ 的无平方因子性，按 $\binom{I}{K}\ll (\log L)^K$ 组前 $K$ 个命中带组合 $\mathbf i=(i_1<\dots<i_K)$ 拆分，并给 $d'=d/a$ 赋予仅依赖 $d'$ 的精确权重
   $$w_{\mathbf i}(d') = \frac{\mathbf 1(\forall i<i_K,i\notin\mathbf i:(d',\mathcal P_i)=1)}{\prod_{j=1}^K(1+\omega_{\mathcal P_{i_j}}(d'))}\in[0,1]$$
   完成解耦（且平方因子例外 $(a,h)>1$ 确由 $\sum_{p>e^{L^\sigma}}p^{-2}\ll e^{-L^\sigma}$ 压死），但原稿步骤 2–4 完全省略了这一构造。
2. **$|W(h)|\le \tau(h)$ 漏掉 $\log q$ 权重**：对带权范数 $\|S[M]\|$，合并 $h=qd'$ 后实际满足 $|W_{\mathbf i}(h)|\le (\log Q)\tau(h)\le L\tau(h)$（归一化后会在最终界多乘一个 $L$，可被 $L^{-E}$ 吸收）；仅对第 3 节无权式 (2) 才有 $|W_{\mathbf i}(h)|\le \tau(h)$。

#### 缺口 5（中等，外链未证）：第 3 节移动端点与扭曲证明外链
第 3 节将移动端点与 $\chi(d)d^{it}$（模与 $|t|\le N^C$）扭曲的完整证明外链至未提供的 `HLB_R2_max.md`，未显式给出 Perron 截断参数 $T$、离散化误差控制及 Type I 项在 $d^{it}$ 扭曲下的处理。

---

### 四、模数段覆盖与求和验证

假设第 2 节式 (1)（含移动端点）成立，检查全部模数 $2\le q\le N^\beta$（$(q,N)=1$，固定 $1/2<\beta<1$）的覆盖情况：

| 模数段 | 标记部分 $M(d)$ | 未标记部分 $U(d)$（正性二维上界筛） | 关键边界检查 |
|---|---|---|---|
| **小 $q$ 段**（$2\le q\le N^{1/2-\eta}$） | 统一并入 $W(h)$，由 (1) 给 $O(NL^{-A})$ | $d<N/q\ge N^{1/2+\eta}\gg \exp(L^\theta)$，给出 $\ll_{\beta,c}\frac{N}{\varphi(q)}L^{-c}$ | 无障碍 |
| **$\sqrt{N}$ 附近**（$N^{1/2-\eta}<q<N^{1/2+\eta}$） | 统一并入 $W(h)$，由 (1) 给 $O(NL^{-A})$ | 筛 $N-qd$ 仅需到 $(N/q)^{\eta_0}\approx N^{\eta_0/2}$，筛 $d$ 至 $\exp(L^\theta)=N^{o(1)}$，给出 $\ll_{\beta,c}\frac{N}{\varphi(q)}L^{-c}$ | 上界筛不存在 $\sqrt{N}$ 障碍（第 1 节的 $D=N^{1/2-\delta}$ 仅属第一轮归约） |
| **大 $q$ 段**（$N^{1/2+\eta}\le q\le N^\beta$） | $N/q\ge N^{1-\beta}\gg \exp(KL^\theta)$，仍有充足余因子空间，并入 $W(h)$ | 因固定 $\beta<1$，$N/q\ge N^{1-\beta}\gg \exp(L^\theta)$，且 $\frac{1}{\log(N/q)}\le \frac{1}{(1-\beta)L}\ll_\beta \frac{1}{L}$，仍得 $\ll_{\beta,c}\frac{N}{\varphi(q)}L^{-c}$ | 小素数未筛端点与最小素数移动端点 $y_q$ 产生的逐模 $+O(L)$ 单点余项，全段求和为 $O(N^\beta L^2)\ll_\beta NL^{-A}$（**严重依赖固定 $\beta<1$**） |

- **素数幂例外**：$n=p^r$（$r\ge 2$）全模数贡献 $\le L^2\sum_{p^r<N}\tau(N-p^r)\ll N^{1/2+o(1)}\ll NL^{-A}$。
- **全段相加**：对全集 $\mathcal D=\{2\le q\le N^\beta:(q,N)=1\}$，由 (2) 得
  $$\sum_{q\in\mathcal D}\log q\max_{0\le y<N}|T_q(y)| \le (\beta L)\sum_{q\in\mathcal D}\max_{0\le y<N}|T_q(y)| \ll_{\beta,c,A} N L^{1-c}\sum_{q\le N^\beta}\frac{1}{\varphi(q)} + N L^{1-A} \ll_{\beta,c} N L^{2-c}.$$
  取 $c=\frac{1}{2}-\varepsilon$（需 $\theta\to (1/2)^-$ 成立），总和确为 $O_{\beta,\varepsilon}(N L^{3/2+\varepsilon})$。**因此，在“各段覆盖与从 (1) 推至 $N L^{3/2+\varepsilon}$”这一环节本身是完整无漏的。**

---

### 五、小规模秒级数值检验

在沙箱内运行 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_ffa4c1c4e3e94085a1cced8d4e39555e/run.py)（耗时数秒），检验结果印证上述数学分析：

1. **平凡界分解与大 $q$ 小端点下界**：
   - $N=30000,\beta=0.60/0.75$ 与 $N=60000,\beta=0.60/0.75$（相同素因子集 $\{2,3,5\}$）：$\sum_{(q,N)=1}\frac{1}{\varphi(q)}/L$ 稳定在 $0.129\text{--}0.132$（$\beta=0.60$）和 $0.171\text{--}0.174$（$\beta=0.75$）；$T_{\text{triv}}/(NL^2)$ 稳定在 $0.048$ 与 $0.077\text{--}0.078$；取最小素数端点 $y_q$ 所得下界 $\sum \log q|T_q(y_q)|/(N^\beta L^2)$ 稳定在 $0.078\text{--}0.126$，印证大 $q$ 单点余项确为 $\Theta(N^\beta L^2)\ll NL^{3/2}$。
2. **未标记筛支撑密度 vs 符号抵消（$N=60000,\beta=0.65$，4 个小规模玩具素数带）**：
   - $K=1$ 时未标记正性占比 `triv_U/triv_all = 0.2521`（低于独立 Euler 积 `0.3826`，正反映小素数处双剩余类因子 $\frac{1-2/p}{1-1/p}<1-\frac{1}{p}$），而未标记带符号比 `signed_U/triv_U = 0.9836`，几乎无符号抵消，直观印证未标记部分靠的是支撑密度而非符号抵消。
3. **粗糙数 Vaughan 系数 $\alpha_m=-\sum_{d\mid m,d\le U}\mu(d)$（$P^-(m)>z$）的主特征和陷阱**：
   - $z=50,U=80,M=2400$（$U<M<z^2$）：$335$ 个粗糙数全为素数，$\sum\alpha_m=-335,\sum|\alpha_m|=335$，消去比 `-1.0000`（**完全零消去**）；
   - $z=20,U=90,M=10000$：消去比 `-0.8193`（仍几乎无消去）；
   - $z=3,U=400,M=10000$ 与 $z=5,U=800,M=20000$（$\log U/\log z$ 较大）：消去比降至 `-0.0521` 与 `-0.0803`。
   直接印证缺口 3 中“粗糙数阈值 $z_2$ 必须远小于 Vaughan 截断 $U$（$\log U/\log z_2\gg \log L$）”的必要性。

---

### 六、总结性清单（需补齐才能闭合核验的缺口）

1. **必须提供并核验第 2 节核心双线性估计的完整证明**（原稿指向 `HLB_R2_determinant.md`）：特别是比较核在短变量高矩与长变量 GRH 之间的精确衔接、差核从模 $N$ 同余到单条直线 $b'mn-ars=N(b'-a)$ 的张量分解与 $(a,b')>1$ 退化项控制。
2. **必须明确定义参数 $\kappa$ 并证明 $\kappa>0$ 可任意小**，从而严格证得 $2\theta+3\kappa<1$ 允许 $\theta\to (1/2)^-$（否则无法得到指数 $3/2+\varepsilon$）。
3. **必须补全步骤 1 的粗糙数阈值 $z_2$、Vaughan 截断 $U,V$、特征和条件（含主特征）以及 Type I 短除数项的完整消去证明**（并核验其与 $M(d)$ 及 $d^{it}$ 扭曲的兼容性）。
4. **必须补全步骤 2–4 的无重复计数解耦权重及 $|W(h)|$ 归一化细节**。
5. **必须补全第 3 节移动端点 Perron 积分截断/误差的完整论证**（原稿指向 `HLB_R2_max.md`），并澄清移动端点主结论不依赖第 1 节固定端点归约 $B_q$。
