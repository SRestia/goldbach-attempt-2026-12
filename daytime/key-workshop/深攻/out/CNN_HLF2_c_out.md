### 总结结论

**总体结论：核心论证成立，仅有表述层面的小缺口（均易于修复，无致命漏洞）。**

在 GRH 假设下，原稿第 1–3 步关于式 (2)、(4)、(5) 及化归到 Type II 余项式 (6) 的数学实质**成立**；但在所给文本中存在 1 处明确的定理条件遗漏（式 (2)、(3) 漏写了 $M, y$ 关于 $X$ 的上界条件）以及若干在摘要中被略去、需补全的标准技术细节（非本原/主特征的 $1/L$ 界、Perron 截断参数与 $w^{-\sigma_1}$ 分部求和、$(h,r)>1$ 时的 $\varphi(hr)\ge \varphi(h)\varphi(r)$ 等）。经逐行独立重建与数值检验，上述细节均可严格补足。

---

### 分项核验

#### 1. 式 (2)：GRH 下 $\mu$ 的特征和界

* **定理表述缺口（需补条件，非致命）**：
  原稿写“一致于 $r, 1+|t| \le X^C$，有 $\sum_{j\le M}\mu(j)\chi(j)j^{it} \ll_{\epsilon,C} X^\epsilon \sqrt{M}$”，**漏掉了对求和长度 $M$ 的上界限制（如 $M \le X^C$，或将右端改写为 $(XM)^\epsilon\sqrt{M}$）**。
  * 若按字面不限制 $M$，取固定 $X$ 及 $r=1, t=0$，令 $M\to\infty$ 将推出 $\sum_{j\le M}\mu(j) \ll \sqrt{M}$，这即使在 RH 下也未获证。
  * 同理，式 (3) 也漏写了 $y \le X$（或 $y \le X^C$ 配 $y^{1/2}$）。
  * **对后续证明的影响**：第 2 步实际调用时取 $X=N$，且 $M = W = \lfloor N/(gcQ)\rfloor \le N = X$，该条件自动满足，故不影响后续推导。
* **数学实质（补上 $M\le X^C$ 后成立）**：
  * **解析性与增长界（含非本原与主特征）**：设 $\chi\bmod r$ 由本原特征 $\chi^*\bmod r^*$ 诱导（$r^*\mid r$）。在 GRH 下，$L(s,\chi^*)$ 在 $\operatorname{Re} s>1/2$ 无零点，且对 $\sigma\ge 1/2+\epsilon$ 有 $|1/L(\sigma+it,\chi^*)|\ll_\epsilon (r^*(1+|t|))^\epsilon$；即使 $r^*=1$（主特征），$1/\zeta(s)$ 在 $s=1$ 处是**零点而非极点**，无需挖去 $s=1$ 邻域。对非本原特征，多出的 Euler 因子满足
    $$\prod_{\substack{p\mid r\\p\nmid r^*}} |1-\chi^*(p)p^{-s}|^{-1} \le \prod_{p\mid r}(1-p^{-1/2})^{-1} \le \exp\!\left(O\!\left(\frac{(\log r)^{1/2}}{\log\log(r+2)}\right)\right) \ll_\epsilon r^\epsilon.$$
    因此 $1/L(\sigma+it,\chi) \ll_\epsilon (r(1+|t|))^\epsilon$ 对**一切** $\chi\bmod r$（含主特征与非本原特征）均成立。
  * **Perron 移线与 $\epsilon,C$ 跟踪**：记 $M\in\mathbb{Z}+\frac12$（$M\ge 1$），$\sum_{j=1}^\infty \mu(j)\chi(j)j^{it-s} = 1/L(s-it,\chi)$。取 $c=1+1/\log(2M)$、截断高度 $T=\sqrt{M}$，将积分线左移至 $\sigma_0=\frac12+\eta$（无极点穿越）：
    * 截断误差：$O(\frac{M\log(2M)}{T}+1) = O(\sqrt{M}\log(2M))$；
    * 水平段：$O_{\eta'}(\frac{M^c}{T}(r(1+T+|t|))^{\eta'}) = O_{\eta'}(\sqrt{M}(r(1+\sqrt{M}+|t|))^{\eta'})$；
    * 竖直段：$O_{\eta'}(M^{1/2+\eta}(r(1+|t|)(1+T))^{\eta'}\log(2T))$。
    在 $M, r, 1+|t| \le X^C$ 下取 $\eta=\eta'=\epsilon/(10C)$，即得 $\ll_{\epsilon,C} X^\epsilon\sqrt{M}$。

---

#### 2. 式 (4)：独立截断与符号下的短除数估计

**核心结论：证明路线完全有效，不存在“偷换固定系数双线性和”的错误，非本原特征与 $(q,N)=1$ 的处理均正确。**

逐行重建并核查关键节点：

1. **独立选择 $(y_q, \eta_q)$ 为何未被大筛破坏（无偷换）**：
   对每个 $q\sim Q$（$(q,N)=1$），独立取实现 $\max_{y<N}$ 的整数 $y_q$ 及去绝对值符号 $\eta_q\in\{\pm 1\}$。令 $N-n=qk$、$g=(d,N)$、$d=ge$、$N_1=N/g$（故 $(e,N_1)=1$）。由 $(q,N)=1$ 得 $(q,g)=1$，于是 $g\mid qk\iff g\mid k$，令 $k=gu$ 得 $qu\equiv N_1\pmod e$。再由
   $$\mu(qgu)=\mu(g)\mu(q)\mu(u)\mathbf{1}_{(q,u)=1}\mathbf{1}_{(g,u)=1}=\mu(g)\sum_{c\mid (q,u)}\mu(c)\mu(q)\mu(u)\mathbf{1}_{(g,u)=1}$$
   令 $q=cv, u=cw$，化为精确恒等式：
   $$\sum_{\substack{1\le n\le y_q\\q\mid N-n,\, d\mid n}}\mu(N-n) = \mu(g)\sum_{\substack{c\mid q\\(c,e)=1}}\mu^2(c)\mu(cv)\sum_{\substack{\frac{N-y_{cv}}{gc^2 v}\le w\le \frac{N-1}{gc^2 v}\\(w,cg)=1\\c^2 vw\equiv N/g\pmod e}}\mu(w).$$
   注意 $w$ 的上下界 $A_v, B_v$（调整为半整数 $\lceil\frac{N-y_{cv}}{gc^2 v}\rceil-\frac12$ 与 $\lfloor\frac{N-1}{gc^2 v}\rfloor+\frac12$）及 $\eta_{cv}$ **仅依赖 $v,c,g$，不依赖 $e=hr$**，且统一有 $w\le W=\lfloor N/(gcQ)\rfloor$。
   用截断 Perron 公式（$\sigma_1=1/\log(2N)$，$T=N^5$）分离 $\mathbf{1}_{A_v<w\le B_v}$，单点误差为 $O(W/T)$，对全部 $(g,c,e,v,w)$ 求和仅 $O(N^{-1})$，积分测度 $\int_{-T}^T \frac{dt}{|\sigma_1+it|}\ll \log N$。
   固定 $g,c,h,t$ 后，乘法大筛是在**模数侧对 $r\sim R$（$\chi^*\bmod r$ 本原）求和，而把 $v\sim Q/c$ 放在大筛的任意系数序列侧**，序列 $a_v=\eta_{cv}\mu(cv)(B_v^{\sigma_1+it}-A_v^{\sigma_1+it})\mathbf{1}_{(v,hN)=1}$ 满足 $|a_v|\ll 1$ 且完全独立于 $(r,\chi^*)$。乘法大筛对任意复序列 $a_v$ 均成立，故独立 $(y_q,\eta_q)$ 被完全吸收进 $a_v$，没有偷换。

2. **非本原特征、主特征与 $(q,N)>1$**：
   * 原稿式 (HL)、(1)、(4) 均显式限制 $(q,N)=1$（Huang–Li 要求既约剩余类 $a=N\bmod q$），第 2 步正确利用 $(q,N)=1$ 得到 $(q,g)=1$。
   * 对模 $e$ 展开特征并按本原导子 $r\mid e$ 写 $e=hr$（允许 $(h,r)>1$，包含 $r=1$ 主特征）：
     * $\chi(v)\mathbf{1}_{(v,eN)=1}=\chi^*(v)\mathbf{1}_{(v,hN)=1}$；
     * $\chi(w)\mathbf{1}_{(w,cg)=1}=\chi^*(w)\mathbf{1}_{(w,hcg)=1}$ 是模 $m=\operatorname{lcm}(r,hcg)\le dc\le 2N^2$ 的（一般非本原的）Dirichlet 特征。结合分部求和消去 $w^{-\sigma_1}$ 后，由式 (2) 得 $|W(\chi^*,h)|\ll_\epsilon N^\epsilon\sqrt{W}=N^\epsilon\sqrt{N/(gcQ)}$。
     * 注意 $\varphi(hr)=\varphi(h)\varphi(r)\frac{\gcd(h,r)}{\varphi(\gcd(h,r))}\ge \varphi(h)\varphi(r)$ 恒成立。

3. **Cauchy–Schwarz + 乘法大筛与参数求和复核**：
   对固定 $g,c,h,t$ 和二进区间 $r\sim R\le D/(gh)$：
   $$\sum_{r\sim R}\frac{1}{\varphi(r)}\sum_{\chi^*\bmod r}^{\flat}|V(\chi^*,h)| \le \left(\sum_{r\sim R}\frac{\varphi^*(r)}{\varphi(r)^2}\right)^{1/2}\left(\sum_{r\sim R}\sum_{\chi^*\bmod r}^{\flat}|V(\chi^*,h)|^2\right)^{1/2}.$$
   前一项 $\le (\sum_{r\sim R}1/\varphi(r))^{1/2}\ll 1$；后一项由乘法大筛得 $\ll \sqrt{(R^2+Q/c)(Q/c)} \ll (R+\sqrt{Q/c})\sqrt{Q/c}$（即使 $Q<c\le 2Q$ 亦有 $Q/c\asymp 1$）。乘以 $\frac{N^\epsilon}{\varphi(h)}\sqrt{\frac{N}{gcQ}}$ 后，$\sqrt{Q}$ 精确相消，得
   $$\ll_\epsilon \frac{N^{1/2+\epsilon}}{hc\sqrt{g}}\left(R+\sqrt{Q/c}\right),$$
   与原稿给出的中间界完全一致。依次对二进 $R\le D/(gh)$、$h\le D/g$、$c\le 2Q$、**$g\mid N$**（关键：$\sum_{g\mid N}g^{-1/2}\le \tau(N)\ll_\epsilon N^\epsilon$）及二进 $Q\le H$ 求和：
   $$\sum_{g,c,h,R,Q}\frac{N^{1/2+\epsilon}}{hc\sqrt{g}}\left(R+\sqrt{Q/c}\right) \ll_\epsilon N^{1/2+\epsilon}\sum_{g\mid N,c,h,Q}\left(\frac{D}{h^2 c g^{3/2}}+\frac{\sqrt{Q}\log N}{h c^{3/2} g^{1/2}}\right) \ll_\epsilon N^{1/2+\epsilon}(D+\sqrt{H}).$$

   * **摘要层面的省略项（小缺口）**：所给文本未写明上述半整数化/Perron 高度 $T=N^5$、去掉 $w^{-\sigma_1}$ 的分部求和、模数 $\operatorname{lcm}(r,hcg)\le 2N^2$、$\varphi(hr)\ge \varphi(h)\varphi(r)$ 以及利用 $g\mid N$ 控制 $\sum g^{-1/2}$ 的细节，需确认 `F2_proof.md` 中已完整写出。

---

#### 3. 式 (5)：$\vartheta\in(1/2,1)$ 时的指数核对与幂次节省

取 $U=V=N^{1/5}$、$H=N^\vartheta$，逐项计算 Vaughan 恒等式前三项对式 (1) 的贡献：

1. **第 1 项 $\Lambda_{\le V}$**：
   $$\sum_{\substack{q\le N^\vartheta\\(q,N)=1}}\max_{y<N}\left|\sum_{\substack{n\le \min(y,V)\\q\mid N-n}}\mu(N-n)\Lambda(n)\right| \le \sum_{n\le V}\Lambda(n)\tau(N-n) \ll_\epsilon N^{1/5+\epsilon}.$$
2. **第 2 项 $\mu_{\le U}*\log$**：
   拆为 $(\log n)\sum_{d\mid n,d\le U}\mu(d) - \sum_{d\mid n,d\le U}\mu(d)\log d$。
   * 后者直接用式 (4)（$D=U=N^{1/5}$，系数归一化除以 $\log U$）；
   * 前者对每个固定 $q$ 做分部求和：$\max_{y<N}|\sum_{n\le y,q\mid N-n}\mu(N-n)(\log n)F_{2a}(n)| \le 2(\log N)\max_{t<N}|\sum_{n\le t,q\mid N-n}\mu(N-n)F_{2a}(n)|$，逐模数保量词后再用式 (4)（$D=U=N^{1/5}$）。
   * 合并贡献：$\ll_\epsilon (\log N)N^{1/2+\epsilon}(N^{1/5}+N^{\vartheta/2}) \ll_\epsilon N^{7/10+\epsilon}+N^{(1+\vartheta)/2+\epsilon}$。
3. **第 3 项 $-\mu_{\le U}*\Lambda_{\le V}*1$**：
   写为 $-\sum_{m\mid n,\,m\le UV} c_m$，其中 $|c_m| = |\sum_{d\ell=m,d\le U,\ell\le V}\mu(d)\Lambda(\ell)| \le \sum_{\ell\mid m}\Lambda(\ell)=\log m \le \log N$。取 $D=UV=N^{2/5}$、$b_m=-c_m/\log N$ 代入式 (4)，贡献为
   $$\ll_\epsilon (\log N)N^{1/2+\epsilon}(N^{2/5}+N^{\vartheta/2}) \ll_\epsilon N^{9/10+\epsilon}+N^{(1+\vartheta)/2+\epsilon}.$$

* **总界与显式节省指数**：三项总贡献确为
  $$O_\epsilon\!\left(N^{9/10+\epsilon}+N^{(1+\vartheta)/2+\epsilon}\right),$$
  相对主尺度 $N$ 的显式幂次节省指数为
  $$\delta(\vartheta) = 1 - \max\!\left(\frac{9}{10},\,\frac{1+\vartheta}{2}\right) = \min\!\left(\frac{1}{10},\,\frac{1-\vartheta}{2}\right).$$
  * 当 $\vartheta\in(\frac12,\frac45]$ 时，$\delta(\vartheta)=\frac{1}{10}>0$；
  * 当 $\vartheta\in(\frac45,1)$ 时，$\delta(\vartheta)=\frac{1-\vartheta}{2}>0$。
  因此在整个 $\vartheta\in(1/2,1)$（乃至任意固定 $\vartheta<1$）上均有严格为正的幂次节省，从而对任意 $A>0$ 均可压至 $O_{A,\vartheta}(NL^{-A})$。

---

#### 4. 第 2 步与第 3 步衔接（Vaughan 四项完整性与参数相容性）

* **恒等式无遗漏项**：由 $\mu*1=\delta$ 与 $\Lambda*1=\log$，展开
  $$\mu_{>U}*\Lambda_{>V}*1 = (\mu-\mu_{\le U})*(\Lambda-\Lambda_{\le V})*1 = \Lambda - \Lambda_{\le V} - \mu_{\le U}*\log + \mu_{\le U}*\Lambda_{\le V}*1,$$
  移项即得原稿所写恒等式，且**对所有整数 $n\ge 1$ 精确成立**（包含 $n\le V$）。四项全部计入：前三项由式 (5) 消去，第四项 $\mu_{>U}*\Lambda_{>V}*1$ 精确对应第 4 步的式 (6)。
* **参数 $(U,V)$ 与 $\vartheta$ 的相容性**：式 (4) 仅要求 $D,H\le N$；取 $U=V=N^{1/5}$ 使 $D=UV=N^{2/5}<N^{1/2}$，与 $\vartheta$ 解耦，对任意固定 $\vartheta<1$ 均相容（一般地，任何满足 $UV\le N^{1/2-\delta_0}$ 的 $U,V$ 皆可）。

---

### 小规模数值复核（[run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_5906add556f44e1d8e709b3f929255b6/run.py)）

在沙箱内运行脚本进行了 5 项检验，均与理论分析一致：
1. **第 2 步代数变换恒等式**（$N\in\{30,60,84,120\}$，遍历 $(q,N)=1, d<25$ 及多组 $y$）：共 5760 组检验，**0 处不匹配**。
2. **Vaughan 恒等式**（多组 $(U,V)$，$1\le n\le 500$）：最大浮点误差 $3.1\times 10^{-15}$。
3. **式 (4) 数值尺度**（$D=\lfloor N^{0.4}\rfloor, H=\lfloor N^{0.7}\rfloor$）：$N=1000, 4000, 10000$ 时，对 $b_d\equiv 1$，左端与 $N^{1/2}(D+\sqrt{H})$ 的比值分别为 $0.478, 0.546, 0.557$（对 $b_d=\mu(d)$ 更小），完全落在上界内。
4. **式 (5) 与 $\varphi$ 辅助不等式**：$\varphi(hr)\ge\varphi(h)\varphi(r)$ 在 $1\le h,r<50$ 上 0 反例；二进和 $\sum_{R\le r<2R} 1/\varphi(r)$ 对 $R\in[1,256]$ 稳定在 $1.0\sim 1.5$；Vaughan 前三项数值（含 $\log N$ 因子）与 $O_\epsilon(N^{0.9+\epsilon}+N^{(1+\vartheta)/2+\epsilon})$ 相符。

---

### 需原稿补齐的缺口清单（均为可修复的表述/细节项）

1. **式 (2) 补齐 $M$ 的上界条件**：改为“一致于 $M, r, 1+|t| \le X^C$”（或右端改写为 $(XM)^\epsilon\sqrt{M}$）；式 (3) 相应补齐 $y\le X$。
2. **第 1 步补齐非本原与主特征说明**：显式说明从本原特征到一般 $\chi\bmod r$ 的 Euler 因子界 $\prod_{p\mid r}(1-p^{-1/2})^{-1}\ll_\epsilon r^\epsilon$，以及主特征 $1/\zeta(s)$ 在 $s=1$ 无极点，确保能直接套用到第 2 步 $w$ 侧的非本原/主特征 $\chi^*(w)\mathbf{1}_{(w,hcg)=1}$。
3. **第 2 步补全 Perron 与求和细节**：明确 $A_v, B_v$ 半整数化、截断高度 $T=N^C$（如 $N^5$）、去 $w^{-\sigma_1}$ 的分部求和、模数 $\operatorname{lcm}(r,hcg)\le 2N^2$、允许 $(h,r)>1$ 时的 $\varphi(hr)\ge\varphi(h)\varphi(r)$，以及利用 $g\mid N$ 得到 $\sum_{g\mid N}g^{-1/2}\ll_\epsilon N^\epsilon$。
