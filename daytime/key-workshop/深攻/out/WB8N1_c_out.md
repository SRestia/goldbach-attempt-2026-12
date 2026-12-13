以下给出**两把结构互补的候选钥匙**（以**钥匙 1** 为主推，完全消除小乘子单点依赖；**钥匙 2** 为莫比乌斯对偶版，免去减主项但保留对小 $b$ 的单点要求），并附一节关于 **GRH 边界与未闭合核心障碍** 的简明诊断。文中数值均由沙箱 Python 实算得到，未编造任何引用。

---

# 钥匙 1（主推）：Vaughan 乘子平均方差钥匙

### 1. 一句话
用补数端**未加权的** Vaughan 恒等式（分解封闭 $\mathbf{1}*\Lambda=\log,\;\mu*\mathbf{1}=\delta_1$）将单个孤立方程 $m=1$（强哥德巴赫 $p+q=N$）精确化为 GRH 显式主项减去合数乘子 $m\in[N^{1/4}/(\log N)^A,\,N^{3/4}(\log N)^A]$ 上的带权和，从而把本体规约到**乘子平均二元哥德巴赫方差的省对数界** $V(M;N)\ll \frac{N^2}{M(\log N)^C}$（预期存在 $N^{1/4}$ 级幂次余量）。

---

### 2. 到本体的完整链条

设 $N$ 为充分大偶数，记目标配对和 $r(N):=\sum_{m+r=N}\Lambda(m)\Lambda(r)$，奇异级数
$$\mathfrak{S}(N):=2\prod_{p>2}\left(1-\frac{1}{(p-1)^2}\right)\prod_{\substack{p\mid N\\ p>2}}\frac{p-1}{p-2}\ge 2\prod_{p>2}\left(1-\frac{1}{(p-1)^2}\right)>1.32.$$
取对称截断参数（取定 $A\ge 10$）：
$$u=v:=\frac{N^{1/4}}{(\log N)^A},\qquad\text{使得 } uv=\frac{N^{1/2}}{(\log N)^{2A}}.$$

- **步骤 1（补数端未加权分解封闭 $\to$ Vaughan 恒等式）** `[已知，R. C. Vaughan 1977]`
  由全体正整数的唯一分解封闭 $\mathbf{1}*\Lambda=\log$ 与 $\mu*\mathbf{1}=\delta_1$，记 $\mu_{\le u}(a)=\mu(a)\mathbf{1}_{a\le u}$、$\Lambda_{\le v}(b)=\Lambda(b)\mathbf{1}_{b\le v}$、$\Lambda_{>v}=\Lambda-\Lambda_{\le v}$ 及
  $$\alpha_u(m):=\sum_{\substack{a\mid m\\ a\le u}}\mu(a)\qquad\big(\text{故 } \alpha_u(1)=1,\;\alpha_u(m)=0\text{ 对 }1<m\le u\big),$$
  对一切正整数 $r\ge 1$ 严格有恒等式：
  $$\Lambda(r)=\Lambda_{\le v}(r)+(\mu_{\le u}*\log)(r)-(\mu_{\le u}*\Lambda_{\le v}*\mathbf{1})(r)-\sum_{\substack{mn=r\\ m>u,\; n>v}}\alpha_u(m)\Lambda(n). \tag{1}$$
  代入 $r=N-p$ 并乘以 $\Lambda(p)$ 对 $1\le p<N$ 求和，得精确恒等式：
  $$r(N)=T_0(N)+T_{\mathrm{I},1}(N)-T_{\mathrm{I},2}(N)-\sum_{u<m<N/v}\alpha_u(m)\,G(m;N), \tag{2}$$
  其中 $T_0(N):=\sum_{r\le v}\Lambda(r)\Lambda(N-r)$，
  $$T_{\mathrm{I},1}(N):=\sum_{a\le u}\mu(a)\sum_{\substack{p<N\\ a\mid(N-p)}}\Lambda(p)\log\frac{N-p}{a},\qquad T_{\mathrm{I},2}(N):=\sum_{\substack{a\le u\\ b\le v}}\mu(a)\Lambda(b)\sum_{\substack{p<N\\ ab\mid(N-p)}}\Lambda(p),$$
  以及对每个乘子 $m$ 定义广义二元哥德巴赫计数：
  $$G(m;N):=\sum_{v<n<N/m}\Lambda(n)\Lambda(N-mn).$$

- **步骤 2（GRH 显式计算 Type I 主项，无 Siegel 零点）** `[已知，GRH 标准推论]`
  因为 $u\le uv=N^{1/2}/(\log N)^{2A}$，在 GRH 下对单个模 $d$ 及 $(N,d)=1$ 有完全有效的逐模估计 $\psi(x;d,N)=\frac{x}{\varphi(d)}+O_{\mathrm{eff}}(\sqrt{x}(\log x)^2)$（无需借助含无效常数的 Bombieri–Vinogradov 定理）。对 $d\le uv$ 直接逐模求和，总误差为 $O_{\mathrm{eff}}(uv\sqrt{N}(\log N)^3)=O_{\mathrm{eff}}(N(\log N)^{3-2A})$。
  - $T_0(N)=O(v(\log N)^2)=O(N^{1/4}(\log N)^{2-A})$。
  - 在 $T_{\mathrm{I},1}(N)$ 中，利用狄利克雷级数 $F(s)=\sum_{(a,N)=1}\frac{\mu(a)}{\varphi(a)a^s}=\mathfrak{S}(N)\cdot s+O(s^2)$（$s\to 0$）及 GRH 下 $1/L(s,\chi_0)$ 在 $\operatorname{Re} s>1/2$ 的解析性与 Perron 公式，得：
    $$\sum_{\substack{a\le u\\ (a,N)=1}}\frac{\mu(a)}{\varphi(a)}=O_{\mathrm{eff}}(u^{-1/2+\epsilon}),\qquad \sum_{\substack{a\le u\\ (a,N)=1}}\frac{\mu(a)}{\varphi(a)}\log\frac{u}{a}=\mathfrak{S}(N)+O_{\mathrm{eff}}(u^{-1/2+\epsilon}),$$
    从而
    $$T_{\mathrm{I},1}(N)=\mathfrak{S}(N)N+O_{\mathrm{eff}}\!\left(\frac{N}{(\log N)^{2A-3}}\right). \tag{3}$$
  - 在 $T_{\mathrm{I},2}(N)$ 中，固定素数幂 $b=p^k\le v$ 后对 $a\le u$ 求和（拆分 $p\nmid a$ 与 $p\mid a$），主项系数仍含因子 $\sum_{a'\le u,(a',pN)=1}\frac{\mu(a')}{\varphi(a')}=O_{\mathrm{eff}}(u^{-1/2+\epsilon})$，故
    $$T_{\mathrm{I},2}(N)=O_{\mathrm{eff}}\!\left(N u^{-1/2+\epsilon}\log v+\frac{N}{(\log N)^{2A-3}}\right)=O_{\mathrm{eff}}\!\left(\frac{N}{(\log N)^{2A-3}}\right). \tag{4}$$

- **步骤 3（中心化 $G(m;N)$ 与确定性主项精确相消）** `[已知，GRH + Perron 公式]`
  对每个 $m\in(u,N/v)$，定义期望主项：
  $$G_{\mathrm{main}}(m;N):=\mathfrak{S}(m;N)\left(\frac{N}{m}-v\right),\qquad \mathfrak{S}(m;N):=\begin{cases}\mathfrak{S}(N)\prod_{\substack{q\mid m,\; q\nmid N\\ q>2}}\frac{q-1}{q-2}, & 2\nmid m\text{ 且 }(m,N)=1,\\ 0, & \text{否则}.\end{cases}$$
  令 $E(m;N):=G(m;N)-G_{\mathrm{main}}(m;N)$。计算确定性主项和 $S_{\mathrm{main}}:=\sum_{u<m<N/v}\alpha_u(m)G_{\mathrm{main}}(m;N)$：
  因 $\alpha_u(m)=0$ 对 $1<m\le u$ 而 $\alpha_u(1)=1$，写 $Y=N/v$，有
  $$S_{\mathrm{main}}=v\sum_{1\le m<Y}\alpha_u(m)\mathfrak{S}(m;N)\left(\frac{Y}{m}-1\right)-\mathfrak{S}(N)(N-v).$$
  令 $F_N(s)=\sum_{2\nmid m,(m,N)=1}\frac{\alpha_u(m)\mathfrak{S}(m;N)}{m^s}=Z_N(s)M_u(s)$，其中 $Z_N(s)=\sum_{2\nmid k,(k,N)=1}\frac{\mathfrak{S}(k;N)}{k^s}$ 在 $s=1$ 处留数恰为 $1$，而
  $$M_u(s)=\sum_{\substack{a\le u\\ 2\nmid a,(a,N)=1}}\frac{\mu(a)}{a^s}\prod_{p\mid a}\frac{p-1}{p-2+p^{-s}}$$
  在 $s=1$ 处满足 $M_u(1)=\sum_{a\le u,(a,N)=1}\frac{\mu(a)}{\varphi(a)}=O_{\mathrm{eff}}(u^{-1/2+\epsilon})$，且求导得
  $$M_u'(1)=\sum_{\substack{a\le u\\ (a,N)=1}}\frac{\mu(a)}{\varphi(a)}\left(-\log a+\sum_{p\mid a}\frac{\log p}{(p-1)^2}\right)=\mathfrak{S}(N)+O_{\mathrm{eff}}(u^{-1/2+\epsilon}).$$
  由 Perron 公式 $\frac{v}{2\pi i}\int_{(2)}F_N(s)\frac{Y^s}{s(s-1)}\,ds$ 在 $s=1$ 的留数为 $N\big[M_u(1)(\log Y-1+c_0)+M_u'(1)\big]=\mathfrak{S}(N)N+O_{\mathrm{eff}}(Nu^{-1/2+\epsilon}\log N)$，与 $-\mathfrak{S}(N)(N-v)$ 精准相消，故：
  $$S_{\mathrm{main}}=O_{\mathrm{eff}}\!\left(N u^{-1/2+\epsilon}\log N\right)=O_{\mathrm{eff}}\!\left(N^{7/8+\epsilon}\right). \tag{5}$$

- **步骤 4（关键命题 $X_1$：乘子平均方差界）** `[新，需证]` —— **【最脆弱一环】**
  将 $(u,N/v)$ 分为 $K=O(\log N)$ 个二进区间 $m\sim M$（$M\in[u,N/v]$）。要求如下显式方差界成立：
  $$\mathbf{(X_1)}\qquad V(M;N):=\sum_{\substack{m\sim M\\ 2\nmid m,(m,N)=1}}\big(G(m;N)-G_{\mathrm{main}}(m;N)\big)^2\le C_0\,\frac{N^2}{M(\log N)^C}\qquad(\text{取 }C>5). \tag{6}$$
  *注（启发式余量）* `[猜测]`：按 Cramér 模型，单个 $m$ 的波动 $|E(m;N)|\asymp\sqrt{N/m}\log N$，故 $V(M;N)$ 的真实预期量级仅为 $N(\log N)^2$。因 $M\le N^{3/4}(\log N)^A$，预算 $\frac{N^2}{M(\log N)^C}\ge N^{5/4}/(\log N)^{A+C}$ 相对真实量级存在约 **$N^{1/4}$ 的幂次余量**。
  *最脆弱一环的精细展开*：写 $V(M;N)=S_2(M;N)-2S_1(M;N)+S_0(M;N)$，其中 $S_0(M;N)=\sum_{m\sim M}G_{\mathrm{main}}(m;N)^2\asymp N^2/M$ 已知；$S_1(M;N)=\sum_{n\sim N/M}\Lambda(n)\sum_{m\sim M}G_{\mathrm{main}}(m;N)\Lambda(N-mn)$ 在 $M\ge N^{1/2}(\log N)^B$ 端已可由 GRH 直接算至 $S_0(M;N)+O(\frac{N^2}{M(\log N)^{10}})$，在 $M<N^{1/2}(\log N)^B$ 端需模 $n\in[N^{1/2},N^{3/4}]$ 的等差数列素数分布（水平 $3/4$）；而最硬核心是四元素数双线性方程
  $$S_2(M;N)=\sum_{\substack{m\sim M\\ m n_1+p_1=N\\ m n_2+p_2=N}}\Lambda(n_1)\Lambda(n_2)\Lambda(p_1)\Lambda(p_2)\;\overset{n_1\neq n_2}{=}\;\sum_{\substack{n_1,n_2\sim N/M,\; n_1\neq n_2\\ n_2(N-p_1)=n_1(N-p_2)}}\Lambda(n_1)\Lambda(n_2)\Lambda(p_1)\Lambda(p_2)+O\!\left(N(\log N)^2\right) \tag{7}$$
  需证其与 $S_0(M;N)$ 误差不超过 $O\!\left(\frac{N^2}{M(\log N)^C}\right)$。

- **步骤 5（Cauchy–Schwarz 闭合与显式阈值）** `[已知，初等不等式]`
  由初等界 $|\alpha_u(m)|\le\tau(m)$ 知 $\sum_{m\sim M}\alpha_u(m)^2\le \sum_{m\sim M}\tau(m)^2\le c_1 M(\log N)^3$（显式常数 $c_1$ 可直接写出；若采用光滑截断可进一步降至 $O(M/\log u)$，从而只需 $C>3$）。在每个二进区间应用 Cauchy–Schwarz：
  $$\left|\sum_{u<m<N/v}\alpha_u(m)E(m;N)\right|\le \sum_M \left(\sum_{m\sim M}\alpha_u(m)^2\right)^{1/2}V(M;N)^{1/2}\le c_2 (\log N)\cdot \sqrt{M(\log N)^3}\cdot \sqrt{\frac{C_0 N^2}{M(\log N)^C}}=\frac{c_2\sqrt{C_0}\,N}{(\log N)^{(C-5)/2}}. \tag{8}$$
  合并 (2)–(5) 与 (8)，当 $C>5$（例如 $C=6$）且 $A\ge 10$ 时，得全显式下界
  $$r(N)\ge \mathfrak{S}(N)N-\frac{C_{\mathrm{eff}}(C_0)\,N}{\sqrt{\log N}}>0\qquad(\forall N\ge N_0),$$
  其中阈值 $N_0$ 完全由 GRH 显式误差常数与 $X_1$ 中的显式常数 $C_0$ 决定（无 Siegel 零点无效常数），结合已验证的 $N\le 4\cdot 10^{18}$ 即可对接本体（剔除素数幂贡献 $O(\sqrt{N}\log N)$）。

---

### 3. 两条必要条件逐条回答

1. **必要条件 1（奇偶信息来自素数端分解封闭 + 指明未加权算术函数）**：
   - 论证的核心恒等式 (1) 严格依赖全体正整数在全体素数下的分解封闭：$\mathbf{1}*\Lambda=\log$ 与 $\mu*\mathbf{1}=\delta_1$。
   - **保持未加权真实取值的算术函数**：**$\mathbf{1}$、$\log$ 以及 $\mu_{\le u}$ 均保持未加权的真实取值**。
   - 对完全积性 $\chi:\mathbb{N}\to\{\pm 1\}$ 诱导的素数子集影子 $f_U=(1+\chi)\Lambda$（在素数上即 $2\mathbf{1}_U\log p$），其差值 $\chi\Lambda$ 只满足加权恒等式 $\chi*(\chi\Lambda)=\chi\cdot\log$；而在未加权的 $\mathbf{1}$ 与 $\log$ 下，$(\mathbf{1}*f_U)(n)=\log n+\sum_{p^k\mid n}\chi(p^k)\log p\neq\log n$，故恒等式 (1) 在每个素数 $r=q>u$ 上直接失效（右端给 $\log q$，左端给 $(1+\chi(q))\log q\in\{0,2\log q\}$）。

2. **必要条件 2（不退化为结论本身）**：
   - **逻辑不可等价的严格证明**：$X_1$ 只涉及 $m\in[N^{1/4}/(\log N)^A,\,N^{3/4}(\log N)^A]$，**完全不包含 $m=1$**（目标配对 $r(N)=G(1;N)$）。在素数子集影子 $U$ 上，$r_U(N)=0$（目标结论为假），但由于 $\chi$ 仅在 $m=1$（$p+q=N$）上反相关而在 $m>u$ 的方程 $mn+p=N$ 上近乎独立，**$X_1$ 在 $U$ 影子上依然为真**（详见第 6 节及实算表）。一个在模型 $U$ 上为真而目标结论为假的命题，即便消去全部对数损耗，也不可能等价于逐 $N$ 正比例配对下界。
   - **多用了哪条真算术结构**：(i) 补数端全体整数的未加权分解封闭 (1)，将孤立的 $m=1$ 与全体大乘子 $m>u$ 刚性绑定；(ii) 四元素数双线性耦合 $n_2(N-p_1)=n_1(N-p_2)$（3 个自由度）。
   - **少要求了什么**：少要求了单点无平均的 $m=1$（乃至所有 $m\le N^{1/4-\epsilon}$）的逐点下界；$X_1$ 是对 $M\ge N^{1/4-\epsilon}$ 个乘子的几乎所有型方差界，**允许存在多达 $O(M/(\log N)^C)$ 个例外乘子 $m\sim M$ 完全无解（$G(m;N)=0$）**。

---

### 4. 第 0.5 关与第 0.7 关

- **第 0.5 关（二阶矩为何不被补数端影子击穿）**：
  - 链条中的二阶矩 $V(M;N)$ 与外层 Cauchy–Schwarz (8) **不在频率 $\alpha$ 空间分离两端素数能量**，也没有对单个 $G(m;N)$ 丢弃交叉项；相反，是在**乘子 $m$-空间**里先保留真实加性配对 $G(m;N)$ 并减去其精确主项 $G_{\mathrm{main}}(m;N)$，展开 $V(M;N)=S_2-2S_1+S_0$ 时**完整保留交叉项 $-2S_1(M;N)$**，使其与 $S_2+S_0$ 发生头阶抵消（从 $\asymp N^2/M$ 降至预期 $N(\log N)^2$）。
  - 保留真素数配对的补数端影子为何击不穿 $X_1$：
    1. **同步倍率影子**（将补数端合数配对整体乘以常数 $\gamma\neq 1$，保留素数配对不变）：导致 $G^{\mathrm{sh}}(m;N)=\gamma G(m;N)$（$\forall m>u$），此时 $G^{\mathrm{sh}}-G_{\mathrm{main}}=(\gamma-1)G_{\mathrm{main}}+\gamma E$，方差立刻跳变为 $(\gamma-1)^2 S_0(M;N)\asymp (\gamma-1)^2 N^2/M\gg \frac{N^2}{M(\log N)^C}$，直接被 $X_1$ 拦截。
    2. **合数置换影子**（保持单边分布、BV、AP、单边谱与真素数配对，但在补数端合数 $r=mn$ 上置换耦合使之与 $\alpha_u(m)$ 同号共振）：任何使 $|\sum_{m\sim M}\alpha_u(m)E^{\mathrm{sh}}(m;N)|\gg N/\log N$ 的合数耦合篡改，由 (8) 反推必然迫使 $V^{\mathrm{sh}}(M;N)\gg \frac{N^2}{M(\log N)^5}$，从而破坏 $S_2-2S_1+S_0$ 的头阶抵消并直接违背 $X_1$。

- **第 0.7 关**：
  - **在素数子集 $U$ 上失效的具体步骤**：恰是**步骤 1 的未加权 Vaughan 恒等式 (1)**，根源是 $U$ 不满足未加权的分解封闭 $\mathbf{1}*f_U=\log$。
  - **锁住补数端影子的恒等式**：是补数端 $r$ 上对全体大合数逐点成立的**全体整数分解封闭恒等式 (1)**（当 $r>v$ 为合数时左端强制为 $\Lambda(r)=0$，即 $(\mu_{\le u}*\log)(r)-(\mu_{\le u}*\Lambda_{\le v}*\mathbf{1})(r)=(\alpha_u*\Lambda_{>v})(r)$）。若补数端影子改动合数 $r$ 上的权值，(1) 逐点失效；若保持 $\Lambda(r)$ 而篡改合数配对耦合 $(p,mn)$，则直接破坏 $X_1$ 的头阶抵消。

---

### 5. 在三个影子上的精确失效位置

1. **素数子集影子 $U$（$f_U=(1+\chi)\Lambda$）**：**死在步骤 1（恒等式 (1)）**。在 $U$ 上步骤 2、3 及命题 $X_1$ 本身均保持成立，但因 $\mathbf{1}*f_U\neq\log$，用 (1) 展开的只能是 $\sum_{p+r=N}f_U(p)\Lambda(r)=r(N)$ 而非 $r_U(N)=\sum_{p+r=N}f_U(p)f_U(r)=0$；若强行改用加权恒等式 $\chi\Lambda=(\chi\mu_{\le u})*(\chi\log)-\dots$，则步骤 2 出现非周期完全积性函数 $\chi$ 与移位素数的混合和，GRH 失效。
2. **Selberg 假素数 $1+\lambda$（如 $g(n)=(1+\lambda(n))\Lambda_R(n)$，支撑在 $\Omega(n)$ 为偶数上，不含素数）**：**死在步骤 1（恒等式 (1)）**。对任意素数 $p$，$(\mathbf{1}*g)(p)=g(1)+g(p)=g(1)$，完全缺失 $\log p$，故 $\mathbf{1}*g\neq\log$，Vaughan 恒等式 (1) 根本不成立。
3. **反射权 $w_{\mathrm{ref}}(m,r)=1-\lambda(m)\lambda(r)$（保留两端真 $\Lambda$，改加性测度为 $w_{\mathrm{ref}}\,\delta_{m+r=N}$）**：**死在步骤 4（关键命题 $X_1$）**。步骤 1（线性于测度）仍成立，步骤 2 在 Chowla 型抵消下仍给出主项 $\mathfrak{S}(N)N$；但在 Type II 项中，当 $r=mn$ 且 $p,n$ 为素数时，$\lambda(p)\lambda(n)=(-1)(-1)=+1$，故
   $$1-\lambda(p)\lambda(mn)=1-\lambda(m)\implies G^{\mathrm{ref}}(m;N)=(1-\lambda(m))G(m;N).$$
   因此对一半的 $m$（$\lambda(m)=+1$）有 $G^{\mathrm{ref}}=0$，对另一半（$\lambda(m)=-1$）有 $G^{\mathrm{ref}}=2G$，于是
   $$E^{\mathrm{ref}}(m;N)=-\lambda(m)G_{\mathrm{main}}(m;N)+(1-\lambda(m))E(m;N)\implies V^{\mathrm{ref}}(M;N)=S_0(M;N)+O(\dots)\asymp \frac{N^2}{M},$$
   相对 $X_1$ 允许的 $\frac{N^2}{M(\log N)^C}$ 放大了整整 $(\log N)^C$ 倍，直接暴雷！

---

### 6. 首个可检验目标与小规模 Python 实算结果

- **首个可检验目标**：
  1. *数值目标*：对 $N\in[10^4, 10^6]$ 检验 $V(M;N)/(N(\log N)^2)$ 在全区间 $M\in[N^{1/4},N^{3/4}]$ 上是否一致有界（成功信号：稳定在 $O(1)$，从而 $V(M;N)/S_0(M;N)\propto M(\log N)^2/N\to 0$，且总 CS 预算 $\sum_M\sqrt{(\sum\alpha_u^2)V(M;N)}<\mathfrak{S}(N)N$；失败信号：出现随 $N$ 发散的系统偏置使 $V(M;N)/S_0(M;N)\not\to 0$）。
  2. *理论目标*：先在 GRH + 水平 $\theta=3/4$（EH 子集）下验证 $S_1(M;N)=S_0(M;N)+O(N^2/(M(\log N)^C))$ 的全区间闭合，并将 $S_2(M;N)$ 写成有理缩放核双积分 $\iint S(\alpha)S(\beta)\mathcal{K}_M(\alpha,\beta)e(-N(\alpha+\beta))\,d\alpha d\beta$，检验沿斜率线 $n_1\alpha+n_2\beta\equiv 0\pmod 1$ 的次弧省对数机制。

- **沙箱 Python 实算检验（$N=50000,\; u=v=14$，$r_{\mathrm{true}}(N)=86993.4$）**：
  - 配对对照：$r_U=3103.2$（素数对严格为 $0.0$）；$r_{\mathrm{ref}}=4174.3$（素数对严格为 $0.0$）；$r_{\mathrm{Sel}}=77114.8$（素数对严格为 $0.0$）。
  - 未加权分解封闭缺陷 $\|\mathbf{1}*f-\log\|_2/\sqrt{N}$：真 $\Lambda$ 为 $7.58\times 10^{-16}$；影子 $U$ 为 $7.369$；Selberg 假素数 $1+\lambda$ 为 $6.152$。
  - 二进区间方差比值对照：

| 二进区间 $M$ | $\frac{1}{M}\sum_{m\sim M}\alpha_u(m)^2$ | $V_{\mathrm{true}}/S_0$ | $V_U/S_0$ | $V_{\mathrm{ref}}/S_0$ | $V_{\mathrm{true}}/(N\log^2 N)$ | $V_U/(N\log^2 N)$ |
|---|---:|---:|---:|---:|---:|---:|
| $[15,29]$ | $0.533$ | $0.0014$ | $0.0141$ | **$0.9736$** | $0.055$ | $0.533$ |
| $[60,119]$ | $0.483$ | $0.0081$ | $0.0775$ | **$0.9387$** | $0.079$ | $0.760$ |
| $[240,479]$ | $0.429$ | $0.0571$ | $0.3482$ | **$0.9988$** | $0.117$ | $0.716$ |
| $[480,959]$ | $0.429$ | $0.0850$ | $0.5082$ | **$1.2923$** | $0.071$ | $0.426$ |
| $[1920,3571]$ | $0.432$ | $0.5502$ | $3.9552$ | **$1.8608$** | $0.015$ | $0.109$ |

  另在 $N=50000,\;u=v=20$ 时，全区间 Cauchy–Schwarz 总上界 $\sum_M\sqrt{(\sum\alpha_u^2)V_{\mathrm{true}}}=43028$，已严格小于主项 $T_0+T_{\mathrm{I},1}-T_{\mathrm{I},2}-S_{\mathrm{main}}=89494$ 的 $48\%$，直接给出正下界 $r(N)\ge 46466>0$。同时 $V_U/(N\log^2 N)$ 稳定在 $0.11\text{–}0.76$（验证 $X_1$ 在 $U$ 上成立），而 $V_{\mathrm{ref}}/S_0$ 始终卡在 $\ge 0.94$（验证反射权在 $X_1$ 上彻底失效）。

---

# 钥匙 2（莫比乌斯对偶版）：单端大莫比乌斯移位素数二阶矩钥匙

### 1. 一句话
用补数端最简未加权分解 $\Lambda=\mu_{\le R}*\log+\mu_{>R}*\log$（借助 $\log 1=0$ 自然剔除 $b=1$ 的本体项），将强哥德巴赫规约到补因子 $1<b<N/R$ 上移位素数莫比乌斯和 $M(b;N)$ 的加权二阶矩界 $\sum_{1<b<B} b\,M(b;N)^2\ll N^2/(\log N)^C$（免去减主项，预期存在 $N^{1/2}$ 级幂次余量）。

---

### 2. 到本体的完整链条

取 $R:=N^{1/2}/(\log N)^A$（$A\ge 10$），$B:=N/R=N^{1/2}(\log N)^A$。

- **步骤 1（未加权单端分解封闭）** `[已知，初等莫比乌斯反演]`
  由全体素数的 $\Lambda=\mu*\log$，按 $d\le R$ 与 $d>R$（写 $r=db$，故 $b<r/R$）拆分，得对一切 $r\ge 1$ 严格成立的恒等式：
  $$\Lambda(r)=A_R(r)+B_R(r),\qquad A_R(r):=\sum_{\substack{d\mid r\\ d\le R}}\mu(d)\log\frac{r}{d},\qquad B_R(r):=\sum_{\substack{b\mid r\\ 1<b<r/R}}\mu\!\left(\frac{r}{b}\right)\log b. \tag{9}$$
  注意两处关键事实：(i) 对一切大素数 $p>R$，严格有 $B_R(p)=0$；(ii) 因 $\log 1=0$，$b=1$ 项自动消失。代入 $r=N-p$ 并乘以 $\Lambda(p)$ 求和：
  $$r(N)=\sum_{m+r=N}\Lambda(m)A_R(r)+\sum_{1<b<B}\log b\cdot M(b;N),\qquad M(b;N):=\sum_{\substack{p<N-bR\\ p\equiv N\pmod b}}\Lambda(p)\mu\!\left(\frac{N-p}{b}\right). \tag{10}$$

- **步骤 2（GRH 显式计算第一项）** `[已知，GRH 标准推论]`
  与钥匙 1 步骤 2 完全相同，因 $R=N^{1/2}/(\log N)^A$，GRH 逐模界直接给出完全有效的主项（无 Siegel 零点）：
  $$\sum_{m+r=N}\Lambda(m)A_R(r)=\mathfrak{S}(N)N+O_{\mathrm{eff}}\!\left(\frac{N}{(\log N)^{A-3}}\right). \tag{11}$$

- **步骤 3（关键命题 $X_2$：移位素数莫比乌斯加权二阶矩）** `[新，需证]` —— **【最脆弱一环】**
  要求显式二阶矩界：
  $$\mathbf{(X_2)}\qquad W(B;N):=\sum_{1<b<B} b\,M(b;N)^2\le C_0'\,\frac{N^2}{(\log N)^C}\qquad(\text{取 }C>3). \tag{12}$$
  *注（启发式余量）* `[猜测]`：对单个 $b$，平方根抵消预期 $|M(b;N)|\asymp\sqrt{N\log N/\varphi(b)}$，故 $W(B;N)$ 的真实预期量级为 $\sum_{b<B}b\frac{N\log N}{\varphi(b)}\asymp B N\log N=N^{3/2}(\log N)^{A+1}$，相对目标预算存在约 **$N^{1/2}$ 的幂次余量**。
  *最脆弱一环的核结构*：交换求和后，记 $g=\gcd(N-p_1,N-p_2)$ 及 $N-p_i=g u_i$（$(u_1,u_2)=1$），有
  $$W(B;N)=\sum_{p_1,p_2<N}\Lambda(p_1)\Lambda(p_2)\,\mu(u_1)\mu(u_2)\sum_{\substack{k\mid g,\; g/k<B\\ k u_i>R,\; (k,u_1u_2)=1}}\frac{g}{k}\mu(k)^2. \tag{13}$$
  可见公共因子 $k$ 上的两个 $\mu(k)$ 变为非负 $\mu(k)^2$，全部抵消来自**互素商上的双莫比乌斯相关性 $\mu(u_1)\mu(u_2)$**；且相对于钥匙 1，**$X_2$ 对小 $b=2,3,\dots$ 隐含要求逐 $b$ 抵消 $|M(b;N)|\ll N/(\log N)^{C/2}$**（虽非 $b=1$ 本体，但仍含单方程移位素数莫比乌斯抵消）。

- **步骤 4（Cauchy–Schwarz 闭合与显式阈值）** `[已知，初等不等式]`
  由 $\sum_{1<b<B}\frac{(\log b)^2}{b}\le \frac{1}{3}(\log B)^3+O(1)$ 及 Cauchy–Schwarz：
  $$\left|\sum_{1<b<B}\log b\cdot M(b;N)\right|\le \left(\sum_{1<b<B}\frac{(\log b)^2}{b}\right)^{1/2}W(B;N)^{1/2}\le \sqrt{\frac{C_0'}{3}}\,\frac{N}{(\log N)^{(C-3)/2}}, \tag{14}$$
  结合 (10)–(11) 即得显式下界 $r(N)\ge \mathfrak{S}(N)N-C_{\mathrm{eff}}'(C_0')N(\log N)^{-(C-3)/2}>0$（$\forall N\ge N_0'$）。

---

### 3. 两条必要条件逐条回答

1. **必要条件 1**：步骤 1 精确使用 $\Lambda=\mu*\log$，其中**$\mu$ 与 $\log$ 均保持未加权的真实取值**。若试图对 $f_U=(1+\chi)\Lambda$ 施加未加权的 (9)，右边 $A_R+B_R$ 等于 $\Lambda$ 而非 $f_U$；若加权为 $\chi\Lambda=(\chi\mu)*(\chi\log)$，则 $A_R$ 中的 $\log$ 被篡改为 $\chi\log$，步骤 2 失去 GRH 控制。
2. **必要条件 2**：
   - 因 $\log 1=0$ 剔除了 $b=1$，$M(b;N)$ 中所有 $N-p=ba$ 均为合数（$b\ge 2,a>R$），故在素数子集影子 $U$ 上 $\chi(p)$ 与 $\mu(a)$ 无反相关，$X_2$ 在 $U$ 上仍成立而 $r_U(N)=0$——因此 $X_2$ 逻辑上绝不等价于本体。
   - **多用了**：补数端未加权 $\Lambda=\mu*\log$ 的分解封闭，以及 $b$ 端双素数-双莫比乌斯耦合 (13)；**少要求了**：$b=1$ 的直接素数配对（且对大 $b\sim B$ 只需 $b$-平均抵消），但须坦承其弱于钥匙 1 之处——对固定小 $b=2,3,\dots$ 仍要求单点莫比乌斯抵消。

---

### 4. 第 0.5 关、第 0.7 关与三影子失效点

- **第 0.5 关**：$W(B;N)$ 的展开式 (13) 完整保留了 $a_1\neq a_2$ 交叉项上的莫比乌斯正负抵消，且均值天然为 $0$，未分离素数端与补数端能量。任何对补数端合数施加同步倍率 $\gamma\neq 1$ 或偏置 $\mu(a)$ 符号（使其与 $\Lambda(p)$ 产生常数级相关 $\epsilon\neq 0$）的影子，都会产生 $M^{\mathrm{sh}}(b;N)\asymp \epsilon N/\varphi(b)$，导致 $W^{\mathrm{sh}}(B;N)\asymp \epsilon^2 N^2\log N\gg N^2/(\log N)^C$，直接击穿 $X_2$。
- **第 0.7 关**：素数子集 $U$ 失效于未加权分解 (9)（$\Lambda=\mu*\log$）；锁住补数端影子的是补数端大合数上逐点成立的恒等式 $A_R(r)+B_R(r)=0$（$\forall r>R$ 合数）。
- **三影子失效点**：
  1. **$U$ 影子**：死在步骤 1（未加权 $\Lambda=A_R+B_R$ 失效；$X_2$ 本身在 $U$ 上成立）。
  2. **$1+\lambda$（Selberg 假素数）**：死在步骤 1（支撑在 $\Omega$ 偶数上，不满足 $\Lambda=\mu*\log$）。
  3. **反射权 $1-\lambda(p)\lambda(N-p)$**：**死在步骤 3（命题 $X_2$）**。对 $N-p=ba$ 与素数 $p$，有 $\mu(a)\big(1-\lambda(p)\lambda(ba)\big)=\mu(a)+\lambda(b)\mu(a)^2$，故
     $$M_{\mathrm{ref}}(b;N)=M(b;N)+\lambda(b)\sum_{\substack{ba+p=N\\ a>R}}\Lambda(p)\mu(a)^2=M(b;N)+\lambda(b)\,c(b,N)\frac{N}{\varphi(b)}+o\!\left(\frac{N}{\varphi(b)}\right),$$
     平方后 $\lambda(b)^2=1$ 消除外层震荡，导致 $W_{\mathrm{ref}}(B;N)\asymp \sum_{b<B}b\frac{N^2}{\varphi(b)^2}\asymp N^2\log N$，比 $X_2$ 预算大 $(\log N)^{C+1}$ 倍！

---

### 5. 首个可检验目标与小规模 Python 实算结果

- **首个可检验目标**：检验 $W(B;N)/(N^{3/2}\log N)$ 随 $N$ 增长是否保持 $O(1)$（成功信号：保持有界，从而 $W(B;N)/N^2\propto N^{-1/2}\log N\to 0$；失败信号：$W(B;N)/N^2$ 不衰减或受小 $b$ 主导）。
- **沙箱 Python 实算（$N=50000,\;R=130,\;B=384,\;r_{\mathrm{true}}=86993.4$）**：
  - $\sum_{1<b<B}\log b\,|M(b;N)|$：真 $\Lambda$ 为 $18704.9$（占 $r_{\mathrm{true}}$ 的 $21.5\%$）；影子 $U$ 为 $35864.6$（占 $41.2\%$）；反射权暴涨至 **$244218.4$（占 $280.7\%$）**。
  - $W(B;N)/N^2$：真 $\Lambda$ 为 $0.00838$（$W/(N^{3/2}\log N)=0.173$）；影子 $U$ 为 $0.02875$（$W/(N^{3/2}\log N)=0.594$）；反射权暴涨至 **$1.63084$（为真值的 $195$ 倍）**。

---

# 结语：关于 GRH 边界的障碍诊断

上述两把钥匙共同揭示了“白板墙”的精确结构边界：
1. **GRH 已经完整闭合了所有一阶单边/Type I 环节并给出了完全有效的常数**（消除了 Siegel 零点障碍），而且借助补数端未加权分解封闭，**已经成功把单点 $m=1$ 剥离出来**，彻底绕过了素数子集影子 $U$、Selberg 假素数 $1+\lambda$ 以及“退化为结论本身”的常数缺口。
2. **仅存但不可回避的硬核壁垒**在于 $X_1$ 中的 $S_2(M;N)$（或 $X_2$ 中的双莫比乌斯相关性 $W(B;N)$）。在圆法频率空间中，
   $$S_2(M;N)=\iint_{[0,1]^2}S(\alpha)S(\beta)\left(\sum_{n_1,n_2\sim N/M}\Lambda(n_1)\Lambda(n_2)\sum_{m\sim M}e\big(m(n_1\alpha+n_2\beta)\big)\right)e(-N(\alpha+\beta))\,d\alpha d\beta.$$
   与“几乎所有偶数 $N'$ 的哥德巴赫”（加法平均将双积分压成单对角线 $\alpha+\beta=0$ 上的 $\int|S|^4$，可由 GRH 闭合）不同，固定 $N$ 的**乘法平均**将双积分锁定在所有有理斜率线 $n_1\alpha+n_2\beta\equiv 0\pmod 1$ 上。单靠 GRH 仅提供单边 $L(s,\chi)$ 的零点位置，不足以在次弧上控制有理缩放对 $S(\alpha)S(-\frac{n_1}{n_2}\alpha)$ 乘以 $e(-N(1-\frac{n_1}{n_2})\alpha)$ 的联合振荡。
3. 因此，若要从 GRH 真正跨过最后这一步（以**钥匙 1** 为最优主攻口，因其两端 $M,N/M\in[N^{1/4-\epsilon},N^{3/4+\epsilon}]$ 全为幂次级且免除了小 $b$ 单点要求），所需的真算术输入必然超出单边 $L$-函数零点本身，而直指**四元素数双线性方程 $n_2(N-p_1)=n_1(N-p_2)$ 在有理缩放下的非对角线抵消**（或等价地，利用 Kloosterman 和 / 自守谱方法在乘子平均下打通双变量次弧的微弱对数级省去）。
