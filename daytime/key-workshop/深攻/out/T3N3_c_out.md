### 起手结构诊断：为什么直接对 $\mathcal{A}_z$ 做和集 / 乘积集 / Freiman 必败？

记粗补数集 $\mathcal{A}_z := \{r \in (N/2, N) : N-r \in \mathcal{P},\ P^-(r)>z\}$（$z=\exp(0.35 L^{4/5})$），按符号分为 $\mathcal{A}_z^\pm := \{r \in \mathcal{A}_z : \mu(r)=\pm 1\}$。总规模 $|\mathcal{A}_z| \asymp \mathfrak{S}(N) N L^{-9/5}$，在全体 $z$-粗数 $\mathcal{R}_z$（规模 $\asymp N L^{-4/5}$）中密度为 $\asymp \mathfrak{S}(N) L^{-1}$。

**直接对集合 $\mathcal{A}_z$（或 $\mathcal{A}_z^+$）应用和集、乘积集或 Freiman 结构定理，不可能推出 $\mu$ 在 $\mathcal{A}_z$ 上的相消**，原因有三条（且已数值验证）：
1. **$\mathcal{A}_z^+$ 的现实存在性（反射权障碍）**：$\mathcal{A}_z^+$ 本身就是 $\mathcal{A}_z$ 中密度 $\approx 1/2$ 的子集（对应反射权 $1-\lambda(p)\lambda(N-p)=1+\lambda(N-p)$ 的粗支撑）。在 $N=5\times 10^5, z=23$ 的实测中（$|\mathcal{A}_z^+|=3009, |\mathcal{A}_z^-|=3356$），两者的归一化加法能量 $E_+(S)/(|S|^4/(N/2))$ 分别为 $4.2582$ 与 $4.2735$，加倍常数 $|\mathcal{A}_z^\pm+\mathcal{A}_z^\pm|/|\mathcal{A}_z^\pm|$ 为 $27.50$ 与 $24.71$，完全同构于随机半子集。任何只依赖集合密度、加法加倍或 Freiman 维数的不等式，都不可能区分密度 $1/2$ 与密度 $1/2+L^{-1/5}$。
2. **纯乘性能量过稀**：$\mathcal{A}_z$ 的非平凡乘性四元组 $r_1 r_2 = r_3 r_4$（写为 $r_1=ab, r_2=cd, r_3=ad, r_4=cb$，$a,c\sim A,\ b,d\sim B,\ AB\asymp N,\ z<A<N/z$）期望个数为
   $$E_\times^{\mathrm{nontriv}}(\mathcal{A}_z) \asymp \sum_{A\text{ 二进}} \left(\frac{A}{\log z}\right)^2\left(\frac{B}{\log z}\right)^2 L^{-4} \asymp \frac{N^2}{L^{31/5}} \ll |\mathcal{A}_z|^2 L^{-13/5}$$
   （$N=10^5, z=17$ 实测非平凡/对角比仅为 $0.00189$）。因此 $\mathcal{A}_z$ 自身没有足够的纯乘性碰撞来支撑乘性 Freiman/BSG。
3. **HA2 的精确模仿**：HA2 权 $a_r = V(z')^{-1}R_{z'}(N-r)(1+\mu(r)R_{z'}(r))$（$z'=\exp\sqrt{L}$）的粗支撑全落在 $\mathcal{R}_z^+$ 上；由基本引理（截断水平 $D=\exp(c\sqrt{L}\log L)$）加 GRH 下 $\mu$ 的指数和界 $\sup_\alpha|\sum_{k\le X}\mu(k)e(\alpha k)| \ll X^{3/4+\varepsilon}$，扰动项 $\delta_r = a_r - b_r$ 满足 $\|\widehat{\delta}\|_{L^\infty(\mathbb{T})} \ll N L^{-A}$，即 HA2 连加法傅里叶谱都保持至任意对数精度。

**结构结论**：要把加法组合（和集、乘积集、和积 / Freiman 逆结构）真正用进奇偶性壁垒，**不能**把 $\mathcal{A}_z$ 当成孤立点集，而必须通过真素数端 $m=N-r$ 的全域 $\Lambda=\mu*\log$ 将 $\mathcal{A}_z$ 展开为**带加法移位的乘积集** $N - U\cdot V$，再让 $m=uv$ 的乘性网格结构与 $r=N-m$ 上 $\mu(r)$ 的全域乘性同态正面碰撞。

下面只交这 **1 个最扎实的想法**。

---

## 想法一：全域 Vaughan 双线性化 + 移位乘积集 $N - U\cdot V$ 上的和积 / Freiman 逆结构阻断

### 1. 一句话
在素数端 $m=N-r$ 用全域 Vaughan 恒等式（借 GRH 扫清 Type I）把粗补数和 $B_{j,z}$ 精确化归为**移位乘积集** $N-U\cdot V$ 上的双线性符号和，再通过和积 / Freiman 逆刚性（以 $C_4$ 矩形能量 $\mathcal{E}_4$ 度量）证明全域乘性函数 $\mu$ 若在 $N-U\cdot V$ 上与双线性乘积相关，必虚饰（pretentious）于低导体特征，与 GRH 矛盾。

---

### 2. 入场表五项

1. **打哪个缺口（与 $D_z \le M/2$ 的蕴含方向）**
   - 直接打 $B_{j,z}$ 的主块（含首块 $j=0$，即 $B_{0,z}=\frac{1}{2}\sum_{r\in\mathcal{R}_z} w(N-r)\mu(r)$）以及一般块 $B_{j,z}$；若对所有 $j$ 与所有二进区间 $U,V\in[N^{1/5},N^{4/5}]$（$UV\asymp N$）有 $|S_{\mathrm{II},j}(U,V)| \ll M L^{-3-\varepsilon}$，则直接蕴含 $D_z = \sum_j |B_{j,z}| = o(M) \le M/2$（对更弱目标 $|\sum_j B_{j,z}| \le M/2$ 只需单个权重 $F_z(r)=\mu(r)H(r)R_z(r)$，少损失一个 $L$ 因子）。
   - **通过阴性检查**：全程无"标记 + 对未标记集取绝对值"操作；Vaughan 恒等式（素数端）与粗数 Heath-Brown 恒等式（Type I 端）均为有限精确恒等式，素数 $r=q\in\mathcal{A}_z$ 与所有合数粗补数被整体计入，无未标记尾巴。

2. **奇偶性信息从哪来（具体数学对象，及为何不被 HA2 保留）**
   - **三元耦合对象**：
     1. 素数端真 $\Lambda = \mu * \log$ 的**全域 Vaughan 双线性分解**（把 $N-p$ 的单变量点集改写为张量积网格 $(u,v)\mapsto N-uv$）；
     2. 补数端 $\mu$ 在 $\mathcal{R}_z$ 上的**全域乘性同态**（使 $r_1 r_2=r_3 r_4$ 与 $2$-点线性化 $\lambda(N-uv_1)\lambda(N-uv_2)=\lambda(v_1)\lambda(v_2)\lambda(v_1(N-uv_2))\lambda(v_1(N-uv_2)+(v_2-v_1)N)$ 精确成立）；
     3. **GRH 给出的粗数 $\mu 1_z$ 超多项式非虚饰性**（对所有 $q\le N$ 与特征 $\chi\pmod q$，沿最优等高线 $\sigma = 1 - \frac{\frac{1}{5}\log L}{\log z}$ 得到 $\ll X\exp(-c L^{1/5}\log L)$ 的相消）。
   - **为何 HA2 不保留**：HA2 中 $a_{N-m} = V(z')^{-1}R_{z'}(m)(1+\mu(N-m)R_{z'}(N-m))$ 把 $m$ 与 $N-m$ **非张量地耦合在一起**。对 $m$ 单独不存在 Vaughan 双线性分解 $\Lambda = \text{Type I} + \text{Type II}$；即便对 $R_{z'}(m)$ 做筛展开，外层仍乘着 $(1+\mu(N-m)R_{z'}(N-m))$，使 $\sum a_{N-m}\mu(N-m)$ 无法化归为 $\sum_{u,v}\alpha_u\beta_v F_z(N-uv)$。反过来，若对 $r$ 端做 Heath-Brown 双线性化 $\sum \alpha_u\beta_v a_{uv}$，HA2 中 $\mu(uv)R_{z'}(uv)=\mu(u)R_{z'}(u)\cdot\mu(v)R_{z'}(v)$ 恰好可乘分离，导致失效——因此**必须在 $m=N-r$ 端而非 $r$ 端做双线性化**。

3. **六块试金石各在哪一步失效**（对应下方论证骨架步骤）：
   - **U 模型**：失效于 **第 1 步**。$w_U(m)=2\cdot\mathbf{1}_U(m)\log m$ 是经反射反关联抽取的素数子集，不满足 $\Lambda=\mu*\log$，无法化为 Type I + Type II 移位乘积和。
   - **Selberg 假素数 $1+\lambda$**（以 $(1+\lambda(r))H(r)$ 替代 $(1-\mu(r))H(r)$，即把 $r$ 端符号 $\mu(r)$ 换为 $+1$）：第 1–4 步均可通过（$+1$ 是平凡乘性函数，其移位乘积矩形能量 $\mathcal{E}_4=+1$，逆定理正确输出"虚饰于主特征 $\chi_0$"），精确失效于 **第 5 步**（GRH 非虚饰性对平凡特征 $1$ 不成立）。（注：若仅将 $1+\lambda$ 放在 $m$ 端而保留 $r$ 端真 $\mu$，则 $\sum(1+\lambda(m))\mathbf{1}_{\mathcal{P}}(N-m)\sim M$ 本身非零、$B_{0,z}$ 确实应相消，不构成反例。）
   - **反射权 $1-\lambda(m)\lambda(N-m)$**：失效于 **第 1 步**。权函数耦合 $m$ 与 $N-m$，非 $m$ 的单变量函数，不具 Vaughan 双线性分解。
   - **双端着色影子**：失效于 **第 1 步**（$w_U$ 无 Vaughan 分解）；且若仅替换 $r$ 端 $\mu\mapsto\nu_c$ 而保留真 $\Lambda(m)$，则 $p\in U$ 与 $p\notin U$ 在真 $\Lambda$ 下配平相消，不再产生 $D'\ge 3M/4$。
   - **星形加权模型**：失效于 **第 1 步**。沿 $p+kq=N$ 按乘性符号偏置后的素数权 $w_{\mathrm{star}}(m)$ 破坏了 $\Lambda=\mu*\log$ 的全局分解；另外若采用弱目标 $|\sum_j B_{j,z}|\le M/2$，也不依赖分块绝对值上界 $D_z$。
   - **零素数影子 HA2**：失效于 **第 1 步**。$a_{N-m}$ 耦合了 $\mu(N-m)R_{z'}(N-m)$，不满足真 $\Lambda$ 的全域 Vaughan 恒等式（实测 $N=2\times 10^5, z=13$：真素数 $B_{0,z}/M=-0.0320$，Vaughan Type I$/M=-0.0210$，Type II$/M=-0.0106$；HA2 则给出 $B_{0,z}^{\mathrm{HA2}}/M=+0.9050$）。

4. **阳性对照（能重现哪个已知结果）**
   - **有限域与复合模环上的双线性移位乘积特征和（Bourgain 2005；Bourgain–Glibichuk–Konyagin 2006；Bourgain–Garaev 2009）**：将 $\mathbb{Z}$ 上的 $\mu$ 替换为 $\mathbb{F}_q^\times$（或 $(\mathbb{Z}/q\mathbb{Z})^\times$）上的非平凡乘性特征 $\chi$。对任意 $N\in\mathbb{F}_q^\times$ 及 $|A|,|B|\ge q^\delta$，通过 $k$ 重 Cauchy–Schwarz + Balog–Szemerédi–Gowers + Freiman 定理 + 有限域和积定理，可证
     $$\left|\sum_{u\in A}\sum_{v\in B}\alpha_u\beta_v\chi(N-uv)\right| \ll |A||B| q^{-c(\delta)}。$$
     在复合环 $\mathbb{Z}/q\mathbb{Z}$ 中，近似子环恰对应理想 $d\mid q$，且 $d\mid N$ 时 $N-uv\equiv -uv\pmod d$ 退化为秩 1 乘积——这与本方案第 4 步"非相消 $\Rightarrow$ 虚饰于与 $N$ 相关的低导体特征"结构完全一一对应。

5. **首个可检验目标（成功与失败信号，对照值）**
   - **检验对象**：对平衡双线性盒 $u\sim U, v\sim V$（$U,V\in[N^{1/4},N^{1/2}],\ UV < N/2$），定义移位乘积矩阵 $M_{u,v}(f):=f(N-uv)R_z(N-uv)$ 的归一化**$C_4$ 矩形能量**（即 $(M^*M)^2$ 去掉对角后的归一化迹）：
     $$\mathcal{E}_4(f;U,V) := \frac{\sum_{u_1\ne u_2\sim U}\sum_{v_1\ne v_2\sim V} \prod_{a,b\in\{1,2\}} f(N-u_a v_b)R_z(N-u_a v_b)}{\sum_{u_1\ne u_2\sim U}\sum_{v_1\ne v_2\sim V} \prod_{a,b\in\{1,2\}} R_z(N-u_a v_b)}。$$
     由两次 Cauchy–Schwarz（见骨架第 3 步），对首块 $B_{0,z}$ 有
     $$|S_{\mathrm{II},0}(U,V)| \ll N L^{6/5} |\mathcal{E}_4(\mu;U,V)|^{1/4} + O(N^{1-\eta/4})$$
     （若用截断 Möbius 的 $L^2$ 界 $\sum_{u\sim U}\alpha_u^2 \ll U L$，因子 $L^{6/5}$ 可降至 $L^{1/5}$）。
   - **本文小规模数值对照值**（沙箱实测）：
     - $N=2\times 10^5,\ z=19,\ U,V\in[180,300)$（分母 $=426{,}792$ 个粗移位乘积矩形）：
       - 真 $\mu\cdot R_z$：$\mathcal{E}_4 = +0.00371$
       - 随机 $\pm 1\cdot R_z$（零对照）：$\mathcal{E}_4 = +0.00253$
       - Selberg $+1\cdot R_z$：$\mathcal{E}_4 = +1.00000$
       - 虚饰特征 $\chi_5$（$5\mid N$，秩 1 阳对照）：$\mathcal{E}_4 = +1.00000$
       - 小导体特征 $\chi_7$（$7\nmid N$，秩 $\le 7$ 阳对照）：$\mathcal{E}_4 = +0.12937$（理论 $\approx 1/7$）
     - $N=5\times 10^5,\ z=23,\ U,V\in[300,480)$（分母 $=1{,}839{,}516$ 个矩形）：
       - 真 $\mu\cdot R_z$：$\mathcal{E}_4 = +0.00143$（平方根噪声量级 $\approx 1/\sqrt{1.84\times 10^6}=0.00074$）
       - 随机 $\pm 1\cdot R_z$：$\mathcal{E}_4 = -0.00366$
       - 虚饰特征 $\chi_5$（$5\mid N$）：$\mathcal{E}_4 = +1.00000$；$\chi_7$（$7\nmid N$）：$\mathcal{E}_4 = +0.15205$
   - **首个理论可检验子目标**：证明对 $f(r)=\mu(r)R_z(r)$ 与任意 $U,V\asymp N^{1/2}$，存在非平凡上界 $|\mathcal{E}_4(\mu;U,V)| = o(1)$（先不要求 $L^{-17}$，哪怕 $L^{-c}$）；或等价地，证明对任意**全局乘性** $f:\mathcal{R}_z\to\{\pm 1\}$，若 $|\mathcal{E}_4(f;U,V)|\ge \eta > 0$，则 $f$ 在短尺度上与某个低导体特征 $\chi\pmod q$（$q\le \eta^{-O(1)}$）相关。
   - **成功 / 失败信号**：
     - 成功信号：能在 $f$ 为周期特征 $\chi\pmod q$（大素数 $q\asymp N^{1/2}$）与无周期粗数乘性函数之间建立统一的**加乘能量递推**（把 $4$-点移位乘积矩形 $(N-r_{11})(N-r_{22})=(N-r_{12})(N-r_{21})$ 与乘性关系 $r_1 r_2=r_3 r_4$ 耦合），压低 $|\mathcal{E}_4|$ 到 $o(1)$。
     - 失败信号：若一切组合递推最终都等价于要求对固定 $N$ 先证明无权重的 2-点粗数 Chowla 平均 $\sum_{v_1\ne v_2}\sum_u \mu(N-uv_1)\mu(N-uv_2)R_z(\cdots)$，而无法利用 $v_1,v_2$ 的双变量求和与 $f$ 的全域乘性产生额外相消，则该路与固定平移 Chowla 同难度而受阻。

---

### 3. 论证骨架（6 步）

- **第 1 步 `[已知，Vaughan 1977]`（素数端全域双线性化）**：
  在 $B_{j,z} = \sum_{m<N/2} w(m) F_{j,z}(N-m)$（其中 $F_{0,z}(r)=\frac{1}{2}\mu(r)R_z(r)$，$F_{j,z}(r)=\mu(r)H_j(r)R_z(r)$）中，用 $\Lambda(m)$ 替代 $w(m)$（高次素数幂误差 $O(N^{1/2}L)$），取 $U_0=V_0=N^{1/5}$ 做 Vaughan 分解：
  $$B_{j,z} = \mathrm{Type\ I}_{j,z}(d \le N^{2/5}) - \sum_{\substack{U,V \in [N^{1/5},N^{4/5}] \\ UV \asymp N\text{ 二进}}} S_{\mathrm{II},j}(U,V) + O(N^{1/2}L),$$
  其中 $S_{\mathrm{II},j}(U,V) = \sum_{u\sim U}\sum_{v\sim V} \alpha_u \beta_v F_{j,z}(N-uv)$，$\alpha_u = \sum_{d\mid u, d\le N^{1/5}}\mu(d)$，$\beta_v = \Lambda(v)$。

- **第 2 步 `[已知 + 常规推论，GRH + Heath-Brown 1982 + Bombieri–Vinogradov]`（粗数 Type I 的超多项式控制）**：
  对 $D_z(s,\chi) = \sum_{P^-(r)>z}\mu(r)\chi(r)r^{-s} = L(s,\chi)^{-1}\prod_{p\le z}(1-\chi(p)p^{-s})^{-1}$，取最优等高线 $\sigma = 1-\delta$，$\delta = \frac{\frac{1}{5}\log L}{\log z} = \frac{\log L}{1.75 L^{4/5}}$（记 $y=\delta\log z = \frac{1}{5}\log L$）：
  1. 截断欧拉积上界：$\log|\prod_{p\le z}(1-\chi(p)p^{-s})^{-1}| \le \sum_{p\le z} p^{-\sigma}+O(1) \ll \frac{e^y}{y} + \log L = \frac{5 L^{1/5}}{\log L} + O(\log L)$；
  2. GRH 下（Montgomery–Vaughan 第 13 章）：对 $q(|t|+2)\le N^2$，$\log|L(\sigma+it,\chi)^{-1}| \ll \log\log(q(|t|+2)) = O(\log L)$；
  3. 衰减主因子：$X^{-\delta} = \exp(-\frac{\log X}{1.75 L^{4/5}}\log L) = \exp(-c L^{1/5}\log L)$，压倒 $O(L^{1/5}/\log L)$。
  故对所有 $q\le N$ 与特征 $\chi\pmod q$ 有粗数 Siegel–Walfisz 界 $\sum_{r\le X, P^-(r)>z}\mu(r)\chi(r) \ll X\exp(-c' L^{1/5}\log L)$。结合 $\mathcal{R}_z$ 上的有限精确 Heath-Brown 恒等式（$J=3$，将 $\mu 1_z$ 写为 $1_z$ 与 $\mu_{\le X^{1/3}}1_z$ 的有限卷积，无未标记尾巴）和大筛法，对所有 $d\le N^{2/5}$ 得 $|\mathrm{Type\ I}_{j,z}| \ll N L^{-A}$（$\forall A>0$）。

- **第 3 步 `[已知，Cauchy–Schwarz + 完全乘性线性化]`（向移位乘积 $C_4$ 能量与 2-点相关约化）**：
  以 $j=0$ 为例（一般 $j$ 只需用 Mellin 变换分离光滑截断 $f(\log d/\log(db))$ 后把 $d\sim 2^j$ 固定或纳入外层求和）。对 $S_{\mathrm{II},0}(U,V)$ 先对 $u$ 用 Cauchy–Schwarz 消去 $\alpha_u$，再对 $(v_1,v_2)$ 用 Cauchy–Schwarz 消去 $\beta_v$：
  $$|S_{\mathrm{II},0}(U,V)|^4 \le \left(\sum_{u\sim U}|\alpha_u|^2\right)^2 \left(\sum_{v\sim V}|\beta_v|^2\right)^2 \sum_{v_1,v_2\sim V}\left(\sum_{u\sim U} F_{0,z}(N-uv_1)F_{0,z}(N-uv_2)\right)^2。$$
  对角项 $v_1=v_2$ 与 $u_1=u_2$ 贡献分别为 $O(N^4 V^{-1} L^{O(1)})$ 与 $O(N^4 U^{-1} L^{O(1)})$，因 $U,V\ge N^{1/5}$ 而具**幂次节省** $O(N^{1-1/20})$。非对角项即为移位乘积 $C_4$ 能量：
  $$|S_{\mathrm{II},0}(U,V)| \ll N L^{6/5}|\mathcal{E}_4(\mu;U,V)|^{1/4} + O(N^{19/20})。$$
  同时，在 2-点内和中利用 $\mu=\lambda$（粗数上除 $O(N/z)$ 平方项外精确）与恒等式 $v_2(N-uv_1)-v_1(N-uv_2)=(v_2-v_1)N$，有精确乘性线性化
  $$\mu(N-uv_1)\mu(N-uv_2) = \lambda(v_1)\lambda(v_2)\cdot \lambda\!\bigl(v_1(N-uv_2)\bigr)\lambda\!\bigl(v_1(N-uv_2)+(v_2-v_1)N\bigr),$$
  而 $C_4$ 能量中的四个粗数 $r_{ab}=N-u_a v_b$ 满足移位乘积交叉比关系 $(N-r_{11})(N-r_{22})=(N-r_{12})(N-r_{21})$。

- **第 4 步 `[新，需证 / 猜测 —— 全链最脆弱的一步]`（移位乘积集上的和积 / Freiman 逆定理）**：
  **核心猜测（全域乘性函数的移位乘积逆定理）**：设 $f:\mathcal{R}_z\to\{\pm 1\}$ 是无平方因子 $z$-粗数上的乘性函数。若存在 $U,V\in[N^{1/5},N^{4/5}]$（$UV\asymp N$）使得 $|\mathcal{E}_4(f;U,V)| \ge \eta$（或更高矩 $\mathrm{Tr}((M^*M)^k)$ 相对随机基线超出 $\eta$），其中 $\eta \ge L^{-C_0}$（$C_0 \approx 18$），则 $N - U\cdot V$ 上的加乘刚性（即 $f(r)$ 的乘性同态结构与 $N-r=uv$ 的双线性乘性网格在加法移位 $N$ 下不可兼容，类比 Bourgain–Katz–Tao / Bourgain–Garaev 在 $\mathbb{Z}/q\mathbb{Z}$ 中由 BSG + Freiman 导出的近似子环分类）迫使 $f$ 必为**虚饰的**：存在导体 $q \le \eta^{-O(1)}$ 的 Dirichlet 特征 $\chi\pmod q$ 与 $|t|\le \eta^{-O(1)}$，使
  $$\left|\sum_{r\in\mathcal{R}_z} f(r)\overline{\chi}(r) r^{-it}\right| \gg \eta^{O(1)} |\mathcal{R}_z|。$$
  - **为什么这一步最脆弱**：在有限域 $\mathbb{F}_q$ 上，Bourgain 的证明在 $k$ 重 Cauchy–Schwarz 后得到 $\sum_{v}\chi(\prod_{i=1}^{2k}(N-u_i v))$，最后依赖**曲线上的 Weil 界**（函数域 RH）来排除非退化多元组，再靠 BSG + Freiman + 和积定理归类退化多元组；而在 $\mathbb{Z}$ 上，$\mu$ 没有有限周期 $q$，对应的内和是**固定 $N$ 下的平均 $2k$-点粗数 Chowla 和** $\sum_{v\sim V}\lambda(\prod_{i=1}^{2k}(N-u_i v))\prod R_z(N-u_i v)$，目前没有无条件的替代 Weil 界，也尚无把 $\mathbb{Z}$ 上无周期乘性函数直接输入 BSG/Freiman 的成熟框架。

- **第 5 步 `[已知，由第 2 步 GRH 推得]`（非虚饰性矛盾）**：
  对 $f=\mu$，由第 2 步的 GRH 最优等高线估计算法（对 $r^{-it}$ 只需将等高线平移 $s\mapsto s+it$，对 $|t|\le N$ 同样有效），对所有 $q\le N$、所有 $\chi\pmod q$ 与 $|t|\le N$ 均有
  $$\left|\sum_{r\in\mathcal{R}_z} \mu(r)\overline{\chi}(r) r^{-it}\right| \ll N\exp(-c' L^{1/5}\log L) \ll L^{-C_1}|\mathcal{R}_z| \qquad (\forall C_1>0),$$
  与第 4 步结论矛盾！因此必有 $|\mathcal{E}_4(\mu;U,V)| < L^{-C_0}$。

- **第 6 步 `[已知，直接汇总]`（闭合 $D_z \le M/2$）**：
  将 $|\mathcal{E}_4(\mu;U,V)| \le L^{-17-\varepsilon}$ 代入第 3 步得 $|S_{\mathrm{II},0}(U,V)| \ll N L^{-3.05} \ll M L^{-2.05}$；对 $O(L^2)$ 个二进盒 $(U,V)$ 求和得 $|B_{0,z}| \ll M L^{-0.05} = o(M)$。对一般块 $B_{j,z}$（$O(L)$ 个块），将 $C_0$ 提高到 $21+\varepsilon$（或对弱目标 $|\sum_j B_{j,z}|$ 保持 $C_0=17+\varepsilon$），即得 $D_z = o(M) \le M/2$。

---

### 4. 离目标多远（用参数说）

- **已完全闭合的参数段**：
  - Type I 模数 $d\le N^{2/5}$：在 GRH 下已拿到超多项式节省 $\exp(-c' L^{1/5}\log L)$，远超所需的 $L^{-1}$。
  - 双线性对角线（$u_1=u_2$ 或 $v_1=v_2$）：已有幂次节省 $N^{-1/20}$，完全无障碍。
  - 若把 $F_{j,z}$ 中的 $\mu$ 换成周期特征 $\chi\pmod q$（大素数 $q\in[N^\varepsilon, N^{1-\varepsilon}]$）：Bourgain–Garaev 和积方法已能给出幂次节省 $|\mathcal{E}_4| \ll q^{-c}$，远超所需的 $L^{-17}$。
- **真正剩下的精确缺口（全集中在第 4 步）**：
  - 对首块 $B_{0,z}$：需证 $|\mathcal{E}_4(\mu;U,V)| \ll L^{-16.8-\varepsilon}$（用 $\sum\alpha_u^2\ll UL$ 可放宽至 $L^{-12.8-\varepsilon}$）；
  - 对全部块 $D_z = \sum_j |B_{j,z}|$：需证对 $F_{j,z}$ 有 $|\mathcal{E}_4| \ll L^{-20.8-\varepsilon}$（用弱目标 $|\sum_j B_{j,z}|$ 则仍是 $L^{-16.8-\varepsilon}$）；
  - **当前已知边界**：对无周期的真 $\mu$ 在固定 $N$ 下的移位乘积矩形能量 $|\mathcal{E}_4(\mu;U,V)|$，目前连**定性的 $o(1)$** 都尚未证明（已有的平均 Chowla 结果如 Matomäki–Radziwiłł–Tao 2015 或 Tao 2016 熵递减法，分别依赖小素数分解或对 $N$ 的对数平均，均不能直接落到"固定 $N$ + 粗数 $P^->z$"）。也就是说，参数差距在数量级上看起来只是多对数 $L^{-17}$（远小于随机真值 $N^{-1}L^{8/5}$），但本质上是从"$O(1)$ 平凡界"跨越到"任何 $o(1)$"的定性壁垒——即把有限域和积逆定理的 Weil 步替换为 $\mathbb{Z}$ 上固定移位乘积的非虚饰性传递机制。

---

### 覆盖说明

- **本文现算并核验的内容**：
  - GRH 下粗数 Dirichlet 级数 $D_z(s,\chi)=L(s,\chi)^{-1}\prod_{p\le z}(1-\chi(p)p^{-s})^{-1}$ 在等高线 $\sigma = 1 - \frac{\log L}{1.75 L^{4/5}}$ 上的精确平衡与 $\exp(-c' L^{1/5}\log L)$ 节省；
  - $\mathcal{R}_z$ 上有限精确 Heath-Brown 恒等式（无未标记尾巴）；
  - Vaughan 双线性化后两次 Cauchy–Schwarz 的精确对数指数（$L^{6/5}|\mathcal{E}_4|^{1/4}$ 及 $L^{-16.8-\varepsilon}$ 阈值）；
  - HA2 扰动项 $\delta_r$ 在基本引理 + GRH 下的傅里叶 $L^\infty$ 界；
  - 在当前工作区 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_885db70dc54b45c88a0a05aa386dea37/run.py) 中沙箱实测的 $N=10^5, 2\times 10^5, 5\times 10^5$ 全部数值（$B_{0,z}/M$、HA2、反射权、Vaughan Type I/II 精确拆分、$\mathcal{A}_z^\pm$ 加法与乘性能量、以及 $\mathcal{E}_4$ 的 5 组对照值）。
- **凭记忆引用、未逐页翻阅原文核对的文献**：
  - Vaughan (1977) 恒等式、Heath-Brown (1982) 恒等式、Bombieri–Vinogradov 定理与 Montgomery–Vaughan《Multiplicative Number Theory I》第 13 章中 GRH 下 $\log|L(\sigma+it,\chi)^{-1}|$ 的界、Baker–Harman (1996) 关于 GRH 下 $\sup_\alpha|\sum \mu(n)e(\alpha n)|\ll X^{3/4+\varepsilon}$；
  - Bourgain (2005) / Bourgain–Glibichuk–Konyagin (2006) / Bourgain–Garaev (2009) 关于有限域与模环上双线性移位乘积特征和与和积/BSG/Freiman 逆结构的结果；
  - Matomäki–Radziwiłł–Tao (2015) 平均 Chowla 定理、Tao (2016) 熵递减法、以及 Dress–Iwaniec–Tenenbaum (1983) 关于截断 Möbius 平方均值 $O(UL)$ 的界。
- 任务书提及的 Lü–Wang–Wu / Lichtman / Aquila 预印本及任务书自带节点均仅按任务书给定结论引用，未作额外查证。
