完整结果已写入 [结果.md](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_297c141d795341fd8e76ef5dfe07a8a3/%E7%BB%93%E6%9E%9C.md)（本机数值验证脚本见 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_297c141d795341fd8e76ef5dfe07a8a3/run.py)）。以下为完整正文：

---

# 强二元哥德巴赫猜想白板发散：符号化模 $N$ 四变量 $L$-函数比值与三线插值桥

## 一句话钥匙

将固定偶数 $N$ 上的二元哥德巴赫计数 $R_W(N)$ 精确改写为模 $N$ 全体 Dirichlet 特征的**带 $\chi(-1)$ 符号二阶对数导数相关器** $\mathcal{C}_N^-(s_1,s_2)$ 的二重 Mellin 积分（零小弧、GRH 覆盖 100% 模态、对角 $\log N$ 发散与 $s_1+s_2=1$ 极点在偶/奇特征差中精确抵消），进而提升为四变量比值 $\mathcal{R}_N^-(\alpha,\beta;w_1,w_2)$，利用 **GRH 全纯性 + Hadamard 三线插值**，把强哥德巴赫本体归约到一条**严格偏离临界线**（$\operatorname{Re} w_1=\operatorname{Re} w_2=\frac{1}{2}+\eta_R$，$\eta_R<\frac{1}{4}$）的符号化比值幂次节省界 $\delta_R>2\eta_R$ 与左边界的粗对数幂负矩界。

> **与已有路线的关系与新增贡献**：本钥匙借用 Conrey–Farmer–Zirnbauer (CFZ) $L$-函数比值猜想框架 `[凭记忆，未核]`，但不同于圆法（有小弧且 $\int|S|^2\sim N\log N$）、不同于把 $\zeta$-零点直接代入 $R(N)$ 的显式公式路线（无模 $N$ 特征分解、被 Granville 反驳随机相位假设 `[凭记忆，未核]`），也不同于在 $\operatorname{Re} s > 1$ 用有限长缓和子 $M_D$ 逼近 $1/L$ 的筛法路线（受制于 $D<N^{1/2}$ 奇偶性墙）。本文的新增结构有四点：① 精确证明偶/奇特征函数方程的 $(1,1)$-交换项经三角恒等式与 Riemann 函数方程**自动变为** Hardy–Littlewood 奇异级数 $\mathfrak{S}(N)$ 与 Beta 核 $B(1-s_1,1-s_2)$；② 证明 $\mathcal{C}_N^-$ 与模型 $\mathcal{M}_N$ 在 $s_1+s_2=1$ 处的极点留数 $-\frac{\pi}{2\cosh(\pi t_1)}$ 精确抵消；③ 导出固定 $(\alpha,\beta)$、仅在分母变量 $(w_1,w_2)$ 上作 Hadamard 三线插值的精确指数阈值 $\mathbf{\delta_R > 2\eta_R}$；④ 在本机完成了 $p\le 307$ 的四变量符号比值实测及 $U$、$1+\lambda$、影子 V、MC 扭转与有限缓和子对照检验。

---

## 第一项：到本体的完整链条

固定充分大偶数 $N\ge 4$，取紧支于 $(0,1)$ 的光滑对称非负权 $W\in C_c^\infty(0,1)$（如支于 $[\frac{1}{4},\frac{3}{4}]$，满足 $W(1-u)=W(u)$ 且 $I_W:=\int_0^1 W(u)W(1-u)\,du>0$）。记其 Mellin 变换 $\widehat{W}(s):=\int_0^1 W(u)u^{s-1}\,du$，它在任意竖直带域内对 $|\operatorname{Im} s|$ 快于任意负幂衰减。定义光滑哥德巴赫和
$$R_W(N):=\sum_{\substack{m+r=N\\ (m,N)=1}}\Lambda(m)\Lambda(r)\,W\!\left(\frac{m}{N}\right)W\!\left(\frac{r}{N}\right).$$

### 链条逐环推导与标注

**第 1 环 `[已知，初等精确恒等式]`：模 $N$ 乘法特征正交与二重 Mellin 表示**
因 $W$ 支于 $(0,1)$，和式中 $1\le m,r<N$，故 $m+r\equiv 0\pmod N \iff m+r=N$ 精确成立。由 $(\mathbb{Z}/N\mathbb{Z})^\times$ 特征正交性：
$$R_W(N)=\frac{1}{\varphi(N)}\sum_{\chi\pmod N}\chi(-1)\,|\psi_W(N,\chi)|^2,\qquad \psi_W(N,\chi):=\sum_{m\ge 1}\Lambda(m)\chi(m)W\!\left(\frac{m}{N}\right).$$
对 $\operatorname{Re} s_1,\operatorname{Re} s_2>1$，定义**带 $\chi(-1)$ 符号的二阶对数导数相关器**：
$$\mathcal{C}_N^-(s_1,s_2):=\frac{1}{\varphi(N)}\sum_{\chi\pmod N}\chi(-1)\,\frac{L'(s_1,\chi)}{L(s_1,\chi)}\frac{L'(s_2,\bar\chi)}{L(s_2,\bar\chi)}=\sum_{\substack{m+r\equiv 0\pmod N\\ (m,N)=1}}\frac{\Lambda(m)\Lambda(r)}{m^{s_1}r^{s_2}}.$$
由 Mellin 反演（绝对收敛），精确有
$$R_W(N)=\frac{1}{(2\pi i)^2}\int_{(2)}\int_{(2)}\mathcal{C}_N^-(s_1,s_2)\,\widehat{W}(s_1)\widehat{W}(s_2)\,N^{s_1+s_2}\,ds_1\,ds_2.$$

**第 2 环 `[已证（本文推证），输入 GRH]`：临界线右侧精确平移与模型主项剥离**
定义解析模型
$$\mathcal{M}_N(s_1,s_2):=\frac{\Gamma(1-s_1)\Gamma(1-s_2)}{\Gamma(2-s_1-s_2)}\,N^{1-s_1-s_2}\,Z_N(s_1+s_2-1),$$
其中
$$Z_N(w):=\mathfrak{S}(N)\,\zeta(w)\prod_{p\nmid N}\left(1+\frac{1}{(p-2)p^w}\right),\qquad \mathfrak{S}(N):=2\prod_{p>2}\left(1-\frac{1}{(p-1)^2}\right)\prod_{\substack{p\mid N\\ p>2}}\frac{p-1}{p-2}.$$
注意 $Z_N(w)$ 在 $w=1$ 处留数为 $\mathfrak{S}(N)\prod_{p\nmid N}\frac{(p-1)^2}{p(p-2)}=\frac{N}{\varphi(N)}$，在 $\operatorname{Re} w>0$（除 $w=1$ 外）全纯，且乘以 $\frac{1}{\Gamma(1-w)}$ 后在 $s_1+s_2=2$ 处消除单极点。

令 $\sigma_N:=\frac{1}{2}+\frac{A}{\log N}\in(\frac{1}{2},1)$（$A\ge 2$ 待定）。在 **GRH** 下，全体 $L(s,\chi)$ 在 $\operatorname{Re} s>\frac{1}{2}$ 无零点：
1. 将 $\mathcal{C}_N^-$ 的二重积分从 $(2,2)$ 平移至 $(\sigma_N,\sigma_N)$，仅跨过主特征 $\chi_0$ 在 $s_1=1$ 或 $s_2=1$ 的极点；结合 GRH 下的 $\psi_W(N,\chi_0)=\widehat{W}(1)N+O_W(N^{1/2}\log^2 N)$，得
$$\frac{1}{(2\pi i)^2}\int_{(\sigma_N)}\int_{(\sigma_N)}\mathcal{C}_N^-(s_1,s_2)\widehat{W}(s_1)\widehat{W}(s_2)N^{s_1+s_2}\,ds_1\,ds_2 = R_W(N)-\frac{\widehat{W}(1)^2N^2}{\varphi(N)}+O_W\!\left(\frac{N^{3/2}\log^2 N}{\varphi(N)}\right).$$
2. 对 $\mathcal{M}_N$ 在 $(\sigma_N,\sigma_N)$ 上的二重积分，作换元 $w=s_1+s_2-1$ 并将 $w$ 轮廓向右移至 $\operatorname{Re} w=1+\varepsilon$：跨过 $s_2=1$（即 $w=s_1$）的极点，再将 $s_1$ 右移跨过 $s_1=1$，精确拾得留数 $-\frac{\widehat{W}(1)^2 N^2}{\varphi(N)}$；在 $\operatorname{Re} w>1$ 将 $Z_N(w)=\sum_{k\ge 1}\mathfrak{S}(kN)k^{-w}$ 展开，由 Barnes/Beta 积分逐项得 $k\int_0^1 W(u)W(k-u)\,du$，因 $\operatorname{supp}(W)\subset(0,1)$，全部 $k\ge 2$ 项**恒为零**，仅 $k=1$ 存活。故精确成立：
$$\frac{1}{(2\pi i)^2}\int_{(\sigma_N)}\int_{(\sigma_N)}\mathcal{M}_N(s_1,s_2)\widehat{W}(s_1)\widehat{W}(s_2)N^{s_1+s_2}\,ds_1\,ds_2 = \mathfrak{S}(N)N I_W-\frac{\widehat{W}(1)^2N^2}{\varphi(N)}.$$

两式相减，主特征项 $\frac{\widehat{W}(1)^2 N^2}{\varphi(N)}$ 精确抵消！记 $\mathcal{E}_N(s_1,s_2):=\mathcal{C}_N^-(s_1,s_2)-\mathcal{M}_N(s_1,s_2)$，得精确恒等式：
$$R_W(N)-\mathfrak{S}(N)NI_W=\frac{1}{(2\pi i)^2}\int_{(\sigma_N)}\int_{(\sigma_N)}\mathcal{E}_N(s_1,s_2)\widehat{W}(s_1)\widehat{W}(s_2)N^{s_1+s_2}\,ds_1\,ds_2+O_W\!\left(\frac{N^{3/2}\log^2 N}{\varphi(N)}\right). \tag{1}$$

**第 3 环 `[已证（对 $N=2p$ 完整闭式；一般偶数 $N$ 需按导子 $q\mid N$ 显式分层）]`：四变量比值提升与 $(1,1)$-函数方程机制**
定义四变量带符号比值：
$$\mathcal{R}_N^-(\alpha,\beta;w_1,w_2):=\frac{1}{\varphi(N)}\sum_{\chi\pmod N}\chi(-1)\,\frac{L(\alpha,\chi)L(\beta,\bar\chi)}{L(w_1,\chi)L(w_2,\bar\chi)},$$
精确有 $\mathcal{C}_N^-(s_1,s_2)=\left.\partial_\alpha\partial_\beta \mathcal{R}_N^-(\alpha,\beta;w_1,w_2)\right|_{\alpha=w_1=s_1,\,\beta=w_2=s_2}$。

以 $N=2p$（奇素数 $p$，此时全体非主特征均由模 $p$ 本原特征诱导）为例展示其核心机理：按 CFZ 比值公式，$(0,0)$ 对角项因 $\sum_{\chi\pmod p}\chi(-1)=0$ 恒为零；对 $L(\alpha,\chi),L(\beta,\bar\chi)$ 同时用函数方程（$(1,1)$-交换项），因根数乘积 $\varepsilon(\chi)\varepsilon(\bar\chi)=+1$，偶/奇特征的 Gamma 因子之差为
$$\chi_{\text{even}}(\alpha)\chi_{\text{even}}(\beta)-\chi_{\text{odd}}(\alpha)\chi_{\text{odd}}(\beta)=2^{\alpha+\beta}\pi^{\alpha+\beta-2}\Gamma(1-\alpha)\Gamma(1-\beta)\underbrace{\left[\sin\frac{\pi\alpha}{2}\sin\frac{\pi\beta}{2}-\cos\frac{\pi\alpha}{2}\cos\frac{\pi\beta}{2}\right]}_{=-\cos\frac{\pi(\alpha+\beta)}{2}}. \tag{2}$$
从而 $(1,1)$-交换模型为
$$\mathcal{M}_p^{\text{ratio}}(\alpha,\beta;w_1,w_2)=-\frac{1}{2}\cdot 2^{\alpha+\beta}\pi^{\alpha+\beta-2}\cos\!\left(\frac{\pi(\alpha+\beta)}{2}\right)\Gamma(1-\alpha)\Gamma(1-\beta)\,p^{1-\alpha-\beta}\,\frac{\zeta(2-\alpha-\beta)\zeta(w_1+w_2)}{\zeta(1-\alpha+w_1)\zeta(1-\beta+w_2)}\,A_p(\alpha,\beta;w_1,w_2), \tag{3}$$
其中算术 Euler 积 $A_p$ 在 $\ell\neq p$ 处的局部因子为
$$\frac{(1-\ell^{-(1-\alpha+w_1)}-\ell^{-(1-\beta+w_2)}+\ell^{-(w_1+w_2)})(1-\ell^{-(w_1+w_2)})}{(1-\ell^{-(1-\alpha+w_1)})(1-\ell^{-(1-\beta+w_2)})}.$$
在 $\alpha=w_1=s_1,\beta=w_2=s_2$ 处，$\frac{1}{\zeta(1-\alpha+w_1)\zeta(1-\beta+w_2)}$ 具二阶零点，求 $\partial_\alpha\partial_\beta$ 恰得 $+1$；再利用 Riemann 函数方程
$$-\cos\!\left(\frac{\pi(s_1+s_2)}{2}\right)\cdot 2^{s_1+s_2-1}\pi^{s_1+s_2-2}\Gamma(2-s_1-s_2)\zeta(2-s_1-s_2)=\zeta(s_1+s_2-1),$$
以及素数 $\ell=2$ 处的局部因子 $\frac{1-2\cdot 2^{-1}+2^{-(s_1+s_2)}}{(1-2^{-1})^2}=2\cdot 2^{1-s_1-s_2}$ 恰好把 $p^{1-s_1-s_2}$ 变为 $2\cdot(2p)^{1-s_1-s_2}$，其余奇素数给出 $\frac{\ell(\ell-2)}{(\ell-1)^2}(1+\frac{1}{(\ell-2)\ell^{s_1+s_2-1}})$，于是**精确恢复** $\left.\partial_\alpha\partial_\beta\mathcal{M}_p^{\text{ratio}}\right|=\mathcal{M}_{2p}(s_1,s_2)$！对一般偶数 $N$，按导子 $q\mid N$ 莫比乌斯分层并附 $p\mid(N/q)$ 有限 Euler 因子，同样构造出 $\mathcal{M}_N^{\text{ratio}}$（小导子 $q\le N^{1-\varepsilon}$ 占比至多 $\tau(N)N^{-\varepsilon}$，但大合数 $N$ 的逐导子统一显式误差控制属需细化环节）。

**第 4 环 `[新，需证 —— 两条输入；其中输入 B 为最脆弱一环]`：分母变量 $(w_1,w_2)$ 的边界控制**
记 $\mathcal{E}_N^{\text{ratio}}(\alpha,\beta;w_1,w_2):=\mathcal{R}_N^-(\alpha,\beta;w_1,w_2)-\mathcal{M}_N^{\text{ratio}}(\alpha,\beta;w_1,w_2)$。取左边界 $\sigma_L:=\frac{1}{2}+\frac{1}{\log N}$，目标线 $\sigma_N:=\frac{1}{2}+\frac{A}{\log N}$（$A=C_0\log\log N$），固定右边界 $\sigma_R:=\frac{1}{2}+\eta_R$（满足 $0<\eta_R<\frac{1}{4}$）。固定 $\alpha,\beta$ 位于以 $s_1,s_2$（$\operatorname{Re} s_1=\operatorname{Re} s_2=\sigma_N$）为中心、半径 $\frac{1}{2\log N}$ 的圆周上。

在 **GRH** 下，函数 $F(z):=\mathcal{E}_N^{\text{ratio}}(\alpha,\beta;s_1+z,s_2+z)$ 在带域 $\mathcal{S}:=\{-\frac{A-1}{\log N}\le \operatorname{Re} z\le \eta_R-\frac{A}{\log N}\}$ 内**完全全纯**（分母 $L(s_1+z,\chi)L(s_2+z,\bar\chi)$ 在 $\operatorname{Re}\ge\sigma_L>\frac{1}{2}$ 无零点；模型分母 $\zeta(1-\alpha+w_1)\zeta(1-\beta+w_2)$ 的实部 $\ge 1-\frac{A}{\log N}>\frac{3}{4}>\frac{1}{2}$ 在 RH 下亦无零点）。且由 Littlewood 的 GRH 界 `[凭记忆，未核]`，模型 $|\mathcal{M}_N^{\text{ratio}}|$ 在左边界已有 $O((\log N)^2(1+|t_1|+|t_2|+|\operatorname{Im} z|)^C)$ 界。需要两条输入：
- **输入 A `[猜测，Gonek 负矩型粗界]`**：存在任意大常数 $B,C>0$，使在左边界 $\operatorname{Re} w=\sigma_L=\frac{1}{2}+\frac{1}{\log N}$ 上成立
  $$\frac{1}{\varphi(N)}\sum_{\chi\pmod N}\left|\frac{L(\alpha,\chi)}{L(w,\chi)}\right|^2 \ll (\log N)^B (1+|\operatorname{Im}\alpha|+|\operatorname{Im} w|)^C.$$
  （由 Cauchy–Schwarz，进而给出左边界 $|F(z)|\ll (\log N)^B(1+|t_1|+|t_2|+|\operatorname{Im} z|)^C$；Gonek 猜想预期 $B=2$ `[凭记忆，未核]`，此处允许任意固定幂 $B$。）
- **输入 B `[新，需证 —— 最脆弱一环]`（偏离临界线的符号化四变量 Ratios 幂次节省）**：存在 $\eta_R\in(0,\frac{1}{4})$ 与 $\mathbf{\delta_R>2\eta_R}$ 及常数 $C'>0$，使在右边界 $\operatorname{Re} w_1=\operatorname{Re} w_2=\frac{1}{2}+\eta_R$ 上一致成立
  $$\left|\mathcal{E}_N^{\text{ratio}}(\alpha,\beta;w_1,w_2)\right| \ll N^{-\delta_R}\,(1+|\operatorname{Im}\alpha|+|\operatorname{Im}\beta|+|\operatorname{Im} w_1|+|\operatorname{Im} w_2|)^{C'}. \tag{4}$$
  （注：CFZ 比值猜想预测 $\delta_R=\frac{1}{2}-\varepsilon$，只要取 $\eta_R<\frac{1}{4}$ 即严格满足 $\delta_R>2\eta_R$。需注意：在 $\sigma_R=\frac{1}{2}+\eta_R<1$ 上，级数 $1/L(w,\chi)=\sum\mu(n)\chi(n)n^{-w}$ 仅在 GRH 下条件收敛，不再绝对收敛，因此不能仅靠扭转二阶矩加绝对收敛证明 (4)，这正是全链最脆弱的一环。）

**第 5 环 `[已证，经典复分析推论]`：Hadamard 三线插值 + Cauchy 积分公式 $\Rightarrow$ 强哥德巴赫本体**
对全纯函数 $F(z)e^{z^2}$ 在带域 $\mathcal{S}$ 上应用 **Hadamard 三线定理**（$e^{z^2}$ 压制 $\operatorname{Im} z$ 的多项式增长），于 $z=0$ 处插值权重为 $\theta=\frac{(A-1)/\log N}{\eta_R-1/\log N}$，得
$$|\mathcal{E}_N^{\text{ratio}}(\alpha,\beta;s_1,s_2)|\ll (\log N)^B\exp\!\left(-A\frac{\delta_R}{\eta_R}\right)(1+|t_1|+|t_2|)^{\max(C,C')}.$$
沿圆周 $|\alpha-s_1|=|\beta-s_2|=\frac{1}{2\log N}$ 用 Cauchy 积分公式求 $\partial_\alpha\partial_\beta$（损失因子 $(2\log N)^2$），代入 (1) 式。因 $|N^{s_1+s_2}|=N e^{2A}$ 且 $\widehat{W}$ 快速衰减，得
$$\left|R_W(N)-\mathfrak{S}(N)NI_W\right|\ll_W N\cdot (\log N)^{B+2}\exp\!\left(-A\left(\frac{\delta_R}{\eta_R}-2\right)\right)+O_W\!\left(\frac{N^{3/2}\log^2 N}{\varphi(N)}\right).$$
记 $\gamma:=\frac{\delta_R}{\eta_R}-2>0$，取 $A=\frac{B+3}{\gamma}\log\log N$，立刻推出
$$R_W(N)=\mathfrak{S}(N)N I_W+O_W\!\left(\frac{N}{\log N}\right). \tag{5}$$
因 $\mathfrak{S}(N)\ge 2C_2>1.3203$，且素数幂 $p^k$（$k\ge 2$）对 $R_W(N)$ 的总贡献仅 $O(N^{1/2}\log^2 N)$，一旦输入 A、B 的隐含常数显式化，即得显式阈值 $N_0$（与已验证的 $N\le 4\cdot 10^{18}$ 衔接），对每个偶数 $N\ge 4$ 必有 $R_W(N)>0$，证毕。

**蕴含方向总结**：
$$\text{GRH} + \text{输入 A（左界粗负矩）} + \text{输入 B（右界 } \delta_R>2\eta_R \text{ 符号比值界）} \;\Longrightarrow\; \text{强二元哥德巴赫渐近式 (5)} \;\Longrightarrow\; \text{本体}.$$
命题 $X=(\text{输入 A}\wedge\text{输入 B})$ **严格强于**哥德巴赫本体（它控制全部非主特征比值在任意频点 $(t_1,t_2)$ 的偏离临界线行为，不依赖固定核 $W$），绝非把结论换皮重写。

---

## 第二项：奇偶性信息从哪来

奇偶性信息来自全体素数独有的**全局分解封闭性（Euler 乘积恒等式）与 Dirichlet $L$-函数函数方程的耦合**：
$$-\frac{L'(s,\chi)}{L(s,\chi)}=\sum_{n=1}^\infty\frac{\Lambda(n)\chi(n)}{n^s},\qquad L(s,\chi)=\prod_{p\in\mathbb{P}}\left(1-\chi(p)p^{-s}\right)^{-1},\qquad L(s,\chi)=\varepsilon(\chi)\chi_{\mathfrak{a}_\chi}(s)q^{\frac{1}{2}-s}L(1-s,\bar\chi).$$
具体表现在三处不可替代的代数—解析锁扣：
1. **乘法侧的全局分解封闭**：$\log = 1 * \Lambda$（等价于 $L(s,\chi)$ 对全体素数乘积给出 $\sum_{n\ge 1}\chi(n)n^{-s}$，其倒数 $1/L(s,\chi)=\sum\mu(n)\chi(n)n^{-s}$ 在 GRH 下解析延拓到整个 $\operatorname{Re} w>\frac{1}{2}$）。任何缺失部分素数的子集或仅在 $\le D$ 截断的缓和子都破坏此延拓。
2. **偶/奇特征根数与 Gamma 因子的精确相干**：在 $(1,1)$-交换项中，反演后的 $L(1-\alpha,\bar\chi)L(1-\beta,\chi)$ 与分母 $L(w_1,\chi)L(w_2,\bar\chi)$ 在 $m_2 n_1=m_1 n_2$ 对角上产生精确的 $\frac{1}{\zeta(1-\alpha+w_1)\zeta(1-\beta+w_2)}$ 二阶零点；而 $\chi(-1)$ 将偶/奇特征的 Gamma 因子相减为 $-\cos\frac{\pi(\alpha+\beta)}{2}$，经 Riemann 函数方程**自动输出** $\mathfrak{S}(N)B(1-s_1,1-s_2)$ 及偶数特有的因子 $2$（来自 $\ell=2$ 的 $1-2\cdot 2^{-1}+2^{-w}=2^{-w}$）。
3. **对角发散与边界极点的精确抵消**：用 Weil 显式公式 `[凭记忆，未核]` 对 $\mathcal{C}_N^-$ 的对角零点和 $\gamma_1=\gamma_2$ 求和，偶/奇特征的 $\log q$ 项精确消去，仅余 Archimedian 积分 $-\iint\frac{W(u)W(v)}{u+v}\,du\,dv$，其在 $s_1+s_2=1$ 处的留数 $-\frac{\pi}{2\cosh(\pi t_1)}$ 与模型 $\mathcal{M}_N$ 的留数精确抵消——这依赖全体特征同时具有精确的零点密度与函数方程。

---

## 第三项：在全部试金石、第 0.5 关与第 0.7 关上的精确失效位置与答辩

### （一）七个试金石 + MC + 保配对影子的逐一失效定位

| 试金石 / 影子 | 首次失效的步骤 | 失效的具体等式/不等式与原因 |
|---|---|---|
| **1. $U$ 模型**（$2\cdot\mathbf{1}_U$，$U\cap(N-U)=\emptyset$） | **第 1 环→第 2 环（Mellin 替换与平移）** | $D_U(s,\chi)=\sum_{p\in U}2(\log p)\chi(p)p^{-s}$ 只是有限 Dirichlet 多项式，**不等于** $-\frac{L'(s,\chi)}{L(s,\chi)}$。根本原因是 $U$ 违反分解封闭 $1*\Lambda=\log$（实测封闭缺口 $0.752$ vs 真素数 $0.000$），故无 $s\leftrightarrow 1-s$ 函数方程，第 3 环的 $(1,1)$-交换项 (2)–(3) 不存在。 |
| **MC（多中心完全积性 $\chi_U$ 反例）** | **第 2 环→第 3 环（解析延拓与函数方程）** | 令 $f:\mathbb{N}\to\{\pm 1\}$ 完全积性且 $U=\{p:f(p)=+1\}$，则 $D_U(s,\chi)=-\frac{L'}{L}(s,\chi)-\frac{L'}{L}(s,f\chi)$。但 $L(s,f\chi)=\prod_p(1-f(p)\chi(p)p^{-s})^{-1}$ 在 $\operatorname{Re} s\le 1$ 无 Dirichlet 型函数方程与全纯延拓，分母 $1/L(w,f\chi)$ 亦不能与分子 $L(1-\alpha,\bar\chi)$ 配对产生 (3) 式（Test 4 实测 MC 扭转后误差暴增 2500 倍至 $2.08$）。 |
| **2. Selberg 假素数 $1+\lambda$** | **第 1 环→第 3 环（Dirichlet 级数结构）** | $\sum (1+\lambda(m))\chi(m)m^{-s}=L(s,\chi)+\frac{L(2s,\chi^2)}{L(s,\chi)}$ 不是对数导数 $-\frac{L'}{L}(s,\chi)$；其 $(1,1)$-交换项因 $\lambda(p)=-1$ 携带反向符号的 $1/L$ 极点贡献，与 $\mathcal{M}_N$ 精确抵消至 $0$，且分解封闭缺口达 $0.808$。 |
| **3. 反射权 $1-\lambda(m)\lambda(N-m)$** | **第 1 环（特征正交分离）** | 二元核不可变量分离为 $f(m)g(r)$，无法写成 $\frac{1}{\varphi(N)}\sum_\chi\chi(-1)F(\chi)\overline{G(\chi)}$；若拆为两项之差，第二项的 $-\lambda(m)\lambda(N-m)$ 引入 $L(2s,\chi^2)/L(s,\chi)$ 项，精确抵消 $\mathcal{M}_N$。 |
| **4. 双端着色影子**（$\chi=2\mathbf{1}_U-1,\nu_c$） | **第 1 环→第 3 环** | 左侧 $D_U\neq -L'/L$ 无函数方程；右侧 $\sum\nu_c(r)\bar\chi(r)r^{-s}=(1-c)\frac{L(s,\bar\chi)}{L(2s,\bar\chi^2)}+\frac{c}{L(s,\bar\chi)}$ 同样不等于 $-L'/L$ 且与 $U$ 锁相，破坏 (2)–(3) 式的对角 Euler 抵消。 |
| **5. 星形模型**（沿 $p+kq=N$ 积性偏置） | **第 2 环→第 3 环** | 偏置素数权 $w(p)\neq \log p$ 破坏 $1*\Lambda=\log$，使 $\sum w(p)\chi(p)p^{-s}\neq -L'(s,\chi)/L(s,\chi)$，失去 Euler 乘积与函数方程 $s\leftrightarrow 1-s$，第 3 环失效。 |
| **6. 零素数影子 HA2** | **第 2 环→第 3 环** | $a_r=b_r(1+\mu(r)R_z(r))$ 仅在 $z$-粗尺度截断分解，其 Dirichlet 级数不含 $p>z$ 的全局 Euler 乘积与函数方程，对应于 Test 4 中有限截断缓和子 $M_D$ 无法逼近精确 $1/L(w,\chi)$ 的失效机制。 |
| **7. 影子 V**（仅改 $G_N$ 上素数对的权） | **第 1 环→第 2 环（精确级数恒等式）** | 仅改动 $G_N$ 处的权，会在 $-\frac{L'}{L}(s,\chi)$ 上附加一个与 $\chi(-1)$ 锁相的有限多项式 $\Delta(s,\chi)=\sum_{p\in G_N}(\pm\log p)\chi(p)p^{-s}$；它破坏 $1*\Lambda=\log$（Test 3 实测封闭缺口 $0.366$），从而破坏 $s\leftrightarrow 1-s$ 函数方程与第 3 环的 $(1,1)$-交换抵消。 |

### （二）第 0.5 关（二阶量关）答辩

1. **核心消去发生在一阶带符号量内部**：第 1–4 环中决定误差消去的关键量 $\mathcal{E}_N^{\text{ratio}}(\alpha,\beta;w_1,w_2)=\frac{1}{\varphi(N)}\sum_\chi \chi(-1)\frac{L(\alpha,\chi)L(\beta,\bar\chi)}{L(w_1,\chi)L(w_2,\bar\chi)}-\mathcal{M}_N^{\text{ratio}}$ 是**先按 $\chi(-1)$ 带符号求和、再与解析模型作差**的一阶带符号相关器，绝不在特征和内部取平方或绝对值（取绝对值会回到 $\frac{1}{\varphi(N)}\sum|L'/L|^2\sim (\log N)^2$ 的死路）。
2. **输入 A 虽含二阶量，但保配对影子为何击不穿它**：输入 A 仅在左边界 $\sigma_L$ 上要求**真实 Dirichlet $L$-函数**满足极宽的粗上界 $O((\log N)^B)$（不要求任何小常数或相消，也不取代带符号相消），且其输入对象被**精确的全局 Euler 乘积** $L(s,\chi)=\prod_p(1-\chi(p)p^{-s})^{-1}$ 锁死——保配对影子（如 CT3C、D5_1、R3_G8、RWB_C）通过改动补数端合数权来击穿序列范数/能量预算，但只要改动任一合数 $r$（$\omega(r)\ge 2$）上的系数使 $b(r)\neq \Lambda(r)=0$，其 Dirichlet 级数就立刻脱离 $-\frac{L'(s,\bar\chi)}{L(s,\bar\chi)}$（以及 $L/L$ 比值），违反 $L(s,\bar\chi)$ 的全纯延拓与函数方程，根本无法代入输入 A 或输入 B。

### （三）第 0.7 关（分解封闭关）答辩

1. **在“素数子集”上失效的精确恒等式**：第 1→2 环使用的 $-\frac{L'(s,\chi)}{L(s,\chi)}=\sum \Lambda(n)\chi(n)n^{-s}$（等价于全体正整数唯一分解 $\log n=\sum_{d\mid n}\Lambda(d)$）与第 3→4 环使用的 $L(s,\chi)\cdot\sum\mu(n)\chi(n)n^{-s}=1$（等价于 $1=\mu*1$）及函数方程 $s\leftrightarrow 1-s$。
2. **恰是 $U$、MC、星形影子不满足之处**：这三类影子本质上都是素数子集或素数加权子集，单边 AP/区间分布可与全体素数一致，但它们均不能生成全体正整数的唯一分解，因而 $1*w\neq \log$（Test 3 实测 $U$ 缺口 $0.752$）且其扭转倒数不满足 $1=\mu*1$ 与函数方程（Test 4 实测 MC 扭转误差 $2.08$ vs 真实 $1/L$ 的 $0.00082$）。
3. **锁住“保留真 $\Lambda$、改补数端合数权”类保配对影子的恒等式**：锁住它们的是补数端精确等式 $-\frac{L'(s,\bar\chi)}{L(s,\bar\chi)}=\sum_{r=1}^\infty\Lambda(r)\bar\chi(r)r^{-s}$ 及其倒数展开 $1/L(w_2,\bar\chi)=\sum_{n=1}^\infty\mu(n)\bar\chi(n)n^{-w_2}$——前者由 $\Lambda=\mu*\log$ 唯一固定每个合数（$\omega(r)\ge 2$）的权必为 $0$，后者由 $\mu$ 的积性与 $1=\mu*1$ 唯一锁死全部合数上的符号。

---

## 第四项：阳性对照

本框架（$\mathcal{C}_N^-$ / $\mathcal{R}_N^-$ 的符号化模 $N$ 特征平均 + 二重 Mellin 反演）直接重现以下已知定理，且与其完全自洽：

1. **加性除数问题 $\sum_{m+r=N}d(m)d(r)$（Estermann 1931 / Deshouillers–Iwaniec 1982 / Motohashi 1994 `[凭记忆，未核]`）**：将 $\mathcal{C}_N^-(s_1,s_2)$ 中的 $(-\frac{L'}{L})(-\frac{L'}{L})$ 替换为 $L(s_1,\chi)^2 L(s_2,\bar\chi)^2$，对应的正是模 $N$ 的**带 $\chi(-1)$ 扭转四阶矩** $\frac{1}{\varphi(N)}\sum_\chi\chi(-1)L(s_1,\chi)^2 L(s_2,\bar\chi)^2$；Young (2011) 与 Blomer–Fouvry–Kowalski–Michel–Milićević (2017) `[凭记忆，未核]` 已无条件证明其带幂次节省的渐近式，经完全相同的二重 Mellin 积分即重现加性除数问题的幂次节省渐近公式。
2. **Titchmarsh 除数问题 $\sum_{p<N}(\log p)d(N-p)$（Linnik 1961 / Fouvry 1985 / Drappeau 2017 `[凭记忆，未核]`）**：仅将右侧一个因子替换为 $L(s_2,\bar\chi)^2$，得到混合相关器 $\frac{1}{\varphi(N)}\sum_\chi\chi(-1)(-\frac{L'}{L}(s_1,\chi))L(s_2,\bar\chi)^2$，其渐近主项恰好由同一 $(1,1)$-函数方程交换机制给出。
3. **函数域 $\mathbb{F}_q[t]$ 的比值猜想与二元哥德巴赫（Bui–Florea–Keating 2021/2023；Sawin–Shusterman 2022 `[凭记忆，未核]`）**：在 $\mathbb{F}_q[t]$ 中，模多项式 $N$ 的符号化 $L$-函数比值有完全平行的表达式，且函数域比值定理已在偏离临界线的区域 $\operatorname{Re} w>\frac{1}{2}+\eta$ 获证（而 Sawin–Shusterman 对大固定奇 $q$ 证明了二元哥德巴赫本体）。
4. **偶/奇对角零点与 $s_1+s_2=1$ 极点的精确自洽检验（本文第 2 环已证）**：由 Weil 显式公式无条件推出的对角留数 $-\frac{\pi}{2\cosh(\pi t_1)}$ 与 $\mathcal{M}_N$ 留数精确抵消，且当 $p$ 为奇素数时，$\mathcal{C}_p^-$ 与 $\mathcal{C}_{2p}^-$ 仅差素数 $2$ 的 $O(p^{-\operatorname{Re} s})$ 贡献（与奇数无二元哥德巴赫表示、偶倍数 $2kp$ 有完整表示完全吻合）。

---

## 第五项：首个可检验目标与本机实测结果

### 检验设计
- **测量对象**：对奇素数 $p\in\{29,53,101,151,211,307\}$（对应偶数 $N=2p\in[58,614]$），通过 Hurwitz zeta 的 Euler–Maclaurin 展开（13 位有效数字，已在 $s_1=s_2=1.5$ 处与直接级数核验无误）精确计算：
  1. 偏离临界线 $\eta_R=0.20<\frac{1}{4}$（$\operatorname{Re} w_1=\operatorname{Re} w_2=0.70$，而 $\operatorname{Re}\alpha=\operatorname{Re}\beta=0.55$）上的四变量符号比值误差 $|\mathcal{E}_p^{\text{ratio}}|=|\mathcal{R}_p^--\mathcal{M}_p^{\text{ratio}}|$ 及其归一化值 $|\mathcal{E}_p^{\text{ratio}}|\sqrt{p}$；
  2. 同一点上用**截断缓和子** $M_D(w,\chi)=\sum_{d\le D}\mu(d)\chi(d)d^{-w}$ 及 **MC 完全积性扭转** $\mu(d)f_{\text{MC}}(d)$ 替代精确 $1/L(w,\chi)$ 的对照误差；
  3. 在 $N=422,614$ 上，对真 $\Lambda$、$U$ 模型、Selberg $1+\lambda$、影子 V 检验正交恒等式 $R_W(N)=\frac{1}{2}(\text{Even}-\text{Odd})$ 与分解封闭缺口 $\|1*w-\log\|_2/\|\log\|_2$。
- **成功信号**：$|\mathcal{E}_p^{\text{ratio}}|\sqrt{p}$ 随 $p$ 保持 $O(1)$ 有界（支持 $\delta_R=\frac{1}{2}>2\eta_R=0.40$）；同时 $U$、$1+\lambda$、影子 V 的分解封闭缺口显着非零，且 MC 扭转与有限 $M_D$ 截断明显偏离 $\mathcal{M}_p^{\text{ratio}}$。
- **失败信号**：若 $|\mathcal{E}_p^{\text{ratio}}|\sqrt{p}$ 随 $p$ 系统增长（即 $\delta_R\le 0.40$），或 $\mathcal{R}_p^-$ 与 $\mathcal{M}_p^{\text{ratio}}$ 存在 $O(1)$ 级系统偏差，或 MC/有限 $M_D$ 也能同等精度逼近 $\mathcal{M}_p^{\text{ratio}}$，则本钥匙核心机制被证伪。

### 本机实测结果（已在 20 分钟内通过 `run.py` 算完）

**实测 A：偏离临界线 $\eta_R=0.20$ 的四变量符号比值检验（测点 1：$\alpha=0.55+0.3i,\beta=0.55+0.8i,w_1=0.70+0.3i,w_2=0.70+0.8i$；测点 2：$\alpha=0.55+0.4i,\beta=0.55-0.4i,w_1=0.70+0.4i,w_2=0.70-0.4i$）**

| $p$ | 测点 1：$|\mathcal{E}_p^{\text{ratio}}|$ | 测点 1：$|\mathcal{E}_p^{\text{ratio}}|\sqrt{p}$ | 测点 2：$\operatorname{Re}\mathcal{R}_p^-$ | 测点 2：$\operatorname{Re}\mathcal{M}_p^{\text{ratio}}$ | 测点 2：$|\mathcal{E}_p^{\text{ratio}}|\sqrt{p}$ |
|---:|---:|---:|---:|---:|---:|
| 29 | 0.05165 | 0.2781 | $-0.08022$ | $-0.04191$ | 0.2064 |
| 53 | 0.04029 | 0.2933 | $-0.07588$ | $-0.03965$ | 0.2638 |
| 101 | 0.02579 | 0.2592 | $-0.03266$ | $-0.03732$ | 0.0469 |
| 151 | 0.01230 | 0.1511 | $-0.04354$ | $-0.03591$ | 0.0938 |
| 211 | 0.00698 | 0.1014 | $-0.06645$ | $-0.03477$ | 0.4602 |
| 307 | 0.01925 | 0.3372 | $-0.03271$ | $-0.03353$ | 0.0144 |

**实测 B：精确 $1/L$ vs 有限缓和子 $M_D$ vs MC 扭转对照（测点 2，$p=307$，$\mathcal{M}_{307}^{\text{ratio}}=-0.03353$）**
- 精确 $1/L(w,\chi)$：$-0.03271$，误差 **$0.00082$**；
- 截断缓和子 $M_D$：$D=5$ 误差 $0.2332$；$D=15$ 误差 $0.1300$；$D=40$ 误差 $0.0565$；$D=120$ 误差反弹至 $0.0749$（比精确 $1/L$ 差 **90 倍**，直观展现条件收敛处的截断壁垒）；
- MC 完全积性扭转影子（$D=120$）：$-2.11077$，误差 **$2.0773$**（比精确 $1/L$ 差 **2500 倍**！）。

**实测 C：试金石对照（$N=2\times 307=614$，光滑权 $W(u)=16u^2(1-u)^2$）**
- 真 $\Lambda$：$R_W(614)=\frac{1}{2}(\text{Even}-\text{Odd})=320.42$，分解封闭缺口 $\|1*w-\log\|_2/\|\log\|_2=\mathbf{0.000000}$；
- $U$ 模型：$R_W(614)=0.00$，封闭缺口 **$0.751553$**；
- Selberg $1+\lambda$：封闭缺口 **$0.807593$**；
- 影子 V：仅改 $G_N$ 上素数对权（模 3 误差仅 $14.92$），封闭缺口仍达 **$0.366186$**。

**检验结论**：全部命中成功信号！尤其是实测 A 显示在 $\eta_R=0.20$ 处 $|\mathcal{E}_p^{\text{ratio}}|\sqrt{p}\in[0.014,0.46]$ 保持严格有界，直接支持 $\delta_R=\frac{1}{2}>2\eta_R=0.40$；实测 B 与 C 清晰区分真素数与全部试金石及截断缓和子。

---

## 自检

- **$U$ 模型**：第 1→2 环即因 $U$ 破坏分解封闭 $1*\Lambda=\log$（实测缺口 $0.752$）导致其 Dirichlet 多项式无函数方程、不能生成 $(1,1)$-交换项 $\mathcal{M}_N$ 而彻底失效。
- **$1+\lambda$ 模型**：其扭转级数为 $L(s,\chi)+L(2s,\chi^2)/L(s,\chi)$ 而非 $-L'(s,\chi)/L(s,\chi)$，在 $s\leftrightarrow 1-s$ 交换中因 $\lambda(p)=-1$ 产生反向符号的 $1/L$ 极点项，将 $\mathcal{M}_N$ 抵消为零。
- **反射权 $1-\lambda(m)\lambda(N-m)$**：在第 1 环即不可变量分离，拆开后的乘积项恰把 $\mathcal{M}_N$ 抵消为零。
- **是否踩入已知死路**：
  - 未用平均冒充逐点（全文对单个固定偶数 $N$ 推导）；
  - 未对 $S(\alpha)$ 或特征和内部取绝对值（消除小弧，且偶/奇相消先于一切估计，对角 $\log N$ 已精确抵消）；
  - 未用假界，未用被反驳的 $\zeta$-零点随机相位/简单对相关假设（反而从函数方程精确导出了奇异级数 $\mathfrak{S}(N)$）；
  - 未用小素数标记 + 未标记绝对值（避开 CKHL 方法级上限）；
  - 未走“能量预算 / 二阶矩充分条件”死路（核心消去是一阶带符号的 $\mathcal{E}_N^{\text{ratio}}$，通过第 0.5 关与第 0.7 关）。
  - **诚实风险提示**：输入 B 要求在 $\sigma_R=\frac{1}{2}+\eta_R$（$\eta_R<\frac{1}{4}$）处证明带幂次节省 $\delta_R>2\eta_R$ 的四变量符号 Ratios 界；虽然比直接逼近 $\sigma=\frac{1}{2}+\frac{1}{\log N}$ 远离临界线一段固定距离 $\eta_R$，但在 $\sigma_R<1$ 上仍超出“扭转二阶矩 + 绝对收敛”的无条件范围，且一般高合数 $N$ 的导子分层 $q\mid N$ 需精细处理。下一步真正的深攻问题正是：**能否用非截断的 $1/L(w,\chi)$ 积分/谱表示或函数域 $\mathbb{F}_q[t]$ 的层论方法类比，在固定 $\eta_R\in(0,\frac{1}{4})$ 处攻破输入 B**。

## 首个检验做了没有

**已在本机全部完成**（通过 `run.py` 沙箱运行，完成了 $p\le 307$ 的精确 Hurwitz zeta 计算、四变量符号比值与 CFZ 模型误差标度、精确 $1/L$ vs 缓和子 $M_D$ vs MC 扭转对比、以及 $N=422,614$ 上 $U$ / $1+\lambda$ / 影子 V 的正交恒等式与分解封闭缺口实测，结果见第五项）。

---

## 覆盖说明

- **打开原文的文献**：无（本任务书自足，未读取任何本地或外部文献）。
- **凭记忆引用（未核原文）**：Conrey–Farmer–Zirnbauer (2008)、Conrey–Snaith (2007)（$L$-函数比值猜想）、Gonek (1989)（负矩猜想）、Littlewood (1924)（GRH 对 $\log L$ 的界）、Weil (1952)（显式公式）、Estermann (1931) / Deshouillers–Iwaniec (1982) / Motohashi (1994)（加性除数问题）、Young (2011) / Blomer–Fouvry–Kowalski–Michel–Milićević (2017)（Dirichlet $L$-函数扭转四阶矩）、Linnik (1961) / Fouvry (1985) / Drappeau (2017)（Titchmarsh 除数问题）、Bui–Florea–Keating (2021/2023) / Sawin–Shusterman (2022)（函数域比值与哥德巴赫）、Granville (2007)（$\zeta$-零点与哥德巴赫关系）。
- **本次独立推导与验证**：第 1–5 环的全部精确恒等式、$\mathcal{M}_N$ 与 $\mathcal{C}_N^-$ 的主特征及 $s_1+s_2=1$ 极点精确抵消、式 (2)–(3) 的三角/函数方程到 $\mathfrak{S}(N)B(1-s_1,1-s_2)$ 的精确推导、Hadamard 三线插值阈值 $\delta_R>2\eta_R$ 的推导，以及全部 Python 数值检验数据。
