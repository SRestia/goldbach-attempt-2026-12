# 非作者核验报告：上界筛估计 (R4) 与第 7 步组合

## 总结论：**有缺口（列出）**

先给出核心判断，避免误导后续攻关方向：
- **关于 (R4) 本身：数学上成立（无致命错误）。** 在第 6 节的素数带定义与约束 $2\theta+3\kappa_0<1$ 下，密度指数 $\gamma=(\theta-\kappa_0)\frac{\log c}{\log(8c)}$ 确可任意逼近 $1/2^-$；对任意固定 $0<\sigma<1$、固定 $K\ge 1$、任意 $\epsilon>0$、**每个**充分大的 $N$ 以及每个 $1\le q\le N^\sigma$，原稿提到的 Bonferroni 上界筛（Brun 纯筛）以及 Selberg 上界筛均能严格证出 (R4)。
- **关于第 7 步组合（条件于命题 A 与 GRH）：核心框架成立、无致命错误，但存在 4 处明确缺口/未写明的接口条件与表述过强之处（见下文第 4 节）。** 特别地：如果最终推论 $\max_{y<N}|\sum_{n\le y}\Lambda(n)\mu(N-n)|\ll_\epsilon NL^{-1/2+\epsilon}$ 存在硬伤，**致命漏洞不在 (R4)，也不在第 7 步的 (R2)+(R4)→(R1) 合并上**，而必然落在另一路在核的**命题 A**（尤其是命题 A 是否真能对**任意大固定 $c$、任意小 $\kappa_0,\delta>0$、$\theta\to 1/2^-$** 以固定 $K$ 成立）。

---

## 一、逐项核验 (R4)

### 1.1 素数带参数与密度指数 $\gamma$ 是否真能逼近 $1/2$

原稿第 6 节设定：$L=\log N$，$0<\kappa_0<\theta<1/2$，$2\theta+3\kappa_0<1$，固定 $c\ge 2$，
$$w_1=L^{\kappa_0},\qquad w_{i+1}=8cw_i=(8c)^{i-1}L^{\kappa_0},\qquad \mathcal P_i=\{p:e^{w_i}<p\le e^{cw_i},\ p\nmid N\},\qquad cw_i\le L^\theta.$$

逐式核对如下：
1. **互不相交性与带数 $I$**：因 $cw_i < 8cw_i = w_{i+1}$，各带 $\mathcal P_i$ 严格互不相交。最大下标 $I$ 由 $c(8c)^{I-1}L^{\kappa_0}\le L^\theta < c(8c)^I L^{\kappa_0}$ 决定，取对数得
   $$I = \left\lfloor \frac{(\theta-\kappa_0)\log L - \log c}{\log(8c)} \right\rfloor + 1 = \frac{\theta-\kappa_0}{\log(8c)}\log L + O(1).$$
2. **单带与总体的素数倒数质量**：由 Mertens 定理，对每个 $1\le i\le I$，
   $$\sum_{e^{w_i}<p\le e^{cw_i}}\frac{1}{p} = \log\frac{cw_i}{w_i} + O\!\left(\frac{1}{w_i}\right) = \log c + O\!\left(\frac{1}{w_i}\right).$$
   剔除 $p\mid N$ 的损失满足
   $$\sum_{\substack{p\mid N\\ p>e^{w_1}}}\frac{1}{p} \le \frac{\omega(N)}{e^{w_1}} \le L e^{-L^{\kappa_0}} = o(1),$$
   而 $\sum_{i=1}^I w_i^{-1} \le \frac{8c}{8c-1}L^{-\kappa_0}=o(1)$。因此全部 $I$ 个带的总倒数质量对**每个**充分大 $N$ 一致满足
   $$\sum_{i=1}^I \sum_{p\in\mathcal P_i}\frac{1}{p} = I\log c + O(L^{-\kappa_0}) = (\theta-\kappa_0)\frac{\log c}{\log(8c)}\log L + O_c(1) = \gamma\log L + O_c(1).$$
3. **$\gamma$ 的上确界**：在约束 $0<\kappa_0<\theta<1/2,\ 2\theta+3\kappa_0<1,\ c\ge 2$ 下，
   $$\theta-\kappa_0 < \frac{1-5\kappa_0}{2} < \frac{1}{2},\qquad \frac{\log c}{\log(8c)} = \frac{1}{1+\frac{\log 8}{\log c}} < 1.$$
   故 $\gamma < 1/2$ 严格成立，但上确界确为 $1/2$。对任意给定 $\epsilon\in(0,1)$，可显式取
   $$\kappa_0 = \frac{\epsilon}{20},\qquad \theta = \frac{1}{2}-\frac{\epsilon}{10},\qquad c = \lceil 8^{4/\epsilon}\rceil.$$
   代入验证：$2\theta+3\kappa_0 = 1-\frac{\epsilon}{20} < 1$，且
   $$\gamma > \left(\frac{1}{2}-\frac{3\epsilon}{20}\right)\left(1-\frac{\epsilon}{4}\right) > \frac{1}{2}-\frac{11\epsilon}{40} > \frac{1}{2}-\frac{\epsilon}{2}.$$
   （数值脚本 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_a7006e4dbf5f4e8fa045353cefdad1ea/run.py) 验证：$\epsilon=0.1,0.05,0.01$ 时分别得 $\gamma=0.47317, 0.48642, 0.49726$。）
   **注意关键依赖**：$\gamma\to 1/2^-$ 强烈依赖 **$c$ 可以随 $\epsilon\to 0$ 任意取大**（若 $c$ 被固定为例如 $c=2$，则 $\gamma < \frac{1}{2}\frac{\log 2}{\log 16}=\frac{1}{8}$，绝对达不到 $1/2$）。

### 1.2 "$W(k)<K$" 的密度为何是 $L^{-\gamma}$ 及对 $K,c$ 的定量依赖

当 $N$ 充分大使得 $I \ge K-1$（需 $\log\log N \gg K\frac{\log(8c)}{\theta-\kappa_0}$）时，若 $W(k)<K$，则 $k$ 至多在 $K-1$ 个带中有素因子，从而存在大小 $|T|=K-1$ 的子集 $T\subset\{1,\dots,I\}$，使得 $(k,\Pi_T)=1$，其中 $\Pi_T=\prod_{p\in\mathcal P_T}p$，$\mathcal P_T=\bigcup_{i\notin T}\mathcal P_i$。

对每个固定 $T$：
$$\sum_{p\in\mathcal P_T}\frac{1}{p} = \gamma\log L - (K-1)\log c + O_c(1) \implies \prod_{p\in\mathcal P_T}\left(1-\frac{1}{p}\right) \le \exp\!\left(-\sum_{p\in\mathcal P_T}\frac{1}{p}\right) \ll_c c^{K-1} L^{-\gamma}.$$
子集 $T$ 的总个数为
$$\binom{I}{K-1} \le \frac{I^{K-1}}{(K-1)!} \ll_{c,K} (\log L)^{K-1}.$$
合并后，"$W(k)<K$" 的自然密度因子为
$$\ll_{c,K} (\log L)^{K-1} L^{-\gamma}.$$
可见：$K$（只要是独立于 $N$ 的固定整数）**不改变主幂次 $-\gamma$**，只贡献对数迭代因子 $(\log L)^{K-1}=(\log\log N)^{K-1}\ll_{\epsilon,K} L^{\epsilon/4}$，以及一个随 $c^{K-1}$ 极快增长的隐含常数。

### 1.3 上界筛的对象、筛去素数集、筛维数与 $q$-一致性

固定 $N$、固定 $0<\sigma<1$、$1\le q\le N^\sigma$ 且 $(q,N)=1$（若 $(q,N)>1$，则 $N-qk$ 至多为 $(q,N)$ 的素因子幂，贡献 $O(L^2)$，结论平凡成立）。令 $X=N/q\ge N^{1-\sigma}$。

1. **先剥离素数高次幂 $N-qk=p^m$（$m\ge 2$）**：
   - 对 $m > 10/(1-\sigma)$：所有 $p^m\le N$ 的总数 $\ll N^{(1-\sigma)/10}L \ll X^{1/10}L$，贡献可忽略。
   - 对 $2\le m\le 10/(1-\sigma)$（有界个 $m$）：同余方程 $x^m\equiv N\pmod q$ 模 $q$ 至多有 $(2m)^{\omega(q)}\ll_{\sigma,\varepsilon} N^\varepsilon$ 个解，故 $p\le N^{1/m}$ 的解数至多为
     $$(2m)^{\omega(q)}\left(\frac{N^{1/m}}{q}+1\right) \ll_{\sigma,\varepsilon} \frac{N}{q} N^{-\min(1-1/m,\,1-\sigma)+\varepsilon}.$$
   因此所有 $m\ge 2$ 项总贡献 $\ll_\sigma \frac{N}{q} N^{-c(\sigma)}$，对 $q\le N^\sigma$ 一致成立。

2. **对素数 $N-qk=p$ 的上界筛**：
   筛对象为 $\mathcal A=\{1\le k<X\}$，筛素数集为 $\{p\le z_2\}$，要求 $z_2 \ge \exp(L^\theta)$（从而 $\mathcal P_T\subset [2,z_2]$）。先剥离小素数 $N-qk=p\le z_2$，其贡献至多 $\sum_{p\le z_2}\log p \ll z_2$。对剩余 $N-qk>z_2$ 且 $(k,\Pi_T)=1$ 的 $k$，由 $\Lambda(N-qk)\le L$，只需上界估计在每个素数 $p\le z_2$ 处避开下列禁用剩余类的 $k$ 的个数：
   - 若 $p\in\mathcal P_T$：禁用 $k\equiv 0\pmod p$；
   - 若 $p\nmid q$：禁用 $N-qk\equiv 0\pmod p \iff k\equiv Nq^{-1}\pmod p$。

   检查重合情况：由定义 $p\in\mathcal P_T\implies p\nmid N$，故当 $p\in\mathcal P_T$ 且 $p\nmid q$ 时，$0\not\equiv Nq^{-1}\pmod p$，恰禁用 **2 个不同剩余类**；当 $p\mid N$ 时，因 $(q,N)=1$ 有 $p\nmid q$ 且 $p\notin\mathcal P_T$，恰禁用 $k\equiv 0\pmod p$ 这 1 个类。综上，对一切 $p\le z_2$，禁用类数 $\nu(p)$ 精确为：
   $$\nu(p)=\begin{cases}
   0, & p\mid q,\ p\notin\mathcal P_T,\\
   1, & (p\nmid q,\ p\notin\mathcal P_T)\ \text{或}\ (p\mid q,\ p\in\mathcal P_T),\\
   2, & p\nmid q,\ p\in\mathcal P_T.
   \end{cases}$$
   - **筛维数**：在 $[2,e^{L^{\kappa_0}}]\cup(e^{L^\theta},z_2]$ 上局部维数为 $1$，在 $\mathcal P_T\subset(e^{L^{\kappa_0}},e^{L^\theta}]$ 上局部维数为 $2$；全局满足 $\nu(p)\le 2$，故为**至多 2 维筛**（$\kappa\le 2$）。
   - **主乘积精确拆分**：当 $N$ 充分大使得 $e^{L^{\kappa_0}}>2$ 时，上述四种情形逐素数精确满足
     $$1-\frac{\nu(p)}{p} \le \left(1-\frac{1_{p\nmid q}}{p}\right)\left(1-\frac{1_{p\in\mathcal P_T}}{p}\right)$$
     （前三种情形取等，第四种情形 $1-2/p < (1-1/p)^2$）。于是
     $$\prod_{p\le z_2}\left(1-\frac{\nu(p)}{p}\right) \le \frac{q}{\varphi(q)}\prod_{p\le z_2}\left(1-\frac{1}{p}\right)\prod_{p\in\mathcal P_T}\left(1-\frac{1}{p}\right) \ll_{c,K} \frac{q}{\varphi(q)}\cdot \frac{1}{\log z_2}\cdot L^{-\gamma}.$$

3. **Bonferroni 上界筛（原稿所用）vs Selberg 上界筛的 log 损失与 $q$-一致性**：
   - **Bonferroni（Brun 纯筛）**：令 $I_p(k)$ 为 $k$ 落入模 $p$ 禁用类的示性函数，对任意整数 $r\ge 0$ 有逐点不等式
     $$\prod_{p\le z_2}(1-I_p(k)) \le \sum_{\substack{d\mid P(z_2)\\ \omega(d)\le 2r}}\mu(d)\prod_{p\mid d}I_p(k).$$
     由 CRT，对无平方因子 $d\mid P(z_2)$，余项 $|R_d|\le \nu(d)\le 2^{\omega(d)}$。记 $W=\sum_{p\le z_2}\frac{\nu(p)}{p}\le (1+\gamma)\log L+O(1)\le 1.5\log L+O(1)$。取
     $$2r = 2\lceil 4\log L\rceil,\qquad z_2 = \exp\!\left(\frac{(1-\sigma)L}{10\log L}\right)$$
     （因 $\theta<1/2$，充分大时必有 $z_2 > \exp(L^\theta)$）：
     - 截断尾误差 $\le X\sum_{j>2r}\frac{W^j}{j!}\ll X\left(\frac{e\cdot 1.5\log L}{8\log L}\right)^{8\log L} \ll X L^{-5.38} \ll X L^{-1-\gamma}$；
     - CRT 余项和 $\le \sum_{\omega(d)\le 2r,p\mid d\Rightarrow p\le z_2}2^{\omega(d)} \le (2z_2)^{2r}\ll N^{0.85(1-\sigma)} \ll X N^{-0.15(1-\sigma)}$；
     - 小素数项 $z_2 = N^{o(1)} \ll X N^{-0.5(1-\sigma)}$；
     - 主项乘以 $\Lambda(N-qk)\le L$ 后，因 $\frac{L}{\log z_2} = \frac{10}{1-\sigma}\log L$，结合 $\binom{I}{K-1}\ll_{c,K}(\log L)^{K-1}$ 与 $\frac{q}{\varphi(q)}\ll \log L$，得
       $$\sum_{\substack{1\le k<N/q\\ W(k)<K}}\Lambda(N-qk) \ll_{\sigma,c,K} \frac{N}{q}\cdot\frac{q}{\varphi(q)}\cdot (\log L)^K L^{-\gamma} \ll_{\sigma,c,K} \frac{N}{q}(\log L)^{K+1}L^{-\gamma}.$$
     取 $\gamma > 1/2-\epsilon/2$ 即得 (R4) 的 $\ll_{\epsilon,\sigma,K} \frac{N}{q}L^{-1/2+\epsilon}$。
   - **Selberg 上界筛**（可选替代）：取筛水平 $D=(N/q)^{1/3}$、$z_2=D^{1/2}=(N/q)^{1/6}$（$\log z_2\asymp_\sigma L$），筛维数 $\kappa\le 2$，可直接省去 Bonferroni 的一个 $\log L$，得到 $\ll_{\sigma,c,K}\frac{N}{\varphi(q)}(\log L)^{K-1}L^{-\gamma}$。
   - **对 $q$ 的一致性**：两种筛均对 $1\le q\le N^\sigma$ **逐 $q$ 一致成立**。单个 $q$ 处至多有 $\frac{q}{\varphi(q)}\ll \log L$ 的因子损失，且在下一步对 $q\sim Q$ 求和时 $\sum_{q\sim Q}\frac{1}{\varphi(q)}\asymp 1$，该 $\log L$ 损失还会自动消去。

---

## 二、逐项核验第 7 步的组合

### 2.1 划分是否精确（无重叠、无遗漏）
对每个 $q\le N^\sigma$ 且 $(q,N)=1$，在 $T_q(y)=\sum_{n\le y,\,q\mid N-n}\Lambda(n)\mu(N-n)$ 中，由于 $y<N$ 且 $\Lambda(1)=0$，记 $k=(N-n)/q$，必有 $k\in\mathbb Z$ 且 $1\le k < N/q$。按 $W(k)\ge K$ 与 $W(k)<K$ 拆分为 $T_q(y)=T_q^{(1)}(y)+T_q^{(2)}(y)$：二者互斥且穷尽，**无重叠、无遗漏**。

### 2.2 逐模 $\max_{y<N}$ 与每个 $Q$ 段的界是否保留
对每个 $q\sim Q$（$q\le N^\sigma,(q,N)=1$）：
$$\max_{y<N}|T_q(y)| \le \max_{y<N}|T_q^{(1)}(y)| + \max_{y<N}|T_q^{(2)}(y)|.$$
对 $T_q^{(2)}(y)$，因为 $\Lambda(N-qk)\ge 0$ 且 $|\mu(qk)|\le 1$，取绝对值后可把截断 $N-qk\le y$ 放宽至全部 $1\le k<N/q$：
$$\max_{y<N}|T_q^{(2)}(y)| = \max_{y<N}\left|\sum_{\substack{1\le k<N/q\\ N-qk\le y\\ W(k)<K}}\Lambda(N-qk)\mu(qk)\right| \le \sum_{\substack{1\le k<N/q\\ W(k)<K}}\Lambda(N-qk),$$
**逐模 $\max_{y<N}$ 被完全无损保留。**

再对二进段 $q\sim Q$（$q\le N^\sigma,(q,N)=1$）求和：
- 第一部分由 (R2)（取 $A=1$）得 $\ll N L^{-1}$；
- 第二部分由 (R4) 及 $\sum_{q\sim Q}\frac{1}{q}\asymp 1$ 得 $\ll_{\epsilon,\sigma,K} NL^{-1/2+\epsilon}$。

合并后确实得到每个二进段 $Q\le N^\sigma$ 的界 $O_{\sigma,\epsilon}(NL^{-1/2+\epsilon})$，且取 $Q=1$（此时 $(1,N)=1$ 自动满足，且取任意 $\sigma=1/2$ 即有 $1\le N^\sigma$）确推出 $\max_{y<N}|\sum_{n\le y}\Lambda(n)\mu(N-n)|\ll_\epsilon NL^{-1/2+\epsilon}$。
（注意：如果把全部 $\asymp L$ 个二进段 $Q\le N^\sigma$ 加总，会乘以 $L$ 变成 $NL^{1/2+\epsilon}$，故只能称“每个模数二进段”，原稿第 7 步这一点表述准确。）

### 2.3 “每个 $N$”的量词是否一路保持
- **(R4)**：CRT、Mertens 估计、素数高次幂计数、Bonferroni/Selberg 上界筛均逐个 $N$、逐个 $q$ 成立，**没有任何对 $N$ 的平均**。
- **(R2) 的 Vaughan 前三项（短除数项）**：在 GRH 下逐个 $N$、逐个 $q$ 用 Perron 公式、精确容斥恒等式与 Shiu 定理即可闭合（见下节 2.4），**没有任何对 $N$ 的平均**。
- **命题 A**：本报告视其为外部输入（另一路在核）；只要命题 A 本身是对每个充分大 $N$ 成立，第 7 步一路保持“每个充分大 $N$”。

### 2.4 从命题 A + Vaughan 前三项推出 (R2) 的内部核验
我们补全并检验了第 7 步省略的 Vaughan 前三项推导（代码 [run.py](file:///G:/Projects/Ai%20For%20Math%20-%20Claude/tools/neon_compute/agy_a7006e4dbf5f4e8fa045353cefdad1ea/run.py) 对 $n\le 1000$ 与各项恒等式做了零误差数值验证）：
1. **精确 Vaughan 恒等式**（$U=V=N^\delta$）：
   $$\Lambda(n) = \Lambda(n)1_{n\le V} + \sum_{\substack{dm=n\\ d\le U}}\mu(d)\log m - \sum_{\substack{d\ell j=n\\ d\le U,\ell\le V}}\mu(d)\Lambda(\ell) + \sum_{\substack{d\ell j=n\\ d>U,\ell>V}}\mu(d)\Lambda(\ell).$$
   第四项的 $d,\ell>N^\delta$ 与命题 A 完全精确匹配（无边界漏项）。
2. **$1_{W(k)\ge K}$ 的精确容斥展开**：
   $$1_{W(k)\ge K} = 1 - \sum_{j=0}^{K-1}\sum_{\substack{U\subset\{1,\dots,I\}\\ |U|=I-j}} (-1)^{K-1-j}\binom{I-j-1}{K-1-j}\, 1_{(k,\Pi_U)=1},$$
   共有 $O_{c,K}((\log L)^{K-1})$ 项，系数 $\ell^1$ 范数至多 $O_{c,K}((\log L)^{2(K-1)})$。
3. **带 $q$-互素约束的 Möbius-光滑因子恒等式**：原稿给出的 $\mu(k)1_{(k,\Pi)=1}=\sum_{a\mid k,\,p\mid a\Rightarrow p\mid\Pi}\mu(k/a)$ 自身恒成立，但代入 $\mu(qk)=\mu(q)\mu(k)1_{(q,k)=1}$ 时需写成
   $$\mu(qk)1_{(k,\Pi)=1} = \mu(q)\sum_{\substack{a\mid k\\ p\mid a\Rightarrow p\mid\Pi,\ (a,q)=1}}\mu(k/a)1_{(k/a,q)=1}.$$
4. **Rankin 截断尾部 $a>A_0$**：不能对内层同余直接用 $\frac{N}{qad}+O(1)$（当 $a$ 接近 $N/q$ 时 $O(1)$ 项会放大 $N^{2\delta}$ 倍），正确做法是对 $k<N/q$ 用 Cauchy–Schwarz 将 $\tau(k)\tau(N-qk)$ 分离，其中 $\sum_{k<N/q}\tau(N-qk)^2\ll_\sigma \frac{N}{\varphi(q)}L^3$ 需用 Shiu 的 Brun–Titchmarsh 定理（要求 $q\le N^\sigma,\ (q,N)=1$），而 $\sum_{a>A_0,P^+(a)\le e^{L^\theta}}\frac{\tau(a)^2}{a}$ 取 Rankin 参数 $\eta=L^{-\theta}$ 及截断 $A_0=\exp(L^{\theta+0.1})=N^{o(1)}$ 可得 $\ll L^{O(1)}\exp(-L^{0.1})\ll_A L^{-A}$。
5. **主部 $a\le A_0$ 的 GRH 估计**：对 $h\le N^{2\delta}$、$a\le A_0$，将 $h m + qak'=N$ 化归为 $k''\equiv r'\pmod{h''}$ 且 $(k'',qd_0)=1$，利用特征展开与 GRH，在 $\operatorname{Re}(s)=1/2+\varepsilon$ 上需控制互素欧拉因子
   $$\left|\prod_{p\mid qd_0}(1-\chi(p)p^{-1/2-\varepsilon})^{-1}\right| \le \exp\!\left(O\!\left(\frac{L^{1/2}}{\log L}\right)\right) = N^{o(1)}.$$
   对 $q\le N^\sigma, h\le N^{2\delta}, a\le A_0$ 求和（Term 2 的 $\log m$ 用分部求和只损失 $L$）得
   $$\ll N^{\frac{1+\sigma}{2}+2\delta+o(1)},$$
   这要求 **$\delta < \frac{1-\sigma}{4}$**（若用 $A_0=N^\delta$ 则需 $\delta<\frac{1-\sigma}{5}$）才能给出幂次节省 $\ll_A NL^{-A}$。

---

## 三、(R4) 与第 7 步成立的精确参数范围

1. **模数 $q$ 的范围**：
   - **(R4) 单独成立的范围**：
     - 固定 $\sigma\in(0,1)$ 时，对一切 $1\le q\le N^\sigma$（$(q,N)=1$ 或不互素皆然）均以 $\ll_{\epsilon,\sigma,K}\frac{N}{q}L^{-1/2+\epsilon}$ 成立。
     - 放宽到 $q$ 接近 $N$ 时：由 Selberg 或 Bonferroni 筛，$\frac{L}{\log(N/q)}\ll L^{\epsilon/2}$ 要求 **$q \le N\exp(-L^{1-\epsilon/2})$**。
     - **失效边界**：当 $N/q=\exp(L^\beta)$ 且 $\theta<\beta<1$ 时，(R4) 退化为 $\frac{N}{q}L^{1-\beta-\gamma+\epsilon}$（$\beta\le 1-\gamma\approx 1/2$ 时彻底平凡）；当 $N/q\le \exp(L^\theta)$ 时高位素数带对 $k<N/q$ 落空；当 $N/q\le \exp(L^{\kappa_0})$ 时全部 $k<N/q$ 均有 $W(k)=0<K$，(R4) 丧失全部 $L^{-\gamma}$ 节省。
   - **第 7 步 (R2) 与 (R1) 成立的范围**：
     - 仅对**每个固定 $0<\sigma<1$**、$1\le Q\le N^\sigma$ 成立（隐含常数随 $\sigma\to 1^-$ 发散），且要求命题 A 中的截断参数满足 **$0<\delta<\frac{1-\sigma}{4}$**。
2. **素数带参数 $(\kappa_0,\theta,c)$ 与指数范围**：
   - 在 $0<\kappa_0<\theta<1/2,\ 2\theta+3\kappa_0<1,\ c\ge 2$ 下，对任意固定参数组合，(R4) 给出的精确指数是 $-\gamma = -(\theta-\kappa_0)\frac{\log c}{\log(8c)} > -1/2$（附带 $(\log L)^K$ 或 $(\log L)^{K+1}$ 因子）。
   - 要得到 $L^{-1/2+\epsilon}$，必须按如下无循环顺序取参：
     $$\sigma\in(0,1),\ \epsilon>0 \;\longrightarrow\; \delta(\sigma)<\frac{1-\sigma}{4},\ (\kappa_0,\theta,c)(\epsilon)\ \text{使}\ \gamma>\frac{1}{2}-\frac{\epsilon}{2} \;\longrightarrow\; K=K(1,\delta,\kappa_0,\theta,c)\ \text{（来自命题 A）} \;\longrightarrow\; N\ge N_0(\sigma,\epsilon).$$
   - 其中 $N_0(\sigma,\epsilon)$ 至少需满足 $I\ge K$，即 $\log\log N \gg \frac{K\log(8c)}{\theta-\kappa_0}\gg \frac{K}{\epsilon}$。
3. **关于 $N$ 的奇偶性**：(R4) 与第 7 步并不需要 $N$ 为偶数，对一切充分大整数 $N$ 均成立。

---

## 四、列出的缺口与问题清单

1. **【接口缺口（关键）】命题 A 的参数量词与依赖未写明**：
   原稿命题 A 未给出 $\delta$ 的量词，且仅写 $K=K(A)$，未标明对 $(\delta,c,\theta,\kappa_0)$ 的依赖。但第 7 步要推出“对每个固定 $0<\sigma<1$ 和任意 $\epsilon>0$ 的 (R1)”，**强制要求命题 A 对任意小的固定 $\delta>0$（以适配 $\sigma\to 1^-$ 时 $\delta<(1-\sigma)/4$）、任意大的固定 $c\ge 2$ 及任意接近边界 $2\theta+3\kappa_0<1$ 的 $(\kappa_0,\theta)$ 均成立，且 $K$ 独立于 $N$**。另一路核验命题 A 时必须按此完整接口核查（特别注意 $c$ 取极大、$\kappa_0\to 0$ 时命题 A 内部常数与 $J_0\asymp L^{\kappa_0}$ 是否仍不破坏 $K$ 与 $N$ 的独立性）。
2. **【表述过强】第一节结论表遗漏 $q\le N^\sigma$ 限制**：
   第一节表格写“完整 $\Lambda(n)\mu(N-n)$，保留逐模移动截断 | 每个模数二进段 $O_\epsilon(NL^{-1/2+\epsilon})$”，遗漏了第 7 步 (R1) 中必不可少的 $q\le N^\sigma$（固定 $0<\sigma<1$）。当 $Q$ 靠近 $N$（特别是 $Q>N\exp(-L^{1-\epsilon})$）时，(R4) 与 (R2) 的 GRH 项均失效。
3. **【证明省略（可补齐）】第 7 步推 (R2) 时省略了三处实质技术环节**：
   - 未写出 $1_{W(k)\ge K}$ 展开为 $O_{c,K}((\log L)^{K-1})$ 个 $1_{(k,\Pi_U)=1}$ 的精确容斥系数与 $\ell^1$ 范数界；
   - 未显式处理 $\mu(qk)$ 中 $(q,k)=1$ 与 $\mu(k)1_{(k,\Pi)=1}$ 恒等式的耦合，以及 GRH 下模 $q$ 欧拉因子 $\prod_{p\mid q}(1-\chi(p)p^{-1/2-\varepsilon})^{-1}=N^{o(1)}$；
   - 未说明 Rankin 截断尾项 $a>A_0$ 中 $\tau(k)\tau(N-qk)$ 需经 Cauchy–Schwarz + Shiu 定理控制（简单对 $d$ 逐项用 $\frac{N}{qad}+O(1)$ 会在 $a\approx N/q$ 处爆掉）。
4. **【叙述严谨性（轻微）】**：
   - (R1) 中的 $T_q(y)$ 在摘录段落中未先给出显式定义；(R4) 中未显式写出 $q\le N^\sigma$（仅在 $\ll_{\epsilon,\sigma,K}$ 下标暗示）。
   - 第 7 步末句“不加额外区间的完整 Vaughan 余项也满足相同的单尺度界”是对的，但其证明必须通过 Vaughan 恒等式反解（$R_q^{\mathrm{II}}=T_q-\text{前三项}$），而不能对余项本身直接套用 (R4) 的正性上界筛，原稿应明示此理据。
