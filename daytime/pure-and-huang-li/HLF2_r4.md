# Ji-Lab · Goldbach 纯数学攻关 · F2 第四轮报告

**结论：尚未闭合。** 本轮集中研究了 HLD 的平衡块，没有重复已经解决的低频 Type II 区域。

本轮最重要的进展有三项。

1. **得到了保留两份反射的联合特征公式 (M9)。** 两份 \(N-qk\) 使用同一个模 \(N\) 的特征和相邻的连续频率，且可以在积分内部精确扣除对角项。
2. **证明了真实的奇偶抵消。** 对每个充分大的偶数 \(N\)，当 \(k\) 是素数或两个不同素数之积时，按模数汇总的正负差占实际总质量的比例为
   \[
   \boxed{O_\epsilon((\log N)^{-1/2+\epsilon}).}
   \]
   这是本轮新增的逐个 \(N\) 的相对节省。
3. **证明了一个更深一层的绝对值障碍 (M10)。** 即使已经扣除素数对角、合并平方自由反演、删掉小导子和低连续频率，剩余联合积分逐点取绝对值仍至少有
   \[
   \boxed{\gg N^{3/2}\frac{\varphi(N)}N}
   \]
   的质量。因此最后的证明必须保留特征或连续频率之间的符号抵消。

以下“已证”指在题给 Dirichlet GRH 及前轮所列输入下，本路已给出证明推导。新结果尚未全部经过独立的非作者核验。

---

## 一、先回答 (C28) 与 HLD (125) 是否相同

### 1.1 共同的算术对象【已证】

已阅读指定的 `HLD_r3.md` 第 16–20 节及其相关定义。

记
\[
 H=\sqrt N,\qquad L=\log N,
\]
\[
 I=[.75H,.8H],\qquad J=[.45H,7H/12],
\]
\[
 \mathcal Q=\{q\in I:(q,N)=1,\ \mu^2(q)=1\}.
\]

定义真实算术和
\[
 B_q(y)=
 \sum_{\substack{d,\ell\in I\\d\ell+qk=N\\
 d\ell\le y,\ (d\ell,N)=1\\(k,q)=1}}
 \mu(d)\Lambda(\ell)\mu(k).
 \tag{P1}
\]

原方程自动给出 \(k\in J\) 及 \((k,N)=1\)。

HLD 的 \(S_q\) 完成逆元频率求和后，与 (P1) 的差别只剩已经删除的低频投影。用上一轮 (C7) 的二次取样估计，可以一致得到
\[
 S_q-B_q=O_\epsilon(H^{.98}N^\epsilon).
\]

因而该差别在本题要求的任意对数幂精度下可以忽略。

另一方面，令 \(b_q=\max_y|B_q(y)|\)。由 \(b_q\ll HL\)，
\[
 H^{-1}\left(\sum_qb_q\right)^2
 \ll\sum_qb_q^2
 \le HL\sum_qb_q.
\]

所以以下三个目标等价，允许改变对数指数 \(A\)：
\[
 \sum_q\max_y|B_q(y)|\ll_A NL^{-A},
 \tag{1}
\]
\[
 \sum_q\max_y|B_q(y)|^2\ll_A H^3L^{-A},
 \tag{2}
\]
\[
 \sup_y\sum_q|B_q(y)|^2\ll_A H^3L^{-A}.
 \tag{3}
\]

(3) 回到 (2) 可通过间距 \(N/L^{A+10}\) 的公共端点网格完成。

### 1.2 准确的对应关系

| 对象 | 与 (P1) 的关系 |
|---|---|
| HLD (125) | 删除已控制的近对角以后，与 (P1) 的真平方目标等价 |
| F2 (C21) | 取 \(j=1\)、相同区间和互素限制、无额外粗糙筛时，与 (P1) 等价 |
| F2 全局 (C28) | 包含相关平衡块，但还具有粗糙截断、其它倍区间与共用对偶相位 |

**因此，HLD (125) 与 F2 的局部 (C21) 是同一困难的不同表示。全局 (C28) 与 (125) 不能直接互推。**

本轮选择真实平方 (3) 作为主攻对象。

HLD (125) 及 (141) 的非作者核验状态采用你提供的信息。我没有重新核验 HLD 的全部近对角证明。

---

## 二、保留两份反射，先消去共同的 \(q\)

### 2.1 精确乘法相关【已证】

定义
\[
 C_y(m)=1_{\substack{1\le N-m\le y\\(m,N)=1}}
 \sum_{\substack{d\ell=N-m\\d,\ell\in I}}
 \mu(d)\Lambda(\ell).
\]

有
\[
 |C_y(m)|\le L,\qquad
 .36N\le m\le .4375N.
\]

于是
\[
 B_q(y)=\sum_{\substack{k\in J\\(k,qN)=1}}\mu(k)C_y(qk).
\]

打开平方，令 \(m_i=N-d_i\ell_i\)。两份方程具有共同的 \(q\)，等价于
\[
 k_2m_1=k_1m_2,\qquad
 (k_1,k_2)\mid(m_1,m_2).
 \tag{4}
\]

事实上，写 \(k_i=gb_i\)，其中 \((b_1,b_2)=1\)。乘积等式强制
\[
 m_i=b_i z.
\]
存在整数 \(q\) 恰好要求 \(g\mid z\)。

若另要求 \(W\mid q\)，则整除条件精确变成
\[
 Wg\mid(m_1,m_2).
 \tag{5}
\]

这允许先消去共同模数，保留两份反射的交叉关系。

### 2.2 可以直接删去的真实远对例外【已证】

在原方程上，以下任一种近对贡献均可控制至任意对数精度：
\[
 \min\{|d_1-d_2|,|\ell_1-\ell_2|,|k_1-k_2|\}
 \le H/L^{A+4}.
\]

还可以删除任一同名或交叉坐标具有大于 \(L^{A+4}\) 的公因子的部分。

当 \(k_i=p_i\) 为不同素数时，有额外的联合限制。记
\[
 n_i=N-qp_i.
\]
若 \(r\mid(n_1,n_2)\)，则
\[
 r\mid p_1-p_2.
\]

因此可以删除
\[
 (n_1,n_2)>L^B
\]
的部分，费用为
\[
 O(H^3L^{5-B}).
\]

这一估计直接使用两份 \(N-qp_i\) 的共同结构。

---

## 三、联合乘法圆法及已证频率区域

### 3.1 加法频率形式【已证】

将平方自由及互素条件反演。取
\[
 W=[s_0^2,t_1,t_2],\qquad g=(k_1,k_2),
\]
其中 \(s_0,t_i,g\) 均可截到适当的对数幂 \(T\)。

把 \(q\in I\) 的指示光滑化为 \(\Psi\)，定义
\[
\begin{aligned}
 \mathcal E_y(\omega)=
 \sum_{s_0,t_1,t_2\le T}&\mu(s_0)\mu(t_1)\mu(t_2)\\
 \times\sum_{\substack{k_i\in J,\ t_i\mid k_i\\
 (k_i,N)=1,\ g\le T\\Wg\mid m_1,m_2\\
 k_2m_1\equiv k_1m_2\pmod N}}
 &\mu(k_1)\mu(k_2)C_y(m_1)\overline{C_y(m_2)}\\
 &\cdot\Psi\left(\frac{m_1}{Hk_1}\right)
 e\left(\omega\frac{k_2m_1-k_1m_2}{N}\right).
\end{aligned}
\tag{E4}
\]

则
\[
 \sum_{q\in\mathcal Q}|B_q(y)|^2
 =\int_{\mathbb T}\mathcal E_y(\omega)\,d\omega
 +O_A(H^3L^{-A-2}).
\]

重点在于保留了交叉乘积 \(k_2m_1\) 和 \(k_1m_2\)。

### 3.2 固定因子 \(N\) 的混合大筛【已证】

若 \(\chi\bmod Ns\)，定义额外导子为
\[
 \frac{\operatorname{cond}(\chi)}
 {(\operatorname{cond}(\chi),N)}.
\]

令 \(\chi^\dagger\) 只遍历额外导子恰为 \(s\) 的特征，则
\[
 \boxed{
 \sum_{s\asymp S}\frac1{\varphi(Ns)}
 \sum_{\chi^\dagger\bmod Ns}
 \int_{-U}^U
 \left|\sum_{n\le Z}a_n\chi(n)n^{it}\right|^2dt
 \ll
 \left(SU+\frac Z{NS}\right)\sum_n|a_n|^2.}
 \tag{E6}
\]

这里允许 \((N,s)>1\)。

证明是在每个 \(n=a+Nj\) 的纤维上，利用原始特征的加性 Fourier 支撑只包含既约分数，再用加性大筛及对数尺度上的短窗 Plancherel。

### 3.3 已删去的小分母【已证】

令
\[
 \mathfrak M_R=
 \bigcup_{\substack{r\asymp R\\(c,r)=1}}
 \left\{\omega:\|\omega-c/r\|
 \le\frac{2}{r\sqrt H}\right\}.
\]

利用 (E6)、最大素因子分解及 GRH，得到
\[
 \boxed{
 \int_{\mathfrak M_R}|\mathcal E_y(\omega)|\,d\omega
 \ll_A NR\sqrt H\,L^{C(A)}+O_*(NH).
 }
 \tag{E8}
\]
其中 \(O_*\) 表示可达任意固定负对数幂。

因此可以删去全部
\[
 r\le\frac{N^{1/4}}{L^B}.
\]

剩余分母局限于
\[
 \boxed{
 N^{1/4}/L^B<r\le N^{1/4}.
 }
\]

该频率是交叉乘积之差的对偶变量，与 HLD 的 \(b_1-b_2\) 频率不同。两种局部条件不能未经证明直接相交。

完整证明见 [F2_R4_energy.md](F2_R4_energy.md)。

---

## 四、主攻结果：同特征、同频率的中心化相关

这是本轮我建议保留的主要断点形式。

### 4.1 再消去一个大反演参数【已证】

在 (4) 中写
\[
 k_2=gha,\qquad k_1=ghb,
\]
其中 \(h\) 是对 \((k_1/g,k_2/g)=1\) 的 Möbius 反演变量。

令
\[
 G=\exp((\log L)^3).
\]

对于完整的 \(\mu(k)\) 权，可以在真实乘积等式上先删除
\[
 h>G
\]
的部分，费用 \(O_*(H^3)\)。

关键是固定 \(a,b,m_1,m_2\) 后，\(h\) 仍带真正的 \(\mu(h)\) 符号。利用
\[
 \sum_{\substack{h\le x\\(h,F)=1}}\mu(h)
 \ll x^{1-1/\log L}(\log L)^{O(1)},
 \qquad F\le N^{O(1)},
\]
配合
\[
 \#\{am_1=bm_2:a,b\asymp Y\}\ll NYL
\]
即可。

这里直接节省了完整乘法相关中的一批反演项。固定 \(\Omega(k)\) 时不使用此步，因为符号可能已经被锁定。

### 4.2 精确的共同特征展开【已证】

取实偶光滑函数 \(\rho\)，支撑于 \((-1,1)\)，且 \(\rho(0)=1\)。

由于 \(am_1,bm_2\ll HN\)，有精确恒等式
\[
 1_{am_1=bm_2}
 =
 1_{am_1\equiv bm_2\pmod N}
 \rho\left(H\log\frac{am_1}{bm_2}\right).
 \tag{M3}
\]

原因是当两个整数模 \(N\) 同余但不相等时，其差至少为 \(N\)。

令
\[
 D=Wg,\qquad c(m)=C_y(m)1_{D\mid m},
\]
\[
 f_i(u)=\mu(u)1_{u\in J/(gh)}
 1_{(u,ghN)=1}1_{t_i\mid ghu}\Delta(ghu),
\]
其中 \(\Delta=1\) 或 \(1_{\Omega=j}\)。完整 Möbius 权还可加入最大素因子截断，详见附件。

定义
\[
 P_i(\chi,t)=\sum_u f_i(u)\chi(u)u^{it},
\qquad
 F(\chi,t)=\sum_m c(m)\chi(m)m^{it}.
\]

最关键的量是
\[
 \boxed{
 \Pi(\chi,t,\xi)=
 P_2(\chi,t)\overline{P_1(\chi,t+\xi)}
 -\sum_u f_2(u)f_1(u)u^{-i\xi}.
 }
 \tag{6}
\]

第二项精确扣除了 \(a=b\) 的对角。

于是两份反射的联合表达式为
\[
 \mathcal J(\chi,t,\xi)=
 \Pi(\chi,t,\xi)
 F(\chi,t+\xi)\overline{F(\chi,t)}.
 \tag{7}
\]

当 \(k\) 是素数时，\(g=h=t_1=t_2=1\)。特别在 \(\xi=0\) 处，
\[
 \boxed{
 \Pi(\chi,t,0)=
 \left|\sum_{\substack{p\in J\\p\nmid N}}
       \chi(p)p^{it}\right|^2
 -\#\{p\in J:p\nmid N\}.
 }
 \tag{M5}
\]

因此困难已经变成一个相当明确的问题：素数特征和的平方偏离对角值以后，是否与反射系数的平方发生抵消。

### 4.3 已控制的导子和连续频率【已证】

固定 \(s\mid N\)，在相应非主特征上，证明了
\[
 \sum_{\chi\in\mathcal X_s}
 \int_{-U}^{U}|\mathcal J(\chi,t,\xi)|\,dt
 \ll L^{C_*}NY
 \begin{cases}
 sU+N+NY/P_0,&\lambda=\mu,\\
 sU+N,&\Omega(k)=j,
 \end{cases}
 \tag{M8}
\]
其中
\[
 Y=\frac H{gh},\qquad
 P_0=\exp(100L/\log L).
\]

完整权通过剥离最大素因子证明。固定素因子数时，将不同素数的条件用容斥展开，单素数块用 GRH，重复位置的素数幂块用平凡界。

主特征另有
\[
 |F(\chi_0,t)|\ll_\epsilon H^{3/2}N^\epsilon,
 \qquad |t|\le3HL.
\]

最终可以删除以下区域：

| 区域 | 结果 |
|---|---|
| 主特征 | 固定幂省 |
| \(\operatorname{cond}(\chi)<N/G\) | 任意对数幂省 |
| \(|t|\le H/L^{B_3}\) | 任意对数幂省 |
| \(|t|>HL\) | 任意对数幂省 |
| 完整 Möbius 权下 \(h>G\) | 任意对数幂省 |

以上均逐个 \(N\) 成立。

---

## 五、第一个尚未闭合的精确估计

### 5.1 共同特征的高频相关【断点】

设
\[
 \sigma=\mu(s_0)\mu(t_1)\mu(t_2)\mu(h)
 \mu^2(gh)1_{(h,N)=1},
\]
且 \(b_0(\xi)\) 为模数区间光滑截止在对数坐标上的 Fourier 变换。

剩余目标为
\[
\boxed{
\begin{aligned}
\sup_y\Bigg|
 \sum_{s_0,t_1,t_2,g,h}\sigma
 \int &b_0(\xi)(Hgh)^{-i\xi}
 \frac1{2\pi H\varphi(N)}
 \sum_{\substack{\chi\bmod N\\
           \operatorname{cond}(\chi)\ge N/G}}\\
 &\int_{H/L^{B_3}<|t|\le HL}
 \widehat\rho(t/H)\,
 \Pi(\chi,t,\xi)\\
 &\hspace{14mm}\cdot F(\chi,t+\xi)
       \overline{F(\chi,t)}\,dt\,d\xi
 \Bigg|
 \ll_A H^3L^{-A}.
\end{aligned}}
\tag{M9}
\]

其中 \(|\xi|\le L^{B_2}\)，其它整数参数及截断均在附件第 1–2 节明确给出。

**在全对数幂精度下，(M9) 与对应的局部真实平方目标等价。**

这里的绝对值必须放在整个表达式外侧。

### 5.2 目前还差多少

| 情形 | 本轮已得上界 | 目标 |
|---|---:|---:|
| 完整平衡块一范数 | \(NL^{-1+\epsilon}\) | \(NL^{-A}\) |
| 完整平衡块二次矩 | \(H^3L^{-2+\epsilon}\) | \(H^3L^{-A}\) |
| 固定 \(\Omega(k)=j\) 的一范数 | \(NL^{-3/2+\epsilon}\) | \(NL^{-A}\) |
| 固定 \(\Omega(k)=j\) 的二次矩 | \(H^3L^{-3+\epsilon}\) | \(H^3L^{-A}\) |
| 两个 Möbius 坐标均为指定粗糙数的真平方 | \(H^3L^{-4+o(1)}\) | \(H^3L^{-A}\) |

因此，对于完整权的 (M9)，还差约
\[
 L^{A-2+o(1)}.
\]
对于素数和半素数 \(k\)，还差约
\[
 L^{A-3+o(1)}.
\]

这里列出的是本路实际推导的界，没有把它们宣称为经过全面文献检索确认的世界最优纪录。

---

## 六、最后一次 Cauchy 的损失能否挽救

### 6.1 扣除对角以后仍有绝对值下界【已证】

现固定 \(k\) 为素数、\(y=N-1\)。

将平方自由反演合并，令
\[
 F_r(\chi,t)=
 \sum_{r^2\mid m}C_{N-1}(m)\chi(m)(m/N)^{it},
\]
\[
 W_\chi(t,u)=
 \sum_{\substack{r\le T\\(r,N)=1}}
 \mu(r)F_r(\chi,u)\overline{F_r(\chi,t)}.
\]

再令
\[
 P_\chi(t)=\sum_{p\in J,p\nmid N}\chi(p)(p/H)^{it},
\]
\[
 K(t,u)=\sum_{p\in J,p\nmid N}(p/H)^{i(t-u)},
\]
\[
 R_\chi(t,u)=P_\chi(t)\overline{P_\chi(u)}-K(t,u).
\]

则 \(R_\chi W_\chi\) 正是 (M9) 中已扣除对角、已合并平方自由反演的被积函数，连同相应归一化相位。

本轮证明了
\[
\boxed{
\begin{aligned}
&\frac1{2\pi H\varphi(N)}
\sum_{\substack{\chi\bmod N\\
\operatorname{cond}(\chi)\ge N/G}}
\int_{H/L^{B_3}<|t|\le HL}
\int_{|\xi|\le L^{B_2}}
\\
&\quad\left|
b_0(\xi)\widehat\rho(t/H)
R_\chi(t,t+\xi)W_\chi(t,t+\xi)
\right|\,d\xi\,dt\\
&\hspace{30mm}\gg H^3\frac{\varphi(N)}N.
\end{aligned}}
\tag{M10}
\]

下界对每个充分大的偶数成立，已经可以在 \(t\asymp H\)、\(|\xi|\ll1\) 中取得。

### 6.2 证明核心

先由平方自由双筛和真实素数计数证明
\[
 \sum_m\mu^2(m)|C_{N-1}(m)|^2
 \gg NL\frac{\varphi(N)}N.
\]

特征正交给出 \(W_\chi(t,t)\) 的正质量。由于归一化以后
\[
 |\log(m/N)|=O(1),
\]
其导数二次矩也具有相同尺度。

因此可以在许多固定长度的短频率区间 \(B\) 上，保证 \(W_\chi(t,u)\) 在 \(B^2\) 内保持足够质量。

接下来使用一个简单但关键的秩论证。对任意 \(P\in L^2(B)\)，有
\[
 \int_{B^2}|P(t)\overline{P(u)}-K(t,u)|
 \,dt\,du\gg_B H/L.
 \tag{M13}
\]

将 \(B\) 平分成两半，取在两半上分别为常数、且与 \(P\) 正交的测试函数。它消去了秩一项 \(P(t)\overline{P(u)}\)。

另一方面，来自
\[
 p/H\in[.46,.47],\qquad p/H\in[.55,.56]
\]
的两组素数在该二维测试空间内提供两个独立方向，因而 \(K\) 的贡献具有上述下界。

这一步确实使用了真实素数的无权计数。

### 6.3 对后续路线的含义

HLD (141) 指出了在原始行和内部提前取绝对值的损失。

本轮 (M10) 将这一障碍推进到已经完成以下操作之后：

- 保留两份反射；
- 消去共同模数；
- 完成乘法特征正交；
- 扣除真正的素数对角；
- 合并平方自由反演；
- 删去低导子及低连续频率。

在这个位置逐点取模仍然全损。

特别是素数 \(k\) 时，(M10) 与已得的有符号二次矩上界之间，至少已有
\[
 L^{3-o(1)}
\]
的真实抵消。

完整证明见 [F2_R4_mellin.md 第 7 节](F2_R4_mellin.md)。

---

## 七、典型集合与素数、半素数稀疏集合

### 7.1 典型集合上的新推广【已证】

沿用前轮标记区间。固定
\[
 0<\kappa<\theta,\qquad 2\theta+3\kappa<1,
\]
\[
 w_1=L^\kappa,\qquad w_{i+1}=8Cw_i,
\]
并令 \(\nu(d)\) 为 \(d\) 命中的标记素数区间数。

本轮证明，对任意指定的 \(A\)，存在固定 \(K\)，使
\[
 \boxed{
 \sum_{\substack{d\ell+xy=N\\
 (d\ell,N)=1,\ \nu(d)\ge K}}
 \mu(d)\Lambda(\ell)\alpha_x\beta_y
 \ll_A NL^{-A}.
 }
 \tag{P2}
\]

适用条件包括
\[
 d,\ell\asymp H,\quad xy\asymp N,\quad
 N^{.20}\ll y\ll H,
\]
以及 \(y\) 具有适当的粗糙支撑，\(\alpha,\beta\) 可为任意满足固定除数界的系数。

新增的技术步骤是对 \(x\) 的任意权作低周期正交投影，把余项交给前轮的张量估计，把周期部分交给交换变量后的色散估计。

这使得原来依赖另一侧 Möbius 主特征消去的限制得到解除。

### 7.2 素数、半素数的有符号上界【已证】

特别对于每个固定 \(j\ge1\)，有
\[
 \sum_q\max_y
 |B_q(y;\Omega(k)=j,\nu(d)\ge K)|
 \ll_A NL^{-A}.
 \tag{P4}
\]

因此 \(k\) 为素数、两个不同素数之积，乃至固定数目素因子的情形，均可单独处理其典型 \(d\) 部分。

对 \(\nu(d)<K\) 的余项，同时筛 \(d,\ell,k\)，逐模获得
\[
 \ll HL^{-1-\gamma+o(1)},
 \qquad
 \gamma=(\theta-\kappa)\frac{\log C}{\log(8C)}.
\]

让 \(\gamma\) 任意逼近 \(1/2\)，得到
\[
 \boxed{
 \sum_q\max_y |B_q(y;\Omega(k)=j)|
 \ll_{\epsilon,j} NL^{-3/2+\epsilon},
 }
\]
\[
 \boxed{
 \sum_q\max_y |B_q(y;\Omega(k)=j)|^2
 \ll_{\epsilon,j} H^3L^{-3+\epsilon}.
 }
 \tag{P6}
\]

另一份独立推导使用 Ramanujan 和匹配主特征矩，见 [F2_R4_model.md](F2_R4_model.md)。

---

## 八、真实算术上的奇偶抵消比例

这是本轮最后补出的结果。

### 8.1 素数逆元和【已证】

固定素数
\[
 \ell\in[.774H,.776H],
 \qquad K_0=[.514H,.516H].
\]

对 \(A=H^{o(1)}\) 的辅助模数、任意单位剩余类 \(a\)、\(\ell\nmid b\)，证明
\[
 \sum_{\substack{p\in K_0\ {\rm prime}\\p\equiv a\bmod A}}
 e(b\bar p/\ell)
 \ll H^{1-.01}.
 \tag{R3'}
\]

证明使用 Vaughan 分解。Type I 用完整 Kloosterman 和的 Weil 界，Type II 用短区间的逆元加法能量
\[
 \#\{\bar m_1+\bar m_2\equiv
       \bar m_3+\bar m_4\bmod\ell\}
 \ll M^{5/2}H^{o(1)},
 \quad M\ll\sqrt H.
\]

后一项通过对固定逆元和作有理逼近，将同余转成
\[
 (vx-u)(vy-u)=u^2+jv\ell
\]
后计除数得到。

### 8.2 每个 \(N\) 上的真实远对下界【已证】

设
\[
 \pi_N=\frac{\varphi(N)}N,\qquad C=C_{N-1}.
\]

先固定 \(\ell\)，在
\[
 qp\equiv N\pmod\ell
\]
上使用 (R3')，再同时筛 \(q\) 和 \(d=(N-qp)/\ell\) 的平方因子。

得到
\[
 \boxed{
 \sum_{q\in\mathcal Q}
 \sum_{p\in J,\ p\ {\rm prime}}|C(qp)|
 \gg\frac{N\pi_N}{L}.
 }
\]

并且
\[
 \boxed{
 \sum_{q\in\mathcal Q}
 \sum_{\substack{p_1,p_2\in J\ {\rm prime}\\
 |p_1-p_2|>H/L^8}}
 |C(qp_1)C(qp_2)|
 \gg\frac{H^3\pi_N^2}{L^2}.
 }
 \tag{R2'}
\]

这里先合并了每个 \(q,p\) 对应的全部源侧权，已经保留相同 \(d\ell\) 的符号。

对于半素数 \(k=ab\)，取
\[
 H^{.1}<a\le H^{.2}
\]
且 \(a,b\) 均为素数。利用相同的逆元四次矩估计，可以得到同样的两条下界。

### 8.3 正负差的相对节省【已证】

对 \(j=1,2\)，定义
\[
 A_q^\pm=
 \sum_{\substack{k\in J,\ (k,qN)=1\\
 \Omega(k)=j\\
 \pm\mu(k)C(qk)>0}}
 |\mu(k)C(qk)|,
 \qquad T_q=A_q^++A_q^-.
\]

由 (P6) 和 (R2')，
\[
 \boxed{
 \frac{\sum_q|A_q^+-A_q^-|}
      {\sum_q T_q}
 \ll_\epsilon L^{-1/2+\epsilon},
 }
\]
\[
 \boxed{
 \frac{\sum_q(A_q^+-A_q^-)^2}
      {\sum_q T_q^2}
 \ll_\epsilon L^{-1+\epsilon}.
 }
 \tag{R4'}
\]

这给出了真实奇偶抵消的定量比例，适用于每个充分大的偶数 \(N\)。

它没有要求每一个 \(q\) 单独达到这个比例。这里的分母确实来自原始算术解的质量。

完整证明见 [F2_R4_parity.md 第 4 节](F2_R4_parity.md)。

---

## 九、上一轮 (L15) 的两条等差数列

### 9.1 逐对保留局部互斥关系【已证】

令
\[
 a=m_1v-N,\qquad b=m_2v-N,
\]
\[
 D=N(m_1-m_2)=m_2a-m_1b.
\]

对于不整除 \(Dm_1m_2\) 的素数，\(p\mid a\) 和 \(p\mid b\) 给出两个互斥的 \(v\bmod p\) 类。

据此使用相互倒数的两组权
\[
 R_1=z^{\omega(a)-\omega(b)},\qquad
 R_2=R_1^{-1}.
\]

在带权二次矩中保留 Möbius 的局部 Euler 因子，所得对数指数为
\[
 2z+1/z-3.
\]

最优取值 \(z=1/\sqrt2\)，给出
\[
 \eta=3-2\sqrt2=0.171572875\ldots.
\]

从而对上一轮 (L15) 的纯 Möbius 系数及固定光滑 Poisson 频率窗，
\[
 \boxed{
 |\mathcal I(m_1,m_2)|
 \ll N L^{-\eta+o(1)}
 }
 \tag{J3}
\]
在无附加高频复幂时成立。允许
\[
 2\le M\le N^{1/2-\delta}.
\]

上一轮这一步的真实 Möbius 权界约为 \(N L^{o(1)}\)。本轮首次得到固定负对数幂，并扩大了允许的 \(M\) 范围。

### 9.2 真正先对素数族求和【已证】

令
\[
 N^{.20}\le M\le N^{.251},\qquad
 V=N/M,\qquad P=M/L.
\]
定义
\[
 D^{(b)}(n)=
 \sum_{\substack{d\ell=n\\d,\ell\asymp H}}
 \mu(d)b(\ell).
\]

对于任意素数子集 \(\mathcal M\subset(M,2M]\)、\((m,N)=1\)、任意 \(|a_m|\le1\)，证明
\[
\boxed{
 \sum_{\substack{v\asymp V\\(v,N)=1}}
 \left|\sum_{m\in\mathcal M}a_mD^{(b)}(N-mv)\right|^2
 \ll_\epsilon VP^2
 \begin{cases}
 L^{-2+\epsilon},&b=1,\\
 L^{-1+\epsilon},&b=\Lambda.
 \end{cases}}
 \tag{Q1}
\]

这里 Cauchy 确实放到了素数求和之后。

对 (L15) 的原始固定光滑频段进一步得到
\[
 \boxed{
 \left|\sum_{m_1\ne m_2}
 a_{1,m_1}a_{2,m_2}\mathcal I(m_1,m_2)\right|
 \ll_\epsilon NP^2 L^{-2+\epsilon}.
 }
 \tag{Q3}
\]

该式包括完整的正负 \(v\) 范围、真实互素限制和全部素数差。

**适用范围限制：** (Q3) 要求两侧素数权可分离，且频率窗固定。它尚不能直接覆盖全部谱权和一般 (C28)。

详细证明见：

- [F2_R4_lines.md](F2_R4_lines.md)
- [F2_R4_pair.md](F2_R4_pair.md)

---

## 十、素数加法方程的直接圆法

### 已证区域

定义
\[
 S(\alpha)=\sum_{d,\ell\in I}
 \mu(d)\Lambda(\ell)e(\alpha d\ell),
\]
\[
 T(\alpha)=
 \sum_{\substack{q\in\mathcal Q,k\in J\\(k,qN)=1}}
 \epsilon_q1_{N-qk\le y_q}
 \lambda(k)e(\alpha qk).
\]

则原式对偶和是
\[
 \int_{\mathbb T}S(\alpha)T(\alpha)e(-N\alpha)\,d\alpha.
\]

这里允许 \(k\) 为素数、半素数或一般有界权。

本轮将上一轮圆法主弧的宽度加大。对
\[
 \mathfrak A(R)=
 \bigcup_{r\le R}\bigcup_{(a,r)=1}
 \{\|\alpha-a/r\|\le2/(rH)\}
\]
得到
\[
 \int_{\mathfrak A(R)}|S|^2
 \ll L^{16}
 \left(HR+H^{3/2}R^{1/2}+N^{3/4}\right).
 \tag{P7}
\]

故取 \(R=H/L^{4A+100}\)，该区域的贡献达到任意对数幂节省。

### 断点

剩余加法分母为
\[
 H/L^{4A+100}<r\le H.
\]

GRH 可以控制各单个素数特征和，但在这个分母区间内，仍缺少两侧乘积的联合抵消。

特别对于 \(d,k\) 同时为素数的子集，真实符号已经固定。在无穷多个偶数上，这一子集具有
\[
 \gg N/L^2
\]
的质量。半素数分支还有相应的同号下界。

所以不能把 \(d\) 的不同素因子数分支全部拆开，各自要求任意对数幂节省。最终抵消必须跨越这些奇偶分支。

---

## 十一、是否等价于反射版二点 Chowla

### 11.1 可以证明的双向等价【已证】

令
\[
 A_I(n)=
 \sum_{\substack{\ell\mid n\\\ell,n/\ell\in I}}
 \Lambda(\ell),
\]
\[
 D_\varepsilon(m)=
 \sum_{\substack{q\mid m\\q\in\mathcal Q}}\varepsilon_q.
\]

由于 \(q\) 平方自由，
\[
 \mu(q)\mu(qk)=1_{(q,k)=1}\mu(k).
\]

当 \(\ell\) 为素数且 \(\ell\nmid d\) 时，
\[
 \mu(d)=-\mu(d\ell).
\]

真素数幂及 \(d=\ell\) 的例外总量为 \(O(N^{3/4+o(1)})\)。

因此本轮局部平衡块目标与下式双向等价：
\[
 \boxed{
 \sup_{\substack{y<N\\|\varepsilon_q|\le1}}
 \left|
 \sum_{\substack{n\le y\\(n,N)=1}}
 \mu(n)\mu(N-n)
 A_I(n)D_\varepsilon(N-n)
 \right|
 \ll_A NL^{-A}.
 }
 \tag{R}
\]

这是一个带两侧除数权、任意逐模对偶符号的反射二点 Möbius 相关问题。

### 11.2 与普通 Chowla 的区别

普通反射二点问题研究
\[
 \sum_{n<N}\mu(n)\mu(N-n).
\]

(R) 额外保留了：

- 源侧的大素数因子选择；
- 反射侧的平方根量级除数；
- 任意逐模符号；
- 移动端点；
- 任意负对数幂精度。

我没有证明 (R) 与普通二点 Chowla 双向等价。

本轮还构造了一条实序列 \(f\)，满足
\[
 |f(n)|=\mu^2(n),
\]
单变量区间特征和具有根号尺度上界，同时每个充分大 \(N\) 的无权反射和，甚至限制到任一单个剩余类，都满足
\[
 O(N^{3/4}\log N).
\]

但将 (R) 中的 \(\mu(n)\mu(N-n)\) 替换为 \(f(n)f(N-n)\) 后，在无穷多个偶数上仍有
\[
 \gg N/L
\]
的下界。

这个模型没有强制 \(f\) 具有 Möbius 的乘法性。它证明一般的单变量特征界和无权反射界不足以推出所需加权结论，不能用于否定真实 Möbius 命题。

---

## 十二、与上一轮相比新增了什么

| 项目 | 上一轮 | 本轮新增 |
|---|---|---|
| HLD 对应关系 | 尚未对照 | 证明局部 (C21) 与 (125) 的算术目标等价 |
| 两份反射 | 最后一次 Cauchy 后分开 | 精确交叉乘积 (4) 与共同特征公式 (M9) |
| 固定素数对 | \(NL^{o(1)}\) | \(NL^{-(3-2\sqrt2)+o(1)}\) |
| 素数对平均 | 缺联合估计 | 固定光滑窗下 (Q3) 的 \(L^{-2+\epsilon}\) |
| 真 \(\Lambda\) 权 | 单线二次矩遇障碍 | (Q1) 的 \(L^{-1+\epsilon}\) 联合二次矩 |
| 素数及半素数 \(k\) | 标记法不能直接单独截断 | (P4)、(P6) |
| 真实奇偶抵消 | 缺实际质量对照 | (R4') 的逐个 \(N\) 相对节省 |
| 高频定位 | 全局双高频 (C28) | (E9) 与共同特征近满导子 (M9) |
| 绝对值障碍 | 定位到最后一次 Cauchy | (M10) 在精确扣除对角后仍有下界 |
| 与 Chowla 的关系 | 尚无明确双向式 | 带权反射等价式 (R) 及信息差异模型 |

---

## 十三、引用、核验与计算检查

### 13.1 引用的主要输入

本轮仍只允许题给 Dirichlet GRH。

沿用前轮已打开及核对的资料：

- [Huang–Li v2](https://arxiv.org/pdf/2005.03811)，第 4–5 页的扭曲分布陈述及对角剩余类。
- [Moya 修补稿](https://zenodo.org/records/21939906)，引理 4.1、定义 5.1。
- [He–Huang，Acta Arith. 175，Lemma 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740)，GRH 下的 \(1/L(s,\chi)\) 界。
- [Maynard III，Lemma 10.4](https://arxiv.org/pdf/2006.08250)，完整 Kloosterman 和的经典 Weil 界。
- [Bettin–Chandee，Theorem 1](https://arxiv.org/pdf/1502.00769)，周期投影后的非零频估计。
- (Q1)、(Q3) 所用的谱估计依赖前轮 [F2_same.md](F2_same.md) 的 (D16)–(D21)，其中所列 [Drappeau](https://arxiv.org/pdf/1504.05549)、[Pascadi](https://arxiv.org/pdf/2404.04239)、[ABL](https://arxiv.org/pdf/2005.13915) 和 [BHM](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/BHM.pdf) 的公开版本在前轮已检查。本轮没有重新逐页核读这些谱论文。

本轮另外打开了 [Li、Liu、Luo、Song 的公开稿](https://hexagonmath.org/pdf/2612.01196v1) 前两页，检查其普通反射二点结论的陈述。该稿报告 GRH 下普通 Möbius、Liouville 反射和的形式化结果，精度为 \(O_\epsilon(NL^{-1+\epsilon})\)。我没有运行其 Lean 仓库，也没有将其作为已发表输入使用。

另检查了 [Tao 的对数平均 Chowla 论文摘要](https://arxiv.org/abs/1509.05422) 和 [Hughes 公开稿首页](https://arxiv.org/pdf/2612.15815)。它们所述固定仿射形式的量词和本题不同，未作为证明输入。

### 13.2 有限恒等式核验

运行 `D:/anaconda/python.exe -B -X utf8 F2_R4_checks.py`，退出码为 0，输出 `OK`。

| 核验项目 | 检查规模 |
|---|---:|
| (P1) 与 (R) 的形式系数 | 710 个偶数 |
| (E4) 未截断反演 | 333 个偶数 |
| \(Wg\mid(m_1,m_2)\) 条件 | 10,756 组 |
| 公因子反演 | 8,000 组 |
| (Q4) 逆元与整格对应 | 1,519 组 |
| 非对称高斯 Poisson 相位 | 150 组 |
| 局部 Euler 权及平方核 | 1,903 组平方核检查 |
| (E6) 额外导子特征 | 1,108 个 |
| 应消失的 Fourier 系数 | 22,320 个 |

这些检查用于排除符号、整除、相位和归一化错误，没有把有限实验作为渐近估计的证明。

---

## 十四、本轮创建的全部文件

全部位于指定目录 `wsHLF2`。

| 文件 | 内容 |
|---|---|
| [F2_R4.md](F2_R4.md) | 主稿、对象对照、任意粗糙权标记估计、素数分支及加法圆法 |
| [F2_R4_energy.md](F2_R4_energy.md) | 联合乘法能量、混合大筛、(E8)–(E9) |
| [F2_R4_mellin.md](F2_R4_mellin.md) | **核心新稿**，(M1)–(M13)、高频断点及绝对值下界 |
| [F2_R4_lines.md](F2_R4_lines.md) | 两条仿射数列的互斥筛权及逐对估计 |
| [F2_R4_pair.md](F2_R4_pair.md) | 先求素数族再 Cauchy，(Q1)–(Q4) |
| [F2_R4_model.md](F2_R4_model.md) | Ramanujan 模型、固定素因子数的另一证明 |
| [F2_R4_parity.md](F2_R4_parity.md) | 反射 Chowla 等价式、对照模型、逐个 \(N\) 的实际奇偶比例 |
| [F2_R4_checks.py](F2_R4_checks.py) | 有限恒等式核验程序 |

本轮共创建 8 个文件。

此前各轮已创建并保留的 12 个文件为 `F2_proof.md`、`F2_checks.py`、`F2_R2.md`、`F2_R2_checks.py`、`F2_typeII.md`、`F2_BC.md`、`F2_balance.md`、`F2_triple.md`、`F2_switch.md`、`F2_arcs.md`、`F2_log.md`、`F2_same.md`。

---

## 十五、最终判断

本轮尚未证明所需的任意对数幂节省，因而没有完成 Huang–Li 的终局估计，也没有证明哥德巴赫猜想。

但已经把最后的奇偶问题推进到一个新的位置。

**在真实算术侧，素数和半素数余因子分支已经证明存在逐个 \(N\) 的正负抵消。**

**在特征侧，已经证明即使精确扣除对角，逐频率取绝对值仍会损失接近全部尺度。**

我建议下一轮优先保留 (M9) 中的完整中心化乘积，尤其先研究素数分支
\[
 \left(
 \left|\sum_{p\in J}\chi(p)p^{it}\right|^2-\#\mathcal P_J
 \right)
 |F(\chi,t)|^2
\]
及其带小频率平移的版本。

目前最明确的缺口就是该中心化量在近满导子、\(t\asymp\sqrt N\) 的共同特征平均中，能否从已有的固定对数幂抵消提升到任意对数幂。