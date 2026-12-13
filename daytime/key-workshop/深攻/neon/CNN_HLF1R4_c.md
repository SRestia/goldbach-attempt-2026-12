# 非作者核验：Möbius 扭曲和的上界筛估计 (R4) 与第 7 步组合

你是非作者核验者（埋雷式：主动找错、漏、量词错误、平均冒充逐点）。背景：目标是 Huang–Li 的 Möbius 扭曲 EH：Σ_{q≤N^ϑ,(q,N)=1} max_y |Σ_{n≤y, n≡N (q)} Λ(n)μ(N−n)| ≪ N/L^A（L=log N），ϑ>1/2；GRH 视为已证输入。原稿声称在 GRH 下对每个充分大 N，每个模数二进段（含 q=1）上完整扭曲和为 O(N L^{−1/2+ε})——这会推出 Σ_{n<N}Λ(n)μ(N−n) ≪ N L^{−1/2+ε} 对每个 N 成立，是很强的说法，请以"很可能有错"为默认立场核。

论证分两部分：命题 A（k 在 K 个"素数带"里都有素因子时，有任意对数节省；另一路在核）与 (R4)（k 只占少于 K 个带时，用上界筛得 Σ Λ(N−qk) ≪ (N/q) L^{−1/2+ε}）。请核：
1. (R4)：上界筛的对象、筛去的素数集合（K 个带的具体范围）与筛维数；**密度指数 γ 是否真能接近 1/2**——"k 只占少于 K 个带"这一集合的密度为何是 L^{−γ}，与 K、带宽、带的分布的定量关系，逐式代入核对；Λ(N−qk) 那一端的上界筛（Brun–Titchmarsh / Selberg）对 q 的一致性与 log 损失。
2. 第 7 步的组合：命题 A 部分（任意对数节省）与 (R4) 部分（L^{−1/2+ε}）合并后，每个 Q 段的界是否确为 N L^{−1/2+ε}；两部分是否恰好划分（无重叠、无遗漏）；"每个 N"的量词是否一路保持（有无对 N 平均）；逐模 max_y 是否保留。
3. 若 (R4)+第 7 步只在某个参数范围成立，给出精确范围。
可做秒级 Python 小检验（单个脚本 ≤60 秒）。务必在最后一条回答里写出完整核验报告。结论：成立 / 有缺口（列出）/ 错。本任务书自足，不需要读任何本地文件。

---- 原稿相关段落（报告第一节结论、第 5 节对象、第 6–7 节）开始 ----
## 一、结论

**未闭合。** 尚未证明 Huang–Li 所需的扭曲 Elliott–Halberstam 估计，也未证明二元哥德巴赫猜想。

本轮集中攻击了 \(h>N^{0.515}\) 和 \(q,d,\ell\asymp\sqrt N\) 的平衡块，取得了以下部分进展。

| 攻击对象 | 本轮推导达到的界 |
|---|---|
| 完整 \(\Lambda(n)\mu(N-n)\)，保留逐模移动截断 | 每个模数二进段 \(O_\epsilon(NL^{-1/2+\epsilon})\) |
| 真正平衡块 \(q,d,\ell\asymp\sqrt N,\ j=1\) | \(O_\epsilon(NL^{-1+\epsilon})\) |
| 任意 Type II 单块，且 \(j\ge N^{\delta'}\) | \(O_\epsilon(NL^{-3/2+\epsilon})\) |
| \(N^{0.515}<h\le N^r,\ r<377/704\)，固定 \(d,\ell\) 两个尺度，合并全部 \(j\) | \(O_\epsilon(NL^{-2+\epsilon})\) |
| 上述区间，\(k\) 含指定短素因子 | 任意次对数节省 |
| 真实 Type II，\(k\) 含指定正幂大小的素因子，满足下文参数条件 | 固定幂次节省 |
| 平衡块，模数权为乘性权并满足相应截点条件 | \(O_\epsilon(NL^{-3/2+\epsilon})\) |
| 直接哥德巴赫计数的偶数因子替换 | 误差 \(O_\epsilon(NL^{-1+\epsilon})\) |

这里 \(L=\log N\)。全部结论均以逐个充分大的偶数 \(N\) 为目标，仅允许 Dirichlet GRH，包括 ζ 的情形。

**核验状态说明。** 以下“已证”表示本轮已经写出证明推导。多项关键推导经过组内交叉复核，仍须 Ji-Lab 项目安排非作者核验。特别是有限矩的大位移转移、谱大筛及其放大论证，不应直接视为已经发表或通过项目正式核验的定理。

完整索引已保存为 `F1_round2.md`。

---



### 5. 【已证】确定真实 Type II 对象

以下统一使用

\[
n=d\ell j,\qquad N-n=qk,\qquad h=d\ell.
\]

困难部分为

\[
\mathcal V(\mathcal C)=
\sum_{\substack{q\sim Q\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{d\ell j+qk=N\\
d\ell j\le y\\
d>U,\ \ell>V\\
\mathcal C}}
\mu(d)\Lambda(\ell)\mu(qk)
\right|.
\]

\(\mathcal C\) 表示相应的固定区间或因子限制。

根据委托人通报，HLD 已通过非作者核验的部分为

\[
N^{0.456}\le q\le N^{0.51},
\qquad h\le N^{0.515}.
\]

本轮没有重复攻这一已覆盖区域。我没有打开 HLD 的报告文件，该核验状态依据用户提供的信息。

---



## 四、核心进展一：平衡块的有限矩估计

### 6. 【已证，重点待核】足够多素因子标记时任意对数节省

选参数

\[
0<\kappa_0<\theta<1/2,\qquad
2\theta+3\kappa_0<1,
\]

以及固定 \(c\ge2\)。令

\[
w_1=L^{\kappa_0},\qquad
w_{i+1}=8cw_i,
\]

定义素数带

\[
\mathcal P_i=
\{p:e^{w_i}<p\le e^{cw_i},\ p\nmid N\},
\qquad cw_i\le L^\theta.
\]

令 \(W(x)\) 为含有 \(x\) 的素因子的带数。

这些带的素数倒数质量指数为

\[
\gamma=(\theta-\kappa_0)
\frac{\log c}{\log(8c)},
\]

可以任意接近 \(1/2\)。

本轮得到以下两个命题。

**命题 A。** 对任意 \(A>0\)，存在充分大的固定整数 \(K=K(A)\)，使

\[
\boxed{
\sum_{\substack{q\le N\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{d\ell j+qk=N\\d\ell j\le y\\
d,\ell>N^\delta\\ W(k)\ge K}}
\mu(d)\Lambda(\ell)\mu(qk)
\right|
\ll_A NL^{-A}.
}
\]

允许额外限制 \(d,\ell,j,d\ell\) 的区间，包括 \(j=1\)。

**命题 D。** 当

\[
N^\delta\le q\le N^{1-\delta},
\qquad d,\ell\ge N^\delta
\]

时，上述标记条件可进一步扩大到

\[
\boxed{\max\{W(k),W(d),W(j)\}\ge K.}
\]

仍保留任意逐模相位与独立截点。

#### 证明的关键步骤

1. 从 \(K\) 个占据的素数带各抽一个素数，将其乘积记为 \(a\)。
2. 把模数相位、剩余因子与选取重数合并，形成 \(m\ell+ah'=N\) 的双线性和。
3. Cauchy 后出现精确相关方程

   \[
   bm\ell-ars=N(b-a).
   \]

4. 比较核保留 \(N\mid bm\ell-ars\) 的限制。用 GRH 与乘法特征高矩处理比较部分。
5. 对余差建立有限矩估计，将格点放进指数为 \(N\) 的子格，保留行列式除以 \(N\) 后的整数结构。
6. 通过根剩余类的均匀计数、完整 Kloosterman 和及张量矩转移完成标记部分。
7. 再处理交换两侧时出现的公共因子、合数端点与小模条件。

详细证明分别在：

- `F1_moments.md`，命题 A、式 (6)、(10)、(12)、(15)。
- `F1_mirror.md`，命题 C、D，式 (M1)–(M3)。

方法受到 [Scott Hughes 预印本](https://arxiv.org/pdf/2612.15815) 第 4–8 节启发。其固定移位结果不能直接代入这里的 \(N\)。本轮另行推导了大位移转移部分，没有把该预印本作为已发表定理输入。

**关键限制。** 当前选用的矩参数为

\[
J_0\asymp L^{\kappa_0},\qquad
R_0\asymp L^{\theta+2\kappa_0}.
\]

路径及根剩余类的总复杂度需要

\[
R_0(J_0+1)L^\theta=o(L).
\]

这产生 \(2\theta+3\kappa_0<1\) 的约束。当前证明不能将标记带直接扩到 \(\exp(L^{0.95})\)。

### 7. 【已证】完整 \(\Lambda\) 的逐点、单尺度估计

将命题 A 与 Vaughan 前三项合并。短除数项带禁用素数条件时使用精确恒等式

\[
\mu(k)1_{(k,\Pi)=1}
=
\sum_{\substack{a\mid k\\p\mid a\Rightarrow p\mid\Pi}}
\mu(k/a).
\]

利用 Rankin 截断处理较大的光滑因子，得到

\[
\boxed{
\sum_{\substack{q\le N^\sigma\\(q,N)=1}}
\max_{y<N}
\left|
\sum_{\substack{n\le y\\q\mid N-n\\
W((N-n)/q)\ge K}}
\Lambda(n)\mu(N-n)
\right|
\ll_A NL^{-A}.
}
\tag{R2}
\]

对其余 \(k\)，利用真实 \(\Lambda\) 的素数幂支撑、CRT 和 Bonferroni 上界筛，逐个 \(q\) 得

\[
\sum_{\substack{1\le k<N/q\\W(k)<K}}
\Lambda(N-qk)
\ll_{\epsilon,\sigma,K}
\frac Nq L^{-1/2+\epsilon}.
\tag{R4}
\]

因此，对每个固定 \(0<\sigma<1\)，

\[
\boxed{
\sum_{\substack{q\sim Q,\ q\le N^\sigma\\(q,N)=1}}
\max_{y<N}|T_q(y)|
\ll_{\sigma,\epsilon}NL^{-1/2+\epsilon}.
}
\tag{R1}
\]

特别地，取 \(Q=1\) 给出

\[
\max_{y<N}
\left|\sum_{n\le y}\Lambda(n)\mu(N-n)\right|
\ll_\epsilon NL^{-1/2+\epsilon}.
\]

中心化版本和不加额外区间的完整 Vaughan 余项也满足相同的单尺度界。

证明见 `F1_frontier.md`。

---


---- 原稿结束 ----
