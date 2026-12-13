# Ji-Lab｜哪些哥德巴赫结果值得给 goldbach.tech？（完整修订版）

**2026-12-13，建议只作路线交流。** 首选一份 3–4 页的说明，把 [Huang–Li 型移动截点题](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-moving-cut-signed-dispersion)与 HL0、Century B0 的单端点归约并排，末页加 B1 的显式门槛。B1 从“暂缓”升到首包，理由是起点、余量和计算都能逐条核查。它换了核，不能把常数搬给原题。若只收能直接验收的 Lean 解答，本批仍不值得投。

**第二项有独立用途。** 给研究因子窗口或奇偶障碍的人，04/08 比一份泛泛的反模型说明更值得看。下文将模型代入两道实际题的连续版本，能分辨哪一项会排除该模型。可按需单发。13–16 给了具体新问题和可能复用的换元，均未补上决定性的界。没有强哥德巴赫证明，未向任何平台提交或联系。

## 一、对方在做什么

本轮只读查询[研究台总览](https://www.goldbach.tech/api/overview)和[目录](https://www.goldbach.tech/api/catalogue-status)，版本标识 `944da691d2`，总览返回发布 7,284、验收 5,791、开放 1,106。数字会变，以下按各题的 `proved` 与 `resolved` 辨别通过、反驳和未决。已核[公开仓库首页](https://github.com/CGandGameEngineLearner/goldbach-proofs)。沿用上轮 [main 快照 d12c93c437](https://github.com/CGandGameEngineLearner/goldbach-proofs/tree/d12c93c437b2ed7ad3359c96b7c1452314d74837) 的文件、提交与规则记录，路径相对该版，Lean 文件简称位于 `lean/Conjectures/Goldbach/`。下文“未见同式”仅限查过的公开材料，不作原创性判断。

- **终点与圆法。** [逐点正性父题](https://www.goldbach.tech/api/task?lemma=L-goldbach-binary-pointwise-positivity)仍未决。要求每个偶数 \(N\ge4\) 的真素数对数权卷积严格为正。已有主弧下界与合成步骤，缺[每个目标的次弧实部下界](https://www.goldbach.tech/api/task?lemma=L-goldbach-arc-minor-saving)。B22 已把一部分误差压至 \(O(N^{125/128})\)，仍要控制同一批因子的逆元和减宽弧项。[B22 原题](https://www.goldbach.tech/api/task?lemma=L-goldbach-frontier-type2-b2-b2)的因子带为 \((N^{1/4},N^{1/3}]\)。见 `research/strong-goldbach.lean`、`research/ROADMAP.md`、`research/local-progress/README.md`。
- **五次根粗筛。** 在 \(N/3<p<2N/3\) 且 \(N-p\) 无不超过 \(N^{1/5}\) 的素因子的候选中，记总数 \(M\)、Liouville 和 \(L_\lambda\)、三因子数 \(T_3\)、真素数补数数 \(P\)。已有质量下界和 \(2P=M-L_\lambda-2T_3\)，缺同一集合的 [\(10T_3\le3M\)](https://www.goldbach.tech/api/task?lemma=L-goldbach-rough-fifth-triples) 和 [\(L_\lambda\le(2/5-\eta)M\)](https://www.goldbach.tech/api/task?lemma=L-goldbach-rough-fifth-liouville)。具体还缺[六次根前缀 \(M/12\)](https://www.goldbach.tech/api/task?lemma=L-goldbach-rough-mobius-sixth-prefix)及[六次根至五次根分层损失 \(M/6\)](https://www.goldbach.tech/api/task?lemma=L-goldbach-rough-mobius-least-factor-strip)。见 `research/rough-reflected-primes.md`、`RoughFifthBridge.lean`。
- **反射相关和奇偶障碍。** 已有[阻尼及平方层](https://www.goldbach.tech/api/task?lemma=L-goldbach-liouville-reflected-moments)、[无窗口反射二点相关](https://www.goldbach.tech/api/task?lemma=L-goldbach-binary-chowla-moebius)、[固定模式 Type II](https://www.goldbach.tech/api/task?lemma=L-goldbach-chowla-reflected-type-ii-bilinear)。红队 A 已构造[匹配 Huang–Li 两族统计的零配对替代权](https://www.goldbach.tech/api/task?lemma=L-goldbach-red-team-a-huang-li-twisted-shadow)。[真实漏点是否必然违反蓝组测试](https://www.goldbach.tech/api/task?lemma=L-goldbach-liouville-red2-missed-target)仍未决。关键是保留真实素数支撑和能识别该偶数的联合信息。见 `research/checkpoint/进度审计3(2026-12-05).md`、`research/paper-ports/CorrelationSourceAudit.md`。
- **上轮所见的近期活动。** [总览](https://www.goldbach.tech/api/overview)按活跃项排序，例外集、次弧截断、Type II、Farey 逆元筛、五次根粗筛居前。12 月 12 日研究目录更新包括 [B22 非等尺度](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/e52f454f8f)、[陈氏筛接口](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/58bb08ff41)、[32 个定理移植](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/5d8a75b491)。13 日主线可见[固定偶数三素数模短双线性](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/b45bebc7a8)、[混合幂稀疏性](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/1e16ae4b5e)、[Linnik 二幂支撑](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/26805078dd)。例外集、移位表示、有限区间都还要另接逐点终点。见[主线记录](https://github.com/CGandGameEngineLearner/goldbach-proofs/commits/main.atom)和[研究目录记录](https://github.com/CGandGameEngineLearner/goldbach-proofs/commits/main/research.atom)。
- **约 105 分的题。** [模 105 证书](https://www.goldbach.tech/api/task?lemma=L-goldbach-cert-105)结算为 1 分，[偶数 Liouville 题](https://www.goldbach.tech/api/task?lemma=L-goldbach-binary-chowla-liouville)和 [Möbius 题](https://www.goldbach.tech/api/task?lemma=L-goldbach-binary-chowla-moebius)本次分别显示 370、334 分。未找到把“105 分”与题名相连的可靠记录。上轮列出的相关成果涉及 **1969 年二元 Corrádi–Kátai 猜想**，即对全体正整数 \(N\to\infty\)，\(\sum_{1\le n<N}\lambda(n)\lambda(N-n)=o(N)\)，并有 Möbius 版本。其[论文](https://hexagonmath.org/2612.01196v1)明列 Dirichlet GRH，[独立 Lean 仓库](https://github.com/Goldbach-Proofs/binary-goldbach-chowla)调用所附 `New.grh`。主仓 `research/paper-ports/CorrelationSourceAudit.md` 也说明这一区别。本轮未重开这篇论文及独立仓，不能确认它就是所问的题。

**Huang–Li 的需求。** 本轮复查 [路线图](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e0f42bed52b4ce99e698eecda11ebf792958eeec/research/ROADMAP.md)、[蓝队前缀题说明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e0f42bed52b4ce99e698eecda11ebf792958eeec/research/problems/goldbach/routes/rough-fifth-parity/tasks/L-goldbach-blue-moebius-reflected-prefixes.json)与 [粗筛说明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e0f42bed52b4ce99e698eecda11ebf792958eeec/research/rough-reflected-primes.md)的相关段落。对方已明确指出，从前缀抵消到扭曲分布还要处理 \(\Lambda\) 权、中心项、幂尺度模数和累积误差。因而值得给的是具体转换和可核常数，单独提醒有这些困难价值很低。 **另外两处需求。** [有效阈值桥](https://www.goldbach.tech/api/task?lemma=L-goldbach-effective-arc-endpoint-bridge)已通过，缺实际界与有限覆盖，详见第三节。[有符号因子与移位窗](https://www.goldbach.tech/api/overview)已有[固定单纯形密度上界](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-reflected-primes-on-fixed-factor-simplex)，仍缺指定窗口的常数，例如[三素数盒](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-separated-three-prime-box-signed-deficit)，详见第四节。

**如何贡献。** [README](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/d12c93c437/README.md)、[AGENTS](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/d12c93c437/AGENTS.md)、[贡献规则](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/d12c93c437/CONTRIBUTING.md)及 `research/problems/README.md` 区分两类交付。正式证明按冻结声明、模块及路径写 Lean 4.36.0，锁定 Mathlib，交 Jenkins 核验。反驳须证明原命题的否定。路线建议应列双语命题、出处、依赖、下一条可独立核验的引理，交第二人核对。新题在 `research/problems/goldbach/routes/<路线>/tasks/`。拆题要求证明子命题合推父题，[该题](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-moving-cut-signed-dispersion)当前 `takes_cuts=false`。文献、勘误和反模型可供研究审阅，不能直接抵作已验收证明。见 `lean/CheckLemma.lean`、`lean/lean-toolchain`、`lean/lake-manifest.json`。

## 二、逐项取舍

令 \(L=\log N\)。价值按能否帮助对方目前的具体题目评定。上半表沿用上轮 goldbach-pure 及核验报告的判断，A、D、F2、B 等估计均按我方 **Dirichlet GRH 条件稿**处理。

| 产出 | 价值 | 理由 | 对应路线或需求 | 他们是否已有 | 建议形式 |
|---|---|---|---|---|---|
| HL0 式 (18) 移动截点、式 (16) 后互素条件 | 低 | 前者 Moya 已修补。后者若漏掉 \((z,N)=1\)，偶数 \(N\) 取 \(z=2\)，实际只有 2 的幂，主项却是 \(N\) | [移动截点](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-moving-cut-signed-dispersion) | 题面已保留截点与互素。未发现仓库有此错误 | 半页文献注，不报仓库漏洞 |
| HL0 §十，单端点 \(Y,T\) | **中** | 可把移动、中心化的单侧问题接到定端点，避免误删尾段。解析难点仍在 | 同上及 `RedAMovingCutBoundaryTotal.lean` | 已有 \(0.49\to0.495\) 边界和 `MobiusComplementaryCutoffs.lean`。未见下节完整对照 | **与 B0 合稿**，列有限恒等式与误差 |
| HLF1 命题 A 的 \(q=1\) 推论 | 无 | 取既有题 \(d=1\)，分部求和再补高次素数幂，即得同阶最大前缀 | [固定奇平方层](https://www.goldbach.tech/api/task?lemma=L-goldbach-blue-reflected-moebius-square-prefixes) | 已验收，见 `BlueReflectedMoebiusSquarePrefixes.lean` | 不单送 |
| 命题 A 标记块、R1 及 HLB 全局界 | **中** | 可比较任意逐模相位、独立截点和幂尺度模数下的假设。全局 \(NL^{3/2+\epsilon}\) 仍远超 \(o(N)\) | [Aquila 小模段](https://www.goldbach.tech/api/task?lemma=L-goldbach-alpoge-aquila-centered-mobius-polylog-moduli)、[大模段](https://www.goldbach.tech/api/task?lemma=L-goldbach-alpoge-aquila-large-moduli-mobius-cofactor-bilinear) | 有 `ChowlaHadicMomentTransfer.lean` 等工具，已直接引用 Aquila。未见完全相同的 GRH 版 | 先给一页假设对照，按需提供完整证明 |
| HLD r2 Maynard 块、低频 | 低 | 连续区间 \(N^{.456}\le q\le N^{.51}\) 仍限 \(h\le N^{.515}\)。低频 \(N^{.99+o(1)}\) 留下高频 | [B22](https://www.goldbach.tech/api/task?lemma=L-goldbach-frontier-type2-b2-b2)、[CRT 非零频](https://www.goldbach.tech/api/task?lemma=L-goldbach-alpoge-aquila-source-vaughan-crt-nonzero-modes) | 有相邻归约，变量和权不同 | 仅按需给参数表 |
| HLD r3 (141) | 中 | 固定平衡盒完成频率后逐 \((q,d)\) 取绝对值，主量 \(\asymp N(\varphi(N)/N)^2\)，在 \(N=2^j\) 上为 \(N\) 级。只排除该操作 | [双源 Vaughan 远距相关](https://www.goldbach.tech/api/task?lemma=L-goldbach-alpoge-aquila-high-product-source-vaughan-correlation)的方法审查 | 未见同盒渐近。不能反驳其不同权的题 | 若对方采用同样取绝对值步骤，给一页警示 |
| HLD r4 (188)、(194) | 低 | \(M_0=\sqrt N\) 时远距误差含 \(M_0^3L^{-2}\exp(C\sqrt{\log L})\)，只够固定 \(A<2\)。(194) 仍有大素因子窗、除数权和独立截点 | 上述远距题、`BinaryChowlaMoebius.lean` | 已有无窗版本。窗口版未见，任意负对数幂未证 | 写成待证引理，勿称标准 Chowla 等价 |
| HLF2 (P6)/(R4′) | 低 | 固定 \(j=\Omega(k)\) 仅在指定平衡块由源侧 \(\mu(d)\) 相消。相对比例只核到 \(j=1,2\)，按模数汇总 | [五次根三因子](https://www.goldbach.tech/api/task?lemma=L-goldbach-rough-fifth-triples) | 已有部分因子带，见[状态表](https://www.goldbach.tech/api/catalogue-status)。其对象为完整补数 \(qk\) | 不送作粗筛解答 |
| 第五轮 (212)、(213)、精度账及 \(D_s\) | 低 | 影子改反射侧，保留高命中块但破坏未标记乘法关系。合并小因子标签不能保留任意模数相位。未过非作者核验 | [Huang–Li 红队](https://www.goldbach.tech/api/task?lemma=L-goldbach-red-team-a-huang-li-twisted-shadow) | 他们改素数源权，考察零自卷积。逻辑对象不同 | 暂留内部，复核后再列输入清单 |
| Century B0 + HL0 | 中 | 保留反射 Möbius 核，明确平方自由、严格截点、平方因子尾和任意负对数幂误差。与 HL0 重叠 | [移动截点](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-moving-cut-signed-dispersion) | [边界总和](https://www.goldbach.tech/api/task?lemma=L-goldbach-red-a-moving-cut-boundary-total)已过，未见整体单端点式 | 合入首稿，勿重复计功 |
| B1 显式单侧归约 | **中，首包新增** | 对全部待验偶数有具体常数，换成 \(\mu(d)\)，下界未证 | [阈值合并](https://www.goldbach.tech/api/task?lemma=L-goldbach-threshold-coverage)、[Aquila 大模](https://www.goldbach.tech/api/task?lemma=L-goldbach-alpoge-aquila-large-moduli-mobius-cofactor-bilinear) | 有合并逻辑和局部同核题，未见同权同起点 | 一页独立命题，按需给推导及双证书 |
| B2 原核显式版 | 中 | 保留 \(\mu(q)\mu(qd)\)，两段权和尺度差异大 | [移动题](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-moving-cut-signed-dispersion)、[Aquila 小模](https://www.goldbach.tech/api/task?lemma=L-goldbach-alpoge-aquila-centered-mobius-polylog-moduli) | 有相同内和，未见两段常数。欠中心化估计 | 附录列两段门槛及支撑，不作原题解答 |
| 01–03、B3–B4 | 中 | 半长折线权与阶跃误差有量化，非显式，不能负担整个对数权 | [互补截点](https://www.goldbach.tech/api/task?lemma=L-goldbach-mobius-complementary-cutoffs) | [平方自由半长消去](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-squarefree-half-moebius-cancellation)已过，未见相同带权平均 | 仅给估计、范围和失效例 |
| B5、04、08 | **中，单独备选** | 04 的具体参数可测两道窗口，08 允许任意固定不足全长的子分拆。B5 的测试较弱 | [红队 A](https://www.goldbach.tech/api/task?lemma=L-goldbach-red-team-a-huang-li-twisted-shadow)、[因子窗口](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-reflected-balanced-semiprime-window-cap) | 已有整数替代权，未见同一连续有限层构造 | 先给两页例子，另附一般证明 |
| B6–B7 | 中 | 压到两个非负层，尚缺总上界，权与窗口不同 | [固定单纯形](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-reflected-primes-on-fixed-factor-simplex)、[五次根三因子](https://www.goldbach.tech/api/task?lemma=L-goldbach-rough-fifth-triples) | 四倍密度有对应，未见相同两层预算 | 仅按需交权函数和误差表 |
| 05–07、09、B11、B17–19 | 低 | 删短商、改三游离变量或舍部分层，仍缺真实长商偏差 | [三素数模短双线性](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-short-bilinear-three-prime-moduli) | 对方限素数分解和模数带，未见同式 | 需先列每个变量的支撑和权，再谈适用性 |
| 10、11–12 | 低 | 扫描只作探索，放大和回路换元缺 (80)、(88) | [Type II](https://www.goldbach.tech/api/task?lemma=L-goldbach-frontier-type2-b2-b2) | 有相邻逆元问题，未确认同一矩估计 | 内部留存 |
| 13、B26 | 低 | 固定 \(N\) 的协方差只有同阶界。B26 另换导子，仍差符号 | [小加数协方差](https://www.goldbach.tech/api/task?lemma=L-goldbach-near-critical-small-summand-covariance) | 该题在偶数上平均，尺度不同 | 不单送 |
| 14、signed/55 | 中 | 给出单个模数上可明确审查的充分常数，尚未达到 | [逐点正性](https://www.goldbach.tech/api/task?lemma=L-goldbach-binary-pointwise-positivity)、[短零点题](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-short-zero-parity-fixed-even-gap) | 后者已被反驳，权及结论不同。未见同协方差 | 按需给一页条件及有理数核算 |
| 15–16 | 中 | 指定因子、不同素数积及普通模数采样。省幂在转换误差中 | [采样卷积](https://www.goldbach.tech/api/task?lemma=L-goldbach-sampled-correlation)、[次弧](https://www.goldbach.tech/api/task?lemma=L-goldbach-arc-minor-saving) | 有完整离散网格，未见同一稀疏模数平均 | 先给有限正交式，再分无条件核、GRH 应用两条 |

**两处容易误判。** [Hughes 定理 3](https://arxiv.org/pdf/2612.15815#page=2)的平移固定。我方尝试对每个充分大偶数重做行列式格和矩转移，真正值得比较的是每段 \(q\sim Q,\ q\le N^\sigma,\ (q,N)=1\) 上最大前缀绝对值之和 \(\ll NL^{-1/2+\epsilon}\)，其中 \(\sigma<1\) 固定。[Aquila 定理 A、§9.2](https://hexagonmath.org/pdf/2612.00985v1)在额外行列式输入下已有相近强度，且有额外小进程。要先说明我方怎样补齐这些输入。对方大模题要求换元后 \(N/L^{24}\) 的有符号预算，不能直接套用我方界。五次根粗补数还会完全避开我方的次幂尺度标记素数带。

另据 `CHLF2_r4_out.md`，在 \(q>\sqrt N\) 的固定指数宽带，单独抽出完整 \(\Lambda\) 的素数 \(k\) 片，逐模取绝对值再加 \(\log q\) 权，已有 \(\gg NL\) 的下界。这纠正了交接稿中“全部尺度”的读法。它也不能下推到允许各片相消的 \(T\)。

## 三、首包的数学内容与阈值

### 1. 同核单端点与移动截点

以下保留上轮把 `HL0_r1.md` §十、`CHL0_10_out.md` 与[冻结题面](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-moving-cut-signed-dispersion)拼接得到的**待复核推导**。取 \(m=N-n,\ \alpha=N^{.49},\ K=N^{.51}\)，记
\[
A_q=\sum_{\substack{1\le n<N\\q\mid N-n}}\Lambda(n)\mu(N-n),\quad
Y=\sum_{\substack{2\le q\le K\\(q,N)=1}}\mu(q)\log q\, A_q,\quad
T=\sum_{\substack{2\le q\le K\\(q,N)=1}}\log q\,|A_q|.
\]

设 \(D\) 是对方原题的 discrepancy，含 \(q<m/\alpha\)、\(\log(q/m)\) 和中心化因子 \(\mathbf1_{q\mid m}-1/\varphi(q)\)。用 \(\mathfrak S=\mathfrak S(N)\) 表示题面奇异级数，\(G=\sum_{n<N}\Lambda(n)\Lambda(N-n)\)。

1. **核对符号。** 在 \((m,N)=1\) 时，非中心部分的内核满足
\[
\mu(m)\!\!\sum_{\substack{q\mid m\\q<m/\alpha}}\!\mu(q)\log(q/m)
=\mu^2(m)\left(\Lambda(m)+\sum_{\substack{r\mid m\\r\le\alpha}}\mu(r)\log r\right).
\]
令 \(r=m/q\) 即得。非互素时源项只可能来自底素数整除 \(N\) 的素数幂，另计误差。小除数项按 \(\mu^2(m)=\sum_{b^2\mid m}\mu(b)\) 展开，保留 \(([b^2,r],N)=1\)，用普通 Bombieri–Vinogradov 及 [Huang–Li 引理 1、§3](https://arxiv.org/pdf/2005.03811#page=5) 得 \(-\mathfrak S N+o(N)\)。
2. **中心项不能直接删。** 被减去的内核 \(\sum_{q<m/\alpha,(q,N)=1}\mu(q)\log(q/m)/\varphi(q)\) 在 \(m\ge N^{.745}\) 时为 \(-\mathfrak S\) 加任意负对数幂误差，短尾为 \(O(N^{.745}L^3)\)。可直接用下引 Goldston–Yıldırım 引理 2.1，取 \(R=m/\alpha\ge N^{.255}\)，将对数拆成 \(-\log(R/q)-\log\alpha\)。若 \(R\) 是整数，单独扣掉等号项，费用至多 \(\log\alpha/\varphi(R)\)。因此 \(D=G-\mathfrak S N+\mathfrak S A_1+o(N)\)。
3. **换切法。** 从 \(\Lambda(m)=\sum_{dq=m}\mu(d)\log q\) 出发，乘 \(\mu^2(m)\) 后单列高次素数幂误差。\(q\le K\) 给 \(Y\)，\(q>K\) 保留严格条件 \(n<N-Kd\)。截平方因子至 \(b\le L^B\) 后，普通侧模数至多 \(N^{.49}L^{2B}\)，可进 BV。按 HL0 §十的主项计算得 \(G=\mathfrak S N+Y+o(N)\)。这一切分本身无需 GRH。Century `bridge/B0_交接第48行核查.md` 进一步把真素数对卷积写成同样两项加 \(O_{A,\beta}(NL^{-A})\)，其中 \(K=N^\beta\)，固定 \(1/2<\beta<1\)，\(A>0\)。这条精度只指 B0 的普通分布侧。
4. **可交出的关系为**
\[
\frac{D}{\mathfrak S N}=\frac{Y}{\mathfrak S N}+\frac{A_1}{N}+o(1).
\]
用对方[已验收前缀界](https://www.goldbach.tech/api/task?lemma=L-goldbach-blue-reflected-moebius-square-prefixes)得 \(A_1=o(N)\)。因此允许缩小固定裕度后，原题等价于某个 \(0<\delta<1\) 下最终 \(Y\ge-(1-\delta)\mathfrak S N\)。**这个下界仍未证明。** \(|Y|\le T\)，故 \(T=o(N)\) 是更强的充分条件，甚至给出 \(G=\mathfrak S N+o(N)\)。它没有给出有效阈值。宽带约有 \(L\) 个二进段且每段另付 \(L\) 权，均匀做到每段 \(o(N/L^2)\) 足够，当前差约 \(3/2\) 个对数幂。

上轮和本轮均用整数比较严格截点，按素数对数的系数精确检查两种切分，遍历 \(4\le N\le500\) 的偶数和 \(1\le m<N,\ (m,N)=1\)，25,414 组通过。仅检验有限恒等式。对方已有 `RedAMovingCutBoundaryDyadicExperiment/Term1Reduction.lean` 中的互补换元，建议只讨论上述整体转换。对红队替代权 \(h\)，这条推理计算的是 \(h*\Lambda\)，不能推出 \(h*h>0\)。

**为何保留 B0。** 令 \(P_2(N)\) 为有序真素数对的对数乘积和，\(M_N=\mathfrak S(N)N\)。当 \(m=qd\) 时，\(\mu^2(m)\mu(d)=\mu(q)\mu(m)\)。例如 \(q=d=3\) 时，直接把 \(\mu(d)\) 换成 \(\mu(q)\mu(m)\) 会把 \(-1\) 写成 0。B0 先乘平方自由指标，再将大段的 \(d\) 写成 \(gc,\ g=(d,b)\)，使 \([d,b^2]=b^2c\)。主项用 [Goldston–Yıldırım 引理 2.1](https://math.colgate.edu/~integers/d5/d5.pdf#page=16) 时须验证 \(bN\) 为偶数且 \(\log(bN)\ll\log(u/(Kg))\)，因此另切 \(u<N^{(1+\beta)/2}\)。其余主项与 \(g\) 无关，由 \(\sum_{g\mid b}\mu(g)\) 只留下 \(b=1\)。这给出了值得复核的细节。上面对 \(D\) 的转换仍另需中心项，不能借 B0 抹去。若只给 \(Y\ge-M_N+\delta N\)，可推大偶数正性，却不能直接替代题面的固定相对裕度。

### 2. B1 的起点能接哪里

令 \(C=4\cdot10^{18}\)。对每个偶数 \(N\ge C\)，B1 在 Dirichlet GRH（含 RH）下取
\[
 K_1=\tfrac12\sqrt N L^3,\quad K_2=16K_1,\qquad
 w(q)=\min\{\log q,\log K_1\,(\log(K_2/q))_+/\log16\}.
\]
记
\[
 Y_1=\sum_{\substack{q\ge1\\(q,N)=1}} w(q)
        \sum_{1\le d<N/q}\mu(d)\Lambda(N-qd).
\]
稿件给出 **\(P_2(N)>1.05N+Y_1\)**，不限制 \((q,N)=1\) 的版本也有同一下界。故逐偶数 \(Y_1\ge-1.05N\) 足够，**这一步没有证明**。两版都没有 \((q,d)=1\) 要求，\(w(1)=0\)。在不限互素的版本中由 \(\Lambda=\mu*\log\) 精确分拆，普通侧为 \(\log q-w(q)\)，对应两条 \(n<N-K_i d\) 的严格截点。这里没有乘 \(\mu^2(qd)\)，也没有题面 \(D\) 的中心化项。

- **常数可复核。** 主项下界取 \(1.180N\)。依次扣除进程误差 \(0.124N\)、去高次素数幂 \(0.000002N\)、限制互素 \(0.000114N\)，余 \(1.055884N\)，才放宽到 \(1.05N\)。所用 [Ernvall-Hytönen–Palojärvi 定理 3](https://arxiv.org/pdf/2003.01925#page=2) 对 \(x\ge2\)、模 \(d\ge3\) 的互素类要求该模及其约数的 GRH，模 1 另处理。[Ramaré 定理 1.5、推论 1.6](https://ramare-olivier.github.io/Maths/mcom2914.pdf#page=3) 给出 \(x\ge16,3155\) 的两段界。定点证书只把单变量引理的有限段核至 \(10^6\)，大参数仍靠解析估计。
- **最近的同核题。** [Aquila 大模](https://www.goldbach.tech/api/task?lemma=L-goldbach-alpoge-aquila-large-moduli-mobius-cofactor-bilinear)未决。取其 \(a=h=1,v=q,m=d\)，在 \(L^{70}\le q\le N^{.4999}\) 上内和正是 B1 的内和。如果该题成立，对区间分部求和可给这一段的加权和 \(O(N/L^{23})\)。这是题面推出的条件结论。在这里假定中间区间非空。两边 \(q<L^{70}\) 及 \(N^{.4999}<q<K_2\) 仍需处理，且该题只有最终成立的量词。小模题用 \(\mu(qd)\) 和中心化，不能补上这个缺口。起点处甚至 \(L^{70}>N^{.4999}\)。
- **阈值在哪里接。** [有效弧桥](https://www.goldbach.tech/api/task?lemma=L-goldbach-effective-arc-endpoint-bridge)要求 \(n\le B\) 的真素数权正性，以及 \(n>B\) 的主弧实部至少 \(cn\)、次弧实部至少 \(-cn/2\)。B1 只管总卷积。若补齐 \(Y_1\)，可取 \(B=C\)，用[正性与素数对的提取](https://www.goldbach.tech/api/task?lemma=L-goldbach-prime-weight-extraction)和[阈值合并](https://www.goldbach.tech/api/task?lemma=L-goldbach-threshold-coverage)的思路直接接有限端。后一题的切法为 \(n<B,n\ge B\)。如有限端覆盖至 \(C\)，也可选 \(B=C+1\)。
- **有限覆盖分开验。** [总览](https://www.goldbach.tech/api/overview)中的 effective-threshold-bridge 记载已发表计算到 \(C\)，其文字标有 11 月 29 日。[整段至 \(C\)](https://www.goldbach.tech/api/task?lemma=L-goldbach-even-prime-pairs-up-to-4e18)本次仍未决。[末段](https://www.goldbach.tech/api/task?lemma=L-goldbach-finite-standard-4e18-rolled-tail)和 [\(C+524290\) 至 \(C+786432\)](https://www.goldbach.tech/api/task?lemma=L-goldbach-finite-post-boundary-through-786432)分段已过。不能从这些记录推断整个前缀已在 Lean 通过，也不把旧总览中的下一缺口当成实时缺口。B1 即使补完也只给 GRH 条件结论。

### 3. B2 如何保留原核

记 \(Y_w=\sum_{(q,N)=1}\mu(q)w(q)A_q\)，即上文 \(Y\) 改权。B2 亦用 Dirichlet GRH。与[小模题](https://www.goldbach.tech/api/task?lemma=L-goldbach-alpoge-aquila-centered-mobius-polylog-moduli)共用 \(A_q\)，但该题要求 \(q\le L^B\) 的 \(\mu(q)(A_q-A_1/\varphi(q))\) 总和省到 \(O(M_N/L^{1+\delta})\)。

1. \(L\ge100\) 时，\(K_1=\sqrt N L^8,\ K_2=160K_1\)，用 B1 的权式将 16 改为 160。得到 \(P_2>0.75N+Y_w\ge0.75N-T_{K_2}\)，其中 \(T_Q\) 指将上文 \(T\) 的上限换为 \(Q\)。复算净值为 \(0.76396\)。所缺为 \(Y_w\ge-0.75N\)。要用原 \(T_{N^{.51}}\) 须 \(8\log L+\log160\le.01L\)，例如 \(L=100\) 左端约 \(41.92\)，右端仅 1。即使支撑包含，绝对值上界也不等于有符号下界。
2. \(C\le N<e^{100}\) 时，改取 \(w(q)=\log q\,1_{q\le N/3}\)，\(C_N=\prod_{p\nmid N}(1-1/[p(p-1)])>0.74\)。稿件给
\[
 P_2>Y_w+N\left(C_N\left[\tfrac23(L-1)+\tfrac{\log3}3\right]-0.23\right).
\]
复算扣款 \(0.22124<0.23\)。尚需 \(Y_w\) 至少为上式第二项的相反数。支撑很长，\(Y_w\) 允许有大的负主项。这一段也没有逐个算出素数对。

## 四、04 和 08 能检验哪类论证

**增量在可见的因子信息。** 在 \(\Sigma_j=\{x_i>0,\sum x_i=1\}\) 上，以 \(\nu_j=dx_1\cdots dx_{j-1}/(j!\prod x_i)\) 为基准，一层是单位原子。\(x_i\) 表示归一化素因子对数。04 取 \(\gamma\in[1/2,2/3)\)，08 扩到 \(\gamma=1-b,\ 0<b\le1/2\)。构造
\[
 d\sigma_j=(-1)^jw_j\,d\nu_j,\qquad
 d\mathcal M=d\nu\,d\nu-d\sigma\,d\sigma,\qquad \nu=\sum_j\nu_j .
\]
\(0\le w_j\le1,\ w_1=1\)，在 \(j>m\) 或最小坐标小于 \(\delta\) 时 \(w_j=0\)。联合密度介于 0 与 2，素数对原子质量为零。只要两侧选出的子集总长中较小的一个不超过 \(\gamma\)，即使标签依赖所选坐标的完整分拆，对子集求和后扰动积分仍为零。只比较绝对可积的测试或有限扰动。没有同时对所有 \(b\) 固定一个模型。

04 中，给原子作置换，把同一循环的质量加在一起。固定选中的循环后，剩余至少两个原子，交换二者可将符号配对消掉。08 先分组，再逐层消掉校正项的第 2 至 \(\lceil2/b\rceil\) 层，最终可取 \(m\ll b^{-4}\log(2/b)\)、\(\log(1/\delta)\ll b^{-3}\log(2/b)\)。按 08 §5，若前置标签总长 \(s\le1-\epsilon\)，其余仅分给固定 \(r\) 个整数且只读取各组长度，可略去最大组，用 \(b\le\epsilon/r\)。未选组内的真实因子数、精确余类、跨目标一致性均无此保证。B5 只管总长标签，已能被更细的标签识别。详见 04 (19)–(22)、08 (53)–(62)、auditb2/09。

### 两道实际题的连续版本（本轮新增推算，待独立复核）

先把对侧取为一层素数原子，直接取联合密度这个截面，故本侧第 \(j\) 层密度为 \(a_j=1+(-1)^j w_j\)。以下用题中的 \(N=2x,\ x/2<n\le x\)，以 \(x/(2\log x)\) 为单位，用 \(\nu_j\) 替代计数，真素数反射权替为 \(a_j\)。在固定盒内 \(\log n/\log x=1+O(1/\log x)\)，以下只算极限坐标。**这是对模型的测试，没有证明实际整数和可以这样替换。**

1. **模型满足[平衡半素数上界](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-reflected-balanced-semiprime-window-cap)的连续版本。** 小因子坐标 \(u\in[.42,.5]\)，无序基准质量 \(\int_{.42}^{.5}du/(u(1-u))=\log(29/21)\)。因 \(a_2\le2\)，最多为 \(2\log(29/21)\)，低于题给的 \((12/5)\log(29/21)\)。[固定单纯形题](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-reflected-primes-on-fixed-factor-simplex)的四倍上限也容纳该密度。单靠这些连续上界还留得住零配对模型。
2. **[分离三素数盒](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-separated-three-prime-box-signed-deficit)的连续版本排除 04 这一个例子。** 取 04 的 \(\gamma=.6,\rho=1/60,m=200,\delta=2^{-256}\)。令 \(u\in(.05,.10),v\in(.15,.23),t=1-u-v\in(.67,.80)\)，整个矩形落在题面第三窗 \((.665,.81)\)。三个窗互异，排列数恰抵 \(3!\)。04 (21) 的占满概率至少为 \(1-3(.95)^{200}\)。用 08 (62) 对同一均匀原子删减的点态界，损失不超过 \(B=200(.6)^{199}+39800\,2^{-256}\)，04 补入的密度非负。因此 \(1-a_3=w_3\ge1-3(.95)^{200}-B>.9998\)。每个阻尼因子 \(1-e^{-400u_i}>.99\)，故模型的归一化缺额至少
\[
 .9998\cdot .99^3\frac{.05\cdot .08}{.10\cdot .23\cdot .81}>.208,
\]
而题面要求至多 \(.02+o(1)\)。它读出了全部三因子，对侧也是完整素数原子，超出上述子集消去范围。这说明值得研究这类下界，并不表明所有奇偶模型都会被排除。两道实际题本次均未决。

### 与现有红队的区别

- [轮筛局部反模型](https://www.goldbach.tech/api/task?lemma=L-goldbach-wheel-local-parity-countermodel)已有整数上对素数为零的 \([0,2]\) 权，同时控制小模余类内除数和及 \(\mu,\lambda\) 测试。[粗因子分层影子](https://www.goldbach.tech/api/task?lemma=L-goldbach-red-a-rough-factor-fiber-shadow)还测中央窗口、最小因子、至多四层和阻尼。04/08 并不自动保留这些整数测试。
- [Huang–Li 红队 A](https://www.goldbach.tech/api/task?lemma=L-goldbach-red-team-a-huang-li-twisted-shadow)已在真素数支撑上选 \(0\le h\le2w\)，使 \(h*h(N)=0\)，又控制 Fourier 差、其他目标和普通及 Möbius 扭曲的前缀进程误差。[红队 2](https://www.goldbach.tech/api/task?lemma=L-goldbach-liouville-red2-missed-target)反过来问真素数真的漏点时，权恒为 1 能否通过全部区间、小模、平方层和连续阻尼测试。04/08 既无这样的 \(h\)，也没有真实漏点。不能用来关闭这两类题或否定 Huang–Li。

## 五、其余 Century 结果的适用边界

**01–03 与 B3–B4。** 01 转到双侧合数，02 以半长核消去部分层。03 (14) 取 \(W(n)=\sum_{d\mid n}\mu(d)(\log n-2\log d)_+\)，\(P(n)=1_{n\text{ 素}}\log n,\ U=W-P\)，得到
\[
 P_2=2M_N-\sum_{n<N}U(n)P(N-n)+O_\epsilon(M_N L^{-(3/2-\sqrt2)+\epsilon}).
\]
还缺足以覆盖误差的严格余量。B3 改成 \(P_2=M_N-C(N)+\) 同阶误差，\(C\) 是以 \(\mu(q)\log(\sqrt N/q)\) 加权的反射内和，\(q=1\) 系数达 \(L/2\)。原 \(T\) 不含它。B3、B4 的局部范围为 \(|s-.5|\le.002\)，B4 给硬阶跃的平均绝对误差，乘 \(\log q\) 可损失 \(L\)。所以不能直接从[已过的 .49 至 .495 边界](https://www.goldbach.tech/api/task?lemma=L-goldbach-red-a-moving-cut-boundary-dyadic-experiment)推到半长。两个估计所控制的权也不同。

**B6–7 与 05–12。** B7 (B7.1) 的 \(P_2\ge(3.4912-o(1))M_N-C_2-C_3\) 还要 \(\limsup(C_2+C_3)/M_N\le3.49\) 或类似上界。这里全区间二、三层有专门对数权，不能从[五次根中央窗口](https://www.goldbach.tech/api/task?lemma=L-goldbach-rough-fifth-triples)直接读取。05 保留非负补偿，06–07 删短商，09 (68) 的一侧素数无对数权，尺度为 \(M_N/L\)。取 \(a=.155\) 时有 .017 余量，仍缺 \(\mathcal H_3(a)\ge-.016M_N/L\) 之类的估计。其 \(rse>N^{.845}/L^{20}\)，游离整数 \(x,y,q\) 可有相互依赖的截点。[对方三素数模题](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-short-bilinear-three-prime-moduli)却限 \(x^{.500001}\le DQ\le x^{.547}\) 且有素数积系数。10 在副本中是两组扫描脚本及日志。11–12 的非负化、强制整除都没有消掉额外非对角项的费用。

**13 与 14 分开看。**

- 13 (89)–(96) 取 \(V=N^{2/3}/4\)，利用 \(V^{3/2}<N\) 把同余转成整等。模 \(N\) 的全体特征上，用去对角的小素数和平方与带筛权的大素数和平方作协方差。所得上界 \(O_\eta(\mathfrak S^2V/L^2)\) 还需变成上侧小 \(o\) 或足够小的常数。paths/20F 的改权例子提示单特征界的局限。对方的[小加数协方差](https://www.goldbach.tech/api/task?lemma=L-goldbach-near-critical-small-summand-covariance)在 \([X,2X)\) 的偶数上加总，锚点仅至 \(\lceil\log X(\log\log X)^2\rceil\)。[最小加数多对数题](https://www.goldbach.tech/api/task?lemma=L-goldbach-anf-minp-polylog-conjecture-open)也不能由幂尺度给出。
- 14 (98)–(106) 取 \(I=(N^{.55},N^{.66}]\)，小素数 \(N^{.002}<a\le N^{.33},\ a\nmid N\)。令 \(U_\chi=\sum_a\chi(a)/\sqrt a\)，\(F_\chi=\sum_{v\in I,(v,N)=1}B_D(v)(P(N-v)-\mathfrak S)\chi(v)/\sqrt v\)，\(B_D\) 是 13 (89) 前的筛权，\(D=N^{.002}\)。置 \(\mathcal D_N=\mathbb E_{\chi\bmod N}(|U_\chi|^2-\sum_a1/a)|F_\chi|^2\)。稿件把 \(\sum_{p\in I}P(N-p)/p\)（\(p\) 限素数）相对 \(\mathfrak S\log(6/5)\) 的绝对偏差压到 \((10^{-4}+o(1))\mathfrak S+\sqrt{14(\mathcal D_N)_+}\)。只得 \(\mathcal D_N\ll\mathfrak S^2\)。原充分条件 \(\mathcal D_N\le\mathfrak S^2/500\) 未证。signed/55 将根号内 14 降到 5.94，允许分母 180，仍未证。换成低零点和也缺同样的加权相关界。[对方短零点题](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-short-zero-parity-fixed-even-gap)为 verified refutation，考察 \(|1+Q|\) 间隔，不能据此裁决 14。两稿都没有显式起点。

**15、16 的可提取部分。** 设 \(d\) 为预定正整数，\(X=N/d,\ K=X/R\ge N^\delta\)，\(f,g\) 是 \((0,1)\) 内的光滑紧支撑窗，\(\mathcal G_N\) 为加窗 \(P_2\)，\(B=\int f(t)g(1-t)dt\)。15 在素数 \(r\) 上只取模 \(dr\) 中 \(r\nmid u\) 的分子。对任意两列 \(a_n,b_m\)，有限加法正交给出
\[
 T_{d,r}[a,b]=\sum_{n,m}a_nb_m
 \left(1_{dr\mid n+m-N}-\frac1r1_{d\mid n+m-N}\right).
\]
16 用固定个互异素数积 \(r\)，各素数来自不交倍区间、各尺度 \(R_i\ge N^\eta\)，\(\prod R_i=R\)，只要求 \((u,r)=1\)，无须 \((d,r)=1\)。对 \(R\ge X^{3/4}N^\delta\)，15 (107)、16 (117) 在 GRH 下取得平滑加权平均
\[
 R^{-1}\sum_r\lambda(r)T^*_{d,r}[Pf,Pg]
 =\mathcal G_N-\mathfrak S(N)NB+O(N^{1-c}).
\]
\(\lambda\) 为各素数对数与归一化窗的乘积。16 §5 改用全部整数 \(r\)、权 \(\zeta(2)w(r/R)\)，可降至 \(R\ge\sqrt X N^\delta\)。**仅此整数版的任意向量核 (116) 无条件**，恢复真素数主项 (117) 仍用 GRH。\(f,g\ge0,B>0\) 时，若左端最终大于 \(-.99\mathfrak S NB\) 就够，稿件没给这个符号。每个 \(d\) 都保留相同的真偏差，不能把它当作额外平均掉的噪声。

[已有采样](https://www.goldbach.tech/api/task?lemma=L-goldbach-sampled-correlation)取 \(2n+1\) 点的全网格，[大素数模配对](https://www.goldbach.tech/api/task?lemma=L-goldbach-large-prime-modulus-pair-mass-dispersion)在 \(q\asymp X^{7/8}\) 对同余配对计数给误差，[辅助素数](https://www.goldbach.tech/api/task?lemma=L-goldbach-fixed-even-auxiliary-primes-preserve-inverse-phase)保留逆元相位，三者都没有给 (117) 所需的下界。若对方确实要换模数，先交正交式及其 Ramanujan 和推广，说明 (116) 的弧修正项，再讨论能否利用自选分解。它与[原题次弧区域](https://www.goldbach.tech/api/task?lemma=L-goldbach-arc-minor-saving)也不相同。

## 六、交付包建议与可发送草稿

1. **首包 3–4 页。** 首页并列冻结的 \(D\)、同核 \(Y\)、换核 \(Y_1\)，逐一列明中心化、互素、严格端点及量词。中间 1–2 页给 HL0/B0 和中心项，末页给 B1 的净常数、两个未覆盖模数段与未证条件。把可独立核对的第一条引理定为平方自由恒等式及有限切分。B1 是另一个充分条件，另列假设。不要把 \(Y_1\) 误写成 \(Y\)，也不把材料当作移动题的拆题提交。
2. **按方向补充。** 看显式阈值者可再给 B1 证明、证书和 B2 两段表，约 5–7 页加脚本。看红队或因子窗口者单给 2 页 04 与两窗算例，附 08 一般证明约 4–5 页。先复核第四节新增推算。若对方专门研究 Aquila，仍可另附命题 A 假设对照一页。其他稿暂不主动给，不打包内部日志、对话或整套研究目录。
3. **正式贡献另议。** 先由人工核对条件、论文版本与依赖，给出双语命题。如果能在冻结声明下完成证明或否定，再按[贡献规则](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/d12c93c437/CONTRIBUTING.md)准备 Lean。当前没有可宣称验收的 Ji-Lab 文件。

**中文**

> 你们好，我们是 Ji-Lab。我们整理了与 `L-goldbach-fixed-even-moving-cut-signed-dispersion` 有关的一份短稿。沿用 Moya 对移动截点的修补，我们在普通素数分布一侧保留截点，并尝试把另一侧写成单端点有符号和。另有一条依赖 Dirichlet GRH 的归约，从偶数 \(N\ge4\times10^{18}\) 起给出显式常数。它换了 Möbius 权，不能直接用于原题。两个关键的单侧下界都还没有证明，我们也没有解决二元哥德巴赫。原稿做过 AI 模型交叉核验和部分有限计算，针对你们题面的改写仍待复核。没有人工同行评审或我方的 Lean 验证。如果有用，我们可以提供短稿、假设表和常数核算脚本。

**English**

> Hello, we’re Ji-Lab. We have a short note on `L-goldbach-fixed-even-moving-cut-signed-dispersion`. Following Moya’s correction, we retain the moving cutoff on the ordinary prime-distribution side and explore a signed sum at a single endpoint on the other side. A separate reduction under Dirichlet GRH gives an explicit constant for even \(N\ge4\times10^{18}\). It changes the Möbius weight, so the constant cannot be applied directly to your statement. Both key one-sided bounds remain open. We have no proof of binary Goldbach. The underlying notes have had AI-model cross-checks and limited computational tests. The adaptation to your statement still needs review. There has been no human peer review or Lean verification of our work. We can share the note, a list of assumptions and the scripts for the constants if useful.

## 七、核查范围和可复算记录

- **本轮本地资料。** 在 `../../外部材料/Century/` 读了日志、重启交接、主稿结论（10 见扫描日志），重点通读 04、08、13–16 及 `bridge/B0–B4`，另查 bridge 研究记录、B5–7、B28、`auditb2/01`、`auditb2/09`、`paths/20F`、`signed/55` 等相关段落。日志所见末条至 10:08。非作者核查均指内部模型，部分记录只从日志获知。日志已撤回的 auditb2/11–13 不作为依据。未逐行复证全部长稿或所有子目录依赖。
- **本轮实跑。** B1、B2 文稿 SHA-256 前缀分别为 `458190691EDF`、`A334152E5A17`，与 auditb2/01 一致。以禁写字节码的 Python 从标准输入重跑 `bridge/verify_bridge.py`、`auditb2/check_endpoints.py`（Arb 160 位）、`09_常数.py` 和 `signed/55_调和常数.py`，断言均通过。分别支持单变量整数区间、显式端点代入、09 四组余量和 14 的改进常数（有理数上界约 5.915033）。另用有理数复查 04 (22) 及第四节的三素数盒下界。未用脚本核验任何无穷范围的抵消或大区间内逐个偶数的表示。
- **外部资料。** 本轮对 [main 快照 e0f42bed52](https://github.com/CGandGameEngineLearner/goldbach-proofs/tree/e0f42bed52b4ce99e698eecda11ebf792958eeec) 中 `research/` 与 `lean/Conjectures/Goldbach/` 的 Markdown、JSON、Lean 文件按关键词筛查（Lean 先筛字串）。如 `research/notes/goldbach-chowla-typical-split.md` 提到 Poisson–Dirichlet 与行列式问题，命中本身不足以说明已有置换反模型。没有检出相同的 B1/B2 常数组合或 04/08 构造，检索可能漏掉改写和不同记号。本轮重查文中核心实时题面、[Huang–Li 预印本](https://arxiv.org/pdf/2005.03811#page=5)相关段、[Moya 的 Zenodo 记录](https://zenodo.org/records/21939906)、Goldston–Yıldırım 引理 2.1、Ernvall-Hytönen–Palojärvi 作者版定理 3 和 Ramaré 原文第 1361 页。未重读 Moya 全文，未开 Huang–Li 期刊版、Ernvall-Hytönen–Palojärvi 的 AMS 版或有限验证论文。其余历史事实、上轮打开的 Hughes、Aquila、独立 Lean 仓库、提交与规则，以及 goldbach-pure 和 goldbach-l6 的旧稿核验，均沿用同目录 `goldbach_repo_check.md` 的记录，未在本轮逐份重开。报告所列 42 个不同的任务链接均已按本轮目录核对编号。未运行 Lean。
- **文件与操作。** 本轮只新建 `wsT2/goldbach_repo_check_v2.md`，保留原版。公开请求均为只读，仓库压缩数据只在内存处理。未执行任何外部写入或社交操作。
