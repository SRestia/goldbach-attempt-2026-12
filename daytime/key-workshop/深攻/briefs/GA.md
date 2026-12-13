这不是编码任务，是研究战略任务。中文作答。你担任本轮的**共同推进方**：从全局看，不替我们做具体证明。

## 读
- 状态文件（全部历史与各路结论）：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/状态.md`
- 第一轮筛选小结：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/第一轮筛选小结.md`
- 现状整理：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/00_现状整理/现状整理.md`
- 节点与死路：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/briefs/T3_粗补数奇偶来源.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/白板4/_死路清单与额外试金石.md`
- 关键核心稿（只读摘要部分即可）：`深攻/ws/T3C/结果.md`、`深攻/out/T3N4_out.md`、`深攻/out/ST3a_out.md`、`深攻/out/ST3b_out.md`、`深攻/out/OMS_out.md`、`深攻/out/OMQ1_out.md`、`深攻/out/OMQ2_out.md`（路径相对 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/`）。

目标只认强哥德巴赫本体（GRH 作为已证输入）。

  另：`深攻/out/CT3C_out.md`、`深攻/out/P3_G8_out.md`、`深攻/out/R3_G8_out.md`、`深攻/out/R3_G6_out.md`、`深攻/out/R3_G3_out.md`。

## 今天的结构性发现（必须读）
至今每个写成**二阶矩 / 范数 / Schur 行和 / 能量预算**（先取平方或绝对值）的足够条件 X，都被**保留全部真素数配对**（及 AP、BV、Type I、单边谱、联合边际）的影子击穿：K10 合并版、W02、W08、Ω 族四版与 X_{1/8}、G8 两点版、G6 全矩、G3 首块范数、"中心伸缩 Chowla" (★★)。取平方 / 绝对值那一步本身丢掉了配对信息。入场表新增**第 0.5 关**：二阶型 X 须先说明保配对影子为何击不穿它，否则不进深攻。
**重心转到带符号的一阶合并量。** 已知还活着的两个：
- **(S1)** 修正后的 Vaughan II 型带符号合并：原题 ⇐ GRH + X，X：Σ_{A,j} T_j(A) ≤ 0.49M，T_j(A)=Σ_{a∼A, b>V} c_U(a)Λ(b)F_j(ab)，c_U(a)=Σ_{d|a, d>U}μ(d)，F_j(m)=1_{m<N/2}μ(N−m)R_z(N−m)H_j(N−m)，U=V=N^{h/4}；II 型绝对质量 O(NL^{9/10})，差 L^{19/10}。来源 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/CT3C_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/CT3C/结果.md`。
- **(S2)** P3_G8 的高导子能量差：X：H_a−βH_d ≥ 0.30−(1−β)J²N/(φ(N)S)（a=.25, d=.79, β≈0.52438833628；N=2^k 时只需 H_{.25}−βH_{.79} ≥ −.42），H_u 为导子 > N/K 的特征上 χ(−1)|X_χ(u)|² 的归一和。来源 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/P3_G8_out.md`（推导 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/P3_G8/`）；注意 R3_G8（`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/R3_G8_out.md`）已击穿原两点版——请判断 H_a−βH_d 是否真是"一阶"（它仍是 |X_χ|² 的带符号组合），以及 R3_G8 的影子是否同样击穿它。
对每个一阶量必须回答三问：① 在 1+λ 和 U 上是否失效（是否真奇偶敏感）；② 保配对影子能否击穿（一阶量没经过平方，理论上更难击穿，但要实际检查）；③ 差的那个 L 的幂是**量**的差距还是**质**的差距（OMQ2 的教训：Ω 族从 L^{1/2} 到 L^{1/8} 是换圆得来的，没有新相消）。

**请特别回答**：据这条共同现象，能否提出一条"只用带符号一阶信息"的全新路线（不是 S1、S2 的改写）？它的第一步是什么？

## 要交
1. **下一轮最值得打的 3 个缺口**：每个写成精确的数学命题（"原题 ⇐ 已核输入 + X"），说明为什么排前（分辨力、离已知工具的距离、能否在几小时内判死），以及它的第一步。
2. **我们可能集体看漏的方向**（至少 3 条）：结构性盲点（比如所有路线都在同一个变量上做 Cauchy、都把 N 固定后只在 m 上做分析、都在 Dirichlet 特征谱里）——指出盲点、给一个具体替代起点。
3. **对现有路线的诊断**：哪些路线其实是同一堵墙的不同写法（给出统一陈述），哪些判死可能判早了。
4. 对我们的流程（试金石、入场表、影子检验）有没有系统性偏差，会让真钥匙被误杀。
约 3000–5000 字。
