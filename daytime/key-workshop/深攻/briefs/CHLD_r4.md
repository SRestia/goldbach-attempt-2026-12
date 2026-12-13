# 非作者核验（最严格）：HLD 第四轮——(125) 远距离相关的带符号节省 (188)

你不是作者。只读（不要在 goldbach-pure 目录写任何东西，输出只写你的工作目录）：
- 报告 `G:/Projects/Ai For Math - Claude/work/goldbach-pure/HLD_r4.md`
- 主稿 `G:/Projects/Ai For Math - Claude/work/goldbach-pure/wsHLD/route_D_r4.md`（式 (145)–(200)）；三份证明附录 `G:/Projects/Ai For Math - Claude/work/goldbach-pure/wsHLD/route_D_r4_extension.md`、`route_D_r4_graph.md`、`route_D_r4_typeI.md`；脚本 `route_D_r4_checks.py`（只读，可复制到工作目录运行）
- 背景需要时：`G:/Projects/Ai For Math - Claude/work/goldbach-pure/HLD_r3.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-pure/wsHLD/route_D_r3.md`（式 (62)、(120)、(125) 的来源；(125) 已经非作者核成立）

背景：目标是 Huang–Li 的 Möbius 扭曲 EH（Λ(n)μ(N−n) 在 n≡N (mod q) 上、对每个 q 取 max_y，水平 >1/2），GRH 视为已证输入。q,d,ℓ≈√N 的平衡块断点已等价化为远距离相关 (125)（M=√N，任意 A 节省 M³L^{−A}）。

**声称**：在 GRH 下对**每个** N，(125) 整体有带符号节省 (188)：|R_A| ≪ M³(L^{−A}+L^{−2}exp(C√log L))，即对 A<2 已达目标；剩余困难归到"k、d 都缺少分离素因子"的稀疏支撑 (200)。这将是奇偶核心对象上第一次真正的符号节省，**默认立场：它很可能有错；你的任务是找出第一个不成立的严格不等式**。确实找不到错再判成立。

逐项核：
1. **第 2–3 步（重中之重，报告自标"核心新推导"）**：抽取多组素因子；"共同商二阶估计"。逐式写出对象与每一步不等式；检查：抽取素因子后的权是否仍是原问题的权（有无重数、遗漏或额外正权）；二阶估计中对角 / 近对角是否被正确计入；是否在某处对 N（或对平移、对剩余类）取了平均；所用 GRH 结论的精确形式与适用范围。
2. **第 4–6 步**：把共同商估计用到真实 μ 符号上；剩余支撑的逐模计数；**L^{−2} 从哪里来**，exp(C√log L) 从哪里来。
3. **量词**：逐模 max_y 与对偶权 ξ_q 是否保留；有无偷偷对 N 平均；有无借用外部 μ(q) 符号（μ(q) 不在 ξ_q 中时不得使用其符号）。
4. **影子检验**：取一个 μ 的影子（例如在反射对上人为翻号的 ±1 权、或 μ·χ 型）——若该影子满足第 2–6 步实际用到的全部输入却使 (125) 达到 ≫M³ 量级，则论证必错；若某步用了影子不满足的真算术，指出是哪一步、哪条恒等式。
5. **对照 HLF1 命题 A**：同类机制（标记素因子 + 有限矩 / 色散）。若存在 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/CHLF1A_out.md`（另一路对 HLF1 命题 A 的核验，可能尚未完成），读它并判断两者是否共享同一个可疑步骤。
6. 顺带：第 14 步的等价式 (194)（带窗口的反射二点 Möbius 相关）。
可做秒级 Python 检验（单个脚本 ≤60 秒）。

结论先行：**(188) 成立 / 有缺口（第一个不成立或未证的不等式在哪）/ 错（给出错误或反例）**。不提新路线，不计分。
