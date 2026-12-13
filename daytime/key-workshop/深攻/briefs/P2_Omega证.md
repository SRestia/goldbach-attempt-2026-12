这不是编码任务，是数学研究任务（可以写程序做数值检验）。先读同目录 `_深攻共同说明.md` 与 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/入场表.md`（含末尾"第二轮起的补充要求"），严格照做。再读 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/第一轮筛选小结.md` 了解全局。中文作答。

# Ω 族：W07（+W10）、K22、K16 合并——反射 Ω 生成函数的系数能量 / 混合阶乘矩
三份独立发散稿（白板 W07、W10，领域 K22、K16）收敛到同一类对象：固定 n，两端 z^{Ω(m)}、z^{Ω(n−m)}（或 ω、Ω−1）生成函数的系数能量 / 中心化混合阶乘矩，在常数级预算下推出素数端点质量为正。
原稿：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/W07_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/W10_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/K22_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/K16_out.md`（工作目录同名于 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/ws/`）。初筛：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/SC1_out.md` 第 2 名、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/SC2_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/SB1_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/SB2_out.md` 第 3 名。
已知数值：W07 半点奇阶范数和预算 0.48，在 [1000,10000) 有 5 个越线点（1412、1718、2642、2672、2936，最大 0.512）；W10 在连续小素数乘积 210、2310、30030、510510、9699690 处越线；K22 真权 0.028–0.089 vs 禁配 ≥1.047；K16 真最大 0.862 离阈值 0.879 很近。
**先做统一**：把四个版本写成同一个对象的不同截断 / 归一化，找出所需预算最宽松、对小素数乘积最稳的那一个版本，再按下列要求推进。

## 要做的（证明一路）
1. **链条**：自足地写出并证明"核心估计 X（逐个充分大偶数）⇒ R(N)>0"的完整链条，所有常数显式；标出哪些步骤用了已知定理（给出处）、哪些是新的。初筛指出的薄弱处逐一处理。
2. **缺口一句话**："原题 ⇐ 已核输入 + X：在……范围内，只需……，允许误差……"。写清 X 与平凡界差多少、X 与本体的蕴含方向（框架第 13 条），尤其：X 是常数级预算还是需要对数幂节省？
3. **奇偶性信息**：X 的哪一部分是奇偶性敏感的（对 1+λ、U、反射权、双端着色影子失效的那一项）？它是否就是"固定 N 的反射乘法相关"的某种形式？如果是，写出对应的反射相关和式，并与 Y_N=Σ_{p<N/2}log p·μ(N−p) 比较所需节省（更少？同量级？）。
4. **机制**：Lü–Wang–Wu（arXiv 2610.20242）的积性符号提取 μ(ah)=(−1)^Kμ(h)（Type II 中从一端取出 K 个素数区间各一个因子的乘积 a）能否作用在 X 的奇偶性敏感项上？断点在哪里（反射下 t=N(b−a)，|t|≥N 被原截断删除，见 `钥匙工坊/ws/L1/结果.md`）？
5. **数值**：按初筛给的下一步派题做（见对应初筛报告），配对照：真权、禁配（定向零配对）、独立半抽、双端着色影子。真权越线即报告首次失败的阶 / 项，并尝试修预算。
