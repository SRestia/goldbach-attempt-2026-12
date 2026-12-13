这不是编码任务，是数学研究任务（可以写程序做数值检验）。先读同目录 `_深攻共同说明.md` 与 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/入场表.md`（含末尾"第二轮起的补充要求"），严格照做。再读 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/第一轮筛选小结.md` 了解全局。中文作答。

# Ω 族：W07（+W10）、K22、K16 合并——反射 Ω 生成函数的系数能量 / 混合阶乘矩
三份独立发散稿（白板 W07、W10，领域 K22、K16）收敛到同一类对象：固定 n，两端 z^{Ω(m)}、z^{Ω(n−m)}（或 ω、Ω−1）生成函数的系数能量 / 中心化混合阶乘矩，在常数级预算下推出素数端点质量为正。
原稿：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/W07_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/W10_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/K22_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/K16_out.md`（工作目录同名于 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/ws/`）。初筛：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/SC1_out.md` 第 2 名、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/SC2_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/SB1_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/out/SB2_out.md` 第 3 名。
已知数值：W07 半点奇阶范数和预算 0.48，在 [1000,10000) 有 5 个越线点（1412、1718、2642、2672、2936，最大 0.512）；W10 在连续小素数乘积 210、2310、30030、510510、9699690 处越线；K22 真权 0.028–0.089 vs 禁配 ≥1.047；K16 真最大 0.862 离阈值 0.879 很近。
**先做统一**：把四个版本写成同一个对象的不同截断 / 归一化，找出所需预算最宽松、对小素数乘积最稳的那一个版本，再按下列要求推进。

## 要做的（反证一路）
你的任务是**找这把钥匙的影子**：构造一个权（或一族权），满足该钥匙证明链里用到的全部已知输入（等差数列分布、BV 型、Type I、各边际 / 一阶矩、你能识别出的其他输入），并且**不是**明显无配对的，却使核心估计 X 失败。参考 DY0 对 K10 的做法（`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/DY0_out.md` §1.2：沿 p+kq=N 的星形边按积性符号偏置，保持 AP 分布、配对数只改 O(L²)，却让分块界失效）。
1. 能造出来：说明 X 比本体要求的多（"X 假而原题真"的风险真实存在）。写出构造、逐项验证它保留的输入、给出 X 失败的量级；再判断它是否保持 Λ=μ*log 与 μ 的积性——不保持的话，指出真算术下哪一步可能挡住它。
2. 造不出来：写清障碍在哪（哪个输入锁死了 X），那正是这把钥匙的奇偶性信息所在，精确陈述它。
3. 另做：在数值上（n 到 10⁷–10⁸）找真权下 X 的最坏情形（初筛已报的失败点附近，例如连续小素数乘积 510510j），报告最坏比值及其算术特征。
