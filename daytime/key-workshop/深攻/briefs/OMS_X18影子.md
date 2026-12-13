这不是编码任务，是数学研究任务（可以写程序做数值检验）。先读同目录 `_深攻共同说明.md`，严格照做。中文作答。

# OMS：P2OM 的新判据 X_{1/8}(N) ≤ 1/2 会不会被已有影子击穿？

材料：
- P2OM（新判据 X_{1/8} 的定义与归约，含它对 DY0 星形偏置稳定的证明）：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/P2OM_out.md`，完整推导 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/P2OM/结果.md`。
- R2OM（击穿 Ω 族四个**原版**预算的影子族，保留全部真素数配对）：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/R2OM_out.md`，`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/R2OM/结果.md`。
- P2W02、R2W02 的加权星形影子（中央窗口内改半素数权，保留中央素数对、低模投影、一阶矩、AP/BV/Type I）：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/P2W02_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/R2W02_out.md` 及各自 ws 目录。
- DY0 星形模型：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/DY0_out.md` §1.2。

## 要做的
1. 把上述每一族影子（R2OM 族、R2W02 的中央窗口影子、P2W02 的加权星形模型、DY0 星形模型）代入 X_{1/8}(N) 的定义，**解析地**估计 X_{1/8} 在影子下的大小；能证明的给出证明。
2. 数值：N 在 10⁶–10⁸ 若干个（含 N=2^k 与连续小素数乘积的倍数），真权 vs 各影子下的 X_{1/8}(N)，对照表。
3. 判定：
   - **击穿**（某个保留全部真素数配对的影子使 X_{1/8} > 1/2，或在渐近上不可能 ≤ 1/2）：写出是哪一族、击穿量级。结论：Ω 族全部降为后备。
   - **击不穿**：精确写出 X_{1/8} 比四个原版多用了哪一条信息（哪个量、哪一步、为什么 R2OM 的影子改不动它），并检查这条信息是否奇偶敏感（在 1+λ 上是否失效）。如果它是奇偶敏感的，这就是关键信息，写成一个精确的命题。
4. 若某族影子需要修改才能适配 X_{1/8} 的归一化（例如窗口、比较函数不同），自己改造，并说明改造后仍保留哪些输入。
