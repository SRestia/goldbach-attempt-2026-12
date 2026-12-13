先读同目录 `_第五轮共同头.md` 与 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/钥匙工坊/入场表.md`（尤其末尾"PURE1 修正""关卡与终局修正"）。

# 复查：Ω 族 / X_{1/8}
来源：`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/P2OM_out.md`（X_{1/8}≤1/2 ⇒ 本体，显式交接点 4·10¹⁸，不用 GRH/hDeep；损失 L^{1/8}）、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/R2OM_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/OMS_out.md`（保配对影子使 X_{1/8} ≥ L^{1/8−o(1)}；真权 N≤10⁸ 为 0.004–0.018）、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/OMQ1_out.md`（X_{1/8} 奇偶敏感；反射表模型只改双合数格即可制造 L^{1/8−o(1)}）、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/OMQ2_out.md`（1/8 来自换圆，无新相消），以及 WB4_01（`G:/Projects/Ai For Math - Claude/work/goldbach-l6/白板4/out/WB4_01_out.md`）、RWB_A、CSALV 中 NW04 第二次、CN_NW04 钥匙一（同族）。

## 核心问题（必须回答）
真算术下要**逐 N** 证出 X，需要用到哪些输入，而"每个 N 各造一个"的影子恰好不满足这些输入？
- 答得出：写出这条输入的精确陈述（对象、两端的权、值域、常数、误差、量词），并评估它能否由现有事实证明（GRH 谱输入——注意影子权本身没有 L 函数 / Euler 乘积；跨 N 信息；权本身的 L 函数；分解封闭恒等式中保持未加权真值的那个算术函数）。
- 答不出：说明这条线只是"现有输入证不出"，维持暂缓。
按新关卡（入场表末尾"关卡与终局修正"）：影子只否决它实际反驳的那一步；逐一核对已用影子（满足了哪些输入、违反了哪一步、是每 N 一个还是全局对象、权是 2·1_U 型还是 0/1）。终局要求：给可核验 N₀ 或覆盖 (4·10¹⁸, N₀) 的论证。

**Ω 族特别要求**：R2OM / OMS 的影子是在单个 N 上改双合数格的联合分布。请核：(i) 这些影子是否满足 P2OM 链条实际用到的全部输入（单边 Ω 分布、Selberg–Delange、筛上界、任何谱 / GRH 输入、P2OM 的显式截尾界）；(ii) X_{1/8} 的真值由哪些"双合数联合分布"决定，这些联合分布在真算术下能否由分解封闭（Ω 的完全可加性 + 两端因子分解）逐 N 约束；(iii) 真权 X_{1/8} 的数值余量（0.004–0.018 vs 0.5）随 N 的趋势（N 到 10⁹–10¹⁰ 抽样）是否与 L^{1/8} 上界或某个更小的量级一致。
