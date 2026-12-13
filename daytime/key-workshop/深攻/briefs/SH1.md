先读同目录 `_第五轮共同头.md` 并照做（尤其第 0.7 关）。

## 背景：LP1P 的缺口定位
来源 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/LP1P_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/LP1P/结果.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/LP1P/certificate.json`；被检对象 LA_T3b 的平滑 Vaughan 分带（`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/LA_T3b_out.md` §八、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/LA_T3b/`）。在 N=2^24、64 箱、全部 d≤N^{.495} 的普通及对数整除矩下，分带 T*=−Σ_{b∈B}log b·I_b + Σ_{p∈P,b∈B} ψ(x_p) log b·I_{pb}（I_d(m)=1_{d|m}，m 在反射线 r=N−m 上）可移动 .002835 > .001；补入 1264 条混合模 pb（7279≤pb≤93221，均 > N^{.495}）的整除矩后可严格锁到 <.000992。即缺的是：**混合模 pb、水平 > 1/2、剩余类固定（由 N 决定）**的整除信息。

## 任务：影子是否也满足这 1264 条混合整除矩（第 0.7 关）
在 N=2^24 上直接算：LP1P 补入的 1264 条混合模 pb 整除矩（见 certificate.json / 结果.md 中的精确定义）以及原有 d≤N^{.495} 的整除矩，对下列权逐条比较真值与影子值：
1. MC 的完全积性影子（`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/MC_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/MC/结果.md`）：同一个完全积性 χ:ℕ→{±1}，U={χ(p)=1}，w_U=(1+χ)w，R_U(N)=0。在 N=2^24 上实际构造一个（或用 MC 稿给的构造算法 / 一个满足 R_U(N)=0 且 AP 误差小的近似实现），说明实现方式。
2. 补数端影子：保留真 Λ、改补数端合数权的影子——D5_1 置换影子（`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/D5_1_out.md`）、RWB_C 置换（`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/RWB_C_out.md`）、CT3C 的 (★★) 影子（`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/CT3C_out.md`），选能在 N=2^24 实现的至少两个。
3. U 模型与星形影子各一个实现。
对每个影子报：这些混合整除矩的最大偏差（与真值之差，相对 LP1P 的容差）、是否全部满足；若都满足，则在这些影子上重算分带 T*，看是否仍能移动 ≥.001（即"锁住分带"救不了终局）。给出可回代数据文件。结论先行：影子满足 / 不满足（哪条矩、偏差多少）。
