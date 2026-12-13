先读同目录 `_第五轮共同头.md` 并照做。可以联网查文献原文（只读，不登录不提交），引用写清版本、定理号。

## 背景：LP1P 的缺口定位
来源 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/LP1P_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/LP1P/结果.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/LP1P/certificate.json`；被检对象 LA_T3b 的平滑 Vaughan 分带（`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/LA_T3b_out.md` §八、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/LA_T3b/`）。在 N=2^24、64 箱、全部 d≤N^{.495} 的普通及对数整除矩下，分带 T*=−Σ_{b∈B}log b·I_b + Σ_{p∈P,b∈B} ψ(x_p) log b·I_{pb}（I_d(m)=1_{d|m}，m 在反射线 r=N−m 上）可移动 .002835 > .001；补入 1264 条混合模 pb（7279≤pb≤93221，均 > N^{.495}）的整除矩后可严格锁到 <.000992。即缺的是：**混合模 pb、水平 > 1/2、剩余类固定（由 N 决定）**的整除信息。

## 任务（反方）：缺口为何不能由 BFI / Maynard 型定理给出
检查以下可能的不匹配：(a) 被求和的序列不是素数而是 μ / 粗数 / 反射线上的组合权，BFI/Maynard 定理只对素数（Λ）及特定卷积成立；(b) 剩余类固定为 −N 时 (a,q) 条件、N 的因子结构（N=2^k 特例）；(c) 权 ψ(x_p)log b 的可分解性（well-factorable 要求对任意分解 Q=Q₁Q₂ 都能拆）；(d) 需要的是双侧（绝对值）还是单侧，以及 BFI/Maynard 给出的只是单侧或只对特定权；(e) 需要的节省量（o(1) 还是 L^{−A}）。给出最小反例或精确的不匹配点。另外：即使缺口被这些定理覆盖，判断"锁住分带"之后，LA_T3b 的终局判据还剩什么（是否仍是逐 N 正比例配对下界）。结论先行。
