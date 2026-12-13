先读同目录 `_第五轮共同头.md` 并照做。可以联网查文献原文（只读，不登录不提交），引用写清版本、定理号。

## 背景：LP1P 的缺口定位
来源 `G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/LP1P_out.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/LP1P/结果.md`、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/LP1P/certificate.json`；被检对象 LA_T3b 的平滑 Vaughan 分带（`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/out/LA_T3b_out.md` §八、`G:/Projects/Ai For Math - Claude/work/goldbach-l6/深攻/ws/LA_T3b/`）。在 N=2^24、64 箱、全部 d≤N^{.495} 的普通及对数整除矩下，分带 T*=−Σ_{b∈B}log b·I_b + Σ_{p∈P,b∈B} ψ(x_p) log b·I_{pb}（I_d(m)=1_{d|m}，m 在反射线 r=N−m 上）可移动 .002835 > .001；补入 1264 条混合模 pb（7279≤pb≤93221，均 > N^{.495}）的整除矩后可严格锁到 <.000992。即缺的是：**混合模 pb、水平 > 1/2、剩余类固定（由 N 决定）**的整除信息。

## 任务（证方）：缺口是否落在已知能越过 1/2 的形态里
剩余类固定 + 模数可分解，正是 Bombieri–Friedlander–Iwaniec（1986–89）与 Maynard 2020《Primes in arithmetic progressions to large moduli》I–III（水平到 4/7 或 3/5，权须 well-factorable / triply well-factorable；Lichtman 2022 的推进；Drappeau 等）能无条件越过 1/2 的形态。请：
1. 把分带展开在渐近版本（一般 N，非 2^24）里实际需要的混合整除信息写成精确命题：被求和的序列（反射线上的什么函数，是素数 / 粗数 / μ 权？）、模 pb 的结构、权、需要的水平 θ（例如 0.505、0.52，给出从 ψ 截点推出的值）、需要单侧还是双侧估计、需要多少对数节省。
2. 逐个对照上述定理的精确假设（序列须是素数指示 / Λ 吗？剩余类固定为 a 且 (a,q)=1？权的可分解性？水平？误差形式？），判断能否直接套用或经小修改套用；若能，写出由该定理得到的无条件输入及其覆盖范围。
3. 若覆盖不全，精确写出覆盖到哪、剩下哪段。
结论先行：落在范围内 / 部分 / 不在。
