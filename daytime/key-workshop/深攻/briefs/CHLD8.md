# 非作者核验：HLD 第 8 步——连续模数区间中的完整扭曲 Type II 估计（最高优先）

你不是作者。只读（不要在 goldbach-pure 目录写任何东西，输出只写你的工作目录）：
- 报告 `G:/Projects/Ai For Math - Claude/work/goldbach-pure/HLD_r2.md`（第 5–8 步；第 8 步为核心）
- 主稿 `G:/Projects/Ai For Math - Claude/work/goldbach-pure/wsHLD/route_D_typeII.md`（第 2、3 节，式 (18)–(37) 中与第 8 步相关者；特别是 2.1 引用的准确版本、2.2 数值余量、3.1–3.5）
- 前稿 `G:/Projects/Ai For Math - Claude/work/goldbach-pure/wsHLD/route_D_proofs.md`（需要时）
- 校验脚本 `G:/Projects/Ai For Math - Claude/work/goldbach-pure/wsHLD/route_D_checks.py`（只读，可复制到你的工作目录运行）

背景：目标是 Huang–Li 的 Möbius 扭曲 EH（Λ(n)μ(N−n) 在 n≡N (mod q) 上水平 >1/2）。GRH 视为已证输入。原稿声称：取 Vaughan 参数 U=N^{0.062}、V=N^{0.4375}，对 q∈[N^{0.456},N^{0.51}]、h=dℓ≤N^{0.515}，完整扭曲 Type II 有任意对数幂节省，依据是 **Maynard, "Primes in arithmetic progressions to large moduli III: uniform residue classes"（arXiv:2006.08250）命题 5.3**。

**必须打开原文核对，不得凭记忆**：从 arXiv 下载 2006.08250 的 PDF 或 TeX 源（只读访问，不登录、不提交、不联系任何人），找到命题 5.3（及其依赖的定义、记号与引理）的逐字陈述，写进报告。

逐项核：
1. 命题 5.3 的**每一个条件**：Q1、Q2 的范围及 Q1Q2 上界，Q1^7Q2^{12} 型条件，Z（或相应长度参数）的范围，双线性系数的长度 N、M 范围，系数需满足的 **Siegel–Walfisz 条件**在哪一侧、原稿在 3.4 节如何核验，**剩余类与模数的嵌套次序**（命题是对固定 a 还是对 a 依赖于 q；是"对 q≤Q 求和后对 a 取 max"还是"每个 q 一个剩余类"；本题剩余类 N mod q 随 q 变化是否落在命题允许的形式里）。把原稿取的数值逐一代入，核对每条不等式，写出余量。
2. μ(N−n)=μ(q)μ(k)（N−n=qk 且无平方因子）这一分离之后，系数（含 μ(k)、因子唯一选取 3.2、分离条件 3.3）是否满足命题对权的要求（有界性 / 除数界、支撑、是否允许依赖 q、是否需要光滑）。
3. **逐模的绝对值和移动截点是否真的保留**：命题给出的是带绝对值的 Σ_q |…| 还是带固定系数 c_q 的和；max_{y} 或移动截点 n<N−αk 是怎样处理的（Perron / 分部求和 / 分段），损失是否被吸收。
4. "k 自动落在 [N^{0.485},N^{0.545}]"这一步：由 q 的范围与 n<N 推出 k 的范围，检查端点与非平方自由情形。
5. 用脚本或自写 Python 对数值余量做精确复算。

结论先行：**第 8 步成立 / 有缺口（列出，能否修补）/ 错（给出违反的条件或反例）**。不提新路线，不计分。
