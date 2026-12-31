# 二元哥德巴赫猜想

**Binary Goldbach conjecture · Open**

`解析数论` `素数加法`　[项目难度 v1](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md) **116 · 6-high**（旧分，暂无 v2）　·　开放约 284 年（1742–2026）

[全部研究档案](https://github.com/SRestia/ai-for-math-research#研究档案)　·　[杨–米尔斯](https://github.com/SRestia/yang-mills-attempt-2026-12)　·　[强宇宙监督](https://github.com/SRestia/strong-cosmic-censorship)

> [!NOTE]
> **原题未解，研究暂停。** 每个大于 2 的偶数都能写成两个素数之和吗？2026 年 12 月 12–13 日，我们用约 30 小时尝试了几条路线，最后仍缺少一项抵消估计。

[全程讲解](全程讲解.md)　·　[与 goldbach.tech 的对照](与goldbach.tech的对照.md)　·　[撤回的草稿](daytime/withdrawn-drafts/)

## 研究记录

| 阶段 | 尝试 | 结果 |
|---|---|---|
| [白天](daytime/pure-and-huang-li/) | 沿 Huang–Li 路线研究奇偶障碍 | 在附加假设下，目标归结为 $T(N)=o(N)$ |
| [夜间](overnight-century/) | 估计素数对的偏差和协方差 | 只得到 $T(N) \ll N(\log N)^{3/2+\varepsilon}$，仍不够小 |

多数解析推导假设狄利克雷广义黎曼猜想。原稿含已撤回的论断，未经同行评审。

<details>
<summary>English archive guide · Original notes and rating</summary>

This is our own archive of a roughly 30-hour attempt at the binary Goldbach conjecture. It was run by one person coordinating several AI models: Claude, GPT 6.3 and Gemini.

> **Project difficulty · v1　116/120 · 6-high**　No [v2 rating](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md) for this problem.

**Status: not solved.**
- Most analytic results assume Dirichlet GRH.
- All material was produced and cross-checked by AI models. None of it has been peer reviewed.
- Files are kept as they were produced, with little editing. They contain drafts, retracted claims and the internal paths of the original machine.

## Where to start
- `全程讲解.md`: the full walkthrough (Chinese). It covers the timeline, how the effort was organised, each wall and the "wall within the wall", a list of outputs with their verification status, and incidents and corrections.
- `与goldbach.tech的对照.md`: compares our outputs with the public goldbach.tech / goldbach-proofs project, showing what overlaps and what differs. Section 8 contains draft messages to that project; they were never sent.

## Layout
- `daytime/key-workshop/`: the first pipeline. It decomposed the conjecture into refutable candidates, ran shadow tests, and wrote verification reports under `深攻/out/`.
- `daytime/pure-and-huang-li/`: the "pure wall" lanes, then the direct attack on the Huang–Li twisted Elliott–Halberstam route. It includes:
  - `覆盖图.md`, the coverage map;
  - `最终兵器_交接.md`, the final daytime state;
  - the HL0/HLF1/HLF2/HLD/HLB lane reports.
- `daytime/outsider-request/`, `daytime/outsider-reply/`: an outside review.
- `daytime/withdrawn-drafts/`: a direction change that was withdrawn.
- `overnight-century/`: a GPT persistent-mode run, about 12 hours with 10 sub-agents. Main drafts 01–16, sub-agent folders and a log are in `日志.md`.

## Main points (all conditional on GRH unless stated)
- **Single-endpoint target.** Binary Goldbach follows from T(N) = Σ_{q≤N^β,(q,N)=1} log q · |Σ_{n<N, n≡N (q)} Λ(n)μ(N−n)| = o(N), using Huang–Li together with the moving-cut correction.
- **Best global bound reached.** T(N) ≪ N (log N)^{3/2+ε}.
- **Where it stops.** The remaining gap is a covariance/prime-pair deviation estimate of size o(·), which the overnight drafts 13–16 isolate.

## Difficulty in our project

### Original rating and scale (v1)

The new card Q0802 concerns the Hardy–Littlewood asymptotic for the number of representations. The binary Goldbach conjecture itself has no v2 rating. See the [scope of v2](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md#覆盖范围).

In our project the binary Goldbach conjecture is rated **116/120, layer 6-high**. This repository records an unsuccessful attempt (progress 0%, stopped); the rating is given for context only.

**How we score.** The score rates the difficulty of the problem itself, as it stood before it was solved; it is not lowered by later tools (including our own methods) or by how quickly we solved it. It is subjective, with an error of about ±10. One AI model proposes the score and a model from another vendor challenges and adjusts it. The scale runs from 1 to 120 in six layers of 20 points, each split into low, medium and high thirds, with Millennium Prize problems at 120. Effort grows roughly by an order of magnitude per layer. Calibration points: Elizalde's Conjecture 6.2 ≈ 52 and Chen–Lin's Problem 6.2 ≈ 58.

| Layer | Score | Typical effort | Reference examples |
| --- | --- | --- | --- |
| 1 | 1–20 | Textbook exercises | — |
| 2 | 21–40 | Hours to days for a strong competitor | Hard olympiad problems |
| 3 (low / medium / high) | 41–47 / 48–53 / 54–60 | Weeks to months for a strong PhD student or an expert | Problems posed at the end of papers; problem-column and Kourovka-type problems |
| 4 (low / medium / high) | 61–67 / 68–73 / 74–80 | Months to years for experts, or large computations | R(4,5) = 25; nonexistence of a projective plane of order 10 |
| 5 (low / medium / high) | 81–87 / 88–93 / 94–100 | Open for decades; breakthroughs by top teams | Sensitivity conjecture; four colour theorem; bounded prime gaps |
| 6 (low / medium / high) | 101–107 / 108–113 / 114–120 | Central problems open for 50–100+ years up to Millennium level | Mordell conjecture; Fermat's Last Theorem; Poincaré conjecture |

</details>
