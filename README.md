# Binary Goldbach attempt (2026-12-12 to 12-13): working archive

This is our own archive of a roughly 30-hour attempt at the binary Goldbach conjecture. It was run by one person coordinating several AI models: Claude, GPT 6.3 and Gemini.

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
