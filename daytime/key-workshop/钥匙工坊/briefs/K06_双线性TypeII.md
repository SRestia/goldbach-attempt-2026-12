这不是编码任务，是数学研究任务（可以做小规模数值检验）。先读同目录的 `_共同说明.md` 和 `../入场表.md`，严格照做。中文作答。

# K06 社区：双线性形式与 Type II 结构

从 Vaughan / Heath-Brown 恒等式、Friedlander–Iwaniec 渐近筛（含 Type II 条件）、Bombieri 渐近筛、Linnik 色散法、Duke–Friedlander–Iwaniec 双线性形式、Heath-Brown x³+2y³、Friedlander–Iwaniec x²+y⁴ 的破奇偶机制切入。

核心问题：**对 a_m = Λ(N−m)（固定偶数 N）的反射 Type II**。
- 精确写出 Friedlander–Iwaniec 渐近筛对序列 a_m = 1_{N−m 是素数}（或 Λ(N−m)）需要的全部假设（Type I 水平、Type II 范围和节省），哪些已知、哪些缺（参考 `00_现状整理/tasks/E_out.md` 里对 FI 条件的摘录，并打开原文核对）。
- 库里 Type II 格子 B11/B12/B13/B22/B23/B33（`现状整理.md` §2.3）：B22 删除误差 O(N^{125/128}) 已证，单格不够。各格之间有什么可以共享的结构，使得"所有格合起来"比单格好？
- x²+y⁴ 和 x³+2y³ 的额外结构来自数域里的理想分解；对 n=p+q，有没有一个可用的"辅助代数结构"（例如 p+q=n 对应 Z[√·] 或某二次型的表示、或把 (p, n−p) 嵌入一个二维格）让 Type II 双线性和变得可做？
- 说清你的 Type II 输入为什么 U 模型没有（U⊆素数，但 U 不对 Λ=μ*log 的分解封闭）。
