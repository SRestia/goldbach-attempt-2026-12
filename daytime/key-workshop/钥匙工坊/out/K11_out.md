# K11｜固定偶数的反射矩阵与四个 Kloosterman 参数

**结论：保留一把候选钥匙，建议有条件进入下一轮。**

本轮得到一条从反射矩阵四次迹估计通往充分大偶数哥德巴赫的归约，证明了其中一类参数碰撞项可以无条件删除，并构造了一个反例，否定仅凭单值群和单个迹系数的大小完成证明的方案。

剩下的四个分离参数的带权和仍未证。**没有证明强哥德巴赫猜想。**

## 一、一句话钥匙

用短 Ramanujan 和扣掉局部偏差，把反射 Type II 写成矩阵四次迹，再用固定 \(N\) 的平移 Kloosterman 层删掉参数比为小分数的项，专攻余下四个参数的联合相消。

## 二、入场表五项

### 1. 打哪个缺口

另走一条无条件通往本体的路线。下文的猜测 (X) 加已知无条件定理，推出每个充分大偶数的中央区间加权渐近公式，进而推出该范围的本体。

\[
\boxed{
\text{(X)}
\Longrightarrow
\sum_{x\in[N/5,4N/5]}w(x)w(N-x)
=\frac35N\mathfrak S(N)+o(N)
\Longrightarrow 1+1
}
\]

这里 \(w(p)=\log p\)，在非素数处为零。

绕开 hDeep 和 [Huang–Li 推论 1](https://arxiv.org/pdf/2005.03811) 的扭曲 EH，不声称推出这两项。库中 GRH 与 hDeep 的桥仍按条件结果处理。

### 2. 奇偶性信息从哪来

左侧使用三阶 Heath-Brown 恒等式的带符号卷积 \(H\)，右侧使用 \(w(N-uv)\) 在乘法矩形上的四点统计。

前者允许我们在合数格子上测试后者，同时精确恢复左侧素数权。关键数学对象为

\[
\mu_{\le N^{1/3}}^{*j}*1^{*(j-1)}*\log
\]

及其与反射矩阵的双线性配对。

### 3. U 模型在哪一步失效

第 1 步的卷积分解误差不等式

\[
E(b)\le N^{-1/4}
\]

对 \(2\,1_Uw\) 必假。因为在每个素数处，替换后的权与原权偏差的绝对值都等于 \(\log p\)。

- \(1+\lambda\) 在素数上为零，也失败。
- 反射假权 \(w(x)(1-\lambda(x)\lambda(N-x))\) 在素数上只取 \(0,2w(x)\)，同样失败。

第 4 步的几何估计本身对 U 仍然成立。不能靠单个辅助层的单值群识别素数。

### 4. 阳性对照

固定次数，奇数域大小 \(q\to\infty\)。取首一多项式 \(P\) 次数 \(k+1\)，\(k\ge3\)，令 \(f\) 遍历首一 \(k\) 次式。

由 [Bank–Bary-Soroker 定理 1.1、命题 2.5](https://arxiv.org/pdf/1410.1283)，取 \(f_0=t^k,\epsilon=(k-1)/k\)，两式 \(X,P-X\) 的几何群为

\[
S_k\times S_{k+1}.
\]

判别式平方类独立排掉共同符号商，两个整圈给出

\[
\frac{q^k}{k(k+1)}
\left(1+O_k(q^{-1/2})\right)
\]

个不可约表示。

更贴近本钥匙的检验，是取不同首一 \(a,b\) 同次且与 \(P\) 互素，满足 \(\deg P>k+\deg a\)。

对 \(P-af,P-bf\) 用同一定理，令 \(d=\deg P\)，两行 \(d1_{\rm irr}-1\) 的归一化内积为 \(O(q^{-1/2})\)。平方再平均，得到归一化四次迹

\[
O\left(q^{-1}+\frac1{\#\text{行}}\right).
\]

这给出了所需矩阵估计的函数域阳性样本。

### 5. 首个可检验目标

取

\[
N=5D^2,\qquad D=64,128,256,512,1024,
\]

以及 \(u,v\in[D,2D)\)。对下文矩阵 \(A\) 计算

\[
J(A)=D^{-4}
\sum_{\substack{u\ne u'\\v\ne v'}}
 A_{uv}A_{u'v}A_{u'v'}A_{uv'}.
\]

反射假权对应

\[
A^-_{uv}=A_{uv}+w(N-uv)\lambda(u)\lambda(v).
\]

计算前预设最后两档均须满足

\[
|J(A)|<0.02,\qquad J(A^-)>0.025.
\]

任一条件失败就退回修改。另测 \(E\)，真权趋零，任意 U 至少为 1。

**检验已完成，通过预设线。** 数值见第六节。有限阈值只用于筛选研究方向。

---

## 三、论证骨架

设

\[
L=\log N,\qquad Z=\lfloor N^{1/3}\rfloor,\qquad I=[N/5,4N/5].
\]

记 \(c_r\) 为 Ramanujan 和，定义

\[
R(y)=\sum_{r\le Z}\frac{\mu(r)c_r(y)}{\varphi(r)},
\]

\[
f(y)=1_I(y)(w(y)-R(y)),\qquad
A_{uv}=f(N-uv).
\]

### 第 1 步　[已知] 精确恢复素数权

由 [Polymath 引理 3.3](https://msp.org/ant/2014/8-9/ant-v8-n9-p03-p.pdf)，在 \(x\le N\) 有

\[
H=\sum_{j=1}^3(-1)^{j-1}{3\choose j}
\mu_{\le Z}^{*j}*1^{*(j-1)}*\log=\Lambda.
\]

定义

\[
E(b)=
\frac{\sum_{x\in I}|b(x)-H(x)|^2}
{\sum_{x\in I}w(x)^2}.
\]

由高次素数幂计数，

\[
E(w)\ll N^{-1/2}L^2\le N^{-1/4}.
\]

因此可在 \(\sum_xw(x)f(N-x)\) 中换入 \(H\)，误差 \(o(N)\)。使用 Cauchy 不等式及下述 \(f\) 的二范数即可。

U 模型恰在此处失去换入依据。

### 第 2 步　[已知，附推导] 用 BV 消去局部偏差和 Type I

展开

\[
R(y)=\sum_{\substack{j\mid y\\j\le Z}}b_j,
\]

其中

\[
b_j=j\sum_{\substack{j\mid r\\r\le Z}}
\frac{\mu(r)\mu(r/j)}{\varphi(r)}
\ll L^2.
\]

故 \(\sum f^2\ll NL^7\)。

沿 \(y=N-dv,\ d\le Z\)，周期均值为

\[
\sum_{r\mid d}\frac{\mu(r)c_r(N)}{\varphi(r)}
=1_{(N,d)=1}\frac d{\varphi(d)}.
\]

每个 \(j\mid N-dv\) 只需数一个剩余类或空集，任意区间的总边界误差为 \(O(ZL^2)\)。

素数侧由 [Bombieri–Vinogradov 定理，Park 讲义定理 1.3](https://scholar.harvard.edu/files/pspark/files/bv.pdf) 匹配。非互素类至多一个素数。

于是对固定 \(C,B\)，

\[
\sum_{d\le Z}\tau_6(d)^C
\max_{J\ {\rm 区间}}
\left|\sum_{v\in J}f(N-dv)\right|
\ll_{B,C}NL^{-B}.
\]

这里 \(\tau_j=1^{*j}\)。加权时用 Cauchy 把无权 BV 误差和与平凡界 \(O(NL/d)\) 的除数矩配对。去素数幂总费 \(O(Z\sqrt N L^2)\)，再乘至多 \(N^{o(1)}\)。

同样对左侧 \(w\) 展开右侧 \(R\)，得到

\[
\sum_{x\in I}w(x)R(N-x)
=|I|\mathfrak S(N)+o(N),
\]

\[
\mathfrak S(N)=
\sum_{r\ge1}
\frac{\mu^2(r)c_r(N)}{\varphi(r)^2}
\gg1.
\]

对单位类平均 \(c_r(N-x)\)，得到 \(c_r(N)\mu(r)/\varphi(r)\)。加权绝对 Euler 积插入 \(r^{1/2}\) 为 \(N^{o(1)}\)，故尾项为 \(O(Z^{-1/2}N^{o(1)})\)。

偶数时 2 处因子为 2，奇素数因子至少为 \(1-1/(p-1)^2\)。

### 第 3 步　[已知，直接分组] 将困难限制到 Type II 矩形

将 \(H\) 至多六个因子按二进区间分开。

某下端 \(>N^{2/3}\) 时，它只能是 \(1\) 或 \(\log\) 因子，其余乘积 \(d\le Z\)，由第 2 步及分部求和解决。

否则，若有下端在 \([N^{1/3},N^{2/3}]\) 就单取。若无则累乘到首次越过 \(N^{1/3}\)。两组乘积再分成常数个二进段。

只须考察

\[
\begin{aligned}
u&\sim M,\quad v\sim V,\\
N/320&\le MV\le N,\\
N^{1/3}/320&\le M,V\le64N^{2/3},
\end{aligned}
\]

其中 \(u\sim M\) 表示 \(M\le u<2M\)。

原下端之积至少为 \(N/(5\cdot2^6)\)。两组分别有 \(r,s\ge1,\ r+s\le6\) 个因子，由 \(\tau_r^2\le\tau_{r^2}\) 且仅有一个对数因子，系数二范数之积满足

\[
\|\alpha\|_2\|\beta\|_2
\ll\sqrt{MV}L^{13}.
\]

共 \(O(L^6)\) 格，因此以下估计足够：

\[
\boxed{\|A\|_{\rm op}\ll\sqrt{MV}L^{-20}.}
\]

### 第 4 步　[已知] 固定 \(N\) 的几何输入与正交展开

取首个 \(p>4N\) 的素数，故 \(p<8N\)。将 \(f\) 零延拓到 \(\mathbb F_p\)，没有回绕污染。

令

\[
g(0)=0,\qquad
g(y)=f(y)-\beta\quad(y\ne0),
\]

其中

\[
\beta=\frac{\sum f}{p-1}\ll_B L^{-B}
\]

由第 2 步得到。

定义

\[
K_t(y)=p^{-1/2}
\sum_{a\ne0}e_p(ay+t/a),
\]

\[
h_t=p^{-1}\sum_y g(y)K_t(y),\qquad
B_t=\frac{(K_t(N-uv))_{u,v}}{\sqrt{MV}}.
\]

这里 \(e_p(z)=e^{2\pi iz/p}\)。

由精确正交关系

\[
\sum_t K_t(y)K_t(z)=p1_{y=z}-1,
\qquad h_0=0,
\]

得到

\[
F=\frac{(g(N-uv))}{\sqrt{MV}}
=\sum_{t\ne0}h_tB_t,
\]

\[
\sum_t h_t^2=p^{-1}\sum_y g(y)^2\ll L^7.
\]

**几何识别。** \(K_t(N-x)\) 为 \(\mathrm{Kl}_2\) 经 \(x\mapsto t(N-x)\) 拉回，差整体符号。奇点的单点差可以另计。

其几何单值群为

\[
\mathrm{Sp}_2=\mathrm{SL}_2.
\]

不同非零 \(t\) 给出直积。[Katz 主定理 11.1](https://web.math.princeton.edu/~nmk/Katz-GKM.pdf)、[FKM 例 2.3、推论 1.6](https://arxiv.org/pdf/1405.2293) 和 [Deligne《Weil II》定理 3.3.1](https://publications.ias.edu/sites/default/files/Number40.pdf) 给出互异参数同一变量完全积和的 \(O(\sqrt p)\) 估计，顶维余不变量消失。

对实际矩形采用 [FKMS《Bilinear forms with trace functions》定理 1.3(2)](https://arxiv.org/pdf/2511.09459)。短边放第二位，取 \(l=14,c=1\)。短边满足

\[
10p^{3/28}\le\min(M,V)\le p^{1/2+3/56}.
\]

于是

\[
\begin{aligned}
\|B_t\|_{\rm op}
&\ll_\epsilon p^\epsilon
\left(
\frac1{\max(M,V)}
+\left(\frac{p^{7/8}}{MV}\right)^{1/14}
\right)^{1/2}\\
&\ll p^{-1/240}.
\end{aligned}
\]

\(uv=N\) 至多有 \(\tau(N)\) 个位置。

另有

\[
\|B_t\|_{\rm HS}\ll1,\qquad
\|F\|_{\rm HS}\le p^{o(1)}.
\]

后者由乘积重数和二范数得到。

### 第 5 步　[本稿推导，已证] 删除一类参数碰撞

定义

\[
T(B_1,B_2,B_3,B_4)
=\operatorname{tr}(B_1B_2^\top B_3B_4^\top).
\]

若

\[
t_i/t_j=a/b\bmod p,\qquad
1\le a,b\le p^{1/2000},
\]

称这对相邻，包含参数相等的情形。

**可证命题。** 展开 \(T(F,F,F,F)\) 时，含相邻对的项合计为

\[
\boxed{O(p^{-1/200}).}
\]

证明如下。

对六对参数容斥。每个非空边图中，孤点先求和成 \(F\)，选一条边的两端使用算子范数，其余两位使用 Hilbert–Schmidt 范数。

每个大小 \(k\ge2\) 的连通分量，沿生成树先在一边用 Cauchy，再逐点用 \(\|h\|_\infty\le\|h\|_2\)。绝对系数和至多为

\[
D_0^{k-1}\|h\|_2^k,
\]

其中最大邻居数 \(D_0\le p^{1/1000}\)。

总界为

\[
p^{-2/240+3/1000+o(1)}
\ll p^{-1/200}.
\]

这一步确实使用了双线性迹函数估计的幂节省。

### 第 6 步　[猜测，最脆弱] 四个分离参数的联合相消

要求对上述每个充分大偶数及每格证明

\[
\boxed{
\left|
\sum_{\text{六对均不相邻}}
h_{t_1}h_{t_2}h_{t_3}h_{t_4}
T(B_{t_1},B_{t_2},B_{t_3},B_{t_4})
\right|\ll L^{-80}.
}
\tag{X}
\]

和遍历非零参数。

第 5 步与

\[
\|F\|_{\rm op}^4
\le T(F,F,F,F)
\]

给出第 3 步所需界。补回 \(\beta\) 无碍。

于是

\[
\sum_{x\in I}w(x)w(N-x)
=|I|\mathfrak S(N)+o(N)>0.
\]

这是逐点充分条件，未给出显式阈值。

这里 \(u,v>1\)，从而 \(uv\) 为合数，\(N-uv\) 仍可为素数。因此 (X) 未直接询问任何一个素数的补数是否为素数。

只把右侧换成 U 时，不能据此断言 (X) 失败。要证明 U 与 U 配对，左侧也必须换，这正是第 1 步无法实施之处。

---

## 四、离靶子多远

[KMS 定理 1.1](https://arxiv.org/pdf/1511.01636) 对未平移核、双边约 \(\sqrt p\) 给出 \(p^{-1/64+\epsilon}\) 节省。

这里平移后单核也能省幂，但

\[
\|h\|_1\le \sqrt p\,\|h\|_2
\ll\sqrt p L^{7/2}.
\]

逐核相加损失过大。

| 环节 | 已有或本稿可证 | 尚需 |
|---|---|---|
| 单一平移迹核 | \(p^{-1/240}\) | 已够删除碰撞 |
| 含小分数比的参数项 | 合计 \(O(p^{-1/200})\) | 已够 |
| 六对均分离的四参数项 | 未得所需消去 | \(O(L^{-80})\) |
| 全反射矩阵算子范数 | 尚未达到 | \(\sqrt{MV}L^{-20}\) |

第 5 步之后，(X) 与整个矩阵四次迹小在这个精度上等价，仍是强的反射 Type II 要求。

### 一个直接判死弱版本的反例

将 \(f(y)\) 换成二次特征

\[
f_\chi(y)=\chi(N-y),
\]

照样中心化。

未中心化系数由 [Polymath 推论 6.6、命题 6.9](https://msp.org/ant/2014/8-9/ant-v8-n9-p03-p.pdf) 的秩一与秩二准正交得到

\[
|h_t|\ll p^{-1/2}.
\]

中心化只改 \(O(p^{-3/2})\)。

但矩阵为

\[
F_{uv}=
\frac{\chi(u)\chi(v)}{\sqrt{MV}}
+\text{HS 范数为 }o(1)\text{ 的误差}.
\]

它的四次迹趋于 1，删除相邻项后仍趋于 1。

**因此，任何仅靠系数平坦和单值群的版本都应淘汰。**

这个反例定位了后续研究的必要任务。必须利用真正的素数系数 \(h_t\) 所具有的额外算术关系，排除这种乘法特征共谋。

---

## 五、自检表 0–6

| 编号 | 自检结果 |
|---|---|
| 0 | U 在第 1 步给 \(E(2\,1_Uw)=1+E(w)\)，与区间、等差数列误差无关。 |
| 1 | \(1+\lambda\) 给 \(E\ge1\)，反射权乘 \(w\) 给 \(1+E(w)\)，均不能换入 \(H\)。 |
| 2 | 半素数已由卷积恒等式消去，素数平方等高次幂单独扣除。 |
| 3 | 直接固定 \(x+y=N\)，等价保留 \(e(-N\alpha)\)。矩阵四次迹与已否定的深弧四次矩不同。 |
| 4 | (X) 要求每个 \(N\)，没有从平均推回指定点。 |
| 5 | 辅助素模只作无回绕展开，BV 只用到 \(N^{1/3}\)，合并四项明列为猜测。 |
| 6 | (X) 的原矩阵只取 \(uv\) 合数，未输入素数对正性，也不用 R、S 谱假设。 |

终局阈值尚未显式化，不能与 \(4\cdot10^{18}+32768\) 衔接。

## 六、首个检验已经完成

使用指定 Python，设置单线程运行。以有理数逐项核对所测各个 \(d\le Z\) 的周期均值。

### 6.1 反射矩阵四点统计

| \(D\) | \(N\) | 真权 \(J(A)\) | 反射假权 \(J(A^-)\) |
|---:|---:|---:|---:|
| 64 | 20,480 | −0.011875 | 1.651361 |
| 128 | 81,920 | −0.009403 | 1.966981 |
| 256 | 327,680 | 0.003864 | 2.445580 |
| 512 | 1,310,720 | −0.000658 | 2.686951 |
| 1024 | 5,242,880 | 0.000059 | 2.755537 |

**通过预设线。**

最后一档真权未扣同行同列的归一化四次迹为 0.082007。反射假权为 3.413649。

### 6.2 直接计算四个互异迹参数的贡献

另按四位置集合分拆容斥，直接计算互异 \(t\) 的和。

| \(D\) | 辅助素数 \(p\) | 真权互异参数项 | 秩一反例互异参数项 |
|---:|---:|---:|---:|
| 8 | 1283 | 0.652074 | 0.702396 |
| 16 | 5147 | 0.500819 | 0.862411 |
| 32 | 20483 | 0.422691 | 0.933029 |

此时 \(p^{1/2000}<2\)，相邻只包含参数相等。

重建误差小于 \(10^{-10}\)，Parseval 检查通过。

注意，6.1 删除的是矩阵同行、同列项，6.2 删除的是重复迹参数项。这是两种不同操作。

有限数据不能验证 (X)，但秩一反例已显示，四个互异参数可以整齐地保留几乎全部四次迹。

### 6.3 U 模型对照

无需模拟影子集合。对任何 \(U\subseteq\mathbb P\)，恒等式

\[
E(2\,1_Uw)=1+E(w)
\]

直接成立。

所以真权与 U 在这个检验上的差值精确为 1。即使 U 满足库中全部等差数列匹配条件，这个差值仍然存在。

---

## 七、这个社区为什么至今没打下二元哥德巴赫

函数域里，不可约性本身能由 Frobenius 圈型读出。几何单值群的直积可以直接处理两个不可约条件之间的关系。

整数问题里，能够控制的是辅助 Kloosterman 层。素数信息仍然存在于整族 \(h_t\) 之中。

具体障碍有三层：

1. [FKM 的完全积和定理](https://arxiv.org/pdf/1405.2293) 控制共用一个变量的迹函数乘积。
2. [KMS](https://arxiv.org/pdf/1511.01636) 和 [FKMS](https://arxiv.org/pdf/2511.09459) 能控制单核短双线性和。
3. [Polymath 的分布定理](https://msp.org/ant/2014/8-9/ant-v8-n9-p03-p.pdf) 有模数与余类限制。

这些结果均未给出四角乘法矩形上、由真实素数生成的整族系数的联合相消。

本钥匙绕过了从光滑模推广到全部模的要求，也把重复参数和部分低复杂度参数关系的贡献排除了。

**仍未绕过反射奇偶障碍。**

下一轮应优先寻找能够排除上述乘法特征共谋的素数系数恒等式。如果只能改善单个 \(K_t\) 的估计或单个 \(h_t\) 的上界，不建议继续投入。

## 八、文献覆盖说明

### [已打开]

以下均打开了原文并检查相关定理或段落。

- [Deligne，《La conjecture de Weil II》](https://publications.ias.edu/sites/default/files/Number40.pdf)，定理 3.3.1。
- [Katz，《Gauss Sums, Kloosterman Sums, and Monodromy Groups》](https://web.math.princeton.edu/~nmk/Katz-GKM.pdf)，主定理 11.1。
- [Fouvry–Kowalski–Michel，《A Study in Sums of Products》](https://arxiv.org/pdf/1405.2293)，例 2.3、推论 1.6。
- [Kowalski–Michel–Sawin，《Bilinear Forms with Kloosterman Sums and Applications》](https://arxiv.org/pdf/1511.01636)，定理 1.1。
- [Fouvry–Kowalski–Michel–Sawin，《Bilinear Forms with Trace Functions》](https://arxiv.org/pdf/2511.09459)，定理 1.1、1.3。
- [Polymath，《New Equidistribution Estimates of Zhang Type》](https://msp.org/ant/2014/8-9/ant-v8-n9-p03-p.pdf)，引理 3.3、推论 6.6、命题 6.9。
- [Bank–Bary-Soroker，《Prime Polynomial Values of Linear Functions in Short Intervals》](https://arxiv.org/pdf/1410.1283)，定理 1.1、命题 2.5。
- [Huang–Li，《Goldbach Conjecture and Elliott–Halberstam Conjecture》](https://arxiv.org/pdf/2005.03811)，扭曲 EH 定义及推论 1。
- [Peter S. Park，Bombieri–Vinogradov 讲义](https://scholar.harvard.edu/files/pspark/files/bv.pdf)，定理 1.3。

本地已读 K11 简报、共同说明、入场表、现状整理，并抽查 `E_out.md`、`FrontierGrhMinorFloor`、`FrontierGrhDeepEquivalence`、`FrontierGrhMediumZones`、`RedTeamALiouvilleFamilyShadow`、`ROADMAP.md` 和 `gaps.json` 的 `packet-deep-*` 条目。

未运行或构建快照代码。

### [只看到摘要]

没有据此采用的关键结论。

### [凭记忆，未核]

没有据此采用的关键定理。Bombieri–Vinogradov、Heath-Brown 首发原文以及外部 GRH 证明声明未打开。前两项通过已打开的讲义和 Polymath 原文核对。

---

## 九、创建文件清单

工作目录 `G:\Projects\Ai For Math - Claude\work\goldbach-l6\钥匙工坊\ws\K11` 内仅创建以下两个文件。

| 文件 | 内容 |
|---|---|
| [结果.md](./结果.md) | 完整中文研究报告、归约、反例、检验结果及文献覆盖 |
| [check.py](./check.py) | 单线程数值检验、Ramanujan 周期均值核验、迹函数重建及四参数容斥计算 |

复现命令为 `D:/anaconda/python.exe -B check.py`。

**最终判断：保留一把候选，已判死一个弱版本。真正值得深攻的是 (X) 中素数系数的联合算术结构。**