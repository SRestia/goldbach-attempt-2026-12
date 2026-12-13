# 从反射到乘法的逐点估计

这里的结论适用于所有充分大的整数中心。采用题设 GRH，未调用关于刘维尔函数相关和的外部结论。没有检索或声称文献首创性。

## 1. 命题

写 \(L=\log N,\ \ell=\log L,\ U=L/\ell,\ \lambda(n)=(-1)^{\Omega(n)}\)。给定 \(\tau\in\{1,-1\}\)，令
\[
 E^{(\tau)}=\#\{0<x<N:\lambda(N-x)\ne \tau\lambda(x)\}.
\]
则存在绝对常数 \(C\) 使
\[
 \boxed{E^{(\tau)}\ge N\exp(-CU).} \tag{1}
\]
特别地，取 \(\tau=-1\) 给出同奇偶的逐点下界。结果允许偶数、平方因子及许多素因子。只用它还未推出真素数配对。

## 2. 带显式损失形状的特征和界

需要一个比任意固定 \(\epsilon\) 损失更精确的推论。对每个 \(q\le N\)、模 \(q\) 的任意特征及 \(1\le T\le N\)，有
\[
 \left|\sum_{n\le T}\lambda(n)\chi(n)\right|
 \le\sqrt T\exp(C_0 U). \tag{2}
\]
下面给出推导，特别处理主特征。记 \(j=1_{\chi\ {\rm 主}}\)，
\(B(s)=L(s,\chi)((s-1)/(s+1))^j\)，
\(H(t)=\log(3q(3+|t|))\)。这里函数 \(L(s,\chi)\) 与实数 \(L=\log N\) 由自变量区别。减去周期平均再用分部求和，在 \(\sigma\ge.02\) 有 \(|B(s)|\ll q(3+|s|)^2\)。中心 \(s_0=2+it\) 的模长由欧拉积一致下界控制。在半径 1.98 的圆上用 Jensen 公式，得半径 1.96 内的零点数按重数为 \(O(H(t))\)。在 \(1.94<r<1.95\) 选无边界零点的半径。对每个圆内零点 \(s_0+a\) 除去因子
\[
 \frac{r(w-a)}{r^2-\bar a w},\qquad w=s-s_0.
\]
因子在圆周模长为 1，商函数全纯无零。其对数实部上界为 \(O(H(t))\)，中心实部有常数下界。对上界减此对数得到的非负实部函数取圆周傅里叶系数，\(n\ge1\) 阶系数模长至多为中心实部的两倍乘 \(r^{-n}\)。因此在 \(|w|\le1.8\) 上对数导数为 \(O(H(t))\)。加回各因子的导数，得在 \(1/4\le\sigma\le2\) 的水平直线上
\[
 \frac{L'}{L}(\sigma+it,\chi)=
 \sum_{|\rho-s_0|<r}\frac1{\sigma+it-\rho}
   -\frac j{\sigma+it-1}+O(H(t)).
\]
GRH 使圆内各零点都在 \(1/2+i\gamma\)。圆内包括 \(|\gamma-t|\le1\) 的全部零点。于是 \(L'/L(1/4+it)\ll H(t)\)，并且记 \(A(s)=-L'/L(s,\chi)\)，若 \(s=1/2+\eta+it,\ 0<\eta\le1/4\)，取实部得
\[
 \sum_{\rho}\frac{\eta}{\eta^2+(t-\gamma)^2}
 \ll H(t)+|A(s)|.
\]
这里和取整个临界带内的零点，尾部用单位高度零点数界求和即可。相同的局部公式允许在趋向正负无穷的每个单位高度区间内选距离所有零点纵坐标 \(\gg H^{-2}\) 的水平线，使线上 \(1/4\le\sigma\le2\) 有 \(A\ll H^3\)。

设 \(|t|\le N^{10},\ Z=L^{1/4}\)。沿 \(\Re w=2\) 积分
\[
 \frac1{2\pi i}\int A(s+w)
       \frac{Z^{2w}-Z^w}{w^2\log Z}\,dw .
\]
展开级数后权为 \((\log^+(Z^2/n)-\log^+(Z/n))/\log Z\)，故积分模长 \(O(Z\log Z)\)。把线移到 \(\Re(s+w)=1/4\)，用上述水平线截断，水平边趋零。新竖线的积分模长 \(\ll H(t) Z^{-1/4}/\log Z\)，这里用
\(\int H(t+v)/(1+v^2)\,dv\ll H(t)\)。
原点留数为 \(A(s)\)，主特征在 \(1-s\) 的留数为 \(O(Z)\)，因为 \(|1-s|\ge1/4\)。零点留数绝对和至多为
\[
 \ll\frac{Z^{-\eta}}{\eta\log Z}\big(H(t)+|A(s)|\big).
\]
取足够大的绝对常数 \(a_0\)，在 \(\eta\ge a_0/\log Z\) 吸收右侧含 \(A(s)\) 的项。对所得界从 \(\eta\) 积分至 \(1/4\)，用
\(\int_{a_0}^{\infty}e^{-u}du/u=O(1)\)，得损失至多
\(O(Z\log Z+H(t)/\log Z)=O(U)\)。
在 \(\sigma\ge3/4\) 时，jiu1_r2.md 第 2 节三圆论证直接给
\(\log|1/L(s,\chi)|\le O((\log N)^{1-c})\)，其中 \(c>0\) 固定，主特征在 1 处取倒数连续值。合并这两段，整个 \(\sigma\ge1/2+a_0/\log Z\) 都有
\[
 |L(2s,\chi^2)/L(s,\chi)|\ll (\log Z)\exp(O(U)).
\]
最后用这一商的狄利克雷系数 \(\lambda(n)\chi(n)\)，取半整数端点 \(\lfloor T\rfloor+1/2\)，从 \(1+1/L\) 截断 Perron 反演，高度 \(N^8\)，移线至 \(1/2+a_0/\log Z\)。截断误差用第 2 节所述半整数求和法为 \(O(N^{-6})\)，横边 \(o(1)\)，竖线损失 \(O(\log N)\) 及 \(T^{a_0/\log Z}\)，均可并入 (2)。


## 3. 由反射误差推出小素数乘法误差

在 \(\mathbb Z/N\mathbb Z\) 上令 \(f(0)=0\)，其余 \(f(x)\) 取最小正代表的 \(\lambda\)。设
\[
 E=E^{(\tau)},\qquad
 E_b=\#\{x:f(bx)\ne\lambda(b) f(x)\}.
\]
完全积性及乘 \(b\) 至多有 \((b,N)\) 个原像给出
\[
 E_{ab}\le E_b+(b,N) E_a,\qquad
 E_k\le 2k\sum_{r\mid k,\ r\ {\rm prime}}E_r/r .\tag{3}
\]
第二个界按各个素因子依次展开，第 \(i\) 个因子的系数至多是之前所有因子的乘积。同一素数 \(r\) 的系数从最后一次往前至少成倍递减，故总和不超过 \(2k/r\)。

令 \(p\) 为素数。把 \(0,x,\ldots,(p-1)x\) 放在周长为 \(N\) 的圆上，最短圆周间隙不超过 \(N/p\)，允许重合。故有 \(1\le k<p\) 使 \(kx=\pm y\bmod N,\ 0\le y\le N/p\)。当 \(x\ne0\) 且
\[
 f(kx)=\lambda(k) f(x),\qquad
 f(kpx)=\lambda(k) f(px)
\]
同时成立时必有 \(y>0\)。排除 \(y=N/p\) 后，若符号为正，则 \(py<N\)，所以 \(f(pkx)=\lambda(p) f(kx)\)。若符号为负，则在反射关系 \(f(-u)=\tau f(u)\) 对 \(u=y,py\) 都成立时也得到同一结论。代回两式即得 \(f(px)=\lambda(p)f(x)\)。

对每个 \(k\) 两个乘法关系的失败数至多为 \((1+(p,N))E_k\)，端点至多 \(2k\) 个，反射失败至多 \((k+ k(p,N))E\)。相加并用 (3) 得
\[
 E_p\le C_2 p^2(p,N)\left(E+1+
       \sum_{r<p,\ r\ {\rm prime}} E_r/r^2\right).\tag{4}
\]
实际只需对 \(k<p\) 中的倍数求和，因 \(\sum_{k<p,r\mid k} k\le p^2/r\)。于是写 \(D(v)=\prod_{r\le v,\ r\mid N,\ r\ {\rm prime}}r\)，则
\[
 E_p\le p^2(E+1)(1+C_2)^{\pi(p)}D(p). \tag{5}
\]
这一步若不把 \((p,N)\) 计入，就不能用于任意合数模。

## 4. 处理多小因子的模数

取 \(B=C_B L\)，常数 \(C_B\) 由下一节决定。检查到第一个 \(p\le B\) 使
\[
 D(p)\ge D_0=\exp((2C_0+4)U)
\]
便停止。若没有这样的 \(p\)，检查到 \(B\)。在所检查的全部素数处 \(D(p)\le B D_0\)。因 \(\pi(B)\ll C_B U\)，若 (1) 不成立，取 \(C\) 足够大，(5) 便给出
\[
 E_p\le N e^{-5U} \tag{6}
\]
对检查过的素数同时成立。

若中途达到门槛，令 \(D=D(p),\ q=N/D\)。对每个素数 \(r\mid D\)，函数 \(\lambda(r)f(rx)\) 在平移 \(N/r\) 下不变，与 \(f\) 仅在 \(E_r\) 点上不同。因此 \(f\) 与其任意一个 \(N/r\) 的整数倍平移至多在 \(2E_r\) 点上不同。由中国剩余定理，模 \(N\) 中任意 \(jq\) 可写成每个 \(N/r\) 的一个整数倍之和。叠加误差可知，设
\[
 b(x)=D^{-1}\sum_{j=0}^{D-1} f(x+jq),
 \qquad \sum_{x=1}^{N-1}f(x)b(x)=N-o(N).
\]
可是 \(b\) 是模 \(q\) 的有界函数。按 \(g=(x,q)\) 分块，\(b(gn)\) 限制到模 \(q/g\) 的单位群时，特征展开的系数绝对和不超过 \(\sqrt{\varphi(q/g)}\)，由 Parseval 及 Cauchy 不等式可知。结合 \(\lambda(gn)=\lambda(g)\lambda(n)\) 与 (2) 得
\[
 \left|\sum_{x=1}^{N-1}f(x)b(x)\right|
 \le \sum_{g\mid q}\sqrt{N/g}\sqrt{q/g}\exp(C_0 U)
 \le N D^{-1/2}(1+L)\exp(C_0 U)=o(N).
\]
矛盾。

## 5. 小素数单位的乘积

若没有达到门槛，取 \([B/2,B]\) 里不整除 \(N\) 的素数。有 \(P\ge(C_B/4)U\) 个，因为此段素数渐近为 \(C_B U/2\)，整除 \(N\) 的至多 \(L/\log(B/2)\) 个。取 \(k=\lfloor L/(2\log B)\rfloor\sim U/2\)，让 \(\mathcal D\) 为这些素数中任取 \(k\) 个不同素数的乘积所成的集合，均不超过 \(\sqrt N\)，都是模 \(N\) 不同的单位。先选定足够大的固定 \(C_B\)，使
\[
 J=|\mathcal D|=\binom Pk\ge(P/k)^k>\exp((2C_0+4)U).
\]
它们的 \(\lambda(d)\) 同为 \((-1)^k\)，且 \(E_d\le k N e^{-5U}\)，这里 (3) 的第一式没有原像损失。故
\[
 \left|\sum_{x\in G}f(x)\sum_{d\in\mathcal D}f(dx)\right|
 \ge J(\varphi(N)-2k N e^{-5U}),\quad G=(\mathbb Z/N\mathbb Z)^* .
\]
另一方面，用群特征展开，(2) 及两次正交性给
\[
 \sum_{x\in G}\left|\sum_{d\in\mathcal D}f(dx)\right|^2
 =\frac1{\varphi(N)}\sum_{\chi\bmod N}
 \left|\sum_{x\in G} f(x)\overline{\chi(x)}\right|^2
 \left|\sum_{d\in\mathcal D}\chi(d)\right|^2
 \le Ne^{2C_0U}J.
\]
因 \(N/\varphi(N)\le\zeta(2)\sum_{d\mid N}1/d\le \zeta(2)(1+L)\)，由 Cauchy 不等式导出 \(J\ll (1+L)e^{2C_0U}\)，再次矛盾。证毕。

## 6. 信息源与适用范围

小弧上的精确乘法用到真整数的分解。全局排斥乘法近似特征用到 \(\lambda(p)=-1\) 在全部素数上成立，从而有 (2) 的欧拉积。把函数换成模素数的奇二次特征，在单位群上反射可以完全变号，(2) 对同一二次特征直接失败。若只删去素数行而保留真实 \(\lambda\)，(1) 仍成立，故不能靠 (1) 单独辨别这一类影子。同样地，合数有符号换权后，(1) 只计无权行。它没有声称控制负权。

