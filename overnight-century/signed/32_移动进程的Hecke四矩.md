# Century signed 32　移动进程的 Hecke 四矩

2026-12-13 新加坡。联用 [29](./29_保留移动进程的联合谱估计.md)、[30](./30_移动相位的无容斥延拓.md)、[paths 15A](../paths/15A_双尖点估计中的Hecke四次矩.md)。将 (29.1) 的幂次窗口改为 (32.1)。应用目的之一是接近半长的两块真素数条件与另两块可带权的模数相配时，模数可略过 $N^{3/5}$。这里的 $q$ 仍为游离整数，不是双真素数渐近式。

## 1　结论

沿用 29 的 $D=UV_0=N^\delta,\ M=N^\gamma,\ K_0=M/U=N^\kappa,\ T=N/M$，$\sigma>0$ 固定，$\theta=7/64$。设
\[
 \begin{gathered}
 \gamma\le1/2,\qquad\delta\ge1/2,\qquad U,V_0,K_0\ge N^\sigma,\\
 4\delta+\tfrac72\kappa \le 1+3\gamma-\tfrac\theta2-\sigma,
 \qquad
 3\delta+\tfrac52\kappa \le \tfrac78+2\gamma-\tfrac\theta2-\sigma .
                                                               \tag{32.1}
 \end{gathered}
\]
则 [29 (29.2)–(29.3)](./29_保留移动进程的联合谱估计.md) 在相同权与相同条件下成立。即对 $mn+uvq=N$，$m\sim M,\ u\sim U,\ v\sim V_0,\ 1\le n\le 2T$，无条件得到任意 $\alpha_m,\eta_v$ 的短 Ramanujan 投影之平方误差 $\ll N K_0 N^{-c}$。再有 [mirror 19 (10)](../mirror/19_任意小素因子下的短模投影.md) 的乘法特征条件，就有任意联合权 $\beta_{u,n}$ 的
\[
 \boxed{\qquad
 \sum_{u,v,m,n}\beta_{u,n}\alpha_m\eta_v
  \left(1_{uv\mid mn-N}-\frac{1_{(mn,uv)=1}}{\varphi(uv)}\right)
                   \ll N^{1-c'} .
 \qquad}                                                     \tag{32.2}
\]
与 29 相同，各权模长 $N^{o(1)}$，$(muv,N)=1$。此处 (32.2) 暂无 $q$ 的正性和区间截口，若需要按 [mirror 17 §7](../mirror/17_短模因子与四个带权变量.md) 切短格，主项中同加实商 $(N-mn)/(uv)$ 的区间。切格时单特征条件须在 $m$ 的各子区间保持，Dirichlet GRH 下的真素数及 [mirror 18 §4](../mirror/18_分解稠密模数的真素数长商.md) 所用两类权都满足。

取 $\gamma=1/2$ 时可达
\[
     \frac12\le\delta<\frac{233}{384}=0.60677083\ldots
\]
并保留一个依赖于余量的 $\kappa>0$。例如 $\delta=.6,\ \kappa=.007$，则 $U=N^{.493},\ V_0=N^{.107}$。这是对 $\gamma$ 接近 $1/2$ 的输入，单独不足以对 $P(N-uvq)$ 得出同等范围。

## 2　需保留倒数频率权的范数

采用 [30 §2](./30_移动相位的无容斥延拓.md)，故 (29.11)–(29.16) 中 $f=1$。仍取 29 §2 的 $U_1,V,K=K_0/b,\ H,H_c=D^2K/N,\ V=DK/M,\ S,\ P=VS,\ g,d,c,D_0=dc$，以及 §§3–4 的 $A,B,Q=AB,\ a=(\ell,B),\ B_0=B/a,\ p=D_0 A a$。下文比值允许 $N^{O(\epsilon)+o(1)}$ 倍的损失。以 $\epsilon$ 依次远小于固定余量，最后取 $0<\rho<\epsilon/10$。

原稿主要误差步骤中，对每一四标记组合、$a\mid B$、频率盒 $|R|\asymp Z,\ |j|\asymp J$，要处理 (29.11) 经权分离得到的
\[
   U_1\sum_{R,j} z_R y_j
       \sum_{\substack{B_0\mid D'\\(D',p)=1}}
       \frac{S(NR\bar p,j;D')}{D'}
          \Phi\!\left(\frac{4\pi\sqrt{N|Rj|}}{D'\sqrt p}\right).
                                                               \tag{32.3}
\]
分离的单位相位可分别计入 $z_R,y_j$，范数不变。两符号按 15A 分开。参数是
\[
 \begin{gathered}
 Q_{\rm sp}=p B_0=D_0 Q,\quad (p,B_0)=(N,Q_{\rm sp})=1,\\
 J_0=B_0 K/d,\quad J\ll N^\epsilon J_0,\qquad
 R_* =H Q_*/P,\quad Q\asymp Q_*,\quad Z\ll N^{O(\epsilon)}R_*.
 \end{gathered}
\]
由 (29.14)，测试因子至多
$(R_*/Z)^\theta(J_0/J)^\theta$ 再乘允许的损失。权 $y_j$ 满足
\[
 |y_j|\ll K,\qquad
 (J_0/J)^\theta\sqrt q\,\|y_{q\mid}\|_J
 \ll \sqrt{J_0K}\big(1+Kq/B\big)^{1/2}
                       \qquad(q\mid B_0),                    \tag{32.4}
\]
这正是 (29.13)、(29.16) 在 $f=1$ 时的结论，已用 $K/a\le K$。下标 $q\mid$ 表仅保留 $q\mid j$，$J$ 表所取二进盒。直接用 (V1) 与平凡 $|y_j|\le K$ 会损失一个 $\sqrt K$。下两节处理这处损失。

## 3　四矩的任意二范数形式

[paths 15A (V4)–(V5)](../paths/15A_双尖点估计中的Hecke四次矩.md) 中 $\sqrt{J_0}$ 可改为任意 $\|\beta\|_2$。这里只修改 (V4) 证明中短序列的四矩。沿用其 $d,b$ 两个除数的临时记号，固定 $b$ 后，卷积
\[
         \sum_{i'_1 i'_2=t}
                     \beta_{d b i'_1}\beta_{d b i'_2}
\]
的 $t$ 二范数至多是 $N^{o(1)}\sum_i|\beta_{d b i}|^2$，由乘积重数为约数个和 Cauchy。对 $b$ 求和时同样由约数界，至多再付 $N^{o(1)}$。故完全沿用 (V2) 得所需 $\|\beta\|_2$ 版本。因 (V4) 的证明从未除以 $\rho_f(1)$，旧形式与连续谱无须另行修正。相关发表输入及复核见 [31](./31_复核路径的Hecke四矩.md)。注意这一步只对 (V5) 作替换，在 (V1) 中尚须支付两次 Selberg 变换的所有除数。

现在对 (32.3) 应用 (V6)–(V7)。为避免和已有字母冲突，本节将 15A 的 $a,v,w,b,u$ 五个参数依序改记为 $e,t,w',b',u'$。有 $e u'\mid N,\ w'\mid Q_{\rm sp}^\infty$。新水平 $Q_{\rm sp}/(B_0,t)$，第一组短频长度 $J/(t w'b'u')$，另一组长度 $Z w'/(e t b')$。第一固定指数 $N/(e u')$。与 (V8) 相同地估前两大筛因子，但把第三个因子展开为 $1+\sqrt{Z w'/Q_{\rm sp}}$，以 (V5) 的二范数版得 (32.3) 至多为
\[
 \begin{split}
 U_1\sqrt p\ N^{\theta/2}
 &(R_*/Z)^\theta(J_0/J)^\theta
      (1+\sqrt N/Q)^{1/4}(1+J^2/Q)^{1/4}\\
 &\cdot\sum_{e,u',w',t,b'}(B_0,t)^{1/4}
         \left(1+\sqrt{\frac{Z w'}{Q_{\rm sp}}}\right)
        \|z_{e t b'\mid}\|_Z\,\|y_{t w'b'u'\mid}\|_J .
 \end{split}                                                  \tag{32.5}
\]
所有隐去的乘子为 $N^{O(\epsilon)+o(1)}$。这里 $e,u',w'$ 各只有 $N^{o(1)}$ 个选项，包括 $w'$ 用 15A §5 的 Rankin 界。

## 4　除数与频率合并

暂固定 $e,u',w'$。将 (32.5) 中的 $1$ 和根式分开。

**第一项。** 按 $q=(B_0,t)$ 分组。固定 $q\mid B_0$ 后有
\[
   \sum_{t,b':\ (B_0,t)=q}
       \|z_{e t b'\mid}\|_Z\,\|y_{t w'b'u'\mid}\|_J
              \ll N^{o(1)}\|z\|_Z\|y_{q\mid}\|_J.
\]
这是对 $t,b'$ 用 Cauchy，每个频率可被计入的次数至多是约数函数的平方。因此对这一项用 (32.4)，乘回 $(J_0/J)^\theta$，对 $t,b'$ 加总后至多为
\[
     \sqrt{J_0K}\,\|z\|_Z\big(1+\sqrt K B^{-1/4}\big),
                                                               \tag{32.6}
\]
因为 $\max_{q\mid B_0} q^{-1/4}\sqrt{1+K q/B}\le 1+\sqrt K B^{-1/4}$。

**根式项。** 此项只用 $\|y_{t w'b'u'\mid}\|_J\ll K\sqrt{J/(t w'b')}$。因
\[
 \frac{Z}{Q_{\rm sp}}\ll N^{O(\epsilon)}\frac{H}{VS}
      \ll N^{O(\epsilon)}\frac{M^2}{N K}
      \le N^{O(\epsilon)}/K,
\]
根式中的 $\sqrt{w'}$ 和多出的 $\sqrt K$ 均消失。再用 (V8) 的两个 Cauchy 因子
\[
 \sum_{t,b'}\|z_{e t b'\mid}\|_Z^2\ll N^{o(1)}\|z\|_Z^2,\qquad
 \sum_{t,b'\ll J}\frac{(B_0,t)^{1/2}}{t b'}\ll N^{o(1)}.
\]
因为 $\theta<1/2$，乘回 $(J_0/J)^\theta$ 后同样不超过 (32.6)。

于是对每组四标记，(32.5) 至多为
\[
 M N^{\theta/2}
     \big((Q+\sqrt N)(Q+B^2 K^2)\big)^{1/4}
     (1+\sqrt K B^{-1/4})(R_*/Z)^\theta\|z\|_Z
\]
乘允许的损失。这里用到 $U_1\sqrt{p J_0 K}=M\sqrt{c Q}$，$c\le N^\epsilon$ 是 29 §2 的短因子。注意 $A,B\ll V^2$，$Q=AB$。故
\[
 \begin{split}
 (Q+B^2 K^2)^{1/4}(1+\sqrt K B^{-1/4})
     &\ll \sqrt{V K}\, (B^{1/4}+\sqrt K)\\
     &\ll V\sqrt K ,
 \end{split}
\]
最后用了 $K\le V$。因此即使 $B$ 比 $V^2$ 小很多，(32.6) 也无额外耗损。

## 5　终计

对每一个 $Q,A,B$ 盒，由 (29.9) 和 $R_*\ll N^{O(\epsilon)}H_c V^2\le N^{O(\epsilon)} V^4$ 得
\[
 \sum_{\rm lab} (R_*/Z)^\theta\|z\|_Z
       \ll N^{O(\epsilon)+o(1)}P^2 H(1+R_*^\theta/\sqrt V)
       \ll N^{O(\epsilon)+o(1)}P^2 H .
\]
这里用了 $4\theta<1/2$。$a\mid B$ 的选择只有约数个，分离出的相位不改变各组的范数。合并上述估计并除以 (29.6) 的基准 $M^2P^2$，可得全部 $R j\ne0$ 的相对界
\[
 \boxed{\quad
       N^{O(\epsilon)+o(1)}
       \frac{H_c\sqrt K}{M} N^{\theta/2}
                                 (V^2+N^{1/8}V).
 \quad}                                                      \tag{32.7}
\]
$R=0$ 的相对代价为 $M^2/(NK)$ 乘小损失。$R\ne0,\ j=0$ 的 $H_c^2/M$ 也已被 (32.7) 支付，因 $H_c/V^2=M^2/(NK)$。代入 $H_c=D^2K/N,\ V=DK/M$，(32.7) 两项的指数分别不超过
\[
    4\delta+\tfrac72\kappa-1-3\gamma+\tfrac\theta2,\qquad
    3\delta+\tfrac52\kappa-\tfrac78-2\gamma+\tfrac\theta2.
\]
这正是 (32.1)。随后按 29 §6 加总固定参数和交叉项，恢复原来的短模投影及主特征比较，证毕。

**边界。** 若 $\gamma=1/2$，两条对 $\delta$ 的界在 $\kappa\downarrow0$ 时为 $313/512$ 与 $233/384$，故取后者。若 $\delta=3/5,\ \gamma=1/2$，两条对 $\kappa$ 的上界分别为 $29/2240$ 与 $13/1600$，都大于 $.007$。这不意味着全范围的 well-factorable 权达到同一模数长度，因为还需要适配其他 $\gamma$，并控制小于总支撑长度的各个盒。
