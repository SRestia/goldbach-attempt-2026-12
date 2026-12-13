# F1 第二轮　保留逐模最大截断的偶数因子替换

本稿把 F1_even.md 的精确奇偶投影带回原题的绝对值范数。使用 F1_BC.md 的 (B4)，F1_signed_k.md 的 (K1)、(K9)，以及 F1_mirror.md 的 (M3)。在平方根窄窗口内不用 (M3)。仍缺最终的反射相关抵消。

## 1　结论

记 $L=\log N,\ Y_a=\exp(L^a)$，$\mathcal T_Q$ 为 F1_dispersion.md 的逐模最大截断范数，$q\sim Q$ 在本稿采用 $Q\le q<2Q$，可任取子集，$(q,N)=1$。置
\[
 A(n)=\mu^2(n)\sum_{d\mid n}\mu(d)(\log(\sqrt n/d))_+,\qquad
 E(n)=\tfrac12\mu^2(n)\sum_{d\mid n}\mu(d)|\log(d/\sqrt n)|,\qquad
 \widetilde E(n)=1_{(n,N)=1}E(n).
\]
于是 $E$ 只支撑在平方自由、素因子个数为正偶数的合数上。用题准 GRH，对任意固定 $0<\sigma<1$、$\epsilon>0$，有
\[
 \boxed{\mathcal T_Q(\Lambda+2\widetilde E)
       \ll_{\sigma,\epsilon} N L^{-3/2+\epsilon}
       \quad (1\le Q\le N^\sigma).}
 \tag{A1}
\]
对任意固定 $0<w<1,\ C>0$ 的平衡窗口，另有
\[
 \boxed{\mathcal T_Q(\Lambda+2\widetilde E)
        \ll_{w,C,\epsilon} N L^{-2+w+\epsilon}
  \quad(\sqrt N Y_w^{-C}\le Q\le\sqrt N Y_w^C).}
 \tag{A2}
\]
(A2) 使用的是平衡模数分解和短素因子色散，与有限矩证明相互独立。特别地，对 $0<w<1/2$，
\[
 \sum_{\substack{\sqrt N Y_w^{-C}\le q\le\sqrt N Y_w^C\\(q,N)=1}}
 (\log q)\max_{y<N}
 \left|\sum_{\substack{n\le y\\q\mid N-n}}
     (\Lambda(n)+2\widetilde E(n))\mu(N-n)\right|
 \ll N L^{-1+2w+\epsilon}=o(N)
 \tag{A3}
\]
（取 $\epsilon<1-2w$）。故这个窗口内即使是加权端点绝对和，也可将 $\Lambda$ 换为 $-2\widetilde E$，代价 $o(N)$。这只是替换的误差，没有给替换后本身的 $o(N)$。在全部尺度上 (A1) 可合并为 $O(N L^{-1/2+\epsilon})$，付不起另一个 $\log q$，更未得到任意对数精度。

由 (E2) 的精确版 $P+2E=2A$，更换 $1_{(n,N)=1}P$ 为 $\Lambda$ 仅付 $N^{1/2+o(1)}$，只需证明对 $1_{(n,N)=1} A(n)$ 的两个界。

## 2　预处理

取固定 $\eta>0$，满足 $10\eta<\min(\epsilon,1-w,1-\sigma)$；不涉及 $w$ 时略去这一限制。以下目标误差 $NL^{-B}$ 中 $B$ 可先任意指定，各次截断通过选更大的固定对数精度支付。为保留系数依赖，只写
\[
 (\log(\sqrt n/d))_+=\int_1^{\sqrt N}1_{d\le z}1_{n\ge z^2}\,\frac{dz}{z}.
 \tag{A4}
\]
在 $d>\sqrt N/Y_\eta$ 部分，这一积分的有效总质量至多 $L^\eta$。每个 $q$ 在所有步骤可先选截点与相位。$n$ 的截断限制 $qk=N-n$ 在依 $q$ 变化的区间，$k$ 限于相应的整数区间。先去掉 $qk<N/L^{B_0}$，代价 $O(NL^{-B})$，由 $\sum_{n} L\tau(n)\tau(N-n)$ 的固定次矩及 Cauchy，选充分大的 $B_0$。其余 $k$ 的二进段满足 $QK\asymp qk\in[N/L^{B_0},N]$（允许常数因子）。删除的是原和中的尾部，在分离时仍保留严格区间。

$d\le N^{.2}$ 的部分直接用 F1_TypeII.md (T1)。具体地，将 $\mu^2(n)$ 和 $(n,N)=1$ 展开为 $t^2\mid n,\ v\mid(n,N)$，只留 $t,v\le N^{.02}$，两尾以 $N^{1-.02+o(1)}$ 控制。余下 $[d,t^2,v]\le N^{.26}$，每个系数至多 $\tau^3$，(A4) 后 (T1) 给幂省。此小段可直接在原和做，无需 $qk$ 尾截断。

以下 $N^{.2}<d\le\sqrt N$。因 $(n,N)=1$ 恰是 $(qk,N)=1$，先限制 $(k,N)=1$ 及 $(d,N)=1$。展开 $\mu^2(n)$ 为 $\sum_{t^2\mid n}\mu(t)$，$(t,N)=1$。以及
\[
 \mu(qk)=\mu(q)\mu(k)\sum_{c\mid(q,k)}\mu(c).
\]
仅保留 $t,c\le L^{B_1}$，其中 $B_1$ 可按目标精度任取充分大常数。任一越界要求 $n$ 或 $N-n$ 含大平方约数，用固定次矩同前。令 $z_0=(d,t)$，$d=z_0 D'$，故 $(D',tN)=1$ 且 $\mu(d)=\mu(z_0)\mu(D')$。取 $k=c x$，展开后的 $k$ 权为 $\mu(c)\mu(cx)=\mu^2(c)\mu(x)1_{(x,c)=1}$，并且 $(x,N)=1$。当 $c\mid q$ 时方程化为
\[
 H=t^2 D',\qquad x(cq)\equiv N\bmod H,\qquad (H,N)=1 .
 \tag{A5}
\]
$q$ 的权可任意有界，含 $c\mid q$；$D'$ 在一个区间内，外层系数为 $\mu(D')$ 乘已述限制。$(D',t)=1$ 用到了 $d$ 平方自由，确保 $[d,t^2]=t^2D'$。固定 $t,z_0$ 时 $D'\mapsto H$ 单射。

凡需要从 $x$ 与 $q$ 的区间中分离系数，按 F1_TypeII.md 第 1.2 节的半整数 Perron 进行，损失 $O(L)$，给 $x$ 一个多项式高度的虚幂及可由分部求和吸收的实幂，端点与其它任意相位只进 $q$ 权。这种分离仅用于需要任意次对数节省的部分，不在最后的正上界筛中承担额外代价。

## 3　先去 k 有标记的部分

取
\[
 \mathcal I=\{p:Y_\eta\le p\le Y_{1-\eta},\ p\text{ 素数}\},
 \qquad J(k)=1_{\exists p\in\mathcal I,\ p\mid k}.
\]
当 $J(k)=1$，$J(x)=1$，$x$ 取最小标记素因子 $p$，用 F1_BC.md (B10)。合并 $m=(x/p)cq$，其权为固定次约数界乘对数幂，$H$ 为 (B4) 的模数，$X_0=N$。$H\le\sqrt N L^{2B_1}$，$x\gg N^{1-\sigma}L^{-B_0-B_1}$；$p\mid N$ 不允许，已在 (B4) 证明中核算。故差项由 (B4)，中心项由 (B11) 给任意次对数节省。具体地，(B11) 所写 $U\ge N^{.2}$ 可改为 $U\ge N^{(1-\sigma)/2}$，原证明把 Rankin 指数的常数调小即可。(B4) 的标记端点改取 $\eta,1-\eta$ 见该稿第 6 节；其 $MP\asymp qk$ 至少为 $N/O(L^{B_0})$。这里只要求 $Q\ge1$，没有用到该稿应用实例中 $Q\ge N^{.456}$ 的下界。成本 $L^{O(B_0+B_1)}$ 由预选精度吸收。

## 4　多项式大小的 q

先设 $Q\ge N^{.05}$。对 $N^{.2}<d\le\sqrt N/Y_\eta$ 可不分 $J$ 直接估计全和，因第 3 节已解决 $J=1$，两者相减亦可。$x$ 和 $cq$ 的尺度记为 $M,P$，均 $\gg N^{\delta_0}$，其中 $\delta_0$ 是只依赖 $\sigma$ 的某个正数。$H/\sqrt{MP}\ll Y_\eta^{-1}L^{O(B_0+B_1)}$。故对 (A5) 用 F1_signed_k.md (K9)，其中原稿角色 $d,s,k$ 分别为本稿 $x,cq,H$，并在分离之后只取同余和。为明确这一用法，(K9) 的证明是对其 (K2) 形状的纯同余和先做小导子 GRH 和大导子两次大筛，得到
\[
 \ll MP\, L^{O(1)}
 \left(\frac{\max H}{\sqrt{MP}}+\frac1{\sqrt P}+M^{-1/4}N^{o(1)}\right)
\]
每个二进块的界，$x$ 权允许上述虚幂、区间及 $(x,cN)=1$，$cq$ 权任意。这里使用的是同余和证明本身，未要求将带 $q$ 的截断改成按 $H$ 独立的截断。因此得任意次对数节省。

还剩 $\sqrt N/Y_\eta<d\le\sqrt N$。为证 (A2) 可直接对**全** $k$ 使用 (K1)，只要 $d$ 含 $[Y_{w+2\eta},N^{.002}]$ 中的任意因子 $r$。若只想要 $J(k)=0$ 的项，按第 3 节扣去有标记 $k$ 的部分，其中可对 $H$ 作任意选取。因 $r\mid H$，且 $H,M,P$ 全在 $\sqrt N\exp(O(L^{w+\eta}))$ 内，故 (K1) 适用窗口指数 $w+\eta$ 和因子下限指数 $w+2\eta$。仍使用其 (K2) 纯同余和版本，已分离 $x$ 的区间后加虚幂不影响证明。这样得到任意对数节省。

为证 (A1)，取 F1_moments.md 的带数 $W(d)$，参数使 $\gamma>1/2-\eta$。当 $W(d)\ge K_0$，$K_0$ 取足够大的固定常数，对 $J(k)=0$ 的部分用 F1_mirror.md (M3)。具体地，$W(d)=W(D')$，抽取 $D'=a b$，$a$ 为各选中带里一个素数的积。于是
\[
 x(cq)+a h=N,\qquad h=t^2 b j',\quad n=Hj'.
\]
(M3) 的两列为 $m=x,\ \ell=cq$，第二列支撑在与 $N$ 互素的数。$g_{\rm ext}(h)$ 由 $t^2 b\mid h$ 合并，包含 $\mu(b)$、$(b,tN)=1$ 及选带权，受约数函数控制。$D'=ab$ 的区间由 Perron 分离，$n$ 的区间已分离进 $x,cq$。带内有 $p^2\mid n$ 的例外用固定次矩删去和加回。第一列是 $\mu(x)1_{J(x)=0}1_{(x,cN)=1}$ 乘虚幂，满足 (M1)、(M2)，见 F1_signed.md 第 6.1 节。此处将该节光滑因子截断的 $.01$ 改为 $\delta_0/10$；(M2) 尾界仍有 $\exp(-c_{\delta_0}L^\eta)$。因此这部分亦有任意次对数节省。

## 5　小 q 的补充处理

现在 $Q<N^{.05}$，仅需证明 (A1)。在 (A5) 中关注 $J(x)=0$。要证任意次对数节省的 $d$ 有两组
\[
 N^{.2}<d\le\sqrt N/Y_\eta,\qquad
 \sqrt N/Y_\eta<d\le\sqrt N,\quad W(d)\ge K_0.
\]
不能直接对很短的 $q$ 列套 (M3) 或 (K9)。改将 $x$ 权再次分解。展开
\[
 \mu(x)1_{J(x)=0}=\sum_{a_0 b=x,\ p\mid a_0\Rightarrow p\in\mathcal I}\mu(b),
 \qquad a_0\le N^{.01}\ \text{保留}.
\]
删去的大 $a_0$ 使 $N-n$ 有一个大于 $N^{.01}$ 的这种光滑约数，用 F1_BC.md (B11) 的 Rankin 证明和固定次约数矩给任意次对数节省。此处 $b\gg N^{.94} L^{-O(B_0+B_1)}$，令 $V=N^{.05}$，有
\[
 \mu(b)=-(\mu_{\le V}*\mu_{\le V}*1)(b)
         +(\mu_{>V}*\mu_{>V}*1)(b).
 \tag{A6}
\]
由 $\mu*1=1_{n=1}$ 直接展开，所省去的 $2\mu_{\le V}(b)$ 为零。写 $b=u v z$，保留 $(a_0 u v z,cN)=1$。

**短因子项。** 当 $u,v\le V$ 时令 $R=c q a_0 u v$。$z$ 的区间由 $q$、$R$ 及 $qk=Rz$ 的原截点确定。此处不需 Perron。$(H,N)=1$，若 $(H,R)>1$ 无解，否则按 $z$ 与 $cN$ 的互素条件展开。$H$ 与 $cN$ 互素，因为 $c\mid R$。因此
\[
 \#\{z\text{ 在该区间}:(z,cN)=1,\ Rz\equiv N\bmod H\}
 =\frac{\varphi(cN)}{cN}\frac{\text{区间长度}}H+O(\tau(cN)).
\]
区间长度用实长度，端点取整并入误差。总误差 $\ll N^{.50+.05+.01+.10+o(1)}$。主项对 $D'$ 留下形如
\[
 \sum_{\substack{D'\text{ 在一段二进子区间}\\(D',RtN)=1}}
       \frac{\mu(D')}{D'}\,\mathcal W(D')
\]
的和，其中 $\mathcal W=1$ 或 $1_{W(D')\ge K_0}$。前者用 GRH，后者把补集展开成 F1_frontier.md (R3) 的光滑卷积（每个组合单独估计），直接用 (B11) 同一证明，$D'\gg N^{.19}$，得任意对数节省。其余主项权求和 $\ll NL^{O(1)}$，因区间长度 $\ll N/R$，$q,a_0,u,v$ 分别调和求和即可。

**长因子项。** 对 $u,v>V$，改以 $m=u,\ s=cq a_0 v z$，两列均 $\gg N^{.05}$。以 (A5) 的原 $x$ 区间作 Perron 分离后，$m$ 列为 $\mu(u)1_{(u,cN)=1}$ 乘虚幂，$s$ 列合并全部 $q,a_0,v,z$，与 $N$ 互素，权为 $L^{O(1)}\tau(s)^{O(1)}$，不需逐个 $a_0,v$ 支付代价。原 $x$ 尺度和 $ms=qk$ 的范围可以直接作为乘积条件分离，不必再按 $x$ 各自截断。只保留 $ms$ 二进尺度在 $[N/O(L^{B_0}),O(N)]$ 的可能块。若 (M3) 要求 $MT\le N$，取下端为 $M,T$ 且只保留 $MT<N$ 的块即可。各元素上界不超过 $N$。

对第一组 $d$ 套 (K9) 的同余和证明，$s$ 列平方和仅多固定对数幂。第二组取 $D'=a b'$ 与第 4 节末完全相同，$m$ 列经 GRH 满足 (M1)，$s$ 列可先除以一个固定对数幂使其有界。为说明截尾合法，在乘积条件 Perron 之前按 $\tau(s)>L^{B_2}$ 删项，这些项必有 $\tau(N-n)>L^{B_2}$，权和重数均为固定次约数界。取 $B_2$ 足够大，尾部由固定次矩给任意次对数节省。再作 Perron 不会改变支撑或绝对值的约数界。上述短、长两项都不要求 $\mu(q)$ 与其他变量分离后仍有任何抵消。

## 6　对未标记部分用正上界

至此回到**展开平方筛之前**的实际余项
\[
 \sqrt N/Y_\eta<d\le\sqrt N,\quad (d,N)=1,\quad J(k)=0
\]
以及 (A1) 的 $W(d)<K_0$，或 (A2) 中 $d$ 没有 $[Y_{w+2\eta},N^{.002}]$ 内的因子。因为 $c,t,z_0$ 全在多对数范围，$J(k)=J(x)$、$W(d)=W(D')$ 在保留的展开项中都是等价的。对于 (A2)，先直接用原 $d$ 的条件选择 $H$。不将任何有符号和的误差当作其绝对值内部的界。

对原权取模，丢去平方自由与 $n$ 的端点，付出 $(\log(\sqrt n/d))_+\le L^\eta$。固定 $d$，放宽到 $q\sim Q,\ 1\le k\le N/Q,\ qk\equiv N\bmod d$，筛掉 $k$ 的 $\mathcal I$ 素因子。$p\mid d$ 的筛素数可先丢去，所损素数倒数和为 $O(L/Y_\eta)$。如 F1_BC.md 第 5 节用 $O(\log L)$ 阶的偶阶 Bonferroni，主项
\[
 \ll (N/d)L^{-1+2\eta}.
\]
若 $Q\ge N^{.05}$，每个交集的误差由 (B12) 为 $O(N^{o(1)}(\sqrt d+(Q+N/Q)/d))$，对全部 $d$ 与筛因子求和仍有固定幂省。若 $Q<N^{.05}$，保留原 $(q,N)=1$，对每个 $q$ 与每个筛因子 $t_0$ 若 $(qt_0,d)>1$ 就无解，否则对 $k/t_0$ 逐个一维同余计数，误差 $O(1)$，主项同样以上式为界。总误差 $\ll Q\sqrt N N^{o(1)}$。

最后对 $d$ 的各二进段，一维筛给
\[
 \sum_{\text{一段保留的 } d}\frac1d
 \ll\begin{cases}
 L^{-1/2+\eta+o(1)} &\text{在 (A1) 中},\\
 L^{-1+w+3\eta+o(1)} &\text{在 (A2) 中}.
 \end{cases}
\]
第一行照 F1_frontier.md (R4) 只筛 $d$ 的禁用带；第二行对 $[Y_{w+2\eta},Y_{1-\eta}]$ 内的素数作筛。总共 $O(L^\eta)$ 段，再计 $\log(\sqrt n/d)$ 权的 $L^\eta$，总损失小于 $L^\epsilon$ 的预算。这证明 (A1)–(A3)。

## 7　断点

(A3) 将原题平衡窗口中带 $\log q$ 的目标误差化为只含 $\widetilde E$ 的问题。$E(p_1p_2)>0$，四素数情形由 (E14) 非正，且仍然乘以整个 $\mu(N-n)$。当 $n$ 为两个接近等大的素数之积，$E(n)$ 可达到常数倍的 $\log N$。现有估计并未证明相应 $\widetilde E$ 的绝对值和有 $o(N)$ 的带权界。更无法由这种替换直接得到所有尺度、所有 $A$ 的估计。

## 8　再筛自由余因子 j，向临界指数推进

这里 $j=n/d$，不是其他稿件的 Vaughan 三重积中的 $j$。之前 (A2) 特意不使用有限矩。若允许 F1_mirror.md (M3)，则还可以改进 (A1)、(A2) 为
\[
 \boxed{\begin{aligned}
 \mathcal T_Q(\Lambda+2\widetilde E)&\ll_{\sigma,\epsilon} N L^{-2+\epsilon}
            &&(1\le Q\le N^\sigma),\\
 \mathcal T_Q(\Lambda+2\widetilde E)&\ll_{w,C,\epsilon} N L^{-5/2+w+\epsilon}
            &&(\sqrt N Y_w^{-C}\le Q\le\sqrt N Y_w^C).
 \end{aligned}}
 \tag{A6a}
\]
在总模数上第一行只给 $O(NL^{-1+\epsilon})$，加上 $\log q$ 后还差一个趋零的因子。第二行使 (A3) 的加权替换延至 $w<3/4$。以下证明不以 $j$ 带 Möbius 权为前提。

### 8.1　剔除 j 含多个标记带的情形

沿用第 6 节之前的去除步骤，现在还剩 $d$ 与 $k$ 都未被去除。在 $j$ 上使用与第 4 节相同的 $W$ 带，取 $K_0$ 同时足够大。若 $W(j)\ge K_0$，回到 (A5) 的展开，$j=t^2j'/z_0$，$W(j)=W(j')$。写 $j'=a j''$，其中 $a$ 是按 F1_moments.md 第 2 节从各带抽取的素数之积。选带权 $\rho_{\mathcal T}(j'')$ 没有 Möbius 符号。带内素数平方整除 $j'$ 的例外，先由 $p^2\mid n$ 去除，展开后再加回，固定次矩的代价仍可忽略。

当 $Q\ge N^{.05}$，与第 4 节末完全相同地用 (M3)，只是 $h=t^2 D' j''$，$g_{\rm ext}$ 合并 $\mu(D')$、$D'$ 的区间与筛选限制、$j''$ 的选带权。$d$ 此时允许任意选取，包括第 4 节 (A2) 所余的不含指定因子的 $d$，因为它不再出现在 $a$ 中。$k$ 的 $J=0$ 限制仍在第一列，第二列为 $cq$。$n$ 区间只需 $qk$ 的截点，所需的 $d\le z$ 已进入 $g_{\rm ext}$。故得任意次对数节省。

当 $Q<N^{.05}$，只需处理 (A1) 的剩余部分，故 $d$ 满足 $W(d)<K_0$。第 5 节 (A6) 的长因子项仍取 $m=u,\ s=cq a_0 v z$，再按上段的 $j'$ 标记作用于另一边，同一 (M3) 成立。这里 $z$ 是 (A6) 的自由余因子，与 (A4) 的积分变量分开理解。对 (A6) 短因子项，不能直接把 $j'$ 的筛选放入 $z$ 区间计数，补充如下。

按 (R3) 一样的子集展开，$1_{W(j')\ge K_0}$ 是常数 1 减去 $(1+\log L)^{O(K_0)}$ 项，每项要求 $j'$ 不被某些完整带的素数整除。对每项展开
\[
 1_{(j',\Pi)=1}=\sum_{b_0\mid j',\ b_0\mid\Pi}\mu(b_0).
\]
将 $b_0$ 截至 $N^{.01}$，更大者必有 $n$ 包含这样大的光滑因子，由第 5 节同一 Rankin 和固定次约数矩可删去。固定 $b_0$，原来 $H\mid N-Rz$ 变成 $H b_0\mid N-Rz$。这里 $(H b_0,N)=1$。仅当 $(H b_0,R)=1$ 才有解，且因 $c\mid R$，仍可按 $(z,cN)=1$ 展开。主项多出 $1/b_0$ 及 $(b_0,R)=1$，$D'$ 的权仍仅是 $\mu(D')1_{W(D')<K_0}$ 乘原互素与区间限制，故第 5 节的单和证明仍给任意对数节省。$b_0$ 求和代价至多调和和，计数误差增加 $N^{.01}$ 后仍有充足幂省。此处也不要求 $(b_0,H)=1$。

### 8.2　三重缺标记时的正上界

返回原变量 $d j+q k=N$，无平方筛展开。现有 $J(k)=0$、$W(j)<K_0$ 和第 6 节对 $d$ 的限制。固定 $d$ 的值，再固定允许 $j$ 占据的至多 $K_0-1$ 个带，从 $k,j$ 两边禁用的素数中都删去整除 $dN$ 的素数，这只损 $O(L/Y_\eta+L/\exp(L^\kappa))$ 的倒数和。先放宽基础集为
\[
 q\sim Q,\quad 1\le k\le N/Q,\quad qk\equiv N\bmod d,\qquad
 j=(N-qk)/d\in\mathbb Z .
\]
放大后可有非正 $j$，依然只讨论整除事件。对 $t_1\mid k,\ t_2\mid j$ 两个筛因子，若 $(t_1,t_2)>1$ 则无解。否则写 $k=t_1x$，恰有
\[
 q x\equiv N\overline{t_1}\pmod{d t_2}.
\]
当 $Q\ge N^{.05}$，如 F1_mirror.md (M5)–(M6)，每个 $p\mid t_1$ 的局部事件概率为 $1/p$，每个 $p\mid t_2$ 为 $(p-1)/p^2$，二事件互斥，双区间计数误差累加仍有固定幂省。先把同一素数的坏事件合并，再用 $O(\log L)$ 阶偶截断 Bonferroni。

当 $Q<N^{.05}$，逐 $q$ 处理。原有 $(q,d)=1$，从 $j$ 的禁用素数中再删去 $p\mid q$，倒数和损失仍可忽略。每个交集对 $x$ 一维计数的主项为 $N/(Qd t_1 t_2)$，误差 $O(1)$，因为 $(q,dt_2)=1$。这时两个事件概率各为 $1/p$，同素数仍互斥。误差总计 $\ll Q\sqrt N N^{o(1)}$。

两者均比第 6 节额外节省 $L^{-\gamma+o(1)}$，例外带选择数仅 $L^{o(1)}$。在第二行应用时取 $\eta$ 更小，例如 $20\eta<\min(\epsilon,1-w,1-\sigma)$，便得到 (A6a)。因此即使不允许使用任何对偶符号结构，也得到全部尺度上接近一次对数的**替换精度**，并没有得到 $\mathcal T_Q(\widetilde E)$ 本身的同样上界。

## 9　全模数区间的带符号替换

设 $0<\sigma<1$ 固定，$\mathcal J$ 是 $[1,N^\sigma]$ 内的任意整数区间，$\lambda$ 为任意满足 $|\lambda|\le1$ 的乘性函数，允许依赖 $N$。记
\[
 R_q(y)=\sum_{\substack{1\le n\le y\\q\mid N-n}}
    (\Lambda(n)+2\widetilde E(n))\mu(N-n).
\]
对任意固定 $\epsilon>0$，在第 8 节的假设下有
\[
 \boxed{\begin{aligned}
 \max_{0\le y<N}\left|\sum_{\substack{q\in\mathcal J\\(q,N)=1}}
    \lambda(q)R_q(y)\right|&\ll_{\sigma,\epsilon} NL^{-3/2+\epsilon},\\
 \max_{0\le y<N}\left|\sum_{\substack{q\in\mathcal J\\(q,N)=1}}
    \lambda(q)\log q\,R_q(y)\right|&\ll_{\sigma,\epsilon} NL^{-1/2+\epsilon}.
 \end{aligned}}                                                     \tag{A7}
\]
第二行由第一行对区间分部求和即得。这里的 $y$ 对整段共用，模数和只在求和之后取绝对值。特别地可取 $\lambda=\mu$，得到带符号端点在全区间的 $o(N)$ 替换误差。尚未估出换入的 $-2\widetilde E$ 本身。此结论不能用于任意独立的模数相位或逐模移动截断。

### 9.1　再取 q 的标记

如第 1 节，用 $2A(n)1_{(n,N)=1}$ 代替 $\Lambda+2\widetilde E$，全部模数的差至多 $N^{1/2+o(1)}$。取 $20\eta<\min(\epsilon,1-\sigma)$，$W$ 的参数使 $\gamma>1/2-\eta$。由第 2–5 节与第 8.1 节，在任意预定对数精度下，按足够大的固定 $K_0$ 删去已估出的部分。这里只用获得任意次对数节省的步骤，不使用第 8.2 节的最终计数。此前的步骤允许独立模数权，因而适用于这里的子区间与权 $\lambda$，并可预留 $O(L)$ 个模数段的代价。真正剩下的条件为
\[
 d j+q k=N,\qquad \sqrt N/Y_\eta<d\le\sqrt N,\qquad
 W(d),W(j)<K_0,\qquad J(k)=0 .
\]
其中 $J(k)=0$ 指 $k$ 不含 $[Y_\eta,Y_{1-\eta}]$ 的素因子，不再用 $W(k)$ 另筛一次。保持 $(n,N)=1$、$\mu^2(n)$、$\mu(d)$ 和 (A4) 的积分权。对固定积分参数 $z$，$d\le z$ 且 $z^2\le n\le y$。

取另一个足够大的固定阈值 $K_1$，先证 $W(q)\ge K_1$ 的部分有任意次对数节省。可先截去 $n<NL^{-B_3}$，并在 $\mu^2(n)=\sum_{t^2\mid n}\mu(t)$ 中只取 $t\le L^{B_4}$，$B_3,B_4$ 为足够大的固定常数。误差由第 2 节同样的固定次约数矩给出。对平方自由的 $t$，固定 $z_0=(d,t)$。因 $d$ 有 $\mu(d)$ 权，$t^2\mid dj$ 此时等价于 $t^2/z_0\mid j$。

用 F1_moments.md 第 2 节对 $q$ 的前 $K_1$ 个占据带抽取 $a$，写 $q=av$，加选带权 $\rho_{\mathcal T}(v)$，令 $h=vk$。任何带素数 $p$ 使 $p^2\mid N-n$ 的例外先删后加，代价由 $O(N/\exp(L^\kappa))$ 个整数及固定次约数矩控制。在其余部分 $(a,vk)=1$，故
\[
 \lambda(av)\mu(avk)=(-1)^{K_1}\lambda(a)\lambda(v)\mu(vk).
\]
因带素数均与 $N$ 互素，$(q,N)=1$ 等价于 $(v,N)=1$。条件 $av\in\mathcal J$ 与 $ah=N-n$ 的区间都可由半整数端点 Perron 分离。端点 $y$ 共用在此处至关重要。落在 $a$ 上的系数是各个素数系数的乘积，模长至多一的单个系数可写成两个单位相位的平均。其余 $v,k$ 的权，包括 $J(k)=0$、$\rho_{\mathcal T}(v)$、$\lambda(v)$ 和 $\mu(vk)$，在 $vk=h$ 上合并为 $O(\tau(h))$ 的权。

于是对 $dj+ah=N$ 可用 F1_mirror.md 的 (M3)，其两列为
\[
 \alpha_d=\mu(d)1_{(d,N)=1,\,(d,t)=z_0,\,W(d)<K_0},\qquad
 \beta_j=1_{(j,N)=1,\,t^2/z_0\mid j,\,W(j)<K_0}.
\]
另保留上述 $d$ 区间、$d\le z$ 和二进尺度。两列尺度均为 $N^{1/2+o(1)}$，只需保留乘积尺度在 $[NL^{-B_3}/4,N]$ 的块。第一列满足 (M1)、(M2)，由该稿第 1.1 节，额外的 $(d,t)=z_0$ 只是小模条件。第二列是允许的任意有界权。先按所需精度选 $B_3,B_4,K_0$，再选 (M3) 的精度与 $K_1$。所有带组合数在阈值固定后均为 $L^{o(1)}$，固定对数幂损失均可吸收。这就去掉了 $W(q)\ge K_1$ 的部分。

### 9.2　无标记部分的四变量计数

回到真实余项，取模并放宽为第 8.2 节的正计数。固定 $d$ 的值，另固定 $j,q$ 各自允许占据的少于 $K_0,K_1$ 个例外带。对 $k$ 禁用 $\mathcal I$ 的素数，对 $j,q$ 分别禁用各自其余 $W$ 带的素数，三组均删去整除 $dN$ 的素数，倒数和损失为 $o(1)$。

先取 $Q\ge N^{.05}$，$q\sim Q$，已经先把基础集放大到第 8.2 节所用的整个矩形及同余，允许 $j\le0$。若 $t_1\mid k,\ t_2\mid j,\ t_3\mid q$ 为对应的筛因子，则 $(t_1t_3,t_2)>1$ 时无解；否则令 $k=t_1x,\ q=t_3v$，恰须
\[
 vx\equiv N\overline{t_1t_3}\pmod{dt_2}.
\]
允许 $t_1,t_3$ 有公因子。相对 $N\varphi(d)/d^2$，同一素数的 $k,q$ 两个整除事件各有概率 $1/p$，交集概率 $1/p^2$，$j$ 的事件有概率 $(p-1)/p^2$ 且与前两个互斥。各素数上只计入当处禁用的事件。同素数先作并集，再对不同素数作足够大常数倍 $\log L$ 的偶阶 Bonferroni 截断。按 (B12) 解双区间同余，所有筛因子、组合数均为 $N^{o(1)}$，每个 $Q$ 的误差对 $d$ 求和后至多
\[
 N^{o(1)}(N^{3/4}+Q+N/Q).
\]
主项在每个 $d,Q$ 上至多
\[
 \ll (N/d)L^{-1+2\eta-2\gamma+o(1)} .
\]
这里两个 $W$ 筛各贡献 $-\gamma$，$J$ 筛贡献 $-1+2\eta$；同时禁用时的二阶修正之和有界。例外带的选择只需 $L^{o(1)}$。

若 $Q<N^{.05}$，保留原有 $(q,d)=1$，每个 $q$ 逐一按第 8.2 节筛 $k,j$，可用 $k\le N/q$。从 $j$ 的禁用素数中另删 $p\mid q$。主项至多 $(N/(qd))L^{-1+2\eta-\gamma+o(1)}$，全部小 $q$ 和 $d$ 的计数误差 $\ll N^{.55+o(1)}$。只对 $W(q)<K_1$ 的 $q$ 求和。固定例外带后，调和和由限制素因子的 Euler 乘积给出
\[
 \sum_{\substack{q\le N\\W(q)<K_1}}\frac1q
 \ll L^{1-\gamma+o(1)} .
\]
确因全体 $p\le N$ 的乘积 $\prod(1-1/p)^{-1}\ll L$，删去禁用带后多出 $L^{-\gamma+o(1)}$，例外带选择数仍为 $L^{o(1)}$。

合并两段，大 $Q$ 共 $O(L)$ 个二进段。固定 $d$ 的主项总计至多 $(N/d)L^{2\eta-2\gamma+o(1)}$。第 6 节的 $d$ 调和筛上界在整个窄区间为 $L^{\eta-\gamma+o(1)}$，因为共有 $O(L^\eta)$ 个二进段，每段筛去除固定个例外带外的全部 $W$ 带。最后乘上 (A4) 的 $L^\eta$，得到
\[
 \ll N L^{4\eta-3\gamma+o(1)}\ll_\epsilon NL^{-3/2+\epsilon}.
\]
这证明了 (A7)。

### 9.3　无标记模数上的逐模推论

在第 9.2 节中可对每个 $q$ 独立取绝对值和移动截断。具体地，对任意固定正整数 $K_2$ 有
\[
 \boxed{\displaystyle
 \sum_{\substack{q\le N^\sigma,\ (q,N)=1\\ W(q)<K_2}}
 (\log q)\max_{0\le y<N}|R_q(y)|
 \ll_{\sigma,\epsilon,K_2} N L^{-1/2+\epsilon}.}                    \tag{A8}
\]
只需从一开始选取这组模数。第 2–5 节和第 8.1 节允许这种子集及各自的对偶符号。跳过第 9.1 节抽取 $q$ 的标记这一步，直接按第 9.2 节用正上界，$K_1$ 换成 $K_2$，再付出 $\log q\le L$ 即可。特别地，对任意固定 $r$，选 $K_2>r$ 就覆盖至多有 $r$ 个不同素因子的所有模数，包含素数幂。对其余模数，(A7) 的共同截断与符号条件仍须保留。

## 10　直接加强偶数因子相关式 (E9)

沿用 [F1_even.md](./F1_even.md) 的记号，$P(n)=\mu^2(n)\Lambda(n)$，$G(N)=\sum_{n+m=N}\Lambda(n)\Lambda(m)$，并记
\[
 \langle F_1,F_2\rangle_N
 =\sum_{\substack{n+m=N\\n,m\ge1,\ (n,N)=1}}F_1(n)F_2(m).
\]
先写明两条精确关系
\[
 2A(n)=P(n)+2E(n),\qquad
 -\mu(m)A(m)=P(m)/2-E(m).
\]
第一式用 $2x_+=x+|x|$ 及 $\sum_{d\mid n}\mu(d)\log(\sqrt n/d)=\Lambda(n)$，$n=1$ 时两侧也为零。第二式因 $P$ 只支撑在素数上，$E$ 只支撑在 $\mu=1$ 的合数上而成立。后一个支撑性质也可直接在 $E$ 中以 $d\leftrightarrow m/d$ 配对得到。

在第 9 节的假设下，对任意固定 $\epsilon>0$ 有
\[
 \boxed{\displaystyle
 G(N)=4\langle E,E\rangle_N
       +O_\epsilon(N L^{-1/2+\epsilon}).}                            \tag{A9}
\]
本节经 (A7) 使用 [F1_mirror.md](./F1_mirror.md) 的 (M3) 和有限矩转移，仍有待非作者复核。这里不需要另加普通 EH 假设。

**补充截点。** 在 (A7) 取 $\sigma=1/2,\ \mathcal J=[1,\sqrt N]$，可再加 $q\le k$，其中 $m=N-n=qk$。确实，对每个固定 $q$，这相当于把 $y$ 换成 $\min(y,N-q^2)$。第 9.1 节抽取 $q$ 的带素因子以前的估计都允许独立端点，第 9.2 节只用正上界。唯一须再核对的是标记抽取后的 $q=av,\ h=vk$。新增条件为 $av\le k$，等价于 $av<k+1/2$。在 $avk=N-n<N$ 上用另一重半整数端点 Perron，实部 $1/L$、高度 $N^8$，误差 $O(N^{-7})$。积分中 $a^{-s}$ 仍是各标记素数幂权的乘积，$(k+1/2)^s v^{-s}$ 只进 $h$ 上的合并权。额外的 $O(L)$ 损失由标记部分的任意对数精度吸收。对 $\log q$ 的分部求和也仍适用。这一核对只给所述特殊截点，不要求对任意逐模截点成立。

取 $\lambda(q)=\mu(q)$。用上述有 $q\le k$ 的带权估计处理 $\log q$，再用无权估计对共用截点 $y$ 分部求和，处理 $\tfrac12\log(N-n)$，其上确界与总变差均为 $O(L)$。因此
\[
 \left|\sum_{\substack{n+m=N\\ n,m\ge1}}
 \big(\Lambda(n)+2\widetilde E(n)\big)\mu(m)
 \sum_{\substack{q\mid m,\ q\le\sqrt m\\(q,N)=1}}
       \mu(q)\log\frac{q}{\sqrt m}\right|
 \ll_\epsilon NL^{-1/2+\epsilon}
\]
现在将底层 $\Lambda(n)+2\widetilde E(n)$ 换成 $2A(n)1_{(n,N)=1}$。差值只在高次素数幂及整除 $N$ 的素数上出现，乘 $O(L\tau(m))$ 的约数和后总代价 $N^{1/2+o(1)}$。在 $(n,N)=1$ 下有 $(m,N)=1$，内和可去掉 $(q,N)=1$。由 $A$ 的定义，
\[
 \mu(m)\sum_{\substack{q\mid m\\q\le\sqrt m}}
       \mu(q)\log(q/\sqrt m)=-\mu(m)A(m)=P(m)/2-E(m).
\]
这里 $m$ 非平方自由时两侧皆为零，$q=\sqrt m$ 的端点权也为零。故
\[
 \left|\left\langle P+2E,\ \tfrac12P-E\right\rangle_N\right|
 \ll_\epsilon NL^{-1/2+\epsilon}.
\]
因 $(n,N)=(m,N)$，交换 $n,m$ 恰使两交叉项抵消。左侧就是
$\left|\tfrac12\langle P,P\rangle_N-2\langle E,E\rangle_N\right|$。最后 $\langle P,P\rangle_N=G(N)+O(N^{1/2+o(1)})$，得到 (A9)。

该等式仍把困难留在 $\langle E,E\rangle_N$ 的正下界上。由于 $E$ 的符号可变，不能据此给出 $G(N)$ 的正主项或有效起点。

## 11　符号为 μ 时先在 q 上用短素因子色散

(A7) 与 (A9) 可在特定符号下进一步加强。沿用 (A7) 的范围，令 $\lambda(q)=\mu(q)$，允许附加 $q\le k$，此时记 $R_q^{\,*}(y)$ 为 $R_q(y)$ 内多加这个条件，也允许不加。则
\[
 \boxed{\begin{aligned}
 \max_{0\le y<N}\left|\sum_{\substack{q\in\mathcal J\\(q,N)=1}}
    \mu(q)R_q^{\,*}(y)\right|&\ll_{\sigma,\epsilon} NL^{-2+\epsilon},\\
 \max_{0\le y<N}\left|\sum_{\substack{q\in\mathcal J\\(q,N)=1}}
    \mu(q)\log q\,R_q^{\,*}(y)\right|&\ll_{\sigma,\epsilon} NL^{-1+\epsilon}.
 \end{aligned}}                                                     \tag{A10}
\]
所以重作第 10 节的分部求和与精确配对即得
\[
 \boxed{\displaystyle
 G(N)=4\langle E,E\rangle_N+O_\epsilon(NL^{-1+\epsilon}).}           \tag{A11}
\]
(A10) 仍有 (M3) 的依赖。与 (A7) 相比，特殊符号使得 $q$ 上的短素因子可以在自由余因子 $j=n/d$ 尚未受限时提前取出。以下不对一般的乘性函数主张这个精度。

### 11.1　先去有短素因子的 q

只需证第一行，第二行用区间分部求和。取固定 $20\eta<\min(\epsilon,1-\sigma)$。如第 9 节，将底层权换为 $2A(n)1_{(n,N)=1}$。先执行第 2 节和第 3 节，暂不筛 $W(d)$、$W(j)$。$q\le k$ 若出现，对每个 $q$ 是原允许的独立截点。忽略已有任意次对数节省的部分，只需处理 $d>N^{.2}$、$J(k)=0$。下面仍用第 2 节的展开，保留 $t,c\le L^{B_1}$，并保留 $qk\ge N/L^{B_0}$。如 (A5)，有 $k=cx$、$c\mid q$、$H=t^2D'$、$H\mid N-cqx$，对固定 $t,z_0$，$D'$ 与 $H$ 一一对应。此时 $q$ 列中的两个 Möbius 因子相乘正好成为 $\mu^2(q)$，$x$ 列为
\[
 \mu(x)1_{J(x)=0}1_{(x,cN)=1}.
\]
允许的各区间和 (A4) 的截点仍保留。要去掉的是 $J(q)=1$，这里 $J$ 用的是第 3 节从 $Y_\eta$ 到 $Y_{1-\eta}$ 的整段素数，和 $W$ 的分带筛不同。

先将同余指示减去 $1_{(cqx,H)=1}/\varphi(H)$。对所减的中心项，在分解 $q$ 之前固定 $H,q$，$x$ 的范围为单个区间，且尺度至少 $N^{(1-\sigma)/2}$。把额外的 $(x,H)=1$ 并入互素条件，即可用 (B11) 证明中的无标记版本。对 $H$ 的 $1/\varphi(H)$ 求和只损对数幂，故中心项有任意次对数节省。

对差项，令 $q=pv$，$p$ 取 $\mathcal I$ 中整除 $q$ 的最小素数，记 $p_{\mathcal I}(v)$ 为 $v$ 的最小标记素因子，无则取 $2N$。因有 $\mu^2(q)$，可以精确地改写为
\[
 \mu^2(q)1_{J(q)=1}
   =\sum_{\substack{pv=q,\ p\in\mathcal I\\p<p_{\mathcal I}(v)}}\mu^2(v).
\]
最小素因子若重复则两边均为零。且 $p>c$，所以 $c\mid q$ 等价于 $c\mid v$。原 $(q,N)=1$ 要求 $(v,N)=1$ 及 $p\nmid N$。选最小素因子的比较、$pv\in\mathcal J$、$c p v x=N-n$ 的区间以及可选的 $pv\le cx$，均按第 3 节与第 10 节的半整数 Perron 分离。所有条件先按原有可能区间分二进段。这里 $y$ 共用，故没有把任意依赖 $pv$ 的端点放入 $p$ 列。合并
\[
 m=c v x,\qquad pm=qk .
\]
合并权在固定积分频率下至多为固定次约数界乘固定对数幂。$p$ 的权只有虚幂及可由分部求和处理的缓变实幂。$(x,cN)=1$、$(v,N)=1$、$J(x)=0$ 及 $\mu^2(v)$ 全在 $m$ 列，去掉的 $p\mid N$ 用 (B4) 证明中对这类素数的估计处理。此时 (B4) 的模数为 $H\le\sqrt N L^{2B_1}$，位移为 $N$，$pm$ 的尺度在 $[N/O(L^{B_0}),O(N)]$。在该引理中按 F1_BC.md 第 6 节调整标记范围即可。于是 $J(q)=1$ 这一部分得到任意次对数节省，包括各二进段与第 2 节展开的损失。此处没有把 $\mu^2(q)$ 当成可忽略的光滑权，也没有假设 $q$ 与 $k$ 的标记必然不同。

### 11.2　其余步骤与精度

回到原和中 $J(q)=J(k)=0$ 的部分。现在 $J(q)=0$ 只是对模数取子集。第 4 节处理 $d\le\sqrt N/Y_\eta$ 或含标记因子的步骤若先用全体 $k$，再扣去 $J(k)=1$，两次都可保留这个子集。第 5 节和第 8.1 节亦允许这个子集。照 (A6a) 第一行的证明，只剩
\[
 \sqrt N/Y_\eta<d\le\sqrt N,\qquad
 W(d),W(j)<K_0,\qquad J(q)=J(k)=0 .
\]
其中 $\gamma>1/2-\eta$，$K_0$ 足够大且固定。

在第 9.2 节的正计数中，$q$ 的禁用素数改为整段 $\mathcal I$，不必再为 $q$ 选择例外带。对 $Q\ge N^{.05}$，同一素数上的互斥与联合概率保持不变，$O(\log L)$ 阶的筛因子和组合数也仍为 $N^{o(1)}$。每个 $d,Q$ 的主项上界改为
\[
 \ll (N/d)L^{-2+4\eta-\gamma+o(1)}.
\]
小 $Q$ 仍按每个 $q$ 先筛 $k,j$，再用
$\sum_{q\le N,\ J(q)=0}1/q\ll L^{2\eta+o(1)}$，由 Euler 乘积立即得到。两段合计，固定 $d$ 的主项至多 $(N/d)L^{-1+4\eta-\gamma+o(1)}$。误差仍有固定幂省。最后 $d$ 的调和筛及 (A4) 的积分共乘 $L^{2\eta-\gamma+o(1)}$，即得
\[
 \ll N L^{-1+6\eta-2\gamma+o(1)}
 \ll_\epsilon N L^{-2+\epsilon}.
\]
这就证明了 (A10)，以及由相同符号的配对所得的 (A11)。这一段只将 $J(q)=0$ 用在允许任意模数子集的步骤。若要在此后将 $q$ 当作自由变量对 $d,j$ 直接使用 (B4)，必须另行处理 $J(q)=0$ 对 $q$ 的限制；上面的论证没有做这一步。
