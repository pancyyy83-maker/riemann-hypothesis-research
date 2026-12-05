# 九重 theta 周期：消除共同零点与指数反演代价

本轮继续采用准黎曼猜想论文中的三次 Gauss 和及 theta 系数作为输入，集中处理上一轮构造内部的两个实际问题：三重周期的完成因子可能遮住分母的零点；实高度 Mellin 核的倒数在高虚部处具有指数大小。

以下证明九重周期的完成因子在整个临界带无零点，并构造在单位虚部窗口中具有双边多项式界的正则化 Mellin 核。这些结论没有给出新的零点排除范围，也没有证明 RH；其用途是使周期表示保留全部零点且能够稳定反演。首创性未作确认。

## 1. 九次幂使完成因子的零点退出临界带

工作于 F=Q(√−3)，使用好 primary 指标，固定排除坏素数集合 S。记 qA=NA、α(A)=A/|A|。沿用上一轮的归一化 theta 系数

```math
a_A=(Nb)^{1/2}\widetilde\gamma_2(n)\quad(A=nb^3,\ n\text{ 平方自由}),
```

其余指标处 aA=0。n 和 b 允许共享素因子。输入恒等式为

```math
\widetilde\gamma_2(n)^3=\mu(n)\alpha(n).
```

取九次幂，使用 μ(n)³=μ(n)，得到

```math
a_A^9\overline{\alpha(A)}^3\eta(A)
=\mu(n)\eta(n)(Nb)^{9/2}
\overline{\alpha(b)}^9\eta(b)^3.
\tag{1}
```

所以，对固定有限阶 Hecke 字符 η，在 Re s>11/6 有绝对收敛恒等式

```math
\boxed{
D_{9,\eta}(s):=\sum_A
\frac{a_A^9\overline{\alpha(A)}^3\eta(A)}{q_A^s}
=\frac{L_F^S(3s-9/2,\overline\alpha^{\,9}\eta^3)}
{L_F^S(s,\eta)}.}
\tag{2}
```

这里初始收敛界由 b 的求和决定：3 Re s−9/2>1。没有把它误写成 Re s>1。

### 完成因子在整个临界带无零点

设 ψ=ᾱ⁹η³，w=3s−9/2，先取 ψ 的 primitive L 函数。其无穷型的绝对权为 9，完成因子中的 Gamma 函数为 Γ(w+9/2)。若

```math
c_\psi=\frac{\sqrt{|D_F|N\mathfrak f_\psi}}{2\pi},
```

则函数方程可写为

```math
L_F(w,\psi)=\varepsilon_\psi
c_\psi^{1-2w}
\frac{\Gamma(1-w+9/2)}{\Gamma(w+9/2)}
L_F(1-w,\bar\psi).
```

代入 w 得到

```math
\boxed{
L_F(3s-9/2,\psi)=\varepsilon_\psi c_\psi^{10-6s}
\frac{\Gamma(10-3s)}{\Gamma(3s)}
L_F(11/2-3s,\bar\psi).}
\tag{3}
```

当 1/2<Re s<1 时，最后一个 L 函数的实部大于 5/2，Euler 乘积绝对收敛且无零点。两个 Gamma 因子的实部都为正，没有极点和零点。固定删除 Euler 因子在这里也不为零，因为 Re w<−3/2。

因此式 (2) 的分子在整个开临界带无零点。并且，在任意闭子带 1/2+δ≤σ≤1−δ 内，由 Stirling 公式和绝对收敛 Euler 乘积的双边界，

```math
\boxed{
|L_F^S(3s-9/2,\psi)|\asymp_{\delta,\eta,S}
(1+|\Im s|)^{10-6\sigma}.}
\tag{4}
```

这既给出上界，也给出下界。因此 D9,η 在临界带内的极点恰好是 LF(s,η) 的零点，重数相同。这个共同零点问题已经由函数方程解决，完全不需要假定任何两个 L 函数的零点互不相交。

## 2. 九重周期及其三个显式扣除项

将固定 Bessel 尺度吸收到高度变量，令 ν=1/3。取与指标格子对偶的实环面 T，使用归一化 Haar 测度。定义

```math
U(x,v)=v\sum_Aa_AK_\nu(\sqrt{q_A}v)e_A(x),
```

并让第九个因子的 Fourier 系数额外乘 ᾱ(A)³η(A)。在八个独立环面变量 x₁,…,x₈ 上积分，第九个变量取 −Σxj；九个高度取 Rv,v,…,v，除去高度乘积中的 R。字符正交精确强制九个指标相同，故得到

```math
P_{9,R}(v)=v^9\sum_Aa_A^9\overline{\alpha(A)}^3\eta(A)
K_\nu(R\sqrt{q_A}v)K_\nu(\sqrt{q_A}v)^8.
\tag{5}
```

固定 v>0 时 Fourier 级数绝对收敛。这里没有用 Cauchy–Schwarz 拆开九个相位。

令

```math
f_R(t)=K_\nu(Rt)K_\nu(t)^8,\qquad E=t\partial_t.
```

由于 K₁/₃(z) 的小参数展开含 z⁻¹/³、z¹/³，以及这两项乘 z² 的幂级数，fR 在原点的前三个奇异幂为

```math
t^{-3},\quad t^{-7/3},\quad t^{-5/3};
```

其后为 O(t⁻¹)。定义显式微分算子

```math
\mathscr D=(E+3)(E+7/3)(E+5/3),
\qquad g_R=\mathscr D f_R.
\tag{6}
```

三个奇异幂被逐项消去。因此

```math
g_R(t)=O_R(t^{-1})\quad(t\downarrow0),
```

而在无穷远指数衰减。于是正则化 Mellin 核

```math
\mathcal M_R(s)=\int_0^\infty g_R(t)t^{2s}\frac{dt}{t}
\tag{7}
```

在 Re s>1/2 正规收敛并全纯。

在周期一侧，同一个操作为

```math
\mathscr P_{9,R}(v)=
(v\partial_v-6)(v\partial_v-20/3)(v\partial_v-22/3)P_{9,R}(v).
\tag{8}
```

因此在 Re s>11/6，确切有

```math
\boxed{
\int_0^\infty\mathscr P_{9,R}(v)v^{2s-9}\frac{dv}{v}
=\mathcal M_R(s)D_{9,\eta}(s).}
\tag{9}
```

式 (7) 的收敛范围与式 (9) 左侧的初始收敛范围分别标明。正则化核的收敛没有被用于宣称整个周期已经在临界带收敛。

## 3. 正则化核在高虚部矩形内无零点

记

```math
Q(s)=(3-2s)(7/3-2s)(5/3-2s).
```

在 Re s>3/2，分部积分给出

```math
\mathcal M_R(s)=Q(s)\int_0^\infty f_R(t)t^{2s}\frac{dt}{t}.
```

右侧随后作亚纯延拓，三个实极点由 Q(s) 精确消去。

**命题。** 固定 δ>0，在

```math
1/2+\delta\le\Re s\le1-\delta,
\qquad 1\le|\Im s|\le T+1
```

内，当 R≥Cδ(T+1) 且 Cδ 足够大时，

```math
\boxed{
\mathcal M_R(s)=Q(s)2^{2s-10}\Gamma(1/3)^8
\Gamma(s-7/6)\Gamma(s-3/2)
R^{8/3-2s}
\left[1+O_\delta\left(\left(\frac{T+1}{R}\right)^{2/3}\right)\right].}
\tag{10}
```

因而整个矩形内没有核的零点。

**证明要点及一致性控制。** 令 u=Rt，使用

```math
K_\nu(z)=Az^{-\nu}{}_0F_1(2/3;z^2/4)
+B_0z^{\nu}{}_0F_1(4/3;z^2/4),
```

其中 A=2⁻²/³Γ(1/3)，B₀=2⁻⁴/³Γ(−1/3)。展开 Kν(u/R)⁸，按选取 B₀ 的次数 j=0,…,8 分为九支。j=0 的首项积分为

```math
A^8R^{8/3-2s}\int_0^\infty K_\nu(u)u^{2s-8/3}\frac{du}{u},
```

其亚纯延拓正是式 (10) 去掉 Q(s) 后的主项。

若八个 ₀F₁ 的乘积展开为 Σcnzⁿ，则

```math
0\le c_n\le\frac{96^n}{(n!)^2}.
```

这是由每个 (b)k≥(2/3)ᵏk! 以及八项多项式系数之和为 8ⁿ 得到的统一上界。积分后，n 项与 n=0 项的比含有

```math
c_nR^{-2n}(s+e/2+1/6)_n(s+e/2-1/6)_n,
\quad e=(-8+2j)/3.
```

取 L=T+4，有 |(s+e/2±1/6)n|≤n!Lⁿ。因此，只要 96L²/R²<1，各支的高阶项都由几何级数一致控制。所用级数在 R 足够大时提供亚纯延拓，因而这里没有在发散积分内直接使用小参数展开。

第 j 支相对第零支的 Gamma 比值和 R 因子为

```math
O_\delta\bigl(((T+1)/R)^{2j/3}\bigr).
```

将有限九支相加即得式 (10)。指定区域避开所有实轴极点及 Q 的零点，故主项非零；增大 Cδ 使相对误差小于 1/2，即得结论。证毕。

### 实轴上的核也没有共同零点

在 1/2<s<1、s≠5/6 时，同样的固定点渐近式可选取足够大的 R 使核非零。s=5/6 则可直接算出精确值：fR 中 t⁻⁵/³ 的系数为

```math
c_2=A^7B_0^2(28R^{-1/3}+8R^{1/3})>0.
```

故

```math
\mathcal M_R(5/6)=-\frac89c_2\ne0.
\tag{11}
```

因此，对临界带中的每一个点，都能选择一个 R 使核不为零。这里是一个核族的无共同零点结论，没有宣称某个固定 R 在整个临界带内处处非零。

## 4. 复高度消除指数反演代价

式 (10) 中两个 Gamma 因子产生 exp(−π|t|)。即使核没有零点，直接取倒数仍会放大高频。因此进一步把共同高度转为复数。

取 |θ|<π/2，定义

```math
\mathcal M_{R,\theta}(s)=
\int_0^\infty g_R(e^{i\theta}u)u^{2s}\frac{du}{u}.
```

gR 在右半平面全纯，在原点为 O(|u|⁻¹)，沿每条固定内部射线指数衰减。对 Re s>1/2，轮廓旋转合法，直接给出

```math
\boxed{\mathcal M_{R,\theta}(s)=e^{-2i\theta s}\mathcal M_R(s).}
\tag{12}
```

因此旋转不改变零点，并且模长乘以 exp(2θ Im s)。

固定正虚部窗口 T≤Im s≤T+1，T≥1，取

```math
R=C_\delta(T+1),\qquad
\theta_T=\frac\pi2-\frac1{T+1}.
```

由式 (10) 与 Stirling 公式，实高度的核满足

```math
|\mathcal M_R(s)|\asymp_\delta
R^{8/3-2\sigma}T^{2\sigma-2/3}e^{-\pi\Im s}.
```

乘以 exp(2θT Im s)，指数项精确变成 exp(−2 Im s/(T+1))，在窗口内上下有界。R 的幂与 T 的幂相加恰为 2，于是

```math
\boxed{
c_\delta(T+1)^2\le|\mathcal M_{R,\theta_T}(s)|
\le C_\delta'(T+1)^2
\quad(1/2+\delta\le\sigma\le1-\delta).}
\tag{13}
```

负虚部窗口取相反的 θ 即可。这给出真正的双边多项式界，倒数为 Oδ((T+1)⁻²)，没有 exp(πT) 的代价。

复高度周期可以由式 (5) 的 Fourier 级数直接定义，再施加式 (8) 的算子；若通过九个 theta 因子的复高度值定义，则同时除去共同前因子 exp(9iθ)。在初始绝对收敛半平面，式 (9) 仍成立，只需将核与周期都换成旋转版本。

这个复高度定义有可控的绝对值支配。对实数 ν 及 Re z>0，由 K 的积分表示，

```math
|K_\nu(z)|\le K_\nu(\Re z).
```

这里 cos θT 约为 (T+1)⁻¹，意味着低高度因子的有效实高度相应缩短。复高度的 Fourier 展开合法；使用原来实双曲空间上的范数估计时仍须计入这个缩短，不能把它省略。

## 5. 直接证明小高度界 O(v⁷)

下面给出周期本身的估计，不通过倒数 L 函数的延拓来反推。固定 R、η 以及一个右半平面内部的高度相位，先写实高度版本。由式 (1)、(5)—(8)，

```math
\mathscr P_{9,R}(v)=v^9\sum_n\mu(n)\eta(n)S(v\sqrt{Nn}),
```

其中

```math
S(u)=\sum_b\eta(b)^3\bar b^{\,9}g_R(u|b|^3).
\tag{14}
```

所有 primary 条件、坏素数删除及有限阶字符可以合并为艾森斯坦格子上的一个固定有界周期函数 w(b)。这里 n、b 允许重叠，使 b 的这次 Poisson 变换不带依赖 n 的删除条件。

**引理。** 对固定参数，有

```math
S(u)\ll u^{-4/3}\quad(0<u\le1),
\qquad S(u)\ll e^{-c_Ru}\quad(u\ge1).
\tag{15}
```

**证明。** 令 L=u⁻¹/³，

```math
F(z)=\bar z^{\,9}g_R(|z|^3).
```

原点处 gR(t)=O(t⁻¹)，因此 F(z)=O(|z|⁶)，其角依赖为 exp(−9i arg z)。从分数幂展开还可知，F 的七阶分布导数在原点附近为 O(|z|⁻¹)，在二维平面可积；无穷远处所有导数指数衰减。故 F∈W⁷,¹(R²)，

```math
|\widehat F(\xi)|\ll(1+|\xi|)^{-7},
\qquad\widehat F(0)=0.
```

最后一个等式来自完整角积分。将固定周期函数 w 展成有限 Fourier 和，对各个陪集作 Poisson 求和。零频项全部因 F̂(0)=0 消失，非零对偶频率与原点有固定正距离。注意

```math
S(u)=L^9\sum_bw(b)F(b/L).
```

Poisson 变换产生 L²，七阶 Fourier 衰减产生 L⁻⁷，所以

```math
S(u)\ll L^{11}L^{-7}=L^4=u^{-4/3}.
```

u≥1 时直接使用 K 函数及其导数的指数衰减，得到后一界。证毕。

对 n 的求和现在可以取绝对值。利用固定二次域中理想数目的 O(X) 上界，n≤v⁻² 部分满足

```math
v^9\sum_{Nn\le v^{-2}}|S(v\sqrt{Nn})|
\ll v^{9-4/3}\sum_{Nn\le v^{-2}}(Nn)^{-2/3}
\ll v^7.
```

n>v⁻² 部分由指数衰减同样为 O(v⁷)。因此

```math
\boxed{\mathscr P_{9,R}(v)\ll_{R,\eta,S}v^7\qquad(0<v\le1).}
\tag{16}
```

同样论证适用于固定的复高度相位；相位趋近 π/2 时须保留常数的相位依赖。式 (16) 不包含对 T 一致的常数声明。

这个估计确实利用 b 变量中的角向抵消；完全取绝对值的九次系数估计对应 v¹⁶/³ 的尺度。然而式 (16) 的尺度仍只对应倒数 L 函数的原始右半平面，没有给出新的无零点界。这里将真实得到的消去量和它能推出的结论都明确保留。

## 6. 本轮实际得到的内容

九重周期的完成因子在整个临界带没有零点，而且具有式 (4) 的统一双边界。原点的三个发散项已用显式微分算子消去。非对称高度排除了指定高虚部矩形内的核零点；共同复高度又将核的指数反演代价降为双边多项式界。

这些结论消除了上一轮表示中的两种抵消及不稳定性。它们没有证明九重周期具有排除临界线外零点所需的消去，也没有形成新的零点界。因此本轮不宣称 RH 或新的准黎曼猜想改进。

只检查了本轮的新公式：在 s=0.7+0.3i、R=20，九支亚纯展开与独立计算的正则化 Bessel 积分，相对差约为 2.8×10⁻³⁷；高度旋转 θ=0.3 的直接积分与式 (12) 相对差约为 2.3×10⁻³⁷；s=5/6 的值也由显式余数得到非零值。数值检查不承担无限尺度估计的证明。

输入来源：[OpenAI 主论文中的 Gauss 恒等式与 completed cubic reflection](https://github.com/openai/math/blob/main/preprints/The-Quasi-Riemann-Hypothesis-September-30-2026/paper.pdf)。本轮检索还涉及 [Cai–Fan–She 的 cubic co-period 原论文](https://arxiv.org/html/2507.15279v2)，但没有将其关于不同周期的结论套用于这里的九重对角周期。
