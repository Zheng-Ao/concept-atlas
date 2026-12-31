---
title: 雅可比行列式与散度 (Jacobian Determinant & Divergence)
aliases: [det J, 雅可比, 散度, div v, ∇·v, 体积缩放因子]
domains: [多元微积分, 概率变换, 微分几何, 生成模型]
status: complete
interactive: true
---

# 雅可比行列式与散度 (Jacobian Determinant, $\det J$ & Divergence, $\nabla \cdot v$)

> **一句话本质**：雅可比行列式 $\det J_f(x)$ 是非线性映射在局部的**有向微元体积缩放因子**；当变换拆解为沿速度场 $\dot{x} = v(x, t)$ 的连续流动时，它的无穷小时间导数精确退化为**散度** $\nabla \cdot v = \operatorname{tr}(J_v)$——即空间微元的**瞬时相对体积膨胀率**。前者掌管离散变量替换与标准化流（Normalizing Flows），后者掌管连续性方程、Liouville 定理与连续流生成模型（Neural ODE / Flow Matching）。

> [!TIP]
> **交互式可视化**：[打开雅可比行列式与散度实时实验室 (Live Demo)](https://Zheng-Ao.github.io/concept-atlas/concepts/jacobian-determinant/)
> * **离散映射模式**：拖动左侧网格中的白色探针点 $P$（附带微元方格），观察右侧局部平行四边形面积如何精确乘以 $|\det J_f(P)|$；在「波纹扭曲」或「二次折叠」映射中跨过 $\det J = 0$ 折叠线，直击面积坍缩与手性翻转（$\det J < 0$）的瞬间。
> * **密度反比法则**：对比原始粒子云与映射后粒子分布，直观验证扩张区（$|\det J| > 1$）变稀疏、压缩区（$|\det J| < 1$）变拥挤。
> * **连续流模式**：切换到速度场 $\dot{x} = v(x)$ 并点击「播放流动」，观察变形闭环的实测面积比 $A(t)/A(0)$ 如何与 $\exp\!\big(\int_0^t \nabla \cdot v\,\mathrm{d}s\big)$ 严格重合；在「双曲鞍点」与「纯旋转」中体会“剧烈变形却面积守恒（$\nabla\cdot v = 0$）”以及显式欧拉步长导致的数值面积爆炸。

---

## 1. 核心定义与代数结构

### 1.1 离散映射：雅可比矩阵与雅可比行列式

设 $f: \mathbb{R}^d \to \mathbb{R}^d$ 为可微映射 $y = f(x)$，其在点 $x$ 处的**雅可比矩阵（Jacobian Matrix）** $J_f(x) \in \mathbb{R}^{d \times d}$ 收集了所有一阶偏导数：

$$
J_f(x) = \frac{\partial f}{\partial x} = \begin{pmatrix}
\frac{\partial f_1}{\partial x_1} & \frac{\partial f_1}{\partial x_2} & \cdots & \frac{\partial f_1}{\partial x_d} \\
\frac{\partial f_2}{\partial x_1} & \frac{\partial f_2}{\partial x_2} & \cdots & \frac{\partial f_2}{\partial x_d} \\
\vdots & \vdots & \ddots & \vdots \\
\frac{\partial f_d}{\partial x_1} & \frac{\partial f_d}{\partial x_2} & \cdots & \frac{\partial f_d}{\partial x_d}
\end{pmatrix}
$$

在 $x$ 的无穷小邻域内，非线性映射被 $J_f(x)$ 线性化：

$$
f(x + \delta x) = f(x) + J_f(x)\,\delta x + o(\|\delta x\|)
$$

对该局部线性算子取行列式，即得**雅可比行列式（Jacobian Determinant）** $\det J_f(x)$：

* **绝对值 $|\det J_f(x)|$**：局部微元体积的缩放倍率，满足 $\mathrm{d}V_y = |\det J_f(x)|\,\mathrm{d}V_x$。
* **符号 $\operatorname{sgn}\!\big(\det J_f(x)\big)$**：局部空间定向（手性）。正值表示保持定向，负值表示发生镜像翻转，$0$ 表示局部降维坍缩（不可逆）。

### 1.2 从离散到连续：一阶展开与散度的诞生

把一次有限变换想象成粒子沿随时间变化的速度场 $v(x, t)$ 运动，满足常微分方程（ODE）：

$$
\frac{\mathrm{d}x}{\mathrm{d}t} = v(x, t), \qquad x(0) = x_0
$$

记 $t \to t + \Delta t$ 的无穷小流映射为 $\Phi_{\Delta t}(x) = x + v(x, t)\,\Delta t + O(\Delta t^2)$，其雅可比矩阵为：

$$
J_{\Phi_{\Delta t}}(x) = I + J_v(x, t)\,\Delta t + O(\Delta t^2)
$$

利用行列式在单位矩阵处的经典一阶展开 $\det(I + \varepsilon A) = 1 + \varepsilon \operatorname{tr}(A) + O(\varepsilon^2)$，立即得到：

$$
\det J_{\Phi_{\Delta t}}(x) = 1 + \operatorname{tr}\!\big(J_v(x, t)\big)\,\Delta t + O(\Delta t^2) = 1 + \big(\nabla \cdot v(x, t)\big)\,\Delta t + O(\Delta t^2)
$$

其中速度场雅可比矩阵的**迹**正是向量微积分中的**散度（Divergence）**：

$$
\nabla \cdot v = \operatorname{div} v = \operatorname{tr}(J_v) = \sum_{i=1}^{d} \frac{\partial v_i}{\partial x_i}
$$

### 1.3 Liouville 公式：离散缩放与连续散度的精确对偶

记流映射 $\Phi_t(x_0) = x(t)$ 的雅可比矩阵为 $J(t) = \frac{\partial x(t)}{\partial x_0}$，它满足变分方程 $\frac{\mathrm{d}J}{\mathrm{d}t} = J_v(x(t), t)\,J(t)$ 且 $J(0) = I$。应用 Jacobi 矩阵微商公式 $\frac{\mathrm{d}}{\mathrm{d}t}\log|\det J| = \operatorname{tr}(J^{-1}\dot{J})$，得 **Liouville 公式**：

$$
\frac{\mathrm{d}}{\mathrm{d}t}\log \left|\det J_{\Phi_t}(x_0)\right| = \operatorname{tr}\!\Big(J(t)^{-1} J_v(x(t), t) J(t)\Big) = \operatorname{tr}\!\big(J_v(x(t), t)\big) = (\nabla \cdot v)\big(x(t), t\big)
$$

两边从 $0$ 积分到 $T$，彻底打通离散与连续：

$$
\left|\det J_{\Phi_T}(x_0)\right| = \exp\!\left(\int_0^T (\nabla \cdot v)\big(x(t), t\big)\,\mathrm{d}t\right)
$$

> **李群与李代数视角**：行列式 $\det$ 是乘法型的体积缩放，迹 $\operatorname{tr}$ 是它在单位元切空间上的线性微分（$\det(\exp A) = \exp(\operatorname{tr} A)$）。因此，离散复合中“相乘的雅可比行列式”，在连续时间中必然变为“累加积分的散度”。

---

## 2. 几何与物理直觉：微元体积、概率质量守恒与流体膨胀

### 2.1 微元平行多面体与 SVD 分解

对 $J_f(x)$ 做奇异值分解 $J_f(x) = U \Sigma V^\top$，任意可微映射在局部都等价于三步：先正交旋转 $V^\top$、再沿各主轴按奇异值 $\sigma_k \ge 0$ 拉伸、最后旋转 $U$。正交变换保体积，因此微元体积缩放完全由奇异值乘积决定：

$$
\left|\det J_f(x)\right| = \prod_{k=1}^{d} \sigma_k\big(J_f(x)\big)
$$

### 2.2 概率密度变换：体积与密度成反比

若随机向量 $X \sim p_X$ 经可逆可微映射 $Y = f(X)$ 变换，落在微元内的总概率质量必须守恒：$p_Y(y)\,\mathrm{d}V_y = p_X(x)\,\mathrm{d}V_x$。由此得到**变量替换公式（Change of Variables）**：

$$
p_Y(y) = p_X\!\big(f^{-1}(y)\big)\left|\det J_{f^{-1}}(y)\right| = \frac{p_X(x)}{\left|\det J_f(x)\right|}
$$

* **空间被拉大（$|\det J| > 1$）**：相同概率质量摊到更大体积里，密度按反比下降。
* **空间被压缩（$|\det J| < 1$）**：概率质量挤进更小体积里，密度按反比抬升。

在连续时间流 $\dot{x} = v(x, t)$ 下，对 $\log p_t(x(t)) = \log p_0(x_0) - \log|\det J_{\Phi_t}(x_0)|$ 求时间导数，即得 **瞬时变量替换公式（Instantaneous Change of Variables，Neural ODE / CNF 核心方程）**：

$$
\frac{\mathrm{d}}{\mathrm{d}t}\log p_t\big(x(t)\big) = -(\nabla \cdot v)\big(x(t), t\big)
$$

从固定空间位置的欧拉视角写出，这就是流体力学与输运理论中的**连续性方程（Continuity Equation）**：

$$
\frac{\partial p_t}{\partial t} + \nabla \cdot (p_t v) = 0
$$

### 2.3 典型结构与退化情形对照

| 局部性质 | 离散映射 ($\det J_f$) | 连续流 ($\nabla \cdot v$) | 几何形态与物理含义 |
| :--- | :--- | :--- | :--- |
| **保体积 / 不可压缩** | $\lvert\det J_f\rvert = 1$ | $\nabla \cdot v = 0$ | 刚体旋转、剪切、双曲鞍点 $(x, -y)$、哈密顿系统（Liouville 定理）：形状可剧烈拉伸，但体积与沿轨密度严格守恒 |
| **局部扩张（源）** | $\lvert\det J_f\rvert > 1$ | $\nabla \cdot v > 0$ | 微元膨胀，粒子变稀疏，概率密度降低 |
| **局部压缩（汇）** | $0 < \lvert\det J_f\rvert < 1$ | $\nabla \cdot v < 0$ | 微元收缩，粒子聚集，概率密度升高 |
| **定向翻转（镜像）** | $\det J_f < 0$ | 连续流**不可达** | 局部右手系翻为左手系；光滑 ODE 流与恒等映射同伦，只要不经过奇点必有 $\det J_{\Phi_t} > 0$ |
| **奇异 / 降维折叠** | $\det J_f = 0$ | 有限时间内发散/坍缩 | 局部压扁至低维流形（折叠边缘、极坐标原点 $r=0$），映射局部不可逆，密度出现焦散尖峰 |

---

## 3. 核心性质与衍生量

* **链式法则（乘法变加法）**：对复合映射 $h = g \circ f$，由 $J_{g \circ f}(x) = J_g(f(x))\,J_f(x)$ 得：

$$
\log\left|\det J_{g \circ f}(x)\right| = \log\left|\det J_g(f(x))\right| + \log\left|\det J_f(x)\right|
$$

  多层标准化流（Normalizing Flows）正是借此把复杂变换拆成若干可逆层，逐层累加对数雅可比行列式。逆映射满足 $\det J_{f^{-1}}(y) = (\det J_f(x))^{-1}$。
* **坐标换元与重积分**：极坐标 $(r, \theta) \mapsto (r\cos\theta, r\sin\theta)$ 的雅可比行列式为 $\det J = r$，因此面积微元 $\mathrm{d}x\,\mathrm{d}y = r\,\mathrm{d}r\,\mathrm{d}\theta$；三维球坐标下 $\det J = r^2\sin\varphi$。
* **高斯散度定理（微观到宏观）**：将微元瞬时膨胀率在整个区域 $\Omega$ 内积分，精确等于穿过边界 $\partial\Omega$ 的净通量：

$$
\int_{\Omega} (\nabla \cdot v)\,\mathrm{d}V = \oint_{\partial\Omega} v \cdot n\,\mathrm{d}S
$$

* **微分熵的演化**：可逆变换下微分熵满足 $H(f(X)) = H(X) + \mathbb{E}[\log|\det J_f(X)|]$；连续流下熵增率直接等于期望散度：

$$
\frac{\mathrm{d}}{\mathrm{d}t} H(X_t) = \mathbb{E}\big[(\nabla \cdot v)(X_t, t)\big]
$$

  （当 $X = \mu + \Sigma^{1/2} Z$ 为线性高斯变换时，$\log|\det J| = \frac{1}{2}\log\det\Sigma$，正好还原多元高斯熵公式。）
* **高维计算复杂度与 Hutchinson 迹估计器**：
  * 离散一般稠密雅可比求 $\det J_f$ 复杂度为 $O(d^3)$，因此离散流模型常受限于三角/耦合结构（如 RealNVP、MAF）以把行列式降为 $O(d)$ 对角线乘积。
  * 连续流只需计算迹 $\operatorname{tr}(J_v)$。借助 **Hutchinson 迹估计器**：

$$
\nabla \cdot v(x) = \operatorname{tr}\!\big(J_v(x)\big) = \mathbb{E}_{\epsilon}\!\left[\epsilon^\top J_v(x)\,\epsilon\right], \qquad \mathbb{E}[\epsilon]=0,\; \operatorname{Cov}(\epsilon)=I
$$

    只需一次向量-雅可比积（反向传播），即可在 $O(d)$ 代价下无偏估计**任意无约束神经网络**的散度（FFJORD 的核心思想）。

---

## 4. 失效边界与常见陷阱

1. **漏掉绝对值或混淆符号含义**：概率密度变换与重积分换元必须使用 $|\det J_f|$；若在 $\det J_f < 0$ 的反向区域漏掉绝对值，会直接算出负概率密度或错误抵消的积分。但要注意，在定向流形积分、斯托克斯定理与拓扑度中，$\det J_f$ 的符号携带关键的定向信息，不能随意丢弃。
2. **直觉误判“发散＝正散度”或“无散＝不变形”**：
   * 二维点源场 $v(x, y) = \frac{(x, y)}{x^2 + y^2}$ 在原点外处处沿径向朝外喷射，但因为速度随 $1/r$ 衰减，径向减速恰好抵消切向周长扩张，计算可得 $\nabla \cdot v \equiv 0$（原点外严格保面积）。
   * 双曲鞍点流 $v(x, y) = (x, -y)$ 会把圆形瞬间拉成极细的长条，但 $\nabla \cdot v = 1 + (-1) \equiv 0$，面积纹丝不动。
3. **非单射（多对一）映射与奇点（$\det J = 0$）**：标准变量替换公式假设 $f$ 是一一对应的微分同胚。若映射多对一（如 $y = x^2$），必须对所有原像分支求和：
   $$
   p_Y(y) = \sum_{x \in f^{-1}(y)} \frac{p_X(x)}{|\det J_f(x)|}
   $$
   在 $\det J = 0$ 的折叠边缘或坐标奇点处，逆映射失效且密度可能发散（光学与动力学中的**焦散 / Caustic**）。此外，由于光滑 ODE 流的 $\det J_{\Phi_t} > 0$，连续流无法单靠自身实现镜像反射，也不易表示拓扑不连通的支集分裂。
4. **离散大步长数值积分破坏体积守恒**：对严格无散的纯旋转场 $\dot{x} = (-y, x)$（理论 $\det J_{\Phi_t} \equiv 1$），若用显式欧拉法 $x_{k+1} = x_k + h\,v(x_k)$ 离散化，单步映射矩阵为 $\begin{pmatrix} 1 & -h \\ h & 1 \end{pmatrix}$，其行列式为 $1 + h^2 > 1$！每步面积都会膨胀 $1 + h^2$ 倍，轨迹螺旋向外发散。这也是连续流与哈密顿物理仿真必须采用高阶积分器（如 RK4）或辛积分器（Leapfrog）的原因。
5. **高维数值溢出与迹估计方差**：高维空间中直接计算 $\det J$ 极易上溢或下溢（例如 $d=1000$ 且每维缩放 $1.5$ 倍时 $\det J = 1.5^{1000} \approx 10^{176}$），工程中应始终在 $\log|\det J|$ 空间运算（如通过 LU/QR 分解累加对角线对数）。使用 Hutchinson 估计散度时，Rademacher 噪声（$\epsilon_i \in \{-1, +1\}$ 等概率）比标准高斯噪声具有严格更低的估计方差（当矩阵为对角阵时方差直接降为 $0$）。

---

## 5. 最小验证与参考

* 本地脚本：[`verify.py`](./verify.py)（纯 Python 标准库，无第三方依赖；自动验证微元面积极限、变量替换密度守恒、Liouville 公式 $\log|\det J_{\Phi_T}| = \int_0^T \nabla\cdot v\,\mathrm{d}t$、Hutchinson Rademacher vs 高斯方差对比，以及无散点源/鞍点流、多对一折叠、显式欧拉面积爆炸等失效边界）。
* 参考资料：
  * Spivak, *Calculus on Manifolds*（变量替换定理与定向微分形式）
  * Chen et al. (2018), *Neural Ordinary Differential Equations*（瞬时变量替换公式）
  * Grathwohl et al. (2019), *FFJORD: Free-form Continuous Dynamics for Scalable Reversible Generative Models*（Hutchinson 散度估计）

---

## 关联概念

* **前置基础**：行列式、矩阵的迹、奇异值分解（SVD）、常微分方程（ODE）
* **平级对照**：[协方差矩阵](../covariance-matrix/README.md)（线性高斯变换 $x = \mu + \Sigma^{1/2} z$ 下，全局常值雅可比行列式即 $\sqrt{\det\Sigma}$）、[各向同性与各向异性](../isotropy-vs-anisotropy/README.md)（各向异性扩散 $\partial_t u = \nabla\cdot(D\nabla u)$ 由散度算子驱动）
* **直接延伸**：标准化流（Normalizing Flows）、连续流与流匹配（CNF / Flow Matching）、哈密顿动力学与 Liouville 定理
