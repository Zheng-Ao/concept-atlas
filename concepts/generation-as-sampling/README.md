---
title: 生成即采样 (Generation as Sampling)
aliases: [生成模型, 概率采样, Langevin 动力学, Score 采样, 温度采样, Top-p, 典型集]
domains: [概率统计, 生成模型, 采样动力学, 信息论]
status: complete
interactive: true
---

# 生成即采样 (Generation as Sampling, $x \sim p_\theta$)

> **一句话本质**：把“创作一个新样本”（图像、文本、分子构象）转化为**从未知高维概率分布 $p_{\mathrm{data}}(x)$ 中按概率质量抽取一个新点**。生成不是寻找概率密度最高的唯一“标准答案”（优化 / MAP），而是把一团各向同性噪声经由逐维分解、确定性推送或随机漫步，精准雕琢进数据分布的**典型集（Typical Set）**。

> [!TIP]
> **交互式可视化**：[打开生成即采样实时实验室 (Live Demo)](https://Zheng-Ao.github.io/concept-atlas/concepts/generation-as-sampling/)
> * **连续多峰地形模式**：在同一团各向同性噪声上对比「贪心上升（MAP）」「单尺度 Langevin」与「退火多尺度（Diffusion 直觉）」；拉大双峰间距，亲眼直击单尺度 Score 的“孤岛权重失明”以及多尺度退火如何跨越低密度鸿沟还原 75:25 真实比例。
> * **温度连续谱**：实时拖动温度 $T$，观察粒子从 $T = 0$（塌缩至峰顶圆点，零多样性）过渡到 $T = 1$（贴合真实轮廓），再到 $T \gg 1$（沸腾溢出流形产生失真）。
> * **离散 Token 采样整形器**：拖动 Temperature、Top-$k$ 与 Top-$p$ 核采样滑块，观察长尾“幻觉区”如何被精准截断，并实时对比分布熵与连续抽样结果。

---

## 1. 核心定义与四条采样路径

给定真实世界样本集 $\{x^{(i)}\}_{i=1}^{n} \stackrel{\mathrm{i.i.d.}}{\sim} p_{\mathrm{data}}(x)$，生成建模的核心任务包含两步：先用参数族 $p_\theta$ 逼近未知分布 $p_{\mathrm{data}}$，再设计高效算法从中抽取未曾见过的新样本：

$$
x_{\mathrm{new}} \sim p_\theta(x) \approx p_{\mathrm{data}}(x)
$$

高维空间中的 $p_{\mathrm{data}}$ 往往支集极窄、多峰陡峭且归一化常数 $Z = \int \tilde{p}(x)\,\mathrm{d}x$ 难以计算。现代生成模型围绕“如何采出样本”演化出四条统一路径：

| 采样路径 | 核心方程 | 几何直觉 | 代表范式 |
| :--- | :--- | :--- | :--- |
| **逐维条件分解** | $p(x) = \prod_{i=1}^{d} p(x_i \mid x_{<i})$ | 把一次高维联合采样拆成串行 $d$ 次一维掷骰子 | 自回归语言模型（LLM） |
| **确定性推送变换** | $z \sim \mathcal{N}(0, I),\; x = G_\theta(z)$ | 先采简单标准球，再一次形变捏成数据流形 | GAN、VAE、Normalizing Flow |
| **能量攀爬 + 噪声漫步** | $x_{k+1} = x_k + \frac{\eta}{2}\nabla_x \log p(x_k) + \sqrt{\eta}\,\epsilon_k$ | 沿对数密度梯度向山脊爬坡，同时注入恰当噪声防塌缩 | Score-Based / Langevin MCMC |
| **连续时间多尺度输运** | $\mathrm{d}x = \big[f(x,t) - g(t)^2 \nabla_x \log p_t(x)\big]\mathrm{d}t + g(t)\,\mathrm{d}\bar{w}$ | 先用多尺度加噪填平鸿沟，再沿逆时流把噪声搬回数据流形 | Diffusion / Flow Matching |

* **为什么 Score $\nabla_x \log p(x)$ 极其关键？**
  设未归一化分布 $p(x) = \frac{1}{Z}\exp(-E(x))$，取对数求梯度后，难计算的配分函数 $Z$ 直接消失：

$$
\nabla_x \log p(x) = -\nabla_x E(x) - \nabla_x \log Z = -\nabla_x E(x)
$$

  这让 Langevin 动力学与扩散模型绕开了高维积分 $Z$，只需学习“往哪边走密度更高”的向量场即可完成采样。

---

## 2. 几何直觉：为什么“采样 ≠ 找最高峰（优化）”？

初学生成模型最容易混淆**优化（Optimization / MAP）**与**采样（Sampling）**：

* **优化找的是最大密度点（众数 Mode）**：$x^* = \arg\max_x p(x)$。
* **采样按概率质量（密度 $\times$ 体积微元）抽取**：$\mathbb{P}(x \in \Omega) = \int_\Omega p(x)\,\mathrm{d}V_x$。

在高维空间中，**密度最高的地方往往体积小到可以忽略**！以 $d$ 维各向同性标准高斯 $x \sim \mathcal{N}(0, I_d)$ 为例：
* 概率密度 $p(x) \propto \exp(-\|x\|^2 / 2)$ 在原点 $x = 0$ 处达到全局最大值；
* 但半径为 $r$ 的球壳体积微元正比于 $r^{d-1}\,\mathrm{d}r$；
* 密度指数衰减与体积多项式爆炸相互拉扯，导致几乎所有概率质量都聚集在半径 $r \approx \sqrt{d}$ 的薄球壳——即**典型集（Typical Set）**上。

因此，生成样本永远面临一对本质张力：
* **真实性（Fidelity / Precision）**：样本必须落在数据流形的高密度支撑区内，不能掉进低密度空白区（否则产生模糊、畸变或文本幻觉）。
* **多样性（Diversity / Recall）**：样本必须按真实权重覆盖所有模态与典型集体积，不能全都塌缩到某一个安全峰顶（模式坍缩）。

---

## 3. 核心调控旋钮与散度几何

### 3.1 温度（Temperature $T$）：从优化到均匀噪声的连续谱

对任意能量分布 $p_T(x) \propto p(x)^{1/T}$（离散场景即 $\mathrm{softmax}(z_i / T)$）或 Langevin 噪声项 $\sqrt{\eta T}\,\epsilon_k$：

* **$T \to 0$（低温极限）**：分布退化为最高峰上的狄拉克脉冲，采样坍缩为确定性 **MAP / Greedy 优化**——极度保守、零多样性。
* **$T = 1$（真实分布）**：梯度向心力与热噪声扩散力精确平衡，平稳分布严格等于目标分布 $p(x)$。
* **$T \to \infty$（高温极限）**：能量地形被夷平，粒子沸腾溢出流形，退化为高熵均匀噪声。

### 3.2 离散截断整形：Top-$k$ 与 Top-$p$（Nucleus Sampling）

在自回归语言模型中，词表高达数万维，长尾中成千上万个极低概率词累计起来仍可能占据可观质量，偶尔抽中就会瞬间带偏整段生成。**核采样（Top-$p$）**将候选按概率降序排列，仅保留累计质量刚超过阈值 $p$ 的最小集合 $V^{(p)}$ 并重新归一化：

$$
q(w) = \begin{cases}
\dfrac{p(w)}{\sum_{u \in V^{(p)}} p(u)}, & w \in V^{(p)} \\
0, & w \notin V^{(p)}
\end{cases}
$$

它不像固定 Top-$k$ 那样死板：当上下文确信时（分布尖锐）自动只留 1–2 个词；当上下文开放时（分布平缓）自动放宽候选池，动态守住“典型集边界”。

### 3.3 正向 KL vs 反向 KL：覆盖还是锁定？

* **正向 KL（$\mathrm{KL}(p_{\mathrm{data}} \Vert p_\theta)$，等价于最大似然 MLE）**：只要 $p_{\mathrm{data}}(x) > 0$ 就绝不允许 $p_\theta(x) = 0$，迫使模型采取**模式覆盖（Mean-Seeking / Mode-Covering）**策略——当模型容量不足时，会在两峰之间的低密度真空区铺满质量，采出“四不像”样本。
* **反向 KL（$\mathrm{KL}(p_\theta \Vert p_{\mathrm{data}})$）**：严厉惩罚踩到 $p_{\mathrm{data}}(x) \approx 0$ 的区域，迫使模型采取**模式锁定（Mode-Seeking）**策略——宁可完全忽略某些模态，也要保证采出的每个点都落在真实峰内（高真实性、低多样性）。

---

## 4. 失效边界与常见陷阱

1. **把“最大化概率（Greedy / MAP）”误认为“最佳生成”**：高维分布的众数常常不在典型集内。在图像中表现为过平滑的“平均脸”；在 LLM 文本生成中表现为贪心解码陷入死循环复读（高概率却极低信息量）。
2. **单尺度 Score 的“孤岛权重失明”陷阱**：若真实分布由两个被宽阔低密度鸿沟隔开的孤岛组成 $p(x) = 0.75\,p_1(x) + 0.25\,p_2(x)$，在孤岛 1 内部 $\nabla_x \log p(x) \approx \nabla_x \log p_1(x)$，权重 $0.75$ 与 $0.25$ 在求导时被完全消掉！粒子极难跨越鸿沟，导致单尺度 Langevin 采出的双峰比例只取决于初始位置而非真实权重。**多尺度退火（Annealed Langevin / Diffusion）**正是通过先用大噪声“淹没填平鸿沟”，让大尺度梯度感知全局权重，再逐步降温落回锐利孤岛来破解这一困境。
3. **模式坍缩（Mode Collapse）与离流形幻觉**：过度追求样本锐度（如纯对抗损失、过低温度或过大 CFG 引导系数）会把生成分布压成寥寥几个模板；反之，过高温度或拟合欠佳的 MLE 会把粒子推入低密度空白区，生成物理/语义崩坏的幻觉。
4. **似然高 ≠ 样本视觉/语义好**：高维空间中，对数似然往往被极细微的高频冗余维度主导；一个把像素级噪声方差拟合得极准的模型可能拿到很高的 $\log p(x)$，采样出的全局结构却一团糟（反之亦然，GAN 甚至不估计似然）。
5. **离散大步长 Langevin 的稳态偏差**：连续时间 Langevin SDE 的稳态分布才是精确的 $p(x)$；数值离散化（ULA）的步长 $\eta$ 过大时会引入 $O(\eta)$ 稳态方差膨胀甚至发散，需配合逐步衰减的步长或 Metropolis-Hastings 接受/拒绝步（MALA）消除离散误差。

---

## 5. 最小验证与参考

* 本地脚本：[`verify.py`](./verify.py)（纯 Python 标准库，无第三方依赖；自动验证 $d=50$ 维典型集与众数背离、Langevin 温度稳态、远距不对称双峰 75:25 下单尺度失明 vs 多尺度退火精准还原、正向/反向 KL 的覆盖与锁定行为，以及离散 Temperature / Top-$p$ 熵单调性）。
* 参考资料：
  * Song & Ermon (2019), *Generative Modeling by Estimating Gradients of the Data Distribution*（孤岛权重失明与 Annealed Langevin Dynamics）
  * Song et al. (2021), *Score-Based Generative Modeling through Stochastic Differential Equations*（统一扩散 SDE 与概率流 ODE）
  * Holtzman et al. (2020), *The Curious Case of Neural Text Degeneration*（贪心解码退化与 Top-$p$ Nucleus Sampling）
  * Theis et al. (2016), *A Note on the Evaluation of Generative Models*（似然、KL 方向与样本质量的解耦）

---

## 关联概念

* **前置基础**：[协方差矩阵](../covariance-matrix/README.md)（高斯重参数推送采样 $x = \mu + \Sigma^{1/2} z$）、[各向同性与各向异性](../isotropy-vs-anisotropy/README.md)（高维薄球壳典型集与各向同性先验噪声）
* **平级对照**：[雅可比行列式与散度](../jacobian-determinant/README.md)（离散推送变换与连续流 ODE 下的概率密度演化方程）
* **直接延伸**：扩散模型（Diffusion / Score SDE）、流匹配（Flow Matching）、MCMC 与哈密顿蒙特卡洛（HMC）
