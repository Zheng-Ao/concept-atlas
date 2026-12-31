<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./assets/banner-greek-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="./assets/banner-greek-light.svg" />
    <img alt="ΑΤΛΑΣ ΕΝΝΟΙΩΝ (Concept Atlas) — ΜΗΔΕΙΣ ΑΓΕΩΜΕΤΡΗΤΟΣ ΕΙΣΙΤΩ" src="./assets/banner-greek-light.svg" width="100%" />
  </picture>
</p>

<p align="center">
  <a href="https://zheng-ao.github.io/concept-atlas/"><strong>🏛️ 阅览页</strong></a>
  &nbsp;·&nbsp;
  <a href="#tabula"><strong>📜 概念总图</strong></a>
  &nbsp;·&nbsp;
  <a href="#architectura"><strong>📐 馆藏形制</strong></a>
  &nbsp;·&nbsp;
  <a href="#canon"><strong>✒️ 编纂凡例</strong></a>
</p>

> *「不懂几何者，不得入内。」* — 柏拉图学园门楣铭文 · *Μηδεὶς ἀγεωμέτρητος εἰσίτω*

以**概念**为一等公民的个人知识图谱（*Ἄτλας Ἐννοιῶν*）。每个核心概念皆是一枚自包含的**概念胶囊**，在同一处收拢严谨定义、几何直觉、失效边界、零依赖数值验证脚本与交互式可视化实验。

* **阅览页**：访问 [在线阅览页](https://zheng-ao.github.io/concept-atlas/)，欣赏带先贤交互图注的拉斐尔《雅典学院》湿壁画，以帕台农大理石 / 爱琴海夜曜石双主题与古典衬线字体沉浸阅读全部卷宗。
* **仓库源码阅读**：直接在 GitHub 浏览各概念目录下的 `README.md`（原生渲染 LaTeX 公式）。
* **交互式实验**：通过 GitHub Pages 访问带有 `index.html` 的概念目录，在线拖拽参数验证几何直觉。

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./assets/meander-greek-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="./assets/meander-greek-light.svg" />
    <img alt="" src="./assets/meander-greek-light.svg" width="100%" />
  </picture>
</p>

<a id="tabula"></a>

## Ι. 概念总图 · *Tabula Conceptuum*

> 物理目录 `concepts/` 保持扁平，学科视角与脉络组织完全在此维护。同一个概念可以按不同视角重复索引。

### Α · 概率统计与多元分布

| 概念 | 一句话直觉 | 状态 | 交互实验 |
| :--- | :--- | :---: | :---: |
| [协方差矩阵 (Covariance Matrix)](./concepts/covariance-matrix/README.md) | 高维数据的“超椭球骨架”与局部距离标尺 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/covariance-matrix/) |
| [雅可比行列式与散度 (Jacobian Determinant & Divergence)](./concepts/jacobian-determinant/README.md) | 空间拉大几倍、密度就稀释几倍；连续流里化为散度 $-\nabla\cdot v$ | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/jacobian-determinant/) |
| [生成即采样 (Generation as Sampling)](./concepts/generation-as-sampling/README.md) | 把“创作”看作从未知概率地形中，按疏密抽出一枚新样本 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/generation-as-sampling/) |
| 精度矩阵 (Precision Matrix) | 逆协方差矩阵，用零元素直接刻画条件独立性 | 计划中 | — |
| 马氏距离 (Mahalanobis Distance) | 扣除尺度与相关性之后的“数据自适应欧氏距离” | 计划中 | — |

### Β · 线性代数与表征几何

| 概念 | 一句话直觉 | 状态 | 交互实验 |
| :--- | :--- | :---: | :---: |
| [协方差矩阵 (Covariance Matrix)](./concepts/covariance-matrix/README.md) | 对称半正定算子：将标准球拉伸并旋转为数据椭球 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/covariance-matrix/) |
| [各向同性与各向异性 (Isotropy vs. Anisotropy)](./concepts/isotropy-vs-anisotropy/README.md) | 各方向一视同仁的“正球”与存在偏心主轴的“拉长椭球” | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/isotropy-vs-anisotropy/) |
| [算术张量几何 (Arithmetic Tensor Geometry)](./concepts/arithmetic-tensor-geometry/README.md) | 把张量指标摆上平面，用凸包半周长给信息共享“明码标价” | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/arithmetic-tensor-geometry/) |
| 白化 (Whitening / ZCA & PCA) | 乘以 $\Sigma^{-1/2}$，把倾斜拉长的椭球压回各向同性球 | 计划中 | — |

### Γ · 多元微积分、微分几何与动力系统

| 概念 | 一句话直觉 | 状态 | 交互实验 |
| :--- | :--- | :---: | :---: |
| [雅可比行列式与散度 (Jacobian Determinant & Divergence)](./concepts/jacobian-determinant/README.md) | 把微元方格拉变形的“体积倍率” $\det J$，连续流动时即瞬时膨胀率 $\nabla\cdot v$ | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/jacobian-determinant/) |
| [各向同性与各向异性 (Isotropy vs. Anisotropy)](./concepts/isotropy-vs-anisotropy/README.md) | 空间是否“认方向”：全向均匀对称 vs 沿特定主轴快慢悬殊 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/isotropy-vs-anisotropy/) |

### Δ · 生成建模与采样动力学

| 概念 | 一句话直觉 | 状态 | 交互实验 |
| :--- | :--- | :---: | :---: |
| [生成即采样 (Generation as Sampling)](./concepts/generation-as-sampling/README.md) | 把一团各向同性噪声，经漂移或随机漫步“雕琢”进数据流形 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/generation-as-sampling/) |
| [雅可比行列式与散度 (Jacobian Determinant & Divergence)](./concepts/jacobian-determinant/README.md) | 追踪噪声被捏成数据时，每一步体积形变带来的密度账本 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/jacobian-determinant/) |

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./assets/meander-greek-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="./assets/meander-greek-light.svg" />
    <img alt="" src="./assets/meander-greek-light.svg" width="100%" />
  </picture>
</p>

<a id="architectura"></a>

## ΙΙ. 馆藏形制 · *Architectura*

```text
concept-atlas/
├── .nojekyll                        # 关闭 Jekyll，保证纯静态直出与公式/路径不冲突
├── index.html                       # 古希腊古典衬线书阁首页与在线卷宗阅读器 (GitHub Pages)
├── README.md                        # 本文件：概念总图与跨学科索引
├── AGENTS.md                        # 仓库硬约束规则（GitHub MathJax / GFM 规范）
├── assets/                          # 深浅主题自适应古典 SVG 横幅、希腊回纹分隔线与《雅典学院》公版壁画
├── scripts/
│   └── check_github_markdown.py     # Markdown & MathJax 零依赖硬约束校验器
├── templates/
│   └── concept.md                   # 新建概念的标准骨架模板
└── concepts/
    ├── covariance-matrix/           # 协方差矩阵（README + 交互实验室 + verify.py）
    ├── jacobian-determinant/        # 雅可比行列式与散度（README + 双模式实验室 + verify.py）
    ├── isotropy-vs-anisotropy/      # 各向同性与各向异性（README + 三合一实验室 + verify.py）
    ├── generation-as-sampling/      # 生成即采样（README + 双模式实验室 + verify.py）
    └── arithmetic-tensor-geometry/  # 算术张量几何（README + 凸包定价/双误差实验室 + verify.py）
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./assets/meander-greek-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="./assets/meander-greek-light.svg" />
    <img alt="" src="./assets/meander-greek-light.svg" width="100%" />
  </picture>
</p>

<a id="canon"></a>

## ΙΙΙ. 编纂凡例 · *Canon*

1. 在 `concepts/` 下新建小写短横线目录，例如 `concepts/precision-matrix/`。
2. 复制 `templates/concept.md` 为该目录下的 `README.md` 并填写内容（注意使用 `\mathrm{...}` 与 `\lvert...\rvert` 以兼容 GitHub MathJax）。
3. 若有交互可视化，将单文件网页命名为 `index.html` 放在同一目录中，并在正文顶部启用 Live Demo 入口。
4. 在本文件对应的主题表与根目录 `index.html` 藏卷索引中补充条目，并在相关概念末尾补齐双向链接。
5. 提交前自动（或手动）运行 `python3 scripts/check_github_markdown.py` 通过硬约束校验。

<p align="center">
  <sub>❦ &nbsp; <em>Ἄτλας Ἐννοιῶν · Concept Atlas</em> &nbsp; ❦</sub>
</p>
