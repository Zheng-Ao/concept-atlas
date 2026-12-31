<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./assets/banner-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="./assets/banner-light.svg" />
    <img alt="Concept Atlas — Ἀκαδημία · ΜΗΔΕΙΣ ΑΓΕΩΜΕΤΡΗΤΟΣ ΕΙΣΙΤΩ" src="./assets/banner-light.svg" width="100%" />
  </picture>
</p>

<p align="center">
  <a href="https://zheng-ao.github.io/concept-atlas/"><strong>🏛️ 古典衬线书阁阅览页 (GitHub Pages)</strong></a>
  &nbsp;·&nbsp;
  <a href="#tabula"><strong>📜 概念总图</strong></a>
  &nbsp;·&nbsp;
  <a href="#architectura"><strong>📐 馆藏形制</strong></a>
  &nbsp;·&nbsp;
  <a href="#canon"><strong>✒️ 编纂凡例</strong></a>
</p>

> *「不懂几何者，不得入内。」* — 柏拉图学园门楣铭文 · *Μηδεὶς ἀγεωμέτρητος εἰσίτω*

<p align="center">
  <img src="./assets/school-of-athens.jpg" alt="La Scuola di Atene — 拉斐尔《雅典学院》（1509–1511）" width="90%" />
  <br />
  <sub>
    <em>La Scuola di Atene</em> · 拉斐尔《雅典学院》（1509–1511，梵蒂冈签字厅，公版名画）<br />
    中央柏拉图指天（理念形式）、亚里士多德平指（经验世界），前景伏案沉思的赫拉克利特以<strong>米开朗琪罗</strong>为原型，右下欧几里得俯身持圆规作几何图。
  </sub>
</p>

以**概念**为一等公民的个人知识图谱（*Στοιχεῖα*）。每个核心概念皆是一枚自包含的**概念胶囊**，在同一处收拢严谨定义、几何直觉、失效边界、零依赖数值验证脚本与交互式可视化实验。

* **古典书阁阅览**：访问 [GitHub Pages 古典衬线首页](https://zheng-ao.github.io/concept-atlas/)，以帕台农大理石 / 爱琴海夜曜石双主题与古典衬线字体沉浸阅读全部卷宗，并直达交互实验室。
* **仓库源码阅读**：直接在 GitHub 浏览各概念目录下的 `README.md`（原生渲染 LaTeX 公式）。
* **交互式实验**：通过 GitHub Pages 访问带有 `index.html` 的概念目录，在线拖拽参数验证几何直觉。

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./assets/meander-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="./assets/meander-light.svg" />
    <img alt="" src="./assets/meander-light.svg" width="100%" />
  </picture>
</p>

<a id="tabula"></a>

## Ι. 概念总图 · *Tabula Conceptuum*

> 物理目录 `concepts/` 保持扁平，学科视角与脉络组织完全在此维护。同一个概念可以按不同视角重复索引。

### Α · 概率统计与多元分布

| 概念 | 一句话直觉 | 状态 | 交互实验 |
| :--- | :--- | :---: | :---: |
| [协方差矩阵 (Covariance Matrix)](./concepts/covariance-matrix/README.md) | 高维数据的“超椭球骨架”与局部距离标尺 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/covariance-matrix/) |
| [雅可比行列式与散度 (Jacobian Determinant & Divergence)](./concepts/jacobian-determinant/README.md) | 变量替换的局部密度缩放因子 $p_Y = p_X / \lvert\det J\rvert$，连续时间下化为瞬时散度 $-\nabla\cdot v$ | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/jacobian-determinant/) |
| 精度矩阵 (Precision Matrix) | 逆协方差矩阵，用零元素直接刻画条件独立性 | 计划中 | — |
| 马氏距离 (Mahalanobis Distance) | 扣除尺度与相关性之后的“数据自适应欧氏距离” | 计划中 | — |

### Β · 线性代数与表征几何

| 概念 | 一句话直觉 | 状态 | 交互实验 |
| :--- | :--- | :---: | :---: |
| [协方差矩阵 (Covariance Matrix)](./concepts/covariance-matrix/README.md) | 对称半正定算子：将标准球拉伸并旋转为数据椭球 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/covariance-matrix/) |
| [各向同性与各向异性 (Isotropy vs. Anisotropy)](./concepts/isotropy-vs-anisotropy/README.md) | 方向对称性与破缺：串联球面高斯、病态优化峡谷、保边扩散与大模型圆锥坍缩的统一几何语言 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/isotropy-vs-anisotropy/) |
| 白化 (Whitening / ZCA & PCA) | 乘以 $\Sigma^{-1/2}$，把倾斜拉长的椭球压回各向同性球 | 计划中 | — |

### Γ · 多元微积分、微分几何与动力系统

| 概念 | 一句话直觉 | 状态 | 交互实验 |
| :--- | :--- | :---: | :---: |
| [雅可比行列式与散度 (Jacobian Determinant & Divergence)](./concepts/jacobian-determinant/README.md) | 局部有向微元体积缩放比 $\det J$；连续流中退化为瞬时膨胀率 $\mathrm{tr}(J_v) = \nabla\cdot v$ | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/jacobian-determinant/) |
| [各向同性与各向异性 (Isotropy vs. Anisotropy)](./concepts/isotropy-vs-anisotropy/README.md) | 旋转对称 $cI$ vs 定向张量 $U\Lambda U^\top$：决定优化峡谷条件数与物理扩散方向性 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/isotropy-vs-anisotropy/) |

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./assets/meander-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="./assets/meander-light.svg" />
    <img alt="" src="./assets/meander-light.svg" width="100%" />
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
    └── isotropy-vs-anisotropy/      # 各向同性与各向异性（README + 三合一实验室 + verify.py）
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./assets/meander-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="./assets/meander-light.svg" />
    <img alt="" src="./assets/meander-light.svg" width="100%" />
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
  <sub>❦ &nbsp; <em>Ἀκαδημία · Concept Atlas</em> &nbsp; ❦</sub>
</p>
