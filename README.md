# Concept Atlas

以**概念**为一等公民的个人知识图谱。每个核心概念都是一个自包含目录（概念胶囊），在同一处收拢严谨定义、几何直觉、失效边界、最小验证脚本与交互式可视化。

* **阅读笔记**：直接在 GitHub 仓库中浏览各概念目录下的 `README.md`（原生渲染 LaTeX 公式）。
* **交互实验**：通过 GitHub Pages 访问带有 `index.html` 的概念目录，在线拖拽参数验证直觉。

---

## 概念总图（Map of Content）

> 物理目录 `concepts/` 保持扁平，学科视角与脉络组织完全在此维护。同一个概念可以按不同视角重复索引。

### 概率统计与多元分布

| 概念 | 一句话直觉 | 状态 | 交互实验 |
| :--- | :--- | :---: | :---: |
| [协方差矩阵 (Covariance Matrix)](./concepts/covariance-matrix/README.md) | 高维数据的“超椭球骨架”与局部距离标尺 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/covariance-matrix/) |
| [雅可比行列式与散度 (Jacobian Determinant & Divergence)](./concepts/jacobian-determinant/README.md) | 变量替换的局部密度缩放因子 $p_Y = p_X / \lvert\det J\rvert$，连续时间下化为瞬时散度 $-\nabla\cdot v$ | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/jacobian-determinant/) |
| 精度矩阵 (Precision Matrix) | 逆协方差矩阵，用零元素直接刻画条件独立性 | 计划中 | — |
| 马氏距离 (Mahalanobis Distance) | 扣除尺度与相关性之后的“数据自适应欧氏距离” | 计划中 | — |

### 线性代数与表征几何

| 概念 | 一句话直觉 | 状态 | 交互实验 |
| :--- | :--- | :---: | :---: |
| [协方差矩阵 (Covariance Matrix)](./concepts/covariance-matrix/README.md) | 对称半正定算子：将标准球拉伸并旋转为数据椭球 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/covariance-matrix/) |
| [各向同性与各向异性 (Isotropy vs. Anisotropy)](./concepts/isotropy-vs-anisotropy/README.md) | 方向对称性与破缺：串联球面高斯、病态优化峡谷、保边扩散与大模型圆锥坍缩的统一几何语言 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/isotropy-vs-anisotropy/) |
| 白化 (Whitening / ZCA & PCA) | 乘以 $\Sigma^{-1/2}$，把倾斜拉长的椭球压回各向同性球 | 计划中 | — |

### 多元微积分、微分几何与动力系统

| 概念 | 一句话直觉 | 状态 | 交互实验 |
| :--- | :--- | :---: | :---: |
| [雅可比行列式与散度 (Jacobian Determinant & Divergence)](./concepts/jacobian-determinant/README.md) | 局部有向微元体积缩放比 $\det J$；连续流中退化为瞬时膨胀率 $\operatorname{tr}(J_v) = \nabla\cdot v$ | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/jacobian-determinant/) |
| [各向同性与各向异性 (Isotropy vs. Anisotropy)](./concepts/isotropy-vs-anisotropy/README.md) | 旋转对称 $cI$ vs 定向张量 $U\Lambda U^\top$：决定优化峡谷条件数与物理扩散方向性 | 已完成 | [Live Demo](https://Zheng-Ao.github.io/concept-atlas/concepts/isotropy-vs-anisotropy/) |

---

## 仓库结构

```text
concept-atlas/
├── .nojekyll                      # 关闭 Jekyll，保证纯静态直出与公式/路径不冲突
├── README.md                      # 本文件：概念总图与跨学科索引
├── templates/
│   └── concept.md                 # 新建概念的标准骨架模板
└── concepts/
    └── covariance-matrix/         # 单个概念胶囊（按小写短横线命名）
        ├── README.md              # 概念正文（GitHub 视图自动渲染）
        ├── index.html             # 交互式可视化（GitHub Pages 视图自动加载，可选）
        └── verify.py              # 极简数值验证脚本（可选）
```

## 新建一个概念

1. 在 `concepts/` 下新建小写短横线目录，例如 `concepts/precision-matrix/`。
2. 复制 `templates/concept.md` 为该目录下的 `README.md` 并填写内容。
3. 若有交互可视化，将单文件网页命名为 `index.html` 放在同一目录中，并在正文顶部启用 Live Demo 入口。
4. 在本文件对应的主题表中补充索引，并在相关概念末尾补齐双向链接。
