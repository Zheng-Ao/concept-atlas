---
description: Hard constraints for GitHub Markdown, MathJax LaTeX rendering, and Concept Atlas capsule hygiene.
---

# Concept Atlas — Repository Hard Constraints

All edits to Markdown files (`*.md`) in this repository MUST satisfy GitHub's native GFM + MathJax renderer.

## 1. Forbidden GitHub MathJax Macros (Hard Rule)

- **NEVER** use `\operatorname{...}` anywhere in math (`$...$` or `$$...$$`). GitHub's MathJax sanitizer rejects it with `The following macros are not allowed: operatorname`.
  - Use `\mathrm{...}` instead: `\mathrm{tr}`, `\mathrm{Var}`, `\mathrm{Cov}`, `\mathrm{diag}`, `\mathrm{div}\,v`, `\mathrm{sgn}`, `\mathrm{FA}`, `\mathrm{PR}`.
- **NEVER** use `\DeclareMathOperator`, `\newcommand`, `\renewcommand`, `\def`, `\let`, `\require`, `\href`, `\style`, `\class`, `\htmlStyle`, `\htmlClass`, `\unicode`, or `\bbox` inside math.

## 2. GFM Table Math Rules (Hard Rule)

- Inside Markdown table rows (`| ... |`), **NEVER** place raw pipe characters `|` (including `|x|` or `\|x\|`) inside inline math `$...$`.
  - Use `\lvert ... \rvert` for absolute value and `\lVert ... \rVert` for norms.
- Keep column counts strictly consistent across every row of a table.

## 3. 「一句话直觉」编写准则（Editorial Hard Rule）

「一句话直觉」是 Concept Atlas 最核心的价值载体，写入总图 `README.md` 与阅览页 `index.html` 时必须满足：

- **直击本质动作/几何画面，禁止罗列应用清单**：严禁写“串联 A、B、C 与 D 的统一语言/底座”“广泛用于……”等报菜名式总结。
- **短促可感（15–30 字为宜）**：一眼扫完即在脑海中形成清晰的空间形态、物理动作或度量直觉（参考标杆：`高维数据的“超椭球骨架”与局部距离标尺`、`乘以 $\Sigma^{-1/2}$，把倾斜拉长的椭球压回各向同性球`）。
- **少堆公式**：最多点缀 1 个最核心符号，让直觉而非符号唱主角。
- **多视角差异化**：同一概念在不同学科表中的一句话直觉应分别切中该学科视角，不要机械复贴同一句。

## 4. Mandatory Verification Before Commit

- Run `python3 scripts/check_github_markdown.py` before every commit and ensure exit code `0`.
- Keep `.nojekyll` at repository root and never leave `YOUR_USERNAME` placeholders in committed files.
- Enforcement layers in this repo:
  1. Antigravity `PreToolUse` hook (`.agents/hooks.json` → `.agents/hooks/guard_markdown.py`) blocks `write_file`/`edit_file` calls introducing violations before they hit disk.
  2. Git `pre-commit` hook (`.githooks/pre-commit`) blocks local commits introducing violations.
  3. GitHub Actions CI (`.github/workflows/lint-markdown.yml`) blocks failing pushes/PRs.
