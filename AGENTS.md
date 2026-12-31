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

## 3. Mandatory Verification Before Commit

- Run `python3 scripts/check_github_markdown.py` before every commit and ensure exit code `0`.
- Keep `.nojekyll` at repository root and never leave `YOUR_USERNAME` placeholders in committed files.
- Enforcement layers in this repo:
  1. Antigravity `PreToolUse` hook (`.agents/hooks.json` → `.agents/hooks/guard_markdown.py`) blocks `write_file`/`edit_file` calls introducing violations before they hit disk.
  2. Git `pre-commit` hook (`.githooks/pre-commit`) blocks local commits introducing violations.
  3. GitHub Actions CI (`.github/workflows/lint-markdown.yml`) blocks failing pushes/PRs.
