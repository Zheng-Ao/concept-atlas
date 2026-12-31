#!/usr/bin/env python3
"""
Concept Atlas — GitHub Markdown & MathJax Hard Constraint Checker

Zero external dependencies (Python 3 stdlib only).
Validates Markdown files against GitHub's MathJax sanitizer and GFM table rules:
  1. Disallowed GitHub MathJax macros (e.g., \operatorname -> use \mathrm{...})
  2. Raw pipe characters '|' inside math on GFM table rows (use \lvert...\rvert / \lVert...\rVert)
  3. Consistent column counts across rows of each GFM table
  4. Balanced display math '$$' delimiters
  5. Repository-level invariants (.nojekyll exists, no leftover YOUR_USERNAME placeholder)

Usage:
  python3 scripts/check_github_markdown.py                  # check entire repository
  python3 scripts/check_github_markdown.py file1.md ...     # check specific Markdown files
"""

from __future__ import annotations

import pathlib
import re
import sys
from typing import Iterable, List, Tuple

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent

# Macros explicitly rejected by GitHub's MathJax sanitizer (or unsafe/non-portable).
DISALLOWED_MATHJAX_MACROS = {
    r"\operatorname": r"Use \mathrm{...} instead (GitHub MathJax blocks \operatorname).",
    r"\DeclareMathOperator": r"Do not define custom operators; use \mathrm{...} directly.",
    r"\newcommand": r"Custom macro definitions (\newcommand) are disallowed in GitHub MathJax.",
    r"\renewcommand": r"Custom macro redefinitions (\renewcommand) are disallowed in GitHub MathJax.",
    r"\providecommand": r"Custom macro definitions (\providecommand) are disallowed in GitHub MathJax.",
    r"\def": r"Low-level TeX \def is disallowed in GitHub MathJax.",
    r"\gdef": r"Low-level TeX \gdef is disallowed in GitHub MathJax.",
    r"\edef": r"Low-level TeX \edef is disallowed in GitHub MathJax.",
    r"\xdef": r"Low-level TeX \xdef is disallowed in GitHub MathJax.",
    r"\let": r"Low-level TeX \let is disallowed in GitHub MathJax.",
    r"\require": r"Dynamic MathJax \require is disallowed on GitHub.",
    r"\htmlStyle": r"HTML/CSS styling macro \htmlStyle is disallowed in GitHub MathJax.",
    r"\htmlClass": r"HTML/CSS styling macro \htmlClass is disallowed in GitHub MathJax.",
    r"\htmlId": r"HTML/CSS styling macro \htmlId is disallowed in GitHub MathJax.",
    r"\htmlData": r"HTML/CSS styling macro \htmlData is disallowed in GitHub MathJax.",
    r"\style": r"CSS \style macro is disallowed in GitHub MathJax.",
    r"\class": r"CSS \class macro is disallowed in GitHub MathJax.",
    r"\cssId": r"CSS \cssId macro is disallowed in GitHub MathJax.",
    r"\href": r"Hyperlink \href inside math is disallowed in GitHub MathJax.",
    r"\unicode": r"Raw \unicode macro is disallowed in GitHub MathJax.",
    r"\bbox": r"\bbox macro is disallowed in GitHub MathJax.",
}

MACRO_RE = re.compile(r"\\[A-Za-z]+")
INLINE_CODE_RE = re.compile(r"(`+)(?!`)(.*?)(?<!`)\1")
INLINE_MATH_RE = re.compile(r"(?<!\\)(?<!\$)\$(?!\$)([^$\n]+?)(?<!\\)\$(?!\$)")


def strip_fenced_code_blocks(lines: List[str]) -> List[str]:
    """Blank out fenced code blocks (``` or ~~~) while preserving 1-based line alignment."""
    out: List[str] = []
    in_fence = False
    fence_char = ""
    fence_len = 0

    for line in lines:
        stripped = line.lstrip()
        if not in_fence:
            m = re.match(r"^(`{3,}|~{3,})", stripped)
            if m:
                in_fence = True
                fence_char = m.group(1)[0]
                fence_len = len(m.group(1))
                out.append("")
                continue
            out.append(line)
        else:
            if re.match(rf"^{re.escape(fence_char)}{{{fence_len},}}\s*$", stripped):
                in_fence = False
            out.append("")
    return out


def strip_inline_code(line: str) -> str:
    """Replace inline `code` spans with spaces so macros/pipes inside code examples are ignored."""
    return INLINE_CODE_RE.sub(lambda m: " " * len(m.group(0)), line)


def extract_math_segments(clean_lines: List[str]) -> Tuple[List[Tuple[int, str]], List[Tuple[int, str]]]:
    """
    Extract (line_number, math_body) segments for display ($$...$$) and inline ($...$) math.
    Also returns any delimiter errors as (line_number, error_message).
    """
    segments: List[Tuple[int, str]] = []
    errors: List[Tuple[int, str]] = []

    in_display = False
    display_start_line = 0

    for idx, raw_line in enumerate(clean_lines, start=1):
        line = strip_inline_code(raw_line)
        pos = 0
        n = len(line)
        non_display_parts: List[str] = []

        while pos < n:
            dd = line.find("$$", pos)
            if dd == -1:
                if in_display:
                    segments.append((idx, line[pos:]))
                else:
                    non_display_parts.append(line[pos:])
                break

            # Escaped \$$
            if dd > 0 and line[dd - 1] == "\\":
                chunk = line[pos : dd + 2]
                if in_display:
                    segments.append((idx, chunk))
                else:
                    non_display_parts.append(chunk)
                pos = dd + 2
                continue

            if not in_display:
                non_display_parts.append(line[pos:dd])
                in_display = True
                display_start_line = idx
            else:
                segments.append((idx, line[pos:dd]))
                in_display = False
            pos = dd + 2

        if non_display_parts:
            outside = "".join(non_display_parts)
            for m in INLINE_MATH_RE.finditer(outside):
                segments.append((idx, m.group(1)))

    if in_display:
        errors.append((display_start_line, "Unclosed display math block '$$' started on this line."))

    return segments, errors


def check_markdown_text(content: str, filename: str = "<memory>", check_placeholders: bool = True) -> List[str]:
    """Return a list of human-readable violation strings for the given Markdown text."""
    violations: List[str] = []
    raw_lines = content.splitlines()
    clean_lines = strip_fenced_code_blocks(raw_lines)

    # 1. Math macro & delimiter checks
    math_segments, delim_errors = extract_math_segments(clean_lines)
    for line_no, msg in delim_errors:
        violations.append(f"{filename}:{line_no}: {msg}")

    for line_no, body in math_segments:
        for m in MACRO_RE.finditer(body):
            macro = m.group(0)
            if macro in DISALLOWED_MATHJAX_MACROS:
                hint = DISALLOWED_MATHJAX_MACROS[macro]
                violations.append(
                    f"{filename}:{line_no}: Disallowed GitHub MathJax macro '{macro}'. {hint}"
                )

    # 2. GFM table checks (pipes inside math + consistent column counts)
    table_cols: int | None = None
    for idx, raw_line in enumerate(clean_lines, start=1):
        line = strip_inline_code(raw_line)
        stripped = line.strip()
        is_table_row = stripped.startswith("|") and stripped.endswith("|") and len(stripped) >= 2
        if not is_table_row:
            table_cols = None
            continue

        # Check for any pipe '|' inside inline math on a table row
        for m in INLINE_MATH_RE.finditer(stripped):
            if "|" in m.group(1):
                violations.append(
                    f"{filename}:{idx}: Pipe '|' inside inline math '{m.group(0)}' on a GFM table row "
                    r"breaks GitHub table rendering. Use \lvert...\rvert or \lVert...\rVert instead."
                )

        # Count unescaped pipes to verify column consistency
        unescaped_pipes = len(re.findall(r"(?<!\\)\|", stripped))
        if table_cols is None:
            table_cols = unescaped_pipes
        elif unescaped_pipes != table_cols:
            violations.append(
                f"{filename}:{idx}: Inconsistent GFM table column count "
                f"(expected {table_cols - 1} columns, got {unescaped_pipes - 1})."
            )

    # 3. Placeholder leak check (ignore AGENTS.md / docs explaining the rule itself)
    if check_placeholders and pathlib.Path(filename).name not in {"AGENTS.md", "GEMINI.md"}:
        for idx, raw_line in enumerate(clean_lines, start=1):
            line = strip_inline_code(raw_line)
            if "YOUR_USERNAME" in line:
                violations.append(
                    f"{filename}:{idx}: Leftover placeholder 'YOUR_USERNAME' found. Replace with actual GitHub username."
                )

    return violations


def iter_repo_markdown_files(root: pathlib.Path) -> Iterable[pathlib.Path]:
    for path in sorted(root.rglob("*.md")):
        if any(part.startswith(".git") for part in path.parts):
            continue
        yield path


def main(argv: List[str]) -> int:
    violations: List[str] = []

    if len(argv) > 1:
        targets = [pathlib.Path(arg).resolve() for arg in argv[1:] if arg.endswith(".md")]
        check_repo_level = False
    else:
        targets = list(iter_repo_markdown_files(REPO_ROOT))
        check_repo_level = True

    if check_repo_level:
        nojekyll = REPO_ROOT / ".nojekyll"
        if not nojekyll.exists():
            violations.append(f"{nojekyll}: Missing required '.nojekyll' file at repository root.")

    for path in targets:
        if not path.exists():
            continue
        try:
            rel = str(path.relative_to(REPO_ROOT))
        except ValueError:
            rel = str(path)
        text = path.read_text(encoding="utf-8")
        violations.extend(check_markdown_text(text, filename=rel))

    if violations:
        print("✗ Concept Atlas Markdown/MathJax constraint check FAILED:\n", file=sys.stderr)
        for v in violations:
            print(f"  - {v}", file=sys.stderr)
        print(f"\nFound {len(violations)} violation(s).", file=sys.stderr)
        return 1

    print(f"✓ Concept Atlas Markdown/MathJax check passed ({len(targets)} file(s) checked).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
