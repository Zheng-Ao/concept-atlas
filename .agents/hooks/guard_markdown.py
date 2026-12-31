#!/usr/bin/env python3
"""
Antigravity PreToolUse hard-guard hook for Concept Atlas.

Intercepts write_file and edit_file calls targeting Markdown (*.md) files,
simulates the resulting Markdown content in-memory, and runs the repository's
single-source-of-truth validator (scripts/check_github_markdown.py).

If any GitHub MathJax or GFM table hard constraint is violated, emits
{"decision": "deny", "reason": "..."} so the tool call is blocked BEFORE writing.
"""

from __future__ import annotations

import json
import pathlib
import sys

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from check_github_markdown import check_markdown_text  # noqa: E402


def get_ci(d: dict, *keys: str, default=None):
    for k in keys:
        if k in d:
            return d[k]
    lower_map = {k.lower(): v for k, v in d.items()}
    for k in keys:
        if k.lower() in lower_map:
            return lower_map[k.lower()]
    return default


def emit(decision: str, reason: str = "") -> int:
    payload = {"decision": decision}
    if reason:
        payload["reason"] = reason
    sys.stdout.write(json.dumps(payload, ensure_ascii=False) + "\n")
    sys.stdout.flush()
    return 0


def simulate_result(tool_name: str, args: dict, path: pathlib.Path) -> str | None:
    name = tool_name.lower()

    if name == "write_file":
        content = get_ci(args, "Content", "content", default="")
        append = bool(get_ci(args, "Append", "append", default=False))
        if append and path.exists():
            return path.read_text(encoding="utf-8") + content
        return content

    if name == "edit_file":
        if not path.exists():
            return None
        text = path.read_text(encoding="utf-8")
        edits = get_ci(args, "Edits", "edits")
        if isinstance(edits, list) and edits:
            # Apply edits to original snapshot semantics (sequentially if non-overlapping)
            for item in edits:
                if not isinstance(item, dict):
                    continue
                target = get_ci(item, "Target", "target", default="")
                replacement = get_ci(item, "Replacement", "replacement", default="")
                if target and target in text:
                    text = text.replace(target, replacement)
            return text

        target = get_ci(args, "Target", "target", default="")
        replacement = get_ci(args, "Replacement", "replacement", default="")
        if target and target in text:
            return text.replace(target, replacement)
        return text

    return None


def main() -> int:
    raw = sys.stdin.read().strip()
    if not raw:
        return emit("allow")

    try:
        payload = json.loads(raw)
    except json.JSONDecodeError:
        return emit("allow")

    tool_call = payload.get("toolCall") or {}
    tool_name = str(tool_call.get("name") or "")
    args = tool_call.get("args") or {}
    if not isinstance(args, dict):
        return emit("allow")

    path_str = get_ci(args, "Path", "path", default="")
    if not path_str or not str(path_str).lower().endswith(".md"):
        return emit("allow")

    path = pathlib.Path(str(path_str))
    simulated = simulate_result(tool_name, args, path)
    if simulated is None:
        return emit("allow")

    violations = check_markdown_text(simulated, filename=str(path))
    if violations:
        summary = "\n".join(f"- {v}" for v in violations[:8])
        if len(violations) > 8:
            summary += f"\n- ... and {len(violations) - 8} more"
        return emit(
            "deny",
            "Blocked by Concept Atlas GitHub Markdown/MathJax hard constraint:\n" + summary,
        )

    return emit("allow")


if __name__ == "__main__":
    raise SystemExit(main())
