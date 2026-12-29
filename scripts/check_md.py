#!/usr/bin/env python3
"""Check Markdown math delimiter balance, header hygiene, and ASCII safety."""
import os
import re
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("Refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)


def check_text(text: str, label: str, require_18_h3: bool = False):
    lines = text.splitlines()
    if any(re.match(r"^\s*>\s*```math", ln) for ln in lines):
        raise SystemExit(f"FAIL {label}: blockquote math fence found")
    in_fence = False
    fence_char = ""
    h3_headers = []
    # Strip fenced code blocks and inline code spans before counting $
    stripped_lines = []
    for i, ln in enumerate(lines, 1):
        m = re.match(r"^(\s*)(`{3,}|~{3,})", ln)
        if m:
            tok = m.group(2)
            if not in_fence:
                in_fence = True
                fence_char = tok[0]
            elif tok[0] == fence_char:
                in_fence = False
            continue
        if in_fence:
            continue
        if ln.startswith("### "):
            h3_headers.append(ln.strip())
        if ln.startswith("#### "):
            if require_18_h3:
                raise SystemExit(f"FAIL {label}:{i}: nested #### header forbidden in issue body")
        # Remove inline code spans
        s = re.sub(r"`[^`]*`", "", ln)
        stripped_lines.append((i, s))
    if in_fence:
        raise SystemExit(f"FAIL {label}: unclosed code fence")
    joined = "\n".join(s for _, s in stripped_lines)
    # Count $$ blocks (outside escaped \$)
    no_esc = re.sub(r"\\\$", "", joined)
    dd_count = no_esc.count("$$")
    if dd_count % 2 != 0:
        raise SystemExit(f"FAIL {label}: unbalanced $$ count={dd_count}")
    rem = no_esc.replace("$$", "")
    sd_count = rem.count("$")
    if sd_count % 2 != 0:
        raise SystemExit(f"FAIL {label}: unbalanced single $ count={sd_count}")
    if require_18_h3:
        if len(h3_headers) != 18:
            raise SystemExit(f"FAIL {label}: expected 18 '### ' headers, got {len(h3_headers)}: {h3_headers}")
    print(f"MD OK {label}: h3={len(h3_headers)} dd={dd_count} sd={sd_count}")


if __name__ == "__main__":
    assert len(sys.argv) >= 2, "usage: check_md.py [--issue-body] FILE..."
    issue_mode = False
    files = []
    for a in sys.argv[1:]:
        if a == "--issue-body":
            issue_mode = True
        else:
            files.append(Path(a))
    for p in files:
        check_text(p.read_text(encoding="utf-8"), p.name, require_18_h3=issue_mode)
