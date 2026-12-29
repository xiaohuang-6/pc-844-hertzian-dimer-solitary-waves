#!/usr/bin/env python3
"""Verify manifest.json SHA-256 checksums and detect stray/leaked files."""
import hashlib
import json
import os
import re
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("Refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "manifest.json"
LEAK_PATTERNS = [
    re.compile(r"/pscratch/"),
    re.compile(r"/global/homes/"),
    re.compile(r"answer_keys"),
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"sk-[A-Za-z0-9]{20,}"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def tracked_files():
    out = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = sorted(d for d in dirnames if d not in (".git", "__pycache__"))
        for fn in sorted(filenames):
            p = Path(dirpath) / fn
            rel = p.relative_to(ROOT).as_posix()
            if rel == "manifest.json" or rel.endswith(".pyc"):
                continue
            out.append((rel, p))
    return out


def build_manifest():
    entries = {}
    for rel, p in tracked_files():
        entries[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    MANIFEST.write_text(json.dumps({"schema": "pc844-manifest/1", "files": entries}, indent=2, sort_keys=True) + "\n")
    print(f"WROTE manifest.json ({len(entries)} files)")


def verify_manifest():
    assert MANIFEST.is_file(), "manifest.json missing"
    data = json.loads(MANIFEST.read_text())
    assert data.get("schema") == "pc844-manifest/1", "bad manifest schema"
    expected = data["files"]
    actual = {}
    pyc_count = 0
    pdf_tex_count = 0
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = sorted(d for d in dirnames if d != ".git")
        for fn in sorted(filenames):
            p = Path(dirpath) / fn
            rel = p.relative_to(ROOT).as_posix()
            if rel.endswith(".pyc") or "__pycache__" in p.parts:
                pyc_count += 1
                continue
            if rel.endswith((".pdf", ".tex")):
                pdf_tex_count += 1
            if rel == "manifest.json":
                continue
            actual[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    if pyc_count != 0:
        raise SystemExit(f"FAIL: PYC_COUNT={pyc_count}")
    if pdf_tex_count != 0:
        raise SystemExit(f"FAIL: PDF_TEX_COUNT={pdf_tex_count}")
    if set(actual.keys()) != set(expected.keys()):
        missing = sorted(set(expected) - set(actual))
        extra = sorted(set(actual) - set(expected))
        raise SystemExit(f"FAIL: manifest mismatch missing={missing} extra={extra}")
    for rel in sorted(expected):
        if actual[rel] != expected[rel]:
            raise SystemExit(f"FAIL: hash/size mismatch on {rel}")
    leak_hits = 0
    for rel, p in tracked_files():
        if p.stat().st_size > 20_000_000:
            continue
        try:
            txt = p.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        if rel in ("scripts/verify_manifest.py", "scripts/tamper_tests.py"):
            continue
        for pat in LEAK_PATTERNS:
            if pat.search(txt):
                sys.stderr.write(f"LEAK HIT in {rel}: {pat.pattern}\n")
                leak_hits += 1
    if leak_hits != 0:
        raise SystemExit(f"FAIL: LEAK_HITS={leak_hits}")
    print(f"MANIFEST OK ({len(expected)} files, PYC_COUNT=0, PDF_TEX_COUNT=0, LEAK_HITS=0)")


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--build":
        build_manifest()
    else:
        verify_manifest()
