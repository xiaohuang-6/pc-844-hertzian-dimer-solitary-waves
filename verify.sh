#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

TMP_OUT="$(mktemp -d)"
trap 'rm -rf "$TMP_OUT"' EXIT

echo "[1/7] Theorem 3: SymPy + 80-dps Arb structural/scaling/BCM identities"
python3 -B scripts/prove_t3_structure.py

echo "[2/7] Theorems 1 & 2: Exact rational + 80-dps Arb certificates & strict positivity"
python3 -B - "$ROOT" "$TMP_OUT" <<'PY'
import json, subprocess, sys
from pathlib import Path

root = Path(sys.argv[1])
tmp = Path(sys.argv[2])
cfg = json.loads((root / "data" / "certs_config.json").read_text())
summary = {}
cpp_args = []
for name in sorted(cfg.keys()):
    c = cfg[name]
    out_j = tmp / f"res_{name}.json"
    cmd = [
        sys.executable, "-B", str(root / "scripts" / "verify_certificate.py"),
        "--profile", str(root / "data" / f"profile_{name}.json"),
        "--inverse", str(root / "data" / f"inverse_{name}.json"),
        "--rho", str(c["rho"]),
        "--out", str(out_j),
    ]
    if c.get("barrier"):
        cmd += ["--barrier-json", json.dumps(c["barrier"])]
    subprocess.check_call(cmd)
    expected = json.loads((root / "data" / f"res_{name}.json").read_text())
    actual = json.loads(out_j.read_text())
    assert actual == expected, f"Mismatch on {name}!"
    summary[name] = actual
    cpp_args += ["--profile", str(root / "data" / f"profile_{name}.json")]
    if c.get("barrier"):
        b = c["barrier"]
        cpp_args += ["--barrier", str(c["rho"]), str(c["w_star"]), str(b["z0"]),
                     str(b["aU"]), str(b["U0"]), str(b["aL"]), str(b["L0"]), str(b["h"])]
(tmp / "certs_summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
(tmp / "cpp_args.json").write_text(json.dumps(cpp_args))
assert summary == json.loads((root / "data" / "certs_summary.json").read_text()), "certs_summary mismatch!"
print(f"ALL {len(summary)} CERTIFICATES VERIFIED BYTE-EXACT: {sorted(summary.keys())}")
PY

echo "[3/7] Independent zero-warning ISO C++17 cross-check"
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o "$TMP_OUT/crosscheck" cpp/crosscheck.cpp
python3 -B - "$TMP_OUT" <<'PY'
import json, subprocess, sys
from pathlib import Path
tmp = Path(sys.argv[1])
args = json.loads((tmp / "cpp_args.json").read_text())
subprocess.check_call([str(tmp / "crosscheck")] + args)
PY

echo "[4/7] Dynamic primary-source audit (zero hardcoded booleans)"
python3 -B scripts/audit_literature.py --certs-summary data/certs_summary.json

echo "[5/7] Adversarial tamper & -O/PYTHONOPTIMIZE=1 refusal suite"
python3 -B scripts/tamper_tests.py

echo "[6/7] Markdown math-delimiter & hygiene checks"
python3 -B scripts/check_md.py README.md proof.md log.md

echo "[7/7] SHA-256 manifest & zero-leak/zero-pyc check"
python3 -B scripts/verify_manifest.py

echo "VERIFY_SH=PASS"
