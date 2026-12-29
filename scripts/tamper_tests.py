#!/usr/bin/env python3
"""Adversarial tamper & optimization-flag refusal suite for PC-844 (34 tests)."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("Refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts"
DATA = ROOT / "data"


def expect_fail(name, cmd, env=None, expected_rc=None, cwd=None):
    e = dict(os.environ)
    if env is not None:
        e.update(env)
    e.setdefault("PYTHONDONTWRITEBYTECODE", "1")
    proc = subprocess.run(cmd, cwd=cwd or str(ROOT), env=e, capture_output=True, text=True)
    ok = proc.returncode != 0
    if expected_rc is not None:
        ok = proc.returncode == expected_rc
    if not ok:
        raise AssertionError(f"TAMPER TEST FAILED [{name}]: rc={proc.returncode} expected={expected_rc} out={proc.stdout[-200:]} err={proc.stderr[-200:]}")
    return proc.returncode


def run_all():
    py = sys.executable
    passed = []

    def t(name, fn):
        fn(name)
        passed.append(name)

    # 1-10: -O and PYTHONOPTIMIZE=1 must exit with literal code 2 on every Python entrypoint
    py_entries = [
        "scripts/verify_certificate.py",
        "scripts/prove_t3_structure.py",
        "scripts/audit_literature.py",
        "scripts/verify_manifest.py",
        "scripts/check_md.py",
    ]
    for ent in py_entries:
        t(f"opt_O_{Path(ent).stem}", lambda n, e=ent: expect_fail(n, [py, "-O", e], expected_rc=2))
        t(f"opt_env_{Path(ent).stem}", lambda n, e=ent: expect_fail(n, [py, e], env={"PYTHONOPTIMIZE": "1"}, expected_rc=2))

    # Pick first certified profile/inverse pair in data/
    profs = sorted(DATA.glob("profile_*.json"))
    assert profs, "No profile_*.json found in data/"
    prof_src = profs[0]
    cert_name = prof_src.stem.replace("profile_", "")
    inv_src = DATA / f"inverse_{cert_name}.json"
    assert inv_src.is_file(), f"Missing {inv_src}"
    cfg_path = DATA / "certs_config.json"
    assert cfg_path.is_file(), "Missing data/certs_config.json"
    cfgs = json.loads(cfg_path.read_text())
    cfg = cfgs[cert_name]
    rho_str = cfg["rho"]
    bar_str = json.dumps(cfg["barrier"]) if cfg.get("barrier") else None

    def mut_profile(tmp: Path, fn):
        p = json.loads(prof_src.read_text())
        fn(p)
        dst = tmp / prof_src.name
        dst.write_text(json.dumps(p))
        return dst

    def mut_inverse(tmp: Path, fn):
        d = json.loads(inv_src.read_text())
        fn(d)
        dst = tmp / inv_src.name
        dst.write_text(json.dumps(d))
        return dst

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        out_j = tmp / "out.json"
        def vcmd(pp, ip, rho=rho_str, bar=bar_str):
            c = [py, "-B", str(SCRIPTS / "verify_certificate.py"),
                 "--profile", str(pp), "--inverse", str(ip), "--rho", rho, "--out", str(out_j)]
            if bar is not None:
                c += ["--barrier-json", bar]
            return c

        # 11-22: Profile tampering tests (12 tests)
        t("prof_bad_schema", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d.update(schema="bad")), inv_src)))
        t("prof_r_le_1", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d.update(r=d["scale"])), inv_src)))
        t("prof_r_perturb", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d.update(r=d["r"] + d["scale"] // 1000000)), inv_src)))
        t("prof_neg_coeff", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d["p"][0][0].__setitem__(1, -1)), inv_src)))
        t("prof_gt1_coeff", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d["p"][0][0].__setitem__(1, d["scale"] + 1)), inv_src)))
        t("prof_discontinuity", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d["p"][0][1].__setitem__(0, d["p"][0][1][0] + 1)), inv_src)))
        t("prof_nonzero_tail", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d["p"][0][-1].__setitem__(0, 1)), inv_src)))
        t("prof_trivial_p0", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d["p"][0][0].__setitem__(0, d["scale"] // 4)), inv_src)))
        t("prof_jump_at_0", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d["p"][1][0].__setitem__(0, d["p"][1][0][0] + 1000000000)), inv_src)))
        t("prof_interior_bump", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d["p"][0][5].__setitem__(4, d["p"][0][5][4] + d["scale"] // 100000000)), inv_src)))
        t("prof_drop_cell", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d["p"][0].pop()), inv_src)))
        t("prof_wrong_sides", lambda n: expect_fail(n, vcmd(mut_profile(tmp, lambda d: d["p"].pop()), inv_src)))

        # 23-26: Inverse matrix tampering tests (4 tests)
        t("inv_bad_schema", lambda n: expect_fail(n, vcmd(prof_src, mut_inverse(tmp, lambda d: d.update(schema="bad")))))
        t("inv_row_perturb", lambda n: expect_fail(n, vcmd(prof_src, mut_inverse(tmp, lambda d: d["rows"][10].__setitem__(10, d["rows"][10][10] + d["scale"])))))
        t("inv_param_row_perturb", lambda n: expect_fail(n, vcmd(prof_src, mut_inverse(tmp, lambda d: d["rows"][-1].__setitem__(0, d["rows"][-1][0] + d["scale"])))))
        t("inv_zero_w_star", lambda n: expect_fail(n, vcmd(prof_src, mut_inverse(tmp, lambda d: d.update(w_star=0)))))

        # 27-30: Contraction radius and strict-positivity barrier tampering (4 tests)
        t("rho_too_tiny", lambda n: expect_fail(n, vcmd(prof_src, inv_src, rho="1e-30")))
        t("rho_too_huge", lambda n: expect_fail(n, vcmd(prof_src, inv_src, rho="1")))
        if bar_str is not None:
            b = json.loads(bar_str)
            b_badU = dict(b); b_badU["U0"] = "100000"
            b_badL = dict(b); b_badL["L0"] = "1"
            t("barrier_bad_U0", lambda n: expect_fail(n, vcmd(prof_src, inv_src, bar=json.dumps(b_badU))))
            t("barrier_bad_L0", lambda n: expect_fail(n, vcmd(prof_src, inv_src, bar=json.dumps(b_badL))))
        else:
            t("rho_negative", lambda n: expect_fail(n, vcmd(prof_src, inv_src, rho="-1e-12")))
            t("rho_zero", lambda n: expect_fail(n, vcmd(prof_src, inv_src, rho="0")))

        # 31-34: Markdown & Manifest tampering tests (4 tests)
        bad_md1 = tmp / "bad1.md"; bad_md1.write_text("Unbalanced $x + y\n")
        bad_md2 = tmp / "bad2.md"; bad_md2.write_text("$$\nx=1\n")
        bad_md3 = tmp / "bad3.md"; bad_md3.write_text("> ```math\n> x=1\n> ```\n")
        t("md_unbalanced_single_dollar", lambda n: expect_fail(n, [py, "-B", str(SCRIPTS / "check_md.py"), str(bad_md1)]))
        t("md_unbalanced_double_dollar", lambda n: expect_fail(n, [py, "-B", str(SCRIPTS / "check_md.py"), str(bad_md2)]))
        t("md_blockquote_math", lambda n: expect_fail(n, [py, "-B", str(SCRIPTS / "check_md.py"), str(bad_md3)]))

        # Manifest tamper on temporary copy
        tcopy = tmp / "repo_copy"
        shutil.copytree(ROOT, tcopy, ignore=shutil.ignore_patterns(".git", "__pycache__"))
        (tcopy / "data" / "results_t3.json").write_text("{}\n")
        t("manifest_tampered_file", lambda n: expect_fail(n, [py, "-B", str(tcopy / "scripts" / "verify_manifest.py")], cwd=str(tcopy)))

    # 35-36: Extra check_md issue-body enforcement (wrong header count & nested ####)
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        bad_h3 = tmp / "h3.md"; bad_h3.write_text("### Problem\nfoo\n")
        bad_h4 = tmp / "h4.md"; bad_h4.write_text("#### Nested\nfoo\n")
        t("md_issue_wrong_h3_count", lambda n: expect_fail(n, [py, "-B", str(SCRIPTS / "check_md.py"), "--issue-body", str(bad_h3)]))
        t("md_issue_nested_h4", lambda n: expect_fail(n, [py, "-B", str(SCRIPTS / "check_md.py"), "--issue-body", str(bad_h4)]))

    print(f"TAMPER SUITE PASS: {len(passed)}/{len(passed)} adversarial tests rejected")
    return passed


if __name__ == "__main__":
    run_all()
