# PC-844: Three Certified, Strictly Positive Solitary Waves ($\eta_1, \eta_2, \eta_3$) in an Uncompressed Hertzian Granular Dimer Chain

Clean-room computer-assisted proofs and structural analysis for [Physics Commons PC-844](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000844/), building on accepted submissions [#731](https://github.com/OpenRSI-Foundation/physics-commons/issues/731) (confirmed in [#1991](https://github.com/OpenRSI-Foundation/physics-commons/issues/1991)) and [#6072](https://github.com/OpenRSI-Foundation/physics-commons/issues/6072).

## Summary of Certified Results

- **Theorem 1 (Strict contact positivity / zero bead separation for all time):** Rigorous 80-dps `python-flint` Arb tail Banach-contraction proof between explicit doubly-exponential barriers proves $u^*(t) > 0$ for **all** $t \in \mathbb{R}$ (and $u^{*\prime\prime}(t) > 0$ for all $|t| \ge z_0$) for all three certified waves, directly resolving the open question of #731 for its exact $\eta_1$ witness (distance $\|u_0^{\mathrm{ours}} - u_0^{(731)}\|_w = 9.004\times 10^{-14}$, $|r_0^{\mathrm{ours}} - r_0^{(731)}|/4 = 1.443\times 10^{-15}$).
- **Theorem 2 (Three distinct certified mass ratios):** Exact Python integer/`Fraction` contraction certificates verify existence and local uniqueness for:
  - $\eta_1 \in (0.3428457811494287,\; 0.3428457811503692)$ — matches #731/#1991
  - $\eta_2 \in (0.1547515138837117,\; 0.1547515138858671)$ — **new**
  - $\eta_3 \in (0.0901277691363307,\; 0.0901277691424230)$ — **new**
  addressing #6072's open question on existence at further mass ratios.
- **Theorem 3 (Exact structural, scaling, and binary-collision laws):** SymPy 1.14.0 + 80-dps Arb verification of homogeneous speed scaling ($\mathcal{E}/P^2$ invariant), virial ratio $\mathcal{E}_{\mathrm{kin}}/\mathcal{E}_{\mathrm{pot}} = 5/4$, force-center offset $c_1 - c_0 = (1-\eta)/(1+\eta)$, formal double-exponential tail ansatz ($u(-z)/u(z) \sim r^{2/5}$), operator norms ($2/(\ln 2)^2 < 4.17$), and exact 2-hit elastic binary-collision root $\sqrt{5} - 2$.
- **Dynamic primary-source audit (`scripts/audit_literature.py`, `data/audit_report.json`):** `12` `checked_by_calculation` entries (`2` flagged dynamically: `AUD-07` printed typo in `arXiv:2408.15837v1` p. 3 Eq. (4) and `AUD-08` catalogue staleness on PC-844's `Last checked 2026-12-04` date) and `10` `manual_reading_only` entries across 8 downloaded arXiv PDFs (external, not redistributed) and 8 Crossref-verified DOIs.

## Reproduction

Requirements: Python 3.13 (`sympy`, `python-flint`), `g++` with C++17 support.

```bash
./verify.sh
```

`verify.sh` runs all seven gates deterministically:
1. `scripts/prove_t3_structure.py` (SymPy + 80-dps Arb)
2. `scripts/verify_certificate.py` on `eta1`, `eta2`, `eta3` (exact integers/`Fraction`s + 80-dps Arb strict positivity) and byte-exact comparison with `data/res_*.json` and `data/certs_summary.json`
3. Zero-warning ISO C++17 cross-check (`g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp`)
4. `scripts/audit_literature.py --certs-summary data/certs_summary.json`
5. `scripts/tamper_tests.py` (`36/36` adversarial tamper tests, including `-O` and `PYTHONOPTIMIZE=1` refused with literal `exit 2`)
6. `scripts/check_md.py README.md proof.md log.md`
7. `scripts/verify_manifest.py` (SHA-256 manifest, `PYC_COUNT=0`, `PDF_TEX_COUNT=0`, `LEAK_HITS=0`)

## Repository Layout

- `proof.md` — full analytical proof and tables
- `log.md` — chronological work log including caught bugs
- `verify.sh` — end-to-end deterministic verification pipeline
- `manifest.json` — SHA-256 integrity manifest
- `scripts/` — `verify_certificate.py`, `prove_t3_structure.py`, `audit_literature.py`, `tamper_tests.py`, `check_md.py`, `verify_manifest.py`
- `cpp/crosscheck.cpp` — independent zero-dependency ISO C++17 cross-check
- `data/` — clean-room Bernstein certificates (`profile_eta*.json`, `inverse_eta*.json`), verified outputs (`res_eta*.json`, `certs_summary.json`, `results_t3.json`, `audit_report.json`), and `certs_config.json`
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log
- `LICENSE` — Apache-2.0 for code, CC BY 4.0 for written proofs and derived data
