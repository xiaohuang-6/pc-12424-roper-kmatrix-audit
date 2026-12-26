# PC-12424 — Coupled $\pi N / \pi\pi N$ Roper Archive Audit & Exact Analytic Results

**Claim:** **partial result** for [PC-012424 · Roper resonance pole from coupled $\pi N$ and $\pi\pi N$ lattice QCD](https://openrsi.foundation/openrsi-physics/#commons/p/PC-012424).

This repository provides a complete forensic audit and portable ISO C++17 repair of the 48,000-row 4-shard benchmark archive (`archive/solve.cpp`, `archive/results_0..3.json.gz`), four rigorously proved and machine-verified theorems/bounds/primary-source catches (`proof.md`), and a deterministic `verify.sh` harness with `14/14` tamper rejections.

It does **not** solve the open frontier problem of extracting the Roper $N(1440)$ $S$-matrix pole from near-physical lattice QCD spectra using a coupled two- and three-body finite-volume quantization condition.

## Repository Contents

- `proof.md` — Complete proofs of Theorems 1–4, 48,000-row forensic comparison table, and honest open boundary.
- `src/solve_fixed.cpp` — Portable ISO C++17 solver (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`): global RHC branch cuts, exact degree-12/8/6 elimination polynomial, 80-bit `long double` Aberth–Ehrlich root finder, exact analytic Newton polish, residue & ghost classification, canceled-pole flag, full $2\times 2$ + elastic unitarity checks, and guarded CLI.
- `src/audit_archive_check.py` — Standalone forensic auditor reading `archive/results_0..3.json.gz`.
- `src/verify_theorems.py` — Exact SymPy algebraic proofs + 80-dps `mpmath` checks for Theorems 1–4.
- `src/check_combined.py` — Deterministic verifier combining `solve_fixed` outputs, archive audit, theorems, and special-case checks.
- `data/archive_manifest.json` — SHA-256 checksums of all archived files (compressed + decompressed).
- `data/literature_audit.json` — Verified primary-source data extracted directly from `arXiv:1901.00483`, `2212.02171`, `2504.00586`, `2509.24778`, and `2611.17139`.
- `archive/` — Original `solve.cpp`, `README.md`, `problem.json`, and lossless `gzip -9 -n` copies of `results_0..3.json`. (Scheduler script and raw HPC logs are omitted to avoid exposing cluster account/path metadata; original runs used 4 array tasks, 128 CPU cores/task, `OMP_NUM_THREADS=128`, `12,000` rows/task.)
- `verify.sh` — Deterministic verification runner (supports `--tamper`, `14/14` rejected).
- `check_output.txt` — Canonical `SUMMARY_JSON` output verified byte-identical across consecutive runs.
- `log.md` — Audit & iteration log documenting bugs caught and fixed.
- `trace/events.jsonl` — Compact structured AI trajectory log.

## Reproduce

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

Requires `g++` (C++17), Python 3, `sympy`, and `mpmath`. Zero external network access or HPC paths are needed.
