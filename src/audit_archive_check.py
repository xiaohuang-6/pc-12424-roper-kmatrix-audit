#!/usr/bin/env python3
"""Standalone archive audit checker for PC-12424 (reads repo/archive/results_0..3.json.gz)."""
import cmath
import gzip
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent.parent


def main():
    arch = ROOT / "archive"
    total_rows = 0
    total_roots = 0
    branch_counts = {}
    sheet_counts = {}
    im_pos = 0
    im_neg = 0
    im_real = 0
    conj_pairs = 0
    unpaired = 0
    mismatch_rows = 0
    s1_complex_rows = 0
    s1_real_rows = 0
    max_unit_err = 0.0
    max_arch_res = 0.0
    max_arch_absz = 0.0
    min_det0 = float("inf")
    iv_rows = 0
    a0_rows = 0
    a0_c2_neg = 0
    roots_near_m = 0
    roots_per_row = {}

    for task in range(4):
        with gzip.open(arch / f"results_{task}.json.gz", "rt", encoding="utf-8") as f:
            data = json.load(f)
        assert data["pc"] == 12424
        rows = data["rows"]
        assert len(rows) == 12000
        for idx, row in enumerate(rows):
            total_rows += 1
            m, d, g1, g2, c1, c2, x, l = row["model"]
            assert l == 1 and abs(d - 0.35) < 1e-12
            expected_a = (idx % 40) / 39.0
            assert abs(row["a"] - expected_a) < 1e-9
            assert abs(g2 - 0.8 * expected_a) < 1e-9
            if idx % 40 == 0:
                a0_rows += 1
                assert g2 == 0.0
                if c2 < 0:
                    a0_c2_neg += 1
            det0 = m * (1.0 + c2 * (d ** 0.5)) + g2 * g2 * (d ** 0.5)
            min_det0 = min(min_det0, det0)
            if c1 * c2 - x * x > 0.0:
                iv_rows += 1
            max_unit_err = max(max_unit_err, row["unit_err"])

            roots = row["roots"]
            total_roots += len(roots)
            roots_per_row[len(roots)] = roots_per_row.get(len(roots), 0) + 1
            pts = []
            has_mm = False
            has_s1c = False
            has_s1r = False
            for s, t, re_z, im_z, res in roots:
                z = complex(re_z, im_z)
                max_arch_res = max(max_arch_res, res)
                max_arch_absz = max(max_arch_absz, abs(z))
                if abs(z - m) < 1e-4:
                    roots_near_m += 1
                br = f"({s},{t})"
                branch_counts[br] = branch_counts.get(br, 0) + 1
                if abs(im_z) < 1e-10:
                    im_real += 1
                elif im_z > 0:
                    im_pos += 1
                else:
                    im_neg += 1
                k1 = s * cmath.sqrt(z)
                k2 = t * cmath.sqrt(z - d)
                sg1 = "+" if k1.imag >= 0 else "-"
                sg2 = "+" if k2.imag >= 0 else "-"
                sh = sg1 + sg2
                sheet_counts[sh] = sheet_counts.get(sh, 0) + 1
                if (sg1 == "+") != (s > 0) or (sg2 == "+") != (t > 0):
                    has_mm = True
                if sh == "++":
                    if abs(im_z) < 1e-9:
                        has_s1r = True
                    else:
                        has_s1c = True
                pts.append((s, t, z))
            if has_mm:
                mismatch_rows += 1
            if has_s1c:
                s1_complex_rows += 1
            if has_s1r:
                s1_real_rows += 1

            used = set()
            for i1 in range(len(pts)):
                if i1 in used:
                    continue
                s1, t1, z1 = pts[i1]
                if abs(z1.imag) < 1e-9:
                    used.add(i1)
                    continue
                ok = False
                for i2 in range(i1 + 1, len(pts)):
                    if i2 in used:
                        continue
                    s2, t2, z2 = pts[i2]
                    if s2 == -s1 and t2 == -t1 and abs(z2 - z1.conjugate()) < 1e-6:
                        used.add(i1)
                        used.add(i2)
                        conj_pairs += 1
                        ok = True
                        break
                if not ok:
                    unpaired += 1

    out = {
        "arch_rows": total_rows,
        "arch_total_roots": total_roots,
        "arch_roots_per_row": {str(k): roots_per_row[k] for k in sorted(roots_per_row)},
        "arch_branch_counts": {k: branch_counts[k] for k in sorted(branch_counts)},
        "arch_sheet_counts": {k: sheet_counts[k] for k in sorted(sheet_counts)},
        "arch_im_pos": im_pos,
        "arch_im_neg": im_neg,
        "arch_im_real": im_real,
        "arch_conj_pairs": conj_pairs,
        "arch_unpaired_roots": unpaired,
        "arch_sheet_label_mismatch_rows": mismatch_rows,
        "arch_s1_complex_rows": s1_complex_rows,
        "arch_s1_real_rows": s1_real_rows,
        "arch_roots_near_m": roots_near_m,
        "arch_max_unit_err": f"{max_unit_err:.3e}",
        "arch_max_res": f"{max_arch_res:.3e}",
        "arch_max_absz": f"{max_arch_absz:.6f}",
        "arch_min_det0": f"{min_det0:.6f}",
        "arch_iv_guaranteed_rows": iv_rows,
        "arch_a0_rows": a0_rows,
        "arch_a0_c2_neg": a0_c2_neg,
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
