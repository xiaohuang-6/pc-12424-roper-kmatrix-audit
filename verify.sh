#!/usr/bin/env bash
set -euo pipefail

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

run_once() {
    local target="$1"
    local seq_mode="${2:-0}"
    local work
    work="$(mktemp -d)"
    trap 'rm -rf "$work"; trap - RETURN' RETURN
    g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -o "$work/solve_fixed" "$target/src/solve_fixed.cpp"
    if [[ "$seq_mode" == "1" ]]; then
        for t in 0 1 2 3; do
            "$work/solve_fixed" --batch 12424 "$t" 12000 "$work/batch_${t}.json" --replay
        done
    else
        local pids=()
        for t in 0 1 2 3; do
            "$work/solve_fixed" --batch 12424 "$t" 12000 "$work/batch_${t}.json" --replay &
            pids+=($!)
        done
        local rc=0
        for pid in "${pids[@]}"; do
            wait "$pid" || rc=1
        done
        if [[ "$rc" -ne 0 ]]; then
            return 1
        fi
    fi
    (cd "$target" && python3 "$target/src/check_combined.py" --binary "$work/solve_fixed" --batch-dir "$work")
}

if [[ "${1:-}" == "--tamper" ]]; then
    total=14
    sdir="$(mktemp -d)"
    trap 'rm -rf "$sdir"' EXIT
    check_reject() {
        local idx="$1"
        local name="$2"
        local fn="$3"
        local copy
        copy="$(mktemp -d)"
        cp -a "$REPO_DIR/." "$copy/"
        "$fn" "$copy"
        if run_once "$copy" 1 >/dev/null 2>&1; then
            echo "FAIL:$name" > "$sdir/$idx"
        else
            echo "PASS:$name" > "$sdir/$idx"
        fi
        rm -rf "$copy"
    }

    t1()  { python3 -c "p='$1/archive/results_0.json.gz'; b=bytearray(open(p,'rb').read()); b[100]^=1; open(p,'wb').write(b)"; }
    t2()  { printf '\n// tamper\n' >> "$1/archive/solve.cpp"; }
    t3()  { python3 -c "import json; p='$1/data/archive_manifest.json'; d=json.load(open(p)); d['files']['results_0.json.gz']['uncompressed_sha256']='0'*64; json.dump(d,open(p,'w'))"; }
    t4()  { python3 -c "p='$1/src/solve_fixed.cpp'; s=open(p).read().replace('if (w.imag() < 0.0L || (w.imag() == 0.0L && w.real() < 0.0L))', 'if (false)'); assert s!=open(p).read(); open(p,'w').write(s)"; }
    t5()  { python3 -c "p='$1/src/solve_fixed.cpp'; s=open(p).read().replace('f = lp.A + lp.B * a + lp.C * b - lp.D * a * b;', 'f = lp.A + lp.B * a + lp.C * b + lp.D * a * b;'); assert s!=open(p).read(); open(p,'w').write(s)"; }
    t6()  { python3 -c "p='$1/src/solve_fixed.cpp'; s=open(p).read().replace('-4.0L', '4.0L'); assert s!=open(p).read(); open(p,'w').write(s)"; }
    t7()  { python3 -c "p='$1/src/solve_fixed.cpp'; s=open(p).read().replace('for (int i = 0; i < n; ++i)', 'for (int i = 0; i < n - 10; ++i)'); assert s!=open(p).read(); open(p,'w').write(s)"; }
    t8()  { python3 -c "p='$1/src/solve_fixed.cpp'; s=open(p).read().replace('bool trivially_canceled = (std::abs(p.g1) == 0.0 && std::abs(p.g2) == 0.0);', 'bool trivially_canceled = false;'); assert s!=open(p).read(); open(p,'w').write(s)"; }
    t9()  { python3 -c "import json; p='$1/data/literature_audit.json'; d=json.load(open(p)); d['sources_inspected'][4]['table2_fits'][0]['sR_neg_im']=76; json.dump(d,open(p,'w'))"; }
    t10() { python3 -c "import json; p='$1/data/literature_audit.json'; d=json.load(open(p)); d['sources_inspected'][4]['reported_ua']['sR_neg_im_sys_plus']=8; d['sources_inspected'][4]['reported_ua']['sR_neg_im_sys_minus']=-7; json.dump(d,open(p,'w'))"; }
    t11() { python3 -c "import json; p='$1/data/literature_audit.json'; d=json.load(open(p)); d['sources_inspected'][3]['heavy_pion_params']['M_N_MeV']=1105; json.dump(d,open(p,'w'))"; }
    t12() { python3 -c "p='$1/src/verify_theorems.py'; s=open(p).read().replace('A * D + B * C - E**2', 'A * D + B * C + E**2'); assert s!=open(p).read(); open(p,'w').write(s)"; }
    t13() { python3 -c "p='$1/src/verify_theorems.py'; s=open(p).read().replace('assert mp.re(res_analytic) > 0', 'assert mp.re(res_analytic) < 0'); assert s!=open(p).read(); open(p,'w').write(s)"; }
    t14() { python3 -c "p='$1/src/verify_theorems.py'; s=open(p).read().replace('        MN**2 + 2 * Mpi**2,', '        MN**2 - 2 * Mpi**2,', 1); assert s!=open(p).read(); open(p,'w').write(s)"; }

    # Run in deterministic waves of 4 (<=4 CPU cores total, fast inside Slurm allocations)
    check_reject 01 "t01_corrupt_results0_gz" t1 &
    check_reject 02 "t02_corrupt_archive_solve_cpp" t2 &
    check_reject 03 "t03_corrupt_manifest_sha" t3 &
    check_reject 04 "t04_principal_sqrt_branch_bug" t4 &
    wait
    check_reject 05 "t05_cleared_det_D_sign_bug" t5 &
    check_reject 06 "t06_elim_poly_sign_bug" t6 &
    check_reject 07 "t07_truncated_batch_loop" t7 &
    check_reject 08 "t08_disable_canceled_pole_flag" t8 &
    wait
    check_reject 09 "t09_corrupt_2611_table2_value" t9 &
    check_reject 10 "t10_mask_2611_im_sign_swap" t10 &
    check_reject 11 "t11_corrupt_2509_MN_mass" t11 &
    check_reject 12 "t12_break_thm1_perfect_square" t12 &
    wait
    check_reject 13 "t13_flip_thm2_ghost_residue_sign" t13 &
    check_reject 14 "t14_break_thm3_ucut_ordering" t14 &
    wait

    pass=0
    for idx in 01 02 03 04 05 06 07 08 09 10 11 12 13 14; do
        line="$(cat "$sdir/$idx")"
        if [[ "$line" == PASS:* ]]; then
            pass=$((pass + 1))
            echo "TAMPER_PASS [$pass/$total]: ${line#PASS:} rejected"
        else
            echo "TAMPER_FAIL: ${line#FAIL:} was NOT rejected"
            exit 1
        fi
    done
    echo "TAMPER_TESTS_REJECTED=$pass/$total"
    exit 0
fi

if [[ $# -ne 0 ]]; then
    echo "Usage: bash verify.sh [--tamper]" >&2
    exit 2
fi

run_once "$REPO_DIR"
