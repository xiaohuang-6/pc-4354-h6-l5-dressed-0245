#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

DRESSED_DIRS=(cert/a)
if [ -d cert/b ]; then DRESSED_DIRS+=(cert/b); fi
OUT_D="$(python3 -B check_dressed.py "${DRESSED_DIRS[@]}")"
echo "=== check_dressed.py ${DRESSED_DIRS[*]} ==="
echo "$OUT_D"

OUT_F="$(python3 -B check_field.py cert/c cert/d)"
echo ""
echo "=== check_field.py cert/c cert/d ==="
echo "$OUT_F"

python3 -B - "$OUT_D" "$OUT_F" <<'PY'
import json, re, sys
out_d, out_f = sys.argv[1], sys.argv[2]

def parse(txt, kind):
    k_vals = []
    a_val = None
    t1 = t2 = None
    max_res = 0.0
    n_files = 0
    for line in txt.splitlines():
        if "kappa <= " in line:
            n_files += 1
            m_t = re.search(r"T \[([0-9.eE+-]+),([0-9.eE+-]+)\]", line)
            if m_t:
                t1, t2 = m_t.group(1), m_t.group(2)
            m_a = re.search(r"a = (-?\d+)/4096", line)
            if m_a:
                a_val = f"{m_a.group(1)}/4096"
            m_k = re.search(r"kappa <= ([0-9.eE+ -]+?) residual ([0-9.eE+-]+)", line)
            if m_k:
                k_vals.extend(float(x) for x in m_k.group(1).split())
                max_res = max(max_res, float(m_k.group(2)))
    m_ang = re.search(r"angular part: N <= ([0-9.]+) for \|a\| = (\d+)/4096, allowed ([0-9.]+)", txt)
    m_acc = re.search(r"lambda >= ([0-9.]+); decay exponent at least lambda/4 >= ([0-9.]+)", txt)
    m_hi = re.search(r"for T >= 0\.319.*>= ([0-9.]+)", txt)
    assert m_acc and m_ang and m_hi, f"missing verdict in {kind}"
    return {
        f"{kind}_files": n_files,
        f"{kind}_T1": t1,
        f"{kind}_T2": t2,
        f"{kind}_a": a_val,
        f"{kind}_max_kappa_up": f"{max(k_vals):.6f}",
        f"{kind}_max_residual": f"{max_res:.1e}",
        f"{kind}_angular_N_up": m_ang.group(1),
        f"{kind}_angular_allowed_dn": m_ang.group(3),
        f"{kind}_lambda_dn": m_acc.group(1),
        f"{kind}_eta_strip_dn": m_acc.group(2),
        f"{kind}_eta_highT_dn": m_hi.group(1),
    }

s = {
    "problem": "PC-004354",
    "block": "H6",
    "U": 8,
    "ensemble_scope": "grand_canonical,grand_canonical_field,fixed_N,every_sector_Nup_Ndown",
}
s.update(parse(out_d, "dressed"))
s.update(parse(out_f, "field"))
print("")
print("SUMMARY_JSON: " + json.dumps(s, sort_keys=True))
PY
