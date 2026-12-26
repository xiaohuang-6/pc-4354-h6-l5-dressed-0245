#!/usr/bin/env python3
"""Hostile tamper test suite for check_dressed.py and check_field.py.

Copies lightweight symlinked views of cert/a, cert/b, cert/c, cert/d into a temp dir,
applies 16 targeted corruptions covering algebra, symmetry, cover, quadrature,
rounding/dtype, and certificate-identity invariants, and asserts EVERY tampered
input is rejected (nonzero exit code + REJECTED verdict).

Usage: python3 tamper_test.py [REPO_ROOT]
"""
import concurrent.futures, json, os, shutil, subprocess, sys, tempfile, numpy as np

def run_chk(checker, dirs):
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    r = subprocess.run([sys.executable, checker] + dirs, capture_output=True, text=True, env=env)
    return r.returncode, r.stdout + r.stderr

def link_dir(src, dst):
    os.makedirs(dst, exist_ok=True)
    for fn in os.listdir(src):
        os.symlink(os.path.join(src, fn), os.path.join(dst, fn))

def replace_npz(path, mutate):
    d = dict(np.load(path, allow_pickle=False))
    os.unlink(path)
    mutate(d)
    np.savez_compressed(path, **d)

def replace_json(path, mutate):
    d = json.load(open(path))
    os.unlink(path)
    mutate(d)
    json.dump(d, open(path, "w"))

def main():
    root = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__)))
    cd = os.path.join(root, "check_dressed.py")
    cf = os.path.join(root, "check_field.py")
    ca_src = os.path.join(root, "cert", "a")
    cb_src = os.path.join(root, "cert", "b")
    cc_src = os.path.join(root, "cert", "c")
    cd_src = os.path.join(root, "cert", "d")

    # Identify smallest finite cell in cert/a and the -inf cell in cert/b (or cert/a if single dir)
    a_files = sorted(f for f in os.listdir(ca_src) if f.startswith("k_") and f.endswith(".npz"))
    b_files = sorted(f for f in os.listdir(cb_src) if f.startswith("k_") and f.endswith(".npz")) if os.path.isdir(cb_src) else []
    low_src = cb_src if b_files else ca_src
    low_file = b_files[0] if b_files else next(f for f in a_files if "_-99_" in f)
    mid_file = next(f for f in a_files if "_-99_" not in f)

    c_files = sorted(f for f in os.listdir(cc_src) if f.startswith("f_") and f.endswith(".npz"))
    d_files = sorted(f for f in os.listdir(cd_src) if f.startswith("f_") and f.endswith(".npz"))
    flow_src = cc_src if "f_low.npz" in c_files else cd_src
    fq_src = cd_src
    fq_file = next(f for f in d_files if f.startswith("f_q"))

    # Use minimal test fixtures where possible: only run full check on cover/fast tests,
    # and run single-folder tests on a minimal 1-file symlinked dir for low_file!
    def link_one(src, dst, keep_fn):
        os.makedirs(dst, exist_ok=True)
        for fn in ("ops.json", keep_fn):
            os.symlink(os.path.join(src, fn), os.path.join(dst, fn))

    def t_a_amax(tmp):
        db = os.path.join(tmp, "b"); link_one(low_src, db, low_file)
        replace_npz(os.path.join(db, low_file), lambda d: d.__setitem__("a", np.array(-201, dtype=np.int64)))
        return [db]

    # Build tests list (use link_one for single-cell dressed mutations so they run independently & fast!)
    tests = []

    def add(name, checker, fn):
        tests.append((name, checker, fn))

    # 1. Mismatched amplitude a across cells (fast: fails right after loading)
    def t_bad_a(tmp):
        da = os.path.join(tmp, "a")
        link_dir(ca_src, da)
        target_dir = da
        if os.path.isdir(cb_src) and b_files:
            db = os.path.join(tmp, "b"); link_dir(cb_src, db); target_dir = db; dirs = [da, db]
        else:
            dirs = [da]
        replace_npz(os.path.join(target_dir, low_file), lambda d: d.__setitem__("a", np.array(int(d["a"]) - 1, dtype=np.int64)))
        return dirs
    add("dressed_mismatched_a", cd, t_bad_a)

    # 2. |a| > AMAX (200)
    add("dressed_a_over_amax", cd, t_a_amax)

    # 3. Zeroed square factor R0_0 (breaks identity => kappa explodes / NO COMPLETE COVER)
    def t_zero_R(tmp):
        db = os.path.join(tmp, "b"); link_one(low_src, db, low_file)
        replace_npz(os.path.join(db, low_file), lambda d: d.__setitem__("R0_0", np.zeros_like(d["R0_0"])))
        return [db]
    add("dressed_zeroed_R0_0", cd, t_zero_R)

    # 4. Drop one finite cell in cert/a (creates gap in mu cover)
    def t_drop_cell(tmp):
        da = os.path.join(tmp, "a"); link_dir(ca_src, da)
        os.unlink(os.path.join(da, mid_file))
        if os.path.isdir(cb_src) and b_files:
            db = os.path.join(tmp, "b"); link_dir(cb_src, db); return [da, db]
        return [da]
    add("dressed_cover_gap", cd, t_drop_cell)

    # 5. NaN in cell array
    def t_nan_cell(tmp):
        db = os.path.join(tmp, "b"); link_one(low_src, db, low_file)
        def mut(d):
            c = d["cell"].astype(float); c[0] = float("nan"); d["cell"] = c
        replace_npz(os.path.join(db, low_file), mut)
        return [db]
    add("dressed_nan_cell", cd, t_nan_cell)

    # 6. Wrong charge ch=-1 operator used in -infinity cell
    def t_wrong_ch_low(tmp):
        db = os.path.join(tmp, "b"); link_one(low_src, db, low_file)
        ops = json.load(open(os.path.join(db, "ops.json")))
        def op_dq(b):
            m = b["ops"][0][0][1]
            return sum(1 for o in m if o[0] == 0) - sum(1 for o in m if o[0] == 1)
        bad_idx = next((i for i, b in enumerate(ops["blocks"]) if b["kind"] == "eeb" and op_dq(b) == 1), None)
        assert bad_idx is not None, "no ch=-1 eeb block found"
        def mut(d):
            eb = d["eblocks"].copy(); eb[0, 0] = bad_idx; d["eblocks"] = eb
        replace_npz(os.path.join(db, low_file), mut)
        return [db]
    add("dressed_wrong_ch_low", cd, t_wrong_ch_low)

    # 7. Monomial with len > 6 in ops.json
    def t_op_len7(tmp):
        db = os.path.join(tmp, "b"); link_one(low_src, db, low_file)
        def mut(o):
            o["blocks"][0]["ops"][0][0][1] = [[0,0,0,0],[0,0,1,0],[0,0,2,0],[0,1,0,0],[1,0,0,0],[1,0,1,0],[1,1,0,0]]
        replace_json(os.path.join(db, "ops.json"), mut)
        return [db]
    add("dressed_op_len_gt_6", cd, t_op_len7)

    # 8. Wrong Hubbard U in ops.json
    def t_bad_U(tmp):
        db = os.path.join(tmp, "b"); link_one(low_src, db, low_file)
        replace_json(os.path.join(db, "ops.json"), lambda o: o.__setitem__("U", 6))
        return [db]
    add("dressed_wrong_U", cd, t_bad_U)

    # 9. Invalid D4 subgroup in ops.json
    def t_bad_D4(tmp):
        db = os.path.join(tmp, "b"); link_one(low_src, db, low_file)
        replace_json(os.path.join(db, "ops.json"), lambda o: o["blocks"][0].__setitem__("H", [[0, 1], [4, 1], [1, 1]]))
        return [db]
    add("dressed_bad_D4_group", cd, t_bad_D4)

    # 10. Perturbed E0 vector
    def t_mut_E0(tmp):
        db = os.path.join(tmp, "b"); link_one(low_src, db, low_file)
        def mut(d):
            e = d["E0"].copy(); e[0, 0, 0] += (1 << 34); d["E0"] = e
        replace_npz(os.path.join(db, low_file), mut)
        return [db]
    add("dressed_mutated_E0", cd, t_mut_E0)

    # 11. Perturbed stationary multiplier lam0
    def t_mut_lam(tmp):
        db = os.path.join(tmp, "b"); link_one(low_src, db, low_file)
        def mut(d):
            l = d["lam0"].copy(); l[0] += (1 << 34); d["lam0"] = l
        replace_npz(os.path.join(db, low_file), mut)
        return [db]
    add("dressed_mutated_lam0", cd, t_mut_lam)

    # 12. Mutated energy-entropy shift x4
    def t_bad_x4(tmp):
        db = os.path.join(tmp, "b"); link_one(low_src, db, low_file)
        def mut(d):
            eb = d["eblocks"].copy(); eb[0, 1] += 16; d["eblocks"] = eb
        replace_npz(os.path.join(db, low_file), mut)
        return [db]
    add("dressed_mutated_x4", cd, t_bad_x4)

    # 13. Field checker: invalid unbounded direction for ch=+1 block in f_low
    def t_field_unb(tmp):
        dd = os.path.join(tmp, "d"); link_one(flow_src, dd, "f_low.npz")
        replace_npz(os.path.join(dd, "f_low.npz"), lambda d: d.__setitem__("unbounded", np.array([1, 2], dtype=np.int64)))
        return [dd]
    add("field_wrong_unbounded_dir", cf, t_field_unb)

    # 14. Field checker: spin-contaminated operator in ops.json
    def t_field_spin(tmp):
        dd = os.path.join(tmp, "d"); link_one(fq_src, dd, fq_file)
        def mut(o):
            for b in o["blocks"]:
                if b["kind"] == "sos" and b["name"] == "n0":
                    b["ops"][0] = [[1, [[0, 0, 0, 0], [1, 0, 0, 0]]], [-1, [[0, 1, 0, 0], [1, 1, 0, 0]]]]
                    break
        replace_json(os.path.join(dd, "ops.json"), mut)
        return [dd]
    add("field_spin_contaminated_op", cf, t_field_spin)

    # 15. Field checker: missing quadrant creates uncovered area
    def t_field_gap(tmp):
        dc, dd = os.path.join(tmp, "c"), os.path.join(tmp, "d")
        link_dir(cc_src, dc); link_dir(cd_src, dd)
        os.unlink(os.path.join(dd, fq_file))
        return [dc, dd]
    add("field_cover_gap", cf, t_field_gap)

    # 16. Field checker: T2 lowered below 0.319
    def t_field_T2(tmp):
        dd = os.path.join(tmp, "d"); link_one(fq_src, dd, fq_file)
        def mut(d):
            s = d["strip"].astype(float); s[1] = 0.318; d["strip"] = s
        replace_npz(os.path.join(dd, fq_file), mut)
        return [dd]
    add("field_T2_below_0319", cf, t_field_T2)

    workers = int(os.environ.get("TAMPER_WORKERS", "16"))
    def run_one(item):
        idx, (name, checker, fn) = item
        with tempfile.TemporaryDirectory(prefix="h6_tamper_") as tmp:
            dirs = fn(tmp)
            rc, out = run_chk(checker, dirs)
            ok = (rc != 0) and ("REJECTED:" in out)
            line = next((l for l in out.splitlines() if "REJECTED:" in l), out.strip().splitlines()[-1] if out.strip() else "")
            return idx, name, ok, rc, line

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(run_one, enumerate(tests, 1)):
            results.append(res)
    passed = 0
    for idx, name, ok, rc, line in results:
        status = "PASS" if ok else "FAIL"
        print(f"[{status}] {idx:2d}. {name}: rc={rc} | {line}")
        if ok:
            passed += 1
    print(f"TAMPER_TESTS_REJECTED={passed}/{len(tests)}")
    sys.exit(0 if passed == len(tests) else 1)

if __name__ == "__main__":
    main()
