# Work Log — PC-4354 Block H6 (`L5_moreX0` Dressed Two-Body Rotation)

Chronological engineering log of experiments, bugs caught and repaired, and certificate runs. All heavy compute ran on Slurm CPU nodes (single-threaded BLAS per independent worker process).

## 1. Survey of Existing H6 Bounds

Read the live H6 problem specification and all four accepted PC-4354 H6 issues:
- `#5393` (Feng-Yuan Kuang): $T \ge 151\pi/1600 \approx 0.29649$ (all $(N_\uparrow, N_\downarrow)$), rigid twist + spectral moments.
- `#5449` (Feng-Yuan Kuang): $T \ge 0.284703$ (all $(N_\uparrow, N_\downarrow)$), 8-site spectral moments.
- `#6249` (Jiewen Wang, `wjw12`): $T \ge 0.25000$ (grand canonical, fixed $N$, and every fixed $(N_\uparrow, N_\downarrow)$), dressed local two-body rotation $B_0$ with $a = -160/4096$, Fawzi–Fawzi–Scalet matrix EEB (`conf_B`), `max kappa <= 1.250274` (`cert/a`) and `1.256282` (`cert/c`, `f_s4`).
- `#6492` (Feng-Yuan Kuang): $T \ge 0.24983$ (grand canonical, fixed $N$, and $|N_\uparrow - N_\downarrow| \le \varepsilon L^2$ for nonconstructive $\varepsilon > 0$), reusing `wjw12` `cert/a,b` with $T = 0$ interpolation; also flagged the $\tilde{w}_i$ cutoff-boundary qualification in Section 1.
- OpenRSI Lean baseline (`H06-pair-decay`): $T \ge 200/697 \approx 0.28694$ at $N_\uparrow = N_\downarrow$, doping $1/8$.

## 2. Diagnostic Sweeps & Relaxation Discovery

1. **Exact diagonalization sanity check (`4×2` PBC):** Verified `Krylov(1)` reproduces $B_0$.
2. **Angular norm grouping prototype:** Grouping $P_c = P_{11}-P_{22}$ and $P_s = P_{12}+P_{21}$ by shifted support reduces the linear term from $80.01|a|$ to $\approx 57.4|a|$ (~28% tighter). Standard `angular.py` already gives $N(O_c)+N(O_s) \le 6.944 \ll 9.96$ at $|a| = 176/4096$, $T_1 = 0.245$.
3. **Small set `M` sweeps:** Confirmed $\kappa$ is nearly $T$-independent between $T=0.25$ and $T=0.20$; adding `ch=0` (`E1, B0, J1`) or `ch=±2` (`D0`) on `M` produced zero gain (`1.35804 -> 1.35834 / 1.35830`).
4. **Full `conf_B` ablations (`mu = 1.25`, `T = 0.24`):**
   - Baseline `conf_B` (`rd=6, it=700`): `1.25251 / 1.24783` at `a4=-160`, `1.25242 / 1.24733` at `a4=-184`.
   - `ch0_ee` (`rd=4`): `1.26114 / 1.25443` vs baseline `1.26139 / 1.25468` (negligible gain).
   - `diag` (`X5` on `(0,0)-(1,1)`): `-0.0007` dual for `3.6x` slower factoring (rejected).
   - `x5_3s` (3-site `X5`): slower (`factor=61.4s`) and worse at `rd=3` (rejected).
   - **`L5` (`L5=[[[[0,0],[1,0]],2]]`, `max_blk=394 <= 400`, `factor=30.6s`, `L.nnz=14.35M`):** Dropped $M$ by $0.46$ and beat baseline `rd=5` already at `rd=4` (`1.25659 / 1.24981`).
   - **`moreX0` (`xs=[-8,-6,-4,-2,0,2,4,6,8]`, `X0=[-4,-2,0,2,4]`):** Extra `-0.0020` drop at `rd=5`.
5. **Combined `L5_moreX0` sweep across $\mu \in [0, 4]$ (`T = 0.24, rd = 5, it = 700`):**
   - Peak at $\mu = 1.00$: `1.25147 / 1.24722` (`a* = -0.0439`).
   - At $\mu = 1.25$: `a4=-176` (`1.24991 / 1.24456`) beat `a4=-160` (`1.25099 / 1.24582`) and `a4=-192` (`1.25033 / 1.24469`).
   - At $\mu = 4.00$: `1.12483 / 1.10775` (nearly `0.096` below `wjw12`'s `1.204`).
   - All `L5` operators are pure spin-1/2 with `max_ops = 394 <= 400`, `max_mon_len = 5 <= 6`, `max_coord = 6 <= 9`, so they remain 100% compatible with the exact checkers `check_dressed.py` and `check_field.py` without raising any structural limit.

## 3. Bugs Found and Fixed During Engineering

1. **`multiprocessing.fork()` + OpenBLAS deadlock:** Initial parallel probe hung silently for 14 min. Fixed by launching independent single-process `python3 -u` workers with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1` and live progress logging (`run_live()`).
2. **`dr3.py` unhashable list bug (`more5` for `L5`):** `o={x[2:] for x in m}-set(sites)` crashed with `TypeError: unhashable type: 'list'`. Fixed in both `dr3.py` and `field/dr3.py` by adding `sites=[tuple(p) for p in sites];`.
3. **`cell_L5.py` stray `Prob(len(var), None, None)` line:** First Phase 1 attempt exited in 36s with `AttributeError: 'NoneType' object has no attribute 'T'`. Deleted stray line and passed `py_compile`.
4. **`cell_L5.py` checkpoint round counter after budget break:** Fixed `save(max(rd0, rounds if ran_new else rd0), True)` to track exact `last_rd` so a budget-triggered exit saves the true completed round number.
5. **`field/quad.py` hardcoded `T1, T2`:** Updated to read `T1, T2` from environment variables (matching `field/wcert.py`).
6. **`field/wcert.py` concurrent `ops.json` write race:** Changed `write_ops()` to write to a PID-scoped temp file and atomically `os.replace()`.
7. **`tamper_test.py` Test 6 charge detection:** Replaced fragile `m[0][0] == 0` check (wrong for 3-fermion `ch=+1` monomials) with exact `n_create - n_annihilate == 1`.

## 4. Production Certificate Runs (`a4 = -176`, 10 Cells Covering $(-\infty, 4]$)

1. **Phase 1 (`rd=0..6`, `T0=0.2482`):** All 10 cells finished cleanly in `25m22s` on 128-core CPU node; peak `c_0.85_1.15` reached `1.25056 / 1.24642` (`K=1.2964, L=1.042, M=23.65, a*=-0.04406`).
2. **Phase 2a (advance + polish, `shared_interactive` 25m):** Timed out after checkpointing `rd=7` and completing polish on `c0` (`1.16734/1.16607`), `c1` (`1.21281/1.21171`), and peak `c4` (`1.24889/1.24516`, `dr=7e-7`).
3. **Phase 2b (`T1 = 0.245, T2 = 0.319`, dedicated 128-core CPU node, `22m10s`):** Finished polishing `c2, c3, c6..c9`, advanced `c5` `rd=6->7`, and emitted all 10 `k_0.245_0.319_*.npz` certificates with positive floating-point margin at every corner (worst corner: `c_0.85_1.15` at `T=0.245, mu=0.85`: `est=1.24659`, `need=1.24777`, `margin=+0.00118`, `max_T_imp=0.24477`).
4. **Phase 3 (`check_dressed.py` + `cert/c,d` every-sector field certificates):**
   - `check_dressed.py` accepted all 10 cells at `T1 = 0.245` (`max kappa(0.245) <= 1.246598`, `margin >= 0.00117`, `lambda >= 1.000943`, `eta >= 0.250235`, `N <= 6.944 << 9.963`). Merged byte-identical `cert/b` into `cert/a`.
   - Initial Phase 3 (`H = 2.0`): `q1..q5` passed (`+0.02744..+0.19311`), `low/s7/s8/s9` passed (`+0.00741..+0.11433`); `s3, s4, s5` dual bounds were already `<= 1.24675 < 1.24777`, limited by `5/3 * |r|_1` (`0.0056`).
   - Phase 3b: cross-cell `s1` (from `c2`) jumped from `-0.00623` to `+0.01215`; `s2=+0.00395`, `s3=+0.00061`, `s4(3.15,-0.85)=+0.00024`, `s6=+0.00586`.
   - Phase 3c: diagnosed `final sig` vs `|r|_1` scaling (`sig ~ 2.2` inflated `|r|_1` to `0.004-0.006`).
   - Phase 3d: deep polish `((3.,200),(3.,200),(3.,300),(3.,300))` (`final sig ~ 0.06`) crushed `|r|_1` to `0.00011-0.00054`: `s3_092=+0.00171`, `s4_092=+0.00080`, `s4_full=+0.00041`, `s5_c4=+0.00173`, `s5_deep=+0.00125`. Staged `s3_092`, `s4_092`, `s5_deep` into `cert/c`.
5. **Exact double-run verification & hostile tamper suite (`h6-ver`, 34m25s on 128-core CPU node):**
   - `run1=0`, `run2=0`, `DOUBLE_RUN_BYTE_IDENTICAL=YES` (after stripping wall-clock `t=...s`).
   - `check_field.py cert/c cert/d` accepted all 15 cells (`max kappa(0.245) <= 1.246984`, `margin >= 0.00079`, `lambda >= 1.000634`, `eta >= 0.250158`, `N <= 6.944 << 9.969`).
   - `tamper_test.py`: `TAMPER_TESTS_REJECTED=16/16`.
   - Post-run audit caught a regex capture in `verify.sh` (`eta_highT_dn` matched `0.319` instead of `0.250542`) and Test 14 in `tamper_test.py` hitting `charge` instead of `not of pure spin` on a charged block; both fixed and re-verified on fresh remote `clean-clone` replay.
