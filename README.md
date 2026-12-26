# PC-4354 (H6): Decay of d-wave pair correlations in the 2D Hubbard model at $U = 8$ for $T \ge 0.245$

Self-contained proof and exact integer/rational certificates proving that for the repulsive square-lattice Hubbard model ($t = 1$, $U = 8$, even $L \times L$ torus) at every temperature $T \ge 0.245$, d-wave pair correlations decay at least as fast as $(1 + |i - j|)^{-\eta}$ with $\eta > 1/4$, uniformly in $L$ and in the chemical potentials / particle numbers:
- **grand canonical** (all real $\mu$),
- **grand canonical with a Zeeman field** (all real $\mu_\uparrow, \mu_\downarrow$),
- **fixed total particle number $N$** (all $0 \le N \le 2L^2$), and
- **every fixed spin sector $(N_\uparrow, N_\downarrow)$** (all $0 \le N_\uparrow, N_\downarrow \le L^2$).

## Comparison with all prior accepted PC-4354 H6 solutions

| Submission | Lower threshold $T^*$ | Ensemble scope | Method |
|---|---|---|---|
| Lean baseline (`H06-pair-decay`) | $200/697 \approx 0.28694$ | $N_\uparrow = N_\downarrow$, doping $1/8$ | Rigid twist (Lean 4) |
| Issue `#5393` (Feng-Yuan Kuang) | $151\pi/1600 \approx 0.29649$ | Every $(N_\uparrow, N_\downarrow)$ | Rigid twist + spectral moments |
| Issue `#5449` (Feng-Yuan Kuang) | $0.284703$ | Every $(N_\uparrow, N_\downarrow)$ | Rigid twist + 8-site moments |
| Issue `#6249` (Jiewen Wang, `wjw12`) | $0.25000$ | GC, GC+field, fixed $N$, every $(N_\uparrow, N_\downarrow)$ | Dressed $B_0$ ($a = -160/4096$), matrix EEB (`conf_B`) |
| Issue `#6492` (Feng-Yuan Kuang) | $0.24983$ | GC, fixed $N$, $|N_\uparrow - N_\downarrow| \le \varepsilon L^2$ ($\varepsilon$ nonconstructive) | $T = 0$ interpolation on `#6249` `cert/a,b` |
| **This repository** | **$0.24500$** | **GC, GC+field, fixed $N$, every $(N_\uparrow, N_\downarrow)$** | **Dressed $B_0$ ($a = -176/4096$), `L5_moreX0` matrix EEB** |

This lowers $T^*$ by **`0.00483`** below `#6492` (**28× larger improvement** than `#6492` over `#6249`) and **`0.00500`** below `#6249`, while retaining full coverage of every fixed $(N_\uparrow, N_\downarrow)$ sector (not merely $|N_\uparrow - N_\downarrow| \le \varepsilon L^2$).

## Exact verification summary

- `cert/a` (`check_dressed.py`, 10 cells covering $(-\infty, 4]$, $a = -176/4096$): `max kappa <= 1.246598 < 1.24777`, `margin >= 0.00117`, angular `N <= 6.944 << 9.963`, `lambda >= 1.000943`, `eta >= 0.250235` ($T \in [0.245, 0.319]$) and `>= 0.250542` ($T \ge 0.319$).
- `cert/c` + `cert/d` (`check_field.py`, 10 strip/low cells + 5 quadrants covering all $(\mu_\uparrow, \mu_\downarrow) \in \mathbb{R}^2$): `max kappa(T=0.245) <= 1.246984 < 1.24777`, `margin >= 0.00079`, angular `N <= 6.944 << 9.969`, `lambda >= 1.000634`, `eta >= 0.250158` ($T \in [0.245, 0.319]$) and `>= 0.250542` ($T \ge 0.319$).
- Hostile tamper suite (`tamper_test.py`): **`16/16` rejected** (`DOUBLE_RUN_BYTE_IDENTICAL=YES`).

## Reproduce

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 TAMPER_WORKERS=16 python3 -B tamper_test.py
```

Dependencies: `numpy`, `scipy` (tested with Python 3.13, numpy 2.5.4, scipy 1.18.1). No certificate claim depends on the floating-point scripts in `search/`.

## Repository layout

- `proof.md` — full written proof (with $\tilde{w}_i$ cutoff-boundary note credited to `#6492` and full attribution to `#5393`, `#5449`, `#6249`, `#6492`).
- `balanced.md` — independent proof for $|N_\uparrow - N_\downarrow| \le 1$ from `cert/a` alone (adapted from `#6249`).
- `check_dressed.py`, `check_field.py`, `angular.py` — exact integer and rational verification programs (from `#6249`, unmodified mathematical checks).
- `cert/a/` — 10 exact dressed certificates covering $(-\infty, 4]$ (`ops.json` + `k_0.245_0.319_*.npz`, merged single-folder layout).
- `cert/c/`, `cert/d/` — 10 strip/unbounded-low cells + 5 quadrant cells covering all $(\mu_\uparrow, \mu_\downarrow) \in \mathbb{R}^2$.
- `verify.sh`, `tamper_test.py`, `check_output.txt` — canonical verification script (`SUMMARY_JSON`), 16-test hostile tamper suite, and saved byte-reproducible output.
- `search/` — floating-point `L5_moreX0` certificate search code (for reading/reproduction only).
- `log.md`, `trace/events.jsonl`, `LICENSE`, `requirements.txt`.
