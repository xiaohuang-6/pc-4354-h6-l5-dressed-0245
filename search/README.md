# Search code (`L5_moreX0` relaxation)

Floating-point search code that produced the integer certificates in `cert/`. **No theorem statement depends on it**: `check_dressed.py` and `check_field.py` independently verify every certificate in exact integer and rational arithmetic.

## Key strengthening over `wjw12` (`#6249`) `conf_B`

In `conf_L5.json`:
- Keeps `X5 = [[[[0,0],[1,0]], 2, "pe"]]`, `CH = (3, [(0,3),(1,2)])`, and dressed local two-body operator `B_0`.
- Adds **`L5 = [[[[0,0],[1,0]], 2]]`** (commutator parts of degree-2 words on a bond with one hop outside the bond, pure spin-1/2, `max_blk = 394 <= 400`, `max_mon_len = 5 <= 6`, `max_coord = 6 <= 9`).
- Expands energy-entropy initial/tangent shifts to `xs = [-8,-6,-4,-2,0,2,4,6,8]` and `X0 = [-4,-2,0,2,4]`.
- Shifts dressing amplitude from `a = -160/4096` to **`a = -176/4096`** (`-0.04296875`, near optimal `a* ≈ -0.04406` at peak `μ ≈ 1.0`).
- Narrows the peak cells (`[0.5, 0.85]`, `[0.85, 1.15]`, `[1.15, 1.45]`, `[1.45, 1.85]`) to cover `(-∞, 4]` with 10 cells.

Compile helpers before running searches:
```bash
g++ -O3 gen.cpp -o gen
g++ -O3 field/gen2.cpp -o field/gen2
```

- `cell_L5.py`: resumable round-by-round driver (saves `mid_*.pkl`, supports `skip_corners=0|1|2`, emits `k_*.npz`).
- `run_cb_one.py`: provides `run_live()` ADMM wrapper with periodic progress logging.
- `field/wcert.py`, `field/quad.py`, `field/pmodel.py`, `field/big.py`: two-chemical-potential (`μ_↑, μ_↓`) strip and quadrant certificate generators (adapted from `#6249` with `L5` support and `T1, T2` environment variables; `ops.json` written atomically).
- All other `.py`/`.cpp` files derive from `#6249` (`wjw12/openrsi-hubbard-public`, `H06-pair-decay-temperature/search/`).
