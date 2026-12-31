# Border Taxis (BTX) Analysis — *C. elegans* Edge-Directed Behavior

A quantitative pipeline for measuring how *C. elegans* approaches or avoids a
circular plaque boundary. Computes a continuous **Border Taxis index (BTX)**
from per-frame tracking data using a direction-cosine formulation, aggregates
it over time and distance bins, and compares genotypes (N2 wild-type vs.
*cat-2*) and plaque-size conditions.

The pipeline supports four condition labels in one notebook — `N2-large`,
`N2-small`, `cat2-large`, `cat2-small` — selectable via a single
`SELECTED_CONDS` parameter.

---

## Repository Contents

| file | role |
|---|---|
| `BTXinConditions.ipynb` | **main analysis notebook** — 4-condition BTX computation, statistics, plots |
| *(other notebook / script — add here)* | *e.g., single-condition BTX with HMM state, old version, etc.* |
| *(other file — add here)* | |

---

## How BTX Is Computed

### 1. Direction-cosine at each frame — `cos θ`

Instead of differencing the scalar `distance_to_edge` field (which is noisy at
10 fps and can produce values outside `[-1, 1]`), we compute the cosine of the
angle between the **nearest-edge direction** and the **instantaneous
velocity**:
u_t = Q_t − P_t # P_t = track position (frame t)

Q_t = nearest point on the plaque boundary
v_t = P_{t+2} − P_{t−2} # central-difference velocity (4-frame span)
cos θ_t = (u_t · v_t) / (|u_t| |v_t|) # ∈ [-1, 1] by construction — no clipping needed

`cos θ_t = +1` → moving straight toward the edge; `−1` → straight away;
`0` → perpendicular (parallel to the boundary or reversing).

**Nearest edge point `Q_t`.** Patch boundary vertices are first sorted by
polar angle around their centroid and linearly interpolated to **4 px
(≈ 0.1 mm)** spacing — this removes local gaps that would otherwise cause up
to 45° direction error. A KDTree built on the densified boundary returns
`Q_t` in O(log n), fully vectorized. Direction error ≤ 3°.

**Frame masking.** `cos θ_t` is set to NaN when:

- `|v_t| < 0.05 mm` — stationary frame, velocity direction undefined
- `|u_t| < 0.10 mm` — on the boundary itself, normal direction unstable

### 2. Window BTX — rolling mean of cos θ

Per-frame BTX is the arithmetic mean of valid `cos θ` values within a
**20-frame (2 s) centered window** `[t−10, t+10]`:
BTX_mode(t) = mean( cos θ_i | i ∈ [t−10, t+10], cos θ_i valid )
under the mask for mode

Three parallel variants are computed and stored:

| column | window mask |
|---|---|
| `btx_roaming`  | `hmm_roam_frac ≥ 0.8` **and** `inside_frac ≥ 0.8` |
| `btx_dwelling` | `hmm_roam_frac ≤ 0.2` **and** `inside_frac ≥ 0.8` |
| `btx_all`      | `inside_frac ≥ 0.8` (no state filter) |

All three also require `n_valid_frames ≥ 3` inside the window.
Because `cos θ ∈ [−1, 1]`, `BTX` is inherently bounded — no post-hoc clipping
is required.

### 3. Per-tracklet metrics and aggregation

For each tracklet, frames are grouped into:
- **time bins** of 0.5 h
- **distance bins** of 1 mm (distance from the plaque edge)

Four metrics are computed per `(tracklet × bin)`:

| metric | definition |
|---|---|
| `btx_mean`   | arithmetic mean of BTX over valid frames in the bin |
| `btx_median` | median BTX |
| `btx_std`    | standard deviation |
| `pos_frac`   | fraction of valid frames with `BTX > 0` (toward-edge direction) |

A `(tracklet × bin)` entry is kept only if it contains ≥ 20 valid frames.

### 4. Statistical tests

All tests operate at the **tracklet × bin** level — one value per tracklet per
bin — so the overlapping window does not inflate p-values.

- **Intra-condition** (bin vs. bin, same genotype & size): pairwise
  Mann–Whitney U with Bonferroni correction; Kruskal–Wallis for overall.
- **Inter-condition** (same bin, two conditions): pairwise Mann–Whitney U.
- **Effect size**: Cliff's delta (|δ| < 0.147 negligible, 0.147–0.33 small,
  0.33–0.474 medium, > 0.474 large).

---

## Key Parameters

All set in **Cell 1** of the notebook:

| parameter | default | meaning |
|---|---|---|
| `BTX_WINDOW_SEC` | 2.0 s | rolling-window length (W = 20 frames @ 10 fps) |
| `CENTRAL_DIFF_HALF` | 2 | central-difference span for `v` (t+2 − t−2) |
| `MIN_V_MM` | 0.05 mm | minimum velocity to define a direction |
| `EDGE_MARGIN_MM` | 0.10 mm | frames closer than this to the edge are excluded |
| `DENSIFY_PX` | 4.0 px | boundary densification spacing (~0.1 mm) |
| `ROAM_THR` / `DWELL_THR` | 0.8 | HMM-state occupancy thresholds for window mask |
| `INSIDE_FRAC_THR` | 0.8 | minimum fraction of inside-plaque frames per window |
| `TIME_BIN_HOURS` | 0.5 h | temporal bin size |
| `DIST_BIN_MM` | 1.0 mm | distance bin size |
| `MIN_FRAMES_PER_BIN` | 20 | minimum valid frames per (tracklet × bin) |
| `MIN_TRACKS` | 5 | minimum tracklets per bin for a statistical test |
| `SELECTED_CONDS` | 4 conditions | which genotype × size conditions to analyze |

---

## Selecting Conditions

Set `SELECTED_CONDS` in Cell 1 to switch between:

| value | result |
|---|---|
| `['N2-large', 'N2-small']` | N2 only (2 curves) |
| `['cat2-large', 'cat2-small']` | *cat-2* only (2 curves) |
| `['N2-large', 'cat2-large']` | genotype effect at large plaque |
| all four | full 4-condition comparison (4 curves) |

Significance-annotation pairs (`KEY_PAIRS`) are auto-derived. Per-CSV results
are cached, so switching conditions only requires re-running aggregation +
plots (< 3 min) — recomputation is skipped.

---

## Pipeline at a Glance

Cell 1 parameters + SELECTED_CONDS
Cell 2 utility functions (patch densification, Cliff's delta, CLD)
Cell 3 process_one_file: cos θ BTX, windowing, state masks, binning
Cell 4 run_all: batch over CSVs with pickle cache
Cell 5 load cache → tracklet × bin aggregation (tp_time / tp_dist)
Cell 6 statistical tests (within / between condition)
Cell 7 condition-comparison curves with CI bands + significance stars
Cell 8 geometric verification (u / v / θ / tangent / angle at Q ≈ 90°)
Cell 9 3-state comparison
Cell 10 representative trajectory 4-panels
Cell 11 intra-condition curves with significance brackets

---

## Outputs

All figures saved as high-DPI PNGs under `OUT_DIR/`:

| file pattern | content |
|---|---|
| `curve_{dist,time}_{btx_mean,pos_frac}_{state}_{conds}.png` | Mean ± 95 % CI curves for 2–4 conditions + inter-condition stars |
| `intra_curve_...png` | Per-condition curve with intra-condition significance brackets |
| `geometry_verify_{low,mid,high}_btx.png` | Geometric verification panels (u / v / θ / angle at Q) |
| `track_*_quad.png` | 4-panel per-tracklet view (roaming / dwelling / all BTX / HMM state) |
| `three_states_compare.png` | BTX vs. bin for roaming / dwelling / all |
| `diag_W20.csv` | per-file diagnostics (BTX range, valid frame counts) |
| `{cond}__{csv}_btx3state.csv` | per-frame BTX + state for each source CSV |
| `{dim}_{within,between}_{state}.csv` | statistical test results (p, p_adj, Cliff's delta) |

---

## Dependencies
python >= 3.10
numpy
pandas
scipy
matplotlib
seaborn
tqdm


No `pyarrow` or `shapely` required — the KDTree boundary approach replaces
shapely for the nearest-edge step, and caches are stored as `.pkl`.

---

## How to Run

1. Open `BTXinConditions.ipynb`.
2. Edit **Cell 1** to set `BASE_DIRS`, `PATCH_DIRS`, `SELECTED_CONDS`.
3. Run cells sequentially:
   - first time: Cell 1 → 11 (~10–40 min depending on CSV count)
   - subsequent runs: cached, < 1 min

---

## Citation

If you use this pipeline in published work, please cite the corresponding
manuscript (to be added).

## Contact

Please open a GitHub issue for questions or bug reports.
