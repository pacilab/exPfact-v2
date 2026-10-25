# ExPfact 2 — Command-Line Usage Guide

This guide shows how to run ExPfact 2 from the command line: preparing input
files, fitting protection factors, analysing the solution ensemble, and the
optional back-exchange correction. For the graphical interface, see
[`fletApp/flet_gui_explain.md`](fletApp/flet_gui_explain.md); the GUI runs the
same scripts described here.

---

## 1. Before you start

**Environment.** Always use the project's conda environment. The system
`python3` lacks SciPy/pandas, and the compiled kernel is built for Python 3.13.

```bash
conda activate exPfact-v2
# or call the interpreter directly:
/home/shalash/miniconda3/envs/exPfact-v2/bin/python ...
```

**Compile the Cython kernel** (once, and again after editing `calc_dpred.pyx`):

```bash
cd python/
python setup_calc_dpred.py build_ext --inplace
```

**Where outputs go.** Result files are written relative to the *current
working directory* using the `--out` prefix (not to `--base`). Either `cd` into
the folder where you want results, or give `--out` a path such as
`results/run_`.

All examples below assume `python/` is on the path, e.g.
`python /path/to/exPfact-v2/python/exPfact.py ...`.

---

## 2. Typical workflow

```
input data ──► exPfact.py (many replicates) ──► descriptive_statistics.py ──► average.pfact
   │                                                   │
   │                                                   └──► clustering.py (alternative solutions)
   ├──► cross_validation.py   (choose the harmonic penalty)
   └──► regularizationAnnealing.py (fit + statistics in staged form, all in one)

average.pfact ──► plot_kinetic_curves.py / pfact2dpred.py (check the fit)
```

A single fit is never the answer: the problem has many equivalent solutions,
so always run replicates and look at the ensemble.

---

## 3. Input files

All residue and peptide numbering is **1-based**.

| File | Content | Example |
|---|---|---|
| `.seq` | One-letter protein sequence on a single line | `MQIFVKTLTGK...` |
| `.ass` | One peptide per line: `index start end` | `1 1 9`<br>`2 3 17` |
| `.dexp` | One row per time point: `time  D_pep1  D_pep2 ... D_pepN` | `0.0083 1.21 3.40 ...` |
| `.pfact` | One residue per line: `resnum  lnP` (`-1` = not fitted) | `1 -1`<br>`2 4.35` |
| weights | Same layout as `.dexp`, holding weights instead of uptake | |
| MaxD | One value per peptide (Da), in `.ass` order; optional `index value` form; `#` comments allowed | `8.21` |

**Units matter:**

- **Times in `.dexp` must be in hours.** Intrinsic rates are computed in hr⁻¹.
- **Uptake in `.dexp` is absolute deuterium (Da)** by default. The forward
  model predicts Da. A legacy 0–1 fractional `.dexp` must be declared with
  `--dexp-scale fraction`; it is then rescaled to Da by each peptide's
  exchangeable-amide count, as DynamX `--norm_method 1` or `2` input is
  (section 5). The GUI presets this from the values it loads.
- **Missing values** in `.dexp` can be written as `nan`; they are skipped in
  the cost function.
- The `.dexp` columns must be in the same order as the `.ass` rows.

**pH is used exactly as you give it.** No pD correction is applied. If you
want a pD value (e.g. meter reading + 0.4), correct it yourself before
passing `--pH`.

**In `.pfact` files, `-1` marks a non-exchangeable or unfitted residue**; every
other value, `0` included, is a real ln P. Residues must be numbered 1, 2, 3, …
with no gaps (write `-1` for residues without a value).

---

## 4. Running a fit — `exPfact.py`

### Minimal fit

```bash
python exPfact.py \
    --dexp protein.dexp --ass protein.ass --seq protein.seq \
    --temp 298.15 --pH 7.0 \
    --out run_
```

This performs one fit starting from lnP = 1 for every fittable residue.

### Recommended: random starts + replicates

```bash
python exPfact.py \
    --dexp protein.dexp --ass protein.ass --seq protein.seq \
    --temp 298.15 --pH 7.0 \
    --rand 10000 --rep 100 --ncores 8 \
    --harm 1e-6 \
    --out run_
```

Each of the 100 replicates draws 10 000 random lnP vectors, starts the
optimiser from the best one, and writes `run_1.pfact`, `run_2.pfact`, ….

### Main options

| Option | Default | Meaning |
|---|---|---|
| `--temp` | — | Labelling temperature (K) |
| `--pH` | — | Labelling pH (used as-is) |
| `--out` | — | Output prefix; replicate number is appended when `--rep > 1` |
| `--rep` | 1 | Number of independent fits |
| `--ncores` | 1 | Parallel worker processes |
| `--rand` | 0 | Random-search trials used to pick each starting point |
| `--harm` | 0.0 | Harmonic smoothness penalty (see section 9) |
| `--pfact` | — | Start from an existing `.pfact` instead of random/default |
| `--perturb-std` | — | Add noise to the `--pfact` start (needs `--pfact`) |
| `--perturb-dist` | normal | `normal` or `uniform` noise |
| `--method` | L-BFGS-B | SciPy optimiser: `L-BFGS-B`, `Powell`, `trust-constr` |
| `--tol` | 1e-8 | Optimiser tolerance |
| `--lower-bound` / `--upper-bound` | 1e-5 / 20 | Bounds on lnP |
| `--n-term-exclude` | 1 | Residues at each peptide N-terminus treated as fully back-exchanged |
| `--kint-reference` | 3Ala | Intrinsic-rate reference: `3Ala` (Bai 1993) or `PDLA` (Nguyen 2018) |
| `--weights` | — | Weight file (same layout as `.dexp`) |
| `--exclude` | — | Comma-separated peptide indices to drop, e.g. `3,7,12` |
| `--interpolate` | off | Fill missing points by PCHIP interpolation |
| `--kinetic-fill` | off | Fill missing points with a 1-phase kinetic fit (use one fill method only) |

### Starting points, in order of precedence

1. `--pfact file` (optionally with `--perturb-std`) — warm start.
2. `--rand N` — best of N random lnP vectors in the bounds.
3. Neither — every fittable residue starts at lnP = 1.

Residues that are prolines, residue 1, the first residue of each peptide
(with the default `--n-term-exclude 1`), or not covered by any peptide are
fixed at `-1` and never fitted.

---

## 5. DynamX input

Instead of `.dexp` + `.ass`, a DynamX **cluster** CSV can be read directly:

```bash
python exPfact.py \
    --dynamix cluster.csv --state "Apo" \
    --norm_method 3 --input_time_unit min \
    --seq protein.seq --temp 298.15 --pH 7.0 \
    --rand 10000 --rep 100 --ncores 8 --out apo_
```

| `--norm_method` | What it does |
|---|---|
| `1` | Divide by theoretical MaxUptake × `--d2o_perc` (required), then rescale to Da |
| `2` | Divide by the fully deuterated reference (last time point, then dropped), then rescale to Da |
| `3` | Raw Da, no normalisation. **Required for `--bx-correct`** |

- **State.** `--state` can be omitted if the file contains only one state.
- **Time units.** `--input_time_unit` (`sec` / `min` / `hr`, default `min`)
  gives the unit used in the CSV; times are converted to hours internally.
- **Rescaling.** For methods 1 and 2, the fractions are converted back to Da by
  multiplying by each peptide's number of exchangeable amides, so `--seq`,
  `--temp` and `--pH` are required.

---

## 6. Back-exchange correction (optional)

Fits lnP together with how much deuterium each peptide loses during
quench/LC. Input must be **raw Da** (`.dexp` in Da, or `--norm_method 3`).

```bash
# MaxD mode with an explicit fully-deuterated control
python exPfact.py --dexp protein.dexp --ass protein.ass --seq protein.seq \
    --temp 298.15 --pH 7.0 --rand 10000 --rep 100 --ncores 8 --out bx_ \
    --bx-correct --bx-mode maxd --maxd protein.mxd \
    --quench-ph 2.5 --quench-temp 273.15 --tau-upper 0.5
```

| Option | Default | Meaning |
|---|---|---|
| `--bx-correct` | off | Turn the correction on |
| `--bx-mode` | auto (= maxd) | `maxd` or `joint` |
| `--maxd` | — | MaxD file; if omitted in `maxd` mode, the **last time point** is used as MaxD and removed from the kinetic data |
| `--quench-ph` / `--quench-temp` | 2.5 / 273.15 K | Quench conditions for back-exchange rates |
| `--tau-lower` / `--tau-upper` | 1e-4 / 10 hr | Bounds on per-peptide back-exchange time τ. For a ~15 min LC pipeline, `0.5` is a realistic ceiling |
| `--bx-joint-drop-last` | off | `joint` mode only: ignore the last time point |

**Which mode to choose:**

- **`maxd`** — per-peptide τ is solved from the MaxD value first, then fixed
  while lnP is fitted. Use it when you have a fully deuterated control
  (best), or accept the last time point as a stand-in.
- **`joint`** — τ for each peptide is fitted together with lnP, seeded by a
  single global τ. No MaxD needed, but τ and lnP can trade off against each
  other; check the results with care.

Extra outputs: `<out>.tau` (τ per peptide, hours) and `<out>_bx_pct.csv`
(back-exchange % per peptide; with replicates it is rewritten from the
lowest-cost run).

---

## 7. Output files

For each replicate `<out><i>` (or `<out>` when `--rep 1`):

| File | Content |
|---|---|
| `.pfact` | Fitted lnP per residue (`-1` = not fitted) |
| `.Dpred` | Predicted uptake (Da), same layout as `.dexp` |
| `.diff` | Per-peptide residual cost — used to rank solutions |
| `.tau` | BX `joint` mode: τ for this run |

Once per run:

| File | Content |
|---|---|
| `<out>_all_scores.csv` | Per replicate: final cost with and without the harmonic term, seed, optimizer status, evaluations and message. Only `converged` replicates write files and enter the statistics and DIVE; `not_converged` and `failed` ones are listed here but dropped |
| `<out>_settings.txt` | Every setting used, including the kint reference and base seed; can be passed back to rerun (section 11) |
| `<out>_run.json` | Machine-readable record: command, input paths and SHA-256, model settings, seeds, versions, status (`completed`, `failed`, or `rejected` with the reason when the inputs were refused) |
| `<out>_interpolated.dexp` / `<out>_kinfit.dexp` | Data after gap filling, in Da |
| `<out>_filteredPeptide_*.dexp/.ass` | Data after `--exclude` (peptides renumbered), in Da |

A replicate whose optimizer returns a non-finite cost writes no files and is
marked `failed`; one that SciPy reports as not converged is marked
`not_converged` and also writes no files. If no replicate converges, the run
stops with an error. Data with no measured value at all is refused before
fitting. The saved `.dexp` copies are always in Da (fractional input is
rescaled by each peptide's amide count first), so they can be refitted as they
are.

Logs go to `logs/YYYYMMDD.log` (the Settings logs folder when run from the GUI, via `EXPFACT_LOG_DIR`); every line carries a run id and process id.

---

## 8. Analysing the ensemble

### Top-X% statistics — `descriptive_statistics.py`

Run **inside the folder with the results**. The script takes the replicates
of one run, exactly `<prefix>.diff` or `<prefix><N>.diff` (other runs whose
names merely contain the prefix are ignored, and an empty prefix is refused),
ranks them by the optimizer's cost in `<prefix>_all_scores.csv` (by the mean
of each `.diff` for older runs), keeps the best `--top` percent, and
summarises their `.pfact` files. The GUI runs a fit in its own folder,
`results/<prefix>/`, and runs this step there itself with `--top 100`.

```bash
cd results/
python /path/to/python/descriptive_statistics.py --res run_ --top 20
```

| Output | Content |
|---|---|
| `diff.list` | All runs ranked by mean residual |
| `all.sp` | lnP rows of the kept runs |
| `average.pfact` | `resnum  mean  std` |
| `median.pfact` | `resnum  median` |
| `minmax.pfact` | `resnum  min  max` |

The standard deviation in `average.pfact` is the practical error bar on each
residue's lnP.

### Alternative solutions — `clustering.py`

Clusters the solutions in `all.sp` with R/Mclust, region by region (each
covered stretch between coverage gaps). Needs R with the `mclust` package;
it calls `R/multi.r`.

```bash
python /path/to/python/clustering.py --ass protein.ass --all_sp all.sp
```

---

## 9. Choosing the harmonic penalty

`--harm` smooths lnP along the sequence (second differences, never across
prolines or gaps). Peptide data can't decide how uptake is split among
residues shared by the same peptides; the penalty picks the smoothest of
those equally good answers.

- `0` — pure data fit, most variable profiles.
- Too large — real structure is flattened, and the data fit gets worse.

**Cross-validation** helps choose it. It runs leave-one-time-point-out fits
for 15 λ values from 1e-15 to 1e-1 and writes `<out>_CVtest.res` (λ, train
error, test error; default `CV_CVtest.res`). Choose the λ where the test error
is lowest or levels off. Pass the same `--kint-reference` and
`--n-term-exclude` as the fit, so the cross-validated model is the fitted one.

```bash
python cross_validation.py --dexp protein.dexp --ass protein.ass \
    --seq protein.seq --temp 298.15 --pH 7.0 --kint-reference 3Ala --out protein
```

DynamX input works here too (`--dynamix`, `--state`, `--norm_method`, …).

---

## 10. Regularisation annealing (staged fitting)

Runs several fits in a row with a decreasing penalty. Each stage averages its
best replicates and uses that average, with some noise added, as the start of
the next stage. The last stage is always `harm = 0`.

`anneal.json`:

```json
{
  "base_dir": "results/anneal",
  "out_prefix": "run_",
  "seq": "protein.seq",
  "dexp": "protein.dexp",
  "ass": "protein.ass",
  "temp": 298.15,
  "pH": 7.0,
  "method": "L-BFGS-B",
  "ncores": 8,
  "n_term_exclude": 1,
  "tol": 1e-8,
  "stages": [
    {"harm": 1e-4, "std": null, "rand": 10000, "rep": 100, "top": 20},
    {"harm": 1e-6, "std": 0.5,                 "rep": 50,  "top": 20},
    {"harm": 0.0,  "std": 0.2,                 "rep": 50,  "top": 20}
  ]
}
```

```bash
python regularizationAnnealing.py --config anneal.json
```

- **Stage fields.** `std: null` means a random start (stage 1 only, with
  `rand` trials); later stages warm-start from the previous `average.pfact`
  with Gaussian noise of width `std`.
- **Output.** Each stage writes to `base_dir/stage<N>/`; the final answer is
  the last stage's `average.pfact`.
- **Other inputs.** DynamX (`dynamix`, `state`, `norm_method`, `d2o_perc`,
  `input_time_unit`), `exclude`, and back-exchange keys (`bx_correct`,
  `bx_mode`, `quench_ph`, `quench_temp`, `maxd`, `tau_lower`, `tau_upper`) can
  also go in the config.
- **Alternative launch.** `exPfact.py --anneal-config stages.json ...` does the
  same, taking data and conditions from the command-line flags and only
  `base_dir` + `stages` from the JSON.

---

## 11. Re-running from a settings file

Every run writes `<out>_settings.txt`. Passing it back repeats the run with
identical settings, for `.dexp` and DynamX input alike. The kint reference
and the base seed are recorded, so the replicate seeds, and with them the
fitted profiles, are reproduced:

```bash
python exPfact.py run__settings.txt
```

Use `--seed N` on a normal run to choose the base seed yourself.

---

## 12. Checking the result

### Kinetic curves — `plot_kinetic_curves.py`

Draws the continuous uptake curve implied by a `.pfact` for every peptide,
with the experimental points overlaid, as a multi-page PDF.

```bash
python plot_kinetic_curves.py \
    --pfact results/average.pfact \
    --seq protein.seq --assignments protein.ass \
    --dexp protein.dexp \
    --temperature 298.15 --pH 7.0 --kint_reference 3Ala
```

**Pass `--kint_reference` explicitly.** This script defaults to `PDLA`, while
`exPfact.py` defaults to `3Ala`; it must match what the fit used. Useful
extras:

- `--show_theoretical_max` — draw the theoretical maximum deuteration line.
- `--tau run_.tau` — draw back-exchange-corrected curves.
- `--t_min`, `--t_max`, `--t_units` — time range.

### Forward prediction — `pfact2dpred.py`

Predicts uptake at chosen times from a `.pfact`. Useful for synthetic tests
(`--nrep`, `--eps` add Gaussian-noise replicates).

```bash
python pfact2dpred.py --ass protein.ass --pfact average.pfact \
    --times times.txt --seq protein.seq --temp 298.15 --pH 7.0 --out pred
```

Output is absolute uptake in Da, the model's native scale; `--fraction`
writes 0–1 values instead (`--absolute` is accepted for older command lines
and changes nothing). With `--tau file.tau` the back-exchange model is used
and output is in Da. Noise (`--eps`, in the output unit) is clipped to
`[0, N_amides]` for Da and `[0, 1]` for fractions.

---

## 13. Common pitfalls

| Symptom | Likely cause |
|---|---|
| Uptake predictions are ~N times larger/smaller than data | `.dexp` contains fractions but `--dexp-scale` is `Da` (or the reverse) |
| lnP values all look shifted | Times not in hours, or wrong `--pH` / `--temp` |
| Curves in `plot_kinetic_curves` don't match the fit | `--kint_reference` differs from the fit (PDLA vs 3Ala) |
| `--bx-correct requires raw-Da input` | Use `--norm_method 3` with DynamX |
| `MaxD length ... does not match` | MaxD file rows don't match the `.ass` peptides |
| `descriptive_statistics` finds no files | Not run from the result folder, or the `--res` prefix is wrong |
| Very noisy lnP profile | `--harm 0` with sparse coverage; add a small penalty or use annealing |
| All replicates identical | `--rand` not used and no `--pfact` perturbation — every run starts at lnP = 1 |
