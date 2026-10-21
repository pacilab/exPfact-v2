# DIVE — Deuterium Interactive Visualization Engine

Interactive analysis of ExPfact results — a standalone web application inside the
exPfact-v2 project (formerly *HDXplorer*). It covers the three jobs an HDX-MS
result has to do:

- **Absolute analysis** of a single result: residue-resolved protection with its
  real uncertainty, measured against predicted uptake, and the diagnostics that
  decide whether the fit deserves to be believed.
- **Replicate-ensemble analysis**: what the many independent replicates of a fit
  actually determine — a representative profile that fits, each residue's groups
  with their shares, the residues that trade off, whether the structure is real,
  and whether a second campaign would reproduce it.
- **Differential analysis** across two or more states: Woods plots with proper
  significance testing at the peptide level, and differential protection at
  single-residue resolution — the thing ExPfact can do that peptide-level
  software cannot.

Every chart is interactive: zoom, pan, hover readouts, series toggling, and
vector SVG export for figures. Every chart also has a table view, so no value is
reachable only by hovering. Residue-axis charts are linked: hovering a residue in
any of them — or in the sequence ribbon — marks it in all the others, and
clicking opens it in the residue inspector.

| Key | Action |
|---|---|
| `Ctrl/⌘ K` or `/` | command palette (views, sections, datasets; type a number to inspect a residue) |
| `1`–`4` | Workspace · Single result · Replicate ensemble · Differential |
| `Alt` + `1`–`9` | section within the current view |
| `←` `→` / `Esc` | step through / close the residue inspector |
| `T` · `[` | theme · dataset drawer |

**Full step-by-step manual: [`USER_GUIDE.md`](USER_GUIDE.md).**

---

## Running it

```bash
conda activate exPfact-v2
pip install -r DIVE/requirements.txt   # first time only
./DIVE/run.sh
```

Then open <http://127.0.0.1:8000>. The first run builds the interface, which
needs Node.js 18 or later and takes about a minute; later runs start instantly.

DIVE reads result folders **in place** from this machine's filesystem —
nothing is uploaded or copied. It binds to localhost only.

To develop against a live-reloading frontend:

```bash
python -m uvicorn main:app --app-dir DIVE/backend --reload   # terminal 1
cd DIVE/frontend && npm run dev                              # terminal 2
```

Run the backend tests with `pytest DIVE/backend/tests`. There is also an
interface smoke test that boots the built bundle in jsdom against a running
backend and drives every view — it catches the one failure unit tests cannot see,
a view that throws and leaves a blank page:

```bash
cd DIVE/frontend
DIVE_SMOKE_RUN=/path/to/a/result/folder npm run smoke
```

---

## How it relates to the rest of exPfact

DIVE **never re-implements ExPfact science**. `backend/core/bridge.py` puts
`python/` on the import path and every number comes from the same code that
produced the fit: `read.py` for parsing, `kint.py` and `kback.py` for rates, the
compiled `calc_dpred` kernel for the forward model, `isenv_functions.py` for
envelopes. Nothing in `python/` or `guiApp/` was modified.

The test suite checks this rather than assuming it: re-evaluating the forward
model reproduces each run's own `.Dpred` to better than 1e-4, which validates the
whole chain — loader, assignments, intrinsic rates, back-exchange rates, τ and
the exclusion conventions — against ground truth the fit itself wrote.

---

## What it reads

Point it at any directory; it finds the ExPfact runs beneath it.

| File | Used for |
|---|---|
| `all.sp` | the accepted solution ensemble — the primary uncertainty source |
| `average.pfact`, `median.pfact`, `minmax.pfact` | profile summaries |
| `diff.list` | the replicate leaderboard (mean per-peptide MSE); `all.sp` is ranked by it |
| `<stem>.pfact`, `<stem>.Dpred` for every replicate | the full ensemble; the ensemble views rank by the optimiser's own cost, not `diff.list` |
| `<run>.Dpred`, `<run>.diff` | predicted uptake and per-peptide residuals |
| `<prefix>_all_scores.csv` | the optimiser cost distribution |
| `<prefix>_settings.txt` | full fit provenance |
| `<prefix>.tau`, `.bx_pct.csv` | fitted back-exchange |
| `reg_annealing_config.json` + `stage1…N/` | annealing runs, stage by stage |

The measured uptake matrix is **reconstructed** by replaying the preprocessing
recorded in the settings file — DynamX normalisation, peptide exclusion, the
fraction-to-daltons rescale by each peptide's amide count N_j that newer fits
record as "Uptake scale fitted: … by N_j", and the last-timepoint removal that
back-exchange modes perform — and then checked
against the run's own prediction matrix. A mismatch is reported rather than
plotted.

Raw DynamX exports can also be loaded directly, so differential uptake can be
analysed before any fitting has been done.

---

## The replicate ensemble

ExPfact repeats every fit from many independent starts. The replicates agree
closely on how well they fit and disagree, often widely, on the protection
factors: peptides constrain combinations of residues, not single ones. DIVE reads
**every** replicate (`<stem>.pfact` + `<stem>.Dpred`), not only the best quarter in
`all.sp`, and re-scores each against the reconstructed data; summing its
per-peptide residuals must give back the optimiser's recorded cost, or the run is
refused. The analyses are those of the ExPfact 2 ensemble study
(`results/clustering/claude`, steps 1–3, and `results/analysis_distrubution_22_09_2026`),
and the test suite checks that DIVE reproduces its GR1 numbers.

- **Indistinguishable set.** A paired peptide bootstrap (4000 resamples) keeps
  every run that beats the best run in ≥ 5% of resamples (adjustable). A fixed
  top-N% either discards runs the data do not reject or keeps ones it does.
- **Representative profile = the medoid of that set** — a real run that fits as
  well as the best and sits at the centre of the ensemble. The best run, per-residue
  means and medians, and `average.pfact` / `median.pfact` are scored next to it
  through the forward model. A per-residue average is a profile no run found and
  typically fits worse than 85–100% of the runs; it may still correlate better
  with an independent reference, which is why it is shown — as a summary, never as
  the fitted model.
- **Per-residue classes and groups.** A group is a cluster of runs at one residue
  (1-D kernel-density mode clustering; called "groups" in earlier versions). Groups hold ≥ 10% of runs and lie ≥ 1 ln P
  apart; runs in smaller piles count as *other*; a group's value is its medoid
  run's ln P. *Pinned* (a group on a bound holds > 70% of runs), *determined*
  (≥ 70% of runs within ±1 ln P of the main group), *split* (≥ 2 groups) or
  *undetermined*. Class colours match the analysis figures: green determined,
  red split, purple pinned, grey undetermined.
  Shown as a **class map** (values and shares in every cell), a **branching
  profile** (the ln P line splitting where the runs split, path width = share of
  runs) and a **best / medoid / median / average / reference** overlay. The group
  table — every group with its share, a bound for pinned residues — is the part of
  the result a second campaign reproduces, and exports as CSV. The medoid exports
  as a `.pfact`.
- **Run basis.** Groups, classes, the medoid, median and mean come from the
  indistinguishable runs (default) or from every replicate (*All runs* switch;
  `runs: "all"` in the API).
- **Resolution blocks**: residues seen by exactly the same peptides.
- **Coupling.** Residue correlations across runs, compensating pairs with the
  spread of their sum, and Cramér's V between the group choices of split residues
  (permutation-tested); locked sets (V ≥ 0.8) are reported as joint states.
- **Global structure.** Ward clustering of whole profiles against a
  column-shuffled null that keeps every per-residue distribution. On ExPfact
  ensembles it does no better than the null, so whole-profile clustering (the
  k-means / DBSCAN option HDXplorer used to offer) was removed.
- **Run clusters** (`core/clustering.py`, `/api/ensemble/clusters`): the
  validated replacement. Each residue is z-scored across the runs, the profiles
  are reduced by PCA to 80 % of the variance and clustered with HDBSCAN (minimum
  cluster size 2 % of the runs, at least 10). A cluster counts only if a
  column-shuffled copy gives none and it comes back under bootstrap (mean Jaccard
  ≥ 0.75 over 30 subsamples of 80 % of the runs). Each cluster's centre is its
  medoid on raw ln P. The result is a main crowd centred on the reported medoid
  plus, at most, small groups that differ at a few residues — not families of
  whole solutions (GR1: 723/38/30 runs, Jaccard 0.95/0.89/0.76; T4: one crowd).
  `/api/ensemble/pair` and `/api/ensemble/residue` give the per-run detail
  behind one residue pair or one residue.
- **Split-half reproducibility**, on demand: two disjoint halves of the runs as
  two independent campaigns — how far their group shares, medoids and best runs
  differ, against the gap between two random good runs.
- **Reference comparison.** The censoring floor of an NMR reference is detected
  (the minimum value, if it recurs ≥ 3 times and covers ≥ 10% of residues) and
  those residues are scored one-sidedly. Correlation is listed first, because
  mean absolute error alone rewards flat profiles.

**Deliberately not included**, because the study showed they do not hold up or
duplicate the above: the per-peptide medoid composite (no better than a random
control), the consistency λ-sweep (its optimum is always a single replicate),
value-medoid error bars (width does not predict error), t-SNE / PCA / dendrogram
views (they follow single ambiguous residues), GMM-BIC model selection (it keeps
adding components to a skewed distribution), and the corroboration measure (it
rewards flat profiles).

---

## Scientific decisions worth knowing

**Uncertainty comes from the ensemble, not a standard deviation.** The band
behind a protection profile is the percentile range of the runs the data cannot
tell apart from the best (falling back to `all.sp` when a run did not keep its
replicate files). Sparse HDX data routinely admit several families of very
different profiles that fit equally well; a mean ± SD would imply a symmetry
those ensembles do not have. The ensemble panel can cluster them so the families
are visible instead of averaged away.

**Residues the data cannot constrain are marked, not drawn.** Three separate
things stop a residue being reportable — it is non-exchangeable, no peptide
covers it, or the accepted solutions disagree about it (ensemble IQR above a
threshold you set, 5 ln units by default). These are shaded distinctly and
excluded from every significance verdict.

**Peptide-level significance uses the hybrid test.** Following Hageman & Weis
(*Anal. Chem.* 2019), a difference counts only when it exceeds a globally pooled
confidence limit (98% by default) **and** passes its own two-sample test. Both
conditions are needed: a bare per-peptide *t*-test produces false positives
across hundreds of simultaneous comparisons, and a fully corrected global test is
too conservative. The pooled standard deviation is estimated across every peptide
and timepoint, because individual cells carry too few replicates to estimate a
variance well.

The app detects whether acquisitions span the time course or sit inside a single
exposure. DynamX files are usually the latter, so summing uptake within a
replicate is invalid there; the summed statistic is then tested against the
pooled variance instead. Without replicates, no statistical claim is invented —
you state a threshold and the app applies it, saying so.

**Residue-level significance is non-parametric.** Both solution ensembles are
resampled and the difference distribution is built per residue. This answers the
question that matters for a sparse-data method: given the range of profiles that
fit each dataset, is the difference at this residue robust? A normal
approximation is offered as an alternative and labelled as one. An effect floor
is available so a difference that is resolvable but smaller than the method's
resolution is not reported as a finding.

**States that are not comparable are refused.** Differencing fractional uptake
against raw daltons, or a back-exchange-corrected run against an uncorrected one,
produces a number with no physical meaning. DIVE stops and shows exactly
what differs, offering to convert everything to one scale using each state's own
denominator — never a shared one, since the denominators genuinely differ.
Free energies from runs fitted at different temperatures are refused for the same
reason.

**Peptides present in only one state are shown greyed out**, never silently
dropped, so the coverage a comparison rests on is not overstated.

**The kint reference model is recovered, not assumed.** ExPfact's settings writer
does not record whether a fit used the `3Ala` or `PDLA` reference, and the choice
changes every recomputed curve. DIVE determines it from the run's own
output: re-evaluating the forward model with the correct reference reproduces the
stored `.Dpred` to numerical precision and the wrong one does not. The result is
reported next to any recomputed figure. *(Persisting the reference in
`write_fitting_settings` would close this gap at the source.)*

**Isotopic envelopes are computed exactly, and fast.** The reference
implementation in `isenv_functions.py` enumerates every subset of exchanging
residues, which costs O(2ⁿ). DIVE convolves the per-residue Bernoulli
distributions instead — the identical distribution in O(n²) — and the test suite
checks the two agree to machine precision. Envelope *shape* is what distinguishes
correlated (EX1) from uncorrelated (EX2) exchange; a centroid cannot.

---

## Units

Protection can be read as ln(P), log₁₀(P) or free energy in kJ·mol⁻¹ or
kcal·mol⁻¹ — always using each run's own fitted temperature. Uptake can be shown
as measured or converted between daltons and fractions, using the most faithful
denominator available: the fitted `D_max` for a back-exchange run, the empirical
MaxD recovered from the DynamX source otherwise, and the theoretical amide count
only as a last resort, labelled as an upper bound because it ignores
back-exchange loss.

---

## Exports

Figures export as vector SVG or PNG from each chart's toolbar. The numbers behind
them export as CSV, and a run report as plain text, so a figure in a manuscript
can always be traced back to its values and to the settings of the run that
produced them.

---

## Layout

```
DIVE/
├── backend/
│   ├── main.py              FastAPI app; serves the built frontend
│   ├── models.py            request schemas
│   ├── core/
│   │   ├── bridge.py        the single import point into python/
│   │   ├── loaders.py       run-folder artifacts + preprocessing replay
│   │   ├── discovery.py     filesystem scanning and classification
│   │   ├── recompute.py     kint, kback, forward model, unit conversion
│   │   ├── dynamx.py        replicate-resolved DynamX reading
│   │   ├── stats.py         metrics, hybrid test, ensemble bootstrap
│   │   ├── replicates.py    every replicate, re-scored; gated forward-model scorer
│   │   ├── identifiability.py  indistinguishable set, medoid, groups, coupling,
│   │   │                    pair / residue detail, null test, split-half,
│   │   │                    censoring-aware reference
│   │   ├── clustering.py    whole-run clusters: z-score → PCA → HDBSCAN, null, bootstrap
│   │   ├── absolute.py      single-result analyses
│   │   ├── differential.py  matching, alignment, differential analyses
│   │   ├── envelopes.py     Poisson-binomial isotopic envelopes
│   │   ├── units.py         unit conversions and axis labels
│   │   └── serialize.py     JSON-safe output (NaN → null)
│   ├── routers/             HTTP endpoints
│   └── tests/               scientific and API test suites
└── frontend/                React + TypeScript + Plotly (Fraunces · IBM Plex Sans ·
                             JetBrains Mono, bundled — works offline)
```

Part of the exPfact suite. Developed by PACI Lab. Licensed under the GNU General
Public License v2.0 (GPL-2.0); see `LICENSE` at the project root.
