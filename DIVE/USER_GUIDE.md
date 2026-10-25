# DIVE — User Guide

**D**euterium **I**nteractive **V**isualization **E**ngine

DIVE is the interactive analysis application of the exPfact-v2 suite. It reads
ExPfact result folders directly from disk and answers three questions about them:

1. **What does one fit say?** — protection profile, uptake curves, fit quality,
   coverage, back-exchange, isotopic envelopes (*Single result* view).
2. **What do the replicates actually determine?** — which runs are
   indistinguishable, which profile to report, each residue's groups, coupled
   residues, reproducibility, agreement with NMR (*Replicate ensemble* view).
3. **What changes between states?** — peptide-level Woods plots with proper
   significance testing, residue-level differential protection, and a
   multi-state matrix (*Differential* view).

This guide covers everything: installation, every screen, every control, how to
read every chart, what each number means, exports, and troubleshooting. For the
design rationale and the file-level architecture, see `README.md`.

---

## Contents

1. [Requirements](#1-requirements)
2. [Starting DIVE](#2-starting-dive)
3. [What DIVE reads](#3-what-dive-reads)
4. [The interface](#4-the-interface)
5. [Workspace — loading data](#5-workspace--loading-data)
6. [Single result view](#6-single-result-view)
7. [Replicate ensemble view](#7-replicate-ensemble-view)
8. [Differential view](#8-differential-view)
9. [Units and scales](#9-units-and-scales)
10. [Exports](#10-exports)
11. [Recommended workflow and how to report results](#11-recommended-workflow-and-how-to-report-results)
12. [Glossary](#12-glossary)
13. [Troubleshooting](#13-troubleshooting)
14. [For developers](#14-for-developers)

---

## 1. Requirements

| What | Why |
|---|---|
| The `exPfact-v2` conda environment | DIVE imports ExPfact's own code (`python/`) — readers, intrinsic and back-exchange rates, the compiled forward model. The default `python3` on this machine is **not** that environment. |
| `fastapi`, `uvicorn`, `pydantic ≥ 2` | the web server (already installed in `exPfact-v2`; otherwise `pip install -r DIVE/requirements.txt`) |
| Node.js 18+ and npm | **only** to build the interface the first time, or after editing it. The built interface is already in `DIVE/frontend/dist`. |
| A modern browser | Chrome, Chromium, Firefox or Edge |

DIVE must live inside the exPfact-v2 project tree (it finds `python/` relative to
itself). It binds to `127.0.0.1` only: nothing is exposed to the network and
nothing is uploaded — result folders are read in place.

---

## 2. Starting DIVE

### Normal start

```bash
cd /home/shalash/Phd/expfact_codes/exPfact-v2
conda activate exPfact-v2
./DIVE/run.sh
```

Open **<http://127.0.0.1:8000>** in the browser. Stop the server with `Ctrl+C`.

If the interface has never been built, `run.sh` builds it first (about a minute,
needs npm); later starts are instant.

### Options (environment variables)

| Variable | Default | Effect |
|---|---|---|
| `DIVE_PORT` | `8000` | port to serve on |
| `DIVE_HOST` | `127.0.0.1` | interface to bind (keep it local) |
| `DIVE_PYTHON` | `python` | interpreter to use — lets you skip `conda activate` |

Examples:

```bash
DIVE_PORT=8765 ./DIVE/run.sh
DIVE_PYTHON=/home/shalash/miniconda3/envs/exPfact-v2/bin/python ./DIVE/run.sh
```

If port 8000 is already taken, the server stops with "address already in use":
pick another port with `DIVE_PORT`.

### After editing the interface code

```bash
cd DIVE/frontend
npm install        # only if dependencies changed
npm run build
```

Then restart the server. To delete the build and force a rebuild on next start:
`rm -rf DIVE/frontend/dist`.

### Development mode (live reload)

```bash
python -m uvicorn main:app --app-dir DIVE/backend --reload   # terminal 1
cd DIVE/frontend && npm run dev                              # terminal 2
```

Open the address Vite prints (usually <http://localhost:5173>).

---

## 3. What DIVE reads

Point DIVE at **any directory**; it finds ExPfact runs beneath it. A folder is
recognised as a run if it contains `diff.list`, `all.sp` or `average.pfact`.

| File in the run folder | Used for | Required? |
|---|---|---|
| `<prefix>_settings.txt` | everything about how the fit was run: input data, temperature, pH, normalisation, back-exchange mode, bounds | strongly recommended — without it measured data cannot be rebuilt and unit conversions are disabled |
| `diff.list` | replicate leaderboard (mean per-peptide MSE) | yes for "best run" |
| `all.sp` | the best quarter of solutions, ranked by `diff.list` | fallback uncertainty band |
| `average.pfact`, `median.pfact`, `minmax.pfact` | ExPfact's own summaries | optional |
| `<stem>.pfact` + `<stem>.Dpred` **for every replicate** | the full ensemble | **required for the Replicate ensemble view** |
| `<stem>.diff` | per-peptide residual of a replicate | optional |
| `<prefix>_all_scores.csv` | the optimiser's recorded cost per replicate | used to verify DIVE's re-scoring |
| `<prefix>.tau`, `<stem>.tau`, `*.bx_pct.csv` | fitted back-exchange | for back-exchange runs |
| `reg_annealing_config.json` + `stage1…N/` | regularisation-annealing runs | DIVE lets you pick the stage |

The input data the fit used (the DynamX CSV or `.dexp`, the sequence file, the
MaxD file) are located through the paths recorded in the settings file. If the
results were copied from another machine, DIVE also looks for them relative to
the run folder.

**How the measured data are rebuilt.** DIVE replays the preprocessing recorded
in the settings file, in order: DynamX normalisation (methods 1, 2, 3), peptide
exclusion, the fraction-to-daltons rescale by each peptide's amide count N_j
(recorded as "Uptake scale fitted: … by N_j"), and the last-timepoint removal
performed by back-exchange "maxd" mode or joint mode with drop-last. Each step
applied is listed under the dataset in the Workspace ("How the measured uptake
was reconstructed"). The result is checked against the run's own predictions; a
mismatch is reported as a warning rather than plotted.

**Raw DynamX exports** can also be loaded without any fit, for peptide-level
differential analysis (see §5.4).

---

## 4. The interface

```
┌──────┬───────────────┬──────────────────────────────────────────────┐
│ rail │ dataset       │  page header: view · dataset · path · chips  │
│      │ drawer        │  section tabs                                │
│ ◆    │               ├──────────────────────────────────────────────┤
│ ≡ 1  │ ● run A       │  sequence ribbon (single result / ensemble)  │
│ ∿ 2  │ ● run B       │                                              │
│ ≋ 3  │               │  panels: charts, verdicts, tables            │
│ ⊥ 4  │               │                                              │
│ ⌕    │               │                                              │
│ ▣ ☾  │               │                                    inspector │
└──────┴───────────────┴──────────────────────────────────────────────┘
```

### 4.1 The rail (left edge)

From the top: the DIVE mark, then the four views — **Workspace** (1),
**Single result** (2), **Replicate ensemble** (3), **Differential** (4) — then
the **command palette** (search icon). At the bottom: **show/hide the dataset
drawer** and **light/dark theme**. Hover any button for its name and shortcut.

### 4.2 The dataset drawer

Lists every loaded dataset with its colour, peptide and run counts, and number of
warnings.

- **Click a dataset** to make it the *active* dataset; the Single result and
  Replicate ensemble views always show the active dataset.
- **compare** checkbox — include the dataset in the Differential view.
- **reference** radio (appears when *compare* is ticked) — the state every other
  state is compared against ("other minus reference").

Each dataset's colour is fixed when it is added, so removing one never repaints
the others.

### 4.3 Page header

Shows the view name, the dataset label (in large type), its path on disk, a row
of summary chips (e.g. runs, indistinguishable runs, medoid, peptides), and the
**section tabs** of the view.

### 4.4 The sequence ribbon

A strip with one cell per residue, coloured by what the replicate ensemble says
about it:

| Colour | Class | Meaning |
|---|---|---|
| green | **Determined** | ≥ 70% of runs agree on one value (within ±1 ln unit of the main group) |
| red | **Split into groups** | runs fall into ≥ 2 groups that fit equally well |
| purple | **Pinned to a bound** | a group sitting on the lower or upper ln P bound holds > 70% of runs |
| grey | **Undetermined** | no value the runs agree on: < 70% of runs near the main group, and only one group |
| light grey | **No coverage** | no peptide reports this residue |
| palest grey | **Non-exchangeable** | proline or the N-terminal residue |

The legend shows how many residues are in each class. The ribbon appears in the
Replicate ensemble view and in the Protection and Coverage sections of the
Single result view (whenever the replicate analysis is available).

- **Hover** a cell: the residue is named in the ribbon header and marked with a
  vertical band in every residue-axis chart on screen.
- **Click** a cell: opens the residue in the **inspector**; click again to close.

### 4.5 Linked charts

Every chart with residues on its x-axis (protection profile, representative
profile, density map, correlation matrix, reference comparison) takes part in the
same linking:

- **Hover** a residue in one chart → it is highlighted in all others.
- **Click** a residue → it opens in the inspector and a dotted coral line marks
  it in every chart.

### 4.6 The residue inspector

A panel that slides in from the right when a residue is pinned. It shows:

- the residue (amino acid + number) and its class, with a one-line explanation;
- a **histogram of its ln P** across the indistinguishable runs, with each group's
  interquartile range shaded and the medoid's value as a dotted line;
- for pinned residues, **the bound statement to report** (e.g. "ln P ≤ 0.05 in
  88% of runs");
- **every group**: centre, interquartile range, share of runs (bar), number of
  runs, which group holds the medoid, and the best cost reached in each group —
  when those costs are nearly equal, the data do not choose between the groups;
- a key–value summary: medoid value, median and IQR, agreement (share of runs
  within ±1 ln unit of the main group), share of runs on the lower/upper bound,
  number of covering peptides, and the **resolution block** (the residues seen by
  exactly the same peptides — their values can trade against each other).

Keys: `←` / `→` step to the previous/next residue, `Esc` closes.

### 4.7 Command palette

`Ctrl K` (or `⌘ K`, or `/`) opens a search box listing every view, every section,
every dataset, and display toggles. Type to filter, `↑` `↓` to move, `Enter` to
open, `Esc` to close. **Type a residue number** (e.g. `42`) to open that residue
in the inspector.

### 4.8 Keyboard shortcuts

| Key | Action |
|---|---|
| `Ctrl/⌘ K`, `/` | command palette |
| `1` `2` `3` `4` | Workspace · Single result · Replicate ensemble · Differential |
| `Alt` + `1`…`9` | the *n*-th section tab of the current view |
| `T` | switch light/dark theme |
| `[` | show/hide the dataset drawer |
| `←` `→` | previous/next residue (inspector open) |
| `Esc` | close inspector or palette |

Shortcuts are ignored while typing in a text field.

### 4.9 Working with charts

All charts are Plotly charts:

- **Drag** to zoom a region; **double-click** to reset.
- **Scroll** to zoom; use the toolbar (top right of a chart, on hover) for pan,
  zoom, reset and **download as SVG** (vector, for manuscripts).
- **Click a legend entry** to hide/show a series; double-click to isolate it.
- **Hover** for exact values.

### 4.10 Tables and "show tables"

Most panels have a table of the exact numbers behind the chart. Some are always
shown; others appear when **Values → show tables** is ticked in the filter row.
Tables with clickable rows (group table, worst peptides) jump to the item.

### 4.11 Messages

Coloured notices appear above panels:

- **info (teal i)** — provenance, e.g. which kint reference model was inferred;
- **warning (amber !)** — something the reader must know, e.g. a parameter at
  its bound, a file that could not be found;
- **error (red x)** — the analysis could not be done, with the reason.

**Verdicts** (text with a coloured bar at the left) state the one sentence each
analysis exists to support, computed from the current data.

---

## 5. Workspace — loading data

Press `1` or click the top rail button.

### 5.1 Browse and scan

In **Add ExPfact results**:

1. Type or paste a directory into **Results directory on this machine**
   (it starts at the project root).
2. **Open** lists that directory's subfolders — click a folder to enter it,
   **↑ Up** to go to the parent. Folders that are runs or annealing runs are
   marked.
3. **Scan for runs** searches beneath the directory (a few levels deep) and lists
   every ExPfact run it finds, each with a short summary (peptides, residues,
   replicates, best cost, temperature, pH, back-exchange mode) or the reason it
   could not be read.

### 5.2 Annealing runs

A regularisation-annealing run (`reg_annealing_config.json` with `stage1…N`) is
listed once with a **stage selector** showing each stage's harmonic factor; the
final stage is selected by default. Pick a stage, then **Add**.

### 5.3 Adding and managing datasets

Click **Add** next to a run. It appears in the drawer and in **Loaded datasets**,
where you can:

- **rename** it (the label field) — labels are used in charts, legends and
  exports;
- read its **provenance**: residues, peptides, replicates (and how many are in
  `all.sp`), uptake scale, temperature, data source;
- expand **How the measured uptake was reconstructed** to see every
  preprocessing step DIVE replayed;
- read its **warnings**;
- **Analyse** → Single result view, **Ensemble** → Replicate ensemble view,
  **Remove**.

The first dataset added becomes the active one and the differential reference.

### 5.4 Adding a DynamX export directly

**Add a DynamX export directly** loads one state from an instrument export, with
no fit, for peptide-level differential analysis:

1. **DynamX CSV** — path to the export; **Read states** lists its states and
   detects the format (*cluster* exports carry replicate acquisitions, which
   enables the hybrid significance test; *state* exports are aggregated).
2. **State** — which state to load.
3. **Normalisation** — `3` raw daltons; `2` fully deuterated reference (the last
   timepoint is consumed as the reference); `1` theoretical MaxUptake × D₂O %
   (then enter **D₂O %**).
4. **Time unit in file** — minutes, seconds or hours.
5. **Add state**.

Such a dataset has no ln(P) profile, so it appears only in the peptide-level
differential views.

---

## 6. Single result view

Press `2`. Shows the **active** dataset. Sections (tabs): **Protection**,
**Uptake**, **Fit quality**, **Coverage**, **Back-exchange**, **Envelopes**.

The **filter row** under the ribbon holds the display settings for the current
section — they are global, so every chart on screen uses the same units:

- **Protection**: ln(P), log₁₀(P), ΔG kJ·mol⁻¹, ΔG kcal·mol⁻¹;
- **Uptake**: As fitted, Daltons, Fraction;
- **Time**: s, min, hr, and **logarithmic** time axis;
- **Values**: show tables.

### 6.1 Protection

**Protection profile** — the headline figure: every run of the fit, with the
summary profiles you choose drawn on top.

**What is drawn**

- **Run lines (grey)** — every replicate's protection profile as a thin line
  (by default **all** runs). Where the lines bundle together the data pin the
  residue down; where they fan out, many values fit equally well. Lines are
  fainter the more runs are drawn, so dense regions read as darker. Runs come
  from the per-replicate `.pfact` files, ranked best-first by the optimiser's own
  cost; if a run did not keep them, the `all.sp` solutions are used instead
  (ranked by `diff.list`) and the caption says so.
- **Summary lines** — any combination of:

  | Line | Colour | What it is |
  |---|---|---|
  | **Medoid** | teal, solid | the representative run of the indistinguishable set (§7.1) — a real solution at the centre of the ensemble |
  | **Best** | indigo, solid | the run with the lowest optimiser cost |
  | **Average** | coral, solid | per-residue mean of the **runs currently selected** |
  | **Median** | ochre, dashed | per-residue median of the **runs currently selected** |

  Medoid and Best are fixed runs and do not change with the selection. Average and
  Median follow it: their legend says what they were computed over, e.g.
  "Average of top 30% (300 runs)". (If a run has no ensemble at all, Average and
  Median fall back to `average.pfact` / `median.pfact`.)
- **Markers** on the first ticked summary line are coloured by residue class
  (same colours as the ribbon); hover one for the residue and its class.
- **Grey stripes** — non-exchangeable and uncovered residues.
- **Reference** (optional) — hollow coral circles.

**Controls**

- **Runs** — which runs are drawn and averaged:
  - *All* — every run (default);
  - *Top N* — the N best runs by cost; set **N runs** (e.g. 10);
  - *Top %* — the best percentage of runs; set **Top (%)** (e.g. 30 → the best
    300 of 1000).
- **Run lines → show runs** — untick to remove all the run lines and keep only the
  summary lines. The selection still defines what Average and Median are computed
  over.
- **Summary lines** — tick **Medoid**, **Best**, **Average**, **Median** in any
  combination (Medoid is on by default).
- **Band → percentile band** — optionally add the 10–90th and 25–75th percentile
  band of the indistinguishable runs (off by default; the run lines already show
  the spread).
- **Reference profile** — path to an independent ln P profile (NMR, MD, a known
  answer; `residue value` per line, sparse files fine); **Overlay** draws it,
  **Clear** removes it. It is shared with the ensemble view's Reference section.
- **CSV** — the profile series and band percentiles, one row per residue.
- **Report** — the plain-text run report (§10).

The caption under the chart restates the selection, e.g. "Runs: top 10 runs
(lines hidden), ranked by optimiser cost. Average and median are taken over the
selected runs."

**Agreement with the reference** (appears when a reference is overlaid) — for
each ticked summary line: number of residues compared, Pearson r, Spearman ρ,
RMSE, MAE and bias, over residues present in both. It follows the ticked lines
and the run selection. For a censoring-aware comparison (NMR floor residues
scored one-sidedly) use §7.5.

With **show tables**, a per-residue table gives each ticked summary line and the
reference.

**How to read it.** The summary lines are different answers to "what is the
profile?": the medoid and best run are real solutions of the model; the average
and median are per-residue summaries that no single run produced — they are
smoother and can correlate better with a reference, but they generally fit the
data worse (see the *Which profile to report* panel, §7.1). Narrowing to the top
N or top % shows how the answer changes as only the lowest-cost runs are kept.

Without replicate files the legend explains the fallback shading instead:
residues whose `all.sp` interquartile range exceeds 5 ln units are shaded as
"solutions disagree".

### 6.2 Uptake

**Deuterium uptake per peptide** — a grid of small kinetic plots, twelve per page;
use **←** / **→** (top right) to page through peptides. Each plot shows:

- **dark circles** — measured uptake (as rebuilt from the input data);
- **coral triangles** — this run's own prediction at the measured exposures,
  taken straight from its `.Dpred` (what was fitted);
- **teal line** — the forward model re-evaluated on a dense logarithmic time
  grid from the fitted ln P values (where the curve is heading between and beyond
  the measured points).

Each plot is titled with the residue range and sequence.

Controls: **continuous prediction** (show/hide the teal line), **Time from / to**
(the range of the continuous curve; blank = automatic, from 1/50 of the first to
20× the last exposure). The filter row sets the uptake scale and time unit.
The notices report the kint reference model used (inferred from the run's own
predictions) and any unit conversion. With **show tables**, the peptide table
(index, start, end, length, sequence, fit residual) is shown; click a row to jump
to that peptide.

### 6.3 Fit quality

- **Tiles**: RMSE, R² and bias of predicted vs measured uptake over all
  peptides × exposures, and solutions kept.
- **Per-peptide fit residuals** — bars ranked worst first; the five largest are
  highlighted. A fit whose cost is dominated by a handful of peptides is telling
  you about those peptides. The table lists the worst peptides; clicking one opens
  it in the Uptake section.
- **Measured against predicted** — every peptide at every exposure against the
  diagonal. Systematic departure from the diagonal is a model problem; scatter
  around it is noise.
- **Optimiser cost across replicates** — when the replicate analysis is available
  this is replaced by a link to the full **cost landscape** in the ensemble view
  (§7.1); otherwise it is a histogram of `_all_scores.csv`.

### 6.4 Coverage

- **Tiles**: coverage (% of residues in a peptide), reporting coverage (after the
  N-terminal exclusion), mean redundancy, peptide length range.
- **Coverage map** — one row per peptide positioned along the sequence; zoom to a
  region to see exactly which peptides constrain it.
- **Redundancy per residue** — bars: peptides spanning the residue; line: those
  that can actually report on it after the N-terminal exclusion.

### 6.5 Back-exchange

Only for runs fitted with back-exchange correction. **Fitted back-exchange** —
per peptide: fitted effective post-labelling time τ (hr), number of amides,
D_max (Da) and back-exchange (%), with a histogram. The description shows the
back-exchange mode and quench pH / temperature. A warning lists peptides whose τ
rests on the permitted bound: a parameter at its bound is not determined by the
data, so treat those peptides' back-exchange as unconstrained.

### 6.6 Envelopes

**Predicted isotopic envelope** for one peptide across the time course, computed
from the fitted ln P of its residues convolved with the natural-abundance
distribution (exactly, by convolution — equivalent to ExPfact's
`isenv_functions` enumeration).

Controls: **Peptide**, **Charge** state, **Display** (*Stacked by exposure* or
*Overlaid*). The table gives the centroid m/z and mean deuterons per exposure.

How to read it: an envelope that broadens and shifts is uncorrelated (EX2)
exchange; one that splits into two populations is correlated (EX1) — a
distinction the centroid alone cannot make.

---

## 7. Replicate ensemble view

Press `3`. Shows the **active** dataset. Requires the per-replicate
`<stem>.pfact` and `<stem>.Dpred` files.

**Why this view exists.** ExPfact repeats every fit from many independent
starting points. The replicates agree closely on *how well* they fit and often
disagree widely on the protection factors, because a peptide reports the summed
uptake of all its residues: the data constrain combinations of residues, not each
one alone. Reporting one run, or an average, hides that. This view turns the
ensemble into a result you can report honestly.

**What happens when it opens.** DIVE reads every replicate (≈ 0.1–0.5 s for 1000
runs on a small protein, a few seconds for T4-sized proteins), recomputes each
run's per-peptide squared residuals from its stored prediction, and checks that
summing them gives back the optimiser's recorded cost (the check is shown in the
Cost landscape description, e.g. "reproduces the optimiser's record to 1.1e-6").
If it does not, the run is refused with an explanation — DIVE never analyses an
ensemble against data it did not fit.

Sections: **Summary**, **Residues**, **Coupling**, **Reproducibility**,
**Reference**.

### 7.1 Summary

**Tiles**

| Tile | Meaning |
|---|---|
| Indistinguishable runs | how many runs fit as well as the best (by the peptide bootstrap below), and how far above the best cost they reach |
| Determined residues | determined / free residues, with the split, pinned and undetermined counts |
| Parameters vs predictions | the typical spread of a residue's ln P across runs, against the typical spread of their predicted uptake. Large parameter spread with tiny prediction spread is the signature of an identifiability limit, not of a poorly converged optimiser |
| Resolution | number of resolution blocks and how many resolve a single residue |

**Verdict** — names the medoid run and how close it fits to the best, and how
much worse a per-residue average fits.

**Representative profile** — the medoid (teal line with class-coloured markers)
over the 5–95th (light) and 25–75th (darker) percentiles of the indistinguishable
runs, with the best run as a dotted grey line (**show best run** toggles it).
Hover a marker for the residue's class and, for split residues, every group with
its share. Buttons: **Medoid .pfact** (download the representative profile in
ExPfact's format), **Group table CSV**.

**Which profile to report** — every candidate scored the same way, through the
forward model against the same data:

| Candidate | What it is |
|---|---|
| Medoid of indistinguishable runs | the run with the smallest total distance to all other indistinguishable runs — a real solution at the centre of the ensemble (**recommended**) |
| Best single run | lowest optimiser cost — one arbitrary pick among runs the data cannot tell apart |
| Mean / Median of indistinguishable runs | per-residue average / median — no run found this profile |
| Mean of all runs | per-residue average over every replicate |
| average.pfact / median.pfact | ExPfact's default summaries of the best 25% |

The horizontal bar chart shows **cost above the best run** (log scale; teal =
medoid, grey = other real runs, coral = summaries that are not runs). The table
adds cost, **runs fitting better** (share of all replicates with lower cost) and
**RMS to medoid** (how far each candidate is from the medoid, in ln P). Notices
state how non-run profiles were scored (the forward model is validated against
the best run's stored prediction first; for joint back-exchange fits the best
run's τ is used).

**Cost landscape**

- **Keep runs beating the best in ≥** (1%, 5%, 10%, 20%, 30%) — the threshold of
  the paired peptide bootstrap (default 5%). For each of 4000 resamples of the
  peptides (with replacement), DIVE checks whether a run's total squared residual
  is lower than the best run's; runs that win in at least the chosen share of
  resamples are kept as **indistinguishable**. Changing the threshold recomputes
  every panel in the view.
- **Rank curve** — every run's cost above the best (%), sorted; teal = kept,
  grey = distinguishable. The dashed coral line marks ExPfact's fixed top-25% cut.
  Kept runs are not simply the lowest-cost ones: a run with a slightly higher
  total can still beat the best on many resamples.
- **Histogram** of final costs. If the distribution has more than one peak
  (each holding ≥ 2% of runs), dotted lines mark them and the verdict says so —
  separate solution families worth examining.
- **Verdict** — how many runs are kept, the typical residual per data point at the
  best fit (in Da or fraction), and whether ExPfact's top-25% cut discards runs
  the data do not reject or reaches into runs they do reject.

### 7.2 Residues

**Run basis (header switch: Good runs / All runs).** Everything on this page —
groups, classes, the medoid, median and mean, and every share — is computed from
the indistinguishable runs (*Good runs*, default) or from every replicate
(*All runs*). The indistinguishable set itself does not change. The switch
applies to the Summary, Residues, Coupling, Reproducibility (split-half) and
Reference sections and to the CSV / `.pfact` exports.

**Class map** — the sequence as cells coloured by class. Each cell lists every
group's value (the ln P of the group's medoid run — a value a real run produced;
bold = the biggest group), the share of runs in it, and *other* = the share of runs
in piles too small to be a group. `≤0` / `≥20` marks a group sitting on a bound.
The reference loaded in the Reference section is written beneath each cell.
Hover a cell to trace the residue through the charts; click to inspect it.

**Branching profile** — ln P along the sequence as a line that splits where the
runs split. Dots are groups (size = share; ▼ / ▲ = group on the lower / upper bound),
coloured by class. A path from group *a* at residue *i* to group *b* at residue *i+1*
is as wide as the share of runs that are in both — so only paths the runs take are
drawn (those under 3% of runs, and runs in no group, are left out). Crossing paths
are neighbours trading values. The reference is drawn as dark diamonds in ochre
rings, dashed between neighbouring residues.

**Best run, medoid run, median, average and reference** — the candidates for
"the" profile as five lines: two real runs (best by cost; the medoid, closest
overall to all the others) and two per-residue summaries no run produced. Where
they part the residue is split, and the average falls between groups. With
*Tables* on, the values are listed per residue.

**Where the runs put each residue** — a density map: residue on x, ln P on y,
colour = density of the runs of the chosen basis (normalised per residue). Read a
column:

- one bright spot → **determined**;
- two or more spots → **split**; rings mark each group's centre, sized by its
  share;
- a spot on the top or bottom edge → **pinned**;
- a vertical smear → **undetermined**.

The coral line is the medoid. Click a column to open the residue in the
inspector.

**Group table** — the reportable per-residue result, one row per residue:

| Column | Content |
|---|---|
| Residue | amino acid + number |
| Class | determined / split / pinned / undetermined (`broad` in the CSV) / uncovered |
| Report (ln P) | determined/undetermined: `centre [q25–q75]`; split: every group as `centre (share)`, biggest first; pinned: the bound statement |
| Medoid | the medoid's value |
| IQR | interquartile range across the runs of the chosen basis |
| Agreement % | share of runs within ±1 ln unit of the main group's value (≥ 70% → determined) |
| Other % | share of runs in piles too small to be a group |
| Peptides | number of covering peptides |
| Block | resolution block number |

**Filter** by class with the selector; **CSV** exports the full table (one row per
group, with each group's IQR, share, run count, best cost, best run and medoid
run). Click a row to inspect the residue.

**Groups** (from the ExPfact 2 ensemble study; called "groups" in earlier
versions). A group is a cluster of runs at one residue, found by 1-D density
clustering (kernel-density mode seeking, equivalent to 1-D mean-shift): the
runs' values are smoothed with a Gaussian KDE on 600 points (kernel width
0.15 × the standard deviation of that residue's values); every hilltop is a pile
and every run joins the pile its value falls in (one hilltop → one group). Each
pile sits at its medoid value; the two closest neighbouring piles are merged
(smaller into bigger) while they are less than 1 ln P apart. Piles holding < 10% of the runs are not
groups: their runs are counted as *other*, not pushed into a distant group. A
group's value is its **medoid** — the ln P of its most central run.

**Classification rules**, checked in this order:

1. a value within 0.05 of a bound counts as "on the bound"; a group sits on a
   bound when at least half its runs do; such a group holding **> 70%** of the
   runs → *pinned*;
2. **≥ 70%** of runs within ±1 ln P of the biggest group's value → *determined*;
3. ≥ 2 groups → *split*;
4. otherwise → *undetermined* (`broad` in exports).

The medoid run itself is chosen in a distance space that leaves out residues with
≥ 20% of all runs on a bound (a bound is a limit, not a measurement).

### 7.3 Coupling

Loads on opening (a few seconds for large proteins).

**Verdict** — how many residue pairs compensate strongly, how much better the
sum of the tightest pair is determined than either value, how many pairs of split
residues have linked group choices, and how many locked sets exist.

**Locked sets** — split residues whose group choices practically fix each
other (Cramér's V ≥ 0.8 and permutation p < 0.01). Each card lists the residues
and their **joint states**: share of runs, the ln P of each residue in that state,
and the best cost reached. Joint states with nearly equal best costs are equally
good answers — **report the group together**, not the residues separately.
Example (GR1): residues 42/45 are either 10.26/8.52 (58% of runs) or 6.18/11.20
(41%), and the data cannot choose.

**Residue correlation across runs** — Pearson r between every pair of free
residues over the indistinguishable runs (teal = negative, coral = positive).
Negative off-diagonal cells are compensating pairs: when one residue is assigned
more protection, its neighbour gets less. They cluster near the diagonal because
only neighbours share peptides.

**Compensating pairs** — strongest anticorrelations (r ≤ −0.5):

| Column | Meaning |
|---|---|
| r | correlation across runs |
| Sum spread ratio | SD of the pair's sum ÷ what it would be if the two varied independently. Below 1 = the sum is better determined than either value |
| Gap | distance in sequence |
| Same block | whether both residues are in the same resolution block |

The caption gives the median correlation between sequence neighbours.

**Linked group choices** — every pair of split residues whose groups are associated
(Cramér's V ≥ 0.3, permutation p < 0.01, 500 permutations), with V, p, gap and
whether the pair is locked.

*In the desktop app (fletApp, DIVE page)* the correlation map is interactive.
Labels read amino acid + number (`K23`); lines mark resolution-block edges and
coloured strips along the top and right show each residue's class. Controls: hide
weak cells (|r| ≥ 0.3 / 0.5), order residues by sequence or by clustered
correlation, block edges on/off, lower triangle only. **Tap a cell** to open the
pair: ln P of one residue against the other over the runs (coloured by cost or by
their groups), r, the sum-spread ratio, same block and Cramér's V. **Tap an amino-acid
label or a diagonal cell** to open the residue: its ln P across the runs by
group, its correlation with every other residue (tap a bar to open that pair),
ln P against cost, its strongest partners, the peptides that cover it with their
uptake curves, and its value in each run cluster. Rows of the pair tables select
pairs the same way.

### 7.3b Clusters

Whole runs grouped by their profiles with the method validated in the ExPfact 2
ensemble study: each residue z-scored across the runs → PCA to 80 % of the variance
→ HDBSCAN (minimum cluster size 2 % of the runs, at least 10). Two checks decide
whether a cluster is real: the same pipeline on a **column-shuffled copy** (no
families can exist there) must find none, and the cluster must **come back under
bootstrap** (30 subsamples of 80 % of the runs, mean Jaccard ≥ 0.75). Settings:
minimum cluster size, PCA variance, bootstrap repeats, and the map (PCA, or t-SNE
for display only — clusters are always computed in PCA space). The method was
validated on **all runs**; with the *Good runs* basis there are usually too few
runs to form clusters.

- **Verdict** — one main crowd plus small local groups / one crowd / not
  reproducible / not reliable (the shuffled copy clusters too).
- **Cluster map** — one dot per run; diamonds are cluster centres (medoid on raw
  ln P), the star is the reported medoid. Tap a run to draw its profile; tap a
  diamond to focus its cluster.
- **Cluster profiles** — median ln P per cluster with the middle 50 %; shaded
  residues are where a small cluster differs from the main one by ≥ 1 ln P.
- **Stability** — every bootstrap Jaccard value per cluster, with the 0.75 and
  0.50 lines. Tap a column to focus that cluster.
- **PCA scree** — per-component and cumulative variance.
- **Cluster table** — size, centre run, costs, stability and defining residues;
  click a row to focus the cluster. Exports: run labels CSV, cluster table CSV
  (all Jaccard values), each centre run as a `.pfact`.

Clustering does not replace the medoid or the per-residue group table: real
clusters are the main crowd (centred on the reported medoid) plus small groups in
which a few neighbouring residues take another value.

### 7.4 Reproducibility

**Are there families of solutions?** — Ward hierarchical clustering of whole
profiles (free, non-pinned residues, all runs) scored by silhouette for k = 2–6,
compared with the same clustering of a **column-shuffled null** (each residue's
values shuffled independently across runs: every per-residue distribution is
kept, every relation between residues is destroyed).

- If the real silhouette does not beat the null (the usual case), the verdict
  reads **No global families**: any partition of whole profiles is arbitrary and
  follows single ambiguous residues. Read ambiguity per residue and per locked
  group instead.
- If it clearly beats the null, the verdict flags real structure among residues.

The caption states how many principal components are needed for 80% of the
variance.

**Split-half reproducibility** (on demand — choose 10, 20 or 40 splits, then
**Run test**; a few seconds). The runs are split into two disjoint halves — two
independent campaigns — and the whole reporting pipeline (bootstrap filter,
best run, medoid, mean, group table) is redone on each half.

| Tile | Meaning |
|---|---|
| Group table: shares move by | average change in a split residue's group shares between halves (percentage points), and the worst residue |
| Same main group | share of split residues where both halves pick the same majority group |
| Medoid between halves | RMS ln P difference between the two halves' medoids, as a share of the difference between two random good runs, and how often the two medoids sit in the same group |
| Best run between halves | the same for the best run |

The box plot shows the per-split differences for best run, medoid and mean of
kept runs, with a dotted line at the typical difference between two random good
runs. The **verdict** says whether a single profile is reproducible on this
dataset or only the group table is. The mean is always the most reproducible rule
— and still not a solution of the model.

### 7.5 Reference

Compare the ensemble with an independent ln P profile (e.g. NMR).

1. Enter the path in **Reference profile** (`residue value` per line; sparse
   files, comments and `-1` entries are fine) and press **Compare**. **Clear**
   removes it. The path is remembered per dataset and shared with the Protection
   section.

2. **Censoring floor.** Many NMR references give one sentinel value to every
   residue that exchanges too fast to quantify. DIVE treats the minimum value as
   such a floor if it occurs ≥ 3 times and on ≥ 10% of the reference residues.
   Those residues are **censored**: they are not used for correlation/error, and
   are scored one-sidedly — did the profile place them at or below the floor?

**Tiles**: reference residues (quantitative + censored, or "no floor detected"),
medoid correlation (with Spearman, MAE, bias), **inside a reported group** (the
reference lies within some group's IQR ± 0.5 ln P), **band coverage** (reference
inside the 5–95% range of indistinguishable runs).

**Verdict** (when it applies) — if a per-residue summary correlates best with
the reference, DIVE reminds you that it fits the data worse than the best run:
averaging pulls values toward the middle, which can look closer to a reference
without being a solution. Report it as an ensemble summary, never as the fitted
model.

**Fit against the reference** — the medoid over the 5–95% band, with reference
residues as circles: **filled** = inside a reported group, **hollow** = outside
every group (a confident miss that no choice of representative can fix);
censored residues as grey downward triangles at the floor.

**Every profile against the reference** — Pearson r, Spearman ρ, RMSE, MAE,
bias, **profile SD** (compare with the reference SD in the caption to spot
flattened profiles), cost above best, and **fast residues found %** (censored
residues placed at or below the floor). Correlation is listed first because MAE
alone rewards flat profiles.

---

## 8. Differential view

Press `4`. Compares the datasets ticked **compare** in the drawer; the one with
**reference** selected is the reference, and every difference is
**"other minus reference"**. Select two or more states.

Tabs: **Peptide uptake**, **Residue protection**, **All states**. With three or
more states, a **Comparison** selector chooses which state-vs-reference pair is
shown.

### 8.1 Peptide uptake

Works with fitted runs and raw DynamX states alike.

**Matching controls** (filter row):

- **Match peptides by** — *Residue range* (same start–end) or *Sequence*.
- **Exposure matching** — *Strict — shared only* (only exposures present in all
  states), *Nearest within tolerance* (with **Tolerance %**), or *Interpolate onto
  reference*.
- **Uptake scale** — *As fitted*, *Convert to daltons*, *Convert to fraction*
  (each state converted with its own denominator).
- **Time** unit and logarithmic axis.

**Significance rule**:

- **Test**
  - *Automatic* — uses the hybrid test when replicate acquisitions are available,
    the threshold otherwise;
  - *Hybrid (replicates)* — a difference counts only if it exceeds a globally
    pooled confidence limit **and** passes its own two-sample test (Hageman & Weis,
    *Anal. Chem.* 2019). The pooled SD is estimated over every peptide and
    timepoint;
  - *Fixed threshold* — no replicate statistics; a difference counts when it
    exceeds the value you set. State that threshold in any caption.
- **Pooled limit %** (default 98), **Test α** (default 0.05), **Threshold**.

DIVE detects whether replicate acquisitions span the time course or sit within a
single exposure (usual for DynamX); in the latter case summed uptake is tested
against the pooled variance rather than summed within a replicate.

**Woods plot** — each peptide as a horizontal bar spanning its residues at the
height of its uptake difference; the grey band is the significance limit (peptides
inside it are indistinguishable from no change). A badge counts significant
peptides. Controls: **Statistic** (*Summed over all exposures* or a single
exposure), **invert (protection up)**, **show fitted difference** (the difference
predicted by the two fits, for fitted runs). The table lists start, end, sequence,
difference, limit, p and significance.

**Difference map** — every peptide at every exposure; colour = direction and
magnitude, dots = differences the test accepts.

**Export differential uptake (CSV)** — every peptide's differences, limits,
p-values and verdicts.

**Comparability check.** Differencing fractional uptake against raw daltons, or a
back-exchange-corrected run against an uncorrected one, produces a number with no
physical meaning. DIVE stops and opens a dialog listing exactly what differs, with
options: *Convert every state to fractional uptake*, *Convert every state to
absolute uptake (Da)* (each state with its own denominator), or *Compare as they
are (not recommended)*. If you override, a warning stays on screen with **Re-enable
the check**.

### 8.2 Residue protection

Needs at least two fitted runs.

Controls:

- **Interval** — *Ensemble bootstrap* (both solution ensembles are resampled and
  the difference distribution built per residue; with **Resamples**) or *Normal
  approximation*;
- **Confidence %** of the interval;
- **Effect floor** — a difference smaller than this (in the displayed unit) is not
  reported even if resolvable;
- **Unresolved IQR** — residues whose ensemble IQR exceeds this in either run are
  excluded from verdicts;
- **Protection** unit (filter row). Free energies from runs fitted at different
  temperatures are refused.

**Differential protection** — Δ per residue with its confidence interval;
significant residues are marked; shaded stretches are residues one or both runs
cannot determine (excluded from the verdict). Table: residue, amino acid, Δ,
CI low/high, status. **Export differential protection (CSV)**.

### 8.3 All states

**Protection across states** — a heatmap with one row per state. **View**:
*Absolute* (darker = more protected) or *Difference from first* (anchored at
zero). **Statistic**: *Mean*, *Median* or *Best*.

---

## 9. Units and scales

**Protection**: ln(P), log₁₀(P), ΔG in kJ·mol⁻¹ or kcal·mol⁻¹ (ΔG = RT·ln P, always
with each run's own fitted temperature). The Replicate ensemble view works in
ln P throughout, because its classification thresholds are defined in ln units.

**Uptake**: *as fitted*, daltons or fraction. Conversion uses the most faithful
denominator available: the fitted D_max for a back-exchange run, the empirical
MaxD from the DynamX source otherwise, and the theoretical amide count only as a
last resort (labelled as an upper bound, because it ignores back-exchange loss).

**Cost**: the optimiser's own objective, Σ squared residuals over all valid
(peptide, exposure) points ÷ number of peptides — Da² for daltons fits. "Typical
residual" converts it to a per-point value: √(cost × peptides ÷ points).

**Time**: seconds, minutes or hours; the model is always evaluated in hours.

---

## 10. Exports

| Where | Button | File |
|---|---|---|
| any chart | toolbar camera icon | SVG of the chart (vector) |
| Single result → Protection | **CSV** | `<prefix>_protection_profile.csv` — per residue: status, coverage, every series, every band percentile |
| Single result → Protection | **Report** | `<prefix>_report.txt` — provenance, settings, fit metrics, worst peptides, the replicate-ensemble summary (runs scored, cost check, indistinguishable runs, best run, medoid, residue classes, every profile's cost), warnings |
| Ensemble → Summary | **Medoid .pfact** | `<run>_medoid.pfact` — the representative profile in ExPfact format (`resnum lnP`) |
| Ensemble → Summary / Residues | **Group table CSV** | `<prefix>_group_table.csv` — one row per group: residue, class, block, peptides, medoid, median, IQR, agreement, bound statement, group centre/IQR/share/runs/best cost/best run/medoid run |
| Differential → Peptide uptake | **Export differential uptake (CSV)** | `differential_uptake.csv` |
| Differential → Residue protection | **Export differential protection (CSV)** | `differential_protection.csv` |

---

## 11. Recommended workflow and how to report results

1. **Load** the run (Workspace → Scan → Add; pick the final annealing stage).
2. **Check the warnings** in the Workspace and at the top of each view. A
   reconstruction mismatch means measured and predicted values must not be
   compared.
3. **Single result → Fit quality.** Is the fit adequate? Are a few peptides
   dominating the residuals? Check them in **Uptake**.
4. **Replicate ensemble → Summary.** Note the number of indistinguishable runs,
   the medoid, and how badly the averages fit.
5. **Residues.** Read the group table; open split and pinned residues in the
   inspector.
6. **Coupling.** Note locked groups — they must be reported as joint states.
7. **Reproducibility.** Confirm there are no global families; run the split-half
   test to learn whether a single profile is reproducible on this dataset.
8. **Reference** (if you have NMR). Check correlation first; look at hollow
   (confident-miss) residues.
9. **Export** the group table, the medoid `.pfact` and the run report.

**What to report** (the rule the ensemble study arrived at on GR1, GR3 and T4):

- **Primary result: the per-residue group table.** Determined residues with a
  value and range; split residues with every group and its share; pinned residues
  as bounds; locked sets as joint states. This is what a second campaign
  reproduces.
- **One representative profile: the medoid** of the indistinguishable runs,
  presented as *one solution that fits the data*, not *the* solution. On large
  proteins, do not read single residues of any one profile without the table.
- **Do not** report the best run (the least reproducible choice, and an arbitrary
  pick among equals) or an average as the profile (it does not fit the data). An
  average may be quoted as an ensemble summary, labelled as such.
- Choose the kept set with the peptide bootstrap, not a fixed top-N%, and use at
  least ~500 replicates.

---

## 12. Glossary

| Term | Meaning |
|---|---|
| **Replicate / run** | one independent repeat of the fit from its own starting point (`<stem>.pfact`, `.Dpred`) |
| **Indistinguishable (kept) runs** | runs that beat the best run in ≥ *P* (default 5%) of peptide bootstrap resamples |
| **Peptide bootstrap** | resampling the peptides with replacement (4000 times) and re-summing each run's per-peptide squared residuals |
| **Medoid** | the kept run with the smallest summed Euclidean distance (over free, non-pinned residues) to all other kept runs |
| **Free residue** | exchangeable and covered by at least one peptide |
| **Group** (earlier: group, mode) | a cluster of runs placing a residue at a similar ln P (a KDE mode holding ≥ 10% of runs, ≥ 1 ln P from its neighbour) |
| **Determined / split / pinned / undetermined** | see §4.4 and §7.2 |
| **Agreement** | share of runs within ±1 ln unit of a residue's main group |
| **Resolution block** | consecutive residues seen by exactly the same set of peptides |
| **Compensating pair** | two residues strongly anticorrelated across runs; their sum is better determined than either |
| **Cramér's V** | association between two residues' group choices (0 = independent, 1 = one fixes the other) |
| **Locked group** | residues with V ≥ 0.8; reported as joint states |
| **Column-shuffled null** | the ensemble with each residue's values permuted independently |
| **Split-half** | two disjoint halves of the runs, analysed as independent campaigns |
| **Censoring floor** | the sentinel value an NMR reference gives to residues too fast to quantify |
| **Cost** | Σ squared residuals ÷ number of peptides (the optimiser's objective) |
| **`diff.list` cost** | mean over peptides of each peptide's MSE — a different metric; `all.sp` is ranked by it, the ensemble view is not |
| **τ** | effective post-labelling (back-exchange) time per peptide |
| **kint reference** | the intrinsic-rate model (3Ala or PDLA); DIVE infers which one the fit used from its own predictions |

---

## 13. Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `DIVE needs fastapi and uvicorn…` at start | wrong interpreter. `conda activate exPfact-v2`, or set `DIVE_PYTHON`. |
| `npm was not found` | the interface is not built and Node.js is missing. Install Node 18+, or copy a built `frontend/dist`. |
| `address already in use` | another server on the port. Use `DIVE_PORT=8765`, or stop the other process. |
| Browser shows a blank page / 404 | the server started before the build finished, or `dist/` is missing. Rebuild (`npm run build`) and restart. |
| Changes to the interface code don't appear | rebuild and restart; hard-refresh the browser (`Ctrl Shift R`). |
| "does not look like an ExPfact result folder" | the folder has none of `diff.list`, `all.sp`, `average.pfact`. Point at the run folder itself or scan its parent. |
| "No *_settings.txt found" | fit provenance unknown: measured data cannot be rebuilt, conversions are disabled. Keep the settings file with the results. |
| "The experimental source … could not be located" | the DynamX/.dexp path in the settings file does not exist on this machine. Put the input file at that path or next to the run folder. |
| "Reconstructed measured uptake … does not match the predicted matrix" | the data DIVE rebuilt are not what was fitted (different file, state or preprocessing). Do not compare measured and predicted for this run. |
| Ensemble view: "Only N replicate(s) found…" / "…have both a .pfact and a .Dpred" | the run did not keep its per-replicate files. The ensemble view needs them; Single result still works, with `all.sp` as the band. |
| Ensemble view: "…does not reproduce the optimiser's recorded cost…" | DIVE's rebuilt data differ from what the fit used; the ensemble is refused rather than analysed against the wrong data. Check the input files and settings. |
| "Profiles that are not runs cannot be scored" | the forward model could not reproduce the best run's stored prediction; averages are shown without a cost. Real runs are unaffected. |
| "kint reference … was assumed" | the reference model could not be inferred; recomputed curves use exPfact's default 3Ala. |
| Reference: "shares no residues with this run" / residue-count error | the reference file's residue numbering does not match the run's sequence. |
| Differential: a dialog about incompatible states | the states differ in scale, normalisation or back-exchange (or are different proteins). Choose a conversion, or cancel. |
| "Residue-level comparison needs two fits" | a raw DynamX state is selected; residue protection needs fitted runs. |
| Results look stale after re-running a fit into the same folder | runs are cached and re-read when the folder's files change; if in doubt, restart the server and add the run again. |
| Slow first opening of the ensemble view on a large protein | reading and re-scoring 1000 replicates takes a few seconds once; it is cached afterwards. The coupling and split-half tests take a few seconds more. |

---

## 14. For developers

**Tests**

```bash
conda activate exPfact-v2
python -m pytest DIVE/backend/tests            # 60 tests: science, API, ensemble
```

The ensemble tests check that re-scoring reproduces recorded costs, that the
`maxd_corr` N_j rescale is replayed, and that GR1 reproduces the ensemble study
(474 kept runs, best run 787, medoid 824, 29 residues with ≥ 2 groups, the four
locked pairs, 11/18 NMR residues inside a group). Tests skip automatically when
the benchmark result folders are not present.

**Interface smoke test** (boots the built bundle in jsdom against a running
server and walks every view and section):

```bash
cd DIVE/frontend
DIVE_URL=http://127.0.0.1:8000 DIVE_SMOKE_RUN=/path/to/a/run/folder npm run smoke
```

**HTTP API** (all `POST` with a JSON body unless noted; interactive docs at
`/docs` while the server runs):

| Endpoint | Purpose |
|---|---|
| `GET /api/health`, `GET /api/capabilities` | status; which optional ExPfact components are available |
| `/api/browse`, `/api/scan`, `/api/run`, `/api/reload` | filesystem browsing, run discovery, run details, cache reset |
| `/api/dynamx/states` | states in a DynamX export |
| `/api/absolute/{profile, uptake, fit-quality, ensemble, coverage, back-exchange, replicate, envelope}` | single-result analyses |
| `/api/ensemble/{overview, coupling, branches, structure, split-half, reference}` | replicate-ensemble analyses; body `{path, keep_p, runs}` (`runs`: `"good"` default or `"all"`; + `n_splits`, `reference`) |
| `/api/differential/{uptake, protection, matrix}` | differential analyses |
| `/api/export/{profile.csv, group-table.csv, medoid.pfact, differential-uptake.csv, differential-protection.csv, run-report.txt}` | downloads |

**Where things live** — see the *Layout* section of `README.md`. The science is
in `backend/core/`: `replicates.py` (loading and re-scoring every replicate,
gated forward model) and `identifiability.py` (bootstrap filter, medoid, groups,
coupling, null test, split-half, reference comparison); the ensemble screens are
in `frontend/src/components/ensemble/` and `frontend/src/views/EnsembleView.tsx`.

---

*Part of the exPfact suite. Developed by PACI Lab. Licensed under the GNU General
Public License v2.0 (GPL-2.0).*
