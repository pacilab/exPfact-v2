# ExPfact 2 — Flet GUI: complete guide

This document describes everything in the Flet desktop app (`fletApp/`, started with `python main.py`), page by page
and control by control. Most of it is about **DIVE**, the analysis section.

Contents

1. [Starting the app](#1-starting-the-app)
2. [The window: navigation rail, header, console, status](#2-the-window)
3. [Fit — run ExPfact](#3-fit--run-expfact)
4. [MD → Pfact](#4-md--pfact)
5. [Pfact → Dpred](#5-pfact--dpred)
6. [Isotopes](#6-isotopes)
7. [DIVE — overview](#7-dive--overview)
8. [DIVE — header controls, dataset drawer, residue inspector](#8-dive--header-controls-dataset-drawer-residue-inspector)
9. [DIVE — Workspace](#9-dive--workspace)
10. [DIVE — Results](#10-dive--results)
11. [DIVE — Differential](#11-dive--differential)
12. [DIVE — how every chart behaves](#12-dive--how-every-chart-behaves)
13. [DIVE — words and colours used](#13-dive--words-and-colours-used)
14. [Utilities](#14-utilities)
15. [Settings](#15-settings)
16. [Saving files](#16-saving-files)
17. [Keyboard shortcuts](#17-keyboard-shortcuts)
18. [Where things are stored](#18-where-things-are-stored)

---

## 1. Starting the app

```bash
conda activate exPfact-v2          # or use /home/shalash/miniconda3/envs/exPfact-v2/bin/python
cd fletApp
python main.py                     # desktop window
python main.py --web               # same app in the browser
```

The window opens at 1480 × 920 (minimum 1100 × 680). The working directory becomes the **results directory** from
Settings, so every script the app starts writes its files there.

---

## 2. The window

### 2.1 Navigation rail (left)

| Entry | Page |
|---|---|
| **Fit** | Fit protection factors to HDX-MS data (`exPfact.py`) |
| **MD → Pfact** | Protection factors from an MD trajectory (`MD2Pfact.py`) |
| **Pfact → Dpred** | Predict uptake from protection factors (`pfact2dpred.py`) |
| **Isotopes** | Isotopic envelopes (`Hisotope.py`, `isotopic_envelope.py`) |
| **DIVE** | Analysis of results (in-process, no scripts) |
| **Utilities** | Conversions, cross validation, statistics, clustering, synthetic data, HXMS |
| **Settings** | Paths, bounds, defaults, colours (pinned to the bottom) |

At the top of the rail: the ExPfact logo, "HDX-MS protection factors", and a **menu button** that collapses the
rail to icons only (or expands it again). The choice is remembered. At the bottom: "PACI Lab · Univ. of Bologna".

### 2.2 Header (top of every page)

- **Page title and subtitle** (on DIVE the subtitle shows the current DIVE view and dataset, e.g.
  "Results · stage4").
- **Page controls** (only DIVE has them; see §8).
- **Status pill** — appears while a script runs:
  - a progress ring, the script name and the elapsed time;
  - during a fit: `replicates · 34 / 100 · about 4 min left`, or for annealing
    `Stage 2 of 4 · 132 / 400 · about 2 min left`. Stage 1 shows "(this stage only)" because stage 1 (random
    search) is much slower than the rest, so the rest of the run cannot be estimated until stage 2 starts.
  - The count comes from the `.pfact` files written by this run (older files in the folder are ignored). The time
    left is "remaining replicates × average time per replicate", shown only after the first batch of `cores`
    replicates has finished.
  - The same fraction drives the progress bar in the OS taskbar.
  - When the run ends the pill turns into a tick (success) or an error mark.
- **Folder button** — opens the results directory in the file manager.
- **Console button** — shows / hides the console (also Ctrl+`).
- **Sun / moon button** — light / dark theme (remembered).

### 2.3 Console (bottom)

A collapsible log of everything the app runs:

- the exact command line of each script (`$ python exPfact.py --dynamix … `), its output and errors, coloured by
  kind (command, error, success, info);
- a dot and a line count when new lines arrive while it is collapsed;
- **Save** (writes the session to the logs folder), **Clear**, and **Show / hide**.

### 2.4 Output files panel

After a script finishes, its page lists the files it wrote (anything modified since the run started, up to two
folder levels deep). PNG figures appear as clickable thumbnails (click to enlarge, zoom and pan in a dialog); other
files can be opened with the system viewer, or their folder opened.

### 2.5 Messages and dialogs

- **Toasts** at the bottom: short confirmations ("Saved …", with an **Open folder** button after a save), warnings
  and errors.
- **Dialogs** for confirmations ("Run anyway?"), input errors, and the save dialog (§16).

---

## 3. Fit — run ExPfact

Title "ExPfact fitting". The left column is the form; the right column is a live **data overview**. A bar at the
bottom holds **Preview command** and **Run ExPfact fitting** (Ctrl+Enter).

Every field shows the matching `exPfact.py` option in its label, e.g. "Replicates (--rep)".

### 3.1 Input data

- **Input type**: *DynamX CSV* or *Legacy .dexp + .ass*.
- DynamX mode:
  - **DynamX CSV (--dynamix)** — cluster or state export; the format is detected and shown as a chip.
  - **Experimental state (--state)** — filled from the file.
  - **Normalization (--norm_method)** — *No normalization (raw Da)* (default), *Theoretical MaxUptake × D2O%*,
    *Fully deuterated reference*. (The internal codes 3 / 1 / 2 are unchanged.)
  - **D₂O (--d2o_perc)** — shown only for the theoretical MaxUptake option.
  - **Time unit in CSV** — min, sec or hr.
  - Raw Da (normalization 3) is the scale ExPfact 2 fits natively; back-exchange correction is optional and,
    when on, forces normalization 3 (switching it off restores the previous choice).
- Legacy mode: **Dexp file (--dexp)**, **Assignments file (--ass)** and the **Uptake scale of the .dexp
  (--dexp-scale)**, preset from the values (all ≤ 1 → fraction, rescaled to Da by each peptide's amide count).
- **Sequence file (--seq)**.
- **Fit weights file** switch and **Weights file (--weights)** (a .dexp-shaped file of per-peptide/time weights).
- **Load settings…** (top right of the card) fills the whole form from a previous run's `*_settings.txt`.

### 3.2 Experiment & run

- **Temperature (--temp)** in K; **pH (--pH)** — used as entered, no pD correction is applied (correct your
  pH-meter reading yourself if needed).
- **Harmonic penalty (--harm)**; **Replicates (--rep)**.
- **Cores (--ncores)** — default a quarter of the machine's cores.
- **Output prefix (--out)** — also copied to Utilities → Statistics.
- **N-terminal exclusion (--n-term-exclude)** — exclude the 1st residue, or the 1st and 2nd.
- **Peptide exclusion (--exclude)** — **Select peptides…** opens a list of all peptides (index, range, length,
  sequence) with a search box (sequence, index or range like `12-25`), **Include all**, **Exclude all**,
  **Invert**, and a counter. The text next to the button says how many are excluded.
- **Regularization annealing** switch — multi-stage fit with a decreasing harmonic penalty:
  - **Configure…** opens the annealing dialog: number of stages (2–8), stage-1 random search steps (default
    10 000), and per stage the harmonic term (defaults 1e-6, 1e-8, 1e-10, 1e-12, 1e-14), the perturbation std
    (stage 1 none; then 1.5, 1.5, 2.0, 2.5), replicates (default 100) and top % (default 50). **Update** rebuilds the
    table for a new number of stages. Saving writes a JSON config used as `--anneal-config`.
  - **Load existing…** uses a saved config.
  - With annealing on, Harmonic penalty, Replicates and the Initialization card are disabled (the stages set them).

### 3.3 Back-exchange correction (switch in the card header, `--bx-correct`)

Turning it on forces normalization to raw Da. Options:

- **Strategy (--bx-mode)**: *Based on MaxD* or *No MaxD (joint fit)*.
- **MaxD source** (MaxD strategy): *Last timepoint as MaxD* or *MaxD file (.mxd)* → **MaxD file (--maxd)**, one
  absolute-uptake value per peptide.
- **Quench pH (--quench-ph)** 2.5, **Quench temperature (--quench-temp)** 273.15 K.
- **τ lower / upper bound (--tau-lower / --tau-upper)** in minutes (3 / 15).
- **Drop last timepoint from fit (--bx-joint-drop-last)** (joint fit only).
- A line under the options explains what the chosen strategy does; outputs then include `.tau` and `.bx_pct`.

### 3.4 Initialization

- **Initial ln P file (--pfact)** with **Pfact file**.
- **Perturb initial values (--perturb-std)** with **Std** and **Distribution (--perturb-dist)** normal/uniform
  (only with a pfact file).
- **Random search (--rand)** with **Search steps**. A pfact file and random search exclude each other.

### 3.5 Optimizer

- **Optimizer method (--method)**: trust-constr, L-BFGS-B, Powell (default from Settings).
- **Tolerance (--tol)** — resets to the method's default when the method changes (1e-10, 1e-6, 0).
- The ln P bounds from Settings are shown below.

### 3.6 Data overview (right column)

Appears as soon as the data are readable; before that, a drop zone offers **Choose DynamX CSV** /
**Choose .dexp file**.

- Header: dataset name and a short description.
- **Eight tiles** (all computed only from the peptides used in the fit, and updated immediately when peptides are
  excluded): Peptides (used of total, length range), Time points, Sequence coverage, Redundancy (mean peptides per
  covered residue), Peptide length, Missing values (e.g. a peptide measured at 13 of 18 time points has 5 missing),
  Uptake range, Used in fit.
- Notes (e.g. gaps in coverage) and, when values are missing, **View / fill missing values…** — the *Dexp viewer ·
  NaN filling* dialog: a grid of peptide × time values; fill missing cells by *Interpolation (PCHIP)* or *Kinetic fit
  (1-phase)* (temperature and pH for the kinetic fit), **Fill NaN cells**, **Revert**, edit one cell (**Set**,
  **Set NaN**, with **Allow editing measured cells**). Saving offers to write a filled copy and switch the fit to it.
- **Uptake data** card: *Uptake curves*, *Coverage map* or *Uptake heatmap*; **Log time axis**; for the coverage
  map a **Colour by time** slider.
- **Peptide explorer**: step through peptides (arrows or slider); shows the range, the sequence, facts, the
  peptide's uptake curve, and **Use this peptide in the fit** (the same as excluding it).

### 3.7 Running

- **Preview command** shows the full `exPfact.py` command.
- **Run ExPfact fitting** checks required fields (an "Input error" dialog lists what is missing) and is disabled
  while the loaded data cannot be fitted (the reason is shown in the overview). Each run writes into its own
  folder, `results/<prefix>` (or `<prefix>_2`, …), and a plain fit then builds its replicate ensemble there so
  DIVE can open the folder.
- Progress: see the status pill (§2.2). Output files: §2.4.

---

## 4. MD → Pfact

"Protection factors from MD — Estimate ⟨ln P⟩ per residue from a trajectory (Best–Vendruscolo model)".

- **Trajectory**: **PDB file (--pdb)**, **DCD trajectory (--dcd)**.
- **Model** (ln P = β_c·N_c + β_h·N_h, averaged over frames): **β_c (--bc)** 0.35 (heavy contacts), **β_h (--bh)**
  2.00 (H-bonds), **Frame step (--step)** 100, **Output prefix (--out)**.
- **Notes**: contacts and H-bonds are counted on every step-th frame; results go to `<prefix>.pfact`.
- **⟨ln P⟩ profile**: the plot after the run, with a residue slider.
- **Calculate protection factors** runs `MD2Pfact.py`.

---

## 5. Pfact → Dpred

"Predict deuterium uptake — Forward model: protection factors → peptide uptake curves".

- **Inputs**: Pfact file (--pfact), Assignments (--ass), Times (--times), Sequence (--seq).
- **Conditions & output**: Temperature (--temp), pH (--pH), Replicates (--nrep), Noise ε (--eps), N-terminal
  exclusion, **Absolute deuterium counts (--absolute)** (default normalised 0–1), **Output prefix (--out)**.
- **What this does**: intrinsic rates for the sequence; each peptide's uptake at the given times; ε > 0 with several
  replicates makes noisy synthetic data.
- **Predict D-uptake** runs `pfact2dpred.py`.

---

## 6. Isotopes

"Isotopic envelopes — Peptide isotope patterns, protonated and during labeling".

- **Fully protonated envelope** (`Hisotope.py`): **Peptide sequence (--seq)**, **Charge (--z)**, **Calculate**.
- **Time-dependent envelope** (`isotopic_envelope.py`): mode **Predict** or **Compare**; Assignments, Sequence,
  Pfact, Times files; **Labeling temperature (--T_label)**, **Labeling pH (--pH_label)**, **Peptide index (--pep)**,
  **Charge (--z)**, **Output prefix (--prefix)**; in Compare mode also **Quench temperature (--T_quench)** and
  **Quench pH (--pH_quench)**. **Calculate / compare envelopes**.
- **Modes**: Predict = envelopes of one peptide over the labeling times from its ln P; Compare = also models
  back-exchange at the quench conditions.

---

## 7. DIVE — overview

**DIVE (Deuterium Interactive Visualization Engine)** is the analysis section. It reads ExPfact result folders
**in place** (nothing is copied) and answers: what do the data determine, what do they only allow, and how do states
differ. It uses the same science code as the DIVE web app (`DIVE/backend`), called directly inside the app — no
server, no browser.

The central idea: an ExPfact fit is not one answer but an **ensemble of replicate runs** (each started from a
different point). Many runs fit the data equally well, so DIVE reports, per residue, whether the runs agree
(determined), fall into separate groups (split), sit on a bound (pinned) or spread out (undetermined), and which
whole-run profile to report.

DIVE has three views, switched in the header:

| View | Purpose |
|---|---|
| **Workspace** | Load ExPfact runs and DynamX exports, manage the loaded datasets |
| **Results** | Everything about one fitted run: profile, residues, fit quality, data, coupling, clusters, reproducibility, reference, back-exchange |
| **Differential** | Compare states: peptide uptake differences, residue protection differences, all states side by side |

Every replicate is always used (there is no "good runs" subset).

---

## 8. DIVE — header controls, dataset drawer, residue inspector

### 8.1 Header controls (top right, DIVE only)

- **Sidebar button** — shows / hides the dataset drawer.
- **Workspace | Results | Differential** — the view switch.
- **Reload** (circular arrow) — drops cached runs and re-reads the folders (use after a run folder changed on
  disk).
- The header subtitle shows the view and the active dataset.

### 8.2 Dataset drawer (left column)

"Datasets (N)" and one card per loaded dataset:

- a colour bar (the dataset's fixed colour, used in comparisons),
- the name, and "68 peptides · 1000 runs" (or "DynamX state"), plus a warning count if any,
- **compare** checkbox — include this dataset in the Differential view,
- **reference** radio (visible when compared) — the state the others are compared against.

Click a card to make it the **active dataset** (the one Results shows). The active card is highlighted.

### 8.3 Residue Inspector (right side panel)

Opens when you **pin** a residue (tap a residue in any residue chart, the residue strip, a table row, or
**Inspector** in the Coupling residue view). It shows, for that residue:

- the amino acid and number, its class (coloured chip) and what the class means;
- a histogram of its ln P across all runs, with the middle run's value as a dotted line;
- its groups ("2 groups" / "One group"), **sorted by share of runs, biggest at the top**: each
  group's value, share of runs, run count and IQR; the group holding the middle run is tagged **middle run** and
  the group holding the overall best (lowest-cost) run is tagged **best run** (both tags when they agree; no tag when
  that run sits in "Other" at this residue). Each group's colour
  follows that rank (biggest = accent colour) and matches its shaded IQR band in the histogram;
- "Other": the share of runs in piles too small to be a group (under 10 % of runs each), when at least 0.5 %;
- best cost per group, in the same order (are the groups equally good fits?); for split residues it adds "The data
  do not choose between groups; read their shares, not a single value";
- facts: middle run value, best run value, median · IQR, share on the lower / upper bound,
  reporting peptides (those that measure it; its own first-amide peptides excluded), resolution block (residues seen by exactly the same peptides — the data fix only their
  combination);
- **‹ ›** step to the previous / next residue; **×** closes the inspector (unpins the residue).
- **Resize**: drag the inspector's left edge (the cursor turns into ↔ and the edge lights up) — 300 px up to
  900 px or 70 % of the window; double-click the edge to reset to 400 px. The width is remembered across restarts.

---

## 9. DIVE — Workspace

### 9.1 Banner

The DIVE logo, "DIVE — Deuterium Interactive Visualization Engine" and the slogan
**"What ExPfact can tell you about your HDX-MS data, let's DIVE!"**

### 9.2 Add ExPfact results

- **Browse for results folder…** — opens the system folder dialog (it starts in the last folder you used). Pick
  the folder that holds an ExPfact result; DIVE then looks at what you picked:

  | You picked | What happens |
  |---|---|
  | one result folder (contains `diff.list`, `all.sp` or `average.pfact`) | added straight away; a message confirms it |
  | an annealing run (the folder with `stage1 … stageN`) | one row with a **Stage** selector (final stage pre-selected, each stage with its harmonic term) and **Add** |
  | a folder holding several results (e.g. a protein or project folder) | "N results in this folder" — one row per result (path, residues · peptides · accepted of replicates · raw Da or fractional · BX corrected · state), each with **Add** |
  | a folder with no results in or below it | a message saying so, and what a result folder must contain |

- **…or paste a folder path** — type or paste a path and press Enter or **Add**; the same rules apply.
- Rows already loaded show **Added**; adding the same result twice just says it is already loaded.
- Datasets are named after their folders so proteins stay distinct, e.g. `GR1/anneal_bx_maxd · stage4`.
- Results are read in place — nothing is copied.

### 9.3 Add a DynamX export directly

For peptide-level differential analysis without any fit:

- **DynamX CSV**, then **State**, **Normalisation** (*No normalisation (raw daltons)*, *Theoretical MaxUptake ×
  D₂O%* with **D₂O %**, *Fully deuterated reference*), **Time unit in file**, and **Add state**.
- Such a dataset has measured uptake but no ln P, so it is available only in Differential.

### 9.4 Loaded datasets

One card per dataset:

- an editable name (press Enter or click away to rename),
- its folder path,
- facts: residues, peptides, replicates (and how many are in `all.sp`), uptake scale (absolute Da or fractional),
  temperature, source;
- for DynamX states: "How the measured uptake was reconstructed" (expandable steps);
- warnings from loading;
- **Analyse** (opens Results for a run, Differential for a DynamX state) and **Remove**.

Colours are fixed when a dataset is added, so removing one never repaints the others. With nothing loaded: "No
datasets yet — add at least one ExPfact run to begin. Two or more states unlock the differential views."

---

## 10. DIVE — Results

Everything about the **active** run. At the top:

- **Dataset bar**: the name (hover for the folder path) and chips — residues, peptides, runs, **middle run**
  (e.g. run_s4_824), uptake scale, temperature.
- **Tabs** (they wrap onto a second line on narrow windows): Overview · Fit quality · Residues · Deuterium uptake ·
  Coverage · Coupling · Clusters & reproducibility · Reference · Isotopic envelopes.
- **Warnings** from loading, if any.
- **"What the ensemble determines" strip** (all tabs except Isotopic envelopes): one small cell per residue, coloured by
  class, with the sequence and residue numbers below and a class count legend. Hover a cell to highlight that
  residue in every chart; click it to pin it in the inspector.
- **Display row** (only on tabs where it matters):
  - *Protection* unit: ln(P), log₁₀(P), ΔG kJ, ΔG kcal (Overview);
  - *Uptake*: As fitted, Daltons, Fraction (Fit quality, Deuterium uptake);
  - *Time*: s, min, hr and **log time axis** (Deuterium uptake, Isotopic envelopes);
  - **show tables** — adds data tables / longer captions under charts.

The run's data load in two parts: the fit data (uptake, residuals, coverage) and the **ensemble overview** (every
replicate re-scored against the data — this takes a few seconds the first time; you see "Reading every replicate and
re-scoring it against the data…"). Runs with fewer than 10 replicates (or without per-replicate `.pfact` and `.Dpred`
files) have no ensemble: Overview then shows only the protection profile, and the ensemble tabs (Residues, Coupling,
Clusters, Reproducibility, Reference) explain why they are empty.

**Help ( ? ).** Cards with a **?** in their top-right corner (and tiles with a small one next to their title) open a
help window for that card, written for readers new to HDX-MS and ExPfact. Every window has the same four parts:
*What this shows*, *How to read it*, *How to interpret it*, *Watch out for*. Windows about residue classes also show
the class colour key in the palette chosen in Settings. Every card and tile of every Results tab has one, as do the
residue strip, the display row and the Residue Inspector (74 windows). The texts are in `ui/dive/help/`, one module
per tab (`overview.py`, `quality.py`, `residues.py`, `resolution.py`, `uptake.py`, `coverage.py`, `coupling.py`,
`clusters.py`, `reference.py`, `envelope.py`, `inspector.py`); edit a text there and restart the app.

### 10.1 Overview

1. **Four tiles**
   - **Runs** — the number of replicates; every replicate is used for the groups, classes, middle run, median and
     mean.
   - **Determined residues** — determined / free residues, with the split, pinned and undetermined counts.
   - **Parameters vs predictions** — the typical spread of a residue's ln P across runs, compared with how little the
     predicted uptake varies. A large ln P spread with a tiny prediction spread means the data cannot pin the
     parameters down individually.
   - **Resolution** — the number of resolution blocks, and how many resolve a single residue.
2. **Protection profile** — the main profile chart:
   - **Runs**: All / Top N / Top % (by cost) with **N runs** or **Top %**; **show runs** draws every run as a faint
     line.
   - **Summary lines**: **Middle run**, **Best**, **Average** (checkboxes, each in its own colour). The average is
     taken over the runs chosen in **Runs**; that same choice drives the average in "Which profile to report" and
     the dashed line in the Fit quality cost landscape.
   - **percentile band** — the spread of the runs.
   - **Reference profile** — a `.pfact` from NMR, MD or a known answer; **Overlay** draws it, **Clear** removes it.
     With a reference, an agreement table compares each line with it.
   - Markers are coloured by residue class; non-reportable residues are shaded.
   - **CSV** — the profile values in the current unit; **Report** — a plain-text run report (provenance,
     diagnostics, warnings).
3. **Which profile to report** — every candidate profile scored the same way (through the forward model, against
   the same data):
   - a bar chart of each candidate's cost above the best run (log scale; the recommended middle run highlighted);
   - a table: profile, run (or "not a run"), cost, % above best, runs fitting better, RMS distance to the middle run;
   - candidates: the middle run, the best single run, and **the average of the runs chosen in the protection
     profile** ("Average of all 1000 runs", "Average of top 10 runs", "Average of top 25% (250 runs)"…), re-scored
     whenever that choice changes;
   - **Middle run .pfact** — saves the middle run's profile.

### 10.2 Fit quality

1. **Tiles**: RMSE (measured vs predicted uptake), R² (with the number of peptide × time values), Bias (predicted −
   measured), Solutions kept (ExPfact's accepted solutions of all replicates).
2. **Per-peptide residuals of every run (*.diff)** — the `xmgrace *.diff` view: one thin line per run across the
   peptides, from the run folder's `.diff` files (RMS difference between predicted and measured uptake per peptide,
   `python/write.py` `write_diff`). Lines are coloured by how well the run fits overall (colour bar: run rank,
   1 = best; best runs dark and on top); the **best run** is a solid black line, the **middle run** dashed. A high,
   tight bundle = a peptide no run can fit (GR1: peptides 14 and 64); a wide spread = runs disagree there.
   **median and 25–75 % band** replaces the cloud by the median, the 25–75 % band and the min–max range;
   **log y axis**. Hover a peptide for its range, the best and middle run values, the median and the range over
   all runs. "No .diff files in this run folder" when there are none.
3. **Per-peptide fit residuals** — peptides ranked worst first; the five largest highlighted. Tap a bar to open that
   peptide's uptake curve (Deuterium uptake tab).
4. **Measured against predicted** — every peptide at every time; departure from the diagonal = a model problem,
   scatter = noise.
5. **Cost landscape** (with an ensemble):
   - verdict: the typical residual at the best fit, and whether the cost distribution has several peaks (distinct
     solution families);
   - **rank plot**: every run's cost above the best, best first, with a dashed line at the last run used for the
     Overview average (e.g. "Average: top 25% (250 runs) (≤2.2% above best)"); hover for the run name and how often
     it beats the best in peptide resamples;
   - **histogram** of final costs (peaks marked).
   - Without an ensemble, an "Optimiser cost across replicates" card shows the replicate costs instead.
6. **Fitted back-exchange** (runs fitted with back-exchange correction) — deuterium lost between quench and
   detection, per peptide, from the fitted τ; the mode and quench conditions are stated. Peptides at a τ bound are
   highlighted.

### 10.3 Residues

1. **Class map and group table**
   - One cell per residue, coloured by class. In each cell: the amino acid, every group's value (the middle run of
     that group; bold = biggest group) with its share of runs, and "other" = runs in piles too small to be a group.
     With a reference loaded, its value sits beneath.
   - Legend with class counts. Hover to trace a residue; tap to pin it.
   - **show group table** — the same result as rows: determined residues with a value and IQR, split residues with
     every group and its share, pinned residues with a bound. **Show** filter: all, determined, split, pinned,
     undetermined, uncovered. Click a row to pin the residue.
   - **Group table CSV** — one row per residue, made to be read directly (saved as e.g. `stage4_group_table.csv`):
     - **Residue** (e.g. `S2`), **Class** (Determined / Split / Pinned / Undetermined / Not fitted);
     - **Report** — what to report: determined `6.57`; split `11.56 (54%) or 8.11 (46%)`; pinned
       `≤ 0.05 (90% of runs)`; undetermined `not determined (median …, IQR …)`; not fitted with the reason
       (proline, N-terminus, no peptide);
     - **Groups**, then for each group, biggest first: **Group k lnP** (the group's middle value), **Group k runs %**,
       **Group k IQR** (q25–q75 inside the group);
     - **Other runs %** (runs in no group), **Agreement %** (runs within ±1 ln P of the biggest group);
     - **Middle run lnP / Middle run group** and **Best run lnP / Best run group** (which group each falls in, or
       "other");
     - **Reporting peptides** (peptides that measure the residue), **Block** (e.g. `2-5`) and **Block size**;
     - **Note** — only when it matters: report as a bound; middle and best run in different groups; ≥ 10 % of runs
       in no group; residues of a block share the same peptides (only their combined exchange is determined).
     ln P has 2 decimals, percentages are whole numbers. The in-app group table shows the same block range and size.
   - **Class map figure** (SVG / PNG 600 dpi / PDF) — the class map as a publication figure: title, class tally,
     rows of 24 cells with each group's ln P (bold = most common group), the share of runs per group and "other",
     ≤lower / ≥upper for bounds, hatched cells for residues that are not fitted, reference values under the cells,
     residue numbers every 5 and a class legend. White background, palette colours. Saved as e.g.
     `stage4_class_map.png`.
2. **Branch profile** — ln P along the sequence as a line that splits where the runs split:
   - one dot per group at each residue, at the group's ln P, sized by its share of runs and coloured by class;
     ▼ / ▲ = a group sitting on the lower / upper bound;
   - grey paths between neighbouring residues, as wide as the share of runs that take that path (a run in group a at
     residue i and group b at residue i+1); paths used by fewer than 3 % of runs, and runs in no group, are not
     drawn — so where the runs agree there is one line, and where they split it branches;
   - grey bands = residues not fitted; dashed lines = the ln P bounds; amino acids on the axis, numbers every 5;
   - a loaded reference shows as black diamonds in yellow circles, dashed between neighbouring residues;
   - hover for the groups of a residue; tap to pin it; Export gives the publication version.
3. **Where the runs put each residue** — a density map: for each residue, how the runs' ln P values are distributed
   (normalised per residue). One bright spot = determined; two = two groups (rings sized by share); a spot at the edge
   = pinned. The line is the middle run. A **colour bar** on the right gives the scale: relative density, where 1 is
   the residue's most common ln P value (each residue is scaled to its own peak). Tap a column to pin.

### 10.4 Deuterium uptake

**Deuterium uptake per peptide** — one framed panel per peptide, 12 per page (**‹ 1 / 6 ›**, or **Show all** after
picking peptides), in the style of the dexp comparison PDFs (`python/compare_results.py`):
- **points** = measured; **dashed line** = the prediction (best run) at the measured times; legend "Predicted" /
  "Measured";
- bold title per panel: *Peptide 12 (1–28): R²=…, r=…, ρ=…, RMSE=…* — the fit of that peptide (measured against
  predicted, t = 0 left out; shown when the peptide has at least 3 time points);
- light grid, y from 0, log time axis (Display row), legend at the upper left (exported pages add the minor grid
  of the PDFs; on screen it is left out because it makes a page about 4× slower to draw).
- **continuous prediction** (off by default) adds the forward model on a dense time grid as a thin solid line;
  **Time from / to** sets that grid (blank = the measured range).
- **Download** (↓ on the chart) asks what to save: **Current view**, **All peptides**, or **Choose peptides…** (a
  checklist with a filter and All / None), and the format: **PDF** (every page in one file), **PNG (600 dpi)** or
  **SVG** (one file per page, `_p1`, `_p2`, …). Pages hold 5 × 5 peptides on a white background with the dataset
  name and "Page k/N" on top.
- **show tables** (Display row; off by default) adds one table under the plots, **Peptides and uptake values**: every
  peptide × measured time — Peptide, Range, Sequence, Fit residual, Time, Measured, Predicted, Measured − predicted
  (units as in the Display row), with a CSV button. **Click a row** to plot that peptide on its own; **Show all**
  (top right) goes back to the pages.
Tapping a bar in Fit quality → residuals also opens a peptide here.

### 10.5 Coverage

How the peptides overlap along the sequence (this decides the resolution blocks, §10.3).

*Covers* vs *reports* (same colours in both cards: bold teal = reports, faint teal = first amide, orange dashed
= covers but does not report, grey = other peptides, green = block): a peptide covers every residue from its start to its end, but reports only from
start + `n_term_exclude` (the first amide loses its deuterium); prolines and the N-terminus are not fitted.

1. **Coverage map** — one row per peptide along the sequence, the first peptide at the bottom left; zoom to see which peptides constrain a region. Tiles:
   Coverage, Reporting coverage (after N-terminal exclusion), Mean redundancy, Peptide length. Gaps are listed.
   **Tap a residue** (or pin one anywhere in DIVE): peptides that **report** it are drawn bold, with their first
   (non-reporting) amide faint; peptides that **cover it but do not report it** (it is their excluded first amide)
   are dashed in the warm colour; all others turn grey; its **resolution block** is shaded. The legend gives the
   counts (e.g. "reports G11 (18)", "covers G11, does not report it (6)"). Hover a peptide for its span, reporting
   span and role.
2. **Resolution Block** — how the pinned residue can be singled out from the peptides (‹ › step along the
   sequence). Each peptide measures one number, the total deuterium of the residues it reports; adding (+) and
   subtracting (−) whole peptides can leave one residue, or a block of residues that are always measured together.
   - One sentence on top: *"E38 is resolved on its own. 4 ways to isolate it from the peptides"*, or for a block
     *"T36 can only be resolved together with its block T36–W37 (2 residues): every peptide that reports one of them
     reports all of them. 4 ways to isolate their sum"*; for a residue that is not fitted or never reported, why.
   - **Route 1 … Route 4** — the shortest combinations found (up to 4 peptides; the shortest length plus routes one
     peptide longer). One route is enough; several are independent checks.
   - The chart shows only the chosen route: one row per peptide with **+** or **−**, bold teal = the residues it
     reports, faint teal = its first amide; last row **= E38** in green. Below it the route as an equation, e.g.
     `pep58 − pep57 = E38`, `pep4 + pep27 − pep12 = T13`.
   - Note: a route shows that the data can single the residue out; its value comes from the fit, which uses all
     peptides at all time points at once. Measured peptides cannot simply be subtracted, because back-exchange is
     corrected residue by residue (each residue keeps exp(−kback·τ) of its deuterium, different in every peptide).
   GR1: every one of the 29 blocks has a route (20 with two peptides, 8 with three, 1 with four). The block always
   equals DIVE's own resolution block (checked; a warning appears if they ever differ). The routes are indexed once
   per dataset (about 0.07 s for 68 peptides).
3. **Redundancy per residue** — faint teal bars = peptides covering a residue; solid teal bars = those that report it
   (same colours as the two cards above; the first
   residue of each peptide does not report).

### 10.6 Coupling

How residues trade off against each other across the runs.

1. **Verdict** — e.g. "The data fix sums, not single residues": how many pairs compensate strongly, how much tighter
   their sum is, how many split residues have linked group choices and how many locked sets exist.
2. **Residue correlation across runs** — a residue × residue matrix of Pearson r across all runs:
   - colours: anticorrelated ("compensating" — the data fix only the sum) vs correlated; lines mark resolution-block
     edges; strips show each residue's class;
   - **Show**: all cells, |r| ≥ 0.3, |r| ≥ 0.5; **Order**: Sequence or Clustered; **block edges**; **lower triangle
     only**; **Matrix CSV**;
   - hover a cell to read r; **tap a cell** to open that pair; **tap an amino-acid label or the diagonal** to open
     that residue.
3. **Selection** — what you tapped, as **Pair** or **Residue**:
   - **Pair**: a sentence on the coupling (strong anticorrelation — the sum is better determined; strong positive;
     moderate; weak); tiles **r** (over N runs), **Sum spread** (spread of the sum relative to independent variation;
     below 1 = the sum is better determined than either value), **Same block** (with the gap in residues),
     **Cramér's V** (association of the two residues' group choices, with permutation p; needs both residues split);
     a scatter of the two residues' ln P per run, coloured by **Cost** or **Groups** ("Colour runs by").
   - **Residue** (everything about one amino acid): name and class chip, **Inspector** button; facts (middle run,
     median · IQR, agreement, bound occupancy, covering peptides, resolution block, strong partners); ln P across all
     runs with its groups; **correlation with every residue** (tap a bar to open that pair); strongest partners table
     (click a row to open the pair); ln P against cost (one dot per run); whole-run clusters at this residue (median
     and IQR per cluster, and whether the residue defines the cluster); peptides covering it; their uptake in the same style as the
     Deuterium uptake tab (points + dashed prediction, statistics in the titles), **6 per page** with **‹ 1–6 of 24 ·
     page 1/4 ›** to step through all covering peptides.
4. **Compensating pairs** — the strongest anticorrelations, with the sum-spread ratio and the gap; click a row to
   select the pair. The median correlation between sequence neighbours is given.
5. **Locked sets** — split residues whose groups practically fix each other (Cramér's V ≥ 0.8, permutation
   p < 0.01): each joint state fits about equally well. Tap a residue to open it.
6. **Linked group choices** — pairs of split residues whose group choices are associated (V ≥ 0.3, p < 0.01): pair,
   V, p, gap, locked. Click a row to select it.

### 10.7 Clusters & reproducibility

Run clustering first, then the two reproducibility checks, in one tab.

#### Clusters

Whole runs grouped by their ln P profiles. (Here **medoid** is still used: it means each cluster's centre run.)

1. **Run clustering** — settings and **Run**:
   - **Min cluster size** — a typed value in **% of runs** (default 2 %); the field shows the run count it gives
     (e.g. "= 20 runs" for 1000 runs, never below 2) and warns below 10 runs. Pressing Enter or leaving the field
     re-runs the clustering. Too small makes clusters out of noise (check the shuffled-copy test); too large merges
     the small groups into one crowd;
   - **PCA variance**: 70, 80 (default) or 90 %;
   - **Bootstrap**: Off, 10, 30 (default) or 100 repeats;
   - **Map**: PCA or t-SNE (display only — clusters are always found in PCA space).
   - A progress bar with time left while it runs.
2. **Method and settings used** (expandable): Residues used → Scale (z-score) → Reduce (PCA to N components) →
   Cluster (HDBSCAN) → Null test (clusters found in a column-shuffled copy, must be 0) → Stability (bootstrap
   Jaccard ≥ 0.75 = stable) → Centres (medoid on raw ln P).
3. **Verdict** — e.g. "One main crowd plus small local groups", with which residues the small clusters differ at.
4. **Tiles**: Clusters found, Runs in no cluster (HDBSCAN noise), Shuffled copy (must be 0), Most stable small
   cluster, Main-cluster centre.
5. **Cluster map** — each dot is a run, coloured by cluster (grey = no cluster); diamonds = cluster centres;
   star = the reported medoid. Tap a run to see it; tap a centre to focus its cluster.
6. **Cluster profiles** — median ln P of each cluster's runs with a 50 % band; shaded residues are where a small
   cluster differs from the main one by ≥ 1 ln P.
7. **Stability** — each dot one bootstrap repeat (80 % of runs, whole pipeline redone): Jaccard per cluster; lines at
   0.75 (stable) and the doubtful level. Tap a column to focus that cluster.
8. **PCA scree** — cumulative variance of the principal components.
9. **Cluster table** — click a row to focus that cluster in every chart. **Labels CSV**, **Table CSV**, **Centre run
   .pfact** (choose the cluster).

Focusing a cluster dims the others in all cluster charts; click again to clear.

#### Reproducibility

1. **Are there families of solutions?** — Ward clustering of whole profiles scored by silhouette, compared with the
   same clustering of a null that shuffles each residue independently. Only structure that beats the null means
   more than the per-residue distributions.
2. **Split-half reproducibility** — splits the runs into two disjoint halves (like two independent ExPfact
   campaigns), redoes the reporting on each and compares. **Splits** (10, 20, 40) and **Run test** (progress bar and
   time left). Results:
   - tiles: how much group shares move between halves, how often the main group is the same, how far the middle run
     moves between halves (relative to the gap between two random runs), the same for the best run;
   - a verdict on whether a single profile is reproducible;
   - a box plot of the difference between halves for Best run, Middle run and Mean of all runs.

### 10.8 Reference

Compare the ensemble with an independent profile (NMR, MD or a known answer).

1. **Reference profile** — a `.pfact` file with `residue value` lines (sparse is fine; −1 is ignored); **Compare**,
   **Clear**. The same reference is used by the Overview overlay and the class-map values.
2. **Tiles**: Reference residues (quantitative vs censored at a floor), Middle run correlation (Spearman, MAE, bias),
   Inside a reported group (reference within a group's IQR ± 0.5 ln P), Band coverage (reference inside the 5–95 %
   range of all runs).
3. A warning when a non-run summary (e.g. the mean) correlates best with the reference but fits the data worse.
4. **Fit against the reference** — filled markers fall inside a reported group, hollow ones fall outside every group.
5. **Every profile against the reference** — Pearson r, Spearman ρ, RMSE, MAE, bias, profile SD, % above best fit,
   fast residues found. Correlation first: MAE alone rewards flat profiles.

### 10.9 Isotopic envelopes

**Predicted isotopic envelope** — choose **Peptide** and **Charge**; **Display**: *Stacked by exposure* or
   *Overlaid*. Computed from the fitted ln P of the peptide's residues convolved with its natural-abundance
   distribution. Broadening and shifting = EX2; splitting into two populations = EX1.

---

## 11. DIVE — Differential

Compares the datasets ticked **compare** in the drawer against the **reference** state. Tabs: **Peptide uptake**,
**Residue protection**, **All states**. A **Comparison** selector appears when several states are compared with the
reference.

If the states are on different scales (raw Da vs fraction, different normalisation or back-exchange handling), a
dialog explains the conflict and offers ways to reconcile them (convert to fraction, convert to daltons, or compare
anyway). Comparing anyway shows a warning with **Re-enable the check**.

### 11.1 Peptide uptake

- Options: **Match peptides by** (residue range or sequence), **Exposure matching** (strict — shared times only;
  nearest within **Tolerance** %; interpolate onto the reference), **Uptake scale** (as fitted, daltons, fraction).
- **Significance rule** card: **Test** — Automatic, Hybrid (replicates) with **Pooled limit** % and **Test α**, or
  Fixed threshold with **Threshold**. The card states what the chosen rule does (with a fixed threshold, state it in
  figure captions).
- **Woods plot** — each peptide as a bar along the sequence at its uptake difference; **Statistic** (summed over all
  exposures, or a single exposure); **invert (protection up)**; **show fitted difference**.
- **Difference map** — every peptide at every exposure; dots mark differences the test accepts; colour = direction and
  size.
- **Export differential uptake (CSV)**.

### 11.2 Residue protection

- Options: **Interval** (ensemble bootstrap with **Resamples**, or normal approximation), **Confidence** %,
  **Effect floor**, **Unresolved IQR**.
- **Differential protection** chart — Δ ln P per residue with its interval; shading marks residues where the
  solutions disagree or there is no coverage; legend: higher / lower protection in the state.
- **Export differential protection (CSV)**.

### 11.3 All states

- **Protection across states** — one row per state (in the selected order); **View**: Absolute or Difference from
  first; **Statistic**: Mean, Median or Best.

---

## 12. DIVE — how every chart behaves

Every DIVE chart is live (not a picture):

- **Hover** — a readout follows the pointer (residue, values, groups…). On residue charts, the hovered residue is
  highlighted in **every** visible residue chart and in the residue strip.
- **Tap** — on a residue chart: pin the residue (opens the inspector). On other charts: open the peptide, pair,
  cluster or run under the pointer.
- **Legend** — tap an entry to hide / show that series. Legends wrap onto more rows when the chart is narrow.
- **Toolbar** (top right of each chart): Home (reset view), Back (previous view), Zoom (drag a box), Pan (drag), and
  **Export** → SVG (vector), PNG or PDF. Exports are publication-ready whatever the app theme: the chart is re-drawn
  on a white background with black text in the chosen plot palette, 8 inches wide (same proportions as on screen),
  PNG at 600 dpi, SVG/PDF as vectors, with tight margins and no hover cursor or pin line. The default file name is
  the last part of the dataset name plus the chart, e.g. `stage4_peptide_residuals.png`. The 600 dpi rendering
  (and the uptake and class-map exports) run in a separate export process on another CPU core, so the app stays
  responsive while a large export is written; the first export of a session takes about a second longer while
  that process starts. On screen, charts are drawn at screen resolution, never at 600 dpi.
- Charts on tabs you are not viewing do not redraw while you hover (this keeps the app fast); they catch up when
  shown.

Tables: click a row to act on it (pin a residue, open a pair or peptide, focus a cluster); **CSV** saves the table.

---

## 13. DIVE — words and colours used

| Term | Meaning |
|---|---|
| **Run / replicate** | One ExPfact fit from one starting point |
| **Middle run** | The real run closest overall to all the others (what DIVE recommends reporting). Called *medoid* only in Clusters, for a cluster's centre |
| **Best run** | Lowest cost — one arbitrary pick among runs the data cannot tell apart |
| **Group** | A pile of runs at one ln P value for a residue (≥ 10 % of runs, ≥ 1 ln P from other groups); its value is the middle run of that group |
| **Determined** | ≥ 70 % of runs within ±1 ln P of the main group's value |
| **Split into groups** | Two or more groups that fit equally well |
| **Pinned to a bound** | A group on the lower/upper ln P bound holds > 70 % of runs — report a bound, not a value |
| **Undetermined** | No group the runs agree on |
| **Resolution block** | A continuous stretch of residues covered by exactly the same peptides; the data fix only their combination. Named by its range (e.g. `2-5`); size 1 = the residue is resolved on its own |
| **Compensating pair** | Two residues whose values trade off: their sum is fixed, each value is not |
| **Locked set** | Split residues whose group choices fix each other |
| **Cost** | The optimiser's objective (Σ squared residuals / peptides) |

**Colours** come from the palette chosen in Settings (§15). With the default colour-blind-safe palette:
determined = blue, split = orange, pinned = pink-purple, undetermined = grey, not fitted = dark. Text on a coloured
cell is dark or white, whichever reads better.

---

## 14. Utilities

A switch at the top selects the tool; each has a run button in the bottom bar (Ctrl+Enter).

| Tool | Script | What it does |
|---|---|---|
| **DynamX** | `process_DnXcluster.py`, `state_to_expfact.py`, `cluster_to_state.py` | *Cluster → ExPfact* and *State → ExPfact* write `.dexp`, `.ass`, `.seq` from a DynamX export (with **Normalization method** and **D₂O %**); *Cluster → State* aggregates charge states into a state export. **Input DynamX CSV**, **Convert** |
| **Cross validation** | `cross_validation.py` | Scans the harmonic penalty and scores each value on held-out data, to choose `--harm`. Data as in Fit (DynamX CSV with format, state, normalization, D₂O, time unit — or .dexp + .ass), sequence, temperature, pH |
| **Statistics** | `descriptive_statistics.py` | Average / median / spread over replicate runs: **Results prefix (--res)** (synced with Fit's output prefix), **Top % of solutions (--top)** |
| **Clustering** | `clustering.py` | Gaussian-mixture clustering of replicate solutions from **Assignments** and **all.sp** |
| **Generate data** | `generate_dataset.py` | Synthetic benchmark: protein length; *Random peptides* (min/max length, exact count or ratio, random or fixed ln P) or *Overlapping peptides* (length, random or fixed ln P); optional **Random seed**. Then use Pfact → Dpred to simulate uptake |
| **HXMS** | `HXMS_to_ExPfact.py`, `ExPfact_to_HXMS.py` | Exchange data with the HXMS format. *HXMS → ExPfact*: HXMS file, coverage threshold, normalization, output prefix (blank = the HXMS file name). *ExPfact → HXMS*: assignments, dexp, sequence, metadata, optional envelope file, time format, Inf token, output `.hxms` |

Each tool lists its output files after it runs (§2.4).

---

## 15. Settings

"Shared with the classic GUI · saved automatically to config/settings.json".

- **Output paths** — **Results directory** and **Logs directory** (relative paths are resolved against the project
  root; scripts run with the results directory as their working directory).
- **ln P bounds** — lower and upper bound, passed to `exPfact.py` as `--lower-bound / --upper-bound` (an error
  appears, and nothing is saved, if lower ≥ upper).
- **Colours** (applied immediately and remembered):
  - **Plot palette** — each option shows its class colours and series colours:
    - *Colour-blind safe (Okabe–Ito)* — **default**; readable with every common colour-vision deficiency. Classes
      blue / orange / pink-purple / grey; heatmaps *cividis*.
    - *Tol bright* — Paul Tol's colour-blind-safe set.
    - *Classic* — the original DIVE colours (green / red classes, as in `ensemble_tables.py`); hard to read with
      red–green colour blindness.
    - The palette sets every plot: residue classes, dataset colours, highlights, colour maps, and the Fit / MD page
      plots.
  - **App colour** — the interface accent: indigo (default), teal, purple, green, orange, slate.
- **Default parameters** — default SciPy optimizer and kint reference model (*PDLA*: Nguyen et al. 2018 corrected
  reference rates; *3Ala*: Bai et al. 1993 alanine-tripeptide rates). Used by the Fit page.
- **Reset to defaults** (asks first) and a "✓ Saved" note after each change.
- **Settings file** — the path of `settings.json`; the app's own preferences (theme, rail, palette, accent, last save
  folder) are stored under `flet_ui`.

---

## 16. Saving files

Every save button (chart PNG/SVG/PDF, every CSV, middle run `.pfact`, cluster exports, run report) opens the
**in-app save dialog**:

- **Folder** — starts in `<results>/exports`, then the last folder you used; **Browse…** picks another folder with
  the system dialog; the folder is created if needed.
- **File name** — pre-filled from the last part of the dataset name (e.g. `stage4_peptide_residuals.png`, never
  `GR1/anneal_bx_maxd · stage4_…`), with unsafe characters replaced by `_`; the extension is added if you leave it
  out, and a `/` typed in the name is turned into `_` so the file always lands in the chosen folder.
- If the file exists you are asked before it is replaced.
- After saving, a message shows the full path with **Open folder**. Write errors are reported.

Opening files and choosing folders use the system dialog.

---

## 17. Keyboard shortcuts

| Keys | Action |
|---|---|
| **Ctrl + Enter** | Run the current page's main action (e.g. Run ExPfact fitting) |
| **Ctrl + `** | Show / hide the console |

---

## 18. Where things are stored

| What | Where |
|---|---|
| Settings (shared with the classic GUI) | `config/settings.json` |
| This app's preferences | `config/settings.json` → `flet_ui` (theme, rail, palette, accent, last save folder) |
| Script outputs | the results directory (Settings) |
| Saved exports (default) | `<results directory>/exports` |
| Console sessions | the logs directory (Settings) |
| DIVE science code | `DIVE/backend` (shared with the DIVE web app) |
| DIVE screens in this app | `fletApp/ui/dive/` (`results.py`, `workspace.py`, `differential.py`, `absolute.py`, `ensemble.py`, `coupling.py`, `clusters.py`, `inspector.py`, `chart.py`) |
