"""Help texts of the Results → Overview tab (and the residue strip and display row shown on every tab)."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

HELP = {
    # ── shown on every Results tab ──────────────────────────────────────────
    "ribbon": {"title": "What the ensemble determines", "classes": "top", "body": f"""
{WHAT}
One small square per amino acid of your protein, in sequence order (residue 1 on the left). Its colour says
**how firmly your HDX data pin down the protection of that residue**.

ExPfact does not fit your data only once. It repeats the fit many times, each time from a different random
starting point; each repeat is called a **run** (or replicate). Every run returns one protection value per residue.
If the runs keep landing on the same value, the data determine that residue. If they land on different values
while fitting the data equally well, the data cannot tell those answers apart.

{READ}
- The colour key above lists the classes; the numbers next to them in the strip count the residues of each class.
- **Hover** over a square: the same residue is highlighted in every chart on the page.
- **Click** a square: the Residue Inspector opens on the right with all the details of that residue (its groups,
  their shares, the peptides that report it). Click again, or the ✕, to close it.

{MEAN}
- **Determined**: report one value (the middle run's value, see the Protection profile).
- **Split into groups**: report every group with its share, e.g. "ln P 3.3 (79 % of runs) or 0.0 (21 %)". Do not
  average the groups: the average falls between them, where no run is.
- **Pinned to a bound**: report a limit, not a value, e.g. "exchanges faster than the first time point".
- **Undetermined**: the data carry no usable information about this residue.
- Stretches of determined residues are regions your peptides resolve well. Stretches of split or undetermined
  residues usually line up with little peptide overlap (Coverage tab) or with labelling times that miss the
  exchange (Why not determined tab).

{WATCH}
- The colour says **how certain** a value is, not **how protected** the residue is. A determined residue can be
  weakly or strongly protected; read the value in the Protection profile.
- **Determined is not the same as correct.** It means data and model give one answer. If the model inputs are wrong
  (intrinsic rates, temperature, pH, back-exchange), all runs can agree on a wrong value.
- With few runs the shares are rough (20 % of 30 runs is 6 runs). More runs make the classes steadier.
"""},

    "display": {"title": "Display settings", "body": f"""
{WHAT}
Settings for every chart and table below this row on the current tab. Which settings appear depends on the tab.
They change only how numbers are shown, never the fit.

### Protection
The **protection factor P** says how many times more slowly an amide hydrogen exchanges in your protein than it
would in an unstructured chain. The unstructured rate (the **intrinsic rate**, k_int) is computed from the
sequence, pH and temperature; P = k_int / k_observed.
- **P = 1**: unprotected, exchanges as fast as in an unfolded chain.
- **Large P**: protected, typically an amide that is buried or hydrogen-bonded (in a helix or sheet).

The choices are the same number on different scales:
- **ln(P)**: natural logarithm, the scale ExPfact fits on. ln P = 0 is unprotected, about 7 is 1 000 times slower,
  about 14 is 1 000 000 times slower. All class rules (for example "within ±1 ln unit") use ln P.
- **log₁₀(P)**: base-10 logarithm; 3 means 1 000 times slower.
- **ΔG (kJ/mol or kcal/mol)**: ΔG = R·T·ln P, the free energy of the local opening that exposes the amide, at the
  temperature of the experiment. One ln P unit is about 2.5 kJ/mol (0.59 kcal/mol) at 25 °C. This reading assumes
  the usual EX2 exchange regime.

### Uptake
- **As fitted**: the units your data were fitted in.
- **Daltons**: deuterium gained by the peptide, in Da.
- **Fraction**: uptake divided by the most that peptide can take up (0 to 1), so long and short peptides can be
  compared.

### Time and log time axis
The unit of the time axis. A log time axis spreads out the early time points, where most fast exchange happens.

### show tables
Adds tables with the numbers behind the charts. Every table has a CSV button.
"""},

    # ── Overview: tiles ─────────────────────────────────────────────────────
    "tile_runs": {"title": "Runs", "body": f"""
{WHAT}
The number of independent fits (**runs**, or replicates) found in the result folder. Each run started from a
different random set of protection factors and was optimised against the same data.

### Why many runs are needed
HDX-MS measures **peptides**, not single residues: each peptide gives the total deuterium of the residues it covers.
Many different per-residue profiles can add up to the same peptide data almost equally well. One fit returns only one
of them. Many runs reveal the whole set of answers, and everything in these tabs (classes, groups, the middle run)
is computed from that set.

{MEAN}
- More runs give steadier shares and classes: a group holding 20 % of 30 runs is 6 runs; the same 20 % of 500 runs
  is 100 runs.
- Every run is used; there is no "good run" filter. Runs that fit badly are visible in the Fit quality tab.

{WATCH}
- The ensemble analyses need at least 10 runs.
- Runs that all come from the same starting point would agree for the wrong reason; ExPfact's random starts avoid
  this.
"""},

    "tile_determined": {"title": "Determined residues", "classes": "end", "body": f"""
{WHAT}
- **Big number**: how many residues the runs agree on (at least 70 % of runs within ±1 ln P of the main group).
- **After the "/"**: how many residues could be fitted at all. Prolines, the N-terminal residue(s) and residues no
  peptide covers have nothing to fit and are not counted.
- **Line underneath**: the rest, by class (split, pinned, undetermined).

{MEAN}
- Determined ÷ fitted is the share of your protein these data resolve at single-residue level.
- **Split** residues are not failures: they have two (or more) clear alternatives that the data cannot choose
  between. Report them as alternatives.
- **Pinned** residues give a limit ("at least this fast or slow"), not a value.
- Many split or undetermined residues usually point to too little peptide overlap or labelling times that miss the
  exchange. The Why not determined tab names the cause for each residue.

{WATCH}
- The 70 % rule is a cut-off: a residue at 68 % is not "determined" although it is close. Click it in the sequence
  strip to see its actual shares in the Residue Inspector.
"""},

    "tile_spread": {"title": "Parameters vs predictions", "body": f"""
{WHAT}
Two spreads, side by side:
- **Big number**: how much a typical residue's ln P varies between runs (the median, over residues, of each
  residue's standard deviation across runs).
- **Line underneath**: how much the predicted deuterium uptake varies between the same runs (the median over all
  peptides and time points).

Both are taken over the runs that fit as well as the best run (runs that beat the best one in at least 5 % of
resamplings of the peptides), so badly fitting runs do not inflate them.

{READ}
If the runs differ a lot in ln P but their predicted uptake differs only by a few hundredths of a dalton (much less
than the measurement error), the runs are **different answers to the same data**. The data constrain the predicted
uptake tightly but the per-residue values loosely.

{MEAN}
- A ln P spread well below 1 (the ±1 window used to call a residue determined): the runs agree on most residues.
- A large ln P spread with a tiny uptake spread: the uncertainty lies in the per-residue parameters, not in the fit.
  More runs will not shrink it; more or different data would (overlapping peptides, extra time points).
- Compare the uptake spread with the error of your replicate measurements. If it is smaller, no measurement of this
  kind could tell the runs apart.

{WATCH}
- These are medians over residues; individual residues can be much better or worse. The Residues and Why not
  determined tabs show them one by one.
"""},

    "tile_resolution": {"title": "Resolution", "body": f"""
{WHAT}
- **Big number**: the number of **resolution blocks**.
- **Line underneath**: the number of peptides, and how many blocks contain a single residue.

A peptide reports the total deuterium of its residues (all except the first one or two, which lose their label
during the measurement). A **resolution block** is a set of residues reported by exactly the same peptides. Inside
a block the data only ever see the residues together, as a sum, so no fit can tell which residue carries which
protection.

{MEAN}
- **Single-residue blocks**: overlapping peptides isolate the residue. For example, peptide 29–38 minus peptide
  29–37 leaves residue 38 alone. Only these residues can, in principle, get a single-residue value.
- **Multi-residue blocks**: the data fix the block's combined exchange, not how it is shared out. Their members are
  often split.
- More overlapping peptides with different start and end points give more, smaller blocks, which means higher
  resolution.
- The Coverage tab ("Resolution Block" card) shows the peptide combinations for any residue.

{WATCH}
- A single-residue block makes a value possible, not certain: labelling times, back-exchange or noise can still
  leave the residue undetermined.
"""},

    # ── Overview: cards ─────────────────────────────────────────────────────
    "profile": {"title": "Protection profile", "classes": "end", "body": f"""
{WHAT}
The protection of every residue along the sequence.
- **x axis**: residue number.
- **y axis**: protection (ln P unless changed in the display row above).

Higher means more protected: the amide exchanges more slowly, typically because it is buried or hydrogen-bonded
(in a helix or sheet). Near 0 means unprotected: it exchanges as fast as in an unfolded chain.

{READ}
- **Faint grey lines**: every run (or the runs chosen under **Runs**).
  - Where they bundle tightly, the runs agree.
  - Where they fan out, the data allow many values.
  - Two separate bundles mean two alternative answers (a split residue).
- **Summary lines** (tick boxes under "Summary lines"; each line has the colour of its tick box):
  - **Middle run**: the real run closest to all the others overall (the "medoid"). The recommended profile.
  - **Best**: the run with the lowest cost, i.e. the closest fit to the data.
  - **Average**: the mean, residue by residue, of the selected runs.
- **Dots** on the first ticked line, coloured by residue class (colour key at the end of this window, the same as
  the sequence strip).
- **Shaded columns**: residues that are not fitted (no coverage, proline, N-terminus).
- **Runs: All / Top N / Top %**: keep only the best-fitting runs (ranked by cost) for the grey lines and the
  Average. The "Which profile to report" card uses the same choice.
- **show runs**: hide or show the grey lines.
- **percentile band**: for each residue, the range holding the middle 50 % of runs (25th–75th percentile, darker)
  and the middle 80 % (10th–90th).
- **Reference profile**: load a .pfact file (NMR protection factors, an MD estimate, or the known answer of
  synthetic data) and press **Overlay**. It is drawn as open circles, and the table "Agreement with the reference"
  appears:
  - **Pearson r**: do the two rise and fall together (1 = perfectly linear)?
  - **Spearman ρ**: do they rank the residues in the same order?
  - **RMSE / MAE**: the typical difference, in the protection unit.
  - **Bias**: the average of profile − reference; positive means the profile is more protected.
- **Hover** shows the values of the ticked lines; **click** opens the Residue Inspector. The small toolbar zooms,
  pans, resets and saves the figure.
- **CSV** saves the values per residue; **Report** saves a text summary of the run (settings, diagnostics,
  warnings).

{MEAN}
- Look first at **where the runs agree**. Read values at determined residues; at split residues read each bundle
  separately.
- **Why the middle run, not the best or the average.**
  - Many runs fit almost equally well, so the single best run is a fairly arbitrary pick among equals.
  - The average blends alternatives: if half the runs put a residue at 3 and half at 9, the average says 6. No run
    supports that value, and the averaged profile usually fits the data worse (see "Which profile to report").
  - The middle run is a real solution, fits nearly as well as the best, and sits in the centre of all the runs.
- Long stretches of high protection usually mark stable, structured regions; low protection marks flexible or
  exposed parts such as loops and termini.
- Against a reference, judge agreement on **determined** residues. Disagreement at split or pinned residues is
  expected, because the data did not define them.

{WATCH}
- Values at the very bottom or top of the axis can be the fit's limits (its lower and upper bound), not
  measurements. These are the pinned residues.
- A smooth average can hide that the data are ambiguous. Always report the classes with the profile.
- Top N / Top % rank runs by cost; tiny cost differences between runs are not meaningful.
"""},

    "which": {"title": "Which profile to report", "body": f"""
{WHAT}
Candidate "final answers" and how well each one fits your data. Each candidate profile is run through the same
model as the fit: protection → predicted uptake of every peptide at every time point. It is then scored with the
optimiser's own **cost**: the squared differences from the measured uptake, summed and divided by the number of
peptides. Lower is better.

{READ}
- **Bars**: how much worse than the best run each candidate fits, in % (log scale, so small and large differences
  fit on one axis).
  - The **highlighted** bar is the middle run, the recommended profile.
  - **Grey** bars are other real runs (the best run itself is 0 %).
  - Bars in the **third colour** are averages, which are not runs.
- The Average uses the runs chosen in the Protection profile above (All, Top N or Top %) and is re-scored when that
  choice changes.
- **Table**:
  - **Run**: the run's name, or "not a run".
  - **Cost**: the score itself.
  - **Above best**: the same % as the bar.
  - **Runs fitting better**: the % of all runs whose cost is lower than this profile's.
  - **RMS to middle run (ln P)**: how far this profile is from the middle run, residue by residue (root mean
    square, over residues that are not stuck at a bound).
- **Middle run .pfact** saves the recommended profile in ExPfact's format, for structure mapping or comparisons.

{MEAN}
- If the middle run is within a few % of the best, it fits as well as the best for all practical purposes, and it
  is the more representative choice.
- An average that is many % above the best, with most runs fitting better, is a profile no run found. It fits worse
  because it blends alternative answers.
- A **large** RMS to the middle run with a **tiny** cost difference means very different profiles fit equally well:
  the ambiguity the Residues tab shows residue by residue.

{WATCH}
- Cost differences smaller than your measurement noise mean nothing: a profile 0.5 % lower in cost is not a better
  description of the protein.
- Whatever profile you report, report the residue classes and groups with it.
"""},
}
