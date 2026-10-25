"""Help texts of the Results → Reference tab."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

_CENSORED = """**Censored values.** Reference data often use one fixed lowest value for residues that exchange too fast to
measure (e.g. ln P = 5.00 in an NMR set). When the same lowest value occurs at least 3 times and for at least 10 % of
the residues, it is treated as such a **floor**: those residues are "fast, below the floor", not real numbers, and
they are scored separately."""

HELP = {
    "reference.input": {"title": "Reference profile", "body": f"""
{WHAT}
Compare the fit with an independent protection profile: from NMR, from a molecular-dynamics estimate, or the known
answer of synthetic data.

{READ}
- Choose a .pfact file: one line per residue, "residue value", with ln P values. Missing residues are fine; −1 is
  ignored (proline or not measured).
- **Compare** loads it for this dataset (it is also shown in the Overview profile and under the class map);
  **Clear** removes it.

{_CENSORED}

{WATCH}
- The reference must use the same residue numbering as the fit.
- Values must be ln P (natural log), not log₁₀ P or ΔG.
"""},

    "reference.tile_n": {"title": "Reference residues", "body": f"""
{WHAT}
How many residues have a reference value that can be compared (fitted in the run and present in the reference),
split into **quantitative** ones and ones **at the floor** (censored: too fast to measure).

{_CENSORED}
"""},

    "reference.tile_corr": {"title": "Middle run correlation", "body": f"""
{WHAT}
The Pearson correlation between the middle run and the reference over the quantitative residues, with Spearman ρ
(same ranking?), MAE (typical absolute difference, ln P) and bias (average of fit − reference) underneath.

{MEAN}
- r near 1: the fit reproduces the pattern of protection along the sequence.
- Bias away from 0: the fit is overall more (positive) or less (negative) protected than the reference; this can come
  from different conditions (temperature, pH) or back-exchange.

{WATCH}
- Undetermined residues add scatter that no choice of profile can remove. Look at which residues disagree.
"""},

    "reference.tile_inside": {"title": "Inside a reported group", "body": f"""
{WHAT}
For how many quantitative reference residues the reference value falls **inside one of the groups the runs
report** (within the group's IQR widened by 0.5 ln P on each side).

{MEAN}
- This is the fairest test of the ensemble: for split residues, it asks whether **any** reported alternative agrees
  with the reference.
- A residue outside every group is a confident miss: no choice of representative could fix it. It points to a model
  or data problem at that residue (or a reference problem).
"""},

    "reference.tile_band": {"title": "Band coverage", "body": f"""
{WHAT}
The share of quantitative reference residues that fall inside the 5th–95th percentile range of the runs at that
residue.

{MEAN}
- High coverage: the runs' spread includes the reference value at most residues.
- Low coverage: at many residues the runs agree with each other but not with the reference: a systematic
  difference.

{WATCH}
- A wide band covers easily. A high coverage at undetermined residues says little; combine with the "Inside a
  reported group" tile.
"""},

    "reference.chart": {"title": "Fit against the reference", "body": f"""
{WHAT}
The middle run (line) with the spread of the runs (band: 5th–95th percentile) and the reference values on top.

{READ}
- **Filled markers**: reference values inside a reported group.
- **Hollow markers**: reference values outside every group the runs occupy.
- **▼ markers at the floor**: censored reference residues (too fast to measure).
- Hover a residue for the reference value and whether it is inside a group; click to open the residue.

{MEAN}
- Hollow markers are the residues to look at: the data and the model confidently disagree with the reference there.
- Agreement is meaningful mainly at determined residues; at split residues check whether the reference matches one
  of the groups.
"""},

    "reference.table": {"title": "Every profile against the reference", "body": f"""
{WHAT}
Every candidate profile (middle run, best run, averages, medians) scored against the reference.

{READ}
- **Pearson r / Spearman ρ**: agreement in pattern and in ranking.
- **RMSE / MAE / Bias**: size and sign of the differences (ln P).
- **Profile SD**: how much the profile varies along the sequence; compare it with the reference's SD (caption) to
  spot a **flattened** profile.
- **Fit: above best %**: how much worse than the best run this profile fits the HDX data.
- **Fast residues found %**: of the censored (too fast) reference residues, how many this profile also puts at or
  below the floor.

{MEAN}
- Read the correlation first: mean absolute error alone rewards flat profiles.
- Averages often look closer to a reference (they pull every value towards the middle) while fitting the data worse.
  A profile that fits the data worse is not a better description of the protein, even if it correlates better with
  one reference.
"""},
}
