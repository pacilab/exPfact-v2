"""Help texts of the Results → Deuterium uptake tab."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

HELP = {
    "uptake.panel": {"title": "Deuterium uptake per peptide", "body": f"""
{WHAT}
The raw data and the fit, peptide by peptide. In an HDX-MS experiment the protein sits in heavy water (D₂O) for a
series of labelling times; each peptide's mass then shows how many deuterium atoms it has taken up. Fast-exchanging
(unprotected) amides take up deuterium early; protected ones late or not at all.
- **One panel per peptide**, titled "Peptide N (start–end)".
- **x axis**: labelling time (unit and log scale set in the display row above).
- **y axis**: deuterium uptake (unit set in the display row).
- **Points**: measured uptake.
- **Dashed line**: the best run's prediction at the measured times.
- **Thin solid line** (when **continuous prediction** is on): the model on a dense time grid, showing where the
  peptide is heading between and beyond the measured times.

{READ}
- **Panel title**: how well this peptide is fitted, over the measured times after t = 0:
  - **R²**: share of the peptide's variation the prediction explains (1 = perfect).
  - **r** (Pearson) and **ρ** (Spearman): do measured and predicted rise together, and in the same order?
  - **RMSE**: the typical difference, in the uptake unit.
  Peptides with fewer than three time points get no statistics.
- **Time from / to**: limits for the continuous prediction; blank = just around the measured times.
- **‹ ›**: page through the peptides (12 per page). Clicking a peptide elsewhere (e.g. a residual bar) shows it on
  its own; **Show all** goes back.
- **Hover** a panel: time, measured and predicted values.
- **Download** (toolbar): save this view, all peptides, or the peptides you choose, as PDF, PNG or SVG (5 × 5 panels
  per page). The export runs in the background; you can keep working.
- **show tables** (display row): one table with every peptide's measured and predicted values at each time; click a
  row to plot that peptide.

{MEAN}
- **Points on the dashed line**: the peptide is fitted well.
- **Points consistently above or below**: the model cannot reproduce this peptide. Check for back-exchange problems,
  an outlier time point, or overlapping peaks in the raw spectra.
- **A curve that rises early and flattens**: mostly unprotected residues. **A curve that rises slowly or barely**:
  protected residues.
- **The plateau** at long times approaches the most deuterium the peptide can hold (after back-exchange).

{WATCH}
- A good fit of every peptide does **not** mean the per-residue protection is determined: many residue profiles can
  produce the same peptide curves. The Residues tab shows how much they differ.
- R² of a peptide with few, nearly flat points can be low even when the fit is close; read RMSE too.
"""},
}
