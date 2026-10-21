"""Help texts of the Results → Fit quality tab."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

_BEST = ("These numbers describe the **best run** (the run with the lowest cost): its predicted uptake against your "
         "measured uptake, over every peptide at every time point.")

HELP = {
    # ── tiles ───────────────────────────────────────────────────────────────
    "quality.rmse": {"title": "RMSE", "body": f"""
{WHAT}
The **root-mean-square error** between measured and predicted deuterium uptake: the typical size of the difference,
in the uptake unit (Da for absolute uptake).

{_BEST}

{MEAN}
- Compare it with the error of your measurements (the spread between technical replicates of the same peptide and
  time point). An RMSE close to that error means the model explains the data as well as the data allow.
- An RMSE much larger than the measurement error means some peptides are not fitted. The "Per-peptide fit residuals"
  card shows which ones.

{WATCH}
- RMSE grows with peptide size in Da: long peptides take up more deuterium, so their errors in Da are larger. A
  single number can be dominated by a few long or badly fitted peptides.
"""},

    "quality.r2": {"title": "R²", "body": f"""
{WHAT}
The **coefficient of determination**: how much of the variation in the measured uptake the prediction explains.
1 is a perfect fit; 0 means the prediction is no better than the average of all measurements. The line underneath
gives how many peptide × time-point values were compared.

{_BEST}

{MEAN}
- Values close to 1 (e.g. 0.99) are usual for HDX fits, because uptake varies a lot between peptides and over time.
  A high R² therefore says the overall trend is right, not that every peptide is fitted.
- Read it together with RMSE and the per-peptide residuals.

{WATCH}
- R² is not a test of whether the protection factors are right. Very different per-residue profiles can give the
  same R² (see the Residues tab).
"""},

    "quality.bias": {"title": "Bias", "body": f"""
{WHAT}
The average of predicted − measured uptake over all values.
- **Positive**: the model predicts more uptake than measured, on average.
- **Negative**: it predicts less.

{_BEST}

{MEAN}
- Close to 0 (compared with the RMSE): errors go both ways, as noise does.
- Clearly away from 0: a systematic offset. Common causes are back-exchange that is not fully corrected, a wrong
  maximum uptake (D_max) or wrong intrinsic rates (pH, temperature).

{WATCH}
- A bias near 0 can still hide errors that cancel, e.g. early times over-predicted and late times under-predicted.
  Look at the measured-against-predicted plot for patterns.
"""},

    "quality.kept": {"title": "Solutions kept", "body": f"""
{WHAT}
How many solutions ExPfact kept in its summary file (all.sp) out of all replicates it ran. By default ExPfact keeps
the best-scoring quarter and writes their average and median as average.pfact and median.pfact.

{MEAN}
- This is ExPfact's own selection. DIVE's ensemble analyses (classes, groups, middle run) use **every** run, not only
  the kept ones, so this number does not limit them.
- 0 means the run folder has no all.sp file.
"""},

    # ── cards ───────────────────────────────────────────────────────────────
    "quality.diff": {"title": "Per-peptide residuals of every run", "body": f"""
{WHAT}
For every run, how badly it fits each peptide. ExPfact writes one `.diff` file per run with, for each peptide, the
root-mean-square difference between predicted and measured uptake over its time points. This chart draws all of
them at once (the same idea as `xmgrace *.diff`).
- **x axis**: peptide number. **y axis**: that peptide's RMS residual.
- **Thin lines**: one per run, coloured by how well the run fits overall (colour bar on the right: rank 1 = best).
  The best runs are drawn on top.
- **Solid dark line**: the best run. **Dashed line**: the middle run.

{READ}
- **median and 25–75 % band**: replaces the thin lines with the median over runs and the range holding the middle
  half of the runs, plus the min–max range. Easier to read with many runs.
- **log y axis**: spreads out small residuals so peptides that fit well can also be compared.
- **Hover** a peptide: its residue range, the best and middle run's values, the median and the spread over runs.

{MEAN}
- **A tall, tight bundle** at a peptide: every run fits it badly in the same way. The model cannot reproduce that
  peptide. Check its uptake curve (Deuterium uptake tab) for an outlier time point, a wrong charge state or overlapping
  peaks in the raw data.
- **A wide spread** at a peptide: the runs disagree there. Some solutions fit it and others do not.
- **Low and tight everywhere**: all runs fit all peptides about equally well. Any differences between runs are then
  ambiguity in the per-residue values, not in the fit.

{WATCH}
- The residual is in the uptake unit, so long peptides naturally have larger values.
- Peptides are numbered as in the input (.ass) file; hover to see their residue range.
"""},

    "quality.residuals": {"title": "Per-peptide fit residuals", "body": f"""
{WHAT}
The **best run's** residual for every peptide (its RMS difference between predicted and measured uptake), sorted
worst first. The five largest bars are highlighted. The table underneath lists the worst peptides with their
sequence.

{READ}
- **x axis**: peptides, labelled by residue range, worst on the left. **y axis**: residual (uptake unit).
- **Click** a bar or a table row: opens that peptide's uptake curve in the Deuterium uptake tab.

{MEAN}
- A gently falling staircase: the misfit is spread over many peptides, as noise is.
- A few bars far above the rest: those peptides dominate the cost. The fit is then mostly about them, not about the
  protein. Look at their uptake curves before trusting the residues they cover.

{WATCH}
- This is one run. To see whether every run struggles with the same peptides, use the card above.
"""},

    "quality.parity": {"title": "Measured against predicted", "body": f"""
{WHAT}
Every peptide at every time point as one dot: measured uptake (x) against the best run's predicted uptake (y). The
line is perfect agreement (y = x).

{MEAN}
- **Dots scattered evenly around the line**: random noise. Good.
- **Dots bending away from the line** (e.g. all high values below it): a systematic model problem, such as
  back-exchange that is not corrected, a wrong maximum uptake or wrong intrinsic rates.
- **A small cluster of dots far from the line**: a few peptides or time points that do not fit. Hover to read their
  values, then find them in the residual chart above.

{WATCH}
- Many dots sit near 0 (early times, protected peptides); the eye is drawn to the large values. Look at both ends.
"""},

    "quality.cost_hist": {"title": "Optimiser cost across replicates", "body": f"""
{WHAT}
A histogram of the final cost of every replicate, read from ExPfact's scores file. The **cost** is what the
optimiser minimises: the squared differences between predicted and measured uptake (without the smoothing
penalty). Each replicate started from a different random point.

{MEAN}
- **One narrow peak**: the replicates end at about the same cost; the optimiser converges reliably.
- **A long tail or several peaks**: some replicates get stuck in worse solutions, or there are several families of
  solutions. More replicates, or a different optimiser setting, may help.

{WATCH}
- This card appears only when the run has no replicate ensemble. With one, the "Cost landscape" card replaces it.
"""},

    "quality.landscape": {"title": "Cost landscape", "body": f"""
{WHAT}
How good every run's fit is, re-scored by DIVE from each run's own stored prediction (it reproduces ExPfact's own
numbers). The **cost** is the optimiser's objective: the squared differences between predicted and measured
uptake, summed and divided by the number of peptides. Lower is better.
- **Sentence at the top**: the typical residual of the best run per data point, in the uptake unit.
- **Left chart**: runs ranked best first (x) against how much worse each fits than the best run (y, %). The dashed
  line marks the runs used for the Average in the Overview tab (All, Top N or Top %).
- **Right chart**: a histogram of the final costs. Dotted lines mark separate peaks, when there are several.

{READ}
- Hover a run on the left chart: its name, % above the best, and how often it beats the best run when the peptides
  are resampled (a bootstrap: a high value means it is statistically as good as the best).

{MEAN}
- **A flat start to the left curve** (many runs within a fraction of a % of the best): many solutions fit equally
  well. This is the usual situation with HDX-MS data, and why the ensemble analyses are needed.
- **Several peaks in the histogram**: distinct families of solutions with different costs. The Clusters tab says
  whether they are real.
- **A steep rise after a few runs**: only a few runs reached the best region. More runs would map it better.

{WATCH}
- Small cost differences (below the measurement noise) do not make one run more correct than another.
"""},

    "quality.bx": {"title": "Fitted back-exchange", "body": f"""
{WHAT}
How much deuterium each peptide loses between the end of labelling and detection (**back-exchange**: during quench,
digestion and chromatography the label slowly exchanges back to hydrogen). ExPfact fitted an effective
post-labelling time **τ** for each peptide. With the residues' back-exchange rates at quench conditions this gives
the share of label lost.
- **Bars**: back-exchange per peptide, in % (or τ in hours when the % is not available), labelled by residue range.
- **Highlighted bars**: peptides whose τ sits on the allowed limit.
- **Table**: τ, the number of exchangeable amides, **D_max** (the most deuterium the peptide can show after
  back-exchange) and the back-exchange %.

{MEAN}
- Standard HDX-MS set-ups commonly lose somewhere around 20–40 % of the label. Values in that region, similar
  between comparable peptides, are plausible; much higher values point to slow or warm chromatography.
- Peptides that elute later in the chromatography usually lose more.
- A peptide much higher or lower than its neighbours deserves a look at its uptake curve.

{WATCH}
- **τ on a limit** (highlighted, with a warning): the data did not determine that peptide's back-exchange. Treat its
  correction as uncertain.
- Back-exchange and protection trade off: a peptide can look more protected if its back-exchange is over-estimated.
- This card appears only for runs fitted with back-exchange correction.
"""},
}
