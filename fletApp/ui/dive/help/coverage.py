"""Help texts of the Results → Coverage tab."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

_REPORT = """A peptide **covers** every residue from its start to its end, but it **reports** (carries the deuterium of)
only some of them: the first amide(s) of a peptide lose their deuterium during the measurement, so they are
excluded. "Reporting" is what matters for the fit."""

HELP = {
    # ── tiles ───────────────────────────────────────────────────────────────
    "coverage.tile_cov": {"title": "Coverage", "body": f"""
{WHAT}
The share of the protein's residues that lie inside at least one peptide.

{MEAN}
- Residues outside every peptide have no data: their protection cannot be determined. A warning above the cards
  lists them.
- High coverage is necessary but not enough for residue-level results; overlap between peptides matters too (see
  Mean redundancy and the Resolution Block card).
"""},

    "coverage.tile_rep": {"title": "Reporting coverage", "body": f"""
{WHAT}
The share of residues that at least one peptide **reports**.

{_REPORT}

{MEAN}
- Lower than Coverage when some residues are covered only as the excluded first amide of their peptides. Those
  residues are effectively unmeasured.
"""},

    "coverage.tile_red": {"title": "Mean redundancy", "body": f"""
{WHAT}
On average, how many peptides cover each covered residue (with the maximum underneath).

{MEAN}
- Higher redundancy means more overlapping peptides, which is what lets the fit separate neighbouring residues.
- A residue covered by one peptide only can never be separated from the other residues of that peptide.
"""},

    "coverage.tile_len": {"title": "Peptide length", "body": f"""
{WHAT}
The average peptide length in residues, with the shortest and longest underneath.

{MEAN}
- Short peptides localise deuterium better; a long peptide spreads its signal over many residues.
- A mix of lengths with different start and end points gives the most overlap, and so the best resolution.
"""},

    # ── cards ───────────────────────────────────────────────────────────────
    "coverage.map": {"title": "Coverage map", "body": f"""
{WHAT}
Every peptide as a horizontal bar placed along the sequence; the first peptide is at the bottom left.

{_REPORT}

{READ}
- **x axis**: residue number. One row per peptide.
- **Click a residue** (or pin one anywhere in DIVE):
  - peptides that **report** it are drawn bold; their first, excluded amide is faint;
  - peptides that only **cover** it (it is their excluded first amide) are dashed;
  - its **resolution block** is shaded.
- Hover a bar for the peptide's number, range, the residues it reports, its sequence and its role for the
  selected residue.

{MEAN}
- Many bars stacked over a region with different start and end points: well resolved.
- Long stretches covered by the same few long peptides: low resolution there; expect split or undetermined
  residues.
- Gaps (no bar): no data.
"""},

    "coverage.block": {"title": "Resolution Block", "body": f"""
{WHAT}
How the data can single out the pinned residue. Each peptide measures one number: the total deuterium of the
residues it reports. Adding and subtracting whole peptides can leave a single residue, or a small block of residues
that are always measured together (a **resolution block**). Each **route** is one such combination of peptides.

Example: peptide 29–38 reports residues 30–38; peptide 29–37 reports 30–37. Peptide 29–38 minus peptide 29–37
leaves residue 38 alone.

{READ}
- **Headline**: the residue's block (the residue alone, or the residues it can only be resolved together with), and
  how many routes were found.
- **Route buttons**: switch between routes (shortest first; routes use up to four peptides).
- **Chart**: one row per peptide in the route, marked + or −. Bold = residues it reports; faint = its first amide
  (covered, not reported); green = the result.
- **Equation** under the chart: the same route as text, e.g. `pep58 − pep57 = E38`.
- **‹ ›** next to the title: the previous / next residue.

{MEAN}
- **A single-residue block with a route**: the peptides contain enough information, in principle, to give this
  residue its own value.
- **A multi-residue block**: no combination of peptides separates its members; only their combined uptake is
  measured. Expect them to be split or to trade protection.
- **Several routes**: independent ways to reach the same block; the result is better supported.

{WATCH}
- A route shows that separation is **possible**. The value itself comes from the fit, which uses all peptides at all
  times at once. Peptides cannot simply be subtracted, because back-exchange is corrected residue by residue and
  differs between peptides.
- Time points and back-exchange can still leave a residue undetermined even when a route exists (Why not
  determined tab).
"""},

    "coverage.redundancy": {"title": "Redundancy per residue", "body": f"""
{WHAT}
For each residue, how many peptides contain it.
- **Faint bars**: peptides that **cover** the residue.
- **Solid bars**: peptides that **report** it (covering minus those for which it is the excluded first amide).

{_REPORT}

{MEAN}
- Solid bars of 0: residues with no data, even if they are covered.
- High solid bars with different peptides: well resolved residues.
- With **show tables** switched on (display row of the Overview, Fit quality or Deuterium uptake tab), a table
  lists both numbers per residue.
"""},
}
