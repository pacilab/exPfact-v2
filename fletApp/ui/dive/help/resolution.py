"""Help texts of the Results → Why not determined tab."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

_CAUSES = """| Cause | What was found |
|---|---|
| **rates reassigned in a block** | Residues seen by exactly the same peptides exchange their rates between runs; the data fix only their combined uptake. |
| **rate swap across blocks** | Two residues in different blocks swap their rates; few peptides separate them. |
| **outside the labelling window** | A group lies where the data cannot tell values apart: the residue is ≥ 95 % exchanged at the first time point (only "fast" is known) or ≤ 5 % at the last (only "slow" is known). |
| **label lost to back-exchange** | In every peptide that reports it, ≤ 10 % of the residue's deuterium survives to the detector. |
| **confounded with neighbours** | On its own the residue would be well defined, but it shares its peptides with others, so the data cannot separate them. |
| **weak signal** | Even with every other residue known, the data barely constrain it. |
| **unprotected (P ≈ 1)** | The main group sits on the lowest allowed value and that value is measurable: a real result, not ambiguity. |
| **linked group choice** | Its group choice goes with another residue's (Coupling tab); a flag, not a mechanism. |
| **unexplained** | None of the tests fired; often two optimiser minima close together. |"""

HELP = {
    # ── tiles ───────────────────────────────────────────────────────────────
    "resolution.tile_und": {"title": "Not determined", "body": f"""
{WHAT}
How many fitted residues are **not** determined (split, pinned or undetermined), out of all fitted residues. These
are the residues this tab tries to explain.

{MEAN}
- Fitted minus this number = the determined residues of the Overview tab.
- Every residue counted here gets one or more causes in the chart and the table below.
"""},

    "resolution.tile_cause": {"title": "With a cause", "body": f"""
{WHAT}
How many of the residues that are not determined have at least one **physical** cause: a resolution block, a rate
swap, the labelling window, back-exchange, local information (confounded or weak) or "unprotected".

{MEAN}
- The rest have only "linked group choice" (a flag, not a mechanism) or "unexplained".
- A high share means the ambiguity comes from the experiment's design (peptides, time points, back-exchange) and
  could be reduced by changing it.
"""},

    "resolution.tile_blocks": {"title": "Blocks reassigned", "body": f"""
{WHAT}
How many multi-residue resolution blocks show **reassigned rates**: some runs give the block's members a set of
rates, other runs give the same set of rates to different members.

{MEAN}
- In such a block the data fix the combined uptake, not which residue carries which rate. Report the block as a
  whole, or report every alternative.
- The "Resolution blocks" table lists the reassigned states.
"""},

    "resolution.tile_swaps": {"title": "Swap pairs", "body": f"""
{WHAT}
Of the pairs of split residues whose group choices are linked (and that lie in different blocks), how many are a
**swap**: their joint states are the same two rates, exchanged between the two residues.

{MEAN}
- A swap pair is fixed as a pair: the data know the two rates but not which residue has which. Only a peptide that
  reports one of them and not the other can break the tie, and such peptides are few or missing.
- Swap pairs are drawn as arcs in the chart below.
"""},

    "resolution.tile_mantel": {"title": "Local ↔ ensemble", "body": f"""
{WHAT}
How well a **single fit's own error analysis** predicts what the runs actually do. For every pair of residues, the
correlation predicted from the curvature of the cost at the middle run (a standard, local error analysis) is
compared with the correlation across all runs. The number is the **Mantel r** between the two sets of correlations;
p is its permutation p-value.

{MEAN}
- **r close to 1**: a single fit's error bars would describe the ambiguity well.
- **r small** (even with a small p): the local analysis misses most of the coupling between residues. The runs
  explore alternatives (swaps, separate minima) that a single fit cannot see. That is why the ensemble is needed.

{WATCH}
- A small p only says the agreement is better than chance, not that it is good.
"""},

    # ── cards ───────────────────────────────────────────────────────────────
    "resolution.window": {"title": "Measurable range, groups and causes", "classes": "end", "body": f"""
{WHAT}
For every fitted residue: the range of ln P its data can measure, where its groups lie, and the causes found for
the residues that are not determined.

{READ}
**Top panel** (ln P against residue):
- **Pale bar**: the residue's **measurable range**. Below the bar the residue is ≥ 95 % exchanged already at the
  first time point; above it, ≤ 5 % exchanged even at the last. Outside the bar the data only say "at least this fast"
  or "at least this slow". The range is different for every residue because it depends on the residue's intrinsic
  rate (its amino acid and neighbours) and on the time points of its peptides.
- **Circles**: the residue's groups, sized by their share of runs and coloured by class. **Filled** = inside the
  measurable range (a real value). **Open ring** = outside it (only a bound).
- **Grey shaded columns**: resolution blocks of several residues.
- **Arcs above the panel**: swap pairs (two residues that exchange rates between runs).

**Bottom panel**: one row per cause. A square under a residue means that cause was found for it. Read down a column
to see why that residue is not determined:

{_CAUSES}

Hover anywhere for the same information as text.

{MEAN}
- **window** (fast side): report an upper limit on ln P; an earlier first time point would measure it.
- **window** (slow side): report a lower limit; a later last time point would measure it.
- **block / swap**: report the block or the pair together; a peptide that separates the residues would resolve it.
- **back-exchange**: nothing to report; reducing back-exchange (colder, faster chromatography) is the fix.
- **confounded**: report jointly with its partners; more overlapping peptides would help.
- **unprotected**: a real result, P ≈ 1.
- **unexplained**: treat with care; the Clusters tab may show alternative solutions.

{WATCH}
- The tests describe this data set and this model. A cause says why the data cannot decide, not which value is
  right.
"""},

    "resolution.local": {"title": "What a single fit predicts against what the runs show", "body": f"""
{WHAT}
Every pair of residues as one dot.
- **x axis**: the correlation between the two residues predicted by a single fit's local error analysis (the
  curvature of the cost at the middle run, the "Fisher information").
- **y axis**: the correlation actually seen across all runs.

A negative correlation means the two trade off: when one goes up, the other goes down, so the data fix their sum.

{READ}
- **Dotted diagonal**: the two agree.
- **Highlighted dots**: pairs strongly anticorrelated across the runs (r ≤ −0.5).
- **Diamonds**: swap pairs.
- **Corner text**: the Mantel r and p of all pairs (see the tile above).
- Hover a dot for the two residues and both correlations.

{MEAN}
- **Dots on the diagonal**: the local analysis explains that pair.
- **Dots far below the diagonal**: coupling that a single fit cannot see. The runs find alternative solutions
  (swaps, separate minima) that are invisible from one solution. Error bars from one fit would under-state the
  uncertainty of those residues.
"""},

    "resolution.table_res": {"title": "Residues table", "body": f"""
{WHAT}
Every fitted residue with all the numbers behind its causes.

{READ}
- **Class** and **Causes** (see the chart above).
- **Block**: the residues it is always measured with ("own" = a block of its own).
- **Groups (ln P, share, window)**: each group with its share of runs; a side ("fast" / "slow") when it lies outside
  the measurable range.
- **Measurable ln P**: the range the data can measure for this residue.
- **Local SE**: the residue's standard error at the middle run with every other residue free. "> 20" means the
  data carry no information on it at all, locally.
- **Own SE**: the standard error if every other residue were known. Own SE small but local SE large = confounded
  with neighbours.
- **Label kept**: the largest share of its deuterium that survives back-exchange in any peptide reporting it.
- **Swaps with**: the residues it swaps rates with.
- **Peptides**: how many peptides report it.

{MEAN}
- SE values are in ln P. A SE well below 1 means the value is pinned down locally; above 1 it is not.
"""},

    "resolution.table_blocks": {"title": "Resolution blocks table", "body": f"""
{WHAT}
Every resolution block of more than one residue, with the two tests run on it.

{READ}
- **Residues**: the members of the block.
- **Label kept**: for each member, the share of deuterium that survives back-exchange.
- **Total / members**: how much the block's total uptake varies between runs, relative to how much it would vary if
  its members were independent. **0.5 or less**: the members trade uptake: when one takes more, another takes less,
  and the total stays fixed.
- **Reassigned states**: joint states of the block (combinations of groups held by at least 5 % of runs) that move
  some residues by at least 1 ln P while the sorted set of rates stays the same. Given as the residues moved, the
  share of runs, and the "set gap" (how different the sorted rates are; below 1 = the same set).

{MEAN}
- A reassigned block is a case where the data know **which rates** are present but not **which residue** has them.
"""},

    "resolution.table_pairs": {"title": "Linked pairs in different blocks", "body": f"""
{WHAT}
Pairs of split residues whose group choices go together (from the Coupling tab), in different blocks.

{READ}
- **Cramér's V**: how strongly the group choices are linked (0 = independent, 1 = one fixes the other).
- **Shared peptides**: peptides that report both. **Separating peptides**: peptides that report one but not the
  other; only these can tell the two apart.
- **Swap**: the joint states are the same two rates exchanged between the residues.

{MEAN}
- A swap with few separating peptides: the data cannot decide which residue is the fast one. Report them as a pair.
- Linked but not a swap: the choices go together for another reason; read the pair in the Coupling tab.
"""},
}
