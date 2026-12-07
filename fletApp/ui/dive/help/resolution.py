"""Help texts of the Results → Why not determined tab."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

_CAUSES = """| Cause | What was found |
|---|---|
| **rates reassigned in a block** | Residues seen by exactly the same peptides exchange their rates between runs; the data fix only their combined uptake. |
| **rate swap across blocks** | Two residues in different blocks swap their rates; few peptides separate them. |
| **outside the labelling window** | A group lies where the data cannot tell values apart: the residue is ≥ 95 % exchanged at the first time point (only "fast" is known) or ≤ 5 % at the last (only "slow" is known). |
| **label lost to back-exchange** | In every peptide that reports it, ≤ 10 % of the residue's deuterium survives to the detector. |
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
- Every residue counted here gets one or more reasons in the chart and the table below.
"""},

    "resolution.tile_cause": {"title": "With a cause", "body": f"""
{WHAT}
How many of the residues that are not determined have at least one **physical** cause: a resolution block, a rate
swap, the labelling window, back-exchange or "unprotected".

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
- Swap pairs carry the S chip in the chart below; the "Linked pairs" table lists them.
"""},

    # ── cards ───────────────────────────────────────────────────────────────
    "resolution.tracks": {"title": "Why each residue is not determined", "classes": "end", "body": f"""
{WHAT}
The whole sequence, read residue by residue: what the runs say about each residue and, for every residue they do
not determine, the reason(s) why. This is the same picture as Fig. 5a of the ExPfact 2 paper.

{READ}
- **Class strip** (top): one cell per residue, coloured by its class, with the amino acid inside (when the sequence
  is short enough for letters). Hatched cells are not fitted.
- **Brackets** under the strip: resolution blocks, residues seen by exactly the same peptides.
- **Reason chips** (middle): under every residue the runs do not determine, one lettered chip per reason. The chip on
  top, outlined, is the main reason. The colour gives the family:

{_CAUSES}

  Families: **out of reach** (W, BX: the experiment cannot see the value), **entangled with other residues** (B, S,
  L), **real result** (U) and **unexplained** (?).
- **Middle run − reference** (bottom, only when a reference such as NMR is loaded in the Reference section): bars and
  dots for every residue with a reference value; the grey band is ±1 ln P.
- Hover a residue for its class, groups, measurable ln P range, reasons in words, block and swap partners; click to
  open it in the Residue Inspector.

{MEAN}
- **W** (labelling window): report a limit, not a value: "ln P ≤ …" on the fast side (an earlier first time point
  would measure it), "ln P ≥ …" on the slow side (a later last time point would).
- **BX** (back-exchange): nothing to report; reducing back-exchange (colder, faster chromatography) is the fix.
- **B / S** (block, swap): report the residues together, or every alternative; a peptide that separates them would
  resolve it.
- **L** (linked): the residue should not be read independently of its partner; see the Coupling tab.
- **U** (unprotected): a real result, P ≈ 1.
- **?** (unexplained): treat with care; the Clusters tab may show alternative solutions.

{WATCH}
- The tests describe this data set and this model. A reason says why the data cannot decide, not which value is
  right.
- The measurable ln P range behind W is in the Residues table below.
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
- **Label kept**: the largest share of its deuterium that survives back-exchange in any peptide reporting it.
- **Swaps with**: the residues it swaps rates with.
- **Peptides**: how many peptides report it.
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
