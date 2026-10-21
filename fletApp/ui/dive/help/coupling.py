"""Help texts of the Results → Coupling tab."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

_R = """**Correlation r** between two residues, across the runs: **+1** = when one is higher the other is higher too;
**−1** = when one is higher the other is lower (they **compensate**); **0** = unrelated. Strong compensation means
the data fix the **sum** of the two residues' protection (both are needed to explain the same peptides) but not
how it is shared between them."""

HELP = {
    "coupling.heat": {"title": "Residue correlation across runs", "classes": "end", "body": f"""
{WHAT}
For every pair of residues, how their ln P values go together across the runs. Each cell is one pair; the diagonal
is each residue with itself.

{_R}

{READ}
- **Colour**: one colour for r = −1 (compensating), the other for r = +1, pale near 0 (colour key under the map).
- **Lines**: edges of resolution blocks (residues seen by exactly the same peptides). **Strips** along the edges:
  each residue's class.
- **Show**: hide weak cells (|r| below 0.3 or 0.5) to make strong pairs stand out.
- **Order**: by sequence, or **Clustered** (residues that move together are placed next to each other).
- **block edges** / **lower triangle only**: show or hide the block lines and the duplicate upper half.
- **Hover** a cell: the pair and its r, with a crosshair on its row and column. **Click** a cell to open the pair
  in the Selection card; click an amino-acid label or a diagonal cell to open that residue.
- **Matrix CSV** saves the full matrix.

{MEAN}
- **Strong compensating cells next to the diagonal**: neighbouring residues that trade protection, usually inside
  the same block. Report their sum or their alternatives together.
- **Strong cells far from the diagonal**: distant residues linked through the fit (for example a swap through shared
  peptides). These are worth a look in the Selection card.
- **A mostly pale map**: residues vary independently; each residue's own group table is enough.

{WATCH}
- Correlation measures a straight-line relation. Two split residues whose groups go together can show a moderate r;
  Cramér's V (Linked group choices) measures that better.
"""},

    "coupling.selection": {"title": "Selection: pair or residue", "body": f"""
{WHAT}
Details of what you clicked in the map or the tables. **Pair** shows two residues; **Residue** shows one.

{READ}
**Pair**
- The two residues with their classes (click a name to open that residue).
- Tiles: **r**, **Sum spread**, **Same block**, **Cramér's V** (each has its own ?).
- A sentence that reads the result in words.
- **Scatter**: every run as a dot, the first residue's ln P (x) against the second's (y). **Colour runs by**: cost
  (how well each run fits) or groups (which group each residue is in).

**Residue**
- Class, key numbers, and a bound statement for pinned residues. **Inspector** opens it in the Residue Inspector.
- **ln P across the runs**: a histogram, coloured by group, with each group's value, share and IQR.
- **Correlation with every residue**: one bar per residue; click a bar to open that pair. The table lists its
  strongest partners.
- **ln P against cost**: each dot is one run. Shows whether one group fits better than another.
- **Whole-run clusters at this residue**: the residue's value in each cluster of the Clusters tab.
- **Peptides covering it** and their uptake (measured points, predicted dashed line), 6 per page.

{MEAN}
- **Pair scatter along a falling line**: the two compensate; their sum is fixed.
- **Separate blobs in the scatter**: joint states; each blob is a combination of groups that fits.
- **ln P against cost flat across groups**: the data do not prefer either group. A clear slope or one group lower in
  cost: the data lean to that group.
"""},

    "coupling.tile_r": {"title": "r (pair)", "body": f"""
{WHAT}
The Pearson correlation of the two residues' ln P across the runs (the number of runs underneath).

{_R}

{MEAN}
- r ≤ −0.5: strong compensation; read the pair as a sum.
- r ≥ 0.5: they move together.
- |r| < 0.3: weak; the residues are determined (or not) independently.
"""},

    "coupling.tile_sum": {"title": "Sum spread", "body": f"""
{WHAT}
How much the **sum** of the two residues' ln P varies across runs, relative to how much it would vary if the two
were independent: SD(a + b) / √(var a + var b).

{MEAN}
- **Below 1**: the sum is better determined than either value; the two compensate. The smaller, the more the data
  fix only their sum.
- **About 1**: no gain from the sum; the residues vary independently.
- **Above 1**: they move together, so the sum varies even more.
"""},

    "coupling.tile_block": {"title": "Same block", "body": f"""
{WHAT}
Whether the two residues belong to the same resolution block (reported by exactly the same peptides), and how many
residues apart they are.

{MEAN}
- **yes**: no peptide separates them; compensation between them is expected.
- **no**: some peptides separate them. If they still compensate strongly, those separating peptides are too few,
  too noisy, or their time points do not catch the difference.
"""},

    "coupling.tile_v": {"title": "Cramér's V", "body": f"""
{WHAT}
For two **split** residues: how strongly the group one residue is in predicts the group of the other, across the
runs. 0 = independent; 1 = one fixes the other. p is a permutation test (how often shuffled runs reach the same V).

{MEAN}
- **V ≥ 0.3 with p < 0.01**: the group choices are linked; listed under Linked group choices.
- **V ≥ 0.8**: locked; the two residues form joint states that must be reported together (Locked sets).
- Shown as "needs both residues split" when either residue has a single group.
"""},

    "coupling.pairs": {"title": "Compensating pairs", "body": f"""
{WHAT}
The residue pairs that compensate most strongly across the runs (r ≤ −0.5), strongest first.

{READ}
- **r**: the correlation. **Sum spread ratio**: how well the pair sum is fixed compared with independent residues
  (below 1 = better). **Gap**: residues apart. **Same block**: whether they share all their peptides.
- The caption gives the median correlation between sequence neighbours, as a baseline.
- Click a row to open the pair in the Selection card.

{MEAN}
- For these pairs, report the pair's combined protection (or its alternatives) rather than two independent values.
"""},

    "coupling.locked": {"title": "Locked sets", "body": f"""
{WHAT}
Groups of split residues whose group choices practically fix each other (Cramér's V ≥ 0.8, permutation p < 0.01).
Each box is one set.

{READ}
- **Residue buttons**: open that residue.
- **Table**: the **joint states** the runs take, one per row: the share of runs in that state, each residue's value
  in it, and the best cost reached in that state.
- Underneath: how many of the possible combinations of groups were actually seen.

{MEAN}
- Each joint state is a complete alternative for the whole set, and they fit about equally well (compare the best
  costs). Report the set as its list of joint states, not residue by residue.
- Few states out of many possible ones: the residues are tied together.

"""},

    "coupling.linked": {"title": "Linked group choices", "body": f"""
{WHAT}
Pairs of split residues whose group choices are associated across the runs (Cramér's V ≥ 0.3, permutation
p < 0.01).

{READ}
- **Cramér's V**: strength of the link (0–1). **p**: permutation p-value. **Gap**: residues apart. **Locked**:
  V ≥ 0.8.
- Click a row to open the pair.

{MEAN}
- Linked residues should not be reported as independent alternatives: choosing a group at one residue changes the
  likely group at the other.
"""},
}
