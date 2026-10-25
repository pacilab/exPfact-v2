"""Help texts of the Results → Residues tab."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

_GROUPS = """**Groups.** For each residue, the values of all runs are smoothed into a distribution. Every peak that holds at
least 10 % of the runs, and lies at least 1 ln P from its neighbour, is a **group**; runs in smaller piles count as
**other**. A group's value is the value of its own middle run (a real run, not an average), and its spread is given
by the IQR (the range holding the middle half of its runs)."""

HELP = {
    "residues.classmap": {"title": "Class map and group table", "classes": "end", "body": f"""
{WHAT}
Every residue as one cell, coloured by its class, with the numbers behind the class written inside. This is the
most complete summary of what the runs say about each residue.

{_GROUPS}

{READ}
- **Inside a cell**: the amino acid, then each group's ln P value (the biggest group in bold) and, when there is more
  than one group, the share of runs in it. "other" = runs in piles too small to be a group. A "~" marks an
  undetermined residue (its value is only a rough centre). "≤ bound" / "≥ bound" marks a group sitting on the
  lowest / highest value the fit allows.
- **Under a cell**: the reference value, when a reference is loaded (Reference tab).
- **show group table**: the same result as rows, one per residue, with a **Show** filter by class.
  - **Report (ln P)**: what to report. One value with its IQR in brackets for a single group; every group with its
    share for split residues; a bound statement for pinned residues.
  - **Middle run**: the value in the overall middle run.
  - **IQR**: the spread of all runs at this residue.
  - **Agreement %**: share of runs within ±1 ln P of the main group (70 % or more = determined).
  - **Other %**: runs in no group.
  - **Reporting peptides**: how many peptides carry this residue's deuterium.
  - **Block / Block size**: the resolution block the residue belongs to (residues seen by exactly the same
    peptides).
- **Group table CSV** saves the table in a simple, documented layout; **Class map figure** saves the map as a
  publication figure (SVG, 600 dpi PNG or PDF).
- **Hover** a cell to highlight that residue everywhere; **click** to open it in the Residue Inspector.

{MEAN}
- A determined cell gives one number you can report.
- A split cell gives two or more alternatives with their shares. All of them fit the data about equally well; the
  share says how often the optimiser found each one, **not** how likely each one is to be true.
- Neighbouring split residues often belong to the same resolution block: the data fix their sum but not how it is
  shared out. The Coupling and Why not determined tabs explain such cases.

{WATCH}
- Do not average the groups of a split residue; the average sits between them, where no run is.
- The shares depend on how the optimiser explores; with few runs they are rough.
"""},

    "residues.branch": {"title": "Branch profile", "classes": "end", "body": f"""
{WHAT}
The protection profile drawn so that you can see where the runs split. Instead of one line, the profile divides into
branches at residues where the runs fall into different groups, and joins again where they agree.

{_GROUPS}

{READ}
- **x axis**: residue number. **y axis**: ln P.
- **Dots**: groups. Size = share of runs; colour = residue class. ▼ / ▲ = a group on the lower / upper bound.
- **Paths** between dots at neighbouring residues: as wide as the share of runs that go from that group at one
  residue to that group at the next. Paths used by fewer than 3 % of runs, and runs in no group, are not drawn.
- **Grey bands**: residues that are not fitted. **Diamonds**: the reference, when loaded.
- Hover for the groups of a residue; click to open it in the Residue Inspector.

{MEAN}
- **One thick path**: the runs agree along that stretch.
- **A fork**: from that residue on, runs take different values. Follow the widths to see how the runs divide.
- **Crossing paths** between two neighbours (runs high at one residue are low at the next, and the reverse): the two
  residues trade protection. The data fix their sum, not each one. The Coupling tab measures this.

{WATCH}
- The paths connect neighbouring residues only. Links between distant residues are in the Coupling tab.
"""},

    "residues.density": {"title": "Where the runs put each residue", "body": f"""
{WHAT}
A heat map of where all the runs put each residue. Each column is one residue; going up the column, the colour shows
how many runs gave that ln P value, scaled so the most common value of each residue is 1 (brightest).

{READ}
- **x axis**: residue number. **y axis**: ln P. **Colour bar**: relative density, 1 = that residue's most common
  value.
- **Line**: the middle run.
- **Rings**: the groups of residues with two or more groups, sized by their share of runs.
- Hover to read the residue, its groups and the density at the pointer; click a column to open the residue in the
  Residue Inspector.

{MEAN}
- **One bright, short spot**: the runs agree; a determined residue.
- **Two or more spots**: alternative values (a split residue).
- **A bright spot at the very bottom or top**: the residue sits on the fit's lower or upper bound (pinned).
- **A long, dim smear**: the runs are spread out; the data say little about this residue.

{WATCH}
- Each column is scaled on its own, so colours cannot be compared between residues: a bright spot means "most
  common value for this residue", not "many runs overall".
"""},
}
