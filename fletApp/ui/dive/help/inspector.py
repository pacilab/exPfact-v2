"""Help text of the Residue Inspector (the side panel that opens when a residue is clicked)."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

HELP = {
    "inspector": {"title": "Residue Inspector", "classes": "end", "body": f"""
{WHAT}
Everything the runs say about one residue. It opens when you click a residue anywhere in DIVE, and stays on that
residue while you change tabs.

{READ}
- **Header**: the residue (amino acid and number), its class and the class rule in words.
- **Histogram**: where all the runs put this residue (x: ln P). Shaded bands are the groups' IQRs (the range holding
  the middle half of each group's runs); the dotted line is the middle run's value.
- **Report as a bound** (pinned residues): the limit to report instead of a value.
- **Groups**, biggest first. Each line gives the group's value (ln P of its own middle run), its IQR, its share of
  runs (bar and %) and number of runs. Tags: **middle run** = the overall middle run is in this group; **best run** =
  the overall best run is in this group.
- **Other**: runs in piles too small to be a group (under 10 % each).
- **Best cost per group** (split residues): the lowest cost reached inside each group. Nearly equal costs mean the
  data do not choose between the groups.
- **Middle run profile / Best run profile**: the residue's value in each of the two profiles.
- **Median · IQR**: over all runs.
- **On lower / upper bound**: the share of runs at the fit's limits.
- **Reporting peptides**: how many peptides carry its deuterium.
- **Resolution block**: "single residue", or the residues it is always measured with.
- **‹ ›**: previous / next residue. **✕**: close. Drag the left edge to resize the panel.

{MEAN}
- **One group**, narrow IQR: a determined value; report the group value.
- **Several groups with similar best costs**: real alternatives; report each with its share.
- **Most runs on a bound**: report the bound.
- **A resolution block of several residues**: the data only see the block's sum; look at the block's other members
  too.

{WATCH}
- A group's share is how often the optimiser found it, not the probability that it is right.
"""},
}
