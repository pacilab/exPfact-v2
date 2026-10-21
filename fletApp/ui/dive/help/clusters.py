"""Help texts of the Results → Clusters & reproducibility tab."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

_IDEA = """The Residues tab looks at one residue at a time. Clustering looks at **whole runs**: are there groups of runs
whose complete profiles are alike, and different from the rest? Such groups would be distinct families of
solutions."""

HELP = {
    "clusters.run": {"title": "Run clustering", "body": f"""
{WHAT}
{_IDEA}

The method (open "Method and settings used" to see the values used):
1. **Residues**: the fitted residues that vary between runs and are not stuck on a bound in 20 % or more of runs.
2. **Scale**: each residue is put on the same scale (z-score), so residues with a large spread do not dominate.
3. **Reduce**: PCA keeps the main directions of variation (80 % of the variance by default).
4. **Cluster**: HDBSCAN finds dense groups of runs; runs in no dense group are "noise".
5. **Null test**: the same pipeline on a shuffled copy (each residue's values shuffled between runs separately,
   which destroys any real families). It must find no clusters.
6. **Stability**: the whole pipeline is redone on random subsets of 80 % of the runs; a cluster that comes back
   each time is stable.
7. **Centres**: each cluster's centre is its middle run, measured on the raw ln P values (the same yardstick as the
   reported middle run).

{READ}
- **Min cluster size**: the smallest group that counts as a cluster, in % of runs (default 2 %; the number of runs
  is shown underneath). Smaller values find smaller groups but risk noise.
- **PCA variance**: how much of the variation PCA keeps.
- **Bootstrap**: how many stability repeats (more = slower, more reliable). Off skips the stability test.
- **Map**: PCA or t-SNE for the cluster map (display only; clustering is always done in PCA space).
- **Run**: redo the clustering with these settings. A progress bar shows the time left.
- The **sentence** under the method gives the verdict in words.

{MEAN}
- **No clusters (one crowd)**: the runs do not form families. Their differences are residue by residue; read the
  group table, not clusters.
- **One main cluster plus small stable ones**: local alternatives that differ at a few residues (listed in the table).
- **Clusters that also appear in the shuffled copy, or are not stable**: artefacts; do not report them.

{WATCH}
- Clustering does not replace the middle run or the per-residue group table; it adds the small alternatives.
"""},

    "clusters.tile_found": {"title": "Clusters found", "body": f"""
{WHAT}
How many clusters HDBSCAN found among the runs. When it finds none, all runs are treated as one big cluster.

{MEAN}
- 1 (one big cluster): no families of solutions.
- More than 1: check the Shuffled copy and stability tiles before trusting them.
"""},

    "clusters.tile_noise": {"title": "Runs in no cluster", "body": f"""
{WHAT}
The share of runs HDBSCAN left out of every cluster ("noise"): runs in no dense region.

{MEAN}
- A small share is normal. A large share means the runs are spread out without dense families; the clusters found
  then describe only part of the runs.
"""},

    "clusters.tile_null": {"title": "Shuffled copy", "body": f"""
{WHAT}
How many clusters the same method finds in a **shuffled copy** of the runs: each residue's values are shuffled
between runs separately, which keeps every residue's distribution but destroys any real families.

{MEAN}
- **Must be 0.** If the shuffled copy also has clusters, the method finds clusters in data that have none, so the
  clusters in the real runs cannot be trusted. Try a larger minimum cluster size.
"""},

    "clusters.tile_stable": {"title": "Most stable small cluster", "body": f"""
{WHAT}
The best stability among the small clusters: the mean **Jaccard index** over the bootstrap repeats (1 = the same
runs come back every time), with how many repeats reached 0.75.

{MEAN}
- **≥ 0.75**: stable; the cluster is a real feature of the runs.
- **0.5–0.75**: doubtful. **Below 0.5**: not reproducible; do not report.
"""},

    "clusters.tile_centre": {"title": "Main-cluster centre", "body": f"""
{WHAT}
The run at the centre of the main (largest) cluster, and whether it is the same run as the reported middle run.

{MEAN}
- **= reported medoid ✓**: the middle run used everywhere else is also the centre of the main family. Consistent.
- **≠**: the main cluster's centre differs from the overall middle run; compare the two profiles in the Cluster
  profiles card.
"""},

    "clusters.map": {"title": "Cluster map", "body": f"""
{WHAT}
Every run as one dot, placed so that runs with similar profiles are close together.

{READ}
- **Axes**: the first two principal components (PCA), or a t-SNE layout when chosen under Map (t-SNE is for display
  only; distances on it are not meaningful).
- **Colours**: clusters; **grey**: runs in no cluster.
- **Diamonds**: each cluster's centre run. **Star**: the reported middle run.
- **Click** a run: draws its profile in Cluster profiles. **Click** a diamond: focuses that cluster in every chart.

{MEAN}
- Separate, compact colour groups: distinct families of solutions.
- One cloud with colours inside it: the clusters are only denser parts of one crowd.

{WATCH}
- Two components show only part of the variation (see PCA scree); runs that overlap here can still differ.
"""},

    "clusters.profiles": {"title": "Cluster profiles", "body": f"""
{WHAT}
The protection profile of each cluster: the median ln P of its runs, with a band holding the middle 50 % of them.

{READ}
- **Shaded residues**: where a small cluster differs from the main one by at least 1 ln P (its **defining
  residues**).
- A tapped run from the map is drawn as its own line.
- Hover to trace a residue; click to open it in the Residue Inspector.

{MEAN}
- Clusters that differ only at a few shaded residues are local alternatives (often a swap or a split block), not
  different overall solutions.
"""},

    "clusters.stability": {"title": "Stability", "body": f"""
{WHAT}
How well each cluster comes back when the whole method is redone on a random 80 % of the runs. Each dot is one
repeat; the value is the **Jaccard index** between the cluster and its best match in the repeat (1 = the same runs).

{READ}
- One column per cluster. Dashed lines at 0.75 (stable above) and 0.5 (not reproducible below).
- Click a column to focus that cluster.

{MEAN}
- Dots mostly above 0.75: stable cluster. Dots scattered low: the cluster depends on which runs happened to be
  included; do not report it.
"""},

    "clusters.scree": {"title": "PCA scree", "body": f"""
{WHAT}
How much of the variation between runs the first principal components explain, added up (cumulative).

{MEAN}
- **A steep rise to 80 % in a few components**: the runs differ along a few global directions (whole-profile
  families are possible).
- **A slow, steady rise** (many components needed): the runs differ residue by residue, independently; no single
  direction dominates. This is the usual case, and it agrees with reading ambiguity per residue.
"""},

    "clusters.table": {"title": "Cluster table", "body": f"""
{WHAT}
One row per cluster (and the noise).

{READ}
- **Runs / Share**: size of the cluster.
- **Centre run (raw)**: its middle run, by run number; "(medoid)" when it is the reported middle run.
- **Centre cost % / Median cost %**: how much worse than the best run its centre and its typical run fit.
- **Mean Jaccard / Repeats ≥ 0.75 / Stability**: the bootstrap stability.
- **Defining residues**: residues where its median differs from the main cluster's by at least 1 ln P (main → this).
- Click a row to focus that cluster in every chart.
- **Labels CSV**: each run's cluster. **Table CSV**: this table. **Centre run .pfact**: a cluster centre's profile.

{MEAN}
- A cluster with a cost close to the main one and stable membership is a genuine alternative solution: report it
  with its defining residues.
- A cluster with a clearly higher cost is a worse solution the optimiser sometimes ends in.
"""},

    # ── reproducibility ─────────────────────────────────────────────────────
    "clusters.families": {"title": "Are there families of solutions?", "body": f"""
{WHAT}
A second check for whole-profile families, independent of HDBSCAN. The runs are clustered with Ward's method into
k = 2, 3, … clusters, and each split is scored with the **silhouette** (how well separated the clusters are: 1 =
perfectly separated, 0 = not at all). The same is done on a shuffled copy (each residue shuffled between runs
separately), which has no families by construction.

{READ}
- **Solid line**: silhouette of the real runs for each k. **Dashed line and band**: the shuffled copies (mean and
  maximum).
- The **sentence** says whether the real runs beat the shuffled copy.

{MEAN}
- **Real line above the band**: there is structure beyond each residue's own distribution: families or locked sets
  (Coupling tab).
- **Real line inside or below the band**: no global families. Any split of whole profiles would be arbitrary. Read
  the ambiguity per residue and per locked set instead.
"""},

    "clusters.split": {"title": "Split-half reproducibility", "body": f"""
{WHAT}
Would a second, independent ExPfact campaign give the same answer? The runs are split at random into two halves that
share no run. The whole reporting pipeline (groups, classes, middle run, best run) is redone on each half, and the
answers are compared. This is repeated for the chosen number of splits.

{READ}
- **Splits** and **Run test**: start the test (it takes a few seconds; a progress bar shows the time left).
- **Tiles**: how much the group table and the single profiles change between halves (each tile has its own ?).
- **Box plot**: for each rule (best run, middle run, mean of all runs), how different the two halves' profiles are
  (RMS difference in ln P over residues), one dot per split. The dotted line is the difference between two random
  runs, for scale.

{MEAN}
- **Group table**: if shares move little and the main group stays the same, the per-residue result is
  reproducible; this is what a second campaign would confirm.
- **Middle run well below the dotted line**: the middle run is a reproducible representative. Near the line: two
  campaigns would pick very different representatives; do not read single residues of any one profile without the
  group table.
- The best run usually reproduces worse than the middle run, because it is an arbitrary pick among equals.
- The mean reproduces best but is not a solution of the model (it fits worse).
"""},

    "clusters.tile_shares": {"title": "Group table: shares move by", "body": f"""
{WHAT}
For split residues: how much the shares of their groups change between the two halves, in percentage points (half
the sum of the absolute changes, averaged over split residues and splits). Underneath: the worst residue.

{MEAN}
- A few points: the group shares are reproducible.
- Tens of points: the shares depend on which runs were done; read them as rough.
"""},

    "clusters.tile_main": {"title": "Same main group", "body": f"""
{WHAT}
For split residues: how often the biggest group is the same in both halves.

{MEAN}
- Close to 100 %: the ranking of the alternatives is reproducible.
- Much lower: the groups are close in size; neither can be called the main answer.
"""},

    "clusters.tile_mid": {"title": "Middle run between halves", "body": f"""
{WHAT}
The typical difference (RMS, ln P) between the two halves' middle runs, and that difference as a share of the
difference between two random runs. Underneath: how often the two middle runs sit in the same group at split
residues.

{MEAN}
- Well below 50 % of the random-pair difference: the middle run is a reproducible representative.
- Close to 100 %: the two halves pick representatives as different as two random runs.
"""},

    "clusters.tile_best": {"title": "Best run between halves", "body": f"""
{WHAT}
The same as for the middle run, for the best (lowest-cost) run of each half.

{MEAN}
- Usually larger than for the middle run: the best run is one arbitrary pick among runs that fit equally well, so a
  second campaign rarely finds the same one.
"""},
}
