/**
 * DIVE - the replicate ensemble.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * ExPfact repeats every fit from many starts. The replicates agree on how
 * well they fit and disagree on the protection factors, because peptides
 * constrain combinations of residues rather than single ones. This view
 * turns that ensemble into a reportable result, in the order it should be
 * read: which profile to report and why; what each residue's groups are;
 * which residues trade off; whether the structure is real and would
 * reproduce; and how it compares with an independent reference.
 */

import { Empty, Notice } from "../components/Panel";
import { PageHead } from "../components/PageHead";
import { SequenceRibbon } from "../components/SequenceRibbon";
import { SummarySection } from "../components/ensemble/Summary";
import { CostLandscapePanel } from "../components/ensemble/CostLandscape";
import { ResiduesSection } from "../components/ensemble/Residues";
import { CouplingSection } from "../components/ensemble/Coupling";
import { ReproducibilitySection } from "../components/ensemble/Reproducibility";
import { ReferenceSection } from "../components/ensemble/Reference";
import { useActiveDataset, useApp, type EnsembleSection } from "../state/store";
import { useEnsembleOverview } from "../lib/ensembleCache";
import { pct } from "../lib/format";
import { BASIS_OPTIONS } from "../lib/runBasis";
import { Segmented } from "../components/Controls";

export const ENSEMBLE_SECTIONS: { id: EnsembleSection; label: string }[] = [
  { id: "summary", label: "Summary" },
  { id: "residues", label: "Residues" },
  { id: "coupling", label: "Coupling" },
  { id: "reproducibility", label: "Reproducibility" },
  { id: "reference", label: "Reference" },
];

export function EnsembleView() {
  const dataset = useActiveDataset();
  const keepP = useApp((s) => s.keepP);
  const runs = useApp((s) => s.ensembleRuns);
  const setRuns = useApp((s) => s.setEnsembleRuns);
  const section = useApp((s) => s.ensembleSection);
  const setSection = useApp((s) => s.setEnsembleSection);
  const setView = useApp((s) => s.setView);
  const isRun = dataset?.kind === "run";
  const { data, error, loading } = useEnsembleOverview(isRun ? dataset!.id : null, keepP, runs);

  if (!dataset) {
    return (
      <Empty title="No result selected">
        Add a run in the workspace, then pick it from the dataset drawer.{" "}
        <button className="btn btn--sm" onClick={() => setView("workspace")}>Go to workspace</button>
      </Empty>
    );
  }
  if (!isRun) {
    return (
      <Empty title="This dataset has no replicate ensemble">
        <span className="mono">{dataset.label}</span> is a raw DynamX state; it carries measured
        uptake but no fit.
      </Empty>
    );
  }

  return (
    <div>
      <PageHead
        kicker="Replicate ensemble"
        title={dataset.label}
        path={dataset.id}
        chips={data ? [
          ["runs", String(data.n_runs)],
          ["indistinguishable", `${data.n_kept} (P ≥ ${pct(keepP)})`],
          ["groups from", data.runs === "good" ? `good runs (${data.n_basis})` : `all runs (${data.n_basis})`],
          ["medoid", data.medoid_run],
          ["peptides", String(data.n_peptides)],
          ["free residues", String(data.n_free)],
        ] : []}
        tabs={ENSEMBLE_SECTIONS}
        section={section}
        onSection={(s) => setSection(s as EnsembleSection)}
        aside={
          <Segmented
            label="Groups, medoid, median and mean from"
            value={runs}
            options={BASIS_OPTIONS}
            onChange={setRuns}
          />
        }
      />

      {loading && !data ? (
        <>
          <div className="loading-line" />
          <p className="small muted">Reading every replicate and re-scoring it against the data…</p>
        </>
      ) : null}
      {error ? (
        <Notice kind="error">
          {error}
          <div className="tiny dim" style={{ marginTop: 4 }}>
            The ensemble analyses need the per-replicate <span className="mono">.pfact</span> and{" "}
            <span className="mono">.Dpred</span> files ExPfact writes next to <span className="mono">all.sp</span>.
          </div>
        </Notice>
      ) : null}

      {data ? (
        <>
          <SequenceRibbon
            sequence={data.sequence}
            classes={data.classes}
            title="What the ensemble determines"
            note="hover a residue to trace it through every chart · click to inspect"
          />
          {section === "summary" ? (
            <>
              <SummarySection dataset={dataset} data={data} />
              <CostLandscapePanel dataset={dataset} data={data} />
            </>
          ) : null}
          {section === "residues" ? <ResiduesSection dataset={dataset} data={data} /> : null}
          {section === "coupling" ? <CouplingSection dataset={dataset} data={data} /> : null}
          {section === "reproducibility" ? <ReproducibilitySection dataset={dataset} data={data} /> : null}
          {section === "reference" ? <ReferenceSection dataset={dataset} data={data} /> : null}
        </>
      ) : null}
    </div>
  );
}
