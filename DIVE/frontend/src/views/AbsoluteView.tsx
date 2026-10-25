/**
 * DIVE - single-result analysis.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Everything one ExPfact run can say on its own, ordered the way a result
 * should be read: what the protection profile is, whether the fit that
 * produced it reproduces the data, and how far the data actually
 * constrain it.
 */

import { useState } from "react";
import { DisplayControls } from "../components/DisplayControls";
import { PageHead } from "../components/PageHead";
import { SequenceRibbon } from "../components/SequenceRibbon";
import { Empty, Notice, Panel } from "../components/Panel";
import { ProtectionProfilePanel } from "../components/absolute/ProtectionProfile";
import { UptakeCurvesPanel } from "../components/absolute/UptakeCurves";
import { FitQualityPanel } from "../components/absolute/FitQuality";
import { CoveragePanel } from "../components/absolute/Coverage";
import { BackExchangePanel } from "../components/absolute/BackExchange";
import { EnvelopePanel } from "../components/absolute/Envelopes";
import { useActiveDataset, useApp, type AbsoluteSection } from "../state/store";
import { useAsync } from "../lib/useAsync";
import { useEnsembleOverview } from "../lib/ensembleCache";
import { api } from "../api/client";
import type { FitQualityResponse } from "../api/types";

export const ABSOLUTE_SECTIONS: { id: AbsoluteSection; label: string }[] = [
  { id: "profile", label: "Protection" },
  { id: "uptake", label: "Uptake" },
  { id: "quality", label: "Fit quality" },
  { id: "coverage", label: "Coverage" },
  { id: "bx", label: "Back-exchange" },
  { id: "envelope", label: "Envelopes" },
];

export function AbsoluteView() {
  const dataset = useActiveDataset();
  const setView = useApp((s) => s.setView);
  const section = useApp((s) => s.absoluteSection);
  const setSection = useApp((s) => s.setAbsoluteSection);
  const keepP = useApp((s) => s.keepP);
  const [peptideRow, setPeptideRow] = useState(0);
  const ensemble = useEnsembleOverview(dataset?.kind === "run" ? dataset.id : null, keepP);

  const quality = useAsync<FitQualityResponse>(
    dataset && dataset.kind === "run" ? () => api.fitQuality(dataset.id) : null,
    [dataset?.id],
  );

  if (!dataset) {
    return (
      <Empty title="No result selected">
        Add a run in the workspace, then pick it from the sidebar.{" "}
        <button className="btn btn--sm" onClick={() => setView("workspace")}>
          Go to workspace
        </button>
      </Empty>
    );
  }

  if (dataset.kind !== "run") {
    return (
      <Empty title="This dataset has no fit">
        <span className="mono">{dataset.label}</span> is a raw DynamX state. It carries
        measured uptake but no protection factors, so it is available only in the
        differential views.
      </Empty>
    );
  }

  const peptides = quality.data?.peptides ?? [];

  return (
    <div>
      <PageHead
        kicker="Single result"
        title={dataset.label}
        path={dataset.id}
        chips={dataset.details ? [
          ["residues", String(dataset.details.n_residues)],
          ["peptides", String(dataset.details.n_peptides)],
          ["replicates", String(dataset.details.n_replicates)],
          ["uptake", dataset.details.uptake_scale === "Da" ? "absolute (Da)" : "fraction"],
          ...(dataset.details.temperature ? [["T", `${dataset.details.temperature} K`] as [string, string]] : []),
        ] : []}
        tabs={ABSOLUTE_SECTIONS}
        section={section}
        onSection={(id) => setSection(id as AbsoluteSection)}
      />

      {dataset.warnings.length ? (
        <>
          {dataset.warnings.map((warning) => (
            <Notice kind="warning" key={warning}>{warning}</Notice>
          ))}
        </>
      ) : null}

      {ensemble.data && ["profile", "coverage"].includes(section) ? (
        <SequenceRibbon
          sequence={ensemble.data.sequence}
          classes={ensemble.data.classes}
          note={
            <>
              classes from {ensemble.data.n_kept} indistinguishable runs ·{" "}
              <button className="btn btn--sm btn--ghost" style={{ minHeight: 0, padding: "0 4px" }}
                onClick={() => setView("ensemble")}>open the ensemble view →</button>
            </>
          }
        />
      ) : null}

      <DisplayControls
        showProtection={section === "profile"}
        showUptake={["uptake", "quality"].includes(section)}
        showTime={["uptake", "envelope"].includes(section)}
      />

      {section === "profile" ? <ProtectionProfilePanel dataset={dataset} /> : null}

      {section === "uptake" ? (
        <UptakeCurvesPanel
          dataset={dataset}
          peptides={peptides}
          onSelectPeptide={setPeptideRow}
        />
      ) : null}

      {section === "quality" ? (
        <FitQualityPanel
          dataset={dataset}
          data={quality.data}
          loading={quality.loading}
          error={quality.error}
          onSelectPeptide={(row) => { setPeptideRow(row); setSection("uptake"); }}
          ensembleAvailable={Boolean(ensemble.data)}
        />
      ) : null}

      {section === "coverage" ? <CoveragePanel dataset={dataset} /> : null}
      {section === "bx" ? <BackExchangePanel dataset={dataset} /> : null}

      {section === "envelope" ? (
        peptides.length ? (
          <EnvelopePanel
            dataset={dataset}
            peptides={peptides}
            peptideRow={peptideRow}
            onSelectPeptide={setPeptideRow}
          />
        ) : (
          <Panel title="Predicted isotopic envelope">
            <Notice kind="info">Loading the peptide list…</Notice>
          </Panel>
        )
      ) : null}
    </div>
  );
}
