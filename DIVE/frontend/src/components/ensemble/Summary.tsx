/**
 * DIVE - the representative profile and what competes with it.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * A replicate ensemble has to be turned into something reportable. This
 * panel shows the profile DIVE recommends - the medoid of the runs the data
 * cannot tell apart from the best - over the band of those runs, and scores
 * every alternative the same way: pushed back through the forward model.
 * Averages look smooth and often agree better with an independent
 * reference, but they are profiles no run found, and the cost says so.
 */

import { useMemo, useState } from "react";
import { Plot } from "../Plot";
import { Panel, StatTile, Notice } from "../Panel";
import { DataTable } from "../DataTable";
import { Toggle } from "../Controls";
import { api } from "../../api/client";
import { useApp } from "../../state/store";
import { useResidueLink } from "../../lib/residueLink";
import { baseLayout, CLASS_LABEL, lineStyle, plotConfig, TOKENS } from "../../lib/theme";
import { basisPhrase } from "../../lib/runBasis";
import { fmt, pct, signedPct } from "../../lib/format";
import { bandPolygon } from "../../lib/segments";
import type { Dataset } from "../../state/store";
import type { EnsembleOverview } from "../../api/types";

export function SummarySection({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const counts = data.class_counts;
  const cost = data.cost;
  const spread = data.spread;
  const medoid = data.estimators.find((e) => e.key === "medoid");
  const meanKept = data.estimators.find((e) => e.key === "mean_kept");
  const multi = data.table.filter((r) => r.modes.length > 1).length;

  return (
    <>
      <div className="tiles">
        <StatTile
          label="Indistinguishable runs"
          value={<>{data.n_kept}<span className="tile__unit">/ {data.n_runs}</span></>}
          note={`fit as well as the best in ≥${pct(data.keep_p)} of peptide resamples (≤${fmt(cost.kept_max_excess_pct, 1)}% above best)`}
        />
        <StatTile
          label="Determined residues"
          value={<>{counts.determined}<span className="tile__unit">/ {data.n_free}</span></>}
          note={`${counts.split} split · ${counts.pinned} pinned · ${counts.broad} undetermined`}
        />
        <StatTile
          label="Parameters vs predictions"
          value={<>{fmt(spread.median_lnp_sd, 2)}<span className="tile__unit">ln P</span></>}
          note={`typical spread of a residue across runs, while predicted uptake varies by only ${fmt(spread.median_prediction_sd, 3)} ${spread.prediction_unit === "Da" ? "Da" : "(fraction)"}`}
        />
        <StatTile
          label="Resolution"
          value={<>{data.n_blocks}<span className="tile__unit">blocks</span></>}
          note={`${data.n_peptides} peptides; ${data.single_residue_blocks} blocks resolve a single residue`}
        />
      </div>

      <div className="verdict">
        <span>
          <span className="display">One solution, and the ambiguity around it.</span>
          The medoid <span className="mono">{data.medoid_run}</span> is a real run that fits
          within <strong>{signedPct(medoid?.excess_pct, 2)}</strong> of the best
          (<span className="mono">{data.best_run}</span>). A per-residue average of the same
          runs fits worse than <strong>{pct(meanKept?.runs_fitting_better)}</strong> of them
          ({signedPct(meanKept?.excess_pct)}): it is a profile no run found.
          {multi > 0 ? (
            <> {multi} residues fall into two or more groups the data cannot choose between;
            they are reported with every group and its share.</>
          ) : null}
        </span>
      </div>

      <RepresentativePanel dataset={dataset} data={data} />
      <EstimatorPanel dataset={dataset} data={data} />
    </>
  );
}

function RepresentativePanel({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const mode = useApp((s) => s.mode);
  const keepP = useApp((s) => s.keepP);
  const runs = data.runs;
  const tokens = TOKENS[mode];
  const link = useResidueLink("ens-representative");
  const [showBest, setShowBest] = useState(true);

  const traces = useMemo(() => {
    const x = data.residues;
    const band = data.band;
    const envelope = (hi: (number | null)[], lo: (number | null)[], fill: string, name: string) => ({
      ...bandPolygon(x, hi, lo),
      type: "scatter", mode: "lines", fill: "toself", fillcolor: fill, line: { width: 0 },
      name, hoverinfo: "skip",
    });
    const free = data.classes.map((c) => c !== "uncovered" && c !== "non_exchangeable");
    const mask = (arr: (number | null)[]) => arr.map((v, i) => (free[i] ? v : null));
    const med = data.estimators.find((e) => e.key === "medoid")!;
    const best = data.estimators.find((e) => e.key === "best")!;
    const out: Record<string, unknown>[] = [
      envelope(mask(band["95"]), mask(band["5"]), tokens.band, `5th–95th percentile of ${basisPhrase(data.runs, data.n_basis)}`),
      envelope(mask(band["75"]), mask(band["25"]), tokens.bandInner, "25th–75th percentile"),
    ];
    if (showBest) {
      out.push({
        x, y: mask(best.profile), type: "scatter", mode: "lines",
        line: { color: tokens.textMuted, width: 1.2, dash: "dot" }, name: `Best run (${data.best_run})`,
        hovertemplate: "best %{y:.2f}<extra></extra>",
      });
    }
    out.push({
      x, y: mask(med.profile), type: "scatter", mode: "lines",
      line: { ...lineStyle(tokens.accent, 2.4), shape: "linear" },
      name: `Medoid (${data.medoid_run})`, hoverinfo: "skip",
    });
    out.push({
      x, y: mask(med.profile), type: "scatter", mode: "markers", showlegend: false,
      marker: {
        size: 7, color: data.classes.map((c) => tokens.classes[c]),
        line: { color: tokens.surfaceRaised, width: 1.5 },
      },
      customdata: data.table.map((r) => [
        r.aa, CLASS_LABEL[r.class],
        r.modes.length > 1 ? r.modes.map((m) => `${m.centre.toFixed(1)} (${(m.share * 100).toFixed(0)}%)`).join(" · ") : "",
      ]),
      hovertemplate:
        "<b>%{customdata[0]}%{x}</b> · %{customdata[1]}<br>medoid %{y:.2f} ln P" +
        "<br>%{customdata[2]}<extra></extra>",
      name: "residue class",
    });
    return out;
  }, [data, tokens, showBest]);

  const layout = useMemo(() => ({
    ...baseLayout(tokens, { xTitle: "Residue", yTitle: "ln P", hovermode: "closest" }),
    shapes: link.shapes,
  }), [tokens, link.shapes]);

  return (
    <Panel
      title="Representative profile"
      description={
        <>
          The medoid of {basisPhrase(data.runs, data.n_basis)} over their spread. Markers are coloured
          by residue class; hover for the groups of a split residue, click to inspect it.
        </>
      }
      actions={
        <>
          <button className="btn btn--sm" onClick={() => void api.exportMedoid(dataset.id, keepP, runs)}>
            Medoid .pfact
          </button>
          <button className="btn btn--sm" onClick={() => void api.exportCampTable(dataset.id, keepP, runs)}>
            Group table CSV
          </button>
        </>
      }
    >
      <div className="row" style={{ marginBottom: 4 }}>
        <Toggle checked={showBest} onChange={setShowBest} label="show best run" />
      </div>
      <Plot
        data={traces}
        layout={layout}
        config={plotConfig(`${dataset.label}_representative_profile`)}
        height={400}
        onHoverX={link.onHoverX}
        onClickX={link.onClickX}
      />
    </Panel>
  );
}

function EstimatorPanel({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const mode = useApp((s) => s.mode);
  const display = useApp((s) => s.display);
  const tokens = TOKENS[mode];
  const rows = data.estimators;
  const scored = rows.filter((r) => r.excess_pct !== null);

  const traces = useMemo(() => [{
    type: "bar", orientation: "h",
    y: scored.map((r) => r.label), x: scored.map((r) => Math.max(r.excess_pct ?? 0, 0.001)),
    marker: {
      color: scored.map((r) => (r.key === "medoid" ? tokens.accent : r.is_run ? tokens.textMuted : tokens.accentWarm)),
    },
    customdata: scored.map((r) => [r.runs_fitting_better ?? 0, r.is_run ? "a real run" : "not a run"]),
    hovertemplate: "%{y}<br>%{x:.2f}% above the best run<br>%{customdata[0]:.0%} of runs fit better · %{customdata[1]}<extra></extra>",
  }], [scored, tokens]);

  const layout = useMemo(() => ({
    ...baseLayout(tokens, { xTitle: "Cost above the best run (%, log scale)", showLegend: false, logX: true }),
    margin: { l: 250, r: 20, t: 8, b: 46 },
    yaxis: { ...(baseLayout(tokens).yaxis as object), autorange: "reversed", automargin: true },
  }), [tokens]);

  return (
    <Panel
      title="Which profile to report"
      description={
        <>
          Every candidate scored the same way — through the forward model, against the same
          data. Teal is the recommended profile, grey other real runs, coral per-residue
          summaries that no run produced.
        </>
      }
    >
      {!data.scorer.available ? (
        <Notice kind="warning">
          Profiles that are not runs cannot be scored: {data.scorer.error}
        </Notice>
      ) : null}
      {data.scorer.notes.map((n) => <Notice kind="info" key={n}>{n}</Notice>)}
      <Plot data={traces} layout={layout} config={plotConfig(`${dataset.label}_estimators`)} height={60 + 34 * scored.length} />
      <div style={{ marginTop: 12 }}>
        <DataTable
          columns={[
            { key: "label", label: "Profile" },
            { key: "run", label: "Run" },
            { key: "cost", label: "Cost", digits: 4 },
            { key: "excess", label: "Above best", digits: 2 },
            { key: "better", label: "Runs fitting better", digits: 1 },
            { key: "rms", label: "RMS to medoid (ln P)", digits: 2 },
          ]}
          rows={rows.map((r) => ({
            label: r.label, run: r.run ?? "not a run", cost: r.cost,
            excess: r.excess_pct, better: r.runs_fitting_better === null ? null : r.runs_fitting_better * 100,
            rms: r.rms_to_medoid,
          }))}
          caption={
            display.showTables
              ? rows.map((r) => `${r.label}: ${r.note}`).join(" ")
              : "Cost is the optimiser's own objective (Σ squared residuals / peptides). Percentages are percent."
          }
        />
      </div>
    </Panel>
  );
}
