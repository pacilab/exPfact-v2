/**
 * DIVE - fit diagnostics.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * A single cost number hides where a fit fails. These panels show the
 * per-peptide residuals that drive it, the parity between measured and
 * predicted uptake, and the spread of costs across optimiser replicates -
 * a broad or multi-modal cost distribution is the signature of a problem
 * with many acceptable answers.
 */

import { useMemo } from "react";
import { Plot } from "../Plot";
import { Panel, Notice, StatTile } from "../Panel";
import { DataTable } from "../DataTable";
import { baseLayout, plotConfig, TOKENS } from "../../lib/theme";
import { scatterType } from "../../lib/gl";
import { useApp } from "../../state/store";
import type { Dataset } from "../../state/store";
import type { FitQualityResponse } from "../../api/types";

export function FitQualityPanel({
  dataset, data, loading, error, onSelectPeptide, ensembleAvailable = false,
}: {
  dataset: Dataset;
  data: FitQualityResponse | null;
  loading: boolean;
  error: string | null;
  onSelectPeptide?: (row: number) => void;
  /** When the replicate analysis exists, its cost landscape supersedes the histogram here. */
  ensembleAvailable?: boolean;
}) {
  const { mode, display, setView, setEnsembleSection } = useApp();
  const tokens = TOKENS[mode];

  const residualTrace = useMemo(() => {
    if (!data?.residuals) return [];
    const order = data.peptides.map((p, i) => ({ p, value: data.residuals![i] }))
      .sort((a, b) => (b.value ?? -Infinity) - (a.value ?? -Infinity));
    return [{
      x: order.map((o) => `${o.p.start}–${o.p.end}`),
      y: order.map((o) => o.value),
      type: "bar",
      marker: {
        color: order.map((_, i) => (i < 5 ? tokens.status.critical : tokens.categorical[0])),
        line: { width: 0 },
      },
      customdata: order.map((o) => [o.p.sequence ?? "", o.p.index]),
      hovertemplate:
        "Peptide %{customdata[1]} (%{x})<br>%{customdata[0]}<br>residual %{y:.5f}<extra></extra>",
      name: "Residual",
    }];
  }, [data, tokens]);

  const parityTrace = useMemo(() => {
    if (!data?.parity.observed || !data.parity.predicted) return [];
    const observed = data.parity.observed;
    const predicted = data.parity.predicted;
    const finite = observed.filter((v): v is number => v !== null);
    const lo = Math.min(...finite, 0);
    const hi = Math.max(...finite);
    return [
      {
        x: [lo, hi], y: [lo, hi], type: "scatter", mode: "lines",
        line: { color: tokens.axis, width: 1, dash: "solid" },
        name: "Perfect agreement", hoverinfo: "skip",
      },
      {
        x: observed, y: predicted, type: scatterType(), mode: "markers",
        marker: { color: tokens.categorical[0], size: 5, opacity: 0.5 },
        name: "Peptide × timepoint",
        hovertemplate: "measured %{x:.3f}<br>predicted %{y:.3f}<extra></extra>",
      },
    ];
  }, [data, tokens]);

  const costTrace = useMemo(() => {
    if (!data?.scores) return [];
    return [{
      x: data.scores.cost_no_harm,
      type: "histogram",
      marker: { color: tokens.categorical[0], line: { color: tokens.surface, width: 1 } },
      nbinsx: 40,
      name: "Replicate cost",
      hovertemplate: "cost %{x}<br>%{y} replicates<extra></extra>",
    }];
  }, [data, tokens]);

  const metrics = data?.parity.metrics;

  return (
    <>
      <div className="tiles">
        <StatTile
          label="RMSE"
          value={metrics?.rmse != null ? metrics.rmse.toFixed(4) : "—"}
          unit={data?.parity.scale === "Da" ? "Da" : ""}
          note="measured vs predicted uptake"
        />
        <StatTile
          label="R²"
          value={metrics?.r2 != null ? metrics.r2.toFixed(4) : "—"}
          note={`${metrics?.n_valid ?? 0} peptide × timepoint values`}
        />
        <StatTile
          label="Bias"
          value={metrics?.bias != null ? (metrics.bias >= 0 ? "+" : "") + metrics.bias.toFixed(4) : "—"}
          note="predicted − measured"
        />
        <StatTile
          label="Solutions kept"
          value={data ? `${data.n_accepted}` : "—"}
          note={data ? `of ${data.n_replicates} replicates` : ""}
        />
      </div>

      {error ? <Notice kind="error">{error}</Notice> : null}

      <Panel
        title="Per-peptide fit residuals"
        description="Ranked worst first. The five largest are highlighted — a fit whose cost is dominated by a handful of peptides is telling you about those peptides, not about the protein."
      >
        <Plot
          data={residualTrace}
          layout={{
            ...baseLayout(tokens, {
              xTitle: "Peptide (residue range)", yTitle: "Residual", showLegend: false,
              margin: { b: 92 },
            }),
            bargap: 0.25,
          }}
          config={plotConfig(`${dataset.label}_peptide_residuals`)}
          height={300}
          loading={loading}
          onPointClick={(_, index) => {
            const sorted = data?.peptides.map((p, i) => ({ p, v: data.residuals?.[i] }))
              .sort((a, b) => (b.v ?? -Infinity) - (a.v ?? -Infinity));
            const chosen = sorted?.[index];
            if (chosen) onSelectPeptide?.(chosen.p.row);
          }}
        />
        {data?.worst_peptides.length ? (
          <div style={{ marginTop: 12 }}>
            <DataTable
              columns={[
                { key: "rank", label: "Rank" },
                { key: "index", label: "Peptide" },
                { key: "start", label: "Start" },
                { key: "end", label: "End" },
                { key: "sequence", label: "Sequence" },
                { key: "residual", label: "Residual", digits: 5 },
              ]}
              rows={data.worst_peptides as unknown as Record<string, unknown>[]}
              onRowClick={(i) => onSelectPeptide?.(data.worst_peptides[i].row)}
              caption="Click a row to inspect that peptide's uptake curve."
            />
          </div>
        ) : null}
      </Panel>

      <div className="grid grid--2">
        <Panel
          title="Measured against predicted"
          description="Every peptide at every exposure. Systematic departure from the diagonal is a model problem; scatter about it is noise."
        >
          <Plot
            data={parityTrace}
            layout={baseLayout(tokens, {
              xTitle: `Measured (${data?.parity.scale ?? ""})`,
              yTitle: `Predicted (${data?.parity.scale ?? ""})`,
            })}
            config={plotConfig(`${dataset.label}_parity`)}
            height={320}
            loading={loading}
          />
        </Panel>

        <Panel
          title="Optimiser cost across replicates"
          description="Each replicate starts from a different point. A long tail or several modes means the landscape has many acceptable answers — read the ensemble panel next."
        >
          {ensembleAvailable ? (
            <Notice kind="info">
              Every replicate of this run has been re-scored against the data; the cost
              landscape, with the runs the data cannot tell apart from the best, is in the
              ensemble view.{" "}
              <button
                className="btn btn--sm"
                onClick={() => { setEnsembleSection("summary"); setView("ensemble"); }}
              >
                Open the cost landscape →
              </button>
            </Notice>
          ) : data?.scores ? (
            <Plot
              data={costTrace}
              layout={baseLayout(tokens, {
                xTitle: "Cost (without harmonic term)", yTitle: "Replicates", showLegend: false,
              })}
              config={plotConfig(`${dataset.label}_replicate_costs`)}
              height={320}
              loading={loading}
            />
          ) : (
            <Notice kind="info">
              This run has no <span className="mono">_all_scores.csv</span>, so the
              replicate cost distribution is unavailable.
            </Notice>
          )}
          {display.showTables && data ? (
            <div style={{ marginTop: 12 }}>
              <DataTable
                columns={[
                  { key: "replicate", label: "Replicate" },
                  { key: "cost", label: "Mean cost", digits: 6 },
                ]}
                rows={data.leaderboard as unknown as Record<string, unknown>[]}
                caption="The leaderboard from diff.list, best first."
              />
            </div>
          ) : null}
        </Panel>
      </div>
    </>
  );
}
