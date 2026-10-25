/**
 * DIVE - peptide coverage and digestion.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * How many peptides report on each residue is the best predictor of
 * whether residue-level protection is determined there, so this sits
 * beside the protection profile rather than in a separate tool. The map
 * distinguishes covered from *reporting*: the first amide of a peptide
 * exchanges too fast to be seen and is excluded by the fit.
 */

import { useMemo } from "react";
import { Plot } from "../Plot";
import { Panel, Notice, StatTile } from "../Panel";
import { DataTable } from "../DataTable";
import { useAsync } from "../../lib/useAsync";
import { api } from "../../api/client";
import { baseLayout, plotConfig, TOKENS } from "../../lib/theme";
import { scatterType } from "../../lib/gl";
import { batchSegments } from "../../lib/segments";
import { useApp } from "../../state/store";
import type { Dataset } from "../../state/store";
import type { CoverageResponse } from "../../api/types";

export function CoveragePanel({ dataset }: { dataset: Dataset }) {
  const { mode, display } = useApp();
  const tokens = TOKENS[mode];
  const state = useAsync<CoverageResponse>(() => api.coverage(dataset.id), [dataset.id]);
  const coverage = state.data;

  const mapTraces = useMemo(() => {
    if (!coverage) return [];
    // Each peptide is a horizontal segment on its own row: the classic
    // coverage map, which shows where the redundancy actually comes from.
    // All segments share one trace so a large digest stays responsive.
    const sorted = [...coverage.peptides].sort((a, b) => a.start - b.start || a.end - b.end);
    const batched = batchSegments(
      sorted.map((peptide, row) => ({
        x0: peptide.start,
        x1: peptide.end,
        y: row,
        meta: [peptide.index, `${peptide.start}\u2013${peptide.end}`, peptide.sequence ?? ""],
      })),
    );
    return [{
      ...batched,
      type: scatterType(),
      mode: "lines",
      line: { color: tokens.categorical[0], width: 3 },
      opacity: 0.85,
      showlegend: false,
      connectgaps: false,
      hovertemplate:
        "Peptide %{customdata[0]}: %{customdata[1]}<br>%{customdata[2]}<extra></extra>",
    }];
  }, [coverage, tokens]);

  const redundancyTrace = useMemo(() => {
    if (!coverage) return [];
    return [
      {
        x: coverage.residues, y: coverage.redundancy,
        type: "bar", marker: { color: tokens.categorical[0], line: { width: 0 } },
        name: "Peptides covering",
        hovertemplate: "Residue %{x}<br>%{y} peptides<extra></extra>",
      },
      {
        x: coverage.residues, y: coverage.reporting_redundancy,
        type: "scatter", mode: "lines",
        line: { color: tokens.categorical[1], width: 2 },
        name: "Peptides reporting",
        hovertemplate: "Residue %{x}<br>%{y} reporting<extra></extra>",
      },
    ];
  }, [coverage, tokens]);

  const summary = coverage?.summary;

  return (
    <>
      <div className="tiles">
        <StatTile
          label="Coverage"
          value={summary ? summary.coverage_percent.toFixed(1) : "—"}
          unit="%"
          note="residues under at least one peptide"
        />
        <StatTile
          label="Reporting coverage"
          value={summary ? summary.reporting_coverage_percent.toFixed(1) : "—"}
          unit="%"
          note={`first ${coverage?.n_term_exclude ?? 1} amide(s) excluded`}
        />
        <StatTile
          label="Mean redundancy"
          value={summary ? summary.mean_redundancy.toFixed(1) : "—"}
          note={`max ${summary?.max_redundancy ?? "—"}`}
        />
        <StatTile
          label="Peptide length"
          value={summary ? summary.mean_length.toFixed(1) : "—"}
          note={summary ? `range ${summary.min_length}–${summary.max_length}` : ""}
        />
      </div>

      {state.error ? <Notice kind="error">{state.error}</Notice> : null}
      {summary?.gaps.length ? (
        <Notice kind="warning">
          No peptide covers{" "}
          {summary.gaps.map(([a, b]) => (a === b ? `${a}` : `${a}–${b}`)).join(", ")}. Protection
          at those residues is not determined by these data.
        </Notice>
      ) : null}

      <Panel
        title="Coverage map"
        description="One row per peptide, positioned along the sequence. Zoom to a region to see exactly which peptides constrain it."
      >
        <Plot
          data={mapTraces}
          layout={{
            ...baseLayout(tokens, { xTitle: "Residue", showLegend: false, margin: { l: 40 } }),
            yaxis: {
              ...(baseLayout(tokens).yaxis as Record<string, unknown>),
              title: { text: "Peptide" }, showticklabels: false, showgrid: false,
            },
          }}
          config={plotConfig(`${dataset.label}_coverage_map`)}
          height={Math.min(520, 120 + (coverage?.peptides.length ?? 0) * 3.4)}
          loading={state.loading}
        />
      </Panel>

      <Panel
        title="Redundancy per residue"
        description="Bars count peptides spanning a residue; the line counts those that can actually report on it after the N-terminal exclusion."
      >
        <Plot
          data={redundancyTrace}
          layout={{
            ...baseLayout(tokens, { xTitle: "Residue", yTitle: "Peptides" }),
            bargap: 0,
          }}
          config={plotConfig(`${dataset.label}_redundancy`)}
          height={260}
          loading={state.loading}
        />
        {display.showTables && coverage ? (
          <div style={{ marginTop: 12 }}>
            <DataTable
              columns={[
                { key: "residue", label: "Residue" },
                { key: "aa", label: "AA" },
                { key: "covering", label: "Covering" },
                { key: "reporting", label: "Reporting" },
              ]}
              rows={coverage.residues.map((residue, i) => ({
                residue,
                aa: coverage.sequence?.[i] ?? "",
                covering: coverage.redundancy[i],
                reporting: coverage.reporting_redundancy[i],
              }))}
            />
          </div>
        ) : null}
      </Panel>
    </>
  );
}
