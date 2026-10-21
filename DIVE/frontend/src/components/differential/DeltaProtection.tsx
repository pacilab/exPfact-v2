/**
 * DIVE - residue-level differential protection.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * What ExPfact adds over peptide-level software: a difference in
 * protection at single-residue resolution. The interval comes from
 * resampling both solution ensembles, so it reflects the non-uniqueness
 * of the underlying fits rather than assuming each is a point estimate.
 * Residues that either run cannot constrain are hatched and excluded from
 * the verdict, because a difference between two undetermined numbers is
 * not a finding.
 */

import { useMemo } from "react";
import { Plot } from "../Plot";
import { Panel, Notice } from "../Panel";
import { DataTable } from "../DataTable";
import { baseLayout, plotConfig, lineStyle, TOKENS } from "../../lib/theme";
import { useApp } from "../../state/store";
import type { DifferentialProtectionResponse } from "../../api/types";

export function DeltaProtectionPanel({
  result, comparisonIndex, loading,
}: {
  result: DifferentialProtectionResponse;
  comparisonIndex: number;
  loading: boolean;
}) {
  const { mode, display } = useApp();
  const tokens = TOKENS[mode];
  const comparison = result.comparisons[comparisonIndex];

  const traces = useMemo(() => {
    const x = result.residues;
    const out: Record<string, unknown>[] = [];

    out.push({
      x: [...x, ...[...x].reverse()],
      y: [...comparison.ci_high, ...[...comparison.ci_low].reverse()],
      type: "scatter", mode: "lines", fill: "toself",
      fillcolor: tokens.band, line: { width: 0 },
      name: "Confidence interval", hoverinfo: "skip",
    });

    out.push({
      x, y: comparison.delta,
      type: "scatter", mode: "lines",
      line: lineStyle(tokens.categorical[0]),
      name: comparison.label, connectgaps: false,
      customdata: x.map((_, i) => [
        result.sequence?.[i] ?? "",
        comparison.significant[i] ? "significant" :
          !comparison.reportable[i]
            ? (comparison.uncovered[i] ? "no coverage" : "solutions disagree")
            : "not significant",
      ]),
      hovertemplate:
        "Residue %{x} %{customdata[0]}<br>Δ = %{y:.2f}<br><i>%{customdata[1]}</i><extra></extra>",
    });

    // Significant residues marked individually, so the verdict is visible
    // at a glance and does not rely on reading the band.
    const significantX: number[] = [];
    const significantY: (number | null)[] = [];
    comparison.significant.forEach((flag, i) => {
      if (flag) {
        significantX.push(result.residues[i]);
        significantY.push(comparison.delta[i]);
      }
    });
    out.push({
      x: significantX, y: significantY,
      type: "scatter", mode: "markers",
      marker: {
        color: significantY.map((v) =>
          (v ?? 0) > 0 ? tokens.diverging.high : tokens.diverging.low),
        size: 8, symbol: "circle", line: { color: tokens.surface, width: 1.5 },
      },
      name: "Significant residue",
      hovertemplate: "Residue %{x}<br>Δ = %{y:.2f}<extra>significant</extra>",
    });

    return out;
  }, [comparison, result, tokens]);

  const shapes = useMemo(() => {
    const marks: Record<string, unknown>[] = [];
    let start: number | null = null;
    let kind: string | null = null;
    const status = comparison.reportable.map((ok, i) =>
      ok ? "ok" : comparison.uncovered[i] ? "uncovered" : "unresolved");
    const flush = (endIndex: number) => {
      if (start === null || kind === null || kind === "ok") return;
      marks.push({
        type: "rect", xref: "x", yref: "paper",
        x0: result.residues[start] - 0.5, x1: result.residues[endIndex] + 0.5,
        y0: 0, y1: 1,
        fillcolor: kind === "uncovered"
          ? "rgba(208,59,59,0.09)" : "rgba(250,178,25,0.10)",
        line: { width: 0 }, layer: "below",
      });
    };
    status.forEach((entry, i) => {
      if (entry !== kind) {
        if (start !== null) flush(i - 1);
        start = i;
        kind = entry;
      }
    });
    if (start !== null) flush(status.length - 1);
    return marks;
  }, [comparison, result.residues]);

  return (
    <Panel
      title={`Differential protection — ${comparison.label}`}
      description={<>{comparison.method}. Shaded stretches are residues one or both runs cannot determine; they are excluded from the significance verdict.</>}
      actions={
        <span className="badge">
          {comparison.n_significant} significant of {comparison.n_reportable} reportable
        </span>
      }
    >
      <Plot
        data={traces}
        layout={{
          ...baseLayout(tokens, {
            xTitle: "Residue",
            yTitle: result.y_label,
            zeroLineY: true,
            hovermode: "x unified",
          }),
          shapes,
        }}
        config={plotConfig(`delta_protection_${comparison.state.label}`)}
        height={380}
        loading={loading}
      />

      <div className="legend-key">
        <span><i style={{ background: tokens.diverging.high }} />
          Higher protection in {comparison.state.label}</span>
        <span><i style={{ background: tokens.diverging.low }} />
          Lower protection in {comparison.state.label}</span>
        <span><i style={{ background: "rgba(250,178,25,0.35)" }} />Solutions disagree</span>
        <span><i style={{ background: "rgba(208,59,59,0.3)" }} />No coverage</span>
      </div>

      {comparison.n_reportable < result.residues.length * 0.5 ? (
        <Notice kind="warning">
          Fewer than half the residues are reportable in this comparison. Residue-level
          differences here rest on a small part of the sequence — read the peptide-level
          Woods plot alongside it.
        </Notice>
      ) : null}

      {display.showTables ? (
        <div style={{ marginTop: 12 }}>
          <DataTable
            columns={[
              { key: "residue", label: "Residue" },
              { key: "aa", label: "AA" },
              { key: "delta", label: result.y_label, digits: 3 },
              { key: "low", label: "CI low", digits: 3 },
              { key: "high", label: "CI high", digits: 3 },
              { key: "status", label: "Status" },
            ]}
            rows={result.residues.map((residue, i) => ({
              residue,
              aa: result.sequence?.[i] ?? "",
              delta: comparison.delta[i],
              low: comparison.ci_low[i],
              high: comparison.ci_high[i],
              status: comparison.significant[i] ? "significant"
                : !comparison.reportable[i]
                  ? (comparison.uncovered[i] ? "no coverage" : "solutions disagree")
                  : "not significant",
            }))}
          />
        </div>
      ) : null}
    </Panel>
  );
}
