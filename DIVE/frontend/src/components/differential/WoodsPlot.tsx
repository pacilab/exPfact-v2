/**
 * DIVE - Woods plot.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Each peptide is a horizontal segment spanning the residues it covers,
 * placed at its difference in uptake from the reference state. The shaded
 * band is the significance limit; peptides inside it are drawn in muted
 * grey, because "not distinguishable from zero" is a result and should
 * not look like a small effect. Direction is carried by position and by
 * the diverging colour pair, and stated in the legend - never by colour
 * alone.
 */

import { useMemo, useState } from "react";
import { Plot } from "../Plot";
import { Panel, Notice } from "../Panel";
import { DataTable } from "../DataTable";
import { Select, Toggle } from "../Controls";
import { baseLayout, plotConfig, TOKENS } from "../../lib/theme";
import { scatterType } from "../../lib/gl";
import { batchSegments } from "../../lib/segments";
import type { Segment } from "../../lib/segments";
import { useApp } from "../../state/store";
import type { DifferentialUptakeResponse } from "../../api/types";

export function WoodsPlot({
  result, comparisonIndex, loading,
}: {
  result: DifferentialUptakeResponse;
  comparisonIndex: number;
  loading: boolean;
}) {
  const { mode, display } = useApp();
  const tokens = TOKENS[mode];
  const [timeIndex, setTimeIndex] = useState<number | "sum">("sum");
  const [invertY, setInvertY] = useState(false);
  const [showFitted, setShowFitted] = useState(true);

  const comparison = result.comparisons[comparisonIndex];

  const { deltas, critical, significant, fitted } = useMemo(() => {
    if (timeIndex === "sum") {
      const block = comparison.summed;
      return {
        deltas: block.delta as (number | null)[],
        critical: block.critical,
        significant: block.significant as boolean[],
        fitted: comparison.fitted?.summed ?? null,
      };
    }
    const block = comparison.per_timepoint;
    return {
      deltas: (block.delta as (number | null)[][]).map((row) => row[timeIndex]),
      critical: Array.isArray(block.critical)
        ? (block.critical as (number | null)[][]).map((row) => row[timeIndex])
        : block.critical,
      significant: (block.significant as boolean[][]).map((row) => row[timeIndex]),
      fitted: comparison.fitted
        ? comparison.fitted.per_timepoint.map((row) => row[timeIndex])
        : null,
    };
  }, [comparison, timeIndex]);

  /**
   * The significance limit to draw.
   *
   * The pooled test gives one limit that varies between peptides only
   * through their replicate counts, so it is usually all but constant. The
   * band is drawn at the median and the spread is stated beneath the plot;
   * each peptide's own limit stays exact in the hover and the table, so the
   * drawn band is never the only thing a verdict rests on.
   */
  const limit = useMemo(() => {
    if (typeof critical === "number") {
      return { median: critical, min: critical, max: critical, varies: false };
    }
    const values = (critical as (number | null)[])
      .filter((v): v is number => v !== null)
      .sort((a, b) => a - b);
    if (!values.length) return null;
    const median = values[Math.floor(values.length / 2)];
    const min = values[0];
    const max = values[values.length - 1];
    return { median, min, max, varies: median > 0 && (max - min) / median > 0.02 };
  }, [critical]);

  const traces = useMemo(() => {
    // Peptides are batched into three null-separated traces by verdict
    // rather than one trace each, so a thousand-peptide digest stays
    // responsive while every segment keeps its own hover readout.
    const groups: Record<"up" | "down" | "none", Segment[]> = { up: [], down: [], none: [] };

    result.peptides.forEach((peptide, i) => {
      const value = deltas[i];
      if (value === null || value === undefined) return;
      const isSignificant = significant[i];
      const ownLimit = typeof critical === "number"
        ? critical
        : (critical as (number | null)[])[i];
      const segment: Segment = {
        x0: peptide.start,
        x1: peptide.end,
        y: value,
        meta: [
          `${peptide.start}\u2013${peptide.end}`,
          peptide.sequence,
          value.toFixed(3),
          ownLimit == null ? "—" : `±${ownLimit.toFixed(3)}`,
          isSignificant ? "significant" : "not significant",
        ],
      };
      groups[!isSignificant ? "none" : value > 0 ? "up" : "down"].push(segment);
    });

    const hovertemplate =
      "%{customdata[0]} %{customdata[1]}" +
      "<br>Δ = %{customdata[2]} " + result.scale +
      "<br>limit %{customdata[3]}" +
      "<br><b>%{customdata[4]}</b><extra></extra>";

    const build = (
      key: "up" | "down" | "none", colour: string, name: string, emphasised: boolean,
    ) => {
      const batched = batchSegments(groups[key]);
      return {
        ...batched,
        type: scatterType(),
        mode: "lines",
        line: { color: colour, width: emphasised ? 3 : 2 },
        opacity: emphasised ? 0.95 : 0.5,
        name: `${name} (${groups[key].length})`,
        showlegend: true,
        connectgaps: false,
        hovertemplate,
      } as Record<string, unknown>;
    };

    const out: Record<string, unknown>[] = [
      build("none", tokens.inactive, "Not significant", false),
      build("down", tokens.diverging.low, `Less uptake in ${comparison.state.label}`, true),
      build("up", tokens.diverging.high, `More uptake in ${comparison.state.label}`, true),
    ];

    if (showFitted && fitted) {
      out.push({
        x: result.peptides.map((p) => (p.start + p.end) / 2),
        y: fitted,
        type: scatterType(), mode: "markers",
        marker: {
          color: tokens.categorical[3], size: 7, symbol: "diamond",
          line: { color: tokens.surface, width: 1 },
        },
        name: "Model difference",
        hovertemplate: "model Δ = %{y:.3f}<extra></extra>",
      });
    }
    return out;
  }, [result, deltas, significant, critical, tokens, comparison.state.label, showFitted, fitted]);

  const shapes = useMemo(() => {
    if (limit === null) return [];
    const xs = result.peptides.map((p) => p.start);
    const xe = result.peptides.map((p) => p.end);
    return [{
      type: "rect", xref: "x", yref: "y",
      x0: Math.min(...xs) - 1, x1: Math.max(...xe) + 1,
      y0: -limit.median, y1: limit.median,
      fillcolor: mode === "light" ? "rgba(132,130,123,0.13)" : "rgba(200,197,187,0.10)",
      line: { width: 0 }, layer: "below",
    }];
  }, [limit, result.peptides, mode]);

  const rows = useMemo(
    () => result.peptides.map((peptide, i) => ({
      start: peptide.start,
      end: peptide.end,
      sequence: peptide.sequence,
      length: peptide.length,
      delta: deltas[i],
      limit: typeof critical === "number" ? critical : (critical as (number | null)[])[i],
      p: comparison.summed.p_value
        ? timeIndex === "sum"
          ? (comparison.summed.p_value as (number | null)[])[i]
          : ((comparison.per_timepoint.p_value as (number | null)[][])?.[i]?.[timeIndex] ?? null)
        : null,
      significant: significant[i],
    })),
    [result.peptides, deltas, critical, significant, comparison, timeIndex],
  );

  const nSignificant = significant.filter(Boolean).length;

  return (
    <Panel
      title={`Woods plot — ${comparison.label}`}
      description={
        <>
          {comparison.summed.method}. The grey band is the significance limit; peptides
          inside it are not distinguishable from no change.
        </>
      }
      actions={
        <span className="badge">
          {nSignificant} of {result.peptides.length} significant
        </span>
      }
    >
      <div className="row" style={{ marginBottom: 10 }}>
        <Select
          label="Statistic"
          value={String(timeIndex)}
          onChange={(value) => setTimeIndex(value === "sum" ? "sum" : Number(value))}
          options={[
            { value: "sum", label: "Summed over all exposures" },
            ...result.times.map((t, i) => ({
              value: String(i),
              label: `${t.toPrecision(3)} ${result.time_unit}`,
            })),
          ]}
        />
        <div className="field">
          <label>Axis</label>
          <Toggle checked={invertY} onChange={setInvertY} label="invert (protection up)" />
        </div>
        {comparison.fitted ? (
          <div className="field">
            <label>Model</label>
            <Toggle checked={showFitted} onChange={setShowFitted} label="show fitted difference" />
          </div>
        ) : null}
      </div>

      <Plot
        data={traces}
        layout={{
          ...baseLayout(tokens, {
            xTitle: "Residue",
            yTitle: result.y_label,
            zeroLineY: true,
            yReversed: invertY,
          }),
          shapes,
        }}
        config={plotConfig(`woods_${comparison.state.label}`)}
        height={400}
        loading={loading}
      />

      <p className="tiny dim" style={{ marginTop: 8 }}>
        {limit ? (
          limit.varies
            ? `Significance limit ±${limit.median.toFixed(3)} ${result.scale} at the median; it ranges ±${limit.min.toFixed(3)} to ±${limit.max.toFixed(3)} across peptides with differing replicate counts, and each peptide is tested against its own. `
            : `Significance limit ±${limit.median.toFixed(3)} ${result.scale}. `
        ) : null}
        {comparison.summed.pooled_sd != null
          ? `Pooled replicate SD ${comparison.summed.pooled_sd.toFixed(4)} ${result.scale} on ${comparison.summed.dof} degrees of freedom.`
          : ""}
        {comparison.summed.replicate_design ? ` ${comparison.summed.replicate_design}.` : ""}
      </p>

      {Object.entries(result.unique_peptides).some(([, list]) => list.length > 0) ? (
        <Notice kind="warning">
          Some peptides are reported by only one state and are excluded from the
          comparison:{" "}
          {Object.entries(result.unique_peptides)
            .filter(([, list]) => list.length)
            .map(([label, list]) => `${label} (${list.length})`)
            .join(", ")}
          . They are listed in the table below.
        </Notice>
      ) : null}

      {display.showTables ? (
        <div style={{ marginTop: 12 }}>
          <DataTable
            columns={[
              { key: "start", label: "Start" },
              { key: "end", label: "End" },
              { key: "sequence", label: "Sequence" },
              { key: "delta", label: `Δ (${result.scale})`, digits: 3 },
              { key: "limit", label: "Limit", digits: 3 },
              { key: "p", label: "p" },
              { key: "significant", label: "Significant" },
            ]}
            rows={rows}
          />
        </div>
      ) : null}
    </Panel>
  );
}
