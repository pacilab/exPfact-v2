/**
 * DIVE - peptide x exposure difference map.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * The whole comparison at once: every peptide against every exposure. A
 * diverging scale anchored at zero carries the sign, and significance is
 * marked with a symbol rather than a second colour, so the map stays
 * readable without colour vision.
 */

import { useMemo } from "react";
import { Plot } from "../Plot";
import { Panel } from "../Panel";
import { divergingScale, baseLayout, plotConfig, TOKENS } from "../../lib/theme";
import { scatterType } from "../../lib/gl";
import { useApp } from "../../state/store";
import type { DifferentialUptakeResponse } from "../../api/types";

export function DifferentialHeatmap({
  result, comparisonIndex, loading,
}: {
  result: DifferentialUptakeResponse;
  comparisonIndex: number;
  loading: boolean;
}) {
  const { mode } = useApp();
  const tokens = TOKENS[mode];
  const comparison = result.comparisons[comparisonIndex];

  const { traces, layout } = useMemo(() => {
    const delta = comparison.per_timepoint.delta as (number | null)[][];
    const significant = comparison.per_timepoint.significant as boolean[][];
    const labels = result.peptides.map((p) => `${p.start}–${p.end}`);

    const flat = delta.flat().filter((v): v is number => v !== null);
    const extent = flat.length ? Math.max(...flat.map(Math.abs)) : 1;

    const heat = {
      z: delta,
      x: result.times.map((t) => t.toPrecision(3)),
      y: labels,
      type: "heatmap",
      colorscale: divergingScale(tokens),
      zmid: 0,
      zmin: -extent,
      zmax: extent,
      colorbar: {
        title: { text: result.y_label, side: "right", font: { size: 11 } },
        thickness: 12,
        outlinewidth: 0,
        tickfont: { size: 10, color: tokens.textSecondary },
      },
      hovertemplate:
        "%{y} at %{x} " + result.time_unit + "<br>Δ = %{z:.3f}<extra></extra>",
      xgap: 1,
      ygap: 1,
    };

    // Significance as a marker layer, so the verdict does not rest on hue.
    const marks: { x: string[]; y: string[] } = { x: [], y: [] };
    significant.forEach((row, i) => {
      row.forEach((flag, j) => {
        if (flag) {
          marks.x.push(result.times[j].toPrecision(3));
          marks.y.push(labels[i]);
        }
      });
    });

    const overlay = {
      x: marks.x, y: marks.y,
      type: scatterType(), mode: "markers",
      marker: {
        symbol: "circle", size: 4,
        color: mode === "light" ? "rgba(20,20,19,0.85)" : "rgba(255,255,255,0.9)",
      },
      name: "significant",
      hoverinfo: "skip",
      showlegend: true,
    };

    return {
      traces: [heat, overlay],
      layout: {
        ...baseLayout(tokens, {
          xTitle: `Exposure (${result.time_unit})`,
          yTitle: "Peptide",
          margin: { l: 92, r: 70 },
        }),
        yaxis: {
          ...(baseLayout(tokens).yaxis as Record<string, unknown>),
          title: { text: "Peptide" },
          type: "category",
          tickfont: { size: 9, color: tokens.textSecondary },
          showgrid: false,
        },
        xaxis: {
          ...(baseLayout(tokens).xaxis as Record<string, unknown>),
          title: { text: `Exposure (${result.time_unit})` },
          type: "category",
          showgrid: false,
        },
      },
    };
  }, [comparison, result, tokens, mode]);

  return (
    <Panel
      title={`Difference map — ${comparison.label}`}
      description="Every peptide at every exposure. Dots mark differences the significance test accepts; colour carries direction and magnitude."
      flush
    >
      <Plot
        data={traces}
        layout={layout}
        config={plotConfig(`difference_map_${comparison.state.label}`)}
        height={Math.min(760, 200 + result.peptides.length * 11)}
        loading={loading}
      />
    </Panel>
  );
}
