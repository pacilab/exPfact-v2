/**
 * DIVE - many-state protection matrix.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Beyond two states, pairwise plots stop scaling. This lays every state
 * out as a row against the sequence, in the order the states were
 * selected - so a titration or a time course reads left to right as the
 * experiment was designed. Magnitude uses a single-hue ramp; the
 * difference view switches to a diverging scale anchored at zero.
 */

import { useMemo } from "react";
import { Plot } from "../Plot";
import { Panel, Notice } from "../Panel";
import { Segmented } from "../Controls";
import { useAsync } from "../../lib/useAsync";
import { api } from "../../api/client";
import {
  baseLayout, divergingScale, plotConfig, sequentialScale, TOKENS,
} from "../../lib/theme";
import { useApp } from "../../state/store";
import type { Dataset } from "../../state/store";
import type { MatrixResponse } from "../../api/types";
import { useState } from "react";

export function ProtectionMatrix({ datasets }: { datasets: Dataset[] }) {
  const { mode, display } = useApp();
  const tokens = TOKENS[mode];
  const [statistic, setStatistic] = useState<"mean" | "median" | "best">("mean");
  const [view, setView] = useState<"absolute" | "difference">("absolute");

  const runs = datasets.filter((d) => d.kind === "run");
  const state = useAsync<MatrixResponse>(
    runs.length >= 2
      ? () => api.matrix(runs.map((d) => d.spec), display.protectionUnit, statistic)
      : null,
    [runs.map((d) => d.id).join(","), display.protectionUnit, statistic],
  );
  const matrix = state.data;

  const traces = useMemo(() => {
    if (!matrix) return [];
    const reference = matrix.matrix[0];
    const z = view === "absolute"
      ? matrix.matrix
      : matrix.matrix.map((row) =>
          row.map((value, i) =>
            value === null || reference[i] === null ? null : value - (reference[i] as number)));

    const flat = z.flat().filter((v): v is number => v !== null);
    const extent = flat.length ? Math.max(...flat.map(Math.abs)) : 1;

    return [{
      z,
      x: matrix.residues,
      y: matrix.states,
      type: "heatmap",
      colorscale: view === "absolute" ? sequentialScale(tokens) : divergingScale(tokens),
      ...(view === "difference" ? { zmid: 0, zmin: -extent, zmax: extent } : {}),
      colorbar: {
        title: {
          text: view === "absolute" ? matrix.value_label : `Δ ${matrix.value_label}`,
          side: "right", font: { size: 11 },
        },
        thickness: 12, outlinewidth: 0,
        tickfont: { size: 10, color: tokens.textSecondary },
      },
      hovertemplate: "%{y}<br>residue %{x}<br>%{z:.2f}<extra></extra>",
    }];
  }, [matrix, view, tokens]);

  if (runs.length < 2) {
    return (
      <Panel title="Protection across states">
        <Notice kind="info">
          Select at least two ExPfact runs to compare protection across states.
        </Notice>
      </Panel>
    );
  }

  return (
    <Panel
      title="Protection across states"
      description={
        view === "absolute"
          ? "One row per state, ordered as selected. Darker means more protected."
          : `Every state minus ${matrix?.states[0] ?? "the reference"}, on a scale anchored at zero.`
      }
    >
      <div className="row" style={{ marginBottom: 10 }}>
        <Segmented
          label="View"
          value={view}
          onChange={setView}
          options={[
            { value: "absolute", label: "Absolute" },
            { value: "difference", label: "Difference from first" },
          ]}
        />
        <Segmented
          label="Statistic"
          value={statistic}
          onChange={setStatistic}
          options={[
            { value: "mean", label: "Mean" },
            { value: "median", label: "Median" },
            { value: "best", label: "Best" },
          ]}
        />
      </div>

      {state.error ? <Notice kind="error">{state.error}</Notice> : null}
      {state.conflict ? <Notice kind="error">{state.conflict.message}</Notice> : null}

      <Plot
        data={traces}
        layout={{
          ...baseLayout(tokens, { xTitle: "Residue", showLegend: false, margin: { l: 130, r: 76 } }),
          yaxis: {
            ...(baseLayout(tokens).yaxis as Record<string, unknown>),
            type: "category", showgrid: false,
            tickfont: { size: 11, color: tokens.textSecondary },
          },
        }}
        config={plotConfig("protection_matrix")}
        height={Math.max(200, 90 + runs.length * 44)}
        loading={state.loading}
      />

      {matrix && new Set(matrix.temperatures.filter((t) => t !== null)).size > 1
        && display.protectionUnit.startsWith("dG") ? (
        <Notice kind="warning">
          These runs were fitted at different temperatures. Free-energy values are each
          computed with their own temperature and are not directly comparable.
        </Notice>
      ) : null}
    </Panel>
  );
}
