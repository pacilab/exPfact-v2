/**
 * DIVE - measured and predicted uptake.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Measured points, the fit's own prediction at those points, and the
 * continuous curve recomputed from the fitted protection factors. The
 * third is the one a peptide-level tool cannot give you: it shows where
 * the peptide is heading between and beyond the measured exposures.
 * Measured and predicted are drawn differently and always labelled, so a
 * recomputed curve is never mistaken for data.
 */

import { useMemo, useState } from "react";
import { Plot } from "../Plot";
import { Panel, Notice } from "../Panel";
import { DataTable } from "../DataTable";
import { NumberField, Toggle } from "../Controls";
import { useAsync } from "../../lib/useAsync";
import { api } from "../../api/client";
import { baseLayout, plotConfig, lineStyle, markerStyle, TOKENS } from "../../lib/theme";
import { useApp } from "../../state/store";
import type { Dataset } from "../../state/store";
import type { PeptideRow, UptakeResponse } from "../../api/types";

const PAGE = 12;

export function UptakeCurvesPanel({
  dataset, peptides, onSelectPeptide,
}: {
  dataset: Dataset;
  peptides: PeptideRow[];
  onSelectPeptide?: (row: number) => void;
}) {
  const { display, mode } = useApp();
  const tokens = TOKENS[mode];
  const [page, setPage] = useState(0);
  const [showCurves, setShowCurves] = useState(true);
  const [selected, setSelected] = useState<number[] | null>(null);
  const [tMin, setTMin] = useState<number | null>(null);
  const [tMax, setTMax] = useState<number | null>(null);

  const nPeptides = peptides.length || (dataset.details?.n_peptides ?? 0);
  const rows = useMemo(() => {
    if (selected && selected.length) return selected;
    const start = page * PAGE;
    return Array.from({ length: Math.min(PAGE, nPeptides - start) }, (_, i) => start + i);
  }, [selected, page, nPeptides]);

  const state = useAsync<UptakeResponse>(
    () => api.uptake({
      path: dataset.id,
      peptide_rows: rows,
      scale: display.uptakeScale === "native" ? null : display.uptakeScale,
      time_unit: display.timeUnit,
      dense: showCurves,
      t_min: tMin,
      t_max: tMax,
    }),
    [dataset.id, rows.join(","), display.uptakeScale, display.timeUnit, showCurves, tMin, tMax],
  );

  const uptake = state.data;
  const pages = Math.max(1, Math.ceil(nPeptides / PAGE));

  const figures = useMemo(() => {
    if (!uptake) return [];
    return uptake.peptides.map((peptide, i) => {
      const traces: Record<string, unknown>[] = [];
      if (showCurves && uptake.curves && uptake.curve_times) {
        traces.push({
          x: uptake.curve_times, y: uptake.curves[i],
          type: "scatter", mode: "lines",
          line: lineStyle(tokens.categorical[0], 2),
          name: "Model (continuous)",
          hovertemplate: "%{x:.3g} — %{y:.3f}<extra>model</extra>",
        });
      }
      if (uptake.fitted && uptake.fitted_times) {
        traces.push({
          x: uptake.fitted_times, y: uptake.fitted[i],
          type: "scatter", mode: "markers",
          marker: { ...markerStyle(tokens, tokens.categorical[1], 9), symbol: "triangle-up" },
          name: "Predicted",
          hovertemplate: "%{x:.3g} — %{y:.3f}<extra>predicted</extra>",
        });
      }
      if (uptake.measured && uptake.measured_times) {
        traces.push({
          x: uptake.measured_times, y: uptake.measured[i],
          type: "scatter", mode: "markers",
          marker: markerStyle(tokens, tokens.textPrimary, 8),
          name: "Measured",
          hovertemplate: "%{x:.3g} — %{y:.3f}<extra>measured</extra>",
        });
      }
      return { peptide, traces };
    });
  }, [uptake, tokens, showCurves]);

  const layout = useMemo(
    () => baseLayout(tokens, {
      xTitle: uptake?.x_label,
      yTitle: uptake?.y_label,
      logX: display.logTime,
      showLegend: false,
      margin: { l: 52, r: 10, t: 8, b: 40 },
    }),
    [tokens, uptake?.x_label, uptake?.y_label, display.logTime],
  );

  return (
    <Panel
      title="Deuterium uptake per peptide"
      description={
        <>
          Dark circles are measured; coral triangles are this run's prediction at the
          measured exposures; the teal line is the forward model re-evaluated on a dense
          time grid from the fitted protection factors.
        </>
      }
      actions={
        <div className="row" style={{ gap: 6 }}>
          <button
            className="btn btn--sm"
            disabled={Boolean(selected) || page === 0}
            onClick={() => setPage((p) => Math.max(0, p - 1))}
          >
            ←
          </button>
          <span className="tiny dim mono">
            {selected ? `${selected.length} selected` : `${page + 1} / ${pages}`}
          </span>
          <button
            className="btn btn--sm"
            disabled={Boolean(selected) || page >= pages - 1}
            onClick={() => setPage((p) => Math.min(pages - 1, p + 1))}
          >
            →
          </button>
          {selected ? (
            <button className="btn btn--sm btn--ghost" onClick={() => setSelected(null)}>
              Show all
            </button>
          ) : null}
        </div>
      }
    >
      <div className="row" style={{ marginBottom: 10 }}>
        <div className="field">
          <label>Model curve</label>
          <Toggle checked={showCurves} onChange={setShowCurves} label="continuous prediction" />
        </div>
        <NumberField
          label="Time from"
          value={tMin}
          onChange={setTMin}
          step={0.001}
          suffix={display.timeUnit}
          width={116}
        />
        <NumberField
          label="to"
          value={tMax}
          onChange={setTMax}
          step={1}
          suffix={display.timeUnit}
          width={116}
        />
        <span className="tiny dim" style={{ alignSelf: "flex-end", paddingBottom: 8 }}>
          Leave blank to bracket the measured range automatically.
        </span>
      </div>

      {state.error ? <Notice kind="error">{state.error}</Notice> : null}
      {uptake?.notes.map((note) => (
        <Notice kind="info" key={note}>{note}</Notice>
      ))}
      {uptake && uptake.scale !== uptake.native_scale ? (
        <Notice kind="warning">
          This run was fitted on the {uptake.native_scale === "Da" ? "absolute" : "fractional"} scale;
          values are shown converted to {uptake.scale === "Da" ? "daltons" : "fractions"}.
        </Notice>
      ) : null}

      <div className="grid grid--3">
        {figures.map(({ peptide, traces }) => (
          <div key={peptide.row}>
            <div className="spread" style={{ marginBottom: 2 }}>
              <span className="small" style={{ fontWeight: 600 }}>
                {peptide.start}–{peptide.end}
              </span>
              <span className="tiny dim mono">{peptide.sequence ?? ""}</span>
            </div>
            <Plot
              data={traces}
              layout={layout}
              config={plotConfig(`${dataset.label}_peptide_${peptide.start}_${peptide.end}`)}
              height={200}
              loading={state.loading}
            />
          </div>
        ))}
      </div>

      <div className="legend-key">
        <span><i style={{ background: tokens.textPrimary, borderRadius: "50%" }} />Measured</span>
        <span><i style={{ background: tokens.categorical[1] }} />Predicted at measured times</span>
        <span><i style={{ background: tokens.categorical[0] }} />Model, continuous</span>
      </div>

      <div style={{ marginTop: 14 }}>
        <div className="eyebrow" style={{ marginBottom: 6 }}>
          All peptides — click a row to plot it on its own
        </div>
        <DataTable
          columns={[
            { key: "index", label: "#" },
            { key: "start", label: "Start" },
            { key: "end", label: "End" },
            { key: "length", label: "Length" },
            { key: "sequence", label: "Sequence" },
            { key: "residual", label: "Fit residual" },
          ]}
          rows={peptides as unknown as Record<string, unknown>[]}
          selectedRow={selected?.length === 1 ? selected[0] : null}
          onRowClick={(index) => { setSelected([index]); onSelectPeptide?.(index); }}
          caption="Selecting a peptide here also drives the isotopic-envelope panel."
        />
      </div>
    </Panel>
  );
}
