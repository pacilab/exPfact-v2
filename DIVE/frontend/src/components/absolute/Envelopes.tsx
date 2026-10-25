/**
 * DIVE - predicted isotopic envelopes.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * The isotope distribution a peptide should show at each exposure, given
 * the fitted protection factors of the residues inside it. Comparing the
 * shape - not just the centroid - against the measured spectrum is what
 * distinguishes correlated (EX1) from uncorrelated (EX2) exchange, which
 * a centroid alone cannot reveal.
 */

import { useMemo, useState } from "react";
import { Plot } from "../Plot";
import { Panel, Notice } from "../Panel";
import { DataTable } from "../DataTable";
import { NumberField, Select } from "../Controls";
import { useAsync } from "../../lib/useAsync";
import { api } from "../../api/client";
import { baseLayout, plotConfig, TOKENS } from "../../lib/theme";
import type { Tokens } from "../../lib/theme";
import { useApp } from "../../state/store";
import type { Dataset } from "../../state/store";
import type { EnvelopeResponse, PeptideRow } from "../../api/types";

export function EnvelopePanel({
  dataset, peptides, peptideRow, onSelectPeptide,
}: {
  dataset: Dataset;
  peptides: PeptideRow[];
  peptideRow: number;
  onSelectPeptide: (row: number) => void;
}) {
  const { mode, display } = useApp();
  const tokens = TOKENS[mode];
  const [charge, setCharge] = useState<number | null>(2);
  const [view, setView] = useState<"stacked" | "overlay">("stacked");

  const state = useAsync<EnvelopeResponse>(
    () => api.envelope({
      path: dataset.id,
      peptide_row: peptideRow,
      charge: charge ?? 1,
      time_unit: display.timeUnit,
    }),
    [dataset.id, peptideRow, charge, display.timeUnit],
  );
  const envelope = state.data;

  const traces = useMemo(() => {
    if (!envelope) return [];
    const frames = envelope.frames;
    if (view === "overlay") {
      return frames.map((frame, i) => ({
        x: envelope.mz, y: frame.relative,
        type: "scatter", mode: "lines",
        line: { width: 1.6, color: rampColour(tokens, i, frames.length) },
        name: `${frame.time.toPrecision(3)} ${envelope.time_unit}`,
        hovertemplate: "m/z %{x:.3f}<br>%{y:.1f}%<extra>%{fullData.name}</extra>",
      }));
    }
    // Stacked: each exposure on its own baseline, so the walk of the
    // envelope with time is visible as a shape, not a pile of overlaps.
    return frames.map((frame, i) => ({
      x: envelope.mz,
      y: (frame.relative as (number | null)[]).map((v) => (v ?? 0) * 0.85 + i * 100),
      type: "scatter", mode: "lines",
      line: { width: 1.6, color: rampColour(tokens, i, frames.length) },
      fill: "tozeroy",
      fillcolor: "rgba(0,0,0,0)",
      name: `${frame.time.toPrecision(3)} ${envelope.time_unit}`,
      customdata: (frame.relative as (number | null)[]).map((v) => v ?? 0),
      hovertemplate: "m/z %{x:.3f}<br>%{customdata:.1f}%<extra>%{fullData.name}</extra>",
    }));
  }, [envelope, view, tokens]);

  const layout = useMemo(() => {
    const base = baseLayout(tokens, {
      xTitle: "m/z",
      yTitle: view === "overlay" ? "Relative intensity (%)" : "Exposure",
    });
    if (view === "stacked" && envelope) {
      return {
        ...base,
        yaxis: {
          ...(base.yaxis as Record<string, unknown>),
          tickmode: "array",
          tickvals: envelope.frames.map((_, i) => i * 100),
          ticktext: envelope.frames.map((f) => `${f.time.toPrecision(3)}`),
          showgrid: false,
        },
      };
    }
    return base;
  }, [tokens, view, envelope]);

  return (
    <Panel
      title="Predicted isotopic envelope"
      description={
        <>
          Computed from the fitted ln(P) of the residues in this peptide, convolved with
          its natural-abundance distribution. A distribution that broadens and shifts is
          uncorrelated (EX2) exchange; one that splits into two populations is correlated
          (EX1) — a distinction the centroid alone cannot make.
        </>
      }
    >
      <div className="row" style={{ marginBottom: 10 }}>
        <Select
          label="Peptide"
          value={String(peptideRow)}
          onChange={(value) => onSelectPeptide(Number(value))}
          options={peptides.map((p) => ({
            value: String(p.row),
            label: `${p.start}–${p.end}  ${p.sequence ?? ""}`,
          }))}
        />
        <NumberField label="Charge" value={charge} onChange={setCharge} min={1} max={10} width={92} />
        <Select
          label="Display"
          value={view}
          onChange={setView}
          options={[
            { value: "stacked", label: "Stacked by exposure" },
            { value: "overlay", label: "Overlaid" },
          ]}
        />
      </div>

      {state.error ? <Notice kind="error">{state.error}</Notice> : null}

      <Plot
        data={traces}
        layout={layout}
        config={plotConfig(`${dataset.label}_envelope`)}
        height={400}
        loading={state.loading}
      />

      {envelope ? (
        <>
          <p className="tiny dim" style={{ marginTop: 8 }}>
            Peptide {envelope.peptide.start}–{envelope.peptide.end}{" "}
            <span className="mono">{envelope.peptide.sequence}</span> ·{" "}
            {envelope.peptide.n_exchangeable} exchangeable amides at charge {envelope.charge} ·
            the first {envelope.peptide.n_term_exclude} amide(s) are excluded, as in the fit.
          </p>
          {display.showTables ? (
            <div style={{ marginTop: 12 }}>
              <DataTable
                columns={[
                  { key: "time", label: `Exposure (${envelope.time_unit})` },
                  { key: "centroid", label: "Centroid m/z", digits: 4 },
                  { key: "deuterons", label: "Mean deuterons", digits: 3 },
                ]}
                rows={envelope.frames.map((frame) => ({
                  time: frame.time,
                  centroid: frame.centroid_mz,
                  deuterons: frame.mean_deuterons,
                }))}
              />
            </div>
          ) : null}
        </>
      ) : null}
    </Panel>
  );
}

/** Position within the sequential ramp, so later exposures read as darker. */
function rampColour(tokens: Tokens, index: number, total: number): string {
  const ramp = tokens.sequential;
  const position = total <= 1 ? ramp.length - 1 : Math.round((index / (total - 1)) * (ramp.length - 1));
  return ramp[Math.min(Math.max(position, 0), ramp.length - 1)];
}
