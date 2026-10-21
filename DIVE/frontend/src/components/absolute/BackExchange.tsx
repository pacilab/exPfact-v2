/**
 * DIVE - fitted back-exchange.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * For runs that corrected for back-exchange, the fitted effective
 * post-labelling time per peptide and the deuterium loss it implies.
 * Peptides at the bounds of the permitted tau range are flagged, since a
 * parameter resting on its bound has not really been determined.
 */

import { useMemo } from "react";
import { Plot } from "../Plot";
import { Panel, Notice } from "../Panel";
import { DataTable } from "../DataTable";
import { useAsync } from "../../lib/useAsync";
import { api } from "../../api/client";
import { baseLayout, plotConfig, TOKENS } from "../../lib/theme";
import { useApp } from "../../state/store";
import type { Dataset } from "../../state/store";
import type { BackExchangeResponse } from "../../api/types";

export function BackExchangePanel({ dataset }: { dataset: Dataset }) {
  const { mode } = useApp();
  const tokens = TOKENS[mode];
  const state = useAsync<BackExchangeResponse>(
    () => api.backExchange(dataset.id), [dataset.id],
  );
  const data = state.data;

  const [tauLower, tauUpper] = data?.tau_bounds ?? [null, null];

  const atBound = useMemo(() => {
    if (!data?.tau_hr) return [];
    const tolerance = 1e-6;
    return data.tau_hr
      .map((tau, i) => ({ tau, i }))
      .filter(({ tau }) =>
        tau !== null &&
        ((tauLower !== null && Math.abs(tau - tauLower) < tolerance) ||
          (tauUpper !== null && Math.abs(tau - tauUpper) < tolerance)));
  }, [data, tauLower, tauUpper]);

  const traces = useMemo(() => {
    if (!data?.tau_hr) return [];
    const x = data.peptides.map((p) => `${p.start}–${p.end}`);
    const boundSet = new Set(atBound.map((entry) => entry.i));
    return [{
      x,
      y: data.bx_percent ?? data.tau_hr,
      type: "bar",
      marker: {
        color: x.map((_, i) => (boundSet.has(i) ? tokens.status.warning : tokens.categorical[0])),
        line: { width: 0 },
      },
      customdata: data.peptides.map((p, i) => [
        p.sequence ?? "", data.tau_hr?.[i], data.d_max_da?.[i], data.n_amides?.[i],
      ]),
      hovertemplate:
        "%{x} %{customdata[0]}<br>back-exchange %{y:.1f}%" +
        "<br>τ = %{customdata[1]:.3f} hr<br>D_max = %{customdata[2]:.2f} Da" +
        "<br>%{customdata[3]} amides<extra></extra>",
      name: "Back-exchange",
    }];
  }, [data, tokens, atBound]);

  if (state.error) {
    return (
      <Panel title="Back-exchange">
        <Notice kind="info">{state.error}</Notice>
      </Panel>
    );
  }

  return (
    <Panel
      title="Fitted back-exchange"
      description={
        <>
          Deuterium lost between quench and detection, per peptide, from the fitted
          effective post-labelling time τ. Mode: <span className="mono">{data?.mode ?? "—"}</span>
          {data?.quench_pH != null ? `, quench pH ${data.quench_pH}` : ""}
          {data?.quench_temp != null ? `, ${data.quench_temp} K` : ""}.
        </>
      }
    >
      {atBound.length ? (
        <Notice kind="warning">
          {atBound.length} peptide(s) have τ resting on the permitted bound
          ({tauLower} – {tauUpper} hr). A parameter at its bound has not been determined by
          the data; treat those peptides' back-exchange as unconstrained.
        </Notice>
      ) : null}

      <Plot
        data={traces}
        layout={{
          ...baseLayout(tokens, {
            xTitle: "Peptide (residue range)",
            yTitle: data?.bx_percent ? "Back-exchange (%)" : "τ (hr)",
            showLegend: false,
            margin: { b: 92 },
          }),
          bargap: 0.25,
        }}
        config={plotConfig(`${dataset.label}_back_exchange`)}
        height={300}
        loading={state.loading}
      />

      {data ? (
        <div style={{ marginTop: 12 }}>
          <DataTable
            columns={[
              { key: "peptide", label: "Peptide" },
              { key: "range", label: "Range" },
              { key: "sequence", label: "Sequence" },
              { key: "tau", label: "τ (hr)", digits: 4 },
              { key: "amides", label: "Amides" },
              { key: "dmax", label: "D_max (Da)", digits: 3 },
              { key: "bx", label: "Back-exchange (%)", digits: 1 },
            ]}
            rows={data.peptides.map((p, i) => ({
              peptide: p.index,
              range: `${p.start}–${p.end}`,
              sequence: p.sequence ?? "",
              tau: data.tau_hr?.[i] ?? null,
              amides: data.n_amides?.[i] ?? null,
              dmax: data.d_max_da?.[i] ?? null,
              bx: data.bx_percent?.[i] ?? null,
            }))}
          />
        </div>
      ) : null}
    </Panel>
  );
}
