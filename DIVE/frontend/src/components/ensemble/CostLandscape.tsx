/**
 * DIVE - cost landscape of the replicate ensemble.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * The final cost of every replicate, sorted. The runs the peptide bootstrap
 * cannot separate from the best are marked, next to ExPfact's fixed
 * top-quarter cut, so the reader can see whether that cut sits on a flat
 * stretch of the curve or slices through a slope. Separate peaks in the
 * cost distribution flag distinct solution families worth examining.
 */

import { useMemo } from "react";
import { Plot } from "../Plot";
import { Panel, Notice } from "../Panel";
import { useApp } from "../../state/store";
import { baseLayout, plotConfig, TOKENS } from "../../lib/theme";
import { fmt, pct } from "../../lib/format";
import type { Dataset } from "../../state/store";
import type { EnsembleOverview } from "../../api/types";

const KEEP_OPTIONS = [0.01, 0.05, 0.1, 0.2, 0.3];

export function CostLandscapePanel({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const mode = useApp((s) => s.mode);
  const keepP = useApp((s) => s.keepP);
  const setKeepP = useApp((s) => s.setKeepP);
  const tokens = TOKENS[mode];
  const c = data.cost;

  const rank = useMemo(() => {
    const idx = c.cost.map((_, i) => i + 1);
    const kept = c.kept_mask;
    return [
      {
        x: idx.filter((_, i) => !kept[i]), y: c.excess_pct.filter((_, i) => !kept[i]),
        type: "scatter", mode: "markers", name: "distinguishable from the best",
        marker: { color: tokens.inactive, size: 4 },
        customdata: c.stems.filter((_, i) => !kept[i]),
        hovertemplate: "rank %{x} · %{customdata}<br>%{y:.2f}% above best<extra></extra>",
      },
      {
        x: idx.filter((_, i) => kept[i]), y: c.excess_pct.filter((_, i) => kept[i]),
        type: "scatter", mode: "markers", name: "indistinguishable (kept)",
        marker: { color: tokens.accent, size: 5 },
        customdata: c.stems.filter((_, i) => kept[i]).map((s, k) => [s, c.p_beat_best.filter((_, i) => kept[i])[k]]),
        hovertemplate: "rank %{x} · %{customdata[0]}<br>%{y:.2f}% above best<br>beats the best in %{customdata[1]:.0%} of resamples<extra></extra>",
      },
    ];
  }, [c, tokens]);

  const rankLayout = useMemo(() => ({
    ...baseLayout(tokens, { xTitle: "Rank (best first)", yTitle: "Cost above best (%)" }),
    shapes: [{
      type: "line", xref: "x", yref: "paper", x0: c.top_quarter_rank, x1: c.top_quarter_rank, y0: 0, y1: 1,
      line: { color: tokens.accentWarm, width: 1.5, dash: "dash" },
    }],
    annotations: [{
      x: c.top_quarter_rank, y: 0.96, xref: "x", yref: "paper", xanchor: "left", yanchor: "top",
      xshift: 6, showarrow: false,
      text: `ExPfact top 25%<br>(≤${c.top_quarter_excess_pct.toFixed(1)}% above best)`, align: "left",
      font: { size: 11, color: tokens.accentWarm },
    }],
  }), [tokens, c]);

  const hist = useMemo(() => [{
    x: c.cost, type: "histogram", nbinsx: 60,
    marker: { color: tokens.accent, line: { color: tokens.surfaceRaised, width: 0.5 } },
    hovertemplate: "cost %{x}<br>%{y} runs<extra></extra>",
  }], [c, tokens]);

  const histLayout = useMemo(() => ({
    ...baseLayout(tokens, { xTitle: `Final cost (${c.residual_unit === "Da" ? "Da²" : "fraction²"})`, yTitle: "Runs", showLegend: false }),
    bargap: 0.04,
    shapes: c.peaks.length > 1 ? c.peaks.map((p) => ({
      type: "line", xref: "x", yref: "paper", x0: p.centre, x1: p.centre, y0: 0, y1: 1,
      line: { color: tokens.accentWarm, width: 1, dash: "dot" },
    })) : [],
  }), [c, tokens]);

  const flatCut = c.top_quarter_excess_pct <= c.kept_max_excess_pct;

  return (
    <Panel
      title="Cost landscape"
      description={
        <>
          Every replicate's final cost, re-scored from its own stored prediction
          {c.cost_check !== null ? ` (reproduces the optimiser's record to ${c.cost_check.toExponential(1)})` : ""}.
          The paired peptide bootstrap ({c.n_boot} resamples) keeps every run that beats the best in at
          least the chosen share of resamples.
        </>
      }
      actions={
        <div className="field">
          <label>Keep runs beating the best in ≥</label>
          <div className="segmented" role="group">
            {KEEP_OPTIONS.map((v) => (
              <button key={v} type="button" aria-pressed={keepP === v} onClick={() => setKeepP(v)}>
                {pct(v)}
              </button>
            ))}
          </div>
        </div>
      }
    >
      <div className="verdict">
        <span>
          <strong>{c.n_kept} of {c.n_runs}</strong> runs cannot be told apart from the best
          (up to {fmt(c.kept_max_excess_pct, 1)}% above it). A typical residual at the best fit
          is <strong>{fmt(c.typical_residual_best, 3)} {c.residual_unit === "Da" ? "Da" : "(fraction)"}</strong> per
          point. {flatCut
            ? "ExPfact's top-25% cut lies inside this set, so it discards runs the data do not reject."
            : "ExPfact's top-25% cut reaches beyond this set, into runs the data do reject."}
          {c.peaks.length > 1
            ? ` The cost distribution has ${c.peaks.length} separate peaks — distinct solution families worth examining.`
            : ""}
        </span>
      </div>
      {c.skipped.length ? (
        <Notice kind="warning">{c.skipped.length} replicate(s) had no matching prediction file and were skipped.</Notice>
      ) : null}
      <div className="grid grid--2">
        <Plot data={rank} layout={rankLayout} config={plotConfig(`${dataset.label}_cost_rank`)} height={300} />
        <Plot data={hist} layout={histLayout} config={plotConfig(`${dataset.label}_cost_hist`)} height={300} />
      </div>
    </Panel>
  );
}
