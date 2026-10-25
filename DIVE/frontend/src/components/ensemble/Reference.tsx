/**
 * DIVE - comparison with an independent reference.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * NMR references are often censored from below: one sentinel value is
 * given to every residue that exchanges too fast to quantify. Scoring a
 * fit against that floor would penalise it for correctly placing a fast
 * residue near zero, so the floor is detected and those residues are
 * scored one-sidedly ("placed at or below the floor?"). Correlation is
 * listed first: mean absolute error alone rewards flat profiles.
 */

import { useEffect, useMemo, useState } from "react";
import { Plot } from "../Plot";
import { Panel, Notice, StatTile } from "../Panel";
import { DataTable } from "../DataTable";
import { api } from "../../api/client";
import { useAsync } from "../../lib/useAsync";
import { useApp } from "../../state/store";
import { useResidueLink } from "../../lib/residueLink";
import { baseLayout, plotConfig, TOKENS } from "../../lib/theme";
import { basisPhrase } from "../../lib/runBasis";
import { fmt, pct } from "../../lib/format";
import { bandPolygon } from "../../lib/segments";
import type { Dataset } from "../../state/store";
import type { EnsembleOverview, ReferenceResponse } from "../../api/types";

export function ReferenceSection({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const keepP = useApp((s) => s.keepP);
  const mode = useApp((s) => s.mode);
  const stored = useApp((s) => s.references[dataset.id] ?? "");
  const setReference = useApp((s) => s.setReference);
  const tokens = TOKENS[mode];
  const link = useResidueLink("ens-reference");
  const [draft, setDraft] = useState(stored);
  useEffect(() => setDraft(stored), [stored]);

  const state = useAsync<ReferenceResponse>(
    stored ? () => api.ensembleReference(dataset.id, keepP, stored, data.runs) : null,
    [dataset.id, keepP, stored, data.runs],
  );
  const r = state.data;

  const traces = useMemo(() => {
    if (!r) return [];
    const x = data.residues;
    const medoid = data.estimators.find((e) => e.key === "medoid")!;
    const free = data.classes.map((c) => c !== "uncovered" && c !== "non_exchangeable");
    const mask = (arr: (number | null)[]) => arr.map((v, i) => (free[i] ? v : null));
    const quant = x.filter((_, i) => r.quantitative_mask[i]);
    const cens = x.filter((_, i) => r.censored_mask[i]);
    return [
      {
        ...bandPolygon(x, mask(r.band_p95), mask(r.band_p5)),
        type: "scatter", mode: "lines", fill: "toself", fillcolor: tokens.band,
        line: { width: 0 }, name: `5th–95th percentile of ${basisPhrase(data.runs, data.n_basis)}`, hoverinfo: "skip",
      },
      {
        x, y: mask(medoid.profile), type: "scatter", mode: "lines", name: "Medoid",
        line: { color: tokens.accent, width: 2.2 }, hovertemplate: "medoid %{y:.2f}<extra></extra>",
      },
      {
        x: quant, y: quant.map((res) => r.reference[res - 1]), type: "scatter", mode: "markers",
        name: "Reference (quantitative)",
        marker: {
          size: 9, color: quant.map((res) => (r.inside_mode_mask[res - 1] ? tokens.accentWarm : tokens.surfaceRaised)),
          line: { color: tokens.accentWarm, width: 2 },
        },
        customdata: quant.map((res) => (r.inside_mode_mask[res - 1] ? "inside a reported group" : "outside every group")),
        hovertemplate: "reference %{y:.2f}<br>%{customdata}<extra></extra>",
      },
      ...(cens.length ? [{
        x: cens, y: cens.map(() => r.floor), type: "scatter", mode: "markers",
        name: `Reference floor (fast, ≤ ${fmt(r.floor)})`,
        marker: { symbol: "triangle-down", size: 9, color: tokens.textMuted },
        hovertemplate: "censored: exchanges too fast to quantify<extra></extra>",
      }] : []),
    ];
  }, [r, data, tokens]);

  const layout = useMemo(() => ({
    ...baseLayout(tokens, { xTitle: "Residue", yTitle: "ln P", hovermode: "x unified" }),
    shapes: link.shapes,
  }), [tokens, link.shapes]);

  const medoidRow = r?.estimators.find((e) => e.key === "medoid");
  const bestCorr = r ? [...r.estimators].filter((e) => e.pearson !== undefined).sort((a, b) => (b.pearson ?? 0) - (a.pearson ?? 0))[0] : null;

  return (
    <>
      <Panel
        title="Reference profile"
        description="An independent ln P profile — NMR, MD or a known answer — as 'residue value' lines (sparse files are fine; -1 is ignored)."
      >
        <form
          className="row"
          onSubmit={(event) => { event.preventDefault(); setReference(dataset.id, draft.trim()); }}
        >
          <input
            className="input" style={{ flex: 1, minWidth: 260 }} value={draft}
            placeholder="/path/to/reference.pfact" onChange={(event) => setDraft(event.target.value)}
            aria-label="Reference profile path"
          />
          <button className="btn btn--primary" type="submit" disabled={!draft.trim()}>Compare</button>
          {stored ? (
            <button className="btn btn--ghost" type="button" onClick={() => setReference(dataset.id, "")}>Clear</button>
          ) : null}
        </form>
      </Panel>

      {state.loading ? <div className="loading-line" /> : null}
      {state.error ? <Notice kind="error">{state.error}</Notice> : null}

      {r ? (
        <>
          <div className="tiles">
            <StatTile label="Reference residues" value={r.n_measured}
              note={r.floor !== null
                ? `${r.n_quantitative} quantitative · ${r.n_censored} at the floor ${fmt(r.floor)} (censored)`
                : "no censoring floor detected; all values are quantitative"} />
            <StatTile label="Medoid correlation" value={fmt(medoidRow?.pearson)}
              note={`Spearman ${fmt(medoidRow?.spearman)} · MAE ${fmt(medoidRow?.mae)} · bias ${fmt(medoidRow?.bias)}`} />
            <StatTile label="Inside a reported group" value={<>{r.inside_mode}<span className="tile__unit">/ {r.n_quantitative}</span></>}
              note="reference within a group's IQR ± 0.5 ln P" />
            <StatTile label="Band coverage" value={pct(r.band_coverage)}
              note={`reference inside the 5–95% range of ${basisPhrase(data.runs, data.n_basis)}`} />
          </div>

          {bestCorr && bestCorr.key !== "medoid" && !bestCorr.is_run ? (
            <div className="verdict verdict--warm">
              <span>
                <strong>{bestCorr.label}</strong> correlates best with the reference
                (r = {fmt(bestCorr.pearson)}) but fits the data {fmt(bestCorr.excess_pct, 1)}% worse than the best
                run. The data do not determine every residue, so fitting better does not make a profile more
                correct — and averaging pulls values toward the middle, which can look closer to a reference
                without being a solution. Report it as an ensemble summary, never as the fitted model.
              </span>
            </div>
          ) : null}

          <Panel title="Fit against the reference" description="Filled markers fall inside a reported group; hollow ones fall outside every group the runs occupy — a confident miss that no choice of representative can fix.">
            <Plot data={traces} layout={layout} config={plotConfig(`${dataset.label}_reference`)} height={380}
              onHoverX={link.onHoverX} onClickX={link.onClickX} />
          </Panel>

          <Panel title="Every profile against the reference" description="Correlation first: mean absolute error alone rewards flat profiles. The last column scores censored residues one-sidedly.">
            <DataTable
              columns={[
                { key: "label", label: "Profile" }, { key: "pearson", label: "Pearson r", digits: 3 },
                { key: "spearman", label: "Spearman ρ", digits: 3 }, { key: "rmse", label: "RMSE", digits: 2 },
                { key: "mae", label: "MAE", digits: 2 }, { key: "bias", label: "Bias", digits: 2 },
                { key: "sd", label: "Profile SD", digits: 2 }, { key: "excess", label: "Fit: above best %", digits: 2 },
                { key: "fast", label: "Fast residues found %", digits: 0 },
              ]}
              rows={r.estimators.map((e) => ({
                label: e.label, pearson: e.pearson, spearman: e.spearman, rmse: e.rmse, mae: e.mae,
                bias: e.bias, sd: e.profile_sd, excess: e.excess_pct,
                fast: e.censored_found === undefined ? null : e.censored_found * 100,
              }))}
              caption={r.reference_sd !== null ? `Reference SD across its quantitative residues: ${fmt(r.reference_sd)} ln P — compare with each profile's SD to spot flattening.` : undefined}
            />
          </Panel>
        </>
      ) : !stored ? (
        <p className="small muted">No reference set for this dataset.</p>
      ) : null}
    </>
  );
}
