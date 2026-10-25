/**
 * DIVE - is the structure real, and would a second campaign agree?
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Two tests. The first asks whether clustering whole profiles finds
 * anything beyond the per-residue distributions: a column-shuffled null
 * keeps every residue's marginal (bimodality included) and destroys every
 * relation between residues, so real families must beat it. The second
 * splits the runs into two disjoint halves - two independent campaigns -
 * and measures how differently each reporting rule answers.
 */

import { useEffect, useMemo, useState } from "react";
import { Plot } from "../Plot";
import { Panel, Notice, StatTile } from "../Panel";
import { Select } from "../Controls";
import { api, ApiError } from "../../api/client";
import { useAsync } from "../../lib/useAsync";
import { useApp } from "../../state/store";
import { baseLayout, plotConfig, TOKENS } from "../../lib/theme";
import { fmt, pct } from "../../lib/format";
import type { Dataset } from "../../state/store";
import type { EnsembleOverview, SplitHalfResponse, StructureResponse } from "../../api/types";

export function ReproducibilitySection({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  return (
    <>
      <GlobalStructurePanel dataset={dataset} />
      <SplitHalfPanel dataset={dataset} data={data} />
    </>
  );
}

function GlobalStructurePanel({ dataset }: { dataset: Dataset }) {
  const keepP = useApp((s) => s.keepP);
  const mode = useApp((s) => s.mode);
  const tokens = TOKENS[mode];
  const state = useAsync<StructureResponse>(
    () => api.ensembleStructure(dataset.id, keepP), [dataset.id, keepP],
  );
  const g = state.data;

  const traces = useMemo(() => {
    if (!g) return [];
    const k = g.rows.map((r) => r.k);
    return [
      {
        x: [...k, ...[...k].reverse()],
        y: [...g.rows.map((r) => r.null_max), ...[...g.rows.map((r) => r.null_mean)].reverse()],
        type: "scatter", mode: "lines", fill: "toself", fillcolor: `${tokens.accentWarm}22`,
        line: { width: 0 }, hoverinfo: "skip", showlegend: false,
      },
      {
        x: k, y: g.rows.map((r) => r.null_mean), type: "scatter", mode: "lines+markers",
        name: "column-shuffled null", line: { color: tokens.accentWarm, width: 2, dash: "dash" },
        marker: { size: 7 },
      },
      {
        x: k, y: g.rows.map((r) => r.observed), type: "scatter", mode: "lines+markers",
        name: "real runs", line: { color: tokens.accent, width: 2.4 }, marker: { size: 8 },
        customdata: g.rows.map((r) => r.largest_cluster_share),
        hovertemplate: "k = %{x}<br>silhouette %{y:.3f}<br>largest cluster %{customdata:.0%}<extra></extra>",
      },
    ];
  }, [g, tokens]);

  return (
    <Panel
      title="Are there families of solutions?"
      description="Ward clustering of whole profiles, scored by silhouette, against the same clustering of a null that shuffles each residue independently. Only structure that beats the null is more than the per-residue distributions."
    >
      {state.loading && !g ? <div className="loading-line" /> : null}
      {state.error ? <Notice kind="error">{state.error}</Notice> : null}
      {g ? (
        <>
          <div className={`verdict${g.structure_beyond_marginals ? " verdict--warm" : ""}`}>
            <span>
              {g.structure_beyond_marginals ? (
                <><strong>Whole-profile clusters beat the null.</strong> There is structure among
                residues beyond their individual distributions; inspect the locked sets.</>
              ) : (
                <><strong>No global families.</strong> The best silhouette is {fmt(g.max_observed, 2)} and the
                shuffled null scores as high or higher, so any partition of whole profiles is arbitrary —
                it follows single ambiguous residues. {g.components_for_80pct} principal components are
                needed for 80% of the variance. Read ambiguity per residue and per locked set instead.</>
              )}
            </span>
          </div>
          <Plot
            data={traces}
            layout={baseLayout(tokens, { xTitle: "Number of Ward clusters k", yTitle: "Silhouette" })}
            config={plotConfig(`${dataset.label}_structure_null`)}
            height={300}
          />
          <p className="tiny dim">{g.n_runs} runs over {g.n_features} residues that are free and not pinned.</p>
        </>
      ) : null}
    </Panel>
  );
}

function SplitHalfPanel({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const keepP = useApp((s) => s.keepP);
  const mode = useApp((s) => s.mode);
  const tokens = TOKENS[mode];
  const [nSplits, setNSplits] = useState("20");
  const [result, setResult] = useState<SplitHalfResponse | null>(null);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  useEffect(() => { setResult(null); }, [dataset.id, keepP, data.runs]);

  const run = async () => {
    setBusy(true);
    setError(null);
    try {
      setResult(await api.ensembleSplitHalf(dataset.id, keepP, Number(nSplits), data.runs));
    } catch (exc) {
      setError(exc instanceof ApiError ? exc.message : String(exc));
    } finally {
      setBusy(false);
    }
  };

  const traces = useMemo(() => {
    if (!result) return [];
    const rules: [keyof SplitHalfResponse["profile_rms"], string, string][] = [
      ["best", "Best run", tokens.textMuted],
      ["medoid", "Medoid", tokens.accent],
      ["mean", "Mean of kept runs", tokens.accentWarm],
    ];
    return [
      ...rules.map(([key, label, colour]) => ({
        type: "box", name: label, y: result.profile_rms[key]?.values ?? [],
        marker: { color: colour }, line: { color: colour }, boxpoints: "all", jitter: 0.4, pointpos: 0,
        hovertemplate: `${label}<br>%{y:.2f} ln P<extra></extra>`,
      })),
    ];
  }, [result, tokens]);

  const layout = useMemo(() => ({
    ...baseLayout(tokens, { yTitle: "Difference between halves (RMS ln P)", showLegend: false }),
    shapes: result ? [{
      type: "line", xref: "paper", yref: "y", x0: 0, x1: 1,
      y0: result.scale_two_random_runs, y1: result.scale_two_random_runs,
      line: { color: tokens.textMuted, width: 1, dash: "dot" },
    }] : [],
    annotations: result ? [{
      xref: "paper", x: 1, y: result.scale_two_random_runs, xanchor: "right", yanchor: "bottom",
      text: "two random good runs", showarrow: false, font: { size: 11, color: tokens.textMuted },
    }] : [],
  }), [tokens, result]);

  const med = result?.profile_rms.medoid;
  const best = result?.profile_rms.best;

  return (
    <Panel
      title="Split-half reproducibility"
      description={`Split the ${data.n_runs} runs into two disjoint halves, redo the whole reporting pipeline on each, and compare the answers. The halves share no run, like two independent ExPfact campaigns.`}
      actions={
        <>
          <Select
            value={nSplits}
            onChange={setNSplits}
            options={[{ value: "10", label: "10 splits" }, { value: "20", label: "20 splits" }, { value: "40", label: "40 splits" }]}
          />
          <button className="btn btn--sm btn--primary" onClick={() => void run()} disabled={busy}>
            {busy ? <span className="spinner" /> : null} {result ? "Run again" : "Run test"}
          </button>
        </>
      }
    >
      {error ? <Notice kind="error">{error}</Notice> : null}
      {busy ? <div className="loading-line" /> : null}
      {!result && !busy ? (
        <p className="small muted">
          Takes a few seconds: each half gets its own peptide bootstrap, medoid, best run and group table.
        </p>
      ) : null}
      {result ? (
        <>
          <div className="tiles">
            <StatTile
              label="Group table: shares move by"
              value={<>{fmt((result.camp_share_change_mean?.mean ?? 0) * 100, 1)}<span className="tile__unit">pts</span></>}
              note={`on average per split residue; worst residue ${fmt((result.camp_share_change_max?.mean ?? 0) * 100, 1)} pts`}
            />
            <StatTile
              label="Same main group"
              value={pct(result.main_camp_same?.mean)}
              note={`of ${result.n_split_residues} split residues`}
            />
            <StatTile
              label="Medoid between halves"
              value={<>{fmt(med?.mean)}<span className="tile__unit">ln P</span></>}
              note={`${pct((med?.mean ?? 0) / result.scale_two_random_runs)} of the gap between two random good runs; same group at ${pct(result.same_camp.medoid?.mean)} of split residues`}
            />
            <StatTile
              label="Best run between halves"
              value={<>{fmt(best?.mean)}<span className="tile__unit">ln P</span></>}
              note={`${pct((best?.mean ?? 0) / result.scale_two_random_runs)} of that gap`}
            />
          </div>
          <div className="verdict">
            <span>
              The per-residue group table is what a second campaign reproduces. A single profile is
              {((med?.mean ?? 0) / result.scale_two_random_runs) < 0.5
                ? " fairly reproducible here — the medoid more so than the best run — so it can be shown as one solution that fits, not the solution."
                : " not reproducible here: two campaigns' representatives differ nearly as much as two random good runs. Do not read single residues of any one profile without the group table."}
            </span>
          </div>
          <Plot data={traces} layout={layout} config={plotConfig(`${dataset.label}_split_half`)} height={300} />
          <p className="tiny dim">
            {result.n_splits} splits of {result.half_size} runs; on average {fmt(result.mean_kept_per_half, 0)} runs
            {data.runs === "good" ? " kept" : " used"} per half. The mean is the most reproducible rule but is not a solution of the model.
          </p>
        </>
      ) : null}
    </Panel>
  );
}
