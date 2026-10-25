/**
 * DIVE - the group figures: class map, branching profile, summary profiles.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Three ways to read the same per-residue groups, computed from the runs the
 * header switch selects (good runs or all runs):
 *
 *  - Class map: the sequence as cells coloured by class, each carrying the
 *    value of every group (its medoid run's ln P), the share of runs in it,
 *    and the share in no group ("other"); the reference value sits beneath.
 *  - Branching profile: ln P along the sequence as a line that splits where
 *    the runs split. A path from group a at residue i to group b at i+1 is as
 *    wide as the share of runs that take it; only paths runs take are drawn.
 *  - Summary profiles: best run, medoid run, per-residue median and mean,
 *    and the reference, as five lines.
 *
 * The reference (e.g. NMR) is the one loaded in the Reference section; it is
 * drawn as a dark diamond in an ochre ring, joined between neighbours.
 */

import { useMemo } from "react";
import { Plot } from "../Plot";
import { Panel, Notice } from "../Panel";
import { DataTable } from "../DataTable";
import { api } from "../../api/client";
import { useAsync } from "../../lib/useAsync";
import { useApp } from "../../state/store";
import { useResidueLink } from "../../lib/residueLink";
import { baseLayout, CLASS_LABEL, plotConfig, TOKENS, type Tokens } from "../../lib/theme";
import { basisPhrase } from "../../lib/runBasis";
import { pct } from "../../lib/format";
import type { Dataset } from "../../state/store";
import type { BranchResponse, EnsembleOverview, Nullable, ResidueClass, ResidueRow } from "../../api/types";

const FITTED: ResidueClass[] = ["determined", "split", "pinned", "broad"];

/** The reference loaded in the Reference section, aligned to residues (null where absent). */
function useReferenceProfile(dataset: Dataset, data: EnsembleOverview): Nullable | null {
  const keepP = useApp((s) => s.keepP);
  const stored = useApp((s) => s.references[dataset.id] ?? "");
  const state = useAsync(
    stored ? () => api.ensembleReference(dataset.id, keepP, stored, data.runs) : null,
    [dataset.id, keepP, stored, data.runs],
  );
  return state.data ? state.data.reference : null;
}

/** Reference as two traces (ochre ring + dark diamond) and a dashed line joining neighbours. */
function referenceTraces(residues: number[], ref: Nullable | null, tokens: Tokens): Record<string, unknown>[] {
  if (!ref) return [];
  const x: (number | null)[] = [];
  const y: (number | null)[] = [];
  residues.forEach((r, i) => {
    const v = ref[i];
    if (v === null || v === undefined || Number.isNaN(v)) {
      if (x.length && x[x.length - 1] !== null) { x.push(null); y.push(null); }
      return;
    }
    x.push(r);
    y.push(v);
  });
  const pts = residues.map((r, i) => ({ r, v: ref[i] })).filter((p) => p.v !== null && !Number.isNaN(p.v as number));
  const ring = tokens.categorical[3];
  return [
    {
      x, y, type: "scatter", mode: "lines", name: "reference", showlegend: false, hoverinfo: "skip",
      line: { color: tokens.textPrimary, width: 1.3, dash: "dash" },
    },
    {
      x: pts.map((p) => p.r), y: pts.map((p) => p.v), type: "scatter", mode: "markers",
      name: "reference (NMR)", legendgroup: "ref",
      marker: { symbol: "circle", size: 15, color: ring, line: { color: tokens.textPrimary, width: 1 } },
      hovertemplate: "residue %{x}<br>reference ln P %{y:.2f}<extra></extra>",
    },
    {
      x: pts.map((p) => p.r), y: pts.map((p) => p.v), type: "scatter", mode: "markers",
      name: "reference (NMR)", legendgroup: "ref", showlegend: false, hoverinfo: "skip",
      marker: { symbol: "diamond", size: 7, color: tokens.textPrimary },
    },
  ];
}

/** Grey bands behind residues that are not fitted. */
function unfittedShapes(data: EnsembleOverview, tokens: Tokens): Record<string, unknown>[] {
  return data.table.filter((r) => !FITTED.includes(r.class)).map((r) => ({
    type: "rect", xref: "x", yref: "paper", x0: r.residue - 0.5, x1: r.residue + 0.5, y0: 0, y1: 1,
    fillcolor: tokens.grid, line: { width: 0 }, layer: "below",
  }));
}

function campLabel(m: { centre: number; wall: "lower" | "upper" | null }, bounds: [number, number]): string {
  if (m.wall === "lower") return `≤${Math.round(bounds[0])}`;
  if (m.wall === "upper") return `≥${Math.round(bounds[1])}`;
  return m.centre.toFixed(1);
}

// ─────────────────────────────────────────────────────────────────────────────
// Class map
// ─────────────────────────────────────────────────────────────────────────────

export function ClassMapPanel({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const mode = useApp((s) => s.mode);
  const tokens = TOKENS[mode];
  const focus = useApp((s) => s.focusResidue);
  const pinned = useApp((s) => s.pinnedResidue);
  const setFocus = useApp((s) => s.setFocusResidue);
  const setPinned = useApp((s) => s.setPinnedResidue);
  const ref = useReferenceProfile(dataset, data);
  const ink = mode === "dark" ? "#071116" : "#ffffff";

  const lines = (r: ResidueRow) => {
    const modes = [...r.modes].sort((a, b) => b.share - a.share);
    const multi = modes.length > 1 || (r.other ?? 0) >= 0.005;
    const out: { text: string; kind: "main" | "value" | "share" }[] = [];
    modes.forEach((m, k) => {
      out.push({ text: (r.class === "broad" ? "~" : "") + campLabel(m, data.bounds), kind: k === 0 ? "main" : "value" });
      if (multi) out.push({ text: pct(m.share), kind: "share" });
    });
    if ((r.other ?? 0) >= 0.005) out.push({ text: `other ${pct(r.other)}`, kind: "share" });
    return out;
  };
  const maxLines = Math.max(1, ...data.table.map((r) => (FITTED.includes(r.class) ? lines(r).length : 0)));
  const counts = FITTED.map((c) => [c, data.table.filter((r) => r.class === c).length] as const);

  return (
    <Panel
      title="Class map"
      description={
        <>
          Every residue as a cell coloured by class, from {basisPhrase(data.runs, data.n_basis)}.
          In each cell: the value of every group (its medoid run's ln P; bold = biggest group), the
          share of runs in it, and <em>other</em> = runs in piles too small to be a group. The
          reference value, when one is loaded in the Reference section, sits beneath. Hover to
          trace a residue through the charts; click to inspect it.
        </>
      }
    >
      <div className="cmap__legend small">
        {counts.map(([c, n]) => (
          <span key={c} className="cmap__key">
            <i style={{ background: tokens.classes[c] }} />{CLASS_LABEL[c]} <b className="mono">{n}</b>
          </span>
        ))}
        <span className="cmap__key"><i className="cmap__hatch" />Not fitted</span>
      </div>
      <div className="cmap" onMouseLeave={() => setFocus(null)}>
        {data.table.map((r) => {
          const fitted = FITTED.includes(r.class);
          const refVal = ref ? ref[r.residue - 1] : null;
          const cls = ["cmap__cell", fitted ? "" : "cmap__cell--nofit",
            focus === r.residue ? "cmap__cell--focus" : "", pinned === r.residue ? "cmap__cell--pinned" : ""].join(" ");
          return (
            <div className="cmap__col" key={r.residue}>
              <div className="cmap__num mono">{r.residue % 5 === 0 || r.residue === 1 ? r.residue : " "}</div>
              <button
                type="button"
                className={cls}
                title={`${r.aa}${r.residue} · ${CLASS_LABEL[r.class]}`}
                style={{
                  minHeight: `${30 + 13 * maxLines}px`,
                  ...(fitted ? { background: tokens.classes[r.class], color: r.class === "broad" ? "#071116" : ink } : {}),
                }}
                onMouseEnter={() => setFocus(r.residue, "ens-classmap")}
                onClick={() => setPinned(r.residue)}
              >
                <span className="cmap__aa">{r.aa || "·"}</span>
                {fitted ? lines(r).map((l, i) => (
                  <span key={i} className={`cmap__${l.kind}`}>{l.text}</span>
                )) : null}
              </button>
              <div className="cmap__ref mono">
                {refVal !== null && refVal !== undefined && !Number.isNaN(refVal) ? refVal.toFixed(1) : " "}
              </div>
            </div>
          );
        })}
      </div>
      {ref ? <p className="tiny dim">Numbers beneath the cells: reference ln P.</p> : (
        <p className="tiny dim">Load a reference (e.g. NMR) in the Reference section to see it beneath each cell.</p>
      )}
    </Panel>
  );
}

// ─────────────────────────────────────────────────────────────────────────────
// Branching profile
// ─────────────────────────────────────────────────────────────────────────────

const FLOW_BINS = 8;

export function BranchPanel({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const keepP = useApp((s) => s.keepP);
  const mode = useApp((s) => s.mode);
  const tokens = TOKENS[mode];
  const link = useResidueLink("ens-branch");
  const ref = useReferenceProfile(dataset, data);
  const state = useAsync<BranchResponse>(
    () => api.ensembleBranches(dataset.id, keepP, data.runs), [dataset.id, keepP, data.runs],
  );
  const br = state.data;

  const traces = useMemo(() => {
    if (!br) return [];
    const node = new Map(br.nodes.map((n) => [`${n.residue}:${n.mode}`, n]));
    const out: Record<string, unknown>[] = [];
    // paths, binned by share so a few traces carry every line
    const bins: { x: (number | null)[]; y: (number | null)[] }[] = Array.from({ length: FLOW_BINS }, () => ({ x: [], y: [] }));
    br.flows.forEach((f) => {
      const a = node.get(`${f.from_residue}:${f.from_mode}`);
      const b = node.get(`${f.to_residue}:${f.to_mode}`);
      if (!a || !b) return;
      const k = Math.min(FLOW_BINS - 1, Math.floor(f.share * FLOW_BINS));
      bins[k].x.push(a.residue, b.residue, null);
      bins[k].y.push(a.value, b.value, null);
    });
    bins.forEach((bin, k) => {
      if (!bin.x.length) return;
      const share = (k + 0.5) / FLOW_BINS;
      out.push({
        x: bin.x, y: bin.y, type: "scatter", mode: "lines", hoverinfo: "skip", showlegend: false,
        line: { color: tokens.textSecondary, width: 0.6 + 9 * share }, opacity: 0.25 + 0.5 * share,
      });
    });
    // groups, one trace per class so the legend names the colours
    FITTED.forEach((cls) => {
      const ns = br.nodes.filter((n) => n.class === cls);
      if (!ns.length) return;
      out.push({
        x: ns.map((n) => n.residue), y: ns.map((n) => n.value), type: "scatter", mode: "markers",
        name: CLASS_LABEL[cls],
        marker: {
          color: tokens.classes[cls], size: ns.map((n) => 5 + 20 * Math.sqrt(n.share)),
          symbol: ns.map((n) => (n.wall === "lower" ? "triangle-down" : n.wall === "upper" ? "triangle-up" : "circle")),
          line: { color: tokens.surfaceRaised, width: 1 },
        },
        text: ns.map((n) => `${n.aa}${n.residue} group ${campLabel(n, br.bounds)}: ${pct(n.share)} of runs`),
        hovertemplate: "%{text}<extra></extra>",
      });
    });
    return [...out, ...referenceTraces(data.residues, ref, tokens)];
  }, [br, data.residues, ref, tokens]);

  const layout = useMemo(() => ({
    ...baseLayout(tokens, { xTitle: "Residue", yTitle: "ln P", hovermode: "closest" }),
    shapes: [...unfittedShapes(data, tokens), ...link.shapes],
    yaxis: { ...(baseLayout(tokens, { yTitle: "ln P" }).yaxis as object), range: [data.bounds[0] - 1, data.bounds[1] + 1] },
  }), [tokens, link.shapes, data]);

  return (
    <Panel
      title="Branching profile"
      description={
        <>
          ln P along the sequence as a line that splits where {basisPhrase(data.runs, data.n_basis)} split.
          Dots are groups (size = share of runs; ▼/▲ = group on the lower/upper bound). A path from a group
          at one residue to a group at the next is as wide as the share of runs that take it; paths used by
          fewer than {br ? pct(br.min_flow) : "3%"} of runs, and runs in no group, are not drawn. Crossing paths
          are neighbours trading values.
        </>
      }
    >
      {state.error ? <Notice kind="error">{state.error}</Notice> : null}
      <Plot
        data={traces}
        layout={layout}
        config={plotConfig(`${dataset.label}_branching_profile_${data.runs}`)}
        height={440}
        loading={state.loading}
        onHoverX={link.onHoverX}
        onClickX={link.onClickX}
      />
    </Panel>
  );
}

// ─────────────────────────────────────────────────────────────────────────────
// Summary profiles
// ─────────────────────────────────────────────────────────────────────────────

export function SummaryProfilesPanel({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const mode = useApp((s) => s.mode);
  const showTables = useApp((s) => s.display.showTables);
  const tokens = TOKENS[mode];
  const link = useResidueLink("ens-summary-profiles");
  const ref = useReferenceProfile(dataset, data);

  const series = useMemo(() => {
    const est = (key: string) => data.estimators.find((e) => e.key === key);
    const medoid = est("medoid");
    const best = est("best");
    const median = est(data.runs === "good" ? "median_kept" : "median_all");
    const mean = est(data.runs === "good" ? "mean_kept" : "mean_all");
    const fitted = (p: Nullable) => p.map((v, i) => (FITTED.includes(data.classes[i]) ? v : null));
    const out = [
      best && { key: "best", label: `Best run (${best.run})`, y: fitted(best.profile), colour: tokens.categorical[1], dash: "solid", width: 1.8 },
      medoid && { key: "medoid", label: `Medoid run (${medoid.run})`, y: fitted(medoid.profile), colour: tokens.accent, dash: "solid", width: 2.6 },
      median && { key: "median", label: `Median of ${basisPhrase(data.runs, data.n_basis)}`, y: fitted(median.profile), colour: tokens.categorical[2], dash: "dash", width: 1.8 },
      mean && { key: "mean", label: `Average of ${basisPhrase(data.runs, data.n_basis)}`, y: fitted(mean.profile), colour: tokens.categorical[4], dash: "dot", width: 2 },
    ];
    return out.filter(Boolean) as { key: string; label: string; y: Nullable; colour: string; dash: string; width: number }[];
  }, [data, tokens]);

  const traces = useMemo(() => [
    ...series.map((s) => ({
      x: data.residues, y: s.y, type: "scatter", mode: "lines+markers", name: s.label, connectgaps: false,
      line: { color: s.colour, width: s.width, dash: s.dash }, marker: { size: 4, color: s.colour },
      hovertemplate: `${s.label}<br>residue %{x}: %{y:.2f}<extra></extra>`,
    })),
    ...referenceTraces(data.residues, ref, tokens),
  ], [series, data.residues, ref, tokens]);

  const layout = useMemo(() => ({
    ...baseLayout(tokens, { xTitle: "Residue", yTitle: "ln P", hovermode: "x unified" }),
    shapes: [...unfittedShapes(data, tokens), ...link.shapes],
    yaxis: { ...(baseLayout(tokens, { yTitle: "ln P" }).yaxis as object), range: [data.bounds[0] - 1, data.bounds[1] + 1] },
  }), [tokens, link.shapes, data]);

  const rows = useMemo(() => data.table.filter((r) => FITTED.includes(r.class)).map((r) => {
    const row: Record<string, unknown> = { residue: `${r.aa}${r.residue}` };
    series.forEach((s) => { row[s.key] = s.y[r.residue - 1]; });
    row.reference = ref ? ref[r.residue - 1] : null;
    return row;
  }), [data.table, series, ref]);

  return (
    <Panel
      title="Best run, medoid run, median, average and reference"
      description={
        <>
          The candidates for "the" profile, from {basisPhrase(data.runs, data.n_basis)}: two real runs
          (the best by cost, and the medoid - the run closest overall to all the others) and two
          per-residue summaries (median and average) that no run produced. Where they part, a residue is
          split; the average falls between groups.
        </>
      }
    >
      <Plot
        data={traces}
        layout={layout}
        config={plotConfig(`${dataset.label}_summary_profiles_${data.runs}`)}
        height={380}
        onHoverX={link.onHoverX}
        onClickX={link.onClickX}
      />
      {showTables ? (
        <DataTable
          columns={[
            { key: "residue", label: "Residue" },
            ...series.map((s) => ({ key: s.key, label: s.label.split(" (")[0], digits: 2 })),
            { key: "reference", label: "Reference", digits: 2 },
          ]}
          rows={rows}
          maxRows={1000}
        />
      ) : null}
    </Panel>
  );
}
