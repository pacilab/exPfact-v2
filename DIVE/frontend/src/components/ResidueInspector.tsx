/**
 * DIVE - residue inspector.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Everything the replicate ensemble says about one residue: its full
 * distribution across the runs the data cannot tell apart, the groups it
 * falls into with their shares, where the representative profile sits,
 * and which neighbours share its resolution block (and therefore trade
 * value with it). Arrow keys step along the sequence; Escape closes.
 */

import { useEffect, useMemo } from "react";
import { Plot } from "./Plot";
import { Icon } from "./Brand";
import { useApp, useActiveDataset } from "../state/store";
import { useEnsembleOverview } from "../lib/ensembleCache";
import { baseLayout, CLASS_HINT, CLASS_LABEL, plotConfig, TOKENS } from "../lib/theme";

const CAMP_COLOURS = (accent: string, warm: string, extra: string[]) => [accent, warm, ...extra];

export function ResidueInspector() {
  const dataset = useActiveDataset();
  const pinned = useApp((s) => s.pinnedResidue);
  const setPinned = useApp((s) => s.setPinnedResidue);
  const keepP = useApp((s) => s.keepP);
  const mode = useApp((s) => s.mode);
  const tokens = TOKENS[mode];
  const isRun = dataset?.kind === "run";
  const runs = useApp((s) => s.ensembleRuns);
  const { data } = useEnsembleOverview(isRun && pinned !== null ? dataset!.id : null, keepP, runs);

  const n = data?.residues.length ?? 0;

  useEffect(() => {
    if (pinned === null) return undefined;
    const onKey = (event: KeyboardEvent) => {
      const target = event.target as HTMLElement;
      if (target.tagName === "INPUT" || target.tagName === "TEXTAREA") return;
      if (event.key === "Escape") setPinned(null);
      if (event.key === "ArrowRight" && n) setPinned(Math.min(n, pinned + 1));
      if (event.key === "ArrowLeft" && n) setPinned(Math.max(1, pinned - 1));
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [pinned, n, setPinned]);

  const row = data && pinned !== null ? data.table[pinned - 1] : null;
  const campColours = useMemo(
    () => CAMP_COLOURS(tokens.accent, tokens.accentWarm, tokens.categorical.slice(2)),
    [tokens],
  );

  const plot = useMemo(() => {
    if (!data || !row || pinned === null) return null;
    const j = pinned - 1;
    const z = data.density.z.map((bins) => bins[j]);
    if (z.every((v) => v === null)) return null;
    const shapes: Record<string, unknown>[] = row.modes.map((m, k) => ({
      type: "rect", xref: "x", yref: "paper", x0: m.q25, x1: m.q75, y0: 0, y1: 1,
      fillcolor: campColours[k % campColours.length], opacity: 0.12, line: { width: 0 },
      layer: "below",
    }));
    if (row.medoid !== null) {
      shapes.push({
        type: "line", xref: "x", yref: "paper", x0: row.medoid, x1: row.medoid, y0: 0, y1: 1,
        line: { color: tokens.textPrimary, width: 1.5, dash: "dot" },
      });
    }
    const [lb, ub] = data.bounds;
    return {
      data: [{
        type: "bar", x: data.density.centres, y: z,
        marker: { color: tokens.accent, opacity: 0.85 },
        hovertemplate: "ln P %{x:.2f}<br>relative density %{y:.2f}<extra></extra>",
      }],
      layout: {
        ...baseLayout(tokens, { xTitle: "ln P", yTitle: "", showLegend: false, height: 200 }),
        shapes,
        bargap: 0.08,
        margin: { l: 16, r: 10, t: 8, b: 40 },
        yaxis: { visible: false, fixedrange: true },
        xaxis: {
          ...(baseLayout(tokens, { xTitle: data?.runs === "all" ? "ln P across all runs" : "ln P across indistinguishable runs" }).xaxis as object),
          range: [Math.min(lb, 0) - 0.3, ub + 0.3],
        },
      },
    };
  }, [data, row, pinned, tokens, campColours]);

  if (!isRun || pinned === null) return null;

  const blockMates = row && row.block !== null && data
    ? data.table.filter((r) => r.block === row.block).map((r) => r.residue)
    : [];

  return (
    <aside className="inspector" aria-label={`Residue ${pinned}`}>
      <div className="inspector__head">
        <div className="spread">
          <span className="eyebrow">Residue inspector</span>
          <div className="inspector__nav">
            <button className="btn btn--sm btn--ghost" aria-label="Previous residue"
              onClick={() => setPinned(Math.max(1, pinned - 1))}><Icon name="chevronLeft" /></button>
            <button className="btn btn--sm btn--ghost" aria-label="Next residue"
              onClick={() => setPinned(Math.min(n || pinned + 1, pinned + 1))}><Icon name="chevronRight" /></button>
            <button className="btn btn--sm btn--ghost" aria-label="Close inspector"
              onClick={() => setPinned(null)}><Icon name="close" /></button>
          </div>
        </div>
        <div className="inspector__residue" style={{ marginTop: 10 }}>
          {row?.aa ?? ""}{pinned}
          {row ? <small>{CLASS_LABEL[row.class]}</small> : null}
        </div>
        {row ? (
          <p className="small muted" style={{ margin: "8px 0 0" }}>
            <i style={{
              display: "inline-block", width: 9, height: 9, borderRadius: 3, marginRight: 7,
              background: tokens.classes[row.class],
            }} />
            {CLASS_HINT[row.class]}
          </p>
        ) : null}
      </div>

      <div className="inspector__body">
        {!data ? <div className="loading-line" /> : null}
        {plot ? (
          <Plot data={plot.data} layout={plot.layout} config={{ ...plotConfig(`residue_${pinned}`), displayModeBar: false }} height={200} />
        ) : null}

        {row?.bound_statement ? (
          <div className="verdict verdict--warm">
            <span><strong>Report as a bound:</strong> {row.bound_statement}.</span>
          </div>
        ) : null}

        {row && row.modes.length ? (
          <>
            <div className="eyebrow" style={{ margin: "14px 0 4px" }}>
              {row.modes.length > 1 ? `${row.modes.length} groups` : "One group"}
            </div>
            {row.modes.map((m, k) => (
              <div className="camp" key={m.mode}>
                <span className="camp__dot" style={{ background: campColours[k % campColours.length] }} />
                <div>
                  <div className="small">
                    <span className="mono">{m.wall === "lower" ? "≤ bound" : m.wall === "upper" ? "≥ bound" : ""} {m.centre.toFixed(2)}</span>
                    <span className="dim"> ln P (medoid run) · IQR {m.q25.toFixed(2)}–{m.q75.toFixed(2)}</span>
                    {m.holds_medoid ? <span className="badge badge--accent" style={{ marginLeft: 6 }}>medoid</span> : null}
                  </div>
                  <div className="camp__bar"><i style={{ width: `${m.share * 100}%`, background: campColours[k % campColours.length] }} /></div>
                </div>
                <div className="mono small" style={{ textAlign: "right" }}>
                  {(m.share * 100).toFixed(0)}%
                  <div className="tiny dim">{m.n_runs} runs</div>
                </div>
              </div>
            ))}
            {row.other && row.other >= 0.005 ? (
              <p className="tiny dim" style={{ marginTop: 6 }}>
                Other: {(row.other * 100).toFixed(0)}% of runs sit in piles too small to be a group
                (under 10% of runs each).
              </p>
            ) : null}
            {row.modes.length > 1 ? (
              <p className="tiny dim" style={{ marginTop: 8 }}>
                Best cost per group: {row.modes.map((m) => m.best_cost.toPrecision(4)).join(" vs ")}.
                The data do not choose between groups; read their shares, not a single value.
              </p>
            ) : null}
          </>
        ) : null}

        {row && row.median !== undefined ? (
          <>
            <hr className="rule" />
            <dl className="kv">
              <dt>Medoid profile</dt><dd>{row.medoid?.toFixed(2)}</dd>
              <dt>Median · IQR</dt><dd>{row.median?.toFixed(2)} · {row.iqr?.toFixed(2)}</dd>
              <dt>Agreement (±1 ln)</dt><dd>{((row.agreement ?? 0) * 100).toFixed(0)}% of runs</dd>
              <dt>On lower / upper bound</dt>
              <dd>{((row.at_lower ?? 0) * 100).toFixed(0)}% / {((row.at_upper ?? 0) * 100).toFixed(0)}%</dd>
              <dt>Covering peptides</dt><dd>{row.n_peptides}</dd>
              <dt>Resolution block</dt>
              <dd>
                {blockMates.length > 1
                  ? `${blockMates[0]}–${blockMates[blockMates.length - 1]} (${blockMates.length} residues)`
                  : blockMates.length === 1 ? "single residue" : "—"}
              </dd>
            </dl>
            {blockMates.length > 1 ? (
              <p className="tiny dim" style={{ marginTop: 8 }}>
                Residues in one block are seen by exactly the same peptides; the data fix
                their combined exchange, not which residue carries which value.
              </p>
            ) : null}
          </>
        ) : null}
        <p className="tiny dim" style={{ marginTop: 16 }}>
          <span className="kbd">←</span> <span className="kbd">→</span> step along the sequence ·{" "}
          <span className="kbd">Esc</span> close
        </p>
      </div>
    </aside>
  );
}
