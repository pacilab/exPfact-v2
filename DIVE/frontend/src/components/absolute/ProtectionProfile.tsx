/**
 * DIVE - residue-resolved protection profile.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * The headline figure of a single result. Every replicate is drawn as a
 * faint line, so the spread of answers the data allow is visible directly;
 * the reader can narrow that to the top N runs or top % by cost, or hide the
 * runs altogether. Over them, any of four summary profiles: the medoid and
 * the best run (real solutions), and the per-residue average and median of
 * the runs currently selected. Markers on the first summary line carry the
 * residue class, and residues with nothing to measure are shaded.
 */

import { useEffect, useMemo, useState } from "react";
import { Plot } from "../Plot";
import { Panel, Notice } from "../Panel";
import { DataTable } from "../DataTable";
import { NumberField, Segmented, Toggle } from "../Controls";
import { useAsync } from "../../lib/useAsync";
import { api } from "../../api/client";
import { baseLayout, plotConfig, lineStyle, TOKENS, CLASS_LABEL, type ResidueClassName } from "../../lib/theme";
import { useResidueLink } from "../../lib/residueLink";
import { bandPolygon, batchLines } from "../../lib/segments";
import { scatterType } from "../../lib/gl";
import { agreement, columnMean, columnMedian, type Series } from "../../lib/stats";
import { useApp } from "../../state/store";
import type { Dataset } from "../../state/store";
import type { ProfileResponse, ResidueStatus } from "../../api/types";

const STATUS_LABEL: Record<ResidueStatus, string> = {
  resolved: "Resolved",
  unresolved: "Solutions disagree",
  uncovered: "No peptide coverage",
  non_exchangeable: "Non-exchangeable",
};

type RunScope = "all" | "topN" | "topPct";
type SummaryKey = "medoid" | "best" | "average" | "median";

const SUMMARY_ORDER: SummaryKey[] = ["medoid", "best", "average", "median"];
const SUMMARY_NAME: Record<SummaryKey, string> = {
  medoid: "Medoid", best: "Best", average: "Average", median: "Median",
};

export function ProtectionProfilePanel({ dataset }: { dataset: Dataset }) {
  const { display, mode } = useApp();
  const tokens = TOKENS[mode];
  const link = useResidueLink("profile");

  const [scope, setScope] = useState<RunScope>("all");
  const [topN, setTopN] = useState<number | null>(10);
  const [topPct, setTopPct] = useState<number | null>(30);
  const [showRuns, setShowRuns] = useState(true);
  const [showBand, setShowBand] = useState(false);
  const [shown, setShown] = useState<Record<SummaryKey, boolean>>({
    medoid: true, best: false, average: false, median: false,
  });

  const appliedReference = useApp((s) => s.references[dataset.id] ?? "");
  const setAppliedReferenceFor = useApp((s) => s.setReference);
  const setAppliedReference = (path: string) => setAppliedReferenceFor(dataset.id, path);
  const [referencePath, setReferencePath] = useState(appliedReference);
  useEffect(() => setReferencePath(appliedReference), [appliedReference]);

  const state = useAsync<ProfileResponse>(
    () => api.profile({
      path: dataset.id,
      unit: display.protectionUnit,
      reference_pfact: appliedReference || null,
    }),
    [dataset.id, display.protectionUnit, appliedReference],
  );

  const profile = state.data;
  const classes = profile?.identifiability.classes as ResidueClassName[] | undefined;
  const runs = profile?.runs ?? null;
  const nRuns = runs?.profiles.length ?? 0;

  // ── which runs are selected (runs arrive best first) ───────────────────────
  const nSelected = useMemo(() => {
    if (!nRuns) return 0;
    if (scope === "topN") return Math.max(1, Math.min(nRuns, Math.round(topN ?? 1)));
    if (scope === "topPct") {
      const pct = Math.max(0.1, Math.min(100, topPct ?? 100));
      return Math.max(1, Math.round((nRuns * pct) / 100));
    }
    return nRuns;
  }, [scope, topN, topPct, nRuns]);

  const selectionLabel = !nRuns
    ? ""
    : scope === "all"
      ? `all ${nRuns} runs`
      : scope === "topN"
        ? `top ${nSelected} run${nSelected === 1 ? "" : "s"}`
        : `top ${topPct ?? 100}% (${nSelected} runs)`;

  const selected = useMemo(
    () => (runs ? runs.profiles.slice(0, nSelected) : []),
    [runs, nSelected],
  );

  // ── summary profiles ───────────────────────────────────────────────────────
  const summaries = useMemo(() => {
    const out: Partial<Record<SummaryKey, { y: Series; label: string }>> = {};
    if (!profile) return out;
    if (profile.series.medoid) {
      const run = profile.identifiability.medoid_run;
      out.medoid = { y: profile.series.medoid, label: `Medoid${run ? ` (${run})` : ""}` };
    }
    if (profile.series.best) {
      out.best = { y: profile.series.best, label: `Best run${runs ? ` (${runs.stems[runs.best_index]})` : ""}` };
    }
    if (selected.length) {
      out.average = { y: columnMean(selected), label: `Average of ${selectionLabel}` };
      out.median = { y: columnMedian(selected), label: `Median of ${selectionLabel}` };
    } else {
      if (profile.series.mean) out.average = { y: profile.series.mean, label: "Average (average.pfact)" };
      if (profile.series.median) out.median = { y: profile.series.median, label: "Median (median.pfact)" };
    }
    return out;
  }, [profile, runs, selected, selectionLabel]);

  const available = SUMMARY_ORDER.filter((k) => summaries[k]);
  const ticked = available.filter((k) => shown[k]);

  const colour = useMemo<Record<SummaryKey, string>>(() => ({
    medoid: tokens.accent,
    best: tokens.categorical[2],
    average: tokens.accentWarm,
    median: tokens.categorical[3],
  }), [tokens]);

  // The class markers ride on the first summary line shown.
  const markerKey = ticked[0];

  const traces = useMemo(() => {
    if (!profile) return [];
    const x = profile.residues;
    const out: Record<string, unknown>[] = [];

    if (showBand && profile.bands.p10 && profile.bands.p90) {
      out.push({
        ...bandPolygon(x, profile.bands.p90 as (number | null)[], profile.bands.p10 as (number | null)[]),
        type: "scatter", mode: "lines", fill: "toself",
        fillcolor: tokens.band, line: { width: 0 },
        name: "10th–90th percentile", hoverinfo: "skip", legendgroup: "band",
      });
      out.push({
        ...bandPolygon(x, profile.bands.p75 as (number | null)[], profile.bands.p25 as (number | null)[]),
        type: "scatter", mode: "lines", fill: "toself",
        fillcolor: tokens.bandInner, line: { width: 0 },
        name: "25th–75th percentile", hoverinfo: "skip", legendgroup: "band",
      });
    }

    // Every selected run in one batched trace, fainter the more there are.
    if (showRuns && selected.length) {
      out.push({
        ...batchLines(selected.map((y) => ({ x, y }))),
        type: scatterType(), mode: "lines",
        line: { color: tokens.textMuted, width: 1 },
        opacity: Math.min(0.5, Math.max(0.035, 1.5 / Math.sqrt(selected.length))),
        name: `Runs: ${selectionLabel}`,
        hoverinfo: "skip",
        connectgaps: false,
      });
    }

    // Drawn back to front so the medoid sits on top.
    [...ticked].reverse().forEach((key) => {
      const s = summaries[key]!;
      const withMarkers = key === markerKey && Boolean(classes);
      // Plotly's diff rejects an explicit `marker: undefined`, so the key is
      // only present when the markers are drawn.
      const markers = withMarkers ? {
        marker: {
          size: 6, color: classes!.map((c) => tokens.classes[c]),
          line: { color: tokens.surfaceRaised, width: 1 },
        },
      } : {};
      out.push({
        x, y: s.y, type: "scatter", mode: withMarkers ? "lines+markers" : "lines",
        line: { ...lineStyle(colour[key], key === "medoid" ? 2.6 : 2), dash: key === "median" ? "dash" : "solid" },
        ...markers,
        name: s.label,
        connectgaps: false,
        customdata: profile.residues.map((_, i) => [
          profile.sequence?.[i] ?? "",
          classes ? CLASS_LABEL[classes[i]] : STATUS_LABEL[profile.identifiability.status[i]],
        ]),
        hovertemplate: withMarkers
          ? `%{customdata[0]}%{x} · <i>%{customdata[1]}</i><br>${SUMMARY_NAME[key].toLowerCase()} %{y:.2f}<extra></extra>`
          : `${SUMMARY_NAME[key].toLowerCase()} %{y:.2f}<extra></extra>`,
      });
    });

    if (profile.reference) {
      out.push({
        x, y: profile.reference, type: "scatter", mode: "markers",
        marker: { size: 8, color: tokens.surfaceRaised, line: { color: tokens.accentWarm, width: 2 } },
        name: "Reference profile",
        hovertemplate: "reference %{y:.2f}<extra></extra>",
      });
    }
    return out;
  }, [profile, classes, showBand, showRuns, selected, selectionLabel, summaries, ticked, markerKey, colour, tokens]);

  const shapes = useMemo(() => {
    if (!profile) return [];
    // Shade stretches the run cannot speak to, so the eye does not read a
    // line drawn across them as a measurement.
    const marks: Record<string, unknown>[] = [];
    if (classes) {
      classes.forEach((c, i) => {
        if (c !== "uncovered" && c !== "non_exchangeable") return;
        marks.push({
          type: "rect", xref: "x", yref: "paper",
          x0: profile.residues[i] - 0.5, x1: profile.residues[i] + 0.5, y0: 0, y1: 1,
          fillcolor: tokens.classes[c], opacity: 0.35,
          line: { width: 0 }, layer: "below",
        });
      });
      return marks;
    }
    let start: number | null = null;
    let kind: ResidueStatus | null = null;
    const statuses = profile.identifiability.status;
    const flush = (endIndex: number) => {
      if (start === null || kind === null || kind === "resolved") return;
      marks.push({
        type: "rect", xref: "x", yref: "paper",
        x0: profile.residues[start] - 0.5, x1: profile.residues[endIndex] + 0.5,
        y0: 0, y1: 1,
        fillcolor: kind === "uncovered"
          ? "rgba(208,59,59,0.09)"
          : kind === "unresolved" ? "rgba(250,178,25,0.10)" : "rgba(132,130,123,0.10)",
        line: { width: 0 }, layer: "below",
      });
    };
    statuses.forEach((status, i) => {
      if (status !== kind) {
        if (start !== null) flush(i - 1);
        start = i;
        kind = status;
      }
    });
    if (start !== null) flush(statuses.length - 1);
    return marks;
  }, [profile, classes, tokens]);

  const layout = useMemo(
    () => ({
      ...baseLayout(tokens, {
        xTitle: "Residue",
        yTitle: profile?.y_label ?? "Protection",
        hovermode: "x unified",
      }),
      shapes: [...shapes, ...link.shapes],
      xaxis: {
        ...(baseLayout(tokens, { xTitle: "Residue" }).xaxis as Record<string, unknown>),
        range: display.residueRange ?? undefined,
      },
    }),
    [tokens, profile?.y_label, shapes, link.shapes, display.residueRange],
  );

  const agreementRows = useMemo(() => {
    const reference = profile?.reference;
    if (!reference) return [];
    return ticked.map((k) => ({ series: summaries[k]!.label, ...agreement(summaries[k]!.y, reference) }));
  }, [profile, ticked, summaries]);

  const valueRows = useMemo(() => {
    if (!profile) return [];
    return profile.residues.map((residue, i) => {
      const row: Record<string, unknown> = {
        residue,
        aa: profile.sequence?.[i] ?? "",
        status: classes ? CLASS_LABEL[classes[i]] : STATUS_LABEL[profile.identifiability.status[i]],
        reference: profile.reference?.[i] ?? null,
      };
      ticked.forEach((k) => { row[k] = summaries[k]!.y[i]; });
      return row;
    });
  }, [profile, classes, ticked, summaries]);

  const counts = profile?.identifiability.counts;

  return (
    <Panel
      title="Protection profile"
      description={
        <>
          Every run drawn as a faint line, with the summary profiles you choose on top.
          Narrow the runs to the best N or best % by cost, or hide them. Markers are
          coloured by residue class (see the ribbon); hover to trace a residue across
          charts, click to inspect it, drag to zoom.
        </>
      }
      actions={
        <>
          <button
            className="btn btn--sm"
            onClick={() => void api.exportProfileCsv({
              path: dataset.id, unit: display.protectionUnit,
            })}
          >
            CSV
          </button>
          <button className="btn btn--sm" onClick={() => void api.exportRunReport(dataset.id)}>
            Report
          </button>
        </>
      }
    >
      <div className="row" style={{ marginBottom: 12, alignItems: "flex-end", gap: 18 }}>
        {nRuns ? (
          <>
            <Segmented<RunScope>
              label="Runs"
              value={scope}
              onChange={setScope}
              options={[
                { value: "all", label: "All" },
                { value: "topN", label: "Top N", title: "The N runs with the lowest cost" },
                { value: "topPct", label: "Top %", title: "The best percentage of runs by cost" },
              ]}
            />
            {scope === "topN" ? (
              <NumberField label="N runs" value={topN} onChange={setTopN} min={1} max={nRuns} step={1} width={96} />
            ) : null}
            {scope === "topPct" ? (
              <NumberField label="Top" suffix="%" value={topPct} onChange={setTopPct} min={0.1} max={100} step={5} width={96} />
            ) : null}
            <div className="field">
              <label>Run lines</label>
              <Toggle checked={showRuns} onChange={setShowRuns} label="show runs" />
            </div>
          </>
        ) : null}

        <div className="field">
          <label>Summary lines</label>
          <div className="row" style={{ gap: 14 }}>
            {available.map((k) => (
              <label className="check" key={k} title={summaries[k]!.label}>
                <input
                  type="checkbox"
                  checked={shown[k]}
                  onChange={(e) => setShown((s) => ({ ...s, [k]: e.target.checked }))}
                />
                <i style={{
                  display: "inline-block", width: 14, height: 3, borderRadius: 2,
                  background: colour[k],
                }} />
                <span>{SUMMARY_NAME[k]}</span>
              </label>
            ))}
          </div>
        </div>

        <div className="field">
          <label>Band</label>
          <Toggle checked={showBand} onChange={setShowBand} label="percentile band" />
        </div>
      </div>

      <div className="field" style={{ marginBottom: 10 }}>
        <label>Reference profile (.pfact from NMR, MD or a known answer)</label>
        <div className="row" style={{ gap: 6 }}>
          <input
            className="input"
            style={{ flex: 1, minWidth: 240 }}
            value={referencePath}
            placeholder="/path/to/reference.pfact"
            onChange={(event) => setReferencePath(event.target.value)}
          />
          <button className="btn btn--sm" onClick={() => setAppliedReference(referencePath)}>
            Overlay
          </button>
          {appliedReference ? (
            <button
              className="btn btn--sm btn--ghost"
              onClick={() => { setAppliedReference(""); setReferencePath(""); }}
            >
              Clear
            </button>
          ) : null}
        </div>
      </div>

      {state.error ? <Notice kind="error">{state.error}</Notice> : null}
      {profile?.reference_error ? <Notice kind="error">{profile.reference_error}</Notice> : null}

      <Plot
        data={traces}
        layout={layout}
        config={plotConfig(`${dataset.label}_protection_profile`)}
        height={420}
        loading={state.loading}
        onHoverX={link.onHoverX}
        onClickX={link.onClickX}
      />
      <p className="tiny dim" style={{ margin: "2px 0 0" }}>
        {runs ? (
          <>
            Runs: {selectionLabel}{showRuns ? "" : " (lines hidden)"}, ranked by {runs.ranked_by}
            {runs.source === "all.sp" ? " — only the all.sp solutions are available for this run" : ""}.
            {" "}Average and median are taken over the selected runs.
          </>
        ) : "This run has no solution ensemble; only its summary profiles are shown."}
        {showBand && profile?.band_source ? <> Band: {profile.band_source}.</> : null}
      </p>

      {counts && !classes ? (
        <div className="legend-key">
          <span><i style={{ background: "rgba(215,162,26,0.35)" }} />
            Solutions disagree — {counts.unresolved} residues (IQR &gt;{" "}
            {profile?.identifiability.unresolved_iqr_threshold})
          </span>
          <span><i style={{ background: "rgba(201,58,58,0.3)" }} />
            No coverage — {counts.uncovered}
          </span>
          <span><i style={{ background: "rgba(124,134,144,0.3)" }} />
            Non-exchangeable — {counts.non_exchangeable}
          </span>
        </div>
      ) : null}

      {agreementRows.length ? (
        <div style={{ marginTop: 14 }}>
          <div className="eyebrow" style={{ marginBottom: 6 }}>Agreement with the reference</div>
          <DataTable
            columns={[
              { key: "series", label: "Profile" },
              { key: "n", label: "Residues" },
              { key: "pearson", label: "Pearson r", digits: 3 },
              { key: "spearman", label: "Spearman ρ", digits: 3 },
              { key: "rmse", label: "RMSE", digits: 3 },
              { key: "mae", label: "MAE", digits: 3 },
              { key: "bias", label: "Bias", digits: 3 },
            ]}
            rows={agreementRows as unknown as Record<string, unknown>[]}
            caption="Over residues present in both; follows the summary lines ticked above. For a censoring-aware comparison use the Reference section of the ensemble view."
          />
        </div>
      ) : null}

      {display.showTables && profile ? (
        <div style={{ marginTop: 14 }}>
          <DataTable
            columns={[
              { key: "residue", label: "Residue" },
              { key: "aa", label: "AA" },
              { key: "status", label: "Class" },
              ...ticked.map((k) => ({ key: k, label: summaries[k]!.label, digits: 3 })),
              { key: "reference", label: "Reference", digits: 3 },
            ]}
            rows={valueRows}
          />
        </div>
      ) : null}
    </Panel>
  );
}
