/**
 * DIVE - differential analysis.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Two levels of comparison, deliberately shown together. Peptide-level
 * differential uptake is the measurement: it needs no fit and is judged
 * against replicate spread. Residue-level differential protection is the
 * interpretation: higher resolution, but resting on the fits and on the
 * coverage beneath them. Reading only the second is how differential HDX
 * gets over-interpreted, so both are one click apart.
 */

import { useMemo, useState } from "react";
import { PageHead } from "../components/PageHead";
import { DisplayControls } from "../components/DisplayControls";
import { Empty, Notice, Panel } from "../components/Panel";
import { NumberField, Segmented, Select } from "../components/Controls";
import { WoodsPlot } from "../components/differential/WoodsPlot";
import { DifferentialHeatmap } from "../components/differential/DifferentialHeatmap";
import { DeltaProtectionPanel } from "../components/differential/DeltaProtection";
import { ProtectionMatrix } from "../components/differential/ProtectionMatrix";
import { ConflictDialog } from "../components/differential/ConflictDialog";
import { useAsync } from "../lib/useAsync";
import { api } from "../api/client";
import { useApp, useComparisonDatasets } from "../state/store";
import type {
  DifferentialProtectionResponse, DifferentialUptakeResponse, UptakeScale,
} from "../api/types";

type Level = "uptake" | "protection" | "matrix";

export function DifferentialView() {
  const datasets = useComparisonDatasets();
  const { display, setView } = useApp();
  const [level, setLevel] = useState<Level>("uptake");
  const [comparisonIndex, setComparisonIndex] = useState(0);

  // Comparison options
  const [matchMode, setMatchMode] = useState<"range" | "sequence">("range");
  const [timeMode, setTimeMode] = useState<"strict" | "nearest" | "interpolate">("strict");
  const [timeTolerance, setTimeTolerance] = useState<number | null>(5);
  const [significance, setSignificance] = useState<"auto" | "hybrid" | "threshold">("auto");
  const [confidence, setConfidence] = useState<number | null>(98);
  const [alpha, setAlpha] = useState<number | null>(0.05);
  const [threshold, setThreshold] = useState<number | null>(0.5);
  const [forcedScale, setForcedScale] = useState<UptakeScale | null>(null);
  const [override, setOverride] = useState(false);

  // Residue-level options
  const [method, setMethod] = useState<"bootstrap" | "gaussian">("bootstrap");
  const [nBoot, setNBoot] = useState<number | null>(2000);
  const [ciLevel, setCiLevel] = useState<number | null>(95);
  const [effectFloor, setEffectFloor] = useState<number | null>(0);
  const [unresolvedIqr, setUnresolvedIqr] = useState<number | null>(5);

  const specs = useMemo(() => datasets.map((d) => d.spec), [datasets]);
  const enough = datasets.length >= 2;

  const uptakeBody = useMemo(
    () => ({
      states: specs,
      reference: 0,
      match_mode: matchMode,
      time_mode: timeMode,
      time_tolerance: (timeTolerance ?? 5) / 100,
      scale: forcedScale,
      allow_mismatch: override
        ? { scale: true, norm_method: true, bx_correct: true }
        : null,
      significance,
      confidence: (confidence ?? 98) / 100,
      alpha: alpha ?? 0.05,
      threshold,
      time_unit: display.timeUnit,
      include_fitted: true,
    }),
    [specs, matchMode, timeMode, timeTolerance, forcedScale, override,
     significance, confidence, alpha, threshold, display.timeUnit],
  );

  const uptake = useAsync<DifferentialUptakeResponse>(
    enough && level === "uptake" ? () => api.differentialUptake(uptakeBody) : null,
    [enough, level, JSON.stringify(uptakeBody)],
  );

  const protectionBody = useMemo(
    () => ({
      states: specs.filter((s) => s.kind === "run"),
      reference: 0,
      unit: display.protectionUnit,
      method,
      n_boot: nBoot ?? 2000,
      ci_level: (ciLevel ?? 95) / 100,
      effect_floor: effectFloor ?? 0,
      unresolved_iqr: unresolvedIqr ?? 5,
    }),
    [specs, display.protectionUnit, method, nBoot, ciLevel, effectFloor, unresolvedIqr],
  );

  const runCount = specs.filter((s) => s.kind === "run").length;
  const protection = useAsync<DifferentialProtectionResponse>(
    level === "protection" && runCount >= 2
      ? () => api.differentialProtection(protectionBody)
      : null,
    [level, runCount, JSON.stringify(protectionBody)],
  );

  if (!enough) {
    return (
      <Empty title="Select two or more states">
        Tick <strong>compare</strong> beside at least two datasets in the sidebar and mark
        one as the <strong>reference</strong>. Everything is then reported as a difference
        from that state.{" "}
        <button className="btn btn--sm" onClick={() => setView("workspace")}>
          Go to workspace
        </button>
      </Empty>
    );
  }

  const conflict = uptake.conflict;
  const result = uptake.data;
  const comparisons = result?.comparisons ?? protection.data?.comparisons ?? [];
  const safeIndex = Math.min(comparisonIndex, Math.max(comparisons.length - 1, 0));

  return (
    <div>
      <PageHead
        kicker="Differential"
        title={<>{datasets.slice(1).map((d) => d.label).join(", ")} <span className="dim">vs</span> {datasets[0].label}</>}
        path={`${datasets[0].label} is the reference; every difference is “other minus reference”.`}
        tabs={[
          { id: "uptake", label: "Peptide uptake" },
          { id: "protection", label: "Residue protection" },
          { id: "matrix", label: "All states" },
        ]}
        section={level}
        onSection={(id) => setLevel(id as typeof level)}
      />

      <DisplayControls
        showProtection={level !== "uptake"}
        showUptake={false}
        showTime={level === "uptake"}
        extra={
          level === "uptake" ? (
            <>
              <Select
                label="Match peptides by"
                value={matchMode}
                onChange={setMatchMode}
                options={[
                  { value: "range", label: "Residue range" },
                  { value: "sequence", label: "Sequence" },
                ]}
              />
              <Select
                label="Exposure matching"
                value={timeMode}
                onChange={setTimeMode}
                options={[
                  { value: "strict", label: "Strict — shared only" },
                  { value: "nearest", label: "Nearest within tolerance" },
                  { value: "interpolate", label: "Interpolate onto reference" },
                ]}
              />
              {timeMode !== "interpolate" ? (
                <NumberField
                  label="Tolerance" suffix="%" value={timeTolerance}
                  onChange={setTimeTolerance} min={0} max={100} width={100}
                />
              ) : null}
              <Select
                label="Uptake scale"
                value={forcedScale ?? "native"}
                onChange={(value) =>
                  setForcedScale(value === "native" ? null : (value as UptakeScale))}
                options={[
                  { value: "native", label: "As fitted" },
                  { value: "Da", label: "Convert to daltons" },
                  { value: "fraction", label: "Convert to fraction" },
                ]}
              />
            </>
          ) : level === "protection" ? (
            <>
              <Select
                label="Interval"
                value={method}
                onChange={setMethod}
                options={[
                  { value: "bootstrap", label: "Ensemble bootstrap" },
                  { value: "gaussian", label: "Normal approximation" },
                ]}
              />
              {method === "bootstrap" ? (
                <NumberField label="Resamples" value={nBoot} onChange={setNBoot}
                  min={100} max={20000} step={100} width={110} />
              ) : null}
              <NumberField label="Confidence" suffix="%" value={ciLevel}
                onChange={setCiLevel} min={50} max={99.9} step={1} width={110} />
              <NumberField label="Effect floor" value={effectFloor}
                onChange={setEffectFloor} min={0} step={0.5} width={110} />
              <NumberField label="Unresolved IQR" value={unresolvedIqr}
                onChange={setUnresolvedIqr} min={0} step={0.5} width={124} />
            </>
          ) : null
        }
      />

      {level === "uptake" ? (
        <Panel
          title="Significance rule"
          description={
            significance === "threshold" || result?.significance_method === "threshold" ? (
              <>No replicate statistics are being used; a difference counts when it exceeds
              the threshold you set. State that threshold in any figure caption.</>
            ) : (
              <>The hybrid test accepts a difference only when it exceeds a globally pooled
              confidence limit <em>and</em> passes its own two-sample test — the convention
              that keeps false positives in check across hundreds of simultaneous peptide
              comparisons.</>
            )
          }
        >
          <div className="row">
            <Segmented
              label="Test"
              value={significance}
              onChange={setSignificance}
              options={[
                { value: "auto", label: "Automatic" },
                { value: "hybrid", label: "Hybrid (replicates)" },
                { value: "threshold", label: "Fixed threshold" },
              ]}
            />
            {significance !== "threshold" ? (
              <>
                <NumberField label="Pooled limit" suffix="%" value={confidence}
                  onChange={setConfidence} min={50} max={99.9} step={1} width={116} />
                <NumberField label="Test α" value={alpha} onChange={setAlpha}
                  min={0.001} max={0.5} step={0.01} width={100} />
              </>
            ) : null}
            {significance !== "hybrid" ? (
              <NumberField label="Threshold" value={threshold} onChange={setThreshold}
                min={0} step={0.05} width={110} />
            ) : null}
          </div>
          {override ? (
            <Notice kind="warning">
              Scale, normalisation and back-exchange differences between these states are
              being ignored. The differences shown may not be physically meaningful — say
              so explicitly if you report them.{" "}
              <button className="btn btn--sm btn--ghost" onClick={() => setOverride(false)}>
                Re-enable the check
              </button>
            </Notice>
          ) : null}
          {result ? (
            <p className="tiny dim" style={{ marginTop: 8 }}>
              {result.comparisons[0]?.summed.method} · matched {result.peptides.length} peptides
              across {result.times.length} exposures ({result.time_mode} matching) ·
              values in {result.scale === "Da" ? "daltons" : "fractional uptake"}.
            </p>
          ) : null}
        </Panel>
      ) : null}

      {uptake.error ? <Notice kind="error">{uptake.error}</Notice> : null}
      {protection.error ? <Notice kind="error">{protection.error}</Notice> : null}
      {result?.notes.map((note) => <Notice kind="info" key={note}>{note}</Notice>)}
      {protection.data?.notes.map((note) => <Notice kind="info" key={note}>{note}</Notice>)}

      {comparisons.length > 1 ? (
        <div className="filters" style={{ marginBottom: 16 }}>
          <Select
            label="Comparison"
            value={String(safeIndex)}
            onChange={(value) => setComparisonIndex(Number(value))}
            options={comparisons.map((c, i) => ({ value: String(i), label: c.label }))}
          />
        </div>
      ) : null}

      {level === "uptake" && result ? (
        <>
          <WoodsPlot result={result} comparisonIndex={safeIndex} loading={uptake.loading} />
          <DifferentialHeatmap
            result={result} comparisonIndex={safeIndex} loading={uptake.loading}
          />
          <div className="row" style={{ marginBottom: 24 }}>
            <button
              className="btn"
              onClick={() => void api.exportDifferentialUptakeCsv(uptakeBody)}
            >
              Export differential uptake (CSV)
            </button>
          </div>
        </>
      ) : null}

      {level === "protection" ? (
        runCount < 2 ? (
          <Empty title="Residue-level comparison needs two fits">
            At least one selected state is a raw DynamX export, which carries no ln(P)
            profile. Compare those at the peptide level instead.
          </Empty>
        ) : protection.data ? (
          <>
            <DeltaProtectionPanel
              result={protection.data}
              comparisonIndex={safeIndex}
              loading={protection.loading}
            />
            <div className="row" style={{ marginBottom: 24 }}>
              <button
                className="btn"
                onClick={() => void api.exportDifferentialProtectionCsv(protectionBody)}
              >
                Export differential protection (CSV)
              </button>
            </div>
          </>
        ) : null
      ) : null}

      {level === "matrix" ? <ProtectionMatrix datasets={datasets} /> : null}

      {conflict ? (
        <ConflictDialog
          detail={conflict}
          onCancel={() => setLevel("matrix")}
          onChoose={(optionId) => {
            if (optionId === "convert_to_fraction") setForcedScale("fraction");
            else if (optionId === "convert_to_da") setForcedScale("Da");
            else if (optionId === "override") setOverride(true);
          }}
        />
      ) : null}
    </div>
  );
}
