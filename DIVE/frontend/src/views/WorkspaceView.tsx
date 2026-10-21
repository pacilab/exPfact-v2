/**
 * DIVE - workspace.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Where datasets enter the session: ExPfact run folders found on disk,
 * and raw DynamX exports for differential analysis that does not depend
 * on a fit. Each dataset's provenance and warnings are shown here rather
 * than hidden, because a comparison is only as sound as what went into it.
 */

import { useCallback, useState } from "react";
import { api, ApiError } from "../api/client";
import type { ScanEntry, StateSpec } from "../api/types";
import { Empty, Notice, Panel } from "../components/Panel";
import { RunBrowser } from "../components/RunBrowser";
import { Select, TextField } from "../components/Controls";
import { useApp } from "../state/store";
import { TOKENS, seriesColor } from "../lib/theme";

export function WorkspaceView() {
  const { datasets, addDataset, removeDataset, renameDataset, mode, setView, setActive } = useApp();
  const tokens = TOKENS[mode];
  const [error, setError] = useState<string | null>(null);

  const addRun = useCallback(
    async (_entry: ScanEntry, path: string, label: string) => {
      setError(null);
      try {
        const details = await api.run(path);
        addDataset({
          id: path,
          label,
          kind: "run",
          spec: { kind: "run", path, label },
          details,
          warnings: details.warnings,
        });
      } catch (exc) {
        setError(exc instanceof ApiError ? exc.message : String(exc));
      }
    },
    [addDataset],
  );

  return (
    <div>
      <section className="hero">
        <div className="hero__kicker">ExPfact suite · analysis</div>
        <h1 className="hero__title">
          What your HDX data <em>determine</em>,<br />and what they only allow.
        </h1>
        <p className="hero__lede">
          DIVE reads ExPfact result folders in place and treats the replicate ensemble as
          the result: a representative profile that actually fits, every residue's groups
          with their shares, the residues that trade off, and whether a second campaign
          would agree — alongside uptake, fit quality and differential HDX between states.
        </p>
        <div className="hero__acronym" aria-label="DIVE">
          <span><b>D</b>euterium</span>
          <span><b>I</b>nteractive</span>
          <span><b>V</b>isualization</span>
          <span><b>E</b>ngine</span>
        </div>
      </section>

      {error ? <Notice kind="error">{error}</Notice> : null}

      <Panel
        title="Add ExPfact results"
        description={
          <>
            Point DIVE at a directory on this machine. Result folders are read in
            place — nothing is uploaded or copied. Scanning a protein directory finds
            every fitting condition beneath it; annealing runs let you pick the stage.
          </>
        }
      >
        <RunBrowser onAddRun={addRun} isAdded={(p) => datasets.some((d) => d.id === p)} />
      </Panel>

      <DynamxPanel />

      <Panel
        title="Loaded datasets"
        description="Colours are fixed when a dataset is added, so removing one never repaints the others."
      >
        {datasets.length === 0 ? (
          <Empty title="No datasets yet">
            Add at least one ExPfact run to begin. Two or more states unlock the
            differential views.
          </Empty>
        ) : (
          <div className="ds-list">
            {datasets.map((dataset) => (
              <div className="ds" key={dataset.id} style={{ cursor: "default" }}>
                <span
                  className="ds__swatch"
                  style={{ background: seriesColor(tokens, dataset.colorIndex) }}
                  aria-hidden="true"
                />
                <div className="ds__body">
                  <input
                    className="input"
                    style={{ fontWeight: 550, marginBottom: 4 }}
                    value={dataset.label}
                    onChange={(event) => renameDataset(dataset.id, event.target.value)}
                    aria-label="Dataset label"
                  />
                  <div className="ds__meta mono">{dataset.id}</div>
                  {dataset.details ? (
                    <dl className="kv" style={{ marginTop: 8 }}>
                      <dt>Residues</dt><dd>{dataset.details.n_residues}</dd>
                      <dt>Peptides</dt><dd>{dataset.details.n_peptides}</dd>
                      <dt>Replicates</dt>
                      <dd>{dataset.details.n_replicates} ({dataset.details.n_accepted} in all.sp)</dd>
                      <dt>Uptake scale</dt>
                      <dd>{dataset.details.uptake_scale === "Da" ? "absolute (Da)" : "fractional"}</dd>
                      {dataset.details.temperature ? (
                        <><dt>Temperature</dt><dd>{dataset.details.temperature} K</dd></>
                      ) : null}
                      {dataset.details.experimental ? (
                        <><dt>Source</dt><dd className="tiny">{dataset.details.experimental.source}</dd></>
                      ) : null}
                    </dl>
                  ) : null}
                  {dataset.details?.experimental?.steps.length ? (
                    <details style={{ marginTop: 8 }}>
                      <summary className="tiny dim" style={{ cursor: "pointer" }}>
                        How the measured uptake was reconstructed
                      </summary>
                      <ul className="tiny muted" style={{ margin: "6px 0 0 16px" }}>
                        {dataset.details.experimental.steps.map((step) => (
                          <li key={step}>{step}</li>
                        ))}
                      </ul>
                    </details>
                  ) : null}
                  {dataset.warnings.length ? (
                    <div style={{ marginTop: 8 }}>
                      {dataset.warnings.map((warning) => (
                        <Notice kind="warning" key={warning}>{warning}</Notice>
                      ))}
                    </div>
                  ) : null}
                </div>
                <div className="ds__tools">
                  <button
                    className="btn btn--sm btn--primary"
                    onClick={() => { setActive(dataset.id); setView("absolute"); }}
                  >
                    Analyse
                  </button>
                  {dataset.kind === "run" ? (
                    <button
                      className="btn btn--sm"
                      onClick={() => { setActive(dataset.id); setView("ensemble"); }}
                    >
                      Ensemble
                    </button>
                  ) : null}
                  <button
                    className="btn btn--sm btn--ghost btn--danger"
                    onClick={() => removeDataset(dataset.id)}
                    aria-label={`Remove ${dataset.label}`}
                  >
                    Remove
                  </button>
                </div>
              </div>
            ))}
          </div>
        )}
      </Panel>
    </div>
  );
}

/**
 * Raw DynamX exports as first-class datasets.
 *
 * Differential uptake needs no fit, so a state can be compared straight
 * from the instrument export. Such a dataset carries no ln(P) profile and
 * is therefore only available to the peptide-level views.
 */
function DynamxPanel() {
  const addDataset = useApp((s) => s.addDataset);
  const datasets = useApp((s) => s.datasets);
  const [path, setPath] = useState("");
  const [states, setStates] = useState<string[]>([]);
  const [format, setFormat] = useState<string>("");
  const [state, setState] = useState("");
  const [norm, setNorm] = useState<"1" | "2" | "3">("3");
  const [timeUnit, setTimeUnit] = useState<"sec" | "min" | "hr">("min");
  const [d2o, setD2o] = useState("90");
  const [error, setError] = useState<string | null>(null);

  const inspect = async () => {
    setError(null);
    try {
      const result = await api.dynamxStates(path);
      setStates(result.states);
      setFormat(result.format);
      setState(result.states[0] ?? "");
    } catch (exc) {
      setStates([]);
      setError(exc instanceof ApiError ? exc.message : String(exc));
    }
  };

  const add = () => {
    const id = `${path}::${state}`;
    if (datasets.some((d) => d.id === id)) return;
    const spec: StateSpec = {
      kind: "dataset",
      path,
      state,
      label: state,
      norm_method: norm,
      time_unit: timeUnit,
      d2o_perc: norm === "1" ? Number(d2o) : null,
    };
    addDataset({ id, label: state, kind: "dataset", spec, warnings: [] });
  };

  return (
    <Panel
      title="Add a DynamX export directly"
      description={
        <>
          Peptide-level differential analysis needs no fit. Load two states from an
          instrument export to get Woods plots and significance testing before any
          ExPfact run exists. Such a dataset has no ln(P) profile, so it does not
          appear in the residue-level views.
        </>
      }
    >
      <div className="row" style={{ alignItems: "flex-end" }}>
        <TextField label="DynamX CSV" value={path} onChange={setPath} placeholder="/path/to/export.csv" />
        <button className="btn" onClick={() => void inspect()} disabled={!path}>Read states</button>
      </div>

      {error ? <Notice kind="error">{error}</Notice> : null}

      {states.length > 0 ? (
        <>
          <div className="row" style={{ marginTop: 12, alignItems: "flex-end" }}>
            <Select
              label="State"
              value={state}
              onChange={setState}
              options={states.map((s) => ({ value: s, label: s }))}
            />
            <Select
              label="Normalisation"
              value={norm}
              onChange={(v) => setNorm(v as "1" | "2" | "3")}
              options={[
                { value: "3", label: "3 — raw daltons" },
                { value: "2", label: "2 — fully deuterated reference" },
                { value: "1", label: "1 — theoretical MaxUptake × D₂O%" },
              ]}
            />
            {norm === "1" ? (
              <TextField label="D₂O %" value={d2o} onChange={setD2o} width={90} />
            ) : null}
            <Select
              label="Time unit in file"
              value={timeUnit}
              onChange={(v) => setTimeUnit(v as "sec" | "min" | "hr")}
              options={[
                { value: "min", label: "minutes" },
                { value: "sec", label: "seconds" },
                { value: "hr", label: "hours" },
              ]}
            />
            <button className="btn btn--primary" onClick={add} disabled={!state}>Add state</button>
          </div>
          <p className="tiny dim" style={{ marginTop: 8 }}>
            Detected a DynamX <strong>{format}</strong> export
            {format === "cluster"
              ? " — replicate acquisitions are available, so the hybrid significance test can be used."
              : " — aggregated data only; the reported SD column will be used if present."}
          </p>
        </>
      ) : null}
    </Panel>
  );
}
