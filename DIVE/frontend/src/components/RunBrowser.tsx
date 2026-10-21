/**
 * DIVE - filesystem browser and result scanner.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * DIVE reads result folders in place, so this replaces the upload
 * step: the user navigates to a directory and the app reports which
 * subtrees hold ExPfact runs, annealing stage sets, or nothing at all.
 */

import { useCallback, useEffect, useState } from "react";
import { api, ApiError } from "../api/client";
import type { BrowseResult, ScanEntry, ScanResult } from "../api/types";
import { Notice } from "./Panel";
import { TextField } from "./Controls";

export interface RunBrowserProps {
  onAddRun: (entry: ScanEntry, path: string, label: string) => void;
  isAdded: (path: string) => boolean;
}

export function RunBrowser({ onAddRun, isAdded }: RunBrowserProps) {
  const [path, setPath] = useState("");
  const [browse, setBrowse] = useState<BrowseResult | null>(null);
  const [scan, setScan] = useState<ScanResult | null>(null);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const load = useCallback(async (target: string) => {
    setBusy(true);
    setError(null);
    try {
      const result = await api.browse(target);
      setBrowse(result);
      setPath(result.path);
      setScan(null);
    } catch (exc) {
      setError(exc instanceof ApiError ? exc.message : String(exc));
    } finally {
      setBusy(false);
    }
  }, []);

  useEffect(() => {
    void api.health().then((h) => load(h.project_root)).catch(() => load(""));
  }, [load]);

  const runScan = useCallback(async (target: string) => {
    setBusy(true);
    setError(null);
    try {
      setScan(await api.scan(target, 3));
    } catch (exc) {
      setError(exc instanceof ApiError ? exc.message : String(exc));
    } finally {
      setBusy(false);
    }
  }, []);

  const entries: ScanEntry[] = scan
    ? scan.self.kind === "group" ? scan.entries : [scan.self]
    : [];

  return (
    <div className="col">
      <div className="row" style={{ alignItems: "flex-end" }}>
        <TextField
          label="Results directory on this machine"
          value={path}
          onChange={setPath}
          placeholder="/path/to/results"
        />
        <button className="btn" onClick={() => void load(path)} disabled={busy}>Open</button>
        <button className="btn btn--primary" onClick={() => void runScan(path)} disabled={busy}>
          {busy ? <span className="spinner" /> : null}
          Scan for runs
        </button>
      </div>

      {error ? <Notice kind="error">{error}</Notice> : null}

      {browse ? (
        <div className="browser">
          <div className="browser__path">
            <button
              className="btn btn--sm btn--ghost"
              disabled={!browse.parent}
              onClick={() => browse.parent && void load(browse.parent)}
            >
              ↑ Up
            </button>
            <span className="mono tiny dim" style={{ overflow: "hidden", textOverflow: "ellipsis" }}>
              {browse.path}
            </span>
          </div>
          <div className="browser__list">
            {browse.items.length === 0 ? (
              <div style={{ padding: "14px 12px" }} className="small dim">
                No subdirectories here.
              </div>
            ) : (
              browse.items.map((item) => (
                <button
                  key={item.path}
                  className="browser__row"
                  onClick={() => void load(item.path)}
                >
                  <span aria-hidden="true">{item.kind === "group" ? "📁" : "📊"}</span>
                  <span style={{ flex: 1 }}>{item.name}</span>
                  {item.kind !== "group" ? (
                    <span className="badge badge--accent">
                      {item.kind === "run" ? "run" : "annealing"}
                    </span>
                  ) : null}
                </button>
              ))
            )}
          </div>
        </div>
      ) : null}

      {scan ? (
        entries.length === 0 ? (
          <Notice kind="warning">
            No ExPfact result folders were found beneath <span className="mono">{scan.root}</span>.
            A result folder is one containing <span className="mono">diff.list</span>,{" "}
            <span className="mono">all.sp</span> or <span className="mono">average.pfact</span>.
          </Notice>
        ) : (
          <div className="col">
            <div className="eyebrow">{entries.length} result{entries.length === 1 ? "" : "s"} found</div>
            {entries.map((entry) => (
              <ScanRow key={entry.path} entry={entry} onAdd={onAddRun} isAdded={isAdded} />
            ))}
          </div>
        )
      ) : null}
    </div>
  );
}

function ScanRow({
  entry, onAdd, isAdded,
}: { entry: ScanEntry; onAdd: RunBrowserProps["onAddRun"]; isAdded: (p: string) => boolean }) {
  const [stage, setStage] = useState(entry.default_stage ?? entry.path);
  const target = entry.kind === "annealing" ? stage : entry.path;
  const added = isAdded(target);
  const name = entry.relpath || entry.name;
  const summary = entry.summary;

  return (
    <div className="ds" data-active={added} style={{ cursor: "default" }}>
      <div className="ds__body">
        <div className="ds__name">{name}</div>
        {entry.error ? (
          <div className="ds__meta" style={{ color: "var(--critical)" }}>{entry.error}</div>
        ) : summary ? (
          <div className="ds__meta">
            {summary.n_residues} residues · {summary.n_peptides} peptides ·{" "}
            {summary.n_solutions} accepted of {summary.n_replicates} ·{" "}
            {summary.uptake_scale === "Da" ? "raw Da" : "fractional"}
            {summary.bx_correct ? " · BX corrected" : ""}
            {summary.state ? ` · state ${summary.state}` : ""}
          </div>
        ) : entry.kind === "annealing" ? (
          <div className="ds__meta">{entry.stages?.length ?? 0} annealing stages</div>
        ) : null}

        {entry.kind === "annealing" && entry.stages ? (
          <div className="row" style={{ marginTop: 6 }}>
            <select
              className="input"
              style={{ width: 260 }}
              value={stage}
              onChange={(event) => setStage(event.target.value)}
            >
              {entry.stages.map((s) => (
                <option key={s.path} value={s.path}>
                  {s.name}
                  {s.harmonic !== null ? ` — harmonic ${s.harmonic}` : ""}
                  {s.index === entry.stages!.length ? " (final)" : ""}
                </option>
              ))}
            </select>
          </div>
        ) : null}
      </div>
      <div className="ds__tools">
        <button
          className="btn btn--sm"
          disabled={added || Boolean(entry.error)}
          onClick={() => onAdd(entry, target, defaultLabel(entry, target))}
        >
          {added ? "Added" : "Add"}
        </button>
      </div>
    </div>
  );
}

function defaultLabel(entry: ScanEntry, target: string): string {
  if (entry.kind === "annealing") {
    const stage = entry.stages?.find((s) => s.path === target);
    return stage ? `${entry.name} · ${stage.name}` : entry.name;
  }
  return entry.summary?.state ? `${entry.name}` : entry.name;
}
