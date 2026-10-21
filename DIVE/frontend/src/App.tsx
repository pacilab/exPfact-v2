/**
 * DIVE - application shell.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * DIVE - Deuterium Interactive Visualization Engine.
 *
 * Four views over one workspace: what has been loaded, one result on its
 * own, the replicate ensemble behind it, and states compared against each
 * other. The rail carries navigation; the drawer keeps the loaded datasets
 * visible from every view, so the reader always knows which data the
 * panels on screen describe. Everything is reachable from the keyboard.
 */

import { useEffect } from "react";
import { WorkspaceView } from "./views/WorkspaceView";
import { AbsoluteView, ABSOLUTE_SECTIONS } from "./views/AbsoluteView";
import { EnsembleView, ENSEMBLE_SECTIONS } from "./views/EnsembleView";
import { DifferentialView } from "./views/DifferentialView";
import { ErrorBoundary } from "./components/ErrorBoundary";
import { CommandPalette } from "./components/CommandPalette";
import { ResidueInspector } from "./components/ResidueInspector";
import { DiveMark, Icon } from "./components/Brand";
import { useApp, type AbsoluteSection, type EnsembleSection, type ViewName } from "./state/store";
import { TOKENS, seriesColor } from "./lib/theme";

const VIEWS: { id: ViewName; label: string; icon: "workspace" | "profile" | "ensemble" | "differential" }[] = [
  { id: "workspace", label: "Workspace", icon: "workspace" },
  { id: "absolute", label: "Single result", icon: "profile" },
  { id: "ensemble", label: "Replicate ensemble", icon: "ensemble" },
  { id: "differential", label: "Differential", icon: "differential" },
];

function useShortcuts() {
  useEffect(() => {
    const onKey = (event: KeyboardEvent) => {
      const s = useApp.getState();
      if ((event.ctrlKey || event.metaKey) && event.key.toLowerCase() === "k") {
        event.preventDefault();
        s.setPaletteOpen(!s.paletteOpen);
        return;
      }
      const target = event.target as HTMLElement;
      if (["INPUT", "TEXTAREA", "SELECT"].includes(target.tagName) || s.paletteOpen) return;
      if (event.ctrlKey || event.metaKey) return;
      if (event.altKey && /^[1-9]$/.test(event.key)) {
        const i = Number(event.key) - 1;
        if (s.view === "absolute" && ABSOLUTE_SECTIONS[i]) s.setAbsoluteSection(ABSOLUTE_SECTIONS[i].id as AbsoluteSection);
        if (s.view === "ensemble" && ENSEMBLE_SECTIONS[i]) s.setEnsembleSection(ENSEMBLE_SECTIONS[i].id as EnsembleSection);
        event.preventDefault();
        return;
      }
      if (event.altKey) return;
      if (/^[1-4]$/.test(event.key)) s.setView(VIEWS[Number(event.key) - 1].id);
      else if (event.key === "t" || event.key === "T") s.toggleMode();
      else if (event.key === "[") s.toggleSidebar();
      else if (event.key === "/") { event.preventDefault(); s.setPaletteOpen(true); }
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, []);
}

export function App() {
  const {
    mode, setMode, toggleMode, view, setView,
    datasets, activeId, setActive,
    comparisonIds, referenceId, toggleComparison, setComparisonReference,
    sidebarOpen, toggleSidebar, setPaletteOpen,
  } = useApp();
  const tokens = TOKENS[mode];

  useEffect(() => { setMode(mode); }, []); // eslint-disable-line react-hooks/exhaustive-deps
  useShortcuts();

  return (
    <div className="app">
      <nav className="rail" aria-label="Views">
        <div className="rail__logo" title="DIVE — Deuterium Interactive Visualization Engine">
          <DiveMark />
        </div>
        {VIEWS.map((entry, i) => (
          <button
            key={entry.id} type="button" className="rail__btn"
            aria-pressed={view === entry.id} aria-label={entry.label}
            onClick={() => setView(entry.id)}
          >
            <Icon name={entry.icon} />
            <span className="tip">{entry.label} <span className="kbd" style={{ marginLeft: 6 }}>{i + 1}</span></span>
          </button>
        ))}
        <div className="rail__sep" />
        <button type="button" className="rail__btn" aria-label="Command palette" onClick={() => setPaletteOpen(true)}>
          <Icon name="search" />
          <span className="tip">Command palette <span className="kbd" style={{ marginLeft: 6 }}>Ctrl K</span></span>
        </button>
        <div className="rail__spacer" />
        <button type="button" className="rail__btn" aria-label="Toggle dataset drawer" aria-pressed={sidebarOpen} onClick={toggleSidebar}>
          <Icon name="panel" />
          <span className="tip">Datasets <span className="kbd" style={{ marginLeft: 6 }}>[</span></span>
        </button>
        <button type="button" className="rail__btn" aria-label={`Switch to ${mode === "light" ? "dark" : "light"} theme`} onClick={toggleMode}>
          <Icon name={mode === "light" ? "moon" : "sun"} />
          <span className="tip">{mode === "light" ? "Dark" : "Light"} theme <span className="kbd" style={{ marginLeft: 6 }}>T</span></span>
        </button>
      </nav>

      <aside className="drawer" data-open={sidebarOpen} aria-hidden={!sidebarOpen}>
        <div className="drawer__head">
          <div>
            <div className="drawer__title">DIVE<em>.</em></div>
            <div className="drawer__sub">Deuterium Interactive Visualization Engine</div>
          </div>
        </div>
        <div className="drawer__body">
          <div className="eyebrow" style={{ margin: "8px 6px 8px" }}>Datasets · {datasets.length}</div>
          {datasets.length === 0 ? (
            <p className="small dim" style={{ padding: "0 6px" }}>
              Nothing loaded yet. Open the workspace and point DIVE at a results directory.
            </p>
          ) : (
            <div className="ds-list">
              {datasets.map((dataset) => {
                const inComparison = comparisonIds.includes(dataset.id);
                return (
                  <div
                    key={dataset.id} className="ds" data-active={activeId === dataset.id}
                    onClick={() => setActive(dataset.id)}
                  >
                    <span className="ds__swatch" style={{ background: seriesColor(tokens, dataset.colorIndex) }} aria-hidden="true" />
                    <div className="ds__body">
                      <div className="ds__name" title={dataset.label}>{dataset.label}</div>
                      <div className="ds__meta">
                        {dataset.kind === "run"
                          ? `${dataset.details?.n_peptides ?? "?"} peptides · ${dataset.details?.n_replicates ?? "?"} runs`
                          : "DynamX state"}
                        {dataset.warnings.length ? ` · ${dataset.warnings.length} warning${dataset.warnings.length > 1 ? "s" : ""}` : ""}
                      </div>
                      <div className="row" style={{ marginTop: 6, gap: 10 }}>
                        <label className="check tiny" onClick={(e) => e.stopPropagation()}>
                          <input type="checkbox" checked={inComparison} onChange={() => toggleComparison(dataset.id)} />
                          <span>compare</span>
                        </label>
                        {inComparison ? (
                          <label className="check tiny" onClick={(e) => e.stopPropagation()}>
                            <input
                              type="radio" name="reference" checked={referenceId === dataset.id}
                              onChange={() => setComparisonReference(dataset.id)}
                            />
                            <span>reference</span>
                          </label>
                        ) : null}
                      </div>
                    </div>
                  </div>
                );
              })}
            </div>
          )}
        </div>
        <div className="drawer__foot">
          <span className="tiny dim">ExPfact suite · PACI Lab</span>
          <button className="btn btn--sm btn--ghost" onClick={() => setPaletteOpen(true)}>
            <span className="kbd">Ctrl</span><span className="kbd">K</span>
          </button>
        </div>
      </aside>

      <main className="main">
        <div className="main__inner" key={view}>
          <ErrorBoundary resetKey={`${view}:${activeId}:${comparisonIds.join(",")}`}>
            {view === "workspace" ? <WorkspaceView /> : null}
            {view === "absolute" ? <AbsoluteView /> : null}
            {view === "ensemble" ? <EnsembleView /> : null}
            {view === "differential" ? <DifferentialView /> : null}
          </ErrorBoundary>
        </div>
      </main>

      <ResidueInspector />
      <CommandPalette />
    </div>
  );
}
