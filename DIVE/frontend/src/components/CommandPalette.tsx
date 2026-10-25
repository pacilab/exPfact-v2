/**
 * DIVE - command palette (Ctrl/⌘ K).
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Every navigation the app offers, reachable from the keyboard: views,
 * sections, datasets, display toggles - and residues, by typing a number.
 */

import { useEffect, useMemo, useRef, useState } from "react";
import { useApp, type AbsoluteSection, type EnsembleSection } from "../state/store";
import { ABSOLUTE_SECTIONS } from "../views/AbsoluteView";
import { ENSEMBLE_SECTIONS } from "../views/EnsembleView";

interface Command {
  id: string;
  group: string;
  label: string;
  hint?: string;
  run: () => void;
}

export function CommandPalette() {
  const open = useApp((s) => s.paletteOpen);
  const setOpen = useApp((s) => s.setPaletteOpen);
  const app = useApp();
  const [query, setQuery] = useState("");
  const [active, setActive] = useState(0);
  const input = useRef<HTMLInputElement>(null);

  useEffect(() => {
    if (open) {
      setQuery("");
      setActive(0);
      window.setTimeout(() => input.current?.focus(), 0);
    }
  }, [open]);

  const commands = useMemo<Command[]>(() => {
    const out: Command[] = [
      { id: "v-w", group: "Go to", label: "Workspace", hint: "1", run: () => app.setView("workspace") },
      { id: "v-a", group: "Go to", label: "Single result", hint: "2", run: () => app.setView("absolute") },
      { id: "v-e", group: "Go to", label: "Replicate ensemble", hint: "3", run: () => app.setView("ensemble") },
      { id: "v-d", group: "Go to", label: "Differential", hint: "4", run: () => app.setView("differential") },
      ...ABSOLUTE_SECTIONS.map((s) => ({
        id: `a-${s.id}`, group: "Single result", label: s.label,
        run: () => { app.setView("absolute"); app.setAbsoluteSection(s.id as AbsoluteSection); },
      })),
      ...ENSEMBLE_SECTIONS.map((s) => ({
        id: `e-${s.id}`, group: "Ensemble", label: s.label,
        run: () => { app.setView("ensemble"); app.setEnsembleSection(s.id as EnsembleSection); },
      })),
      ...app.datasets.map((d) => ({
        id: `d-${d.id}`, group: "Datasets", label: d.label, hint: d.kind === "run" ? "run" : "DynamX",
        run: () => app.setActive(d.id),
      })),
      { id: "t-theme", group: "Display", label: `Switch to ${app.mode === "light" ? "dark" : "light"} theme`, hint: "T", run: app.toggleMode },
      { id: "t-tables", group: "Display", label: `${app.display.showTables ? "Hide" : "Show"} value tables`, run: () => app.setDisplay({ showTables: !app.display.showTables }) },
      { id: "t-drawer", group: "Display", label: `${app.sidebarOpen ? "Hide" : "Show"} dataset drawer`, hint: "[", run: app.toggleSidebar },
    ];
    return out;
  }, [app]);

  const filtered = useMemo(() => {
    const q = query.trim().toLowerCase();
    const residue = /^\d+$/.test(q) ? Number(q) : null;
    const hits = q
      ? commands.filter((c) => `${c.group} ${c.label}`.toLowerCase().includes(q))
      : commands;
    if (residue !== null && residue > 0) {
      return [{
        id: "residue", group: "Residue", label: `Inspect residue ${residue}`,
        run: () => app.setPinnedResidue(residue),
      }, ...hits];
    }
    return hits;
  }, [commands, query, app]);

  useEffect(() => setActive(0), [query]);

  if (!open) return null;

  const choose = (command: Command | undefined) => {
    if (!command) return;
    setOpen(false);
    command.run();
  };

  let lastGroup = "";
  return (
    <div className="backdrop palette-wrap" onMouseDown={() => setOpen(false)}>
      <div className="palette" role="dialog" aria-label="Command palette" onMouseDown={(e) => e.stopPropagation()}>
        <input
          ref={input}
          className="palette__input"
          placeholder="Jump to a view, section, dataset — or type a residue number"
          value={query}
          onChange={(event) => setQuery(event.target.value)}
          onKeyDown={(event) => {
            if (event.key === "Escape") setOpen(false);
            if (event.key === "ArrowDown") { event.preventDefault(); setActive((a) => Math.min(filtered.length - 1, a + 1)); }
            if (event.key === "ArrowUp") { event.preventDefault(); setActive((a) => Math.max(0, a - 1)); }
            if (event.key === "Enter") choose(filtered[active]);
          }}
        />
        <div className="palette__list" role="listbox">
          {filtered.length === 0 ? <p className="small dim" style={{ padding: 12 }}>Nothing matches.</p> : null}
          {filtered.map((command, i) => {
            const header = command.group !== lastGroup ? command.group : null;
            lastGroup = command.group;
            return (
              <div key={command.id}>
                {header ? <div className="palette__group eyebrow">{header}</div> : null}
                <button
                  type="button" className="palette__item" role="option"
                  aria-selected={i === active} data-active={i === active}
                  onMouseEnter={() => setActive(i)} onClick={() => choose(command)}
                >
                  <span>{command.label}</span>
                  {command.hint ? <span>{command.hint}</span> : <span />}
                </button>
              </div>
            );
          })}
        </div>
        <div className="palette__foot">
          <span><span className="kbd">↑</span> <span className="kbd">↓</span> move</span>
          <span><span className="kbd">↵</span> open</span>
          <span><span className="kbd">Esc</span> close</span>
        </div>
      </div>
    </div>
  );
}
