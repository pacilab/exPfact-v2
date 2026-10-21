/**
 * DIVE - page header.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Names what is on screen - which view, which dataset, where it lives on
 * disk - and carries the section tabs, so the reader never has to infer
 * which data the panels below are describing.
 */

import type { ReactNode } from "react";

export function PageHead({
  kicker, title, path, chips = [], tabs, section, onSection, aside,
}: {
  kicker: string;
  title: ReactNode;
  path?: string;
  chips?: [string, string][];
  tabs?: { id: string; label: string }[];
  section?: string;
  onSection?: (id: string) => void;
  aside?: ReactNode;
}) {
  return (
    <header className="page-head">
      <div style={{ minWidth: 0 }}>
        <div className="page-head__kicker">{kicker}</div>
        <h1 className="page-head__title">{title}</h1>
        {path ? <div className="page-head__path">{path}</div> : null}
        {chips.length ? (
          <div className="chips">
            {chips.map(([label, value]) => (
              <span className="chip" key={label}>{label} <b>{value}</b></span>
            ))}
          </div>
        ) : null}
      </div>
      <div className="col" style={{ alignItems: "flex-end", gap: 12 }}>
        {aside}
        {tabs ? (
          <nav className="tabs" aria-label="Section">
            {tabs.map((tab, i) => (
              <button
                key={tab.id} type="button" className="tab"
                aria-pressed={section === tab.id}
                onClick={() => onSection?.(tab.id)}
                title={`Alt+${i + 1}`}
              >
                {tab.label}
              </button>
            ))}
          </nav>
        ) : null}
      </div>
    </header>
  );
}
