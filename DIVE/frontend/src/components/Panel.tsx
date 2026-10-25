/**
 * DIVE - panel shell.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Each analysis lives in a panel that names it, explains what it shows,
 * and offers the same two affordances everywhere: a table view of the
 * exact numbers behind the chart, and any export the panel supports.
 */

import type { ReactNode } from "react";

export interface PanelProps {
  title: string;
  description?: ReactNode;
  actions?: ReactNode;
  children: ReactNode;
  flush?: boolean;
}

export function Panel({ title, description, actions, children, flush }: PanelProps) {
  return (
    <section className="panel">
      <header className="panel__head">
        <div>
          <h3 className="panel__title">{title}</h3>
          {description ? <p className="panel__desc">{description}</p> : null}
        </div>
        {actions ? <div className="panel__actions">{actions}</div> : null}
      </header>
      <div className={flush ? "panel__body panel__body--flush" : "panel__body"}>{children}</div>
    </section>
  );
}

export function Notice({
  kind = "info", children,
}: { kind?: "info" | "warning" | "error" | "good"; children: ReactNode }) {
  const icon = { info: "i", warning: "!", error: "x", good: "✓" }[kind];
  return (
    <div className={`notice notice--${kind}`} role={kind === "error" ? "alert" : undefined}>
      <span className="notice__icon" aria-hidden="true">{icon}</span>
      <div>{children}</div>
    </div>
  );
}

export function Empty({ title, children }: { title: string; children?: ReactNode }) {
  return (
    <div className="empty">
      <h3>{title}</h3>
      {children ? <div className="small">{children}</div> : null}
    </div>
  );
}

export function StatTile({
  label, value, unit, note,
}: { label: string; value: ReactNode; unit?: string; note?: ReactNode }) {
  return (
    <div className="tile">
      <div className="tile__label">{label}</div>
      <div className="tile__value">
        {value}
        {unit ? <span className="tile__unit">{unit}</span> : null}
      </div>
      {note ? <div className="tile__note">{note}</div> : null}
    </div>
  );
}
