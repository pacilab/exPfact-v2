/**
 * DIVE - table view.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Every chart carries one of these. It is the accessible equivalent of
 * the figure - readable without colour and without hovering - and the
 * place a value can always be read exactly.
 */

import type { ReactNode } from "react";

export interface Column {
  key: string;
  label: string;
  /** Decimal places for numeric cells; omit to render as given. */
  digits?: number;
}

export interface DataTableProps {
  columns: Column[];
  rows: Record<string, unknown>[];
  maxRows?: number;
  selectedRow?: number | null;
  onRowClick?: (index: number) => void;
  caption?: ReactNode;
}

function render(value: unknown, digits?: number): ReactNode {
  if (value === null || value === undefined || value === "") return "—";
  if (typeof value === "boolean") return value ? "yes" : "no";
  if (typeof value === "number") {
    if (!Number.isFinite(value)) return "—";
    if (digits !== undefined) return value.toFixed(digits);
    if (Number.isInteger(value)) return String(value);
    return Math.abs(value) < 1e-3 && value !== 0 ? value.toExponential(2) : value.toPrecision(5);
  }
  return String(value);
}

export function DataTable({
  columns, rows, maxRows = 500, selectedRow, onRowClick, caption,
}: DataTableProps) {
  const shown = rows.slice(0, maxRows);
  return (
    <>
      <div className="table-wrap">
        <table className="data">
          <thead>
            <tr>{columns.map((c) => <th key={c.key} scope="col">{c.label}</th>)}</tr>
          </thead>
          <tbody>
            {shown.map((row, i) => (
              <tr
                key={i}
                data-selected={selectedRow === i}
                onClick={onRowClick ? () => onRowClick(i) : undefined}
                style={onRowClick ? { cursor: "pointer" } : undefined}
              >
                {columns.map((c) => <td key={c.key}>{render(row[c.key], c.digits)}</td>)}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <p className="tiny dim" style={{ marginTop: 6 }}>
        {caption}
        {rows.length > shown.length
          ? ` Showing the first ${shown.length} of ${rows.length} rows; export the CSV for the full set.`
          : ""}
      </p>
    </>
  );
}
