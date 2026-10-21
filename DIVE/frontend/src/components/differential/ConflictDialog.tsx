/**
 * DIVE - state reconciliation dialog.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * When states are not on the same footing the app refuses to difference
 * them and puts the decision here instead. The dialog names exactly what
 * differs, so the choice is made with the facts in view rather than by
 * clicking past a warning.
 */

import type { ConflictDetail } from "../../api/types";

export function ConflictDialog({
  detail, onChoose, onCancel,
}: {
  detail: ConflictDetail;
  onChoose: (optionId: string) => void;
  onCancel: () => void;
}) {
  return (
    <div className="backdrop" role="dialog" aria-modal="true" aria-labelledby="conflict-title">
      <div className="dialog">
        <h3 id="conflict-title" style={{ fontSize: 16, marginBottom: 6 }}>
          These states cannot be compared as they stand
        </h3>
        <p className="small muted" style={{ marginTop: 0 }}>
          Differencing quantities that are not on the same scale produces a number with
          no physical meaning. Choose how to reconcile them.
        </p>

        <div style={{ margin: "14px 0" }}>
          {detail.conflicts.map((conflict) => (
            <div key={conflict.field} style={{ marginBottom: 10 }}>
              <div className="small" style={{ fontWeight: 600 }}>{conflict.message}</div>
              <dl className="kv" style={{ marginTop: 4 }}>
                {Object.entries(conflict.values).map(([label, value]) => (
                  <div key={label} style={{ display: "contents" }}>
                    <dt>{label}</dt>
                    <dd className="mono">{String(value)}</dd>
                  </div>
                ))}
              </dl>
            </div>
          ))}
        </div>

        {detail.options.map((option) => (
          <button key={option.id} className="option" onClick={() => onChoose(option.id)}>
            <div className="option__label">{option.label}</div>
            <div className="option__detail">{option.detail}</div>
          </button>
        ))}

        <div className="row" style={{ justifyContent: "flex-end", marginTop: 12 }}>
          <button className="btn" onClick={onCancel}>Cancel</button>
        </div>
      </div>
    </div>
  );
}
