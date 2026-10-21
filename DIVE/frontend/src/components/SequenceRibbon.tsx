/**
 * DIVE - the sequence ribbon.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * The protein as a strip of residues, each coloured by what the replicate
 * ensemble can say about it. It is also the navigation instrument for the
 * whole view: hovering a residue marks it in every chart on screen, and
 * clicking one opens it in the inspector.
 */

import { useMemo } from "react";
import { useApp } from "../state/store";
import { CLASS_HINT, CLASS_LABEL, TOKENS, type ResidueClassName } from "../lib/theme";

const ORDER: ResidueClassName[] = [
  "determined", "split", "pinned", "broad", "uncovered", "non_exchangeable",
];

export function SequenceRibbon({
  sequence, classes, title = "Sequence", note,
}: {
  sequence: string | null;
  classes: ResidueClassName[];
  title?: string;
  note?: React.ReactNode;
}) {
  const mode = useApp((s) => s.mode);
  const focus = useApp((s) => s.focusResidue);
  const pinned = useApp((s) => s.pinnedResidue);
  const setFocus = useApp((s) => s.setFocusResidue);
  const setPinned = useApp((s) => s.setPinnedResidue);
  const tokens = TOKENS[mode];

  const counts = useMemo(() => {
    const out: Partial<Record<ResidueClassName, number>> = {};
    classes.forEach((c) => { out[c] = (out[c] ?? 0) + 1; });
    return out;
  }, [classes]);

  const n = classes.length;
  const tickEvery = n > 150 ? 25 : n > 60 ? 10 : 5;

  return (
    <section className="ribbon" aria-label="Sequence ribbon" onMouseLeave={() => setFocus(null, null)}>
      <div className="ribbon__head">
        <div className="row" style={{ gap: 12 }}>
          <span className="eyebrow">{title}</span>
          {focus !== null && focus >= 1 && focus <= n ? (
            <span className="small">
              <span className="mono">{sequence?.[focus - 1] ?? ""}{focus}</span>
              <span className="dim"> · {CLASS_LABEL[classes[focus - 1]]}</span>
            </span>
          ) : note ? <span className="tiny dim">{note}</span> : null}
        </div>
        <div className="class-key">
          {ORDER.filter((c) => counts[c]).map((c) => (
            <span key={c} title={CLASS_HINT[c]}>
              <i style={{ background: tokens.classes[c] }} />
              {CLASS_LABEL[c]} <b>{counts[c]}</b>
            </span>
          ))}
        </div>
      </div>
      <div className="ribbon__track" role="list">
        {classes.map((cls, i) => {
          const residue = i + 1;
          return (
            <button
              key={residue}
              type="button"
              role="listitem"
              className="ribbon__cell"
              data-focus={focus === residue}
              data-pinned={pinned === residue}
              title={`${sequence?.[i] ?? ""}${residue} — ${CLASS_LABEL[cls]}`}
              onMouseEnter={() => setFocus(residue, "ribbon")}
              onFocus={() => setFocus(residue, "ribbon")}
              onClick={() => setPinned(pinned === residue ? null : residue)}
            >
              <i style={{ background: tokens.classes[cls] }} />
              {n <= 220 ? <b>{sequence?.[i] ?? "·"}</b> : null}
              <em>{residue === 1 || residue % tickEvery === 0 ? residue : "\u00a0"}</em>
            </button>
          );
        })}
      </div>
    </section>
  );
}
