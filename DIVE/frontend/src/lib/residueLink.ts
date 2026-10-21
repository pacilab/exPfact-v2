/**
 * DIVE - linked residue focus.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * One hook gives any residue-axis chart the three things it needs to take
 * part in linked selection: a cursor shape marking the residue focused
 * elsewhere, a hover handler that publishes its own focus, and a click
 * handler that pins a residue into the inspector. The chart being hovered
 * does not redraw its own cursor - Plotly already shows its hover there,
 * and redrawing under the pointer would make it flicker.
 */

import { useCallback, useEffect, useMemo, useRef } from "react";
import { useApp } from "../state/store";
import { residueCursor, TOKENS } from "./theme";

export function useResidueLink(chartId: string) {
  const mode = useApp((s) => s.mode);
  const focus = useApp((s) => s.focusResidue);
  const source = useApp((s) => s.focusSource);
  const pinned = useApp((s) => s.pinnedResidue);
  const setFocus = useApp((s) => s.setFocusResidue);
  const setPinned = useApp((s) => s.setPinnedResidue);
  const leave = useRef<number | null>(null);

  useEffect(() => () => {
    if (leave.current) window.clearTimeout(leave.current);
  }, []);

  const tokens = TOKENS[mode];
  const external = source === chartId ? null : focus;
  const shapes = useMemo(() => {
    const out = residueCursor(tokens, external);
    if (pinned !== null) {
      out.push({
        type: "line", xref: "x", yref: "paper", x0: pinned, x1: pinned, y0: 0, y1: 1,
        line: { color: tokens.accentWarm, width: 1.5, dash: "dot" }, layer: "above",
      });
    }
    return out;
  }, [tokens, external, pinned]);

  const onHoverX = useCallback((x: number | null) => {
    if (leave.current) {
      window.clearTimeout(leave.current);
      leave.current = null;
    }
    if (x === null) {
      // A short grace period, so moving between two points does not blink.
      leave.current = window.setTimeout(() => setFocus(null, null), 120);
    } else {
      setFocus(Math.round(x), chartId);
    }
  }, [chartId, setFocus]);

  const onClickX = useCallback((x: number) => setPinned(Math.round(x)), [setPinned]);

  return { shapes, onHoverX, onClickX, focus, pinned };
}
