/**
 * DIVE - Plotly wrapper.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Wraps plotly.js directly rather than a React binding, so redraws are
 * incremental (Plotly.react) and the user's zoom survives a data refresh.
 * A refetch dims the existing render instead of tearing it down, which
 * avoids the layout jump a skeleton would cause.
 */

import { useEffect, useRef, useState } from "react";
import Plotly from "plotly.js-dist-min";

export interface PlotProps {
  data: Record<string, unknown>[];
  layout: Record<string, unknown>;
  config: Record<string, unknown>;
  height?: number;
  loading?: boolean;
  /** Fired with the clicked point's curve and point index. */
  onPointClick?: (curveNumber: number, pointIndex: number) => void;
  onRelayout?: (event: Record<string, unknown>) => void;
  /** Fired with the hovered point's x value, and null when the pointer leaves. */
  onHoverX?: (x: number | null) => void;
  /** Fired with the clicked point's x value. */
  onClickX?: (x: number) => void;
}

export function Plot({
  data, layout, config, height = 340, loading, onPointClick, onRelayout, onHoverX, onClickX,
}: PlotProps) {
  const node = useRef<HTMLDivElement>(null);
  const clickRef = useRef(onPointClick);
  const relayoutRef = useRef(onRelayout);
  const hoverRef = useRef(onHoverX);
  const clickXRef = useRef(onClickX);
  clickRef.current = onPointClick;
  relayoutRef.current = onRelayout;
  hoverRef.current = onHoverX;
  clickXRef.current = onClickX;

  const [failure, setFailure] = useState<string | null>(null);

  useEffect(() => {
    const element = node.current;
    if (!element) return;
    try {
      Plotly.react(element, data, { ...layout, height }, config);
      setFailure(null);
    } catch (exc) {
      // A rendering failure must not take the surrounding analysis with it:
      // the panel reports it and the rest of the view stays usable.
      setFailure(exc instanceof Error ? exc.message : String(exc));
    }
  }, [data, layout, config, height]);

  useEffect(() => {
    const element = node.current;
    if (!element) return undefined;

    type PlotEvent = { points?: { curveNumber: number; pointIndex: number; x: unknown }[] };
    const handleClick = (event: PlotEvent) => {
      const point = event.points?.[0];
      if (point && clickRef.current) clickRef.current(point.curveNumber, point.pointIndex);
      if (point && clickXRef.current && typeof point.x === "number") clickXRef.current(point.x);
    };
    const handleHover = (event: PlotEvent) => {
      const x = event.points?.[0]?.x;
      if (typeof x === "number") hoverRef.current?.(x);
    };
    const handleUnhover = () => hoverRef.current?.(null);
    const handleRelayout = (event: Record<string, unknown>) => relayoutRef.current?.(event);

    const plotElement = element as unknown as {
      on: (name: string, handler: (payload: never) => void) => void;
      removeAllListeners?: (name: string) => void;
    };
    plotElement.on("plotly_click", handleClick as never);
    plotElement.on("plotly_relayout", handleRelayout as never);
    plotElement.on("plotly_hover", handleHover as never);
    plotElement.on("plotly_unhover", handleUnhover as never);
    return () => {
      plotElement.removeAllListeners?.("plotly_click");
      plotElement.removeAllListeners?.("plotly_relayout");
      plotElement.removeAllListeners?.("plotly_hover");
      plotElement.removeAllListeners?.("plotly_unhover");
    };
  }, []);

  useEffect(() => {
    const element = node.current;
    return () => {
      if (element) Plotly.purge(element);
    };
  }, []);

  return (
    <>
      <div ref={node} className={`plot${loading ? " plot--loading" : ""}`} hidden={Boolean(failure)} />
      {failure ? (
        <div className="notice notice--error" role="alert">
          <span className="notice__icon" aria-hidden="true">x</span>
          <div>
            This chart could not be drawn: {failure}. The values behind it are still
            available in the table view and the CSV export.
          </div>
        </div>
      ) : null}
    </>
  );
}
