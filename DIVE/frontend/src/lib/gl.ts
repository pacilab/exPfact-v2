/**
 * DIVE - WebGL capability detection.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Plotly's `scattergl` traces keep large peptide and ensemble plots fast,
 * but they need WebGL, which is missing on some remote desktops, virtual
 * machines and locked-down browsers. Rather than letting the chart throw,
 * the app detects the capability once and falls back to SVG rendering,
 * which is slower but correct everywhere.
 */

let cached: boolean | null = null;

export function webglAvailable(): boolean {
  if (cached !== null) return cached;
  try {
    const canvas = document.createElement("canvas");
    const context =
      canvas.getContext("webgl2") ||
      canvas.getContext("webgl") ||
      canvas.getContext("experimental-webgl");
    cached = Boolean(context);
  } catch {
    cached = false;
  }
  return cached;
}

/** The scatter trace type to use for large datasets. */
export function scatterType(): "scattergl" | "scatter" {
  return webglAvailable() ? "scattergl" : "scatter";
}
