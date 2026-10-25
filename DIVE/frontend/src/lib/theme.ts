/**
 * DIVE - visual tokens and Plotly layout factory.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Every chart in the app is built from these tokens so that identity,
 * magnitude, polarity and status each keep one consistent meaning. The
 * categorical order is fixed: a series keeps its colour when other series
 * are filtered out, and a ninth series folds into "Other" rather than
 * being given a generated hue.
 */

export type Mode = "light" | "dark";

/*
 * The palette is drawn from deep water: an ink-navy ground, a deuterium teal
 * that carries the data, and warm coral / ochre accents reserved for the
 * things a reader must not miss. Categorical slots are fixed in order.
 */

/** Categorical slots, in fixed assignment order. Never cycled. */
const CATEGORICAL: Record<Mode, string[]> = {
  light: ["#0e7c86", "#d9623b", "#3a4fb8", "#c28a0c", "#b8457e", "#4c8a2e", "#6b5bd1", "#c93a3a"],
  dark: ["#3cc2c0", "#f08a62", "#8193f0", "#e3b23c", "#e07aab", "#7fc15a", "#a497f5", "#ef6b6b"],
};

/** Single-hue ramp for magnitude: shallow aqua to abyssal navy. */
const SEQUENTIAL = [
  "#eef7f6", "#d4ecea", "#b2dcda", "#8ac8c7", "#62b1b3",
  "#3f979d", "#277d88", "#186472", "#114e5d", "#0c3a48",
  "#082936", "#051b25",
];

/** Signed quantities: teal (protection gained) through paper to coral. */
const DIVERGING: Record<Mode, { low: string; mid: string; high: string }> = {
  light: { low: "#0e7c86", mid: "#f3f0e8", high: "#d9623b" },
  dark: { low: "#3cc2c0", mid: "#16252d", high: "#f08a62" },
};

/** Reserved for state, never for identity. Always paired with a label. */
export const STATUS = {
  good: "#1f8a70",
  warning: "#d7a21a",
  serious: "#e07a4f",
  critical: "#c93a3a",
} as const;

/** What the replicate ensemble can say about a residue. */
export type ResidueClassName =
  | "determined" | "split" | "pinned" | "broad" | "uncovered" | "non_exchangeable";

export const CLASS_LABEL: Record<ResidueClassName, string> = {
  determined: "Determined",
  split: "Split into groups",
  pinned: "Pinned to a bound",
  broad: "Undetermined",
  uncovered: "No coverage",
  non_exchangeable: "Non-exchangeable",
};

export const CLASS_HINT: Record<ResidueClassName, string> = {
  determined: "At least 70% of runs agree on one value (within ±1 ln unit of the main group).",
  split: "Runs fall into two or more groups (each ≥ 10% of runs, ≥ 1 ln unit apart) that fit equally well.",
  pinned: "A group sitting on a bound holds more than 70% of runs; report a bound, not a value.",
  broad: "No group the runs agree on: fewer than 70% of runs within ±1 ln unit of the main group.",
  uncovered: "No peptide reports this residue.",
  non_exchangeable: "Proline or N-terminal amide: nothing to measure.",
};

const CLASS_COLOURS: Record<Mode, Record<ResidueClassName, string>> = {
  // The class-map palette of the ExPfact 2 ensemble study (results/clustering/claude/
  // ensemble_tables.py CLASS_COLOUR): the same colours in every figure and in both themes.
  light: {
    determined: "#2ca02c", split: "#d62728", pinned: "#9467bd", broad: "#bbbbbb",
    uncovered: "#dcd7cc", non_exchangeable: "#ece8e0",
  },
  dark: {
    determined: "#2ca02c", split: "#d62728", pinned: "#9467bd", broad: "#bbbbbb",
    uncovered: "#3c4d56", non_exchangeable: "#23323a",
  },
};

export interface Tokens {
  mode: Mode;
  surface: string;
  surfaceRaised: string;
  surfaceSunken: string;
  border: string;
  grid: string;
  axis: string;
  textPrimary: string;
  textSecondary: string;
  textMuted: string;
  accent: string;
  accentWarm: string;
  categorical: string[];
  sequential: string[];
  diverging: { low: string; mid: string; high: string };
  status: typeof STATUS;
  classes: Record<ResidueClassName, string>;
  /** Non-data regions: uncovered residues, unresolved bands, excluded peptides. */
  inactive: string;
  band: string;
  bandInner: string;
  cursor: string;
}

export const TOKENS: Record<Mode, Tokens> = {
  light: {
    mode: "light",
    surface: "#f6f4ef",
    surfaceRaised: "#fffefb",
    surfaceSunken: "#eeebe3",
    border: "#e0dbd0",
    grid: "#ece8df",
    axis: "#c3bdb0",
    textPrimary: "#0f1e28",
    textSecondary: "#47535e",
    textMuted: "#7c8690",
    accent: "#0e7c86",
    accentWarm: "#d9623b",
    categorical: CATEGORICAL.light,
    sequential: SEQUENTIAL,
    diverging: DIVERGING.light,
    status: STATUS,
    classes: CLASS_COLOURS.light,
    inactive: "#b6b0a3",
    band: "rgba(14,124,134,0.12)",
    bandInner: "rgba(14,124,134,0.22)",
    cursor: "rgba(217,98,59,0.55)",
  },
  dark: {
    mode: "dark",
    surface: "#0a151b",
    surfaceRaised: "#0f1d24",
    surfaceSunken: "#071116",
    border: "#1d2f38",
    grid: "#15262e",
    axis: "#2c434f",
    textPrimary: "#e5eef0",
    textSecondary: "#a6b6bd",
    textMuted: "#6d838d",
    accent: "#3cc2c0",
    accentWarm: "#f08a62",
    categorical: CATEGORICAL.dark,
    sequential: SEQUENTIAL,
    diverging: DIVERGING.dark,
    status: STATUS,
    classes: CLASS_COLOURS.dark,
    inactive: "#3e515b",
    band: "rgba(60,194,192,0.12)",
    bandInner: "rgba(60,194,192,0.24)",
    cursor: "rgba(240,138,98,0.6)",
  },
};

/** Colour for series *index*, folding everything past the eighth into "Other". */
export function seriesColor(tokens: Tokens, index: number): string {
  const slots = tokens.categorical;
  return index < slots.length ? slots[index] : tokens.inactive;
}

/** True when a series index has run past the categorical slots. */
export function isOverflowSeries(tokens: Tokens, index: number): boolean {
  return index >= tokens.categorical.length;
}

/** Plotly colorscale for magnitude. */
export function sequentialScale(tokens: Tokens): Array<[number, string]> {
  const ramp = tokens.mode === "dark" ? [...tokens.sequential].reverse() : tokens.sequential;
  return ramp.map((hex, i) => [i / (ramp.length - 1), hex] as [number, string]);
}

/** Plotly colorscale for a signed quantity, neutral at zero. */
export function divergingScale(tokens: Tokens): Array<[number, string]> {
  const { low, mid, high } = tokens.diverging;
  return [
    [0, low],
    [0.5, mid],
    [1, high],
  ];
}

export const FONT_STACK =
  '"IBM Plex Sans", "Source Sans 3", "Segoe UI", system-ui, -apple-system, sans-serif';
export const MONO_STACK = '"JetBrains Mono Variable", "JetBrains Mono", ui-monospace, monospace';

/** A vertical hairline marking the residue under the reader's attention. */
export function residueCursor(tokens: Tokens, residue: number | null): Record<string, unknown>[] {
  if (residue === null) return [];
  return [{
    type: "rect", xref: "x", yref: "paper",
    x0: residue - 0.5, x1: residue + 0.5, y0: 0, y1: 1,
    fillcolor: tokens.cursor, opacity: 0.3, line: { width: 0 }, layer: "below",
  }];
}

export interface LayoutOptions {
  xTitle?: string;
  yTitle?: string;
  logX?: boolean;
  logY?: boolean;
  showLegend?: boolean;
  height?: number;
  margin?: Partial<{ l: number; r: number; t: number; b: number }>;
  zeroLineY?: boolean;
  hovermode?: "closest" | "x unified" | "y unified" | false;
  yReversed?: boolean;
}

/**
 * Build a Plotly layout carrying the app's chrome conventions: hairline
 * solid grid one shade off the surface, recessive axes, no chart title
 * (the panel header names the chart), and a legend that is always present
 * when more than one series is drawn.
 */
export function baseLayout(tokens: Tokens, options: LayoutOptions = {}): Record<string, unknown> {
  const {
    xTitle, yTitle, logX, logY, showLegend = true, height,
    margin, zeroLineY, hovermode = "closest", yReversed,
  } = options;

  const axisCommon = {
    color: tokens.textSecondary,
    gridcolor: tokens.grid,
    gridwidth: 1,
    linecolor: tokens.axis,
    linewidth: 1,
    zeroline: false,
    ticks: "outside" as const,
    tickcolor: tokens.axis,
    ticklen: 4,
    tickfont: { size: 11, color: tokens.textSecondary, family: MONO_STACK },
    title: { font: { size: 12, color: tokens.textSecondary, family: FONT_STACK } },
    automargin: true,
  };

  return {
    autosize: true,
    height,
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(0,0,0,0)",
    font: { family: FONT_STACK, color: tokens.textPrimary, size: 12 },
    margin: { l: 62, r: 18, t: 14, b: 46, ...margin },
    hovermode,
    hoverlabel: {
      bgcolor: tokens.surfaceRaised,
      bordercolor: tokens.border,
      font: { family: FONT_STACK, size: 12, color: tokens.textPrimary },
      align: "left" as const,
      namelength: -1,
    },
    dragmode: "zoom" as const,
    showlegend: showLegend,
    legend: {
      orientation: "h" as const,
      yanchor: "bottom" as const,
      y: 1.02,
      xanchor: "left" as const,
      x: 0,
      font: { size: 11, color: tokens.textSecondary, family: FONT_STACK },
      bgcolor: "rgba(0,0,0,0)",
      itemsizing: "constant" as const,
    },
    xaxis: { ...axisCommon, title: { ...axisCommon.title, text: xTitle }, type: logX ? "log" : "-" },
    yaxis: {
      ...axisCommon,
      title: { ...axisCommon.title, text: yTitle },
      type: logY ? "log" : "-",
      zeroline: Boolean(zeroLineY),
      zerolinecolor: tokens.axis,
      zerolinewidth: 1,
      autorange: yReversed ? ("reversed" as const) : true,
    },
  };
}

/**
 * Plotly config: keep the modebar useful for analysis (zoom, pan, box and
 * lasso select) and make the download button emit vector SVG, which is
 * what a figure destined for a manuscript needs.
 */
export function plotConfig(filename: string): Record<string, unknown> {
  return {
    displaylogo: false,
    responsive: true,
    scrollZoom: true,
    toImageButtonOptions: { format: "svg", filename, scale: 1 },
    modeBarButtonsToRemove: ["select2d", "lasso2d", "autoScale2d"],
    modeBarButtonsToAdd: ["toggleSpikelines"],
  };
}

/** Standard line mark: 2px, no marker unless asked for. */
export function lineStyle(color: string, width = 2): Record<string, unknown> {
  return { color, width, shape: "linear" };
}

/** Standard point mark: at least 8px with a 2px surface ring. */
export function markerStyle(tokens: Tokens, color: string, size = 8): Record<string, unknown> {
  return { color, size, line: { color: tokens.surface, width: 2 } };
}
