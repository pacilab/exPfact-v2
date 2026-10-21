/**
 * DIVE - segment batching for Plotly.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Drawing one Plotly trace per peptide is fine for a hundred peptides and
 * unusable for a thousand. A null value breaks a line, so many disjoint
 * segments can share a single trace: this builds those null-separated
 * arrays while keeping per-segment hover data aligned to the points.
 */

export interface Segment {
  x0: number;
  x1: number;
  y: number;
  /** Values exposed to the hover template for both ends of this segment. */
  meta?: (string | number | null)[];
}

export interface BatchedSegments {
  x: (number | null)[];
  y: (number | null)[];
  customdata: ((string | number | null)[] | null)[];
}

/** Concatenate segments into one trace, separated by nulls. */
export function batchSegments(segments: Segment[]): BatchedSegments {
  const x: (number | null)[] = [];
  const y: (number | null)[] = [];
  const customdata: ((string | number | null)[] | null)[] = [];
  for (const segment of segments) {
    x.push(segment.x0, segment.x1, null);
    y.push(segment.y, segment.y, null);
    const meta = segment.meta ?? null;
    customdata.push(meta, meta, null);
  }
  return { x, y, customdata };
}

/** Concatenate polylines into one trace, separated by nulls. */
export function batchLines(
  lines: { x: (number | null)[]; y: (number | null)[] }[],
): { x: (number | null)[]; y: (number | null)[] } {
  const x: (number | null)[] = [];
  const y: (number | null)[] = [];
  for (const line of lines) {
    x.push(...line.x, null);
    y.push(...line.y, null);
  }
  return { x, y };
}

/**
 * A filled band between two bounds, as one closed polygon per contiguous
 * stretch where both bounds exist. A single "toself" polygon over data with
 * gaps would join the stretches with spurious diagonal fills.
 */
export function bandPolygon(
  x: number[],
  hi: (number | null)[],
  lo: (number | null)[],
): { x: (number | null)[]; y: (number | null)[] } {
  const outX: (number | null)[] = [];
  const outY: (number | null)[] = [];
  let start = -1;
  const flush = (end: number) => {
    if (start < 0) return;
    const idx = Array.from({ length: end - start }, (_, k) => start + k);
    outX.push(...idx.map((i) => x[i]), ...[...idx].reverse().map((i) => x[i]), x[start], null);
    outY.push(...idx.map((i) => hi[i]), ...[...idx].reverse().map((i) => lo[i]), hi[start], null);
    start = -1;
  };
  for (let i = 0; i < x.length; i += 1) {
    const ok = hi[i] !== null && lo[i] !== null && Number.isFinite(hi[i]) && Number.isFinite(lo[i]);
    if (ok && start < 0) start = i;
    if (!ok) flush(i);
  }
  flush(x.length);
  return { x: outX, y: outY };
}
